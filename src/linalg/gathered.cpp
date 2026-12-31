// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/env.hpp"
#include "vela/linalg/gathered.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <utility>

#include "detail.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"

namespace vela::linalg {

label gatherSolveCells() {
    if (const auto v = env::integer("VELA_GATHER_SOLVE_CELLS", 0)) return static_cast<label>(*v);
#if defined(VELA_ENABLE_CUDA)
    return 100000;
#else
    // CPU processes share the cores: every process repeating the whole solve
    // on its share of them is slower than splitting the work.
    return 0;
#endif
}

namespace {

// Concatenation of every process's device values (counts per process) into
// `all` on the device.
void gatherDevice(const scalar* local, label n, scalar* all, const std::vector<int>& counts) {
    if (dist::deviceResident()) {
        dist::deviceHooks()->gatherv(local, all, counts.data(), vela::detail::streamHandle());
        return;
    }
    std::vector<scalar> h(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(h.data(), local, sizeof(scalar) * h.size());
    const std::vector<scalar> a = dist::gatherHook()(h, nullptr);
    if (!a.empty()) mem::copyHostToBackend(all, a.data(), sizeof(scalar) * a.size());
}

}  // namespace

void GatheredSystem::build(const LduMatrix& A) {
    const LduAddressing& ad = A.addressing();
    const label n = A.nCells();
    addrOf_ = &ad;
    addrId_ = ad.id();
    asym_ = A.asymmetric();
    nLocal_ = n;

    // Global numbering: this process's cells follow those of lower ranks.
    cellCounts_.clear();
    dist::gatherHook()(std::vector<scalar>(static_cast<std::size_t>(n)), &cellCounts_);
    const int me = dist::rank();
    N_ = offset_ = 0;
    for (std::size_t r = 0; r < cellCounts_.size(); ++r) {
        if (static_cast<int>(r) < me) offset_ += cellCounts_[r];
        N_ += cellCounts_[r];
    }
    // The cells behind each halo slot in global numbering (see
    // GAMGHierarchy::setupAgglomerated).
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors;
    if (ad.nHalo() > 0 && ad.haloExchange()) {
        std::vector<long long> gid(static_cast<std::size_t>(n));
        for (label c = 0; c < n; ++c) gid[c] = offset_ + c;
        slotDonors = ad.haloExchange()->slotDonors(gid);
    }
    std::vector<scalar> haloIdx;
    if (ad.nHalo() > 0 && slotDonors.empty()) {
        std::vector<scalar> gi(static_cast<std::size_t>(n));
        for (label c = 0; c < n; ++c) gi[c] = static_cast<scalar>(offset_ + c);
        Array<scalar> g(gi);
        ad.updateHalo(g.data());
        haloIdx.resize(static_cast<std::size_t>(ad.nHalo()));
        mem::copyBackendToHost(haloIdx.data(), ad.view().halo, sizeof(scalar) * haloIdx.size());
    }

    // Face-area weights for faceAreaPair agglomeration of the gathered
    // matrix: own faces once (kind 1), coupled entries half from each side.
    const std::vector<scalar>& wDir = ad.hostFaceAreas(false);
    const std::vector<scalar>& wMag = ad.hostFaceAreas(true);
    const bool areas = wDir.size() >= static_cast<std::size_t>(ad.nFaces()) && ad.nFaces() > 0;
    const bool magAreas = areas && &wMag != &wDir;
    scalar meanArea = 0;
    if (areas) {
        scalar s[2] = {0, static_cast<scalar>(ad.nFaces())};
        for (label f = 0; f < ad.nFaces(); ++f) s[0] += wDir[f];
        dist::sumHook()(s, 2);
        meanArea = s[1] > 0 ? s[0] / s[1] : scalar(1);
    }
    auto area = [&](const std::vector<scalar>& w, label e) {
        return static_cast<std::size_t>(e) < w.size() ? w[static_cast<std::size_t>(e)] : meanArea;
    };

    std::vector<label> kind, index;
    std::vector<scalar> weight, rc;  // rc: (row, col, area, magnitude area) per entry
    auto add = [&](label k, label i, label r, label c, scalar w, scalar a, scalar am) {
        kind.push_back(k);
        index.push_back(i);
        weight.push_back(w);
        rc.insert(rc.end(), {static_cast<scalar>(r), static_cast<scalar>(c), a, am});
    };
    for (label c = 0; c < n; ++c) add(0, c, offset_ + c, offset_ + c, 1, 0, 0);
    for (label f = 0; f < ad.nFaces(); ++f) {
        const label lo = offset_ + ad.hostLower()[f], up = offset_ + ad.hostUpper()[f];
        add(1, f, lo, up, 1, areas ? wDir[f] : 0, magAreas ? wMag[f] : 0);
        add(2, f, up, lo, 1, 0, 0);
    }
    if (ad.hasInterfaces()) {
        for (label c = 0; c < n; ++c) {
            for (label k = ad.hostRowOffsets()[c]; k < ad.hostRowOffsets()[c + 1]; ++k) {
                const label e = ad.hostRowEntries()[k];
                if (e < ad.nFaces()) continue;
                const label j = ad.hostRowCols()[k];
                const scalar a = areas ? scalar(0.5) * area(wDir, e) : 0;
                const scalar am = magAreas ? scalar(0.5) * area(wMag, e) : 0;
                if (j >= n && !slotDonors.empty()) {
                    for (const auto& [g, w] : slotDonors.at(static_cast<std::size_t>(j - n)))
                        add(3, k, offset_ + c, static_cast<label>(g), w, a * w, am * w);
                    continue;
                }
                const label col = j < n ? offset_ + j : static_cast<label>(std::llround(haloIdx[j - n]));
                add(3, k, offset_ + c, col, 1, a, am);
            }
        }
    }
    ad.releaseFaceAreas();  // made again when needed
    // Coupled entries are not mirrored exactly: AMI sides interpolate with
    // different weights, and even a conformal cyclic's two sides compute
    // their coefficient from their own geometry. So with couplings the
    // gathered matrix keeps both triangles, each row as its process has it,
    // even when the process's own matrix is symmetric.
    {
        scalar coupled = std::count(kind.begin(), kind.end(), label(3)) > 0 ? 1 : 0;
        dist::sumHook()(&coupled, 1);
        lowerToo_ = asym_ || coupled > 0;
    }
    entryCounts_.clear();
    const std::vector<scalar> all = dist::gatherHook()(rc, &entryCounts_);
    for (int& cnt : entryCounts_) cnt /= 4;
    const std::size_t nAll = all.size() / 4;

    // Faces of the gathered matrix in upper-triangular order.
    std::map<std::pair<label, label>, label> faceOf;
    for (std::size_t i = 0; i < nAll; ++i) {
        const label r = static_cast<label>(std::llround(all[4 * i])),
                    c = static_cast<label>(std::llround(all[4 * i + 1]));
        if (r != c) faceOf.emplace(std::make_pair(std::min(r, c), std::max(r, c)), 0);
    }
    std::vector<label> lower, upper;
    for (auto& [key, f] : faceOf) {
        f = static_cast<label>(lower.size());
        lower.push_back(key.first);
        upper.push_back(key.second);
    }
    const label nF = static_cast<label>(lower.size());
    nSlots_ = N_ + 2 * nF;
    std::vector<std::vector<label>> bySlot(static_cast<std::size_t>(nSlots_));
    std::vector<scalar> fArea(static_cast<std::size_t>(nF), 0), fMag(static_cast<std::size_t>(nF), 0);
    for (std::size_t i = 0; i < nAll; ++i) {
        const label r = static_cast<label>(std::llround(all[4 * i])),
                    c = static_cast<label>(std::llround(all[4 * i + 1]));
        label slot;
        if (r == c) {
            slot = r;
        } else {
            const label f = faceOf.at(std::make_pair(std::min(r, c), std::max(r, c)));
            slot = (r < c ? N_ : N_ + nF) + f;
            fArea[static_cast<std::size_t>(f)] += all[4 * i + 2];
            fMag[static_cast<std::size_t>(f)] += all[4 * i + 3];
        }
        bySlot[static_cast<std::size_t>(slot)].push_back(static_cast<label>(i));
    }
    std::vector<label> offs(static_cast<std::size_t>(nSlots_) + 1, 0), ents;
    ents.reserve(nAll);
    for (label s = 0; s < nSlots_; ++s) {
        for (label i : bySlot[static_cast<std::size_t>(s)]) ents.push_back(i);
        offs[static_cast<std::size_t>(s) + 1] = static_cast<label>(ents.size());
    }
    slotOffsets_ = Array<label>(offs);
    slotEntries_ = Array<label>(ents.empty() ? std::vector<label>{0} : ents);
    kind_ = Array<label>(kind);
    index_ = Array<label>(index);
    weight_ = Array<scalar>(weight);
    local_ = Array<scalar>(static_cast<label>(kind.size()));
    all_ = Array<scalar>(static_cast<label>(std::max<std::size_t>(nAll, 1)));

    addr_ = std::make_unique<LduAddressing>(N_, lower, upper);
    if (areas) addr_->setFaceAreas(std::move(fArea), magAreas ? std::move(fMag) : std::vector<scalar>{});
    A_ = LduMatrix(*addr_);
    if (lowerToo_) (void)A_.lower();
}

void GatheredSystem::assemble(const LduMatrix& A) {
    if (!builtFor(A)) build(A);
    const LduMatrixView M = A.view();
    const label* kd = kind_.data();
    const label* ix = index_.data();
    const scalar* wt = weight_.data();
    scalar* v = local_.data();
    parallel_for(
        local_.size(), VELA_LAMBDA(label i) {
            const label k = kd[i], j = ix[i];
            scalar a;
            if (k == 0) {
                a = M.diag[j];
            } else if (k == 1) {
                a = M.upper[j];
            } else if (k == 2) {
                a = M.lower[j];
            } else {
                a = M.offDiag(M.addr.rowEntries[j]) * M.addr.rowWeight(j) * wt[i];
            }
            v[i] = a;
        });
    gatherDevice(local_.data(), local_.size(), all_.data(), entryCounts_);
    const label N = N_, nF = addr_->nFaces();
    const label* so = slotOffsets_.data();
    const label* se = slotEntries_.data();
    const scalar* av = all_.data();
    scalar* d = A_.diag().data();
    scalar* u = A_.upper().data();
    scalar* l = lowerToo_ ? A_.lower().data() : nullptr;
    const label nSlots = lowerToo_ ? nSlots_ : N + nF;
    parallel_for(
        nSlots, VELA_LAMBDA(label s) {
            scalar sum = 0;
            for (label q = so[s]; q < so[s + 1]; ++q) sum += av[se[q]];
            if (s < N) {
                d[s] = sum;
            } else if (s < N + nF) {
                u[s - N] = sum;
            } else {
                l[s - N - nF] = sum;
            }
        });
}

void GatheredSystem::gather(Span<const scalar> local, Span<scalar> all) const {
    // Only the own cells (a field's array may carry ghost cells after them).
    gatherDevice(local.data(), nLocal_, all.data(), cellCounts_);
}

// ------------------------------------------------------------- solver

GatheredSolver::GatheredSolver(SolverControls c, std::unique_ptr<LinearSolver> distributed,
                               std::unique_ptr<LinearSolver> serial)
    : LinearSolver(std::move(c)), distributed_(std::move(distributed)), serial_(std::move(serial)) {}
GatheredSolver::~GatheredSolver() = default;

bool GatheredSolver::gathered(const LduMatrix& A) {
    if (!dist::active() || !dist::gatherHook()) return false;
    if (decidedFor_ != &A.addressing() || decidedId_ != A.addressing().id()) {
        decidedFor_ = &A.addressing();
        decidedId_ = A.addressing().id();
        scalar total = static_cast<scalar>(A.nCells());
        dist::sumHook()(&total, 1);  // the same decision on every process
        bool ok = total <= static_cast<scalar>(gatherSolveCells());
        // Halo slots must be traceable to the cells behind them.
        scalar missing = A.addressing().nHalo() > 0 && !A.addressing().haloExchange() ? 1 : 0;
        dist::sumHook()(&missing, 1);
        gather_ = ok && missing == 0;
    }
    return gather_;
}

SolverPerformance GatheredSolver::solve(const LduMatrix& A, Span<scalar> x, Span<const scalar> b) {
    if (!gathered(A)) return distributed_->solve(A, x, b);
    sys_.assemble(A);
    const label N = sys_.nGlobal(), n = A.nCells();
    detail::ensureSize(x_, N);
    detail::ensureSize(b_, N);
    sys_.gather(detail::cspan(x), x_.span());
    sys_.gather(b, b_.span());
    SolverPerformance perf;
    {
        const dist::LocalScope local;
        perf = serial_->solve(sys_.matrix(), x_.span(), b_.cspan());
    }
    const scalar* from = x_.data() + sys_.offset();
    scalar* to = x.data();
    parallel_for(n, VELA_LAMBDA(label i) { to[i] = from[i]; });
    return perf;
}

std::vector<SolverPerformance> GatheredSolver::solveComponents(LduMatrix& A,
                                                               const std::vector<Span<const scalar>>& diags,
                                                               const std::vector<Span<scalar>>& xs,
                                                               const std::vector<Span<const scalar>>& bs) {
    if (!gathered(A)) return distributed_->solveComponents(A, diags, xs, bs);
    return LinearSolver::solveComponents(A, diags, xs, bs);
}

}  // namespace vela::linalg
