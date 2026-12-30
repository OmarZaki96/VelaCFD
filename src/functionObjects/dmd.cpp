// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// DMD (OpenFOAM v2412): dynamic mode decomposition of a field with the
// streaming total DMD model (DMDModel STDMD; Kiewat 2019, Figs. 15-16).
//
// The v2412 behaviour this follows:
// - Each execution stacks the previous and the current snapshot into
//   z = [x_prev; x_now]: the field's cell values (or the face values of the
//   selected patches, patches in index order), component by component. The
//   first execution only fills x_now; the second starts the model, every
//   later one updates it.
// - Start: Q = z/|z|, G = |z|^2; x_prev of that first pair is written as the
//   IOField snapshot0_<name>_<field> to the start-time directory (and read
//   back for the amplitudes, so in ASCII files it is rounded to the
//   writePrecision).
// - Update: nGramSchmidt classical Gram-Schmidt passes against Q; the basis
//   grows by the residual when |residual|/|z| > minBasis; G += zt zt^T with
//   zt = Q^T z; once Q has maxRank columns the basis is compressed onto the
//   leading eigenvectors of G. (v2412 then sets the last diagonal entry of
//   G from one past the end of the shortened eigenvalue list the first time
//   Q reaches maxRank, whatever the heap holds there; it is taken as zero
//   here. An instrumented v2412 build reads zero and matches VelaCFD
//   exactly; the packaged v2412 reads zero for some maxRank and not for
//   others, which moves its results by ~1e-11.)
// - At the write (and at the end): Qx/Qy the halves of Q, Rx the R of Qx's
//   economy QR (rounded below SMALL), Atilde = Rx^-T ((Qx^T Qy G Qx^T Qx)
//   Rx^-1 (Rx G Rx^T)^+) with OpenFOAM's QR pseudo-inverses; eigenvalues
//   and vectors of Atilde (EigenMatrix); eigenvalues of magnitude
//   <= minEVal dropped (not their vectors); frequencies
//   arg(log(max(lambda, SMALL)))/(2 pi dt); amplitudes
//   pinv(V) Rx^-T Qx^T snapshot0; magnitudes by modeSorter (firstSnapshot
//   |a|, kiewat / kouZhang weighted |a lambda^j| sums with sortLimiter);
//   modes Qx Rx^-1 V for the frequencies in [fMin, fMax), sorted by
//   magnitude, nModes of them, written as modeRe_<i>_<field>_<name> and
//   modeIm_... (dimensionless, fixedValue patches); postProcessing/<name>/
//   <time>/dynamics_<field>.dat with every eigenvalue, then
//   filtered_dynamics_<field>.dat with the kept ones. The basis restarts.
// Decomposed runs (v2412): every processor holds the rows of its own
// cells (or patch faces); a processor with none holds one zero row. The
// norm is an MPI sum, Q^T z, A2 and A3 sums over OpenFOAM's tree
// communication; Rx is the parallel direct TSQR: each processor's R
// (rounded) stacked in processor order onto its subset master (every
// nAgglomerationProcs), QR'd and rounded there, the subset masters' R
// stacked onto the master, QR'd and rounded again (twice on the master,
// as v2412). Every processor writes its own snapshot0 and mode fields.
// Volume scalar, vector and symmTensor (fieldAverage's prime2Mean) fields.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <numeric>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

#include "dmd_linalg.hpp"
#include "types.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

// reduce(sumOp) of a list over OpenFOAM's tree communication: process p
// takes the sums of p + 2^j (2^j below p's lowest set bit), in order.
std::vector<double> treeSum(const std::vector<double>& mine) {
    if (parallel::nRanks() == 1) return mine;
    const std::size_t n = mine.size();
    std::vector<double> all = parallel::allGathervOf(mine);
    const std::size_t np = n ? all.size() / n : 0;
    for (std::size_t step = 1; step < np; step *= 2)
        for (std::size_t q = 0; q + step < np; q += 2 * step)
            for (std::size_t j = 0; j < n; ++j) all[q * n + j] = all[q * n + j] + all[(q + step) * n + j];
    return std::vector<double>(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n));
}

using dmd::CMat;
using dmd::Cplx;
using dmd::RMat;

constexpr double kTwoPi = 2 * 3.14159265358979323846;
constexpr long kLabelMax = 2147483647;

class Dmd final : public FunctionObject {
public:
    Dmd(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "DMD"; }
    void execute() override;
    void write() override;
    void end() override;

private:
    // OpenFOAM's DMD::snapshot: the field values into the lower half of z.
    void snapshot();
    void initialiseSnapshots(int nComps);
    // STDMD.
    double L2norm(const std::vector<double>& z) const;
    bool modelInitialise(const std::vector<double>& z);
    void modelUpdate(const std::vector<double>& z);
    void compress();
    void fit();
    RMat reducedKoopmanOperator();
    bool eigendecomposition(const RMat& Atilde);
    void frequencies();
    void amplitudes();
    void magnitudes();
    double sorter(const std::vector<double>& w, const Cplx& amp, const Cplx& eval) const;
    void modes();
    void writeDynamics(const std::string& fileName);
    void filter();
    void warn(const std::string& text) const { host_.log() << io::foamWarningHead() << "\n    " << text << "\n"; }

    std::string fieldName_;
    std::vector<label> patches_;  // selected patches (FvMesh indices), sorted
    int nComps_ = 0;
    long nSnap_ = 0;
    long step_ = 0;  // DMD executions since the last fit
    std::vector<double> z_;
    // STDMD settings.
    enum class Sorter { firstSnapshot, kiewat, kouZhang } sorter_ = Sorter::firstSnapshot;
    bool writeToFile_ = true;
    double minBasis_ = 1e-8, minEval_ = 1e-8, dt_ = 0, sortLimiter_ = 500;
    long fMin_ = 0, fMax_ = kLabelMax, nGramSchmidt_ = 5, maxRank_ = kLabelMax, nModes_ = kLabelMax;
    long nAgglomerationProcs_ = 20;
    // STDMD state.
    long mstep_ = 0;  // snapshot pairs in the model
    bool empty_ = false;
    std::string timeName0_;
    std::vector<double> snapshot0_;  // as read back from its file
    RMat Q_, G_, Qupper_, Qlower_, RxInv_;
    std::vector<Cplx> evals_, amps_;
    CMat evecs_;
    std::vector<double> freqs_, mags_;
    std::vector<long> freqsi_, magsi_;
};

const char* sorterName(int s) { return s == 0 ? "firstSnapshot" : s == 1 ? "kiewat" : "kouZhang"; }

Dmd::Dmd(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    const std::string where = dict.path();
    const std::string model = dict.get<std::string>("DMDModel");
    if (model != "STDMD") io::refuse("functionObjects", where + ": DMD DMDModel " + model + " (only STDMD)");
    if (parallel::nRanks() > 1 && (io::foundationDialect() || !io::v2412Dialect()))
        io::refuse("functionObjects", where + ": DMD in a decomposed run (only the OpenFOAM v2412 form)");
    if (host_.meshMoving()) io::refuse("functionObjects", where + ": DMD on a moving mesh");
    fieldName_ = dict.get<std::string>("field");
    std::vector<std::string> names;
    if (dict.found("patches"))
        names = dict.get<std::vector<std::string>>("patches");
    else if (dict.found("patch"))
        names.push_back(dict.get<std::string>("patch"));
    if (!names.empty()) {
        patches_ = selectPatches(names, true);
        std::sort(patches_.begin(), patches_.end());
        for (label p : patches_) {
            const std::string& t = host_.context().patches()[static_cast<std::size_t>(p)].type;
            if (fv::isConstraintPatchType(t))
                io::refuse("functionObjects", where + ": DMD on the " + t + " patch " +
                                                  host_.context().patches()[static_cast<std::size_t>(p)].name);
        }
    }
    std::ostream& log = host_.log();
    if (host_.caseRef().control().adjustTimeStep)
        log << io::foamWarningHead() << "\n    DMD is available only for fixed time-step computations.\n";
    log << "DMD " << name_ << ":\n";
    // STDMD::read. (v2412 evaluates executeInterval*deltaT as the default of
    // interval before reading it, so executeInterval is always required.)
    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    const std::string ms = dict.getOrDefault<std::string>("modeSorter", "firstSnapshot");
    if (ms == "firstSnapshot")
        sorter_ = Sorter::firstSnapshot;
    else if (ms == "kiewat")
        sorter_ = Sorter::kiewat;
    else if (ms == "kouZhang")
        sorter_ = Sorter::kouZhang;
    else
        throw std::runtime_error(where + ": unknown modeSorter " + ms + " (firstSnapshot, kiewat, kouZhang)");
    auto check = [&](const char* key, double v, double lo) {
        if (v < lo) throw std::runtime_error(where + ": " + key + " out of range");
    };
    minBasis_ = dict.getOrDefault<double>("minBasis", 1e-8);
    check("minBasis", minBasis_, 0);
    minEval_ = dict.getOrDefault<double>("minEVal", 1e-8);
    check("minEVal", minEval_, 0);
    if (!dict.found("executeInterval"))
        throw std::runtime_error(where + ": DMD needs executeInterval (OpenFOAM v2412 reads it even with interval)");
    const long ei = dict.get<int>("executeInterval");
    check("executeInterval", double(ei), 1);
    dt_ = dict.getOrDefault<double>("interval", double(ei) * host_.deltaT());
    check("interval", dt_, 0);
    sortLimiter_ = dict.getOrDefault<double>("sortLimiter", 500);
    check("sortLimiter", sortLimiter_, 1);
    nGramSchmidt_ = dict.getOrDefault<int>("nGramSchmidt", 5);
    check("nGramSchmidt", double(nGramSchmidt_), 1);
    maxRank_ = dict.getOrDefault<int>("maxRank", static_cast<int>(kLabelMax));
    check("maxRank", double(maxRank_), 1);
    nModes_ = dict.getOrDefault<int>("nModes", static_cast<int>(kLabelMax));
    check("nModes", double(nModes_), 1);
    fMin_ = dict.getOrDefault<int>("fMin", 0);
    check("fMin", double(fMin_), 0);
    fMax_ = dict.getOrDefault<int>("fMax", static_cast<int>(kLabelMax));
    check("fMax", double(fMax_), double(fMin_ + 1));
    nAgglomerationProcs_ = dict.getOrDefault<int>("nAgglomerationProcs", 20);
    check("nAgglomerationProcs", double(nAgglomerationProcs_), 1);
    log << "\tSettings are read for:\n\t    field: " << fieldName_
        << "\n\t    modeSorter: " << sorterName(static_cast<int>(sorter_)) << "\n\t    nModes: " << nModes_
        << "\n\t    maxRank: " << maxRank_ << "\n\t    nGramSchmidt: " << nGramSchmidt_ << "\n\t    fMin: " << fMin_
        << "\n\t    fMax: " << fMax_ << "\n\t    minBasis: " << minBasis_ << "\n\t    minEVal: " << minEval_
        << "\n\t    sortLimiter: " << sortLimiter_ << "\n\t    nAgglomerationProcs: " << nAgglomerationProcs_ << "\n\n";
}

void Dmd::initialiseSnapshots(int nComps) {
    nComps_ = nComps;
    nSnap_ = 0;
    const fv::FvContext& ctx = host_.context();
    if (patches_.empty())
        nSnap_ = long(nComps) * ctx.mesh().nCells();
    else
        for (label p : patches_) nSnap_ += long(nComps) * ctx.patches()[static_cast<std::size_t>(p)].size;
    if (parallel::sum(static_cast<long long>(nSnap_)) <= 0)
        throw std::runtime_error("DMD " + name_ + ": zero-size input field = " + fieldName_);
    z_.assign(static_cast<std::size_t>(nSnap_ > 0 ? 2 * nSnap_ : 1), 0.0);
}

void Dmd::snapshot() {
    const fv::volScalarField* s = scalarField(fieldName_);
    const fv::volVectorField* v = s ? nullptr : vectorField(fieldName_);
    const auto st = host_.functionObjectDeviceSymmTensors.find(fieldName_);
    const bool symm = !s && !v && st != host_.functionObjectDeviceSymmTensors.end();
    if (!s && !v && !symm)
        throw std::runtime_error("functionObjects::DMD " + name_ +
                                 ": cannot find required input field during snapshot loading: " + fieldName_ +
                                 " (Vela: volume scalar, vector and symmTensor fields only)");
    const int nc = s ? 1 : v ? 3 : 6;
    if (step_ == 0) initialiseSnapshots(nc);
    if (z_.size() == 1) return;
    std::rotate(z_.begin(), z_.begin() + nSnap_, z_.end());
    // The values component by component (OpenFOAM order: xx xy xz yy yz zz
    // for symmTensors), cells or boundary faces.
    std::vector<double> in, bnd;
    auto flatten = [&](const auto& f, std::vector<double>& out, bool boundary) {
        const auto h = boundary ? f.boundaryToHost() : f.internalToHost();
        using T = std::decay_t<decltype(h[0])>;
        const std::size_t n =
            boundary ? h.size() : std::min(h.size(), static_cast<std::size_t>(host_.context().mesh().nCells()));
        out.resize(n * static_cast<std::size_t>(nc == 6 ? 3 : nc));
        for (std::size_t i = 0; i < n; ++i) {
            if constexpr (std::is_same_v<T, Vec3>) {
                out[3 * i] = double(h[i].x);
                out[3 * i + 1] = double(h[i].y);
                out[3 * i + 2] = double(h[i].z);
            } else {
                out[i] = double(h[i]);
            }
        }
    };
    auto load = [&](std::vector<double>& out, bool boundary) {
        if (s) {
            flatten(*s, out, boundary);
        } else if (v) {
            flatten(*v, out, boundary);
        } else {
            std::vector<double> d, o;
            flatten(*st->second.diag, d, boundary);
            flatten(*st->second.off, o, boundary);
            const std::size_t n = d.size() / 3;
            out.resize(6 * n);
            for (std::size_t i = 0; i < n; ++i) {
                const double c[6] = {d[3 * i], o[3 * i], o[3 * i + 1], d[3 * i + 1], o[3 * i + 2], d[3 * i + 2]};
                std::copy(c, c + 6, out.begin() + static_cast<std::ptrdiff_t>(6 * i));
            }
        }
    };
    std::size_t row = static_cast<std::size_t>(nSnap_);
    auto put = [&](const std::vector<double>& vals, std::size_t from, std::size_t n) {
        for (int d = 0; d < nc; ++d)
            for (std::size_t i = 0; i < n; ++i)
                z_[row++] = vals[(from + i) * static_cast<std::size_t>(nc) + static_cast<std::size_t>(d)];
    };
    const fv::FvContext& ctx = host_.context();
    const std::size_t nInt = static_cast<std::size_t>(ctx.mesh().nInternalFaces());
    if (patches_.empty()) {
        load(in, false);
        put(in, 0, in.size() / static_cast<std::size_t>(nc));
    } else {
        load(bnd, true);
        for (label p : patches_) {
            const Patch& pp = ctx.patches()[static_cast<std::size_t>(p)];
            if (pp.size > 0) put(bnd, static_cast<std::size_t>(pp.start) - nInt, static_cast<std::size_t>(pp.size));
        }
    }
}

void Dmd::execute() {
    std::ostream& log = host_.log();
    if (log_) log << "DMD " << name_ << " execute:\n";
    snapshot();
    if (step_ == 1) modelInitialise(z_);
    if (step_ > 1) modelUpdate(z_);
    ++step_;
    if (log_) log << "\tExecution index = " << step_ << " for field: " << fieldName_ << "\n";
}

void Dmd::write() {
    if (host_.postProcessing()) return;
    end();
}

void Dmd::end() {
    if (step_ == 0) return;
    std::ostream& log = host_.log();
    if (log_) log << "DMD " << name_ << " write:\n";
    if (step_ < 2) {
        warn("DMD needs at least three snapshots to produce output\n    Only " + std::to_string(step_ + 1) +
             " snapshots are available\n    Skipping DMD output calculation and write");
        return;
    }
    z_.clear();
    fit();
    step_ = 0;
}

double Dmd::L2norm(const std::vector<double>& z) const {
    double r = 0;
    for (double x : z) r += x * x;
    if (parallel::nRanks() > 1) r = double(parallel::sum(static_cast<scalar>(r)));
    return std::max(dmd::kSmall, std::sqrt(r));
}

bool Dmd::modelInitialise(const std::vector<double>& z) {
    const double norm = L2norm(z);
    if (!(std::abs(norm) > 0)) return false;
    const long nSnap = static_cast<long>(z.size()) / 2;
    timeName0_ = host_.fileStartTimeName();
    if (nSnap == 0) empty_ = true;
    // snapshot0: written, and kept as it reads back.
    const io::WriteOptions opts = host_.caseRef().control().writeOptions();
    snapshot0_.assign(z.begin(), z.begin() + nSnap);
    if (!opts.binary)
        for (double& x : snapshot0_) {
            std::string t;
            io::appendScalar(t, x, opts.precision);
            x = std::strtod(t.c_str(), nullptr);
        }
    {
        const std::string obj = "snapshot0_" + name_ + "_" + fieldName_;
        const std::filesystem::path dir =
            std::filesystem::path(host_.caseRef().dataDir()) / timeName0_ / host_.regionName();
        std::filesystem::create_directories(dir);
        const std::string region = host_.regionName();
        std::string s =
            io::fileHeader("scalarField", region.empty() ? timeName0_ : timeName0_ + "/" + region, obj, opts);
        if (opts.binary) {
            io::appendScalarList(s, z.data(), static_cast<std::size_t>(nSnap), 1, opts);
        } else {
            // v2412 IOField<scalar> layout: N{v} for equal values, N(...)
            // inline up to 10 values, else the long form after a blank line.
            const std::size_t n = static_cast<std::size_t>(nSnap);
            auto num = [&](double x) {
                std::string t;
                io::appendScalar(t, x, opts.precision);
                return t;
            };
            const bool uniform =
                n > 1 && std::all_of(z.begin(), z.begin() + nSnap, [&](double x) { return x == z[0]; });
            if (uniform) {
                s += std::to_string(n) + "{" + num(z[0]) + "}";
            } else if (n <= 10) {
                s += std::to_string(n) + "(";
                for (std::size_t i = 0; i < n; ++i) s += (i ? " " : "") + num(z[i]);
                s += ")";
            } else {
                s += "\n" + std::to_string(n) + "\n(\n";
                for (std::size_t i = 0; i < n; ++i) s += num(z[i]) + "\n";
                s += ")\n";
            }
        }
        s += io::fileFooter();
        io::writeFileContents((dir / obj).string(), s, opts.compress);
    }
    Q_ = RMat(static_cast<long>(z.size()), 1);
    for (std::size_t i = 0; i < z.size(); ++i) Q_.v[i] = z[i] / norm;
    G_ = RMat(1, 1);
    G_(0, 0) = norm * norm;
    ++mstep_;
    return true;
}

void Dmd::modelUpdate(const std::vector<double>& z) {
    std::ostream& log = host_.log();
    const long m = Q_.m;
    {
        // Classical Gram-Schmidt against Q.
        std::vector<double> ez = z, dz(static_cast<std::size_t>(Q_.n));
        for (long it = 0; it < nGramSchmidt_; ++it) {
            std::fill(dz.begin(), dz.end(), 0.0);
            for (long i = 0; i < m; ++i)
                for (long j = 0; j < Q_.n; ++j)
                    dz[static_cast<std::size_t>(j)] += Q_(i, j) * ez[static_cast<std::size_t>(i)];
            dz = treeSum(dz);
            for (long i = 0; i < m; ++i) {
                double t = 0;
                for (long j = 0; j < Q_.n; ++j) t += Q_(i, j) * dz[static_cast<std::size_t>(j)];
                ez[static_cast<std::size_t>(i)] -= t;
            }
        }
        const double ezNorm = L2norm(ez), zNorm = L2norm(z);
        if (ezNorm / zNorm > minBasis_) {
            log << "\tExpanding orthonormal basis for field: " << fieldName_ << "\n";
            Q_.resize(m, Q_.n + 1);
            for (long i = 0; i < m; ++i) Q_(i, Q_.n - 1) = ez[static_cast<std::size_t>(i)] / ezNorm;
            G_.resize(G_.m + 1, G_.m + 1);
        }
    }
    // G += (Q^T z)(Q^T z)^T
    std::vector<double> zt(static_cast<std::size_t>(Q_.n), 0.0);
    for (long i = 0; i < m; ++i)
        for (long j = 0; j < Q_.n; ++j) zt[static_cast<std::size_t>(j)] += Q_(i, j) * z[static_cast<std::size_t>(i)];
    zt = treeSum(zt);
    for (long i = 0; i < G_.m; ++i)
        for (long j = 0; j < G_.n; ++j) G_(i, j) += zt[static_cast<std::size_t>(i)] * zt[static_cast<std::size_t>(j)];
    if (Q_.n >= maxRank_) compress();
    ++mstep_;
}

void Dmd::compress() {
    host_.log() << "\tCompressing orthonormal basis for field: " << fieldName_ << "\n";
    const dmd::Eigen E(G_, true);
    const RMat& V = E.vectors();
    std::vector<double> ev = E.re();
    std::vector<long> perm(ev.size());
    std::iota(perm.begin(), perm.end(), 0L);
    std::sort(perm.begin(), perm.end(),
              [&](long i, long j) { return ev[static_cast<std::size_t>(i)] > ev[static_cast<std::size_t>(j)]; });
    {
        // DiagonalMatrix::applyPermutation (cycle swaps).
        std::vector<bool> pass(perm.size(), false);
        for (std::size_t i = 0; i < perm.size(); ++i) {
            if (pass[i]) continue;
            pass[i] = true;
            std::size_t prev = i, j = static_cast<std::size_t>(perm[i]);
            while (i != j) {
                std::swap(ev[prev], ev[j]);
                pass[j] = true;
                prev = j;
                j = static_cast<std::size_t>(perm[j]);
            }
        }
    }
    ev.resize(ev.size() - 1);
    G_ = RMat(maxRank_, maxRank_);
    for (long i = 0; i < maxRank_; ++i)
        G_(i, i) = i < static_cast<long>(ev.size()) ? ev[static_cast<std::size_t>(i)] : 0.0;
    RMat q(Q_.n, maxRank_);
    for (long i = 0; i < maxRank_; ++i)
        for (long r = 0; r < Q_.n; ++r) q(r, i) = V(r, perm[static_cast<std::size_t>(i)]);
    Q_ = dmd::mul(Q_, q);
}

RMat Dmd::reducedKoopmanOperator() {
    std::ostream& log = host_.log();
    auto w = [&](const char* t) { warn(t); };
    log << "\tComputing Atilde\n\tComputing local Rx\n";
    RMat Rx = dmd::QR<double>(Qupper_, false, false, false).R();
    Rx.round();
    if (parallel::nRanks() > 1) {
        // Parallel direct TSQR. Every processor gathers all the R's and
        // repeats the master's operations.
        const long nc = Rx.n;
        const std::vector<double> all = parallel::allGathervOf(Rx.v);
        const std::vector<long long> rows = parallel::allGather(static_cast<long long>(Rx.m));
        std::vector<std::size_t> off(rows.size() + 1, 0);
        for (std::size_t r = 0; r < rows.size(); ++r) off[r + 1] = off[r] + static_cast<std::size_t>(rows[r] * nc);
        auto rOf = [&](std::size_t r) {
            RMat m(static_cast<long>(rows[r]), nc);
            std::copy(all.begin() + static_cast<std::ptrdiff_t>(off[r]),
                      all.begin() + static_cast<std::ptrdiff_t>(off[r + 1]), m.v.begin());
            return m;
        };
        auto stack = [&](RMat& a, const RMat& b) {
            if (b.size() == 0) return;
            const long m0 = a.m;
            a.resize(a.m + b.m, a.n);
            std::copy(b.v.begin(), b.v.end(), a.v.begin() + m0 * a.n);
        };
        auto qr = [](const RMat& a) {
            RMat r = dmd::QR<double>(a, false, false, false).R();
            r.round();
            return r;
        };
        const std::size_t np = rows.size(), agg = static_cast<std::size_t>(nAgglomerationProcs_);
        RMat top;
        for (std::size_t sm = 0; sm < np; sm += agg) {
            RMat r = rOf(sm);
            for (std::size_t q = sm + 1; q < std::min(sm + agg, np); ++q) stack(r, rOf(q));
            r = qr(r);
            if (sm == 0)
                top = std::move(r);
            else
                stack(top, r);
        }
        log << "\tComputing TSQR\n";
        Rx = qr(top);
    }
    log << "\tComputing RxInv\n";
    RxInv_ = dmd::pinv(Rx, w);
    log << "\tComputing A1\n";
    const RMat A1 = dmd::mul(RxInv_, dmd::pinv(dmd::mul(Rx, dmd::mult(G_, Rx)), w));
    log << "\tComputing A2\n";
    RMat A2 = dmd::tmul(Qupper_, Qlower_);
    A2.v = treeSum(A2.v);
    Qlower_.clear();
    log << "\tComputing A3\n";
    RMat A3 = dmd::tmul(Qupper_, Qupper_);
    A3.v = treeSum(A3.v);
    log << "\tComputing Atilde\n";
    return dmd::tmul(RxInv_, dmd::mul(dmd::mul(A2, dmd::mul(G_, A3)), A1));
}

bool Dmd::eigendecomposition(const RMat& Atilde) {
    std::ostream& log = host_.log();
    log << "\tComputing eigendecomposition\n";
    const dmd::Eigen E(Atilde, dmd::Eigen::isSymmetric(Atilde));
    evals_.resize(E.re().size());
    evecs_ = E.complexVectors();
    for (std::size_t i = 0; i < evals_.size(); ++i) evals_[i] = Cplx(E.re()[i], E.im()[i]);
    log << "\tFiltering eigenvalues\n";
    std::vector<Cplx> cp;
    for (const Cplx& x : evals_)
        if (dmd::mag(x) > minEval_) cp.push_back(x);
    if (cp.empty()) {
        warn(
            "No eigenvalue with mag(eigenvalue) larger than minEval was found.\n    Skipping further dynamics/mode "
            "computations.");
        return false;
    }
    evals_ = cp;
    return true;
}

void Dmd::frequencies() {
    std::ostream& log = host_.log();
    log << "\tComputing frequencies\n";
    freqs_.resize(evals_.size());
    for (std::size_t i = 0; i < evals_.size(); ++i)
        freqs_[i] = dmd::clog(dmd::cmax(evals_[i], Cplx(dmd::kSmall))).imag() / (kTwoPi * dt_);
    log << "\tComputing frequency indices\n";
    freqsi_.clear();
    for (std::size_t i = 0; i < freqs_.size(); ++i)
        if (double(fMin_) <= freqs_[i] && freqs_[i] < double(fMax_)) freqsi_.push_back(static_cast<long>(i));
}

void Dmd::amplitudes() {
    const long sz1 = Qupper_.n;
    std::vector<double> tmp(static_cast<std::size_t>(sz1), 0.0), R(static_cast<std::size_t>(sz1), 0.0);
    for (std::size_t i = 0; i < snapshot0_.size(); ++i)
        for (long j = 0; j < sz1; ++j)
            tmp[static_cast<std::size_t>(j)] += Qupper_(static_cast<long>(i), j) * snapshot0_[i];
    for (long i = 0; i < sz1; ++i)
        for (long j = 0; j < sz1; ++j)
            R[static_cast<std::size_t>(j)] += RxInv_(i, j) * tmp[static_cast<std::size_t>(i)];
    R = treeSum(R);
    host_.log() << "\tComputing amplitudes\n";
    // (v2412 resizes the empty amplitude list and adds into the new
    // elements: taken as zero-initialised.)
    amps_.assign(R.size(), Cplx(0));
    const CMat pE = dmd::pinv(evecs_, [&](const char* t) { warn(t); });
    for (std::size_t i = 0; i < amps_.size(); ++i)
        for (std::size_t j = 0; j < R.size(); ++j) amps_[i] += pE(static_cast<long>(i), static_cast<long>(j)) * R[j];
}

double Dmd::sorter(const std::vector<double>& w, const Cplx& amp, const Cplx& eval) const {
    const double me = dmd::mag(eval);
    if (!(me < dmd::kGreat && me > dmd::kVSmall)) {
        host_.log() << "    Returning zero magnitude for mag(eigenvalue) = " << me << "\n";
        return 0;
    }
    if (me * double(mstep_) > sortLimiter_) {
        host_.log() << "    Returning zero magnitude for mag(eigenvalue) = " << me << " current index = " << mstep_
                    << " sortLimiter = " << sortLimiter_ << "\n";
        return 0;
    }
    const double modeNorm = 1;
    double m = 0;
    for (long j = 0; j < mstep_; ++j)
        m += w[static_cast<std::size_t>(j)] * modeNorm * dmd::mag(amp * dmd::cpow(eval, static_cast<int>(j + 1)));
    return m;
}

void Dmd::magnitudes() {
    std::ostream& log = host_.log();
    log << "\tComputing magnitudes\n\tSorting modes with ";
    mags_.assign(amps_.size(), 0.0);
    if (sorter_ == Sorter::firstSnapshot) {
        log << "method of first snapshot\n";
        for (std::size_t i = 0; i < amps_.size(); ++i) mags_[i] = dmd::mag(amps_[i]);
    } else {
        std::vector<double> w(static_cast<std::size_t>(mstep_));
        if (sorter_ == Sorter::kiewat) {
            log << "modified weighted amplitude scaling method\n";
            const double pr = 1;
            const double n = double(mstep_);
            for (long j = 0; j < mstep_; ++j)
                w[static_cast<std::size_t>(j)] = std::sin(kTwoPi / n * (double(j + 1) - 1 - 0.25 * n)) * pr + pr;
        } else {
            log << "weighted amplitude scaling method\n";
            std::fill(w.begin(), w.end(), 1.0);
        }
        // (With eigenvalues dropped below minEVal, v2412 pairs the last
        // amplitudes with values past the end of its eigenvalue list; their
        // magnitudes are never used: only the kept eigenvalues have
        // frequencies.)
        for (std::size_t i = 0; i < mags_.size() && i < evals_.size(); ++i) mags_[i] = sorter(w, amps_[i], evals_[i]);
    }
    log << "\tComputing magnitude indices\n";
    magsi_ = freqsi_;
    std::sort(magsi_.begin(), magsi_.end(), [&](long a, long b) {
        return !(mags_[static_cast<std::size_t>(a)] < mags_[static_cast<std::size_t>(b)]);
    });
}

void Dmd::modes() {
    host_.log() << "\tComputing modes\n";
    if (static_cast<long>(magsi_.size()) > nModes_) magsi_.resize(static_cast<std::size_t>(nModes_));
    const RMat prim = dmd::mul(Qupper_, RxInv_);
    Qupper_.clear();
    RxInv_.clear();
    const PolyMesh& pm = host_.polyMesh();
    const fv::FvContext& ctx = host_.context();
    const long nCells = ctx.mesh().nCells();
    const int nc = nComps_;
    auto modeOf = [&](long i, long magi) {
        Cplx mode(0);
        for (long j = 0; j < evecs_.m; ++j) mode += prim(i, j) * evecs_(j, magi);
        return mode;
    };
    long modei = 0;
    for (long magi : magsi_) {
        io::FieldData re, im;
        for (io::FieldData* f : {&re, &im}) {
            f->className = nc == 1 ? "volScalarField" : nc == 3 ? "volVectorField" : "volSymmTensorField";
            f->nComponents = nc;
            f->dimensions = io::DimensionSet{};
            f->internalUniform = true;
            f->internal.assign(static_cast<std::size_t>(nc), 0.0);
            for (const Patch& p : pm.patches) {
                io::PatchFieldData pd;
                pd.name = p.name;
                pd.type = fv::isConstraintPatchType(p.type) ? p.type : "fixedValue";
                pd.hasValue = !(pd.type == "empty" || pd.type == "symmetryPlane" || pd.type == "symmetry" ||
                                pd.type == "wedge" || pd.type == "cyclic");
                // (a faceless patch of a processor: an empty nonuniform list)
                pd.valueUniform = p.size > 0;
                if (pd.hasValue && p.size > 0) pd.value.assign(static_cast<std::size_t>(nc), 0.0);
                f->patches.push_back(std::move(pd));
            }
        }
        const std::string suffix = std::to_string(modei) + "_" + fieldName_ + "_" + name_;
        re.name = "modeRe_" + suffix;
        im.name = "modeIm_" + suffix;
        // Values laid out per component: cmpt d of element k at row d*n + k.
        auto setValues = [&](std::vector<double>& vr, std::vector<double>& vi, long n, long rowi) {
            vr.assign(static_cast<std::size_t>(n * nc), 0.0);
            vi.assign(static_cast<std::size_t>(n * nc), 0.0);
            for (long i = rowi; i < n * nc + rowi; ++i) {
                const Cplx mode = modeOf(i, magi);
                const long k = (i - rowi) % n, d = (i - rowi) / n;
                vr[static_cast<std::size_t>(k * nc + d)] = mode.real();
                vi[static_cast<std::size_t>(k * nc + d)] = mode.imag();
            }
        };
        if (nCells != 0 && !empty_) {
            if (patches_.empty()) {
                setValues(re.internal, im.internal, nCells, 0);
                re.internalUniform = im.internalUniform = false;
            } else {
                long rowi = 0;
                for (label p : patches_) {
                    const Patch& fp = ctx.patches()[static_cast<std::size_t>(p)];
                    const auto it = std::find_if(pm.patches.begin(), pm.patches.end(),
                                                 [&](const Patch& q) { return q.name == fp.name; });
                    const std::size_t k = static_cast<std::size_t>(it - pm.patches.begin());
                    if (!re.patches[k].hasValue) continue;
                    setValues(re.patches[k].value, im.patches[k].value, fp.size, rowi);
                    re.patches[k].valueUniform = im.patches[k].valueUniform = false;
                    rowi += long(fp.size) * nc;
                }
            }
        }
        // OpenFOAM writes a list of equal values as uniform.
        auto uniformise = [nc](std::vector<double>& v, bool& uniform) {
            if (uniform || v.size() < static_cast<std::size_t>(nc)) return;
            for (std::size_t i = static_cast<std::size_t>(nc); i < v.size(); ++i)
                if (v[i] != v[i % static_cast<std::size_t>(nc)]) return;
            if (v.empty()) return;
            v.resize(static_cast<std::size_t>(nc));
            uniform = true;
        };
        for (io::FieldData* f : {&re, &im}) {
            uniformise(f->internal, f->internalUniform);
            for (io::PatchFieldData& pd : f->patches)
                if (pd.hasValue) uniformise(pd.value, pd.valueUniform);
            writeField(*f);
        }
        ++modei;
    }
}

void Dmd::writeDynamics(const std::string& fileName) {
    host_.log() << "\tWriting objects of dynamics\n";
    DatFile& f = fileAtTime(fileName + "_" + fieldName_, host_.timeName());
    std::ostream& os = f.os();
    const std::size_t w = static_cast<std::size_t>(f.width() - 2);
    auto padded = [](std::string s, std::size_t n) {
        if (s.size() < n) s.append(n - s.size(), ' ');
        return s;
    };
    os << "# " << padded("DMD output", w) << "\n";
    os << "# " << padded("Frequency", w);
    for (const char* c :
         {"Magnitude", "Amplitude (real)", "Amplitude (imag)", "Eigenvalue (real)", "Eigenvalue (imag)"})
        os << "\t" << padded(c, w + 2);
    os << "\n";
    for (std::size_t i = 0; i < freqs_.size(); ++i)
        os << f.fmt(freqs_[i]) << "\t" << f.fmt(mags_[i]) << "\t" << f.fmt(amps_[i].real()) << "\t"
           << f.fmt(amps_[i].imag()) << "\t" << f.fmt(evals_[i].real()) << "\t" << f.fmt(evals_[i].imag()) << "\n";
    os.flush();
    host_.log() << "\tEnds output processing for field: " << fieldName_ << "\n";
}

void Dmd::filter() {
    host_.log() << "\tFiltering objects of dynamics\n";
    auto pick = [&](auto& lst) {
        std::remove_reference_t<decltype(lst)> out;
        for (long i : magsi_) out.push_back(lst[static_cast<std::size_t>(i)]);
        lst = std::move(out);
    };
    pick(evals_);
    pick(freqs_);
    pick(amps_);
    pick(mags_);
    CMat e(evecs_.m, static_cast<long>(magsi_.size()));
    for (std::size_t c = 0; c < magsi_.size(); ++c)
        for (long r = 0; r < evecs_.m; ++r) e(r, static_cast<long>(c)) = evecs_(r, magsi_[c]);
    evecs_ = std::move(e);
    if (static_cast<long>(freqs_.size()) > nModes_) {
        const std::size_t n = static_cast<std::size_t>(nModes_);
        evals_.resize(n);
        evecs_.resize(evecs_.m, nModes_);
        freqs_.resize(n);
        amps_.resize(n);
        mags_.resize(n);
    }
}

void Dmd::fit() {
    const long nSnap = Q_.m / 2;
    Qupper_ = Q_.sub(0, 0, std::max(nSnap, 1L));
    Qlower_ = Q_.sub(nSnap, 0, std::max(nSnap, 1L));
    Q_.clear();
    {
        RMat Atilde = reducedKoopmanOperator();
        G_.clear();
        if (!eigendecomposition(Atilde)) return;
    }
    frequencies();
    amplitudes();
    magnitudes();
    modes();
    if (parallel::master() && writeToFile_) {
        writeDynamics("dynamics");
        filter();
        writeDynamics("filtered_dynamics");
    }
    mstep_ = 0;
}

}  // namespace

std::unique_ptr<FunctionObject> newDmd(Host& host, std::string name, const io::Dictionary& dict) {
    return std::make_unique<Dmd>(host, std::move(name), dict);
}

}  // namespace vela::functionObjects
