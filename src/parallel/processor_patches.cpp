// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/env.hpp"
#include "vela/parallel/processor_patches.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

namespace {

// Message tags: base + kTagStride * ProcessorPatch::tag.
constexpr int kHaloTag = 4101;
constexpr int kSetupTag = 4102;
constexpr int kTagStride = 4;

template <class T>
std::vector<T> exchangeFaces(const std::vector<ProcessorPatch>& patches, const std::vector<T>& values) {
    std::vector<T> out(values.size());
    Exchange ex;
    for (const auto& p : patches) {
        if (p.size == 0) continue;
        ex.receive(p.neighbProcNo, kSetupTag + kTagStride * p.tag, out.data() + p.ghostStart,
                   sizeof(T) * static_cast<std::size_t>(p.size));
    }
    for (const auto& p : patches) {
        if (p.size == 0) continue;
        ex.send(p.neighbProcNo, kSetupTag + kTagStride * p.tag, values.data() + p.ghostStart,
                sizeof(T) * static_cast<std::size_t>(p.size));
    }
    ex.waitAll();
    return out;
}

Tensor identity() { return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1); }

scalar maxAbsDiff(const Tensor& a, const Tensor& b) {
    scalar m = 0;
    for (int i = 0; i < 9; ++i) m = std::max(m, std::abs(a[i] - b[i]));
    return m;
}

// Rotation taking each processorCyclic's neighbour side onto this side
// (identity for plain processor patches and translations), one per patch,
// from the face normals of the two sides (coupledPolyPatch::
// calcTransformTensors, as for an in-process cyclic). `nf` and `nn` are the
// own and the neighbour's unit normals per slot.
std::vector<std::pair<bool, Tensor>> patchRotations(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches,
                                                    const std::vector<Vec3>& nf, const std::vector<Vec3>& nn) {
    std::vector<std::pair<bool, Tensor>> out(patches.size(), {false, identity()});
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const ProcessorPatch& p = patches[i];
        if (p.tag == 0 || p.size == 0) continue;
        const std::size_t s0 = static_cast<std::size_t>(p.ghostStart);
        const Tensor R0 = rotationOnto(-nn[s0], nf[s0]);
        for (label k = 1; k < p.size; ++k) {
            const std::size_t s = s0 + static_cast<std::size_t>(k);
            if (maxAbsDiff(rotationOnto(-nn[s], nf[s]), R0) > 1e-6) {
                io::refuse("cyclicNonuniformTransform",
                           "patch " + mesh.patches[p.patchi].name +
                               ": the faces of this cyclic need different rotations; give transform "
                               "rotational with rotationAxis/rotationCentre, or translational");
            }
        }
        if (maxAbsDiff(R0, identity()) >= 1e-10) out[i] = {true, R0};
    }
    return out;
}

// Gathers the words of the face cells' values into the send buffer.
void packKernel(label nWords, int wordsPerCell, const label* faceCells, const std::uint32_t* x, std::uint32_t* send) {
    parallel_for(
        nWords, VELA_LAMBDA(label i) {
            const label slot = i / wordsPerCell;
            const label w = i - slot * wordsPerCell;
            send[i] = x[static_cast<std::size_t>(faceCells[slot]) * wordsPerCell + w];
        });
}

void copyWordsKernel(label nWords, const std::uint32_t* from, std::uint32_t* to) {
    parallel_for(nWords, VELA_LAMBDA(label i) { to[i] = from[i]; });
}

}  // namespace

std::vector<ProcessorPatch> processorPatches(const PolyMesh& mesh, const io::MeshExtras& extras) {
    std::vector<ProcessorPatch> out;
    std::set<std::pair<int, int>> neighbours;
    label ghost = 0;
    auto findPatch = [&](const std::string& name) -> label {
        for (std::size_t j = 0; j < mesh.patches.size(); ++j)
            if (mesh.patches[j].name == name) return static_cast<label>(j);
        return -1;
    };
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "processor" && p.type != "processorCyclic") continue;
        const io::Dictionary& d = extras.patches.at(i).dict;
        ProcessorPatch pp;
        pp.patchi = static_cast<label>(i);
        if (p.type == "processorCyclic") {
            const std::string refer = d.get<std::string>("referPatch");
            const label r = findPatch(refer);
            if (r < 0 || mesh.patches[r].type != "cyclic") {
                throw std::runtime_error("patch " + p.name + ": referPatch '" + refer + "' is not a cyclic patch");
            }
            const label n = findPatch(mesh.patches[r].coupling.neighbourPatch);
            if (n < 0) throw std::runtime_error("patch " + refer + ": neighbourPatch not found");
            pp.tag = 1 + static_cast<int>(std::min(r, n));
            pp.referPatch = r;
        }
        pp.neighbProcNo = static_cast<int>(d.get<label>("neighbProcNo"));
        const int my = static_cast<int>(d.get<label>("myProcNo"));
        if (active() && my != myRank()) {
            throw std::runtime_error("patch " + p.name + ": myProcNo " + std::to_string(my) + " read by processor " +
                                     std::to_string(myRank()));
        }
        if (!neighbours.insert({pp.neighbProcNo, pp.tag}).second) {
            throw std::runtime_error("patch " + p.name + ": more than one processor patch to processor " +
                                     std::to_string(pp.neighbProcNo) + " for the same coupling");
        }
        pp.start = p.start;
        pp.size = p.size;
        pp.ghostStart = ghost;
        ghost += p.size;
        out.push_back(pp);
    }
    return out;
}

bool rotationalProcessorCyclics(const std::vector<ProcessorPatch>& patches, const MeshGeometry& geometry) {
    std::vector<const ProcessorPatch*> cyc;
    for (const ProcessorPatch& pp : patches)
        if (pp.tag != 0 && pp.size > 0) cyc.push_back(&pp);
    std::vector<Vec3> mine(cyc.size()), theirs(cyc.size());
    if (active()) {
        Exchange ex;
        for (std::size_t i = 0; i < cyc.size(); ++i) {
            const Vec3& S = geometry.faceAreas[static_cast<std::size_t>(cyc[i]->start)];
            mine[i] = S / mag(S);
            ex.receive(cyc[i]->neighbProcNo, 7581 + cyc[i]->tag, &theirs[i], sizeof(Vec3));
        }
        for (std::size_t i = 0; i < cyc.size(); ++i) ex.send(cyc[i]->neighbProcNo, 7581 + cyc[i]->tag, &mine[i], sizeof(Vec3));
        ex.waitAll();
    }
    bool rotational = false;
    for (std::size_t i = 0; i < cyc.size(); ++i) rotational = rotational || mag(mine[i] + theirs[i]) > scalar(1e-6);
    return any(rotational);
}

std::vector<label> exchangeFaceLabels(const std::vector<ProcessorPatch>& patches, const std::vector<label>& v) {
    return exchangeFaces(patches, v);
}

std::vector<Vec3> exchangeFaceVectors(const std::vector<ProcessorPatch>& patches, const std::vector<Vec3>& v) {
    return exchangeFaces(patches, v);
}

std::vector<Vec3> neighbourCellCentres(const PolyMesh& mesh, const MeshGeometry& g,
                                       const std::vector<ProcessorPatch>& patches) {
    label n = 0;
    for (const auto& p : patches) n += p.size;
    // Send each face's (cell centre - face centre); add the received one to
    // the own face centre.
    std::vector<Vec3> delta(static_cast<std::size_t>(n));
    for (const auto& p : patches) {
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            delta[static_cast<std::size_t>(p.ghostStart + k)] = g.cellCentres[mesh.owner[f]] - g.faceCentres[f];
        }
    }
    const std::vector<Vec3> nbr = exchangeFaces(patches, delta);
    std::vector<Vec3> nf(static_cast<std::size_t>(n));
    for (const auto& p : patches)
        for (label k = 0; k < p.size; ++k)
            nf[static_cast<std::size_t>(p.ghostStart + k)] = g.faceAreas[p.start + k] / mag(g.faceAreas[p.start + k]);
    const auto rot = patchRotations(mesh, patches, nf, exchangeFaces(patches, nf));
    std::vector<Vec3> out(static_cast<std::size_t>(n));
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const ProcessorPatch& p = patches[i];
        for (label k = 0; k < p.size; ++k) {
            const std::size_t s = static_cast<std::size_t>(p.ghostStart + k);
            out[s] = g.faceCentres[p.start + k] + (rot[i].first ? dot(rot[i].second, nbr[s]) : nbr[s]);
        }
    }
    return out;
}

std::vector<label> processorFaceCells(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches) {
    std::vector<label> fc;
    for (const auto& p : patches) {
        for (label k = 0; k < p.size; ++k) fc.push_back(mesh.owner[p.start + k]);
    }
    return fc;
}

label addProcessorCouplings(Couplings& cp, const PolyMesh& mesh, const MeshGeometry& g,
                            const std::vector<ProcessorPatch>& patches) {
    const label offset = cp.nGhosts;
    if (cp.patchGhostStart.empty()) cp.patchGhostStart.assign(mesh.patches.size(), -1);
    if (cp.donorOffsets.empty()) cp.donorOffsets.push_back(0);
    label n = 0;
    for (const auto& p : patches) n += p.size;
    std::vector<Vec3> nf(static_cast<std::size_t>(n)), d(static_cast<std::size_t>(n));
    for (const auto& p : patches) {
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const std::size_t s = static_cast<std::size_t>(p.ghostStart + k);
            nf[s] = g.faceAreas[f] / mag(g.faceAreas[f]);
            d[s] = g.faceCentres[f] - g.cellCentres[mesh.owner[f]];  // coupledFvPatch::delta
        }
    }
    const std::vector<Vec3> nn = exchangeFaces(patches, nf);
    const std::vector<Vec3> dn = exchangeFaces(patches, d);
    // processorCyclic: the neighbour's geometry rotated onto this side.
    const auto rot = patchRotations(mesh, patches, nf, nn);
    std::vector<label> tIndex(patches.size(), -1);
    for (std::size_t i = 0; i < patches.size(); ++i) {
        if (!rot[i].first) continue;
        tIndex[i] = static_cast<label>(cp.transforms.size());
        cp.transforms.push_back(rot[i].second);
    }
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const ProcessorPatch& p = patches[i];
        if (cp.patchGhostStart.at(p.patchi) >= 0) throw std::logic_error("processor patch coupled twice");
        cp.patchGhostStart[p.patchi] = offset + p.ghostStart;
        if (cp.patchNeighbProc.empty()) cp.patchNeighbProc.assign(mesh.patches.size(), -1);
        cp.patchNeighbProc[p.patchi] = p.neighbProcNo;
        if (cp.patchProcTag.empty()) cp.patchProcTag.assign(mesh.patches.size(), 0);
        cp.patchProcTag[p.patchi] = p.tag;
        for (label k = 0; k < p.size; ++k) {
            const std::size_t s = static_cast<std::size_t>(p.ghostStart + k);
            // processorFvPatch::makeWeights and ::delta (the neighbour's
            // normal points the other way, as for cyclic patches).
            const scalar di = dot(nf[s], d[s]), dni = dot(nn[s], dn[s]);
            cp.weight.push_back(dni / (di + dni));
            cp.delta.push_back(rot[i].first ? d[s] - dot(rot[i].second, dn[s]) : d[s] - dn[s]);
            cp.ghostFace.push_back(p.start + k);
            cp.ghostTransform.push_back(tIndex[i]);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
        }
    }
    // Rotated couplings make vector equations solve one component at a
    // time; every process has to take that path (collective solves), so a
    // process without rotated ghosts still gets a (unused) transform.
    if (parallel::any(!cp.transforms.empty()) && cp.transforms.empty()) cp.transforms.push_back(identity());
    return offset;
}

// ---- halo ------------------------------------------------------------------------------------

ProcessorHalo::ProcessorHalo(std::vector<ProcessorPatch> patches, const std::vector<label>& faceCells, label nCells)
    : patches_(std::move(patches)), nCells_(nCells) {
    for (const auto& p : patches_) nGhosts_ += p.size;
    if (static_cast<label>(faceCells.size()) != nGhosts_)
        throw std::logic_error("ProcessorHalo: one face cell per processor face expected");
    hostFaceCells_ = faceCells;
    faceCells_.assign(faceCells);
    // Send buffer for the largest cell type (a tensor), allocated now: the
    // first exchange of a coarse level may happen while a graph records.
    if (deviceComm() && nGhosts_ > 0) sendDevice_ = Array<unsigned char>(nGhosts_ * label(9 * sizeof(scalar)));
    // NCCL matches the messages between two processes in the order they are
    // posted (it has no tags): post them by neighbour, then by coupling tag,
    // which both sides of every pair of patches agree on.
    for (std::size_t i = 0; i < patches_.size(); ++i) {
        if (patches_[i].size > 0) deviceOrder_.push_back(i);
    }
    std::stable_sort(deviceOrder_.begin(), deviceOrder_.end(), [this](std::size_t a, std::size_t b) {
        const ProcessorPatch &pa = patches_[a], &pb = patches_[b];
        return pa.neighbProcNo != pb.neighbProcNo ? pa.neighbProcNo < pb.neighbProcNo : pa.tag < pb.tag;
    });
}

std::shared_ptr<const ProcessorHalo> ProcessorHalo::faceSlots() const {
    std::vector<label> fc(static_cast<std::size_t>(nGhosts_));
    for (label s = 0; s < nGhosts_; ++s) fc[static_cast<std::size_t>(s)] = s;
    return std::make_shared<const ProcessorHalo>(patches_, fc, nGhosts_);
}

std::shared_ptr<const ProcessorHalo> ProcessorHalo::coarsened(const std::vector<label>& agg, label nCoarse) const {
    std::vector<label> fc(hostFaceCells_.size());
    for (std::size_t s = 0; s < fc.size(); ++s) fc[s] = agg.at(static_cast<std::size_t>(hostFaceCells_[s]));
    return std::make_shared<const ProcessorHalo>(patches_, fc, nCoarse);
}

ProcessorHalo::~ProcessorHalo() = default;

void ProcessorHalo::updateBytes(const void* x, std::size_t bytesPerCell, unsigned char* ghosts) const {
    startBytes(x, bytesPerCell, ghosts);
    finish();
}

// Without CUDA-aware MPI the face values are staged in pinned host memory,
// which kernels read and write directly (unified addressing): the pack
// kernel writes the send buffer and an unpack kernel reads the receive
// buffer, so an exchange costs one device synchronisation and no
// cudaMemcpy. VELA_HALO_ZERO_COPY=0 stages with copies instead.
static bool zeroCopyStaging() {
    static const bool on = [] {
        return env::flag("VELA_HALO_ZERO_COPY", true);
    }();
    return on;
}

#if defined(VELA_ENABLE_CUDA)
namespace {
// Side stream and events of the overlapped device exchanges (one exchange
// in flight at a time, as with MPI).
struct Side {
    cudaStream_t stream = nullptr;
    cudaEvent_t packed = nullptr, done = nullptr;
};
Side& side() {
    static Side s = [] {
        Side q;
        VELA_CUDA_CHECK(cudaStreamCreateWithFlags(&q.stream, cudaStreamNonBlocking));
        VELA_CUDA_CHECK(cudaEventCreateWithFlags(&q.packed, cudaEventDisableTiming));
        VELA_CUDA_CHECK(cudaEventCreateWithFlags(&q.done, cudaEventDisableTiming));
        return q;
    }();
    return s;
}
// VELA_HALO_OVERLAP=0 queues device exchanges on the current stream.
bool overlapStreams() {
    static const bool on = [] {
        return env::flag("VELA_HALO_OVERLAP", true);
    }();
    return on;
}
}  // namespace
#endif

void ProcessorHalo::startBytes(const void* x, std::size_t bytesPerCell, unsigned char* ghosts) const {
    if (pending_ || joinPending_) throw std::logic_error("ProcessorHalo: an exchange is already in flight");
    if (nGhosts_ == 0 && patches_.empty()) return;
    if (bytesPerCell % 4 != 0) throw std::logic_error("ProcessorHalo: cell values must be whole 32-bit words");
    const int wpc = static_cast<int>(bytesPerCell / 4);
    const std::size_t bytes = static_cast<std::size_t>(nGhosts_) * bytesPerCell;
    if (deviceComm()) {
        // GPU to GPU through NCCL, queued on the current stream: the pack
        // kernel, the grouped sends and receives (straight into the ghost
        // slots), and whatever reads the ghosts next run in stream order,
        // so nothing waits for the host and finish() has nothing to do.
        if (static_cast<std::size_t>(sendDevice_.size()) < bytes) {
            if (detail::capturing()) throw std::logic_error("ProcessorHalo: buffer grown while recording a graph");
            sendDevice_ = Array<unsigned char>(static_cast<label>(bytes));
        }
        if (nGhosts_ > 0) {
            packKernel(nGhosts_ * wpc, wpc, faceCells_.data(), static_cast<const std::uint32_t*>(x),
                       reinterpret_cast<std::uint32_t*>(sendDevice_.data()));
        }
        ++execCounters().haloExchanges;
        std::vector<DeviceTransfer> t;
        t.reserve(2 * deviceOrder_.size());
        for (const std::size_t i : deviceOrder_) {
            const ProcessorPatch& p = patches_[i];
            const std::size_t off = static_cast<std::size_t>(p.ghostStart) * bytesPerCell;
            const std::size_t n = static_cast<std::size_t>(p.size) * bytesPerCell;
            t.push_back({p.neighbProcNo, false, ghosts + off, n});
            t.push_back({p.neighbProcNo, true, sendDevice_.data() + off, n});
        }
#if defined(VELA_ENABLE_CUDA)
        // The exchange runs on a side stream, forked after the pack kernel
        // and joined in finish(), so that work queued in between (the rows
        // that read no ghost) overlaps it. Recorded graphs get the same
        // fork and join.
        if (overlapStreams()) {
            Side& sd = side();
            detail::flushDeferredLaunches();  // the pack kernel is launched before the fork
            VELA_CUDA_CHECK(cudaEventRecord(sd.packed, detail::currentStream()));
            VELA_CUDA_CHECK(cudaStreamWaitEvent(sd.stream, sd.packed, 0));
            deviceExchangeOn(t, sd.stream);
            VELA_CUDA_CHECK(cudaEventRecord(sd.done, sd.stream));
            joinPending_ = true;
            return;
        }
#endif
        deviceExchange(t);
        return;
    }
    // (MPI may touch the buffers until finish(): VELA_DEVICE_CHECK stages them.)
    const bool direct = cudaAware() || (std::string(mem::backendName()) == "cpu" && !mem::deviceCheckOn);
    const bool zeroCopy = !direct && zeroCopyStaging();

    const unsigned char* send = nullptr;
    unsigned char* recv = ghosts;
    if (zeroCopy) {
        send = sendHost_.reserve(bytes);
        recv = recvHost_.reserve(bytes);
        if (nGhosts_ > 0) {
            packKernel(nGhosts_ * wpc, wpc, faceCells_.data(), static_cast<const std::uint32_t*>(x),
                       reinterpret_cast<std::uint32_t*>(sendHost_.p));
        }
        // The pack kernel has written the send buffer, and the previous
        // exchange's unpack kernel has read the receive buffer.
        mem::synchronize();
    } else {
        if (static_cast<std::size_t>(sendDevice_.size()) < bytes)
            sendDevice_ = Array<unsigned char>(static_cast<label>(bytes));
        if (nGhosts_ > 0) {
            packKernel(nGhosts_ * wpc, wpc, faceCells_.data(), static_cast<const std::uint32_t*>(x),
                       reinterpret_cast<std::uint32_t*>(sendDevice_.data()));
        }
        send = sendDevice_.data();
        if (direct) {
            mem::synchronize();
        } else {
            send = sendHost_.reserve(bytes);
            recv = recvHost_.reserve(bytes);
            if (bytes > 0) mem::copyBackendToHost(sendHost_.p, sendDevice_.data(), bytes);
        }
    }
    ++execCounters().haloExchanges;
    pending_ = std::make_unique<Exchange>();
    for (const auto& p : patches_) {
        if (p.size == 0) continue;
        const std::size_t off = static_cast<std::size_t>(p.ghostStart) * bytesPerCell;
        pending_->receive(p.neighbProcNo, kHaloTag + kTagStride * p.tag, recv + off,
                          static_cast<std::size_t>(p.size) * bytesPerCell);
    }
    for (const auto& p : patches_) {
        if (p.size == 0) continue;
        const std::size_t off = static_cast<std::size_t>(p.ghostStart) * bytesPerCell;
        pending_->send(p.neighbProcNo, kHaloTag + kTagStride * p.tag, send + off,
                       static_cast<std::size_t>(p.size) * bytesPerCell);
    }
    pendingGhosts_ = direct ? nullptr : ghosts;
    pendingBytes_ = bytes;
    pendingZeroCopy_ = zeroCopy;
}

void ProcessorHalo::finish() const {
#if defined(VELA_ENABLE_CUDA)
    if (joinPending_) {
        // Queued kernels (rows that read no ghost) are launched before the
        // join, so they still overlap the exchange.
        detail::flushDeferredLaunches();
        VELA_CUDA_CHECK(cudaStreamWaitEvent(detail::currentStream(), side().done, 0));
        joinPending_ = false;
        if (mem::hostVisibleArrays && !detail::capturing()) mem::synchronize();
    }
#endif
    if (!pending_) return;
    pending_->waitAll();
    pending_.reset();
    if (pendingGhosts_ && pendingBytes_ > 0) {
        if (pendingZeroCopy_) {
            copyWordsKernel(static_cast<label>(pendingBytes_ / 4), reinterpret_cast<const std::uint32_t*>(recvHost_.p),
                            reinterpret_cast<std::uint32_t*>(pendingGhosts_));
        } else {
            mem::copyHostToBackend(pendingGhosts_, recvHost_.p, pendingBytes_);
        }
    }
    pendingGhosts_ = nullptr;
    pendingBytes_ = 0;
}

namespace {

class ProcessorLduHalo final : public linalg::HaloExchange {
public:
    ProcessorLduHalo(std::shared_ptr<const ProcessorHalo> h, label off) : halo_(std::move(h)), offset_(off) {}
    void update(const scalar* x, scalar* halo) const override { halo_->updateInto(x, halo + offset_); }
    void start(const scalar* x, scalar* halo) const override { halo_->startInto(x, halo + offset_); }
    void finish() const override { halo_->finish(); }
    std::shared_ptr<const linalg::HaloExchange> coarsened(const std::vector<label>& agg, label nCoarse) const override {
        return std::make_shared<const ProcessorLduHalo>(halo_->coarsened(agg, nCoarse), offset_);
    }
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(
        const std::vector<long long>& ownGlobalIds) const override {
        Array<long long> ids(ownGlobalIds);
        Array<long long> ghosts(halo_->nGhosts());
        halo_->updateInto(ids.data(), ghosts.data());
        const std::vector<long long> g = ghosts.toHost();
        std::vector<std::vector<std::pair<long long, scalar>>> out(static_cast<std::size_t>(offset_) + g.size());
        for (std::size_t s = 0; s < g.size(); ++s) out[static_cast<std::size_t>(offset_) + s] = {{g[s], scalar(1)}};
        return out;
    }

private:
    std::shared_ptr<const ProcessorHalo> halo_;
    label offset_;
};

}  // namespace

std::shared_ptr<const linalg::HaloExchange> makeLduHalo(std::shared_ptr<const ProcessorHalo> halo, label ghostOffset) {
    return std::make_shared<const ProcessorLduHalo>(std::move(halo), ghostOffset);
}

}  // namespace vela::parallel
