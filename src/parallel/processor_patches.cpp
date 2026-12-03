// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/processor_patches.hpp"

#include <cstdint>
#include <set>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

namespace {

constexpr int kHaloTag = 4101;
constexpr int kSetupTag = 4102;

template <class T>
std::vector<T> exchangeFaces(const std::vector<ProcessorPatch>& patches, const std::vector<T>& values) {
    std::vector<T> out(values.size());
    Exchange ex;
    for (const auto& p : patches) {
        if (p.size == 0) continue;
        ex.receive(p.neighbProcNo, kSetupTag, out.data() + p.ghostStart, sizeof(T) * static_cast<std::size_t>(p.size));
    }
    for (const auto& p : patches) {
        if (p.size == 0) continue;
        ex.send(p.neighbProcNo, kSetupTag, values.data() + p.ghostStart, sizeof(T) * static_cast<std::size_t>(p.size));
    }
    ex.waitAll();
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

}  // namespace

std::vector<ProcessorPatch> processorPatches(const PolyMesh& mesh, const io::MeshExtras& extras) {
    std::vector<ProcessorPatch> out;
    std::set<int> neighbours;
    label ghost = 0;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type == "processorCyclic") {
            throw std::runtime_error("patch " + p.name +
                                     ": processorCyclic (a cyclic patch split between processors) is not supported "
                                     "yet; decompose with the cyclic faces on one processor "
                                     "(decomposeParDict: preservePatches (<cyclic patches>);)");
        }
        if (p.type != "processor") continue;
        const io::Dictionary& d = extras.patches.at(i).dict;
        ProcessorPatch pp;
        pp.patchi = static_cast<label>(i);
        pp.neighbProcNo = static_cast<int>(d.get<label>("neighbProcNo"));
        const int my = static_cast<int>(d.get<label>("myProcNo"));
        if (active() && my != myRank()) {
            throw std::runtime_error("patch " + p.name + ": myProcNo " + std::to_string(my) + " read by processor " +
                                     std::to_string(myRank()));
        }
        if (!neighbours.insert(pp.neighbProcNo).second) {
            throw std::runtime_error("patch " + p.name + ": more than one processor patch to processor " +
                                     std::to_string(pp.neighbProcNo));
        }
        pp.start = p.start;
        pp.size = p.size;
        pp.ghostStart = ghost;
        ghost += p.size;
        out.push_back(pp);
    }
    return out;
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
    std::vector<Vec3> out(static_cast<std::size_t>(n));
    for (const auto& p : patches) {
        for (label k = 0; k < p.size; ++k) {
            const std::size_t s = static_cast<std::size_t>(p.ghostStart + k);
            out[s] = g.faceCentres[p.start + k] + nbr[s];
        }
    }
    return out;
}

// ---- halo ------------------------------------------------------------------------------------

ProcessorHalo::ProcessorHalo(std::vector<ProcessorPatch> patches, const std::vector<label>& faceCells, label nCells)
    : patches_(std::move(patches)), nCells_(nCells) {
    for (const auto& p : patches_) nGhosts_ += p.size;
    if (static_cast<label>(faceCells.size()) != nGhosts_)
        throw std::logic_error("ProcessorHalo: one face cell per processor face expected");
    faceCells_.assign(faceCells);
}

ProcessorHalo::~ProcessorHalo() = default;

void ProcessorHalo::updateBytes(void* x, std::size_t bytesPerCell, label ghostOffset) const {
    if (nGhosts_ == 0 && patches_.empty()) return;
    if (bytesPerCell % 4 != 0) throw std::logic_error("ProcessorHalo: cell values must be whole 32-bit words");
    const int wpc = static_cast<int>(bytesPerCell / 4);
    const std::size_t bytes = static_cast<std::size_t>(nGhosts_) * bytesPerCell;
    if (static_cast<std::size_t>(sendDevice_.size()) < bytes)
        sendDevice_ = Array<unsigned char>(static_cast<label>(bytes));
    if (nGhosts_ > 0) {
        packKernel(nGhosts_ * wpc, wpc, faceCells_.data(), static_cast<const std::uint32_t*>(x),
                   reinterpret_cast<std::uint32_t*>(sendDevice_.data()));
    }
    unsigned char* ghosts =
        static_cast<unsigned char*>(x) + (static_cast<std::size_t>(nCells_) + ghostOffset) * bytesPerCell;

    const bool direct = cudaAware() || std::string(mem::backendName()) == "cpu";
    const unsigned char* send = sendDevice_.data();
    unsigned char* recv = ghosts;
    if (direct) {
        mem::synchronize();
    } else {
        sendHost_.resize(bytes);
        recvHost_.resize(bytes);
        if (bytes > 0) mem::copyBackendToHost(sendHost_.data(), sendDevice_.data(), bytes);
        send = sendHost_.data();
        recv = recvHost_.data();
    }
    Exchange ex;
    for (const auto& p : patches_) {
        if (p.size == 0) continue;
        const std::size_t off = static_cast<std::size_t>(p.ghostStart) * bytesPerCell;
        ex.receive(p.neighbProcNo, kHaloTag, recv + off, static_cast<std::size_t>(p.size) * bytesPerCell);
    }
    for (const auto& p : patches_) {
        if (p.size == 0) continue;
        const std::size_t off = static_cast<std::size_t>(p.ghostStart) * bytesPerCell;
        ex.send(p.neighbProcNo, kHaloTag, send + off, static_cast<std::size_t>(p.size) * bytesPerCell);
    }
    ex.waitAll();
    if (!direct && bytes > 0) mem::copyHostToBackend(ghosts, recvHost_.data(), bytes);
}

}  // namespace vela::parallel
