// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "wall_distance_device.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>

#include "vela/mesh/ordered_wave.hpp"

namespace vela::models::detail {

namespace {

struct WallWavePolicy {
    WallPoint* face;
    WallPoint* cell;
    const Vec3* C;
    const Vec3* Cf;
    scalar cutOff;
    Vec3 dir;
    bool hasDir;
    VELA_HD bool toCell(label c, label f) const {
        WallPoint& x = cell[c];
        const WallPoint& w = face[f];
        if (x.sameOrigin(w)) return false;
        return x.update(C[c], w, cutOff, hasDir ? &dir : nullptr);
    }
    VELA_HD bool toFace(label f, label c) const {
        WallPoint& x = face[f];
        const WallPoint& w = cell[c];
        if (x.sameOrigin(w)) return false;
        return x.update(Cf[f], w, cutOff, hasDir ? &dir : nullptr);
    }
};

// Kept between calls: the topology is uploaded again only when it changes.
struct State {
    long long version = -1;
    Array<label> dOwner, dNeighbour, dOffsets, dFaces, dSeeds;
    Array<Vec3> dC, dCf;
    Array<WallPoint> dFaceInfo, dCellInfo, dSeedInfo;
    Array<scalar> dScalar;
    Array<Vec3> dVec;
    wave::Buffers buffers;
};

State& state() {
    static thread_local std::unique_ptr<State> s;
    if (!s) s = std::make_unique<State>();
    return *s;
}

}  // namespace

const CellFaces& cellFacesOf(const PolyMesh& mesh) {
    static thread_local CellFaces k;
    static thread_local long long next = 0;
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    if (k.nCells == nC && k.owner == mesh.owner && k.neighbour == mesh.neighbour) return k;
    k.owner = mesh.owner;
    k.neighbour = mesh.neighbour;
    k.nCells = nC;
    k.offsets.assign(static_cast<std::size_t>(nC) + 1, 0);
    k.faces.resize(static_cast<std::size_t>(nF + nIn));
    for (label f = 0; f < nF; ++f) ++k.offsets[mesh.owner[f] + 1];
    for (label f = 0; f < nIn; ++f) ++k.offsets[mesh.neighbour[f] + 1];
    for (label c = 0; c < nC; ++c) k.offsets[c + 1] += k.offsets[c];
    std::vector<label> fill(k.offsets.begin(), k.offsets.end() - 1);
    for (label f = 0; f < nF; ++f) k.faces[fill[mesh.owner[f]]++] = f;
    for (label f = 0; f < nIn; ++f) k.faces[fill[mesh.neighbour[f]]++] = f;
    k.version = ++next;
    return k;
}

bool deviceWaveEnabled() {
    static const bool on = [] {
        const auto set = [](const char* name) {
            const char* e = std::getenv(name);
            return e && *e && std::strcmp(e, "0") != 0;
        };
        if (set("VELA_WAVE_HOST")) return false;
#if defined(VELA_ENABLE_CUDA)
        return true;
#else
        return set("VELA_WAVE_DEVICE");
#endif
    }();
    return on;
}

void deviceMeshWave(const PolyMesh& mesh, const CellFaces& cf, const std::vector<Vec3>& C, const std::vector<Vec3>& Cf,
                    const Vec3* devC, const Vec3* devCf, const std::vector<WallPoint>& seedInfo,
                    const std::vector<label>& seeds, scalar yPlusCutOff, const Vec3* direction, label maxIter,
                    bool normals, bool data, DeviceWaveResult& out) {
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    const auto t0 = std::chrono::steady_clock::now();
    State& s = state();
    if (s.version != cf.version) {
        s.dOwner.assign(mesh.owner);
        s.dNeighbour.assign(mesh.neighbour);
        s.dOffsets.assign(cf.offsets);
        s.dFaces.assign(cf.faces);
        s.version = cf.version;
    }
    if (!devC) {
        s.dC.resize(nC);
        mem::copyHostToBackend(s.dC.data(), C.data(), sizeof(Vec3) * static_cast<std::size_t>(nC));
        devC = s.dC.data();
    }
    if (!devCf) {
        s.dCf.resize(nF);
        mem::copyHostToBackend(s.dCf.data(), Cf.data(), sizeof(Vec3) * static_cast<std::size_t>(nF));
        devCf = s.dCf.data();
    }
    s.dFaceInfo.resize(nF);
    s.dCellInfo.resize(nC);
    {
        Span<WallPoint> fi = s.dFaceInfo.span(), ci = s.dCellInfo.span();
        parallel_for(nF, VELA_LAMBDA(label i) { fi[i] = WallPoint{}; });
        parallel_for(nC, VELA_LAMBDA(label i) { ci[i] = WallPoint{}; });
    }
    const label nS = static_cast<label>(seeds.size());
    s.buffers.reserve(nC, nF);
    if (nS > 0) {
        s.dSeedInfo.assign(seedInfo);
        s.dSeeds.assign(seeds);
        const label* sd = s.dSeeds.data();
        const WallPoint* sv = s.dSeedInfo.data();
        WallPoint* fi = s.dFaceInfo.data();
        label* list = s.buffers.faces.data();
        parallel_for(
            nS, VELA_LAMBDA(label i) {
                fi[sd[i]] = sv[i];
                list[i] = sd[i];
            });
    }
    wave::Topology t;
    t.nCells = nC;
    t.nFaces = nF;
    t.nInternalFaces = nIn;
    t.owner = s.dOwner.data();
    t.neighbour = s.dNeighbour.data();
    t.cellFaceOffsets = s.dOffsets.data();
    t.cellFaces = s.dFaces.data();
    WallWavePolicy pol{
        s.dFaceInfo.data(),  s.dCellInfo.data(), devC, devCf, yPlusCutOff, direction ? *direction : Vec3{},
        direction != nullptr};
    static const bool stats = std::getenv("VELA_WAVE_STATS") != nullptr;
    if (stats) mem::synchronize();
    const auto t1 = std::chrono::steady_clock::now();
    s.buffers.statFaces = s.buffers.statCells = 0;
    const label sweeps = nS > 0 ? wave::run(t, s.buffers, nS, pol, maxIter) : 0;
    if (stats) mem::synchronize();
    const auto t2 = std::chrono::steady_clock::now();

    // What the host wave reads afterwards.
    const WallPoint* fi = s.dFaceInfo.data();
    const WallPoint* ci = s.dCellInfo.data();
    s.dScalar.resize(nC);
    scalar* o1 = s.dScalar.data();
    parallel_for(nC, VELA_LAMBDA(label i) { o1[i] = ci[i].distSqr; });
    out.cellDistSqr = s.dScalar.toHost();
    if (data) {
        parallel_for(nC, VELA_LAMBDA(label i) { o1[i] = ci[i].data; });
        out.cellData = s.dScalar.toHost();
    }
    s.dScalar.resize(nF);
    scalar* o2 = s.dScalar.data();
    parallel_for(nF, VELA_LAMBDA(label i) { o2[i] = fi[i].distSqr; });
    out.faceDistSqr = s.dScalar.toHost();
    if (data) {
        parallel_for(nF, VELA_LAMBDA(label i) { o2[i] = fi[i].data; });
        out.faceData = s.dScalar.toHost();
    }
    if (normals) {
        s.dVec.resize(nC);
        Vec3* o = s.dVec.data();
        parallel_for(nC, VELA_LAMBDA(label i) { o[i] = ci[i].normal; });
        out.cellNormal = s.dVec.toHost();
        s.dVec.resize(nF);
        o = s.dVec.data();
        parallel_for(nF, VELA_LAMBDA(label i) { o[i] = fi[i].normal; });
        out.faceNormal = s.dVec.toHost();
    }
    // VELA_WAVE_STATS=1: one line per wave on stderr (the identity gate
    // checks that the device wave ran).
    if (stats) {
        const auto t3 = std::chrono::steady_clock::now();
        const auto sec = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
        std::fprintf(stderr,
                     "wave: %d sweeps, %lld face and %lld cell offers; set-up %.3f s, wave %.3f s, out %.3f s\n",
                     int(sweeps), s.buffers.statFaces, s.buffers.statCells, sec(t0, t1), sec(t1, t2), sec(t2, t3));
    }
}

}  // namespace vela::models::detail
