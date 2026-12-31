// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The pieces of the inverseDistance overset search (overset.cpp) shared with
// its decomposed form (overset_distributed.cpp).

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::overset::detail {

constexpr unsigned char kOther = 0;
constexpr unsigned char kPatch = 1;
constexpr unsigned char kOverset = 2;

constexpr scalar kGreat = 1e15;     // OpenFOAM GREAT (double)
constexpr double kOfSmall = 1e-15;  // OpenFOAM SMALL (double)
constexpr double kOfVSmall = 1e-300;
constexpr double kRootVSmall = 1e-150;

std::vector<double> leastSquaresWeights(const Vec3& sample, const std::vector<Vec3>& donors);

struct Box {
    Vec3 min{kGreat, kGreat, kGreat};
    Vec3 max{-kGreat, -kGreat, -kGreat};
    void add(const Vec3& p) {
        min = Vec3{std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
        max = Vec3{std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
    }
    Vec3 span() const { return max - min; }
    bool overlaps(const Box& b) const {
        return b.max.x >= min.x && b.min.x <= max.x && b.max.y >= min.y && b.min.y <= max.y && b.max.z >= min.z &&
               b.min.z <= max.z;
    }
};

scalar cmpt(const Vec3& v, int i);

using Divs = std::array<label, 3>;

label voxelIndex(const Divs& n, label i, label j, label k);
std::array<label, 3> index3(const Box& bb, const Divs& n, const Vec3& pt, bool tracking);
bool voxelRange(const Box& bb, const Divs& n, const Box& subBb, std::array<label, 3>& lo, std::array<label, 3>& hi,
                bool tracking);
void fillVoxels(std::vector<unsigned char>& v, const Box& bb, const Divs& n, const Box& subBb, unsigned char val,
                bool tracking);
bool overlapsPatchVoxel(const std::vector<unsigned char>& v, const Box& bb, const Divs& n, const Box& subBb,
                        bool tracking);

// Mesh connectivity in OpenFOAM's order.
struct Topology {
    std::vector<label> cellFaceOffsets, cellFaces;  // cells(): owned faces, then neighboured
    std::vector<label> facePatch;                   // per boundary face (f - nInternal)
};

Topology buildTopology(const PolyMesh& m);
Box cellBox(const PolyMesh& m, const Topology& t, label c);
Box faceBox(const PolyMesh& m, label f);
Vec3 triAreaNormal(const Vec3& a, const Vec3& b, const Vec3& c);
bool outsidePlane(const Vec3& pt, const Vec3& base, Vec3 n);

// One zone as OpenFOAM's fvMeshSubset sees it (cells in increasing order,
// internal faces in mesh order, then boundary faces, then the faces exposed
// to other zones).
struct ZoneMesh {
    std::vector<label> cells;                       // zone cells (mesh numbering)
    std::vector<label> local;                       // mesh cell -> zone cell, -1 outside
    std::vector<label> faceOffsets, faces;          // cells() of the subset mesh (mesh face labels)
    std::vector<label> cellCellOffsets, cellCells;  // cellCells() of the subset mesh (mesh labels)
    std::vector<label> faceOwner, faceNeighbour;    // per mesh face: subset owner/neighbour (mesh labels) or -1
};

ZoneMesh buildZone(const PolyMesh& m, const std::vector<label>& zoneID, label z);
scalar minTetQuality(const PolyMesh& m, const std::vector<label>& s, const Vec3& cC, bool isOwner, label b);

struct TetBasePoints {
    const PolyMesh* m;
    const MeshGeometry* g;
    const ZoneMesh* zm;
    std::vector<label> point;
    TetBasePoints(const PolyMesh& mesh, const MeshGeometry& geom, const ZoneMesh& z)
        : m(&mesh), g(&geom), zm(&z), point(static_cast<std::size_t>(mesh.nFaces()), -1) {}
    label operator()(label f);
};

bool pointInCell(const PolyMesh& m, const Topology& t, const MeshGeometry& g, TetBasePoints& basePts, label c,
                 const Vec3& p);
bool betterDonor(label destMesh, label currentDonorMesh, label newDonorMesh);

// Exchanges between processors (overset_distributed.cpp and the decomposed
// cellVolumeWeight search).
constexpr int kHaloTag = 7613;

// Sends, for every processor face, one T of the own cell next to it and
// returns the neighbouring processor's T for the same face (patch after
// patch). Collective among neighbours.
template <class T>
std::vector<T> swapAcrossProcessorFaces(const PolyMesh& m, const ProcessorAddressing& a, const std::vector<T>& send) {
    std::size_t nGhost = 0;
    for (const auto& pp : a.procPatches) nGhost += static_cast<std::size_t>(m.patches[pp.first].size);
    if (send.size() != nGhost) throw std::logic_error("overset: processor face values of the wrong size");
    std::vector<T> recv(nGhost);
    parallel::Exchange ex;
    std::size_t off = 0;
    for (const auto& pp : a.procPatches) {
        const std::size_t n = static_cast<std::size_t>(m.patches[pp.first].size);
        ex.receive(pp.second, kHaloTag, recv.data() + off, n * sizeof(T));
        ex.send(pp.second, kHaloTag, send.data() + off, n * sizeof(T));
        off += n;
    }
    ex.waitAll();
    return recv;
}

// Sends send[r] to rank r and returns what each rank sent here.
// Collective.
template <class T>
std::vector<std::vector<T>> exchangeLists(const std::vector<std::vector<T>>& send, int tag) {
    const int nr = parallel::nRanks(), me = parallel::myRank();
    std::vector<long long> counts(static_cast<std::size_t>(nr));
    for (int r = 0; r < nr; ++r) counts[static_cast<std::size_t>(r)] = static_cast<long long>(send[r].size());
    const std::vector<long long> all = parallel::allGathervOf(counts);
    std::vector<std::vector<T>> recv(static_cast<std::size_t>(nr));
    parallel::Exchange ex;
    for (int r = 0; r < nr; ++r) {
        if (r == me) {
            recv[r] = send[r];
            continue;
        }
        const auto n = static_cast<std::size_t>(all[static_cast<std::size_t>(r) * nr + me]);
        recv[r].resize(n);
        if (n > 0) ex.receive(r, tag, recv[r].data(), n * sizeof(T));
    }
    for (int r = 0; r < nr; ++r)
        if (r != me && !send[r].empty()) ex.send(r, tag, send[r].data(), send[r].size() * sizeof(T));
    ex.waitAll();
    return recv;
}

}  // namespace vela::overset::detail
