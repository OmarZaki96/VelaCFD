// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// snappyHexMesh -parallel: each rank meshes its own processor mesh, as
// OpenFOAM's parallel snappyHexMesh does. The processor patches of the
// current mesh, the exchanges across them (syncTools) and the global
// reductions the log needs.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::utilities::snappy_par {

struct State {
    bool on = false;
    int rank = 0;
    int nProcs = 1;
    // The decomposeParDict of the run (its rebalancing).
    std::string method;
    std::string decomposeDict;
    // A refinementHistory decomposition constraint (with no history to
    // hold together: only its messages).
    bool refinementHistoryConstraint = false;
    // distribute(): also merge uncoupled points at one position (set while
    // balancing during refinement, before any baffles).
    bool mergeLooseCollocated = false;
    // neighbProcNo of each processor patch, by name.
    std::map<std::string, int> neighbour;
};

State& state();
inline bool on() { return state().on; }

// The neighbouring rank of patch `p` of `m`, -1 when it is not a
// processor patch.
int patchNeighbour(const PolyMesh& m, std::size_t p);

// Raw exchange: for each processor patch of `m` (patch order), sends
// `bytesPerFace` bytes for each of its faces from `send` (indexed by face -
// nInternalFaces) and receives the neighbour's into `recv` (same layout).
// Every rank must call it.
void swapBoundaryBytes(const PolyMesh& m, const void* send, void* recv, std::size_t bytesPerFace);

// syncTools::swapBoundaryFaceList: `b` (per boundary face) takes on each
// processor face the neighbour's value of its face.
template <class T>
void swapBoundaryFaceList(const PolyMesh& m, std::vector<T>& b) {
    if (!on()) return;
    std::vector<T> recv(b);
    swapBoundaryBytes(m, b.data(), recv.data(), sizeof(T));
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (patchNeighbour(m, p) < 0) continue;
        const Patch& pt = m.patches[p];
        for (label i = 0; i < pt.size; ++i) {
            const auto k = static_cast<std::size_t>(pt.start + i - m.nInternalFaces());
            b[k] = recv[k];
        }
    }
}

// syncTools::syncFaceList over the processor faces: `v` (per face) becomes
// op(own, neighbour's).
template <class T, class Op>
void syncFaceList(const PolyMesh& m, std::vector<T>& v, Op op) {
    if (!on()) return;
    const label nInt = m.nInternalFaces();
    std::vector<T> b(v.begin() + nInt, v.end());
    std::vector<T> recv(b);
    swapBoundaryBytes(m, b.data(), recv.data(), sizeof(T));
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (patchNeighbour(m, p) < 0) continue;
        const Patch& pt = m.patches[p];
        for (label i = 0; i < pt.size; ++i) {
            const auto k = static_cast<std::size_t>(pt.start + i - nInt);
            op(v[static_cast<std::size_t>(pt.start + i)], recv[k]);
        }
    }
}

// Per processor patch of `m` (patch order), variable-size data to the
// neighbour; returns the neighbour's data per patch (empty for other
// patches). Every rank must call it.
std::vector<std::vector<double>> swapPatchData(const PolyMesh& m, const std::vector<std::vector<double>>& send);

// hexRef8::setRefinement across processor faces: the processor faces and
// processor-face edges (point pairs) to split because a cell on either
// side (or on a rank further along a shared edge) is refined, as hexRef8
// marks them and syncs them (syncFaceList / syncEdgeList with maxEqOp).
// `faceCentres` gets on each split processor face the component-wise
// max of the two sides' centres (syncBoundaryFacePositions maxEqOp).
struct ProcSplits {
    std::vector<label> faces;
    std::vector<std::pair<label, label>> edges;
};
ProcSplits procSplits(const PolyMesh& m, const std::vector<label>& cellLevel, const std::vector<label>& pointLevel,
                      const std::vector<char>& refine, std::vector<Vec3>& faceCentres);

// processorPolyPatch::order after a topology change: the owner side
// (lower rank) keeps its faces; the neighbour side takes the owner's face
// order (matched by their points' positions), each face rotated to start
// at the owner's first point. Returns per face of the reordered mesh its
// face before (the identity when nothing moved).
std::vector<label> orderProcessorFaces(PolyMesh& m);

// regionSplit::reduceRegions: the local regions (0..nRegions-1, numbered
// by their lowest cell) merged across unblocked processor faces (the
// lowest preliminary global number wins) and compacted per rank in
// increasing local region order. nRegions becomes the global count.
std::vector<label> globalRegions(const PolyMesh& m, const std::vector<label>& region, label& nRegions,
                                 const std::vector<char>& blocked);

// syncTools::syncPointList with maxEqOp over the points of processor
// faces (repeated until settled, so points shared by more ranks agree).
void syncPointMax(const PolyMesh& m, std::vector<label>& v);

// syncTools::syncEdgeList with orEqOp over the edges of processor faces:
// has(a, b) tells whether edge a-b is set, set(a, b) sets it (repeated
// until settled).
void syncEdgeOr(const PolyMesh& m, const std::function<bool(label, label)>& has,
                const std::function<void(label, label)>& set);

// syncTools::syncEdgeList with plusEqOp over the edges of processor faces:
// each such edge (a, b) in `v` gets the sum of its values on every rank
// holding it (matched by its points' positions, so ranks that share only
// the edge count too). Edges missing from `v` count 0.
void syncEdgeSum(const PolyMesh& m, std::map<std::pair<label, label>, label>& v);

// Global reductions.
long long sum(long long v);
long long maxOf(long long v);
double sumD(double v);
double maxD(double v);
double minD(double v);
bool any(bool v);
// Pstream::listReduce(maxOp): each entry the maximum over the ranks (the
// lists have the same size everywhere).
void listMax(std::vector<label>& v);

// The master's rank prints; others write nothing to stdout.
void silenceSlaves();
// A failed rank stops the run (MPI_Abort, as OpenFOAM's FatalError in
// parallel), a slave printing the error that stopped it.
[[noreturn]] void abortRun(int rc);

// ---- final balancing (meshRefinement::balance) ---------------------------

// A geometric method's divisions, order (hierarchical) and the cell
// centres rotated by its delta (geomDecomp::adjustPoints).
struct GeomSetup {
    std::array<label, 3> n{1, 1, 1};
    std::string order = "xyz";
    std::vector<std::array<double, 3>> points;
};
GeomSetup geomSetup(const io::Dictionary& dict, const std::string& method, const std::vector<Vec3>& centres,
                    int nProcs);
// v2412 scotchDecomp::decomposeSerial of a whole graph (CSR, global
// numbering; weights empty: each 1), with the dict's scotchCoeffs.
std::vector<label> scotchGraphMap(const io::Dictionary& dict, int nProcs, std::vector<long long>&& xadj,
                                  std::vector<long long>&& adj, const std::vector<double>& weights);
std::vector<label> simpleWeightedSplit(const std::vector<std::array<double, 3>>& pts, const std::vector<double>& w,
                                       const std::array<label, 3>& n);
// decompositionMethod::decompose(mesh, cellWeights) of the run's
// decomposeParDict (hierarchical: hierarchGeomDecomp's parallel weighted
// sortComponent with global reductions; simple: the points gathered on
// the master). Returns the new rank of each local cell; `warnings` gets
// hierarchGeomDecomp's count of splits it could not satisfy.
// `mesh` (and `agglom`, cell -> index into centres; null: the cells
// themselves): scotch's cell graph.
std::vector<int> decomposeCells(const std::vector<Vec3>& centres, const std::vector<double>& weights, label& warnings,
                                const PolyMesh* mesh = nullptr, const std::vector<label>* agglom = nullptr);
// Data carried along by distribute(): label arrays per cell, per point and
// per face of the mesh.
struct CarriedData {
    std::vector<std::vector<label>*> cell, point, face;
};
// fvMeshDistribute::distribute: every rank sends the cells `dist` gives to
// other ranks and receives its new ones (deleteProcPatches, fvMeshSubset
// per destination, removeCells of its own part, the N-way fvMeshAdder with
// its own part first, mergeSharedPoints, new processor patches by
// neighbour rank, processor face ordering). `m` and `info` (its patches'
// entries) become the new processor mesh, `data` follows; `flipped` gets
// per new face whether it is seen from the other side than its origin.
void distribute(PolyMesh& m, std::vector<io::PatchInfo>& info, const std::vector<int>& dist, CarriedData& data,
                std::vector<char>& flipped);
}  // namespace vela::utilities::snappy_par
