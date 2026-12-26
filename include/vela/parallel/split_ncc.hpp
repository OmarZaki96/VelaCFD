// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13 non-conformal couples in a decomposed run. OpenFOAM 13's
// decomposePar gives each processor the nonConformalCyclic patches of its
// part and one nonConformalProcessorCyclic patch per neighbouring processor
// and couple (both with no faces until stitched). Every processor here
// stitches the couples of the whole mesh exactly as a serial run does,
// from the faces and points around them only (the couple region, gathered
// from every processor's own faces at the moved points on a moving mesh, in
// the undecomposed mesh's numbering), and keeps its part:
// - the stitched faces whose two original faces are both its own go on its
//   nonConformalCyclic patches, in the serial run's order;
// - those whose other side is on processor r go on its
//   nonConformalProcessorCyclic patch to r (same order on both sides), as
//   ghosts filled from r's cells by an AmiHalo;
// - the areas and centres the stitch changes are copied to its faces.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/ami_halo.hpp"

namespace vela::parallel {

struct DecomposedNcc {
    // The undecomposed mesh's patches (start and size in its numbering);
    // with couples between regions (mapped) the whole mesh.
    PolyMesh global;
    label globalInternalFaces = 0;
    // This processor's addressing (decomposePar's): local face -> global
    // face and whether the processor sees it from the other side, local
    // cell and point -> global.
    std::vector<label> faceAddr, cellAddr, pointAddr;
    std::vector<char> faceFlip;
    // Couples between regions only (whole-mesh tables): every processor's
    // cells, global cell -> (processor, local cell), and global face ->
    // this processor's face (-1 where it has none).
    std::vector<int> cellRank;
    std::vector<label> cellLocal;
    std::vector<label> localFace;
    // A face of the couple region (the stitched faces, the original faces,
    // the faces of the cells next to them), by its whole-mesh number: this
    // processor's face (-1: none), the processor of its owner cell and the
    // owner's number there.
    label localFaceOf(label globalFace) const;
    int ownerRankOf(label globalFace) const;
    label ownerLocalOf(label globalFace) const;
    // The part of the whole mesh the stitch needs (the faces at the couples'
    // original and cyclic patches, the cells next to the original faces),
    // gathered from every processor's own faces: its points are gathered
    // after each move and only it is stitched, so the cost per move and the
    // memory follow the couples' size, not the mesh's.
    // (Couples between regions, nonConformalMappedWall, stitch the whole
    // mesh with the other regions instead: globalGeometry.)
    struct CoupleRegion;
    std::shared_ptr<CoupleRegion> couples;
    MeshGeometry globalGeometry;
    bool geometryValid = false;
    // A foamMultiRun region's context: its name, and the whole mesh's
    // points before its last move (the wall velocity of moving couples
    // between regions).
    std::string region;
    std::vector<Vec3> previousPoints;
    // Whether the mesh has couples to other regions (nonConformalMappedWall):
    // its stitch then depends on the other regions' points and is made
    // again at every computeGeometry.
    bool mapped = false;
    // The polyMesh directories it was read from (whole mesh, processor's).
    std::string globalDir, localDir;
    // Made by the refiner for the solver rebuilt on its new mesh (which
    // takes it instead of reading the files).
    bool carried = false;
};

// The couple region as a mesh of its own (faces in whole-mesh order, the
// whole mesh's patches over them, owners numbered in the region), and the
// whole-mesh number of a region face and back (-1: not in the region).
// Not for couples between regions.
const PolyMesh& decomposedRegionMesh(const DecomposedNcc& ctx);
label decomposedRegionFace(const DecomposedNcc& ctx, label globalFace);
label decomposedGlobalFace(const DecomposedNcc& ctx, label regionFace);

// Whether a processor mesh has non-conformal couples (nonConformalCyclic,
// nonConformalProcessorCyclic or nonConformalMappedWall patches).
bool hasNonConformalCouples(const PolyMesh& mesh);

// foamMultiRun regions: each region's context, by region name (the
// neighbour regions' whole meshes for the stitch of couples between
// regions).
void registerRegionDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx);
std::shared_ptr<DecomposedNcc> regionDecomposedNcc(const std::string& region);

// The context of processor mesh `mesh` (the active one or a region's, as
// their addressing fits it; nullptr: none), and whether `mesh` is a
// context's whole mesh.
std::shared_ptr<DecomposedNcc> decomposedNccFor(const PolyMesh& mesh);
bool isDecomposedNccGlobal(const PolyMesh& mesh);

// The neighbour-region faces of a couple between regions as the
// neighbour's processors hold them: per stitched face of `region`'s
// nonConformalMappedWall patch `patch` on this processor (in its order),
// the index of its partner face in the neighbour patch's faces of all
// processors in rank order, with `nbrCounts` faces per processor.
std::vector<label> nonConformalMappedPartners(const std::string& region, const std::string& patch,
                                              const std::vector<int>& nbrCounts);

// The whole-mesh context of this processor's mesh `local`: the
// undecomposed mesh in globalPolyMeshDir, the addressing in
// localPolyMeshDir. Collective.
std::shared_ptr<DecomposedNcc> makeDecomposedNcc(const PolyMesh& local, const std::string& globalPolyMeshDir,
                                                 const std::string& localPolyMeshDir);

// The same from the whole mesh and this processor's addressing in memory
// (a mesh changed by the refiner); `where` names it in errors. Collective.
std::shared_ptr<DecomposedNcc> makeDecomposedNcc(const PolyMesh& local, PolyMesh global, std::vector<label> cellAddr,
                                                 std::vector<label> pointAddr, std::vector<label> faceAddr,
                                                 std::vector<char> faceFlip, const std::string& where);
// The context computeGeometry uses to stitch processor meshes (nullptr:
// none). The context outlives the meshes stitched with it.
void setActiveDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx);
std::shared_ptr<DecomposedNcc> activeDecomposedNcc();

// This processor's part of the whole mesh's stitch (computeGeometry of a
// processor mesh while a context is active).
void stitchDecomposed(DecomposedNcc& ctx, const PolyMesh& mesh, MeshGeometry& g);

// A moving mesh: the couple region (with couples between regions the whole
// mesh) takes every processor's moved points (each sends its own), and its
// stitch is made again at the next
// computeGeometry. Collective.
void updateDecomposedNccPoints(DecomposedNcc& ctx, const PolyMesh& local);

// The ghosts of the local nonConformalProcessorCyclic patches (one per
// stitched face whose other side is on another processor) and the halo
// plan that fills them. After buildCouplings. Collective.
AmiHaloPlan addSplitNonConformalCouplings(Couplings& cp, const PolyMesh& local, const MeshGeometry& g);

}  // namespace vela::parallel
