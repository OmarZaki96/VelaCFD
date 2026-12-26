// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Face fields across a new stitch of OpenFOAM 13 non-conformal couples on a
// moving mesh, as OpenFOAM 13's fvMeshStitcher maps them when it
// disconnects the mesh before a move and connects it again after:
//  - a face field is conformed: each original face gets the values of its
//    stitched faces (the area-weighted mean; a flux the sum, scaled to the
//    whole face),
//  - and unconformed on the new stitch: each stitched face takes its
//    original face's value (a flux its share by area), then the two sides
//    of every stitched face are averaged (fvMeshStitcherTools
//    conformedNcBoundaryField, conformedOrigBoundaryField,
//    unconformedBoundaryField, synchronisedBoundaryField).
// The mesh flux is conformed by adding the stitched faces' fluxes to their
// original faces, which a move then replaces by the swept volume of the
// whole face (moving_fvMeshStitcher::conformCorrectMeshPhi,
// unconformCorrectMeshPhi); the mismatch the averaging of the two sides
// makes in it goes to the nonConformalError faces, resized to carry it.
// The error faces are the boundary faces of the original patch's
// nonConformalError patch, two per original face (vela/mesh/fv_mesh.hpp).
#pragma once

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/vector.hpp"
#include "vela/linalg/solver.hpp"

namespace vela {

class FvMesh;
struct PolyMesh;

// The stitched faces of a mesh's moving nonConformalCyclic patches.
struct NonConformalStitchLayout {
    struct Orig {
        label patch = -1;  // its patch
        label face0 = 0;   // FvMesh face of its first face
        label size = 0;
        std::vector<scalar> magSf;         // its faces' own (unstitched) part
        std::vector<scalar> ncMagSf;       // the area of their stitched and error faces
        std::vector<Vec3> polySf, polyCf;  // the unstitched faces
        // Its nonConformalError patch: FvMesh face of the first of its
        // faces (two per original face) and their areas.
        label errorPatch = -1;
        label error0 = 0;
        std::vector<scalar> errorMagSf;
    };
    struct Side {
        label ghost0 = 0;             // FvMesh face of its first stitched face
        label nActive = 0;            // its stitched faces (the rest are placeholders)
        label orig = -1;              // index into origs
        label nbr = -1;               // index into sides (-1: on another processor, or none)
        label patch = -1;             // its patch
        bool mapped = false;          // a couple between regions (nonConformalMappedWall)
        // A nonConformalProcessorCyclic patch (decomposed run): its other
        // side is on processor nbrProc, matched by the couple's two
        // original-side couple patch names.
        int nbrProc = -1;
        std::string key;
        std::vector<label> origFace;  // per stitched face: its original face (patch-local)
        std::vector<scalar> magSf;
    };
    std::vector<Orig> origs;
    std::vector<Side> sides;
    bool empty() const { return sides.empty(); }
};

// The layout of the mesh as it is now (empty without moving couples).
NonConformalStitchLayout nonConformalStitchLayout(const FvMesh& mesh);

// remapNonConformalFlux's fixedOrigs (per entry of before.origs): OpenFOAM 13
// conforms a flux through copies of its patch fields, so where the original
// patch's flux is fixedValue (a phase flux whose U is not assignable) the
// conformed non-conformal part stays zero and the original part unscaled.
// A face field (Uf): conformed on `before`, unconformed on `after`.
template <class T>
void remapNonConformalValues(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                             Array<T>& field);

// The patch fields of a couple between regions across a new stitch
// (conformedFvPatchField conform then unconform): each stitched face of
// `after` takes the area-weighted mean of the faces of `before` on the same
// patch and original face; a face whose original face that patch did not
// cover before has none (unmapped: the condition's fallback).
struct NonConformalPatchFaceMap {
    label patch = -1;
    label nFaces = 0;            // stitched faces after (the rest are placeholders)
    std::vector<label> offsets;  // nFaces + 1, into from and weight
    std::vector<label> from;     // patch-local faces before
    std::vector<scalar> weight;
    template <class T>
    T operator()(const T* old, label k, const T& unmapped) const {
        const label a = offsets[static_cast<std::size_t>(k)], b = offsets[static_cast<std::size_t>(k) + 1];
        if (a == b) return unmapped;
        T v = old[from[static_cast<std::size_t>(a)]] * weight[static_cast<std::size_t>(a)];
        for (label i = a + 1; i < b; ++i)
            v += old[from[static_cast<std::size_t>(i)]] * weight[static_cast<std::size_t>(i)];
        return v;
    }
};
std::vector<NonConformalPatchFaceMap> nonConformalMappedPatchMaps(const NonConformalStitchLayout& before,
                                                                  const NonConformalStitchLayout& after);

// A volumetric flux (phi).
void remapNonConformalFlux(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                           Array<scalar>& flux,
                           const std::vector<char>* fixedOrigs = nullptr);

// The mesh flux: the new one (its original faces hold the swept volumes of
// the whole faces) is unconformed on `after`; an old level (before ==
// nullptr for the new one) is conformed on `before` first. The mismatch the
// averaging of the two sides makes goes to the error faces.
// With `correct` the new mesh flux is corrected first as OpenFOAM 13's
// `correctMeshPhi yes` does (below).
struct NonConformalMeshPhiCorrection;
void remapNonConformalMeshFlux(const NonConformalStitchLayout* before, const NonConformalStitchLayout& after,
                               Array<scalar>& meshFlux, const NonConformalMeshPhiCorrection* correct = nullptr);

// OpenFOAM 13 moving_fvMeshStitcher::unconformInternalFaceCorrectMeshPhi
// (PIMPLE `correctMeshPhi yes`): the owner side of every stitched face takes
// the neighbour side's flux (offset so that each connected region keeps its
// total), and the volume conservation error this leaves in the owner side's
// cells next to the couples (the cells around the edges between two coupled
// original faces) is corrected by a Laplace solve for a flux potential
// (`MeshPhi` in fvSolution) on that layer of cells, whose remaining error is
// then swept back to the couples by layers. Host; on OpenFOAM 13's
// sub-mesh numbering (fvMeshSubset), so that round-off follows it. In a
// decomposed run each processor works on its own cells, with the
// processor faces coupled as OpenFOAM's are (syncPar subset, regions over
// all processors, the solve's interfaces, the waves across processors).
// Collective then.
struct NonConformalMeshPhiCorrection {
    const PolyMesh* poly = nullptr;  // the moved mesh
    const FvMesh* mesh = nullptr;    // its V and V0
    // Decomposed: the global number of each of the mesh's points (edges
    // shared between processors are matched by them).
    const std::vector<label>* pointAddr = nullptr;
    double deltaT = 0;
    linalg::SolverControls controls;  // fvSolution MeshPhi
    std::function<void(const linalg::SolverPerformance&)> report;
};
// `remote`: the other side's values of the nonConformalProcessorCyclic
// sides (empty for the others).
void correctNonConformalMeshPhi(const NonConformalMeshPhiCorrection& c, const NonConformalStitchLayout& layout,
                                std::vector<std::vector<scalar>>& side, const std::vector<std::vector<scalar>>& remote,
                                std::vector<std::vector<scalar>>& orig, std::vector<std::vector<scalar>>& error,
                                Array<scalar>& meshFlux);

// The areas of the error faces (FvMesh face, area) for the new mesh flux:
// enough that the flux over the area is the original face's mesh velocity
// (unconformErrorFaceCorrectMeshPhi).
std::vector<std::pair<label, Vec3>> nonConformalErrorAreas(const NonConformalStitchLayout& before,
                                                           const NonConformalStitchLayout& after,
                                                           const Array<scalar>& meshFlux, double deltaT);

}  // namespace vela
