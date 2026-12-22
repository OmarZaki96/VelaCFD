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

#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/vector.hpp"

namespace vela {

class FvMesh;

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
        label nbr = -1;               // index into sides
        std::vector<label> origFace;  // per stitched face: its original face (patch-local)
        std::vector<scalar> magSf;
    };
    std::vector<Orig> origs;
    std::vector<Side> sides;
    bool empty() const { return sides.empty(); }
};

// The layout of the mesh as it is now (empty without moving couples).
NonConformalStitchLayout nonConformalStitchLayout(const FvMesh& mesh);

// A face field (Uf): conformed on `before`, unconformed on `after`.
template <class T>
void remapNonConformalValues(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                             Array<T>& field);

// A volumetric flux (phi).
void remapNonConformalFlux(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                           Array<scalar>& flux);

// The mesh flux: the new one (its original faces hold the swept volumes of
// the whole faces) is unconformed on `after`; an old level (before ==
// nullptr for the new one) is conformed on `before` first. The mismatch the
// averaging of the two sides makes goes to the error faces.
void remapNonConformalMeshFlux(const NonConformalStitchLayout* before, const NonConformalStitchLayout& after,
                               Array<scalar>& meshFlux);

// The areas of the error faces (FvMesh face, area) for the new mesh flux:
// enough that the flux over the area is the original face's mesh velocity
// (unconformErrorFaceCorrectMeshPhi).
std::vector<std::pair<label, Vec3>> nonConformalErrorAreas(const NonConformalStitchLayout& before,
                                                           const NonConformalStitchLayout& after,
                                                           const Array<scalar>& meshFlux, double deltaT);

}  // namespace vela
