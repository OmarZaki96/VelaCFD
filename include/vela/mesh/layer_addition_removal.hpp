// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Cell-layer addition and removal at a faceZone (OpenFOAM's
// layerAdditionRemoval mesh modifier of constant/polyMesh/meshModifiers,
// used by dynamicMotionSolverTopoFvMesh), following OpenFOAM v1912:
//
//   2
//   (
//   top { type layerAdditionRemoval; faceZoneName top;
//         minLayerThickness 0.001; maxLayerThickness 0.03;
//         thicknessFromVolume false; active true; }
//   ...
//   )
//
// The layer is the cells on the side of the zone its normal points into
// (the owner of a flipped zone face, else the neighbour). Each zone point is
// paired with the other end of the layer-cell edge leaving it; the layer
// thickness is the distance of these pairs. Checked at the start of every
// time step except the first, on the current points:
//  - above maxLayerThickness (and growing), a new layer is added between
//    the zone and the old layer cells: new points at 30% of the way from
//    each zone point to its pair, new cells (in their old cell's cellZone)
//    next to the zone;
//  - below minLayerThickness (and shrinking), the layer cells are removed:
//    the cells beyond them grow to the zone.
// The new mesh is numbered as v1912's polyTopoChange numbers it (old points,
// cells and faces keep their order, new ones are appended; internal faces
// in upper-triangular order, new boundary faces at the end of their patch).

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/io/mesh_io.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/hex_refinement.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

class LayerAdditionRemoval {
public:
    struct Modifier {
        std::string name;
        std::string zone;
        scalar minThickness = 0;
        scalar maxThickness = 0;
        // The thickness at the previous check: -1 before the first (no
        // change then; a restart reads oldLayerThickness), 0 after an
        // addition, 1e15 after a removal.
        scalar oldThickness = -1;
        bool active = true;
    };

    // Reads a meshModifiers file; refuses (io::refuse) settings VelaCFD does
    // not support.
    static std::unique_ptr<LayerAdditionRemoval> read(const std::string& file);

    // One topology change.
    struct Change {
        PolyMesh mesh;
        io::MeshExtras extras;
        // Field mapping (HexRefinementMap conventions; faceFlip: the face
        // copies the negated flux of its source face).
        HexRefinementMap map;
        // Per new point: the old point whose displacement it takes (its
        // pair for a new layer point), for the motion solver's points0.
        std::vector<label> pointSource;
    };

    // Checks every modifier on `mesh` (at its current points) and, if any
    // triggers, makes the changes (one after another). Returns the changes
    // made (none: the mesh is unchanged).
    std::vector<Change> update(const PolyMesh& mesh, const io::MeshExtras& extras, std::ostream& log);

    // The modifiers with their current state, as v1912 writes
    // <time>/polyMesh/meshModifiers (class polyTopoChanger) once the
    // topology has changed: each with its oldLayerThickness.
    void write(const std::string& dir, const std::string& location, const io::WriteOptions& opts) const;

    const std::vector<Modifier>& modifiers() const { return modifiers_; }

private:
    std::vector<Modifier> modifiers_;
};

}  // namespace vela
