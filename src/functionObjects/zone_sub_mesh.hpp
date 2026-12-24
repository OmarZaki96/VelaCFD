// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// A sub-mesh of cell zones for function objects, as OpenFOAM v2412's
// Detail::zoneSubSet (the `cellZones` and `nLayers` entries of
// momentumError): the cells of the selected zones, grown by nLayers layers
// of face neighbours (haloToCell), made into a mesh of their own as
// fvMeshSubset does. The original patches keep their kept faces, in order;
// the exposed internal faces form a last patch oldInternalFaces of type
// empty, so the finite-volume operators on the sub-mesh see nothing there.
// Fields are interpolated to it as fvMeshSubset::interpolate does (cells
// and faces copied; exposed faces left out) and results are mapped back
// onto the zones' cells (zero elsewhere and in the halo cells), as
// zoneSubSet::mapToZone.

#include <memory>
#include <string>
#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::functionObjects {

class ZoneSubMesh {
public:
    // `zones`: names or regular expressions of cell zones (OpenFOAM
    // wordRes); `where` prefixes the error messages.
    ZoneSubMesh(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<std::string>& zones,
                label nLayers, const std::string& where);
    ~ZoneSubMesh();

    const fv::FvContext& context() const { return *ctx_; }
    const PolyMesh& polyMesh() const { return *poly_; }
    label nCells() const { return static_cast<label>(cellMap_.size()); }

    // A field of the base mesh on the sub-mesh: cells and kept faces copied,
    // every patch calculated (empty on oldInternalFaces). Patch values are
    // taken as they are, not re-evaluated, as OpenFOAM's interpolate(vf,
    // false) with the conditions' values.
    template <class T>
    fv::VolField<T> interpolate(const fv::VolField<T>& f, const std::string& name) const;
    // A face flux of the base mesh on the sub-mesh (kept faces).
    fv::surfaceScalarField interpolate(const fv::surfaceScalarField& f) const;
    // Sub-mesh cell values onto the base mesh's cells of the zones (zero
    // elsewhere and in the halo cells).
    template <class T>
    std::vector<T> mapToZone(const fv::VolField<T>& sub, label nBaseCells) const;

private:
    std::vector<label> cellMap_;  // sub cell -> base cell
    std::vector<char> halo_;      // per sub cell: added by nLayers
    std::vector<label> faceMap_;  // sub face -> base face (kept faces)
    std::unique_ptr<PolyMesh> poly_;
    std::unique_ptr<FvMesh> fvMesh_;
    std::unique_ptr<fv::FvContext> ctx_;
};

}  // namespace vela::functionObjects
