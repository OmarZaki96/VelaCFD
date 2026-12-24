// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's geometric interface schemes MPLIC and PLIC for the face
// values of a phase fraction (div(phi,alpha) Gauss MPLIC | PLIC <scheme>).
// In every cell with tol < alpha < 1 - tol (tol 1e-6) the cell is cut by
// the iso-surface of the point-interpolated phase fraction whose submerged
// volume matches the cell's alpha: the iso-value is found from a cubic fit
// of the cut volume over the cell's point values. PLIC tries a single cut;
// MPLIC also walks multiple cuts across the faces and, when the match is
// still more than 10% off, cuts the cell's tetrahedra (cell centre and face
// triangle fans). The cell's outflow faces (phi >= 0 seen from the cell)
// then take the submerged fraction of their area; the other faces keep the
// base scheme's value (upwind for MPLIC, the given scheme for PLIC).
// The quirks of OpenFOAM 13 are kept on purpose (results then agree to
// round-off): a cell's point minimum and maximum start from the mesh's
// point 0 and skip the cell's lowest-numbered point, and a cut
// tetrahedron's volume replaces the sub-volume collected before it.
// The work is done on the host, serially, in PolyMesh face numbering.
#pragma once

#include <vector>

#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv {

class Mplic {
public:
    Mplic(const PolyMesh& mesh, const MeshGeometry& geometry);

    // Overwrites faceAlpha (one value per PolyMesh face, the base scheme's)
    // on the faces the cut cells correct. multiCut: MPLIC (else PLIC).
    void correct(const std::vector<scalar>& alpha, const std::vector<scalar>& pointAlpha,
                 const std::vector<scalar>& phi, bool multiCut, std::vector<scalar>& faceAlpha) const;

    const PolyMesh& mesh() const { return mesh_; }

private:
    const PolyMesh& mesh_;
    const MeshGeometry& geo_;
    // OpenFOAM's cells(): owned faces in ascending order, then the
    // neighboured ones; cellPoints(): ascending.
    std::vector<label> cellFaceOffsets_, cellFaces_;
    std::vector<label> cellPointOffsets_, cellPoints_;
    std::vector<scalar> magSf_;
};

}  // namespace vela::fv
