// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// boundaryFoam (OpenFOAM v1912): steady 1D fully developed channel flow
// between two parallel walls. Each step solves divDevReff(U) (its source
// projected on the flow direction) == gradP, corrects U to the mean
// velocity Ubar of transportProperties and gradP to hold it, and updates the
// momentum transport model. Write times add the Reynolds stress R and the
// raw graphs of graphs/<time>/ (Uf, k, epsilon, Rff, Rww, Rfw, u, v, w, uv,
// gammaDot; nu in graphs/<start time>/).

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class BoundarySolver : public IncompressibleSolver {
public:
    BoundarySolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    // The Reynolds stress of a linear eddy-viscosity model,
    // 2/3 k I - nut dev(twoSymm(grad(U))), on cells and boundary faces.
    fv::VolField<SymmTensor> reynoldsStress() const;
    void writeGraphs() const;
    void evaluateNearWall() const;
    Vec3 Ubar_{}, flowDirection_{}, wallNormal_{};
    Vec3 gradP_{};
    label wallPatch_ = -1, wallFace_ = -1;
    std::vector<scalar> y_;  // wall distance along the wall normal, per cell
    std::string nuInstance_;
};

}  // namespace vela::solvers
