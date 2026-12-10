// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// potentialFreeSurfaceFoam: incompressible PIMPLE on p_gh = p - g.C, the
// free surface carried by the waveSurfacePressure condition of p_gh (the
// wave height zeta on the patch, moved by the face flux, sets p_gh =
// -g.zeta). p (kinematic) = p_gh + g.C and the wave height field zeta are
// written with the solution. Laminar, RAS or LES; MRF and fvOptions as
// pimpleFoam.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class PotentialFreeSurfaceSolver : public PimpleSolver {
public:
    PotentialFreeSurfaceSolver(const std::string& caseDir, std::ostream& log);
    ~PotentialFreeSurfaceSolver() override;
    void step() override;

    // p = p_gh + g.C, assigned as OpenFOAM's field assignment (public: nvcc
    // allows no device lambdas in private member functions).
    void updateStaticPressure();
    // p_gh = p - g.C at start-up.
    void initialisePGh();
    // Copies the waveSurfacePressure conditions' zeta into the field zeta.
    void syncZeta();

protected:
    // dynamicMesh: potentialFreeSurfaceDyMFoam (a moving mesh, the face
    // velocity Uf, CorrectPhi with interpolate(rAU) at the start and after
    // each move).
    PotentialFreeSurfaceSolver(const std::string& caseDir, std::ostream& log, bool dynamicMesh);
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    io::FieldData pStaticData_, zetaData_;  // p (kinematic) is the base's pStatic_
    bool zetaFromFile_ = false;
    std::unique_ptr<fv::volVectorField> zeta_;
};

// potentialFreeSurfaceDyMFoam: the same equations on a moving mesh
// (dynamicMotionSolverFvMesh). rAU = 1/A of the last pressure corrector is
// a field (read if present, written), interpolated by CorrectPhi.
class PotentialFreeSurfaceDyMSolver : public PotentialFreeSurfaceSolver {
public:
    PotentialFreeSurfaceDyMSolver(const std::string& caseDir, std::ostream& log)
        : PotentialFreeSurfaceSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
