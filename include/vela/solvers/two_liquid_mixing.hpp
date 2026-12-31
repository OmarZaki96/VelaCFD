// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two miscible incompressible liquids (OpenFOAM twoLiquidMixingFoam), on a
// static mesh: the fraction alpha.<phase1> is transported by explicit MULES
// (no interface compression), with sub-cycles, then diffused with
// Dab + alphatab nut; mixture density and viscosity as interFoam's, the
// viscosity formed once per time step before the alpha equation; momentum
// and p_rgh as interFoam's without surface tension. See docs/multiphase.md.

#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class TwoLiquidMixingSolver : public InterSolver {
public:
    TwoLiquidMixingSolver(const std::string& caseDir, std::ostream& log);
    ~TwoLiquidMixingSolver() override;

    void step() override;

protected:
    bool readsWrittenRho() const override { return false; }

public:
    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // incompressibleTwoPhaseMixture::correct (the viscosity only; there is
    // no interface), once per time step.
    void correctMixture() override;
    void correctMixingViscosity();
    // alphaEqnSubCycle.H and alphaDiffusionEqn.H.
    void solveMixingAlpha();
    void diffuseAlpha();
    fv::surfaceScalarField pRghFaceForce() const override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readMixing();
    scalar Dab_ = 0, alphatab_ = 0;
};

}  // namespace vela::solvers
