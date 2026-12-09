// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Three incompressible fluids, two of them miscible (OpenFOAM
// interMixingFoam), on a static mesh:
//
//  * fractions alpha.<phase1> (immiscible with the others) and
//    alpha.<phase2> transported with the volumetric flux plus an interface
//    compression flux cAlpha |phi/|Sf|| nHatf against the other two phases,
//    each kept in [0, 1] by the MULES limiter, with sub-cycles;
//  * phase 2 diffuses into phase 3 with D23 (only where both are present);
//    alpha.<phase3> = 1 - alpha1 - alpha2;
//  * mixture rho and nu from the three phases, surface tension
//    sigma K grad(alpha1) with sigma blended from sigma12 and sigma13 by the
//    phase-2 / phase-3 fractions;
//  * momentum and p_rgh as interFoam's.
//
// See docs/multiphase.md for the mapping to OpenFOAM and what is refused.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class InterMixingSolver : public InterSolver {
public:
    InterMixingSolver(const std::string& caseDir, std::ostream& log);
    ~InterMixingSolver() override;

    void step() override;

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // incompressibleThreePhaseMixture::calcNu, then the interface.
    void correctMixture() override;
    void updateRho() override;
    // alphaEqnSubCycle.H and alphaEqn.H.
    void solveMixingAlphas(bool finalIter);
    void mixingAlphaEqn(scalar dt, bool finalIter);
    // interpolate(sigma K) snGrad(alpha1) - ghf snGrad(rho).
    fv::surfaceScalarField pRghFaceForce() const override;
    void alphaCourantNumber(scalar& mean, scalar& max) const override;
    // alpha3 = 1 - alpha1 - alpha2 with OpenFOAM's assignment semantics
    // (forced on every patch at start-up).
    void updateAlpha3(bool forced);
    void logMixingFractions();
    // createFields.H with the three-phase mixture.
    void initMixingFields();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;

private:
    void readMixing();
    std::string phase3_;
    scalar rho3_ = 0, nu3_ = 0, sigma12_ = 0, sigma13_ = 0, D23_ = 0;
    io::FieldData alpha2data_, alpha3data_;
    std::unique_ptr<fv::volScalarField> alpha3_;
    // alpha2 at the start of the time step (or sub-cycle), for ddt(alpha2).
    Array<scalar> alpha2Old_;
};

}  // namespace vela::solvers
