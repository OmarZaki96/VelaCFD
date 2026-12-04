// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two compressible, non-isothermal, immiscible fluids with a volume-of-fluid
// interface (OpenFOAM compressibleInterFoam), on a static mesh:
//
//  * each phase has its own thermo (constant/thermophysicalProperties.<phase>,
//    heRhoThermo), evaluated at the mixture temperature T;
//  * the phase fraction is transported as in interFoam, plus the
//    compressibility sources Sp, Su and alpha1 div(phi) (alphaSuSp.H) from
//    the dilatation dgdt of the last pressure corrector;
//  * momentum on the mixture density with the continuity error removed, a
//    temperature equation with the pressure work and kinetic energy terms,
//    and a p_rgh equation that adds each phase's compressibility.
//
// The interFoam pieces (alpha transport, interface, surface tension,
// gravity) are inherited; see docs/multiphase.md.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class CompressibleInterSolver : public InterSolver {
public:
    CompressibleInterSolver(const std::string& caseDir, std::ostream& log);
    ~CompressibleInterSolver() override;

    void step() override;

    const fv::volScalarField& T() const { return *T_; }
    const thermo::FluidThermo& thermo1() const { return *thermo1_; }
    const thermo::FluidThermo& thermo2() const { return *thermo2_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // rho = alpha1 rho1 + alpha2 rho2 on cells and boundary faces.
    void updateRho() override;
    // The interface only: the mixture viscosity is formed for the momentum
    // equation from the phases' thermo.
    void correctMixture() override;
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    // rhoPhi = alphaPhi10 (rho1f - rho2f) + phiRho rho2f.
    void rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho) override;
    // contErr = ddt(rho) + div(rhoPhi), after the phase fraction.
    void continuityError();
    // nu = mu/rho with mu = alpha1 mu1 + alpha2 mu2 (the laminar stress).
    void updateViscosity();
    // TEqn.H, then the phases' thermo at the new temperature.
    void solveTemperature(bool finalIter);
    // pEqn.H.
    void correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // K = |U|^2/2.
    void updateKineticEnergy();
    // createFields.H.
    void initCompressibleFields();
    // One phase's part of the p_rgh equation (p_rghEqnComp): the diagonal
    // and source per cell, with pos(alpha) applied.
    void phaseCompressibility(int phase, Array<scalar>& diag, Array<scalar>& source);
    // M & p_rgh for a diagonal matrix: (source - diag p_rgh)/(-V).
    void diagonalAction(const Array<scalar>& diag, const Array<scalar>& source, Array<scalar>& out) const;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readThermo();

    io::FieldData Tdata_, pData_;
    std::unique_ptr<fv::volScalarField> T_, KE_;
    std::unique_ptr<thermo::FluidThermo> thermo1_, thermo2_;
    scalar pMin_ = 0;
    // Per cell: the dilatation of the last pressure corrector, the
    // continuity error, and old-time values (start of the step, or, where
    // OpenFOAM first stores them during the first step, that value).
    Array<scalar> dgdt_, contErr_, Told_, KEold_, rho1Old_, rho2Old_, pRghOld_, alpha2Old_;
    // Face flux of phase 2: phi - alphaPhi1 (time-averaged over sub-cycles).
    Array<scalar> alphaPhi2_;
    long long stepCount_ = 0;
};

}  // namespace vela::solvers
