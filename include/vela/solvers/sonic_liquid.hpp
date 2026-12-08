// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// sonicLiquidFoam (OpenFOAM v1912): transient PIMPLE for a compressible
// liquid with constant compressibility, laminar and isothermal. The density
// is rho = rhoO + psi p with rhoO = rho0 - psi p0 (rho0, p0 and psi from
// constant/thermodynamicProperties) and the viscosity mu is constant
// (constant/transportProperties). phi is the mass flux; there is no
// thermophysical model and no momentum transport model.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class SonicLiquidSolver : public IncompressibleSolver {
public:
    SonicLiquidSolver(const std::string& caseDir, std::ostream& log);
    ~SonicLiquidSolver() override;
    int run() override;

    // Algorithm building blocks. Public because nvcc does not allow device
    // lambdas inside private or protected member functions.
    void step();
    // fvm::ddt(rho, U) + fvm::div(phi, U) - fvm::laplacian(mu, U).
    std::unique_ptr<fv::fvVectorMatrix> assembleMomentumLiquid();
    // One pressure corrector of sonicLiquidFoam.C.
    void correctPressureLiquid(fv::fvVectorMatrix& UEqn, bool finalOuter);
    // solve(fvm::ddt(rho) + fvc::div(phi)).
    void solveRho(bool finalOuter);
    // compressibleContinuityErrs.H of sonicLiquidFoam.
    void continuityErrorsLiquid();
    // rho = rhoO + psi p (cells and boundary faces).
    void rhoFromPressure();
    // Start-up phi = interpolate(rho*U) & Sf (the constructor's, unless read).
    void initLiquidFlux();
    void courantNumberLiquid(scalar& mean, scalar& max) const;
    void writeFieldsLiquid();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return muField_.get(); }

private:
    scalar rho0_ = 0, p0_ = 0, psi_ = 0, rhoO_ = 0, mu_ = 0;
    std::unique_ptr<fv::volScalarField> rho_, muField_;
    // Old-time levels (Euler: the values at the start of the step).
    Array<scalar> rhoOld_, pOld_, phiOld_;
    Array<Vec3> UOld_;
};

}  // namespace vela::solvers
