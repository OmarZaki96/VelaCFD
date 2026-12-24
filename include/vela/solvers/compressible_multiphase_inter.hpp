// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// N compressible, non-isothermal, immiscible phases with volume-of-fluid
// interfaces (OpenFOAM compressibleMultiphaseInterFoam), on a static mesh:
//
//  * every phase has its own thermo (constant/thermophysicalProperties.
//    <phase>, heRhoThermo with sensibleInternalEnergy), evaluated at the
//    mixture temperature T and pressure p;
//  * the phase fractions are advanced as in multiphaseInterFoam (pairwise
//    compression, MULES limit, limitSum), plus the dilatation sources of
//    every phase (dgdt.<phase>) and the explicit divergence term, without
//    the renormalisation of their sum;
//  * the mixture density follows its own continuity equation, momentum and
//    temperature are solved on it, and the p_rgh equation adds each phase's
//    compressibility weighted by its fraction.
//
// See docs/multiphase.md.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/multiphase_inter.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class CompressibleMultiphaseInterSolver : public MultiphaseInterSolver {
public:
    CompressibleMultiphaseInterSolver(const std::string& caseDir, std::ostream& log);
    ~CompressibleMultiphaseInterSolver() override;

    void step() override;

    const fv::volScalarField& T() const { return *T_; }
    const thermo::FluidThermo& thermo(label i) const { return *thermos_[static_cast<std::size_t>(i)]; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // multiphaseMixtureThermo::solveAlphas with the dilatation sources.
    void solveAlphas(scalar dt) override;
    // Sp and Su of phase i (the others as they stand in the phase loop).
    void phaseAlphaSources(label i, const Array<scalar>& divU, Array<scalar>& Sp, Array<scalar>& Su) const;
    // The mixture viscosity is formed by the temperature equation only.
    void correctMixture() override {}
    // rho = sum_i alpha_i rho_i on cells and boundary faces.
    void mixtureRho(Array<scalar>& cells, Array<scalar>& boundary) const;
    void updateRho() override;
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)).
    void solveContinuity();
    // multiphaseMixtureThermo::correct(): every phase's thermo at T, then
    // mu = sum_i alpha_i mu_i.
    void correctThermo();
    // mu = sum_i alpha_i mu_i (OpenFOAM 13 also after the alpha predictor).
    void mixtureMu();
    // nu = mu/rho with the current mixture density.
    void updateViscosity();
    void solveTemperature(bool finalIter);
    void correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // Phase i's p_rghEqnComp before the fraction weighting: diagonal and
    // source per cell.
    void phaseCompressibility(label i, Array<scalar>& diag, Array<scalar>& source);
    // OpenFOAM 13: contErr = ddt(rho) + div(rhoPhi) (energy and momentum).
    void continuityError();
    void updateKineticEnergy();
    void initCompressibleFields();
    // alphat = rho nut/Prt (alphatWallFunction faces with their own Prt):
    // EddyDiffusivity keeps it, although the temperature equation uses mut.
    void updateAlphat();
    // fvm::ddt(rho, psi) of the turbulence equations, Euler.
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return mu_.get(); }
    const fv::volScalarField* laminarViscosityField() const override { return nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return *rhoPhi_; }

private:
    void readThermo();
    void createAlphat();

    io::FieldData Tdata_, pData_, alphatData_;
    std::unique_ptr<fv::volScalarField> T_, KE_, alphat_;
    scalar Prt_ = 1;
    Array<scalar> alphatWallPrt_;
    std::vector<std::unique_ptr<thermo::FluidThermo>> thermos_;
    // dgdt.<phase>: the dilatation of the last pressure corrector.
    std::vector<std::unique_ptr<fv::volScalarField>> dgdt_;
    scalar pMin_ = 0;
    // OpenFOAM 13 compressibleMultiphaseVoF (constant/phaseProperties layout).
    bool of13_ = false;
    bool of13PrghStarted_ = false;  // a pressure corrector has run
    Array<scalar> pAssignable_, pStaticAssignable_;
    // Old-time values (start of the step, or where OpenFOAM first stores
    // them during the first step).
    Array<scalar> Told_, KEold_, pRghOld_;
    std::vector<Array<scalar>> rhoOld_;
    Array<scalar> contErr_;
    long long stepCount_ = 0;
};

}  // namespace vela::solvers
