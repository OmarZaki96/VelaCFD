// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two incompressible phases as one mixture with the drift-flux approximation
// for their relative motion (OpenFOAM driftFluxFoam), on a static mesh: the
// settling of a dispersed phase (sludge) in a continuous one (water).
//
//  * the dispersed-phase fraction alpha.<phase1> is transported by the
//    mixture flux plus the relative flux phir = flux(Udm), with MULES
//    (explicit or semi-implicit) bounded by [0, alphaMax], then diffused by
//    the eddy viscosity (laplacian(nut, alpha));
//  * Udm, the dispersed phase's velocity relative to the mixture, from the
//    `simple` or `general` relative velocity model;
//  * mixture viscosity from the `plastic`, `BinghamPlastic` or `slurry`
//    model on the continuous phase's viscosity;
//  * momentum on the mixture density with the diffusion stress
//    div(tauDm), and interFoam's p_rgh equation without surface tension;
//  * one compressible turbulence model on the mixture (kEpsilon,
//    buoyantKEpsilon, ...).
//
// The VOF solvers' MULES and pressure pieces are inherited; see
// docs/multiphase.md.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class DriftFluxSolver : public InterSolver {
public:
    DriftFluxSolver(const std::string& caseDir, std::ostream& log);
    ~DriftFluxSolver() override;

    void step() override;

    const fv::volVectorField& Udm() const { return *Udm_; }
    const fv::volScalarField& mu() const { return *mu_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // relativeVelocityModel::correct: Udm on cells and calculated patches.
    void correctUdm();
    void correctUdm13();
    // alphaEqnSubCycle.H: MULES (with sub-cycles), the turbulent diffusion
    // of alpha1, rhoPhi and rho.
    void solveDriftAlpha(bool finalIter);
    void diffuseAlpha(fv::surfaceScalarField& alphaPhi);
    // incompressibleTwoPhaseInteractingMixture::correct: mu from the
    // mixture viscosity model; nu = mu/rho for the momentum equation.
    void correctMixture() override;
    void correctDriftMixture();
    void updateRho() override;
    // + fvc::div(tauDm) in the momentum equation.
    void addMomentumTerms(fv::fvVectorMatrix& UEqn) override;
    void rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho) override;
    fv::surfaceScalarField pRghFaceForce() const override;
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;
    void initDriftFields();

protected:
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return mu_.get(); }
    const fv::volScalarField* laminarViscosityField() const override { return nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return *rhoPhi_; }
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readDrift();

    enum class Viscosity { plastic, BinghamPlastic, slurry };
    Viscosity viscosity_ = Viscosity::plastic;
    // plastic: coeff, exponent, muMax; BinghamPlastic: also the yield stress
    // BinghamCoeff, BinghamExponent, BinghamOffset.
    scalar plasticCoeff_ = 0, plasticExponent_ = 0, muMax_ = 0;
    scalar binghamCoeff_ = 0, binghamExponent_ = 0, binghamOffset_ = 0;
    scalar nuc_ = 0;  // continuous phase (Newtonian)
    // Relative velocity: simple Udm = (rhoc/rho) V0 10^(-a max(alphad, 0)),
    // general (rhoc/rho) V0 (exp(-a m) - exp(-a1 m)), m = max(alphad -
    // residualAlpha, 0).
    bool generalUdm_ = false;
    Vec3 V0_{};
    // OpenFOAM 13 incompressibleDriftFlux: Udm = (rhoc/rho) Vc f(alphad)
    // (g - U & grad(U)), formed after the alpha equation and the mixture;
    // the alpha flux is flux(phi + phir, alpha) with OpenFOAM 13's MULES.
    bool of13_ = false;
    bool diffusionFinal_ = false;
    scalar Vc_ = 0;
    scalar a_ = 0, a1_ = 0, residualAlpha_ = 0;

    io::FieldData UdmData_;
    std::unique_ptr<fv::volVectorField> Udm_;
    // 1 on boundary faces of calculated Udm patches (the others hold zero).
    Array<scalar> UdmCalculated_;
    std::unique_ptr<fv::surfaceScalarField> phir_;
    long long stepCount_ = 0;
};

}  // namespace vela::solvers
