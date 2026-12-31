// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fireFoam (OpenFOAM v1912): transient buoyant reacting flow for fires and
// turbulent diffusion flames, solved for p_rgh with the reference pressure
// pRef, a singleStepReactingMixture and its combustion models (EDM,
// infinitelyFastChemistry), radiation (fvDOM, P1) before the energy
// equation, and the optional hydrostatic initialisation of p_rgh. The
// clouds fvModel of OpenFOAM 13/14 (water sprays) enters through
// CompressibleSolver's foundation cloud (v1912 to v2606's reactingCloud1
// must be inactive); a pyrolysis region (pyrolysis.hpp)
// and a thermal surface film over it (surface_film.hpp, coupled through
// filmPyrolysisRadiativeCoupledMixed) evolve before the gas.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/pyrolysis.hpp"
#include "vela/solvers/reacting.hpp"
#include "vela/solvers/single_step.hpp"
#include "vela/solvers/surface_film.hpp"

namespace vela::solvers {

// FSD: Cv, ftVarMin; relaxation C, alpha; the fuel's consumptionSpeed.
// At namespace scope: device lambdas cannot capture private member types.
struct FsdCoeffs {
    scalar Cv = 0, ftVarMin = 0, C = 0, alpha = 0, omega0 = 0, eta = 0, sigmaExt = 0, omegaMin = 0;
};

class FireSolver : public ReactingSolver {
public:
    FireSolver(const std::string& caseDir, std::ostream& log);
    ~FireSolver();
    int run() override;
    void step();

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // combustion->correct() (wFuel) and Qdot = combustion->Qdot().
    void correctCombustion() override;
    // == combustion->R(Yi).
    void addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) override;
    void updateSemiImplicitQdot() override;
    // OpenFOAM 13/14 clouds fvModel (water sprays): SU(U).
    void addMomentumSource(fv::fvVectorMatrix& UEqn) override { addFoundationCloudMomentum(UEqn); }
    // EEqn == Qdot.
    void addEnergySource(fv::fvScalarMatrix& E) override;
    // fireFoam's pEqn.H.
    void correctPressureFire(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // p = p_rgh + rho gh + pRef (cells and boundary faces).
    void thermoPressureFromPRgh(const fv::volScalarField& pRgh);
    // phrghEqn.H: hydrostatic initialisation of p_rgh from ph_rgh.
    void hydrostaticInitialisation();
    // FSD::calculateSourceNorm: ft, the flame-area reaction rate (FSDomega,
    // relaxation model) and wFuel.
    void correctFSD();
    // The coupling of the gas to the pyrolysis region (solvePrimaryRegion
    // true with an active zone).
    void coupleToPyrolysis();
    void updateGasCoupling();
    std::vector<double> gasKappaEff(label patchi) const;
    Pyrolysis::GasPatchData gasPatchData(label patchi) const;
    // The surface film (thermoSingleLayer over the pyrolysis panel): its
    // phase-change sources of the last step (surfaceFilm.Srho() into
    // rhoEqn, pEqn and the vapour specie, Sh() into the energy) and its
    // view for filmPyrolysisRadiativeCoupledMixed.
    void updateFilmSources();
    void addFilmSource(fv::fvScalarMatrix& eqn, const Array<scalar>& src) const;
    Pyrolysis::FilmPatchData filmPatchData(label gasPatch) const;
    void coupleFilmVelocity();

protected:
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    FsdCoeffs fsd_;
    io::FieldData fsdOmegaData_;
    std::unique_ptr<fv::volScalarField> fsdOmega_, ft_;
    long long fsdTimeIndex_ = -1;
    bool fsdFinal_ = false;      // final outer iteration (FSDomegaFinal solver)
    bool qrRegistered_ = false;  // qr added to the field registry
    std::unique_ptr<SingleStepCombustion> combustion_;
    scalar pRef_ = 0;
    io::FieldData phRghData_;
    std::unique_ptr<fv::volScalarField> phRgh_;
    // constant/pyrolysisZones and additionalControls.
    std::unique_ptr<Pyrolysis> pyrolysis_;
    bool solvePrimary_ = true, solvePyrolysis_ = true;
    struct GasCoupling {
        label patch = -1;
        bool qr = false;  // refGrad takes the gas's radiative flux
        // filmPyrolysisRadiativeCoupledMixed: wet/dry thicknesses, the
        // convective scaling and the refGradient it keeps.
        bool film = false;
        double dry = 0, wet = 0, scaling = 1;
        std::vector<double> refGrad;
    };
    std::vector<GasCoupling> gasCouplings_;
    std::unique_ptr<SurfaceFilm> film_;
    Array<scalar> filmSrho_, filmSh_, filmSrcV_;
};

}  // namespace vela::solvers
