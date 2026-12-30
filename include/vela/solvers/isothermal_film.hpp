// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_matrix.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

// OpenFOAM 13's isothermalFilm solver module: a liquid film on a mesh one
// cell thick whose filmWall patch lies against the wall. The film volume
// fraction alpha = delta/(V/A) is transported with the mass flux
// alphaRhoPhi; the momentum equation carries the alpha-weighted Stokes
// stress (filmWall faces take the delta coefficient 1/(delta/2 + 1e-8)),
// the capillary pressure -laplacian(sigma, delta), the external pressure p,
// gravity and the contact-line force of filmContactAngle walls; the
// pressure corrector of other solvers is an implicit alpha corrector here.
// Fields: delta, U, p, T (heRhoThermo, the film's thermo is not solved);
// written: delta, alpha, U, phi, alphaRhoPhi.
//
// `thermal`: OpenFOAM 13's film module, which also solves the film energy
//   ddt(alpha, rho, he) + div(alphaRhoPhi, he) - Sp(contErr, he)
//     - laplacian(alpha kappa/Cpv, he) = 0
// (unityLewisFourier) after the momentum predictor. `region`: a region of a
// foamMultiRun case, driven by the multi-region solver.
class IsothermalFilmSolver : public IncompressibleSolver {
public:
    IsothermalFilmSolver(const std::string& caseDir, std::ostream& log, const std::string& region = {},
                         bool thermal = false);
    ~IsothermalFilmSolver() override;
    int run() override;
    void step();

    // foamMultiRun stages of one outer corrector (OpenFOAM's solver
    // interface): beginStep() at the start of a time step, then
    // prePredictor, momentumPredictor, thermophysicalPredictor,
    // pressureCorrector of every outer corrector.
    void beginStep();
    void prePredictor();
    void thermophysicalPredictor(bool final);
    void pressureCorrector(bool final);
    // The largest time step the film allows (maxCo, maxDeltaT); 1e300 if
    // not limited.
    double maxDeltaT(scalar co) const;
    bool adjustTimeStep() const { return adjustTimeStep_; }
    // Called before the energy equation is assembled (coupled walls).
    void setBeforeEnergy(std::function<void()> f) { beforeEnergy_ = std::move(f); }
    // Called whenever the film takes the external pressure (OpenFOAM pe()):
    // mappedFilmPressure surfaces map the fluid's pressure here.
    void setBeforePe(std::function<void()> f) { beforePe_ = std::move(f); }
    fv::volScalarField& pressureField() { return *p_; }
    const fv::volScalarField& density() const { return *rho_; }
    // Called after each thermo correction.
    void setAfterThermo(std::function<void()> f) { afterThermo_ = std::move(f); }
    thermo::FluidThermo& thermo() { return *thermo_; }
    const fv::FvContext& context() const { return *ctx_; }
    void writeRegionFields() { writeFields(); }
    using IncompressibleSolver::regionIncrementTime;
    void solveEnergy(bool final);

    // The parts of one PIMPLE iteration (public for the device lambdas).
    void continuityPredictor();
    void correctContinuityError();
    void correctDelta();
    void momentumPredictor(bool final);
    void correctAlpha(bool final, label nCorr);
    struct FaceTerms;
    FaceTerms faceTerms();
    fv::surfaceScalarField faceForce(bool momentum);
    void removeNormal();
    void continuityErrors(bool finalIter);
    void courantNumber(scalar& mean, scalar& max) const override;
    void updateFilmDeltaCoeffs();
    Array<Vec3> contactForce() const;
    // filmGauss gradient of a field (cells and boundary faces).
    template <class T>
    fv::VolField<GradType<T>> filmGrad(const fv::VolField<T>& vf, const Array<T>& boundaryValues) const;
    // The Stokes stress of the film momentum equation.
    fv::fvVectorMatrix divDevTau();
    // Face values zeroed on the film wall and surface patches.
    void constrainFaces(Array<scalar>& faceValues) const;

    const fv::volScalarField& delta() const { return *delta_; }
    const fv::volScalarField& alpha() const { return *alpha_; }

    // OpenFOAM 13 filmCloudTransfer fvModel (constant/<region>/fvModels):
    // the parcels a cloud of the neighbouring fluid region gives the film.
    bool cloudTransfer() const { return cloudTransfer_; }
    label surfacePatch() const { return surfacePatch_; }
    // Face owners in FvMesh numbering (coupled faces before the boundary).
    const std::vector<label>& hostOwner() const { return hostOwner_; }
    // resetFromCloudFields + parcelFromCloud after a cloud evolve: per face
    // of the surface patch, the mass, momentum and energy the cloud put on
    // its neighbour face, each divided by that face's area. The film's
    // sources are then these over VbyA and deltaT, in the surface faces'
    // cells (alpha, U and he; the normal momentum goes into pe).
    void setCloudTransfer(const std::vector<scalar>& massByArea, const std::vector<Vec3>& momentumByArea,
                          const std::vector<scalar>& energyByArea);
    // The film's p internal field += VbyA (nHat & the momentum source).
    void addCloudPressure();
    // filmCloudTransfer ejection (model dripping): correct() after a cloud
    // evolve (fvModels.correct), and the ejected parcels per face of the
    // surface patch (mass V deltaT alpha rho rate, diameter, and the face
    // cell's U, rho, T, Cp) that the cloud takes at its next evolve.
    bool ejecting() const { return ejection_; }
    void correctEjection();
    struct Ejected {
        std::vector<double> mass, d, rho, T, Cp;
        std::vector<Vec3> U;
    };
    Ejected ejectedToCloud() const;
    // OpenFOAM 13 filmVoFTransfer (the film side of a compressibleVoF
    // region's VoFFilmTransfer). correct(): transferRate = coeff/deltaT in
    // the surface faces' cells where delta > 2 deltaFactorToVoF/
    // deltaCoeffsVoF or alphaVoF > alphaToVoF (per surface face, the VoF
    // patch values mapped to it). The VoF's rates (VoFFilmTransfer::
    // rho/he/UTransferRate, per surface face) become the film's explicit
    // sources over the cells' volumes, and the transfer rate its implicit
    // loss (fvm::Sp(rho rate, alpha), Sp(alpha rho rate, he|U)).
    bool vofTransfer() const { return vofTransfer_; }
    void correctVoFTransfer(const std::vector<scalar>& alphaVoF, const std::vector<scalar>& deltaCoeffsVoF);
    void setVoFTransferRates(const std::vector<scalar>& mass, const std::vector<scalar>& energy,
                             const std::vector<Vec3>& momentum);
    // filmVoFTransfer::TransferRate per surface face: alpha rate V f, with
    // f = rho, rho he, rho U of the film.
    void vofTransferRates(std::vector<scalar>& mass, std::vector<scalar>& energy, std::vector<Vec3>& momentum) const;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readFilmProperties();
    void initFilmMesh();
    void setDeltaTFilm(bool initial, scalar co);

    std::unique_ptr<thermo::FluidThermo> thermo_;
    io::FieldData deltaData_, alphaData_, alphaRhoPhiData_;
    std::unique_ptr<fv::volScalarField> delta_, alpha_, rho_, alphaRhoNu_;
    std::unique_ptr<fv::surfaceScalarField> alphaRhoPhi_;
    // Film geometry: wall-face normal and area of each cell, V/A (cells and
    // boundary faces, zero gradient).
    Array<Vec3> nHat_;
    Array<scalar> magSfWall_, VbyA_, VbyAb_;
    // 1 on the faces of filmWall and filmSurface patches (boundary faces).
    Array<scalar> filmFace_;
    std::vector<label> wallPatches_;
    // Face owners/neighbours in the FvMesh numbering (host copies).
    std::vector<label> hostOwner_, hostNeighbour_;
    label surfacePatch_ = -1;
    Array<scalar> contErr_, alpha0_, rho0_, he0_;
    Array<Vec3> U0_;
    std::unique_ptr<fv::fvVectorMatrix> UEqn_;
    scalar sigma_ = 0, deltaWet_ = 0;
    Vec3 g_{};
    // filmContactAngle walls (gravitational model; angles in radians).
    struct ContactAngle {
        label patch = -1;
        scalar theta0 = 0, thetaAdv = 0, thetaRec = 0, gTheta = 1;
    };
    std::vector<ContactAngle> contactAngles_;
    // Device data of contactForce, built on first use: per cell the last
    // contact-angle face that owns it (-1: none), per such face its angle
    // coefficients and its edge vectors.
    struct ContactData {
        label nCells = -1;
        Array<label> cellFace;     // per cell: index into the faces below
        Array<label> face;         // mesh face
        Array<scalar> coeffs;      // theta0, thetaRec, thetaAdv, gTheta
        Array<label> edgeOffsets;  // CSR into edges
        Array<Vec3> edges;
    };
    mutable ContactData contact_;
    // Static boundary masks of faceTerms (alpha zeroGradient 1, symmetry 2)
    // and correctAlpha (U fixed 1, symmetry 2), built on first use.
    Array<scalar> alphaSnGradMask_, fixedUMask_, nonAssignableU_;
    // OpenFOAM 14 (controlDict banner): the release's film forms.
    bool foundation14_ = false;
    scalar maxCo_ = 0;
    double maxDeltaT_ = 1e300;
    bool adjustTimeStep_ = false;
    double cumulativeContErr_ = 0;
    bool thermal_ = false;
    std::function<void()> beforeEnergy_, afterThermo_, beforePe_;
    bool cloudTransfer_ = false, cloudTransferred_ = false;
    // Per cell: the cloud's sources over VbyA (to be divided by deltaT).
    Array<scalar> cloudAlpha_, cloudHe_;
    Array<Vec3> cloudU_;
    // dripping: deltaStable, minParticlesPerParcel, the parcel size
    // distribution; per cell the ejection rate [1/s] and diameter.
    bool ejection_ = false, correctEjection_ = false;
    double deltaStable_ = 0;
    label minParticlesPerParcel_ = 1;
    lagrangian::Distribution13 dripDist_;
    Array<scalar> ejRate_;
    std::vector<double> ejDiameter_, magSfH_;
    // filmVoFTransfer: its coefficients. The VoF's rates use the cloud
    // source arrays as rates per volume (not per time step); with a cloud
    // too (filmCloudTransfer) the arrays hold the sum of the cloud's
    // sources over deltaT and the VoF's rates, each kept here per cell.
    bool vofTransfer_ = false;
    double deltaFactorToVoF_ = 1, alphaToVoF_ = 0.5, vofRateCoeff_ = 0.1;
    std::vector<scalar> cloudPartA_, cloudPartE_, vofPartA_, vofPartE_;
    std::vector<Vec3> cloudPartU_, vofPartU_;
    void assignTransferSources();
    // The divisor of the cloud source arrays: deltaT for a cloud's
    // per-step sources, 1 for the VoF transfer's rates.
    scalar cloudDt() const { return vofTransfer_ ? scalar(1) : static_cast<scalar>(time_->deltaT()); }
};

// OpenFOAM 13's film module (`solver film;`): the thermal film.
class FilmSolver : public IsothermalFilmSolver {
public:
    FilmSolver(const std::string& caseDir, std::ostream& log) : IsothermalFilmSolver(caseDir, log, {}, true) {}
};

}  // namespace vela::solvers
