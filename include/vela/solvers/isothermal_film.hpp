// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_matrix.hpp"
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
class IsothermalFilmSolver : public IncompressibleSolver {
public:
    IsothermalFilmSolver(const std::string& caseDir, std::ostream& log);
    ~IsothermalFilmSolver() override;
    int run() override;
    void step();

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
    label surfacePatch_ = -1;
    Array<scalar> contErr_, alpha0_, rho0_;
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
    scalar maxCo_ = 0;
    double maxDeltaT_ = 1e300;
    bool adjustTimeStep_ = false;
    double cumulativeContErr_ = 0;
};

}  // namespace vela::solvers
