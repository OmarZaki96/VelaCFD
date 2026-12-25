// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// DPMFoam: transient incompressible flow of a continuous phase carrying one
// kinematic particle cloud, with the volume fraction of the parcels in the
// carrier's equations and two-way momentum coupling (OpenFOAM v1912's
// DPMFoam algorithm, written from its documented equations):
//   alphac = max(1 - theta, 1 - alphaMax) after the cloud has moved,
//   ddt(alphac, Uc) + div(alphac phic, Uc) - Sp(ddt(alphac) + div(alphac phic), Uc)
//     + divDevRhoReff(Uc) == cloud momentum source / rhoc,
//   laplacian(alphacf rAUcf, p) == ddt(alphac) + div(alphacf phiHbyA),
// with the explicit part of the cloud source and gravity in the face
// forces of the pressure corrector.

#include <memory>
#include <string>

#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class DPMSolver : public IncompressibleSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();
    // MPPICFoam: the cloud is an MPPIC cloud (set before construction).
    static bool& mppic();

    // movingMesh: DPMDyMFoam (a dynamicMeshDict moves the mesh at the start
    // of each step; the flux is that of the face velocity Ucf, corrected by
    // CorrectPhi, then made relative to the mesh motion).
    DPMSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    ~DPMSolver() override;
    int run() override;
    // One time step after the time increment (cloud, alphac, PIMPLE loop).
    void step();

    // Algorithm pieces (public for nvcc device lambdas).
    void updateAlphac();
    void cloudSources();
    std::unique_ptr<fv::fvVectorMatrix> assembleUcEqn(bool finalOuter);
    void correctPressureDPM(fv::fvVectorMatrix& UcEqn, bool finalInner);
    // OpenFOAM 13 incompressibleDenseParticleFluid: the cloud drag as an
    // implicit coefficient Dc and an explicit force Fd, with the face form
    // phid = flux(Fd)/(Dcf + small).
    void dragFields13();
    void momentumPredictor13(fv::fvVectorMatrix& UcEqn, bool finalOuter);
    void correctPressure13(fv::fvVectorMatrix& UcEqn, bool finalInner);
    void continuityErrorsDPM();
    // mesh.update() and the cloud's tracking geometry, point interpolation
    // and wall velocities on the moved mesh.
    void moveMeshAndCloudGeometry();
    void updatePointValues();
    // The volume-fraction equation of the implicit MPPIC packing model.
    void implicitPacking(lagrangian::ImplicitPackingData& d);
    bool correctPhi_ = true;  // PIMPLE correctPhi (createDyMControls)

protected:
    void correctPhiContinuityErrors() override { continuityErrorsDPM(); }
    // DPMDyMFoam with correctPhi off: phic = Sf & Ucf, made relative,
    // without the pcorr correction.
    void correctPhiAfterMotion() override {
        if (correctPhi_) IncompressibleSolver::correctPhiAfterMotion();
    }
    bool correctPhiRuns() const override { return correctPhi_; }
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    const fv::surfaceScalarField* findExtraSurfaceField(const std::string& name) const override;
    // OpenFOAM 13 cloud-function fields (<cloud>:alpha, <cloud>:massFlux,
    // ...) as registered fields, refreshed after every evolve.
    void updateCloudFunctionFields();
    std::vector<std::unique_ptr<fv::volScalarField>> cloudFnCells_;
    std::vector<std::unique_ptr<fv::surfaceScalarField>> cloudFnFaces_;
    Array<label> cloudFnPolyFace_;  // ctx.mesh().polyFaces() on the device
    std::uint64_t cloudFnPolyFaceVer_ = 0;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;
    // The continuous phase's momentum transport model (OpenFOAM
    // PhaseIncompressibleTurbulenceModel): rho = alphac, flux alphaPhic,
    // divU = div(phic), nu = the constant laminar viscosity.
    const fv::volScalarField* densityField() const override { return turbulent_ ? alphac_.get() : nullptr; }
    const fv::volScalarField* laminarViscosityField() const override { return turbulent_ ? nucField_.get() : nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return alphaPhic_ ? *alphaPhic_ : *phi_; }
    const fv::surfaceScalarField* turbulenceVolumetricFlux() const override {
        return turbulent_ ? phi_.get() : nullptr;
    }

public:
    // nuEff = nut + nu of the continuous phase (public for nvcc).
    void updateNuEff();
    // fvm::ddt(alphac, psi) for the turbulence equations (public for nvcc).
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;

private:
    bool turbulent_ = false;
    std::unique_ptr<fv::volScalarField> nucField_;
    std::string phase_;
    scalar nuc_ = 0, rhocValue_ = 0, alphacMin_ = 0;
    std::unique_ptr<fv::volScalarField> rhoc_, muc_, alphac_, nuEff_;
    std::unique_ptr<fv::surfaceScalarField> alphacf_, alphaPhic_;
    // ddt(alphac) uses the previous step's alphac; in the first step the old
    // level is created on first use, after the update (zero rate).
    Array<scalar> alphacOld_;
    // Cloud momentum source: the implicit coefficient (diagonal, per cell,
    // already divided by rhoc) and the explicit part per unit volume.
    Array<scalar> cloudDiag_;
    std::unique_ptr<fv::volVectorField> cloudVolSUSu_;
    std::unique_ptr<fv::surfaceScalarField> phicForces_;
    std::unique_ptr<fv::volScalarField> rAUc_;
    std::unique_ptr<fv::surfaceScalarField> rAUcf_;
    bool of13_ = false;
    std::unique_ptr<fv::volVectorField> Fd13_;
    std::unique_ptr<fv::volScalarField> Dc13_;
    std::unique_ptr<fv::surfaceScalarField> Dcf13_, phid13_;
    Array<scalar> V_;

    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    bool pointConstraintsMade_ = false;  // on the first moved mesh
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_;
};

class DPMDyMSolver : public DPMSolver {
public:
    DPMDyMSolver(const std::string& caseDir, std::ostream& log) : DPMSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
