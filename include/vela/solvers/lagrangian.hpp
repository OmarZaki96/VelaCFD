// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Lagrangian particle solvers:
//   IcoUncoupledKinematicParcelSolver  icoUncoupledKinematicParcelFoam:
//     one kinematic cloud moved through a given (frozen) velocity field.
//   UncoupledKinematicParcelSolver  uncoupledKinematicParcelFoam: the
//     same with a compressible carrier (psiThermo): rho and mu from the
//     thermo at the start, k and epsilon of the (never corrected)
//     turbulence model for the dispersion models.

#include <memory>
#include <string>
#include <vector>

#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class IcoUncoupledKinematicParcelSolver : public IncompressibleSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();

    // movingMesh: icoUncoupledKinematicParcelDyMFoam (the mesh of a
    // dynamicMeshDict moves each step before the cloud evolves).
    IcoUncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    ~IcoUncoupledKinematicParcelSolver() override;
    int run() override;
    bool runsCloudsModel() const override { return functionsModule_; }

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    std::unique_ptr<fv::volScalarField> rho_, mu_;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_;
    // KinematicCloud::patchData: U's boundary values and fixesValue flags.
    void updateWallVelocity();
    void moveMeshAndCloudGeometry();
    void updateAmiCrossing();
    // The couple rays' mesh points at the previous update (the start of the
    // step).
    std::vector<Vec3> rayPointsPrev_;
};

// icoUncoupledKinematicParcelDyMFoam.
// KinematicCloud::patchData: hands U's boundary values and fixesValue flags to
// the cloud (the wall velocity of the rebound models on moving meshes).
// lazyOld: U.oldTime() is created only when a wall hit asks for it (solvers
// that never otherwise use it); else the old level is the previous call's
// (U's wall values change only when the mesh moves).
// The receiving face of each cyclicAMI face for particles that cross it
// (refuses tracking across other cyclic patches); again after each move.
// refuseOtherCyclics: refuse other cyclic types (cyclicSlip, cyclicACMI, ...)
// up front; false leaves them to stop the move of a parcel that reaches one.
void setAmiCrossing(const PolyMesh& pm, const FvMesh& fm, lagrangian::TrackMesh& tm, bool refuseOtherCyclics = true);
// The carrier acceleration and vorticity of the cloud's pressureGradient,
// virtualMass and SaffmanMeiLiftForce forces, from U as the cloud's evolve
// finds it (nothing if the cloud has none of them).
void setCloudForceFields(const fv::volVectorField& U, const fv::FvSchemes& schemes, const io::Case& c,
                         lagrangian::KinematicCloud& cloud, const lagrangian::TrackMesh& mesh);
void setCloudWallVelocity(const fv::volVectorField& U, lagrangian::KinematicCloud& cloud, bool lazyOld = true);

class IcoUncoupledKinematicParcelDyMSolver : public IcoUncoupledKinematicParcelSolver {
public:
    IcoUncoupledKinematicParcelDyMSolver(const std::string& caseDir, std::ostream& log)
        : IcoUncoupledKinematicParcelSolver(caseDir, log, true) {}
};

class UncoupledKinematicParcelSolver : public IncompressibleSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();

    // movingMesh: uncoupledKinematicParcelDyMFoam.
    UncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    ~UncoupledKinematicParcelSolver() override;
    int run() override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }

    // Public for nvcc (device lambdas).
    void computeCarrier();
    void readTurbulenceFields(const io::Dictionary& turbulenceProperties);

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    io::FieldData pData_;
    std::unique_ptr<fv::volScalarField> pThermo_, rho_;
    std::unique_ptr<fv::surfaceScalarField> massFlux_;
    std::unique_ptr<thermo::FluidThermo> thermo_;
    // Dispersion: k and epsilon of the RAS model as read (kOmegaSST:
    // epsilon = betaStar k omega).
    std::unique_ptr<fv::volScalarField> k_, epsilon_;
    io::FieldData kData_, epsilonData_;
    Array<scalar> rhoP_, muP_, epsilonC_;
    Array<Vec3> UP_, gradk_;
    void moveMeshAndCloudGeometry();
};

// uncoupledKinematicParcelDyMFoam.
class UncoupledKinematicParcelDyMSolver : public UncoupledKinematicParcelSolver {
public:
    UncoupledKinematicParcelDyMSolver(const std::string& caseDir, std::ostream& log)
        : UncoupledKinematicParcelSolver(caseDir, log, true) {}
};

// kinematicParcelFoam (OpenFOAM v2412): pimpleFoam with one kinematic
// cloud evolved at the start of each time step (after the carrier's last
// one) and, when the cloud is coupled, its momentum source parcels.SU(U) in
// the momentum equation. As v2412, the source is UTrans/(V dt) (semi-
// implicit: - Sp(UCoeff/(V dt), U) + UCoeff/(V dt) U), not divided by
// rhoInf. Static meshes. A kinematicSurfaceFilm cloud couples to the
// finite-area film of a velocityFilmShell wall: before each evolve the
// film's thickness, velocity, density and separated mass (the film loses
// that mass), after it the absorbed parcels' sources.
class KinematicParcelSolver : public PimpleSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();

    KinematicParcelSolver(const std::string& caseDir, std::ostream& log);
    ~KinematicParcelSolver() override;
    void step() override;
    fv::fvVectorMatrix momentumStress(fv::volVectorField& U) override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }
    void writeExtraFiles(const std::string& timeDir) const override;

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    std::unique_ptr<fv::volScalarField> rho_, mu_;
    // OpenFOAM v2606 divides the parcels' momentum source by rhoInf.
    scalar sourceScale_ = 1;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_;
    bool solvePrimary_ = true;  // PIMPLE solvePrimaryRegion (v2412)
    label filmPatch_ = -1;      // the velocityFilmShell patch a kinematicSurfaceFilm couples to
    bool filmAttached_ = false;
    void filmBeforeEvolve();
    void filmAfterEvolve();
};

}  // namespace vela::solvers
