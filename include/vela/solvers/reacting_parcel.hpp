// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// reactingParcelFoam (OpenFOAM v1912): transient compressible reacting flow
// (heRhoThermo, multi-component mixture, reactingFoam's species and
// chemistry) on p_rgh with gravity, and one reacting multiphase parcel
// cloud (constant/reactingCloud1Properties). Per time step: the cloud
// evolves in the carrier of the previous step, then rhoEqn (one outer
// corrector), the PIMPLE outer correctors (momentum, species, energy,
// p_rgh correctors, turbulence) and rho = thermo.rho().
//
// A surface film (vela/solvers/surface_film.hpp) evolves after the cloud;
// without parcels reaching it, it does not act on the gas. With PIMPLE
// solvePrimaryRegion false only the cloud and the film are solved.

#include <memory>
#include <string>
#include <vector>

#include "vela/functionObjects/function_object.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/reacting.hpp"
#include "vela/solvers/surface_film.hpp"

namespace vela::solvers {

class ReactingParcelSolver : public ReactingSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();
    // reactingHeterogenousParcelFoam: the cloud is a
    // ReactingHeterogeneousCloud (set by the app before construction).
    static bool& heterogeneous();

    ReactingParcelSolver(const std::string& caseDir, std::ostream& log) : ReactingParcelSolver(caseDir, log, false) {}
    ~ReactingParcelSolver() override;
    int run() override;
    void step();

    // Building blocks; public because they hold device lambdas (nvcc).
    // EEqn.H: rho (U.g) + Qdot on the right-hand side.
    void addEnergySource(fv::fvScalarMatrix& E) override;
    // parcels.SU(U), parcels.SYi(i, Yi) (two-way coupled clouds).
    void addMomentumSource(fv::fvVectorMatrix& UEqn) override;
    void addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) override;
    // parcels.Srho(rho) of rhoEqn and parcels.Srho() of pEqn (per volume).
    void updateMassSources();
    // The film's phase-change sources of its last step (surfaceFilm.Srho()
    // into rhoEqn, pEqn and the vapour specie, surfaceFilm.Sh() into the
    // energy) and the cloud's part of addSpecieReactionRate.
    void updateFilmSources();
    void addFilmSources(fv::fvScalarMatrix& eqn, const Array<scalar>& src) const;
    void addCloudSpecieSource(fv::fvScalarMatrix& eqn, label specie);
    // The carrier values the cloud reads: Cp, kappa (cells) and the U
    // point values of cellPoint interpolation.
    void updateCloudCarrier();
    void evolveCloud();
    // sprayFoam's time step (SpraySolver).
    void sprayStep();
    // simpleReactingParcelFoam's iteration (SimpleReactingParcelSolver).
    void simpleStep();
    void foundationSimpleStep();
    // coalChemistryFoam's time step (CoalChemistrySolver).
    void coalStep();
    // The clouds' rhoEff (rhoEffLagrangian), pDyn = 0.5 rho |U|^2, and the
    // clouds' radiation absorption and emission for P1.
    void updateCoalFields();
    void updateDispersedRadiation();
    void logTMinMax(bool equals) const;
    // The carrier turbulence the dispersion model reads (k, epsilon).
    void updateCloudTurbulence();

    // Public only because they hold extended __device__ lambdas (nvcc).
    void storeCp13();
    void foundationStep();

protected:
    // spray: sprayFoam (SpraySolver); simple: simpleReactingParcelFoam
    // (SimpleReactingParcelSolver).
    // coal: coalChemistryFoam (CoalChemistrySolver); simple and coalModels:
    // simpleCoalParcelFoam (SimpleCoalParcelSolver).
    // engineMesh: engineFoam (sprayFoam on a layered engine mesh, crank-angle
    // time).
    ReactingParcelSolver(const std::string& caseDir, std::ostream& log, bool spray, bool simple = false,
                         bool coal = false, bool coalModels = false, bool movingMesh = false, bool engineMesh = false);
    // sprayDyMFoam: mesh.update() (and CorrectPhi), then the cloud's
    // tracking geometry, point interpolation and wall velocities follow.
    void moveMeshAndCloudGeometry(bool correctPhi);
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    bool spray_ = false, simple_ = false, coal_ = false, simpleCoal_ = false, engine_ = false;
    // OpenFOAM Foundation multicomponentFluid with a clouds fvModel and no
    // p_rgh (its buoyancy::New): rhoReactingFoam's p corrector with the
    // cloud's mass source, gravity only from the buoyancyForce fvModel (no
    // rho (U & g) in the energy equation), the cloud "cloud".
    bool foundation_ = false;
    void addWriteData(std::vector<io::FieldData>& data) const override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        std::vector<const lagrangian::KinematicCloud*> v;
        if (cloud_) v.push_back(cloud_.get());
        if (limestone_) v.push_back(limestone_.get());
        return v;
    }

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    // coalChemistryFoam: the limestone cloud (basicThermoCloud).
    std::unique_ptr<lagrangian::KinematicCloud> limestone_;
    std::unique_ptr<fv::volScalarField> rhoEffL_, pDyn_;
    Array<scalar> aDisp_, EDisp_, rhoEffTmp_, hsSum_;
    Array<scalar> Cpc_, kappac_, rhoP_, muP_;
    // Coupled clouds: sum of rhoTrans/dt (kg/s) and Srho() (kg/m3/s).
    Array<scalar> rhoSrc_, Srho_;
    // OpenFOAM 13: thermo.Cp() as the last thermo.correct() left it (before
    // the species solve), for the semi-implicit enthalpy source.
    Array<scalar> Cp13_;
    // Film phase change: Srho and Sh per cell, V Srho, and the cloud's plus
    // the film's Srho (pEqn).
    Array<scalar> filmSrho_, filmSh_, filmSrcV_, SrhoAll_, filmWallMass_;
    Array<label> filmFacesB_;  // evolveCloud: the film faces (boundary numbering)
    Array<Vec3> filmUw_;
    // OpenFOAM 13 massSource fvModels: mass rate per cell (kg/s), and the
    // clouds' continuity source plus it.
    Array<scalar> massSrc_, massAll_;
    Array<Vec3> UP_;
    Array<scalar> epsilonC_;  // kOmegaSST: epsilon = betaStar k omega
    // gradientDispersionRAS: grad(k) of the current evolve.
    Array<Vec3> gradk_;
    long long gradkStamp_ = -1;
    const Array<Vec3>* gradk(const fv::volScalarField& k);
    bool pointConstraintsMade_ = false;
    // Surface film (constant/surfaceFilmProperties), null without one.
    std::unique_ptr<SurfaceFilm> film_;
    bool filmAttached_ = false;
    std::vector<label> areaFilmBoundary_;  // the area faces' carrier boundary slots (FvMesh face - nInternal)
    // v2412: a thermoSurfaceFilm cloud on the finite-area film of a
    // velocityFilmShell wall (U patch index; -1: none).
    label areaFilmPatch_ = -1;
    void areaFilmBeforeEvolve();
    void areaFilmAfterEvolve();
    std::unique_ptr<functionObjects::RegionHost> filmHost_;
    functionObjects::Host* regionFunctionObjectHost(functionObjects::Host& primary, const std::string& region) override;
    std::string filmRegionName() const override;
};

// sprayFoam (OpenFOAM v1912): transient compressible reacting flow
// (hePsiThermo, multi-component mixture) with one spray cloud
// (constant/sprayCloudProperties: basicSprayCloud, a reacting cloud with
// atomization and breakup models). Per time step: the cloud evolves, then
// rhoEqn, the PIMPLE outer correctors (momentum with rho*g, species,
// energy, sprayFoam's pressure correctors, turbulence) and
// rho = thermo.rho().
class SpraySolver : public ReactingParcelSolver {
public:
    SpraySolver(const std::string& caseDir, std::ostream& log) : ReactingParcelSolver(caseDir, log, true) {}

protected:
    SpraySolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
        : ReactingParcelSolver(caseDir, log, true, false, false, false, movingMesh) {}
};

// sprayDyMFoam (OpenFOAM v1912): sprayFoam on a moving mesh
// (constant/dynamicMeshDict). Per time step: divrhoU on the old mesh, the
// mesh moves (CorrectPhi from rhoUf, correctPhi on by default), the cloud
// tracks through the moving cells, then sprayFoam's step with the moving
// mesh's ddt, the relative flux in the pressure equation and rhoUf
// corrected after the velocity.
class SprayDyMSolver : public SpraySolver {
public:
    SprayDyMSolver(const std::string& caseDir, std::ostream& log) : SpraySolver(caseDir, log, true) {}
};

// engineFoam (OpenFOAM v1912, lagrangian/sprayFoam/engineFoam): sprayFoam on
// a layered engine mesh (constant/engineGeometry, crank-angle time). Per
// time step: "Engine time", the piston mesh moves (the flux is left as the
// last step made it), the spray evolves, then sprayFoam's step with
// sprayDyMFoam's pressure equation (ddtCorr with rhoUf, relative flux, rhoUf
// corrected, dpdt minus div(meshPhi, p)); the engine summary
// (logSummary.<start>.dat) after the PIMPLE loop. Injection times are in
// crank-angle degrees.
class EngineSpraySolver : public ReactingParcelSolver {
public:
    EngineSpraySolver(const std::string& caseDir, std::ostream& log)
        : ReactingParcelSolver(caseDir, log, true, false, false, false, false, true) {}
};

// coalChemistryFoam (OpenFOAM v1912): transient compressible reacting flow
// (hePsiThermo, multi-component mixture, PaSR or another combustion model)
// with a coal cloud (constant/coalCloud1Properties: reacting multiphase
// parcels with devolatilisation and char surface reaction) and a limestone
// cloud (constant/limestoneCloud1Properties: thermo parcels), both
// optionally exchanging radiation with P1 (cloudAbsorptionEmission). Per
// time step: rhoEffLagrangian and pDyn, the coal and limestone clouds
// evolve, rhoEqn, the PIMPLE outer correctors (momentum with rho*g and both
// clouds' sources, species with the coal cloud's, energy with both clouds'
// and the radiation, sprayFoam's pressure correctors without density
// clipping, turbulence) and rho = thermo.rho().
class CoalChemistrySolver : public ReactingParcelSolver {
public:
    CoalChemistrySolver(const std::string& caseDir, std::ostream& log)
        : ReactingParcelSolver(caseDir, log, false, false, true) {}
};

// simpleReactingParcelFoam (OpenFOAM v1912): steady compressible reacting
// flow (heRhoThermo, multi-component mixture) with one reacting multiphase
// parcel cloud (constant/reactingCloud1Properties) tracked in steady mode:
// every calcFrequency iterations (and at write times) the cloud injects its
// steady parcels, tracks them over maxTrackTime and relaxes its sources.
// Per SIMPLE iteration: the cloud, then momentum (rho*g + the cloud's),
// species, energy, the pressure equation with the cloud's mass source and
// rho = thermo.rho() (clipped, relaxed), then the turbulence.
class SimpleReactingParcelSolver : public ReactingParcelSolver {
public:
    SimpleReactingParcelSolver(const std::string& caseDir, std::ostream& log)
        : ReactingParcelSolver(caseDir, log, false, true) {}
};

// simpleSprayFoam (OpenFOAM v1912): simpleReactingParcelFoam with a spray
// cloud (constant/sprayCloud1Properties: a reacting cloud with atomization
// and breakup models) tracked in steady mode.
class SimpleSpraySolver : public ReactingParcelSolver {
public:
    SimpleSpraySolver(const std::string& caseDir, std::ostream& log) : ReactingParcelSolver(caseDir, log, true, true) {}
};

// simpleCoalParcelFoam (OpenFOAM v1912): simpleReactingParcelFoam with a
// coal cloud (constant/reactingCloud1Properties: devolatilisation, char
// surface reaction and cloud radiation allowed). Differences: the energy
// sources sum rho*(U&g) + Qdot before the cloud's, and the pressure
// equation updates thermo.rho() by -psi*p before and +psi*p after the
// solution.
class SimpleCoalParcelSolver : public ReactingParcelSolver {
public:
    SimpleCoalParcelSolver(const std::string& caseDir, std::ostream& log)
        : ReactingParcelSolver(caseDir, log, false, true, false, true) {}
};

}  // namespace vela::solvers
