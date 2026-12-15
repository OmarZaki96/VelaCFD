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

    // Public only because they hold extended __device__ lambdas (nvcc).
    void storeCp13();
    void foundationStep();

protected:
    // spray: sprayFoam (SpraySolver).
    ReactingParcelSolver(const std::string& caseDir, std::ostream& log, bool spray);
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    bool spray_ = false;
    // OpenFOAM Foundation multicomponentFluid with a clouds fvModel and no
    // p_rgh (its buoyancy::New): rhoReactingFoam's p corrector with the
    // cloud's mass source, gravity only from the buoyancyForce fvModel (no
    // rho (U & g) in the energy equation), the cloud "cloud".
    bool foundation_ = false;
    void addWriteData(std::vector<io::FieldData>& data) const override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    Array<scalar> Cpc_, kappac_, rhoP_, muP_;
    // Coupled clouds: sum of rhoTrans/dt (kg/s) and Srho() (kg/m3/s).
    Array<scalar> rhoSrc_, Srho_;
    // OpenFOAM 13: thermo.Cp() as the last thermo.correct() left it (before
    // the species solve), for the semi-implicit enthalpy source.
    Array<scalar> Cp13_;
    // Film phase change: Srho and Sh per cell, V Srho, and the cloud's plus
    // the film's Srho (pEqn).
    Array<scalar> filmSrho_, filmSh_, filmSrcV_, SrhoAll_;
    // OpenFOAM 13 massSource fvModels: mass rate per cell (kg/s), and the
    // clouds' continuity source plus it.
    Array<scalar> massSrc_, massAll_;
    Array<Vec3> UP_;
    // Surface film (constant/surfaceFilmProperties), null without one.
    std::unique_ptr<SurfaceFilm> film_;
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
};

}  // namespace vela::solvers
