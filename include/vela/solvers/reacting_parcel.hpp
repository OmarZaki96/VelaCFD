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
// The cloud is one-way yet (solution { coupled false; }): its sources
// SU, SYi, Sh and Srho are zero. Surface films are refused.

#include <memory>
#include <string>
#include <vector>

#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/reacting.hpp"

namespace vela::solvers {

class ReactingParcelSolver : public ReactingSolver {
public:
    // -cloud <name> (set by the app before construction).
    static std::string& cloudName();

    ReactingParcelSolver(const std::string& caseDir, std::ostream& log);
    ~ReactingParcelSolver() override;
    int run() override;
    void step();

    // Building blocks; public because they hold device lambdas (nvcc).
    // EEqn.H: rho (U.g) + Qdot on the right-hand side.
    void addEnergySource(fv::fvScalarMatrix& E) override;
    // The carrier values the cloud reads: Cp, kappa (cells) and the U
    // point values of cellPoint interpolation.
    void updateCloudCarrier();
    void evolveCloud();

protected:
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    Array<scalar> Cpc_, kappac_, rhoP_, muP_;
    Array<Vec3> UP_;
};

}  // namespace vela::solvers
