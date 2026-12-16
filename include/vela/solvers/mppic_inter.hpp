// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// MPPICInterFoam: two incompressible immiscible fluids (VOF, as interFoam)
// carrying one MPPIC particle cloud, with the volume fraction of the
// parcels in the carrier's equations and two-way momentum coupling (the
// algorithm of OpenFOAM v1912's MPPICInterFoam, written from its
// documented equations):
//   alphac = max(1 - theta, 1 - alphaMax) after the cloud has moved;
//   alpha1 transported with the carrier flux alphaPhic = alphacf phi, MULES
//   with alphac as the density;
//   ddt(alphac rho, U) - Sp(ddt(rho) + div(rhoPhi), U) + div(rhoPhi, U)
//     + divDevRhoReff(U) == cloud momentum source,
//   laplacian(alphacf rAUcf, p_rgh) == ddt(alphac) + div(alphacf phiHbyA),
// with the explicit cloud source, surface tension and gravity in the face
// forces of the pressure corrector. The momentum transport model is a
// phase model (alpha = alphac, rho = the mixture density). The parcels
// feel the interface through the interface force C m grad(alpha (1 - alpha)).

#include <memory>
#include <string>
#include <vector>

#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class MPPICInterSolver : public InterSolver {
public:
    MPPICInterSolver(const std::string& caseDir, std::ostream& log);
    ~MPPICInterSolver() override;

    void step() override;
    std::vector<const lagrangian::KinematicCloud*> lagrangianClouds() const override {
        if (cloud_) return {cloud_.get()};
        return {};
    }

    // Algorithm pieces (public for nvcc device lambdas).
    void updateAlphac();
    void computeAlphacRho();
    void updateCarrierFluxes();
    void cloudSources();
    void updateMixtureMu();
    void updatePointValues();
    std::unique_ptr<fv::fvVectorMatrix> assembleMomentum(bool finalIter);
    void correctPressureMPPIC(fv::fvVectorMatrix& UEqn, bool finalInner, label nNonOrth);
    void continuityErrorsMPPIC();
    void prepareTurbulence();
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;
    void implicitPacking(lagrangian::ImplicitPackingData& d);
    void touchAlphacOld(long long index);
    void alphaEqnStart(const fv::surfaceScalarField& phiCN) override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;
    // The phase model of the mixture: rho = alphac rho, flux alphaRhoPhic,
    // divU = div(rhoPhi/interpolate(rho)), nu = the mixture's.
    const fv::volScalarField* densityField() const override { return turbRho_.get(); }
    const fv::surfaceScalarField& turbulenceFlux() const override { return *alphaRhoPhic_; }
    const fv::surfaceScalarField* turbulenceVolumetricFlux() const override { return turbPhi_.get(); }

private:
    void checkMPPICSupport();

    scalar alphacMin_ = 0;
    io::FieldData alphacData_;
    bool alphacRead_ = false;
    std::unique_ptr<fv::volScalarField> alphac_, muMix_, turbRho_;
    std::unique_ptr<fv::surfaceScalarField> alphacf_, alphaPhic_, alphaRhoPhic_, turbPhi_;
    // alphac and alphac rho of the previous step (their old-time levels).
    Array<scalar> alphacOld_, alphacRho_, alphacRhoOld_;
    // OpenFOAM time index of this run's step, of alphac's old level, and the
    // alpha sub-cycle within the step.
    long long stepIndex_ = 0, alphacIndex_ = 0, subCycle_ = 0;
    // Cloud momentum source: the implicit coefficient (diagonal) and the
    // explicit part per unit volume.
    Array<scalar> cloudDiag_;
    std::unique_ptr<fv::volVectorField> cloudVolSUSu_;
    std::unique_ptr<fv::surfaceScalarField> phicForces_;
    std::unique_ptr<fv::volScalarField> rAUc_;
    std::unique_ptr<fv::surfaceScalarField> rAUcf_;
    Array<scalar> V_;

    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_, gradAlphaC_, gradAlphaP_;
};

}  // namespace vela::solvers
