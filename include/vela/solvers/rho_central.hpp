// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Density-based compressible solver (rhoCentralFoam equivalent): the
// semi-discrete central schemes of Kurganov and Tadmor in the colocated
// form of Greenshields et al. (Int. J. Numer. Meth. Fluids 63, 2010).
// Conserved variables rho, rhoU, rhoE are advanced explicitly with the
// central fluxes; with a viscosity the velocity and the internal energy then
// take an implicit viscous / conductive correction. The thermophysical model
// is hePsiThermo with sensible internal energy.

#include <memory>
#include <string>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class RhoCentralSolver : public CompressibleSolver {
public:
    // movingMesh: rhoCentralDyMFoam (the mesh of a dynamicMeshDict moves).
    RhoCentralSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    ~RhoCentralSolver() override;
    int run() override;

    // Face states of the current fields (directed interpolation to the
    // owner (pos) and neighbour (neg) sides) and the wave speeds. Public
    // because nvcc does not allow device lambdas in private members.
    struct FaceStates;
    void reconstruct();
    void courantNumberCentral(scalar& mean, scalar& max) const;
    // co: the Courant number of the current fluxes (rhoCentralFoam) or of
    // the previous step's (rhoCentralDyMFoam).
    void setDeltaTCentral(scalar co, bool initial = false);
    void setRDeltaTFoundation();
    void setRDeltaTCentral();
    void step();
    // Conserved fields from the primitive ones (cells and boundary faces).
    void conservedFromPrimitive();
    // Logs a diagonal-solver line as OpenFOAM ("diagonal:  Solving for rho, ...").
    void logDiagonal(const std::string& name, bool vector = false);

private:
    bool dynamicMesh_ = false;  // rhoCentralDyMFoam
    bool kurganov_ = true;
    bool inviscid_ = true;
    // OpenFOAM Foundation shockFluid: K's old time is created lazily by the
    // first fvc::ddt(rho, K), as a copy of the K just updated by the momentum
    // solve, so the first step of a run sees K_0 = K.
    bool lazyK0_ = false;
    bool foundation_ = false;  // OpenFOAM 13 shockFluid forms
    int nOuterCorrectors_ = 1;
    std::unique_ptr<fv::volVectorField> rhoU_;
    std::unique_ptr<fv::volScalarField> rhoE_;
    std::unique_ptr<fv::volTensorField> tauMC_;
    // OpenFOAM 13: muEff (rho*nuEff) for maxwellSlipU's devTau flux; tauMC
    // then holds dev2(T(grad(U))) alone.
    std::unique_ptr<fv::volScalarField> tauMCMu_;
    std::unique_ptr<FaceStates> faces_;
};

// rhoCentralDyMFoam: rhoCentralFoam on a moving mesh.
class RhoCentralDyMSolver : public RhoCentralSolver {
public:
    RhoCentralDyMSolver(const std::string& caseDir, std::ostream& log) : RhoCentralSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
