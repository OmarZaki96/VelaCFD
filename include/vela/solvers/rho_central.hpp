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
    RhoCentralSolver(const std::string& caseDir, std::ostream& log, bool moving = false);
    ~RhoCentralSolver() override;
    int run() override;

    // Face states of the current fields (directed interpolation to the
    // owner (pos) and neighbour (neg) sides) and the wave speeds. Public
    // because nvcc does not allow device lambdas in private members.
    struct FaceStates;
    void reconstruct();
    void courantNumberCentral(scalar& mean, scalar& max) const;
    // lastCo: use this Courant number instead of the current one.
    void setDeltaTCentral(const scalar* lastCo = nullptr);
    void setRDeltaTCentral();
    void step();
    // Conserved fields from the primitive ones (cells and boundary faces).
    void conservedFromPrimitive();
    // Logs a diagonal-solver line as OpenFOAM ("diagonal:  Solving for rho, ...").
    void logDiagonal(const std::string& name, bool vector = false);

private:
    bool kurganov_ = true;
    bool inviscid_ = true;
    std::unique_ptr<fv::volVectorField> rhoU_;
    std::unique_ptr<fv::volScalarField> rhoE_;
    std::unique_ptr<fv::volTensorField> tauMC_;
    std::unique_ptr<FaceStates> faces_;
};

// rhoCentralDyMFoam: rhoCentralFoam on a moving mesh.
class RhoCentralDyMSolver : public RhoCentralSolver {
public:
    RhoCentralDyMSolver(const std::string& caseDir, std::ostream& log) : RhoCentralSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
