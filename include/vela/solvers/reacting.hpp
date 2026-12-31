// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Transient solver for multi-species compressible flow with combustion
// (OpenFOAM v1912 reactingFoam): hePsiThermo with a multi-component mixture
// (multiComponentMixture / reactingMixture: janaf thermo, sutherland
// transport, perfect gas), one transport equation per specie but the inert
// one, which takes the rest of the mass fraction. Per time step: the
// continuity equation, then PIMPLE outer iterations of momentum, species
// (one multivariate convection scheme div(phi,Yi_h) shared with the energy),
// energy and reactingFoam's pressure corrector (fvm::ddt(psi, p),
// phiHbyA = flux(rho*HbyA)).
//
// Chemistry: the laminar combustion model (vela/thermo/chemistry.hpp) gives
// the reaction rates R(Yi) and the heat release Qdot; with the chemistry
// off (or combustionModel none / active false) both are zero.

#include <string>

#include "vela/solvers/compressible.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

class ReactingSolver : public CompressibleSolver {
public:
    // fire: fireFoam (FireSolver): the p_rgh form, and the combustion model
    // set up by the derived class instead of the chemistry.
    // buoyant: the p_rgh form with reactingFoam's chemistry and transport
    // (reactingParcelFoam, ReactingParcelSolver).
    // simple: simpleReactingParcelFoam's steady SIMPLE carrier (no p_rgh).
    // parcels: a solver with a cloud (ReactingParcelSolver): PIMPLE
    // consistent is refused, and transonic unless transonicOk (its form of
    // the pressure equation is supported, e.g. coalChemistryFoam).
    ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo = false, bool fire = false,
                   bool buoyant = false, bool simple = false, bool transonicOk = false, bool movingMesh = false,
                   bool engineMesh = false, bool parcels = false);
    int run() override;
    void step();

    void addEnergySource(fv::fvScalarMatrix& E) override;
    void addWriteData(std::vector<io::FieldData>& data) const override;

protected:
    fv::volScalarField& Qdot() { return *Qdot_; }
    label inertIndex() const { return inert_; }

private:
};

// rhoReactingFoam: heRhoThermo, and rhoPimpleFoam's pressure corrector
// (psi*correction(fvm::ddt(p)), interpolate(rho)*flux(HbyA), correctRho
// with rhoMin / rhoMax).
class RhoReactingSolver : public ReactingSolver {
public:
    RhoReactingSolver(const std::string& caseDir, std::ostream& log) : ReactingSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
