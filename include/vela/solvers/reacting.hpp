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
    ReactingSolver(const std::string& caseDir, std::ostream& log, bool rhoThermo = false);
    int run() override;
    void step();

    // Species equations (YEqn.H); also computes the multivariate
    // convection weights the energy equation then uses.
    void solveSpecies();
    // Y = 1 - sum of the other species, clipped at zero, on cells and
    // assignable boundary faces of the inert specie.
    void updateInert(const Array<scalar>& sumYc, const Array<scalar>& sumYb);
    // Effective dynamic viscosity mu + rho*nut (laminar: mu), cells and faces.
    fv::volScalarField muEff() const;
    void addEnergySource(fv::fvScalarMatrix& E) override;
    void addWriteData(std::vector<io::FieldData>& data) const override;

private:
    // eqn == rate (per cell): source += V*rate.
    void addRate(fv::fvScalarMatrix& eqn, const scalar* rate) const;

    label inert_ = -1;
    std::unique_ptr<thermo::Chemistry> chemistry_;
    Array<scalar> mvWeights_;
    std::unique_ptr<fv::volScalarField> Qdot_;
    io::FieldData QdotData_;
    bool QdotFromFile_ = false;
};

// rhoReactingFoam: heRhoThermo, and rhoPimpleFoam's pressure corrector
// (psi*correction(fvm::ddt(p)), interpolate(rho)*flux(HbyA), correctRho
// with rhoMin / rhoMax).
class RhoReactingSolver : public ReactingSolver {
public:
    RhoReactingSolver(const std::string& caseDir, std::ostream& log) : ReactingSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
