// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// One-dimensional pyrolysis region (OpenFOAM v1912's regionModels
// pyrolysisModels reactingOneDim), the solid panel of fireFoam's
// constant/pyrolysisZones: a mesh of columns of cells extruded from a
// mapped wall of the gas (extrudeToRegionMesh) with a reacting solid
// (heSolidThermo, reactingMixture of constIso / hConst / rhoConst species)
// whose irreversible Arrhenius reactions turn solid into other solids and
// gas. Each step it computes the reaction rates (pyrolysisChemistryModel's
// calculate), shrinks the columns by the volume of the gas released
// (moveMesh) or lowers the density, solves the solid species and the
// sensible enthalpy (conduction, heat of reaction, in-depth radiation) and
// updates the solid thermo. The wall conditions fixedValue, zeroGradient
// and fixedIncidentRadiation are supported for T.
//
// Not supported yet: the coupling to a solved gas (solvePrimaryRegion with
// an active pyrolysis zone: the mass, energy and qr exchange through the
// mapped patches), the ODE chemistry solvers (useChemistrySolvers true),
// several zones, decomposed runs.

#include <iosfwd>
#include <memory>
#include <string>

#include "vela/io/case.hpp"

namespace vela::solvers {

class Pyrolysis {
public:
    // The active zone of <case>/constant/pyrolysisZones, or null when the
    // file is missing or every zone is inactive.
    static std::unique_ptr<Pyrolysis> New(const io::Case& primary, const std::string& startTime, std::ostream& log);
    ~Pyrolysis();

    // pyrolysisModelCollection::evolve over [t - deltaT, t].
    void evolve(double deltaT);
    // solidRegionDiffNo (the diffusion number for adjustTimeStep) and the
    // controlDict maxDi it is limited by.
    double solidRegionDiffNo(double deltaT) const;
    double maxDiff() const;
    // Writes the region fields (T, the species and their initial masses,
    // rho, qr, chemistryQdot, phiGas, p, the moved points and meshPhi) into
    // <time>/<region>.
    void write(double time, long long timeIndex, double deltaT);

    struct Impl;

private:
    Pyrolysis();
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::solvers
