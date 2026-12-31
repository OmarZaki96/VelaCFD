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
// updates the solid thermo. The wall conditions fixedValue, zeroGradient,
// fixedIncidentRadiation and, coupled to a solved gas,
// compressible::turbulentTemperatureRadCoupledMixed are supported for T.
// With the gas solved, the region exchanges through its mapped patches the
// wall temperature coupling (both sides), the gas radiative flux (qrNbr),
// its emissivity (the gas walls' solidAbsorption) and the gas flux phiGas
// (zero: v1912's reactingOneDim does not update it).
//
// The solid chemistry is explicit (useChemistrySolvers false) or integrated
// over each step with v1912's ode/seulex (useChemistrySolvers true).
//
// Not supported yet: other ODE solvers, the surface film coupling, several
// zones, decomposed runs.

#include <functional>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_context.hpp"
#include "vela/io/case.hpp"

namespace vela::solvers {

// Whether a coupled wall condition has a thicknessLayers or kappaLayers list
// that is not empty (OpenFOAM writes the empty ones back, "0()").
bool hasWallLayers(const io::Dictionary& d);

class Pyrolysis {
public:
    // The active zone of <case>/constant/pyrolysisZones, or null when the
    // file is missing or every zone is inactive.
    static std::unique_ptr<Pyrolysis> New(const io::Case& primary, const std::string& startTime, std::ostream& log);
    ~Pyrolysis();

    // pyrolysisModelCollection::evolve over [t - deltaT, t].
    void evolve(double deltaT);
    // The current time (time-dependent boundary values).
    void setTime(double time);
    // solidRegionDiffNo (the diffusion number for adjustTimeStep) and the
    // controlDict maxDi it is limited by.
    double solidRegionDiffNo(double deltaT) const;
    double maxDiff() const;
    // Writes the region fields (T, the species and their initial masses,
    // rho, qr, chemistryQdot, phiGas, p, the moved points and meshPhi) into
    // <time>/<region>.
    void write(double time, long long timeIndex, double deltaT);

    // The gas side of the coupled patches: per gas patch, the face-cell
    // temperatures, kappa*deltaCoeffs (the turbulent conductivity, as the
    // coupled condition's kappaMethod fluidThermo) and the radiative flux
    // (empty without radiation), host values in the patch's face order.
    struct GasPatchData {
        std::vector<double> Tc, KDelta, qr;
    };
    using GasDataFn = std::function<GasPatchData(label gasPatch)>;
    // Couples the region to the gas mesh `gas` (the mapped patches are
    // matched by name and nearest face centre); `data` is called whenever
    // the region's coupled conditions are updated.
    void coupleGas(const fv::FvContext& gas, GasDataFn data);
    bool hasCoupledTemperature() const;
    // The gas patches of the coupled temperature condition.
    std::vector<label> coupledGasPatches() const;
    // The region's side for a gas patch's coupled condition, in that patch's
    // face order: the region's face-cell temperatures and kappa*deltaCoeffs.
    GasPatchData regionSide(label gasPatch) const;
    // A surface field of the region on the faces sampled by a gas patch
    // (mappedFlowRate's nbrPhi: phiGas).
    std::vector<double> sampledFlux(label gasPatch, const std::string& name) const;
    // The region's grey emissivity (its absorptionEmission e, extrapolated to
    // the wall) on the faces sampled by a gas patch (solidAbsorption).
    std::vector<double> sampledEmissivity(label gasPatch) const;

    // filmPyrolysisRadiativeCoupledMixed (fireFoam with a surface film on the
    // panel): the film on the faces of a gas patch (its face order): surface
    // temperature, lower-surface heat transfer coefficient and thickness.
    struct FilmPatchData {
        std::vector<double> Ts, htcw, delta;
    };
    using FilmDataFn = std::function<FilmPatchData(label gasPatch)>;
    void coupleFilm(FilmDataFn data);
    // The region names the film coupled conditions give (filmRegion): empty
    // without one.
    std::string filmRegionName() const;
    const std::string& regionName() const;
    // The region's T on the patch sampled by a gas patch, in the gas patch's
    // face order (a mappedField of the region's T).
    std::vector<double> boundaryTemperature(label gasPatch) const;

    struct Impl;

private:
    Pyrolysis();
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::solvers
