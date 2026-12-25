// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Liquid film on walls (OpenFOAM v1912 regionModels::surfaceFilmModels,
// constant/surfaceFilmProperties): a single layer of cells extruded from
// the wall patches of the primary region (extrudeToRegionMesh), each cell
// coupled to one primary face through a mappedWall patch. The film model
// kinematicSingleLayer solves, once per time step after the parcels move:
//   continuity  ddt(delta rho) + div(phi) = 0
//   momentum    ddt(delta rho, U) + div(phi, U)
//                 = forces + shear (laminar: Cs (Up - U) + Cw (Uw - U))
//               with the pressure terms of the film's own pressure pu
//               (primary p - surface tension laplacian(sigma, delta)) and
//               hydrostatic pressure pp = -rho min(g.n, 0) reconstructed
//               from face fluxes
//   thickness   ddt(rho, delta) + div(phid, delta)
//                 - laplacian(delta rUA rho pp, delta) = 0
// with the velocity projected onto the wall plane, constant film
// properties (filmThermoModel constant), the forces thermocapillary,
// contactAngle and distributionContactAngle, and no injection or transfer
// models. The film samples the primary U, p and rho next to the wall and
// returns nothing to it (without parcels hitting it, a kinematic film has
// no sources).
//
// With phaseChangeModel standardPhaseChange (thermoSingleLayer) the film
// evaporates (a Sherwood-number mass transfer from a laminar boundary
// layer of length L to the vapour mass fraction in the gas next to the
// wall) or boils (above its boiling point), down to a film of thickness
// deltaMin; the vapour feeds the gas continuity, the vapour specie and the
// energy (the film's sensible enthalpy) equations.
//
// thermoSingleLayer adds the film energy
//   ddt(delta rho, hs) + div(phi, hs) = q
// with hs = Cp (T - 298.15) and q the heat exchanged with the primary gas
// (upper surface) and the wall (lower surface) through constant heat
// transfer coefficients, and liquid properties (filmThermoModel liquid,
// filmViscosityModel liquid: the thermophysicalProperties liquid) at the
// film temperature of the previous step. Behaviour derived by experiment
// against OpenFOAM v1912.

#include <functional>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"

namespace vela::thermo {
class FluidThermo;
}

namespace vela::solvers {

class SurfaceFilm {
public:
    // The primary fields the film samples next to the wall.
    struct Primary {
        const fv::volVectorField* U = nullptr;
        const fv::volScalarField* p = nullptr;
        const fv::volScalarField* rho = nullptr;
        const fv::volScalarField* T = nullptr;  // thermoSingleLayer
        // The primary mixture (thermo:mu and the vapour mass fraction of
        // standardPhaseChange).
        const thermo::FluidThermo* thermo = nullptr;
        // The thermophysicalProperties file whose liquids the film liquid
        // is taken from (SLGThermo; default constant/thermophysicalProperties).
        std::string thermoFile;
        // compressibleInterFilmFoam (the VoFPatchTransfer transfer model):
        // the liquid phase's volume fraction, density and energy.
        const fv::volScalarField* alpha1 = nullptr;
        const fv::volScalarField* rho1 = nullptr;
        const fv::volScalarField* he1 = nullptr;
        // A Tf mappedField on the coupled patch samples the T of this
        // region (fireFoam: the pyrolysis region) through wallT: its
        // values on the primary patch faces (patch order).
        std::string mappedRegion;
        std::function<std::vector<double>()> wallT;
        // The turbulent thermal diffusivity (mappedConvectiveHeatTransfer's
        // convectiveHeatTransfer condition: alphaEff = alpha + alphat).
        std::function<const fv::volScalarField*()> alphat;
    };

    // The film of constant/surfaceFilmProperties, or null when the file is
    // absent, its model is none or it is not active.
    static std::unique_ptr<SurfaceFilm> New(const io::Case& primary, const fv::FvContext& ctx, const Vec3& g,
                                            const Primary& fields, const std::string& startTime, std::ostream& log);
    SurfaceFilm(const io::Case& primary, const fv::FvContext& ctx, const Vec3& g, const Primary& fields,
                const std::string& startTime, std::ostream& log);
    ~SurfaceFilm();

    // The film's Courant number for time step deltaT (logged as OpenFOAM's
    // "Film max Courant number").
    double courantNumber(double deltaT);
    // One film time step (preEvolve, evolve, info), with the primary
    // fields as they are now.
    void evolve(double deltaT, bool writeTime);
    // Writes the film fields into <time>/<region>/ and the region's output
    // properties.
    void write(double time, long long timeIndex, double deltaT);

    // The cloud's side (ThermoSurfaceFilm): the primary patch (FvMesh
    // numbering) the film covers, the sources a parcel brings to the film
    // at a face of it (kinematicSingleLayer::addSources: mass, tangential
    // momentum, impingement pressure, energy; taken at the film's next
    // step), and the film thickness on the patch faces (patch order).
    // primaryPatch: the first of the sample patches (the film's coupled
    // patches in order); the per-face values below run over all of them,
    // concatenated in primaryPatches order.
    label primaryPatch() const;
    const std::vector<label>& primaryPatches() const;

    // The film region for function objects with `region <name>`: its
    // name, mesh, context, schemes and the film fields by name (Uf, deltaf,
    // alpha, rhof, muf, sigmaf and the thermo fields), null if unknown.
    const std::string& regionName() const;
    const PolyMesh& regionPolyMesh() const;
    const fv::FvContext& regionContext() const;
    const fv::FvSchemes& regionSchemes() const;
    const fv::volScalarField* findScalarField(const std::string& name) const;
    const fv::volVectorField* findVectorField(const std::string& name) const;
    void addSources(label primaryFace, double mass, const Vec3& momentum, double pressure, double energy);
    std::vector<scalar> primaryPatchDelta() const;
    // The film's wet fraction alpha and surface velocity Us (sqrt(2) U of
    // the face cells, laminar film) on the primary patch faces (patch
    // order): filmPyrolysisVelocityCoupled.
    std::vector<double> primaryPatchAlpha() const;
    std::vector<double> primaryPatchUs() const;
    // The film's injection models (curvatureSeparation, drippingInjection):
    // per primary patch face (patch order), the mass and parcel diameter
    // the film ejects (cloudMassTrans, cloudDiameterTrans of its last step),
    // its surface velocity Us, density, surface temperature Ts and Cp on
    // the coupled patch, as SurfaceFilmModel::cacheFilmFields reads them.
    bool injection() const;
    struct Ejection {
        std::vector<double> mass, diameter, rho, T, Cp;
        std::vector<Vec3> U;
    };
    Ejection primaryPatchEjection() const;

    // The film's sources to the primary region (thermoSingleLayer::Srho,
    // Srho(vapour) and Sh with standardPhaseChange): the mass and energy
    // that left the film in its last step, per primary cell next to the
    // wall and unit volume and time, added to srho and sh (cells, host).
    // phaseChange() is false when the film has no phase change model.
    bool phaseChange() const;
    // True when the film returns mass to the primary region (phase change
    // or a transfer model).
    bool transfersMass() const;
    label vapourSpecie() const;
    void addPrimarySources(double deltaT, std::vector<double>& srho, std::vector<double>& sh) const;
    // primaryMassTrans on the primary patch (patch order): the mass that
    // left each face's film cell in the last step (film wall functions).
    std::vector<scalar> primaryPatchMassTransfer() const;
    // Serial runs (false when decomposed: use the two above): the same on
    // the device. srho and sh (primary cells) get the sources of the
    // primary patch's face cells, wallMass (primary boundary faces) the
    // primary patch faces' mass transfer; both are sized and zeroed on
    // first use, and other entries stay 0.
    bool primarySourcesDevice(double deltaT, Array<scalar>& srho, Array<scalar>& sh, Array<scalar>& wallMass) const;
    // filmPyrolysisRadiativeCoupledMixed's view of the film on the primary
    // patch faces (patch order): the surface temperature Ts (the film
    // temperature when its energy was last solved), the lower-surface heat
    // transfer coefficient htcw and the thickness.
    struct WallData {
        std::vector<double> Ts, htcw, delta;
    };
    WallData wallData() const;
    bool thermal() const;

    struct Impl;

private:
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::solvers
