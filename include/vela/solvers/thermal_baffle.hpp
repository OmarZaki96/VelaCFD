// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// One-dimensional thermal baffles in a fluid region
// (compressible::thermalBaffle1D<hConstSolidThermoPhysics>): a pair of
// patches made by createBaffles, the two faces of a thin solid sheet of
// given thickness and constant conductivity, with an optional heat flux qs
// released in the sheet. Each side is a mixed temperature condition:
//   refValue = Tw(other side) + qs/(2 KDs), refGrad = 0,
//   valueFraction = KDs/(KDs + KDelta),
// with KDs = kappa_solid/thickness and KDelta = kappaEff*deltaCoeffs of the
// fluid side (kappa + Cp alphat). The patches are updated in patch order
// before the energy equation is assembled, each side seeing the other's
// latest face temperature (as OpenFOAM, where the energy condition
// evaluates T patch by patch). Behaviour derived by experiment against
// OpenFOAM v1912.
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class ThermalBaffles1D {
public:
    // The baffles among T's patches, or null when there are none.
    static std::unique_ptr<ThermalBaffles1D> New(const fv::FvContext& ctx, const io::Case& c,
                                                 thermo::FluidThermo& thermo, std::ostream& log);
    ThermalBaffles1D(const fv::FvContext& ctx, const io::Case& c, thermo::FluidThermo& thermo);

    // Sets the mixed coefficients of every baffle patch (and its face
    // temperatures) from the current fields. `alphat`: the turbulent
    // thermal diffusivity, null for laminar flow. `storedCpB`: the
    // thermo's stored boundary Cp (OpenFOAM 13: kappaEff from the stored
    // kappa/Cp and Cp of the last thermo correct), null for kappa(p, Tw).
    void update(const fv::volScalarField* alphat, const Array<scalar>* storedCpB = nullptr);

    // Type name of the condition.
    static bool isBaffleType(const std::string& type);

    struct Side {
        label patch = -1;
        label nbrPatch = -1;
        Array<label> nbrFace;  // mesh face of the other side, per face
        // Decomposed runs: the other side's face, as an index into its faces
        // gathered from every processor (in rank order), and the gathered
        // face temperatures picked for this processor's faces.
        std::vector<label> globalNbr;
        Array<scalar> Tnbr;
        Array<scalar> KDs;     // kappa_solid/thickness, per face
        Array<scalar> halfQs;  // qs/(2 KDs), per face (power solid: qs/2)
        // hPowerSolidThermoPhysics: KDs holds kappa0/thickness, and kappa
        // follows (T/Tref)^n0 at the mean face temperature.
        bool power = false;
        scalar n0 = 0, Tref = 1;
    };

private:
    const fv::FvContext& ctx_;
    thermo::FluidThermo& thermo_;
    std::vector<Side> sides_;
    Array<scalar> kappaB_;
};

// A three-dimensional thermal baffle (the thermalBaffle region model of
// compressible::thermalBaffle on T): a solid region made by extruding the
// master side of a mappedWall baffle pair (extrudeModel linearNormal,
// nLayers, thickness), or read from constant/<region>/polyMesh when that
// exists, with its own fields (<time>/<region>/T, p and the heat source Q
// in W/m^3) and solid thermophysical model given on the master patch. When
// the fluid's energy equation is assembled, the region solves
//   -laplacian(alpha, h) = Q          (steady)
//   ddt(rho, h) - laplacian(alpha, h) = Q   (transient)
// with its bottom (master side) and top (slave side) coupled to the fluid
// like compressible::turbulentTemperatureCoupledBaffleMixed (refValue: the
// other side's face-cell temperature, valueFraction from the two sides'
// kappa*deltaCoeffs); then the two fluid patches take the region's new
// temperatures the same way. Behaviour derived by experiment against
// OpenFOAM v1912.
class ThermalBaffleRegion {
public:
    static bool isBaffleType(const std::string& type) { return type == "compressible::thermalBaffle"; }
    // The region baffle among T's patches, or null when there is none.
    static std::unique_ptr<ThermalBaffleRegion> New(const fv::FvContext& ctx, const io::Case& c, const PolyMesh& mesh,
                                                    thermo::FluidThermo& thermo, bool transient,
                                                    const std::string& startTime, std::ostream& log);
    ThermalBaffleRegion(const fv::FvContext& ctx, const io::Case& c, const PolyMesh& mesh, thermo::FluidThermo& thermo,
                        bool transient, const std::string& startTime, std::ostream& log);
    ~ThermalBaffleRegion();

    // Solves the region (once per time step or iteration) and sets the
    // coupled coefficients of the fluid's two baffle patches. `alphat`: the
    // fluid's turbulent thermal diffusivity, null for laminar flow.
    void evolve(const fv::volScalarField* alphat, double deltaT, long long timeIndex, int precision);
    // Writes the region's T and p into <time>/<region>/.
    void write(double time, long long timeIndex, double deltaT);

    struct Impl;

private:
    std::unique_ptr<Impl> impl_;
};

// The mesh of a 3-D thermalBaffle region extruded from the fluid's master
// patch (OpenFOAM's extrudePatchMesh with linearNormal, constant layer
// thickness): patches bottom (mappedWall), top (mappedWall when
// `internal`, else patch) and side. Patch dictionaries are not set.
PolyMesh extrudeBaffleMesh(const PolyMesh& fm, const Patch& master, label nLayers, scalar thickness, bool internal);

// Extrudes and writes that region mesh in <case>/constant/<region>/polyMesh
// as OpenFOAM's thermalBaffle createPatchMesh: bottom in the master's
// coupleGroup, top (internal) in its _slave group. OpenFOAM v2412 also
// names the fluid region and master patch on bottom and gives top the
// offsets bottom - top face centres, returned in `topOffsets` (the fluid's
// slave patch takes their negatives).
void writeBaffleRegionMesh(const PolyMesh& fm, label master, const std::string& masterName,
                           const std::string& coupleGroup, const std::string& caseDir, const std::string& region,
                           label nLayers, scalar thickness, bool internal, int precision,
                           std::vector<Vec3>* topOffsets = nullptr);

// Field<vector>::writeEntry text of offsets ("uniform (x y z)" or a
// nonuniform List<vector>), as a boundary file holds them.
std::string offsetsText(const std::vector<Vec3>& v, int precision);

}  // namespace vela::solvers
