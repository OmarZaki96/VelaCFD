// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Finite-volume options (OpenFOAM fvOptions): sources added to an equation
// before it is relaxed, constraints applied to the relaxed equation, and
// corrections applied to the solved field. Read from constant/fvOptions (or
// system/fvOptions when the constant file is absent), as OpenFOAM v1912.
//
// Solvers call, for each equation of field psi:
//   eqn == options.source(psi)   ->  options.addSup(eqn)     (before relax)
//   options.constrain(eqn)                                    (after relax)
//   solve; options.correct(psi)
//
// Cell selections (selectionMode all / cellZone / cellSet / points) are
// device label lists; every source is a kernel over its selection.

#include <functional>
#include <iosfwd>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"

namespace vela::thermo {
class FluidThermo;
}

namespace vela::fv {

class FvOption;
struct OptionsHost;

// Option types a solver implements itself (null for other types).
using OptionFactory = std::function<std::unique_ptr<FvOption>(const std::string& name, const std::string& type,
                                                              const io::Dictionary& dict, const OptionsHost& host)>;

// What options read from the solver.
struct OptionsHost {
    const FvContext& ctx;
    const PolyMesh& polyMesh;
    const io::MeshExtras& extras;
    std::string caseDir;
    std::string startTime;  // time directory read at start (uniform/ data)
    std::ostream& log;
    std::function<double()> time;
    std::function<bool()> writeTime;  // true while the current step is written
    std::function<std::string(double)> num;
    scalar nu;  // laminar kinematic viscosity (incompressible "nu")
    // Compressible solvers: density and dynamic viscosity (set after the
    // thermophysical model is read; null in incompressible runs).
    const volScalarField* rho = nullptr;
    const volScalarField* mu = nullptr;
    // The thermophysical model (energy options); null in incompressible runs.
    const thermo::FluidThermo* thermo = nullptr;
    // OpenFOAM 13/14 solid regions solve e where VelaCFD solves h (Cp = Cv):
    // the name of VelaCFD's equation, which then also takes options on e.
    std::string solidEnergyName = {};
    // Compressible solvers: the discretisation schemes and the turbulent
    // viscosity nut (null when laminar), for viscousDissipation.
    const FvSchemes* schemes = nullptr;
    std::function<const volScalarField*()> nut = {};
    // Compressible solvers: the density's old-time level on the cells (null
    // before it exists), for fvc::ddt(rho, f) in options.
    std::function<const scalar*()> rhoOld = {};
    // Euler-Euler solvers: the thermophysical model of a phase (options
    // with a "phase" entry: limitTemperature, fixedTemperatureConstraint);
    // null for an unknown phase.
    std::function<const thermo::FluidThermo*(const std::string&)> phaseThermo = {};
    // The solver's flux phi (volumetric, or mass flux when rho is set).
    std::function<const surfaceScalarField*()> phi = {};
    // The solver applies OpenFOAM 13 volumeSource continuity sources
    // (FvOptions::addMassSource in its pressure equation).
    bool volumeSources = false;
    // The time step (incompressible solvers; OpenFOAM 13 OUForce).
    std::function<double()> deltaT = {};
    // The force (pressure + viscous) of the fluid on named patches with the
    // density field rhoName (OpenFOAM's forces::forceEff; OpenFOAM 14
    // propellerDisk's adjustment). Empty when the solver offers none.
    std::function<Vec3(const std::vector<std::string>& patches, const std::string& rhoName, scalar rhoInf)> patchForce =
        {};
    // controlDict writePrecision (files options write themselves).
    int writePrecision = 6;
    // Two-phase VoF solvers (interFoam): the phase fractions and the phases'
    // constant kinematic viscosities (OpenFOAM 13 VoFTurbulenceDamping).
    struct VoFMixture {
        const volScalarField* alpha1 = nullptr;
        const volScalarField* alpha2 = nullptr;
        scalar nu1 = 0, nu2 = 0;
        // Compressible VoF (OpenFOAM 13 compressible::VoFTurbulenceDamping):
        // the phases' densities and dynamic viscosities (nu_i = mu_i/rho_i).
        const volScalarField* rho1 = nullptr;
        const volScalarField* rho2 = nullptr;
        const volScalarField* mu1 = nullptr;
        const volScalarField* mu2 = nullptr;
        // incompressibleVoF (OpenFOAM 13 waveForcing): fvc::ddt(rho) +
        // fvc::div(rhoPhi) on the cells, at the momentum predictor.
        std::function<Array<scalar>()> continuity = {};
    };
    std::function<VoFMixture()> vofMixture = {};
    // Multi-region cases: the region whose files the options read
    // (constant/<region>, system/<region>, <time>/<region>); empty otherwise.
    std::string region = {};
    // Option types the solver adds to the built-in ones.
    OptionFactory extraOptions = {};

    // <caseDir>/<top>, or <caseDir>/<top>/<region> in a region.
    std::string dir(const std::string& top) const {
        return region.empty() ? caseDir + "/" + top : caseDir + "/" + top + "/" + region;
    }
    // A time directory of this rank's own case: <caseDir>/<time>[/<region>],
    // or <caseDir>/processorN/<time>[/<region>] in a decomposed run (where
    // OpenFOAM reads restart files such as <time>/uniform/<name>Properties).
    std::string timeDir(const std::string& time) const;
    // That time directory without the region (<time>/uniform is read from
    // the time path, without the region, in every release).
    std::string timePath(const std::string& time) const;
};

// Cells an option acts on (OpenFOAM cellSetOption).
struct CellSelection {
    std::string mode = "all";  // all, cellZone, cellSet, points, geometric, cellType
    std::vector<label> cells;  // host copy
    Array<label> dev;          // device copy
    scalar V = 0;              // total volume
    // Reads selectionMode and its entry from `dict`, logs as OpenFOAM.
    void read(const io::Dictionary& dict, const OptionsHost& host);
    // selectionMode geometric (OpenFOAM v2012+): the topoSet sources of the
    // `selection` dictionary, applied in order with their action (use, add,
    // subtract, subset, invert, ignore). OpenFOAM selects again whenever
    // the option is used, so that a source with a solidBodyMotionFunction
    // moves with time: update() does that once per time value.
    bool dynamic() const { return geometric_ != nullptr || cellType_; }
    void update(const OptionsHost& host);
    // selectionMode cellType (OpenFOAM v2412, overset meshes): the POROUS
    // cells of the overset stencil, selected again whenever it changes.
    bool cellTypeSelection() const { return cellType_; }

    CellSelection();
    CellSelection(const CellSelection&) = delete;
    CellSelection& operator=(const CellSelection&) = delete;
    CellSelection(CellSelection&&) noexcept;
    CellSelection& operator=(CellSelection&&) noexcept;
    ~CellSelection();

    // The cells of cellZone `zone` (where: the dictionary path, for errors).
    void readZone(const std::string& zone, const std::string& where, const OptionsHost& host);
    label size() const { return static_cast<label>(cells.size()); }

private:
    struct Geometric;
    std::unique_ptr<Geometric> geometric_;
    bool cellType_ = false;
    double cellTypeTime_ = 0;
    void selectGeometric(const OptionsHost& host);
    void selectCellType(const OptionsHost& host);
    void setVolume(const OptionsHost& host);
};

class FvOption {
public:
    FvOption(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host);
    virtual ~FvOption() = default;

    const std::string& name() const { return name_; }
    const std::string& type() const { return type_; }
    // The option's dictionary (models that a solver reads itself).
    const io::Dictionary& optionDict() const { return *dict_; }
    // active flag and timeStart/duration limits at the current time.
    bool isActive() const;
    // Index of `field` in the option's field list, or -1.
    virtual label applyToField(const std::string& field) const;

    virtual void addSup(fvVectorMatrix& /*eqn*/, label /*fieldi*/) {}
    virtual void addSup(fvScalarMatrix& /*eqn*/, label /*fieldi*/) {}
    // Sources of a density-weighted equation (compressible solvers). As
    // OpenFOAM's option base, the default adds the same source as for the
    // incompressible equation; options whose source scales with density
    // override these.
    virtual void addSup(const volScalarField& /*rho*/, fvVectorMatrix& eqn, label fieldi) { addSup(eqn, fieldi); }
    virtual void addSup(const volScalarField& /*rho*/, fvScalarMatrix& eqn, label fieldi) { addSup(eqn, fieldi); }
    // Symmetric-tensor equations (Reynolds stresses R, viscoelastic sigma).
    virtual void addSup(FvMatrix<SymmTensor>& /*eqn*/, label /*fieldi*/) {}
    virtual void addSup(const volScalarField& /*rho*/, FvMatrix<SymmTensor>& eqn, label fieldi) { addSup(eqn, fieldi); }
    // Pressure-implicit porosity (rhoPorousSimpleFoam nUCorrectors > 0):
    // adds the zone's resistance tensor to AU, the tensorial momentum
    // diagonal (per cell, without the volume), as OpenFOAM's
    // porosityModel::addResistance(UEqn, AU). Only porosity zones have one.
    virtual void addResistance(const volScalarField& /*rho*/, const volVectorField& /*U*/, Array<Tensor>& /*AU*/) {
        throw std::logic_error(name_ + ": not a porosity zone");
    }
    // porousSimpleFoam's pressure-implicit porosity (nUCorrectors > 0): adds
    // the zone's (symmetric) resistance tensor to AU, the tensorial momentum
    // diagonal per unit volume, as OpenFOAM's porosityModel::addResistance(
    // UEqn, AU) for a kinematic momentum equation. Only porosity zones have
    // one.
    virtual void addResistance(const volVectorField& /*U*/, Array<SymmTensor>& /*AU*/) {
        throw std::logic_error(name_ + ": not a porosity zone");
    }
    // OpenFOAM's porosityModel::force(U, rho, mu), as the forces function
    // object's porosity uses it: the force of the zone on the fluid in each
    // of its cells, V (Cd & U), in zone cell order. U, rho, mu and V are
    // host values of all cells. False for options that are no porosity zone.
    virtual bool porosityForce(const std::vector<Vec3>& /*U*/, const std::vector<scalar>& /*rho*/,
                               const std::vector<scalar>& /*mu*/, const std::vector<scalar>& /*V*/,
                               std::vector<label>& /*cells*/, std::vector<Vec3>& /*force*/) const {
        return false;
    }
    // The cells of a porosity zone (zone order); false for other options.
    virtual bool porosityZoneCells(std::vector<label>& /*cells*/) const { return false; }
    // Mass sources of the continuity and pressure equations (OpenFOAM 13
    // massSource): adds each cell's mass rate (kg/s) to the device array S;
    // false when the option has none.
    virtual bool addMassSource(scalar* /*S*/) { return false; }
    // Constraints of the pressure equation itself (OpenFOAM 13
    // zeroDimensionalFixedPressure), after its sources; false when the
    // option has none.
    virtual bool constrainPressure(fvScalarMatrix& /*pEqn*/) { return false; }
    virtual void constrain(fvVectorMatrix& /*eqn*/, label /*fieldi*/) {}
    virtual void constrain(fvScalarMatrix& /*eqn*/, label /*fieldi*/) {}
    virtual void correct(volVectorField& /*psi*/) {}
    virtual void correct(volScalarField& /*psi*/) {}
    virtual void constrain(FvMatrix<SymmTensor>& /*eqn*/, label /*fieldi*/) {}
    virtual void correct(VolField<SymmTensor>& /*psi*/) {}
    // OpenFOAM 13 fvModel::correct (fvModels().correct() at the start of an
    // outer corrector, before the equations are assembled).
    virtual void correctModel() {}
    // Writes option state (uniform/<name>Properties) into a time directory.
    virtual void write(const std::string& /*timeDir*/) const {}
    // The state a solver rebuilt on a refined mesh keeps (OpenFOAM's options
    // live on through a mesh change): meanVelocityForce's pressure gradient.
    virtual std::vector<double> carriedState() const { return {}; }
    virtual void adoptState(const std::vector<double>& /*state*/) {}
    // A field the option writes with the solution fields (rotorDisk force).
    virtual const volVectorField* outputField() const { return nullptr; }
    // Fields the option writes with the solution fields at write times
    // (jouleHeatingSource:V); host-side copies.
    virtual std::vector<io::FieldData> writeData() const { return {}; }

    // Geometric cell selections whose sources move with time (selectionMode
    // geometric with a solidBodyMotionFunction): selected again for the
    // current time before the option is used.
    std::vector<CellSelection*>& movingSelections() { return movingSelections_; }
    void updateSelections() {
        for (CellSelection* s : movingSelections_) s->update(host_);
    }

    // Field names the option was applied to (for the unused-field warning).
    std::vector<bool>& applied() { return applied_; }
    const std::vector<std::string>& fieldNames() const { return fieldNames_; }

protected:
    // The "<type>Coeffs" sub-dictionary if present, else the entry itself.
    const io::Dictionary& coeffs() const { return *coeffs_; }
    void setFieldNames(std::vector<std::string> names);

    std::string name_, type_;
    const io::Dictionary* dict_;
    const io::Dictionary* coeffs_;
    const OptionsHost& host_;
    bool active_ = true;
    double timeStart_ = -1, duration_ = 0;
    std::vector<std::string> fieldNames_;
    std::vector<bool> applied_;
    std::vector<CellSelection*> movingSelections_;
};

// scalar/vector/symmTensorPhaseLimitStabilization (OpenFOAM v1912): in a
// phase's transport equation of `field` (the phase forms of the laminar
// stress models, e.g. a viscoelastic phase's sigma), the implicit
// - Sp(max(residualAlpha - alpha, 0) rho rate, field) on the right-hand
// side, with `rate` the model's uniform rate (rLambda.<phase>). Only the
// solver whose phase model solves `field` applies it.
class PhaseLimitStabilization : public FvOption {
public:
    PhaseLimitStabilization(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host);
    const std::string& field() const { return field_; }
    const std::string& rate() const { return rate_; }
    scalar residualAlpha() const { return residualAlpha_; }

private:
    std::string field_, rate_;
    scalar residualAlpha_ = 0;
};

// type radiation (OpenFOAM radiation::fvOptions::radiation): the
// solver's radiation model (constant/radiationProperties) corrects and adds
// Sh to the energy equation. The option only stands for it: a solver that
// supports it creates the model and sets `handled`; in any other solver
// the energy equation refuses it.
class RadiationOption final : public FvOption {
public:
    RadiationOption(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host);
    void addSup(fvScalarMatrix& eqn, label fieldi) override;
    bool handled = false;
};

// OpenFOAM 13 phase-fraction sources of the VoF solvers (waveForcing): the
// source S = Su + Sp alpha of one phase fraction, per cell, and the
// fvModel's correct() at the start of each PIMPLE iteration.
class VoFPhaseSource {
public:
    virtual ~VoFPhaseSource() = default;
    virtual const std::string& phaseFraction() const = 0;
    virtual void correctVoF() = 0;
    virtual void phaseSuSp(Array<scalar>& Su, Array<scalar>& Sp) = 0;
    // The volumetric rate (m3/s per cell) the source adds to the mixture's
    // continuity (the p_rgh equation); false for none.
    virtual bool phaseContinuity(Array<scalar>& /*S*/) { return false; }
    // A mass source of the phase (OpenFOAM 14 massSource with `phase`, in
    // compressibleVoF): S_i (kg/s per cell, zero outside its zone) and the
    // temperature and velocity of the mass it adds, per cell. false for none.
    virtual bool phaseMass(Array<scalar>& /*S*/, Array<scalar>& /*T*/, Array<Vec3>& /*U*/) { return false; }
};

class FvOptions {
public:
    // Reads the case's fvOptions file; empty when there is none.
    explicit FvOptions(const OptionsHost& host);
    // The options of a dictionary (a function object's fvOptions entry);
    // `where` names it in messages.
    FvOptions(const OptionsHost& host, const io::Dictionary& options, const std::string& where);
    ~FvOptions();
    bool empty() const { return options_.empty(); }

    // Density of the compressible solvers: when set, sources use the
    // density-weighted form (fvOptions(rho, psi)).
    void setDensity(const volScalarField* rho, const volScalarField* mu, const thermo::FluidThermo* thermo = nullptr,
                    const FvSchemes* schemes = nullptr, std::function<const volScalarField*()> nut = {}) {
        rho_ = rho;
        host_.rho = rho;
        host_.mu = mu;
        host_.thermo = thermo;
        host_.schemes = schemes;
        host_.nut = std::move(nut);
    }
    const volScalarField* density() const { return rho_; }
    void setPhaseThermo(std::function<const thermo::FluidThermo*(const std::string&)> f) {
        host_.phaseThermo = std::move(f);
    }
    void setOldDensity(std::function<const scalar*()> rhoOld) { host_.rhoOld = std::move(rhoOld); }
    void setVoFMixture(std::function<OptionsHost::VoFMixture()> f) { host_.vofMixture = std::move(f); }

    // Sources of the equation of eqn.psi() (fvOptions(psi) on the right).
    void addSup(fvVectorMatrix& eqn);
    void addSup(fvScalarMatrix& eqn);
    // fvOptions(rho) of reactingParcelFoam's rhoEqn (eqn on rho) and
    // fvOptions(psi, p_rgh, rho.name()) of its pEqn (eqn on p_rgh): the
    // sources of `field` added to eqn, unweighted (scalarSemiImplicitSource
    // only). Returns whether any option names the field.
    bool addSupNamed(fvScalarMatrix& eqn, const std::string& field);
    // The same without the density (fvOptions(psi) of an incompressible
    // equation in a solver whose momentum is density-weighted: the
    // turbulence equations of interFoam's mixture model).
    void addSupKinematic(fvScalarMatrix& eqn);
    // The options' continuity mass sources (kg/s per cell) added to S (a
    // device array of the cells); false when no option has one.
    bool addMassSource(scalar* S);
    bool hasMassSources() const;
    // The options' constraints of the pressure equation (pEqn of the
    // compressible solvers); false when none applies.
    bool constrainPressure(fvScalarMatrix& pEqn);
    bool hasPressureConstraints() const;
    void constrain(fvVectorMatrix& eqn);
    void constrain(fvScalarMatrix& eqn);
    void correct(volVectorField& psi);
    void correct(volScalarField& psi);
    void correctModels();  // every active option's correctModel()
    // The same for a field whose options name it differently from its own
    // name (the Euler-Euler phases' energy, e.<phase>).
    void constrain(fvScalarMatrix& eqn, const std::string& field);
    void correct(volScalarField& psi, const std::string& field);
    void addSup(FvMatrix<SymmTensor>& eqn);
    void addSupKinematic(FvMatrix<SymmTensor>& eqn);
    void constrain(FvMatrix<SymmTensor>& eqn);
    void correct(VolField<SymmTensor>& psi);
    // State files at a write time.
    void write(const std::string& timeDir) const;
    std::vector<const volVectorField*> outputFields() const;
    std::vector<io::FieldData> writeData() const;
    // Warns once about fields an option names but no equation used.
    void checkApplied();

    const std::vector<std::unique_ptr<FvOption>>& options() const { return options_; }

private:
    void build(const io::Dictionary& options, const std::string& where);

    OptionsHost host_;
    const volScalarField* rho_ = nullptr;
    io::Dictionary dict_;
    std::vector<std::unique_ptr<FvOption>> options_;
    bool checked_ = false;
};

// While one exists, FvOptions whose host has no extraOptions use `f` (option
// types of a solver that builds other solvers: the fluid regions of a
// chtMultiRegion case). Thread-local, not nested.
class ScopedOptionFactory {
public:
    explicit ScopedOptionFactory(OptionFactory f);
    ~ScopedOptionFactory();
    ScopedOptionFactory(const ScopedOptionFactory&) = delete;
    ScopedOptionFactory& operator=(const ScopedOptionFactory&) = delete;
};

// Option type names VelaCFD implements (for `vela -help`).
std::vector<std::string> supportedFvOptionTypes();

// What VoFSolidificationMeltingSource (an option of compressibleInterFilmFoam
// only) reads from the solver, bound once the solver's fields exist.
struct VoFMeltingBinding {
    const volScalarField* alpha1 = nullptr;        // the first phase's fraction
    const thermo::FluidThermo* thermo1 = nullptr;  // the first phase's thermo (Cp)
    const volScalarField* T = nullptr;             // the temperature
    std::function<const scalar*()> rhoOld = {};    // the mixture density's old level
    const FvSchemes* schemes = nullptr;            // the solver's schemes
};
// Binds `o` if it is a VoFSolidificationMeltingSource; false otherwise.
bool bindVoFSolidificationMelting(FvOption& o, const VoFMeltingBinding& b);

// Kernels and helpers shared by the option implementations.
namespace options_detail {
// The directory holding this rank's mesh, fields and <time>/uniform state:
// the processor directory in decomposed runs.
std::string processorCaseDir(const std::string& caseDir);
// Cell containing `pt` (cells sorted by centre distance, first whose face
// planes enclose the point), or -1 when outside the mesh.
label findCell(const OptionsHost& host, const Vec3& pt);
// "name [dims] value", "[dims] value" or "value": skips name and dimensions.
Vec3 readDimensionedVector(const io::Dictionary& dict, const std::string& key);
}  // namespace options_detail

// A field an atmospheric option has read for the case (Cd, LAD, qPlant;
// OpenFOAM registers them), or null.
const VolField<scalar>* atmCaseField(const FieldRegistry& registry, const std::string& name);

namespace options_detail {
scalar readDimensionedScalar(const io::Dictionary& dict, const std::string& key);
// Orthonormal axes (rows e1, e2, e3) of a coordinateSystem dictionary.
void readCoordinateSystem(const io::Dictionary& dict, Vec3& origin, Vec3& e1, Vec3& e2, Vec3& e3);
}  // namespace options_detail

// type topOSource (OpenFOAM v2412 adjoint topology optimisation): the
// Brinkman sink Sp(betaMax*f(beta), psi) of the named fields, beta the
// design's indicator field. Only adjointOptimisationFoam's topology
// optimisation provides beta; it binds the option through bindTopOSource.
struct TopOBinding {
    std::function<const scalar*()> beta;  // per cell (device-accessible)
    scalar betaMax = 0;                   // the design's betaMax (unless the option sets one)
};
// Binds `o` if it is a topOSource; false otherwise.
bool bindTopOSource(FvOption& o, const TopOBinding& b);
// topOSource::postProcessSens: sens *= betaMax f'(beta) when `o` is a
// topOSource applied to `field`; false otherwise.
bool topOSourceSensitivities(const FvOption& o, const std::string& field, const scalar* beta, label n, scalar* sens);
std::unique_ptr<FvOption> makeTopOSourceOption(const std::string& name, const std::string& type,
                                               const io::Dictionary& dict, const OptionsHost& host);

// scalarCodedSource / vectorCodedSource (src/fv/coded_source.cpp).
std::unique_ptr<FvOption> makeCodedSourceOption(const std::string& name, const std::string& type,
                                                const io::Dictionary& dict, const OptionsHost& host);

// multiphaseMangrovesSource / multiphaseMangrovesTurbulenceModel
// (src/fv/fv_option_mangroves.cpp); null for other types.
std::unique_ptr<FvOption> makeMangroveOption(const std::string& name, const std::string& type,
                                             const io::Dictionary& dict, const OptionsHost& host);

// Energy options of the compressible solvers (src/fv/fv_option_energy.cpp):
// limitTemperature, fixedTemperatureConstraint, buoyancyEnergy,
// viscousDissipation; null for
// other types.
std::unique_ptr<FvOption> makeEnergyOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                           const OptionsHost& host);

// A porosity model of constant/porosityProperties (DarcyForchheimer,
// fixedCoeff, powerLaw on its cellZone), applied with addSup like
// explicitPorositySource (rhoPorousSimpleFoam).
std::unique_ptr<FvOption> makePorosityZone(const std::string& name, const io::Dictionary& dict,
                                           const OptionsHost& host);
// OpenFOAM 13 volumeBlockage (type foundationVolumeBlockage; null for other types).
std::unique_ptr<FvOption> makeVolumeBlockageOption(const std::string& name, const std::string& type,
                                                   const io::Dictionary& dict, const OptionsHost& host);
// OpenFOAM 13 OUForce (type foundationOUForce; null for other types).
// OpenFOAM 13 VoFTurbulenceDamping (type foundationVoFTurbulenceDamping; null
// for other types).
// OpenFOAM 13 solidThermalEquilibrium (type foundationSolidThermalEquilibrium).
std::unique_ptr<FvOption> makeSolidThermalEquilibriumOption(const std::string& name, const std::string& type,
                                                            const io::Dictionary& dict, const OptionsHost& host);
// OpenFOAM v2412 atmospheric sources (atmCoriolisUSource, atmPlantCanopy*,
// atmAmbientTurbSource, atmBuoyancyTurbSource, atmLengthScaleTurbSource);
// null for other types and outside the v2412 forms.
// OpenFOAM v2412 patchCellsSource (fv/sorption_patch_fields.cpp); null for
// other types.
std::unique_ptr<FvOption> makePatchCellsSourceOption(const std::string& name, const std::string& type,
                                                     const io::Dictionary& dict, const OptionsHost& host);
std::unique_ptr<FvOption> makeAtmOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                        const OptionsHost& host);
std::unique_ptr<FvOption> makeVoFTurbulenceDampingOption(const std::string& name, const std::string& type,
                                                         const io::Dictionary& dict, const OptionsHost& host);
std::unique_ptr<FvOption> makeOUForceOption(const std::string& name, const std::string& type,
                                            const io::Dictionary& dict, const OptionsHost& host);
// OpenFOAM 13 isotropicDamping and verticalDamping fvModels (types
// foundationIsotropicDamping, foundationVerticalDamping).
std::unique_ptr<FvOption> makeWaveDampingOption(const std::string& name, const std::string& type,
                                                const io::Dictionary& dict, const OptionsHost& host);
// OpenFOAM 13 massSource and volumeSource (types foundationMassSource,
// foundationVolumeSource; null for other types).
// type foundationPropellerDisk (OpenFOAM 14 propellerDisk fvModel).
std::unique_ptr<FvOption> makePropellerDiskOption(const std::string& name, const std::string& type,
                                                  const io::Dictionary& dict, const OptionsHost& host);
std::unique_ptr<FvOption> makeMassSourceOption(const std::string& name, const std::string& type,
                                               const io::Dictionary& dict, const OptionsHost& host);
std::unique_ptr<FvOption> makeSourceOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                           const OptionsHost& host);

}  // namespace vela::fv
