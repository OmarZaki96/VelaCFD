// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Function objects: run-time post-processing selected in the controlDict
// `functions` dictionary, as in OpenFOAM. Each entry names a function
// object type and its settings:
//
//   functions
//   {
//       forces1 { type forces; patches (wall); rho rhoInf; rhoInf 1.2; CofR (0 0 0); }
//   }
//
// The list runs after every completed time step (after the solver's field
// write), which is when OpenFOAM runs them. Results go to
// postProcessing/<name>/<startTime>/<file>.dat in OpenFOAM's layout, and
// fields (yPlus, wallShearStress, ...) to the time directories.
// Evaluation stays on the device; only the reduced numbers (forces, minima,
// maxima) come back to the host.

#include <algorithm>
#include <fstream>
#include <functional>
#include <iosfwd>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/functionObjects/population_balance_view.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/models/momentum_transport.hpp"

namespace vela::thermo {
class FluidThermo;
class Chemistry;
}  // namespace vela::thermo
namespace vela::fv {
struct OptionsHost;
class FvOptions;
class FvOption;
}  // namespace vela::fv

namespace vela::lagrangian {
class KinematicCloud;
}  // namespace vela::lagrangian

namespace vela::solvers {
class BodyMotion;
class LaplacianMotion;
}

namespace vela::functionObjects {

// Thrown by a function object's constructor where OpenFOAM's constructor
// raises a FatalError: OpenFOAM's functionObjectList catches it, prints a
// warning and runs the case without that object, and so does VelaCFD.
// Objects the constructor stored in the registry before it failed stay there
// (OpenFOAM's regIOobject::store): `keep` holds them for the run.
class NotUsed : public std::runtime_error {
public:
    explicit NotUsed(const std::string& what, std::shared_ptr<void> keep = nullptr)
        : std::runtime_error(what), keep(std::move(keep)) {}
    std::shared_ptr<void> keep;
};

// Everything a function object reads from the solver that runs it.
class FunctionObject;
struct MappedRegion;

// hydrostaticPressure (v1912 initialisationFunctionObjects): what the
// solver needs to initialise p_rgh, p and rho from the hydrostatic ph_rgh.
struct HydrostaticPressureRequest {
    std::string pRgh = "p_rgh", rho = "rho", U = "U", gh = "gh", ghf = "ghf";
    scalar pRef = 0;  // pRef none: 0; pInf: pRefValue
    label nCorrectors = 5;
    bool log = true;
    fv::volScalarField* phRgh = nullptr;  // the function object's ph_rgh
    io::FieldData* phRghData = nullptr;   // its file (boundary entries)
};

class Host {
public:
    virtual ~Host() = default;
    virtual const io::Case& caseRef() const = 0;
    virtual const fv::FvContext& context() const = 0;
    virtual const PolyMesh& polyMesh() const = 0;
    virtual const fv::FvSchemes& schemes() const = 0;
    virtual std::ostream& log() = 0;
    // Log numbers with the controlDict writePrecision.
    virtual std::string num(double x) const = 0;

    // Time state.
    virtual double time() const = 0;
    virtual const std::string& timeName() const = 0;
    virtual long long timeIndex() const = 0;
    virtual const std::string& startTimeName() const = 0;
    // Directory of postProcessing tables (OpenFOAM writeFile: the
    // controlDict start time; the start time itself in a normal run).
    virtual const std::string& fileStartTimeName() const { return startTimeName(); }
    virtual double startTime() const = 0;
    virtual bool writeTime() const = 0;
    // A run writes uniform/functionObjects at its write times; standalone
    // post-processing (OpenFOAM's postProcess) writes no time directory.
    virtual bool writesState() const { return true; }
    virtual double deltaT() const = 0;
    virtual double deltaT0() const = 0;
    virtual bool transient() const = 0;

    // Fields of the solver and its transport model.
    virtual const fv::volVectorField& U() const = 0;
    // False when the host has no velocity field (standalone postProcess
    // without U read): U() must not be called then.
    virtual bool hasU() const { return true; }
    // False when the host has no flux (standalone postProcess without phi
    // read): phi() must not be called then.
    virtual bool hasPhi() const { return hasU(); }
    // OpenFOAM 13 functions module: the solver evolves the cloud of a
    // `type fvModel` function object with an fvModel of type clouds (the
    // function object list leaves that entry to it).
    virtual bool runsCloudsModel() const { return false; }
    virtual const fv::volScalarField& p() const = 0;
    virtual const fv::surfaceScalarField& phi() const = 0;
    virtual const models::IncompressibleMomentumTransport& turbulence() const = 0;
    virtual scalar nu() const = 0;
    // True when the laminar viscosity varies in space (generalised-Newtonian models).
    virtual bool nuIsField() const { return false; }
    // A scalar field by name (p, nut, k, epsilon, omega, nuEff, ...), or null.
    virtual const fv::volScalarField* findScalarField(const std::string& name) const = 0;
    // False when findScalarField's field of that name is one OpenFOAM does
    // not register (computed on demand): a function object's result of the
    // same name is then the one other function objects see.
    virtual bool registersScalarField(const std::string& /*name*/) const { return true; }
    // A face-flux field other than phi by name (rhoPhi of the VOF solvers),
    // or null.
    virtual const fv::surfaceScalarField* findSurfaceField(const std::string& /*name*/) const { return nullptr; }
    // True in compressible solvers: phi is the mass flux and nu() is not
    // the fluid's viscosity, so objects that need them refuse to run.
    virtual bool compressible() const { return false; }
    // The fluid's thermophysical state in compressible solvers (T, psi, mu,
    // alpha), or null.
    virtual const thermo::FluidThermo* thermo() const { return nullptr; }
    // The finite-rate chemistry (reacting solvers with the chemistry on).
    virtual const thermo::Chemistry* chemistry() const { return nullptr; }
    // The specie diffusivity DEff of a multi-component solver (null without).
    virtual std::unique_ptr<fv::volScalarField> speciesDiffusivity() const { return nullptr; }
    // The diffusive energy flux through each face, q magSf, of a compressible
    // solver's thermophysical transport model (OpenFOAM 13/14 heatFlux), or
    // null.
    virtual std::unique_ptr<fv::surfaceScalarField> heatFlux() const { return nullptr; }
    // The Lagrangian clouds of particle solvers (cloudInfo, vtkCloud, ...).
    // Includes the clouds of function objects (icoUncoupledKinematicCloud).
    virtual std::vector<const lagrangian::KinematicCloud*> clouds() const { return functionObjectClouds; }
    // -postProcess: fields are read from time directories, nothing is solved.
    virtual bool postProcessing() const { return false; }
    // Ends the run. now: after this time step, writing the fields
    // (runTimeControl). writeNow / noWriteNow: after the next time step,
    // with or without writing the fields; nextWrite: at the next write time
    // (abort, as OpenFOAM's Time::stopAt).
    enum class StopAt { now, writeNow, noWriteNow, nextWrite };
    virtual void requestStop(StopAt /*when*/ = StopAt::now) {}
    // Every time step size the solver sets is replaced by f(time)
    // (setTimeStep).
    virtual void setDeltaTFunction(std::function<double(double)> /*f*/) {}
    // A function object's adjustTimeStep that may shorten the step the
    // solver set (after the write-time adjustment): f(deltaT) -> deltaT.
    virtual void setDeltaTAdjuster(std::function<double(double)> /*f*/) {}
    // OpenFOAM 13 setTimeStep: deltaT = f(time) at the start of each step.
    virtual void setStepStartDeltaTFunction(std::function<double(double)> /*f*/) {
        throw std::runtime_error("setTimeStep: this solver cannot set its time step from a function object");
    }
    // The time step of the next step (OpenFOAM's Time::setDeltaT with
    // adjustment to the write times); false where the run cannot change it.
    virtual bool setDeltaT(double /*dt*/) { return false; }
    virtual double endTime() const { return 0; }
    // User time (crank angle in engine solvers) and back.
    virtual double timeToUserTime(double t) const { return t; }
    virtual double userTimeToTime(double t) const { return t; }
    // True for a field whose old-time level the solver keeps (one with a
    // time derivative in its equations). OpenFOAM makes the old time of any
    // other field when it is first asked for, so its first ddt is zero.
    virtual bool keepsOldTime(const std::string& /*name*/) const { return false; }
    // Compressible solvers: the density and dynamic viscosity fields, and
    // fvm::ddt(rho, psi) added to a scalar equation (the solver's ddt
    // scheme and old density levels).
    virtual const fv::volScalarField* rho() const { return nullptr; }
    virtual const fv::volScalarField* mu() const { return nullptr; }
    // The flow-driven rigid-body motion of a moving-mesh run (sixDoF or
    // rigidBody), or null (none, or not created yet).
    virtual const solvers::BodyMotion* bodyMotion() const { return nullptr; }
    // The mesh-motion solver of a moving-mesh run (not a solid-body
    // motion), or null.
    virtual const solvers::LaplacianMotion* laplacianMotion() const { return nullptr; }
    // interfaceTrackingFvMesh: true, and the free-surface control points
    // (faMesh face order; empty before the first motion).
    virtual bool interfaceTrackingMesh() const { return false; }
    virtual std::vector<Vec3> freeSurfaceControlPoints() const { return {}; }
    virtual void addRhoDdt(fv::fvScalarMatrix& /*eqn*/, const fv::volScalarField& /*psi*/) {}
    // The phaseForces fields of a phase (reacting Euler solvers): the
    // interfacial force densities it receives; false if there are none.
    virtual bool phaseForces(const std::string& /*phase*/, std::vector<io::FieldData>& /*out*/) { return false; }
    // wallBoilingProperty (OpenFOAM 13 multiphaseEuler): the property field
    // of the case's wallBoiling fvModel; false if there is none.
    virtual bool wallBoilingProperty(const std::string& /*property*/, io::FieldData& /*out*/) const { return false; }
    // phaseMap (OpenFOAM 13 multiphaseEuler): alpha.map = sum_i i alpha_i
    // over the phases in order; false if the solver has no phase system.
    virtual bool phaseMap(io::FieldData& /*out*/) const { return false; }
    // yPlus(phase=...) (OpenFOAM 13 multiphaseEuler): the y+ of that phase
    // on one wall patch, into the boundary-face array out; false if the
    // solver has no such phase.
    virtual bool phaseYPlus(const std::string& /*phase*/, label /*patchi*/, scalar* /*out*/) const { return false; }
    // The population balance of that name (reacting Euler solvers), for
    // sizeDistribution; false if there is none.
    virtual bool populationBalance(const std::string& /*name*/, PopulationBalanceView& /*out*/) const { return false; }
    // What the solver's fvOptions read from it, for options a function
    // object reads itself (scalarTransport's fvOptions); null when none.
    virtual const fv::OptionsHost* optionsHost() const { return nullptr; }
    // True when the mesh moves (its points change during the run).
    virtual bool meshMoving() const { return false; }
    // The solver's own fvOptions (OpenFOAM 13 function objects apply the
    // case's fvModels: scalarTransport's fvModels.source(s)); null when none.
    virtual fv::FvOptions* caseOptions() const { return nullptr; }
    // The porosity models of the run (fvOptions explicitPorositySource and
    // porousSimpleFoam's porosityProperties zones), for forces' porosity.
    virtual std::vector<const fv::FvOption*> porosityModels() const;
    // Two-phase solvers: the mixture's laminar kinematic viscosity field
    // (the incompressible mixture turbulence model's nu()); null otherwise.
    virtual const fv::volScalarField* mixtureNu() const { return nullptr; }
    // interFoam: the mixture density field of the forces function objects
    // (v1912: p in Pa, viscous stress rho*devReff of the mixture
    // turbulence model); null in every other solver.
    virtual const fv::volScalarField* mixtureForceDensity() const { return nullptr; }
    // A face-flux field the solver registers but never sets (v1912
    // interFoam's alphaPhiUn, created zero for scalarTransport).
    virtual bool zeroFluxField(const std::string& /*name*/) const { return false; }
    // hydrostaticPressure's calculateAndWrite: an empty string once done,
    // else why the solver cannot (only the buoyant p_rgh solvers can).
    virtual std::string hydrostaticPressure(const HydrostaticPressureRequest& /*r*/) {
        return "the solver has no p_rgh, gh and thermo (buoyant solvers only)";
    }

    // Fields made by function objects (vorticity, Q, CourantNo, fieldAverage
    // means, scalarTransport's field, ...), by name, for the function
    // objects after them, as OpenFOAM's object registry. Filled by
    // FunctionObject::publish, emptied with the function-object list.
    std::map<std::string, const fv::volScalarField*> functionObjectScalars;
    std::map<std::string, const fv::volVectorField*> functionObjectVectors;
    std::map<std::string, const fv::VolField<Tensor>*> functionObjectTensors;
    // Symmetric-tensor fields kept on the host (turbulenceFields R,
    // devReff): internal and boundary values, 6 components (xx xy xz yy yz zz).
    struct HostSymmTensorField {
        const std::vector<double>* internal = nullptr;
        const std::vector<double>* boundary = nullptr;
    };
    std::map<std::string, HostSymmTensorField> functionObjectSymmTensors;
    // The v2412 geometricVoF reconstructionScheme of a VoF solver (the
    // `interface` sampled surface): per interface cell (ascending) the
    // points of its interface face; empty without one.
    std::function<void(std::vector<label>& cells, std::vector<std::vector<Vec3>>& faces)> reconstructedInterface;
    // Symmetric-tensor fields kept on the device as their diagonal (xx yy zz)
    // and off-diagonal (xy xz yz) vectors (fieldAverage's <field>Prime2Mean).
    struct DeviceSymmTensorField {
        const fv::volVectorField* diag = nullptr;
        const fv::volVectorField* off = nullptr;
    };
    std::map<std::string, DeviceSymmTensorField> functionObjectDeviceSymmTensors;
    std::map<std::string, io::DimensionSet> functionObjectDimensions;
    // The regions mapFields interpolates onto (mapRegion), with the fields it
    // mapped, as OpenFOAM v2412 keeps them in that region's registry for the
    // function objects after it (DMD with `region <name>`).
    std::map<std::string, std::shared_ptr<MappedRegion>> mappedRegions;
    // Clouds evolved by function objects (icoUncoupledKinematicCloud).
    std::vector<const lagrangian::KinematicCloud*> functionObjectClouds;
    // Surfaces kept by the surfaces function object (store true), as
    // "<function object>.<surface>", for surfaceFieldValue's regionType
    // functionObjectSurface: one polygon per cut cell (this processor's).
    struct StoredSurface {
        std::vector<label> cells;  // cut cell of each face
        std::vector<Vec3> Sf;      // area vector of each face
        long long nFaces = 0;      // faces OpenFOAM reports (triangles when triangulated), all processors
    };
    std::map<std::string, StoredSurface> functionObjectSurfaces;
    // The function objects by name, for the ones that read others' results.
    std::map<std::string, const FunctionObject*> functionObjectsByName;
    // OpenFOAM's function-object trigger index (state triggerIndex, set by
    // runTimeControl's setTrigger; labelMin until then): objects with
    // controlMode trigger run while it is within [triggerStart, triggerEnd].
    long long triggerIndex = std::numeric_limits<int>::min();

    // Linear solver for a field (fvSolution/solvers) and solver-line logging
    // (also recorded for solverInfo/residuals).
    virtual linalg::LinearSolver& linearSolver(const std::string& name) = 0;
    virtual void logSolve(const std::vector<linalg::SolverPerformance>& perf) = 0;
    // Every linear solve of the current time step, by field name (vector
    // fields: one entry per solve holding the solved components).
    virtual const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance()
        const = 0;

    // Function objects with `region <name>` (not region0): the host of that
    // region, or null when the solver has no such region (refused).
    virtual Host* regionHost(const std::string& /*region*/) { return nullptr; }
    // The surface film's region (filmFlux); empty without a film.
    virtual std::string filmRegionName() const { return {}; }
    // Where postProcessing tables go: <case>/postProcessing.
    virtual std::string postProcessingDir() const;
    // The mesh region the function objects of this host work on ("" for
    // the default region): their tables go to postProcessing/<region>/<name>
    // (probes: postProcessing/<name>/<region>), their fields to
    // <time>/<region>/.
    virtual std::string regionName() const;
};

// A region's view for function objects (v1912 `region <name>`): the
// region's mesh, schemes and fields with the primary's time, log and
// controls. Fields the region does not have are not found; the primary
// flow fields (U, p, phi, the turbulence model) are not available.
class RegionHost final : public Host {
public:
    struct Region {
        std::string name;
        const PolyMesh* mesh = nullptr;
        const fv::FvContext* context = nullptr;
        const fv::FvSchemes* schemes = nullptr;
        std::function<const fv::volScalarField*(const std::string&)> scalar;
        std::function<const fv::volVectorField*(const std::string&)> vector;
        // The region's case (its zones, constant/<region>); the primary's
        // when null.
        const io::Case* cs = nullptr;
        // The region's own solves of this time step (a solid region's
        // energy); the primary's when unset.
        std::function<const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>*()> performance;
    };
    RegionHost(Host& primary, Region r) : p_(primary), r_(std::move(r)) {}
    // Function object types that only read the region's fields and write
    // tables (the others still refuse a region).
    static bool supports(const std::string& type);

    const io::Case& caseRef() const override { return r_.cs ? *r_.cs : p_.caseRef(); }
    const fv::FvContext& context() const override { return *r_.context; }
    const PolyMesh& polyMesh() const override { return *r_.mesh; }
    const fv::FvSchemes& schemes() const override { return *r_.schemes; }
    std::ostream& log() override { return p_.log(); }
    std::string num(double x) const override { return p_.num(x); }
    double time() const override { return p_.time(); }
    double timeToUserTime(double t) const override { return p_.timeToUserTime(t); }
    double userTimeToTime(double t) const override { return p_.userTimeToTime(t); }
    const std::string& timeName() const override { return p_.timeName(); }
    long long timeIndex() const override { return p_.timeIndex(); }
    const std::string& startTimeName() const override { return p_.startTimeName(); }
    const std::string& fileStartTimeName() const override { return p_.fileStartTimeName(); }
    double startTime() const override { return p_.startTime(); }
    bool writeTime() const override { return p_.writeTime(); }
    double deltaT() const override { return p_.deltaT(); }
    double deltaT0() const override { return p_.deltaT0(); }
    bool transient() const override { return p_.transient(); }
    double endTime() const override { return p_.endTime(); }
    bool hasU() const override { return false; }
    const fv::volVectorField& U() const override { throw unavailable("U"); }
    const fv::volScalarField& p() const override { throw unavailable("p"); }
    const fv::surfaceScalarField& phi() const override { throw unavailable("phi"); }
    const models::IncompressibleMomentumTransport& turbulence() const override { throw unavailable("turbulence"); }
    scalar nu() const override { throw unavailable("nu"); }
    const fv::volScalarField* findScalarField(const std::string& name) const override {
        if (const fv::volScalarField* f = r_.scalar ? r_.scalar(name) : nullptr) return f;
        if (const auto it = functionObjectScalars.find(name); it != functionObjectScalars.end()) return it->second;
        return nullptr;
    }
    const fv::volVectorField* findRegionVectorField(const std::string& name) const {
        return r_.vector ? r_.vector(name) : nullptr;
    }
    linalg::LinearSolver& linearSolver(const std::string& name) override { throw unavailable("solver " + name); }
    void logSolve(const std::vector<linalg::SolverPerformance>& perf) override { p_.logSolve(perf); }
    const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance()
        const override {
        if (r_.performance)
            if (const auto* m = r_.performance()) return *m;
        return p_.solverPerformance();
    }
    std::string postProcessingDir() const override { return p_.postProcessingDir(); }
    std::string regionName() const override { return r_.name; }
    bool postProcessing() const override { return p_.postProcessing(); }

private:
    std::runtime_error unavailable(const std::string& what) const {
        return std::runtime_error("function object in region " + r_.name + ": " + what + " is not available there");
    }
    Host& p_;
    Region r_;
};

// A region that mapFields maps onto (v2412 mapRegion): its mesh, and the
// fields mapFields interpolated onto it at its last execution.
struct MappedRegion {
    std::unique_ptr<PolyMesh> polyMesh;
    std::unique_ptr<FvMesh> mesh;
    io::Dictionary schemesDict;  // none: the region's function objects use no schemes
    std::unique_ptr<fv::FvContext> ctx;
    std::unique_ptr<fv::FvSchemes> schemes;
    std::map<std::string, std::unique_ptr<fv::volScalarField>> scalars;
    std::map<std::string, std::unique_ptr<fv::volVectorField>> vectors;
    std::unique_ptr<RegionHost> host;
};

// OpenFOAM timeControl: when a function object executes or writes.
class TimeControl {
public:
    TimeControl() = default;
    // Reads <prefix>Control / <prefix>Interval (prefix "execute" or
    // "write"; the old "output" names are accepted for "write").
    TimeControl(const io::Dictionary& dict, const std::string& prefix);
    // Decides for the current time; call once per time step.
    bool check(const Host& host);
    bool onEnd() const { return kind_ == Kind::onEnd; }
    // OpenFOAM timeControl::timeToNextAction: adjustableRunTime only.
    double timeToNextAction(const Host& host) const;
    // OpenFOAM 14 functionObjectList::start runs execute() and write()
    // through the controls: a timeStep control with an interval acts at the
    // start time only when its time index is a multiple (a restart from an
    // odd step does not). OpenFOAM 13 always acts there.
    bool atStartTimeStep(const Host& host) const;
    // runTime/adjustableRunTime intervals are user times (OpenFOAM's
    // userTimeToTime): converted once the host is known.
    void toTime(const Host& host) {
        if (kind_ == Kind::runTime) interval_ = host.userTimeToTime(interval_);
    }

private:
    enum class Kind { timeStep, writeTime, runTime, clockTime, cpuTime, onEnd, none };
    Kind kind_ = Kind::timeStep;
    bool adjustable_ = false;  // adjustableRunTime (the time step lands on its times)
    double interval_ = 1;
    long long counter_ = 0;
    long long lastIndex_ = 0;
};

// A postProcessing/<name>/<startTime>/<file>.dat table written like
// OpenFOAM's writeFile: "# " headers, tab-separated columns, numbers in
// scientific notation with the controlDict writePrecision.
class DatFile {
public:
    // `extension` is ".dat" for tables; probes write one file per field
    // with no extension.
    // timeDir: the time directory, if not the start time.
    // precision: the digits of the numbers (-1: the controlDict
    // writePrecision); write false: nothing is written (writeToFile false).
    DatFile(const Host& host, const std::string& foName, const std::string& fileName,
            const std::string& extension = ".dat", const std::string& timeDir = "", int precision = -1,
            bool write = true);
    std::ostream& os() { return os_; }
    int precision() const { return precision_; }
    int width() const { return precision_ + 8; }
    // The function object's own writePrecision (OpenFOAM writeFile).
    void setPrecision(int p) { precision_ = std::max(1, p); }

    void header(const std::string& text);                            // "# Force"
    void headerValue(const std::string& key, const std::string& v);  // "# CofR        : (...)"
    void columns(const std::vector<std::string>& names);             // "# Time  <tab>name ..."
    void columnsUnpadded(const std::vector<std::string>& names);     // "# Time  <tab>name<tab>name"
    void time(const std::string& timeName);                          // row start
    DatFile& operator<<(double v);                                   // "\t1.000000e+00"
    DatFile& operator<<(const Vec3& v);                              // "\t(x y z)"
    DatFile& word(const std::string& w);                             // "\tword"
    DatFile& tabbed(const std::string& w);                           // "\tword" padded to the column width
    void endRow();
    std::string fmt(double v) const;
    std::string fmt(const Vec3& v) const;

private:
    std::ofstream os_;
    int precision_;
};

class FunctionObject {
public:
    FunctionObject(Host& host, std::string name, const io::Dictionary& dict);
    virtual ~FunctionObject() = default;

    const std::string& name() const { return name_; }
    virtual std::string type() const = 0;
    // Called every time the execute control fires.
    virtual void execute() = 0;
    // Called every time the write control fires.
    virtual void write() {}
    // Called once after the last time step.
    virtual void end() {}
    // OpenFOAM 13 also executes and writes a function object once at the
    // start (functionObject::executeAtStart, default yes): the types that
    // follow that rule in VelaCFD (coded) return true.
    virtual bool foundationExecuteAtStart() const { return false; }
    // Called after every completed time step, once all objects have
    // executed and written (old-time levels of ddt).
    virtual void afterStep() {}
    // OpenFOAM 13 functionObject::maxDeltaT: a limit on the next time step
    // (seconds) given the time t, the solver's Courant number and its step.
    virtual double maxDeltaT(double /*t*/, double /*co*/, double /*dt*/) const { return 1e300; }
    // Values of the last write by field (surfaceFieldValue, volFieldValue),
    // for fieldValueDelta: one or three components.
    const std::vector<std::pair<std::string, std::vector<double>>>& results() const { return results_; }
    // Results by OpenFOAM's names ("max(p)", "areaAverage(outlet,p)", ...),
    // as other function objects (valueAverage) look them up; empty until
    // the function object first writes.
    const std::map<std::string, std::vector<double>>& namedResults() const { return namedResults_; }
    // Made by another function object (fieldValueDelta's regions).
    void setNested() { nested_ = true; }
    // Fields the solver writes with its own fields at write times
    // (scalarTransport's field).
    virtual std::vector<io::FieldData> writeData() const { return {}; }
    // This object's entry of uniform/functionObjects/functionObjectProperties
    // ("<name>\n{\n...}\n"), written by FunctionObjectList at write times
    // after the objects have run (as v1912's state dictionary); empty if
    // none.
    virtual std::string stateEntry() const { return {}; }
    // This object's part of the state dictionary's results (v2412's
    // setResult): "    <name>\n    {\n        scalar ..." entries, which
    // the list gathers under the one hashed "results" key; empty if none.
    virtual std::string resultsEntry() const { return {}; }
    // True when the object's state dictionary exists from its construction
    // (v2412 valueAverage::readState): it then comes before the results,
    // which appear at the first execution, and the state written later.
    virtual bool stateAtConstruction() const { return false; }
    // Adaptive refinement rebuilds the solver on each new mesh and carries
    // the function objects over (their files, counters and averages):
    // releaseMesh() drops what was built on the old mesh, while the old
    // solver still exists; attachMesh() builds it again on the host's new
    // mesh. Only objects that can (supportsMeshChange) are allowed then.
    virtual bool supportsMeshChange() const { return false; }
    virtual void releaseMesh() {}
    virtual void attachMesh() {}
    // Fields mapped to the new mesh like the solver's (fieldAverage's
    // means), taken before releaseMesh and given back after attachMesh.
    virtual std::vector<io::FieldData> mappedFields() const { return {}; }
    virtual void setMappedFields(const std::vector<io::FieldData>& /*fields*/) {}

protected:
    // Indices of the mesh patches selected by `patches` (names, regular
    // expressions or patch groups). Throws if an entry matches nothing.
    // warnMissing: a name matching no patch is OpenFOAM v2412's
    // polyBoundaryMesh::patchSet warning in the log, not an error.
    // missing: when given, names matching no patch are collected there
    // (no warning, no error).
    std::vector<label> selectPatches(const std::vector<std::string>& names, bool warnMissing = false,
                                     std::vector<std::string>* missing = nullptr) const;
    // Whether any patch of the mesh is in a group.
    bool anyPatchGroups() const;
    // All wall patches.
    std::vector<label> wallPatches() const;
    // Writes a cell field into the current time directory.
    // Writes a field into the current time directory, or into `instance`
    // (constant) when one is given.
    void writeField(const io::FieldData& data, const std::string& instance = "") const;
    // Opens postProcessing/<name>/<startTime>/<file><extension> on first use.
    DatFile& file(const std::string& fileName, const std::string& extension = ".dat", const std::string& timeDir = "");
    // postProcessing/<name>/<timeDir>/<file>.dat, one per time directory
    // (OpenFOAM writeFile::newFileAtTime).
    DatFile& fileAtTime(const std::string& fileName, const std::string& timeDir);
    // Makes a field this object computes (and keeps) visible to the function
    // objects that run after it. A solver field of the same name wins.
    void publish(const fv::volScalarField& f, const io::DimensionSet* dims = nullptr) const;
    void publish(const fv::volVectorField& f, const io::DimensionSet* dims = nullptr) const;
    void publish(const fv::VolField<Tensor>& f, const io::DimensionSet* dims = nullptr) const;
    // Dimensions of a field by name: published ones, the start-time field
    // file's, then those of the usual solver fields (dimensionless if none).
    io::DimensionSet dimensionsOf(const std::string& name) const;
    // A field file of the start time, read for its header and boundary
    // types only (its entries count as read, so -strict does not report
    // the ones the solver itself does not use).
    io::FieldData readStartField(const std::string& name) const;
    // A field by name (null if there is none): the scalar fields of
    // findScalarField, U, then the fields function objects published.
    // True if `name` is a regular expression (OpenFOAM wordRe), not a word.
    static bool isPattern(const std::string& name);
    // Names of the volume fields known to the solver and function objects,
    // sorted, for selecting fields by regular expression.
    std::vector<std::string> registeredNames() const;
    // The scalar and vector volume fields named or matched by `selection`
    // (OpenFOAM wordRes), each list sorted and unique; a name that is no
    // field gives a notice, a pattern that matches none does not.
    void selectVolFields(const std::vector<std::string>& selection, std::vector<std::string>& scalars,
                         std::vector<std::string>& vectors, const std::string& who) const;
    // The name of a field this object makes: "<object>:<n>" (v1912; v2412
    // with useNamePrefix true), else n (v2412's default).
    std::string scopedName(const std::string& n) const;
    // A field by name; "<name>_0" is the old-time level of a field that has
    // one (as OpenFOAM's registered old-time fields).
    const fv::volScalarField* scalarField(const std::string& name) const;
    const fv::volVectorField* vectorField(const std::string& name) const;

    Host& host_;
    std::string name_;
    io::Dictionary dict_;
    bool log_ = true;
    // writeToFile (OpenFOAM writeFile): false keeps the tables unwritten.
    bool toFile_ = true;

private:
    template <class T>
    struct OldTimeCopy {
        std::unique_ptr<fv::VolField<T>> field;
        long long timeIndex = -1;
    };
    // The "<name>_0" copies scalarField/vectorField made, refreshed when the
    // field's time step changes.
    mutable std::map<std::string, OldTimeCopy<scalar>> oldScalars_;
    mutable std::map<std::string, OldTimeCopy<Vec3>> oldVectors_;
    template <class T>
    const fv::VolField<T>* oldTimeOf(const fv::VolField<T>* base, const std::string& name,
                                     std::map<std::string, OldTimeCopy<T>>& cache) const;

protected:
    bool nested_ = false;
    std::vector<std::pair<std::string, std::vector<double>>> results_;
    std::map<std::string, std::vector<double>> namedResults_;

private:
    // OpenFOAM's writeFile options of the object (writePrecision,
    // writeToFile, useUserTime), read when its first table is made.
    void readWriteFileOptions();
    bool writeFileRead_ = false, writeToFile_ = true;
    int writePrecision_ = -1;
    std::map<std::string, std::unique_ptr<DatFile>> files_;
};

// The controlDict `functions` entries, in their order.
class FunctionObjectList {
public:
    // Reads controlDict `functions` (a dictionary, or absent). Unknown types
    // and disabled entries are reported and skipped, as OpenFOAM does.
    // start: OpenFOAM 13 functionObjectList::start (execute and write the
    // executeAtStart ones once); foamPostProcess does not call it.
    FunctionObjectList(Host& host, const io::Dictionary& controlDict, bool start = true);
    ~FunctionObjectList();

    bool empty() const { return items_.empty(); }
    std::size_t size() const { return items_.size(); }
    // After each completed time step.
    void execute();
    // After the last time step.
    void end();
    // The smallest of the objects' maxDeltaT (OpenFOAM 13 foamRun).
    double maxDeltaT(double t, double co, double dt) const;
    // OpenFOAM functionObjectList::timeToNextAction (1e300: none).
    double timeToNextAction() const;
    // Fields to write with the solver's fields.
    std::vector<io::FieldData> writeData() const;
    // Adaptive refinement (see FunctionObject::supportsMeshChange): the
    // "name (type)" of the objects that cannot follow a mesh change.
    std::vector<std::string> withoutMeshChange() const;
    std::vector<io::FieldData> mappedFields() const;
    void releaseMesh();
    void attachMesh(const std::vector<io::FieldData>& mapped);

private:
    void writeState() const;
    // Where triggerIndex goes in the state dictionary: OpenFOAM keeps the
    // order entries were added, so it follows the entries there when it was
    // first set: those made at construction and the write-time ones of the
    // objects that had written by then (triggerAfter_, -1 entries until it
    // is set).
    void noteTrigger() const;
    mutable bool triggerNoted_ = false;
    // A restart's state dictionary: the entries before triggerIndex.
    std::vector<std::string> restartBeforeTrigger_;
    bool restartTrigger_ = false;
    struct Item;
    Host& host_;
    std::vector<std::unique_ptr<Item>> items_;
    // Registry objects left by function objects that were not used.
    std::vector<std::shared_ptr<void>> leftovers_;
};

// The fluid force and moment on a set of patches, integrated as the forces
// function object does (pressure and viscous parts), about a point given at
// each call: for motion solvers (sixDoFRigidBodyMotion). rhoName "rhoInf":
// p and nuEff are kinematic and scaled by rhoInf; otherwise p is in Pa and
// the viscous stress is rho nuEff with the given density field. The
// pressure is the solver's field "p" (the static pressure of p_rgh solvers).
class PatchForces {
public:
    // rho: the density field (used unless rhoName is "rhoInf").
    PatchForces(Host& host, const std::vector<label>& patches, const std::string& rhoName, scalar rhoInf,
                const fv::volScalarField* rho);
    ~PatchForces();
    // Total (pressure + viscous) force and moment about CofR.
    void compute(const Vec3& CofR, Vec3& force, Vec3& moment);

private:
    Host& host_;
    std::string rhoName_;
    scalar rhoInf_;
    const fv::volScalarField* rho_;
    Array<label> faces_;
    Array<scalar> sums_, work_, visc_;
};

// Names of the implemented function object types.
std::vector<std::string> availableTypes();

// The functions entry for a command-line call such as "mag(U)",
// "flowRatePatch(name=outlet)" or "patchAverage(name=inlet, fields=(p U))"
// (-postProcess -func): named by the call without whitespace, as OpenFOAM
// names its output. Positional arguments are fields, key=value arguments
// entries. Throws for malformed calls.
std::string funcSpecDictionary(const std::string& spec);

// Creates a function object of the given type; null if the type is unknown.
std::unique_ptr<FunctionObject> create(const std::string& type, Host& host, const std::string& name,
                                       const io::Dictionary& dict);

}  // namespace vela::functionObjects
