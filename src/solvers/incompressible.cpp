// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Shared parts of the incompressible SIMPLE and PIMPLE solvers: case set-up,
// momentum assembly, and the Rhie-Chow pressure corrector (simpleFoam and
// pimpleFoam pEqn.H). Every field operation is a device kernel.
#include "vela/core/env.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/fv/jump_cyclic.hpp"

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <ostream>
#include <set>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/models/viscosity.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/split_ami.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/engine_motion.hpp"
#include "vela/solvers/interface_tracking.hpp"
#include "vela/solvers/laplacian_motion.hpp"
#include "vela/solvers/pimple_residual_control.hpp"

namespace vela::solvers {

namespace {
// Control for the gate: VELA_REBUILD_BEGIN_TIME=restart restarts the begin
// time at each solver rebuild, as before.
bool rebuildRestartsBeginTime() {
    const char* v = std::getenv("VELA_REBUILD_BEGIN_TIME");
    return v && std::string(v) == "restart";
}

constexpr double kVSmall = 1e-300;

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

std::string fmt(const char* f, double a) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), f, a);
    return buf;
}

// Value of a face-interpolated cell field: linear on internal faces,
// boundary value on boundary faces.
template <class T>
VELA_HD inline T faceValue(const FvMeshView& m, const T* vi, const T* vb, label f) {
    if (f < m.nInternalFaces) {
        const scalar w = m.weights[f];
        return w * (vi[m.owner[f]] - vi[m.neighbour[f]]) + vi[m.neighbour[f]];
    }
    return vb[f - m.nInternalFaces];
}

double cpuSeconds() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

}  // namespace

// ============================================================== RunTime

RunTime::RunTime(const io::ControlDict& control, double startTime, long long startIndex, double userScale)
    : control_(control),
      userScale_(userScale),
      start_(startTime),
      t_(startTime),
      dt_(control.deltaT),
      dt0_(control.deltaT),
      index_(startIndex),
      startIndex_(startIndex) {
    if (userScale_ != 1) {
        // As OpenFOAM's crankConRod: every time of controlDict divided by
        // the scale (degToTime).
        control_.deltaT /= userScale_;
        control_.endTime /= userScale_;
        control_.startTime /= userScale_;
        if (control_.writeControl == "runTime" || control_.writeControl == "adjustableRunTime")
            control_.writeInterval /= userScale_;
        control_.maxDeltaT /= userScale_;
        start_ = t_ = startTime / userScale_;
        dt_ = dt0_ = control_.deltaT;
    }
    begin_ = start_;
    initDt_ = writtenDt0_ = dt_;
    basePrecision_ = control_.dictTimePrecision;
    name_ = io::timeName(t_ * userScale_, control_);
    fv::setRelaxationTime(t_ * userScale_);
    const std::string& sa = control_.stopAt;
    if (sa != "endTime" && sa != "writeNow" && sa != "noWriteNow" && sa != "nextWrite")
        throw std::runtime_error("controlDict: stopAt " + sa +
                                 " is not valid (endTime, writeNow, noWriteNow, nextWrite)");
}

void RunTime::setBeginTime(double userBegin) {
    begin_ = userBegin / userScale_;
    const std::string& wc = control_.writeControl;
    if ((wc == "runTime" || wc == "adjustableRunTime" || wc == "adjustable") && control_.writeInterval > 0)
        writeTimeIndex_ = static_cast<long long>(((t_ - begin_) + 0.5 * dt_) / control_.writeInterval);
}

bool RunTime::running() const { return t_ < control_.endTime - 0.5 * dt_; }

void RunTime::setDeltaT(double dt, bool adjustToWrite) {
    dt_ = dt;
    if (adjustToWrite && (control_.writeControl == "adjustableRunTime" || control_.writeControl == "adjustable"))
        adjustDeltaTForWrite();
    // setTimeStep overrides the solver's choice and the write-time
    // adjustment, as OpenFOAM v1912, whose function object acts once per
    // time index (a static index): when the solver's setInitialDeltaT
    // already set the step at index 0, the first step keeps the solver's
    // (write-adjusted) step.
    if (adjustToWrite) adjustIndex_ = index_;
    if (dtFunction_ && adjustToWrite && index_ != dtFunctionIndex_) {
        dtFunctionIndex_ = index_;
        dt_ = dtFunction_(t_);
    }
    if (dtAdjuster_ && adjustToWrite) {
        const double newDt = dtAdjuster_(dt_);
        if (index_ != dtAdjusterIndex_ && newDt < dt_) {
            dtAdjusterIndex_ = index_;
            dt_ = newDt;
        }
    }
}

// OpenFOAM Time::adjustDeltaT: land exactly on the next write time.
void RunTime::adjustDeltaTForWrite() {
    const double wi = control_.writeInterval;
    if (wi <= 0) return;
    double toNext = std::max(0.0, double(writeTimeIndex_ + 1) * wi - (t_ - begin_));
    if (nextAction_ && io::foundationDialect()) toNext = std::min(toNext, nextAction_(t_));
    if (foNextAction_ && io::foundationDialect()) toNext = std::min(toNext, foNextAction_());
    const double nSteps = toNext / dt_;
    if (nSteps < 2147483647.0 && io::foundationDialect()) {
        // OpenFOAM 13: allow up to 1% longer steps before splitting, and
        // no limit on the change.
        const long long n = static_cast<long long>(nSteps + 0.99);
        if (n > 0) dt_ = toNext / static_cast<double>(n);
    } else if (nSteps < 2147483647.0) {
        const double nStepsToNext = std::max(1.0, std::round(nSteps));
        const double newDt = toNext / nStepsToNext;
        dt_ = newDt >= dt_ ? std::min(newDt, 2.0 * dt_) : std::max(newDt, 0.2 * dt_);
    }
}

void RunTime::increment() {
    if (stepStartDt_ && index_ > startIndex_) setDeltaT(stepStartDt_(t_));
    // OpenFOAM's Time::operator++: deltaT0 = the step saved at the previous
    // increment (in the first step, the start's time step, before any
    // adjustment). An ESI run from index 0 has no use for it in its first
    // step (backward is Euler there); a restart's backward ddt uses the
    // written step, and OpenFOAM 13 and 14 use controlDict's in the first
    // step too, for the fields that already have two old levels.
    writtenDt0_ = index_ > startIndex_ ? lastDt_ : initDt_;
    dt0_ = index_ > startIndex_ ? lastDt_ : startIndex_ > 0 || io::foundationDialect() ? initDt_ : dt_;
    lastDt_ = dt_;
    const double oldT = t_;
    t_ += dt_;
    ++index_;
    fv::setRelaxationTime(t_ * userScale_);
    // Snap to round-off of the time name, as OpenFOAM does for clean names.
    name_ = io::timeName(t_ * userScale_, control_);
    writeTime_ = false;
    const std::string& wc = control_.writeControl;
    if (wc == "timeStep") {
        const long long wi = std::max<long long>(1, static_cast<long long>(control_.writeInterval));
        writeTime_ = index_ % wi == 0;
    } else if (wc == "runTime" || wc == "adjustableRunTime" || wc == "adjustable") {
        const long long wIndex = static_cast<long long>(((t_ - begin_) + 0.5 * dt_) / control_.writeInterval);
        if (wIndex > writeTimeIndex_) {
            writeTime_ = true;
            writeTimeIndex_ = wIndex;
        }
    } else {
        throw std::runtime_error("system/controlDict: writeControl " + wc +
                                 " is not supported (timeStep, runTime and adjustableRunTime are)");
    }
    // OpenFOAM Time::operator++: controlDict stopAt other than endTime ends
    // the run at this step (writeNow also writes it; nextWrite at the next
    // write time).
    if (!(t_ > control_.endTime + 0.5 * dt_)) {
        const std::string& sa = control_.stopAt;
        if (sa == "noWriteNow") {
            control_.endTime = t_;
        } else if (sa == "writeNow") {
            control_.endTime = t_;
            writeTime_ = true;
        } else if (sa == "nextWrite" && writeTime_) {
            control_.endTime = t_;
        }
    }
    // OpenFOAM Time::operator++: at a write time (v1912; every step in
    // OpenFOAM 13), raise timePrecision until the name read back differs
    // from the previous time by deltaT (within max(min(10^-precision,
    // 0.1 deltaT), small), OpenFOAM 13 with the controlDict precision and
    // small = epsilon); the raised precision stays.
    const bool foundation = io::foundationDialect();
    if (writeTime_ || foundation) {
        const int maxPrecision = 3 + 15;  // 3 - log10(small), both versions
        const int tolPrecision = foundation ? basePrecision_ : control_.timePrecision;
        const double small = foundation ? std::numeric_limits<double>::epsilon() : 1e-15;
        // In user time (crank-angle degrees on an engine), as the name is.
        const double tol = std::max(std::min(std::pow(10.0, -tolPrecision), 0.1 * dt_ * userScale_), small);
        auto off = [&] {
            char* end = nullptr;
            const double v = std::strtod(name_.c_str(), &end);
            const double d = userScale_ == 1 ? v - oldT - dt_ : v - (oldT + dt_) * userScale_;
            return end != name_.c_str() && std::abs(d) > tol;
        };
        if (off()) {
            while (control_.timePrecision < maxPrecision && off()) {
                ++control_.timePrecision;
                name_ = io::timeName(t_ * userScale_, control_);
            }
        }
    }
}

// ============================================================== solver

// What the momentum transport models use from the solver.
class IncompressibleSolver::SolverServices final : public models::TransportServices {
public:
    explicit SolverServices(IncompressibleSolver& s) : s_(s) {}
    linalg::LinearSolver& linearSolver(const std::string& name) override { return s_.linearSolver(name); }
    void logSolve(const std::vector<linalg::SolverPerformance>& perf) override { s_.logSolve(perf); }
    std::ostream& log() override { return s_.log_; }
    std::string num(double x) const override { return s_.num(x); }
    const io::Dictionary& fvSolution() const override { return s_.case_.fvSolution(); }
    bool transient() const override { return s_.algorithm_ != "SIMPLE"; }
    double deltaT() const override { return s_.time_->deltaT(); }
    double deltaT0() const override { return s_.time_->deltaT0(); }
    long long timeIndex() const override { return s_.time_->timeIndex(); }
    // An incompressible model (no density field) takes the kinematic
    // sources even where the momentum sources are density-weighted
    // (interFoam: fvOptions(k) of the mixture's incompressible model).
    // (None yet while the turbulence model is built: the v2412 wall
    // distance equation asks for them.)
    void addSources(fv::fvScalarMatrix& eqn) override {
        if (!s_.fvOptions_) return;
        if (s_.densityField())
            s_.fvOptions_->addSup(eqn);
        else
            s_.fvOptions_->addSupKinematic(eqn);
    }
    void constrain(fv::fvScalarMatrix& eqn) override {
        if (s_.fvOptions_) s_.fvOptions_->constrain(eqn);
    }
    void correctField(fv::volScalarField& psi) override {
        if (s_.fvOptions_) s_.fvOptions_->correct(psi);
    }
    void addSources(fv::FvMatrix<SymmTensor>& eqn) override {
        if (s_.densityField())
            s_.fvOptions_->addSup(eqn);
        else
            s_.fvOptions_->addSupKinematic(eqn);
    }
    void constrain(fv::FvMatrix<SymmTensor>& eqn) override { s_.fvOptions_->constrain(eqn); }
    void correctField(fv::VolField<SymmTensor>& psi) override { s_.fvOptions_->correct(psi); }
    const fv::volScalarField* rho() const override { return s_.densityField(); }
    const fv::volScalarField* mu() const override { return s_.dynamicViscosityField(); }
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override { s_.addRhoDdt(eqn, psi); }
    void addRhoDdt(fv::FvMatrix<SymmTensor>& eqn, const fv::VolField<SymmTensor>& psi) override {
        s_.addRhoDdt(eqn, psi);
    }
    const fv::volScalarField* laminarNu() const override { return s_.laminarViscosityField(); }
    Vec3 gravity() const override {
        // The solvers without a buoyancy term read constant/g only for the
        // model (v1912 to v2606: meshObjects::gravity).
        if (!s_.gravityRead_ && !g_ && !io::foundationDialect()) {
            const std::string file = s_.case_.dir() + "/constant/g";
            if (!io::fileExists(file)) throw std::runtime_error("the turbulence model needs " + file);
            io::ParseOptions po;
            po.caseDir = s_.case_.dir();
            g_ = std::make_unique<Vec3>(io::readDictionary(file, po).get<Vec3>("value"));
        }
        return g_ ? *g_ : s_.g_;
    }
    const scalar* meshPhi() const override { return s_.motion_ ? s_.ddtMeshPhi().data() : nullptr; }
    const fv::surfaceScalarField* volumetricFlux() const override { return s_.turbulenceVolumetricFlux(); }

private:
    IncompressibleSolver& s_;
    mutable std::unique_ptr<Vec3> g_;
};

// What function objects read from the solver.
class IncompressibleSolver::FunctionObjectHost final : public functionObjects::Host {
public:
    explicit FunctionObjectHost(IncompressibleSolver& s) : sp_(&s) {}
    // Adaptive refinement: the solver rebuilt on the new mesh takes over.
    void rebind(IncompressibleSolver& s) { sp_ = &s; }
    // Before the solver goes: the start time stays the run's
    // (postProcessing/<name>/<start>), not the rebuilt solver's.
    void keepStartTime() {
        if (start_) return;
        startName_ = startTimeName();
        fileStartName_ = fileStartTimeName();
        startValue_ = startTime();
        start_ = true;
    }
    const io::Case& caseRef() const override { return s().case_; }
    bool runsCloudsModel() const override { return s().runsCloudsModel(); }
    const BodyMotion* bodyMotion() const override { return s().startedBodyMotion(); }
    const LaplacianMotion* laplacianMotion() const override { return s().laplacianMotion_.get(); }
    bool interfaceTrackingMesh() const override { return s().interfaceTracking_ != nullptr; }
    std::vector<Vec3> freeSurfaceControlPoints() const override {
        return s().interfaceTracking_ ? s().interfaceTracking_->controlPointsFaOrder() : std::vector<Vec3>{};
    }
    const fv::FvContext& context() const override { return *s().ctx_; }
    const PolyMesh& polyMesh() const override { return *s().polyMesh_; }
    const fv::FvSchemes& schemes() const override { return s().schemes_; }
    std::ostream& log() override { return s().log_; }
    std::string num(double x) const override { return s().num(x); }
    double time() const override { return s().time_->value(); }
    // crankConRod engines: user time in crank-angle degrees.
    double timeToUserTime(double t) const override { return t * s().time_->userTimeScale(); }
    double userTimeToTime(double t) const override { return t / s().time_->userTimeScale(); }
    const std::string& timeName() const override { return s().time_->timeName(); }
    long long timeIndex() const override { return s().time_->timeIndex(); }
    const std::string& startTimeName() const override { return start_ ? startName_ : s().startTimeName_; }
    const std::string& fileStartTimeName() const override {
        if (start_) return fileStartName_;
        return s().fileStartTimeName_.empty() ? s().startTimeName_ : s().fileStartTimeName_;
    }
    double startTime() const override { return start_ ? startValue_ : s().startTimeValue_; }
    bool writeTime() const override { return s().time_->writeTime(); }
    double deltaT() const override { return s().time_->deltaT(); }
    double deltaT0() const override { return s().time_->deltaT0(); }
    bool transient() const override { return s().algorithm_ != "SIMPLE"; }
    const fv::volVectorField& U() const override { return *s().U_; }
    const fv::volScalarField& p() const override { return *s().p_; }
    const fv::surfaceScalarField& phi() const override { return *s().phi_; }
    const models::IncompressibleMomentumTransport& turbulence() const override { return *s().turbulence_; }
    scalar nu() const override { return s().nu_; }
    bool nuIsField() const override { return s().nuIsField_; }
    const fv::volScalarField* findScalarField(const std::string& name) const override {
        if (s().hasPressure() && name == s().p_->name()) return s().p_.get();
        if (const fv::volScalarField* f = s().findExtraScalarField(name)) return f;
        return s().turbulence_->findField(name);
    }
    const fv::surfaceScalarField* findSurfaceField(const std::string& name) const override {
        return s().findExtraSurfaceField(name);
    }
    bool registersScalarField(const std::string& name) const override {
        if (s().hasPressure() && name == s().p_->name()) return true;
        if (s().findExtraScalarField(name)) return true;
        return s().turbulence_->registersField(name);
    }
    bool compressible() const override { return s().compressible_; }
    const thermo::FluidThermo* thermo() const override { return s().fluidThermo(); }
    const thermo::Chemistry* chemistry() const override { return s().chemistryModel(); }
    std::unique_ptr<fv::volScalarField> speciesDiffusivity() const override { return s().speciesDiffusivityField(); }
    std::unique_ptr<fv::surfaceScalarField> heatFlux() const override { return s().heatFluxField(); }
    std::vector<const lagrangian::KinematicCloud*> clouds() const override {
        std::vector<const lagrangian::KinematicCloud*> v = s().lagrangianClouds();
        v.insert(v.end(), functionObjectClouds.begin(), functionObjectClouds.end());
        return v;
    }
    bool postProcessing() const override { return s().postProcessing_; }
    functionObjects::Host* regionHost(const std::string& region) override {
        return s().regionFunctionObjectHost(*this, region);
    }
    std::string filmRegionName() const override { return s().filmRegionName(); }
    void setDeltaTFunction(std::function<double(double)> f) override { s().time_->setDeltaTFunction(std::move(f)); }
    void setDeltaTAdjuster(std::function<double(double)> f) override { s().time_->setDeltaTAdjuster(std::move(f)); }
    void setStepStartDeltaTFunction(std::function<double(double)> f) override {
        s().time_->setStepStartDeltaTFunction(std::move(f));
    }
    bool setDeltaT(double dt) override {
        s().time_->setDeltaT(dt, true);
        return true;
    }
    double endTime() const override { return s().time_->endTime(); }
    void requestStop(StopAt when) override {
        if (s().stopRequested_ && when != StopAt::now) return;
        s().stopRequested_ = true;
        s().stopAt_ = static_cast<int>(when);
        s().stopIndex_ = s().time_->timeIndex();
    }
    bool keepsOldTime(const std::string& name) const override { return s().keepsOldTime(name); }
    const fv::volScalarField* rho() const override { return s().densityField(); }
    const fv::volScalarField* mu() const override { return s().dynamicViscosityField(); }
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override { s().addRhoDdt(eqn, psi); }
    bool phaseForces(const std::string& phase, std::vector<io::FieldData>& out) override {
        return s().phaseForceFields(phase, out);
    }
    bool wallBoilingProperty(const std::string& property, io::FieldData& out) const override {
        return s().wallBoilingPropertyField(property, out);
    }
    bool phaseMap(io::FieldData& out) const override { return s().phaseMapField(out); }
    bool phaseYPlus(const std::string& phase, label patchi, scalar* out) const override {
        return s().phaseYPlusPatch(phase, patchi, out);
    }
    bool populationBalance(const std::string& name, functionObjects::PopulationBalanceView& out) const override {
        return s().populationBalanceView(name, out);
    }
    const fv::OptionsHost* optionsHost() const override { return s().optionsHost_.get(); }
    bool meshMoving() const override { return s().meshMoving(); }
    fv::FvOptions* caseOptions() const override { return s().fvOptions_.get(); }
    std::vector<const fv::FvOption*> porosityModels() const override {
        std::vector<const fv::FvOption*> out = functionObjects::Host::porosityModels();
        for (const fv::FvOption* z : s().porosityZones()) out.push_back(z);
        return out;
    }
    const fv::volScalarField* mixtureNu() const override { return s().laminarViscosityField(); }
    const fv::volScalarField* mixtureForceDensity() const override { return s().mixtureForceDensityField(); }
    bool zeroFluxField(const std::string& name) const override { return s().zeroFluxField(name); }
    std::string hydrostaticPressure(const functionObjects::HydrostaticPressureRequest& r) override {
        return s().hydrostaticPressure(r);
    }
    linalg::LinearSolver& linearSolver(const std::string& name) override { return s().linearSolver(name); }
    // Solves of function objects do not take part in residualControl
    // (OpenFOAM checks it before function objects run).
    void logSolve(const std::vector<linalg::SolverPerformance>& perf) override { s().logSolve(perf, false); }
    const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance()
        const override {
        return s().solverPerf_;
    }

private:
    IncompressibleSolver* sp_;
    bool start_ = false;
    std::string startName_, fileStartName_;
    double startValue_ = 0;
    IncompressibleSolver& s() const { return *sp_; }
};

double foundationUserTimeScale(const io::ControlDict& control) {
    const io::Dictionary* userTime = io::foundationDialect() ? control.dict.findDict("userTime") : nullptr;
    if (!userTime) return 1;
    const std::string type = userTime->get<std::string>("type");
    if (type == "engine") {
        const bool omega = userTime->found("omega"), rpm = userTime->found("rpm");
        if (omega == rpm)
            throw std::runtime_error(
                "system/controlDict/userTime: give one of the rotational speeds omega "
                "and rpm");
        constexpr double pi = 3.14159265358979323846;
        const double w = omega ? userTime->get<double>("omega") : userTime->get<double>("rpm") * (2 * pi / 60);
        const double userScale = w * 180.0 / pi;  // OpenFOAM radToDeg
        io::setUserTimeUnit("CAD", 1 / userScale);
        return userScale;
    }
    if (type != "real")
        throw std::runtime_error("system/controlDict/userTime: unknown type " + type + " (engine, real)");
    return 1;
}

IncompressibleSolver::IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm)
    : IncompressibleSolver(caseDir, log, algorithm, Setup{}) {}

IncompressibleSolver::IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                                           bool compressible)
    : IncompressibleSolver(caseDir, log, algorithm, Setup{"p", false, compressible}) {}

IncompressibleSolver::IncompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                                           const Setup& setup)
    : setup_(setup),
      compressible_(setup.compressible),
      log_(log),
      algorithm_(algorithm),
      case_(caseDir, setup.region),
      schemes_(case_.fvSchemes()) {
    start_ = std::chrono::steady_clock::now();
    cpu0_ = cpuSeconds();
    allowAcmiScale(setup.acmiScale);
    const io::ControlDict& control = case_.control();
    io::checkCaseSupport(caseDir, control.dict, setup.movingMesh, setup.refiningMesh, setup.interfaceTracking,
                         setup.meshToMesh, algorithm == "potentialFlow");
    const io::TimeDir t0 = io::startTimeDir(case_.dataDir(), control);
    functionsModule_ = io::foundationDialect() && control.dict.getOrDefault<std::string>("solver", "") == "functions";
    if (functionsModule_ && control.dict.found("subSolverTime") &&
        std::abs(control.dict.get<double>("subSolverTime") - t0.value) > 1e-12 * std::max(1.0, std::abs(t0.value)))
        io::refuse("functionsModule", "system/controlDict: subSolverTime other than the start time (" + t0.name +
                                          ") is not supported yet");
    if (functionsModule_)  // read by the sub-solver, which solves nothing here
        if (const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE"))
            for (const io::Entry* e : pd->entries()) e->markUsed();
    log_ << "Create time\n\n";
    const long long startIndex = std::max(0LL, uniformTimeIndex(t0.name));
    double restartDt = 0, restartDt0 = 0;
    double beginTime = t0.value;
    {
        const std::string tf = case_.dataDir() + "/" + t0.name + "/uniform/time";
        if (io::fileExists(tf)) {
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary d = io::readDictionary(tf, po);
            d.readIfPresent("deltaT", restartDt);
            d.readIfPresent("deltaT0", restartDt0);
            if (io::foundationDialect()) d.readIfPresent("beginTime", beginTime);
        }
    }
    // OpenFOAM 13/14 Time::setControls: controlDict's beginTime, else the
    // start time's uniform/time, else the start time.
    if (io::foundationDialect()) control.dict.readIfPresent("beginTime", beginTime);
    // A solver rebuilt after a topology change (refiner, meshToMesh) keeps
    // the run's begin time: OpenFOAM's Time lives on across the change, and
    // the written uniform/time must not move the next run's write times.
    if (io::foundationDialect() && io::caseOverlay() && !control.dict.found("beginTime") && !rebuildRestartsBeginTime())
        io::foundationBeginTime(beginTime);
    restartDeltaT0_ = restartDt0;
    // Engine solvers: crankConRod runs in crank-angle degrees.
    double userScale = 1;
    // OpenFOAM 13: controlDict `userTime { type engine; omega <rad/s>; }`
    // (or rpm) runs in crank-angle degrees too.
    const io::Dictionary* userTime = io::foundationDialect() ? control.dict.findDict("userTime") : nullptr;
    if (userTime) userScale = foundationUserTimeScale(control);
    if (setup.engineMesh || (userTime && userScale != 1)) {
        if (setup.engineMesh) {
            const std::string eg = case_.constantDir() + "/engineGeometry";
            io::ParseOptions po;
            po.caseDir = caseDir;
            userScale = engineUserTimeScale(io::readDictionary(eg, po));
        }
        case_.setUserTimeScale(userScale);
        // Function objects keep their times in user time in OpenFOAM
        // (timeStart/timeEnd and runTime intervals are converted by the
        // function object list; table time columns are written in user
        // time). Checked so far: coded (setDeltaT, userTimeToTime) and
        // momentum; the others may write seconds in their tables.
        const io::Dictionary* fos = control.dict.findDict("functions");
        if (userScale != 1 && fos) {
            for (const io::Entry* e : fos->entries()) {
                if (!e->isDict() || !e->dict().getOrDefault<bool>("enabled", true)) continue;
                const std::string type = e->dict().getOrDefault<std::string>("type", "");
                // Checked in user time: these and, in OpenFOAM 13 cases
                // (tables write the time name), the ones below.
                static const std::set<std::string> checked = {"coded", "momentum", "setTimeStep", "fluidMaxDeltaT"};
                static const std::set<std::string> checked13 = {"multiValveEngineState", "bXiProgress",
                                                                "volFieldValue",         "checkMesh",
                                                                "stopAtTimeStep",        "writeObjects"};
                if (!checked.count(type) && !(io::foundationDialect() && checked13.count(type)))
                    io::refuse("functions", "function object " + e->keyword() + " (" + type +
                                                ") with a crank-angle engine time (engineType crankConRod): "
                                                "only coded, momentum, setTimeStep, fluidMaxDeltaT and (OpenFOAM 13) "
                                                "multiValveEngineState, bXiProgress, volFieldValue, checkMesh, "
                                                "stopAtTimeStep and writeObjects are supported");
            }
        }
    }
    // OpenFOAM 13 writes uniform/time's deltaT and deltaT0 in user time.
    if (userTime && userScale != 1 && !setup.engineMesh) {
        restartDt /= userScale;
        restartDt0 /= userScale;
        restartDeltaT0_ = restartDt0;
    }
    time_ = std::make_unique<RunTime>(control, t0.value, startIndex, userScale);
    schemes_.setTimeSource([this] { return time_->value(); });
    // With adjustTimeStep, OpenFOAM continues from the written time step
    // (a fixed time step comes from controlDict, as edited).
    if (control.adjustTimeStep && restartDt > 0) {
        time_->setRestartDeltaT(restartDt, restartDt0 > 0 ? restartDt0 : restartDt);
    }
    if (io::foundationDialect()) {
        time_->setBeginTime(beginTime);
        io::setFoundationBeginTime(beginTime);
    }
    startTimeName_ = t0.name;
    startTimeValue_ = t0.value;

    log_ << "Create mesh for time = " << t0.name << "\n\n";
    bool freshDecomposedNcc = false;  // the whole-mesh stitch read here, at constant/polyMesh's points
    {
        struct StitchScope {
            explicit StitchScope(bool allow) { allowMovingNonConformalStitch(allow); }
            ~StitchScope() { allowMovingNonConformalStitch(false); }
        } stitchScope(setup_.movingMesh && setup_.stitchMovingCouples);
        // Decomposed runs stitch non-conformal couples across processors
        // (parallel/split_ncc): every processor stitches the whole mesh.
        struct DecomposedStitchScope {
            explicit DecomposedStitchScope(bool allow) { allowDecomposedNonConformalStitch(allow); }
            ~DecomposedStitchScope() { allowDecomposedNonConformalStitch(false); }
        } decomposedStitchScope(parallel::nRanks() > 1);
        // (potentialFoam ignores a moving mesh's dynamicMeshDict: its
        // couples are stitched as on a static mesh)
        struct StaticReadScope {
            explicit StaticReadScope(bool on) { io::setStaticMeshRead(on); }
            ~StaticReadScope() { io::setStaticMeshRead(false); }
        } staticReadScope(algorithm == "potentialFlow");
        polyMesh_ = &case_.readMesh();
        // Solvers without the moving stitch couple the original patches as
        // cyclicAMI pairs in serial; split across processors that has no
        // counterpart yet.
        if (parallel::nRanks() > 1 && setup_.movingMesh && !setup_.stitchMovingCouples &&
            parallel::any(parallel::hasNonConformalCouples(*polyMesh_)))
            io::refuse("dynamicMesh", case_.dir() +
                                          "/constant/polyMesh/boundary: moving non-conformal couples in a decomposed " +
                                          "run of this solver are not supported yet (it runs them in serial only)");
        if (parallel::nRanks() > 1 && parallel::any(parallel::hasNonConformalCouples(*polyMesh_))) {
            // (after a meshToMesh swap: the meshes the processors' new
            // meshes were cut from; after a refinement: the refiner's whole
            // mesh and addressing)
            const std::shared_ptr<parallel::DecomposedNcc> carried = parallel::activeDecomposedNcc();
            if (carried && carried->carried) {
                carried->carried = false;
                nccDecomposed_ = carried;
            } else {
                freshDecomposedNcc = true;
                const auto [gdir, ldir] = meshToMeshMeshDirs();
                const std::string region = case_.region().empty() ? "" : "/" + case_.region();
                nccDecomposed_ = parallel::makeDecomposedNcc(
                    *polyMesh_, gdir.empty() ? case_.dir() + "/constant" + region + "/polyMesh" : gdir,
                    ldir.empty() ? case_.dataDir() + "/constant" + region + "/polyMesh" : ldir);
            }
            parallel::setActiveDecomposedNcc(nccDecomposed_);
            if (!case_.region().empty()) {
                nccDecomposed_->region = case_.region();
                parallel::registerRegionDecomposedNcc(nccDecomposed_);
            }
        }
    }
    // A static mesh whose start time holds its own points (written by a
    // shape optimisation's cycles): OpenFOAM reads the points from their
    // own instance, the start time.
    if (!setup_.movingMesh) {
        const std::string pf = case_.dataDir() + "/" + startTimeName_ + "/polyMesh/points";
        if (io::fileExists(pf)) {
            PolyMesh& pm = const_cast<PolyMesh&>(*polyMesh_);
            std::vector<Vec3> pts = io::readPoints(pf);
            if (pts.size() != pm.points.size())
                throw std::runtime_error(pf + ": " + std::to_string(pts.size()) + " points, the mesh has " +
                                         std::to_string(pm.points.size()));
            pm.points = std::move(pts);
        }
    }
    readAcmiScales(time_->value());
    // A moving mesh: the solver and its models see the moved points
    // (movedMesh_), at the start time's positions on a restart.
    if (setup_.movingMesh) createMeshMotion(time_->value());
    // A decomposed restart of moving couples: the whole-mesh stitch was read
    // at constant/polyMesh's points, before the start time's (OpenFOAM
    // stitches the couples at the points it starts from).
    if (nccDecomposed_ && freshDecomposedNcc && movedMesh_ && time_->value() != 0 && !io::caseOverlay() &&
        std::getenv("VELA_NCC_RESTART_POINTS") == nullptr) {
        parallel::updateDecomposedNccPoints(*nccDecomposed_, *movedMesh_);
        if (nccDecomposed_->mapped) nccDecomposed_->previousPoints = parallel::decomposedRegionMesh(*nccDecomposed_).points;
    }
    if (setup_.refiningMesh && (!motion_ || motion_->refiner() || motion_->refining())) createRefinement();
    if (motion_ && motion_->meshToMesh()) createMeshToMesh();
    if (!acmiScales_.empty() && meshDynamic())
        io::refuse("cyclicACMIScale", "a time-varying cyclicACMI scale on a moving or refining mesh");
    const PolyMesh& pm = *polyMesh_;
    // Decomposed runs: processor patches become coupled faces to ghost
    // cells filled from the neighbouring processors.
    const std::vector<parallel::ProcessorPatch> procPatches = parallel::processorPatches(pm, case_.meshExtras());
    label haloOffset = 0;
    std::shared_ptr<const parallel::AmiHalo> amiHalo;
    // (decomposed: every process takes the coupled path, whose set-up has
    // collectives, also for a mesh, e.g. a region, with no processor patch)
    if (procPatches.empty() && !parallel::active()) {
        mesh_ = std::make_unique<FvMesh>(pm);
    } else {
        // cyclicAMI pairs split between processors: weights from both
        // halves gathered on every process, ghosts filled by an AmiHalo. A
        // moving mesh builds them again after each move (collective).
        decomposedCouplings_ = [procPatches](const PolyMesh& m, std::shared_ptr<const parallel::AmiHalo>* halo,
                                             label* haloOffset) {
            const std::vector<char> splitAmi = parallel::splitAmiPatches(m, &procPatches);
            const MeshGeometry g = computeGeometry(m);
            Couplings cp = buildCouplings(m, g, splitAmi);
            parallel::AmiHaloPlan amiPlan = parallel::addSplitAmiCouplings(cp, m, g, splitAmi, &procPatches);
            parallel::AmiHaloPlan nccPlan = parallel::addSplitNonConformalCouplings(cp, m, g);
            *haloOffset = parallel::addProcessorCouplings(cp, m, g, procPatches);
            // (the processor ghosts are no placeholders)
            if (!cp.ghostPlaceholder.empty()) cp.ghostPlaceholder.resize(static_cast<std::size_t>(cp.nGhosts), 0);
            if (parallel::activeDecomposedNcc()) {
                if (parallel::any(!cp.splitAmi.empty()))
                    io::refuse("nonConformalCyclic",
                               "non-conformal couples and cyclicAMI pairs split between processors in one "
                               "decomposed run are not supported yet");
                *halo = std::make_shared<const parallel::AmiHalo>(std::move(nccPlan), m.nCells);
            } else if (!cp.splitAmi.empty()) {
                *halo = std::make_shared<const parallel::AmiHalo>(std::move(amiPlan), m.nCells);
            }
            return cp;
        };
        Couplings cp = decomposedCouplings_(pm, &amiHalo, &haloOffset);
        mesh_ = std::make_unique<FvMesh>(pm, std::move(cp));
    }
    ctx_ = std::make_unique<fv::FvContext>(*mesh_);
    // The motion's inverseDistance diffusivity makes OpenFOAM's wall
    // distance before the turbulence model does (v1912/v2412).
    if (motion_ && !motion_->multi() && !motion_->list() && !motion_->bodyMotion() && !motion_->solidBody())
        LaplacianMotion::shareWallDist(*ctx_, *polyMesh_, *motion_);
    ctx_->registry().setPolyMesh(polyMesh_);
    ctx_->registry().setStartTime(case_.dataDir(), t0.name);
    // pimpleFoam makes its flux relative with the ddt scheme's mesh flux.
    ctx_->setBackwardOnMovingMesh(setup_.interfaceTracking && !setup_.compressible);
    // interpolationSchemes default skewCorrected linear: fvc::flux,
    // interpolate(U) (Uf), interpolate(rAU) and the ddtCorr old-time flux
    // add OpenFOAM's skewness correction (other entries: see below).
    if (const io::Dictionary* is = case_.fvSchemes().findDict("interpolationSchemes")) {
        if (const io::Entry* e = is->findEntry("default", false, false);
            e && e->isStream() && io::toString(e->stream()) == "skewCorrected linear" && algorithm_ != "central") {
            // The compressible and buoyant solvers interpolate rho, rhorAU,
            // ... linearly: on a skewed mesh OpenFOAM's skew correction of
            // those moves hotRoom's velocity by 1 to 20 percent.
            if (setup_.compressible && !setup_.pressureReference)
                io::refuse("interpolationSchemes", case_.fvSchemes().sourceName() +
                                                       ": interpolationSchemes default skewCorrected linear in " +
                                                       case_.control().application +
                                                       " (its face interpolation is linear)");
            // OpenFOAM 13/14 also skew-correct the viscous stress's
            // interpolate(nuEff) and dotInterpolate(Sf, dev2(T(grad(U)))),
            // which Vela does not.
            if (io::foundationDialect())
                io::refuse("interpolationSchemes", case_.fvSchemes().sourceName() +
                                                       ": interpolationSchemes default skewCorrected linear in an "
                                                       "OpenFOAM 13/14 case (the viscous stress's interpolations "
                                                       "are not skew-corrected)");
            ctx_->setSkewCorrectedInterpolation(true);
        }
    }
    ctx_->setFaceZones(&case_.meshExtras().faceZones);
    if (!procPatches.empty()) {
        ctx_->setProcessorHalo(std::make_shared<const parallel::ProcessorHalo>(
                                   procPatches, parallel::processorFaceCells(pm, procPatches), pm.nCells),
                               haloOffset);
    }
    if (amiHalo) ctx_->setAmiHalo(amiHalo);
    ctx_->registry().setTime(time_->value());  // seconds (t0.value is in user time)
    ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
    ctx_->registry().setSchemes(&schemes_);
    ctx_->registry().setFvSolution(&case_.fvSolution());
    // fvSolution cache { grad(U); ... }: gradients reused while their field
    // is unchanged (OpenFOAM solution::cache; "active false" turns it off).
    if (case_.fvSolution().isDict("cache")) {
        const io::Dictionary& cd = case_.fvSolution().subDict("cache");
        if (!cd.found("active") || cd.get<bool>("active")) {
            std::set<std::string> names;
            for (const std::string& k : cd.keys())
                if (k != "active") names.insert(k);
            ctx_->registry().setCachedNames(std::move(names));
        }
    }

    if (!hasPressure()) {
        p_ = std::make_unique<fv::volScalarField>(*ctx_, "p", scalar(0), "calculated");
    } else {
        log_ << "Reading field " << setup_.pressureName << "\n\n";
        pdata_ = case_.readField(setup_.pressureName, t0.name);
        p_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, pdata_));
    }
    const std::string UName = setup_.phase.empty() ? setup_.velocityName : "U." + setup_.phase;
    const std::string phiName = setup_.phase.empty() ? "phi" : "phi." + setup_.phase;
    if (setup_.readU) {
        log_ << "Reading field " << UName << "\n\n";
        Udata_ = case_.readField(UName, t0.name);
        U_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(*ctx_, Udata_));
        // OpenFOAM 13/14's meanVelocityForce changes the cells after U's last
        // evaluation; the values written are the ones the next step starts from.
        // (Not on moving and refining meshes: the first mesh change comes
        // before U is used, and a solver rebuilt after a refinement reads
        // mapped values here, not written ones.)
        if (io::foundationDialect() && !meshDynamic()) holdReadProcessorValues(*U_, Udata_);
        if (io::foundationDialect()) keepReadRotatingWallValues(*U_, Udata_);
        readActiveBaffles();
    } else {
        U_ = std::make_unique<fv::volVectorField>(*ctx_, "U", Vec3{}, "calculated");
    }

    if (!setup_.passive || setup_.readU) log_ << "Reading/calculating face flux field " << phiName << "\n\n";
    if (case_.hasField(phiName, t0.name) && setup_.readU) {
        phi_ = std::make_unique<fv::surfaceScalarField>(makeSurfaceField(*ctx_, case_.readField(phiName, t0.name)));
    } else {
        phi_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*U_));
        phi_->setName(phiName);
    }
    // Fields that boundary conditions may look up (totalPressure reads U and
    // phi, turbulence inlet conditions read U, ...).
    if (hasPressure()) ctx_->registry().add(*p_);
    ctx_->registry().add(*U_);
    ctx_->registry().add(*phi_);

    // Pressure reference (OpenFOAM setRefCell).
    const io::Dictionary& fvSol = case_.fvSolution();
    // Transient compressible runs never need a reference level (the
    // pressure equation has a time derivative).
    // The buoyant solvers (p_rgh) set a reference level in both cases.
    // OpenFOAM 13/14 (pressureReference): a transient run reads the level
    // too, and applies it when the thermo is incompressible.
    // (Looked up without marking anything read: solvers that never use the
    // algorithm dictionary leave it to the unread-entry report.)
    const io::Entry* refEntry = fvSol.findEntry(algorithm_, false, false, false);
    const io::Dictionary* refDict = refEntry && refEntry->isDict() ? &refEntry->dict() : nullptr;
    const bool foundationTransientRef =
        io::foundationDialect() && compressible_ && !setup_.twoPhase && setup_.pressureName == "p" && refDict &&
        (refDict->findEntry("pRefCell", false, false, false) || refDict->findEntry("pRefPoint", false, false, false));
    if (hasPressure() && !setup_.noPressureReference && p_->needReference() &&
        (setup_.pressureReference || foundationTransientRef ||
         !(compressible_ && algorithm_ != "SIMPLE" && (setup_.pressureName == "p" || setup_.twoPhase)))) {
        const io::Dictionary* ad = fvSol.findDict(algorithm_);
        if (!ad) throw std::runtime_error("fvSolution: missing " + algorithm_ + " dictionary");
        // OpenFOAM Foundation's pressureReference asks for a level only
        // when the fluid is incompressible: a transient compressible closed
        // domain runs without one (OpenFOAM 13: a steady one too, its level
        // set by the initial mass; an incompressible thermo without pRefCell
        // fails in OpenFOAM 13 itself).
        const bool foundationNoRef = io::foundationDialect() && compressible_ &&
                                     (algorithm_ != "SIMPLE" || io::foundationCompressibleForms()) &&
                                     !ad->found("pRefCell") && !ad->found("pRefPoint");
        if (foundationNoRef) {
        } else if (ad->found("pRefCell")) {
            // Decomposed runs: the cell index refers to processor 0's mesh,
            // as in OpenFOAM.
            pRefCell_ = ad->get<label>("pRefCell");
            if (parallel::master() && (pRefCell_ < 0 || pRefCell_ >= ctx_->nCells()))
                throw std::runtime_error(algorithm_ + "/pRefCell out of range");
            if (!parallel::master()) pRefCell_ = -1;
        } else if (ad->found("pRefPoint")) {
            const Vec3 pt = ad->get<Vec3>("pRefPoint");
            // Cell whose centre is nearest the point (OpenFOAM uses the
            // cell containing it; identical for points inside convex cells
            // except near faces).
            // A point on a face or corner (pRefPoint (0.1 0.1 1) on the
            // lockExchange mesh) is equally near several centres up to
            // rounding: the lowest-numbered of them is taken, as OpenFOAM's
            // search finds it.
            const auto& C = mesh_->hostGeometry().cellCentres;
            scalar best = 1e300;
            for (std::size_t c = 0; c < C.size(); ++c) best = std::min(best, magSqr(C[c] - pt));
            const scalar tieTol = best * scalar(1e-9) + scalar(1e-300);
            for (std::size_t c = 0; c < C.size(); ++c) {
                if (magSqr(C[c] - pt) <= best + tieTol) {
                    pRefCell_ = static_cast<label>(c);
                    break;
                }
            }
            // OpenFOAM 13 (findRefCell): the nearest cell if the point is on
            // the inner side of all its face planes, else the first cell in
            // order that has it so (a point on a face can fail its nearest
            // cell by rounding). Decomposed: when exactly one processor finds
            // such a cell; otherwise the nearest-centre rule below.
            bool foundByPlanes = false;
            if (io::foundationDialect() && polyMesh_) {
                const PolyMesh& pm = *polyMesh_;
                const MeshGeometry g = computeGeometry(pm);
                std::vector<char> outside(static_cast<std::size_t>(pm.nCells), 0);
                for (label f = 0; f < pm.nFaces(); ++f) {
                    const Vec3 proj = pt - g.faceCentres[static_cast<std::size_t>(f)];
                    const scalar d = dot(g.faceAreas[static_cast<std::size_t>(f)], proj);
                    if (d > 0) outside[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])] = 1;
                    if (f < pm.nInternalFaces() && -d > 0)
                        outside[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])] = 1;
                }
                label c13 = -1;
                if (pRefCell_ >= 0 && !outside[static_cast<std::size_t>(pRefCell_)]) c13 = pRefCell_;
                for (label c = 0; c13 < 0 && c < pm.nCells; ++c)
                    if (!outside[static_cast<std::size_t>(c)]) c13 = c;
                long long nFound = c13 >= 0 ? 1 : 0;
                if (parallel::active()) {
                    long long sum = 0;
                    for (long long v : parallel::allGather(nFound)) sum += v;
                    nFound = sum;
                }
                if (nFound == 1) {
                    foundByPlanes = true;
                    pRefCell_ = c13;
                }
            }
            // Decomposed runs: the processor with the nearest centre keeps
            // it (the lowest rank on a tie).
            if (parallel::active() && !foundByPlanes) {
                const scalar globalBest = parallel::min(best);
                const long long mine = best == globalBest ? parallel::myRank() : parallel::nRanks();
                long long owner = parallel::nRanks();
                for (long long r : parallel::allGather(mine)) owner = std::min(owner, r);
                if (owner != parallel::myRank()) pRefCell_ = -1;
            }
            // OpenFOAM finds the cell once: a refined mesh keeps its label.
            pRefCell_ = static_cast<label>(startValue("pRefCell", static_cast<scalar>(pRefCell_)));
        } else {
            throw std::runtime_error("fvSolution/" + algorithm_ +
                                     ": p needs a reference level; set pRefCell or pRefPoint, and pRefValue");
        }
        if (!foundationNoRef) pRefValue_ = ad->get<scalar>("pRefValue");
    }

    io::TransportProperties tp;
    if (compressible_ || setup_.twoPhase || setup_.passive) {
        // The fluid properties come from thermophysicalProperties or from the
        // phases (read by the derived solver); the single-phase transport
        // model is a placeholder that the derived solver does not use.
        tp.model = "Newtonian";
    } else {
        tp = io::readTransportProperties(caseDir);
    }
    if (tp.model != "Newtonian" && !models::ViscosityModel::isGeneralisedNewtonian(tp.model)) {
        io::refuse("transportModel", "transport model " + tp.model +
                                         " is not implemented (Newtonian, CrossPowerLaw, BirdCarreau, "
                                         "HerschelBulkley, powerLaw, Casson)");
    }
    nu_ = static_cast<scalar>(tp.nu);
    nuIsField_ = tp.model != "Newtonian";
    if (!compressible_ && !setup_.twoPhase && !setup_.passive)
        log_ << "Selecting incompressible transport model " << tp.model << "\n";
    transportProps_ = std::make_unique<io::TransportProperties>(tp);
    turbulenceProps_ = std::make_unique<io::TurbulenceProperties>(
        setup_.passive ? io::TurbulenceProperties{} : io::readTurbulenceProperties(caseDir, setup.region));
    // Models checked against OpenFOAM v1912 through refinement and
    // unrefinement (pimpleFoam); the others wait.
    if (refinement_ && turbulenceProps_->simulationType != "laminar") {
        const io::TurbulenceProperties& tp = *turbulenceProps_;
        static const std::set<std::string> ras{"kEpsilon", "RNGkEpsilon", "realizableKE",
                                               "kOmega",   "kOmegaSST",   "SpalartAllmaras"};
        static const std::set<std::string> les{"Smagorinsky", "kEqn", "WALE"};
        std::string why;
        if (tp.simulationType == "RAS" && !ras.count(tp.model))
            why = "the " + tp.model + " model";
        else if (tp.simulationType == "LES" &&
                 (!les.count(tp.model) || tp.dict.findDict("LES") == nullptr ||
                  tp.dict.findDict("LES")->getOrDefault<std::string>("delta", "") != "cubeRootVol"))
            why = "the " + tp.model + " model (LES: Smagorinsky, kEqn and WALE with the cubeRootVol delta so far)";
        else if (tp.simulationType != "RAS" && tp.simulationType != "LES")
            why = tp.simulationType + " turbulence";
        if (!why.empty()) io::refuse("dynamicMesh", "dynamicRefineFvMesh with " + why + " is not supported yet");
    }
    services_ = std::make_unique<SolverServices>(*this);
    // Compressible solvers create the model once their density exists,
    // two-phase ones once the mixture viscosity exists. Passive solvers get
    // a placeholder (laminar, nothing read or written).
    if (setup_.passive) {
        const models::ModelContext mc{
            *U_, *phi_, nu_, schemes_, *services_, case_, startTimeName_, *polyMesh_, transportProps_.get(), ""};
        turbulence_ = models::makeMomentumTransport(*turbulenceProps_, mc);
    } else if (!compressible_ && !setup_.twoPhase && !setup_.deferTurbulence) {
        createTurbulence();
    }

    // MRF zones and finite-volume options (createMRF.H, createFvOptions.H).
    optionsHost_ = std::make_unique<fv::OptionsHost>(
        fv::OptionsHost{*ctx_, pm, case_.meshExtras(), caseDir, t0.name, log_, [this] { return time_->value(); },
                        [this] { return time_->writeTime(); }, [this](double x) { return num(x); }, nu_});
    optionsHost_->region = setup.region;
    optionsHost_->phi = [this]() -> const fv::surfaceScalarField* { return phi_.get(); };
    optionsHost_->schemes = &schemes_;
    // OpenFOAM 13 volumeSource fvModels: their rates in the pressure equation.
    optionsHost_->volumeSources = !compressible_;
    optionsHost_->writePrecision = case_.control().writePrecision;
    if (!compressible_) optionsHost_->deltaT = [this] { return double(time_->deltaT()); };
    optionsHost_->patchForce = [this](const std::vector<std::string>& patches, const std::string& rhoName,
                                      scalar rhoInf) {
        std::string key = rhoName + std::to_string(rhoInf);
        std::vector<label> ids;
        const auto& pl = ctx_->patches();
        for (const std::string& n : patches) {
            label id = -1;
            for (label i = 0; i < static_cast<label>(pl.size()); ++i)
                if (pl[i].name == n) id = i;
            if (id < 0) throw std::runtime_error("patch forces: no patch " + n);
            ids.push_back(id);
            key += "|" + n;
        }
        std::unique_ptr<functionObjects::PatchForces>& pf = optionForces_[key];
        if (!pf) {
            const fv::volScalarField* rho = rhoName == "rhoInf" ? nullptr : ctx_->registry().scalarField(rhoName);
            if (!rho && rhoName == "rho") rho = forceDensityField();
            pf = std::make_unique<functionObjects::PatchForces>(functionObjectHost(), ids, rhoName, rhoInf, rho);
        }
        Vec3 F, M;
        pf->compute(Vec3{}, F, M);
        return F;
    };
    // rhoCentralFoam creates no MRF zones (OpenFOAM v1912 never reads
    // MRFProperties there).
    mrf_ = std::make_unique<fv::MRFZoneList>(*optionsHost_, algorithm_ != "central" && !setup_.noOptions);
    // With adaptive refinement, v1912 sets the rotating-wall velocity of an
    // MRF zone differently after a refinement (not reproduced yet; zones
    // away from walls, or with their walls in nonRotatingPatches, match).
    if (refinement_ && mrf_->hasRotatingWalls())
        io::refuse("dynamicMesh",
                   "dynamicRefineFvMesh with an MRF zone that has rotating walls (boundary faces not in "
                   "nonRotatingPatches) is not supported yet");
    if (setup_.noOptions)
        fvOptions_ = std::make_unique<fv::FvOptions>(*optionsHost_, io::Dictionary{}, "");
    else
        fvOptions_ = std::make_unique<fv::FvOptions>(*optionsHost_);

    // The deviatoric stress divergence is always discretised with Gauss
    // linear (div((nuEff*dev2(T(grad(U))))) in OpenFOAM's tutorials).
    if (const io::Dictionary* ds = case_.fvSchemes().findDict("divSchemes")) {
        for (const char* k :
             {"div((nuEff*dev2(T(grad(U)))))", "div((nuEff*dev(T(grad(U)))))", "div(((rho*nuEff)*dev2(T(grad(U)))))"}) {
            if (const io::Entry* e = ds->findEntry(k, false, false)) {
                if (!e->isStream() || io::toString(e->stream()) != "Gauss linear")
                    io::notices().approximated(ds->sourceName(), std::string("divSchemes/") + k,
                                               "the stress divergence is always discretised with Gauss linear");
            }
        }
    }
    // Face interpolation of cell fields (rAU, HbyA, ...) is always linear;
    // the density-based solver reads its reconstruct(...) schemes itself.
    if (const io::Dictionary* is = case_.fvSchemes().findDict("interpolationSchemes")) {
        for (const io::Entry* e : is->entries()) {
            e->markUsed();
            if (algorithm_ == "central" && e->keyword().rfind("reconstruct(", 0) == 0) continue;
            // default skewCorrected linear: fvc::flux, interpolate(U) (Uf),
            // interpolate(rAU) and the ddtCorr old-time flux add OpenFOAM's
            // skewness correction.
            if (e->keyword() == "default" && ctx_->skewCorrectedInterpolation()) continue;
            // OpenFOAM 13 multiphaseEuler: "fi" is the fractal size groups'
            // flux interpolation, which the population balance reads.
            if (e->keyword() == "fi" && io::foundationDialect() &&
                io::fileExists(case_.constantDir() + "/phaseProperties"))
                continue;
            if (!e->isStream() || io::toString(e->stream()) != "linear")
                io::notices().approximated(is->sourceName(), "interpolationSchemes/" + e->keyword(),
                                           "face interpolation is always linear");
        }
    }
    reportNotices(false);

    // Setup ends once the case is on the device.
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
    profile_ = prof::level() > 0;
}

IncompressibleSolver::~IncompressibleSolver() {
    if (motion_ && ctx_) LaplacianMotion::unshareWallDist(*ctx_, *motion_);
}

void IncompressibleSolver::releaseSetupMemory() {
    if (ctx_) ctx_->mesh().releaseHostGeometry();
}

void IncompressibleSolver::createTurbulence(fv::volVectorField* Uturb, bool validate) {
    const io::TurbulenceProperties& turb = *turbulenceProps_;
    log_ << "Selecting momentum transport model type "
         << (turb.simulationType == "laminar" ? "laminar" : turb.simulationType) << "\n";
    const models::ModelContext mc{
        Uturb ? *Uturb : *U_, turbulenceFlux(),      nu_,          schemes_,         *services_, case_, startTimeName_,
        *polyMesh_,           transportProps_.get(), setup_.phase, turbulenceSuffix_};
    turbulence_ = models::makeMomentumTransport(turb, mc);
    log_ << "Selecting " << (turb.simulationType == "laminar" ? "laminar" : turb.simulationType) << " model "
         << turbulence_->type() << "\n\n";
    // Phase models of Euler-Lagrange solvers are never validated. A solver
    // rebuilt on a refined mesh keeps the mapped nut, as OpenFOAM (which
    // validates the model once, on the starting mesh).
    if (!validate) return;
    if (io::caseOverlay())
        turbulence_->validateMapped();
    else
        turbulence_->validate();
}

void IncompressibleSolver::reportNotices(bool scanUnread) {
    if (scanUnread) {
        if (unreadScanned_) return;
        unreadScanned_ = true;
        if (fvOptions_) fvOptions_->checkApplied();
        io::notices().scanUnread();
    }
    io::notices().report(log_);
}

int IncompressibleSolver::logPrecision() const { return std::max(1, case_.control().writePrecision); }

std::string IncompressibleSolver::num(double x) const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", logPrecision(), x);
    return buf;
}

linalg::LinearSolver& IncompressibleSolver::linearSolver(const std::string& name) {
    auto it = solvers_.find(name);
    if (it != solvers_.end()) return *it->second;
    auto s = linalg::makeSolver(fv::solverControls(io::solverDict(case_.fvSolution(), name)));
    auto& ref = *s;
    solvers_.emplace(name, std::move(s));
    return ref;
}

void IncompressibleSolver::logSolve(const std::vector<linalg::SolverPerformance>& perfs, bool record) {
    scalar maxInit = 0;
    for (const auto& p : perfs) {
        log_ << p.str(logPrecision()) << "\n";
        maxInit = std::max(maxInit, p.initialResidual);
    }
    if (!perfs.empty()) {
        // Field name without component suffix: Ux.. of a vector, sigmaxx..
        // of a (symmetric) tensor (the stress of a viscoelastic laminar
        // model).
        std::string n = perfs.front().fieldName;
        if (perfs.size() > 1) {
            // A vector or tensor solve (Ux Uy, sigmaxx sigmaxy ...): the
            // name its components share.
            for (const auto& p : perfs) {
                std::size_t k = 0;
                while (k < n.size() && k < p.fieldName.size() && n[k] == p.fieldName[k]) ++k;
                n.resize(k);
            }
            // (Uxx Uxy: the components' common start may run into them.)
            while (!n.empty() && n.size() < perfs.front().fieldName.size() &&
                   (n.back() == 'x' || n.back() == 'y' || n.back() == 'z') && !ctx_->registry().vectorField(n) &&
                   !ctx_->registry().symmTensorField(n) && !ctx_->registry().tensorField(n))
                n.pop_back();
            if (n.empty()) n = U_->name();
        } else if (n.size() > 1 && (n.back() == 'x' || n.back() == 'y' || n.back() == 'z') &&
                   n.substr(0, n.size() - 1) == U_->name()) {
            n = U_->name();
        }
        if (record) residuals_.emplace(n, maxInit);
        solverPerf_[n].push_back(perfs);
    }
}

void IncompressibleSolver::regionIncrementTime(double deltaT) {
    time_->setDeltaT(deltaT, false);  // already adjusted to the write times
    time_->increment();
    ctx_->registry().setTime(time_->value());
    ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
}

void IncompressibleSolver::clearSolverRecords() {
    residuals_.clear();
    solverPerf_.clear();
}

bool IncompressibleSolver::outerCorrectorConverged(const io::Dictionary* control,
                                                   std::map<std::string, std::size_t>& solveIndex) {
    if (!control) return false;
    // The largest component's initial residual of one solve.
    const auto residual = [](const std::vector<linalg::SolverPerformance>& solve) {
        scalar r = 0;
        for (const auto& p : solve) r = std::max(r, p.initialResidual);
        return static_cast<double>(r);
    };
    bool checked = false, achieved = true;
    for (const auto& [name, solves] : solverPerf_) {
        const io::Entry* e = control->findEntry(name);
        if (!e || solves.empty()) continue;
        if (!e->isDict()) {
            throw std::runtime_error(control->path() + "/" + name +
                                     ": corrector convergence criteria are dictionaries with tolerance and relTol");
        }
        const auto it = solveIndex.find(name);
        const std::size_t i = it == solveIndex.end() ? 0 : it->second;
        if (i >= solves.size()) continue;
        const double r0 = residual(solves.front()), r = residual(solves[i]);
        const double tol = e->dict().get<double>("tolerance"), relTol = e->dict().get<double>("relTol");
        checked = true;
        achieved = achieved && (r < tol || r / (r0 + 1e-150) < relTol);
    }
    for (const auto& [name, solves] : solverPerf_) solveIndex[name] = solves.size();
    const bool converged = checked && achieved;
    if (converged)
        log_ << algorithm_ << ": Converged \n" << std::string(algorithm_.size(), ' ') << "  Doing final iteration\n";
    return converged;
}

IncompressibleSolver::OuterLoop::OuterLoop(IncompressibleSolver& solver, const io::Dictionary& pimple, label nOuter,
                                           bool logFirst)
    : s_(solver), nOuter_(nOuter), logFirst_(logFirst) {
    if (io::foundationDialect())
        control_ = pimple.findDict("outerCorrectorResidualControl");
    else
        rc_ = std::make_unique<PimpleResidualControl>(pimple, nOuter);
}

IncompressibleSolver::OuterLoop::~OuterLoop() = default;

bool IncompressibleSolver::OuterLoop::next() {
    ++outer;
    if (outer == nOuter_ + 1) {
        if (rc_ && rc_->active() && nOuter_ != 1)
            s_.log_ << "PIMPLE: not converged within " << nOuter_ << " iterations\n";
        return false;
    }
    if (converged_) {
        s_.log_ << "PIMPLE: converged in " << outer - 1 << " iterations\n";
        return false;
    }
    if (rc_) converged_ = rc_->satisfied(outer, s_.solverPerformance());
    if (outer > 1 && s_.outerCorrectorConverged(control_, solveIndex_)) converged_ = true;
    if (outer > 1 || logFirst_) s_.log_ << "PIMPLE: iteration " << outer << "\n";
    final = converged_ || outer == nOuter_;
    return true;
}

bool IncompressibleSolver::keepsOldTime(const std::string& name) const {
    if (name == U_->name()) return true;
    // OpenFOAM 13/14's incompressibleFluid keeps p's old time from the start (a ddt of p at the first
    // write is the change over the last step; v1912 and v2412 make it on the first request).
    if (io::foundationDialect() && p_ && name == p_->name()) return true;
    // Transported turbulence fields (not the eddy viscosity).
    return name != "nut" && turbulence_ && turbulence_->findField(name) != nullptr;
}

functionObjects::Host& IncompressibleSolver::functionObjectHost() {
    if (!foHost_) foHost_ = std::make_unique<FunctionObjectHost>(*this);
    return *foHost_;
}

fv::volScalarField* IncompressibleSolver::functionObjectScalar(const std::string& name) {
    if (!foHost_) return nullptr;
    const auto& m = static_cast<functionObjects::Host&>(*foHost_).functionObjectScalars;
    const auto it = m.find(name);
    return it == m.end() ? nullptr : const_cast<fv::volScalarField*>(it->second);
}

void IncompressibleSolver::startFunctionObjects() { startFunctionObjects(case_.control().dict); }

void IncompressibleSolver::startFunctionObjects(const io::Dictionary& controlDict) {
    registerFunctionObjectFields();
    readRestartOldTimes();
    if (!foHost_) foHost_ = std::make_unique<FunctionObjectHost>(*this);
    functionObjects_ = std::make_unique<functionObjects::FunctionObjectList>(*foHost_, controlDict);
    if (time_) {
        functionObjects::FunctionObjectList* fl = functionObjects_.get();
        time_->setFunctionObjectsNextAction([fl] { return fl->timeToNextAction(); });
    }
    functionObjectsStarted();
    if (refinement_) {
        std::string list;
        for (const auto& n : functionObjects_->withoutMeshChange()) list += (list.empty() ? "" : ", ") + n;
        if (!list.empty()) {
            io::refuse("dynamicMesh",
                       "function objects with dynamicRefineFvMesh: " + list + " cannot follow the refined mesh yet");
        }
    }
    resetProfileMark();
}

ResumeState::ResumeState() = default;
ResumeState::~ResumeState() = default;

void IncompressibleSolver::carryFunctionObjects(ResumeState& st, const std::function<void(io::FieldData&)>& map) {
    if (!functionObjects_) return;
    st.foFields = functionObjects_->mappedFields();
    for (io::FieldData& f : st.foFields) map(f);
    functionObjects_->releaseMesh();
    foHost_->keepStartTime();
    st.functionObjects = std::move(functionObjects_);
    st.foHost = std::move(foHost_);
}

void IncompressibleSolver::adoptFunctionObjects(ResumeState& st) {
    if (!st.functionObjects) return;
    registerFunctionObjectFields();
    foHost_.reset(static_cast<FunctionObjectHost*>(st.foHost.release()));
    foHost_->rebind(*this);
    functionObjects_ = std::move(st.functionObjects);
    functionObjects_->attachMesh(st.foFields);
}

void IncompressibleSolver::executeFunctionObjects() {
    if (!functionObjects_) return;
    // Without functions OpenFOAM v1912/v2412 still write the empty
    // functionObjectProperties at write times (execute() does only that).
    if (functionObjects_->empty() && (io::foundationDialect() || !time_ || !time_->writeTime())) return;
    functionObjects_->execute();
    profileMark("function objects");
}

long long IncompressibleSolver::uniformTimeIndex(const std::string& timeName) const {
    const std::string tf = case_.dataDir() + "/" + timeName + "/uniform/time";
    if (!io::fileExists(tf)) return -1;
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const io::Dictionary d = io::readDictionary(tf, po);
    std::int64_t idx = 0;
    return d.readIfPresent("index", idx) ? static_cast<long long>(idx) : -1;
}

int IncompressibleSolver::postProcess(const std::vector<std::string>& times) {
    // Tables go to postProcessing/<name>/<controlDict start time>/ as in
    // OpenFOAM's -postProcess (probes: the first processed time).
    const io::ControlDict& control = case_.control();
    const std::vector<io::TimeDir> all = io::listTimes(case_.dataDir());
    if (control.startFrom == "latestTime" && !all.empty()) {
        fileStartTimeName_ = all.back().name;
    } else if (control.startFrom == "firstTime" && !all.empty()) {
        fileStartTimeName_ = all.front().name;
    } else {
        fileStartTimeName_ = io::timeName(control.startTime, control);
    }
    postProcessing_ = true;
    startFunctionObjects();
    for (std::size_t i = 0; i < times.size(); ++i) {
        const std::string& t = times[i];
        if (i > 0) {
            double value = 0;
            for (const auto& td : all)
                if (td.name == t) value = td.value;
            // As OpenFOAM: the index of <t>/uniform/time, else the position
            // in the list of times.
            const long long index = uniformTimeIndex(t);
            time_->setTime(value, t, index >= 0 ? index : static_cast<long long>(i));
            ctx_->registry().setTime(value);
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), t);
            log_ << "Reading fields of time " << t << "\n";
            auto load = [&](auto& field, const std::string& name) {
                using Field = std::remove_reference_t<decltype(field)>;
                using T = std::remove_reference_t<decltype(field.internalToHost()[0])>;
                (void)sizeof(Field);
                const auto tmp = makeVolField<std::remove_const_t<T>>(*ctx_, case_.readField(name, t));
                field.setInternal(tmp.internalToHost());
                field.boundary().assign(tmp.boundaryToHost());
            };
            if (hasPressure()) load(*p_, p_->name());
            if (setup_.readU) load(*U_, U_->name());
            if (case_.hasField("phi", t)) {
                const fv::surfaceScalarField f = makeSurfaceField(*ctx_, case_.readField("phi", t));
                phi_->values().assign(f.toHost());
            } else {
                const fv::surfaceScalarField f = fv::fvc::flux(*U_);
                phi_->values().assign(f.toHost());
            }
            for (const char* name : {"nut", "k", "epsilon", "omega", "nuTilda", "f", "v2", "kl", "kt"}) {
                const fv::volScalarField* f = turbulence_->findField(name);
                if (f && case_.hasField(name, t)) load(const_cast<fv::volScalarField&>(*f), name);
            }
            reloadExtraFields(t);
        }
        log_ << "\nTime = " << t << "\n\n" << std::flush;
        time_->forceWrite();
        if (functionObjects_ && !functionObjects_->empty()) functionObjects_->execute();
    }
    endFunctionObjects();
    reportNotices(false);  // nothing is solved: fvSolution is not read
    return 0;
}

void IncompressibleSolver::endFunctionObjects() {
    if (functionObjects_) functionObjects_->end();
}

bool IncompressibleSolver::stopAfterFunctionObjects(bool done, const std::function<void()>& write) {
    if (!stopRequested_) return false;
    using StopAt = functionObjects::Host::StopAt;
    const auto when = static_cast<StopAt>(stopAt_);
    // abort's actions take effect from the time step after the request.
    if (when != StopAt::now && time_->timeIndex() <= stopIndex_) return false;
    if (when == StopAt::noWriteNow) return true;
    if (when == StopAt::nextWrite) return time_->writeTime() || done;
    if (!time_->writeTime() && !done) {
        time_->forceWrite();
        write();
    }
    return true;
}

void IncompressibleSolver::logExecutionTime() {
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    log_ << "ExecutionTime = " << fmt("%g", cpuSeconds() - cpu0_) << " s  ClockTime = " << std::llround(wall)
         << " s\n\n"
         << std::flush;
}

void IncompressibleSolver::resetProfileMark() {
    lastMark_ = std::chrono::steady_clock::now();
    markExec_ = execCounters();
    markMem_ = mem::transferCounters();
}

void IncompressibleSolver::profileMark(const char* phase) {
    if (!profile_) return;
    mem::synchronize();
    const auto now = std::chrono::steady_clock::now();
    const ExecCounters& c = execCounters();
    const mem::TransferCounters& m = mem::transferCounters();
    Phase* ph = nullptr;
    for (auto& q : phases_) {
        if (q.name == phase) ph = &q;
    }
    if (!ph) {
        phases_.push_back(Phase{phase});
        ph = &phases_.back();
    }
    ph->seconds += std::chrono::duration<double>(now - lastMark_).count();
    ph->kernels += c.kernels - markExec_.kernels;
    ph->graphs += c.graphs - markExec_.graphs;
    ph->graphNodeUpdates += c.graphNodeUpdates - markExec_.graphNodeUpdates;
    ph->hostReductions += c.hostReductions - markExec_.hostReductions;
    ph->mpiCollectives += c.mpiCollectives - markExec_.mpiCollectives;
    ph->haloExchanges += c.haloExchanges - markExec_.haloExchanges;
    ph->mpiSeconds += c.mpiSeconds - markExec_.mpiSeconds;
    ph->copiesIn += m.hostToDevice - markMem_.hostToDevice;
    ph->copiesOut += m.deviceToHost - markMem_.deviceToHost;
    ph->bytesIn += m.hostToDeviceBytes - markMem_.hostToDeviceBytes;
    ph->bytesOut += m.deviceToHostBytes - markMem_.deviceToHostBytes;
    ph->allocations += m.allocations - markMem_.allocations;
    resetProfileMark();
    lastMark_ = now;
}

void IncompressibleSolver::logTimingSummary() {
    mem::synchronize();
    const double loop = std::chrono::duration<double>(std::chrono::steady_clock::now() - loopStart_).count();
    const double iter = loop - writeSeconds_;
    log_ << "Timing (wall clock): setup " << fmt("%.3g", setupSeconds_) << " s (reading the case, device upload), "
         << nIterations_ << (algorithm_ == "SIMPLE" ? " iterations " : " time steps ") << fmt("%.4g", iter) << " s ("
         << fmt("%.4g", nIterations_ > 0 ? iter / static_cast<double>(nIterations_) : 0.0) << " s each), writing "
         << fmt("%.3g", writeSeconds_) << " s\n";
    if (profile_ && !phases_.empty()) {
        const double nIt = nIterations_ > 0 ? static_cast<double>(nIterations_) : 1.0;
        log_ << "Profile (VELA_PROFILE; wall clock with device synchronisation; counts per "
             << (algorithm_ == "SIMPLE" ? "iteration" : "time step") << "):\n";
        for (const auto& ph : phases_) {
            const auto per = [&](long long v) { return fmt("%.0f", static_cast<double>(v) / nIt); };
            log_ << "    " << ph.name << ": " << fmt("%.4g", ph.seconds) << " s ("
                 << fmt("%.1f", loop > 0 ? 100.0 * ph.seconds / loop : 0.0) << "%), kernels " << per(ph.kernels)
                 << ", graphs " << per(ph.graphs) << " (" << per(ph.graphNodeUpdates)
                 << " nodes updated), host-waiting reductions " << per(ph.hostReductions) << ", copies to device "
                 << per(ph.copiesIn) << " (" << fmt("%.3g", static_cast<double>(ph.bytesIn) / nIt / 1e6)
                 << " MB), to host " << per(ph.copiesOut) << " ("
                 << fmt("%.3g", static_cast<double>(ph.bytesOut) / nIt / 1e6) << " MB), allocations "
                 << per(ph.allocations);
            if (ph.mpiCollectives > 0 || ph.haloExchanges > 0) {
                log_ << ", MPI collectives " << per(ph.mpiCollectives) << ", halo exchanges " << per(ph.haloExchanges)
                     << ", in MPI " << fmt("%.4g", ph.mpiSeconds) << " s";
            }
            log_ << "\n";
        }
    }
    if (prof::kernelTiming()) {
        prof::report(log_, nIterations_ > 0 ? static_cast<double>(nIterations_) : 1.0,
                     algorithm_ == "SIMPLE" ? "iteration" : "step");
    }
    log_ << "\n";
}

std::unique_ptr<fv::fvVectorMatrix> IncompressibleSolver::assembleMomentum(bool transient, bool finalIter) {
    const mem::MemOwner memOwner_("U equation");
    // Its flux() is never taken (U is not fluxRequired, as in OpenFOAM).
    const fv::NoFaceFluxCorrection noFfc;
    updateActiveBaffles();
    updateAcmiScales();
    fv::volVectorField& U = *U_;
    if (!mrf_->empty()) mrf_->correctBoundaryVelocity(U);
    refreshMovingWallsCN(false);  // the fvMatrix constructor updates U's coefficients
    const fv::DivScheme ds = schemes_.div("div(" + momentumPhiName_ + "," + U.name() + ")");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + U.name() + ")" : ds.interp.gradName);
    std::unique_ptr<fv::fvVectorMatrix> M;
    {
        // U is fixed while the convection, stress and laplacian terms are
        // assembled: they share grad(U).
        const fv::fvc::GradReuse reuse({&U});
        if (transient) {
            M = std::make_unique<fv::fvVectorMatrix>(
                fv::fvm::ddt(U, time_->deltaT(), schemes_.ddt("ddt(" + U.name() + ")"), time_->deltaT0()));
            *M += fv::fvm::div(*phi_, U, ds, dg);
        } else {
            M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*phi_, U, ds, dg));
        }
        *M += momentumStress(U);
    }
    if (!mrf_->empty()) mrf_->addCoriolis(*M);
    fvOptions_->addSup(*M);
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), transient && finalIter);
    if (alpha > 0) M->relax(static_cast<scalar>(alpha));
    addMomentumResistance(*M);
    fvOptions_->constrain(*M);
    return M;
}

fv::fvVectorMatrix IncompressibleSolver::momentumStress(fv::volVectorField& U) { return turbulence_->divDevReff(U); }

void IncompressibleSolver::solveMomentum(fv::fvVectorMatrix& UEqn, bool finalIter) {
    auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    Array<Vec3>& g = gradp.internal();
    Vec3* pg = g.data();
    parallel_for(g.size(), VELA_LAMBDA(label c) { pg[c] = -pg[c]; });
    const std::string name = finalIter ? U_->name() + "Final" : U_->name();
    profileMark("momentum assembly");
    logSolve(UEqn.solve(linearSolver(name), g));
    // fvMatrix::solve ends with U.correctBoundaryConditions().
    refreshMovingWallsCN(true);
    fvOptions_->correct(*U_);
    profileMark("momentum solve");
}

void IncompressibleSolver::readRestartOldTimes() {
    if (restartOldTimesRead_) return;
    restartOldTimesRead_ = true;
    const std::string& t = startTimeName_;
    const fv::FieldRegistry& reg = ctx_->registry();
    const auto seed = [&](auto& fields) {
        for (const auto& [name, f] : fields) {
            if (!f || f->name() != name || !case_.hasField(name + "_0", t) || !readsRestartOldTime(name)) continue;
            using F = std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(f)>>>;
            seedOldTime(const_cast<F&>(*f), case_.readField(name + "_0", t));
        }
    };
    seed(reg.scalarFields());
    seed(reg.vectorFields());
    // (A moving mesh's backward restart has set U's old boundary values from
    // U_0 evaluated on the moving walls, setupMeshMotion; keep those.)
    const bool movingBackwardU0 = meshDynamic() && ctx_->backwardOnMovingMesh() && U_ &&
                                  schemes_.ddt("ddt(" + U_->name() + ")").kind == fv::DdtScheme::Kind::backward;
    if (U_ && !movingBackwardU0) {
        if (const auto* b = static_cast<const Array<Vec3>*>(ctx_->registry().restartOldBoundary(U_->name())))
            UoldB_ = b->clone();
    }
    if (phi_ && case_.hasField(phi_->name() + "_0", t)) {
        phiOld_ = makeSurfaceField(*ctx_, case_.readField(phi_->name() + "_0", t)).values().clone();
        nOldPhi_ = 1;
        cnCorrFirstAdvance_ = 0;  // v1912 writes a phi_0 it read from the first step on
    }
    readCrankNicolsonRestart();
    readExtraRestartOldTimes();
    // OpenFOAM 13/14 with MRF zones evaluate U's conditions before the first
    // step, to construct the face momentum (preSolve): the processor values a
    // meanVelocityForce left behind in the files are gone, unlike without MRF.
    if (io::foundationDialect() && mrf_ && !mrf_->empty() && !meshDynamic() && setup_.readU && U_) {
        U_->correctBoundaryConditions();
        mrf_->correctBoundaryVelocity(*U_);
    }
    if (io::foundationDialect() && mrf_ && !mrf_->empty() && !meshDynamic() && !staticUf_ && !compressible_ &&
        !setup_.twoPhase && !setup_.passive && U_ && phi_) {
        mrfUf_ = true;
        Uf_ = Array<Vec3>(ctx_->nFaces());
        if (case_.hasField("Uf", startTimeName_)) {
            Uf_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf", startTimeName_)));
        } else {
            const fv::FvView v = ctx_->view();
            const auto Ui = fv::fvc::interpolateDefault(*U_);
            const Vec3* ui = Ui.values().data();
            Vec3* uf = Uf_.data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? ui[f] : Vec3{}; });
        }
        UfOld_ = Uf_.clone();
        nOldUf_ = 0;
        if (ddtBackward(U_->name()) && case_.hasField("Uf_0", startTimeName_)) {
            UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf_0", startTimeName_)));
            nOldUf_ = 1;
        }
    }
}

namespace {
// The ddt scheme kind of an entry, Euler for "none" (no time derivative:
// steady and particle-only solvers), which parseDdtScheme refuses.
fv::DdtScheme::Kind ddtKind(const fv::FvSchemes& schemes, const std::string& term) {
    const std::string e = schemes.entry("ddtSchemes", term);
    const std::size_t b = e.find_first_not_of(" \t");
    if (b != std::string::npos && e.compare(b, 4, "none") == 0 &&
        (e.size() == b + 4 || e.find_first_not_of(" \t;", b + 4) == std::string::npos))
        return fv::DdtScheme::Kind::Euler;
    return schemes.ddt(term).kind;
}
}  // namespace

bool IncompressibleSolver::ddtBackward(const std::string& field) const {
    const io::Dictionary* d = schemes_.dict().findDict("ddtSchemes");
    if (!d) return false;
    const auto twoLevels = [](fv::DdtScheme::Kind k) {
        return k == fv::DdtScheme::Kind::backward || k == fv::DdtScheme::Kind::CrankNicolson;
    };
    bool explicitEntry = false, backward = false;
    for (const std::string& key : d->keys()) {
        if (key == "default" || key.rfind("ddt(", 0) != 0 || key.back() != ')') continue;
        const std::string args = key.substr(4, key.size() - 5);
        const std::size_t c = args.rfind(',');
        if ((c == std::string::npos ? args : args.substr(c + 1)) != field) continue;
        explicitEntry = true;
        backward = backward || twoLevels(ddtKind(schemes_, key));
    }
    if (explicitEntry) return backward;
    return d->found("default") && twoLevels(ddtKind(schemes_, "default"));
}

bool IncompressibleSolver::crankNicolson(const std::string& term) const {
    return schemes_.ddt(term).kind == fv::DdtScheme::Kind::CrankNicolson;
}

CnStep IncompressibleSolver::cnStep(const std::string& term, long long start, long long index) const {
    // CrankNicolsonDdtScheme: coef_ = 1 + ocCoeff after the step that
    // created ddt0 (1 in it), coef0_ = 1 + ocCoeff from the second step
    // after it. evaluate(ddt0) compares the time index of ddt0 with the
    // current one, and assigning ddt0 does not update it (a field without
    // old-time levels keeps its construction index), so OpenFOAM advances
    // ddt0 at every use after the step that created it, several times per
    // step when the term is used several times.
    const scalar oc = schemes_.ddt(term).psi;
    const long long ti = time_->timeIndex();
    CnStep st;
    st.rDtCoef = (ti > start ? 1 + oc : scalar(1)) / static_cast<scalar>(time_->deltaT());
    const scalar dt0 = static_cast<scalar>(time_->deltaT0());
    st.rDtCoef0 = (ti > start + 1 ? 1 + oc : scalar(1)) / (dt0 > 0 ? dt0 : static_cast<scalar>(time_->deltaT()));
    st.oc = oc;
    st.evaluate = ti != index;
    // A Crank-Nicolson scheme on a moving mesh asks for the old-old cell
    // volumes when it is constructed (a copy of V0 then).
    if (meshMoving()) {
        ctx_->mesh().requestV00();
        const FvMeshView mv = ctx_->mesh().view();
        st.V0 = mv.V0;
        st.V00 = mv.V00cn;
    }
    return st;
}

template <class T>
CnStep IncompressibleSolver::cnStep(const std::string& term, const CnDdt0<T>& z, bool evaluates) const {
    CnStep st = cnStep(term, z.start, z.index);
    // OpenFOAM 13 and 14 also stamp it: their DDt0Field::operator= goes
    // through internalFieldRef(), whose storeOldTimes() sets the time index.
    if (st.evaluate && (io::esiSince(2012) || (io::foundationDialect() && !io::foundationCnV1912()))) {
        const long long ti = time_->timeIndex();
        if (z.evaluated == ti) {
            st.evaluate = false;
        } else if (evaluates) {
            z.evaluated = ti;
        }
    }
    return st;
}
template CnStep IncompressibleSolver::cnStep(const std::string&, const CnDdt0<scalar>&, bool) const;
template CnStep IncompressibleSolver::cnStep(const std::string&, const CnDdt0<Vec3>&, bool) const;

namespace {
template <class T>
CnDdt0<T>& cnState(std::map<std::string, CnDdt0<T>>& m, const std::string& key, label nc, label nb, long long ti) {
    auto it = m.find(key);
    if (it != m.end()) return it->second;
    CnDdt0<T>& z = m[key];
    fillArray(z.c, nc, T{});
    fillArray(z.b, nb, T{});
    z.start = ti;
    z.index = ti;
    return z;
}
}  // namespace

CnDdt0<scalar>& IncompressibleSolver::cnScalar(const std::string& key, label nb) {
    // A flux (ddtCorrDdt0(phi), or of a phase flux ddtCorrDdt0(phi.<phase>))
    // lives on all faces, a field on the cells.
    const bool flux = key == "ddtCorrDdt0(phi)" || key.rfind("ddtCorrDdt0(phi.", 0) == 0;
    return cnState(cnScalar_, key, flux ? ctx_->nFaces() : ctx_->nCells(), nb, time_->timeIndex());
}

CnDdt0<Vec3>& IncompressibleSolver::cnVector(const std::string& key, label nb) {
    return cnState(cnVector_, key, ctx_->nCells(), nb, time_->timeIndex());
}

bool IncompressibleSolver::ddtCrankNicolson(const std::string& field) const {
    const io::Dictionary* d = schemes_.dict().findDict("ddtSchemes");
    if (!d) return false;
    bool explicitEntry = false, cn = false;
    for (const std::string& key : d->keys()) {
        if (key == "default" || key.rfind("ddt(", 0) != 0 || key.back() != ')') continue;
        const std::string args = key.substr(4, key.size() - 5);
        const std::size_t c = args.rfind(',');
        if ((c == std::string::npos ? args : args.substr(c + 1)) != field) continue;
        explicitEntry = true;
        cn = cn || ddtKind(schemes_, key) == fv::DdtScheme::Kind::CrankNicolson;
    }
    if (explicitEntry) return cn;
    return d->found("default") && ddtKind(schemes_, "default") == fv::DdtScheme::Kind::CrankNicolson;
}

namespace {
io::DimensionSet perTime(io::DimensionSet d) {
    d.exponents[2] -= 1;
    return d;
}
}  // namespace

void IncompressibleSolver::appendCrankNicolsonData(std::vector<io::FieldData>& data) const {
    // DDt0Field: AUTO_WRITE from the step that creates it (zero in that
    // step), cell and boundary values.
    const fv::FieldRegistry& reg = ctx_->registry();
    const std::size_t n = data.size();
    std::vector<std::string> have;
    for (const io::FieldData& d : data) have.push_back(d.name);
    const auto add = [&](io::FieldData d) {
        if (std::find(have.begin(), have.end(), d.name) != have.end()) return;
        have.push_back(d.name);
        data.push_back(std::move(d));
    };
    // ESI decomposed: OpenFOAM writes a DDt0 field's processor faces as the
    // cells across.
    const auto acrossProcessors = [&](const auto& cells, auto boundary) {
        using T = typename std::decay_t<decltype(boundary)>::value_type;
        if (ctx_->nGhosts() == 0 || io::foundationDialect()) return boundary;
        std::vector<T> x = cells;
        x.resize(static_cast<std::size_t>(ctx_->nCellsWithGhosts()));
        if (cells.size() < static_cast<std::size_t>(ctx_->nCellsWithGhosts())) {
            Array<T> a;
            a.assign(x);
            ctx_->fillGhosts(a.data());
            x = a.toHost();
        }
        const auto& ghostStart = ctx_->mesh().couplings().patchGhostStart;
        const label nInt = ctx_->nInternalFaces();
        for (std::size_t i = 0; i < ctx_->patches().size(); ++i) {
            const Patch& pt = ctx_->patches()[i];
            if (pt.type != "processor" && pt.type != "processorCyclic") continue;
            for (label k = 0; k < pt.size; ++k)
                boundary[static_cast<std::size_t>(pt.start - nInt + k)] =
                    x[static_cast<std::size_t>(ctx_->nCells() + ghostStart[i] + k)];
        }
        return boundary;
    };
    for (std::size_t i = 0; i < n; ++i) {
        const std::string name = data[i].name;
        const std::string key = "ddt0(" + name + ")";
        if (const auto* f = reg.scalarField(name); f && f->name() == name && f->crankNicolsonState().steps > 0) {
            const auto& cn = f->crankNicolsonState();
            const std::vector<scalar> c = cn.ddt0.toHost();
            add(cellFieldData<scalar>(*ctx_, key, perTime(data[i].dimensions), c,
                                      acrossProcessors(c, cn.ddt0Boundary.toHost())));
        } else if (const auto* v = reg.vectorField(name); v && v->name() == name && v->crankNicolsonState().steps > 0) {
            const auto& cn = v->crankNicolsonState();
            const std::vector<Vec3> c = cn.ddt0.toHost();
            add(cellFieldData<Vec3>(*ctx_, key, perTime(data[i].dimensions), c,
                                    acrossProcessors(c, cn.ddt0Boundary.toHost())));
        }
    }
    if (cnCorrSteps_ > 0 && U_ && phi_) {
        const io::DimensionSet dU = perTime(Udata_.dimensions);
        // (Processor faces: the cells across, the ghost values, as OpenFOAM
        // writes them and as a rebuilt solver reads them back.)
        std::vector<Vec3> cb = cnCorrUB_.toHost();
        if (ctx_->nGhosts() > 0 && cnCorrU_.size() >= ctx_->nCellsWithGhosts()) {
            const std::vector<Vec3> g = cnCorrU_.toHost();
            const auto& ghostStart = ctx_->mesh().couplings().patchGhostStart;
            const label nInt = ctx_->nInternalFaces();
            for (std::size_t i = 0; i < ctx_->patches().size(); ++i) {
                const Patch& pt = ctx_->patches()[i];
                if (pt.type != "processor" && pt.type != "processorCyclic") continue;
                for (label k = 0; k < pt.size; ++k)
                    cb[static_cast<std::size_t>(pt.start - nInt + k)] =
                        g[static_cast<std::size_t>(ctx_->nCells() + ghostStart[i] + k)];
            }
        }
        add(cellFieldData<Vec3>(*ctx_, "ddtCorrDdt0(" + U_->name() + ")", dU, cnCorrU_.toHost(), cb));
        if (meshDynamic()) {
            // fvcDdtUfCorr: the face velocity's derivative instead of phi's.
            if (cnCorrUf_.size() == ctx_->nFaces())
                add(toFieldData(*ctx_, "ddtCorrDdt0(Uf)", cnCorrUf_, dimensions(0, 1, -2)));
            return;
        }
        fv::surfaceScalarField d(*ctx_, "ddtCorrDdt0(" + phi_->name() + ")");
        d.values() = cnCorrPhi_.clone();
        io::DimensionSet dp = dimensions(0, setup_.phiLength, -1);
        for (const io::FieldData& x : data)
            if (x.name == phi_->name()) dp = x.dimensions;
        add(toFieldData(d, perTime(dp)));
    }
}

void IncompressibleSolver::readCrankNicolsonRestart() {
    const std::string& t = startTimeName_;
    const fv::FieldRegistry& reg = ctx_->registry();
    const auto seed = [&](auto& fields, auto tag) {
        for (const auto& [name, f] : fields) {
            if (!f || f->name() != name || !case_.hasField("ddt0(" + name + ")", t)) continue;
            using F = std::remove_const_t<std::remove_pointer_t<std::decay_t<decltype(f)>>>;
            using T = decltype(tag);
            std::vector<T> c, b;
            readCellFieldValues<T>(*ctx_, case_.readField("ddt0(" + name + ")", t), c, b);
            Array<T> ca, ba;
            ca.assign(c);
            ba.assign(b);
            const_cast<F&>(*f).setCrankNicolsonRestart(std::move(ca), std::move(ba));
        }
    };
    seed(reg.scalarFields(), scalar{});
    seed(reg.vectorFields(), Vec3{});
    const std::string fluxCorr =
        meshDynamic() ? std::string("ddtCorrDdt0(Uf)") : "ddtCorrDdt0(" + (phi_ ? phi_->name() : std::string()) + ")";
    if (U_ && phi_ && case_.hasField("ddtCorrDdt0(" + U_->name() + ")", t) && case_.hasField(fluxCorr, t)) {
        std::vector<Vec3> c, b;
        readCellFieldValues<Vec3>(*ctx_, case_.readField("ddtCorrDdt0(" + U_->name() + ")", t), c, b);
        // The ghost slots (coupled and processor faces read them as the
        // neighbour values) are filled from the owned values.
        c.resize(static_cast<std::size_t>(ctx_->nCellsWithGhosts()), Vec3{});
        cnCorrU_.assign(c);
        if (ctx_->nGhosts() > 0) ctx_->fillGhosts(cnCorrU_.data());
        // Processor faces keep the values of the file: OpenFOAM never
        // evaluates the DDt0 field's processor patches (after a refinement
        // step a merged cell across shows its children's values).
        if (ctx_->nGhosts() > 0) {
            std::vector<Vec3> g = cnCorrU_.toHost();
            const auto& ghostStart = ctx_->mesh().couplings().patchGhostStart;
            const label nInt = ctx_->nInternalFaces();
            for (std::size_t i = 0; i < ctx_->patches().size(); ++i) {
                const Patch& pt = ctx_->patches()[i];
                if (pt.type != "processor" && pt.type != "processorCyclic") continue;
                for (label k = 0; k < pt.size; ++k)
                    g[static_cast<std::size_t>(ctx_->nCells() + ghostStart[i] + k)] =
                        b[static_cast<std::size_t>(pt.start - nInt + k)];
            }
            cnCorrU_.assign(g);
        }
        cnCorrUB_.assign(b);
        if (meshDynamic()) {
            cnCorrUf_.assign(readSurfaceVectorValues(*ctx_, case_.readField(fluxCorr, t)));
            cnCorrPhi_.assign(std::vector<scalar>(static_cast<std::size_t>(ctx_->nFaces()), scalar(0)));
        } else
            cnCorrPhi_ = makeSurfaceField(*ctx_, case_.readField(fluxCorr, t)).values().clone();
        // The read DDt0Field: full off-centring from the first step, advanced
        // at its first use.
        cnCorrSteps_ = 2;
        cnCorrIndex_ = -1;
        cnCorrRestarted_ = true;
        // OpenFOAM 13/14 on a moving mesh: Uf keeps its old-old level from
        // the first step after the restart (written as Uf_0 from then on).
        if (io::foundationDialect() && meshDynamic()) cnCorrFirstAdvance_ = time_->timeIndex();
    }
}

void IncompressibleSolver::appendOldTimeData(std::vector<io::FieldData>& data) const {
    const fv::FieldRegistry& reg = ctx_->registry();
    const std::size_t n = data.size();
    for (std::size_t i = 0; i < n; ++i) {
        const std::string name = data[i].name;
        if (!ddtBackward(name)) continue;
        // (A refinement snapshot right after a restart, before the first
        // step stores old levels: the old level is the one read from
        // <name>_0, still pending.)
        const auto put = [&](const auto& g) {
            if (g.nOldTimes() >= 1)
                data.push_back(toOldTimeFieldData(g, data[i]));
            else if (snapshotOldLevels_ && g.hasRestartOldTime())
                data.push_back(toOldTimeFieldData(g, data[i], g.restartOldTime(), g.restartOldTimeBoundary()));
        };
        if (const auto* f = reg.scalarField(name); f && f->name() == name) {
            put(*f);
        } else if (const auto* v = reg.vectorField(name); v && v->name() == name) {
            put(*v);
        }
    }
    // ddtCorr keeps two old fluxes with a backward ddt(U); with
    // Crank-Nicolson phi's old-old level appears at the flux correction's
    // first advance, and phi_0 is written from the step after it.
    // (On a moving mesh the correction uses Uf instead: no phi_0.)
    const bool cnPhi0 = ddtCrankNicolson(U_ ? U_->name() : std::string()) && cnCorrFirstAdvance_ >= 0 &&
                        time_->timeIndex() > cnCorrFirstAdvance_ && !meshDynamic();
    if (phi_ && U_ && nOldPhi_ >= 1 && ddtBackward(U_->name()) && (!ddtCrankNicolson(U_->name()) || cnPhi0)) {
        for (std::size_t i = 0; i < n; ++i) {
            if (data[i].name != phi_->name()) continue;
            fv::surfaceScalarField phi0(*ctx_, phi_->name() + "_0");
            phi0.values() = phiOld_.clone();
            io::FieldData d0 = toFieldData(phi0, data[i].dimensions);
            d0.name = phi_->name() + "_0";
            data.push_back(std::move(d0));
            break;
        }
    }
    appendCrankNicolsonData(data);
}

void IncompressibleSolver::storeOldTimes() {
    U_->storeOldTime();
    if (meshDynamic() || staticUf_ || mrfUf_) {
        if (nOldUf_ >= 1) UfOldOld_ = std::move(UfOld_);
        UfOld_ = Uf_.clone();
        nOldUf_ = std::min(nOldUf_ + 1, 2);
    }
    turbulence_->storeOldTimes();
    if (!UoldB_.empty()) UoldOldB_ = std::move(UoldB_);
    UoldB_ = U_->boundary().clone();
    if (nOldPhi_ >= 1) phiOldOld_ = std::move(phiOld_);
    phiOld_ = phi_->values().clone();
    nOldPhi_ = nOldPhi_ >= 1 ? 2 : 1;
}

// Resizes `a` to n zero entries (a named template: CUDA does not allow device
// lambdas inside generic lambdas).
template <class T>
static void zeroedArray(Array<T>& a, label n) {
    a = Array<T>(n);
    T* d = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
}

// fvcDdtPhiCoeff: the ddtCorr coupling coefficient is zero on the faces of
// patches where U fixes its value (1 elsewhere: the coefficient is computed).
// OpenFOAM Foundation (13) zeroes it on every non-coupled patch.
Array<scalar> IncompressibleSolver::ddtCorrBoundaryMask() const {
    const bool foundation = io::foundationDialect();
    const label nb = ctx_->nBoundaryFaces();
    Array<scalar> fixMask(nb);
    scalar* fm = fixMask.data();
    parallel_for(nb, VELA_LAMBDA(label b) { fm[b] = 1; });
    const fv::volVectorField& U = *U_;
    for (label i = 0; i < U.nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U.patchField(i);
        if (foundation ? pf.coupled() : !pf.fixesValue()) continue;
        const label b0 = pf.boundaryStart();
        parallel_for(pf.size(), VELA_LAMBDA(label k) { fm[b0 + k] = 0; });
    }
    return fixMask;
}

void IncompressibleSolver::advanceDdtCorrCrankNicolson(scalar psi, scalar dt0) {
    // The flux correction keeps its own Crank-Nicolson time derivatives of
    // U and phi (OpenFOAM's ddtCorrDdt0(U) and ddtCorrDdt0(phi)). They start
    // at zero in the first step and, from the second step on, are advanced
    // on every call (every pressure corrector), not once per step:
    //   D = c0 (X0 - X00)/dt0 - psi D,   c0 = 1 in the second step, else 1 + psi.
    // In the second step phi's old-old level is a copy of its old level, so
    // D(phi) stays zero until the third step; U's old-old level is the
    // initial field.
    const fv::volVectorField& U = *U_;
    // ddtCorrDdt0(U) keeps its ghost values too: the flux correction
    // interpolates it on coupled and processor faces, whose neighbours are
    // ghosts. They follow from the ghosts of U's old levels, as OpenFOAM's
    // patch neighbour values do.
    const label nc = ctx_->nCellsWithGhosts(), nb = ctx_->nBoundaryFaces(), nf = ctx_->nFaces();
    if (cnCorrIndex_ != U.timeIndex()) {
        ++cnCorrSteps_;
        cnCorrIndex_ = U.timeIndex();
        if (cnCorrSteps_ == 1) {
            zeroedArray(cnCorrU_, nc);
            zeroedArray(cnCorrUB_, nb);
            zeroedArray(cnCorrPhi_, nf);
            if (meshDynamic()) zeroedArray(cnCorrUf_, nf);
        }
    }
    if (cnCorrSteps_ == 1) return;
    // OpenFOAM 13 assigns ddt0 with its time index, so advances it once per
    // step (v1912: at every pressure corrector).
    if (io::foundationDialect() || io::esiSince(2012)) {
        // (ESI since v2012 too: its evaluate() stamps ddt0 with the time index.)
        if (cnCorrEvaluated_ == U.timeIndex()) return;
        cnCorrEvaluated_ = U.timeIndex();
    }
    if (cnCorrFirstAdvance_ < 0) cnCorrFirstAdvance_ = U.timeIndex();
    const scalar c = dt0 > 0 ? (cnCorrSteps_ == 2 ? scalar(1) : 1 + psi) / dt0 : scalar(0);
    const scalar keep = -psi;
    {
        Vec3* d = cnCorrU_.data();
        // After a restart without U_0 the old-old level is a copy of the old.
        // U's old-old level exists from the first step when the momentum
        // matrix's ddt keeps two levels (Crank-Nicolson or backward ddt(U),
        // or ddt(rho,U) with a density); otherwise the correction creates it
        // here in the second step, a copy of the old level.
        const fv::volScalarField* rhoD = ddtCorrDensity();
        const fv::DdtScheme::Kind mk =
            schemes_.ddt(rhoD ? "ddt(" + rhoD->name() + "," + U.name() + ")" : "ddt(" + U.name() + ")").kind;
        const bool matrixOldOld = mk == fv::DdtScheme::Kind::CrankNicolson || mk == fv::DdtScheme::Kind::backward;
        const bool two = U.nOldTimes() >= 2 && (matrixOldOld || cnCorrSteps_ >= 3 || cnCorrRestarted_);
        const Vec3* o = U.oldTime().data();
        const Vec3* oo = two ? U.oldOldTime().data() : o;
        parallel_for(nc, VELA_LAMBDA(label i) { d[i] = c * (o[i] - oo[i]) + keep * d[i]; });
        Vec3* db = cnCorrUB_.data();
        const Vec3* ob = U.oldTimeBoundary().data();
        const Vec3* oob = two ? U.oldOldTimeBoundary().data() : ob;
        parallel_for(nb, VELA_LAMBDA(label i) { db[i] = c * (ob[i] - oob[i]) + keep * db[i]; });
    }
    {
        const bool real = cnCorrSteps_ >= 3 && nOldPhi_ >= 2;
        const scalar cp = real ? c : scalar(0);
        scalar* d = cnCorrPhi_.data();
        const scalar* o = phiOld_.data();
        const scalar* oo = real ? phiOldOld_.data() : o;
        parallel_for(nf, VELA_LAMBDA(label f) { d[f] = cp * (o[f] - oo[f]) + keep * d[f]; });
    }
    if (meshDynamic()) {
        // ddtCorrDdt0(Uf), the same way: Uf's old-old level is first
        // requested in the second step (a copy of its old level then).
        if (cnCorrUf_.size() != nf) zeroedArray(cnCorrUf_, nf);
        const bool real = cnCorrSteps_ >= 3 && UfOldOld_.size() == nf;
        const scalar cp = real ? c : scalar(0);
        Vec3* d = cnCorrUf_.data();
        const Vec3* o = UfOld_.data();
        const Vec3* oo = real ? UfOldOld_.data() : o;
        parallel_for(nf, VELA_LAMBDA(label f) { d[f] = cp * (o[f] - oo[f]) + keep * d[f]; });
    }
}

namespace {
// Sf . d on active faces, 0 elsewhere (free function: nvcc device lambdas
// cannot sit in protected members).
Array<scalar> activeFaceFlux(const fv::FvView& v, const Vec3* d, label nf) {
    Array<scalar> r(nf);
    scalar* pr = r.data();
    parallel_for(nf, VELA_LAMBDA(label f) { pr[f] = v.active(f) != 0 ? dot(v.m.Sf[f], d[f]) : scalar(0); });
    return r;
}
}  // namespace

Array<scalar> IncompressibleSolver::cnCorrPhiUf() const {
    return activeFaceFlux(ctx_->view(), cnCorrUf_.data(), ctx_->nFaces());
}

namespace {
// x = prev + a*(x - prev)
void relaxValues(Array<scalar>& f, const Array<scalar>& prev, scalar a) {
    const scalar* pv = prev.data();
    scalar* x = f.data();
    parallel_for(f.size(), VELA_LAMBDA(label i) { x[i] = pv[i] + a * (x[i] - pv[i]); });
}
}  // namespace

void IncompressibleSolver::storePrevIter() {
    pPrevIter_ = p_->internal().clone();
    pPrevIterBoundary_ = p_->boundary().clone();
}

void IncompressibleSolver::courantNumber(scalar& meanCo, scalar& maxCo) const {
    // sum |phi| per cell, its sum, the volume and max(sum |phi| / V) in one
    // reduction (same values as three separate ones).
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const SumsMaxes<2> r = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            SumsMaxes<2> t;
            t.v[0] = s;
            t.v[1] = v.m.V[c];
            t.v[2] = s / v.m.V[c];
            return t;
        });
    const scalar mx = parallel::max(r.v[2] > 0 ? r.v[2] : scalar(0));
    scalar sums[2] = {r.v[0], r.v[1]};
    parallel::sum(sums, 2);
    const scalar sumS = sums[0], sumV = sums[1];
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sumS / sumV) * dt;
}

namespace {
// OpenFOAM's adjustPhi: the outflow through a patch that fixes its value is
// fixed, except through inletOutlet conditions and the ones derived from it.
bool fixedForAdjustPhi(const fv::PatchField<Vec3>& pf) {
    return pf.fixesValue() && pf.type() != "inletOutlet" && pf.type() != "SRFFreestreamVelocity";
}
}  // namespace

void IncompressibleSolver::adjustPhi(fv::surfaceScalarField& phiHbyA) {
    const fv::FvView v = ctx_->view();
    const fv::volVectorField& U = *U_;
    const scalar* ph = phiHbyA.values().data();
    double massIn = 0, fixedOut = 0, adjOut = 0;
    // OpenFOAM 13 counts the flux of coupled patches other than processor
    // patches (cyclic, ...) as inflow and adjustable outflow (each side's
    // own face flux), but scales only uncoupled patches.
    const bool of13 = io::foundationDialect();
    const FvMesh& fm = ctx_->mesh();
    for (label i = 0; i < U.nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U.patchField(i);
        if (of13 && pf.coupled() && pf.size() > 0 && fm.coupledPatch(i)) {
            const std::string& t = fm.patches()[static_cast<std::size_t>(i)].type;
            if (t == "processor" || t == "processorCyclic") continue;
            const label c0 = fm.coupledFace(i, 0);
            massIn += parallel_sum<scalar>(
                pf.size(), VELA_LAMBDA(label k) { return ph[c0 + k] < 0 ? -ph[c0 + k] : scalar(0); });
            adjOut += parallel_sum<scalar>(
                pf.size(), VELA_LAMBDA(label k) { return ph[c0 + k] > 0 ? ph[c0 + k] : scalar(0); });
            continue;
        }
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        const label s0 = pf.start();
        const scalar in =
            parallel_sum<scalar>(pf.size(), VELA_LAMBDA(label k) { return ph[s0 + k] < 0 ? -ph[s0 + k] : scalar(0); });
        const scalar out =
            parallel_sum<scalar>(pf.size(), VELA_LAMBDA(label k) { return ph[s0 + k] > 0 ? ph[s0 + k] : scalar(0); });
        massIn += in;
        (fixedForAdjustPhi(pf) ? fixedOut : adjOut) += out;
    }
    if (io::foundationDialect()) {
        // OpenFOAM 13 skips only processor patches in the sums (v1912 and
        // v2412 every coupled one): a cyclic's flux counts as inflow and
        // adjustable outflow. It still scales only the plain patches.
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            const std::string& t = ctx_->patches()[i].type;
            if (pf.isEmpty() || !pf.coupled() || pf.size() == 0 || t == "processor" || t == "processorCyclic") continue;
            if (!ctx_->mesh().coupledPatch(i)) continue;
            const label f0 = ctx_->mesh().coupledFace(i, 0);
            massIn += parallel_sum<scalar>(
                pf.size(), VELA_LAMBDA(label k) { return ph[f0 + k] < 0 ? -ph[f0 + k] : scalar(0); });
            adjOut += parallel_sum<scalar>(
                pf.size(), VELA_LAMBDA(label k) { return ph[f0 + k] > 0 ? ph[f0 + k] : scalar(0); });
        }
    }
    scalar sums[3] = {static_cast<scalar>(massIn), static_cast<scalar>(fixedOut), static_cast<scalar>(adjOut)};
    parallel::sum(sums, 3);
    massIn = sums[0];
    fixedOut = sums[1];
    adjOut = sums[2];
    // OpenFOAM: sum(mag(phi)) over the internal faces (OpenFOAM 13 checks
    // against small = DBL_EPSILON, v1912 against 1e-15).
    const label nTotalFaces = of13 ? fm.nPolyInternalFaces() : v.m.nInternalFaces;
    const double totalFlux =
        kVSmall + parallel::sum(parallel_sum<scalar>(nTotalFaces, VELA_LAMBDA(label f) { return absS(ph[f]); }));
    const double smallCorr = of13 ? DBL_EPSILON : 1e-15;
    if (adjOut > kVSmall && adjOut / totalFlux > smallCorr) {
        const scalar massCorr = static_cast<scalar>((massIn - fixedOut) / adjOut);
        scalar* pw = phiHbyA.values().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.isEmpty() || pf.coupled() || fixedForAdjustPhi(pf)) continue;
            const label s0 = pf.start();
            parallel_for(
                pf.size(), VELA_LAMBDA(label k) {
                    if (pw[s0 + k] > 0) pw[s0 + k] *= massCorr;
                });
        }
    } else if (std::abs(massIn - fixedOut) / totalFlux > 1e-8) {
        throw std::runtime_error(
            "Continuity error cannot be removed by adjusting the outflow.\n"
            "Please check the velocity boundary conditions and/or run potentialFoam to initialise the "
            "outflow.\nTotal flux: " +
            fmt("%g", totalFlux) + ", specified mass inflow: " + fmt("%g", massIn) +
            ", specified mass outflow: " + fmt("%g", fixedOut) + ", adjustable mass outflow: " + fmt("%g", adjOut));
    }
}

const scalar* IncompressibleSolver::ddtCorrGhostMask() {
    // cyclicAMI faces get no correction (OpenFOAM's ddtCouplingCoeff is 0 on
    // cyclicAMIFvPatch; cyclicACMIFvPatch is not one, so its faces keep it).
    if (!ddtCorrGhostMaskSet_) {
        ddtCorrGhostMaskSet_ = true;
        const Couplings& cp = mesh_->couplings();
        std::vector<scalar> gm(static_cast<std::size_t>(cp.nGhosts), scalar(1));
        bool any = false;
        for (std::size_t pi = 0; pi < polyMesh_->patches.size(); ++pi) {
            const Patch& p = polyMesh_->patches[pi];
            const label g0 = cp.patchGhostStart.empty() ? -1 : cp.patchGhostStart[pi];
            if (g0 < 0 || (p.type != "cyclicAMI" && p.type != "cyclicPeriodicAMI")) continue;
            for (label i = 0; i < p.size; ++i) gm[static_cast<std::size_t>(g0 + i)] = 0;
            any = any || p.size > 0;
        }
        if (any) ddtCorrGhostMask_.assign(gm);
    }
    return ddtCorrGhostMask_.empty() ? nullptr : ddtCorrGhostMask_.data();
}

namespace {
// v2412 pimpleControl's PIMPLE/ddtCorr (default on): v2412's pimpleFoam and
// kinematicParcelFoam add the ddtCorr flux only when it is on (v1912 always).
bool pimpleDdtCorr(const io::Case& c) {
    if (!io::v2412Dialect() || io::foundationDialect()) return true;
    const std::string& app = c.control().application;
    if (app != "pimpleFoam" && app != "kinematicParcelFoam") return true;
    const io::Dictionary* d = c.fvSolution().findDict("PIMPLE");
    return !d || d->getOrDefault<bool>("ddtCorr", true);
}
}  // namespace

void IncompressibleSolver::addDdtCorr(fv::surfaceScalarField& phiHbyA, const fv::volScalarField& rAU, bool transient) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const fv::volVectorField& U = *U_;
    const fv::DdtScheme ddtU = transient ? schemes_.ddt("ddt(" + U.name() + ")") : fv::DdtScheme{};
    if (transient && ddtU.kind != fv::DdtScheme::Kind::steadyState) {
        // Euler weights on the first time step only (see fvm::ddt): after a
        // restart without U_0/phi_0 (Uf_0) the old-old levels are the old ones.
        // OpenFOAM 13: backward once U's first ddt of the step has run (the
        // momentum equation; see VolField::markBackwardDdt).
        const bool backward =
            ddtU.kind == fv::DdtScheme::Kind::backward &&
            (io::foundationDialect() ? U.backwardDdtSeen() || (time_->timeIndex() >= 2 && U.nOldTimes() >= 2)
                                     : time_->timeIndex() >= 2);
        if (ddtU.kind == fv::DdtScheme::Kind::backward) U.markBackwardDdt();
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar dt0 = static_cast<scalar>(time_->deltaT0());
        const scalar rDt = scalar(1) / dt;
        scalar c0 = 1, c00 = 0;
        if (backward) {
            const scalar ct = 1 + dt / (dt + dt0);
            c00 = dt * dt / (dt0 * (dt + dt0));
            c0 = ct + c00;
        }
        // Crank-Nicolson: the correction carries the scheme's coefficient and
        // the off-centred previous time derivatives of phi and U.
        const bool cn = ddtU.kind == fv::DdtScheme::Kind::CrankNicolson;
        scalar cnCoef = 1, cnOff = 0;
        const Vec3* d0 = nullptr;
        const Vec3* d0b = nullptr;
        const scalar* pd0 = nullptr;
        Array<scalar> phiDUf0;
        if (cn) {
            advanceDdtCorrCrankNicolson(ddtU.psi, dt0);
            cnCoef = cnCorrSteps_ == 1 ? scalar(1) : 1 + ddtU.psi;
            cnOff = cnCorrSteps_ == 1 ? scalar(0) : ddtU.psi;
            d0 = cnCorrU_.data();
            d0b = cnCorrUB_.data();
            pd0 = cnCorrPhi_.data();
            // Moving mesh (fvcDdtUfCorr): Sf & ddtCorrDdt0(Uf) in place of
            // ddtCorrDdt0(phi).
            if (meshDynamic()) {
                phiDUf0 = cnCorrPhiUf();
                pd0 = phiDUf0.data();
            }
        }
        const Vec3* uo = U.oldTime().data();
        const Vec3* uoo = backward && U.nOldTimes() >= 2 ? U.oldOldTime().data() : uo;
        const Vec3* uob = UoldB_.data();
        const Vec3* uoob = backward && !UoldOldB_.empty() ? UoldOldB_.data() : uob;
        // Moving mesh (fvcDdtUfCorr): the old flux is that of the old
        // mesh-face velocity through the current faces.
        Array<scalar> phiUf0, phiUf00;
        if (meshDynamic()) {
            if (cn && !crankNicolsonOnMovingMesh())
                io::refuse("dynamicMesh", "ddt(U): CrankNicolson is not supported on a moving mesh in this solver yet");
            phiUf0 = Array<scalar>(nf);
            const Vec3* uf0 = UfOld_.data();
            scalar* p0 = phiUf0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { p0[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf0[f]) : scalar(0); });
            if (backward && nOldUf_ >= 2 && UfOldOld_.size() == nf) {
                // backward: Uf's level before, through the current faces too
                // (OpenFOAM 13 runs backward from the first step, before Uf
                // has an old-old level; after a restart without Uf_0 there is
                // none yet: the old level is used, as OpenFOAM's oldTime() of
                // a field with one level)
                phiUf00 = Array<scalar>(nf);
                const Vec3* uf00 = UfOldOld_.data();
                scalar* p00 = phiUf00.data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) { p00[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf00[f]) : scalar(0); });
            }
        }
        // OpenFOAM 13 with MRF zones: ddtCorr(U, phi, Uf) with the kept face
        // velocity Uf (corrected from the absolute flux), on every face (no
        // MRF.zeroFilter). Uf starts as interpolate(U), so the first step of
        // a run has no correction.
        const bool foundationMrf = mrfUf_ || foundationDynamicMrf();
        if (foundationMrf) {
            phiUf0 = Array<scalar>(nf);
            const Vec3* uf0 = UfOld_.data();
            scalar* p0 = phiUf0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { p0[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf0[f]) : scalar(0); });
            if (backward && nOldUf_ >= 2) {
                phiUf00 = Array<scalar>(nf);
                const Vec3* uf00 = UfOldOld_.data();
                scalar* p00 = phiUf00.data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) { p00[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf00[f]) : scalar(0); });
            }
        }
        const scalar* po = meshDynamic() || foundationMrf ? phiUf0.data() : phiOld_.data();
        const scalar* poo = !backward       ? po
                            : meshDynamic() ? (nOldUf_ >= 2 ? phiUf00.data() : po)
                            : foundationMrf ? (nOldUf_ >= 2 ? phiUf00.data() : po)
                            : nOldPhi_ >= 2 ? phiOldOld_.data()
                                            : po;
        const scalar* ri = rAU.internal().data();
        const scalar* rb = rAU.boundary().data();
        // localEuler: the face reciprocal time step interpolate(rDeltaT).
        const fv::volScalarField* lts =
            ddtU.kind == fv::DdtScheme::Kind::localEuler ? ctx.registry().scalarField("rDeltaT") : nullptr;
        const scalar* lri = lts ? lts->internal().data() : nullptr;
        const scalar* lrb = lts ? lts->boundary().data() : nullptr;
        // Faces of patches where U fixes the value, and cyclicAMI faces,
        // get no correction.
        const Array<scalar> fixMask = ddtCorrBoundaryMask();
        const scalar* fm = fixMask.data();
        const scalar* gmask = ddtCorrGhostMask();
        const scalar fixedCoeff = ddtU.ddtPhiCoeff;  // backward <coeff> (negative: computed)
        const scalar small = scalar(io::openfoamSmall());
        const label nPolyIn = mesh_->nPolyInternalFaces();
        // With MRF zones the correction is computed separately and zeroed
        // on the zone faces (MRF.zeroFilter) before it is added.
        std::unique_ptr<fv::surfaceScalarField> ddtCorr;
        if (!mrf_->empty() && !foundationMrf)
            ddtCorr = std::make_unique<fv::surfaceScalarField>(ctx, "ddtCorr", scalar(0));
        scalar* ph = ddtCorr ? ddtCorr->values().data() : phiHbyA.values().data();
        // interpolationSchemes default skewCorrected linear: the skewness
        // corrections of interpolate(rAU), dotInterpolate(Sf, U.oldTime())
        // and (backward) of the combined old levels.
        Array<scalar> skR;
        Array<Vec3> skO, skB;
        const scalar* skr = nullptr;
        const Vec3* sko = nullptr;
        const Vec3* skb = nullptr;
        if (ctx.skewCorrectedInterpolation()) {
            if (cn) io::refuse("fvSchemes", "skewCorrected interpolation with ddt(U) CrankNicolson");
            const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
            skR = Array<scalar>(nf);
            skO = Array<Vec3>(nf);
            scalar* r0 = skR.data();
            Vec3* o0 = skO.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    r0[f] = 0;
                    o0[f] = Vec3{};
                });
            if (fv::fvc::addSkewCorrection(rAU, r0)) {
                skr = r0;
                fv::fvc::addSkewCorrection(ctx, U.name() + "_0", uo, uob, o0);
                sko = o0;
                if (backward) {
                    Array<Vec3> ci(nc), cb(nb);
                    Vec3* pci = ci.data();
                    Vec3* pcb = cb.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { pci[c] = c0 * uo[c] - c00 * uoo[c]; });
                    parallel_for(nb, VELA_LAMBDA(label b) { pcb[b] = c0 * uob[b] - c00 * uoob[b]; });
                    skB = Array<Vec3>(nf);
                    Vec3* b0 = skB.data();
                    parallel_for(nf, VELA_LAMBDA(label f) { b0[f] = Vec3{}; });
                    fv::fvc::addSkewCorrection(ctx, "U_0_00", pci, pcb, b0);
                    skb = b0;
                }
            }
        }
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar a = v.active(f);
                const Vec3 Sf = v.m.Sf[f];
                // Coupling coefficient from the old-time flux mismatch.
                scalar dO = dot(Sf, faceValue(v.m, uo, uob, f));
                if (sko) dO += dot(Sf, sko[f]);
                const scalar corrOld = po[f] - a * dO;
                scalar coeff =
                    fixedCoeff >= 0 ? fixedCoeff : scalar(1) - minS(absS(corrOld) / (absS(po[f]) + small), scalar(1));
                if (f >= v.m.nInternalFaces)
                    coeff *= fm[f - v.m.nInternalFaces];
                else if (gmask && f >= nPolyIn)
                    coeff *= gmask[f - nPolyIn];
                scalar phiCorr = corrOld;
                if (backward) {
                    const Vec3 uf = c0 * faceValue(v.m, uo, uob, f) - c00 * faceValue(v.m, uoo, uoob, f);
                    scalar dB = dot(Sf, uf);
                    if (skb) dB += dot(Sf, skb[f]);
                    phiCorr = (c0 * po[f] - c00 * poo[f]) - a * dB;
                } else if (cn) {
                    // Explicit part of ddt(phi) - flux(ddt(U)) under Crank-Nicolson.
                    phiCorr = cnCoef * corrOld + cnOff * dt * (pd0[f] - a * dot(Sf, faceValue(v.m, d0, d0b, f)));
                }
                scalar rf = faceValue(v.m, ri, rb, f);
                if (skr) rf += skr[f];
                const scalar rDtf = lri ? faceValue(v.m, lri, lrb, f) : rDt;
                ph[f] += rf * coeff * rDtf * phiCorr;
            });
        if (ddtCorr) {
            mrf_->zeroFilter(*ddtCorr);
            const scalar* dc = ddtCorr->values().data();
            scalar* pw = phiHbyA.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { pw[f] += dc[f]; });
        }
    }
}

void IncompressibleSolver::correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const mem::MemOwner memOwner_("pressure equation");
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    // rAU = 1/A, boundary extrapolated (OpenFOAM extrapolatedCalculated).
    fv::volScalarField rAU(ctx, "(1|A(U))", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // potentialFreeSurfaceDyMFoam: rAU = 1/UEqn.A() is kept (written, and
    // interpolated by CorrectPhi after the next move).
    if (motionRAU_) {
        motionRAU_->internal() = rAU.internal().clone();
        motionRAU_->boundary() = rAU.boundary().clone();
        if (ctx.nGhosts() > 0) motionRAU_->updateGhosts();
    }

    // HbyA = constrainHbyA(rAU*H, U, p) (trTU & H with pressure-implicit
    // porosity, on the boundary trTU's own values with the extrapolated H).
    const bool aliased = o.trTU && emulateV1912Aliasing();
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        if (o.trTU) {
            const SymmTensor* ti = o.trTU->internal().data();
            const SymmTensor* tb = o.trTU->boundary().data();
            Vec3* hbb = HbyA.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = tensorDotV1912(ti[c], ph[c], aliased && c % 2 == 1); });
            parallel_for(
                nb,
                VELA_LAMBDA(label b) { hbb[b] = tensorDotV1912(tb[b], ph[v.m.owner[v.m.nInternalFaces + b]], false); });
            HbyA.updateGhosts();  // coupled patches: the neighbour cells' trTU & H
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
            HbyA.correctBoundaryConditions();
        }
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.isEmpty() || pf.size() == 0) continue;
            const label b0 = pf.boundaryStart();
            const auto* mixed = dynamic_cast<const fv::MixedPatchField<Vec3>*>(&pf);
            if (hbyaCopiesVelocity_ && mixed &&
                (mixed->kind() == fv::MixedPatchField<Vec3>::Kind::inletOutlet ||
                 pf.type() == "SRFFreestreamVelocity")) {
                const Vec3* rv = mixed->refValue().data();
                const scalar* w = mixed->valueFraction().data();
                parallel_for(
                    pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = w[k] * rv[k] + (scalar(1) - w[k]) * hbb[b0 + k]; });
                continue;
            }
            if (pf.assignable() || fv::extrapolatesHbyA(*p_, i)) continue;
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phiHbyA = flux(HbyA) (+ interpolate(rAU)*ddtCorr(U, phi) when transient).
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    if (pimpleDdtCorr(case_)) addDdtCorr(phiHbyA, rAU, o.transient);
    if (!mrf_->empty()) mrf_->makeRelative(phiHbyA);

    // adjustPhi: make the boundary flux balance when p has no fixed level
    // (on a moving mesh, the flux relative to the mesh).
    if (p.needReference()) {
        if (meshMoving()) makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        if (meshMoving()) makeRelative(phiHbyA, -1);
    }

    // SIMPLEC: rAtU = 1/(1/rAU - H1), with the flux and HbyA corrections.
    std::unique_ptr<fv::volScalarField> rAtUField;
    const fv::volScalarField* rAtU = &rAU;
    // porousSimpleFoam names its rAU (and trTU) "rAU".
    std::string lapName =
        o.porous ? "laplacian(rAU," + pName + ")" : "laplacian((1|A(" + U.name() + "))," + pName + ")";
    if (o.consistent) {
        rAtUField = std::make_unique<fv::volScalarField>(ctx, "rAtU", scalar(0), "zeroGradient");
        {
            const Array<scalar> H1 = UEqn.H1();
            const scalar* h1 = H1.data();
            const scalar* r = rAU.internal().data();
            scalar* rt = rAtUField->internal().data();
            // OpenFOAM 13 incompressibleFluid clips it in steady runs too.
            const bool limit = o.transient || (io::foundationDialect() && !o.porous);
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar d = scalar(1) / r[c] - h1[c];
                    if (limit) d = maxS(d, scalar(0.1) / r[c]);
                    rt[c] = scalar(1) / d;
                });
            rAtUField->correctBoundaryConditions();
        }
        rAtU = rAtUField.get();
        const std::string rA = "(1|A(" + U.name() + "))", d = "((1|" + rA + ")-H(1))";
        lapName = "laplacian((1|" + (io::foundationDialect() && !o.porous ? "max(" + d + ",(0.1|" + rA + "))" : d) +
                  ")," + pName + ")";

        const auto snGradp = fv::fvc::snGrad(p, schemes_.snGrad("snGrad(" + pName + ")"), gradP);
        const scalar* sg = snGradp.values().data();
        const scalar* ri = rAU.internal().data();
        const scalar* rb = rAU.boundary().data();
        const scalar* ti = rAtU->internal().data();
        const scalar* tb = rAtU->boundary().data();
        scalar* ph = phiHbyA.values().data();
        // skewCorrected default interpolation: interpolate(rAtU - rAU) gets
        // the skewness correction of the difference field.
        Array<scalar> skD;
        const scalar* skd = nullptr;
        if (ctx.skewCorrectedInterpolation()) {
            Array<scalar> di(nc), db(nb);
            scalar* pdi = di.data();
            scalar* pdb = db.data();
            parallel_for(nc, VELA_LAMBDA(label c) { pdi[c] = ti[c] - ri[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { pdb[b] = tb[b] - rb[b]; });
            skD = Array<scalar>(nf);
            scalar* pd = skD.data();
            parallel_for(nf, VELA_LAMBDA(label f) { pd[f] = 0; });
            if (fv::fvc::addSkewCorrection(ctx, "(rAtU-rAU)", pdi, pdb, pd)) skd = pd;
        }
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                scalar d;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    const label P = v.m.owner[f], N = v.m.neighbour[f];
                    d = w * (ti[P] - ri[P]) + (scalar(1) - w) * (ti[N] - ri[N]);
                } else {
                    const label b = f - v.m.nInternalFaces;
                    d = tb[b] - rb[b];
                }
                if (skd) d += skd[f];
                ph[f] += v.active(f) * d * sg[f] * v.m.magSf[f];
            });
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] -= (ri[c] - ti[c]) * g[c]; });
    }
    // UEqn is not read past this point: the caller may free it before the
    // pressure solve (whose solver hierarchy then sets the memory peak).
    if (o.releaseUEqn) o.releaseUEqn();

    // constrainPressure: fixedFluxPressure gradient consistent with phiHbyA
    // (with MRF, the boundary flux of U relative to the rotating frames).
    Array<scalar> UbFlux;
    if (!mrf_->empty()) {
        UbFlux.resize(nb);
        scalar* uf = UbFlux.data();
        const Vec3* ub = U.boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { uf[b] = dot(v.m.Sf[v.m.nInternalFaces + b], ub[b]); });
        mrf_->makeRelativeBoundary(UbFlux);
    }
    bool anyFixedFlux = false;
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp)) continue;
        if (o.trTU)
            io::refuse("0/" + pName,
                       "fixedFluxPressure with pressure-implicit porosity: porousSimpleFoam does not "
                       "set its gradient (no constrainPressure)");
        anyFixedFlux = true;  // the same on every processor (the patch list is)
        if (mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* tb = rAtU->boundary().data();
        const scalar* uf = UbFlux.empty() ? nullptr : UbFlux.data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                const scalar fluxU = uf ? uf[b0 + k] : dot(v.m.Sf[f], ub[b0 + k]);
                g[k] = (ph[f] - fluxU) / (v.m.magSf[f] * tb[b0 + k]);
            });
    }
    // Once, on every processor: it exchanges the processor halo.
    // potentialFreeSurfaceFoam: as OpenFOAM's constrainPressure, the other
    // patch values stay as the last solve (or the start-up assignment
    // p_gh = p - g.C) left them; only the processor halo is exchanged.
    if (anyFixedFlux) {
        if (setup_.pressureName == "p_gh")
            p.evaluateCoupled();
        else
            correctBoundaryKeepingFixedFluxValues(p);
    }

    // Non-orthogonal pressure corrector loop.
    const fv::LaplacianScheme lapS = schemes_.laplacian(lapName);
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    // OpenFOAM 13 volumeSource rates (m3/s per cell; empty: none).
    Array<scalar> volSrc;
    if (!compressible_ && fvOptions_->hasMassSources()) {
        volSrc = Array<scalar>(nc);
        scalar* z = volSrc.data();
        parallel_for(nc, VELA_LAMBDA(label c) { z[c] = 0; });
        if (!fvOptions_->addMassSource(volSrc.data())) volSrc = Array<scalar>();
    }
    // v1912 simpleControl: the firstIteration flag (solverInfo residual
    // fields) is set for the first non-orthogonal corrector only, and again
    // after the loop. Only this SIMPLE pressure loop keeps it.
    fv::FieldRegistry& reg = ctx_->registry();
    if (!o.transient) reg.setFirstIterationTracked(true);
    const bool trackTransient = o.transient && reg.firstIterationTracked();
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        if (!o.transient) reg.setFirstIteration(nonOrth == 0);
        if (trackTransient) reg.setFirstIteration(o.firstIterFlag && nonOrth == 0);
        fv::fvScalarMatrix pEqn = (o.trTU ? fv::fvm::laplacian(*o.trTU, p, lapS, gradP)
                                          : fv::fvm::laplacian(*rAtU, p, lapS, gradP)) == divPhiHbyA.internal();
        if (volSrc.size()) {
            // OpenFOAM 13: == div(phiHbyA) - fvModels.sourceProxy(p).
            scalar* S = pEqn.source().data();
            const scalar* vs = volSrc.data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= vs[c]; });
        }
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner =
            o.transient && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = a[f] - b[f]; });
        }
    }
    if (!o.transient) reg.setFirstIteration(true);
    if (trackTransient) reg.setFirstIteration(o.firstIterFlag);

    // Continuity errors (continuityErrs.H).
    {
        const auto contErr = fv::fvc::div(*phi_);
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> t;
                t.v[0] = v.m.V[c];
                t.v[1] = v.m.V[c] * absS(ce[c]);
                t.v[2] = v.m.V[c] * ce[c];
                return t;
            });
        scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
        parallel::sum(sums, 3);
        const scalar sumV = sums[0], sumLocal = sums[1], global = sums[2];
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sumLocal / sumV, gl = dt * global / sumV;
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }

    // Explicit pressure relaxation for the momentum corrector.
    {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, relaxFinal(o));
        if (alpha >= 0 && alpha != 1 && pPrevIter_.size() == p.internal().size()) {
            // OpenFOAM's field relaxation blends the boundary values too
            // rather than re-evaluating them: a mixed pressure whose
            // valueFraction moved (freestreamPressure) keeps the blend.
            const scalar a = static_cast<scalar>(alpha);
            relaxValues(p.internal(), pPrevIter_, a);
            if (pPrevIterBoundary_.size() == p.boundary().size()) {
                relaxValues(p.boundary(), pPrevIterBoundary_, a);
                const std::vector<scalar> jumpValues = fv::saveJumpCyclicValues(p);
                p.evaluateCoupled();
                fv::restoreJumpCyclicValues(p, jumpValues, io::v2412Dialect() && !io::foundationDialect());
            } else {
                p.correctBoundaryConditions();
            }
        }
    }

    // Momentum corrector.
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* rt = rAtU->internal().data();
        Vec3* u = U.internal().data();
        const SymmTensor* ti = o.trTU ? o.trTU->internal().data() : nullptr;
        if (ti) {
            parallel_for(
                nc, VELA_LAMBDA(label c) { u[c] = hb[c] - tensorDotV1912(ti[c], g[c], aliased && c % 2 == 1); });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - rt[c] * g[c]; });
        }
        // U = HbyA - rAU*grad(p) also assigns the boundary values of the
        // patches that accept assignment (OpenFOAM's GeometricField
        // operator=); a condition evaluated before another patch and
        // sampling it (mapped nearestPatchFace) sees those values.
        {
            const Vec3* gb = gp.boundary().data();
            const Vec3* hbb = HbyA.boundary().data();
            const scalar* rtb = rAtU->boundary().data();
            Array<Vec3> rhs(U.boundary().size());
            Vec3* r = rhs.data();
            if (o.trTU) {
                const SymmTensor* tb = o.trTU->boundary().data();
                parallel_for(rhs.size(), VELA_LAMBDA(label b) { r[b] = hbb[b] - tensorDotV1912(tb[b], gb[b], false); });
            } else {
                parallel_for(rhs.size(), VELA_LAMBDA(label b) { r[b] = hbb[b] - rtb[b] * gb[b]; });
            }
            Vec3* ub = U.boundary().data();
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
                pf.assign(r, ub);
            }
        }
        refreshMovingWallsCN(true);
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    if (meshDynamic()) {
        // fvc::correctUf, then the flux relative to the mesh motion. With
        // OpenFOAM 13/14 MRF zones the normal part is MRF.absolute(phi).
        if (foundationDynamicMrf()) {
            fv::surfaceScalarField abs(*ctx_, "phiAbsolute");
            abs.values() = phi_->values().clone();
            mrf_->makeAbsolute(abs);
            correctUf(&abs);
        } else {
            correctUf();
        }
        makeRelative(*phi_);
    } else if (mrfUf_) {
        // fvc::correctUf(Uf, U, phi, MRF): the normal part from MRF.absolute(phi).
        fv::surfaceScalarField abs(*ctx_, "phiAbsolute");
        abs.values() = phi_->values().clone();
        mrf_->makeAbsolute(abs);
        correctUf(&abs);
    }
}

bool IncompressibleSolver::foundationDynamicMrf() const {
    return foundationDynamicMrfMotion() && !setup_.twoPhase;
}

bool IncompressibleSolver::foundationDynamicMrfMotion() const {
    return io::foundationDialect() && meshDynamic() && mrf_ && !mrf_->empty() && !compressible_ && !setup_.passive &&
           U_ && phi_;
}

std::vector<io::FieldData> IncompressibleSolver::collectFieldData(bool snapshot) const {
    std::vector<io::FieldData> data;
    if (setup_.readU) data.push_back(toFieldData(*U_, Udata_));
    if (hasPressure()) data.push_back(toFieldData(*p_, pdata_));
    if (setup_.readU && setup_.writePhi) data.push_back(toFieldData(*phi_, dimensions(0, setup_.phiLength, -1)));
    appendMeshMotionData(data);
    if (!mrfUf_ && mrfPIndex_ >= 0) {
        // OpenFOAM 13/14 p_rgh solvers with MRF zones: Uf as
        // fvc::correctUf leaves it, the normal part from the absolute flux.
        const label nf = ctx_->nFaces();
        const fv::FvView v = ctx_->view();
        auto faceVelocity = [&](const fv::volVectorField& u, const scalar* flux) {
            const auto ui = fv::fvc::interpolate(u);
            const Vec3* r = ui.values().data();
            Array<Vec3> out(nf);
            Vec3* o = out.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = Vec3{};
                        return;
                    }
                    const scalar m = v.m.magSf[f];
                    const Vec3 n = v.m.Sf[f] / m;
                    o[f] = r[f] + n * (flux[f] / m - dot(n, r[f]));
                });
            return out;
        };
        Array<scalar> abs = phi_->values().clone();
        mrf_->makeAbsolute(abs);
        data.push_back(toFieldData(*ctx_, "Uf", faceVelocity(*U_, abs.data()), dimensions(0, 1, -1)));
        // (Only Uf_0's normal part is read back: its tangential part is the
        // current one.)
        if (ddtBackward(U_->name()) && mrfP0_.size() == nf)
            data.push_back(toFieldData(*ctx_, "Uf_0", faceVelocity(*U_, mrfP0_.data()), dimensions(0, 1, -1)));
    }
    if (mrfUf_) {
        data.push_back(toFieldData(*ctx_, "Uf", Uf_, dimensions(0, 1, -1)));
        if (ddtBackward(U_->name()) && nOldUf_ >= 1)
            data.push_back(toFieldData(*ctx_, "Uf_0", UfOld_, dimensions(0, 1, -1)));
    }
    if (!setup_.passive)
        for (auto& d : turbulence_->writeData()) data.push_back(std::move(d));
    // v1912 singlePhaseTransportModel: a non-Newtonian nu is AUTO_WRITE.
    if (const fv::volScalarField* nu = turbulence_->writtenNu()) data.push_back(toFieldData(*nu, dimensions(0, 2, -1)));
    for (const fv::volVectorField* f : fvOptions_->outputFields())
        data.push_back(toFieldData(*f, dimensions(0, 1, -2)));
    extraWriteData(data);
    // Fields the options write themselves (OpenFOAM 14 propellerDisk:force),
    // unless the solver already wrote them.
    for (auto& f : fvOptions_->writeData()) {
        bool have = false;
        for (const auto& d : data) have = have || d.name == f.name;
        if (!have) data.push_back(std::move(f));
    }
    if (snapshot) {
        snapshotExtraData(data);
        // A backward ddt keeps two old levels, both mapped with the fields
        // (OpenFOAM maps every stored old time): the rebuilt solver takes
        // the current old level from <field>_0 as a restart does, and this
        // step's storeOldTimes() makes it the old-old level. (Without it the
        // step that changes the mesh had only one old level.)
        if (U_ && (ddtBackward(U_->name()) || ddtCrankNicolson(U_->name()))) {
            snapshotOldLevels_ = true;
            appendOldTimeData(data);
            snapshotOldLevels_ = false;
            // Crank-Nicolson's ddt0 advance needs the old-old level too.
            const fv::FieldRegistry& reg = ctx_->registry();
            const std::size_t n = data.size();
            const auto have = [&](const std::string& name) {
                for (const io::FieldData& d : data)
                    if (d.name == name) return true;
                return false;
            };
            for (std::size_t i = 0; i < n; ++i) {
                const std::string name = data[i].name;
                if (!ddtCrankNicolson(name) || have(name + "_0")) continue;
                // (Right after a restart, before the first step stores old
                // levels, the old level is the one read from <name>_0.)
                const auto put = [&](const auto& g) {
                    if (g.nOldTimes() >= 1)
                        data.push_back(toOldTimeFieldData(g, data[i]));
                    else if (g.hasRestartOldTime())
                        data.push_back(toOldTimeFieldData(g, data[i], g.restartOldTime(), g.restartOldTimeBoundary()));
                };
                if (const auto* f = reg.scalarField(name); f && f->name() == name) {
                    put(*f);
                } else if (const auto* v = reg.vectorField(name); v && v->name() == name) {
                    put(*v);
                }
            }
            // Uf's old level, which a written time carries only from the
            // step after Uf keeps an old-old one: the rebuilt solver needs
            // it whenever the replaced one had it (a restart's first step).
            if (crankNicolsonMeshPhi() && writeFaceVelocity_ && setup_.writeUf && !momentumUf_ && nOldUf_ >= 1 &&
                !have(setup_.ufName + "_0") && UfOld_.size() == ctx_->nFaces())
                data.push_back(toFieldData(*ctx_, setup_.ufName + "_0", UfOld_, dimensions(0, 1, -1)));
        }
    } else {
        appendOldTimeData(data);
        if (functionObjects_)
            for (auto& d : functionObjects_->writeData()) data.push_back(std::move(d));
    }
    return data;
}

void IncompressibleSolver::writeFields() {
    mem::synchronize();
    case_.setTimePrecision(time_->control().timePrecision);
    const auto t0 = std::chrono::steady_clock::now();
    // OpenFOAM 13 functions module: the solver's fields are NO_WRITE.
    const std::vector<io::FieldData> data = functionsModule_ ? std::vector<io::FieldData>() : collectFieldData(false);
    std::vector<const io::FieldData*> ptrs;
    for (const auto& d : data) ptrs.push_back(&d);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());
    writeMovedPoints();
    writeRefinedMesh();
    writeLayerMesh();
    writeMeshToMeshMesh();
    writeAmiMesh();
    fvOptions_->write(case_.dataDir() + "/" + time_->timeName());
    writeExtraFiles(case_.dataDir() + "/" + time_->timeName());
    {
        const std::string tn = time_->timeName();
        ctx_->registry().writeObjects(case_.dataDir() + "/" + tn, tn, case_.control().writePrecision);
    }
    case_.purgeOldTimes();
    const auto t1 = std::chrono::steady_clock::now();
    writeSeconds_ += std::chrono::duration<double>(t1 - t0).count();
    if (profile_) resetProfileMark();  // writing is reported separately
}

}  // namespace vela::solvers
