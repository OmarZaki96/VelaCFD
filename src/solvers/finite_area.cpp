// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/finite_area.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <ostream>
#include <stdexcept>

#include "fa_solver_common.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

using namespace vela::fa;  // P3 operators

using namespace fa_common;

namespace {
// The time directory name of the area fields of time `t`.
std::string areaTime(const io::Case& c, const std::string& t) { return finiteAreaSubdir(c) ? t + "/finite-area" : t; }

// Writes the area and edge fields of the time being written: into
// <time>/finite-area in the v2412 layout (writeTime then writes the
// volume fields and uniform/time), else with the volume fields.
void writeAreaFields(const io::Case& c, const std::string& timeName, std::vector<const io::FieldData*>& vol,
                     const std::vector<const io::FieldData*>& area, int precision) {
    if (!finiteAreaSubdir(c)) {
        vol.insert(vol.begin(), area.begin(), area.end());
        return;
    }
    const std::string loc = timeName + "/finite-area";
    const std::string dir = c.dataDir() + "/" + loc;
    std::filesystem::create_directories(dir);
    io::WriteOptions opts = c.control().writeOptions();
    opts.precision = precision;
    for (const io::FieldData* f : area) io::writeField(dir + "/" + f->name, *f, loc, opts);
}

}  // namespace

SurfactantSolver::SurfactantSolver(const std::string& caseDir, std::ostream& log, bool sphere)
    : log_(log), case_(caseDir), sphere_(sphere) {
    cpu0_ = cpuNow();
    const char* app = sphere ? "sphereSurfactantFoam" : "surfactantFoam";
    const io::ControlDict& control = case_.control();
    precision_ = control.writePrecision;
    functions_ = std::make_unique<functionObjects::AreaFunctionObjects>(case_, app, false);
    const io::TimeDir t0 = io::startTimeDir(case_.dataDir(), control);
    startTime_ = t0.value;
    log_ << "Create time\n\n";
    time_ = startRunTime(case_, t0);
    log_ << "Create mesh for time = " << t0.name << "\n\n";
    polyMesh_ = &case_.readMesh(false);
    mesh_ = std::make_unique<fa::FaMesh>(fa::FaMesh::read(case_.dataDir()));
    const fa::FaMesh& m = *mesh_;
    readSystemDict(case_, "faSchemes", faSchemes_);
    readSystemDict(case_, "faSolution", faSolution_);
    readSchemeDefaults(faSchemes_);
    readSolutionCommon(faSolution_);
    readSolutionCommon(case_.fvSolution());

    // createFaFields.H
    log_ << "Reading field Cs\n";
    fa::EdgeLookup lookup = [this](const std::string& n) -> const std::vector<double>* {
        return n == "phis" ? &phis_ : nullptr;
    };
    Cs_ = fa::readAreaField<double>(case_.dataDir(), areaTime(case_, t0.name), "Cs", m, lookup);
    if (sphere_) {
        label nb = 0;
        for (const fa::FaPatch& p : m.patches) nb += p.processor() ? 0 : p.size();
        if (nb > 0) io::refuse(app, "an area mesh with boundary edges (the tutorial's sphere is closed)");
        // Cs = Cs0*(1 + x/|R|), Ds = 1, Us from the potential flow round a sphere.
        for (std::size_t i = 0; i < Cs_.internal.size(); ++i) {
            const fa::P3& R = m.Cf[i];
            Cs_.internal[i] = 1.0 * (1.0 + R[0] / fa::mag(R));
        }
        // The expression sets the processor patches too (from the area
        // centres' processor values, the neighbours' centres). Us below is
        // set face by face only: its processor values stay zero, also in
        // phis = interpolate(Us) & Le (as v1912; v2412 evaluates them).
        for (std::size_t p = 0; p < Cs_.bf.size(); ++p) {
            if (!Cs_.coupled(p)) continue;
            for (std::size_t i = 0; i < Cs_.bf[p].value.size(); ++i) {
                const fa::P3& R = m.nbrCf[Cs_.edgeOf(p, i)];
                Cs_.bf[p].value[i] = 1.0 * (1.0 + R[0] / fa::mag(R));
            }
        }
        Ds_ = 1.0;
        Us_ = fa::AreaField<fa::P3>(m, "Us", dimsOf({0, 1, -1}), fa::P3{0, 0, 0});
        const double Uinf = 1.0;
        for (std::size_t i = 0; i < Us_.internal.size(); ++i) {
            const fa::P3& R = m.Cf[i];
            const double mR = fa::mag(R);
            const double rx = R[0] / mR;
            Us_.internal[i][0] = Uinf * (0.25 * (3.0 + rx * rx) - 1.0);
            Us_.internal[i][1] = Uinf * 0.25 * R[0] * R[1] / (mR * mR);
            Us_.internal[i][2] = Uinf * 0.25 * R[0] * R[2] / (mR * mR);
        }
        for (std::size_t i = 0; i < Us_.internal.size(); ++i) {
            const fa::P3& n = m.Nf[i];
            Us_.internal[i] = Us_.internal[i] - n * fa::dot(n, Us_.internal[i]);
        }
        if (io::v2412Dialect() && m.hasProcessorPatches()) {
            // v2412+: Us.boundaryFieldRef().evaluateCoupled() before the
            // projection, which then acts on the processor values with the
            // neighbours' normals too: the neighbours' projected values.
            const std::vector<fa::P3> nbr = m.neighbourValues(Us_.internal);
            for (std::size_t p = 0; p < Us_.bf.size(); ++p) {
                if (!Us_.coupled(p)) continue;
                for (std::size_t i = 0; i < Us_.bf[p].value.size(); ++i) Us_.bf[p].value[i] = nbr[Us_.edgeOf(p, i)];
            }
        }
    } else {
        log_ << "Reading transportProperties\n\n";
        const std::string tpPath = case_.constantDir() + "/transportProperties";
        static thread_local io::Dictionary tp;
        tp = io::readDictionary(tpPath, case_.parseOptions());
        io::notices().watch(tp, tpPath);
        log_ << "Reading diffusivity D\n\n";
        Ds_ = fa::readDimensionedDouble(tp, "Ds");
        Us_ = fa::readAreaField<fa::P3>(case_.dataDir(), areaTime(case_, t0.name), "Us", m);
    }
    Cs_.oldInternal = Cs_.internal;
    // phis = linearEdgeInterpolate(Us) & Le
    const fa::EdgeField<fa::P3> Ue = fa::interpolate(Us_);
    phis_.resize(Ue.size());
    for (std::size_t e = 0; e < Ue.size(); ++e) phis_[e] = fa::dot(Ue[e], m.Le[e]);

    // Schemes.
    const std::string ddt = fa::faScheme(faSchemes_, "ddtSchemes", "ddt(Cs)");
    if (ddt != "Euler") io::refuse(app, "faSchemes ddt(Cs) " + ddt + " (Euler only)");
    const std::string div = fa::faScheme(faSchemes_, "divSchemes", "div(phis,Cs)");
    if (div != "Gauss linear") io::refuse(app, "faSchemes div(phis,Cs) " + div + " (Gauss linear only)");
    const std::string lap = fa::faScheme(faSchemes_, "laplacianSchemes", "laplacian(Ds,Cs)");
    if (lap != "Gauss linear corrected")
        io::refuse(app, "faSchemes laplacian(Ds,Cs) " + lap + " (Gauss linear corrected only)");
    if (!m.orthogonal()) {
        const std::string grad = fa::faScheme(faSchemes_, "gradSchemes", "lnGradCorr(Cs)");
        if (grad != "Gauss linear") io::refuse(app, "faSchemes grad " + grad + " (Gauss linear only)");
    }
    logMass();
}

void SurfactantSolver::logMass() {
    double sum = 0;
    for (std::size_t i = 0; i < Cs_.internal.size(); ++i) sum += Cs_.internal[i] * mesh_->S[i];
    sum = fa::reduceSum(sum);
    io::DimensionSet d = Cs_.dims;
    d.exponents[1] += 2;
    log_ << "Total mass of surfactant: sum((Cs*S)) " << d.toString() << " " << num(sum, precision_) << "\n";
}

void SurfactantSolver::write() {
    const io::FieldData cs = fa::areaFieldData(Cs_);
    const io::FieldData cvf = fa::volFieldFromArea(*polyMesh_, *mesh_, "Cvf", dimsOf({0, -1}), Cs_.internal);
    const io::FieldData u = fa::volFieldFromArea(*polyMesh_, *mesh_, "U", dimsOf({0, 1, -1}), Us_.internal);
    std::vector<const io::FieldData*> vol{&cvf, &u};
    writeAreaFields(case_, time_->timeName(), vol, {&cs}, precision_);
    case_.writeTime(time_->value(), vol, time_->timeIndex(), time_->deltaT());
}

// Function objects run where OpenFOAM's Time::run runs them: after the
// time step's output, before the next step (and after the last one).
void SurfactantSolver::runFunctionObjects() {
    if (functions_->empty()) return;
    const fa::FaMesh& m = *mesh_;
    functionObjects::AreaFunctionObjects::Step st{time_->value(),    time_->deltaT(),    startTime_,
                                                  time_->timeName(), time_->timeIndex(), time_->writeTime()};
    st.edgeFields = {{"phis", &phis_}};
    functions_->afterStep(m, st,
                          [&]() {
                              return std::vector<functionObjects::AreaFieldValues>{
                                  scalarValues("Cs", Cs_.internal), scalarValues("Cs_0", Cs_.oldInternal),
                                  vectorValues("Us", Us_.internal), vectorValues("centres", m.Cf),
                                  vectorValues("faceAreaNormals", m.Nf)};
                          },
                          {"phis", "Cvf", "U"});
}

int SurfactantSolver::run() {
    log_ << "\nStarting time loop\n\n";
    const fa::FaMesh& m = *mesh_;
    const std::vector<double> gamma(static_cast<std::size_t>(m.nEdges()), Ds_);
    const linalg::SolverControls controls = fa::faSolverControls(faSolution_, "Cs");
    bool scanned = false;
    while (time_->running()) {
        time_->increment();
        log_ << "Time = " << num(time_->value(), precision_) << "\n";
        Cs_.oldInternal = Cs_.internal;
        fa::FaMatrix<double> eqn = fa::famDdtEuler(Cs_, time_->deltaT());
        eqn += fa::famDiv(phis_, Cs_, m.weights);
        eqn -= fa::famLaplacian(gamma, Cs_, laplacianCorrected_);
        for (const linalg::SolverPerformance& p : eqn.solve(controls)) log_ << p.str(precision_) << "\n";
        if (time_->writeTime()) write();
        logMass();
        reportNotices(log_, scanned);
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuNow() - cpu0_, 0);
        log_ << buf;
        runFunctionObjects();
    }
    log_ << "End\n\n";
    io::notices().printSummary(log_);
    return 0;
}

void SurfactantSolver::postProcess(const std::vector<std::string>&) {
    io::refuse(sphere_ ? "sphereSurfactantFoam" : "surfactantFoam", "-postProcess");
}

// ---- liquidFilmFoam ---------------------------------------------------------

namespace {

constexpr const char* kFilm = "liquidFilmFoam";

// loopControl(runTime, faSolution, "solution"): the number of iterations
// at this time (enabled, timeStart, timeEnd), 0 when off.
int loopIterations(const io::Dictionary& faSolution, double time, double deltaT) {
    const io::Entry* e = faSolution.findEntry("solution");
    if (!e || !e->isDict()) return 0;
    const io::Dictionary& d = e->dict();
    bool enabled = d.getOrDefault<bool>("enabled", true);
    if (enabled && d.found("timeStart")) enabled = time >= d.get<double>("timeStart") - 0.5 * deltaT;
    if (enabled && d.found("timeEnd")) enabled = time <= d.get<double>("timeEnd") + 0.5 * deltaT;
    if (!enabled) return 0;
    for (const char* k : {"onLoop", "onConverged", "onEnd"})
        if (d.found(k)) io::refuse(kFilm, std::string("faSolution solution.") + k + " (function objects)");
    if (d.found("interval")) (void)d.get<int>("interval");
    // A convergence dictionary looks at the volume mesh's solver
    // performance, which finite-area solves never fill: it never ends the
    // loop in v1912.
    if (const io::Entry* c = d.findEntry("convergence"); c && c->isDict()) (void)c->dict().keys();
    return d.getOrDefault<int>("iterations", 0);
}

// Every entry of a faSchemes section (and its default) must be `allowed`.
void requireAll(const io::Dictionary& faSchemes, const std::string& section, const std::string& allowed) {
    const io::Entry* e = faSchemes.findEntry(section);
    if (!e || !e->isDict()) return;
    for (const std::string& k : e->dict().keys()) {
        const std::string v = io::toString(e->dict().lookupStream(k));
        if (v != allowed) io::refuse(kFilm, "faSchemes " + section + " " + k + " " + v + " (" + allowed + " only)");
    }
}

// The lnGrad scheme ("corrected"/"uncorrected") of a term; v1912 adds
// "default corrected" when lnGradSchemes is missing.
bool lnGradCorrected(const io::Dictionary& faSchemes, const std::string& term) {
    if (!faSchemes.found("lnGradSchemes")) return true;
    const std::string v = fa::faScheme(faSchemes, "lnGradSchemes", term);
    if (v != "corrected" && v != "uncorrected")
        io::refuse(kFilm, "faSchemes lnGradSchemes " + term + " " + v + " (corrected or uncorrected only)");
    return v == "corrected";
}

// A calculated area field (constraint patches keep their type).
fa::AreaField<double> calculated(const fa::FaMesh& m, const std::string& name, const io::DimensionSet& d) {
    return fa::AreaField<double>(m, name, d, 0.0);
}

}  // namespace

LiquidFilmSolver::LiquidFilmSolver(const std::string& caseDir, std::ostream& log) : log_(log), case_(caseDir) {
    cpu0_ = cpuNow();
    const io::ControlDict& control = case_.control();
    precision_ = control.writePrecision;
    functions_ = std::make_unique<functionObjects::AreaFunctionObjects>(
        case_, kFilm, control.dict.getOrDefault<bool>("adjustTimeStep", false));
    const io::TimeDir t0 = io::startTimeDir(case_.dataDir(), control);
    startTime_ = t0.value;
    log_ << "Create time\n\n";
    time_ = startRunTime(case_, t0);
    log_ << "Create mesh for time = " << t0.name << "\n\n";
    polyMesh_ = &case_.readMesh(false);
    mesh_ = std::make_unique<fa::FaMesh>(fa::FaMesh::read(case_.dataDir()));
    const fa::FaMesh& m = *mesh_;
    readSystemDict(case_, "faSchemes", faSchemes_);
    readSystemDict(case_, "faSolution", faSolution_);
    readSchemeDefaults(faSchemes_);
    readSolutionCommon(faSolution_);
    readSolutionCommon(case_.fvSolution());
    readSchemes();

    // readGravitationalAcceleration.H
    log_ << "\nReading g\n";
    {
        const std::string gFile = case_.constantDir() + "/g";
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gFile, case_.parseOptions());
        io::notices().watch(gd, gFile, {{"dimensions", io::UnreadLevel::silent}});
        g_ = gd.get<fa::P3>("value");
    }
    // readTransportProperties.H (mug, mul, rhog are read but unused).
    {
        const std::string tpPath = case_.constantDir() + "/transportProperties";
        static thread_local io::Dictionary tp;
        tp = io::readDictionary(tpPath, case_.parseOptions());
        io::notices().watch(tp, tpPath);
        for (const char* k : {"mug", "mul", "rhog"}) (void)fa::readDimensionedDouble(tp, k);
        rhol_ = fa::readDimensionedDouble(tp, "rhol");
        sigma_ = fa::readDimensionedDouble(tp, "sigma");
        h0_ = fa::readDimensionedDouble(tp, "h0");
    }

    // createFaFields.H
    log_ << "Reading field h\n";
    h_ = fa::readAreaField<double>(case_.dataDir(), areaTime(case_, t0.name), "h", m);
    log_ << "Reading field Us\n";
    Us_ = fa::readAreaField<fa::P3>(case_.dataDir(), areaTime(case_, t0.name), "Us", m);
    for (const fa::PatchField<double>& pf : h_.bf)
        if (pf.kind == fa::BcKind::InletOutlet)
            io::refuse(kFilm, "field h: inletOutlet patches (no flux named phi in liquidFilmFoam)");
    for (const fa::PatchField<fa::P3>& pf : Us_.bf)
        if (pf.kind == fa::BcKind::InletOutlet)
            io::refuse(kFilm, "field Us: inletOutlet patches (no flux named phi in liquidFilmFoam)");
    if (!fa::readEdgeScalarField(case_.dataDir(), areaTime(case_, t0.name), "phis", m, phis_)) {
        const fa::EdgeField<fa::P3> Ue = fa::interpolate(Us_);
        phis_.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) phis_[e] = fa::dot(Ue[e], m.Le[e]);
    }
    if (!fa::readEdgeScalarField(case_.dataDir(), areaTime(case_, t0.name), "phi2s", m, phi2s_)) {
        fa::AreaField<fa::P3> hU(m, "(h*Us)", Us_.dims, fa::P3{0, 0, 0});
        for (std::size_t i = 0; i < hU.internal.size(); ++i) hU.internal[i] = h_.internal[i] * Us_.internal[i];
        for (std::size_t p = 0; p < hU.bf.size(); ++p)
            for (std::size_t i = 0; i < hU.bf[p].value.size(); ++i)
                hU.bf[p].value[i] = h_.bf[p].value[i] * Us_.bf[p].value[i];
        const fa::EdgeField<fa::P3> Ue = fa::interpolate(hU);
        phi2s_.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) phi2s_[e] = fa::dot(Ue[e], m.Le[e]);
    }
    // Gs = g - Ns (Ns & g), Gn = mag(g - Gs); the boundary normals are the
    // edge normals.
    Gs_.resize(static_cast<std::size_t>(m.nFaces()));
    Gn_ = calculated(m, "Gn", dimsOf({0, 1, -2}));
    for (std::size_t i = 0; i < Gs_.size(); ++i) {
        const fa::P3& n = m.Nf[i];
        Gs_[i] = g_ - n * fa::dot(n, g_);
        Gn_.internal[i] = fa::mag(g_ - Gs_[i]);
    }
    // (Processor patches of faceAreaNormals hold the neighbours' normals.)
    for (std::size_t p = 0; p < Gn_.bf.size(); ++p)
        for (std::size_t i = 0; i < Gn_.bf[p].value.size(); ++i) {
            const std::size_t e = Gn_.edgeOf(p, i);
            const fa::P3& n = Gn_.coupled(p) ? m.nbrNf[e] : m.Ne[e];
            const fa::P3 gs = g_ - n * fa::dot(n, g_);
            Gn_.bf[p].value[i] = fa::mag(g_ - gs);
        }
    ps_ = calculated(m, "ps", dimsOf({1, -1, -2}));
    computePs(false);
    {
        const fa::P3 gHat = g_ / fa::mag(g_);
        double vmin = 1e300, vmax = -1e300;
        for (std::size_t i = 0; i < m.Nf.size(); ++i) {
            const double v = fa::dot(m.Nf[i], gHat);
            vmin = std::min(vmin, v);
            vmax = std::max(vmax, v);
        }
        vmin = fa::reduceMin(vmin);
        vmax = fa::reduceMax(vmax);
        log_ << "View factor: min = min((faceAreaNormals&(g|mag(g)))) [0 0 0 0 0 0 0] " << num(vmin, precision_)
             << " max = max((faceAreaNormals&(g|mag(g)))) [0 0 0 0 0 0 0] " << num(vmax, precision_) << "\n";
    }
    manning_ = fa::readAreaField<double>(case_.dataDir(), areaTime(case_, t0.name), "manningField", m);
    // aMesh.setFluxRequired("h"): hEqn.flux() is allowed.

    // createTimeControls.H
    adjustTimeStep_ = control.dict.getOrDefault<bool>("adjustTimeStep", false);
    maxCo_ = control.dict.getOrDefault<double>("maxCo", 1.0);
    maxDeltaT_ = control.dict.getOrDefault<double>("maxDeltaT", 1e300);
}

void LiquidFilmSolver::readSchemes() {
    const fa::FaMesh& m = *mesh_;
    for (const char* t : {"ddt(h,Us)", "ddt(h)"}) {
        const std::string d = fa::faScheme(faSchemes_, "ddtSchemes", t);
        if (d != "Euler") io::refuse(kFilm, std::string("faSchemes ") + t + " " + d + " (Euler only)");
    }
    divH_ = fa::parseConvectionScheme(fa::faScheme(faSchemes_, "divSchemes", "div(phis,h)"), "div(phis,h)", kFilm);
    divUs_ = fa::parseConvectionScheme(fa::faScheme(faSchemes_, "divSchemes", "div(phi2s,Us)"), "div(phi2s,Us)", kFilm);
    const std::string lap = fa::faScheme(faSchemes_, "laplacianSchemes", "laplacian(h)");
    if (lap == "Gauss linear corrected")
        laplacianCorrected_ = true;
    else if (lap == "Gauss linear uncorrected")
        laplacianCorrected_ = false;
    else
        io::refuse(kFilm, "faSchemes laplacian(h) " + lap + " (Gauss linear corrected/uncorrected only)");
    lnGradPshCorrected_ = lnGradCorrected(faSchemes_, "lnGrad((ps*h))");
    lnGradHCorrected_ = lnGradCorrected(faSchemes_, "lnGrad(h)");
    // Gradients (fac::grad, NVD limiters, lnGrad corrections) and edge
    // interpolation: Gauss linear and linear only.
    requireAll(faSchemes_, "gradSchemes", "Gauss linear");
    requireAll(faSchemes_, "interpolationSchemes", "linear");
    (void)m;
}

void LiquidFilmSolver::computePs(bool correct) {
    // ps = rhol*Gn*h - sigma*fac::laplacian(h) (the laplacian's boundary is
    // zeroGradient); correctBoundaryConditions only inside the loop.
    const fa::FaMesh& m = *mesh_;
    const std::vector<double> lap = fa::facLaplacian(h_, laplacianCorrected_);
    // The laplacian's processor patches hold the neighbours' values.
    const std::vector<double> lapN = m.neighbourValues(lap);
    for (std::size_t i = 0; i < ps_.internal.size(); ++i)
        ps_.internal[i] = rhol_ * Gn_.internal[i] * h_.internal[i] - sigma_ * lap[i];
    for (std::size_t p = 0; p < ps_.bf.size(); ++p)
        for (std::size_t i = 0; i < ps_.bf[p].value.size(); ++i) {
            const std::size_t e = ps_.edgeOf(p, i);
            ps_.bf[p].value[i] = rhol_ * Gn_.bf[p].value[i] * h_.bf[p].value[i] -
                                 sigma_ * (ps_.coupled(p) ? lapN[e] : lap[static_cast<std::size_t>(m.owner[e])]);
        }
    if (correct) ps_.evaluate();
}

fa::AreaField<double> LiquidFilmSolver::psTimesH() const {
    fa::AreaField<double> r = calculated(*mesh_, "(ps*h)", dimsOf({1, 0, -2}));
    for (std::size_t i = 0; i < r.internal.size(); ++i) r.internal[i] = ps_.internal[i] * h_.internal[i];
    for (std::size_t p = 0; p < r.bf.size(); ++p)
        for (std::size_t i = 0; i < r.bf[p].value.size(); ++i)
            r.bf[p].value[i] = ps_.bf[p].value[i] * h_.bf[p].value[i];
    return r;
}

void LiquidFilmSolver::write() {
    const fa::FaMesh& m = *mesh_;
    const io::FieldData h = fa::areaFieldData(h_);
    const io::FieldData us = fa::areaFieldData(Us_);
    const io::FieldData mf = fa::areaFieldData(manning_);
    const io::FieldData ps = fa::areaFieldData(ps_);
    const io::FieldData phis = fa::edgeFieldData(m, "phis", dimsOf({0, 2, -1}), phis_);
    const io::FieldData phi2s = fa::edgeFieldData(m, "phi2s", dimsOf({0, 3, -1}), phi2s_);
    const io::FieldData H = fa::volFieldFromArea(*polyMesh_, m, "H", dimsOf({0, 1}), h_.internal);
    const io::FieldData U = fa::volFieldFromArea(*polyMesh_, m, "U", dimsOf({0, 1, -1}), Us_.internal);
    std::vector<const io::FieldData*> vol{&H, &U};
    writeAreaFields(case_, time_->timeName(), vol, {&h, &us, &mf, &phis, &phi2s, &ps}, precision_);
    case_.writeTime(time_->value(), vol, time_->timeIndex(), time_->deltaT());
}

int LiquidFilmSolver::run() {
    log_ << "\nStarting time loop\n\n";
    const fa::FaMesh& m = *mesh_;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    const std::size_t ne = static_cast<std::size_t>(m.nEdges());
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    const linalg::SolverControls usControls = fa::faSolverControls(faSolution_, "Us");
    const linalg::SolverControls hControls = fa::faSolverControls(faSolution_, "h");
    const double alphaUs = equationRelaxation(faSolution_, "Us");
    const double alphaH = equationRelaxation(faSolution_, "h");
    frictionFactor_.assign(nf, 0.01);
    std::vector<double>& frictionFactor = frictionFactor_;
    bool scanned = false;
    while (time_->running()) {
        const int nIter = loopIterations(faSolution_, time_->value(), time_->deltaT());
        // surfaceCourantNo.H (max over boundary edges too, sums internal).
        double coNum = 0, meanCoNum = 0, velMag = 0;
        if (ni > 0 || parallel::active()) {
            double mx = -1e300, sumF = 0, sumL = 0, vm = -1e300;
            for (std::size_t e = 0; e < ne; ++e) {
                const double f = m.deltaCoeffs[e] * std::fabs(phis_[e]);
                const double c = f / m.magLe[e];
                const double v = std::fabs(phis_[e]) / m.magLe[e];
                mx = std::max(mx, c);
                vm = std::max(vm, v);
                if (e < ni) {
                    sumF += f;
                    sumL += m.magLe[e];
                }
            }
            mx = fa::reduceMax(mx);
            vm = fa::reduceMax(vm);
            sumF = fa::reduceSum(sumF);
            sumL = fa::reduceSum(sumL);
            coNum = mx * time_->deltaT();
            meanCoNum = (sumF / sumL) * time_->deltaT();
            velMag = vm;
        }
        log_ << "Courant Number mean: " << num(meanCoNum, precision_) << " max: " << num(coNum, precision_)
             << " velocity magnitude: " << num(velMag, precision_) << "\n";
        // capillaryCourantNo.H
        {
            double mx = -1e300;
            for (std::size_t e = 0; e < ne; ++e) {
                const double dc = m.deltaCoeffs[e];
                const double v = std::sqrt(2 * M_PI * sigma_ * (dc * dc) * dc / rhol_);
                mx = std::max(mx, v);
            }
            mx = fa::reduceMax(mx);
            log_ << "Max Capillary Courant Number = " << num(mx * time_->deltaT(), precision_) << "\n\n";
        }
        // setDeltaT.H
        if (adjustTimeStep_) {
            const double maxDeltaTFact = maxCo_ / (coNum + fa::kSmall);
            const double deltaTFact = std::min(std::min(maxDeltaTFact, 1.0 + 0.1 * maxDeltaTFact), 1.2);
            time_->setDeltaT(std::min(deltaTFact * time_->deltaT(), maxDeltaT_));
            log_ << "deltaT = " << num(time_->deltaT(), precision_) << "\n";
        }
        time_->increment();
        log_ << "Time = " << time_->timeName() << "\n\n";
        h_.oldInternal = h_.internal;
        Us_.oldInternal = Us_.internal;
        const double dt = time_->deltaT();
        for (int iter = 0; iter < nIter; ++iter) {
            solvedOnce_ = true;
            {
                const fa::EdgeField<double> he = fa::interpolate(h_);
                for (std::size_t e = 0; e < ne; ++e) phi2s_[e] = he[e] * phis_[e];
            }
            // calcFrictionFactor.H
            for (std::size_t i = 0; i < nf; ++i) {
                const double n = manning_.internal[i];
                frictionFactor[i] = std::fabs(2 * 9.81 * (n * n) / std::cbrt(std::fabs(h_.internal[i]) + 1e-7));
            }
            // UsEqn: ddt(h,Us) + div(phi2s,Us) + Sp(0.0125 ff |Us|, Us) == Gs h
            // (Sd = 0: its Sp term adds nothing).
            fa::FaMatrix<fa::P3> UsEqn = fa::famDdtEuler(h_.internal, h_.oldInternal, Us_, dt);
            UsEqn += fa::famDiv(phi2s_, Us_, fa::convectionWeights(divUs_, phi2s_, Us_));
            {
                std::vector<double> sp(nf);
                for (std::size_t i = 0; i < nf; ++i) sp[i] = 0.0125 * frictionFactor[i] * fa::mag(Us_.internal[i]);
                UsEqn.addSp(sp);
                std::vector<fa::P3> su(nf);
                for (std::size_t i = 0; i < nf; ++i) su[i] = Gs_[i] * h_.internal[i];
                UsEqn.addEqSu(su);
            }
            UsEqn.relax(alphaUs);
            {
                const std::vector<fa::P3> g1 = fa::facGrad(psTimesH());
                const std::vector<fa::P3> g2 = fa::facGrad(h_);
                std::vector<fa::P3> rhs(nf);
                for (std::size_t i = 0; i < nf; ++i)
                    rhs[i] = (-1.0 * g1[i]) / rhol_ + (ps_.internal[i] * g2[i]) / rhol_;
                fa::FaMatrix<fa::P3> eqn = UsEqn;
                eqn.addEqSu(rhs);
                for (const linalg::SolverPerformance& p : eqn.solve(usControls)) log_ << p.str(precision_) << "\n";
            }
            const std::vector<double> UsA = UsEqn.A();
            {
                const std::vector<fa::P3> H = UsEqn.H();
                for (std::size_t i = 0; i < nf; ++i) Us_.internal[i] = H[i] / UsA[i];
                Us_.evaluate();
            }
            // rAUs = 1/(rhol UsA) and ps/(rhol UsA), zeroGradient UsA on the
            // boundary.
            fa::AreaField<double> rA = calculated(m, "rA", dimsOf({}));
            fa::AreaField<double> psRA = calculated(m, "psRA", dimsOf({}));
            for (std::size_t i = 0; i < nf; ++i) {
                rA.internal[i] = 1.0 / (rhol_ * UsA[i]);
                psRA.internal[i] = ps_.internal[i] / (rhol_ * UsA[i]);
            }
            const std::vector<double> UsAN = m.neighbourValues(UsA);
            for (std::size_t p = 0; p < rA.bf.size(); ++p)
                for (std::size_t i = 0; i < rA.bf[p].value.size(); ++i) {
                    const double a = rA.coupled(p) ? UsAN[rA.edgeOf(p, i)] : UsA[rA.edgeFace(p, i)];
                    rA.bf[p].value[i] = 1.0 / (rhol_ * a);
                    psRA.bf[p].value[i] = ps_.bf[p].value[i] / (rhol_ * a);
                }
            {
                const fa::EdgeField<fa::P3> Ue = fa::interpolate(Us_);
                const fa::EdgeField<double> irA = fa::interpolate(rA);
                const fa::EdgeField<double> ipsRA = fa::interpolate(psRA);
                const fa::EdgeField<double> lg1 = fa::lnGrad(psTimesH(), lnGradPshCorrected_);
                const fa::EdgeField<double> lg2 = fa::lnGrad(h_, lnGradHCorrected_);
                for (std::size_t e = 0; e < ne; ++e)
                    phis_[e] =
                        (fa::dot(Ue[e], m.Le[e]) - irA[e] * lg1[e] * m.magLe[e]) + ipsRA[e] * lg2[e] * m.magLe[e];
            }
            // hEqn: ddt(h) + div(phis,h) == Sm - Sp(Sd/(h+SMALL), h), Sm = Sd = 0.
            fa::FaMatrix<double> hEqn = fa::famDdtEuler(h_, dt);
            hEqn += fa::famDiv(phis_, h_, fa::convectionWeights(divH_, phis_, h_));
            hEqn.relax(alphaH);
            for (const linalg::SolverPerformance& p : hEqn.solve(hControls)) log_ << p.str(precision_) << "\n";
            phi2s_ = hEqn.flux();
            // Bound h from below by h0 (internal values only: the boundary
            // keeps the values of the solve).
            {
                fa::AreaField<double> hMax = calculated(m, "max(h,h0)", h_.dims);
                for (std::size_t i = 0; i < nf; ++i) hMax.internal[i] = std::max(h_.internal[i], h0_);
                for (std::size_t p = 0; p < hMax.bf.size(); ++p)
                    for (std::size_t i = 0; i < hMax.bf[p].value.size(); ++i)
                        hMax.bf[p].value[i] = std::max(h_.bf[p].value[i], h0_);
                const std::vector<double> av = fa::facAverage(hMax);
                for (std::size_t i = 0; i < nf; ++i)
                    h_.internal[i] = std::max(std::max(h_.internal[i], av[i] * fa::pos(h0_ - h_.internal[i])), h0_);
            }
            computePs(true);
            {
                const std::vector<fa::P3> g1 = fa::facGrad(psTimesH());
                const std::vector<fa::P3> g2 = fa::facGrad(h_);
                for (std::size_t i = 0; i < nf; ++i) {
                    const double a = 1.0 / (rhol_ * UsA[i]);
                    const double b = ps_.internal[i] / (rhol_ * UsA[i]);
                    Us_.internal[i] = Us_.internal[i] - (a * g1[i] - b * g2[i]);
                }
                Us_.evaluate();
            }
        }
        if (time_->writeTime()) write();
        reportNotices(log_, scanned);
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuNow() - cpu0_, 0);
        log_ << buf;
        runFunctionObjects();
    }
    log_ << "End\n\n";
    io::notices().printSummary(log_);
    return 0;
}

// The area fields liquidFilmFoam registers, under OpenFOAM's names (the
// unnamed ones are named by their expressions).
void LiquidFilmSolver::runFunctionObjects() {
    if (functions_->empty()) return;
    const fa::FaMesh& m = *mesh_;
    functionObjects::AreaFunctionObjects::Step st{time_->value(),    time_->deltaT(),    startTime_,
                                                  time_->timeName(), time_->timeIndex(), time_->writeTime()};
    st.edgeFields = {{"phis", &phis_}, {"phi2s", &phi2s_}};
    functions_->afterStep(m, st,
                          [&]() {
                              const std::size_t nf = m.Nf.size();
                              const fa::P3 gHat = g_ / fa::mag(g_);
                              std::vector<double> view(nf);
                              for (std::size_t i = 0; i < nf; ++i) view[i] = fa::dot(m.Nf[i], gHat);
                              std::vector<functionObjects::AreaFieldValues> f{
                                  scalarValues("(faceAreaNormals&(g|mag(g)))", view),
                                  scalarValues("Sd", std::vector<double>(nf, 0.0)),
                                  scalarValues("Sm", std::vector<double>(nf, 0.0)),
                                  scalarValues("frictionFactor", frictionFactor_),
                                  scalarValues("h", h_.internal),
                                  scalarValues("mag((g-(g-(faceAreaNormals*(faceAreaNormals&g)))))", Gn_.internal),
                                  scalarValues("manningField", manning_.internal),
                                  scalarValues("ps", ps_.internal),
                                  vectorValues("(g-(faceAreaNormals*(faceAreaNormals&g)))", Gs_),
                                  vectorValues("Sg", std::vector<fa::P3>(nf, fa::P3{0, 0, 0})),
                                  vectorValues("Us", Us_.internal),
                                  vectorValues("centres", m.Cf),
                                  vectorValues("faceAreaNormals", m.Nf)};
                              if (solvedOnce_) {
                                  f.push_back(scalarValues("h_0", h_.oldInternal));
                                  f.push_back(vectorValues("Us_0", Us_.oldInternal));
                              }
                              return f;
                          },
                          {"phis", "phi2s", "H", "U"});
}

void LiquidFilmSolver::postProcess(const std::vector<std::string>&) { io::refuse(kFilm, "-postProcess"); }

}  // namespace vela::solvers
