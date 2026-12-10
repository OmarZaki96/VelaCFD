// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/finite_area.hpp"

#include <cmath>
#include <cstdio>
#include <ctime>
#include <ostream>
#include <stdexcept>

#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::solvers {

using namespace vela::fa;  // P3 operators

namespace {

double cpuNow() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

std::string num(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

io::DimensionSet dimsOf(std::initializer_list<double> e) {
    io::DimensionSet d;
    std::size_t i = 0;
    for (double x : e) d.exponents[i++] = x;
    return d;
}

void refuseFunctions(const io::ControlDict& control, const char* app) {
    if (const io::Entry* e = control.dict.findEntry("functions"); e && e->isDict() && !e->dict().empty())
        io::refuse(app, "function objects (controlDict functions) in finiteArea solvers");
}

io::Dictionary readSystemDict(const io::Case& c, const char* name) {
    const std::string path = c.dir() + "/system/" + name;
    io::Dictionary d = io::readDictionary(path, c.parseOptions());
    io::notices().watch(d, path);
    return d;
}

}  // namespace

SurfactantSolver::SurfactantSolver(const std::string& caseDir, std::ostream& log, bool sphere)
    : log_(log), case_(caseDir), sphere_(sphere) {
    cpu0_ = cpuNow();
    const char* app = sphere ? "sphereSurfactantFoam" : "surfactantFoam";
    const io::ControlDict& control = case_.control();
    precision_ = control.writePrecision;
    refuseFunctions(control, app);
    const io::TimeDir t0 = io::startTimeDir(case_.dataDir(), control);
    log_ << "Create time\n\n";
    time_ = std::make_unique<RunTime>(control, t0.value, 0);
    log_ << "Create mesh for time = " << t0.name << "\n\n";
    polyMesh_ = &case_.readMesh(false);
    mesh_ = std::make_unique<fa::FaMesh>(fa::FaMesh::read(case_.dataDir()));
    const fa::FaMesh& m = *mesh_;
    faSchemes_ = readSystemDict(case_, "faSchemes");
    faSolution_ = readSystemDict(case_, "faSolution");

    // createFaFields.H
    log_ << "Reading field Cs\n";
    fa::EdgeLookup lookup = [this](const std::string& n) -> const std::vector<double>* {
        return n == "phis" ? &phis_ : nullptr;
    };
    Cs_ = fa::readAreaField<double>(case_.dataDir(), t0.name, "Cs", m, lookup);
    if (sphere_) {
        if (m.nBoundaryEdges() > 0)
            io::refuse(app, "an area mesh with boundary edges (the tutorial's sphere is closed)");
        // Cs = Cs0*(1 + x/|R|), Ds = 1, Us from the potential flow round a sphere.
        for (std::size_t i = 0; i < Cs_.internal.size(); ++i) {
            const fa::P3& R = m.Cf[i];
            Cs_.internal[i] = 1.0 * (1.0 + R[0] / fa::mag(R));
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
    } else {
        log_ << "Reading transportProperties\n\n";
        const std::string tpPath = case_.constantDir() + "/transportProperties";
        const io::Dictionary tp = io::readDictionary(tpPath, case_.parseOptions());
        io::notices().watch(tp, tpPath);
        log_ << "Reading diffusivity D\n\n";
        Ds_ = fa::readDimensionedDouble(tp, "Ds");
        Us_ = fa::readAreaField<fa::P3>(case_.dataDir(), t0.name, "Us", m);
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
    if (lap != "Gauss linear corrected") io::refuse(app, "faSchemes laplacian(Ds,Cs) " + lap + " (Gauss linear corrected only)");
    if (!m.orthogonal()) {
        const std::string grad = fa::faScheme(faSchemes_, "gradSchemes", "lnGradCorr(Cs)");
        if (grad != "Gauss linear") io::refuse(app, "faSchemes grad " + grad + " (Gauss linear only)");
    }
    logMass();
}

void SurfactantSolver::logMass() {
    double sum = 0;
    for (std::size_t i = 0; i < Cs_.internal.size(); ++i) sum += Cs_.internal[i] * mesh_->S[i];
    io::DimensionSet d = Cs_.dims;
    d.exponents[1] += 2;
    log_ << "Total mass of surfactant: sum((Cs*S)) " << d.toString() << " " << num(sum, precision_) << "\n";
}

void SurfactantSolver::write() {
    const io::FieldData cs = fa::areaFieldData(Cs_);
    const io::FieldData cvf = fa::volFieldFromArea(*polyMesh_, *mesh_, "Cvf", dimsOf({0, -1}), Cs_.internal);
    const io::FieldData u = fa::volFieldFromArea(*polyMesh_, *mesh_, "U", dimsOf({0, 1, -1}), Us_.internal);
    case_.writeTime(time_->value(), {&cs, &cvf, &u}, time_->timeIndex(), time_->deltaT());
}

int SurfactantSolver::run() {
    log_ << "\nStarting time loop\n\n";
    const fa::FaMesh& m = *mesh_;
    const std::vector<double> gamma(static_cast<std::size_t>(m.nEdges()), Ds_);
    const linalg::SolverControls controls = fa::faSolverControls(faSolution_, "Cs");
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
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuNow() - cpu0_, 0);
        log_ << buf;
    }
    log_ << "End\n\n";
    io::notices().printSummary(log_);
    return 0;
}

void SurfactantSolver::postProcess(const std::vector<std::string>&) {
    io::refuse(sphere_ ? "sphereSurfactantFoam" : "surfactantFoam", "-postProcess");
}

}  // namespace vela::solvers
