// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// More OpenFOAM v1912 single-equation solvers: laplacianFoam (basic) and
// financialFoam (financial).
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/basic.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// Component `d` of a vector field (internal and boundary) into `out`.
void component(const fv::volVectorField& v, int d, fv::volScalarField& out) {
    const auto take = [d](const std::vector<Vec3>& a) {
        std::vector<scalar> r(a.size());
        for (size_t i = 0; i < a.size(); ++i) r[i] = d == 0 ? a[i].x : d == 1 ? a[i].y : a[i].z;
        return r;
    };
    out.internal().assign(take(v.internalToHost()));
    out.boundary().assign(take(v.boundaryToHost()));
}

// s * v on cells and boundary faces.
void scaleVector(const fv::volScalarField& s, const fv::volVectorField& v, fv::volVectorField& out) {
    const auto si = s.internalToHost(), sb = s.boundaryToHost();
    auto vi = v.internalToHost(), vb = v.boundaryToHost();
    for (size_t i = 0; i < vi.size(); ++i) vi[i] = si[i] * vi[i];
    for (size_t i = 0; i < vb.size(); ++i) vb[i] = sb[i] * vb[i];
    out.internal().assign(vi);
    out.boundary().assign(vb);
}

io::DimensionSet operator+(io::DimensionSet a, const io::DimensionSet& b) {
    for (size_t i = 0; i < a.exponents.size(); ++i) a.exponents[i] += b.exponents[i];
    return a;
}

io::DimensionSet dims(double m, double l, double t, double T = 0) {
    io::DimensionSet d = dimensions(m, l, t);
    d.exponents[3] = T;
    return d;
}

// financialFoam fields from the cell and face centres: V = max(x - strike,
// 0), DV = sigma^2 x^2 / 2 (cells and boundary faces) and phi = (sigma^2 -
// r) (Cf & Sf).
void financialInit(const fv::FvView v, label nCells, label nFaces, scalar strike, scalar s2, scalar r, scalar* Vi,
                   scalar* Vb, scalar* DVi, scalar* DVb, scalar* phi) {
    const label nIn = v.m.nInternalFaces;
    parallel_for(
        nCells, VELA_LAMBDA(label c) {
            const scalar x = v.m.C[c].x;
            Vi[c] = maxS(x - strike, scalar(0));
            DVi[c] = scalar(0.5) * s2 * (x * x);
        });
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            phi[f] = (s2 - r) * dot(v.m.Cf[f], v.m.Sf[f]);
            if (f >= nIn) {
                const scalar x = v.m.Cf[f].x;
                Vb[f - nIn] = maxS(x - strike, scalar(0));
                DVb[f - nIn] = scalar(0.5) * s2 * (x * x);
            }
        });
}

// Cell-centre x coordinates.
void cellX(const fv::FvView v, label n, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label c) { x[c] = v.m.C[c].x; });
}

}  // namespace

// ============================================================ laplacianFoam

LaplacianSolver::LaplacianSolver(const std::string& caseDir, std::ostream& log)
    : LaplacianSolver(caseDir, log, [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {}

LaplacianSolver::LaplacianSolver(const std::string& caseDir, std::ostream& log, Setup setup)
    : IncompressibleSolver(caseDir, log, "SIMPLE", std::move(setup)) {
    const fv::FvContext& ctx = *ctx_;
    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
    ctx_->registry().add(*T_);

    log_ << "Reading diffusivity DT\n\n";
    if (case_.hasField("DT", startTimeName_)) {
        DTdata_ = case_.readField("DT", startTimeName_);
        DT_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, DTdata_));
        DTfromFile_ = true;
    } else {
        // OpenFOAM 13's legacy laplacianFoam reads DT from physicalProperties.
        std::string file = case_.constantDir() + "/transportProperties";
        if (!io::fileExists(file) && io::fileExists(case_.constantDir() + "/physicalProperties"))
            file = case_.constantDir() + "/physicalProperties";
        if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
        io::ParseOptions po;
        po.caseDir = caseDir;
        static thread_local io::Dictionary tp;
        tp = io::readDictionary(file, po);
        io::notices().watch(tp, file, {});
        const scalar DT = fv::options_detail::readDimensionedScalar(tp, "DT");
        // OpenFOAM's laplacianFoam family reads DT only; tutorials keep
        // incompressible leftovers (transportModel, nu, model coefficients)
        // it ignores too.
        std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& d) {
            for (const io::Entry* e : d.entries()) {
                e->markUsed();
                if (e->isDict()) markAll(e->dict());
            }
        };
        markAll(tp);
        DT_ = std::make_unique<fv::volScalarField>(ctx, "DT", DT, "calculated");
    }
    ctx_->registry().add(*DT_);
    reportNotices(false);
}

const io::Dictionary& LaplacianSolver::dict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict("SIMPLE");
    return d ? *d : empty;
}

const fv::volScalarField* LaplacianSolver::findExtraScalarField(const std::string& name) const {
    if (name == T_->name()) return T_.get();
    if (name == DT_->name()) return DT_.get();
    return nullptr;
}

void LaplacianSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*T_, Tdata_));
    data.push_back(DTfromFile_ ? toFieldData(*DT_, DTdata_) : toFieldData(*DT_, dimensions(0, 2, -1)));
    if (!writeDerived_) return;
    writeGradT(data, true);
}

void LaplacianSolver::writeGradT(std::vector<io::FieldData>& data, bool flux) const {
    // write.H: the components of grad(T) and DT*grad(T), calculated patches.
    const io::DimensionSet dT = Tdata_.dimensions;
    const auto g = fv::fvc::grad(*T_, schemes_.grad("grad(" + T_->name() + ")"));
    const char* names[3] = {"gradTx", "gradTy", "gradTz"};
    for (int d = 0; d < 3; ++d) {
        fv::volScalarField c(*ctx_, names[d], scalar(0), "calculated");
        component(g, d, c);
        data.push_back(toFieldData(c, dT + dims(0, -1, 0)));
    }
    if (!flux) return;
    fv::volVectorField DTgradT(*ctx_, "flux", Vec3{}, "calculated");
    scaleVector(*DT_, g, DTgradT);
    data.push_back(toFieldData(DTgradT, dT + dims(0, 1, -1)));
}

void LaplacianSolver::reloadExtraFields(const std::string& t) {
    const auto f = makeVolField<scalar>(*ctx_, case_.readField(T_->name(), t));
    T_->internal().assign(f.internalToHost());
    T_->boundary().assign(f.boundaryToHost());
}

void LaplacianSolver::iterate() {
    clearSolverRecords();
    T_->storeOldTime();
    solveT();
}

void LaplacianSolver::solveT() {
    fv::volScalarField& T = *T_;
    const label nNonOrth = dict().getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const std::string n = T.name();
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    for (label corr = 0; corr <= nNonOrth; ++corr) {
        // fvm::ddt(T) - fvm::laplacian(DT, T) == fvOptions(T)
        fv::fvScalarMatrix M = fv::fvm::ddt(T, time_->deltaT(), schemes_.ddt("ddt(" + n + ")"), time_->deltaT0());
        M -= fv::fvm::laplacian(*DT_, T, schemes_.laplacian("laplacian(" + DT_->name() + "," + n + ")"), gs);
        fvOptions_->addSup(M);
        fvOptions_->constrain(M);
        logSolve(M.solve(linearSolver(n)));
        fvOptions_->correct(T);
        afterTSolve(M);
    }
    profileMark("laplacian");
}

bool LaplacianSolver::converged() const {
    const io::Dictionary* rc = dict().findDict("residualControl");
    if (!rc || residuals_.empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& [field, res] : residuals_) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        checked = true;
        achieved = achieved && res < rc->get<scalar>(field);
    }
    return checked && achieved;
}

int LaplacianSolver::run() {
    log_ << "\nCalculating temperature distribution\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        iterate();
        ++nIterations_;
        if (time_->writeTime()) {
            writeDerived_ = true;
            writeFields();
            writeDerived_ = false;
        }
        logExecutionTime();
        // simpleControl ends the run on the next loop() call once the
        // residuals pass: it writes T and DT (not the write.H fields).
        const bool done = converged();
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFields();
        }
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime() && !done) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ============================================================ financialFoam

FinancialSolver::FinancialSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "financial", [] {
          Setup s;
          s.passive = true;
          s.readU = false;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    log_ << "Reading financial properties\n\n";
    const std::string file = case_.constantDir() + "/financialProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary fp;
    fp = io::readDictionary(file, po);
    io::notices().watch(fp, file, {});
    const std::string gf = case_.control().dict.getOrDefault<std::string>("graphFormat", "raw");
    if (gf != "raw") io::refuse("graphFormat", "financialFoam graphs in format " + gf + " (only raw is implemented)");
    strike_ = fv::options_detail::readDimensionedScalar(fp, "strike");
    r_ = fv::options_detail::readDimensionedScalar(fp, "r");
    sigma_ = fv::options_detail::readDimensionedScalar(fp, "sigma");
    const scalar s2 = sigma_ * sigma_;

    log_ << "\nReading field V\n";
    Vdata_ = case_.readField("V", startTimeName_);
    V_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Vdata_));
    DV_ = std::make_unique<fv::volScalarField>(ctx, "DV", scalar(0), "calculated");
    phiV_ = std::make_unique<fv::surfaceScalarField>(ctx, "phi");
    // V == max(P.x - strike, 0) forces the values on every patch.
    financialInit(ctx.view(), ctx.nCells(), ctx.nFaces(), strike_, s2, r_, V_->internal().data(), V_->boundary().data(),
                  DV_->internal().data(), DV_->boundary().data(), phiV_->values().data());
    delta_ = std::make_unique<fv::volScalarField>(ctx, "delta", scalar(0), "calculated");
    component(fv::fvc::grad(*V_, schemes_.grad("grad(" + V_->name() + ")")), 0, *delta_);
    ctx_->registry().add(*V_);
    ctx_->registry().add(*delta_);
    reportNotices(false);
}

const fv::volScalarField* FinancialSolver::findExtraScalarField(const std::string& name) const {
    if (name == V_->name()) return V_.get();
    if (name == delta_->name()) return delta_.get();
    return nullptr;
}

void FinancialSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*V_, Vdata_));
    data.push_back(toFieldData(*delta_, Vdata_.dimensions + dims(0, -1, 0)));
}

void FinancialSolver::writeGraphs() const {
    Array<scalar> xs(ctx_->nCells());
    cellX(ctx_->view(), ctx_->nCells(), xs.data());
    const std::vector<scalar> x = xs.toHost();
    if (io::foundationDialect()) {
        // OpenFOAM 13/14: one raw set file postProcessing/financialFoam/
        // <time>/financialFoam.xy, columns x V delta, each right-aligned in
        // writePrecision + 7 characters (the header's first after "# ").
        const std::string dir = case_.dataDir() + "/postProcessing/financialFoam/" + time_->timeName();
        std::filesystem::create_directories(dir);
        const int P = case_.control().writePrecision;
        const int cw = P + 7;
        std::ofstream os(dir + "/financialFoam.xy");
        os << "# " << std::setw(cw - 2) << "x" << ' ' << std::setw(cw) << "V" << ' ' << std::setw(cw) << "delta"
           << "\n";
        const std::vector<scalar> v = V_->internalToHost(), d = delta_->internalToHost();
        os << std::setprecision(P);
        for (size_t i = 0; i < x.size(); ++i)
            os << std::setw(cw) << x[i] << ' ' << std::setw(cw) << v[i] << ' ' << std::setw(cw) << d[i] << '\n';
        if (!os) throw std::runtime_error("cannot write " + dir + "/financialFoam.xy");
        return;
    }
    // writeCellGraph: <time path>/graphs/<time>/<name>.xy, raw format (x and
    // the cell value, setw(10), at the controlDict writePrecision).
    const std::string dir = case_.dataDir() + "/graphs/" + time_->timeName();
    std::filesystem::create_directories(dir);
    for (const fv::volScalarField* f : {V_.get(), delta_.get()}) {
        const std::vector<scalar> y = f->internalToHost();
        std::ofstream os(dir + "/" + f->name() + ".xy");
        os << std::setprecision(case_.control().writePrecision);
        for (size_t i = 0; i < x.size(); ++i) os << std::setw(10) << x[i] << ' ' << std::setw(10) << y[i] << '\n';
        if (!os) throw std::runtime_error("cannot write " + dir + "/" + f->name() + ".xy");
    }
}

void FinancialSolver::iterate() {
    clearSolverRecords();
    fv::volScalarField& V = *V_;
    const std::string n = V.name();
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    component(fv::fvc::grad(V, gs), 0, *delta_);
    V.storeOldTime();
    const fv::DivScheme ds = schemes_.div("div(" + phiV_->name() + "," + n + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    const auto divPhi = fv::fvc::div(*phiV_);
    // ddt(V) + div(phi, V) - Sp(div(phi), V) - laplacian(DV, V) == -Sp(r, V)
    fv::fvScalarMatrix M = fv::fvm::ddt(V, time_->deltaT(), schemes_.ddt("ddt(" + n + ")"), time_->deltaT0());
    M += fv::fvm::div(*phiV_, V, ds, dg);
    M -= fv::fvm::Sp(divPhi.internal(), V);
    M -= fv::fvm::laplacian(*DV_, V, schemes_.laplacian("laplacian(" + DV_->name() + "," + n + ")"), gs);
    M += fv::fvm::Sp(r_, V);
    logSolve(M.solve(linearSolver(n)));
    profileMark("financial");
}

int FinancialSolver::run() {
    log_ << "\nCalculating value(price of comodities)\n";
    log_ << "Starting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        // financialFoam prints no "Time =" line.
        mem::orderFreeBlocks();
        iterate();
        ++nIterations_;
        if (time_->writeTime()) {
            writeFields();
            writeGraphs();
        }
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
