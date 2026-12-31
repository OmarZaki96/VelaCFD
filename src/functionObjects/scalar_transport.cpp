// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// scalarTransport: passive scalar carried by the solver's flux.
#include <cctype>
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

// o = a b over n entries (free function for nvcc device lambdas: a
// constructor cannot enclose one).
void productInto(scalar* o, const scalar* a, const scalar* b, label n) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] * b[i]; });
}

// A dimensioned scalar entry as v1912's dimensionedScalar reads it: "1e3",
// "[J/kg/K] 1e3" or "Cp [J/kg/K] 1e3" (the last number after any
// dimensions).
// The transported field joins the field registry (as v1912's objects
// registry), so that models looking a field up by name (Arrhenius
// viscosity's T) find it, unless a solver field has that name.
bool registerTransported(Host& host, const fv::volScalarField& f) {
    fv::FieldRegistry& r = const_cast<fv::FvContext&>(host.context()).registry();
    if (r.scalarField(f.name())) return false;
    r.add(f);
    return true;
}

double dimensionedValue(const io::Dictionary& d, const char* key) {
    const io::TokenList& t = d.lookupStream(key);
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return it->number();
        if (it->isPunct(']')) break;
    }
    return d.get<double>(key);  // reports the error
}

// D = alphaD nu + alphaDt nut on cells and boundary faces (free function for
// nvcc device lambdas).
// D = alphaD nu + alphaDt nut; nuField (generalised-Newtonian) overrides the constant nu.
void effectiveDiffusivity(fv::volScalarField& D, scalar alphaD, scalar nu, scalar alphaDt,
                          const fv::volScalarField* nut, const fv::volScalarField* nuField = nullptr) {
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    const scalar* vi = nuField ? nuField->internal().data() : nullptr;
    const scalar* vb = nuField ? nuField->boundary().data() : nullptr;
    const scalar* ni = nut ? nut->internal().data() : nullptr;
    const scalar* nb = nut ? nut->boundary().data() : nullptr;
    parallel_for(
        D.internal().size(),
        VELA_LAMBDA(label c) { di[c] = alphaD * (vi ? vi[c] : nu) + (ni ? alphaDt * ni[c] : scalar(0)); });
    parallel_for(
        D.boundary().size(),
        VELA_LAMBDA(label b) { db[b] = alphaD * (vb ? vb[b] : nu) + (nb ? alphaDt * nb[b] : scalar(0)); });
}

// Compressible: D = alphaD mu + alphaDt rho nut (OpenFOAM mu() + mut()).
void effectiveDiffusivityRho(fv::volScalarField& D, scalar alphaD, const fv::volScalarField& mu, scalar alphaDt,
                             const fv::volScalarField& rho, const fv::volScalarField* nut) {
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    const scalar* mi = mu.internal().data();
    const scalar* mb = mu.boundary().data();
    const scalar* ri = rho.internal().data();
    const scalar* rb = rho.boundary().data();
    const scalar* ni = nut ? nut->internal().data() : nullptr;
    const scalar* nb = nut ? nut->boundary().data() : nullptr;
    parallel_for(
        D.internal().size(),
        VELA_LAMBDA(label c) { di[c] = alphaD * mi[c] + (ni ? alphaDt * (ri[c] * ni[c]) : scalar(0)); });
    parallel_for(
        D.boundary().size(),
        VELA_LAMBDA(label b) { db[b] = alphaD * mb[b] + (nb ? alphaDt * (rb[b] * nb[b]) : scalar(0)); });
}

// D *= pos(alpha - 0.99) (v1912 pos: > 0), cells and boundary faces.
void diffusiveInPhase(fv::volScalarField& D, const fv::volScalarField& alpha) {
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    const scalar* ai = alpha.internal().data();
    const scalar* ab = alpha.boundary().data();
    parallel_for(
        D.internal().size(), VELA_LAMBDA(label c) { di[c] = ai[c] - scalar(0.99) > 0 ? di[c] : di[c] * scalar(0); });
    parallel_for(
        D.boundary().size(), VELA_LAMBDA(label b) { db[b] = ab[b] - scalar(0.99) > 0 ? db[b] : db[b] * scalar(0); });
}

// alpha*eqn (OpenFOAM volScalarField::Internal * fvMatrix) for a matrix of
// sources only (diagonal and source; the fvOptions of a scalar).
void scaleByCells(fv::fvScalarMatrix& M, const fv::volScalarField& alpha) {
    // The matrix's cells (a decomposed field also holds its ghost cells).
    const label n = static_cast<label>(M.ldu().diag().size());
    const scalar* a = alpha.internal().data();
    scalar* d = M.ldu().diag().data();
    scalar* src = M.source().data();
    parallel_for(
        n, VELA_LAMBDA(label c) {
            d[c] *= a[c];
            src[c] *= a[c];
        });
}

void setZero(fv::volScalarField& s) {
    scalar* si = s.internal().data();
    parallel_for(s.internal().size(), VELA_LAMBDA(label i) { si[i] = 0; });
    s.correctBoundaryConditions();
}

}  // namespace

ScalarTransport::ScalarTransport(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (host.compressible() && !(host.rho() && host.mu()))
        io::refuse("functionObjects", "scalarTransport in this compressible solver: no density or viscosity field");
    fieldName_ = dict.getOrDefault<std::string>("field", "s");
    phiName_ = dict.getOrDefault<std::string>("phi", "phi");
    schemesField_ = dict.getOrDefault<std::string>("schemesField", fieldName_);
    if (const io::Entry* de = dict.findEntry("diffusivity")) {
        // OpenFOAM 13: diffusivity none | constant (D) | viscosity
        // (alphal nu + alphat nut).
        const std::string t = io::toString(de->stream());
        if (t == "none") {
            constantD_ = true;
            D_ = 0;
        } else if (t == "constant") {
            constantD_ = true;
            D_ = dict.get<scalar>("D");
        } else if (t == "viscosity") {
            alphaD_ = dict.get<scalar>("alphal");
            alphaDt_ = dict.get<scalar>("alphat");
        } else {
            io::refuse("functionObjects",
                       dict.path() + ": scalarTransport diffusivity " + t + " (none, constant, viscosity)");
        }
        if (t != "viscosity") {  // the #includeFunc template sets them anyway
            for (const char* k : {"alphal", "alphat"})
                if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
        }
    } else {
        constantD_ = dict.readIfPresent("D", D_);
        dict.readIfPresent("alphaD", alphaD_);
        dict.readIfPresent("alphaDt", alphaDt_);
    }
    nCorr_ = dict.getOrDefault<label>("nCorr", 0);
    // OpenFOAM 13/14 solve the scalar with MULES when its solver settings
    // have nSubCycles (MULESCorr, applyPrevCorr); Vela solves the implicit
    // equation only.
    if (io::foundationDialect()) {
        bool mules = false;
        try {
            mules = io::solverDict(host.caseRef().fvSolution(), fieldName_).found("nSubCycles");
        } catch (const io::ParseError&) {  // no settings: the solve reports it
        }
        if (mules)
            io::refuse("functionObjects", dict.path() + ": scalarTransport solved with MULES (solvers/" + fieldName_ +
                                              "/nSubCycles) is not supported yet");
    }
    // v2206 made the field NO_WRITE and writes it from the object's own
    // write(); v2412 added the corrector `tolerance`.
    v2412Write_ = io::esiSince(2206);
    v2412Tolerance_ = io::esiSince(2412);
    if (v2412Tolerance_) dict.readIfPresent("tolerance", tol_);
    if (phiName_ != host.phi().name()) {
        throw std::runtime_error("function object " + name_ + ": no flux field " + phiName_);
    }
    (void)dict.getOrDefault<std::string>("rho", "rho");  // the density of a mass flux (looked up by name)
    if (dict.getOrDefault<std::string>("nut", "none") != "none")
        io::refuse("functionObjects", dict.path() + ": scalarTransport with a nut field for the diffusivity");
    phaseName_ = dict.getOrDefault<std::string>("phase", "none");
    phasePhiName_ = dict.getOrDefault<std::string>("phasePhiCompressed", "alphaPhiUn");
    const bool bounded01 = dict.getOrDefault<bool>("bounded01", true);
    if (phaseName_ != "none") {
        // v1912: ddt(s) + div(phasePhiCompressed, s) - laplacian(D pos(alpha
        // - 0.99), s) == alpha fvOptions(s), with the flux interFoam
        // registers as alphaPhiUn and never sets (zero).
        if (host.compressible() || !host.mixtureNu())
            io::refuse("functionObjects", dict.path() +
                                              ": scalarTransport with phase in this solver (interFoam is "
                                              "supported)");
        if (!host.zeroFluxField(phasePhiName_))
            io::refuse("functionObjects", dict.path() + ": scalarTransport phasePhiCompressed " + phasePhiName_ +
                                              " (interFoam's alphaPhiUn is supported)");
        if (!host.findScalarField(phaseName_))
            throw std::runtime_error("function object " + name_ + ": no phase fraction field " + phaseName_);
        if (bounded01)
            io::refuse("functionObjects", dict.path() +
                                              ": scalarTransport with phase and bounded01 (MULES "
                                              "bounding of the scalar); set bounded01 false");
    }
    // An empty fvOptions dictionary (windshieldCondensation) adds nothing.
    if (const io::Entry* fe = dict.findEntry("fvOptions"); fe && fe->isDict() && fe->dict().entries().empty()) {
        fe->markUsed();
    } else if (fe && fe->isDict()) {
        if (!host.optionsHost())
            io::refuse("scalarTransportFvOptions",
                       "functions/" + name_ + ": fvOptions sources of scalarTransport in this solver");
        fe->markUsed();
        fvOptions_ = std::make_unique<fv::FvOptions>(*host.optionsHost(), fe->dict(), dict.path() + "/fvOptions");
    } else if (fe) {
        throw std::runtime_error(dict.path() + "/fvOptions: expected a dictionary");
    }
    const io::Case& c = host.caseRef();
    if (!c.hasField(fieldName_, host.startTimeName())) {
        throw std::runtime_error("function object " + name_ + ": cannot find field file " + host.startTimeName() + "/" +
                                 fieldName_);
    }
    data_ = c.readField(fieldName_, host.startTimeName());
    s_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data_));
    // v1912 reads the field as a solver field (AUTO_WRITE): a restart reads
    // its old time level s_0 too, and s_0 is written with the field (v2412
    // writes s itself, without old levels).
    if (!v2412Write_ && !io::foundationDialect() && c.hasField(fieldName_ + "_0", host.startTimeName()))
        solvers::seedOldTime(*s_, c.readField(fieldName_ + "_0", host.startTimeName()));
    if (dict.getOrDefault<bool>("resetOnStartUp", false)) setZero(*s_);
    // Crank-Nicolson: OpenFOAM's ddt0(<field>) is a registered field read at
    // a restart (DDt0Field: full off-centring from the first step).
    if (!io::foundationDialect() && c.hasField("ddt0(" + fieldName_ + ")", host.startTimeName())) {
        std::vector<scalar> cv, bv;
        solvers::readCellFieldValues<scalar>(host.context(), c.readField("ddt0(" + fieldName_ + ")", host.startTimeName()),
                                             cv, bv);
        Array<scalar> ca, ba;
        ca.assign(cv);
        ba.assign(bv);
        s_->setCrankNicolsonRestart(std::move(ca), std::move(ba));
    }
    publish(*s_);
    registered_ = registerTransported(host_, *s_);
}

ScalarTransport::~ScalarTransport() {
    if (registered_) const_cast<fv::FvContext&>(host_.context()).registry().remove(s_->name());
}

void ScalarTransport::execute() {
    // v2412: ddt0(<field>) is written with the solver's fields, before the
    // object executes at a write time, so it holds the previous step's value.
    if (v2412Write_ && host_.writeTime() && s_->crankNicolsonState().steps > 0) writeField(ddt0Data());
    if (log_) host_.log() << "scalarTransport execute: " << fieldName_ << "\n";
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    fv::volScalarField D(ctx, "D" + fieldName_, scalar(0), "calculated");
    const bool rhoForm = host_.compressible();  // phi is the mass flux
    if (constantD_) {
        effectiveDiffusivity(D, 1, D_, 0, nullptr);
    } else if (rhoForm) {
        effectiveDiffusivityRho(D, alphaD_, *host_.mu(), alphaDt_, *host_.rho(), host_.findScalarField("nut"));
    } else if (const fv::volScalarField* nuMix = host_.mixtureNu()) {
        // The mixture's incompressible model: alphaD nu() + alphaDt nut().
        effectiveDiffusivity(D, alphaD_, 0, alphaDt_, host_.findScalarField("nut"), nuMix);
    } else {
        effectiveDiffusivity(D, alphaD_, host_.nu(), alphaDt_, host_.findScalarField("nut"),
                             host_.nuIsField() ? host_.findScalarField("nu") : nullptr);
    }
    const bool phase = phaseName_ != "none";
    const fv::volScalarField* alpha = phase ? host_.findScalarField(phaseName_) : nullptr;
    if (phase) diffusiveInPhase(D, *alpha);
    // Decomposed runs: the neighbour cells' D on processor faces.
    D.updateGhosts();
    // The phase form convects with alphaPhiUn (zero in v1912 interFoam;
    // OpenFOAM v2412 interFoam sets it to the last unlimited alpha flux).
    std::unique_ptr<fv::surfaceScalarField> zeroPhi;
    const fv::surfaceScalarField* phasePhi = phase ? host_.findSurfaceField(phasePhiName_) : nullptr;
    if (phase && !phasePhi) zeroPhi = std::make_unique<fv::surfaceScalarField>(ctx, phasePhiName_, scalar(0));
    const fv::surfaceScalarField& phi = phase ? (phasePhi ? *phasePhi : *zeroPhi) : host_.phi();
    fv::volScalarField& s = *s_;
    const fv::DivScheme ds = schemes.div("div(" + phiName_ + "," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + fieldName_ + ")" : ds.interp.gradName);
    const double relax = fv::relaxFactorAsNamed(host_.caseRef().fvSolution(), "equations", schemesField_);
    // Steady runs keep the time derivative unless the scheme is
    // steadyState (as v1912: Euler acts as a relaxation by deltaT).
    const bool ddt = host_.transient() ||
                     schemes.ddt(rhoForm ? "ddt(rho," + fieldName_ + ")" : "ddt(" + fieldName_ + ")").kind !=
                         fv::DdtScheme::Kind::steadyState;
    if (ddt) s.storeOldTime();
    for (label i = 0; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(phi, s, ds, gs);
        if (ddt && rhoForm) {
            host_.addRhoDdt(M, s);  // fvm::ddt(rho, s)
        } else if (ddt) {
            M += fv::fvm::ddt(s, static_cast<scalar>(host_.deltaT()), schemes.ddt("ddt(" + fieldName_ + ")"),
                              static_cast<scalar>(host_.deltaT0()));
        }
        M -= fv::fvm::laplacian(D, s, schemes.laplacian("laplacian(" + D.name() + "," + schemesField_ + ")"),
                                schemes.grad("grad(" + fieldName_ + ")"));
        if (fvOptions_) {
            // == fvOptions(s), times alpha in the phase form (addSup adds
            // the sources as the right-hand side of the equation).
            fv::fvScalarMatrix S(s);
            fvOptions_->addSup(S);
            if (phase) scaleByCells(S, *alpha);
            M += S;
        }
        if (fv::FvOptions* co = foundationOptions()) {
            // OpenFOAM 13: == fvModels.source(s) of the case.
            fv::fvScalarMatrix S(s);
            co->addSup(S);
            M += S;
        }
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        if (fvOptions_) fvOptions_->constrain(M);
        const auto perf = M.solve(host_.linearSolver(schemesField_));
        host_.logSolve(perf);
        // OpenFOAM v2412 stops the corrector loop once the initial residual
        // is below `tolerance` (default 1).
        if (v2412Tolerance_ && !perf.empty() && perf.front().initialResidual < tol_) break;
    }
    if (log_) host_.log() << "\n";
    // OpenFOAM 13's and v2412's scalarTransport write their field
    // themselves after executing (v1912: with the solver's fields, before).
    if ((io::foundationDialect() || v2412Write_) && host_.writeTime())
        writeField(solvers::toFieldData(*s_, data_));
}

void ScalarTransport::write() {
    // OpenFOAM v2412: the field is not written with the solver's fields;
    // the object writes it at its own write times, after executing.
    if (!v2412Write_) return;
    if (log_) host_.log() << "scalarTransport write: " << name() << "\n    " << fieldName_ << "\n\n";
    writeField(solvers::toFieldData(*s_, data_));
}

fv::FvOptions* ScalarTransport::foundationOptions() const {
    return io::foundationDialect() ? host_.caseOptions() : nullptr;
}

io::FieldData ScalarTransport::ddt0Data() const {
    io::DimensionSet d = data_.dimensions;
    d.exponents[2] -= 1;
    const auto& cn = s_->crankNicolsonState();
    return solvers::cellFieldData<scalar>(host_.context(), "ddt0(" + fieldName_ + ")", d, cn.ddt0.toHost(),
                                          cn.ddt0Boundary.toHost());
}

std::vector<io::FieldData> ScalarTransport::writeData() const {
    std::vector<io::FieldData> out;
    if (v2412Write_) return out;
    out.push_back(solvers::toFieldData(*s_, data_));
    // v1912 writes the old level of a field that keeps one (backward and
    // Crank-Nicolson), and the Crank-Nicolson ddt0(<field>).
    const auto kind = host_.schemes().ddt("ddt(" + fieldName_ + ")").kind;
    if (!io::foundationDialect() && s_->nOldTimes() >= 1 &&
        (kind == fv::DdtScheme::Kind::backward || kind == fv::DdtScheme::Kind::CrankNicolson))
        out.push_back(solvers::toOldTimeFieldData(*s_, out.front()));
    if (!io::foundationDialect() && s_->crankNicolsonState().steps > 0) out.push_back(ddt0Data());
    return out;
}

// ========================================================= phaseScalarTransport

namespace {

// d = alpha/dt + rA/dt, su = alpha0 s0/dt + rA s/dt (the Euler ddt(alpha, s)
// and OpenFOAM's -fvm::ddt(rA, s) + fvc::ddt(rA, s) stabilisation).
void phaseDdtCoeffs(Array<scalar>& sp, Array<scalar>& su, const scalar* a, const scalar* a0, const scalar* s0,
                    const scalar* s, scalar rA, scalar rDt, label n) {
    scalar* d = sp.data();
    scalar* u = su.data();
    parallel_for(
        n, VELA_LAMBDA(label c) {
            d[c] = rDt * a[c] + rDt * rA;
            u[c] = rDt * (a0[c] * s0[c]) + rDt * (rA * s[c]);
        });
}

// gamma_f = interpolate(alpha) interpolate(D) (face by face).
void faceProduct(fv::surfaceScalarField& o, const fv::surfaceScalarField& a, const fv::surfaceScalarField& b) {
    scalar* ov = o.values().data();
    const scalar* av = a.values().data();
    const scalar* bv = b.values().data();
    parallel_for(o.values().size(), VELA_LAMBDA(label f) { ov[f] = av[f] * bv[f]; });
}

}  // namespace

PhaseScalarTransport::PhaseScalarTransport(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fieldName_ = dict.get<std::string>("field");
    const std::size_t dot = fieldName_.rfind('.');
    if (dot == std::string::npos || dot + 1 == fieldName_.size())
        throw std::runtime_error(dict.path() + ": field " + fieldName_ +
                                 " has no phase extension (name it <field>.<phase>)");
    phaseName_ = fieldName_.substr(dot + 1);
    if (dict.getOrDefault<bool>("solveAlphaPhi", false))
        io::refuse("functionObjects", dict.path() + ": phaseScalarTransport with solveAlphaPhi");
    alphaName_ = dict.getOrDefault<std::string>("alpha", "alpha." + phaseName_);
    alphaPhiName_ = dict.getOrDefault<std::string>("alphaPhi", "alphaPhi." + phaseName_);
    (void)dict.getOrDefault<std::string>("phi", "phi");
    (void)dict.getOrDefault<std::string>("p", "p");
    (void)dict.getOrDefault<std::string>("rho", "rho." + phaseName_);
    schemesField_ = dict.getOrDefault<std::string>("schemesField", fieldName_);
    solverField_ = dict.getOrDefault<std::string>("solverField", fieldName_);
    const std::string dt = dict.get<std::string>("diffusivity");
    if (dt == "none") {
        diffusivity_ = 0;
    } else if (dt == "constant") {
        diffusivity_ = 1;
        D_ = dict.get<scalar>("D");
    } else if (dt == "viscosity") {
        diffusivity_ = 2;
        alphal_ = dict.found("alphal") ? dict.get<scalar>("alphal") : dict.get<scalar>("alphaD");
        alphat_ = dict.found("alphat") ? dict.get<scalar>("alphat") : dict.get<scalar>("alphaDt");
    } else {
        throw std::runtime_error(dict.path() + "/diffusivity: " + dt + " (none, constant, viscosity)");
    }
    if (diffusivity_ != 2)
        for (const char* k : {"alphal", "alphat"})
            if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
    residualAlpha_ = dict.getOrDefault<scalar>("residualAlpha", scalar(1.49011611938476562e-08));  // rootSmall
    writeAlphaField_ = dict.getOrDefault<bool>("writeAlphaField", true);
    if (host.compressible() || !host.mixtureNu())
        io::refuse("functionObjects", dict.path() + ": phaseScalarTransport outside incompressibleVoF");
    const fv::volScalarField* alpha = host.findScalarField(alphaName_);
    if (!alpha) throw std::runtime_error(dict.path() + ": no phase fraction field " + alphaName_);
    if (!host.findSurfaceField(alphaPhiName_))
        io::refuse("functionObjects", dict.path() + ": phaseScalarTransport: no phase flux " + alphaPhiName_);
    if (!host.transient() ||
        host.schemes().ddt("ddt(" + alphaName_ + "," + schemesField_ + ")").kind != fv::DdtScheme::Kind::Euler)
        io::refuse("functionObjects", dict.path() + ": phaseScalarTransport needs a transient Euler ddt scheme");
    const io::Case& c = host.caseRef();
    if (!c.hasField(fieldName_, host.startTimeName()))
        throw std::runtime_error("function object " + name_ + ": cannot find field file " + host.startTimeName() + "/" +
                                 fieldName_);
    data_ = c.readField(fieldName_, host.startTimeName());
    s_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data_));
    publish(*s_);
    alpha0_ = alpha->internal().clone();
    // fvModels.source(alpha, s) of the case's models: not implemented.
    if (const fv::FvOptions* co = host.caseOptions())
        for (const auto& o : co->options())
            for (const std::string& f : o->fieldNames())
                if (f == fieldName_)
                    io::refuse("functionObjects", dict.path() + ": phaseScalarTransport of " + fieldName_ +
                                                      " with the fvModel " + o->name() + " acting on it");
}

void PhaseScalarTransport::execute() {
    if (log_) host_.log() << "phaseScalarTransport: Executing\n";
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    const fv::volScalarField& alpha = *host_.findScalarField(alphaName_);
    const fv::surfaceScalarField* alphaPhi = host_.findSurfaceField(alphaPhiName_);
    if (!alphaPhi) throw std::runtime_error("function object " + name_ + ": no phase flux " + alphaPhiName_);
    fv::volScalarField& s = *s_;
    const label n = s.internal().size();
    const scalar rDt = static_cast<scalar>(1.0 / host_.deltaT());
    const io::Dictionary& sd = io::solverDict(host_.caseRef().fvSolution(), solverField_);
    const label nCorr = sd.found("nCorrectors") ? sd.get<label>("nCorrectors") : sd.getOrDefault<label>("nCorr", 0);
    const double relax = fv::relaxFactor(host_.caseRef().fvSolution(), "equations", solverField_, false);
    const fv::DivScheme ds = schemes.div("div(" + alphaPhiName_ + "," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + schemesField_ + ")" : ds.interp.gradName);
    Array<scalar> s0 = s.internal().clone();
    std::unique_ptr<fv::surfaceScalarField> gamma;
    const std::string Dname = "D" + fieldName_;
    if (diffusivity_ != 0) {
        fv::volScalarField D(ctx, Dname, scalar(0), "calculated");
        if (diffusivity_ == 1)
            effectiveDiffusivity(D, 1, D_, 0, nullptr);
        else
            effectiveDiffusivity(D, alphal_, 0, alphat_, host_.findScalarField("nut"), host_.mixtureNu());
        D.updateGhosts();
        const fv::surfaceScalarField af = fv::fvc::interpolate(alpha);
        const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
        gamma = std::make_unique<fv::surfaceScalarField>(ctx, "gamma", scalar(0));
        faceProduct(*gamma, af, Df);
    }
    for (label i = 0; i <= nCorr; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(*alphaPhi, s, ds, gs);
        Array<scalar> sp(n), su(n);
        phaseDdtCoeffs(sp, su, alpha.internal().data(), alpha0_.data(), s0.data(), s.internal().data(), residualAlpha_,
                       rDt, n);
        M.addSp(sp);
        M.addSource(su);
        if (gamma)
            M -= fv::fvm::laplacian(
                *gamma, s, schemes.laplacian("laplacian(" + alphaPhiName_ + "," + Dname + "," + schemesField_ + ")"),
                schemes.grad("grad(" + schemesField_ + ")"));
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        host_.logSolve(M.solve(host_.linearSolver(solverField_)));
    }
    alpha0_ = alpha.internal().clone();
    if (log_) host_.log() << "\n";
    if (!host_.writeTime()) return;
    writeField(solvers::toFieldData(*s_, data_));
    if (writeAlphaField_) {
        std::string an = fieldName_;
        an[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(an[0])));
        fv::volScalarField aS(ctx, "alpha" + an, scalar(0), "calculated");
        productInto(aS.internal().data(), alpha.internal().data(), s.internal().data(), n);
        productInto(aS.boundary().data(), alpha.boundary().data(), s.boundary().data(), aS.boundary().size());
        writeField(solvers::toFieldData(aS, data_.dimensions));
    }
}

// ============================================================== energyTransport

EnergyTransport::EnergyTransport(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fieldName_ = dict.getOrDefault<std::string>("field", "T");
    rhoName_ = dict.getOrDefault<std::string>("rho", "rho");
    if (dict.isDict("phaseThermos") && !dict.subDict("phaseThermos").empty()) {
        // v1912's multiphase form (multiphaseInterFoam's mixerVessel2D):
        // phi a mass flux, rho the solver's mixture density, Cp and kappa
        // weighted with the phase fractions.
        const io::Dictionary& pt = dict.subDict("phaseThermos");
        for (const std::string& k : pt.keys()) {
            if (!pt.isDict(k)) throw std::runtime_error(dict.path() + "/phaseThermos/" + k + ": not a dictionary");
            const io::Dictionary& d = pt.subDict(k);
            phaseNames_.push_back(k);
            Cps_.push_back(static_cast<scalar>(d.get<double>("Cp")));
            kappas_.push_back(static_cast<scalar>(d.get<double>("kappa")));
        }
        phiName_ = dict.getOrDefault<std::string>("phi", "phi");
        schemesField_ = dict.getOrDefault<std::string>("schemesField", fieldName_);
        nCorr_ = dict.getOrDefault<label>("nCorr", 0);
        Prt_ = static_cast<scalar>(dict.getOrDefault<double>("Prt", 1.0));
        // Read (unused here) as v1912 reads them.
        (void)dict.getOrDefault<double>("Cp", 0.0);
        (void)dict.getOrDefault<double>("kappa", 0.0);
        (void)dict.getOrDefault<double>("rhoInf", 0.0);
        if (phiName_ == host.phi().name() || !host.context().registry().surfaceScalar(phiName_))
            io::refuse("functionObjects", dict.path() +
                                              ": energyTransport with phaseThermos needs the mass flux (phi " +
                                              "rhoPhi) of a VOF solver");
        if (!host.findScalarField(rhoName_))
            io::refuse("functionObjects", dict.path() + ": energyTransport: no density field " + rhoName_);
        for (const std::string& a : phaseNames_)
            if (!host.findScalarField(a))
                io::refuse("functionObjects", dict.path() + ": energyTransport: no phase-fraction field " + a);
        // v1912 looks for an incompressible turbulence model (nut); the
        // solvers with compressible-form models (driftFlux, compressibleInter)
        // stop there unless laminar.
        if (host.compressible() && host.findScalarField("nut"))
            io::refuse("functionObjects",
                       dict.path() + ": energyTransport with a compressible-form turbulence model (v1912 stops)");
        if (!host.transient()) io::refuse("functionObjects", dict.path() + ": energyTransport in steady-state runs");
        if (host.schemes().ddt("ddt(rhoCp," + fieldName_ + ")").kind != fv::DdtScheme::Kind::Euler)
            io::refuse("functionObjects", dict.path() + ": multiphase energyTransport needs the Euler ddt scheme");
        if (dict.isDict("fvOptions")) {
            // Only viscousDissipation (the mixerVessel2D tutorial's).
            const io::Dictionary& fo = dict.subDict("fvOptions");
            for (const std::string& k : fo.keys()) {
                if (!fo.isDict(k)) continue;
                const io::Dictionary& od = fo.subDict(k);
                const std::string type = od.get<std::string>("type");
                // v1912 fv::option reads "active" (not "enabled") and builds
                // the option even when inactive.
                const bool active = od.getOrDefault<bool>("active", true);
                if (type != "viscousDissipation" || (active && viscousDissipation_))
                    io::refuse("scalarTransportFvOptions", "functions/" + name_ + "/fvOptions/" + k + ": " + type +
                                                               " in energyTransport is not supported");
                const io::Dictionary& co =
                    od.isDict("viscousDissipationCoeffs") ? od.subDict("viscousDissipationCoeffs") : od;
                std::vector<std::string> fields;
                co.readIfPresent("fields", fields);
                if (fields.size() != 1 || fields[0] != fieldName_)
                    io::refuse("scalarTransportFvOptions", "functions/" + name_ + "/fvOptions/" + k +
                                                               ": viscousDissipation must name the field " +
                                                               fieldName_ + " only");
                vdU_ = co.getOrDefault<std::string>("U", "U");
                vdRho_ = co.getOrDefault<std::string>("rho", "none");
                vdRhoInf_ = static_cast<scalar>(co.getOrDefault<double>("rhoInf", 0.0));
                if (vdRhoInf_ <= 0 && (vdRho_ == "none" || !host.findScalarField(vdRho_)))
                    throw std::runtime_error("functions/" + name_ + "/fvOptions/" + k +
                                             ": viscousDissipation needs rho (a field) or rhoInf");
                // v1912: a uniform rhoInf makes the source dimensionally wrong
                // for this rho*Cp*T equation and the run stops at the first step.
                if (active && vdRhoInf_ > 0)
                    throw std::runtime_error("functions/" + name_ + "/fvOptions/" + k +
                                             ": viscousDissipation with rhoInf in a multiphase energyTransport "
                                             "(OpenFOAM v1912 stops with a dimension error; give rho as a field)");
                if (vdU_ != host.U().name())
                    io::refuse("scalarTransportFvOptions", "functions/" + name_ + "/fvOptions/" + k +
                                                               ": viscousDissipation of a velocity other than " +
                                                               host.U().name());
                if (active) viscousDissipation_ = true;
            }
        } else if (dict.found("fvOptions")) {
            io::refuse("scalarTransportFvOptions",
                       "functions/" + name_ + ": fvOptions sources of energyTransport are not supported yet");
        }
        const io::Case& c = host.caseRef();
        if (!c.hasField(fieldName_, host.startTimeName()))
            throw std::runtime_error("function object " + name_ + ": cannot find field file " + host.startTimeName() +
                                     "/" + fieldName_);
        data_ = c.readField(fieldName_, host.startTimeName());
        s_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data_));
        s_->correctBoundaryConditions();
        publish(*s_);
        // rhoCp_ = rho()*Cp() and its old time, at construction.
        const fv::volScalarField cp = mixtureCp();
        const scalar* r = host.findScalarField(rhoName_)->internal().data();
        const scalar* q = cp.internal().data();
        const label nc = host.context().nCells();
        rhoCp_ = Array<scalar>(nc);
        productInto(rhoCp_.data(), r, q, nc);
        return;
    }
    if (host.compressible()) io::refuse("functionObjects", dict.path() + ": energyTransport in compressible solvers");
    phiName_ = dict.getOrDefault<std::string>("phi", "phi");
    schemesField_ = dict.getOrDefault<std::string>("schemesField", fieldName_);
    nCorr_ = dict.getOrDefault<label>("nCorr", 0);
    if (dict.found("phases")) {
        bool single = false;
        if (dict.isDict("phases")) {
            single = dict.subDict("phases").empty();
        } else {
            const auto& ts = dict.lookupStream("phases");
            single = ts.size() == 2 && ts[0].isPunct('(') && ts[1].isPunct(')');
        }
        if (!single) io::refuse("functionObjects", dict.path() + ": energyTransport with phases (multiphase)");
    }
    // "write" (the TJunctionArrhenius tutorial) is not an energyTransport
    // keyword; v1912 ignores it, and so does Vela.
    if (const io::Entry* w = dict.findEntry("write")) w->markUsed();
    Cp_ = static_cast<scalar>(dimensionedValue(dict, "Cp"));
    kappa_ = static_cast<scalar>(dimensionedValue(dict, "kappa"));
    rhoInf_ = static_cast<scalar>(dimensionedValue(dict, "rhoInf"));
    Prt_ = static_cast<scalar>(dict.getOrDefault<double>("Prt", 1.0));
    // Matched to v1912 in transient runs (relaxed or not); v1912's steady
    // solve differs from scalarTransport's in a way not yet reproduced.
    if (!host.transient()) io::refuse("functionObjects", dict.path() + ": energyTransport in steady-state runs");
    relax_ = fv::relaxFactorAsNamed(host.caseRef().fvSolution(), "equations", schemesField_);
    if (phiName_ != host.phi().name()) {
        throw std::runtime_error("function object " + name_ + ": no flux field " + phiName_);
    }
    // fvOptions: viscousDissipation only (the TJunctionArrhenius tutorial).
    if (const io::Dictionary* fvo = dict.findDict("fvOptions")) {
        for (const io::Entry* e : fvo->entries()) {
            if (!e->isDict()) continue;
            e->markUsed();
            const io::Dictionary& od = e->dict();
            const std::string type = od.get<std::string>("type");
            if (type != "viscousDissipation") {
                io::refuse("scalarTransportFvOptions", "functions/" + name_ + "/fvOptions/" + e->keyword() + ": " +
                                                           type + " (energyTransport takes viscousDissipation only)");
                continue;
            }
            // v1912 fv::option reads `active` (an `enabled` entry is unread there).
            if (!od.getOrDefault<bool>("active", true)) continue;
            const io::Dictionary* cd = od.findDict(type + "Coeffs");
            const io::Dictionary& coeffs = cd ? *cd : od;
            std::vector<std::string> fields;
            if (!coeffs.readIfPresent("fields", fields) || fields.size() != 1 || fields[0] != fieldName_)
                throw std::runtime_error("function object " + name_ + ": viscousDissipation needs fields (" +
                                         fieldName_ + ")");
            const std::string U = coeffs.getOrDefault<std::string>("U", "U");
            if (coeffs.getOrDefault<std::string>("rho", "none") != "none")
                io::refuse("scalarTransportFvOptions",
                           "functions/" + name_ + ": viscousDissipation with a rho field (use rhoInf)");
            const scalar rho = coeffs.found("rhoInf") ? static_cast<scalar>(dimensionedValue(coeffs, "rhoInf")) : 0;
            if (!(rho > 0)) throw std::runtime_error("function object " + name_ + ": viscousDissipation needs rhoInf");
            dissipation_.emplace_back(U, rho);
        }
    } else if (dict.found("fvOptions")) {
        io::refuse("scalarTransportFvOptions",
                   "functions/" + name_ + ": fvOptions sources of energyTransport are not supported yet");
    }
    const io::Case& c = host.caseRef();
    if (!c.hasField(fieldName_, host.startTimeName())) {
        throw std::runtime_error("function object " + name_ + ": cannot find field file " + host.startTimeName() + "/" +
                                 fieldName_);
    }
    data_ = c.readField(fieldName_, host.startTimeName());
    s_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data_));
    publish(*s_);
    registered_ = registerTransported(host_, *s_);
}

EnergyTransport::~EnergyTransport() {
    if (registered_) const_cast<fv::FvContext&>(host_.context()).registry().remove(s_->name());
}

fv::volScalarField EnergyTransport::mixtureCp() const {
    // sum_i alpha_i Cp_i, accumulated in phaseThermos order (cells and
    // boundary values).
    fv::volScalarField cp(host_.context(), "Cp", scalar(0), "calculated");
    for (std::size_t i = 0; i < phaseNames_.size(); ++i) {
        const fv::volScalarField& a = *host_.findScalarField(phaseNames_[i]);
        const scalar c = Cps_[i];
        const bool first = i == 0;
        const scalar* ai = a.internal().data();
        const scalar* ab = a.boundary().data();
        scalar* oi = cp.internal().data();
        scalar* ob = cp.boundary().data();
        if (first) {
            parallel_for(cp.internal().size(), VELA_LAMBDA(label k) { oi[k] = ai[k] * c; });
            parallel_for(cp.boundary().size(), VELA_LAMBDA(label k) { ob[k] = ab[k] * c; });
        } else {
            parallel_for(cp.internal().size(), VELA_LAMBDA(label k) { oi[k] += ai[k] * c; });
            parallel_for(cp.boundary().size(), VELA_LAMBDA(label k) { ob[k] += ab[k] * c; });
        }
    }
    if (host_.context().nGhosts() > 0) cp.updateGhosts();
    return cp;
}

void EnergyTransport::executeMultiphase() {
    const fv::FvContext& ctx = host_.context();
    const fv::FvView v = ctx.view();
    const fv::FvSchemes& schemes = host_.schemes();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& s = *s_;
    const fv::volScalarField& rho = *host_.findScalarField(rhoName_);
    const fv::surfaceScalarField& phi = *ctx.registry().surfaceScalar(phiName_);
    const fv::volScalarField cp = mixtureCp();
    // kappaEff = kappa() + Cp() nut rho()/Prt.
    fv::volScalarField kappaEff(ctx, "kappaEff", scalar(0), "calculated");
    {
        for (std::size_t i = 0; i < phaseNames_.size(); ++i) {
            const fv::volScalarField& a = *host_.findScalarField(phaseNames_[i]);
            const scalar c = kappas_[i];
            const bool first = i == 0;
            const scalar* ai = a.internal().data();
            const scalar* ab = a.boundary().data();
            scalar* oi = kappaEff.internal().data();
            scalar* ob = kappaEff.boundary().data();
            if (first) {
                parallel_for(nc, VELA_LAMBDA(label k) { oi[k] = ai[k] * c; });
                parallel_for(nb, VELA_LAMBDA(label k) { ob[k] = ab[k] * c; });
            } else {
                parallel_for(nc, VELA_LAMBDA(label k) { oi[k] += ai[k] * c; });
                parallel_for(nb, VELA_LAMBDA(label k) { ob[k] += ab[k] * c; });
            }
        }
        if (const fv::volScalarField* nut = host_.findScalarField("nut")) {
            const scalar prt = Prt_;
            const scalar* ci = cp.internal().data();
            const scalar* cb = cp.boundary().data();
            const scalar* ni = nut->internal().data();
            const scalar* nbv = nut->boundary().data();
            const scalar* ri = rho.internal().data();
            const scalar* rb = rho.boundary().data();
            scalar* oi = kappaEff.internal().data();
            scalar* ob = kappaEff.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label k) { oi[k] = oi[k] + ((ci[k] * ni[k]) * ri[k]) / prt; });
            parallel_for(nb, VELA_LAMBDA(label k) { ob[k] = ob[k] + ((cb[k] * nbv[k]) * rb[k]) / prt; });
        }
        if (ctx.nGhosts() > 0) kappaEff.updateGhosts();
    }
    // rhoCp = rho Cp (the previous value is the old time).
    Array<scalar> rhoCp0 = std::move(rhoCp_);
    rhoCp_ = Array<scalar>(nc);
    {
        const scalar* r = rho.internal().data();
        const scalar* q = cp.internal().data();
        scalar* o = rhoCp_.data();
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = r[i] * q[i]; });
    }
    // Decomposed runs: the neighbour cells' values on processor faces.
    cp.updateGhosts();
    kappaEff.updateGhosts();
    // rhoCpPhi = interpolate(Cp) phi.
    fv::surfaceScalarField rhoCpPhi = fv::fvc::interpolate(cp);
    {
        scalar* o = rhoCpPhi.values().data();
        const scalar* f = phi.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label k) { o[k] = o[k] * f[k]; });
    }
    const fv::volScalarField divRhoCpPhi = fv::fvc::div(rhoCpPhi);
    const fv::DivScheme ds = schemes.div("div(phi," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + fieldName_ + ")" : ds.interp.gradName);
    const fv::LaplacianScheme ls = schemes.laplacian("laplacian(kappaEff," + schemesField_ + ")");
    // viscousDissipation: D = (rho (-nuEff dev(twoSymm(grad U)))) && grad U
    // (OpenFOAM's incompressible devRhoReff times rho); the equation
    // gets + D on its left-hand side.
    Array<scalar> vdSource;
    if (viscousDissipation_) {
        const fv::GradScheme gu = schemes.grad("grad(" + vdU_ + ")");
        const auto gradU = fv::fvc::grad(host_.U(), gu);
        const fv::volScalarField& nuEff = host_.turbulence().nuEff();
        const scalar* ne = nuEff.internal().data();
        const fv::volScalarField* rf = vdRhoInf_ > 0 ? nullptr : host_.findScalarField(vdRho_);
        const scalar* rv = rf ? rf->internal().data() : nullptr;
        const scalar rInf = vdRhoInf_;
        const Tensor* G = gradU.internal().data();
        vdSource = Array<scalar>(nc);
        scalar* o = vdSource.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const Tensor g = G[c];
                // twoSymm(g), then dev.
                const scalar sxx = g.xx + g.xx, syy = g.yy + g.yy, szz = g.zz + g.zz;
                const scalar sxy = g.xy + g.yx, sxz = g.xz + g.zx, syz = g.yz + g.zy;
                const scalar t3 = (scalar(1) / scalar(3)) * ((sxx + syy) + szz);
                const scalar m = -ne[c];
                const scalar r = rv ? rv[c] : rInf;
                const scalar txx = r * (m * (sxx - t3)), tyy = r * (m * (syy - t3)), tzz = r * (m * (szz - t3));
                const scalar txy = r * (m * sxy), txz = r * (m * sxz), tyz = r * (m * syz);
                o[c] = txx * g.xx + txy * g.xy + txz * g.xz + txy * g.yx + tyy * g.yy + tyz * g.yz + txz * g.zx +
                       tyz * g.zy + tzz * g.zz;
            });
    }
    const scalar rDt = scalar(1) / static_cast<scalar>(host_.deltaT());
    const double rf = fv::relaxFactorAsNamed(host_.caseRef().fvSolution(), "equations", schemesField_);
    const scalar relax = rf > 0 ? static_cast<scalar>(rf) : scalar(0);
    s.storeOldTime();
    const Array<scalar> s0 = s.internal().clone();
    for (label i = 0; i <= nCorr_; ++i) {
        // ddt(rhoCp, s) + div(rhoCpPhi, s) - Sp(ddt(rhoCp) + div(rhoCpPhi), s)
        //   - laplacian(kappaEff, s)
        fv::fvScalarMatrix M(s);
        {
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* r = rhoCp_.data();
            const scalar* r0 = rhoCp0.data();
            const scalar* so = s0.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = rDt * r[c] * V;
                    S[c] = rDt * r0[c] * so[c] * V;
                });
        }
        M += fv::fvm::div(rhoCpPhi, s, ds, gs);
        {
            scalar* D = M.ldu().diag().data();
            const scalar* r = rhoCp_.data();
            const scalar* r0 = rhoCp0.data();
            const scalar* dv = divRhoCpPhi.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { D[c] -= v.m.V[c] * (rDt * (r[c] - r0[c]) + dv[c]); });
        }
        M -= fv::fvm::laplacian(kappaEff, s, ls, schemes.grad("grad(" + fieldName_ + ")"));
        if (viscousDissipation_) {
            // == fvOptions(rhoCp, s): the option matrix holds -D.
            scalar* S = M.source().data();
            const scalar* d = vdSource.data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * d[c]; });
        }
        // sEqn.relax(relaxCoeff): equations relaxation factor, 0 (none) if unset.
        if (relax > 0) M.relax(relax);
        host_.logSolve(M.solve(host_.linearSolver(schemesField_)));
    }
}

void EnergyTransport::execute() {
    if (log_) host_.log() << "energyTransport execute: " << fieldName_ << "\n";
    if (!phaseNames_.empty()) {
        executeMultiphase();
        if (log_) host_.log() << "\n";
        return;
    }
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    const scalar rhoCp = rhoInf_ * Cp_;
    fv::volScalarField kappaEff(ctx, "kappaEff", scalar(0), "calculated");
    effectiveDiffusivity(kappaEff, 1, kappa_, rhoCp / Prt_, host_.findScalarField("nut"));
    const fv::surfaceScalarField& phi = host_.phi();
    fv::volScalarField& s = *s_;
    const fv::DivScheme ds = schemes.div("div(" + phiName_ + "," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + fieldName_ + ")" : ds.interp.gradName);
    s.storeOldTime();
    for (label i = 0; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(phi, s, ds, gs);
        M += fv::fvm::ddt(s, static_cast<scalar>(host_.deltaT()), schemes.ddt("ddt(rhoCp," + fieldName_ + ")"),
                          static_cast<scalar>(host_.deltaT0()));
        M.scale(rhoCp);
        M -= fv::fvm::laplacian(kappaEff, s, schemes.laplacian("laplacian(kappaEff," + schemesField_ + ")"),
                                schemes.grad("grad(" + fieldName_ + ")"));
        for (const auto& [UName, rho] : dissipation_) addViscousDissipation(M, UName, rho);
        if (relax_ > 0) M.relax(static_cast<scalar>(relax_));
        host_.logSolve(M.solve(host_.linearSolver(schemesField_)));
    }
    if (log_) host_.log() << "\n";
}

// v1912 viscousDissipation (incompressible): eqn -= rhoInf devRhoReff &&
// grad(U), devRhoReff = -nuEff dev(twoSymm(grad(U))), so the source gains
// V rhoInf nuEff (dev(twoSymm(G)) && G).
void EnergyTransport::addViscousDissipation(fv::fvScalarMatrix& M, const std::string& UName, scalar rho) const {
    const fv::volVectorField* U = vectorField(UName);
    if (!U) throw std::runtime_error("function object " + name_ + ": viscousDissipation: no field " + UName);
    const auto G = fv::fvc::grad(*U, host_.schemes().grad("grad(" + UName + ")"));
    const fv::volScalarField* nuF = host_.nuIsField() ? host_.findScalarField("nu") : nullptr;
    const fv::volScalarField* nutF = host_.findScalarField("nut");
    const scalar nu0 = host_.nu();
    const scalar* nu = nuF ? nuF->internal().data() : nullptr;
    const scalar* nut = nutF ? nutF->internal().data() : nullptr;
    const Tensor* g = G.internal().data();
    const fv::FvView v = M.context().view();
    scalar* src = M.source().data();
    parallel_for(
        M.context().nCells(), VELA_LAMBDA(label c) {
            const Tensor gc = g[c];
            Tensor t = gc + transpose(gc);
            const scalar tr3 = (t.xx + t.yy + t.zz) / 3;
            t.xx -= tr3;
            t.yy -= tr3;
            t.zz -= tr3;
            const scalar dd = t.xx * gc.xx + t.xy * gc.xy + t.xz * gc.xz + t.yx * gc.yx + t.yy * gc.yy + t.yz * gc.yz +
                              t.zx * gc.zx + t.zy * gc.zy + t.zz * gc.zz;
            const scalar nuEff = (nu ? nu[c] : nu0) + (nut ? nut[c] : scalar(0));
            src[c] += v.m.V[c] * (rho * nuEff * dd);
        });
}

std::vector<io::FieldData> EnergyTransport::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(solvers::toFieldData(*s_, data_));
    return out;
}

}  // namespace vela::functionObjects
