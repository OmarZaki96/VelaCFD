// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// scalarTransport: passive scalar carried by the solver's flux.
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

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
    const label n = alpha.internal().size();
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
    constantD_ = dict.readIfPresent("D", D_);
    dict.readIfPresent("alphaD", alphaD_);
    dict.readIfPresent("alphaDt", alphaDt_);
    nCorr_ = dict.getOrDefault<label>("nCorr", 0);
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
        if (host.compressible() || !host.optionsHost())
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
    if (dict.getOrDefault<bool>("resetOnStartUp", false)) setZero(*s_);
    publish(*s_);
    registered_ = registerTransported(host_, *s_);
}

ScalarTransport::~ScalarTransport() {
    if (registered_) const_cast<fv::FvContext&>(host_.context()).registry().remove(s_->name());
}

void ScalarTransport::execute() {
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
    // The phase form convects with alphaPhiUn (zero in v1912 interFoam).
    std::unique_ptr<fv::surfaceScalarField> zeroPhi;
    if (phase) zeroPhi = std::make_unique<fv::surfaceScalarField>(ctx, phasePhiName_, scalar(0));
    const fv::surfaceScalarField& phi = phase ? *zeroPhi : host_.phi();
    fv::volScalarField& s = *s_;
    const fv::DivScheme ds = schemes.div("div(" + phiName_ + "," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + schemesField_ + ")" : ds.interp.gradName);
    const double relax = fv::relaxFactor(host_.caseRef().fvSolution(), "equations", schemesField_, false);
    if (host_.transient()) s.storeOldTime();
    for (label i = 0; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(phi, s, ds, gs);
        if (host_.transient() && rhoForm) {
            host_.addRhoDdt(M, s);  // fvm::ddt(rho, s)
        } else if (host_.transient()) {
            M += fv::fvm::ddt(s, static_cast<scalar>(host_.deltaT()), schemes.ddt("ddt(" + schemesField_ + ")"),
                              static_cast<scalar>(host_.deltaT0()));
        }
        M -= fv::fvm::laplacian(D, s, schemes.laplacian("laplacian(" + D.name() + "," + schemesField_ + ")"),
                                schemes.grad("grad(" + schemesField_ + ")"));
        if (fvOptions_) {
            // == fvOptions(s), times alpha in the phase form (addSup adds
            // the sources as the right-hand side of the equation).
            fv::fvScalarMatrix S(s);
            fvOptions_->addSup(S);
            if (phase) scaleByCells(S, *alpha);
            M += S;
        }
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        if (fvOptions_) fvOptions_->constrain(M);
        host_.logSolve(M.solve(host_.linearSolver(schemesField_)));
    }
    if (log_) host_.log() << "\n";
}

std::vector<io::FieldData> ScalarTransport::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(solvers::toFieldData(*s_, data_));
    return out;
}

// ============================================================== energyTransport

EnergyTransport::EnergyTransport(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (host.compressible()) io::refuse("functionObjects", dict.path() + ": energyTransport in compressible solvers");
    fieldName_ = dict.getOrDefault<std::string>("field", "T");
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
    relax_ = fv::relaxFactor(host.caseRef().fvSolution(), "equations", schemesField_, false);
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

void EnergyTransport::execute() {
    if (log_) host_.log() << "energyTransport execute: " << fieldName_ << "\n";
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    const scalar rhoCp = rhoInf_ * Cp_;
    fv::volScalarField kappaEff(ctx, "kappaEff", scalar(0), "calculated");
    effectiveDiffusivity(kappaEff, 1, kappa_, rhoCp / Prt_, host_.findScalarField("nut"));
    const fv::surfaceScalarField& phi = host_.phi();
    fv::volScalarField& s = *s_;
    const fv::DivScheme ds = schemes.div("div(" + phiName_ + "," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + schemesField_ + ")" : ds.interp.gradName);
    s.storeOldTime();
    for (label i = 0; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(phi, s, ds, gs);
        M += fv::fvm::ddt(s, static_cast<scalar>(host_.deltaT()), schemes.ddt("ddt(" + schemesField_ + ")"),
                          static_cast<scalar>(host_.deltaT0()));
        M.scale(rhoCp);
        M -= fv::fvm::laplacian(kappaEff, s, schemes.laplacian("laplacian(kappaEff," + schemesField_ + ")"),
                                schemes.grad("grad(" + schemesField_ + ")"));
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
