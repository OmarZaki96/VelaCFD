// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// scalarTransport: passive scalar carried by the solver's flux.
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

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
    // An empty fvOptions dictionary (windshieldCondensation) adds nothing.
    const io::Dictionary* fvo = dict.findDict("fvOptions");
    if (dict.found("fvOptions") && !(fvo && fvo->entries().empty())) {
        io::refuse("scalarTransportFvOptions",
                   "functions/" + name_ + ": fvOptions sources of scalarTransport are not supported yet");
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
    } else {
        effectiveDiffusivity(D, alphaD_, host_.nu(), alphaDt_, host_.findScalarField("nut"),
                             host_.nuIsField() ? host_.findScalarField("nu") : nullptr);
    }
    const fv::surfaceScalarField& phi = host_.phi();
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
        if (relax > 0) M.relax(static_cast<scalar>(relax));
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
    Cp_ = static_cast<scalar>(dict.get<double>("Cp"));
    kappa_ = static_cast<scalar>(dict.get<double>("kappa"));
    rhoInf_ = static_cast<scalar>(dict.get<double>("rhoInf"));
    Prt_ = static_cast<scalar>(dict.getOrDefault<double>("Prt", 1.0));
    // Matched to v1912 in transient runs without relaxation; v1912's
    // relaxed (steady) solve differs from scalarTransport's in a way not
    // yet reproduced.
    if (!host.transient() || fv::relaxFactor(host.caseRef().fvSolution(), "equations", schemesField_, false) > 0)
        io::refuse("functionObjects", dict.path() + ": energyTransport in steady-state or relaxed runs");
    if (phiName_ != host.phi().name()) {
        throw std::runtime_error("function object " + name_ + ": no flux field " + phiName_);
    }
    if (dict.found("fvOptions")) {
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
        host_.logSolve(M.solve(host_.linearSolver(schemesField_)));
    }
    if (log_) host_.log() << "\n";
}

std::vector<io::FieldData> EnergyTransport::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(solvers::toFieldData(*s_, data_));
    return out;
}

}  // namespace vela::functionObjects
