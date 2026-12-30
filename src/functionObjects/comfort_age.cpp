// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's and v2412's age and comfort function objects.
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <set>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

bool constraintPatchType(const std::string& t) {
    static const std::set<std::string> c = {"empty",           "symmetryPlane",      "symmetry",         "wedge",
                                            "cyclic",          "cyclicAMI",          "cyclicSlip",       "processor",
                                            "processorCyclic", "nonConformalCyclic", "nonConformalError"};
    return c.count(t) > 0;
}

// A dimensioned scalar entry: the last number (after any dimensions).
scalar entryValue(const io::Dictionary& d, const char* key, scalar def) {
    if (!d.found(key)) return def;
    const io::TokenList& t = d.lookupStream(key);
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    return static_cast<scalar>(d.get<double>(key));
}

// D = rho (nut + mu/rho) (compressible; v2412: rho nut + mu) or nu + nut,
// cells and faces.
void effectiveViscosity(fv::volScalarField& D, const fv::volScalarField* rho, const fv::volScalarField* mu, scalar nu,
                        const fv::volScalarField* nuField, const fv::volScalarField* nut) {
    const bool v2412 = !io::foundationDialect();
    for (int part = 0; part < 2; ++part) {
        const bool cells = part == 0;
        scalar* o = cells ? D.internal().data() : D.boundary().data();
        const label n = cells ? D.internal().size() : D.boundary().size();
        const scalar* r = rho ? (cells ? rho->internal().data() : rho->boundary().data()) : nullptr;
        const scalar* m = mu ? (cells ? mu->internal().data() : mu->boundary().data()) : nullptr;
        const scalar* v = nuField ? (cells ? nuField->internal().data() : nuField->boundary().data()) : nullptr;
        const scalar* t = nut ? (cells ? nut->internal().data() : nut->boundary().data()) : nullptr;
        parallel_for(
            n, VELA_LAMBDA(label i) {
                if (r && v2412) {
                    // v2412 muEff = mut + mu, mut = rho nut.
                    o[i] = t ? r[i] * t[i] + m[i] : m[i];
                    return;
                }
                const scalar lam = r ? m[i] / r[i] : (v ? v[i] : nu);
                const scalar nuEff = t ? t[i] + lam : lam;
                o[i] = r ? r[i] * nuEff : nuEff;
            });
    }
}

// min and max over cells and active boundary faces (OpenFOAM min/max of a
// geometric field: internal and patch values).
void fieldMinMax(const fv::FvContext& ctx, const fv::volScalarField& f, scalar& mn, scalar& mx) {
    const fv::FvView v = ctx.view();
    const scalar* c = f.internal().data();
    const scalar* b = f.boundary().data();
    const scalar big = std::numeric_limits<scalar>::max();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    mx = std::max(
        parallel_max<scalar>(
            nc, VELA_LAMBDA(label i) { return c[i]; }, -big),
        parallel_max<scalar>(nb, VELA_LAMBDA(label i) { return v.boundaryActive[i] > 0 ? b[i] : -big; }, -big));
    mn = -std::max(
        parallel_max<scalar>(
            nc, VELA_LAMBDA(label i) { return -c[i]; }, -big),
        parallel_max<scalar>(nb, VELA_LAMBDA(label i) { return v.boundaryActive[i] > 0 ? -b[i] : -big; }, -big));
    mx = parallel::max(mx);
    mn = parallel::min(mn);
}

template <class T>
std::vector<T> hostCopy(const T* p, label n) {
    std::vector<T> out(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(out.data(), p, static_cast<std::size_t>(n) * sizeof(T));
    return out;
}

}  // namespace

// ============================================================== age

Age::Age(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    phiName_ = dict.getOrDefault<std::string>("phi", "phi");
    rhoName_ = dict.getOrDefault<std::string>("rho", "rho");
    if (dict.found("nCorrectors") && io::foundationDialect()) {
        nCorr_ = dict.get<label>("nCorrectors");
    } else {
        // (v2412 reads only nCorr.)
        nCorr_ = dict.getOrDefault<label>("nCorr", 5);
    }
    schemesField_ = dict.getOrDefault<std::string>("schemesField", "age");
    diffusion_ = dict.getOrDefault<bool>("diffusion", false);
    tolerance_ = static_cast<scalar>(dict.getOrDefault<double>("tolerance", 1e-5));
    if (phiName_ != host.phi().name() && !host.findSurfaceField(phiName_))
        throw std::runtime_error("function object " + name_ + ": no flux field " + phiName_);
    if (host.compressible() && !host.findScalarField(rhoName_) && !(rhoName_ == "rho" && host.rho()))
        throw std::runtime_error("function object " + name_ + ": no density field " + rhoName_);
    if (diffusion_ && host.compressible() && !host.mu())
        io::refuse("functionObjects", dict.path() + ": age with diffusion in this solver (no viscosity field)");
    // v2412 constrains and corrects the age with the case's fvOptions (and
    // adds their source in incompressible cases): not ported for options
    // that act on the age.
    if (!io::foundationDialect() && host.caseOptions())
        for (const auto& o : host.caseOptions()->options()) {
            const auto& f = o->fieldNames();
            if (std::find(f.begin(), f.end(), schemesField_) != f.end() ||
                std::find(f.begin(), f.end(), "age") != f.end())
                io::refuse("functionObjects",
                           dict.path() + ": OpenFOAM v2412 age with fvOptions acting on age (" + o->name() + ")");
        }
}

io::FieldData Age::ageData(const std::vector<double>& internal) const {
    io::FieldData d;
    d.name = "age";
    d.className = "volScalarField";
    d.nComponents = 1;
    d.dimensions = solvers::dimensions(0, 0, 1);
    d.internalUniform = internal.size() == 1;
    d.internal = internal;
    for (const Patch& p : host_.context().patches()) {
        io::PatchFieldData pd;
        pd.name = p.name;
        const char* open = io::foundationDialect() ? "zeroInletOutlet" : "inletOutlet";
        pd.type = isWallPatchType(p.type) ? "zeroGradient" : constraintPatchType(p.type) ? p.type : open;
        io::Dictionary dd;
        dd.setText("type", pd.type);
        if (pd.type == "inletOutlet") dd.setText("inletValue", "uniform 0");
        if (pd.type == "zeroInletOutlet" || pd.type == "inletOutlet") {
            dd.setText("value", "uniform 0");
            pd.hasValue = true;
            pd.valueUniform = true;
            pd.value = {0.0};
        }
        pd.dict = std::move(dd);
        d.patches.push_back(std::move(pd));
    }
    return d;
}

void Age::execute() {
    const fv::FvContext& ctx = host_.context();
    const fv::FvSchemes& schemes = host_.schemes();
    const io::Case& c = host_.caseRef();
    const label nc = ctx.nCells();
    // OpenFOAM 13 stores the age it computed, so at a write time the run
    // writes the previous age (in the case's write format) before this
    // execution reads it back: READ_IF_PRESENT at the current time, else
    // zero (patch values too).
    if (age_ && host_.writeTime() && !c.hasField("age", host_.timeName()))
        writeField(solvers::toFieldData(*age_, data_));
    if (c.hasField("age", host_.timeName())) {
        io::FieldData f = c.readField("age", host_.timeName());
        data_ = ageData(f.internalValues(static_cast<std::size_t>(nc)));
    } else {
        data_ = ageData({0.0});
    }
    age_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, data_));
    fv::volScalarField& age = *age_;
    const fv::surfaceScalarField& phi =
        phiName_ == host_.phi().name() ? host_.phi() : *host_.findSurfaceField(phiName_);
    const bool massFlux = host_.compressible();
    const fv::volScalarField* rho = nullptr;
    if (massFlux) rho = host_.findScalarField(rhoName_) ? host_.findScalarField(rhoName_) : host_.rho();
    const double relax = fv::relaxFactor(c.fvSolution(), "equations", schemesField_, false);
    const fv::DivScheme ds = schemes.div("div(phi," + schemesField_ + ")");
    const fv::GradScheme gs =
        schemes.grad(ds.interp.gradName.empty() ? "grad(" + schemesField_ + ")" : ds.interp.gradName);
    std::unique_ptr<fv::volScalarField> D;
    std::string lapName;
    if (diffusion_) {
        D = std::make_unique<fv::volScalarField>(ctx, massFlux ? "muEff" : "nuEff", scalar(0), "calculated");
        effectiveViscosity(*D, rho, massFlux ? host_.mu() : nullptr, massFlux ? 0 : host_.nu(),
                           !massFlux && host_.nuIsField() ? host_.findScalarField("nu") : nullptr,
                           host_.findScalarField("nut"));
        lapName = "laplacian(" + std::string(massFlux ? "muEff" : "nuEff") + "," + schemesField_ + ")";
    }
    // Source: rho (mass flux) or 1, per unit volume.
    Array<scalar> src(nc);
    {
        scalar* o = src.data();
        const scalar* r = rho ? rho->internal().data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = r ? r[i] : scalar(1); });
    }
    fv::FvOptions* opts = host_.caseOptions();
    for (label i = 0; i <= nCorr_; ++i) {
        fv::fvScalarMatrix M = fv::fvm::div(phi, age, ds, gs) == src;
        if (opts) {
            fv::fvScalarMatrix S(age);
            opts->addSup(S);
            M += S;
        }
        if (D) M -= fv::fvm::laplacian(*D, age, schemes.laplacian(lapName), schemes.grad("grad(age)"));
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        const std::vector<linalg::SolverPerformance> perf = M.solve(host_.linearSolver(schemesField_));
        host_.logSolve(perf);
        if (!perf.empty() && perf[0].initialResidual < tolerance_) {
            host_.log() << "Field age converged in " << i << " correctors\n\n";
            break;
        }
    }
    scalar mn = 0, mx = 0;
    fieldMinMax(ctx, age, mn, mx);
    host_.log() << "Min/max age:" << host_.num(mn) << ' ' << host_.num(mx) << "\n";
    publish(age);
}

void Age::write() {
    if (!age_) return;
    writeField(solvers::toFieldData(*age_, data_));
}

// ============================================================== comfort

Comfort::Comfort(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    clothing_ = entryValue(dict, "clothing", 0);
    metabolicRate_ = entryValue(dict, "metabolicRate", scalar(0.8));
    extWork_ = entryValue(dict, "extWork", 0);
    pSat_ = entryValue(dict, "pSat", 0);
    tolerance_ = static_cast<scalar>(dict.getOrDefault<double>("tolerance", 1e-4));
    maxClothIter_ = dict.getOrDefault<label>("maxClothIter", 100);
    meanVelocity_ = dict.getOrDefault<bool>("meanVelocity", false);
    if (dict.found("relHumidity")) relHumidity_ = entryValue(dict, "relHumidity", 0) / 100;
    TradSet_ = dict.found("Trad");
    if (TradSet_) Trad_ = entryValue(dict, "Trad", 0);
    Icl_ = scalar(0.155) * clothing_;
    fcl_ = Icl_ <= scalar(0.078) ? scalar(1.0) + scalar(1.290) * Icl_ : scalar(1.05) + scalar(0.645) * Icl_;
    if (!host.findScalarField("T"))
        io::refuse("functionObjects", dict.path() + ": comfort needs a temperature field T");
}

void Comfort::execute() {
    const fv::FvContext& ctx = host_.context();
    const fv::FvView v = ctx.view();
    const auto& patches = ctx.patches();
    const fv::volScalarField& T = *host_.findScalarField("T");
    const fv::volVectorField& U = host_.U();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), ni = v.m.nInternalFaces;
    const std::vector<scalar> Tc = T.internal().toHost();
    const std::vector<scalar> Tb = T.boundary().toHost();
    const std::vector<Vec3> Uc = U.internal().toHost();
    const std::vector<Vec3> Ub = U.boundary().toHost();
    // Mean radiation temperature: the area-weighted mean wall temperature.
    scalar Trad = Trad_;
    if (!TradSet_) {
        const std::vector<scalar> magSf = hostCopy(v.m.magSf, ctx.nFaces());
        double area = 0, Tarea = 0;
        for (const Patch& p : patches) {
            if (p.type != "wall") continue;
            double a = 0, ta = 0;
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                a += magSf[f];
                ta += magSf[f] * Tb[f - ni];
            }
            area += parallel::sum(static_cast<scalar>(a));
            Tarea += parallel::sum(static_cast<scalar>(ta));
        }
        Trad = static_cast<scalar>(Tarea / area);
    }
    const bool v2412 = !io::foundationDialect();
    if (Trad < scalar(283.15) || Trad > scalar(313.15))
        host_.log() << io::foamWarningHead() << "functions/" << name_
                    << ": The calculated mean wall radiation temperature is out of the\nbounds specified in EN ISO "
                    << (v2412 ? "7730:2005" : "7730:2006")
                    << "\nValid range is 10 degC < T < 40 degC\nThe actual value is: "
                    << host_.num(Trad - scalar(273.15)) << "\n\n";
    const scalar M = scalar(58.15) * metabolicRate_;
    const scalar W = scalar(58.15) * extWork_;
    double meanU = 0;
    if (meanVelocity_) {
        // mag(U) weighted by the cell volumes, everywhere.
        const std::vector<scalar> V = hostCopy(v.m.V, nc);
        double s = 0, w = 0;
        for (label c = 0; c < nc; ++c) {
            s += V[c] * std::sqrt(Uc[c].x * Uc[c].x + Uc[c].y * Uc[c].y + Uc[c].z * Uc[c].z);
            w += V[c];
        }
        meanU = parallel::sum(static_cast<scalar>(s)) / parallel::sum(static_cast<scalar>(w));
    }
    const auto magU = [&](const Vec3& u) {
        return meanVelocity_ ? meanU : std::sqrt(double(u.x) * u.x + double(u.y) * u.y + double(u.z) * u.z);
    };
    const double pow4Trad = (double(Trad) * Trad) * (double(Trad) * Trad);
    const auto pow4 = [](double x) { return (x * x) * (x * x); };
    // Cloth temperature by fixed-point iteration (convergence judged on the
    // cells only), then the three fields.
    std::vector<double> Tcl(nc + nb), prev(nc + nb), hc(nc + nb, 0.0), hcF(nc + nb);
    const auto Tof = [&](label i) { return i < nc ? Tc[i] : Tb[i - nc]; };
    for (label i = 0; i < nc + nb; ++i) {
        Tcl[i] = Tof(i);
        hcF[i] = 12.1 * std::sqrt(magU(i < nc ? Uc[i] : Ub[i - nc]));
    }
    prev = Tcl;
    const double f1 = 308.85, f2 = 0.028 * (double(M) - W);
    const double IclF3Fcl = (double(Icl_) * 3.96e-8) * fcl_, IclFcl = double(Icl_) * fcl_;
    label it = 0;
    for (;;) {
        for (label i = 0; i < nc + nb; ++i) {
            Tcl[i] = (Tcl[i] + prev[i]) / 2;
            prev[i] = Tcl[i];
            const double hcN = 2.38 * std::sqrt(std::sqrt(std::abs(Tcl[i] - Tof(i))));
            const double d = hcF[i] - hcN;
            // pos(s) = s > 0 and neg0(s) = s <= 0 (OpenFOAM 13 and v2412).
            hc[i] = (d > 0 ? 1.0 : 0.0) * hcF[i] + (d <= 0 ? 1.0 : 0.0) * hcN;
            Tcl[i] = ((f1 - f2) - IclF3Fcl * (pow4(Tcl[i]) - pow4Trad)) - (IclFcl * hc[i]) * (Tcl[i] - Tof(i));
            // v2412: Tcl.clamp_range(283.15, 313.15) (cells and faces).
            if (v2412) Tcl[i] = std::min(std::max(Tcl[i], 283.15), 313.15);
        }
        double dmax = 0;
        for (label i = 0; i < nc; ++i) dmax = std::max(dmax, std::abs(Tcl[i] - prev[i]));
        dmax = parallel::max(static_cast<scalar>(dmax));
        if (dmax < tolerance_) break;
        if (!(it++ < maxClothIter_)) break;
    }
    if (it == maxClothIter_)
        host_.log() << io::foamWarningHead() << "functions/" << name_
                    << ": the surface cloth temperature did not converge within " << it << " iterations\n";
    host_.log() << "Calculating the predicted mean vote (PMV)\n";
    const double MW = double(M) - W;
    const double A = 0.303 * std::exp(-0.036 * M) + 0.028;
    const double f7 = MW < 58.15 ? 0 : 0.42;
    const double t3 = f7 * (MW - 58.15);
    const double f9M = 1.7e-5 * M, f11M = 0.0014 * M, f13fcl = 3.96e-8 * fcl_;
    const double s5 = 5733 - 6.99 * MW;
    std::vector<double> pmv(nc + nb), ppd(nc + nb), dr(nc + nb);
    for (label i = 0; i < nc + nb; ++i) {
        const double Ti = Tof(i);
        const double pSat = pSat_ == 0 ? 1000 * std::exp(16.6563 - 4030.183 / (Ti + -38.15)) : double(pSat_);
        const double pRH = pSat * relHumidity_;
        double e = MW - 3.05e-3 * (s5 - pRH);
        e = e - t3;
        e = e - f9M * (5867 - pRH);
        e = e - f11M * (307.15 - Ti);
        e = e - f13fcl * (pow4(Tcl[i]) - pow4Trad);
        e = e - (double(fcl_) * hc[i]) * (Tcl[i] - Ti);
        pmv[i] = A * e;
    }
    host_.log() << "Calculating the predicted percentage of dissatisfaction (PPD)\n";
    for (label i = 0; i < nc + nb; ++i) {
        const double p = pmv[i];
        ppd[i] = 100 - 95 * std::exp(-0.03353 * pow4(p) - 0.21790 * (p * p));
    }
    host_.log() << "Calculating the draught rating (DR)\n";
    // TI = sqrt(2/3*k)/Umag is zero in OpenFOAM 13 (integer 2/3).
    for (label i = 0; i < nc + nb; ++i) {
        const Vec3& u = i < nc ? Uc[i] : Ub[i - nc];
        const double Um =
            std::min(std::max(std::sqrt(double(u.x) * u.x + double(u.y) * u.y + double(u.z) * u.z), 0.05), 0.5);
        const double TI = 0;
        dr[i] = ((1 * (307.15 - Tof(i))) * std::pow(Um - 0.05, 0.62)) * ((0.37 * Um) * TI + 3.14);
    }
    const auto make = [&](std::unique_ptr<fv::volScalarField>& f, const char* n, const std::vector<double>& vals) {
        if (!f) f = std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "calculated");
        f->internal().assign(std::vector<scalar>(vals.begin(), vals.begin() + nc));
        f->boundary().assign(std::vector<scalar>(vals.begin() + nc, vals.end()));
        publish(*f);
    };
    make(PMV_, "PMV", pmv);
    make(PPD_, "PPD", ppd);
    make(DR_, "DR", dr);
    if (v2412) {
        // The operative temperature Top = (T + Trad)/2.
        std::vector<double> top(nc + nb);
        for (label i = 0; i < nc + nb; ++i) top[i] = 0.5 * (Tof(i) + Trad);
        make(Top_, "Top", top);
    }
}

void Comfort::write() {
    if (!PMV_) return;
    const io::DimensionSet none = solvers::dimensions(0, 0, 0);
    writeField(solvers::toFieldData(*PMV_, none));
    writeField(solvers::toFieldData(*PPD_, none));
    writeField(solvers::toFieldData(*DR_, none));
    if (Top_) {
        io::DimensionSet temperature;
        temperature.exponents = {0, 0, 0, 1, 0, 0, 0};
        writeField(solvers::toFieldData(*Top_, temperature));
    }
}

}  // namespace vela::functionObjects
