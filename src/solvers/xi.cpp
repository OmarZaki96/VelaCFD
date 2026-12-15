// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// XiFoam: premixed turbulent combustion with the b-Xi flame model (see
// vela/solvers/xi.hpp). The equations follow OpenFOAM v1912's XiFoam
// (bEqn.H, ftEqn.H, EauEqn.H, EaEqn.H, StCorr.H, ignite.H).
#include "vela/solvers/xi.hpp"

#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/les.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall = scalar(1e-15);  // OpenFOAM SMALL (double)
constexpr double kPi = 3.14159265358979323846;

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

fv::volVectorField calcVector(const fv::FvContext& ctx, const std::string& name) {
    return fv::volVectorField(ctx, name, Vec3{0, 0, 0}, "calculated");
}

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or "x x [dims] 1;".
scalar dimensioned(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// Gulders: SuRef(phi) (Tu/300)^alpha (p/1.013e5)^beta (1 - f Yres) with
// Yres = 0, SuRef = W phi^eta exp(-xi (phi - 1.075)^2) for phi > SMALL.
VELA_HD inline scalar guldersSu(scalar W, scalar eta, scalar xi, scalar f, scalar alpha, scalar beta, scalar p,
                                scalar Tu, scalar phi) {
    const scalar d = phi - scalar(1.075);
    const scalar ref = phi > kSmall ? W * std::pow(phi, eta) * std::exp(-xi * (d * d)) : scalar(0);
    return ref * std::pow(Tu / scalar(300), alpha) * std::pow(p / scalar(1.013e5), beta) * (1 - f * scalar(0));
}

// RaviPetersen (OpenFOAM laminarFlameSpeedModels::RaviPetersen): in each
// equivalence-ratio interval and at each tabulated pressure,
// Su = A(EqR) (Tu/TRef)^B(EqR) with polynomials A and B; linear in p
// between the pressure points (clamped outside), and outside the EqR range
// extended linearly from the bound, max(TB (A + (A' + A ln(Tu/TRef) B')
// (EqR - EqRlim)), 0).
struct RaviPetersenTables {
    const scalar* p;
    const scalar* eqr;
    const scalar* alpha;
    const scalar* beta;
    label nP, nEqR, na, nb;
    scalar TRef;
};

VELA_HD inline scalar rpPolynomial(const scalar* c, label n, scalar x) {
    scalar xPow = 1, y = 0;
    for (label i = 0; i < n; ++i) {
        y += c[i] * xPow;
        xPow *= x;
    }
    return y;
}

VELA_HD inline scalar rpDPolynomial(const scalar* c, label n, scalar x) {
    scalar xPow = 1, y = 0;
    for (label i = 1; i < n; ++i) {
        y += scalar(i) * c[i] * xPow;
        xPow *= x;
    }
    return y;
}

// The interval of x in the points: index, fraction and the clamped value;
// false outside the range.
VELA_HD inline bool rpInterval(const scalar* pts, label n, scalar x, label& idx, scalar& frac, scalar& lim) {
    if (x < pts[0]) {
        idx = 0;
        frac = 0;
        lim = pts[0];
        return false;
    }
    if (x > pts[n - 1]) {
        idx = n - 2;
        frac = 1;
        lim = pts[n - 1];
        return false;
    }
    idx = 0;
    while (x > pts[idx + 1]) ++idx;
    frac = (x - pts[idx]) / (pts[idx + 1] - pts[idx]);
    lim = x;
    return true;
}

VELA_HD inline scalar raviPetersenSu(const RaviPetersenTables& t, scalar EqR, scalar p, scalar Tu) {
    label ei = 0, pi = 0;
    scalar ef = 0, pf = 0, elim = 0, plim = 0;
    const bool inRange = rpInterval(t.eqr, t.nEqR, EqR, ei, ef, elim);
    rpInterval(t.p, t.nP, p, pi, pf, plim);
    const scalar That = Tu / t.TRef;
    scalar Su = 0;
    for (label k = 0; k < 2; ++k) {
        const label row = ei * t.nP + pi + k;
        const scalar* a = t.alpha + row * t.na;
        const scalar* b = t.beta + row * t.nb;
        scalar s;
        if (inRange) {
            s = rpPolynomial(a, t.na, EqR) * std::pow(That, rpPolynomial(b, t.nb, EqR));
        } else {
            const scalar A = rpPolynomial(a, t.na, elim);
            const scalar dA = rpDPolynomial(a, t.na, elim);
            const scalar dB = rpDPolynomial(b, t.nb, elim);
            const scalar TB = std::pow(That, rpPolynomial(b, t.nb, elim));
            const scalar v = TB * (A + (dA + A * std::log(That) * dB) * (EqR - elim));
            s = v > 0 ? v : scalar(0);
        }
        Su += (1 - pf) * s;
        pf = 1 - pf;
    }
    return Su;
}

// Equivalence ratio from the mixture fraction: stoic ft/max(1 - ft, SMALL).
VELA_HD inline scalar equivalenceRatioOf(scalar stoic, scalar ft) {
    const scalar d = 1 - ft;
    return stoic * ft / (d > kSmall ? d : kSmall);
}

// f == values: cells and every boundary value, and the reference value of
// fixed-value patches (OpenFOAM's forced assignment).
void forceAssign(fv::volScalarField& f, const Array<scalar>& cells, const Array<scalar>& bnd) {
    const label nc = f.context().nCells(), nb = f.context().nBoundaryFaces();
    mem::copyBackendToBackend(f.internal().data(), cells.data(), nc * sizeof(scalar));
    mem::copyBackendToBackend(f.boundary().data(), bnd.data(), nb * sizeof(scalar));
    for (label i = 0; i < f.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&f.patchField(i));
        if (!mp || mp->size() == 0 || mp->kind() != fv::MixedPatchField<scalar>::Kind::fixedValue) continue;
        mem::copyBackendToBackend(mp->refValue().data(), f.boundary().data() + mp->boundaryStart(),
                                  mp->size() * sizeof(scalar));
    }
    f.updateGhosts();
}

// f = max(f, lo) and min(f, hi) on cells and boundary values.
void clampField(fv::volScalarField& f, scalar lo, scalar hi) {
    scalar* c = f.internal().data();
    scalar* b = f.boundary().data();
    parallel_for(
        f.context().nCells(), VELA_LAMBDA(label i) {
            scalar v = c[i] < hi ? c[i] : hi;
            c[i] = v > lo ? v : lo;
        });
    parallel_for(
        f.context().nBoundaryFaces(), VELA_LAMBDA(label i) {
            scalar v = b[i] < hi ? b[i] : hi;
            b[i] = v > lo ? v : lo;
        });
    f.updateGhosts();
}

// Device lambdas cannot live in a constructor (nvcc), hence these helpers.
scalar cellSum(const fv::FvContext& ctx, const fv::volScalarField& f) {
    const scalar* s = f.internal().data();
    return parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return s[c]; });
}

// out = a * b on cells and boundary faces.
void multiplyInto(const fv::FvContext& ctx, const fv::volScalarField& a, const fv::volScalarField& b,
                  fv::volScalarField& out) {
    const scalar* ac = a.internal().data();
    const scalar* ab = a.boundary().data();
    const scalar* bc = b.internal().data();
    const scalar* bb = b.boundary().data();
    scalar* oc = out.internal().data();
    scalar* ob = out.boundary().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = ac[c] * bc[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label f) { ob[f] = ab[f] * bb[f]; });
}

}  // namespace

// Interpolation scheme of each field of the multivariate scheme
// div(phi,ft_b_ha_hau): "Gauss multivariateSelection { b limitedLinear01 1;
// ... }" or one scheme for all fields.
std::vector<fv::InterpScheme> multivariateSchemes(const io::Dictionary& fvSchemes, const std::string& term,
                                                  const std::vector<std::string>& names) {
    const io::TokenList t = io::schemeFor(fvSchemes, "divSchemes", term);
    std::vector<fv::InterpScheme> out;
    if (t.size() >= 2 && t[0].isWord("Gauss") && t[1].isWord("multivariateSelection")) {
        std::map<std::string, std::string> per;
        std::size_t i = 2;
        if (i >= t.size() || !t[i].isPunct('{')) throw std::runtime_error(term + ": multivariateSelection needs { }");
        ++i;
        while (i < t.size() && !t[i].isPunct('}')) {
            const std::string name = t[i].toString();
            std::string rest;
            for (++i; i < t.size() && !t[i].isPunct(';') && !t[i].isPunct('}'); ++i) rest += " " + t[i].toString();
            if (i < t.size() && t[i].isPunct(';')) ++i;
            per[name] = rest;
        }
        for (const std::string& n : names) {
            auto it = per.find(n);
            if (it == per.end())
                throw std::runtime_error("fvSchemes " + term + ": multivariateSelection has no scheme for " + n);
            out.push_back(fv::parseDivScheme("Gauss" + it->second).interp);
        }
        return out;
    }
    const fv::DivScheme d = fv::parseDivScheme(io::toString(t));
    if (d.bounded) io::refuse("fvSchemes", term + ": bounded is not supported for the multivariate scheme");
    out.assign(names.size(), d.interp);
    return out;
}

XiSolver::XiSolver(const std::string& caseDir, std::ostream& log, bool movingMesh, bool engineMesh, bool pdr)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, movingMesh, true, false, engineMesh),
      engine_(engineMesh) {
    const io::Dictionary& d = algorithmDict();
    if (transonic_) io::refuse("PIMPLE", "XiFoam: transonic is not supported yet");
    if (lts_) io::refuse("ddtSchemes", "XiFoam: local time stepping (localEuler) is not supported");
    (void)d;
    legacyPressure_ = true;
    xiPressure_ = true;
    if (engine_) {
        // XiEngineFoam's UEqn.H: no relax, MRF or fvOptions.
        momentumRelax_ = false;
        if (!mrf_->empty()) io::refuse("MRFProperties", "XiEngineFoam: MRF is not supported on the engine mesh");
        if (!fvOptions_->options().empty())
            io::refuse("fvOptions", "XiEngineFoam: fvOptions are not supported on the engine mesh");
    }
    // heheuPsiThermo keeps psi's old level from its construction on (the
    // first step's fvm::ddt(psi, p) sees the change of psi in that step).
    psi0_.ensure0(thermo_->psi().internal(), thermo_->psi().boundary());
    for (const std::string term : {"ddt(rho,U)", "ddt(rho,K)", "ddt(rho,b)", "ddt(rho,Xi)", "ddt(rho,Su)"}) {
        if (crankNicolson(term)) io::refuse("ddtSchemes", "XiFoam: CrankNicolson is not supported");
    }
    const thermo::ThermoSettings& ts = thermo_->settings();
    for (std::size_t i = 0; i < ts.species.size(); ++i) {
        if (ts.species[i] == "b") bIndex_ = static_cast<label>(i);
        if (ts.species[i] == "ft") ftIndex_ = static_cast<label>(i);
    }
    const bool rasKEpsilon = turbulence_ && turbulence_->findField("k") && turbulence_->findField("epsilon");
    if (!rasKEpsilon && !dynamic_cast<const models::KEqn*>(turbulence_.get()))
        io::refuse("momentumTransport",
                   "XiFoam needs a RAS model with k and epsilon fields (kEpsilon family) or the LES kEqn model yet; "
                   "laminar and others are not supported");
    if (!alphat_) io::refuse("momentumTransport", "XiFoam needs the turbulent thermal diffusivity alphat");

    // constant/combustionProperties (readCombustionProperties.H).
    const std::string file = case_.constantDir() + "/combustionProperties";
    combustionDict_ = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& cp = combustionDict_;
    flameSpeedModel_ = cp.get<std::string>("laminarFlameSpeedCorrelation");
    if (ftIndex_ < 0) equivalenceRatio_ = dimensioned(cp, "equivalenceRatio");
    if (!pdr) {
        SuModel_ = cp.get<std::string>("SuModel");
        XiModel_ = cp.get<std::string>("XiModel");
        if (SuModel_ != "unstrained" && SuModel_ != "equilibrium" && SuModel_ != "transport")
            io::refuse("combustionProperties", "SuModel " + SuModel_ + " (unstrained, equilibrium, transport)");
        if (XiModel_ != "fixed" && XiModel_ != "algebraic" && XiModel_ != "transport")
            io::refuse("combustionProperties", "XiModel " + XiModel_ + " (fixed, algebraic, transport)");
        sigmaExt_ = dimensioned(cp, "sigmaExt");
        XiCoef_ = dimensioned(cp, "XiCoef");
        XiShapeCoef_ = dimensioned(cp, "XiShapeCoef");
        uPrimeCoef_ = dimensioned(cp, "uPrimeCoef");
    }
    // laminarFlameSpeed::New: constant or Gulders (PDRFoam: also SCOPE, read
    // by the PDR solver).
    if (flameSpeedModel_ == "constant") {
        SuConst_ = dimensioned(cp, "Su");
    } else if (flameSpeedModel_ == "Gulders") {
        const std::string fuel = cp.get<std::string>("fuel");
        const io::Dictionary* gc = cp.findDict("GuldersCoeffs");
        const io::Dictionary& f = (gc ? *gc : cp).subDict(fuel);
        gW_ = static_cast<scalar>(f.get<double>("W"));
        gEta_ = static_cast<scalar>(f.get<double>("eta"));
        gXi_ = static_cast<scalar>(f.get<double>("xi"));
        gF_ = static_cast<scalar>(f.get<double>("f"));
        gAlpha_ = static_cast<scalar>(f.get<double>("alpha"));
        gBeta_ = static_cast<scalar>(f.get<double>("beta"));
    } else if (flameSpeedModel_ == "RaviPetersen") {
        readRaviPetersen(cp);
    } else if (!(pdr && flameSpeedModel_ == "SCOPE")) {
        io::refuse("combustionProperties", "laminarFlameSpeedCorrelation " + flameSpeedModel_ +
                                               " (constant, Gulders, RaviPetersen; GuldersEGR not yet)");
    }
    // ignition.
    ignite_ = cp.get<bool>("ignite");
    {
        const io::Entry* e = cp.findEntry("ignitionSites");
        if (!e || !e->isStream()) throw std::runtime_error(file + ": ignitionSites not found");
        // A list of dictionaries: parse "( { ... } { ... } )".
        const io::TokenList& t = e->stream();
        std::string text;
        for (const io::Token& tok : t) text += tok.toString() + " ";
        std::size_t depth = 0, startPos = std::string::npos;
        std::vector<std::string> blocks;
        for (std::size_t i = 0; i < text.size(); ++i) {
            if (text[i] == '{') {
                if (depth == 0) startPos = i + 1;
                ++depth;
            } else if (text[i] == '}') {
                --depth;
                if (depth == 0) blocks.push_back(text.substr(startPos, i - startPos));
            }
        }
        for (const std::string& blk : blocks) {
            const io::Dictionary sd = io::parseDictionary(blk, file + "/ignitionSites");
            IgnitionSite s;
            const auto loc = sd.get<std::vector<double>>("location");
            if (loc.size() != 3) throw std::runtime_error(file + ": ignition site location needs 3 components");
            s.location = Vec3{static_cast<scalar>(loc[0]), static_cast<scalar>(loc[1]), static_cast<scalar>(loc[2])};
            s.diameter = static_cast<scalar>(sd.get<double>("diameter"));
            s.start = static_cast<scalar>(sd.get<double>("start"));
            s.duration = static_cast<scalar>(sd.get<double>("duration"));
            if (engine_) {
                // ignitionSite(Istream&, const engineTime&, ...): start and
                // duration are in user time (crank-angle degrees).
                const double k = time_->userTimeScale();
                s.start = static_cast<scalar>(static_cast<double>(s.start) / k);
                s.duration = static_cast<scalar>(static_cast<double>(s.duration) / k);
            }
            s.strength = static_cast<scalar>(sd.get<double>("strength"));
            findIgnitionCells(s);
            sites_.push_back(std::move(s));
        }
    }
    log_ << (ignite_ ? "\nIgnition on\n" : "\nIgnition switched off\n");

    const fv::FvContext& ctx = *ctx_;
    const std::string t0 = time_->timeName();
    XiData_ = case_.readField("Xi", t0);
    Xi_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, XiData_));
    SuData_ = case_.readField("Su", t0);
    Su_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, SuData_));
    // SuMin = 0.01 Su.average(), SuMax = 4 Su.average() (arithmetic mean of
    // the cell values).
    {
        const scalar local = cellSum(ctx, *Su_);
        const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(ctx.nCells())));
        const scalar avg = parallel::sum(local) / n;
        SuMin_ = scalar(0.01) * avg;
        SuMax_ = 4 * avg;
    }
    St_ = std::make_unique<fv::volScalarField>(calcField(ctx, "St"));
    multiplyInto(ctx, *Xi_, *Su_, *St_);
    if (engine_) openEngineSummary(true);
}

void XiSolver::findIgnitionCells(IgnitionSite& s) const {
    // ignitionSite::findIgnitionCells: the cell containing the location,
    // then the other cells whose centres are within diameter/2, with their
    // current volumes. Where no cell holds the location the previous cells
    // (and volumes) are kept.
    const label c0 = fv::options_detail::findCell(*optionsHost_, s.location);
    if (c0 < 0) return;
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    s.cells.assign(1, c0);
    s.volumes.assign(1, g.cellVolumes[c0]);
    const scalar radius = s.diameter / 2;
    for (label c = 0; c < ctx_->nCells(); ++c) {
        if (c == c0) continue;
        if (mag(g.cellCentres[c] - s.location) < radius) {
            s.cells.push_back(c);
            s.volumes.push_back(g.cellVolumes[c]);
        }
    }
}

bool XiSolver::igniting() const {
    if (!ignite_) return false;
    const double t = time_->value(), dt = time_->deltaT();
    for (const IgnitionSite& s : sites_) {
        const double dur = s.duration > dt ? double(s.duration) : dt;
        if (t - dt >= s.start && t - dt < s.start + dur + double(kSmall)) return true;
    }
    return false;
}

bool XiSolver::ignited() const {
    if (!ignite_) return false;
    const double t = time_->value(), dt = time_->deltaT();
    for (const IgnitionSite& s : sites_)
        if (t - dt >= s.start) return true;
    return false;
}

int XiSolver::nGeometricD() const {
    // Directions not removed by empty patches (OpenFOAM geometricD).
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    Vec3 sum{0, 0, 0};
    for (const Patch& p : polyMesh_->patches) {
        if (p.type != "empty") continue;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i + ctx_->mesh().nGhosts();
            const Vec3& s = g.faceAreas[f];
            sum = sum + Vec3{std::abs(s.x), std::abs(s.y), std::abs(s.z)};
        }
    }
    sum = Vec3{parallel::sum(sum.x), parallel::sum(sum.y), parallel::sum(sum.z)};
    const scalar m = mag(sum);
    if (m == 0) return 3;
    const Vec3 n = sum / m;
    return 3 - (n.x > scalar(1e-3)) - (n.y > scalar(1e-3)) - (n.z > scalar(1e-3));
}

void XiSolver::computeMultivariateWeights() {
    std::vector<const fv::volScalarField*> fields;
    std::vector<std::string> names;
    if (ftIndex_ >= 0) fields.push_back(&thermo_->Y(ftIndex_));
    fields.push_back(&thermo_->Y(bIndex_));
    fields.push_back(&thermo_->he());
    fields.push_back(&thermo_->heu());
    if (mvXi_) fields.push_back(Xi_.get());  // PDRFoam's addXi
    for (const fv::volScalarField* f : fields) names.push_back(f->name());
    const std::string term = "div(phi,ft_b_ha_hau)";
    const std::vector<fv::InterpScheme> per = multivariateSchemes(schemes_.dict(), term, names);
    std::vector<fv::GradScheme> grads;
    for (const fv::volScalarField* f : fields) grads.push_back(schemes_.grad("grad(" + f->name() + ")"));
    mvWeights_ = fv::fvm::multivariateWeights(*phi_, fields, per.front(), grads, per);
}

void XiSolver::solveFt(bool finalIter) {
    fv::volScalarField& ft = thermo_->Y(ftIndex_);
    // ddt(rho, ft) + mvConvection(phi, ft) - laplacian(alphaEff, ft) == fvOptions
    fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, ft, mvWeights_);
    addRhoDdt(eqn, ft);
    const fv::volScalarField alphaEff = thermo_->alphaEff(*alphat_);
    eqn -= fv::fvm::laplacian(alphaEff, ft, schemes_.laplacian("laplacian(alphaEff,ft)"), schemes_.grad("grad(ft)"));
    fvOptions_->addSup(eqn);
    fvOptions_->constrain(eqn);
    logSolve(eqn.solve(linearSolver(finalIter ? "ftFinal" : "ft")));
    fvOptions_->correct(ft);
}

namespace {

// A nested list of numbers, "( (1 2) (3 4) )" or with size prefixes
// "2( 2(1 2) 2(3 4) )".
struct NumList {
    std::vector<NumList> items;
    double value = 0;
    bool leaf = false;
};

NumList parseNumList(const io::TokenList& t, std::size_t& i, const std::string& where) {
    NumList out;
    if (i < t.size() && t[i].isNumber() && i + 1 < t.size() && t[i + 1].isPunct('(')) ++i;  // size prefix
    if (i >= t.size()) throw std::runtime_error(where + ": list ended early");
    if (t[i].isNumber()) {
        out.leaf = true;
        out.value = t[i].number();
        ++i;
        return out;
    }
    if (!t[i].isPunct('(')) throw std::runtime_error(where + ": expected a list of numbers");
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) out.items.push_back(parseNumList(t, i, where));
    if (i >= t.size()) throw std::runtime_error(where + ": unterminated list");
    ++i;
    return out;
}

NumList numListEntry(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.path() + ": " + key + " not found");
    std::size_t i = 0;
    return parseNumList(e->stream(), i, d.path() + "/" + key);
}

std::vector<double> flatList(const NumList& l, const std::string& where) {
    std::vector<double> out;
    for (const NumList& x : l.items) {
        if (!x.leaf) throw std::runtime_error(where + ": expected numbers");
        out.push_back(x.value);
    }
    return out;
}

}  // namespace

void XiSolver::readRaviPetersen(const io::Dictionary& cp) {
    const std::string fuel = cp.get<std::string>("fuel");
    const io::Dictionary* rc = cp.findDict("RaviPetersenCoeffs");
    const io::Dictionary& f = (rc ? *rc : cp).subDict(fuel);
    const std::vector<double> pPts = flatList(numListEntry(f, "pPoints"), f.path() + "/pPoints");
    const std::vector<double> ePts = flatList(numListEntry(f, "EqRPoints"), f.path() + "/EqRPoints");
    // OpenFOAM's fatal checks: increasing points, alpha/beta of shape
    // [EqR intervals][p points][same length per interval].
    for (const auto* pts : {&ePts, &pPts}) {
        for (std::size_t i = 1; i < pts->size(); ++i) {
            if ((*pts)[i] <= (*pts)[i - 1])
                throw std::runtime_error(f.path() + ": data points for the " +
                                         (pts == &ePts ? "equivalenceRatio" : "pressure") +
                                         " do not increase monotonically");
        }
    }
    if (pPts.size() < 2 || ePts.size() < 2)
        throw std::runtime_error(f.path() + ": RaviPetersen needs at least two pressure and EqR points");
    const auto table = [&](const std::string& key, label& width) {
        const NumList l = numListEntry(f, key);
        bool ok = l.items.size() == ePts.size() - 1;
        width = 0;
        for (const NumList& e : l.items) {
            ok = ok && !e.leaf && e.items.size() == pPts.size();
            if (!ok) break;
            for (const NumList& r : e.items) {
                ok = ok && !r.leaf && r.items.size() == e.items[0].items.size();
                width = std::max(width, static_cast<label>(r.items.size()));
            }
        }
        if (!ok) throw std::runtime_error(f.path() + ": inconsistent size of " + key + " coefficients array");
        // Padded with zero coefficients: the same polynomial values.
        std::vector<scalar> out;
        for (const NumList& e : l.items)
            for (const NumList& r : e.items) {
                const std::vector<double> c = flatList(r, f.path() + "/" + key);
                for (label k = 0; k < width; ++k)
                    out.push_back(k < static_cast<label>(c.size()) ? static_cast<scalar>(c[static_cast<std::size_t>(k)])
                                                                     : scalar(0));
            }
        return out;
    };
    rpAlpha_.assign(table("alpha", rpNa_));
    rpBeta_.assign(table("beta", rpNb_));
    rpP_.assign(std::vector<scalar>(pPts.begin(), pPts.end()));
    rpEqR_.assign(std::vector<scalar>(ePts.begin(), ePts.end()));
    rpTRef_ = static_cast<scalar>(f.get<double>("TRef"));
}

fv::volScalarField XiSolver::laminarFlameSpeed() const {
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField Su0 = calcField(ctx, "Su0");
    scalar* oc = Su0.internal().data();
    scalar* ob = Su0.boundary().data();
    if (flameSpeedModel_ == "constant") {
        const scalar s = SuConst_;
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = s; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = s; });
        return Su0;
    }
    if (flameSpeedModel_ == "RaviPetersen") {
        // Cells only: OpenFOAM leaves the boundary values of Su0 at zero.
        const RaviPetersenTables t{rpP_.data(), rpEqR_.data(), rpAlpha_.data(), rpBeta_.data(), rpP_.size(),
                                   rpEqR_.size(), rpNa_, rpNb_, rpTRef_};
        const scalar* pc = thermoPressure().internal().data();
        const scalar* Tc = thermo_->Tu().internal().data();
        const scalar* fc = ftIndex_ >= 0 ? thermo_->Y(ftIndex_).internal().data() : nullptr;
        const scalar phi0 = equivalenceRatio_;
        const scalar stoic = thermo_->settings().stoicRatio;
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const scalar phi = fc ? equivalenceRatioOf(stoic, fc[c]) : phi0;
                oc[c] = raviPetersenSu(t, phi, pc[c], Tc[c]);
            });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = 0; });
        return Su0;
    }
    // Gulders: SuRef(phi) (Tu/300)^alpha (p/1.013e5)^beta (1 - f Yres),
    // Yres = 0; SuRef = W phi^eta exp(-xi (phi - 1.075)^2) for phi > SMALL.
    const scalar W = gW_, eta = gEta_, xi = gXi_, f = gF_, al = gAlpha_, be = gBeta_;
    const scalar* pc = thermoPressure().internal().data();
    const scalar* pb = thermoPressure().boundary().data();
    const scalar* Tc = thermo_->Tu().internal().data();
    const scalar* Tb = thermo_->Tu().boundary().data();
    const bool hasFt = ftIndex_ >= 0;
    const scalar* fc = hasFt ? thermo_->Y(ftIndex_).internal().data() : nullptr;
    const scalar* fb = hasFt ? thermo_->Y(ftIndex_).boundary().data() : nullptr;
    const scalar phi0 = equivalenceRatio_;
    const scalar stoic = thermo_->settings().stoicRatio;
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            const scalar phi = fc ? equivalenceRatioOf(stoic, fc[c]) : phi0;
            oc[c] = guldersSu(W, eta, xi, f, al, be, pc[c], Tc[c], phi);
        });
    parallel_for(
        ctx.nBoundaryFaces(), VELA_LAMBDA(label b) {
            const scalar phi = fb ? equivalenceRatioOf(stoic, fb[b]) : phi0;
            ob[b] = guldersSu(W, eta, xi, f, al, be, pb[b], Tb[b], phi);
        });
    return Su0;
}

Array<scalar> XiSolver::ddtRhoK() {
    const label nc = ctx_->nCells();
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    K0_.ensure0(K_->internal(), K_->boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(rho,K)");
    if (k.backward) {
        rho0_.ensure00();
        K0_.ensure00();
    }
    const bool bw = k.backward;
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.c0.data();
    const scalar* r00 = bw ? rho0_.c00.data() : r0;
    const scalar* K = K_->internal().data();
    const scalar* K0 = K0_.c0.data();
    const scalar* K00 = bw ? K0_.c00.data() : K0;
    // Moving mesh (Euler): the old level scaled by V0/V.
    const FvMeshView m = ctx_->mesh().view();
    Array<scalar> out(nc);
    scalar* o = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            o[c] = bw ? k.cell(c) * (k.c * r[c] * K[c] - k.c0 * r0[c] * K0[c] + k.c00 * r00[c] * K00[c])
                      : k.cell(c) * (r[c] * K[c] - r0[c] * K0[c] * m.V0[c] / m.V[c]);
        });
    return out;
}

void XiSolver::solveUnburntEnergy(bool finalIter) {
    // EauEqn.H: ddt(rho, hau) + mvConvection(phi, hau)
    //   + (fvc::ddt(rho, K) + fvc::div(phi, K)) rho/rhou - dpdt rho/rhou
    //   - laplacian(alphaEff, hau) == fvOptions
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    thermo_->updateUnburntBoundaries();
    fv::volScalarField& heu = thermo_->heu();
    const std::string hn = heu.name();
    fv::fvScalarMatrix E = fv::fvm::div(*phi_, heu, mvWeights_);
    addRhoDdt(E, heu);
    const fv::volScalarField rhou = thermo_->rhou();
    const Array<scalar> ddtK = ddtRhoK();
    const fv::DivScheme ks = schemes_.div("div(phi,K)");
    const fv::volScalarField divK =
        fv::fvc::div(*phi_, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
    Array<scalar> a(nc), bterm(nc);
    {
        const scalar* dk = ddtK.data();
        const scalar* vk = divK.internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* ru = rhou.internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        scalar* pa = a.data();
        scalar* pb = bterm.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                pa[c] = (dk[c] + vk[c]) * r[c] / ru[c];
                pb[c] = dp ? (-dp[c]) * r[c] / ru[c] : scalar(0);
            });
    }
    E.addSource(a, -1);
    E.addSource(bterm, -1);
    const fv::volScalarField alphaEff = thermo_->alphaEff(*alphat_);
    E -= fv::fvm::laplacian(alphaEff, heu, schemes_.laplacian("laplacian(alphaEff," + hn + ")"),
                            schemes_.grad("grad(" + hn + ")"));
    fvOptions_->addSup(E);
    fvOptions_->constrain(E);
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
    fvOptions_->correct(heu);
}

scalar XiSolver::stCorrection(const fv::volScalarField& b, const fv::surfaceScalarField& nf, scalar dMgb,
                              const fv::DivScheme& stScheme, const fv::GradScheme& gradB) {
    // StCorr.H: kernel area correction while igniting.
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells();
    scalar StCorr = 1;
    if (igniting()) {
        const scalar* bc = b.internal().data();
        const scalar Vk =
            parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return (1 - bc[c]) * m.V[c]; }));
        if (Vk > kSmall) {
            double Ak = 0;
            const io::Dictionary& cp = combustionDict_;
            switch (nGeometricD()) {
                case 3: {
                    const double sf = cp.get<double>("ignitionSphereFraction");
                    Ak = sf * 4.0 * kPi * std::pow(3.0 * Vk / (sf * 4.0 * kPi), 2.0 / 3.0);
                    break;
                }
                case 2: {
                    const double th = dimensioned(cp, "ignitionThickness");
                    const double cf = cp.get<double>("ignitionCircleFraction");
                    Ak = cf * kPi * th * std::sqrt(4.0 * Vk / (cf * th * kPi));
                    break;
                }
                default:
                    Ak = dimensioned(cp, "ignitionKernelArea");
                    break;
            }
            // mgb = div(nf, b, "div(phiSt,b)") - b div(nf) + dMgb
            const fv::volScalarField dnb = fv::fvc::div(nf, b, stScheme, gradB);
            const fv::volScalarField dn = fv::fvc::div(nf);
            const scalar* p1 = dnb.internal().data();
            const scalar* p2 = dn.internal().data();
            const scalar d = dMgb;
            const scalar AkEst = parallel::sum(
                parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return (p1[c] - bc[c] * p2[c] + d) * m.V[c]; }));
            const double r = Ak / AkEst;
            StCorr = static_cast<scalar>(std::max(std::min(r, 10.0), 1.0));
            log_ << "StCorr = " << num(StCorr) << "\n";
        }
    }

    return StCorr;
}

void XiSolver::addIgnition(fv::fvScalarMatrix& eqn, const fv::volScalarField& b, const fv::volScalarField& rhou) {
    // ignite.H: diag += strength V rhou/duration/(b + 0.001).
    if (ignite_) {
        for (IgnitionSite& s : sites_) {
            const double t = time_->value(), dt = time_->deltaT();
            const double dur = s.duration > dt ? double(s.duration) : dt;
            if (!(t - dt >= s.start && t - dt < s.start + dur + double(kSmall))) continue;
            // ignitionSite::cells(): on a moving mesh the cells are
            // found again at their first use in each time step.
            if (meshMoving() && s.timeIndex != time_->timeIndex()) findIgnitionCells(s);
            s.timeIndex = time_->timeIndex();
            const std::vector<scalar> bh = b.internal().toHost();
            const std::vector<scalar> rh = rhou.internal().toHost();
            std::vector<scalar> inc(s.cells.size());
            for (std::size_t i = 0; i < s.cells.size(); ++i) {
                const label c = s.cells[i];
                inc[i] = (s.strength * s.volumes[i] * rh[c] / s.duration) / (bh[c] + scalar(0.001));
            }
            if (s.cells.empty()) continue;
            Array<label> cl;
            cl.assign(s.cells);
            Array<scalar> ad;
            ad.assign(inc);
            const label* pc = cl.data();
            const scalar* pa = ad.data();
            scalar* D = eqn.ldu().diag().data();
            const label ncl = static_cast<label>(s.cells.size());
            parallel_for(
                1, VELA_LAMBDA(label) {
                    for (label i = 0; i < ncl; ++i) D[pc[i]] += pa[i];
                });
        }
    }
}

void XiSolver::solveB(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    fv::volScalarField& b = thermo_->Y(bIndex_);
    const fv::volScalarField rhou = thermo_->rhou();
    const fv::GradScheme gradB = schemes_.grad("grad(b)");

    // Flame normal: n = grad(b), mgb = |n| + dMgb.
    fv::volVectorField n = fv::fvc::grad(b, gradB);
    fv::volScalarField mgb = calcField(ctx, "mgb");
    {
        const Vec3* nc_ = n.internal().data();
        const Vec3* nb_ = n.boundary().data();
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = mag(nc_[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = mag(nb_[i]); });
    }
    scalar dMgb;
    {
        // 1e-3 weightedAverage(b c mgb)/(weightedAverage(b c) + SMALL) + SMALL.
        const scalar* bc = b.internal().data();
        const scalar* mc = mgb.internal().data();
        scalar sums[3];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c]) * mc[c]); });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c])); });
        sums[2] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 3);
        dMgb = scalar(1e-3) * (sums[0] / sums[2]) / ((sums[1] / sums[2]) + kSmall) + kSmall;
    }
    {
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        const scalar d = dMgb;
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] += d; });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] += d; });
    }
    // Face unit normal of the flame: interpolate(n) with its normal
    // component replaced by snGrad(b), normalised; nf = Sf & nfVec.
    fv::surfaceScalarField nf(ctx, "nf", scalar(0));
    {
        const fv::surfaceVectorField nfI = fv::fvc::interpolate(n);
        const fv::surfaceScalarField sn = fv::fvc::snGrad(b, schemes_.snGrad("snGrad(b)"), gradB);
        const Vec3* pi = nfI.values().data();
        const scalar* ps = sn.values().data();
        scalar* o = nf.values().data();
        const scalar d = dMgb;
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const Vec3 Sh = m.Sf[f] / m.magSf[f];
                Vec3 w = pi[f];
                w = w + Sh * (ps[f] - dot(Sh, w));
                w = w / (mag(w) + d);
                o[f] = dot(m.Sf[f], w);
            });
    }
    {
        // n /= mgb
        Vec3* pc = n.internal().data();
        Vec3* pb = n.boundary().data();
        const scalar* mc = mgb.internal().data();
        const scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = pc[c] / mc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = pb[i] / mb[i]; });
        n.updateGhosts();
    }

    const fv::DivScheme stScheme = schemes_.div("div(phiSt,b)");
    const scalar StCorr = stCorrection(b, nf, dMgb, stScheme, gradB);

    // phiSt = interpolate(rhou StCorr Su Xi) nf
    fv::surfaceScalarField phiSt(ctx, "phiSt", scalar(0));
    {
        fv::volScalarField F = calcField(ctx, "rhouStSuXi");
        const scalar* rc = rhou.internal().data();
        const scalar* rb = rhou.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        const scalar* xc = Xi_->internal().data();
        const scalar* xb = Xi_->boundary().data();
        scalar* oc = F.internal().data();
        scalar* ob = F.boundary().data();
        const scalar k = StCorr;
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * k * sc[c] * xc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * k * sb[i] * xb[i]; });
        F.updateGhosts();
        const fv::surfaceScalarField Fi = fv::fvc::interpolate(F);
        const scalar* pf = Fi.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? pf[f] * pn[f] : scalar(0); });
    }
    {
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        const scalar* pr = rf.values().data();
        const scalar* ps = phiSt.values().data();
        const scalar co = parallel::max(parallel_max<scalar>(
            nFaces,
            VELA_LAMBDA(label f) {
                return v.active(f) ? m.deltaCoeffs[f] * std::abs(ps[f]) / (pr[f] * m.magSf[f]) : scalar(0);
            },
            scalar(0)));
        log_ << "Max St-Courant Number = " << num(co * time_->deltaT()) << "\n";
    }

    const fv::volScalarField alphaEff = thermo_->alphaEff(*alphat_);
    const fv::LaplacianScheme lapB = schemes_.laplacian("laplacian(alphaEff,b)");
    // bEqn: ddt(rho, b) + mvConvection(phi, b) + div(phiSt, b)
    //   - Sp(div(phiSt), b) - laplacian(alphaEff, b) == fvOptions
    {
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, b, mvWeights_);
        addRhoDdt(eqn, b);
        eqn += fv::fvm::div(phiSt, b, stScheme, gradB);
        const fv::volScalarField dSt = fv::fvc::div(phiSt);
        eqn -= fv::fvm::Sp(dSt.internal(), b);
        eqn -= fv::fvm::laplacian(alphaEff, b, lapB, gradB);
        fvOptions_->addSup(eqn);
        addIgnition(eqn, b, rhou);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "b", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "bFinal" : "b")));
        fvOptions_->correct(b);
    }
    {
        const scalar* bc = b.internal().data();
        const scalar mn = -parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -bc[c]; }, -std::numeric_limits<scalar>::max()));
        log_ << "min(b) = " << num(mn) << "\n";
    }

    // Turbulence quantities of the flame speed correlations.
    const fv::volScalarField& kF = *turbulence_->findField("k");
    // LES kEqn: epsilon from k and the filter width.
    const auto* kEqn = dynamic_cast<const models::KEqn*>(turbulence_.get());
    std::optional<fv::volScalarField> epsLes;
    if (kEqn) epsLes.emplace(kEqn->epsilon());
    const fv::volScalarField& epsF = kEqn ? *epsLes : *turbulence_->findField("epsilon");
    const fv::volScalarField muu = thermo_->muu();
    fv::volScalarField up = calcField(ctx, "up"), tauEta = calcField(ctx, "tauEta"), Reta = calcField(ctx, "Reta");
    {
        const scalar uc = uPrimeCoef_;
        const scalar uc3 = std::pow(uPrimeCoef_, scalar(3));
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* k = cells ? kF.internal().data() : kF.boundary().data();
            const scalar* e = cells ? epsF.internal().data() : epsF.boundary().data();
            const scalar* mu = cells ? muu.internal().data() : muu.boundary().data();
            const scalar* ru = cells ? rhou.internal().data() : rhou.boundary().data();
            scalar* pu = cells ? up.internal().data() : up.boundary().data();
            scalar* pt = cells ? tauEta.internal().data() : tauEta.boundary().data();
            scalar* pr = cells ? Reta.internal().data() : Reta.boundary().data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    const scalar u = uc * std::sqrt((scalar(2) / scalar(3)) * k[i]);
                    const scalar eps = uc3 * e[i];
                    const scalar te = std::sqrt(mu[i] / (ru[i] * eps));
                    pu[i] = u;
                    pt[i] = te;
                    pr[i] = u / (std::sqrt(eps * te) + scalar(1e-8));
                });
        }
    }

    // phiXi = phiSt - interpolate(laplacian(alphaEff, b)/mgb) nf
    //       + interpolate(rho) interpolate(Su (1/Xi - Xi)) nf
    fv::surfaceScalarField phiXi(ctx, "phiXi", scalar(0));
    {
        const fv::volScalarField lap = fv::fvc::laplacian(alphaEff, b, lapB, gradB);
        fv::volScalarField q = calcField(ctx, "lapByMgb"), w = calcField(ctx, "SuXiTerm");
        const scalar* lc = lap.internal().data();
        const scalar* lb = lap.boundary().data();
        const scalar* mc = mgb.internal().data();
        const scalar* mb = mgb.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        const scalar* xc = Xi_->internal().data();
        const scalar* xb = Xi_->boundary().data();
        scalar* qc = q.internal().data();
        scalar* qb = q.boundary().data();
        scalar* wc = w.internal().data();
        scalar* wb = w.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                qc[c] = lc[c] / mc[c];
                wc[c] = sc[c] * (scalar(1) / xc[c] - xc[c]);
            });
        parallel_for(
            nb, VELA_LAMBDA(label i) {
                qb[i] = lb[i] / mb[i];
                wb[i] = sb[i] * (scalar(1) / xb[i] - xb[i]);
            });
        q.updateGhosts();
        w.updateGhosts();
        const fv::surfaceScalarField qi = fv::fvc::interpolate(q);
        const fv::surfaceScalarField wi = fv::fvc::interpolate(w);
        const fv::surfaceScalarField ri = fv::fvc::interpolate(*rho_);
        const scalar* pq = qi.values().data();
        const scalar* pw = wi.values().data();
        const scalar* pr = ri.values().data();
        const scalar* ps = phiSt.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiXi.values().data();
        parallel_for(
            nFaces,
            VELA_LAMBDA(label f) { o[f] = v.active(f) ? (ps[f] - pq[f] * pn[f]) + pr[f] * pw[f] * pn[f] : scalar(0); });
    }

    // Strain rates: sigmat of Ut = U + Su Xi n, sigmas of U and Su n.
    fv::volScalarField sigmat = calcField(ctx, "sigmat"), sigmas = calcField(ctx, "sigmas");
    {
        fv::volVectorField Ut = calcVector(ctx, "(U+((Su*Xi)*n))");
        fv::volVectorField Sun = calcVector(ctx, "(Su*n)");
        {
            const Vec3* uc = U_->internal().data();
            const Vec3* ub = U_->boundary().data();
            const Vec3* pnc = n.internal().data();
            const Vec3* pnb = n.boundary().data();
            const scalar* sc = Su_->internal().data();
            const scalar* sb = Su_->boundary().data();
            const scalar* xc = Xi_->internal().data();
            const scalar* xb = Xi_->boundary().data();
            Vec3* tc = Ut.internal().data();
            Vec3* tb = Ut.boundary().data();
            Vec3* sn = Sun.internal().data();
            Vec3* snb = Sun.boundary().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    tc[c] = uc[c] + (sc[c] * xc[c]) * pnc[c];
                    sn[c] = sc[c] * pnc[c];
                });
            parallel_for(
                nb, VELA_LAMBDA(label i) {
                    tb[i] = ub[i] + (sb[i] * xb[i]) * pnb[i];
                    snb[i] = sb[i] * pnb[i];
                });
            Ut.updateGhosts();
            Sun.updateGhosts();
        }
        const auto linearDiv = [&](const fv::volVectorField& f, const std::string& term) {
            const fv::DivScheme ds = schemes_.div(term);
            if (ds.interp.kind != fv::Interp::linear || ds.bounded)
                io::refuse("fvSchemes", term + ": only Gauss linear is supported");
            return fv::fvc::div(fv::fvc::flux(f));
        };
        const fv::volScalarField divUt = linearDiv(Ut, "div((U+((Su*Xi)*n)))");
        const fv::volTensorField gradUt = fv::fvc::grad(Ut, schemes_.grad("grad((U+((Su*Xi)*n)))"));
        const fv::volScalarField divU = linearDiv(*U_, "div(U)");
        const fv::volTensorField gradU = fv::fvc::grad(*U_, schemes_.grad("grad(U)"));
        const fv::volScalarField divSn = linearDiv(Sun, "div((Su*n))");
        const fv::volTensorField gradSn = fv::fvc::grad(Sun, schemes_.grad("grad((Su*n))"));
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const Vec3* pn = cells ? n.internal().data() : n.boundary().data();
            const scalar* xi = cells ? Xi_->internal().data() : Xi_->boundary().data();
            const scalar* dut = cells ? divUt.internal().data() : divUt.boundary().data();
            const Tensor* gut = cells ? gradUt.internal().data() : gradUt.boundary().data();
            const scalar* du = cells ? divU.internal().data() : divU.boundary().data();
            const Tensor* gu = cells ? gradU.internal().data() : gradU.boundary().data();
            const scalar* dsn = cells ? divSn.internal().data() : divSn.boundary().data();
            const Tensor* gsn = cells ? gradSn.internal().data() : gradSn.boundary().data();
            scalar* st = cells ? sigmat.internal().data() : sigmat.boundary().data();
            scalar* ss = cells ? sigmas.internal().data() : sigmas.boundary().data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    const Vec3 nn = pn[i];
                    const scalar n2 = dot(nn, nn);
                    st[i] = n2 * dut[i] - dot(dot(nn, gut[i]), nn);
                    ss[i] = (n2 * du[i] - dot(dot(nn, gu[i]), nn)) / xi[i] +
                            (n2 * dsn[i] - dot(dot(nn, gsn[i]), nn)) * (xi[i] + scalar(1)) / (2 * xi[i]);
                });
        }
    }

    // Laminar flame speeds: unstrained Su0 and in equilibrium with the
    // strain SuInf = Su0 max(1 - sigmas/sigmaExt, 0.01).
    const fv::volScalarField Su0 = laminarFlameSpeed();
    fv::volScalarField SuInf = calcField(ctx, "SuInf");
    {
        const scalar se = sigmaExt_;
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* s0 = cells ? Su0.internal().data() : Su0.boundary().data();
            const scalar* ss = cells ? sigmas.internal().data() : sigmas.boundary().data();
            scalar* o = cells ? SuInf.internal().data() : SuInf.boundary().data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    const scalar x = scalar(1) - ss[i] / se;
                    o[i] = s0[i] * (x > scalar(0.01) ? x : scalar(0.01));
                });
        }
    }
    if (SuModel_ == "unstrained") {
        forceAssign(*Su_, Su0.internal(), Su0.boundary());
    } else if (SuModel_ == "equilibrium") {
        forceAssign(*Su_, SuInf.internal(), SuInf.boundary());
    } else {
        // Transport of the strained laminar flame speed.
        fv::volScalarField& Su = *Su_;
        Array<scalar> Rc(nc), sA(nc), sB(nc);
        {
            const scalar* ss = sigmas.internal().data();
            const scalar* si = SuInf.internal().data();
            const scalar* s0 = Su0.internal().data();
            const scalar* su = Su.internal().data();
            const scalar* r = rho_->internal().data();
            scalar* pR = Rc.data();
            scalar* pa = sA.data();
            scalar* pb = sB.data();
            const scalar smin = SuMin_, se = sigmaExt_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar d = s0[c] - si[c];
                    const scalar rc = (ss[c] * si[c] * d + smin * smin * se) / (d * d + smin * smin);
                    pR[c] = rc;
                    pa[c] = -r[c] * rc * s0[c] / su[c];
                    pb[c] = r[c] * (ss[c] + rc);
                });
        }
        fv::surfaceScalarField flux(ctx, "(phi+phiXi)", scalar(0));
        {
            const scalar* p1 = phi_->values().data();
            const scalar* p2 = phiXi.values().data();
            scalar* o = flux.values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = p1[f] + p2[f]; });
        }
        fv::fvScalarMatrix eqn = fv::fvm::div(flux, Su, schemes_.div("div(phiXi,Su)"), schemes_.grad("grad(Su)"));
        addRhoDdt(eqn, Su);
        const fv::volScalarField dXi = fv::fvc::div(phiXi);
        eqn -= fv::fvm::Sp(dXi.internal(), Su);
        eqn += fv::fvm::SuSp(sA, Su);
        eqn += fv::fvm::SuSp(sB, Su);
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "Su", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "SuFinal" : "Su")));
        fvOptions_->correct(Su);
        clampField(Su, SuMin_, SuMax_);
    }

    // Flame wrinkling.
    if (XiModel_ == "algebraic") {
        fv::volScalarField X = calcField(ctx, "Xi");
        const scalar sh = XiShapeCoef_, xc = XiCoef_, smin = SuMin_;
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* bb = cells ? b.internal().data() : b.boundary().data();
            const scalar* u = cells ? up.internal().data() : up.boundary().data();
            const scalar* s = cells ? Su_->internal().data() : Su_->boundary().data();
            const scalar* re = cells ? Reta.internal().data() : Reta.boundary().data();
            scalar* o = cells ? X.internal().data() : X.boundary().data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    o[i] = scalar(1) + (scalar(1) + (2 * sh) * (scalar(0.5) - bb[i])) * xc *
                                           std::sqrt(u[i] / (s[i] + smin)) * re[i];
                });
        }
        forceAssign(*Xi_, X.internal(), X.boundary());
    } else if (XiModel_ == "transport") {
        fv::volScalarField& Xi = *Xi_;
        Array<scalar> rhoR(nc), spRG(nc), spSig(nc), XiEq(nc);
        {
            const scalar* bb = b.internal().data();
            const scalar* u = up.internal().data();
            const scalar* s = Su_->internal().data();
            const scalar* re = Reta.internal().data();
            const scalar* te = tauEta.internal().data();
            const scalar* r = rho_->internal().data();
            const scalar* st = sigmat.internal().data();
            const scalar* ss = sigmas.internal().data();
            scalar* pR = rhoR.data();
            scalar* pG = spRG.data();
            scalar* pS = spSig.data();
            scalar* pE = XiEq.data();
            const scalar sh = XiShapeCoef_, xc = XiCoef_, smin = SuMin_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar XiEqStar = scalar(1.001) + xc * std::sqrt(u[c] / (s[c] + smin)) * re[c];
                    scalar bl = bb[c] > 0 ? bb[c] : scalar(0);
                    bl = bl < 1 ? bl : scalar(1);
                    const scalar xe =
                        scalar(1.001) + (scalar(1) + (2 * sh) * (scalar(0.5) - bl)) * (XiEqStar - scalar(1.001));
                    const scalar Gstar = scalar(0.28) / te[c];
                    const scalar R = Gstar * XiEqStar / (XiEqStar - scalar(1));
                    const scalar G = R * (xe - scalar(1.001)) / xe;
                    pR[c] = r[c] * R;
                    pG[c] = r[c] * (R - G);
                    const scalar dsig = st[c] - ss[c];
                    pS[c] = r[c] * (dsig > 0 ? dsig : scalar(0));
                    pE[c] = xe;
                });
        }
        fv::surfaceScalarField flux(ctx, "(phi+phiXi)", scalar(0));
        {
            const scalar* p1 = phi_->values().data();
            const scalar* p2 = phiXi.values().data();
            scalar* o = flux.values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = p1[f] + p2[f]; });
        }
        // ddt(rho, Xi) + div(phi + phiXi, Xi) - Sp(div(phiXi), Xi)
        //   == rho R - Sp(rho (R - G), Xi) - Sp(rho max(sigmat - sigmas, 0), Xi)
        fv::fvScalarMatrix eqn = fv::fvm::div(flux, Xi, schemes_.div("div(phiXi,Xi)"), schemes_.grad("grad(Xi)"));
        addRhoDdt(eqn, Xi);
        const fv::volScalarField dXi = fv::fvc::div(phiXi);
        eqn -= fv::fvm::Sp(dXi.internal(), Xi);
        eqn.addSource(rhoR, 1);
        eqn += fv::fvm::Sp(spRG, Xi);
        eqn += fv::fvm::Sp(spSig, Xi);
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "Xi", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "XiFinal" : "Xi")));
        fvOptions_->correct(Xi);
        clampField(Xi, scalar(1), std::numeric_limits<scalar>::max());
        const scalar* xc = Xi.internal().data();
        const scalar* xe = XiEq.data();
        const scalar mx = parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return xc[c]; }, -std::numeric_limits<scalar>::max()));
        const scalar me = parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return xe[c]; }, -std::numeric_limits<scalar>::max()));
        log_ << "max(Xi) = " << num(mx) << "\nmax(XiEq) = " << num(me) << "\n";
    }
    {
        const scalar* bc = b.internal().data();
        scalar s[2];
        s[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (1 - bc[c]); });
        s[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(s, 2);
        log_ << "Combustion progress = " << num(100 * s[0] / s[1]) << "%\n";
    }
    // St = Xi Su
    {
        const scalar* xc = Xi_->internal().data();
        const scalar* xb = Xi_->boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        scalar* oc = St_->internal().data();
        scalar* ob = St_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = xc[c] * sc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = xb[i] * sb[i]; });
    }
    profileMark("b equation");
}

const fv::volScalarField* XiSolver::findExtraScalarField(const std::string& name) const {
    if (name == "Xi" && Xi_) return Xi_.get();
    if (name == "Su" && Su_) return Su_.get();
    return CompressibleSolver::findExtraScalarField(name);
}

void XiSolver::addWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*Xi_, XiData_));
    data.push_back(toFieldData(*Su_, SuData_));
    data.push_back(toFieldData(*St_, dimensions(0, 1, -1)));
    data.push_back(thermo_->TuWriteData());
}

void XiSolver::step() {
    clearSolverRecords();
    if (meshMoving() && !engine_ && algorithmDict().getOrDefault<bool>("correctPhi", true)) storeDivRhoU();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    Xi_->storeOldTime();
    Su_->storeOldTime();
    thermo_->heu().storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    if (engine_) {
        moveEngineMesh();
    } else if (meshMoving()) {
        // XiDyMFoam: the mesh moves once per step, before the continuity
        // equation and outside the PIMPLE loop (so never as its final
        // iteration); correctPhi (default on) maps the flux with divrhoU
        // from the mesh before the move.
        const bool correctPhi = d.getOrDefault<bool>("correctPhi", true);
        d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
        moveMesh(correctPhi, false);
        profileMark("mesh motion");
    }
    solveContinuity();
    const bool ign = ignited();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        computeMultivariateWeights();
        if (ftIndex_ >= 0) solveFt(final);
        if (ign) solveB(final);
        if (ign) solveUnburntEnergy(final);
        heConvectionWeights_ = &mvWeights_;
        solveEnergy(final);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        if (!ign) thermo_->setUnburntToEnergy();
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    if (engine_) writeEngineSummary(&thermo_->Y(bIndex_));
    rhoFromThermo();
}

int XiSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        if (engine_)
            log_ << "Crank angle = " << num(engineTheta()) << " CA-deg\n";
        else
            log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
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
