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
#include "vela/linalg/vector_ops.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// The values of f at the given cells (in their order), copied to the host
// without the rest of the field.
std::vector<scalar> cellValues(const Array<scalar>& f, const std::vector<label>& cells) {
    if (cells.empty()) return {};
    Array<label> cl;
    cl.assign(cells);
    Array<scalar> out(static_cast<label>(cells.size()));
    const label* pc = cl.data();
    const scalar* pf = f.data();
    scalar* po = out.data();
    parallel_for(static_cast<label>(cells.size()), VELA_LAMBDA(label i) { po[i] = pf[pc[i]]; });
    return out.toHost();
}

constexpr scalar kSmall = scalar(1e-15);  // OpenFOAM SMALL (double)
// OpenFOAM Foundation's small: the double epsilon.
constexpr scalar kSmall13 = scalar(2.220446049250313080847e-16);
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
// Yres = 0 (OpenFOAM 13 with egr: Yres = egr), SuRef = W phi^eta
// exp(-xi (phi - 1.075)^2) for phi > SMALL.
VELA_HD inline scalar guldersSu(scalar W, scalar eta, scalar xi, scalar f, scalar alpha, scalar beta, scalar p,
                                scalar Tu, scalar phi, scalar small, scalar Yres = 0) {
    const scalar d = phi - scalar(1.075);
    const scalar ref = phi > small ? W * std::pow(phi, eta) * std::exp(-xi * (d * d)) : scalar(0);
    return ref * std::pow(Tu / scalar(300), alpha) * std::pow(p / scalar(1.013e5), beta) * (1 - f * Yres);
}

// RaviPetersen: polynomials in the equivalence ratio per (equivalence-ratio
// interval, pressure point), linear in pressure between the points.
// interval(): below the first point index 0, weight 0, limit the first
// point (out of range); above the last index n - 2, weight 1, limit the
// last point; else the interval holding x and its weight.
VELA_HD inline bool rpInterval(const scalar* x, label n, scalar v, label& i, scalar& w, scalar& lim) {
    if (v < x[0]) {
        i = 0;
        w = 0;
        lim = x[0];
        return false;
    }
    if (v > x[n - 1]) {
        i = n - 2;
        w = 1;
        lim = x[n - 1];
        return false;
    }
    for (i = 0; v > x[i + 1]; ++i) {
    }
    w = (v - x[i]) / (x[i + 1] - x[i]);
    lim = v;
    return true;
}

VELA_HD inline scalar rpPoly(const scalar* c, label n, scalar x) {
    scalar xp = 1, y = 0;
    for (label i = 0; i < n; ++i) {
        y += c[i] * xp;
        xp *= x;
    }
    return y;
}

VELA_HD inline scalar rpDPoly(const scalar* c, label n, scalar x) {
    scalar xp = 1, y = 0;
    for (label i = 1; i < n; ++i) {
        y += (scalar(i) * c[i]) * xp;
        xp *= x;
    }
    return y;
}

// Su0(EqR, p, Tu): inside the equivalence-ratio range alpha(EqR) (Tu/TRef)^beta(EqR),
// outside a linear extrapolation from the range limit, clipped at 0.
VELA_HD inline scalar raviPetersenSu(const scalar* pp, label np, const scalar* eq, label neq, const scalar* A,
                                     const label* aOff, const label* aLen, const scalar* B, const label* bOff,
                                     const label* bLen, scalar TRef, scalar EqR, scalar p, scalar Tu) {
    label ie = 0, ip = 0;
    scalar we = 0, wp = 0, eLim = 0, pLim = 0;
    const bool inRange = rpInterval(eq, neq, EqR, ie, we, eLim);
    rpInterval(pp, np, p, ip, wp, pLim);
    scalar Su = 0;
    for (label k = 0; k < 2; ++k) {
        const label j = ie * np + ip + k;
        const scalar* a = A + aOff[j];
        const scalar* b = B + bOff[j];
        scalar s;
        if (inRange) {
            s = rpPoly(a, aLen[j], EqR) * std::pow(Tu / TRef, rpPoly(b, bLen[j], EqR));
        } else {
            const scalar a0 = rpPoly(a, aLen[j], eLim);
            const scalar da = rpDPoly(a, aLen[j], eLim);
            const scalar db = rpDPoly(b, bLen[j], eLim);
            const scalar tb = std::pow(Tu / TRef, rpPoly(b, bLen[j], eLim));
            const scalar v = tb * (a0 + (da + (a0 * std::log(Tu / TRef)) * db) * (EqR - eLim));
            s = v > 0 ? v : scalar(0);
        }
        Su += (1 - wp) * s;
        wp = 1 - wp;
    }
    return Su;
}

// Equivalence ratio from the mixture fraction: stoic ft/max(1 - ft, SMALL).
VELA_HD inline scalar equivalenceRatioOf(scalar stoic, scalar ft, scalar small) {
    const scalar d = 1 - ft;
    return stoic * ft / (d > small ? d : small);
}

// OpenFOAM 13 with exhaust gas: stoic ft/max(1 - ft - egr, small).
VELA_HD inline scalar equivalenceRatioOf(scalar stoic, scalar ft, scalar egr, scalar small) {
    const scalar d = 1 - ft - egr;
    return stoic * ft / (d > small ? d : small);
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
        if (ts.species[i] == "fu") fuIndex_ = static_cast<label>(i);
        if (ts.species[i] == "egr") egrIndex_ = static_cast<label>(i);
    }
    foundation13_ = io::foundationDialect();
    if (foundation13_) {
        if (engine_ || pdr)
            io::refuse("solver",
                       "XiFluid: engine meshes (constant/engineGeometry) are not supported for OpenFOAM 13 "
                       "cases; the multiValveEngine mover is");
        // OpenFOAM 13 isothermalFluid: rhoPimpleFoam's pressure corrector,
        // alphat set at the start of each PIMPLE iteration.
        legacyPressure_ = false;
        xiPressure_ = false;
        alphatAtPredict_ = foundationStress_;
        readFoundation13();
        return;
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
        const std::string fuel = cp.get<std::string>("fuel");
        const io::Dictionary* rc = cp.findDict("RaviPetersenCoeffs");
        readRaviPetersen((rc ? *rc : cp).subDict(fuel));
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
    if (fuIndex_ >= 0) fields.push_back(&thermo_->Y(fuIndex_));
    if (egrIndex_ >= 0) fields.push_back(&thermo_->Y(egrIndex_));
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
        // Cells only: the boundary values stay 0 (calculated, as OpenFOAM).
        const scalar* pp = rpP_.data();
        const scalar* eq = rpEqR_.data();
        const scalar* A = rpA_.data();
        const scalar* B = rpB_.data();
        const label* ao = rpAOff_.data();
        const label* al = rpALen_.data();
        const label* bo = rpBOff_.data();
        const label* bl = rpBLen_.data();
        const label np = rpP_.size(), neq = rpEqR_.size();
        const scalar TRef = rpTRef_;
        const scalar* pc = thermoPressure().internal().data();
        const scalar* Tc = thermo_->Tu().internal().data();
        const scalar* fc = ftIndex_ >= 0 ? thermo_->Y(ftIndex_).internal().data() : nullptr;
        const scalar phi0 = equivalenceRatio_;
        const scalar stoic = thermo_->settings().stoicRatio;
        const scalar small = foundation13_ ? kSmall13 : kSmall;
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const scalar phi = fc ? equivalenceRatioOf(stoic, fc[c], small) : phi0;
                oc[c] = raviPetersenSu(pp, np, eq, neq, A, ao, al, B, bo, bl, TRef, phi, pc[c], Tc[c]);
            });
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
    const scalar small = foundation13_ ? kSmall13 : kSmall;
    if (hasFt && egrIndex_ >= 0) {
        // OpenFOAM 13 with ft and egr: phi = stoic ft/max(1 - ft - egr,
        // small), Yres = egr.
        const scalar* ec = thermo_->Y(egrIndex_).internal().data();
        const scalar* eb = thermo_->Y(egrIndex_).boundary().data();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const scalar phi = equivalenceRatioOf(stoic, fc[c], ec[c], small);
                oc[c] = guldersSu(W, eta, xi, f, al, be, pc[c], Tc[c], phi, small, ec[c]);
            });
        parallel_for(
            ctx.nBoundaryFaces(), VELA_LAMBDA(label b) {
                const scalar phi = equivalenceRatioOf(stoic, fb[b], eb[b], small);
                ob[b] = guldersSu(W, eta, xi, f, al, be, pb[b], Tb[b], phi, small, eb[b]);
            });
        return Su0;
    }
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            const scalar phi = fc ? equivalenceRatioOf(stoic, fc[c], small) : phi0;
            oc[c] = guldersSu(W, eta, xi, f, al, be, pc[c], Tc[c], phi, small);
        });
    parallel_for(
        ctx.nBoundaryFaces(), VELA_LAMBDA(label b) {
            const scalar phi = fb ? equivalenceRatioOf(stoic, fb[b], small) : phi0;
            ob[b] = guldersSu(W, eta, xi, f, al, be, pb[b], Tb[b], phi, small);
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
            const std::vector<scalar> bh = cellValues(b.internal(), s.cells);
            const std::vector<scalar> rh = cellValues(rhou.internal(), s.cells);
            std::vector<scalar> inc(s.cells.size());
            for (std::size_t i = 0; i < s.cells.size(); ++i)
                inc[i] = (s.strength * s.volumes[i] * rh[i] / s.duration) / (bh[i] + scalar(0.001));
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
            if (ds.interp.kind != fv::Interp::linear || ds.interp.skewCorrected || ds.bounded)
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
    if (foundation13_) {
        // OpenFOAM 13 writes Xi with the transport model, Su with the
        // linearEquilibrium and transport models.
        if (writeXi13_)
            data.push_back(XiData_.name.empty() ? toFieldData(*Xi_, dimensions(0, 0, 0)) : toFieldData(*Xi_, XiData_));
        if (writeSu13_)
            data.push_back(SuData_.name.empty() ? toFieldData(*Su_, dimensions(0, 1, -1)) : toFieldData(*Su_, SuData_));
        data.push_back(thermo_->TuWriteData());
        return;
    }
    data.push_back(toFieldData(*Xi_, XiData_));
    data.push_back(toFieldData(*Su_, SuData_));
    data.push_back(toFieldData(*St_, dimensions(0, 1, -1)));
    data.push_back(thermo_->TuWriteData());
}

void XiSolver::snapshotExtraData(std::vector<io::FieldData>& data) const {
    CompressibleSolver::snapshotExtraData(data);
    data.push_back(XiData_.name.empty() ? toFieldData(*Xi_, dimensions(0, 0, 0)) : toFieldData(*Xi_, XiData_));
    data.push_back(SuData_.name.empty() ? toFieldData(*Su_, dimensions(0, 1, -1)) : toFieldData(*Su_, SuData_));
    data.push_back(thermo_->TuWriteData());
}

void XiSolver::step() {
    if (foundation13_) {
        step13();
        return;
    }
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
    if (!resuming_) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(true, co);
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // A solver rebuilt on a swapped mesh (meshToMesh) continues this
            // time step.
            resuming_ = false;
        } else {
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
            // OpenFOAM 13 swaps meshes before the step (isothermalFluid preSolve).
            if (changeMeshToMesh()) return 0;  // rebuilt on the new mesh
        }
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

// ================================================== OpenFOAM 13 XiFluid

namespace {

// The value of `key` in a coefficient dictionary: plain, dimensioned or
// "key key [dims] value".
scalar coeff13(const io::Dictionary& d, const std::string& key) { return dimensioned(d, key); }

scalar coeff13(const io::Dictionary& d, const std::string& key, scalar def) {
    return d.found(key) ? dimensioned(d, key) : def;
}

// OpenFOAM's optionalSubDict(name): the subdictionary if there is one.
// A pointer, not a reference: the name is often a temporary.
const io::Dictionary* optionalSub(const io::Dictionary& d, const std::string& name) {
    const io::Dictionary* s = d.findDict(name);
    return s ? s : &d;
}

}  // namespace

void XiSolver::readRaviPetersen(const io::Dictionary& d) {
    using List3 = std::vector<std::vector<std::vector<double>>>;
    const std::vector<double> pp = d.get<std::vector<double>>("pPoints");
    const std::vector<double> eq = d.get<std::vector<double>>("EqRPoints");
    const List3 alpha = d.get<List3>("alpha");
    const List3 beta = d.get<List3>("beta");
    rpTRef_ = static_cast<scalar>(d.get<double>("TRef"));
    const auto monotonic = [&](const std::vector<double>& x, const char* what) {
        for (std::size_t i = 1; i < x.size(); ++i)
            if (x[i] <= x[i - 1])
                throw std::runtime_error(d.sourceName() + ": RaviPetersen data points for the " + what +
                                         " do not increase monotonically");
        if (x.size() < 2) throw std::runtime_error(d.sourceName() + ": RaviPetersen needs two " + what + " points");
    };
    monotonic(eq, "equivalenceRatio");
    monotonic(pp, "pressure");
    const auto flatten = [&](const List3& x, const char* what, Array<scalar>& v, Array<label>& off, Array<label>& len) {
        bool ok = x.size() == eq.size() - 1;
        for (const auto& xi : x) {
            ok = ok && xi.size() == pp.size();
            for (const auto& xij : xi) ok = ok && xij.size() == xi.front().size();
        }
        if (!ok) throw std::runtime_error(d.sourceName() + ": inconsistent size of " + what + " coefficients array");
        std::vector<scalar> vals;
        std::vector<label> o, l;
        for (const auto& xi : x)
            for (const auto& xij : xi) {
                o.push_back(static_cast<label>(vals.size()));
                l.push_back(static_cast<label>(xij.size()));
                for (double c : xij) vals.push_back(static_cast<scalar>(c));
            }
        v.assign(vals);
        off.assign(o);
        len.assign(l);
    };
    flatten(alpha, "alpha", rpA_, rpAOff_, rpALen_);
    flatten(beta, "beta", rpB_, rpBOff_, rpBLen_);
    std::vector<scalar> p(pp.begin(), pp.end()), e(eq.begin(), eq.end());
    rpP_.assign(p);
    rpEqR_.assign(e);
}

void XiSolver::readFoundation13() {
    const fv::FvContext& ctx = *ctx_;
    const std::string file = case_.constantDir() + "/combustionProperties";
    combustionDict_ = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& cp = combustionDict_;
    // laminarFlameSpeed { model unstrained|linearEquilibrium|transport|uniformConstant; ... }
    {
        const io::Dictionary& sd = cp.subDict("laminarFlameSpeed");
        su13_ = sd.get<std::string>("model");
        const io::Dictionary& c = *optionalSub(sd, su13_ + "Coeffs");
        if (su13_ == "uniformConstant") {
            suConst13_ = coeff13(c, "Su");
        } else if (su13_ == "unstrained" || su13_ == "linearEquilibrium" || su13_ == "transport") {
            if (su13_ != "unstrained") sigmaExt13_ = coeff13(c, "sigmaExt");
            // laminarFlameSpeed::New: constant or Gulder, its coefficients in
            // <model>Coeffs and then the fuel's subdictionary.
            const io::Dictionary& u = c.subDict("unstrainedLaminarFlameSpeed");
            const std::string m = u.get<std::string>("model");
            const io::Dictionary& uc =
                *optionalSub(*optionalSub(u, m + "Coeffs"), u.getOrDefault<std::string>("fuel", "unknown"));
            if (ftIndex_ < 0) equivalenceRatio_ = dimensioned(u, "equivalenceRatio");
            if (m == "constant") {
                flameSpeedModel_ = "constant";
                SuConst_ = dimensioned(uc, "Su");
            } else if (m == "Gulder") {
                flameSpeedModel_ = "Gulders";
                gW_ = static_cast<scalar>(uc.get<double>("W"));
                gEta_ = static_cast<scalar>(uc.get<double>("eta"));
                gXi_ = static_cast<scalar>(uc.get<double>("xi"));
                gF_ = static_cast<scalar>(uc.get<double>("f"));
                gAlpha_ = static_cast<scalar>(uc.get<double>("alpha"));
                gBeta_ = static_cast<scalar>(uc.get<double>("beta"));
            } else if (m == "RaviPetersen") {
                // OpenFOAM 13's RaviPetersen stops on exhaust gas (egr).
                if (egrIndex_ >= 0)
                    io::refuse("combustionProperties",
                               "unstrainedLaminarFlameSpeed RaviPetersen with egr (OpenFOAM 13 refuses it too)");
                flameSpeedModel_ = "RaviPetersen";
                readRaviPetersen(uc);
            } else {
                io::refuse("combustionProperties",
                           "unstrainedLaminarFlameSpeed model " + m + " (constant, Gulder, RaviPetersen)");
            }
        } else {
            io::refuse("combustionProperties", "laminarFlameSpeed model " + su13_ +
                                                   " (unstrained, linearEquilibrium, transport, uniformConstant)");
        }
    }
    // flameWrinkling { model uniformConstant|equilibrium|transport; equilibrium {...} profile {...}
    // generationRate {...} }
    {
        const io::Dictionary& xd = cp.subDict("flameWrinkling");
        xi13_ = xd.get<std::string>("model");
        const io::Dictionary& c = *optionalSub(xd, xi13_ + "Coeffs");
        if (xi13_ == "uniformConstant") {
            // Its Db is rho nuEff, which the energy equations would use too.
            io::refuse("combustionProperties", "flameWrinkling model uniformConstant is not supported yet");
        } else if (xi13_ == "equilibrium" || xi13_ == "transport") {
            const io::Dictionary& ed = c.subDict("equilibrium");
            xiEq13_ = ed.get<std::string>("model");
            const io::Dictionary& ec = *optionalSub(ed, xiEq13_ + "Coeffs");
            if (xiEq13_ == "constant") {
                xiEqConst13_ = coeff13(ec, "XiEq");
            } else if (xiEq13_ == "Gulder") {
                xiEqCoeff13_ = coeff13(ec, "XiEqCoeff", xiEqCoeff13_);
                xiEqSuMin13_ = coeff13(ec, "SuMin", -1);
            } else {
                io::refuse("combustionProperties",
                           "flameWrinkling equilibrium model " + xiEq13_ + " (constant, Gulder; instability not yet)");
            }
            const io::Dictionary& pd = c.subDict("profile");
            profile13_ = pd.get<std::string>("model");
            const io::Dictionary& pc = *optionalSub(pd, profile13_ + "Coeffs");
            if (profile13_ == "linear" || profile13_ == "cubic")
                shape13_ = coeff13(pc, "XiShapeCoeff", 1);
            else if (profile13_ != "uniform")
                io::refuse("combustionProperties",
                           "flameWrinkling profile model " + profile13_ + " (uniform, linear, cubic)");
            if (xi13_ == "transport") {
                const io::Dictionary& gd = c.subDict("generationRate");
                xiG13_ = gd.get<std::string>("model");
                const io::Dictionary* gc = optionalSub(gd, xiG13_ + "Coeffs");
                if (xiG13_ == "instability") {
                    gin13_ = coeff13(*gc, "Gin");
                    const io::Dictionary& inner = gc->subDict("generationRate");
                    xiG13_ = inner.get<std::string>("model");
                    gc = optionalSub(inner, xiG13_ + "Coeffs");
                }
                if (xiG13_ != "KTS")
                    io::refuse("combustionProperties",
                               "flameWrinkling generationRate model " + xiG13_ + " (KTS, instability)");
                geta13_ = coeff13(*gc, "Geta", geta13_);
            }
        } else {
            io::refuse("combustionProperties",
                       "flameWrinkling model " + xi13_ + " (equilibrium, transport; uniformConstant not yet)");
        }
    }
    const bool needK = xiEq13_ == "Gulder" || !xiG13_.empty();
    if (needK) {
        const bool rasKEpsilon = turbulence_ && turbulence_->findField("k") && turbulence_->findField("epsilon");
        if (!rasKEpsilon && !dynamic_cast<const models::KEqn*>(turbulence_.get()) &&
            !dynamic_cast<const models::KOmegaSST*>(turbulence_.get()))
            io::refuse("momentumTransport",
                       "XiFluid's Gulder and KTS models need a RAS model with k and epsilon "
                       "fields (kEpsilon family), kOmegaSST or the LES kEqn model yet");
    }

    // Ignition: the bXiIgnition fvModels.
    {
        const io::FoundationOptions fo = io::foundationFvOptions(case_.dir());
        const io::MeshExtras& ex = optionsHost_->extras;
        const auto zoneCells = [&](const io::Dictionary& d, const std::string& where) {
            const std::string z = d.get<std::string>("cellZone");
            std::vector<label> cells;
            if (z == "all") {
                for (label c = 0; c < ctx.nCells(); ++c) cells.push_back(c);
                return cells;
            }
            for (const io::Zone& cz : ex.cellZones)
                if (cz.name == z) return std::vector<label>(cz.labels.begin(), cz.labels.end());
            throw std::runtime_error(where + ": cellZone " + z + " not found");
        };
        for (const auto& [name, path] : fo.bXiIgnition) {
            const io::Dictionary fd = io::readDictionary(path, case_.parseOptions());
            const io::Dictionary& d = fd.subDict(name);
            Ignition13 g;
            g.name = name;
            const std::string type = d.get<std::string>("type");
            d.findEntry("libs");
            if (type == "bXiIgnited") {
                g.always = true;
            } else {
                const io::Dictionary& c = *optionalSub(d, type + "Coeffs");
                g.cells = zoneCells(c, path + "/" + name);
                const double k = time_->userTimeScale();
                g.start = static_cast<scalar>(dimensioned(c, "start") / k);
                g.duration = static_cast<scalar>(dimensioned(c, "duration") / k);
                if (type == "multiCycleConstantbXiIgnition") {
                    // Its reset needs the EGR mixture (OpenFOAM 13's other
                    // mixtures do not implement reset) and resets the old
                    // time level as well (Euler ddt here).
                    if (egrIndex_ < 0)
                        io::refuse("fvModels", name +
                                                   ": multiCycleConstantbXiIgnition needs the "
                                                   "inhomogeneousEGRMixture (OpenFOAM 13 cannot reset the others)");
                    if (ddtCoeffs("ddt(rho,b)").backward)
                        io::refuse("ddtSchemes", name +
                                                     ": multiCycleConstantbXiIgnition with a ddt scheme other "
                                                     "than Euler is not supported yet");
                    g.multiCycle = true;
                    g.period = dimensioned(c, "period") / k;
                    g.combustionDuration = dimensioned(c, "combustionDuration") / k;
                    // reset_(!ignited()) at construction.
                    const double t = time_->value(), dt = time_->deltaT(), r = g.relTime(t);
                    g.reset = !(r > -0.5 * dt && r < g.combustionDuration + 0.5 * dt);
                }
                g.strength = coeff13(c, "strength");
                const io::Dictionary& xd = c.subDict("XiCorr");
                g.corr = xd.get<std::string>("type");
                const io::Dictionary& xc = *optionalSub(xd, g.corr + "Coeffs");
                g.corrCells = zoneCells(xc, path + "/" + name + "/XiCorr");
                g.bMin = coeff13(xc, "bMin", g.bMin);
                if (g.corr == "cylindrical") {
                    g.thickness = coeff13(xc, "thickness");
                    g.fraction = coeff13(xc, "cylinderFraction", 1);
                } else if (g.corr == "spherical") {
                    g.fraction = coeff13(xc, "sphereFraction", 1);
                } else if (g.corr == "planar") {
                    // OpenFOAM 13 reads planar's area through an unnamed
                    // dimensionedScalar (it looks up the keyword "NaN"),
                    // so no OpenFOAM 13 case can use it.
                    io::refuse("fvModels", name + ": XiCorr type planar (OpenFOAM 13 itself cannot read its area); "
                                                  "cylindrical, spherical");
                } else {
                    io::refuse("fvModels", name + ": XiCorr type " + g.corr + " (cylindrical, spherical)");
                }
            }
            ign13_.push_back(std::move(g));
        }
    }

    // Xi and Su: read if present (Xi 1, Su 0 otherwise); the unstrained
    // family sets Su to the unstrained laminar flame speed at construction.
    const std::string t0 = time_->timeName();
    if (case_.hasField("Xi", t0)) {
        XiData_ = case_.readField("Xi", t0);
        Xi_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, XiData_));
    } else {
        Xi_ = std::make_unique<fv::volScalarField>(ctx, "Xi", scalar(1), "calculated");
    }
    if (case_.hasField("Su", t0)) {
        SuData_ = case_.readField("Su", t0);
        Su_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, SuData_));
    } else {
        Su_ = std::make_unique<fv::volScalarField>(ctx, "Su", scalar(0), "calculated");
    }
    if (su13_ == "uniformConstant") {
        const fv::volScalarField c(ctx, "Su", suConst13_, "calculated");
        forceAssign(*Su_, c.internal(), c.boundary());
    } else {
        const fv::volScalarField Su0 = laminarFlameSpeed();
        forceAssign(*Su_, Su0.internal(), Su0.boundary());
    }
    // transport: SuMin 0.01 Su.average(), SuMax 4 Su.average(); Gulder's
    // XiEq: SuMin 0.01 Su.average() unless given.
    {
        const scalar local = cellSum(ctx, *Su_);
        const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(ctx.nCells())));
        const scalar avg = parallel::sum(local) / n;
        SuMin_ = scalar(0.01) * avg;
        SuMax_ = 4 * avg;
        if (xiEq13_ == "Gulder" && xiEqSuMin13_ < 0) xiEqSuMin13_ = SuMin_;
    }
    writeSu13_ = su13_ == "linearEquilibrium" || su13_ == "transport";
    writeXi13_ = xi13_ == "transport";
    if (xi13_ == "equilibrium") {
        const fv::volScalarField e = xiEq13();
        const fv::volScalarField p = xiProfile13(thermo_->Y(bIndex_));
        fv::volScalarField x = calcField(ctx, "Xi");
        const scalar* ec = e.internal().data();
        const scalar* eb = e.boundary().data();
        const scalar* pc = p.internal().data();
        const scalar* pb = p.boundary().data();
        scalar* xc = x.internal().data();
        scalar* xb = x.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { xc[c] = 1 + pc[c] * (ec[c] - 1); });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label f) { xb[f] = 1 + pb[f] * (eb[f] - 1); });
        forceAssign(*Xi_, x.internal(), x.boundary());
    }
    St_ = std::make_unique<fv::volScalarField>(calcField(ctx, "St"));
}

bool XiSolver::igniting13(const Ignition13& g) const {
    if (g.always) return false;
    const double t = time_->value(), dt = time_->deltaT();
    if (g.multiCycle) {
        // Igniting in each period; it arms the cycle's reset.
        const double r = g.relTime(t);
        const bool on = r > -0.5 * dt && r < std::max(double(g.duration), 0.5 * dt);
        if (on) g.reset = false;
        return on;
    }
    const double dur = std::max(double(g.duration), dt);
    return t > g.start - 0.5 * dt && t < g.start + dur;
}

bool XiSolver::igniting13() const {
    for (const Ignition13& g : ign13_)
        if (igniting13(g)) return true;
    return false;
}

bool XiSolver::ignited13() const {
    const double t = time_->value(), dt = time_->deltaT();
    for (const Ignition13& g : ign13_) {
        if (g.multiCycle) {
            const double r = g.relTime(t);
            if (r > -0.5 * dt && r < g.combustionDuration + 0.5 * dt) return true;
            continue;
        }
        if (g.always || t > g.start - 0.5 * dt) return true;
    }
    return false;
}

bool XiSolver::cycleEnds13() const {
    // multiCycleConstantbXiIgnition::ignited(): the first call of a time
    // step (before any field of the step is solved) resets the solver once
    // the cycle's combustion has lasted combustionDuration.
    const double t = time_->value(), dt = time_->deltaT();
    bool ends = false;
    for (const Ignition13& g : ign13_) {
        if (!g.multiCycle || g.reset || !(g.relTime(t) > g.combustionDuration - 0.5 * dt)) continue;
        g.reset = true;
        ends = true;
    }
    return ends;
}

namespace {
// OpenFOAM's field assignment: cells, and the faces of the patches that
// take an assignment (not fixedValue).
void assignField(fv::volScalarField& f, const Array<scalar>& boundary) {
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(boundary.data(), f.boundary().data());
    }
    f.updateGhosts();
}

// inhomogeneousEGRMixture::reset at one level: egr += (ft - fu)(1 + stoic),
// ft = fu, b = 1.
void resetEgrLevel(label n, scalar stoic, scalar* egr, scalar* ft, const scalar* fu, scalar* b) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            egr[i] += (ft[i] - fu[i]) * (1 + stoic);
            ft[i] = fu[i];
            b[i] = 1;
        });
}

void fillOnes(label n, scalar* v) {
    parallel_for(n, VELA_LAMBDA(label i) { v[i] = 1; });
}
}  // namespace

void XiSolver::resetMixture13() {
    // XiFluid::reset(): the mixture (inhomogeneousEGRMixture: the burnt gas
    // becomes exhaust gas, egr += (ft - fu)(1 + stoic), ft = fu, b = 1) and
    // Xi = 1, at the current and old time levels; the Su transport model's
    // Su = Su0 (current level). Called before the old levels are stored, so
    // they take the reset values.
    log_ << "multiCycleConstantbXiIgnition: reset\n";
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar stoic = thermo_->settings().stoicRatio;
    fv::volScalarField& egr = thermo_->Y(egrIndex_);
    fv::volScalarField& ft = thermo_->Y(ftIndex_);
    const fv::volScalarField& fu = thermo_->Y(fuIndex_);
    fv::volScalarField& b = thermo_->Y(bIndex_);
    resetEgrLevel(nc, stoic, egr.internal().data(), ft.internal().data(), fu.internal().data(), b.internal().data());
    Array<scalar> eb = egr.boundary().clone(), tb = ft.boundary().clone(), bb = b.boundary().clone();
    resetEgrLevel(nb, stoic, eb.data(), tb.data(), fu.boundary().data(), bb.data());
    assignField(egr, eb);
    assignField(ft, tb);
    assignField(b, bb);
    fillOnes(nc, Xi_->internal().data());
    Array<scalar> xb = Xi_->boundary().clone();
    fillOnes(nb, xb.data());
    assignField(*Xi_, xb);
}

void XiSolver::solveEgr13(bool finalIter, const fv::volScalarField& Db) {
    fv::volScalarField& egr = thermo_->Y(egrIndex_);
    // ddt(rho, egr) + mvConvection(phi, egr) - laplacian(Db, egr) == fvModels
    fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, egr, mvWeights_);
    addRhoDdt(eqn, egr);
    eqn -= fv::fvm::laplacian(Db, egr, schemes_.laplacian("laplacian(Db,egr)"), schemes_.grad("grad(egr)"));
    fvOptions_->addSup(eqn);
    const double a = fv::relaxFactor(case_.fvSolution(), "equations", "egr", finalIter);
    if (a > 0) eqn.relax(static_cast<scalar>(a));
    fvOptions_->constrain(eqn);
    logSolve(eqn.solve(linearSolver(finalIter ? "egrFinal" : "egr")));
    fvOptions_->correct(egr);
}

fv::volScalarField XiSolver::turbulenceEpsilon13() const {
    // OpenFOAM 13 momentumTransport.epsilon(): the kEpsilon family's field,
    // the LES kEqn model's Ce k^1.5/delta, kOmegaSST's betaStar k omega
    // (cells and patch values).
    if (const auto* kEqn = dynamic_cast<const models::KEqn*>(turbulence_.get())) return kEqn->epsilon();
    if (const auto* sst = dynamic_cast<const models::KOmegaSST*>(turbulence_.get())) {
        const fv::volScalarField& kF = *turbulence_->findField("k");
        const fv::volScalarField& wF = *turbulence_->findField("omega");
        fv::volScalarField e = calcField(*ctx_, "epsilon");
        const scalar bs = sst->betaStar();
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* k = cells ? kF.internal().data() : kF.boundary().data();
            const scalar* w = cells ? wF.internal().data() : wF.boundary().data();
            scalar* o = cells ? e.internal().data() : e.boundary().data();
            parallel_for(
                cells ? ctx_->nCells() : ctx_->nBoundaryFaces(), VELA_LAMBDA(label i) { o[i] = bs * k[i] * w[i]; });
        }
        return e;
    }
    const fv::volScalarField& eF = *turbulence_->findField("epsilon");
    fv::volScalarField e = calcField(*ctx_, "epsilon");
    linalg::copy(e.internal().span(), eF.internal().cspan());
    linalg::copy(e.boundary().span(), eF.boundary().cspan());
    e.updateGhosts();
    return e;
}

void XiSolver::turbulenceScales13(fv::volScalarField& up, fv::volScalarField& tauEta) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::volScalarField& kF = *turbulence_->findField("k");
    const fv::volScalarField epsF = turbulenceEpsilon13();
    const fv::volScalarField muu = thermo_->muu();
    const fv::volScalarField rhou = thermo_->rhou();
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* k = cells ? kF.internal().data() : kF.boundary().data();
        const scalar* e = cells ? epsF.internal().data() : epsF.boundary().data();
        const scalar* mu = cells ? muu.internal().data() : muu.boundary().data();
        const scalar* ru = cells ? rhou.internal().data() : rhou.boundary().data();
        scalar* pu = cells ? up.internal().data() : up.boundary().data();
        scalar* pt = cells ? tauEta.internal().data() : tauEta.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(), VELA_LAMBDA(label i) {
                pu[i] = std::sqrt((scalar(2.0) / scalar(3.0)) * k[i]);
                pt[i] = std::sqrt(std::abs(mu[i] / (ru[i] * e[i])));
            });
    }
}

fv::volScalarField XiSolver::xiEq13() const {
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField out = calcField(ctx, "XiEq");
    if (xiEq13_ == "constant") {
        const scalar x = xiEqConst13_;
        scalar* oc = out.internal().data();
        scalar* ob = out.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = x; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label f) { ob[f] = x; });
        return out;
    }
    // Gulder: 1 + XiEqCoeff sqrt(up/max(Su, SuMin)) Reta,
    // Reta = up/(sqrt(epsilon tauEta) + 1e-8).
    fv::volScalarField up = calcField(ctx, "up"), tauEta = calcField(ctx, "tauEta");
    turbulenceScales13(up, tauEta);
    const fv::volScalarField epsF = turbulenceEpsilon13();
    const scalar coef = xiEqCoeff13_, smin = xiEqSuMin13_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* u = cells ? up.internal().data() : up.boundary().data();
        const scalar* t = cells ? tauEta.internal().data() : tauEta.boundary().data();
        const scalar* e = cells ? epsF.internal().data() : epsF.boundary().data();
        const scalar* s = cells ? Su_->internal().data() : Su_->boundary().data();
        scalar* o = cells ? out.internal().data() : out.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(), VELA_LAMBDA(label i) {
                const scalar reta = u[i] / (std::sqrt(e[i] * t[i]) + scalar(1e-8));
                const scalar su = s[i] > smin ? s[i] : smin;
                o[i] = 1 + coef * std::sqrt(u[i] / su) * reta;
            });
    }
    return out;
}

fv::volScalarField XiSolver::xiG13() const {
    // KTS: Geta/tauEta; instability: Gin^2/(Gin + G) + G.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField up = calcField(ctx, "up"), tauEta = calcField(ctx, "tauEta");
    turbulenceScales13(up, tauEta);
    fv::volScalarField out = calcField(ctx, "G");
    const scalar geta = geta13_, gin = gin13_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* t = cells ? tauEta.internal().data() : tauEta.boundary().data();
        scalar* o = cells ? out.internal().data() : out.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(), VELA_LAMBDA(label i) {
                const scalar g = geta / t[i];
                o[i] = gin >= 0 ? gin * gin / (gin + g) + g : g;
            });
    }
    return out;
}

fv::volScalarField XiSolver::xiProfile13(const fv::volScalarField& b) const {
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField out = calcField(ctx, "profile");
    const int kind = profile13_ == "uniform" ? 0 : profile13_ == "linear" ? 1 : 2;
    const scalar sh = shape13_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* bb = cells ? b.internal().data() : b.boundary().data();
        scalar* o = cells ? out.internal().data() : out.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(), VELA_LAMBDA(label i) {
                if (kind == 0) {
                    o[i] = 1;
                } else if (kind == 1) {
                    o[i] = 1 + sh * 2 * (scalar(0.5) - bb[i]);
                } else {
                    const scalar x = 2 * (scalar(0.5) - bb[i]);
                    o[i] = 1 + sh * (x * x * x);
                }
            });
    }
    return out;
}

fv::volScalarField XiSolver::xiCorr13(const fv::volScalarField& b, const fv::surfaceScalarField& nf, scalar dMgb) {
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField XiC = calcField(ctx, "XiCorrected");
    forceAssign(XiC, Xi_->internal(), Xi_->boundary());
    if (!igniting13()) return XiC;
    // mgb = div(nf, b) - b div(nf) + dMgb
    const fv::volScalarField dnb = fv::fvc::div(nf, b, schemes_.div("div(phiSt,b)"), schemes_.grad("grad(b)"));
    const fv::volScalarField dn = fv::fvc::div(nf);
    // The sums run in cell order on the host, as OpenFOAM's (the correction
    // zone is usually most of the mesh, so the whole fields come over).
    const std::vector<scalar> p1 = dnb.internal().toHost();
    const std::vector<scalar> p2 = dn.internal().toHost();
    const std::vector<scalar> bh = b.internal().toHost();
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    for (const Ignition13& m : ign13_) {
        if (m.always || !igniting13(m)) continue;
        double bMin = std::numeric_limits<double>::max();
        for (label c : m.corrCells) bMin = std::min(bMin, double(bh[c]));
        bMin = parallel::min(bMin);
        if (!(bMin > m.bMin)) continue;
        double Vk = 0, AkEst = 0;
        for (label c : m.corrCells) {
            const double V = g.cellVolumes[c];
            Vk += (1 - double(bh[c])) * V;
            AkEst += ((double(p1[c]) - double(bh[c]) * double(p2[c])) + double(dMgb)) * V;
        }
        Vk = double(parallel::sum(scalar(Vk)));
        AkEst = double(parallel::sum(scalar(AkEst)));
        if (!(Vk > double(kSmall13))) continue;
        double Ak = 0;
        if (m.corr == "cylindrical") {
            const double rk = std::sqrt(Vk / (double(m.fraction) * kPi * double(m.thickness)));
            Ak = double(m.fraction) * 2 * kPi * rk * double(m.thickness);
        } else {  // spherical
            const double rk = std::pow((3.0 / 4.0) * Vk / (double(m.fraction) * kPi), 1.0 / 3.0);
            Ak = double(m.fraction) * 4 * kPi * (rk * rk);
        }
        const scalar k = static_cast<scalar>(std::max(std::min(Ak / AkEst, 10.0), 1.0));
        scalar* xc = XiC.internal().data();
        scalar* xb = XiC.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { xc[c] *= k; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label f) { xb[f] *= k; });
    }
    XiC.updateGhosts();
    return XiC;
}

fv::volScalarField XiSolver::sigmas13(const fv::volVectorField& n) const {
    // ((n & n) div(U) - (n & grad(U) & n))/Xi
    //   + ((n & n) div(Su n) - (n & grad(Su n) & n)) (Xi + 1)/(2 Xi)
    const fv::FvContext& ctx = *ctx_;
    fv::volVectorField Sun = calcVector(ctx, "(Su*n)");
    {
        const Vec3* pnc = n.internal().data();
        const Vec3* pnb = n.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        Vec3* sn = Sun.internal().data();
        Vec3* snb = Sun.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { sn[c] = sc[c] * pnc[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label i) { snb[i] = sb[i] * pnb[i]; });
        Sun.updateGhosts();
    }
    const auto linearDiv = [&](const fv::volVectorField& f, const std::string& term) {
        const fv::DivScheme ds = schemes_.div(term);
        if (ds.interp.kind != fv::Interp::linear || ds.interp.skewCorrected || ds.bounded)
            io::refuse("fvSchemes", term + ": only Gauss linear is supported");
        return fv::fvc::div(fv::fvc::flux(f));
    };
    const fv::volScalarField divU = linearDiv(*U_, "div(U)");
    const fv::volTensorField gradU = fv::fvc::grad(*U_, schemes_.grad("grad(U)"));
    const fv::volScalarField divSn = linearDiv(Sun, "div((Su*n))");
    const fv::volTensorField gradSn = fv::fvc::grad(Sun, schemes_.grad("grad((Su*n))"));
    fv::volScalarField sigmas = calcField(ctx, "sigmas");
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const Vec3* pn = cells ? n.internal().data() : n.boundary().data();
        const scalar* xi = cells ? Xi_->internal().data() : Xi_->boundary().data();
        const scalar* du = cells ? divU.internal().data() : divU.boundary().data();
        const Tensor* gu = cells ? gradU.internal().data() : gradU.boundary().data();
        const scalar* dsn = cells ? divSn.internal().data() : divSn.boundary().data();
        const Tensor* gsn = cells ? gradSn.internal().data() : gradSn.boundary().data();
        scalar* ss = cells ? sigmas.internal().data() : sigmas.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(), VELA_LAMBDA(label i) {
                const Vec3 nn = pn[i];
                const scalar n2 = dot(nn, nn);
                ss[i] = (n2 * du[i] - dot(dot(nn, gu[i]), nn)) / xi[i] +
                        (n2 * dsn[i] - dot(dot(nn, gsn[i]), nn)) * (xi[i] + scalar(1)) / (2 * xi[i]);
            });
    }
    return sigmas;
}

fv::surfaceScalarField XiSolver::phiXi13(const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                                         const fv::volScalarField& b, const fv::volScalarField& mgb,
                                         const fv::surfaceScalarField& nf) const {
    // phiSt + (-interpolate(laplacian(Db, b)/mgb) nf + interpolate(rho) interpolate(Su (1/Xi - Xi)) nf)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::volScalarField lap =
        fv::fvc::laplacian(Db, b, schemes_.laplacian("laplacian(Db,b)"), schemes_.grad("grad(b)"));
    fv::volScalarField q = calcField(ctx, "lapByMgb"), w = calcField(ctx, "SuXiTerm");
    {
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
    }
    const fv::surfaceScalarField qi = fv::fvc::interpolate(q);
    const fv::surfaceScalarField wi = fv::fvc::interpolate(w);
    const fv::surfaceScalarField ri = fv::fvc::interpolate(*rho_);
    fv::surfaceScalarField phiXi(ctx, "phiXi", scalar(0));
    const scalar* pq = qi.values().data();
    const scalar* pw = wi.values().data();
    const scalar* pr = ri.values().data();
    const scalar* ps = phiSt.values().data();
    const scalar* pn = nf.values().data();
    scalar* o = phiXi.values().data();
    parallel_for(
        ctx.nFaces(), VELA_LAMBDA(label f) {
            o[f] = v.active(f) ? ps[f] + (-(pq[f] * pn[f]) + (pr[f] * pw[f]) * pn[f]) : scalar(0);
        });
    return phiXi;
}

void XiSolver::correctXi13(bool finalIter, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                           const fv::volScalarField& mgb, const fv::volVectorField& n,
                           const fv::surfaceScalarField& nf) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::volScalarField& b = thermo_->Y(bIndex_);
    const fv::volScalarField XiEqEta = xiEq13();
    const fv::volScalarField prof = xiProfile13(b);
    if (xi13_ == "equilibrium") {
        fv::volScalarField x = calcField(ctx, "Xi");
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const scalar* e = cells ? XiEqEta.internal().data() : XiEqEta.boundary().data();
            const scalar* p = cells ? prof.internal().data() : prof.boundary().data();
            scalar* o = cells ? x.internal().data() : x.boundary().data();
            parallel_for(cells ? nc : nb, VELA_LAMBDA(label i) { o[i] = 1 + p[i] * (e[i] - 1); });
        }
        forceAssign(*Xi_, x.internal(), x.boundary());
        return;
    }
    // transport
    const fv::volScalarField GEta = xiG13();
    fv::volScalarField R = calcField(ctx, "R"), G = calcField(ctx, "G"), XiEq = calcField(ctx, "XiEq");
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* e = cells ? XiEqEta.internal().data() : XiEqEta.boundary().data();
        const scalar* ge = cells ? GEta.internal().data() : GEta.boundary().data();
        const scalar* p = cells ? prof.internal().data() : prof.boundary().data();
        scalar* pR = cells ? R.internal().data() : R.boundary().data();
        scalar* pG = cells ? G.internal().data() : G.boundary().data();
        scalar* pE = cells ? XiEq.internal().data() : XiEq.boundary().data();
        parallel_for(
            cells ? nc : nb, VELA_LAMBDA(label i) {
                const scalar r = ge[i] * e[i] / (e[i] - scalar(0.999));
                const scalar star = r / (r - ge[i]);
                const scalar xe = 1 + p[i] * (star - 1);
                pR[i] = r;
                pE[i] = xe;
                pG[i] = r * (xe - 1) / xe;
            });
    }
    const fv::surfaceScalarField phiXi = phiXi13(phiSt, Db, b, mgb, nf);
    // sigmat of Ut = U + Su Xi n, sigmas.
    fv::volScalarField sigmat = calcField(ctx, "sigmat");
    {
        fv::volVectorField Ut = calcVector(ctx, "(U+((Su*Xi)*n))");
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
        parallel_for(nc, VELA_LAMBDA(label c) { tc[c] = uc[c] + (sc[c] * xc[c]) * pnc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { tb[i] = ub[i] + (sb[i] * xb[i]) * pnb[i]; });
        Ut.updateGhosts();
        const fv::DivScheme ds = schemes_.div("div((U+((Su*Xi)*n)))");
        if (ds.interp.kind != fv::Interp::linear || ds.interp.skewCorrected || ds.bounded)
            io::refuse("fvSchemes", "div((U+((Su*Xi)*n))): only Gauss linear is supported");
        const fv::volScalarField divUt = fv::fvc::div(fv::fvc::flux(Ut));
        const fv::volTensorField gradUt = fv::fvc::grad(Ut, schemes_.grad("grad((U+((Su*Xi)*n)))"));
        for (int pass = 0; pass < 2; ++pass) {
            const bool cells = pass == 0;
            const Vec3* pn = cells ? n.internal().data() : n.boundary().data();
            const scalar* dut = cells ? divUt.internal().data() : divUt.boundary().data();
            const Tensor* gut = cells ? gradUt.internal().data() : gradUt.boundary().data();
            scalar* st = cells ? sigmat.internal().data() : sigmat.boundary().data();
            parallel_for(
                cells ? nc : nb, VELA_LAMBDA(label i) {
                    const Vec3 nn = pn[i];
                    st[i] = dot(nn, nn) * dut[i] - dot(dot(nn, gut[i]), nn);
                });
        }
    }
    const fv::volScalarField sigmas = sigmas13(n);
    fv::volScalarField& Xi = *Xi_;
    Array<scalar> rhoR(nc), spRG(nc), spSig(nc);
    {
        const scalar* r = rho_->internal().data();
        const scalar* pR = R.internal().data();
        const scalar* pG = G.internal().data();
        const scalar* st = sigmat.internal().data();
        const scalar* ss = sigmas.internal().data();
        scalar* a = rhoR.data();
        scalar* bb = spRG.data();
        scalar* c2 = spSig.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = r[c] * pR[c];
                bb[c] = r[c] * (pR[c] - pG[c]);
                const scalar d = st[c] - ss[c];
                c2[c] = r[c] * (d > 0 ? d : scalar(0));
            });
    }
    fv::surfaceScalarField flux(ctx, "(phi+phiXi)", scalar(0));
    {
        const scalar* p1 = phi_->values().data();
        const scalar* p2 = phiXi.values().data();
        scalar* o = flux.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = p1[f] + p2[f]; });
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
    // Xi.max(1); Xi = min(Xi, 2 XiEq) (fixed-value patches keep their values).
    clampField(Xi, scalar(1), std::numeric_limits<scalar>::max());
    {
        scalar* xc = Xi.internal().data();
        scalar* xb = Xi.boundary().data();
        const scalar* ec = XiEq.internal().data();
        const scalar* eb = XiEq.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar m = 2 * ec[c];
                xc[c] = xc[c] < m ? xc[c] : m;
            });
        for (label p = 0; p < Xi.nPatches(); ++p) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&Xi.patchField(p));
            if (mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::fixedValue) continue;
            const label s = Xi.patchField(p).boundaryStart(), np = Xi.patchField(p).size();
            parallel_for(
                np, VELA_LAMBDA(label i) {
                    const scalar m = 2 * eb[s + i];
                    xb[s + i] = xb[s + i] < m ? xb[s + i] : m;
                });
        }
        Xi.updateGhosts();
    }
}

void XiSolver::correctSu13(bool finalIter, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                           const fv::volScalarField& mgb, const fv::volVectorField& n,
                           const fv::surfaceScalarField& nf) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    if (su13_ == "uniformConstant") return;
    const fv::volScalarField Su0 = laminarFlameSpeed();
    if (su13_ == "unstrained") {
        forceAssign(*Su_, Su0.internal(), Su0.boundary());
        return;
    }
    const fv::volScalarField sigmas = sigmas13(n);
    fv::volScalarField SuInf = calcField(ctx, "SuInf");
    {
        const scalar se = sigmaExt13_;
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
    if (su13_ == "linearEquilibrium") {
        forceAssign(*Su_, SuInf.internal(), SuInf.boundary());
        return;
    }
    // transport
    const fv::volScalarField& b = thermo_->Y(bIndex_);
    const fv::surfaceScalarField phiXi = phiXi13(phiSt, Db, b, mgb, nf);
    fv::volScalarField& Su = *Su_;
    Array<scalar> sA(nc), sB(nc);
    {
        const scalar* ss = sigmas.internal().data();
        const scalar* si = SuInf.internal().data();
        const scalar* s0 = Su0.internal().data();
        const scalar* su = Su.internal().data();
        const scalar* r = rho_->internal().data();
        scalar* pa = sA.data();
        scalar* pb = sB.data();
        const scalar smin = SuMin_, se = sigmaExt13_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar d = s0[c] - si[c];
                const scalar rc = (ss[c] * si[c] * d + smin * smin * se) / (d * d + smin * smin);
                pa[c] = -r[c] * rc * s0[c] / su[c];
                pb[c] = r[c] * (ss[c] + rc);
            });
    }
    fv::surfaceScalarField flux(ctx, "(phi+phiXi)", scalar(0));
    {
        const scalar* p1 = phi_->values().data();
        const scalar* p2 = phiXi.values().data();
        scalar* o = flux.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = p1[f] + p2[f]; });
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

void XiSolver::solveFt13(bool finalIter, const fv::volScalarField& Db) {
    fv::volScalarField& ft = thermo_->Y(ftIndex_);
    // ddt(rho, ft) + mvConvection(phi, ft) - laplacian(Db, ft) == fvModels
    fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, ft, mvWeights_);
    addRhoDdt(eqn, ft);
    eqn -= fv::fvm::laplacian(Db, ft, schemes_.laplacian("laplacian(Db,ft)"), schemes_.grad("grad(ft)"));
    fvOptions_->addSup(eqn);
    const double a = fv::relaxFactor(case_.fvSolution(), "equations", "ft", finalIter);
    if (a > 0) eqn.relax(static_cast<scalar>(a));
    fvOptions_->constrain(eqn);
    logSolve(eqn.solve(linearSolver(finalIter ? "ftFinal" : "ft")));
    fvOptions_->correct(ft);
}

void XiSolver::solveFu13(bool finalIter, const fv::volScalarField& Db, const Array<scalar>& bSource) {
    // OpenFOAM 13 inhomogeneousMixture: the fuel fraction fu is transported,
    //   ddt(rho, fu) + mvConvection(phi, fu) - laplacian(Db, fu)
    //     == Sp(fuDot, fu) - fuDot fres + fvModels,
    //   fuDot = bSource/(b + 0.001)
    //     - 2 Db c |grad ft|/max(ft, 1e-6) |grad fuFres|/max(fuFres, 1e-6),
    // with c = 1 - b, fres = max(ft - (1 - ft)/stoic, 0) and
    // fuFres = max(fu - fres, 0).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& fu = thermo_->Y(fuIndex_);
    const fv::volScalarField& ft = thermo_->Y(ftIndex_);
    const fv::volScalarField& b = thermo_->Y(bIndex_);
    const scalar stoic = thermo_->settings().stoicRatio;
    fv::volScalarField fres = calcField(ctx, "fres");
    fv::volScalarField fuFres = calcField(ctx, "fuFres");
    {
        const scalar* tc = ft.internal().data();
        const scalar* tb = ft.boundary().data();
        const scalar* uc = fu.internal().data();
        const scalar* ub = fu.boundary().data();
        // inhomogeneousEGRMixture: fres = max(ft - (1 - ft - egr)/stoic, 0).
        const bool hasEgr = egrIndex_ >= 0;
        const scalar* ec = hasEgr ? thermo_->Y(egrIndex_).internal().data() : nullptr;
        const scalar* eb = hasEgr ? thermo_->Y(egrIndex_).boundary().data() : nullptr;
        scalar* rc = fres.internal().data();
        scalar* rb = fres.boundary().data();
        scalar* fc = fuFres.internal().data();
        scalar* fb = fuFres.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar r = tc[c] - (ec ? scalar(1) - tc[c] - ec[c] : scalar(1) - tc[c]) / stoic;
                rc[c] = r > 0 ? r : scalar(0);
                const scalar d = uc[c] - rc[c];
                fc[c] = d > 0 ? d : scalar(0);
            });
        parallel_for(
            nb, VELA_LAMBDA(label i) {
                const scalar r = tb[i] - (eb ? scalar(1) - tb[i] - eb[i] : scalar(1) - tb[i]) / stoic;
                rb[i] = r > 0 ? r : scalar(0);
                const scalar d = ub[i] - rb[i];
                fb[i] = d > 0 ? d : scalar(0);
            });
        fres.updateGhosts();
        fuFres.updateGhosts();
    }
    const fv::volVectorField gradFt = fv::fvc::grad(ft, schemes_.grad("grad(ft)"));
    const fv::volVectorField gradFuFres = fv::fvc::grad(fuFres, schemes_.grad("grad(max((fu-fres),0))"));
    Array<scalar> fuDot(nc), fuDotFres(nc);
    {
        const scalar* bs = bSource.data();
        const scalar* bc = b.internal().data();
        const scalar* dc = Db.internal().data();
        const scalar* tc = ft.internal().data();
        const scalar* fc = fuFres.internal().data();
        const scalar* rc = fres.internal().data();
        const Vec3* g1 = gradFt.internal().data();
        const Vec3* g2 = gradFuFres.internal().data();
        scalar* pd = fuDot.data();
        scalar* ps = fuDotFres.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ftm = tc[c] > scalar(1e-6) ? tc[c] : scalar(1e-6);
                const scalar ffm = fc[c] > scalar(1e-6) ? fc[c] : scalar(1e-6);
                const scalar d = bs[c] / (bc[c] + scalar(0.001)) -
                                 ((((2 * dc[c]) * (scalar(1) - bc[c])) * mag(g1[c])) / ftm) * mag(g2[c]) / ffm;
                pd[c] = d;
                ps[c] = d * rc[c];
            });
    }
    fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, fu, mvWeights_);
    addRhoDdt(eqn, fu);
    eqn -= fv::fvm::laplacian(Db, fu, schemes_.laplacian("laplacian(Db,fu)"), schemes_.grad("grad(fu)"));
    eqn -= fv::fvm::Sp(fuDot, fu);
    eqn.addSource(fuDotFres, -1);
    fvOptions_->addSup(eqn);
    const double a = fv::relaxFactor(case_.fvSolution(), "equations", "fu", finalIter);
    if (a > 0) eqn.relax(static_cast<scalar>(a));
    fvOptions_->constrain(eqn);
    logSolve(eqn.solve(linearSolver(finalIter ? "fuFinal" : "fu")));
    fvOptions_->correct(fu);
}

void XiSolver::solveUnburntEnergy13(bool finalIter, const fv::volScalarField& Db) {
    // ddt(rho, hau) + mvConvection(phi, hau)
    //   + rho/rhou ((fvc::ddt(rho, K) + fvc::div(phi, K)) - dpdt)
    //   - laplacian(Db, hau) == fvModels
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    thermo_->updateUnburntBoundaries();
    fv::volScalarField& heu = thermo_->heu();
    const std::string hn = heu.name();
    if (hn != "hau")
        io::refuse("physicalProperties", "XiFluid: only the absolute enthalpy form (ha, hau) is supported");
    fv::fvScalarMatrix E = fv::fvm::div(*phi_, heu, mvWeights_);
    addRhoDdt(E, heu);
    const fv::volScalarField rhou = thermo_->rhou();
    const Array<scalar> ddtK = ddtRhoK();
    const fv::DivScheme ks = schemes_.div("div(phi,K)");
    const fv::volScalarField divK =
        fv::fvc::div(*phi_, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
    Array<scalar> a(nc);
    {
        const scalar* dk = ddtK.data();
        const scalar* vk = divK.internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* ru = rhou.internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        // On a moving mesh: + the mesh-motion pressure work (pressureWork).
        const fv::volScalarField mw = meshMoving() ? meshPressureWork13() : calcField(ctx, "meshWork");
        const scalar* pm = meshMoving() ? mw.internal().data() : nullptr;
        scalar* pa = a.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar w = dp ? -dp[c] : scalar(0);
                if (pm) w += pm[c];
                pa[c] = (r[c] / ru[c]) * ((dk[c] + vk[c]) + w);
            });
    }
    E.addSource(a, -1);
    E -= fv::fvm::laplacian(Db, heu, schemes_.laplacian("laplacian(Db," + hn + ")"), schemes_.grad("grad(" + hn + ")"));
    fvOptions_->addSup(E);
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
    if (rf > 0) E.relax(static_cast<scalar>(rf));
    fvOptions_->constrain(E);
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
    fvOptions_->correct(heu);
}

void XiSolver::solveB13(bool finalIter, const fv::volScalarField& Db) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    fv::volScalarField& b = thermo_->Y(bIndex_);
    const fv::volScalarField rhou = thermo_->rhou();
    const fv::GradScheme gradB = schemes_.grad("grad(b)");

    // n = grad(b), mgb = |n| + dMgb.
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
        // 1e-3 weightedAverage(b c mgb)/(weightedAverage(b c) + small) + small.
        const scalar* bc = b.internal().data();
        const scalar* mc = mgb.internal().data();
        scalar sums[3];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c]) * mc[c]); });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c])); });
        sums[2] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 3);
        dMgb = scalar(1e-3) * (sums[0] / sums[2]) / ((sums[1] / sums[2]) + kSmall13) + kSmall13;
    }
    {
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        const scalar d = dMgb;
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] += d; });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] += d; });
        mgb.updateGhosts();
    }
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
        Vec3* pc = n.internal().data();
        Vec3* pb = n.boundary().data();
        const scalar* mc = mgb.internal().data();
        const scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = pc[c] / mc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = pb[i] / mb[i]; });
        n.updateGhosts();
    }

    // phiSt = interpolate(rhou Su XiCorr(Xi)) nf
    const fv::volScalarField XiC = xiCorr13(b, nf, dMgb);
    fv::surfaceScalarField phiSt(ctx, "phiSt", scalar(0));
    {
        fv::volScalarField F = calcField(ctx, "rhouSuXi");
        const scalar* rc = rhou.internal().data();
        const scalar* rb = rhou.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        const scalar* xc = XiC.internal().data();
        const scalar* xb = XiC.boundary().data();
        scalar* oc = F.internal().data();
        scalar* ob = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = (rc[c] * sc[c]) * xc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = (rb[i] * sb[i]) * xb[i]; });
        F.updateGhosts();
        const fv::surfaceScalarField Fi = fv::fvc::interpolate(F);
        const scalar* pf = Fi.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? pf[f] * pn[f] : scalar(0); });
    }

    Array<scalar> bSource;  // (bSourceEqn & b), for the fu equation
    {
        // bSourceEqn = fvModels(rho, b) - div(phiSt, b) + Sp(div(phiSt), b),
        // kept apart: the fu equation takes (bSourceEqn & b).
        const fv::volScalarField dSt = fv::fvc::div(phiSt);
        fv::fvScalarMatrix src = fv::fvm::Sp(dSt.internal(), b);
        src -= fv::fvm::div(phiSt, b, schemes_.div("div(phiSt,b)"), gradB);
        // constantbXiIgnition: the sink rhou strength/(duration (b + 0.001)) b
        // in the zone while igniting.
        if (igniting13()) {
            const MeshGeometry& g = ctx.mesh().hostGeometry();
            for (const Ignition13& s : ign13_) {
                if (s.always || s.cells.empty() || !igniting13(s)) continue;
                const std::vector<scalar> bh = cellValues(b.internal(), s.cells);
                const std::vector<scalar> rh = cellValues(rhou.internal(), s.cells);
                std::vector<scalar> inc(s.cells.size());
                for (std::size_t i = 0; i < s.cells.size(); ++i) {
                    const label c = s.cells[i];
                    inc[i] = g.cellVolumes[c] * rh[i] * s.strength / (s.duration * (bh[i] + scalar(0.001)));
                }
                Array<label> cl;
                cl.assign(s.cells);
                Array<scalar> ad;
                ad.assign(inc);
                const label* pc = cl.data();
                const scalar* pa = ad.data();
                scalar* D = src.ldu().diag().data();
                const label ncl = static_cast<label>(s.cells.size());
                parallel_for(
                    1, VELA_LAMBDA(label) {
                        for (label i = 0; i < ncl; ++i) D[pc[i]] -= pa[i];
                    });
            }
        }
        // ddt(rho, b) + mvConvection(phi, b) - laplacian(Db, b) == bSourceEqn
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, b, mvWeights_);
        addRhoDdt(eqn, b);
        eqn -= fv::fvm::laplacian(Db, b, schemes_.laplacian("laplacian(Db,b)"), gradB);
        eqn -= src;
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "b", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "bFinal" : "b")));
        fvOptions_->correct(b);
        if (fuIndex_ >= 0) bSource = src.applyToPsi();
    }
    correctXi13(finalIter, phiSt, Db, mgb, n, nf);
    correctSu13(finalIter, phiSt, Db, mgb, n, nf);
    if (fuIndex_ >= 0) solveFu13(finalIter, Db, bSource);
    profileMark("b equation");
}

void XiSolver::thermophysicalPredictor13(bool finalIter) {
    const bool ign = ignited13();
    computeMultivariateWeights();
    // Db: the b diffusivity DEff(b) = alphaEff (unity Lewis number).
    const fv::volScalarField Db = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
    if (ftIndex_ >= 0) solveFt13(finalIter, Db);
    if (ign) {
        solveB13(finalIter, Db);
        solveUnburntEnergy13(finalIter, Db);
    } else if (fuIndex_ >= 0) {
        // Not ignited: fu = ft (cells and boundary values).
        fv::volScalarField& fu = thermo_->Y(fuIndex_);
        const fv::volScalarField& ft = thermo_->Y(ftIndex_);
        linalg::copy(fu.internal().span(), ft.internal().cspan());
        linalg::copy(fu.boundary().span(), ft.boundary().cspan());
        fu.updateGhosts();
    }
    if (egrIndex_ >= 0) solveEgr13(finalIter, Db);
    heConvectionWeights_ = &mvWeights_;
    solveEnergy(finalIter);
    heConvectionWeights_ = nullptr;
    heConvectionScheme_ = nullptr;
    // Not ignited: heu == he, then (OpenFOAM 13: before thermo.correct()) Tu.
    if (!ign) {
        thermo_->setUnburntToEnergy();
        thermo_->correctUnburnt();
    }
}

void XiSolver::step13() {
    clearSolverRecords();
    const bool cycleEnds = cycleEnds13();
    if (cycleEnds) resetMixture13();
    const io::Dictionary& d = algorithmDict();
    // OpenFOAM 13 isothermalFluid::preSolve: divrhoU on the mesh before the
    // move; the mesh moves at the first outer iteration (moveMesh, then
    // motionCorrector's correctPhi), as fluid's.
    const bool correctPhi = meshDynamic() && d.getOrDefault<bool>("correctPhi", true);
    const bool moveMeshOuter = meshMoving() && d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (correctPhi && !(topoChanged_ && divRhoUMapped_)) storeDivRhoU();
    if (meshDynamic()) d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    Xi_->storeOldTime();
    Su_->storeOldTime();
    if (cycleEnds && su13_ == "transport") {
        const fv::volScalarField Su0 = laminarFlameSpeed();
        assignField(*Su_, Su0.boundary());
        mem::copyBackendToBackend(Su_->internal().data(), Su0.internal().data(), ctx_->nCells() * sizeof(scalar));
        Su_->updateGhosts();
    }
    thermo_->heu().storeOldTime();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    const bool predictFirst = !alphatAtPredict_ || d.getOrDefault<bool>("transportPredictionFirst", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            moveMesh(correctPhi, final);
            profileMark("mesh motion");
        }
        storePrevIterRho();
        if (outer == 1 && !simpleRho) solveContinuity();
        // OpenFOAM 13 pimple.predictTransport(): only on the first outer
        // iteration unless transportPredictionFirst is off.
        if (alphatAtPredict_ && alphat_ && (outer == 1 || !predictFirst)) updateAlphat();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        thermophysicalPredictor13(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
    topoChanged_ = false;  // the mapped divrhoU served this step only
}

}  // namespace vela::solvers
