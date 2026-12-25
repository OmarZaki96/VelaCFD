// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 13's VoFCavitation fvModels. The reading is shared by
// incompressibleVoF's VoFCavitation and compressibleVoF's
// compressible::VoFCavitation; the rest of this file is incompressibleVoF's:
// the Kunz, Merkle and Schnerr-Sauer rates with constant phase densities
// and the terms they add to the alpha, p_rgh and momentum equations. Each
// expression follows OpenFOAM 13's order of operations, so that results
// agree to round-off.

#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar limit01(scalar a) { return minS(maxS(a, scalar(0)), scalar(1)); }

// A plain or dimensioned entry: "x 1;", "x [dims] 1;" or "x x [dims] 1;".
double entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return it->number();
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// incompressibleCavitation's constants for the kernels: the model's, the
// liquid and vapour densities and the derived coefficients.
struct Rates {
    InterSolver::VoFCavitation k;
    scalar rhol, rhov;
    scalar mc, mv;  // Kunz and Merkle mcCoeff_, mvCoeff_
    scalar pc0;     // SchnerrSauer (3 rhol rhov) sqrt(2/(3 rhol))
};

Rates makeRates(const InterSolver::VoFCavitation& k, scalar rho1, scalar rho2) {
    Rates r{};
    r.k = k;
    const double rl = k.liquid2 ? rho2 : rho1, rv = k.liquid2 ? rho1 : rho2;
    r.rhol = static_cast<scalar>(rl);
    r.rhov = static_cast<scalar>(rv);
    if (k.model == 0) {
        // mcCoeff_ = Cc rhov/tInf; mvCoeff_ = Cv rhov/(0.5 rhol sqr(UInf) tInf)
        r.mc = static_cast<scalar>((double(k.Cc) * rv) / double(k.tInf));
        r.mv = static_cast<scalar>((double(k.Cv) * rv) / (((0.5 * rl) * double(k.UInf)) * double(k.tInf)));
    } else if (k.model == 1) {
        // mcCoeff_ = Cc/(0.5 sqr(UInf) tInf); mvCoeff_ = Cv rhol/(0.5 sqr(UInf) tInf rhov)
        r.mc = k.mcMerkle;
        r.mv = static_cast<scalar>((double(k.Cv) * rl) / (double(k.UInf) * rv));
    } else if (k.model == 2) {
        r.pc0 = static_cast<scalar>(((3 * rl) * rv) * std::sqrt(2 / (3 * rl)));
    }
    return r;
}

}  // namespace

void InterSolver::readVoFCavitation(const std::vector<std::pair<std::string, std::string>>& models,
                                    VoFCavitation& cav) {
    if (models.empty()) return;
    if (models.size() > 1) io::refuse("VoFCavitation", "more than one VoFCavitation fvModel is not supported");
    const auto& [name, file] = models.front();
    static thread_local io::Dictionary fd;  // kept alive for the unread-keyword scan
    fd = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& d = fd.subDict(name);
    const std::string model = d.get<std::string>("model");
    const io::Dictionary* cp = d.findDict(model + "Coeffs");
    const io::Dictionary& c = cp ? *cp : d;
    // OpenFOAM reads only the selected model's coefficients; the others are
    // tutorial alternatives.
    for (const char* m : {"Kunz", "Merkle", "SchnerrSauer"})
        if (const io::Dictionary* o = d.findDict(std::string(m) + "Coeffs"); o && o != cp)
            for (const io::Entry* e : o->entries()) e->markUsed();
    const std::string liquid = c.get<std::string>("liquid");
    if (liquid == phase1_)
        cav.liquid2 = false;
    else if (liquid == phase2_)
        cav.liquid2 = true;
    else
        throw std::runtime_error(file + ": " + name + ": liquid " + liquid + " is not one of the phases " + phase1_ +
                                 " and " + phase2_);
    // saturationPressureModel::New("pSat", dict): a number is constantPressure.
    const io::Entry* ps = c.findEntry("pSat");
    if (!ps || ps->isDict() || ps->stream().empty() || !ps->stream()[0].isNumber())
        io::refuse("VoFCavitation",
                   file + ": " + name + ": only a constant saturation pressure (pSat <value>;) is implemented");
    cav.pSat = static_cast<scalar>(entryValue(c, "pSat"));
    const double pi = 3.14159265358979323846;
    if (model == "SchnerrSauer") {
        cav.model = 2;
        const double n = entryValue(c, "n"), dNuc = entryValue(c, "dNuc");
        cav.Cv = static_cast<scalar>(entryValue(c, "Cv"));
        cav.Cc = static_cast<scalar>(entryValue(c, "Cc"));
        // alphaNuc = Vnuc/(1 + Vnuc), Vnuc = n pi dNuc^3/6; rRb's factor
        // (4 pi n)/3 is kept in n.
        const double vNuc = ((n * pi) * (dNuc * (dNuc * dNuc))) / 6;
        cav.alphaNuc = static_cast<scalar>(1 + vNuc / (1 + vNuc));  // 1 + alphaNuc
        cav.n = static_cast<scalar>(((4 * pi) * n) / 3);
    } else if (model == "Kunz" || model == "Merkle") {
        cav.model = model == "Kunz" ? 0 : 1;
        const double UInf = entryValue(c, "UInf"), tInf = entryValue(c, "tInf");
        const double Cc = entryValue(c, "Cc"), Cv = entryValue(c, "Cv");
        cav.Cc = static_cast<scalar>(Cc);
        cav.Cv = static_cast<scalar>(Cv);
        cav.tInf = static_cast<scalar>(tInf);
        cav.UInf = static_cast<scalar>(UInf * UInf);  // sqr(UInf)
        // Merkle: mcCoeff = Cc/(0.5 sqr(UInf) tInf); UInf keeps 0.5 sqr(UInf) tInf.
        if (cav.model == 1) {
            const double k = (0.5 * (UInf * UInf)) * tInf;
            cav.mcMerkle = static_cast<scalar>(Cc / k);
            cav.UInf = static_cast<scalar>(k);
        }
    } else {
        io::refuse("VoFCavitation", file + ": " + name + ": cavitation model " + model +
                                        " is not implemented (Kunz, Merkle, SchnerrSauer)");
    }
    log_ << "Selecting cavitation model " << model << "\n";
}

void InterSolver::vofCavitationRates(bool pressure, Array<scalar>& m1, Array<scalar>& m2) const {
    const label nc = ctx_->nCells();
    m1 = Array<scalar>(nc);
    m2 = Array<scalar>(nc);
    const Rates r = makeRates(vofCavitation_, rho1_, rho2_);
    const bool l2 = r.k.liquid2;
    const scalar* p = pStatic_->internal().data();
    const scalar* al = (l2 ? alpha2_ : alpha1_)->internal().data();
    scalar* o1 = m1.data();
    scalar* o2 = m2.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const Rates& q = r;
            const scalar la = limit01(al[i]);
            const scalar dp = p[i] - q.k.pSat;
            const scalar pos0 = dp >= 0 ? scalar(1) : scalar(0);
            const scalar neg = dp < 0 ? scalar(1) : scalar(0);
            scalar c = 0, v = 0;  // condensation, vaporisation
            if (q.k.model == 2) {
                // SchnerrSauer::pCoeff
                const scalar rho = la * q.rhol + (scalar(1) - la) * q.rhov;
                const scalar rRb = std::pow((q.k.n * la) / (q.k.alphaNuc - la), scalar(1.0 / 3.0));
                const scalar pc = (q.pc0 * rRb) / (rho * std::sqrt(absS(dp) + scalar(0.01) * q.k.pSat));
                if (pressure) {
                    const scalar ap = la * pc;
                    c = ((q.k.Cc * (scalar(1) - la)) * pos0) * ap;
                    v = (((-q.k.Cv) * (q.k.alphaNuc - la)) * neg) * ap;
                } else {
                    c = ((q.k.Cc * la) * pc) * maxS(dp, scalar(0));
                    v = (((-q.k.Cv) * (q.k.alphaNuc - la)) * pc) * minS(dp, scalar(0));
                }
            } else if (q.k.model == 0) {  // Kunz
                if (pressure) {
                    c = (((q.mc * (la * la)) * (scalar(1) - la)) * pos0) / maxS(dp, scalar(0.01) * q.k.pSat);
                    v = ((-q.mv) * la) * neg;
                } else {
                    c = ((q.mc * (la * la)) * maxS(dp, scalar(0))) / maxS(dp, scalar(0.01) * q.k.pSat);
                    v = (-q.mv) * minS(dp, scalar(0));
                }
            } else {  // Merkle
                if (pressure) {
                    c = (q.mc * (scalar(1) - la)) * pos0;
                    v = ((-q.mv) * la) * neg;
                } else {
                    c = q.mc * maxS(dp, scalar(0));
                    v = (-q.mv) * minS(dp, scalar(0));
                }
            }
            // mDot12 = the liquid is phase 2 ? reverse(mDotcv) : mDotcv
            o1[i] = l2 ? v : c;
            o2[i] = l2 ? c : v;
        });
}

void InterSolver::vofCavitationAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const {
    Array<scalar> m1, m2;
    vofCavitationRates(false, m1, m2);
    const label nc = ctx_->nCells();
    Su = Array<scalar>(nc);
    Sp = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar r1 = rho1_, r2 = rho2_;
    const scalar* x1 = m1.data();
    const scalar* x2 = m2.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    scalar* su = Su.data();
    scalar* sp = Sp.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // fvModels().source(alpha_i): vDot - fvm::Sp(vDot1Alpha2 +
            // vDot2Alpha1) with vDot = mDot/rho_i; Su = -source/V, Sp = diag/V.
            const scalar y11 = x1[c] / r1, y21 = x2[c] / r1;
            const scalar y12 = x1[c] / r2, y22 = x2[c] / r2;
            const scalar Sp1 = (-(V * (y11 + y21))) / V;
            const scalar Sp2 = (-(V * (y12 + y22))) / V;
            const scalar Su1 = (V * y11) / V, Su2 = (V * y22) / V;
            su[c] = a2[c] * Su1 - a1[c] * (Su2 + Sp2);
            sp[c] = a2[c] * Sp1 + a1[c] * Sp2;
        });
}

void InterSolver::vofCavitationPressureSource(Array<scalar>& diag, Array<scalar>& source) const {
    Array<scalar> m1, m2;
    vofCavitationRates(true, m1, m2);
    const label nc = ctx_->nCells();
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar pSat = vofCavitation_.pSat, r1 = rho1_, r2 = rho2_;
    const scalar* x1 = m1.data();
    const scalar* x2 = m2.data();
    const scalar* rho = rho_->internal().data();
    const scalar* gh = gh_->internal().data();
    scalar* d = diag.data();
    scalar* s = source.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // Phase i (s = +1, -1): fvm::Sp(s (vDot1P - vDot2P), p_rgh) +
            // s (vDot1P - vDot2P) rho gh - s (vDot1P - vDot2P) pSat, with
            // vDot = mDot/rho_i.
            const scalar A1 = x1[c] / r1 - x2[c] / r1;
            const scalar A2 = -(x1[c] / r2 - x2[c] / r2);
            const scalar s1 = -(V * ((A1 * rho[c]) * gh[c])) + V * (A1 * pSat);
            const scalar s2 = -(V * ((A2 * rho[c]) * gh[c])) + V * (A2 * pSat);
            d[c] = V * A1 + V * A2;
            s[c] = s1 + s2;
        });
}

void InterSolver::addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) {
    if (foundationVoF_ && fvOptions_) {
        // OpenFOAM 14 fvModels().sourceProxy(alpha_i, p_rgh) of phase volume
        // sources: the volumetric rate on the right-hand side (this matrix is
        // its negative).
        for (const auto& o : fvOptions_->options()) {
            auto* ps = dynamic_cast<fv::VoFPhaseSource*>(o.get());
            Array<scalar> Sv;
            if (!ps || !ps->phaseContinuity(Sv)) continue;
            scalar* S = pEqn.source().data();
            const scalar* sv = Sv.data();
            parallel_for(ctx_->nCells(), VELA_LAMBDA(label i) { S[i] -= sv[i]; });
        }
    }
    if (vofCavitation_.model < 0) return;
    // OpenFOAM's div(phiHbyA) - laplacian(rAUf, p_rgh) == sources, cached
    // before the non-orthogonal loop; this matrix is its negative.
    if (firstNonOrth) vofCavitationPressureSource(vofCavPDiag_, vofCavPSrc_);
    const label nc = ctx_->nCells();
    scalar* D = pEqn.ldu().diag().data();
    scalar* S = pEqn.source().data();
    const scalar* dg = vofCavPDiag_.data();
    const scalar* sr = vofCavPSrc_.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            D[i] += dg[i];
            S[i] += sr[i];
        });
}

void InterSolver::vofCavitationContinuity() {
    // fvc::ddt(rho) + fvc::div(rhoPhi), rho's old level from the start of
    // the time step; on a moving mesh the Euler ddt takes the old level
    // times V0/V.
    const label nc = ctx_->nCells();
    const auto dv = fv::fvc::div(*rhoPhi_);
    vofCavContErr_ = Array<scalar>(nc);
    scalar* o = vofCavContErr_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* d = dv.internal().data();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    if (meshMoving()) {
        const fv::FvView v = ctx_->view();
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = rDt * (r[i] - r0[i] * v.m.V0[i] / v.m.V[i]) + d[i]; });
        return;
    }
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = rDt * (r[i] - r0[i]) + d[i]; });
}

}  // namespace vela::solvers
