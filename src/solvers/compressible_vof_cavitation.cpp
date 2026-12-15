// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 13's compressible::VoFCavitation fvModel for the Foundation
// compressibleVoF solver: the Kunz, Merkle and Schnerr-Sauer mass-transfer
// rates evaluated with each cell's phase densities, and the terms they add
// to the alpha, p_rgh and continuity equations. Each expression follows
// OpenFOAM 13's order of operations, so that results agree to round-off.

#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/compressible_inter.hpp"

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

}  // namespace

void CompressibleInterSolver::readCavitation(const std::vector<std::pair<std::string, std::string>>& models) {
    if (models.empty()) return;
    if (models.size() > 1)
        io::refuse("VoFCavitation", "more than one compressible::VoFCavitation fvModel is not supported");
    const auto& [name, file] = models.front();
    static thread_local io::Dictionary fd;  // kept alive for the unread-keyword scan
    fd = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& d = fd.subDict(name);
    const std::string model = d.get<std::string>("model");
    const io::Dictionary* cp = d.findDict(model + "Coeffs");
    const io::Dictionary& c = cp ? *cp : d;
    Cavitation& cav = cavitation_;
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
        io::refuse("VoFCavitation", file + ": " + name +
                                        ": only a constant saturation pressure (pSat <value>;) is implemented");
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

void CompressibleInterSolver::cavitationRates(bool pressure, Array<scalar>& m1, Array<scalar>& m2) const {
    const label nc = ctx_->nCells();
    m1 = Array<scalar>(nc);
    m2 = Array<scalar>(nc);
    const Cavitation k = cavitation_;
    const bool l2 = k.liquid2;
    const scalar* p = pStatic_->internal().data();
    const scalar* al = (l2 ? alpha2_ : alpha1_)->internal().data();
    const scalar* av = (l2 ? alpha1_ : alpha2_)->internal().data();
    const scalar* rl = (l2 ? thermo2_ : thermo1_)->rhoField()->internal().data();
    const scalar* rv = (l2 ? thermo1_ : thermo2_)->rhoField()->internal().data();
    scalar* o1 = m1.data();
    scalar* o2 = m2.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar la = limit01(al[i]);
            const scalar dp = p[i] - k.pSat;
            const scalar pos0 = dp >= 0 ? scalar(1) : scalar(0);
            const scalar neg = dp < 0 ? scalar(1) : scalar(0);
            scalar c = 0, v = 0;  // condensation, vaporisation
            if (k.model == 2) {
                // SchnerrSauer::pCoeff
                const scalar rho = la * rl[i] + (scalar(1) - la) * rv[i];
                const scalar rRb = std::pow((k.n * la) / (k.alphaNuc - la), scalar(1.0 / 3.0));
                const scalar pc = (((scalar(3) * rl[i]) * rv[i]) * std::sqrt(scalar(2.0 / 3.0) / rl[i])) * rRb /
                                  (rho * std::sqrt(absS(dp) + scalar(0.01) * k.pSat));
                if (pressure) {
                    c = (((k.Cc * (scalar(1) - la)) * pos0) * la) * pc;
                    v = ((((-k.Cv) * (k.alphaNuc - la)) * neg) * la) * pc;
                } else {
                    c = ((k.Cc * la) * pc) * maxS(dp, scalar(0));
                    v = (((-k.Cv) * (k.alphaNuc - la)) * pc) * minS(dp, scalar(0));
                }
            } else if (k.model == 0) {  // Kunz
                const scalar mc = (k.Cc * rv[i]) / k.tInf;
                const scalar mv = (k.Cv * rv[i]) / (((scalar(0.5) * rl[i]) * k.UInf) * k.tInf);
                if (pressure) {
                    const scalar lv = limit01(av[i]);
                    c = (((mc * lv) * (la * la)) * pos0) / maxS(dp, scalar(0.01) * k.pSat);
                    v = ((-mv) * la) * neg;
                } else {
                    c = ((mc * (la * la)) * maxS(dp, scalar(0))) / maxS(dp, scalar(0.01) * k.pSat);
                    v = (-mv) * minS(dp, scalar(0));
                }
            } else {  // Merkle
                const scalar mv = (k.Cv * rl[i]) / (k.UInf * rv[i]);
                if (pressure) {
                    const scalar lv = limit01(av[i]);
                    c = (k.mcMerkle * lv) * pos0;
                    v = ((-mv) * la) * neg;
                } else {
                    c = k.mcMerkle * maxS(dp, scalar(0));
                    v = (-mv) * minS(dp, scalar(0));
                }
            }
            // mDot12 = liquid is phase 2 ? reverse(mDotcv) : mDotcv
            o1[i] = l2 ? v : c;
            o2[i] = l2 ? c : v;
        });
}

void CompressibleInterSolver::cavitationAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const {
    Array<scalar> m1, m2;
    cavitationRates(false, m1, m2);
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    const scalar* x1 = m1.data();
    const scalar* x2 = m2.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* r1 = thermo1_->rhoField()->internal().data();
    const scalar* r2 = thermo2_->rhoField()->internal().data();
    scalar* su = Su.data();
    scalar* sp = Sp.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // alpha_i equation: mDot (1 - alpha_i) - Sp(mDot1Alpha2 + mDot2Alpha1)
            const scalar diag = -(V * (x1[c] + x2[c]));
            const scalar Sp1 = diag / V, Sp2 = diag / V;
            const scalar Su1 = (V * x1[c]) / V, Su2 = (V * x2[c]) / V;
            const scalar a2r1 = a2[c] / r1[c], a1r2 = a1[c] / r2[c];
            su[c] = a2r1 * Su1 - a1r2 * (Su2 + Sp2);
            sp[c] = a2r1 * Sp1 + a1r2 * Sp2;
        });
}

void CompressibleInterSolver::cavitationPressureSource(Array<scalar>& diag, Array<scalar>& source) const {
    Array<scalar> m1, m2;
    cavitationRates(true, m1, m2);
    const label nc = ctx_->nCells();
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar pSat = cavitation_.pSat;
    const scalar* x1 = m1.data();
    const scalar* x2 = m2.data();
    const scalar* rho = rho_->internal().data();
    const scalar* gh = gh_->internal().data();
    const scalar* r1 = thermo1_->rhoField()->internal().data();
    const scalar* r2 = thermo2_->rhoField()->internal().data();
    scalar* d = diag.data();
    scalar* s = source.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // Phase 1 (s = +1): Sp(dm, p_rgh) + dm rho gh - (mDot1P pSat1 - mDot2P pSat2);
            // phase 2 (s = -1) the negative; each divided by its density.
            const scalar dm = x1[c] - x2[c];
            const scalar f1 = (dm * rho[c]) * gh[c];
            const scalar f2 = x1[c] * pSat - x2[c] * pSat;
            const scalar src = -(V * f1) + V * f2;
            d[c] = (V * dm) / r1[c] + (-(V * dm)) / r2[c];
            s[c] = src / r1[c] + (-src) / r2[c];
        });
}

void CompressibleInterSolver::cavitationContinuity(Array<scalar>& S1, Array<scalar>& S2) const {
    Array<scalar> m1, m2;
    cavitationRates(false, m1, m2);
    const label nc = ctx_->nCells();
    S1 = Array<scalar>(nc);
    S2 = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar* x1 = m1.data();
    const scalar* x2 = m2.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    scalar* o1 = S1.data();
    scalar* o2 = S2.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // s (mDot1Alpha2 alpha2 - mDot2Alpha1 alpha1), through a matrix
            // source and (M & rho) = -source/V.
            const scalar x = x1[c] * a2[c] - x2[c] * a1[c];
            o1[c] = (V * x) / V;
            o2[c] = (V * -x) / V;
        });
}

}  // namespace vela::solvers
