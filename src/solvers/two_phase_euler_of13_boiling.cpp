// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// OpenFOAM 13 multiphaseEuler wall heat transfer and boiling:
//   - saturation temperatures (constant, or a Function1 table of p) and the
//     pressureImplicit linearisation of heatTransferLimitedPhaseChange;
//   - the wallBoiling fvModel (the RPI model: a partitioning model, the
//     LemmertChawla nucleation site density, the TolubinskiKostanchuk
//     departure diameter and the KocamustafaogullariIshii departure
//     frequency), which solves for the liquid's wall temperature by
//     bisection on the wall heat flux balance and gives the evaporation
//     rate of the wall cells and the alphat of both phases on the wall
//     (alphatBoilingWallFunction);
//   - multiphaseExternalTemperature, the externalTemperature wall of one
//     phase of several (the other phases' conductances in parallel).
// The formulas follow OpenFOAM 13 term by term, so that the results agree
// to round-off.

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"
#include "vela/thermo/thermo_kernels.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

constexpr int kMaxPh = 6;

// OpenFOAM 13's small (machine epsilon), rootSmall, vSmall, rootVSmall,
// vGreat and rootVGreat.
VELA_HD inline scalar wbSmall() { return std::numeric_limits<scalar>::epsilon(); }
inline scalar wbRootSmall() { return std::sqrt(std::numeric_limits<scalar>::epsilon()); }
VELA_HD inline scalar wbVSmall() { return std::numeric_limits<scalar>::min(); }
[[maybe_unused]] inline scalar wbRootVSmall() { return std::sqrt(std::numeric_limits<scalar>::min()); }
inline scalar wbVGreat() { return std::numeric_limits<scalar>::max() / 10; }
[[maybe_unused]] inline scalar wbRootVGreat() { return std::sqrt(std::numeric_limits<scalar>::max() / 10); }
constexpr scalar kPiWb13 = scalar(3.14159265358979323846);

VELA_HD inline scalar pow025S(scalar x) { return std::sqrt(std::sqrt(x)); }

// Tsat(p): constant, or OpenFOAM 13's Table with linearInterpolationWeights
// (the interval of the last sample below p, f = (p - x_i)/(x_i+1 - x_i),
// 0 + (1 - f) y_i + f y_i+1; clamped at the ends).
struct SatTable {
    int type = 0;
    scalar T = 0;
    const scalar* x = nullptr;
    const scalar* y = nullptr;
    label n = 0;
    VELA_HD scalar operator()(scalar t) const {
        if (type == 0) return T;
        if (t <= x[0]) return scalar(0) + scalar(1) * y[0];
        if (t >= x[n - 1]) return scalar(0) + scalar(1) * y[n - 1];
        label lo = 0, hi = n - 1;  // x[lo] < t <= x[hi]
        while (hi - lo > 1) {
            const label mid = (lo + hi) / 2;
            if (x[mid] < t)
                lo = mid;
            else
                hi = mid;
        }
        const scalar f = (t - x[lo]) / (x[lo + 1] - x[lo]);
        scalar v = scalar(0);
        v += (scalar(1) - f) * y[lo];
        v += f * y[lo + 1];
        return v;
    }
};

SatTable satTable(const TwoPhaseEulerSolver::Of13PhaseChange& pc) {
    SatTable s;
    s.type = pc.satType == 0 ? 0 : 1;
    s.T = pc.Tsat;
    s.x = pc.satX.data();
    s.y = pc.satY.data();
    s.n = pc.satX.size();
    return s;
}

// compressible::alphatJayatillekeWallFunction: P(Prat), yPlusTherm and the
// convective alphat of one face.
VELA_HD inline scalar jayP13(scalar Prat) {
    return 9.24 * (std::pow(Prat, scalar(0.75)) - 1) * (1 + 0.28 * std::exp(-0.007 * Prat));
}
VELA_HD inline scalar jayAlphat13(scalar E, scalar kappa, scalar Cmu, scalar Prt, scalar rhow, scalar nuw,
                                  scalar kappaW, scalar CpW, scalar y, scalar kc) {
    const scalar alphaw = kappaW / CpW;
    const scalar Pr = rhow * nuw / alphaw;
    const scalar Prat = Pr / Prt;
    const scalar yPlus = pow025S(Cmu) * y * std::sqrt(kc) / nuw;
    const scalar P = jayP13(Prat);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = 1 - 1 / (ypt * kappa * Prat);
        const scalar dypt = -f / df;
        ypt += dypt;
        if (ypt < wbVSmall()) {
            ypt = 0;
            break;
        }
        if (absS(dypt) < scalar(0.01)) break;
    }
    if (!(yPlus > ypt)) return 0;
    const scalar Tplus = Prt * (std::log(E * yPlus) / kappa + P);
    const scalar alphaByAlphaEff = Tplus / Pr / yPlus;
    return alphaw * maxS(1 / alphaByAlphaEff - 1, scalar(0));
}

// The same with y+ given (the nut wall function's own yPlus()).
VELA_HD inline scalar jayAlphatYPlus13(scalar E, scalar kappa, scalar Prt, scalar rhow, scalar nuw, scalar kappaW,
                                       scalar CpW, scalar yPlus) {
    const scalar alphaw = kappaW / CpW;
    const scalar Pr = rhow * nuw / alphaw;
    const scalar Prat = Pr / Prt;
    const scalar P = jayP13(Prat);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = 1 - 1 / (ypt * kappa * Prat);
        const scalar dypt = -f / df;
        ypt += dypt;
        if (ypt < wbVSmall()) {
            ypt = 0;
            break;
        }
        if (absS(dypt) < scalar(0.01)) break;
    }
    if (!(yPlus > ypt)) return 0;
    const scalar Tplus = Prt * (std::log(E * yPlus) / kappa + P);
    const scalar alphaByAlphaEff = Tplus / Pr / yPlus;
    return alphaw * maxS(1 / alphaByAlphaEff - 1, scalar(0));
}

// partitioningModel::wetFraction.
VELA_HD inline scalar wetFraction13(int type, scalar aCrit, scalar a0, scalar a1, scalar a) {
    switch (type) {
        case 0: {  // Lavieville
            const scalar x = a - aCrit;
            const scalar p0 = x >= 0 ? scalar(1) : scalar(0);
            const scalar n = x < 0 ? scalar(1) : scalar(0);
            return p0 * (1 - 0.5 * std::exp(-20 * x)) + n * (0.5 * std::pow(a / aCrit, 20 * aCrit));
        }
        case 1:  // phaseFraction
            return a;
        case 2:  // linear
            return minS(maxS((a - a0) / (a1 - a0), scalar(0)), scalar(1));
        default: {  // cosine
            const scalar p0 = a1 - a >= 0 ? scalar(1) : scalar(0);
            const scalar n0 = a0 - a < 0 ? scalar(1) : scalar(0);
            const scalar n1 = a1 - a < 0 ? scalar(1) : scalar(0);
            return p0 * (n0 * (0.5 * (1 - std::cos(kPiWb13 * (a - a0) / (a1 - a0))))) + n1;
        }
    }
}

// The model's coefficients and the lagged properties of one boiling patch
// (wallBoiling::laggedProperties), device pointers in boundary-face
// numbering unless noted.
struct WbView {
    // model
    scalar Cn, NRef, deltaTRef, dRef, dMax, dMin, Cf, Prt, bwtr, sigma, magG, logVGreat;
    bool liquidTWF;
    // nut wall function of the liquid (E, kappa, Cmu)
    scalar EL, kappaL, CmuL;
    SatTable sat;
    // patch
    label start, b0, nInt;
    FvMeshView m;
    // liquid
    const scalar *alphaL, *TLb, *TLc, *pb, *rhoL, *muL, *CpL, *kappaLw, *kLb, *y, *atL;
    thermo::FluidThermo::MixtureView mvL, mvV;
    // the liquid temperature condition: 0 fixed, 1 zero gradient, 2 fixed
    // gradient, 3 mixed (coefficients per patch face)
    int Tkind;
    const scalar *Tvf, *Trv, *Trg;
};

struct WbLag {
    scalar alphaL, atConvL, AbyV, rhoL, rhoV, CpL, nuL, kbcL, yPlusL, P, TcL, Tsat, L, Tw, delta;
    scalar isFixed, h, hTaQa;
};

VELA_HD inline WbLag wbLagged(const WbView& w, label k, scalar rhoVface, scalar rhoV) {
    (void)rhoVface;
    WbLag l;
    const label f = w.start + k;
    const label b = w.b0 + k;
    const label c = w.m.owner[f];
    l.delta = w.m.deltaCoeffs[f];
    l.alphaL = w.alphaL[b];
    l.AbyV = w.m.magSf[f] / w.m.V[c];
    l.rhoL = w.rhoL[b];
    l.rhoV = rhoV;
    l.CpL = w.CpL[b];
    l.nuL = w.muL[b] / w.rhoL[b];
    l.kbcL = w.kappaLw[b] / l.CpL;
    l.yPlusL = pow025S(w.CmuL) * std::sqrt(w.kLb[b]) * w.y[b] / l.nuL;
    l.P = jayP13(l.rhoL * l.nuL / l.kbcL / w.Prt);
    l.TcL = w.TLc[c];
    l.Tsat = w.sat(w.pb[b]);
    l.Tw = w.TLb[b];
    l.L = w.mvV.face(b).Ha(w.pb[b], l.Tw) - w.mvL.face(b).Ha(w.pb[b], l.Tw);
    // getLiquidTemperaturePatchField
    const scalar at = w.atL[b];
    if (w.Tkind == 0) {
        const scalar rvg = std::sqrt(std::numeric_limits<scalar>::max() / 10);
        l.isFixed = 1;
        l.h = rvg;
        l.hTaQa = rvg * l.Tw;
    } else if (w.Tkind == 1) {
        l.isFixed = 0;
        l.h = 0;
        l.hTaQa = 0;
    } else if (w.Tkind == 2) {
        l.isFixed = 0;
        l.h = 0;
        l.hTaQa = at * l.CpL * w.Trg[k];
    } else {
        const scalar vf = w.Tvf[k];
        const scalar rvs = std::sqrt(std::numeric_limits<scalar>::min());
        l.isFixed = vf - 1 + std::sqrt(std::numeric_limits<scalar>::epsilon()) >= 0 ? scalar(1) : scalar(0);
        l.h = vf / maxS(1 - vf, rvs) * at * l.CpL * l.delta;
        l.hTaQa = l.h * w.Trv[k] + at * l.CpL * w.Trg[k];
    }
    l.atConvL = 0;
    return l;
}

struct WbOut {
    scalar dDep, fDep, N, qQ, qE, mDot, q;
};

// wallBoiling::calcBoiling at the liquid wall temperature T.
VELA_HD inline WbOut wbCalc(const WbView& w, const WbLag& l, scalar wet, scalar T) {
    WbOut o;
    scalar Tl;
    if (!w.liquidTWF) {
        Tl = l.TcL;
    } else {
        const scalar TyPlus250 = w.Prt * (std::log(w.EL * 250) / w.kappaL + l.P);
        const scalar TyPlus = w.Prt * (std::log(w.EL * maxS(l.yPlusL, scalar(11))) / w.kappaL + l.P);
        Tl = T - (TyPlus250 / TyPlus) * (T - l.TcL);
    }
    // TolubinskiKostanchuk (T45 = 45 K)
    o.dDep = maxS(minS(w.dRef * std::exp(-(l.Tsat - Tl) / scalar(45)), w.dMax), w.dMin);
    // KocamustafaogullariIshii
    o.fDep = (w.Cf / o.dDep) * pow025S(w.sigma * w.magG * (l.rhoL - l.rhoV) / (l.rhoL * l.rhoL));
    // LemmertChawla, at the liquid's wall temperature
    o.N = w.Cn * w.NRef * std::pow(maxS((l.Tw - l.Tsat) / w.deltaTRef, scalar(0)), scalar(1.805));
    const scalar Ja = l.rhoL * l.CpL * maxS(l.Tsat - Tl, scalar(0)) / (l.rhoV * l.L);
    const scalar Al = wet * 4.8 * std::exp(minS(-Ja / 80, w.logVGreat));
    const scalar A2 = minS(kPiWb13 * (o.dDep * o.dDep) * o.N * Al / 4, scalar(1));
    const scalar A1 = maxS(1 - A2, scalar(1e-4));
    const scalar A2E = minS(kPiWb13 * (o.dDep * o.dDep) * o.N * Al / 4, scalar(5));
    o.mDot = (1.0 / 6.0) * A2E * o.dDep * l.rhoV * o.fDep * l.AbyV;
    const scalar hQ = 2 * l.kbcL * l.CpL * o.fDep *
                      std::sqrt(w.bwtr / maxS(o.fDep, wbSmall()) / (kPiWb13 * l.kbcL / l.rhoL));
    o.qQ = A2 * hQ * maxS(T - Tl, scalar(0));
    o.qE = o.mDot * l.L / l.AbyV;
    const scalar gradT = l.delta * maxS(T - l.TcL, wbSmall() * l.TcL);
    o.q = A1 * l.atConvL * l.CpL * gradT + o.qQ + o.qE;
    return o;
}

// R(T) = calcBoiling(T) - hTaPlusQa + h T.
VELA_HD inline scalar wbR(const WbView& w, const WbLag& l, scalar wet, scalar T) {
    return wbCalc(w, l, wet, T).q - l.hTaQa + l.h * T;
}

std::string wbListText(const std::vector<double>& v) {
    char buf[64];
    bool same = true;
    for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
    if (v.empty() || same) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : v[0]);
        return buf;
    }
    std::string t = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", v[k]);
        t += buf;
    }
    return t + ")";
}

}  // namespace

// ------------------------------------------------------------ saturation

void TwoPhaseEulerSolver::of13ReadSaturation(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src) {
    // saturationTemperature { type constant; value T; } or { type function1;
    // function <a linear, clamped table of p>; }.
    const io::Dictionary& sd = d.subDict("saturationTemperature");
    const std::string st = sd.get<std::string>("type");
    if (st == "constant") {
        pc.satType = 0;
        pc.Tsat = static_cast<scalar>(sd.get<double>("value"));
        return;
    }
    if (st == "function1") {
        const auto f = fv::Function1<scalar>::New("function", sd);
        std::vector<double> x;
        std::vector<scalar> y;
        if (!f->linearTable(x, y))
            io::refuse("saturationTemperatureModel", src + ": saturation temperature function1 with a " + f->type() +
                                                         " function is not implemented yet (a linear, clamped table)");
        pc.satType = 2;
        std::vector<scalar> xs(x.begin(), x.end());
        pc.satX = Array<scalar>(xs);
        pc.satY = Array<scalar>(y);
        return;
    }
    io::refuse("saturationTemperatureModel",
               src + ": saturation temperature model " + st + " is not implemented (constant, function1)");
}

void TwoPhaseEulerSolver::of13Tsat(const Of13PhaseChange& pc, const scalar* p, label n, scalar* out) const {
    const SatTable s = satTable(pc);
    parallel_for(n, VELA_LAMBDA(label c) { out[c] = s(p[c]); });
}

void TwoPhaseEulerSolver::of13PressureImplicitPhaseChange(int i, Array<scalar>& D, Array<scalar>& S) const {
    // heatTransferLimitedPhaseChange::addSup(p_rgh): eqn +=
    // correction(fvm::Sp(s dmDotdp, p_rgh)), s = -1 for the first phase;
    // pEqnComp -= eqn/rho.
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (!pc.pressureImplicit || (pc.p1 != i && pc.p2 != i)) continue;
        if (D.size() != nc) zeroedArrayS(D, nc);
        if (S.size() != nc) zeroedArrayS(S, nc);
        // multiphaseEulerCavitation adds correction(Sp(c - v, p_rgh)) to both
        // phases' equations, unsigned.
        const scalar s = pc.kind == 4 ? scalar(1) : pc.p1 == i ? scalar(-1) : scalar(1);
        const scalar* dd = pc.dmDotdp.data();
        const scalar* pr = p_->internal().data();
        const scalar* r = phases_[static_cast<std::size_t>(i)].thermo->rhoField()->internal().data();
        scalar* d = D.data();
        scalar* o = S.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                const scalar diag = V * (s * dd[c]);
                const scalar x = diag * pr[c] / V;
                d[c] -= diag / r[c];
                o[c] -= (V * x) / r[c];
            });
    }
}

void TwoPhaseEulerSolver::of13JayatillekeAlphat(int i) {
    // compressible::alphatJayatillekeWallFunction::alphat: E and kappa of
    // the nut wall function, nuw = the laminar nu of the face, alphaw =
    // kappa/Cp of the face (the thermo's stored values), y+ = nutw.yPlus().
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    auto* ev = dynamic_cast<models::EddyViscosity*>(ph.turbulence.get());
    if (!ev)
        io::refuse("bc", "alphat." + ph.name +
                             ": compressible::alphatJayatillekeWallFunction needs an eddy-viscosity "
                             "turbulence model of the phase");
    // The wall function's nu(patchi) and y+ take the thermo's current mu/rho
    // (the model's own nu field is from its last correct()).
    if (ph.nu) phaseNu(i, *ph.nu);
    ev->correctViscosity();
    of13ReadNutWalls(i);
    of13NeedsBoundaryCp_ = true;
    of13StoreBoundaryCpKappa(i);
    const label nb = ctx_->nBoundaryFaces();
    Array<scalar> yp(nb);
    const thermo::FluidThermo& th = *ph.thermo;
    const scalar* rb = th.rhoField()->boundary().data();
    const scalar* mub = th.mu().boundary().data();
    const scalar* cpb = ph.of13CpB.data();
    const scalar* kb = ph.of13KappaB.data();
    scalar* ab = ph.alphat->boundary().data();
    for (const auto& [patchi, Prt] : ph.of13JayWalls) {
        if (!ev->wallFunctionYPlus(patchi, yp.data()))
            io::refuse("bc", "alphat." + ph.name + " patch " + ctx_->patches()[patchi].name +
                                 ": compressible::alphatJayatillekeWallFunction needs a nut wall function there");
        const auto& w = ph.of13NutWall[static_cast<std::size_t>(patchi)];
        const scalar kappa = w[1], E = w[2], prt = Prt;
        const label b0 = ph.alphat->patchField(patchi).boundaryStart();
        const scalar* y = yp.data();
        parallel_for(
            ph.alphat->patchField(patchi).size(), VELA_LAMBDA(label j) {
                const label b = b0 + j;
                ab[b] = jayAlphatYPlus13(E, kappa, prt, rb[b], mub[b] / rb[b], kb[b], cpb[b], y[b]);
            });
    }
}

// ---------------------------------------------------- boundary Cp, kappa

void TwoPhaseEulerSolver::of13StoreBoundaryCpKappa(int i) {
    if (!of13NeedsBoundaryCp_) return;
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const thermo::FluidThermo& th = *ph.thermo;
    const label nb = ctx_->nBoundaryFaces();
    if (ph.of13CpB.size() != nb) {
        ph.of13CpB = Array<scalar>(nb);
        ph.of13KappaB = Array<scalar>(nb);
    }
    if (nb == 0) return;
    if (th.storedCpBoundary().size() == nb) {
        ph.of13CpB = th.storedCpBoundary().clone();
        ph.of13KappaB = th.storedKappaBoundary().clone();
        return;
    }
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const scalar* pb = th.p().boundary().data();
    const scalar* Tb = th.T().boundary().data();
    scalar* cp = ph.of13CpB.data();
    scalar* kp = ph.of13KappaB.data();
    thermo::forThermoFaces(
        mv, 0, nb, VELA_LAMBDA(label b, const thermo::ThermoProperties& tp) {
            cp[b] = tp.Cp(pb[b], Tb[b]);
            kp[b] = tp.kappa(pb[b], Tb[b]);
        });
}

void TwoPhaseEulerSolver::of13ReadNutWalls(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.of13NutWall.empty()) return;
    const label np = static_cast<label>(ctx_->patches().size());
    ph.of13NutWall.assign(static_cast<std::size_t>(np), {scalar(0), scalar(0), scalar(0)});
    if (!case_.hasField("nut." + ph.name, startTimeName_)) return;
    const io::FieldData nut = case_.readField("nut." + ph.name, startTimeName_);
    for (label p = 0; p < np && p < static_cast<label>(nut.patches.size()); ++p) {
        const io::PatchFieldData& pd = nut.patches[static_cast<std::size_t>(p)];
        if (pd.type.find("WallFunction") == std::string::npos) continue;
        ph.of13NutWall[static_cast<std::size_t>(p)] = {
            static_cast<scalar>(pd.dict.getOrDefault<double>("Cmu", 0.09)),
            static_cast<scalar>(pd.dict.getOrDefault<double>("kappa", 0.41)),
            static_cast<scalar>(pd.dict.getOrDefault<double>("E", 9.8))};
    }
}

// --------------------------------------------- multiphaseExternalTemperature

void TwoPhaseEulerSolver::of13ReadExternalWalls() {
    const auto& patches = ctx_->patches();
    const auto& Sf = ctx_->mesh().hostGeometry().faceAreas;
    for (Phase& ph : phases_) {
        ph.of13ExternalWalls.clear();
        fv::volScalarField& T = ph.thermo->T();
        for (label p = 0; p < T.nPatches(); ++p) {
            if (T.patchField(p).type() != "multiphaseExternalTemperature") continue;
            const io::Dictionary& pd = ph.thermo->Tdata().patches[static_cast<std::size_t>(p)].dict;
            const std::string where = T.name() + " patch " + patches[static_cast<std::size_t>(p)].name +
                                      ": multiphaseExternalTemperature: ";
            Phase::Of13ExternalWall w;
            w.patch = p;
            const Patch& pt = patches[static_cast<std::size_t>(p)];
            for (label k = 0; k < pt.size; ++k) w.area += mag(Sf[static_cast<std::size_t>(pt.start + k)]);
            w.area = parallel::sum(w.area);
            if (pd.found("Q")) w.Q = fv::Function1<scalar>::New("Q", pd);
            if (pd.found("q")) w.q = fv::Function1<scalar>::New("q", pd);
            if (pd.found("h")) w.h = fv::Function1<scalar>::New("h", pd);
            if (pd.found("emissivity")) {
                w.haveEmissivity = true;
                w.emissivity = static_cast<scalar>(pd.get<double>("emissivity"));
            }
            if (w.h || w.haveEmissivity) w.Ta = fv::Function1<scalar>::New("Ta", pd);
            if (pd.found("thicknessLayers") || pd.found("kappaLayers")) {
                const std::vector<double> t = pd.get<std::vector<double>>("thicknessLayers");
                const std::vector<double> k = pd.get<std::vector<double>>("kappaLayers");
                if (t.size() != k.size())
                    throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
                double res = 0;
                for (std::size_t j = 0; j < t.size(); ++j) res += t[j] / k[j];
                w.layerRes = static_cast<scalar>(res);
                w.haveLayers = true;
            }
            if (pd.found("qr")) io::refuse("multiphaseExternalTemperature", where + "qr (radiation) is not implemented");
            w.relaxation = static_cast<scalar>(pd.getOrDefault<double>("relaxation", 1));
            ph.of13ExternalWalls.push_back(std::move(w));
            of13NeedsBoundaryCp_ = true;
        }
    }
}

namespace {
struct ExtPhases {
    int n = 0, self = 0;
    const scalar* a[kMaxPh] = {};
    const scalar* k[kMaxPh] = {};
    const scalar* cp[kMaxPh] = {};
    const scalar* at[kMaxPh] = {};
    const scalar* Tb[kMaxPh] = {};
    const scalar* Tc[kMaxPh] = {};
};
}  // namespace

void TwoPhaseEulerSolver::of13ExternalWallCoeffs(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (ph.of13ExternalWalls.empty()) return;
    const double t = time_->value();
    ExtPhases E;
    E.n = nPhases();
    if (E.n > kMaxPh) throw std::runtime_error("multiphaseExternalTemperature: more than six phases");
    E.self = i;
    for (int j = 0; j < E.n; ++j) {
        const Phase& pj = phases_[static_cast<std::size_t>(j)];
        if (pj.of13CpB.size() != ctx_->nBoundaryFaces()) of13StoreBoundaryCpKappa(j);
        E.a[j] = pj.alpha->boundary().data();
        E.k[j] = pj.of13KappaB.data();
        E.cp[j] = pj.of13CpB.data();
        E.at[j] = pj.alphat ? pj.alphat->boundary().data() : nullptr;
        E.Tb[j] = pj.thermo->T().boundary().data();
        E.Tc[j] = pj.thermo->T().internal().data();
    }
    const FvMeshView m = ctx_->mesh().view();
    const scalar sigmaSB = scalar(5.670374419e-08);
    for (Phase::Of13ExternalWall& w : ph.of13ExternalWalls) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(ph.thermo->T().patchField(w.patch));
        if (mp.size() == 0) continue;
        const bool hasQ = w.Q || w.q;
        scalar q0 = 0;
        if (w.Q) q0 = static_cast<scalar>(w.Q->value(t)) / w.area;
        if (w.q) q0 = w.Q ? q0 + static_cast<scalar>(w.q->value(t)) : static_cast<scalar>(w.q->value(t));
        const bool hasH = w.h || w.haveEmissivity;
        const scalar Ta = hasH ? static_cast<scalar>(w.Ta->value(t)) : scalar(0);
        const bool haveh = static_cast<bool>(w.h);
        const scalar h0 = haveh ? static_cast<scalar>(w.h->value(t)) : scalar(0);
        const bool haveEm = w.haveEmissivity, haveLayers = w.haveLayers;
        const scalar em = w.emissivity, layerRes = w.layerRes, relax = w.relaxation;
        const label s0 = mp.start(), b0 = mp.boundaryStart();
        scalar* rv = mp.refValue().data();
        scalar* rg = mp.refGrad().data();
        scalar* vf = mp.valueFraction().data();
        const scalar small = wbSmall();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label f = s0 + k, b = b0 + k, c = m.owner[f];
                const auto kEff = [&](int j) {
                    return E.at[j] ? E.k[j][b] + E.cp[j][b] * E.at[j][b] : E.k[j][b];
                };
                const scalar akThis = E.a[E.self][b] * kEff(E.self);
                scalar sumK = 0, sumKTc = 0, sumKT = 0;
                for (int j = 0; j < E.n; ++j) {
                    if (j == E.self) continue;
                    const scalar ak = E.a[j][b] * kEff(j);
                    sumK += ak;
                    sumKTc += ak * E.Tc[j][m.owner[f]];
                    sumKT += ak * E.Tb[j][b];
                }
                const scalar kappa = akThis;
                const bool multi = E.n > 1;
                scalar sKbd = multi ? sumK * m.deltaCoeffs[f] : scalar(0);
                scalar sKTcbd = multi ? sumKTc * m.deltaCoeffs[f] : scalar(0);
                const scalar Tmix = (sumKT + akThis * E.Tb[E.self][b]) / (sumK + akThis);
                bool haveHEff = false;
                scalar hEff = 0;
                if (haveh) {
                    hEff = h0;
                    haveHEff = true;
                }
                if (haveEm) {
                    const scalar x = em * scalar(5.670374419e-08) * (Ta * Ta + Tmix * Tmix) * (Ta + Tmix);
                    hEff = haveHEff ? hEff + x : x;
                    haveHEff = true;
                }
                if (haveHEff && haveLayers) hEff = 1 / (1 / hEff + layerRes);
                bool haveSum = multi;
                if (haveHEff) {
                    sKbd = haveSum ? sKbd + hEff : hEff;
                    sKTcbd = haveSum ? sKTcbd + hEff * Ta : hEff * Ta;
                    haveSum = true;
                }
                const scalar kbd = kappa * m.deltaCoeffs[f];
                const scalar kps = haveSum ? kbd + sKbd : kbd;
                scalar v = haveSum ? sKbd / kps : scalar(0);
                bool haveRef = false;
                scalar r = 0;
                if (haveSum) {
                    r = maxS(sKTcbd, small * kbd * E.Tc[E.self][c]) / maxS(sKbd, small * kbd);
                    haveRef = true;
                }
                if (hasQ) {
                    r = haveRef ? r + q0 / kps : q0 / kps;
                    haveRef = true;
                }
                const scalar g = hasQ ? q0 * m.deltaCoeffs[f] / kps : scalar(0);
                if (relax != 1) {
                    const scalar f0 = v;
                    v = 1 - relax * (1 - f0);
                    r = (f0 * relax * r + (1 - relax) * Tmix) / v;
                }
                vf[k] = v;
                rv[k] = r;
                rg[k] = g;
            });
    }
    (void)sigmaSB;
}

// ------------------------------------------------------------ wallBoiling

namespace {

// The wall boiling submodels (partitioning, nucleation site density,
// departure diameter and frequency) and the wallBoiling options, shared by
// wallBoiling and phaseSurfaceBoiling.
void readBoilingModels(TwoPhaseEulerSolver::Of13WallBoiling& wb, const io::Dictionary& d, const std::string& src,
                       const char* who) {
    const auto sub = [&](const char* k) -> const io::Dictionary& { return d.subDict(k); };
    {
        const io::Dictionary& m = sub("partitioningModel");
        const std::string t = m.get<std::string>("type");
        if (t == "Lavieville") {
            wb.partition = 0;
            wb.alphaCrit = static_cast<scalar>(m.get<double>("alphaCrit"));
        } else if (t == "phaseFraction") {
            wb.partition = 1;
        } else if (t == "linear" || t == "cosine") {
            wb.partition = t == "linear" ? 2 : 3;
            wb.alphaLiquid0 = static_cast<scalar>(m.get<double>("alphaLiquid0"));
            wb.alphaLiquid1 = static_cast<scalar>(m.get<double>("alphaLiquid1"));
        } else {
            io::refuse(who, src + ": partitioningModel " + t +
                                          " is not implemented (Lavieville, phaseFraction, linear, cosine)");
        }
    }
    {
        const io::Dictionary& m = sub("nucleationSiteModel");
        const std::string t = m.get<std::string>("type");
        if (t != "LemmertChawla")
            io::refuse(who, src + ": nucleationSiteModel " + t + " is not implemented (LemmertChawla)");
        wb.Cn = static_cast<scalar>(m.getOrDefault<double>("Cn", 1));
        wb.NRef = static_cast<scalar>(m.getOrDefault<double>("NRef", 9.922e5));
        wb.deltaTRef = static_cast<scalar>(m.getOrDefault<double>("deltaTRef", 10));
    }
    {
        const io::Dictionary& m = sub("departureDiameterModel");
        const std::string t = m.get<std::string>("type");
        if (t != "TolubinskiKostanchuk")
            io::refuse(who,
                       src + ": departureDiameterModel " + t + " is not implemented (TolubinskiKostanchuk)");
        wb.dRef = static_cast<scalar>(m.getOrDefault<double>("dRef", 6e-4));
        wb.dMax = static_cast<scalar>(m.getOrDefault<double>("dMax", 0.0014));
        wb.dMin = static_cast<scalar>(m.getOrDefault<double>("dMin", 1e-6));
    }
    {
        const io::Dictionary& m = sub("departureFrequencyModel");
        const std::string t = m.get<std::string>("type");
        if (t != "KocamustafaogullariIshii")
            io::refuse(who,
                       src + ": departureFrequencyModel " + t + " is not implemented (KocamustafaogullariIshii)");
        wb.Cf = static_cast<scalar>(m.getOrDefault<double>("Cf", 1.18));
    }
    wb.tolerance = static_cast<scalar>(d.getOrDefault<double>("tolerance", static_cast<double>(wbRootSmall())));
    wb.liquidTWallFunction = d.getOrDefault<bool>("useLiquidTemperatureWallFunction", true);
    wb.Prt = static_cast<scalar>(d.getOrDefault<double>("Prt", 0.85));
    wb.waitingTimeRatio = static_cast<scalar>(d.getOrDefault<double>("bubbleWaitingTimeRatio", 0.8));
}

}  // namespace

void TwoPhaseEulerSolver::of13ReadWallBoiling(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src) {
    auto wb = std::make_unique<Of13WallBoiling>();
    readBoilingModels(*wb, d, src, "wallBoiling");
    if (pc.mpair < 0) throw std::runtime_error(src + ": no interface between the phases");
    // Boiling patches: alphatBoilingWallFunction on both phases' alphat.
    Phase& L = phases_[static_cast<std::size_t>(pc.p1)];
    Phase& V = phases_[static_cast<std::size_t>(pc.p2)];
    for (Phase* ph : {&L, &V})
        if (!ph->alphat || !ph->turbulence || !ph->turbulence->findField("k"))
            io::refuse("wallBoiling", src + ": phase " + ph->name +
                                          " needs a RAS turbulence model with k and an alphat field (nut wall functions)");
    of13ReadNutWalls(pc.p1);
    of13ReadNutWalls(pc.p2);
    const auto& patches = ctx_->patches();
    const label nInt = ctx_->nInternalFaces();
    io::FieldData state;
    const bool haveState = case_.hasField(pc.name + ":mDot", startTimeName_);
    if (haveState) state = case_.readField(pc.name + ":mDot", startTimeName_);
    const FvMeshView mvw = ctx_->mesh().view();
    for (label p = 0; p < static_cast<label>(patches.size()); ++p) {
        const bool lb = fv::isWallBoilingAlphatType(L.alphatData.patches[static_cast<std::size_t>(p)].type);
        const bool vb = fv::isWallBoilingAlphatType(V.alphatData.patches[static_cast<std::size_t>(p)].type);
        if (lb != vb)
            throw std::runtime_error(src + ": the field " + (lb ? L.alphat->name() : V.alphat->name()) +
                                     " has a boiling wall function on patch " + patches[static_cast<std::size_t>(p)].name +
                                     " but " + (vb ? L.alphat->name() : V.alphat->name()) + " does not");
        if (!lb) continue;
        const Patch& pt = patches[static_cast<std::size_t>(p)];
        if (L.of13NutWall[static_cast<std::size_t>(p)][0] <= 0 || V.of13NutWall[static_cast<std::size_t>(p)][0] <= 0)
            throw std::runtime_error(src + ": patch " + pt.name + ": nut of both phases needs a wall function");
        Of13WallBoiling::WallPatch w;
        w.patch = p;
        w.start = pt.start;
        w.boundaryStart = pt.start - nInt;
        w.size = pt.size;
        const std::size_t n = static_cast<std::size_t>(pt.size);
        // Face cells and, per distinct cell, its faces in patch order.
        std::vector<label> cells(n), sc, so{0}, sf;
        std::vector<std::vector<label>> byCell;
        std::vector<label> idx;
        {
            Array<label> fc(pt.size);
            label* o = fc.data();
            const label s0 = pt.start;
            parallel_for(pt.size, VELA_LAMBDA(label k) { o[k] = mvw.owner[s0 + k]; });
            cells = fc.toHost();
        }
        {
            std::vector<label> order(n);
            for (std::size_t k = 0; k < n; ++k) order[k] = static_cast<label>(k);
            std::stable_sort(order.begin(), order.end(),
                             [&](label a, label b) { return cells[static_cast<std::size_t>(a)] < cells[static_cast<std::size_t>(b)]; });
            for (std::size_t q = 0; q < n;) {
                const label c = cells[static_cast<std::size_t>(order[q])];
                sc.push_back(c);
                while (q < n && cells[static_cast<std::size_t>(order[q])] == c) sf.push_back(order[q++]);
                so.push_back(static_cast<label>(sf.size()));
            }
        }
        w.cells = Array<label>(cells);
        w.sumCells = Array<label>(sc);
        w.sumOffsets = Array<label>(so);
        w.sumFaces = Array<label>(sf);
        w.nSumCells = static_cast<label>(sc.size());
        const auto entry = [&](const char* key, double deflt) {
            std::vector<double> v(n, deflt);
            if (haveState) {
                const io::PatchFieldData& pd = state.patches[static_cast<std::size_t>(p)];
                if (std::string(key) == "value") {
                    if (pd.hasValue) v = state.patchValues(static_cast<std::size_t>(p), n);
                } else if (pd.dict.found(key)) {
                    v = io::readPatchEntry(pd.dict, key, 1, n);
                }
            }
            return Array<scalar>(std::vector<scalar>(v.begin(), v.end()));
        };
        w.wet = entry("wetFraction", 0);
        w.dDep = entry("dDeparture", static_cast<double>(wbVGreat()));
        w.fDep = entry("fDeparture", 0);
        w.N = entry("nucleationSiteDensity", 0);
        w.qQ = entry("qQuenching", 0);
        w.qE = entry("qEvaporative", 0);
        w.atL = entry("alphatLiquid", 0);
        w.atV = entry("alphatVapour", 0);
        w.mDot = entry("value", 0);
        wb->patches.push_back(std::move(w));
    }
    of13NeedsBoundaryCp_ = true;
    for (int i = 0; i < nPhases(); ++i) of13StoreBoundaryCpKappa(i);
    pc.wb = std::move(wb);
}

void TwoPhaseEulerSolver::of13CorrectWallBoiling(Of13PhaseChange& pc) {
    Of13WallBoiling& wb = *pc.wb;
    log_ << "wallBoiling: " << pc.name << "\n";
    scalar* m = pc.mDot.data();
    for (Of13WallBoiling::WallPatch& w : wb.patches) {
        const label* cells = w.cells.data();
        parallel_for(w.size, VELA_LAMBDA(label k) { m[cells[k]] = 0; });
    }
    for (Of13WallBoiling::WallPatch& w : wb.patches) {
        of13WallBoilingPatch(pc, w);
        const label* sc = w.sumCells.data();
        const label* so = w.sumOffsets.data();
        const label* sf = w.sumFaces.data();
        const scalar* md = w.mDot.data();
        parallel_for(
            w.nSumCells, VELA_LAMBDA(label q) {
                scalar acc = m[sc[q]];
                for (label j = so[q]; j < so[q + 1]; ++j) acc += md[sf[j]];
                m[sc[q]] = acc;
            });
        // gMin/gAverage/gMax of the patch's rates.
        const scalar* x = w.mDot.data();
        const scalar mn = -parallel::max(
            parallel_max<scalar>(w.size, VELA_LAMBDA(label k) { return -x[k]; }, std::numeric_limits<scalar>::lowest()));
        const scalar mx = parallel::max(
            parallel_max<scalar>(w.size, VELA_LAMBDA(label k) { return x[k]; }, std::numeric_limits<scalar>::lowest()));
        const scalar sm = parallel::sum(parallel_sum<scalar>(w.size, VELA_LAMBDA(label k) { return x[k]; }));
        const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(w.size)));
        log_ << "    " << ctx_->patches()[static_cast<std::size_t>(w.patch)].name << ": min/mean/max mDot = " << num(mn)
             << '/' << num(n > 0 ? sm / n : scalar(0)) << '/' << num(mx) << "\n";
    }
}

void TwoPhaseEulerSolver::of13WallBoilingPatch(Of13PhaseChange& pc, Of13WallBoiling::WallPatch& w) {
    if (w.size == 0 && parallel::sum(static_cast<long long>(w.size)) == 0) return;
    const Of13WallBoiling& wb = *pc.wb;
    const Phase& L = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& V = phases_[static_cast<std::size_t>(pc.p2)];
    const auto& tL = dynamic_cast<const models::EddyViscosity&>(*L.turbulence);
    const auto& tV = dynamic_cast<const models::EddyViscosity&>(*V.turbulence);
    WbView v{};
    v.Cn = wb.Cn;
    v.NRef = wb.NRef;
    v.deltaTRef = wb.deltaTRef;
    v.dRef = wb.dRef;
    v.dMax = wb.dMax;
    v.dMin = wb.dMin;
    v.Cf = wb.Cf;
    v.Prt = wb.Prt;
    v.bwtr = wb.waitingTimeRatio;
    v.sigma = mpairs_[static_cast<std::size_t>(pc.mpair)].sigma;
    v.magG = mag(g_);
    v.logVGreat = std::log(wbVGreat());
    v.liquidTWF = wb.liquidTWallFunction;
    const auto& nl = L.of13NutWall[static_cast<std::size_t>(w.patch)];
    const auto& nv = V.of13NutWall[static_cast<std::size_t>(w.patch)];
    v.CmuL = nl[0];
    v.kappaL = nl[1];
    v.EL = nl[2];
    v.sat = satTable(pc);
    v.start = w.start;
    v.b0 = w.boundaryStart;
    v.nInt = ctx_->nInternalFaces();
    v.m = ctx_->mesh().view();
    v.alphaL = L.alpha->boundary().data();
    v.TLb = L.thermo->T().boundary().data();
    v.TLc = L.thermo->T().internal().data();
    v.pb = L.thermo->p().boundary().data();
    v.rhoL = L.thermo->rhoField()->boundary().data();
    v.muL = L.thermo->mu().boundary().data();
    v.CpL = L.of13CpB.data();
    v.kappaLw = L.of13KappaB.data();
    v.kLb = L.turbulence->findField("k")->boundary().data();
    v.y = tL.wallData().y.data();
    v.atL = L.alphat->boundary().data();
    v.mvL = L.thermo->mixtureView();
    v.mvV = V.thermo->mixtureView();
    const fv::PatchField<scalar>& Tp = L.thermo->T().patchField(w.patch);
    const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&Tp);
    if (!mp) throw std::runtime_error(pc.name + ": temperature boundary condition type not recognised");
    using K = fv::MixedPatchField<scalar>::Kind;
    switch (mp->kind()) {
        case K::fixedValue:
            v.Tkind = 0;
            break;
        case K::zeroGradient:
            v.Tkind = 1;
            break;
        case K::fixedGradient:
            v.Tkind = 2;
            break;
        case K::mixed:
            v.Tkind = 3;
            break;
        default:
            throw std::runtime_error(pc.name + ": temperature boundary condition type not recognised");
    }
    v.Tvf = mp->valueFraction().data();
    v.Trv = mp->refValue().data();
    v.Trg = mp->refGrad().data();
    // The vapour's side: rho, the convective alphat (Jayatilleke).
    const scalar* rhoVb = V.thermo->rhoField()->boundary().data();
    const scalar* muVb = V.thermo->mu().boundary().data();
    const scalar* CpVb = V.of13CpB.data();
    const scalar* kapVb = V.of13KappaB.data();
    const scalar* kVc = V.turbulence->findField("k")->internal().data();
    const scalar* yV = tV.wallData().y.data();
    const scalar* kLc = L.turbulence->findField("k")->internal().data();
    const scalar EV = nv[2], kappaV = nv[1], CmuV = nv[0];
    const int part = wb.partition;
    const scalar aCrit = wb.alphaCrit, a0 = wb.alphaLiquid0, a1 = wb.alphaLiquid1;
    const scalar rootSmall = wbRootSmall();
    const scalar tol = wb.tolerance;
    scalar* wet = w.wet.data();
    scalar* atV = w.atV.data();
    scalar* atLw = w.atL.data();
    // The wet fraction, the vapour's alphat and the bracket of the
    // bisection.
    Array<scalar> eFace(w.size);
    scalar* ef = eFace.data();
    parallel_for(
        w.size, VELA_LAMBDA(label k) {
            const label b = v.b0 + k, f = v.start + k, c = v.m.owner[f];
            const scalar aL = v.alphaL[b];
            wet[k] = wetFraction13(part, aCrit, a0, a1, aL);
            const scalar atConvV = jayAlphat13(EV, kappaV, CmuV, v.Prt, rhoVb[b], muVb[b] / rhoVb[b], kapVb[b], CpVb[b],
                                               yV[b], kVc[c]);
            atV[k] = (1 - wet[k]) / maxS(1 - aL, rootSmall) * atConvV;
            WbLag l = wbLagged(v, k, rhoVb[b], rhoVb[b]);
            l.atConvL = jayAlphat13(v.EL, v.kappaL, v.CmuL, v.Prt, v.rhoL[b], l.nuL, v.kappaLw[b], v.CpL[b], v.y[b], kLc[c]);
            const scalar isB = wbR(v, l, wet[k], l.Tsat) < 0 ? scalar(1) : scalar(0);
            const scalar T0 = l.Tsat;
            const scalar T1 = maxS(l.Tw + (l.Tw - l.Tsat), l.Tsat * (1 + std::sqrt(tol)));
            ef[k] = (1 - l.isFixed) * isB * (T1 - T0) / (T0 + T1);
        });
    scalar e = parallel::max(parallel_max<scalar>(
        w.size, VELA_LAMBDA(label k) { return ef[k]; }, -std::numeric_limits<scalar>::max() / 10));
    int nIter = 0;
    for (; e > tol; e /= 2) ++nIter;
    scalar* dDep = w.dDep.data();
    scalar* fDep = w.fDep.data();
    scalar* Nd = w.N.data();
    scalar* qQ = w.qQ.data();
    scalar* qE = w.qE.data();
    scalar* md = w.mDot.data();
    parallel_for(
        w.size, VELA_LAMBDA(label k) {
            const label b = v.b0 + k, f = v.start + k, c = v.m.owner[f];
            WbLag l = wbLagged(v, k, rhoVb[b], rhoVb[b]);
            l.atConvL = jayAlphat13(v.EL, v.kappaL, v.CmuL, v.Prt, v.rhoL[b], l.nuL, v.kappaLw[b], v.CpL[b], v.y[b], kLc[c]);
            const scalar wk = wet[k];
            const scalar isB = wbR(v, l, wk, l.Tsat) < 0 ? scalar(1) : scalar(0);
            scalar T0 = l.Tsat;
            scalar T1 = maxS(l.Tw + (l.Tw - l.Tsat), l.Tsat * (1 + std::sqrt(tol)));
            for (int it = 0; it < nIter; ++it) {
                const scalar Tm = (T0 + T1) / 2;
                const scalar rM = wbR(v, l, wk, Tm);
                const scalar pp = rM > 0 ? scalar(1) : scalar(0);
                const scalar nn = rM <= 0 ? scalar(1) : scalar(0);
                const scalar nT0 = pp * T0 + nn * Tm;
                const scalar nT1 = pp * Tm + nn * T1;
                T0 = nT0;
                T1 = nT1;
            }
            const scalar T = l.isFixed * l.Tw + (1 - l.isFixed) * (T0 + T1) / 2;
            const scalar gradT = l.delta * maxS(T - l.TcL, wbSmall() * l.TcL);
            const WbOut o = wbCalc(v, l, wk, T);
            dDep[k] = o.dDep;
            fDep[k] = o.fDep;
            Nd[k] = o.N;
            qQ[k] = o.qQ;
            qE[k] = o.qE;
            md[k] = o.mDot;
            const scalar atB = o.q / l.CpL / gradT / maxS(l.alphaL, rootSmall);
            atLw[k] = isB * atB + (1 - isB) * l.atConvL;
        });
}

void TwoPhaseEulerSolver::of13BoilingAlphat(int i) {
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.kind != 2 || (pc.p1 != i && pc.p2 != i)) continue;
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!ph.alphat) continue;
        scalar* ab = ph.alphat->boundary().data();
        for (const Of13WallBoiling::WallPatch& w : pc.wb->patches) {
            const scalar* src = pc.p1 == i ? w.atL.data() : w.atV.data();
            const label b0 = w.boundaryStart;
            parallel_for(w.size, VELA_LAMBDA(label k) { ab[b0 + k] = src[k]; });
        }
    }
}

void TwoPhaseEulerSolver::of13WallBoilingWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const {
    // <name>:mDot, a volScalarField: zeroFixedValue patches, and on the
    // boiling patches wallBoilingPhaseChangeRate with the face rates and
    // the model's state.
    fv::volScalarField f = calculated(*ctx_, pc.name + ":mDot");
    f.setInternal(pc.mDot);
    io::FieldData d = toFieldData(f, io::DimensionSet{{1, -3, -1, 0, 0, 0, 0}}, "zeroFixedValue");
    const auto& patches = ctx_->patches();
    for (std::size_t p = 0; p < d.patches.size(); ++p) {
        io::PatchFieldData& pd = d.patches[p];
        if (pd.type != "zeroFixedValue") continue;
        pd.hasValue = false;
        pd.value.clear();
        for (const Of13WallBoiling::WallPatch& w : pc.wb->patches) {
            if (w.patch != static_cast<label>(p)) continue;
            pd.type = "wallBoilingPhaseChangeRate";
            pd.hasValue = true;
            pd.valueUniform = false;
            for (const scalar x : w.mDot.toHost()) pd.value.push_back(static_cast<double>(x));
            const auto list = [](const Array<scalar>& a) {
                const std::vector<scalar> h = a.toHost();
                return std::vector<double>(h.begin(), h.end());
            };
            pd.trailing.setText("wetFraction", wbListText(list(w.wet)));
            pd.trailing.setText("dDeparture", wbListText(list(w.dDep)));
            pd.trailing.setText("fDeparture", wbListText(list(w.fDep)));
            pd.trailing.setText("nucleationSiteDensity", wbListText(list(w.N)));
            pd.trailing.setText("qQuenching", wbListText(list(w.qQ)));
            pd.trailing.setText("qEvaporative", wbListText(list(w.qE)));
            pd.trailing.setText("alphatLiquid", wbListText(list(w.atL)));
            pd.trailing.setText("alphatVapour", wbListText(list(w.atV)));
        }
    }
    (void)patches;
    data.push_back(std::move(d));
}

bool TwoPhaseEulerSolver::phaseYPlusPatch(const std::string& phase, label patchi, scalar* out) const {
    // OpenFOAM 13 yPlus(phase=...): nutWallFunction::yPlus() on wall-function
    // patches, else y sqrt(nuEff |snGrad(U)|)/nu with the momentum transport
    // model's near-wall distance.
    for (const Phase& ph : phases_) {
        if (ph.name != phase) continue;
        if (patchi < 0) return of13_;
        const auto* ev = dynamic_cast<const models::EddyViscosity*>(ph.turbulence.get());
        if (!ev) io::refuse("functionObjects", "yPlus(phase=" + phase + "): the phase has no eddy-viscosity model");
        if (ev->wallFunctionYPlus(patchi, out)) return true;
        const fv::FvView v = ctx_->view();
        const label nInt = v.m.nInternalFaces;
        const auto& pf = ph.U->patchField(patchi);
        const label b0 = pf.boundaryStart();
        const scalar* y = ev->wallData().y.data();
        const Vec3* Ui = ph.U->internal().data();
        const Vec3* Ub = ph.U->boundary().data();
        const scalar* nutB = ev->nut().boundary().data();
        const scalar* rb = ph.thermo->rhoField()->boundary().data();
        const scalar* mub = ph.thermo->mu().boundary().data();
        parallel_for(
            pf.size(), VELA_LAMBDA(label j) {
                const label b = b0 + j;
                const label f = nInt + b;
                const scalar nu = mub[b] / rb[b];
                const scalar magGradU = mag(Ub[b] - Ui[v.m.owner[f]]) * v.m.deltaCoeffs[f];
                out[b] = y[b] * std::sqrt((nu + nutB[b]) * magGradU) / nu;
            });
        return true;
    }
    return false;
}

bool TwoPhaseEulerSolver::phaseMapField(io::FieldData& out) const {
    // OpenFOAM 13/14 phaseMap: <member of the first phase's fraction>.map =
    // sum of i alpha_i over the phases in their phaseProperties order,
    // boundary values included.
    if (phases_.empty()) return false;
    const std::string first = phases_[0].alpha->name();
    const std::string member = first.substr(0, first.rfind('.'));
    fv::volScalarField m = calculated(*ctx_, member + ".map");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* mi = m.internal().data();
    scalar* mb = m.boundary().data();
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        const scalar level = static_cast<scalar>(i);
        const scalar* ai = phases_[i].alpha->internal().data();
        const scalar* ab = phases_[i].alpha->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { mi[c] += level * ai[c]; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { mb[b] += level * ab[b]; });
    }
    out = toFieldData(m, io::DimensionSet{{0, 0, 0, 0, 0, 0, 0}}, "calculated");
    return true;
}

bool TwoPhaseEulerSolver::wallBoilingPropertyField(const std::string& property, io::FieldData& out) const {
    // wallBoilingProperty: wallBoiling:<property>, zero in the cells and on
    // other patches, the property on the boiling patches.
    const Of13PhaseChange* pc = nullptr;
    for (const Of13PhaseChange& x : of13Pc_)
        if (x.kind == 2) {
            if (pc) throw std::runtime_error("wallBoilingProperty: more than one wallBoiling model");
            pc = &x;
        }
    if (!pc) return false;
    io::DimensionSet dims{{0, 0, 0, 0, 0, 0, 0}};
    const auto pick = [&](const Of13WallBoiling::WallPatch& w) -> const Array<scalar>& {
        if (property == "wetFraction") return w.wet;
        if (property == "dDeparture") return w.dDep;
        if (property == "fDeparture") return w.fDep;
        if (property == "nucleationSiteDensity") return w.N;
        if (property == "qQuenching") return w.qQ;
        if (property == "qEvaporative") return w.qE;
        throw std::runtime_error("wallBoilingProperty: unknown property " + property +
                                 " (wetFraction, dDeparture, fDeparture, nucleationSiteDensity, qQuenching, "
                                 "qEvaporative)");
    };
    if (property == "dDeparture") dims = io::DimensionSet{{0, 1, 0, 0, 0, 0, 0}};
    if (property == "fDeparture") dims = io::DimensionSet{{0, 0, -1, 0, 0, 0, 0}};
    if (property == "nucleationSiteDensity") dims = io::DimensionSet{{0, -2, 0, 0, 0, 0, 0}};
    if (property == "qQuenching" || property == "qEvaporative") dims = io::DimensionSet{{1, 0, -3, 0, 0, 0, 0}};
    fv::volScalarField f = calculated(*ctx_, pc->name + ":" + property);
    for (const Of13WallBoiling::WallPatch& w : pc->wb->patches) {
        const scalar* src = pick(w).data();
        scalar* fb = f.boundary().data();
        const label b0 = w.boundaryStart;
        parallel_for(w.size, VELA_LAMBDA(label k) { fb[b0 + k] = src[k]; });
    }
    out = toFieldData(f, dims, "calculated");
    out.internalUniform = true;
    out.internal = {0.0};
    return true;
}

// ======================================================= phaseSurfaceBoiling

void TwoPhaseEulerSolver::of13ReadSurfaceBoiling(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src) {
    // phaseSurfaceBoiling: boiling of the first phase (liquid) into the
    // second (vapour) on the surface of `phase` (a stationary solid), with
    // the wall boiling submodels evaluated per cell at the surface
    // temperature Ts = (Hs Ts + Hl Tl + qE + qQ)/(Hs + Hl).
    auto wb = std::make_unique<Of13WallBoiling>();
    readBoilingModels(*wb, d, src, "phaseSurfaceBoiling");
    const std::string sn = d.get<std::string>("phase");
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].name == sn) wb->solid = i;
    if (wb->solid < 0) throw std::runtime_error(src + ": unknown phase " + sn);
    if (wb->solid == pc.p1 || wb->solid == pc.p2)
        throw std::runtime_error(src + ": phase " + sn + " is one of the boiling phases");
    if (pc.mpair < 0) throw std::runtime_error(src + ": no interface between the phases");
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        const MPair& pr = mpairs_[q];
        if ((pr.a == pc.p1 && pr.b == wb->solid) || (pr.a == wb->solid && pr.b == pc.p1)) wb->lsPair = static_cast<int>(q);
    }
    if (wb->lsPair < 0 || !mpairs_[static_cast<std::size_t>(wb->lsPair)].htSided)
        throw std::runtime_error(src + ": no two-resistance heat transfer models found that provide a heat transfer "
                                       "coefficient between phases " +
                                 phases_[static_cast<std::size_t>(pc.p1)].name + " and " + sn);
    // OpenFOAM 14: L = ha_vapour(p, Tsat) - ha_liquid(p, Tsat) (OpenFOAM 13:
    // the liquid's ha at its own temperature).
    wb->latentAtTsat = io::foundationBannerVersion(case_.dir()) >= 14;
    const label nc = ctx_->nCells();
    const auto state = [&](const char* key, scalar deflt, Array<scalar>& out) {
        zeroedArrayS(out, nc);
        scalar* o = out.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = deflt; });
        of13ReadPhaseChangeField(pc.name + ":" + key, out);
    };
    state("wetFraction", 0, wb->cWet);
    state("dDeparture", wbVGreat(), wb->cDep);
    state("fDeparture", 0, wb->cFDep);
    state("nucleationSiteDensity", 0, wb->cN);
    state("qQuenching", 0, wb->cQq);
    zeroedArrayS(wb->cQe, nc);
    pc.wb = std::move(wb);
}

void TwoPhaseEulerSolver::of13CorrectSurfaceBoiling(Of13PhaseChange& pc) {
    Of13WallBoiling& wb = *pc.wb;
    const label nc = ctx_->nCells();
    const fv::FvContext& ctx = *ctx_;
    const Phase& L = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& V = phases_[static_cast<std::size_t>(pc.p2)];
    const Phase& S = phases_[static_cast<std::size_t>(wb.solid)];
    const MPair& ls = mpairs_[static_cast<std::size_t>(wb.lsPair)];
    // heatTransfer.Hs(liquid, solid, 0)
    Array<scalar> HL, HS;
    of13SideHeatTransfer(ls, pc.p1, scalar(0), HL);
    of13SideHeatTransfer(ls, wb.solid, scalar(0), HS);
    Array<scalar> TsA(nc);
    of13Tsat(pc, pStatic_->internal().data(), nc, TsA.data());
    Array<scalar> Av;
    of13PhaseAv(wb.solid, Av);
    fv::volScalarField cpL = calculated(ctx, "Cp." + L.name), kapL = calculated(ctx, "kappa." + L.name);
    phaseCp(pc.p1, cpL, false);
    phaseKappa(pc.p1, kapL);
    const thermo::FluidThermo::MixtureView mL = L.thermo->mixtureView();
    const thermo::FluidThermo::MixtureView mV = V.thermo->mixtureView();
    const scalar* p = pStatic_->internal().data();
    const scalar* TL = L.thermo->T().internal().data();
    const scalar* TS = S.thermo->T().internal().data();
    const scalar* aL = L.alpha->internal().data();
    const scalar* aS = S.alpha->internal().data();
    const scalar* rhoL = L.thermo->rhoField()->internal().data();
    const scalar* rhoV = V.thermo->rhoField()->internal().data();
    const scalar* CpL = cpL.internal().data();
    const scalar* kL = kapL.internal().data();
    const scalar* hl = HL.data();
    const scalar* hs = HS.data();
    const scalar* Ts = TsA.data();
    const scalar* av = Av.data();
    scalar* wet = wb.cWet.data();
    scalar* dDep = wb.cDep.data();
    scalar* fDep = wb.cFDep.data();
    scalar* Nd = wb.cN.data();
    scalar* qQ = wb.cQq.data();
    scalar* qE = wb.cQe.data();
    scalar* md = pc.mDot.data();
    const int part = wb.partition;
    const scalar aCrit = wb.alphaCrit, a0 = wb.alphaLiquid0, a1 = wb.alphaLiquid1;
    const scalar Cn = wb.Cn, NRef = wb.NRef, dTRef = wb.deltaTRef;
    const scalar dRef = wb.dRef, dMax = wb.dMax, dMin = wb.dMin, Cf = wb.Cf;
    const scalar sigma = mpairs_[static_cast<std::size_t>(pc.mpair)].sigma;
    const scalar magG = mag(g_);
    const scalar rootVSmall = wbRootVSmall(), small = wbSmall(), logVGreat = std::log(wbVGreat());
    const bool atTsat = wb.latentAtTsat;
    const double rf = fv::relaxFactor(case_.fvSolution(), "fields", pc.name + ":mDot", false);
    if (rf <= 0)
        throw std::runtime_error(case_.fvSolution().sourceName() + ": cannot find the field relaxation factor for '" +
                                 pc.name + ":mDot' (relaxationFactors/fields)");
    const scalar f = static_cast<scalar>(rf);
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar Tsurf = (hs[c] * TS[c] + hl[c] * TL[c] + qE[c] + qQ[c]) / maxS(hs[c] + hl[c], rootVSmall);
            const scalar Tsat = Ts[c];
            const scalar haL = mL.cell(c).Ha(p[c], atTsat ? Tsat : TL[c]);
            const scalar Lh = mV.cell(c).Ha(p[c], Tsat) - haL;
            wet[c] = wetFraction13(part, aCrit, a0, a1, aL[c] / maxS(1 - aS[c], small));
            // TolubinskiKostanchuk (the liquid's temperature, T45 = 45 K)
            const scalar dd = maxS(minS(dRef * std::exp(-(Tsat - TL[c]) / scalar(45)), dMax), dMin);
            dDep[c] = dd;
            // KocamustafaogullariIshii
            const scalar fd =
                (Cf / dd) * pow025S(sigma * magG * (rhoL[c] - rhoV[c]) / (rhoL[c] * rhoL[c]));
            fDep[c] = fd;
            // LemmertChawla, at the surface temperature
            const scalar N = Cn * NRef * std::pow(maxS((Tsurf - Tsat) / dTRef, scalar(0)), scalar(1.805));
            Nd[c] = N;
            const scalar Ja = rhoL[c] * CpL[c] * (Tsat - minS(Tsurf, Tsat)) / (rhoL[c] * Lh);
            const scalar Al = wet[c] * scalar(4.8) * std::exp(minS(-Ja / 80, logVGreat));
            const scalar pi = kPiWb13;
            const scalar A2 = minS(pi * (dd * dd) * N * Al / 4, scalar(1));
            const scalar A2E = minS(pi * (dd * dd) * N * Al / 4, scalar(5));
            md[c] = (1 - f) * md[c] + f * (scalar(1.0) / scalar(6.0)) * A2E * dd * rhoV[c] * fd * av[c];
            qE[c] = md[c] * Lh;
            const scalar hQ =
                2 * kL[c] * fd * std::sqrt(scalar(0.8) / maxS(fd, rootVSmall) / (pi * (kL[c] / CpL[c]) / rhoL[c]));
            qQ[c] = (1 - f) * qQ[c] + f * A2 * hQ * maxS(Tsurf - TL[c], rootVSmall) * av[c];
        });
}

void TwoPhaseEulerSolver::of13SurfaceBoilingWrite(const Of13PhaseChange& pc, std::vector<io::FieldData>& data) const {
    // The model's volScalarField::Internal state, AUTO_WRITE.
    const auto internalField = [&](const Array<scalar>& a, const std::string& key, const io::DimensionSet& dims) {
        const std::vector<scalar> h = a.toHost();
        io::FieldData d;
        d.name = pc.name + ":" + key;
        d.className = "volScalarField::Internal";
        d.nComponents = 1;
        d.dimensions = dims;
        d.internalUniform = true;
        for (std::size_t c = 1; c < h.size() && d.internalUniform; ++c) d.internalUniform = h[c] == h[0];
        for (std::size_t c = 0; c < (d.internalUniform ? std::min<std::size_t>(h.size(), 1) : h.size()); ++c)
            d.internal.push_back(double(h[c]));
        data.push_back(std::move(d));
    };
    const Of13WallBoiling& wb = *pc.wb;
    internalField(wb.cWet, "wetFraction", io::DimensionSet{{0, 0, 0, 0, 0, 0, 0}});
    internalField(wb.cDep, "dDeparture", io::DimensionSet{{0, 1, 0, 0, 0, 0, 0}});
    internalField(wb.cFDep, "fDeparture", io::DimensionSet{{0, 0, -1, 0, 0, 0, 0}});
    internalField(wb.cN, "nucleationSiteDensity", io::DimensionSet{{0, -2, 0, 0, 0, 0, 0}});
    internalField(wb.cQq, "qQuenching", io::DimensionSet{{1, -1, -3, 0, 0, 0, 0}});
    internalField(pc.mDot, "mDot", io::DimensionSet{{1, -3, -1, 0, 0, 0, 0}});
}

// ------------------------------------------------------------ wallHeatFlux

bool TwoPhaseEulerSolver::of13PhaseWallHeatFlux(const std::string& name, Array<scalar>& coef,
                                                const fv::volScalarField*& field) const {
    int i = -1;
    for (std::size_t j = 0; j < phases_.size(); ++j)
        if (phases_[j].name == name) i = static_cast<int>(j);
    if (i < 0) return false;
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    // OpenFOAM 13's phase transport q() on a wall: the solid's isotropic
    // and the fluid phases' Fourier and eddyDiffusivity: -alpha kappaEff
    // snGrad(T), kappaEff = kappa (+ Cp alphat); unityLewisFourier and
    // unityLewisEddyDiffusivity: -alpha alphaEff snGrad(he), alphaEff =
    // kappa/Cpv (+ alphat).
    const label nb = ctx_->nBoundaryFaces();
    fv::volScalarField kap = calculated(*ctx_, "kappa." + name);
    phaseKappa(i, kap);
    const bool fromT = ph.solidThermal || (ph.turbProps && ph.turbProps->temperatureGradientHeatFlux);
    fv::volScalarField cp = calculated(*ctx_, "Cp." + name);
    if (!ph.solidThermal) phaseCp(i, cp, !fromT);
    coef = Array<scalar>(nb);
    const scalar* a = ph.alpha->boundary().data();
    const scalar* k = kap.boundary().data();
    const scalar* c = cp.boundary().data();
    const scalar* at = ph.alphat && !ph.solidThermal ? ph.alphat->boundary().data() : nullptr;
    scalar* o = coef.data();
    if (ph.solidThermal) {
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = a[b] * k[b]; });
    } else if (fromT) {
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = a[b] * (at ? k[b] + c[b] * at[b] : k[b]); });
    } else {
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = a[b] * (at ? k[b] / c[b] + at[b] : k[b] / c[b]); });
    }
    field = fromT ? &ph.thermo->T() : &ph.thermo->he();
    return true;
}

}  // namespace vela::solvers
