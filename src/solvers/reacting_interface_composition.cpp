// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's interfaceCompositionPhaseChangeTwoPhaseSystem:
// species cross the interface at the rate rho K D (Yf - Y), where K is the
// mass transfer coefficient of the phase's side (massTransfer.<phase>), D the
// specie's diffusivity (alphah/rho/Le) and Yf the interface composition
// (saturated: the vapour pressure at Tf; Henry: k Y_other rho_other/rho, a
// gas dissolving in a multi-component liquid). The
// interface temperature Tf takes one Newton step per interface corrector on
// H1 (T1 - Tf) + H2 (T2 - Tf) = sum rho K D L (Yf - Y), L the latent heat
// Ha_specie - Ha_other at Tf. The species equations take the transfer
// implicitly in the phase and explicitly out of the other phase; the
// momentum, energy and pressure equations take iDmdt = sum (Su + Sp Y)
// through the thermal phase change hooks (pcp().iDmdt, into pcp().a).
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kOf13RootVSmallIc = 1e-18f;
#else
constexpr scalar kOf13RootVSmallIc = 1e-150;
#endif

// Vapour pressure models (saturationModels::pSat and pSatPrime).
struct SatModel {
    int type = 0;  // 0 ArdenBuck, 1 Antoine, 2 AntoineExtended, 3 constant
    scalar A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, p = 0;
    VELA_HD scalar pSat(scalar T) const {
        if (type == 0) {
            const scalar TC = T - scalar(273.15);
            const scalar x = (scalar(18.678) - TC / scalar(234.5)) / (scalar(257.14) + TC);
            return scalar(611.21) * std::exp(TC * x);
        }
        if (type == 1) return std::exp(A + B / (C + T));
        if (type == 2) return std::exp(A + B / (C + T) + E * std::pow(T, F)) * std::pow(T, D);
        return p;
    }
    VELA_HD scalar pSatPrime(scalar T) const {
        if (type == 0) {
            const scalar TC = T - scalar(273.15);
            const scalar x = (scalar(18.678) - TC / scalar(234.5)) / (scalar(257.14) + TC);
            return scalar(611.21) * std::exp(TC * x) * (scalar(257.14) * x - TC / scalar(234.5)) /
                   (scalar(257.14) + TC);
        }
        if (type == 1) {
            const scalar CT = C + T;
            return -pSat(T) * B / (CT * CT);
        }
        if (type == 2) {
            const scalar CT = C + T;
            return pSat(T) * ((D + E * F * std::pow(T, F)) / T - B / (CT * CT));
        }
        return scalar(0);
    }
    // saturationModel::lnPSat (ArdenBuck: log(A) + TC x; constant: log(pSat)).
    VELA_HD scalar lnPSat(scalar T) const {
        if (type == 0) {
            const scalar TC = T - scalar(273.15);
            const scalar x = (scalar(18.678) - TC / scalar(234.5)) / (scalar(257.14) + TC);
            return std::log(scalar(611.21)) + TC * x;
        }
        if (type == 1) return A + B / (C + T);
        if (type == 2) return A + B / (C + T) + D * std::log(T) + E * std::pow(T, F);
        return std::log(p);
    }
};

}  // namespace

void TwoPhaseEulerSolver::readInterfaceComposition(const io::Dictionary& pp, const std::string& src) {
    nInterfaceCorrectors_ = static_cast<int>(pp.getOrDefault<label>("nInterfaceCorrectors", 1));
    const auto index = [&](const std::string& n) {
        for (std::size_t i = 0; i < phases_.size(); ++i)
            if (phases_[i].name == n) return static_cast<int>(i);
        throw std::runtime_error(src + ": unknown phase " + n);
    };
    // The phase-change pair (heatTransfer.<phase> tables) of two phases.
    const auto pairOf = [&](int x, int y) {
        for (std::size_t q = 0; q < pcPairs_.size(); ++q) {
            const PcPair& pr = pcPairs_[q];
            if ((pr.a == x && pr.b == y) || (pr.a == y && pr.b == x)) return q;
        }
        throw std::runtime_error(src + ": the (" + phases_[static_cast<std::size_t>(x)].name + " and " +
                                 phases_[static_cast<std::size_t>(y)].name +
                                 ") pair has no heatTransfer.<phase> models; interface composition needs them");
    };
    // massTransfer blending (multiphase systems; two-phase systems read it
    // with the other methods).
    if (multiphaseSystem_) {
        const io::Dictionary& bd = pp.subDict("blending");
        const io::Dictionary* d = bd.findDict("massTransfer");
        if (!d) d = bd.findDict("default");
        if (!d) throw std::runtime_error(src + ": blending: no massTransfer or default method");
        const std::string type = d->get<std::string>("type");
        MBlending b;
        if (type == "none") {
            b.none = true;
            b.continuous = index(d->get<std::string>("continuousPhase"));
        } else if (type == "hyperbolic") {
            b.hyperbolic = true;
            b.scale = entryValue(*d, "transitionAlphaScale");
            for (const Phase& ph : phases_) b.full.push_back(entryValue(*d, "minContinuousAlpha." + ph.name));
        } else if (type == "linear") {
            for (const Phase& ph : phases_) {
                b.full.push_back(entryValue(*d, "minFullyContinuousAlpha." + ph.name));
                b.part.push_back(entryValue(*d, "minPartlyContinuousAlpha." + ph.name));
            }
        } else {
            io::refuse("blendingMethod",
                       src + ": blending type " + type + " is not implemented (linear, hyperbolic, none)");
        }
        mblending_[6] = b;
    }
    // massTransfer.<phase>: the mass transfer coefficient of that phase's
    // side, per dispersed phase.
    for (int side = 0; side < static_cast<int>(phases_.size()); ++side) {
        const std::string key = "massTransfer." + phases_[static_cast<std::size_t>(side)].name;
        if (!pp.findEntry(key)) continue;
        for (const PairEntry& p : pairTable(pp, key, false)) {
            const std::string type = p.dict.get<std::string>("type");
            const int t = type == "spherical" ? 0 : type == "Frossling" ? 1 : -1;
            if (p.kind != "in" || t < 0)
                io::refuse("massTransferModel", src + ": " + key + ": mass transfer model " + type + " for (" +
                                                    p.first + " " + p.kind + " " + p.second +
                                                    ") is not implemented (spherical, Frossling for an ordered "
                                                    "pair)");
            const int d = index(p.first), c = index(p.second);
            PcPair& pr = pcPairs_[pairOf(d, c)];
            if (side != d && side != c)
                throw std::runtime_error(src + ": " + key + ": the (" + p.first + " in " + p.second + ") pair has no " +
                                         phases_[static_cast<std::size_t>(side)].name + " side");
            SideMassTransfer& m = pr.sideMT[side == pr.a ? 0 : 1][d == pr.a ? 0 : 1];
            m.present = true;
            m.type = t;
            m.Le = entryValue(p.dict, "Le");
        }
    }
    for (const PairEntry& p : pairTable(pp, "interfaceComposition", false)) {
        if (p.kind != "in")
            throw std::runtime_error(src +
                                     ": interfaceComposition: an interfacial composition model is specified "
                                     "for the unordered (" +
                                     p.first + " and " + p.second +
                                     ") pair; composition models only apply to ordered pairs");
        CompositionModel m;
        m.phase = index(p.first);
        m.other = index(p.second);
        m.pair = pairOf(m.phase, m.other);
        const std::string type = p.dict.get<std::string>("type");
        if (type != "saturated" && type != "Henry" && type != "Raoult" && type != "nonRandomTwoLiquid")
            io::refuse("interfaceCompositionModel", src + ": interfaceComposition: model " + type + " for (" + p.first +
                                                        " in " + p.second +
                                                        ") is not implemented (saturated, Henry, Raoult, "
                                                        "nonRandomTwoLiquid)");
        m.kind = type == "saturated" ? 0 : type == "Henry" ? 1 : type == "Raoult" ? 2 : 3;
        m.names = p.dict.get<std::vector<std::string>>("species");
        m.Le = entryValue(p.dict, "Le");
        // The vapour pressure of a saturationPressure dictionary: type, then
        // A B C D E F pSat.
        const auto readSat = [&](const io::Dictionary& sd) {
            std::array<scalar, 8> r{};
            const std::string st = sd.get<std::string>("type");
            if (st == "ArdenBuck") {
                r[0] = 0;
            } else if (st == "Antoine") {
                r[0] = 1;
                r[1] = entryValue(sd, "A");
                r[2] = entryValue(sd, "B");
                r[3] = entryValue(sd, "C");
            } else if (st == "AntoineExtended") {
                r[0] = 2;
                r[1] = entryValue(sd, "A");
                r[2] = entryValue(sd, "B");
                r[3] = entryValue(sd, "C");
                r[4] = entryValue(sd, "D");
                r[6] = entryValue(sd, "F");
                r[5] = entryValue(sd, "E");
            } else if (st == "constant") {
                r[0] = 3;
                r[7] = entryValue(sd, "pSat");
                (void)entryValue(sd, "Tsat");
            } else {
                io::refuse("saturationModel", src + ": saturationPressure: model " + st +
                                                  " has no saturation pressure (ArdenBuck, Antoine, "
                                                  "AntoineExtended, constant)");
            }
            return r;
        };
        if (m.kind == 0 && m.names.size() != 1)
            throw std::runtime_error(src + ": the saturated model is suitable for one species only");
        if (m.kind == 1) {
            // Henry: Yf = k Y_other rho_other/rho, one k per specie.
            const auto k = p.dict.get<std::vector<double>>("k");
            if (k.size() != m.names.size())
                throw std::runtime_error(src + ": Henry: k needs one coefficient per specie");
            for (double x : k) m.k.push_back(static_cast<scalar>(x));
        }
        if (m.kind == 0) {
            const std::array<scalar, 8> r = readSat(p.dict.subDict("saturationPressure"));
            m.sat = static_cast<int>(r[0]);
            m.A = r[1];
            m.B = r[2];
            m.C = r[3];
            m.D = r[4];
            m.E = r[5];
            m.F = r[6];
            m.pSat = r[7];
        }
        if (m.kind == 3 && m.names.size() != 2)
            throw std::runtime_error(src + ": the nonRandomTwoLiquid model is suitable for two species only");
        if (m.kind >= 2) {
            // Raoult: Yf = Y_other Yf_specie, Yf_specie of the specie's own
            // model on the same side (v1912 builds those for pairs of
            // rhoConst eConst/hConst phases only; the saturated model here).
            // nonRandomTwoLiquid: the same times the activity coefficient,
            // with alpha, beta and an interaction (saturation) model per
            // specie.
            for (const std::string& n : m.names) {
                const io::Dictionary& sd = p.dict.subDict(n);
                const std::string st = sd.get<std::string>("type");
                if (st != "saturated")
                    io::refuse("interfaceCompositionModel", src + ": " + type + ": the model " + st + " of specie " +
                                                                n + " is not implemented (saturated)");
                const auto sn = sd.get<std::vector<std::string>>("species");
                if (sn.size() != 1)
                    throw std::runtime_error(src + ": the saturated model is suitable for one species only");
                if (sn[0] != n)
                    io::refuse("interfaceCompositionModel", src + ": " + type + ": the model of specie " + n +
                                                                " saturates " + sn[0] +
                                                                " (it must be the same specie)");
                (void)entryValue(sd, "Le");
                m.subSat.push_back(readSat(sd.subDict("saturationPressure")));
                if (m.kind == 3) {
                    m.nrtlAlpha.push_back(entryValue(sd, "alpha"));
                    m.nrtlBeta.push_back(entryValue(sd, "beta"));
                    m.interSat.push_back(readSat(sd.subDict("interaction")));
                }
            }
        }
        const PcPair& mpr = pcPairs_[m.pair];
        const auto& mt = mpr.sideMT[m.phase == mpr.a ? 0 : 1];
        if (!mt[0].present && !mt[1].present)
            throw std::runtime_error(src + ": a mass transfer model for the " + p.first + " side of the (" +
                                     phases_[static_cast<std::size_t>(mpr.a)].name + " and " +
                                     phases_[static_cast<std::size_t>(mpr.b)].name +
                                     ") pair is not specified; the interface composition model needs it");
        compModels_.push_back(std::move(m));
    }
}

void TwoPhaseEulerSolver::resolveCompositionSpecies() {
    const label nc = ctx_->nCells();
    for (CompositionModel& m : compModels_) {
        const Phase& ph = phases_[static_cast<std::size_t>(m.phase)];
        const Phase& po = phases_[static_cast<std::size_t>(m.other)];
        const auto find = [](const thermo::FluidThermo& th, const std::string& n) {
            const auto& sp = th.settings().species;
            for (std::size_t j = 0; j < sp.size(); ++j)
                if (sp[j] == n) return static_cast<label>(j);
            return label(-1);
        };
        if (!ph.multiComponent)
            throw std::runtime_error("interfaceComposition: the " + ph.name +
                                     " phase is not multi-component, so it has no species to transfer");
        m.species.clear();
        m.otherSpecies.clear();
        m.gamma.clear();
        m.Su.clear();
        m.Sp.clear();
        m.Ex.clear();
        for (const std::string& n : m.names) {
            const label k = find(*ph.thermo, n);
            if (k < 0) throw std::runtime_error("interfaceComposition: " + ph.name + " has no specie " + n);
            const label ko = po.multiComponent ? find(*po.thermo, n) : label(-1);
            // L uses the other phase's thermo of the specie (a pure phase's
            // own).
            if (po.multiComponent && ko < 0)
                throw std::runtime_error("interfaceComposition: " + po.name + " has no specie " + n);
            if (m.kind != 0 && ko < 0)
                throw std::runtime_error("interfaceComposition: the Henry and Raoult models need the specie " + n +
                                         " in the other phase, " + po.name);
            m.species.push_back(k);
            m.otherSpecies.push_back(ko);
            Array<scalar> a, b, e;
            zeroedArrayS(a, nc);
            zeroedArrayS(b, nc);
            zeroedArrayS(e, nc);
            m.Su.push_back(std::move(a));
            m.Sp.push_back(std::move(b));
            m.Ex.push_back(std::move(e));
            if (m.kind == 3) {
                Array<scalar> g(nc);
                scalar* gp = g.data();
                parallel_for(nc, VELA_LAMBDA(label c) { gp[c] = scalar(1); });
                m.gamma.push_back(std::move(g));
            }
        }
    }
}

void TwoPhaseEulerSolver::massTransferK(std::size_t pair, int side, Array<scalar>& K) const {
    // BlendedInterfacialModel::K() of the side's massTransfer models of the
    // pair with the massTransfer blending (cells):
    //   spherical 60 alpha_d/d^2,
    //   Frossling 6 alpha_d Sh/d^2, Sh = 2 + 0.552 Re^1/2 (Le Pr)^1/3,
    // Re = |Ur| d/nu_c, Pr = nu_c Cpv_c rho_c/kappa_c; K_(1 in 2) f1 +
    // K_(2 in 1) f2 in the blending pair's order.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const PcPair& pr = pcPairs_[pair];
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    int first = 0;
    if (multiphaseSystem_) {
        const MPair& mp = mpairs_[static_cast<std::size_t>(pr.mpair)];
        pairBlending(6, mp, f1, f2);
        first = mp.a;
    } else {
        blending(6, f1, f2);
    }
    const int second = first == pr.a ? pr.b : pr.a;
    const std::size_t sp = side == pr.a ? 0 : 1;
    zeroedArrayS(K, nc);
    for (int disp : {first, second}) {
        const SideMassTransfer& m = pr.sideMT[sp][disp == pr.a ? 0 : 1];
        if (!m.present) continue;
        const int cont = disp == pr.a ? pr.b : pr.a;
        const Phase& pd = phases_[static_cast<std::size_t>(disp)];
        const Phase& pc = phases_[static_cast<std::size_t>(cont)];
        fv::volScalarField d = calculated(ctx, "d");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField cpc = calculated(ctx, "Cpv");
        fv::volScalarField kc = calculated(ctx, "kappa");
        phaseDiameter(disp, d);
        if (m.type == 1) {
            phaseNu(cont, nuc);
            phaseCp(cont, cpc, true);
            phaseKappa(cont, kc);
        }
        const scalar* dd = d.internal().data();
        const scalar* nu = nuc.internal().data();
        const scalar* cp = cpc.internal().data();
        const scalar* ka = kc.internal().data();
        const scalar* rc = pc.thermo->rhoField()->internal().data();
        const scalar* ad = pd.alpha->internal().data();
        const Vec3* Ud = pd.U->internal().data();
        const Vec3* Uc = pc.U->internal().data();
        const scalar* w = disp == first ? f1.internal().data() : f2.internal().data();
        const int type = m.type;
        const scalar Le = m.Le;
        scalar* o = K.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar x;
                if (type == 0) {
                    x = scalar(60) * ad[c] / sqrS(dd[c]);
                } else {
                    const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                    const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                    const scalar Sh = scalar(2) + scalar(0.552) * sqrtS(Re) * cbrtS(Le * Pr);
                    x = scalar(6) * ad[c] * Sh / sqrS(dd[c]);
                }
                o[c] = o[c] + x * w[c];
            });
    }
}

namespace {

// The interface composition Yf (prime: dYf/dTf) of model specie j at the
// cells, and the specie's diffusivity D = alphah/rho/Le at the phase state.
struct CompositionKernel {
    thermo::FluidThermo::MixtureView mv;  // the phase's mixture (W)
    thermo::ThermoProperties sp;          // the specie in the phase
    SatModel sat;
    int kind = 0;  // 0 saturated, 1 Henry, 2 Raoult, 3 nonRandomTwoLiquid
    scalar Le = 1, W = 0, kH = 0;
    const scalar* p = nullptr;
    const scalar* T = nullptr;
    const scalar* rho = nullptr;
    const scalar* Yo = nullptr;    // Henry, Raoult: the specie in the other phase
    const scalar* rhoo = nullptr;  // Henry: the other phase's density
    const scalar* gam = nullptr;   // nonRandomTwoLiquid: the activity coefficient
    VELA_HD scalar D(label c) const { return sp.alphah(p[c], T[c]) / sp.rho(p[c], T[c]) / Le; }
    // saturated: Wi/W/p pSat(Tf); Henry: k Y_other rho_other/rho; Raoult:
    // Y_other times the saturated value.
    VELA_HD scalar Yf(label c, scalar Tf) const {
        if (kind == 1) return kH * Yo[c] * rhoo[c] / rho[c];
        const scalar y = W / mv.cell(c).W / p[c] * sat.pSat(Tf);
        if (kind == 3) return Yo[c] * y * gam[c];
        return kind == 2 ? Yo[c] * y : y;
    }
    VELA_HD scalar YfPrime(label c, scalar Tf) const {
        if (kind == 1) return scalar(0);
        const scalar y = W / mv.cell(c).W / p[c] * sat.pSatPrime(Tf);
        if (kind == 3) return Yo[c] * y * gam[c];
        return kind == 2 ? Yo[c] * y : y;
    }
};

}  // namespace

namespace {
// NonRandomTwoLiquid::update(Tf): the activity coefficients from the
// phase's mole fractions X_i = Y_i W/W_i, alpha_ij = alpha + Tf beta,
// tau_ij = lnPSat_ij(Tf), G_ij = exp(-alpha_ij tau_ij):
//   gamma1 = exp(X2^2 (tau21 G21^2/max((X1 + X2 G21)^2, SMALL)
//                      + tau12 G12/max((X2 + X1 G12)^2, SMALL))),
//   gamma2 = exp(X1^2 (tau12 G12^2/max((X2 + X1 G12)^2, SMALL)
//                      + tau21 G21/max((X1 + X2 G21)^2, SMALL))).
struct NrtlUpdate {
    thermo::FluidThermo::MixtureView mv;
    const scalar* Y1 = nullptr;
    const scalar* Y2 = nullptr;
    const scalar* Tf = nullptr;
    scalar W1 = 1, W2 = 1, a12 = 0, a21 = 0, b12 = 0, b21 = 0;
    SatModel s12, s21;
    scalar* g1 = nullptr;
    scalar* g2 = nullptr;
};
void nrtlUpdate(const NrtlUpdate u, label nc) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar W = u.mv.cell(c).W;
            const scalar X1 = u.Y1[c] * W / u.W1;
            const scalar X2 = u.Y2[c] * W / u.W2;
            const scalar al12 = u.a12 + u.Tf[c] * u.b12;
            const scalar al21 = u.a21 + u.Tf[c] * u.b21;
            const scalar t12 = u.s12.lnPSat(u.Tf[c]);
            const scalar t21 = u.s21.lnPSat(u.Tf[c]);
            const scalar G12 = std::exp(-(al12 * t12));
            const scalar G21 = std::exp(-(al21 * t21));
            const scalar d21 = maxS(sqrS(X1 + X2 * G21), kSmallValue);
            const scalar d12 = maxS(sqrS(X2 + X1 * G12), kSmallValue);
            u.g1[c] = std::exp(sqrS(X2) * (t21 * sqrS(G21) / d21 + t12 * G12 / d12));
            u.g2[c] = std::exp(sqrS(X1) * (t12 * sqrS(G12) / d12 + t21 * G21 / d21));
        });
}
// A saturation pressure model from its type and A B C D E F pSat.
SatModel satOf(const std::array<scalar, 8>& r) {
    return SatModel{static_cast<int>(r[0]), r[1], r[2], r[3], r[4], r[5], r[6], r[7]};
}
// Henry: the specie's mass fraction in the other phase and that
// phase's density.
void setOtherSideImpl(CompositionKernel& ck, int kind, scalar kH, const thermo::FluidThermo& other, label ko) {
    ck.kind = kind;
    ck.kH = kH;
    if (kind == 0) return;
    ck.Yo = other.Y(ko).internal().data();
    if (kind == 1) ck.rhoo = other.rhoField()->internal().data();
}
}  // namespace

void TwoPhaseEulerSolver::compositionSources() {
    // InterfaceCompositionPhaseChangePhaseSystem::massTransfer(), for each
    // model and specie: KD = K D, Su = rho KD Yf(Tf), Sp = -rho KD (K of the
    // phase's side).
    const label nc = ctx_->nCells();
    for (CompositionModel& m : compModels_) {
        const Phase& ph = phases_[static_cast<std::size_t>(m.phase)];
        const thermo::FluidThermo& th = *ph.thermo;
        Array<scalar> K;
        massTransferK(m.pair, m.phase, K);
        for (std::size_t j = 0; j < m.species.size(); ++j) {
            CompositionKernel ck;
            ck.mv = th.mixtureView();
            ck.sp = th.settings().speciesProps[static_cast<std::size_t>(m.species[j])];
            ck.sat = satOf(m.kind >= 2 ? m.subSat[j]
                                       : std::array<scalar, 8>{scalar(m.sat), m.A, m.B, m.C, m.D, m.E, m.F, m.pSat});
            ck.Le = m.Le;
            ck.W = ck.sp.W;
            ck.p = th.p().internal().data();
            ck.T = th.T().internal().data();
            ck.rho = th.rhoField()->internal().data();
            setOtherSideImpl(ck, m.kind, m.kind == 1 ? m.k[j] : scalar(0),
                             *phases_[static_cast<std::size_t>(m.other)].thermo, m.otherSpecies[j]);
            if (m.kind == 3) ck.gam = m.gamma[j].data();
            const scalar* kk = K.data();
            const scalar* tf = pcPairs_[m.pair].Tf.data();
            const scalar* y = th.Y(m.species[j]).internal().data();
            scalar* su = m.Su[j].data();
            scalar* sp = m.Sp[j].data();
            scalar* ex = m.Ex[j].data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar KD = kk[c] * ck.D(c);
                    su[c] = ck.rho[c] * KD * ck.Yf(c, tf[c]);
                    sp[c] = -ck.rho[c] * KD;
                    ex[c] = su[c] + sp[c] * y[c];
                });
        }
    }
}

void TwoPhaseEulerSolver::addCompositionTransfer(int i, label k, fv::fvScalarMatrix& M) const {
    // YiEqn == massTransfer: the phase's own specie takes Su + fvm::Sp(Sp, Y)
    // (diagonal - V Sp, source + V Su); the other phase's specie loses
    // Su + Sp Y explicitly (source - V (Su + Sp Y)), Y as massTransfer()
    // saw it.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    for (const CompositionModel& m : compModels_) {
        for (std::size_t j = 0; j < m.species.size(); ++j) {
            const scalar* su = m.Su[j].data();
            const scalar* sp = m.Sp[j].data();
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            if (m.phase == i && m.species[j] == k) {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        D[c] = D[c] - v.m.V[c] * sp[c];
                        S[c] = S[c] + v.m.V[c] * su[c];
                    });
            } else if (m.other == i && m.otherSpecies[j] == k) {
                const scalar* ex = m.Ex[j].data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] = S[c] - v.m.V[c] * ex[c]; });
            }
        }
    }
}

void TwoPhaseEulerSolver::updateCompositionDmdt() {
    // iDmdt(pair) = sum over the pair's models of sign (Su + Sp Y_phase),
    // the sign + for models on the pair's first phase's side.
    const label nc = ctx_->nCells();
    for (PcPair& pr : pcPairs_) zeroedArrayS(pr.iDmdt, nc);
    for (const CompositionModel& m : compModels_) {
        PcPair& pr = pcPairs_[m.pair];
        scalar* o = pr.iDmdt.data();
        const scalar sign = m.phase == pr.a ? scalar(1) : scalar(-1);
        const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(m.phase)].thermo;
        for (std::size_t j = 0; j < m.species.size(); ++j) {
            const scalar* su = m.Su[j].data();
            const scalar* sp = m.Sp[j].data();
            const scalar* y = th.Y(m.species[j]).internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + sign * (su[c] + sp[c] * y[c]); });
        }
    }
}

void TwoPhaseEulerSolver::correctCompositionInterfaceThermo() {
    // nInterfaceCorrectors Newton steps on the interface energy balance:
    //   mDotL = sum rho K D L (Yf - Y), mDotLPrime = sum rho K D L Yf',
    //   Tf -= (H1 (Tf - T1) + H2 (Tf - T2) + mDotL)/max(H1 + H2 + mDotLPrime, SMALL),
    // the models of pcp().a's side first; H the side heat transfer
    // coefficients (with their residual fractions).
    const label nc = ctx_->nCells();
    const int a = pcp().a, b = pcp().b;
    Array<scalar> H1, H2;
    sideHeatTransferK(a, scalar(-1), H1);
    sideHeatTransferK(b, scalar(-1), H2);
    Array<scalar> Ka, Kb;
    massTransferK(pcCur_, a, Ka);
    massTransferK(pcCur_, b, Kb);
    const scalar* T1 = phases_[static_cast<std::size_t>(a)].thermo->T().internal().data();
    const scalar* T2 = phases_[static_cast<std::size_t>(b)].thermo->T().internal().data();
    for (int it = 0; it < nInterfaceCorrectors_; ++it) {
        Array<scalar> mL, mLP;
        zeroedArrayS(mL, nc);
        zeroedArrayS(mLP, nc);
        scalar* ml = mL.data();
        scalar* mlp = mLP.data();
        const scalar* tf = pcp().Tf.data();
        for (int side : {a, b}) {
            for (const CompositionModel& m : compModels_) {
                if (m.pair != pcCur_ || m.phase != side) continue;
                const Phase& ph = phases_[static_cast<std::size_t>(m.phase)];
                const Phase& po = phases_[static_cast<std::size_t>(m.other)];
                const thermo::FluidThermo& th = *ph.thermo;
                const scalar* kk = side == a ? Ka.data() : Kb.data();
                for (std::size_t j = 0; j < m.species.size(); ++j) {
                    CompositionKernel ck;
                    ck.mv = th.mixtureView();
                    ck.sp = th.settings().speciesProps[static_cast<std::size_t>(m.species[j])];
                    ck.sat =
                        satOf(m.kind >= 2 ? m.subSat[j]
                                          : std::array<scalar, 8>{scalar(m.sat), m.A, m.B, m.C, m.D, m.E, m.F, m.pSat});
                    ck.Le = m.Le;
                    ck.W = ck.sp.W;
                    ck.p = th.p().internal().data();
                    ck.T = th.T().internal().data();
                    ck.rho = th.rhoField()->internal().data();
                    setOtherSideImpl(ck, m.kind, m.kind == 1 ? m.k[j] : scalar(0),
                                     *phases_[static_cast<std::size_t>(m.other)].thermo, m.otherSpecies[j]);
                    if (m.kind == 3) ck.gam = m.gamma[j].data();
                    // L = Ha_specie(p, Tf) - Ha_other(p_other, Tf): the
                    // other phase's specie, or a pure phase's own thermo.
                    const thermo::ThermoProperties op =
                        m.otherSpecies[j] >= 0
                            ? po.thermo->settings().speciesProps[static_cast<std::size_t>(m.otherSpecies[j])]
                            : po.thermo->properties();
                    const scalar* po_p = po.thermo->p().internal().data();
                    const scalar* y = th.Y(m.species[j]).internal().data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar L = ck.sp.Ha(ck.p[c], tf[c]) - op.Ha(po_p[c], tf[c]);
                            const scalar rKDL = ck.rho[c] * kk[c] * ck.D(c) * L;
                            ml[c] = ml[c] + rKDL * (ck.Yf(c, tf[c]) - y[c]);
                            mlp[c] = mlp[c] + rKDL * ck.YfPrime(c, tf[c]);
                        });
                }
            }
        }
        const scalar* h1 = H1.data();
        const scalar* h2 = H2.data();
        scalar* t = pcp().Tf.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                t[c] = t[c] - (h1[c] * (t[c] - T1[c]) + h2[c] * (t[c] - T2[c]) + ml[c]) /
                                  maxS(h1[c] + h2[c] + mlp[c], kSmallValue);
            });
        const scalar mn = minOf(nc, t);
        const scalar hi =
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return t[c]; }, std::numeric_limits<scalar>::lowest());
        const scalar sum = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return t[c]; });
        log_ << "Tf." << pcp().name << ": min = " << num(mn) << ", mean = " << num(sum / static_cast<scalar>(nc))
             << ", max = " << num(hi) << "\n";
        // The interface compositions' update(Tf) (nonRandomTwoLiquid's
        // activity coefficients).
        for (CompositionModel& m : compModels_) {
            if (m.pair != pcCur_ || m.kind != 3) continue;
            const thermo::FluidThermo& th = *phases_[static_cast<std::size_t>(m.phase)].thermo;
            NrtlUpdate u;
            u.mv = th.mixtureView();
            u.Y1 = th.Y(m.species[0]).internal().data();
            u.Y2 = th.Y(m.species[1]).internal().data();
            u.Tf = pcp().Tf.data();
            u.W1 = th.settings().speciesProps[static_cast<std::size_t>(m.species[0])].W;
            u.W2 = th.settings().speciesProps[static_cast<std::size_t>(m.species[1])].W;
            u.a12 = m.nrtlAlpha[0];
            u.a21 = m.nrtlAlpha[1];
            u.b12 = m.nrtlBeta[0];
            u.b21 = m.nrtlBeta[1];
            u.s12 = satOf(m.interSat[0]);
            u.s21 = satOf(m.interSat[1]);
            u.g1 = m.gamma[0].data();
            u.g2 = m.gamma[1].data();
            nrtlUpdate(u, nc);
        }
    }
}

// ======================================================================
// OpenFOAM 13 massDiffusionLimitedPhaseChange (fvModels): a specie crosses
// the interface at the diffusion-limited rate rho K D (Yf(Ts) - Y) of each
// side with an interface composition model; the interface temperature Ts
// takes nIter Newton steps on H1 (Ts - T1) + H2 (Ts - T2) + sum s rho K D
// L (Yf - Y) = 0 (L = ha2 - ha1 of the specie at Ts, s = -1 for the first
// phase). mDot = sum s (Su + Sp Y) with Su = rho K D Yf, Sp = -rho K D.

namespace {
constexpr scalar kOf13Eps = std::numeric_limits<scalar>::epsilon();  // OpenFOAM 13's small

// saturationPressureModel::New("pSat", dict): a word (the type) or a
// dictionary with a type and the coefficients.
std::array<scalar, 8> readOf13Sat(const io::Dictionary& d, const std::string& src) {
    std::array<scalar, 8> r{};
    const io::Entry* e = d.findEntry("pSat");
    if (!e) throw std::runtime_error(src + ": pSat not found");
    const io::Dictionary& sd = e->isDict() ? e->dict() : d;
    const std::string st = e->isDict() ? sd.get<std::string>("type") : d.get<std::string>("pSat");
    const auto c = [&](const char* k) { return static_cast<scalar>(sd.get<double>(k)); };
    if (st == "ArdenBuck") {
        r[0] = 0;
    } else if (st == "Antoine") {
        r[0] = 1;
        r[1] = c("A");
        r[2] = c("B");
        r[3] = c("C");
    } else if (st == "AntoineExtended") {
        r[0] = 2;
        r[1] = c("A");
        r[2] = c("B");
        r[3] = c("C");
        r[4] = c("D");
        r[5] = c("E");
        r[6] = c("F");
    } else {
        io::refuse("saturationModel",
                   src + ": vapour pressure model " + st + " is not implemented (ArdenBuck, Antoine, AntoineExtended)");
    }
    return r;
}

// "<x>_inThe_<phase>": the phase and the rest.
bool splitInThe(const std::string& key, std::string& rest, std::string& phase) {
    const std::size_t at = key.rfind("_inThe_");
    if (at == std::string::npos) return false;
    rest = key.substr(0, at);
    phase = key.substr(at + 7);
    return true;
}
}  // namespace

label TwoPhaseEulerSolver::of13PhaseChangeSpecie(const Of13PhaseChange& pc, int side, const std::string& name) const {
    const Phase& ph = phases_[static_cast<std::size_t>(side == 0 ? pc.p1 : pc.p2)];
    if (!ph.multiComponent) return -1;
    const auto& sp = ph.thermo->settings().species;
    for (std::size_t k = 0; k < sp.size(); ++k)
        if (sp[k] == name) return static_cast<label>(k);
    throw std::runtime_error("phase change " + pc.name + ": specie " + name + " is not a specie of phase " + ph.name);
}

void TwoPhaseEulerSolver::of13ReadMassDiffusion(Of13PhaseChange& pc, const io::Dictionary& d, const std::string& src) {
    pc.kind = 1;
    pc.nIter = d.getOrDefault<label>("nIter", 1);
    const label nc = ctx_->nCells();
    const auto phaseOf = [&](const std::string& n) {
        for (int i = 0; i < nPhases(); ++i)
            if (phases_[static_cast<std::size_t>(i)].name == n) return i;
        throw std::runtime_error(src + ": unknown phase " + n);
    };
    const auto sideOf = [&](int phase) {
        if (phase == pc.p1) return 0;
        if (phase == pc.p2) return 1;
        throw std::runtime_error(src + ": phase " + phases_[static_cast<std::size_t>(phase)].name +
                                 " is not one of the model's phases");
    };
    // interfaceComposition { <p1>_<p2>_inThe_<phase> { type saturated
    // (species (X); pSat) | Henry (species (...); k (...)); Le; } }
    const io::Dictionary& ic = d.subDict("interfaceComposition");
    for (const io::Entry* e : ic.entries()) {
        if (!e->isDict()) continue;
        std::string rest, pn;
        if (!splitInThe(e->keyword(), rest, pn))
            throw std::runtime_error(src + ": interfaceComposition: " + e->keyword() +
                                     " is not a sided interface (<a>_<b>_inThe_<a or b>)");
        const int si = sideOf(phaseOf(pn));
        e->markUsed();
        const io::Dictionary& m = e->dict();
        const std::string type = m.get<std::string>("type");
        if (type != "saturated" && type != "Henry")
            io::refuse("interfaceCompositionModel", src + ": interfaceComposition: model " + type + " for " +
                                                        e->keyword() + " is not implemented (saturated, Henry)");
        const auto names = m.get<std::vector<std::string>>("species");
        if (type == "saturated" && names.size() != 1)
            throw std::runtime_error(src + ": the saturated model is suitable for one species only");
        const Phase& ph = phases_[static_cast<std::size_t>(si == 0 ? pc.p1 : pc.p2)];
        if (!ph.multiComponent)
            throw std::runtime_error(src + ": " + e->keyword() + ": phase " + ph.name + " is not multi-component");
        std::vector<double> k;
        if (type == "Henry") {
            k = m.get<std::vector<double>>("k");
            if (k.size() != names.size())
                throw std::runtime_error(src + ": Differing number of species and solubilities");
            if (!phases_[static_cast<std::size_t>(si == 0 ? pc.p2 : pc.p1)].multiComponent)
                throw std::runtime_error(src + ": Henry needs a multi-component other phase");
        }
        const scalar Le = static_cast<scalar>(m.get<double>("Le"));
        std::array<scalar, 8> sat{};
        if (type == "saturated") sat = readOf13Sat(m, src + ": " + e->keyword());
        if (!pc.side[si].entries.empty())
            throw std::runtime_error(src + ": more than one interface composition model on the " + ph.name + " side");
        for (std::size_t q = 0; q < names.size(); ++q) {
            Of13PhaseChange::Entry en;
            en.name = names[q];
            en.specie = of13PhaseChangeSpecie(pc, si, names[q]);
            en.kind = type == "Henry" ? 1 : 0;
            en.Le = Le;
            en.sat = sat;
            if (en.kind == 1) {
                en.kH = static_cast<scalar>(k[q]);
                en.other = of13PhaseChangeSpecie(pc, 1 - si, names[q]);
            }
            zeroedArrayS(en.Su, nc);
            zeroedArrayS(en.Sp, nc);
            pc.side[si].entries.push_back(std::move(en));
        }
    }
    for (int si = 0; si < 2; ++si)
        for (const Of13PhaseChange::Entry& en : pc.side[si].entries)
            if (std::find(pc.species.begin(), pc.species.end(), en.name) == pc.species.end())
                pc.species.push_back(en.name);
    if (pc.species.empty()) throw std::runtime_error(src + ": no interface composition models");
    // diffusiveMassTransfer { blending <name>; <a>_dispersedIn_<b>_inThe_<c>
    // { type spherical | Frossling (Le); } }
    const io::Dictionary& dm = d.subDict("diffusiveMassTransfer");
    const MPair& pr = mpairs_[static_cast<std::size_t>(pc.mpair)];
    for (const io::Entry* e : dm.entries()) {
        if (!e->isDict()) continue;
        std::string rest, pn;
        const std::size_t at = e->keyword().find("_dispersedIn_");
        if (!splitInThe(e->keyword(), rest, pn) || at == std::string::npos)
            io::refuse("diffusiveMassTransferModel", src + ": diffusiveMassTransfer: " + e->keyword() +
                                                         " is not implemented (<a>_dispersedIn_<b>_inThe_<c> entries)");
        const int disp = phaseOf(rest.substr(0, at));
        const int cont = phaseOf(rest.substr(at + 13));
        if (!((disp == pr.a && cont == pr.b) || (disp == pr.b && cont == pr.a)))
            throw std::runtime_error(src + ": " + e->keyword() + " is not an interface of the model's phases");
        const int si = sideOf(phaseOf(pn));
        e->markUsed();
        const io::Dictionary& m = e->dict();
        const std::string type = m.get<std::string>("type");
        const int k = disp == pr.a ? 0 : 1;
        Of13PhaseChange::Side& sd = pc.side[si];
        if (type == "spherical") {
            sd.dmt[k] = 1;
        } else if (type == "Frossling") {
            sd.dmt[k] = 2;
            sd.dmtLe[k] = static_cast<scalar>(m.get<double>("Le"));
        } else {
            io::refuse("diffusiveMassTransferModel", src + ": diffusiveMassTransfer: model " + type + " for " +
                                                         e->keyword() + " is not implemented (spherical, Frossling)");
        }
    }
    for (int si = 0; si < 2; ++si)
        if (!pc.side[si].entries.empty() && !pc.side[si].dmt[0] && !pc.side[si].dmt[1])
            throw std::runtime_error(src + ": no diffusive mass transfer model for the " +
                                     phases_[static_cast<std::size_t>(si == 0 ? pc.p1 : pc.p2)].name + " side");
    // The blending: named (phaseProperties blending.<name>), else default.
    {
        // (the named methods of the file itself: the translated
        // dictionary keeps only the models' own)
        const io::Dictionary raw = io::readDictionary(case_.constantDir() + "/phaseProperties", case_.parseOptions());
        const io::Dictionary* bd = raw.findDict("blending");
        if (!bd) throw std::runtime_error(src + ": phaseProperties: blending not found");
        const io::Dictionary* b = nullptr;
        if (dm.findEntry("blending")) {
            const io::Entry* be = dm.findEntry("blending");
            if (be->isDict())
                b = &be->dict();
            else
                b = bd->findDict(dm.get<std::string>("blending"));
            if (!b) throw std::runtime_error(src + ": blending " + dm.get<std::string>("blending") + " not found");
        } else {
            b = bd->findDict("default");
            if (!b) throw std::runtime_error(src + ": phaseProperties: no default blending");
        }
        const std::string type = b->get<std::string>("type");
        MBlending bl;
        if (type == "none") {
            bl.none = true;
            bl.continuous = phaseOf(b->get<std::string>("continuousPhase"));
        } else if (type == "linear") {
            for (const Phase& ph : phases_) {
                bl.full.push_back(entryValue(*b, "minFullyContinuousAlpha." + ph.name));
                bl.part.push_back(entryValue(*b, "minPartlyContinuousAlpha." + ph.name));
            }
        } else {
            io::refuse("blendingMethod", src + ": blending type " + type + " is not implemented (linear, none)");
        }
        pc.blending = bl;
    }
    // Ts: <name>:Ts if present, else (T1 + T2)/2.
    pc.Ts = Array<scalar>(nc);
    if (!of13ReadPhaseChangeField(pc.name + ":Ts", pc.Ts)) {
        const scalar* T1 = phases_[static_cast<std::size_t>(pc.p1)].thermo->T().internal().data();
        const scalar* T2 = phases_[static_cast<std::size_t>(pc.p2)].thermo->T().internal().data();
        scalar* o = pc.Ts.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (T1[c] + T2[c]) / 2; });
    }
}

void TwoPhaseEulerSolver::of13MassDiffusionK(const Of13PhaseChange& pc, int side, Array<scalar>& K) const {
    // blendedSidedDiffusiveMassTransferModel::KinThe(phase): f1D2 K(a in b)
    // + f2D1 K(b in a); spherical K = 60 alpha_d/d^2, Frossling 6 alpha_d
    // Sh/d^2 with Sh = 2 + 0.552 sqrt(Re) cbrt(Le Pr).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const MPair& pr = mpairs_[static_cast<std::size_t>(pc.dmPair >= 0 ? pc.dmPair : pc.mpair)];
    const Of13PhaseChange::Side& sd = pc.side[side];
    fv::volScalarField F1 = calculated(ctx, "f1D2");
    fv::volScalarField F2 = calculated(ctx, "f2D1");
    {
        // of13Blending with the model's own method.
        const MBlending& bl = pc.blending;
        const std::size_t ia = static_cast<std::size_t>(pr.a), ib = static_cast<std::size_t>(pr.b);
        const SP aa = rd(*phases_[ia].alpha);
        const SP ab = rd(*phases_[ib].alpha);
        const scalar ra = phases_[ia].residualAlpha, rb = phases_[ib].residualAlpha;
        for (int s = 0; s < 2; ++s) {
            fv::volScalarField& out = s == 0 ? F1 : F2;
            const SW o = wr(out);
            if (bl.none) {
                const int cont = s == 0 ? pr.b : pr.a;
                const scalar x = bl.continuous == cont ? scalar(1) : scalar(0);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = x; });
                continue;
            }
            const std::size_t is = s == 0 ? ib : ia;
            const scalar full = bl.full[is], part = bl.part[is];
            const bool first = s == 1;
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar pa = maxS(ra, aa(k, b)), pb = maxS(rb, ab(k, b));
                    const scalar ps = first ? pa : pb;
                    const scalar sys = pa + pb;
                    const scalar x = ps / sys;
                    const scalar fp = (ps * full) / ps;
                    const scalar pp = (ps * part) / ps;
                    o(k, b) = minS(maxS((x - pp) / maxS(fp - pp, kOf13RootVSmallIc), scalar(0)), scalar(1));
                });
        }
    }
    K = Array<scalar>(nc);
    {
        scalar* o = K.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
    }
    for (int k = 0; k < 2; ++k) {
        if (!sd.dmt[k]) continue;
        const int disp = k == 0 ? pr.a : pr.b, cont = k == 0 ? pr.b : pr.a;
        const Phase& pd = phases_[static_cast<std::size_t>(disp)];
        const Phase& pcn = phases_[static_cast<std::size_t>(cont)];
        fv::volScalarField dd = calculated(ctx, "d");
        phaseDiameter(disp, dd);
        const scalar* dm = dd.internal().data();
        const scalar* ad = pd.alpha->internal().data();
        const scalar* f = (k == 0 ? F1 : F2).internal().data();
        scalar* o = K.data();
        if (sd.dmt[k] == 1) {
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] += f[c] * (scalar(60) * ad[c] / sqrS(dm[c])); });
        } else {
            fv::volScalarField nuc = calculated(ctx, "nu");
            fv::volScalarField cpc = calculated(ctx, "Cp");
            fv::volScalarField kc = calculated(ctx, "kappa");
            phaseNu(cont, nuc);
            phaseCp(cont, cpc, false);
            phaseKappa(cont, kc);
            const scalar* nu = nuc.internal().data();
            const scalar* cp = cpc.internal().data();
            const scalar* ka = kc.internal().data();
            const scalar* rc = pcn.thermo->rhoField()->internal().data();
            const Vec3* Ud = pd.U->internal().data();
            const Vec3* Uc = pcn.U->internal().data();
            const scalar Le = sd.dmtLe[k];
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar Re = magV(Ud[c] - Uc[c]) * dm[c] / nu[c];
                    const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                    const scalar Sh = scalar(2) + scalar(0.552) * sqrtS(Re) * cbrtS(Le * Pr);
                    o[c] += f[c] * (scalar(6) * ad[c] * Sh / sqrS(dm[c]));
                });
        }
    }
}

void TwoPhaseEulerSolver::of13MassDiffusionMDot(Of13PhaseChange& pc) const {
    // correctMDot: mDot = sum over the sides s and their species (Su + Sp Y).
    of13MassDiffusionRate(pc, pc.mDot);
}

void TwoPhaseEulerSolver::of13MassDiffusionRate(const Of13PhaseChange& pc, Array<scalar>& out,
                                                const std::string& name) const {
    // sum over the sides s (Su + Sp Y) with the current mass fractions, of
    // one specie (mDot(specie)) or of all of them.
    const label nc = ctx_->nCells();
    if (out.size() != nc) out = Array<scalar>(nc);
    scalar* m = out.data();
    parallel_for(nc, VELA_LAMBDA(label c) { m[c] = 0; });
    for (int i = 0; i < 2; ++i) {
        const scalar s = i ? scalar(1) : scalar(-1);
        for (const Of13PhaseChange::Entry& en : pc.side[i].entries) {
            if (!name.empty() && en.name != name) continue;
            const scalar* su = en.Su.data();
            const scalar* sp = en.Sp.data();
            const scalar* Y =
                phases_[static_cast<std::size_t>(i ? pc.p2 : pc.p1)].thermo->Y(en.specie).internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { m[c] += s * (su[c] + sp[c] * Y[c]); });
        }
    }
}

namespace {
// L(Ts) of one specie: ha2 - ha1 with each phase's own specie thermo (the
// mixture's of a phase that is not multi-component).
struct LatentKernel {
    thermo::FluidThermo::MixtureView m1, m2;
    thermo::ThermoProperties sp1, sp2;
    bool s1 = false, s2 = false;
    VELA_HD scalar L(label c, scalar p, scalar T) const {
        const scalar ha2 = s2 ? sp2.Ha(p, T) : m2.cell(c).Ha(p, T);
        const scalar ha1 = s1 ? sp1.Ha(p, T) : m1.cell(c).Ha(p, T);
        return ha2 - ha1;
    }
};
}  // namespace

void TwoPhaseEulerSolver::of13CorrectMassDiffusion(Of13PhaseChange& pc) {
    const label nc = ctx_->nCells();
    log_ << "massDiffusionLimitedPhaseChange: " << pc.name << "\n";
    const Phase& p1 = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& p2 = phases_[static_cast<std::size_t>(pc.p2)];
    Array<scalar> H1, H2;
    of13PhaseChangeH(pc, scalar(0), H1, H2);
    Array<scalar> K[2];
    std::vector<Array<scalar>> Dk[2];
    std::vector<CompositionKernel> ck[2];
    std::vector<LatentKernel> lk[2];
    for (int i = 0; i < 2; ++i) {
        const Of13PhaseChange::Side& sd = pc.side[i];
        if (sd.entries.empty()) continue;
        of13MassDiffusionK(pc, i, K[i]);
        const Phase& ph = i ? p2 : p1;
        const Phase& po = i ? p1 : p2;
        const thermo::FluidThermo& th = *ph.thermo;
        for (const Of13PhaseChange::Entry& en : sd.entries) {
            CompositionKernel c;
            c.mv = th.mixtureView();
            c.sp = th.settings().speciesProps[static_cast<std::size_t>(en.specie)];
            c.sat = satOf(en.sat);
            c.kind = en.kind;
            c.Le = en.Le;
            c.kH = en.kH;
            c.W = c.sp.W;
            c.p = pStatic_->internal().data();
            c.T = th.T().internal().data();
            c.rho = th.rhoField()->internal().data();
            if (en.kind == 1) {
                c.Yo = po.thermo->Y(en.other).internal().data();
                c.rhoo = po.thermo->rhoField()->internal().data();
            }
            Array<scalar> D(nc);
            scalar* o = D.data();
            const CompositionKernel cc = c;
            parallel_for(nc, VELA_LAMBDA(label q) { o[q] = cc.D(q); });
            Dk[i].push_back(std::move(D));
            ck[i].push_back(c);
            LatentKernel l;
            const label k1 = of13PhaseChangeSpecie(pc, 0, en.name), k2 = of13PhaseChangeSpecie(pc, 1, en.name);
            l.m1 = p1.thermo->mixtureView();
            l.m2 = p2.thermo->mixtureView();
            l.s1 = k1 >= 0;
            l.s2 = k2 >= 0;
            l.sp1 = l.s1 ? p1.thermo->settings().speciesProps[static_cast<std::size_t>(k1)] : l.m1.pure;
            l.sp2 = l.s2 ? p2.thermo->settings().speciesProps[static_cast<std::size_t>(k2)] : l.m2.pure;
            lk[i].push_back(l);
        }
    }
    const scalar* p = pStatic_->internal().data();
    const scalar* T1 = p1.thermo->T().internal().data();
    const scalar* T2 = p2.thermo->T().internal().data();
    const scalar* h1 = H1.data();
    const scalar* h2 = H2.data();
    scalar* ts = pc.Ts.data();
    const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(nc)));
    for (label it = 0; it < pc.nIter; ++it) {
        Array<scalar> mL(nc), mLP(nc);
        {
            scalar* a = mL.data();
            scalar* b = mLP.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    a[c] = 0;
                    b[c] = 0;
                });
        }
        for (int i = 0; i < 2; ++i) {
            const Of13PhaseChange::Side& sd = pc.side[i];
            const scalar s = i ? scalar(1) : scalar(-1);
            for (std::size_t e = 0; e < sd.entries.size(); ++e) {
                const CompositionKernel c = ck[i][e];
                const LatentKernel l = lk[i][e];
                const scalar* Kc = K[i].data();
                const scalar* D = Dk[i][e].data();
                const scalar* Y = (i ? p2 : p1).thermo->Y(sd.entries[e].specie).internal().data();
                scalar* a = mL.data();
                scalar* b = mLP.data();
                parallel_for(
                    nc, VELA_LAMBDA(label q) {
                        const scalar T = ts[q];
                        const scalar rhoKDL = c.rho[q] * Kc[q] * D[q] * s * l.L(q, p[q], T);
                        a[q] += rhoKDL * (c.Yf(q, T) - Y[q]);
                        b[q] += rhoKDL * c.YfPrime(q, T);
                    });
            }
        }
        {
            const scalar* a = mL.data();
            const scalar* b = mLP.data();
            parallel_for(
                nc, VELA_LAMBDA(label q) {
                    ts[q] -= (h1[q] * (ts[q] - T1[q]) + h2[q] * (ts[q] - T2[q]) + a[q]) /
                             maxS(h1[q] + h2[q] + b[q], kOf13Eps);
                });
        }
        const scalar mn = -parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -ts[c]; }, std::numeric_limits<scalar>::lowest()));
        const scalar mx = parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return ts[c]; }, std::numeric_limits<scalar>::lowest()));
        const scalar sm = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return ts[c]; }));
        log_ << "    min/mean/max Ts = " << num(mn) << '/' << num(sm / n) << '/' << num(mx) << "\n";
        // (saturated: update(Ts) does nothing; Henry: YSolvent, used only
        // for species the model doesn't list)
    }
    for (int i = 0; i < 2; ++i) {
        Of13PhaseChange::Side& sd = pc.side[i];
        for (std::size_t e = 0; e < sd.entries.size(); ++e) {
            const CompositionKernel c = ck[i][e];
            const scalar* Kc = K[i].data();
            const scalar* D = Dk[i][e].data();
            scalar* su = sd.entries[e].Su.data();
            scalar* sp = sd.entries[e].Sp.data();
            parallel_for(
                nc, VELA_LAMBDA(label q) {
                    const scalar KD = Kc[q] * D[q];
                    su[q] = c.rho[q] * KD * c.Yf(q, ts[q]);
                    sp[q] = -c.rho[q] * KD;
                });
        }
    }
    pc.pressureIndex = 0;
    of13MassDiffusionMDot(pc);
    const scalar* m = pc.mDot.data();
    const scalar mn = -parallel::max(
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -m[c]; }, std::numeric_limits<scalar>::lowest()));
    const scalar mx = parallel::max(
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return m[c]; }, std::numeric_limits<scalar>::lowest()));
    const scalar sm = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m[c]; }));
    log_ << "    min/mean/max mDot = " << num(mn) << '/' << num(sm / n) << '/' << num(mx) << "\n";
}

void TwoPhaseEulerSolver::of13PhaseChangeSpecies(int i, label k, fv::fvScalarMatrix& M) const {
    // massDiffusionLimitedPhaseChange::addSup(alpha, rho, Yi): for each
    // side with the specie, the own side's Su + fvm::Sp(Sp, Yi), the other
    // side's -(Su + Sp Y).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const std::string& name = phases_[static_cast<std::size_t>(i)].thermo->settings().species[k];
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.kind == 3 || pc.kind == 6 || pc.kind == 7) {
            // phaseChange::addSup(Yi): s mDot(specie) for the model's species
            // (wallCondensation: its one specie at the stored rate).
            if (pc.p1 != i && pc.p2 != i) continue;
            for (std::size_t q = 0; q < pc.species.size(); ++q) {
                if (pc.species[q] != name) continue;
                Array<scalar> m;
                if (pc.kind == 3)
                    of13ReactionMDot(pc, static_cast<int>(q), m);
                else
                    m = pc.mDot.clone();
                const scalar s = pc.p1 == i ? scalar(-1) : scalar(1);
                const scalar* md = m.data();
                scalar* S = M.source().data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (s * md[c]); });
            }
            continue;
        }
        if (pc.kind != 1) continue;
        if (pc.p1 != i && pc.p2 != i) continue;
        const int own = pc.p1 == i ? 0 : 1;
        for (int j = 0; j < 2; ++j) {
            for (const Of13PhaseChange::Entry& en : pc.side[j].entries) {
                if (en.name != name) continue;
                const scalar* su = en.Su.data();
                const scalar* sp = en.Sp.data();
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                if (j == own) {
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar V = v.m.V[c];
                            S[c] += V * su[c];
                            D[c] -= V * sp[c];
                        });
                } else {
                    const scalar* Y =
                        phases_[static_cast<std::size_t>(j ? pc.p2 : pc.p1)].thermo->Y(en.specie).internal().data();
                    parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * (su[c] + sp[c] * Y[c]); });
                }
            }
        }
    }
}

}  // namespace vela::solvers
