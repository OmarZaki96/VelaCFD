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
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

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

}  // namespace vela::solvers
