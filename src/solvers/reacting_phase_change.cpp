// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's thermalPhaseChangeTwoPhaseSystem: the heat
// transfer of each side of the interface to the interface temperature Tf
// (two-resistance heat transfer, the heatTransfer.<phase> tables) and the
// interfacial mass transfer iDmdt that the latent heat of the saturation
// model implies. iDmdt is positive into the first phase of the pair as v1912
// stores it (pcPhase1_); the momentum, energy and pressure equations take it
// through phaseChangeDmdt and phaseChangeHeatTransfer.
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

void TwoPhaseEulerSolver::readThermalPhaseChange(const io::Dictionary& pp, const std::string& src) {
    if (!interfaceComposition_) readSaturation(pp, src);
    // Two-resistance heat transfer: heatTransfer.<phase> names the model of
    // that phase's side for each ordered pair.
    readSideHeatTransfer(pp, src);
}

void TwoPhaseEulerSolver::readSaturation(const io::Dictionary& pp, const std::string& src) {
    phaseChange_ = pp.get<bool>("phaseChange");
    // volatile names a species of multi-component phases; pure phases have
    // none, so it changes nothing here.
    (void)pp.getOrDefault<std::string>("volatile", "none");
    const io::Dictionary& sd = pp.subDict("saturationModel");
    const std::string st = sd.get<std::string>("type");
    if (st == "constant") {
        saturationType_ = 0;
        Tsat_ = entryValue(sd, "Tsat");
        (void)entryValue(sd, "pSat");
    } else if (st == "Antoine") {
        // Tsat = B/(log(p) - A) - C
        saturationType_ = 1;
        satA_ = entryValue(sd, "A");
        satB_ = entryValue(sd, "B");
        satC_ = entryValue(sd, "C");
    } else if (st == "function1") {
        // Tsat = function(p), a table with linear interpolation (table,
        // csvFile).
        saturationType_ = 2;
        const auto f = fv::Function1<scalar>::New("function", sd);
        std::vector<double> x;
        std::vector<scalar> y;
        if (!f->linearTable(x, y))
            io::refuse("saturationModel", src + ": saturation model function1 with a " + f->type() +
                                              " function is not implemented yet (linear, clamped table or "
                                              "csvFile)");
        std::vector<scalar> xs(x.begin(), x.end());
        satX_ = Array<scalar>(xs);
        satY_ = Array<scalar>(y);
    } else {
        io::refuse("saturationModel",
                   src + ": saturation model " + st + " is not implemented yet (constant, Antoine, function1)");
    }
    // fieldRelaxationFactor("iDmdt"): required.
    const double r = fv::relaxFactor(case_.fvSolution(), "fields", "iDmdt", false);
    if (r <= 0)
        throw std::runtime_error(case_.fvSolution().sourceName() +
                                 ": cannot find the field relaxation factor for 'iDmdt' (relaxationFactors/fields)");
    iDmdtRelax_ = static_cast<scalar>(r);
}

void TwoPhaseEulerSolver::readSideHeatTransfer(const io::Dictionary& pp, const std::string& src) {
    const std::vector<std::string> types = {"RanzMarshall", "spherical", "constantNu"};
    for (int side = 0; side < 2; ++side) {
        const std::string key = "heatTransfer." + phases_[static_cast<std::size_t>(side)].name;
        if (!pp.findEntry(key)) continue;
        for (const PairEntry& p : pairTable(pp, key, false)) {
            const std::string type = p.dict.get<std::string>("type");
            int t = -1;
            for (std::size_t j = 0; j < types.size(); ++j)
                if (types[j] == type) t = static_cast<int>(j);
            if (p.kind != "in" || t < 0)
                io::refuse("heatTransferModel", src + ": " + key + ": heat transfer model " + type + " for (" +
                                                    p.first + " " + p.kind + " " + p.second +
                                                    ") is not implemented (RanzMarshall, spherical, constantNu "
                                                    "for an ordered pair)");
            const int disp = p.first == phases_[0].name ? 0 : 1;
            SideHeatTransfer& m = sideHT_[static_cast<std::size_t>(side)][static_cast<std::size_t>(disp)];
            m.present = true;
            m.type = t;
            m.residualAlpha = p.dict.findEntry("residualAlpha") ? entryValue(p.dict, "residualAlpha")
                                                                : phases_[static_cast<std::size_t>(disp)].residualAlpha;
            if (t == 2) m.Nu = entryValue(p.dict, "Nu");
        }
    }
    for (int side = 0; side < 2; ++side)
        if (!sideHT_[static_cast<std::size_t>(side)][0].present && !sideHT_[static_cast<std::size_t>(side)][1].present)
            throw std::runtime_error(src + ": a heat transfer model for the " +
                                     phases_[static_cast<std::size_t>(side)].name + " side of the (" + phases_[0].name +
                                     " " + phases_[1].name + ") pair is not specified");
}

void TwoPhaseEulerSolver::sideHeatTransferK(int side, scalar residualOverride, Array<scalar>& K) const {
    // BlendedInterfacialModel::K(residualAlpha): K_(1 in 2) f1 + K_(2 in 1)
    // f2, each model on the side's table:
    //   RanzMarshall 6 max(alpha_d, r) kappa_c (2 + 0.6 Re^1/2 Pr^1/3)/d^2,
    //   spherical    60 max(alpha_d, r) kappa_c/d^2,
    //   constantNu   6 max(alpha_d, r) kappa_c Nu/d^2,
    // Re = |Ur| d/nu_c, Pr = nu_c Cpv_c rho_c/kappa_c; cells only.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(2, f1, f2);
    zeroedArrayS(K, nc);
    for (int disp = 0; disp < 2; ++disp) {
        const SideHeatTransfer& m = sideHT_[static_cast<std::size_t>(side)][static_cast<std::size_t>(disp)];
        if (!m.present) continue;
        const int cont = 1 - disp;
        const Phase& pd = phases_[static_cast<std::size_t>(disp)];
        const Phase& pc = phases_[static_cast<std::size_t>(cont)];
        fv::volScalarField d = calculated(ctx, "d");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField cpc = calculated(ctx, "Cpv");
        fv::volScalarField kc = calculated(ctx, "kappa");
        phaseDiameter(disp, d);
        phaseNu(cont, nuc);
        phaseCp(cont, cpc, true);
        phaseKappa(cont, kc);
        const scalar* dd = d.internal().data();
        const scalar* nu = nuc.internal().data();
        const scalar* cp = cpc.internal().data();
        const scalar* ka = kc.internal().data();
        const scalar* rc = pc.thermo->rhoField()->internal().data();
        const scalar* ad = pd.alpha->internal().data();
        const Vec3* Ud = pd.U->internal().data();
        const Vec3* Uc = pc.U->internal().data();
        const scalar* w = disp == 0 ? f1.internal().data() : f2.internal().data();
        const scalar res = residualOverride >= 0 ? residualOverride : m.residualAlpha;
        const int type = m.type;
        const scalar NuC = m.Nu;
        scalar* o = K.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar x;
                if (type == 1) {
                    x = scalar(60.0) * maxS(ad[c], res) * ka[c] / sqrS(dd[c]);
                } else {
                    scalar Nu = NuC;
                    if (type == 0) {
                        const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                        const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                        Nu = scalar(2) + scalar(0.6) * sqrtS(Re) * cbrtS(Pr);
                    }
                    x = scalar(6.0) * maxS(ad[c], res) * ka[c] * Nu / sqrS(dd[c]);
                }
                o[c] = o[c] + x * w[c];
            });
    }
}

void TwoPhaseEulerSolver::saturationTemperature(Array<scalar>& Tsat) const {
    const label nc = ctx_->nCells();
    Tsat = Array<scalar>(nc);
    saturationTemperature(phases_[static_cast<std::size_t>(pcPhase1_)].thermo->p().internal().data(), nc,
                          Tsat.data());
}

void TwoPhaseEulerSolver::saturationTemperature(const scalar* p, label n, scalar* o) const {
    if (saturationType_ == 0) {
        const scalar T = Tsat_;
        parallel_for(n, VELA_LAMBDA(label c) { o[c] = T; });
        return;
    }
    if (saturationType_ == 1) {
        const scalar A = satA_, B = satB_, C = satC_;
        parallel_for(n, VELA_LAMBDA(label c) { o[c] = B / (std::log(p[c]) - A) - C; });
        return;
    }
    // OpenFOAM's TableBase: clamped at the ends, else the interval of the
    // last abscissa below p, w0 = (x1 - p)/(x1 - x0), w0 y0 + (1 - w0) y1.
    const scalar* x = satX_.data();
    const scalar* y = satY_.data();
    const label m = satX_.size();
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const scalar t = p[c];
            if (t < x[0]) {
                o[c] = y[0];
                return;
            }
            if (t > x[m - 1]) {
                o[c] = y[m - 1];
                return;
            }
            label i = -1;
            while (i + 1 < m && x[i + 1] < t) ++i;
            if (i < 0) {
                o[c] = y[0];
                return;
            }
            if (i == m - 1) {
                o[c] = y[m - 1];
                return;
            }
            const scalar w0 = (x[i + 1] - t) / (x[i + 1] - x[i]);
            const scalar w1 = scalar(1.0) - w0;
            o[c] = w0 * y[i] + w1 * y[i + 1];
        });
}

void TwoPhaseEulerSolver::initInterfaceThermo() {
    // Tf = (H1 T1 + H2 T2)/max(H1 + H2, SMALL), iDmdt = 0 (or read).
    const label nc = ctx_->nCells();
    const int a = pcPhase1_, b = 1 - pcPhase1_;
    Array<scalar> H1, H2;
    sideHeatTransferK(a, scalar(-1), H1);
    sideHeatTransferK(b, scalar(-1), H2);
    const scalar* h1 = H1.data();
    const scalar* h2 = H2.data();
    const scalar* T1 = phases_[static_cast<std::size_t>(a)].thermo->T().internal().data();
    const scalar* T2 = phases_[static_cast<std::size_t>(b)].thermo->T().internal().data();
    Tf_ = Array<scalar>(nc);
    scalar* o = Tf_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) { o[c] = (h1[c] * T1[c] + h2[c] * T2[c]) / maxS(h1[c] + h2[c], kSmallValue); });
    zeroedArrayS(iDmdt_, nc);
    if (interfaceComposition_) {
        resolveCompositionSpecies();
        return;
    }
    const std::string name = "iDmdt." + pcPairName_;
    if (case_.hasField(name, startTimeName_)) {
        fv::volScalarField f = makeVolField<scalar>(*ctx_, case_.readField(name, startTimeName_));
        iDmdt_ = f.internal().clone();
    }
}

void TwoPhaseEulerSolver::correctInterfaceThermo() {
    // ThermalPhaseChangePhaseSystem::correctInterfaceThermo:
    //   L = (neg0(iDmdt) hf2 + pos(iDmdt) h2) - (pos0(iDmdt) hf1 + neg(iDmdt) h1)
    //   (hf at Tsat; enthalpies h = e + p/rho for internal-energy phases),
    //   iDmdtNew = (H1(0) (Tsat - T1) + H2(0) (Tsat - T2))/L,
    //   Tf = (H1 T1 + H2 T2 + iDmdtNew L)/(H1 + H2), H limited to SMALL,
    //   iDmdt = (1 - r) iDmdt + r iDmdtNew.
    if (interfaceComposition_) {
        correctCompositionInterfaceThermo();
        return;
    }
    const label nc = ctx_->nCells();
    const int a = pcPhase1_, b = 1 - pcPhase1_;
    const thermo::FluidThermo& th1 = *phases_[static_cast<std::size_t>(a)].thermo;
    const thermo::FluidThermo& th2 = *phases_[static_cast<std::size_t>(b)].thermo;
    Array<scalar> Tsat;
    saturationTemperature(Tsat);
    Array<scalar> H10, H20, H1, H2;
    if (phaseChange_) {
        sideHeatTransferK(a, scalar(0), H10);
        sideHeatTransferK(b, scalar(0), H20);
    }
    sideHeatTransferK(a, scalar(-1), H1);
    sideHeatTransferK(b, scalar(-1), H2);
    const thermo::ThermoProperties P1 = th1.properties();
    const thermo::ThermoProperties P2 = th2.properties();
    const bool e1 = P1.energy == thermo::ThermoProperties::sensibleInternalEnergy;
    const bool e2 = P2.energy == thermo::ThermoProperties::sensibleInternalEnergy;
    const scalar* p = th1.p().internal().data();
    const scalar* T1 = th1.T().internal().data();
    const scalar* T2 = th2.T().internal().data();
    const scalar* he1 = th1.he().internal().data();
    const scalar* he2 = th2.he().internal().data();
    const scalar* r1 = th1.rhoField()->internal().data();
    const scalar* r2 = th2.rhoField()->internal().data();
    const scalar* ts = Tsat.data();
    const scalar* h10 = phaseChange_ ? H10.data() : nullptr;
    const scalar* h20 = phaseChange_ ? H20.data() : nullptr;
    const scalar* h1 = H1.data();
    const scalar* h2 = H2.data();
    const bool pc = phaseChange_;
    const scalar rel = iDmdtRelax_;
    scalar* m = iDmdt_.data();
    scalar* tf = Tf_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar hf1 = e1 ? P1.HE(p[c], ts[c]) + p[c] / r1[c] : P1.HE(p[c], ts[c]);
            const scalar hf2 = e2 ? P2.HE(p[c], ts[c]) + p[c] / r2[c] : P2.HE(p[c], ts[c]);
            const scalar hh1 = e1 ? he1[c] + p[c] / r1[c] : he1[c];
            const scalar hh2 = e2 ? he2[c] + p[c] / r2[c] : he2[c];
            const scalar md = m[c];
            const scalar L = ((md <= 0 ? hf2 : scalar(0)) + (md > 0 ? hh2 : scalar(0))) -
                             ((md >= 0 ? hf1 : scalar(0)) + (md < 0 ? hh1 : scalar(0)));
            const scalar mNew = pc ? (h10[c] * (ts[c] - T1[c]) + h20[c] * (ts[c] - T2[c])) / L : scalar(0);
            const scalar H1c = maxS(h1[c], kSmallValue);
            const scalar H2c = maxS(h2[c], kSmallValue);
            tf[c] = ((H1c * T1[c] + H2c * T2[c]) + mNew * L) / (H1c + H2c);
            m[c] = (scalar(1) - rel) * md + rel * mNew;
        });
    const auto stats = [&](const scalar* x) {
        const scalar mn = minOf(nc, x);
        const scalar hi =
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return x[c]; }, std::numeric_limits<scalar>::lowest());
        const scalar sum = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return x[c]; });
        log_ << ": min = " << num(mn) << ", mean = " << num(sum / static_cast<scalar>(nc)) << ", max = " << num(hi);
    };
    log_ << "Tf." << pcPairName_;
    stats(tf);
    log_ << "\n";
    if (phaseChange_) {
        const fv::FvView v = ctx_->view();
        log_ << "iDmdt." << pcPairName_;
        stats(m);
        const scalar I = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c] * m[c]; });
        log_ << ", integral = " << num(I) << "\n";
    }
    correctWallPhaseChange();
    if (wallPhaseChange_) {
        const fv::FvView v = ctx_->view();
        const scalar* w = wDmdt_.data();
        log_ << "wDmdt." << pcPairName_;
        stats(w);
        const scalar I = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c] * w[c]; });
        log_ << ", integral = " << num(I) << "\n";
    }
}

void TwoPhaseEulerSolver::phaseChangeDmdt(int i, Array<scalar>& dmdt) const {
    const label nc = ctx_->nCells();
    dmdt = Array<scalar>(nc);
    scalar* o = dmdt.data();
    const scalar* m = pairDmdt();
    const bool first = i == pcPhase1_;
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = first ? m[c] : -m[c]; });
}

void TwoPhaseEulerSolver::phaseChangeHeatTransfer(int i, Array<scalar>& hD, Array<scalar>& hS) const {
    // TwoResistanceHeatTransferPhaseSystem::heatTransfer and
    // ThermalPhaseChangePhaseSystem::heatTransfer for phase i:
    //   += K (Tf - T) + K/Cpv he - fvm::Sp(K/Cpv, he)
    //   phase 1: += -fvm::Sp(dmdt21, he1) + dmdt21 (K2 - K1); += dmdt21 he1(p, Tf)
    //   phase 2: -= -fvm::Sp(dmdt12, he2) + dmdt12 (K1 - K2); -= dmdt12 he2(p, Tf)
    //   (dmdt21 = max(dmdt, 0), dmdt12 = min(dmdt, 0)), then for internal-
    //   energy phases phase 1 += p dmdt/rho1, phase 2 -= p dmdt/rho2.
    // fvMatrix += field subtracts V field from the source.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const int a = pcPhase1_, b = 1 - pcPhase1_;
    const bool first = i == a;
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const thermo::FluidThermo& th = *ph.thermo;
    Array<scalar> K;
    sideHeatTransferK(i, scalar(-1), K);
    fv::volScalarField cpv = calculated(*ctx_, "Cpv");
    phaseCp(i, cpv, true);
    // he(p, Tf) at the local composition (multi-component phases); the
    // p dmdt/rho work terms belong to the thermal phase change system only.
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const bool e = !interfaceComposition_ && th.properties().energy == thermo::ThermoProperties::sensibleInternalEnergy;
    const scalar* k = K.data();
    const scalar* cv = cpv.internal().data();
    const scalar* tf = Tf_.data();
    const scalar* T = th.T().internal().data();
    const scalar* he = th.he().internal().data();
    const scalar* p = th.p().internal().data();
    const scalar* r = th.rhoField()->internal().data();
    const scalar* m = pairDmdt();
    // ThermalPhaseChangePhaseSystem: phase 1 += negPart(wMDotL), phase 2
    // -= posPart(wMDotL).
    const scalar* wl = wallPhaseChange_ ? wMDotL_.data() : nullptr;
    const scalar* K1 = phases_[static_cast<std::size_t>(a)].K->internal().data();
    const scalar* K2 = phases_[static_cast<std::size_t>(b)].K->internal().data();
    hD = Array<scalar>(nc);
    hS = Array<scalar>(nc);
    scalar* D = hD.data();
    scalar* S = hS.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar kc = k[c] / cv[c];
            const scalar F = k[c] * (tf[c] - T[c]) + kc * he[c];
            scalar d = -(V * kc);
            scalar s = -(V * F);
            const scalar md = m[c];
            const scalar hTf = mv.cell(c).HE(p[c], tf[c]);
            if (first) {
                const scalar d21 = maxS(md, scalar(0));
                d = d + -(V * d21);
                s = s + -(V * (d21 * (K2[c] - K1[c])));
                s = s - V * (d21 * hTf);
                if (wl) s = s - V * minS(wl[c], scalar(0));
                if (e) s = s - V * ((p[c] * md) / r[c]);
            } else {
                const scalar d12 = minS(md, scalar(0));
                d = d - -(V * d12);
                s = s - -(V * (d12 * (K1[c] - K2[c])));
                s = s + V * (d12 * hTf);
                if (wl) s = s + V * maxS(wl[c], scalar(0));
                if (e) s = s + V * ((p[c] * md) / r[c]);
            }
            D[c] = d;
            S[c] = s;
        });
}

}  // namespace vela::solvers
