// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingEulerFoam's PhaseTransferPhaseSystem: phaseTransfer models
// (deposition) move mass between the two phases of a pair. Deposition of
// droplets onto a surface phase:
//   dmdt = 1.5 sign efficiency rho_d alpha_d alpha_s/d_s |U_d - U_s|
// into the pair's first phase (sign -1 when the droplets are that phase).
// The rate is recomputed after every phase correction (fluid.correct():
// the start of each outer corrector and the end of each energy corrector)
// and enters the pressure equation (dmdts()), the momentum and the
// one-resistance energy equations (dmdt(pair) with the mass and energy the
// mass carries) like the other interfacial mass transfers.
#include <cmath>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

void TwoPhaseEulerSolver::readPhaseTransfer(const io::Dictionary& pp, const std::string& src) {
    deposition_.clear();
    if (!pp.findEntry("phaseTransfer")) return;
    const std::vector<PairEntry> table = pairTable(pp, "phaseTransfer", false);
    const auto index = [&](const std::string& n) {
        for (int i = 0; i < nPhases(); ++i)
            if (phases_[static_cast<std::size_t>(i)].name == n) return i;
        throw std::runtime_error(src + ": phaseTransfer names an unknown phase " + n);
    };
    std::vector<std::string> htNames;
    if (thermalPhaseChange_)
        for (const Phase& ph : phases_) htNames.push_back(ph.name);
    const euler::PairOrientation po = euler::reactingPairOrientation(pp, htNames, interfaceComposition_);
    // The models are created in the table's hash order; the rate of each
    // pair is independent, so file order is kept.
    for (const PairEntry& p : table) {
        const std::string type = p.dict.get<std::string>("type");
        if (type == "none") continue;
        const std::string where = src + ": phaseTransfer (" + p.first + " " + p.kind + " " + p.second + ")";
        if (type != "deposition") io::refuse("phaseTransferModel", where + ": model " + type + " is not implemented");
        if (p.kind != "and") throw std::runtime_error(where + ": phase transfer needs an unordered (and) pair");
        if (thermalPhaseChange_ || interfaceComposition_)
            io::refuse("phaseTransferModel", where + ": phase transfer in phase change systems is not implemented yet");
        DepositionPair d;
        const int x = index(p.first), y = index(p.second);
        const auto st = po.stored.find(euler::PairOrientation::key(p.first, p.second));
        const bool firstIsStored = st == po.stored.end() || st->second == p.first;
        d.a = firstIsStored ? x : y;
        d.b = firstIsStored ? y : x;
        // rDmdt(key): Pair::compare(table key, stored pair).
        d.keySign = firstIsStored ? scalar(1) : scalar(-1);
        d.droplet = index(p.dict.get<std::string>("droplet"));
        d.surface = index(p.dict.get<std::string>("surface"));
        if (d.droplet != x && d.droplet != y)
            throw std::runtime_error(where + ": the droplet phase " + p.dict.get<std::string>("droplet") +
                                     " is not in the pair");
        d.efficiency = entryValue(p.dict, "efficiency");
        // BlendedInterfacialModel: phase 1 is the table key's first phase.
        d.blend1 = x;
        if (const auto tb = po.blended.find("phaseTransfer"); tb != po.blended.end()) {
            const auto bl = tb->second.find(euler::PairOrientation::key(p.first, p.second));
            if (bl != tb->second.end()) d.blend1 = index(bl->second);
        }
        for (int ph : {x, y})
            if (phases_[static_cast<std::size_t>(ph)].multiComponent)
                io::refuse("phaseTransferModel",
                           where + ": phase transfer with multi-component phases is not implemented yet");
        deposition_.push_back(std::move(d));
    }
}

void TwoPhaseEulerSolver::correctPhaseTransfer() {
    if (deposition_.empty()) return;
    const label nc = ctx_->nCells();
    for (DepositionPair& d : deposition_) {
        const Phase& dp = phases_[static_cast<std::size_t>(d.droplet)];
        const Phase& sp = phases_[static_cast<std::size_t>(d.surface)];
        fv::volScalarField ds = calculated(*ctx_, "d." + sp.name);
        phaseDiameter(d.surface, ds);
        zeroedArrayS(d.rDmdt, nc);
        zeroedArrayS(d.pairDmdt, nc);
        // The blended model: the deposition rate times (1 - f1 - f2), f1
        // and f2 of the phaseTransfer blending for (blend1, other).
        fv::volScalarField f1 = calculated(*ctx_, "f1");
        fv::volScalarField f2 = calculated(*ctx_, "f2");
        const int p1 = d.blend1, p2 = d.blend1 == d.a ? d.b : d.a;
        if (multiphaseSystem_) {
            MPair mp;
            mp.a = p1;
            mp.b = p2;
            pairBlending(7, mp, f1, f2);
        } else {
            blending(7, p1 == 0 ? f1 : f2, p1 == 0 ? f2 : f1);
        }
        const scalar* w1 = f1.internal().data();
        const scalar* w2 = f2.internal().data();
        const scalar k = (scalar(1.5) * (d.droplet == d.a ? scalar(-1) : scalar(1))) * d.efficiency;
        const scalar* r = dp.thermo->rhoField()->internal().data();
        const scalar* ad = dp.alpha->internal().data();
        const scalar* as = sp.alpha->internal().data();
        const scalar* dd = ds.internal().data();
        const Vec3* ud = dp.U->internal().data();
        const Vec3* us = sp.U->internal().data();
        const scalar ks = d.keySign;
        scalar* o = d.rDmdt.data();
        scalar* q = d.pairDmdt.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar m = k * r[c] * ad[c] * as[c] / dd[c] * magV(ud[c] - us[c]) * ((scalar(1) - w1[c]) - w2[c]);
                o[c] = m;
                q[c] = ks * m;
            });
    }
}

bool TwoPhaseEulerSolver::phaseMassTransferDmdt(int i, Array<scalar>& dmdt) const {
    // dmdts(): PhaseTransferPhaseSystem's (+ rDmdt into the stored pair's
    // first phase, - into its second), then the population balance's, then
    // thermal phase change's.
    const label nc = ctx_->nCells();
    bool any = false;
    for (const DepositionPair& d : deposition_) {
        if (d.a != i && d.b != i) continue;
        if (!any) zeroedArrayS(dmdt, nc);
        any = true;
        scalar* o = dmdt.data();
        const scalar* x = d.rDmdt.data();
        if (d.a == i)
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + x[c]; });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + (-x[c]); });
    }
    Array<scalar> extra;
    bool more = false;
    if (thermalPhaseChange_) {
        // ThermalPhaseChangePhaseSystem::dmdts() starts from its base's
        // (the population balance's pDmdt with several velocity groups).
        const bool pb = popBalPhaseDmdt(i, extra);
        phaseChangeDmdt(i, extra, pb);
        more = true;
    } else {
        more = popBalPhaseDmdt(i, extra);
    }
    if (more) {
        if (!any) {
            dmdt = std::move(extra);
        } else {
            scalar* o = dmdt.data();
            const scalar* x = extra.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + x[c]; });
        }
        any = true;
    }
    return any;
}

std::vector<std::pair<std::pair<int, int>, const scalar*>> TwoPhaseEulerSolver::massTransferPairs() const {
    std::vector<std::pair<std::pair<int, int>, const scalar*>> out;
    for (const DepositionPair& d : deposition_) out.push_back({{d.a, d.b}, d.pairDmdt.data()});
    if (thermalPhaseChange_)
        for (const PcPair& pr : pcPairs_) out.push_back({{pr.a, pr.b}, pr.wall ? pr.dmdt.data() : pr.iDmdt.data()});
    if (popBal_.on && popBal_.vgs.size() > 1)
        for (const PopulationBalance::MassPair& m : popBal_.pDmdt)
            if (!m.m.empty()) out.push_back({{m.a, m.b}, m.m.data()});
    return out;
}

void TwoPhaseEulerSolver::addMassTransferEnergy(std::vector<Array<scalar>>& tD, std::vector<Array<scalar>>& tS) const {
    // Per pair (phase 1, phase 2), each a matrix of its own added to the
    // phase's:
    //   eqn1 += dmdt21 he2 - fvm::Sp(dmdt21, he1) + dmdt21 (K2 - K1)
    //   eqn2 -= dmdt12 he1 - fvm::Sp(dmdt12, he2) + dmdt12 (K1 - K2)
    // (dmdt21 = posPart(dmdt), dmdt12 = negPart(dmdt)).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    for (const auto& mp : massTransferPairs()) {
        const int pa = mp.first.first, pb = mp.first.second;
        const scalar* md = mp.second;
        const scalar* he1 = phases_[static_cast<std::size_t>(pa)].thermo->he().internal().data();
        const scalar* he2 = phases_[static_cast<std::size_t>(pb)].thermo->he().internal().data();
        const scalar* K1 = phases_[static_cast<std::size_t>(pa)].K->internal().data();
        const scalar* K2 = phases_[static_cast<std::size_t>(pb)].K->internal().data();
        scalar* d1 = tD[static_cast<std::size_t>(pa)].data();
        scalar* s1 = tS[static_cast<std::size_t>(pa)].data();
        scalar* d2 = tD[static_cast<std::size_t>(pb)].data();
        scalar* s2 = tS[static_cast<std::size_t>(pb)].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                const scalar d21 = maxS(md[c], scalar(0));
                const scalar d12 = minS(md[c], scalar(0));
                d1[c] = d1[c] + -(V * d21);
                s1[c] = s1[c] + (-(V * (d21 * he2[c])) - V * (d21 * (K2[c] - K1[c])));
                d2[c] = d2[c] - -(V * d12);
                s2[c] = s2[c] - (-(V * (d12 * he1[c])) - V * (d12 * (K1[c] - K2[c])));
            });
    }
}

}  // namespace vela::solvers
