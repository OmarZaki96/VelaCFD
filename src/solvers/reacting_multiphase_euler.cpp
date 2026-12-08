// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingMultiphaseEulerFoam's algorithm for a basicMultiphaseSystem of any
// number of pure phases (TwoPhaseEulerSolver::multiphaseSystem()): the
// interfacial models of each phase pair, the phase-fraction solution of
// multiphaseSystem::solve, the surface tension, MRF and the pressure
// corrector of pU/pEqn.H without partial elimination. The momentum and
// energy equations are those of the reacting two-phase mode, with the
// pairs' transfer terms summed.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

namespace {

using namespace euler;  // NOLINT(google-build-using-namespace)

// 1 on boundary faces whose value an arithmetic update (+=, -=, *=) changes:
// OpenFOAM's fixedValue, mixed and directionMixed conditions (and the ones
// derived from them) ignore these updates.
template <class T>
Array<scalar> arithmeticFaces(const fv::VolField<T>& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        bool ignores = pf.fixesValue() && !pf.assignable();
        if (auto* mp = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
            using K = typename fv::MixedPatchField<T>::Kind;
            const K k = mp->kind();
            ignores = k == K::fixedValue || k == K::mixed || k == K::inletOutlet || k == K::outletInlet;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (dynamic_cast<const fv::PressureInletOutletVelocityPatchField*>(&pf)) ignores = true;
        }
        if (!ignores) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

}  // namespace

// ============================================================== models

void TwoPhaseEulerSolver::readMultiphaseModels(const io::Dictionary& pp) {
    const std::string src = pp.sourceName();
    const int np = nPhases();
    const auto phaseIndex = [&](const std::string& n) {
        for (int i = 0; i < np; ++i)
            if (phases_[static_cast<std::size_t>(i)].name == n) return i;
        throw std::runtime_error(src + ": unknown phase " + n);
    };
    // The unordered pair of two phases (created on first use, in the order
    // the tables name them).
    const auto pairOf = [&](int i, int j) -> MPair& {
        if (i == j) throw std::runtime_error(src + ": a phase pair needs two different phases");
        const int a = std::min(i, j), b = std::max(i, j);
        for (MPair& pr : mpairs_)
            if (pr.a == a && pr.b == b) return pr;
        MPair pr;
        pr.a = a;
        pr.b = b;
        mpairs_.push_back(pr);
        return mpairs_.back();
    };
    // Ordered side of "(d in c)": 0 when d is the pair's first phase.
    const auto side = [&](const PairEntry& p, MPair*& pr) {
        const int d = phaseIndex(p.first), c = phaseIndex(p.second);
        pr = &pairOf(d, c);
        return d == pr->a ? 0 : 1;
    };

    // Blending: drag, virtual mass and heat transfer (their own or the
    // default method); linear reads both continuous limits of every phase.
    const io::Dictionary* bd = pp.findDict("blending");
    if (!bd) throw std::runtime_error(src + ": blending not found");
    const io::Dictionary* def = bd->findDict("default");
    // Lift and wall lubrication need a method only when their tables have
    // models.
    const auto hasModels = [&](const char* key) {
        if (!pp.findEntry(key)) return false;
        for (const PairEntry& p : pairTable(pp, key, false))
            if (p.dict.get<std::string>("type") != "none") return true;
        return false;
    };
    const char* modelNames[5] = {"drag", "virtualMass", "heatTransfer", "lift", "wallLubrication"};
    for (int m = 0; m < 5; ++m) {
        const io::Dictionary* d = bd->findDict(modelNames[m]);
        if (!d) d = def;
        if (m >= 3 && !hasModels(modelNames[m])) continue;
        if (!d) throw std::runtime_error(src + ": blending: no " + modelNames[m] + " or default method");
        const std::string type = d->get<std::string>("type");
        MBlending b;
        if (type == "none") {
            b.none = true;
            b.continuous = phaseIndex(d->get<std::string>("continuousPhase"));
        } else if (type == "linear") {
            for (const Phase& ph : phases_) {
                const scalar f = entryValue(*d, "minFullyContinuousAlpha." + ph.name);
                const scalar q = entryValue(*d, "minPartlyContinuousAlpha." + ph.name);
                if (f < q)
                    throw std::runtime_error(src + ": blending: the fully continuous volume fraction of " + ph.name +
                                             " is less than the partly continuous one");
                b.full.push_back(f);
                b.part.push_back(q);
            }
        } else {
            io::refuse("blendingMethod", src + ": blending type " + type + " is not implemented (linear, none)");
        }
        mblending_[m] = b;
    }
    if (const io::Dictionary* d = bd->findDict("turbulentDispersion")) (void)d->get<std::string>("type");

    const auto noSwarm = [&](const io::Dictionary& d) {
        if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
            const std::string t = s->get<std::string>("type");
            if (t != "none")
                io::refuse("swarmCorrection", src + ": swarm correction " + t + " is not implemented (none)");
        }
    };
    for (const PairEntry& p : pairTable(pp, "drag", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (p.kind == "and") {
            if (type != "segregated")
                io::refuse("dragModel", src + ": drag model " + type + " for (" + p.first + " and " + p.second +
                                            ") is not implemented (segregated)");
            MPair& pr = pairOf(phaseIndex(p.first), phaseIndex(p.second));
            pr.segregated = true;
            if (p.dict.findEntry("residualAlpha")) (void)entryValue(p.dict, "residualAlpha");
            pr.segM = entryValue(p.dict, "m");
            pr.segN = entryValue(p.dict, "n");
            noSwarm(p.dict);
            continue;
        }
        if (type != "SchillerNaumann")
            io::refuse("dragModel", src + ": drag model " + type +
                                        " in reactingMultiphaseEulerFoam cases is not implemented yet "
                                        "(SchillerNaumann, segregated)");
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->drag[k] = true;
        pr->residualRe[k] = entryValue(p.dict, "residualRe");
        noSwarm(p.dict);
    }
    for (const PairEntry& p : pairTable(pp, "virtualMass", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (p.kind != "in" || type != "constantCoefficient")
            io::refuse("virtualMassModel", src + ": virtual mass model " + type + " for (" + p.first + " " + p.kind +
                                               " " + p.second +
                                               ") is not implemented (constantCoefficient for an ordered pair)");
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->vm[k] = true;
        pr->Cvm[k] = entryValue(p.dict, "Cvm");
    }
    for (const PairEntry& p : pairTable(pp, "heatTransfer", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (p.kind != "in" || type != "RanzMarshall")
            io::refuse("heatTransferModel", src + ": heat transfer model " + type + " for (" + p.first + " " + p.kind +
                                                " " + p.second +
                                                ") is not implemented (RanzMarshall for an ordered pair)");
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->ht[k] = true;
        pr->htResidualAlpha[k] = p.dict.findEntry("residualAlpha")
                                     ? entryValue(p.dict, "residualAlpha")
                                     : phases_[static_cast<std::size_t>(k == 0 ? pr->a : pr->b)].residualAlpha;
    }
    if (pp.findEntry("surfaceTension"))
        for (const PairEntry& p : pairTable(pp, "surfaceTension", false)) {
            const std::string type = p.dict.get<std::string>("type");
            if (type != "constant")
                io::refuse("surfaceTensionModel",
                           src + ": surface tension model " + type + " is not implemented (constant)");
            pairOf(phaseIndex(p.first), phaseIndex(p.second)).sigma = entryValue(p.dict, "sigma");
        }
    // interfaceCompression ((a and b) cAlpha): the pairs whose surface
    // tension enters the pressure equation, compressed where cAlpha > 0.
    if (pp.findEntry("interfaceCompression"))
        for (const PairEntry& p : pairTable(pp, "interfaceCompression", true)) {
            MPair& pr = pairOf(phaseIndex(p.first), phaseIndex(p.second));
            pr.hasCAlpha = true;
            pr.cAlpha = static_cast<scalar>(p.value);
        }
    // Aspect ratios (constant E0) of the ordered pairs (Tomiyama lift).
    if (pp.findEntry("aspectRatio"))
        for (const PairEntry& p : pairTable(pp, "aspectRatio", false)) {
            const std::string type = p.dict.get<std::string>("type");
            if (type != "constant" || p.kind != "in")
                io::refuse("aspectRatioModel", src + ": aspect ratio model " + type + " for (" + p.first + " " +
                                                   p.kind + " " + p.second +
                                                   ") is not implemented (constant for an ordered pair)");
            MPair* pr = nullptr;
            const int k = side(p, pr);
            pr->E0[k] = entryValue(p.dict, "E0");
        }
    // Lift: constantCoefficient, Tomiyama, LegendreMagnaudet, Moraga,
    // wallDamped; wall lubrication: Antal, Frank, Tomiyama.
    const std::vector<std::string> liftTypes = {"constantCoefficient", "Tomiyama", "LegendreMagnaudet", "Moraga",
                                                "wallDamped"};
    const std::vector<std::string> wallTypes = {"Antal", "Frank", "Tomiyama"};
    for (int which = 0; which < 2; ++which) {
        const char* key = which == 0 ? "lift" : "wallLubrication";
        if (!pp.findEntry(key)) continue;
        const std::vector<std::string>& types = which == 0 ? liftTypes : wallTypes;
        for (const PairEntry& p : pairTable(pp, key, false)) {
            const std::string type = p.dict.get<std::string>("type");
            if (type == "none") continue;
            int t = -1;
            for (std::size_t j = 0; j < types.size(); ++j)
                if (types[j] == type) t = static_cast<int>(j);
            std::string list;
            for (const auto& n : types) list += (list.empty() ? "" : ", ") + n;
            if (p.kind != "in" || t < 0)
                io::refuse(std::string(key) + "Model", src + ": " + key + " model " + type + " for (" + p.first + " " +
                                                           p.kind + " " + p.second + ") is not implemented (" + list +
                                                           " for an ordered pair)");
            MPair* pr = nullptr;
            const int k = side(p, pr);
            ForceModel& m = which == 0 ? pr->lift[k] : pr->wallLub[k];
            m.present = true;
            m.type = t;
            const std::string name = "(" + p.first + " in " + p.second + ")";
            if (which == 0) {
                readLiftModel(src, p.dict, m, t, true, name);
            } else if (t == 0) {
                m.c1 = entryValue(p.dict, "Cw1");
                m.c2 = entryValue(p.dict, "Cw2");
            } else if (t == 1) {
                m.c1 = entryValue(p.dict, "Cwd");
                m.c2 = entryValue(p.dict, "Cwc");
                m.c3 = entryValue(p.dict, "p");
            } else {
                m.c1 = entryValue(p.dict, "Cwd");
            }
        }
    }
    {
        const euler::PairOrientation po = euler::reactingPairOrientation(pp);
        for (MPair& pr : mpairs_) {
            const std::string& na = phases_[static_cast<std::size_t>(pr.a)].name;
            const std::string& nb = phases_[static_cast<std::size_t>(pr.b)].name;
            const std::string k = euler::PairOrientation::key(na, nb);
            const auto st = po.stored.find(k);
            for (int w = 0; w < 2; ++w) {
                pr.forceSign[w] = 1;
                pr.fixedPhase[w] = pr.a;
                const auto tb = po.blended.find(w == 0 ? "lift" : "wallLubrication");
                if (tb == po.blended.end()) continue;
                const auto bl = tb->second.find(k);
                if (bl == tb->second.end() || st == po.stored.end()) continue;
                pr.fixedPhase[w] = bl->second == na ? pr.a : pr.b;
                if (bl->second != st->second) pr.forceSign[w] = -1;
            }
        }
    }
    for (const MPair& pr : mpairs_)
        for (int k = 0; k < 2; ++k)
            if ((pr.lift[k].present && (pr.lift[k].type == 1 || (pr.lift[k].type == 4 && pr.lift[k].inner == 1))) &&
                pr.E0[k] <= 0)
                throw std::runtime_error(src + ": Tomiyama lift: no aspect ratio model for (" +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.a : pr.b)].name + " in " +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.b : pr.a)].name + ")");
    for (const char* key : {"turbulentDispersion", "phaseTransfer"}) {
        if (!pp.findEntry(key)) continue;
        for (const PairEntry& p : pairTable(pp, key, false))
            if (p.dict.get<std::string>("type") != "none")
                io::refuse(std::string("reacting") + key,
                           src + ": " + key + " models in reactingMultiphaseEulerFoam cases are not implemented yet");
    }
    // deltaN = 1e-8/average(V)^(1/3) (the interface normals).
    {
        const fv::FvView v = ctx_->view();
        const label nc = ctx_->nCells();
        scalar sv[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(sv, 2);
        deltaN_ = scalar(1e-8) / static_cast<scalar>(std::pow(static_cast<double>(sv[0] / sv[1]), 1.0 / 3.0));
    }
}

void TwoPhaseEulerSolver::pairBlending(int model, const MPair& pr, fv::volScalarField& f1,
                                       fv::volScalarField& f2) const {
    const MBlending& bl = mblending_[model];
    const SW o1 = wr(f1);
    const SW o2 = wr(f2);
    if (bl.none) {
        const scalar c1 = pr.b == bl.continuous ? scalar(1) : scalar(0);
        const scalar c2 = pr.a == bl.continuous ? scalar(1) : scalar(0);
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = c1;
                o2(k, b) = c2;
            });
        return;
    }
    const std::size_t a = static_cast<std::size_t>(pr.a), bi = static_cast<std::size_t>(pr.b);
    const scalar fa = bl.full[a], qa = bl.part[a], fb = bl.full[bi], qb = bl.part[bi];
    const SP aa = rd(*phases_[a].alpha);
    const SP ab = rd(*phases_[bi].alpha);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            o1(k, b) = minS(maxS((ab(k, b) - qb) / (fb - qb + kSmallValue), scalar(0)), scalar(1));
            o2(k, b) = minS(maxS((aa(k, b) - qa) / (fa - qa + kSmallValue), scalar(0)), scalar(1));
        });
}

void TwoPhaseEulerSolver::pairDrag(const MPair& pr, fv::volScalarField& Kd) const {
    // K_seg (1 - f1 - f2) + K_(a in b) f1 + K_(b in a) f2, zero on the
    // boundary faces where phase a's flux is fixed.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(0, pr, f1, f2);
    fv::volScalarField Ks = calculated(ctx, "Ks");
    fv::volScalarField K12 = calculated(ctx, "K12");
    fv::volScalarField K21 = calculated(ctx, "K21");
    const bool s = pr.segregated, d12 = pr.drag[0], d21 = pr.drag[1];
    if (s) segregatedDrag(pr.a, pr.b, pr.segM, pr.segN, Ks);
    if (d12) dragOrCdRe(pr.a, pr.b, 0, pr.residualRe[0], K12, false);
    if (d21) dragOrCdRe(pr.b, pr.a, 0, pr.residualRe[1], K21, false);
    const SP F1 = rd(f1);
    const SP F2 = rd(f2);
    const SP ks = rd(Ks);
    const SP k12 = rd(K12);
    const SP k21 = rd(K21);
    const SW o = wr(Kd);
    const scalar* fx = phases_[static_cast<std::size_t>(pr.a)].phiFixed.data();
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            scalar x = 0;
            if (s) x += ks(k, b) * ((scalar(1) - F1(k, b)) - F2(k, b));
            if (d12) x += k12(k, b) * F1(k, b);
            if (d21) x += k21(k, b) * F2(k, b);
            o(k, b) = b && fx[k] != 0 ? scalar(0) : x;
        });
}

void TwoPhaseEulerSolver::pairVirtualMass(const MPair& pr, Array<scalar>& Vm) const {
    // alpha_d Cvm rho_c of each ordered side, blended f1 and f2; cells only.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(1, pr, f1, f2);
    Vm = Array<scalar>(nc);
    scalar* o = Vm.data();
    const scalar* F1 = f1.internal().data();
    const scalar* F2 = f2.internal().data();
    const Phase& pa = phases_[static_cast<std::size_t>(pr.a)];
    const Phase& pb = phases_[static_cast<std::size_t>(pr.b)];
    const scalar* a1 = pa.alpha->internal().data();
    const scalar* a2 = pb.alpha->internal().data();
    const scalar* r1 = pa.thermo->rhoField()->internal().data();
    const scalar* r2 = pb.thermo->rhoField()->internal().data();
    const bool v12 = pr.vm[0], v21 = pr.vm[1];
    const scalar c12 = pr.Cvm[0], c21 = pr.Cvm[1];
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (v12) x += a1[c] * (c12 * r2[c]) * F1[c];
            if (v21) x += a2[c] * (c21 * r1[c]) * F2[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::pairHeatTransfer(const MPair& pr, Array<scalar>& Kh) const {
    // RanzMarshall of each ordered side (Pr from Cpv), blended f1 and f2.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(2, pr, f1, f2);
    std::array<Array<scalar>, 2> K;
    for (int k = 0; k < 2; ++k) {
        if (!pr.ht[k]) continue;
        const int disp = k == 0 ? pr.a : pr.b, cont = k == 0 ? pr.b : pr.a;
        const Phase& pd = phases_[static_cast<std::size_t>(disp)];
        const Phase& pc = phases_[static_cast<std::size_t>(cont)];
        fv::volScalarField d = calculated(ctx, "d");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField cpc = calculated(ctx, "Cp");
        fv::volScalarField kc = calculated(ctx, "kappa");
        phaseDiameter(disp, d);
        phaseNu(cont, nuc);
        phaseCp(cont, cpc, true);
        phaseKappa(cont, kc);
        Array<scalar>& out = K[static_cast<std::size_t>(k)];
        out = Array<scalar>(nc);
        scalar* o = out.data();
        const scalar* dd = d.internal().data();
        const scalar* nu = nuc.internal().data();
        const scalar* cp = cpc.internal().data();
        const scalar* ka = kc.internal().data();
        const scalar* rc = pc.thermo->rhoField()->internal().data();
        const scalar* ad = pd.alpha->internal().data();
        const Vec3* Ud = pd.U->internal().data();
        const Vec3* Uc = pc.U->internal().data();
        const scalar resA = pr.htResidualAlpha[k];
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                const scalar Nu = scalar(2) + scalar(0.6) * sqrtS(Re) * cbrtS(Pr);
                o[c] = scalar(6.0) * maxS(ad[c], resA) * ka[c] * Nu / sqrS(dd[c]);
            });
    }
    Kh = Array<scalar>(nc);
    scalar* o = Kh.data();
    const scalar* F1 = f1.internal().data();
    const scalar* F2 = f2.internal().data();
    const scalar* k12 = pr.ht[0] ? K[0].data() : nullptr;
    const scalar* k21 = pr.ht[1] ? K[1].data() : nullptr;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (k12) x += k12[c] * F1[c];
            if (k21) x += k21[c] * F2[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::multiphaseTransfer(std::vector<PhaseTransfer>& pt,
                                             std::vector<std::unique_ptr<fv::volScalarField>>& pairK) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const int np = nPhases();
    pt.clear();
    pt.resize(static_cast<std::size_t>(np));
    pairK.clear();
    const bool mrf = !mrf_->empty();
    std::vector<Array<Vec3>> acc(static_cast<std::size_t>(np));
    for (int i = 0; i < np; ++i) {
        PhaseTransfer& t = pt[static_cast<std::size_t>(i)];
        const Phase& ph = phases_[static_cast<std::size_t>(i)];
        t.Kd = std::make_unique<fv::volScalarField>(calculated(ctx, "Kd." + ph.name));
        zeroedArrayS(t.Vm, nc);
        t.VmDDtUOther = Array<Vec3>(nc);
        t.VmMrfOther = Array<Vec3>(nc);
        Vec3* x = t.VmDDtUOther.data();
        Vec3* y = t.VmMrfOther.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                x[c] = Vec3{};
                y[c] = Vec3{};
            });
        if (mrf) {
            Array<Vec3>& a = acc[static_cast<std::size_t>(i)];
            a = Array<Vec3>(nc);
            Vec3* ap = a.data();
            parallel_for(nc, VELA_LAMBDA(label c) { ap[c] = Vec3{}; });
            mrf_->addAcceleration(*ph.U, a);
        }
    }
    for (const MPair& pr : mpairs_) {
        if (pr.segregated || pr.drag[0] || pr.drag[1]) {
            pairK.push_back(std::make_unique<fv::volScalarField>(
                calculated(ctx, "K." + phases_[static_cast<std::size_t>(pr.a)].name + "." +
                                    phases_[static_cast<std::size_t>(pr.b)].name)));
            fv::volScalarField& K = *pairK.back();
            pairDrag(pr, K);
            const SP k = rd(K);
            for (int i : {pr.a, pr.b}) {
                const SW o = wr(*pt[static_cast<std::size_t>(i)].Kd);
                cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) += k(j, b); });
            }
            pt[static_cast<std::size_t>(pr.a)].drags.emplace_back(&K, pr.b);
            pt[static_cast<std::size_t>(pr.b)].drags.emplace_back(&K, pr.a);
        }
        if (pr.vm[0] || pr.vm[1]) {
            Array<scalar> Vm;
            pairVirtualMass(pr, Vm);
            for (int side = 0; side < 2; ++side) {
                const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
                PhaseTransfer& t = pt[static_cast<std::size_t>(i)];
                scalar* vs = t.Vm.data();
                Vec3* vo = t.VmDDtUOther.data();
                Vec3* mo = t.VmMrfOther.data();
                const scalar* vm = Vm.data();
                const Vec3* dd = phases_[static_cast<std::size_t>(j)].DDtU.data();
                const Vec3* aj = mrf ? acc[static_cast<std::size_t>(j)].data() : nullptr;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        vs[c] += vm[c];
                        vo[c] = vo[c] + vm[c] * dd[c];
                        if (aj) mo[c] = mo[c] + vm[c] * aj[c];
                    });
            }
        }
    }
}

void TwoPhaseEulerSolver::stepMultiphase(bool final, const io::Dictionary* d) {
    // fluid.solve(), fluid.correct() (MovingPhaseModel: the MRF wall
    // velocities and the continuity errors), UEqns, EEqns, pEqn,
    // fluid.correctKinematics().
    const int np = nPhases();
    solveAlphasMultiphase();
    correctDiameters();
    if (!mrf_->empty())
        for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
    for (int i = 0; i < np; ++i) continuityErrors(i);
    log_ << "Constructing momentum equations\n";
    for (Phase& ph : phases_) ph.U->updateCoeffs();
    std::vector<PhaseTransfer> pt;
    std::vector<std::unique_ptr<fv::volScalarField>> pairK;
    multiphaseTransfer(pt, pairK);
    for (int i = 0; i < np; ++i) {
        PhaseTransfer& t = pt[static_cast<std::size_t>(i)];
        assembleMomentum(i, t.Kd->internal(), t.Vm, final, &t.VmDDtUOther, mrf_->empty() ? nullptr : &t.VmMrfOther);
    }
    profileMark("momentum");
    const label nE = std::max<label>(1, d->getOrDefault<label>("nEnergyCorrectors", 1));
    for (label e = 0; e < nE; ++e) {
        solveEnergy(final);
        for (int i = 0; i < np; ++i) continuityErrors(i);
    }
    correctPressureMultiphaseN(pt, final);
    // DUDt (no MRF term in reactingEulerFoam) and K.
    for (int i = 0; i < np; ++i) substantiveDerivative(i, false);
    for (int i = 0; i < np; ++i) updateKineticEnergy(i);
    updateDpdt();
}

// ============================================================== alpha

void TwoPhaseEulerSolver::solveAlphasMultiphase() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const double dt = time_->deltaT();
    const label nSub = nAlphaSubCycles_;
    const std::size_t np = phases_.size();
    std::vector<Array<scalar>> psi0(np);
    if (nSub > 1) {
        // OpenFOAM v1912 sub-cycles the time itself, which changes the time
        // index: alpha's old level is stored again at every sub-cycle (and
        // on the next outer corrector), so each sub-cycle starts from the
        // phase fractions it is given.
        std::vector<fv::surfaceScalarField> sums;
        for (const Phase& ph : phases_) sums.emplace_back(ctx, "phiSum" + ph.alpha->name(), scalar(0));
        const scalar dts = static_cast<scalar>(dt / static_cast<double>(nSub));
        for (label k = 0; k < nSub; ++k) {
            for (std::size_t i = 0; i < np; ++i) psi0[i] = phases_[i].alpha->internal().clone();
            solveAlphasMultiphaseOnce(dts, psi0);
            for (std::size_t i = 0; i < np; ++i) {
                scalar* s = sums[i].values().data();
                const scalar* a = phases_[i].alphaPhi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { s[f] += a[f]; });
            }
        }
        const scalar n = static_cast<scalar>(nSub);
        for (std::size_t i = 0; i < np; ++i) {
            scalar* o = phases_[i].alphaPhi->values().data();
            const scalar* s = sums[i].values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = s[f] / n; });
        }
    } else {
        for (std::size_t i = 0; i < np; ++i) psi0[i] = phases_[i].alpha0.clone();
        solveAlphasMultiphaseOnce(static_cast<scalar>(dt), psi0);
    }

    for (Phase& ph : phases_) {
        // alphaRhoPhi = interpolate(rho) alphaPhi.
        const auto rf = fv::fvc::interpolate(*ph.thermo->rhoField());
        const scalar* r = rf.values().data();
        const scalar* ap = ph.alphaPhi->values().data();
        scalar* o = ph.alphaRhoPhi->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ap[f] : scalar(0); });
        // The sub-cycled time leaves alpha's old level at the solution
        // before clip(0, 1) (see above).
        if (nSub > 1) {
            ph.alpha0 = ph.alpha->internal().clone();
            ph.alpha0B = ph.alpha->boundary().clone();
            ph.hasAlpha0 = true;
        }
        // clip(0, 1), boundary values included.
        const SW a = wr(*ph.alpha);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { a(k, b) = minS(maxS(a(k, b), scalar(0)), scalar(1)); });
    }
    (void)nb;
    profileMark("alpha equation");
}

void TwoPhaseEulerSolver::solveAlphasMultiphaseOnce(scalar dt, const std::vector<Array<scalar>>& psi0) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const scalar rDt = static_cast<scalar>(1.0 / static_cast<double>(dt));
    for (Phase& ph : phases_) ph.alpha->correctBoundaryConditions();

    // Limited high-order corrections: flux(phi, alpha_i) + sum over the
    // other phases of flux(-flux(-phir, alpha_j), alpha_i), phir = phi_i -
    // phi_j, plus min(cAlpha phic, max(phic)) nHatf(alpha_i, alpha_j) for
    // pairs with interface compression, phic = (|phi| + |phir|)/|Sf|.
    const int np = nPhases();
    std::vector<fv::surfaceScalarField> corrs;
    for (const Phase& ph : phases_) corrs.emplace_back(ctx, "alphaPhiCorr." + ph.name, scalar(0));
    for (int i = 0; i < np; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
        const fv::DivScheme alphaScheme = schemes_.div("div(phi," + ai.name() + ")");
        fv::surfaceScalarField& c = corrs[static_cast<std::size_t>(i)];
        {
            const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
            scalar* o = c.values().data();
            const scalar* ph = phi.values().data();
            const scalar* af = aif.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
        }
        for (int j = 0; j < np; ++j) {
            if (j == i) continue;
            const Phase& pj = phases_[static_cast<std::size_t>(j)];
            const fv::volScalarField& aj = *pj.alpha;
            const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
            const fv::DivScheme phirScheme = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
            fv::surfaceScalarField mphir(ctx, "-phir", scalar(0));
            {
                scalar* m = mphir.values().data();
                const scalar* p1 = pi.phi->values().data();
                const scalar* p2 = pj.phi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p1[f] - p2[f]) : scalar(0); });
            }
            const MPair* pr = nullptr;
            for (const MPair& q : mpairs_)
                if ((q.a == i && q.b == j) || (q.a == j && q.b == i)) pr = &q;
            if (pr && pr->cAlpha > 0) interfaceCompression(i, j, pr->cAlpha, mphir);
            const auto ajf = fv::fvc::interpolate(mphir, aj, phirScheme.interp, gradJ);
            fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)", scalar(0));
            {
                scalar* m = mflux.values().data();
                const scalar* p = mphir.values().data();
                const scalar* a = ajf.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
            }
            const auto air = fv::fvc::interpolate(mflux, ai, phirScheme.interp, gradI);
            {
                scalar* o = c.values().data();
                const scalar* m = mflux.values().data();
                const scalar* a = air.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) != 0) o[f] += m[f] * a[f];
                    });
            }
        }
        // correctInflowOutflow: boundary faces take phi_i alpha_i.
        if (nb > 0) {
            scalar* o = c.values().data();
            const scalar* p = pi.phi->values().data();
            const scalar* ab = ai.boundary().data();
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (v.boundaryActive[b] != 0) o[ni + b] = p[ni + b] * ab[b];
                });
        }
        fv::mules::limitCorr(ai, psi0[static_cast<std::size_t>(i)], rDt, phi, c, pi.alphaMax, scalar(0),
                             mulesControls_);
    }
    // MULES::limitSum(alphafs, corrs, fixed = none) on internal faces: the
    // corrections are shifted by lambda alphaf_i, lambda = -sum corr/sum
    // alphaf, alphaf_i the upwind face values of the phase fractions (sums
    // in the phases' order).
    {
        Array<scalar> sumC(ni), sumA(ni);
        scalar* sc = sumC.data();
        scalar* sa = sumA.data();
        const scalar* ph = phi.values().data();
        for (int i = 0; i < np; ++i) {
            const scalar* c = corrs[static_cast<std::size_t>(i)].values().data();
            const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
            const bool first = i == 0;
            parallel_for(
                ni, VELA_LAMBDA(label f) {
                    const label cl = ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f];
                    sc[f] = first ? c[f] : sc[f] + c[f];
                    sa[f] = first ? a[cl] : sa[f] + a[cl];
                });
        }
        for (int i = 0; i < np; ++i) {
            scalar* c = corrs[static_cast<std::size_t>(i)].values().data();
            const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
            parallel_for(
                ni, VELA_LAMBDA(label f) {
                    const label cl = ph[f] >= 0 ? v.m.owner[f] : v.m.neighbour[f];
                    const scalar lambda = -(sc[f] + scalar(0)) / sa[f];
                    c[f] += lambda * a[cl];
                });
        }
    }

    // The phases one after the other (the second sees the first's new
    // fraction in its dilatation terms).
    const fv::volScalarField divPhi = fv::fvc::div(phi);
    for (int i = 0; i < np; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        fv::surfaceScalarField& ap = corrs[static_cast<std::size_t>(i)];
        {
            // += upwind flux(phi, alpha_i); boundary faces then take
            // phi_i alpha_i (correctInflowOutflow).
            scalar* o = ap.values().data();
            const scalar* ph = phi.values().data();
            const scalar* pp = pi.phi->values().data();
            const scalar* a = ai.internal().data();
            const scalar* ab = ai.boundary().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    if (f < ni) {
                        o[f] += ph[f] * (ph[f] >= 0 ? a[v.m.owner[f]] : a[v.m.neighbour[f]]);
                    } else {
                        o[f] = pp[f] * ab[f - ni];
                    }
                });
        }
        // Sp, Su: min(alpha, 1) div(phi) and the dilatation rates.
        Array<scalar> Sp(nc), Su(nc);
        {
            scalar* sp = Sp.data();
            scalar* su = Su.data();
            const scalar* a = ai.internal().data();
            const scalar* dp = divPhi.internal().data();
            const bool own = !pi.divU.empty();
            const scalar* g = own ? pi.divU.data() : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar s = 0;
                    scalar u = minS(a[c], scalar(1)) * dp[c];
                    if (own) {
                        if (g[c] > 0) {
                            s -= g[c];
                            u += g[c];
                        } else if (g[c] < 0) {
                            s += g[c] * (scalar(1) - a[c]) / maxS(a[c], scalar(1e-4));
                        }
                    }
                    sp[c] = s;
                    su[c] = u;
                });
            for (int j = 0; j < np; ++j) {
                const Phase& pj = phases_[static_cast<std::size_t>(j)];
                if (j == i || pj.divU.empty()) continue;
                const scalar* a2 = pj.alpha->internal().data();
                const scalar* g2 = pj.divU.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        if (g2[c] < 0) {
                            sp[c] += g2[c] * (scalar(1) - a2[c]) / maxS(a2[c], scalar(1e-4));
                            su[c] -= g2[c] * a[c] / maxS(a2[c], scalar(1e-4));
                        } else if (g2[c] > 0) {
                            sp[c] -= g2[c];
                        }
                    });
            }
        }
        fv::mules::explicitUpdate(ai, psi0[static_cast<std::size_t>(i)], rDt, ap, Sp.data(), Su.data());
        pi.alphaPhi->values() = ap.values().clone();
    }

    // Report, then alpha_i *= 1/sum(alpha) against drift.
    Array<scalar> sumI(nc), sumB(nb);
    {
        const SW o = {sumI.data(), sumB.data()};
        for (int i = 0; i < np; ++i) {
            const SP a = rd(*phases_[static_cast<std::size_t>(i)].alpha);
            const bool first = i == 0;
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = first ? a(k, b) : o(k, b) + a(k, b); });
        }
    }
    {
        const scalar big = std::numeric_limits<scalar>::max();
        const auto stats = [&](const scalar* a, scalar& mean, scalar& mn, scalar& mx) {
            scalar s[2] = {parallel_sum<scalar>(
                               nc, VELA_LAMBDA(label c) { return a[c] * v.m.V[c]; }),
                           parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
            parallel::sum(s, 2);
            mean = s[0] / s[1];
            mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return a[c]; }, -big));
            mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -a[c]; }, -big));
        };
        scalar mean = 0, mn = 0, mx = 0;
        for (const Phase& ph : phases_) {
            stats(ph.alpha->internal().data(), mean, mn, mx);
            log_ << ph.name << " fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
        }
        // OpenFOAM reports sumAlphaMoving + 1 - alphaVoid.
        Array<scalar> rep(nc);
        {
            scalar* o = rep.data();
            const scalar* si = sumI.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (si[c] + scalar(1)) - scalar(1); });
        }
        stats(rep.data(), mean, mn, mx);
        log_ << "Phase-sum volume fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
    }
    for (Phase& ph : phases_) {
        fv::volScalarField& a = *ph.alpha;
        const Array<scalar> upd = arithmeticFaces(a);
        scalar* x = a.internal().data();
        scalar* xb = a.boundary().data();
        const scalar* u = upd.data();
        const scalar* si = sumI.data();
        const scalar* sb = sumB.data();
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] *= scalar(1) / si[c]; });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] *= scalar(1) / sb[b];
                });
    }
}

// ============================================================== surface tension

void TwoPhaseEulerSolver::interfaceCompression(int i, int j, scalar cAlpha, fv::surfaceScalarField& mphir) const {
    // mphir holds -phir; phir += min(cAlpha phic, max(phic)) nHatf(i, j),
    // the maximum over every (non-empty) face.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    fv::surfaceScalarField nh(ctx, "nHatf", scalar(0));
    pairNHatf(i, j, nh);
    Array<scalar> phic(nf);
    scalar* pc = phic.data();
    const scalar* m = mphir.values().data();
    const scalar* ph = phi_->values().data();
    parallel_for(
        nf,
        VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? (absS(ph[f]) + absS(-m[f])) / v.m.magSf[f] : scalar(0); });
    const scalar mx = parallel::max(
        parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return v.active(f) != 0 ? pc[f] : scalar(0); }, scalar(0)));
    scalar* o = mphir.values().data();
    const scalar* n = nh.values().data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) return;
            const scalar phir = -o[f];
            o[f] = -(phir + minS(cAlpha * pc[f], mx) * n[f]);
        });
}

void TwoPhaseEulerSolver::pairCurvature(int i, int j, fv::volScalarField& K) const {
    // K = -div(nHatf).
    const fv::FvContext& ctx = *ctx_;
    fv::surfaceScalarField nf(ctx, "nHatf", scalar(0));
    pairNHatf(i, j, nf);
    const auto divN = fv::fvc::div(nf);
    const SP d = rd(divN);
    const SW k = wr(K);
    cellsAndFaces(ctx, VELA_LAMBDA(label c, bool b) { k(c, b) = -d(c, b); });
}

void TwoPhaseEulerSolver::pairNHatf(int i, int j, fv::surfaceScalarField& nf) const {
    // nHatf = nHatfv & Sf, nHatfv = gradAlphaf/(|gradAlphaf| + deltaN),
    // gradAlphaf = interpolate(alpha_j) interpolate(grad(alpha_i)) -
    // interpolate(alpha_i) interpolate(grad(alpha_j)).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
    const auto gi = fv::fvc::interpolate(fv::fvc::grad(ai, schemes_.grad("grad(" + ai.name() + ")")));
    const auto gj = fv::fvc::interpolate(fv::fvc::grad(aj, schemes_.grad("grad(" + aj.name() + ")")));
    const auto aif = fv::fvc::interpolate(ai);
    const auto ajf = fv::fvc::interpolate(aj);
    scalar* o = nf.values().data();
    const Vec3* gip = gi.values().data();
    const Vec3* gjp = gj.values().data();
    const scalar* aip = aif.values().data();
    const scalar* ajp = ajf.values().data();
    const scalar dN = deltaN_;
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = 0;
                return;
            }
            const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
            const Vec3 n = g / (magV(g) + dN);
            o[f] = dot(n, v.m.Sf[f]);
        });
}

bool TwoPhaseEulerSolver::surfaceTensionFlux(int i, Array<scalar>& out) const {
    // multiphaseSystem::surfaceTension: sum over the pairs (i, j) with an
    // interfaceCompression entry of interpolate(sigma K) (interpolate(alpha_j)
    // snGrad(alpha_i) - interpolate(alpha_i) snGrad(alpha_j)).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    bool any = false;
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    for (int j = 0; j < nPhases(); ++j) {
        if (j == i) continue;
        const MPair* pr = nullptr;
        for (const MPair& q : mpairs_)
            if ((q.a == i && q.b == j) || (q.a == j && q.b == i)) pr = &q;
        if (!pr || !pr->hasCAlpha || pr->sigma == 0) continue;
        if (!any) {
            zeroedArrayS(out, nf);
            any = true;
        }
        const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
        fv::volScalarField sK = calculated(ctx, "sigmaK");
        pairCurvature(i, j, sK);
        {
            const scalar sg = pr->sigma;
            const SW o = wr(sK);
            cellsAndFaces(ctx, VELA_LAMBDA(label c, bool b) { o(c, b) = sg * o(c, b); });
        }
        const auto Kf = fv::fvc::interpolate(sK);
        const auto aif = fv::fvc::interpolate(ai);
        const auto ajf = fv::fvc::interpolate(aj);
        const auto sni =
            fv::fvc::snGrad(ai, schemes_.snGrad("snGrad(" + ai.name() + ")"), schemes_.grad("grad(" + ai.name() + ")"));
        const auto snj =
            fv::fvc::snGrad(aj, schemes_.snGrad("snGrad(" + aj.name() + ")"), schemes_.grad("grad(" + aj.name() + ")"));
        scalar* o = out.data();
        const scalar* k = Kf.values().data();
        const scalar* ip = aif.values().data();
        const scalar* jp = ajf.values().data();
        const scalar* si = sni.values().data();
        const scalar* sj = snj.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) o[f] += k[f] * (jp[f] * si[f] - ip[f] * sj[f]);
            });
    }
    return any;
}

// ============================================================== pressure

void TwoPhaseEulerSolver::correctPressureMultiphaseN(const std::vector<PhaseTransfer>& pt, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const label* own = v.m.owner;
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    const int np = nPhases();
    const std::size_t nps = phases_.size();
    const bool mrf = !mrf_->empty();

    // alphaf_i = interpolate(alpha_i).
    std::vector<fv::surfaceScalarField> af;
    for (const Phase& ph : phases_) af.push_back(fv::fvc::interpolate(*ph.alpha));

    // rAU_i = 1/(A_i + byDt(max(residualAlpha - alpha, 0) rho)),
    // alpharAUf_i = interpolate(max(alpha, residualAlpha) rAU_i).
    std::vector<std::unique_ptr<fv::volScalarField>> rAU(nps);
    std::vector<std::unique_ptr<fv::surfaceScalarField>> alpharAUf(nps);
    for (int i = 0; i < np; ++i) {
        const Phase& ph = phases_[I(i)];
        rAU[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "rAU." + ph.name));
        const Array<scalar> A = UEqn_[I(i)]->A();
        const scalar* pa = A.data();
        const SP al = rd(*ph.alpha);
        const SP rho = rd(*ph.thermo->rhoField());
        const scalar ra = ph.residualAlpha;
        {
            const SW o = wr(*rAU[I(i)]);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar Ak = pa[b ? own[ni + k] : k];
                    o(k, b) = scalar(1) / (Ak + maxS(ra - al(k, b), scalar(0)) * rho(k, b) / dt);
                });
        }
        fv::volScalarField x = calculated(ctx, "alpharAU");
        {
            const SP rr = rd(*rAU[I(i)]);
            const SW ox = wr(x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { ox(k, b) = maxS(al(k, b), ra) * rr(k, b); });
        }
        alpharAUf[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(x));
    }

    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nCorr = pd ? pd->getOrDefault<label>("nCorrectors", 1) : 1;
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    // Explicit force fluxes (lift, wall lubrication), once before the loop.
    std::vector<std::unique_ptr<fv::surfaceScalarField>> phiF;
    multiphaseForceFluxes(rAU, phiF);

    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = corr == nCorr;
        for (int i = 0; i < np; ++i) continuityErrors(i);
        mixtureDensity();
        pRghFromP();
        // MRF.correctBoundaryFlux: the fixed boundary fluxes of each phase
        // from its velocity, relative to the rotating frames.
        if (nb > 0)
            for (Phase& ph : phases_) {
                Array<scalar> fb(nb);
                scalar* o = fb.data();
                const Vec3* ub = ph.U->boundary().data();
                parallel_for(nb, VELA_LAMBDA(label b) { o[b] = dot(v.m.Sf[ni + b], ub[b]); });
                if (mrf) mrf_->makeRelativeBoundary(fb);
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) pf[ni + b] = o[b];
                    });
            }
        if (!hasPRghOld_) {
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }

        // phigF_i = alpharAUf_i (ghSnGradRho - interpolate(rho_i - rho) (g & Sf)
        // - surfaceTension_i |Sf|) (laminar phases have no phase pressure).
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        std::vector<std::unique_ptr<fv::surfaceScalarField>> phig(nps);
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            fv::volScalarField dr = calculated(ctx, "rhoDiff");
            {
                const SP a = rd(*ph.thermo->rhoField());
                const SP m = rd(*rho_);
                const SW o = wr(dr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) - m(k, b); });
            }
            const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
            Array<scalar> st;
            const bool hasSt = surfaceTensionFlux(i, st);
            phig[I(i)] = std::make_unique<fv::surfaceScalarField>(ctx, "phigF." + ph.name, scalar(0));
            scalar* o = phig[I(i)]->values().data();
            const scalar* ar = alpharAUf[I(i)]->values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* d = drf.values().data();
            const scalar* sp = hasSt ? st.data() : nullptr;
            const scalar* pF = phiF[I(i)] ? phiF[I(i)]->values().data() : nullptr;
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    const scalar x = ghs - d[f] * dot(g, v.m.Sf[f]);
                    o[f] = ar[f] * (sp ? x - sp[f] * v.m.magSf[f] : x);
                    if (pF) o[f] += pF[f];
                });
        }

        // HbyA_i = rAU_i (H_i + byDt(max(residualAlpha - alpha, 0) rho) U_i.oldTime());
        // the faces of U's fixed conditions keep U's values.
        std::vector<std::unique_ptr<fv::volVectorField>> HbyA(nps);
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            HbyA[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HbyA." + ph.name));
            const Array<Vec3> H = UEqn_[I(i)]->H();
            const Vec3* hh = H.data();
            const SP al = rd(*ph.alpha);
            const SP rho = rd(*ph.thermo->rhoField());
            const SP r = rd(*rAU[I(i)]);
            const VP u0 = {ph.U->oldTime().data(), ph.U0B.data()};
            const scalar ra = ph.residualAlpha;
            fv::volVectorField& Hb = *HbyA[I(i)];
            Hb.boundary() = ph.U->boundary().clone();
            Array<Vec3> tb(nb);
            const VW o = {Hb.internal().data(), tb.data()};
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const Vec3 Hk = hh[b ? own[ni + k] : k];
                    o(k, b) = r(k, b) * (Hk + (maxS(ra - al(k, b), scalar(0)) * rho(k, b) / dt) * u0(k, b));
                });
            assignBoundaryLike(*ph.U, Hb.boundary().data(), tb);
        }

        // ddtCorrByA_i = -pos0(alphafBar_i - 0.99) (phi_i.oldTime() -
        // flux(U_i.oldTime())) interpolate(byDt(alpha0 rho0 rAU_i)), zero on
        // the boundary; alphafBar_i = interpolate(average(interpolate(alpha_i))).
        std::vector<Array<scalar>> bar(nps);
        for (int i = 0; i < np; ++i) {
            fv::volScalarField avg(ctx, "average(alphaf)", scalar(0), "zeroGradient");
            const scalar* a = af[I(i)].values().data();
            scalar* o = avg.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar sn = 0, sd = 0;
                    for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                        const label f = v.m.cellFaces[k];
                        if (f >= ni && v.boundaryActive[f - ni] == 0) continue;
                        sn += v.m.magSf[f] * a[f];
                        sd += v.m.magSf[f];
                    }
                    o[c] = sn / sd;
                });
            avg.correctBoundaryConditions();
            const fv::surfaceScalarField x = fv::fvc::interpolate(avg);
            bar[I(i)] = x.values().clone();
        }

        // phiHbyA_i = flux(HbyA_i) - phigF_i - ddtCorrByA_i; the correction
        // takes MRF.absolute(phi_i.oldTime()).
        std::vector<std::unique_ptr<fv::surfaceScalarField>> phiHbyAi(nps);
        for (int i = 0; i < np; ++i) {
            const Phase& ph = phases_[I(i)];
            phiHbyAi[I(i)] = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*HbyA[I(i)]));
            fv::volVectorField U0 = calculatedV(ctx, "U0");
            U0.internal() = ph.U->oldTime().clone();
            U0.boundary() = ph.U0B.clone();
            const fv::surfaceScalarField flU0 = fv::fvc::flux(U0);
            fv::volScalarField arrDt = calculated(ctx, "byDt(alphaRhorAU0)");
            {
                const SP a0 = rd(ph.alpha0, ph.alpha0B);
                const SP r0 = rd(ph.rho0, ph.rho0B);
                const SP r = rd(*rAU[I(i)]);
                const SW o = wr(arrDt);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a0(k, b) * r0(k, b) * r(k, b) / dt; });
            }
            const fv::surfaceScalarField wf = fv::fvc::interpolate(arrDt);
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* w = wf.values().data();
            Array<scalar> phi0a = ph.phi0.clone();
            if (mrf) mrf_->makeAbsolute(phi0a);
            const scalar* phi0 = phi0a.data();
            const scalar* fu0 = flU0.values().data();
            const scalar* pg = phig[I(i)]->values().data();
            const scalar* bi = bar[I(i)].data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const scalar coeff = f < ni && bi[f] - scalar(0.99) >= 0 ? scalar(1) : scalar(0);
                    const scalar ddtCorr = (-coeff * (phi0[f] - fu0[f])) * w[f];
                    o[f] = (o[f] - pg[f]) - ddtCorr;
                });
        }

        // Explicit drag (the momentum equations' K of each pair):
        // KdUByA_i = sum -rAU_i K U_o, phiKdPhi_i = sum -interpolate(rAU_i K)
        // MRF.absolute(phi_o); HbyA_i -= KdUByA_i, phiHbyA_i -= phiKdPhi_i.
        std::vector<Array<scalar>> phiAbs(nps);
        for (int i = 0; i < np; ++i) {
            phiAbs[I(i)] = phases_[I(i)].phi->values().clone();
            if (mrf) mrf_->makeAbsolute(phiAbs[I(i)]);
        }
        for (int i = 0; i < np; ++i) {
            const std::vector<std::pair<const fv::volScalarField*, int>>& drags = pt[I(i)].drags;
            if (drags.empty()) continue;
            fv::volVectorField kdU = calculatedV(ctx, "KdUByA");
            fv::surfaceScalarField kdPhi(ctx, "phiKdPhi", scalar(0));
            for (std::size_t q = 0; q < drags.size(); ++q) {
                const Phase& po = phases_[I(drags[q].second)];
                const bool first = q == 0;
                fv::volScalarField rk = calculated(ctx, "rAUKd");
                {
                    const SP r = rd(*rAU[I(i)]);
                    const SP k = rd(*drags[q].first);
                    const SW o = wr(rk);
                    cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = r(j, b) * k(j, b); });
                }
                {
                    const SP x = rd(rk);
                    const VP uo = rd(*po.U);
                    const VW o = wr(kdU);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label j, bool b) {
                            const Vec3 t = -(x(j, b) * uo(j, b));
                            o(j, b) = first ? t : o(j, b) + t;
                        });
                }
                const fv::surfaceScalarField rkf = fv::fvc::interpolate(rk);
                scalar* o = kdPhi.values().data();
                const scalar* x = rkf.values().data();
                const scalar* fo = phiAbs[I(drags[q].second)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const scalar t = v.active(f) != 0 ? -(x[f] * fo[f]) : scalar(0);
                        o[f] = first ? t : o[f] + t;
                    });
            }
            {
                const Array<scalar> upd = arithmeticFaces(*phases_[I(i)].U);
                const scalar* u = upd.data();
                const VP kd = rd(kdU);
                const VW o = wr(*HbyA[I(i)]);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label j, bool b) {
                        if (b && u[j] == 0) return;
                        o(j, b) = o(j, b) - kd(j, b);
                    });
            }
            scalar* o = phiHbyAi[I(i)]->values().data();
            const scalar* kp = kdPhi.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] - kp[f];
                });
        }

        // phiHbyA = sum alphaf_i phiHbyA_i (relative to the rotating frames);
        // rAUf = mag(sum alphaf_i alpharAUf_i).
        fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(0));
        for (int i = 0; i < np; ++i) {
            scalar* o = phiHbyA.values().data();
            scalar* orf = rAUf.values().data();
            const scalar* a = af[I(i)].values().data();
            const scalar* h = phiHbyAi[I(i)]->values().data();
            const scalar* r = alpharAUf[I(i)]->values().data();
            const bool first = i == 0;
            const bool last = i == np - 1;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        orf[f] = 0;
                        return;
                    }
                    o[f] = first ? a[f] * h[f] : o[f] + a[f] * h[f];
                    const scalar x = first ? a[f] * r[f] : orf[f] + a[f] * r[f];
                    orf[f] = last ? absS(x) : x;
                });
        }
        if (mrf) mrf_->makeRelative(phiHbyA);
        // fixedFluxPressure: snGrad = (phiHbyA - sum alphaf_i phi_i)/(|Sf| rAUf).
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
            if (!mp || mp->type() != "fixedFluxPressure" || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyA.values().data();
            const scalar* ra = rAUf.values().data();
            Array<scalar> phib(mp->size());
            scalar* pb = phib.data();
            for (int j = 0; j < np; ++j) {
                const scalar* a = af[I(j)].values().data();
                const scalar* fj = phases_[I(j)].phi->values().data();
                const bool first = j == 0;
                parallel_for(
                    mp->size(), VELA_LAMBDA(label k) {
                        const label f = s0 + k;
                        pb[k] = first ? a[f] * fj[f] : pb[k] + a[f] * fj[f];
                    });
            }
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - pb[k]) / (v.m.magSf[f] * ra[f]);
                });
        }

        // The compressibility parts (the conditions updated first, as the
        // matrix constructors of OpenFOAM do: prghPressure and
        // prghTotalPressure take their values).
        p.updateCoeffs();
        for (label i = 0; i < p.nPatches(); ++i) {
            auto* pp = dynamic_cast<fv::PrghPressurePatchField*>(&p.patchField(i));
            if (!pp || pp->size() == 0) continue;
            const scalar* rv = pp->refValue().data();
            scalar* pb = p.boundary().data() + pp->boundaryStart();
            parallel_for(pp->size(), VELA_LAMBDA(label k) { pb[k] = rv[k]; });
        }
        std::vector<Array<scalar>> dc(nps), sc(nps);
        for (int i = 0; i < np; ++i) phaseCompressibility(i, dc[I(i)], sc[I(i)]);
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();

        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            // pEqnIncomp = div(phiHbyA) - laplacian(rAUf, p_rgh); pEqn =
            // pEqnIncomp + pEqnComp_1 + pEqnComp_2 + ...
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
            M.negate();
            // (The compressibility parts only change the diagonal and the
            // source, so M's face fluxes stay those of pEqnIncomp.)
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * dv[c]; });
                for (int i = 0; i < np; ++i) {
                    const scalar* a = dc[I(i)].data();
                    const scalar* sa = sc[I(i)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            D[c] = D[c] + a[c];
                            S[c] = S[c] + sa[c];
                        });
                }
            }
            const bool finalInner = finalIter && finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + pEqnIncomp.flux(); mSfGradp = flux/rAUf.
            const auto fl = M.flux();
            fv::surfaceScalarField mSfGradp(ctx, "mSfGradp", scalar(0));
            {
                const scalar* a = phiHbyA.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAUf.values().data();
                scalar* out = phi_->values().data();
                scalar* m = mSfGradp.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0);
                        m[f] = v.active(f) != 0 ? b[f] / ra[f] : scalar(0);
                    });
            }
            for (int i = 0; i < np; ++i) {
                Phase& ph = phases_[I(i)];
                // phi_i = phiHbyA_i + alpharAUf_i mSfGradp (fixed faces keep theirs).
                {
                    const scalar* h = phiHbyAi[I(i)]->values().data();
                    const scalar* r = alpharAUf[I(i)]->values().data();
                    const scalar* m = mSfGradp.values().data();
                    const scalar* fx = ph.phiFixed.data();
                    scalar* o = ph.phi->values().data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) == 0) return;
                            if (f >= ni && fx[f - ni] != 0) return;
                            o[f] = h[f] + r[f] * m[f];
                        });
                }
                // divU_i = -(pEqnComp_i & p_rgh).
                ph.divU = Array<scalar>(nc);
                {
                    scalar* g = ph.divU.data();
                    const scalar* pr = p.internal().data();
                    const scalar* d = dc[I(i)].data();
                    const scalar* s = sc[I(i)].data();
                    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = -((-d[c] * pr[c] + s[c]) / (-v.m.V[c])); });
                }
            }
            // U_i = HbyA_i + reconstruct(alpharAUf_i mSfGradp - phigF_i).
            for (int i = 0; i < np; ++i) {
                Phase& ph = phases_[I(i)];
                fv::surfaceScalarField q(ctx, "alpharAUfmSfGradp-phigF", scalar(0));
                {
                    scalar* o = q.values().data();
                    const scalar* r = alpharAUf[I(i)]->values().data();
                    const scalar* m = mSfGradp.values().data();
                    const scalar* pg = phig[I(i)]->values().data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * m[f] - pg[f] : scalar(0); });
                }
                const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
                const VP h = rd(*HbyA[I(i)]);
                const VP rc = rd(rec);
                Array<Vec3> tb(nb);
                const VW o = {ph.U->internal().data(), tb.data()};
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h(k, b) + rc(k, b); });
                assignBoundary(*ph.U, tb);
            }
            for (Phase& ph : phases_) ph.U->correctBoundaryConditions();
            mixtureVelocity();
        }

        // p = max(p_rgh + rho gh, pMin); p_rgh = p - rho gh.
        {
            const scalar pMin = pMin_;
            const SP pr = rd(p);
            const SP r = rd(*rho_);
            const SP gh = rd(*gh_);
            Array<scalar> tb(nb);
            const SW o = {pStatic_->internal().data(), tb.data()};
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(pr(k, b) + r(k, b) * gh(k, b), pMin); });
            assignBoundary(*pStatic_, tb);
        }
        pRghFromP();
        // rho_i += psi_i (p_rgh - p_rgh_0)
        for (Phase& ph : phases_) {
            thermo::FluidThermo& th = *ph.thermo;
            Array<scalar> dcell(nc), db(nb);
            scalar* oc = dcell.data();
            scalar* ob = db.data();
            const scalar* psc = th.psi().internal().data();
            const scalar* psb = th.psi().boundary().data();
            const scalar* pi = p.internal().data();
            const scalar* pb = p.boundary().data();
            const scalar* qi = pRgh0.data();
            const scalar* qb = pRgh0B.data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
            th.correctRho(dcell, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
        }
        mixtureDensity();
        pRghFromP();
        p.correctBoundaryConditions();
    }
}

// ============================================================== Courant

void TwoPhaseEulerSolver::courantMultiphase(scalar& mean, scalar& co) const {
    // sumPhi = max(surfaceSum|phi|, surfaceSum|phi_i|) per cell;
    // Co = 0.5 max(sumPhi/V) deltaT, mean = 0.5 sum(sumPhi)/sum(V) deltaT.
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const label nc = v.m.nCells;
    Array<scalar> sp(nc);
    scalar* s = sp.data();
    // max_i surfaceSum|phi_i| first, then with the mixture's.
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        const scalar* p = phases_[i].phi->values().data();
        const bool first = i == 0;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar b = 0;
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    b += v.active(f) * absS(p[f]);
                }
                s[c] = first ? b : maxS(s[c], b);
            });
    }
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar a = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                a += v.active(f) * absS(phi[f]);
            }
            s[c] = maxS(a, s[c]);
        });
    const scalar mx = parallel::max(parallel_max<scalar>(
        nc, VELA_LAMBDA(label c) { return s[c] / v.m.V[c]; }, std::numeric_limits<scalar>::lowest()));
    scalar sums[2] = {parallel_sum<scalar>(
                          nc, VELA_LAMBDA(label c) { return s[c]; }),
                      parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    co = scalar(0.5) * mx * dt;
    mean = scalar(0.5) * (sums[0] / sums[1]) * dt;
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
}

}  // namespace vela::solvers

namespace vela::solvers {

void TwoPhaseEulerSolver::addForceFlux(const fv::volScalarField& rAU, const fv::volVectorField& F, bool minus,
                                       std::unique_ptr<fv::surfaceScalarField>& out) {
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    fv::volVectorField x = calculatedV(ctx, "rAUF");
    {
        const SP r = rd(rAU);
        const VP f = rd(F);
        const VW o = wr(x);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = r(k, b) * f(k, b); });
    }
    const fv::surfaceScalarField fl = fv::fvc::flux(x);
    const scalar* s = fl.values().data();
    if (!out) {
        out = std::make_unique<fv::surfaceScalarField>(ctx, "phiF", scalar(0));
        scalar* o = out->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = minus ? -s[f] : s[f]; });
    } else {
        scalar* o = out->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = minus ? o[f] - s[f] : o[f] + s[f]; });
    }
}

void TwoPhaseEulerSolver::multiphaseForceFluxes(const std::vector<std::unique_ptr<fv::volScalarField>>& rAU,
                                                std::vector<std::unique_ptr<fv::surfaceScalarField>>& phiF) {
    // MomentumTransferPhaseSystem::phiFs: for every lift pair, then every
    // wall-lubrication pair, the blended force F (x = F_(a in b) f1 -
    // F_(b in a) f2, zero where phase a's flux is fixed) adds flux(rAU_a F)
    // to phase a and -flux(rAU_b F) to phase b.
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    phiF.clear();
    phiF.resize(phases_.size());
    for (int model = 3; model <= 4; ++model) {
        for (const MPair& pr : mpairs_) {
            const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
            if (!ms[0].present && !ms[1].present) continue;
            fv::volScalarField f1 = calculated(ctx, "f1");
            fv::volScalarField f2 = calculated(ctx, "f2");
            pairBlending(model, pr, f1, f2);
            fv::volVectorField x = calculatedV(ctx, "F");
            {
                const VW o = wr(x);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = Vec3{}; });
            }
            for (int k = 0; k < 2; ++k) {
                if (!ms[k].present) continue;
                fv::volVectorField Fk = calculatedV(ctx, "Fk");
                const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
                pairForce(model, ms[k], d, c, pr.E0[k], pr.sigma, Fk);
                const VP Fm = rd(Fk);
                const SP w = rd(k == 0 ? f1 : f2);
                const VW o = wr(x);
                if (k == 0)
                    cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = o(kk, b) + Fm(kk, b) * w(kk, b); });
                else
                    cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = o(kk, b) - Fm(kk, b) * w(kk, b); });
            }
            // v1912 applies the force in its stored pair's orientation.
            const int w = model - 3;
            if (pr.forceSign[w] < 0) {
                const VW o = wr(x);
                cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = -o(kk, b); });
            }
            if (nb > 0) {
                const scalar* fx = phases_[static_cast<std::size_t>(pr.fixedPhase[w])].phiFixed.data();
                Vec3* xb = x.boundary().data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0) xb[b] = Vec3{};
                    });
            }
            addForceFlux(*rAU[static_cast<std::size_t>(pr.a)], x, false, phiF[static_cast<std::size_t>(pr.a)]);
            addForceFlux(*rAU[static_cast<std::size_t>(pr.b)], x, true, phiF[static_cast<std::size_t>(pr.b)]);
        }
    }
}

}  // namespace vela::solvers
