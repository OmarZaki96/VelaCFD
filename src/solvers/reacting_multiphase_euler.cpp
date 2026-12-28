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
//
// This file: the interfacial models and the Courant number; the phase
// fractions are in reacting_multiphase_alpha.cpp and the pressure
// corrector in reacting_multiphase_pressure.cpp (split so that each
// translation unit stays small for nvcc).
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

using namespace euler;  // NOLINT(google-build-using-namespace)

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
        if (phases_[static_cast<std::size_t>(d)].noDiameter)
            throw std::runtime_error(src + ": (" + p.first + " in " + p.second + "): phase " + p.first +
                                     " has diameterModel none and cannot be dispersed");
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
    // (mblending_[6] is the interface composition's massTransfer.)
    const char* modelNames[8] = {"drag",  "virtualMass",     "heatTransfer",
                                 "lift",  "wallLubrication", "turbulentDispersion",
                                 nullptr, "phaseTransfer"};
    for (int m = 0; m < 8; ++m) {
        if (!modelNames[m]) continue;
        const io::Dictionary* d = bd->findDict(modelNames[m]);
        if (!d) d = def;
        if (m >= 3 && !hasModels(modelNames[m])) continue;
        if (!d) throw std::runtime_error(src + ": blending: no " + modelNames[m] + " or default method");
        const std::string type = d->get<std::string>("type");
        MBlending b;
        if (type == "none") {
            b.none = true;
            b.continuous = phaseIndex(d->get<std::string>("continuousPhase"));
        } else if (type == "segregated") {
            // OpenFOAM Foundation's segregated method (no v1912 form): only
            // the segregated models, no dispersed ones.
            b.none = true;
            b.continuous = -1;
        } else if (type == "hyperbolic") {
            b.hyperbolic = true;
            b.scale = entryValue(*d, "transitionAlphaScale");
            for (const Phase& ph : phases_) b.full.push_back(entryValue(*d, "minContinuousAlpha." + ph.name));
        } else if (type == "linear") {
            for (const Phase& ph : phases_) {
                // OpenFOAM 13: `none` for a phase that is never continuous.
                const auto isNone = [&](const std::string& key) {
                    const io::Entry* e = d->findEntry(key);
                    return e && e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord() &&
                           e->stream()[0].text == "none";
                };
                const std::string kf = "minFullyContinuousAlpha." + ph.name;
                const std::string kp = "minPartlyContinuousAlpha." + ph.name;
                if (isNone(kf) || isNone(kp)) {
                    if (!(isNone(kf) && isNone(kp)))
                        throw std::runtime_error(src +
                                                 ": blending: both minimum fully and partly continuous alpha "
                                                 "must be supplied for phases that can become continuous (" +
                                                 ph.name + ")");
                    d->findEntry(kf)->markUsed();
                    d->findEntry(kp)->markUsed();
                    if (b.canCont.empty()) b.canCont.assign(phases_.size(), 1);
                    b.canCont[b.full.size()] = 0;
                    b.full.push_back(0);
                    b.part.push_back(0);
                    continue;
                }
                const scalar f = entryValue(*d, "minFullyContinuousAlpha." + ph.name);
                const scalar q = entryValue(*d, "minPartlyContinuousAlpha." + ph.name);
                if (f < q || (io::foundationDialect() && f <= q))
                    throw std::runtime_error(src + ": blending: the fully continuous volume fraction of " + ph.name +
                                             " is less than the partly continuous one");
                b.full.push_back(f);
                b.part.push_back(q);
            }
        } else {
            io::refuse("blendingMethod",
                       src + ": blending type " + type + " is not implemented (linear, hyperbolic, none, segregated)");
        }
        mblending_[m] = b;
    }

    const auto noSwarm = [&](const io::Dictionary& d) {
        if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
            const std::string t = s->get<std::string>("type");
            if (t != "none")
                io::refuse("swarmCorrection", src + ": swarm correction " + t + " is not implemented (none)");
        }
    };
    for (const PairEntry& p : pairTable(pp, "drag", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (p.kind == "disp") {
            const int c = phaseIndex(p.dict.get<std::string>("displacingPhase"));
            const std::string name =
                "(" + p.first + " and " + p.second + " displaced by " + phases_[static_cast<std::size_t>(c)].name + ")";
            if (type != "AttouFerschneider")
                io::refuse("dragModel",
                           src + ": drag model " + type + " for " + name + " is not implemented (AttouFerschneider)");
            MPair& pr = pairOf(phaseIndex(p.first), phaseIndex(p.second));
            pr.dispDrag.emplace_back(c, readDragModel(src, p.dict, name, phaseIndex(p.first)));
            continue;
        }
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
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->drag[k] = true;
        pr->dragM[k] = readDragModel(src, p.dict, "(" + p.first + " in " + p.second + ")", phaseIndex(p.first));
    }
    for (const PairEntry& p : pairTable(pp, "virtualMass", false)) {
        const std::string type = p.dict.get<std::string>("type");
        if (p.kind != "in" || (type != "constantCoefficient" && type != "Lamb"))
            io::refuse("virtualMassModel", src + ": virtual mass model " + type + " for (" + p.first + " " + p.kind +
                                               " " + p.second +
                                               ") is not implemented (constantCoefficient, Lamb for an ordered pair)");
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->vm[k] = true;
        pr->vmLamb[k] = type == "Lamb";
        if (type != "Lamb") pr->Cvm[k] = entryValue(p.dict, "Cvm");
    }
    // thermalPhaseChangeMultiphaseSystem: two-resistance heat transfer
    // (heatTransfer.<phase> tables, read with the saturation model below).
    if (thermalPhaseChange_)
        for (const Phase& ph : phases_)
            if (pp.findEntry("heatTransfer." + ph.name))
                for (const PairEntry& p : pairTable(pp, "heatTransfer." + ph.name, false)) {
                    MPair* pr = nullptr;
                    (void)side(p, pr);
                }
    for (const PairEntry& p : thermalPhaseChange_ ? std::vector<PairEntry>{} : pairTable(pp, "heatTransfer", false)) {
        // OpenFOAM 13 timeScaleFiltered: the inner heatTransferModel, limited.
        const bool filtered = io::foundationDialect() && p.dict.get<std::string>("type") == "timeScaleFiltered";
        const io::Dictionary* inner = filtered ? p.dict.findDict("heatTransferModel") : &p.dict;
        if (!inner) throw std::runtime_error(src + ": timeScaleFiltered heat transfer: heatTransferModel not found");
        const std::string type = inner->get<std::string>("type");
        // OpenFOAM 13's spherical uses the dispersed phase's kappa (type 3).
        const int ht = type == "RanzMarshall"                      ? 0
                       : type == "spherical"                       ? (io::foundationDialect() ? 3 : 1)
                       : type == "constantNu"                      ? 2
                       : type == "Gunn" && io::foundationDialect() ? 4
                                                                   : -1;
        if (p.kind != "in" || ht < 0)
            io::refuse("heatTransferModel", src + ": heat transfer model " + type + " for (" + p.first + " " + p.kind +
                                                " " + p.second +
                                                ") is not implemented (RanzMarshall, spherical, constantNu, Gunn "
                                                "(OpenFOAM 13/14) for an ordered pair)");
        MPair* pr = nullptr;
        const int k = side(p, pr);
        pr->ht[k] = true;
        pr->htType[k] = ht;
        if (ht == 2) pr->htNu[k] = entryValue(*inner, "Nu");
        if (filtered) pr->htMinRelax[k] = entryValue(p.dict, "minRelaxTime");
        // OpenFOAM 13 heatTransferModel: residualAlpha defaults to the sqrt
        // of the two phases' (timeScaleFiltered's own entry, passed to the
        // inner model); v1912: the dispersed phase's.
        const scalar raA = phases_[static_cast<std::size_t>(pr->a)].residualAlpha;
        const scalar raB = phases_[static_cast<std::size_t>(pr->b)].residualAlpha;
        pr->htResidualAlpha[k] = p.dict.findEntry("residualAlpha") ? entryValue(p.dict, "residualAlpha")
                                 : io::foundationDialect()
                                     ? std::sqrt(raA * raB)
                                     : phases_[static_cast<std::size_t>(k == 0 ? pr->a : pr->b)].residualAlpha;
    }
    // OpenFOAM 13 two-resistance heat transfer: heatTransfer.<phase> tables
    // translated from constant/heatTransfer's a_dispersedIn_b_inThe_<phase>
    // entries (OpenFOAM 13's spherical uses the dispersed phase's
    // conductivity; default residualAlpha sqrt of the phases').
    if (io::foundationDialect() && !thermalPhaseChange_)
        for (std::size_t s = 0; s < phases_.size(); ++s) {
            const std::string key = "heatTransfer." + phases_[s].name;
            if (!pp.findEntry(key)) continue;
            for (const PairEntry& p : pairTable(pp, key, false)) {
                const std::string type = p.dict.get<std::string>("type");
                const int ht = type == "RanzMarshall"   ? 0
                               : type == "spherical"    ? 3
                               : type == "constantNu"   ? 2
                               : type == "Gunn"         ? 4
                               : type == "nonSpherical" ? 5
                                                        : -1;
                if (p.kind != "in" || ht < 0)
                    io::refuse("heatTransferModel", src + ": " + key + ": heat transfer model " + type + " for (" +
                                                        p.first + " " + p.kind + " " + p.second +
                                                        ") is not implemented (RanzMarshall, spherical, constantNu, "
                                                        "Gunn, nonSpherical for a dispersed phase)");
                MPair* pr = nullptr;
                const int k = side(p, pr);
                const int si = static_cast<int>(s);
                if (si != pr->a && si != pr->b)
                    throw std::runtime_error(src + ": " + key + ": (" + p.first + " in " + p.second +
                                             ") is not an interface of phase " + phases_[s].name);
                MPair::SideHt& m = pr->htSide[si == pr->a ? 0 : 1][k];
                m.present = true;
                m.type = ht;
                if (ht == 2) m.Nu = entryValue(p.dict, "Nu");
                if (ht == 5) m.Nu = entryValue(p.dict, "factor");
                m.residualAlpha = p.dict.findEntry("residualAlpha")
                                      ? entryValue(p.dict, "residualAlpha")
                                      : std::sqrt(phases_[static_cast<std::size_t>(pr->a)].residualAlpha *
                                                  phases_[static_cast<std::size_t>(pr->b)].residualAlpha);
                pr->htSided = true;
            }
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
    // Aspect ratio models of the ordered pairs (Tomiyama lift and drag).
    if (pp.findEntry("aspectRatio"))
        for (const PairEntry& p : pairTable(pp, "aspectRatio", false)) {
            if (p.kind != "in")
                io::refuse("aspectRatioModel", src + ": aspect ratio model for (" + p.first + " " + p.kind + " " +
                                                   p.second + ") is not implemented (ordered pairs only)");
            MPair* pr = nullptr;
            const int k = side(p, pr);
            pr->aspect[k] = readAspectModel(src, p.dict, "(" + p.first + " in " + p.second + ")");
        }
    // Lift: constantCoefficient, Tomiyama, LegendreMagnaudet, Moraga,
    // wallDamped; wall lubrication: Antal, Frank, Tomiyama.
    std::vector<std::string> liftTypes = {"constantCoefficient", "Tomiyama", "LegendreMagnaudet", "Moraga",
                                          "wallDamped"};
    // OpenFOAM 13 also has SaffmanMei.
    if (io::foundationDialect()) liftTypes.push_back("SaffmanMei");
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
        std::vector<std::string> htNames;
        if (thermalPhaseChange_)
            for (const Phase& ph : phases_) htNames.push_back(ph.name);
        const euler::PairOrientation po = euler::reactingPairOrientation(pp, htNames);
        for (MPair& pr : mpairs_) {
            const std::string& na = phases_[static_cast<std::size_t>(pr.a)].name;
            const std::string& nb = phases_[static_cast<std::size_t>(pr.b)].name;
            const std::string k = euler::PairOrientation::key(na, nb);
            const auto st = po.stored.find(k);
            pr.tdStored = st != po.stored.end() && st->second != na ? pr.b : pr.a;
            pr.tdFixed = pr.a;
            if (const auto tb = po.blended.find("turbulentDispersion"); tb != po.blended.end()) {
                const auto bl = tb->second.find(k);
                if (bl != tb->second.end()) pr.tdFixed = bl->second == na ? pr.a : pr.b;
            }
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
                pr.aspect[k].type < 0)
                throw std::runtime_error(src + ": Tomiyama lift: no aspect ratio model for (" +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.a : pr.b)].name + " in " +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.b : pr.a)].name + ")");
    for (const MPair& pr : mpairs_)
        for (int k = 0; k < 2; ++k)
            if (pr.drag[k] && pr.dragM[k].type == 9 && pr.aspect[k].type < 0)
                throw std::runtime_error(src + ": TomiyamaAnalytic drag: no aspect ratio model for (" +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.a : pr.b)].name + " in " +
                                         phases_[static_cast<std::size_t>(k == 0 ? pr.b : pr.a)].name + ")");
    // Turbulent dispersion: constantCoefficient, LopezDeBertodano (Ctd),
    // Burns (sigma, residualAlpha), Gosman (sigma); Burns and Gosman use the
    // drag of the same ordered pair.
    if (pp.findEntry("turbulentDispersion")) {
        const std::vector<std::string> types = {"constantCoefficient", "LopezDeBertodano", "Burns", "Gosman"};
        for (const PairEntry& p : pairTable(pp, "turbulentDispersion", false)) {
            const std::string type = p.dict.get<std::string>("type");
            if (type == "none") continue;
            int t = -1;
            for (std::size_t j = 0; j < types.size(); ++j)
                if (types[j] == type) t = static_cast<int>(j);
            if (p.kind != "in" || t < 0)
                io::refuse("turbulentDispersionModel",
                           src + ": turbulent dispersion model " + type + " for (" + p.first + " " + p.kind + " " +
                               p.second +
                               ") is not implemented (constantCoefficient, LopezDeBertodano, Burns, Gosman for an "
                               "ordered pair)");
            MPair* pr = nullptr;
            const int k = side(p, pr);
            ForceModel& m = pr->td[k];
            m.present = true;
            m.type = t;
            if (t <= 1) {
                m.c1 = entryValue(p.dict, "Ctd");
            } else {
                m.c1 = entryValue(p.dict, "sigma");
                if (t == 2)
                    m.c2 = p.dict.findEntry("residualAlpha")
                               ? entryValue(p.dict, "residualAlpha")
                               : phases_[static_cast<std::size_t>(phaseIndex(p.first))].residualAlpha;
                if (!pr->drag[k])
                    throw std::runtime_error(src + ": " + type + " turbulent dispersion needs a drag model for (" +
                                             p.first + " in " + p.second + ")");
            }
        }
    }
    if (thermalPhaseChange_) {
        readThermalPhaseChange(pp, src);
        // interfaceComposition is not read by thermal phase change systems.
        if (interfaceComposition_)
            readInterfaceComposition(pp, src);
        else
            (void)pp.findEntry("interfaceComposition");
    }
    // OpenFOAM 13 refuses linear and hyperbolic blending that gives
    // negative coefficients on any interface it blends.
    if (io::foundationDialect())
        for (int m = 0; m < 8; ++m) {
            if (m == 6) continue;
            const MBlending& bl = mblending_[static_cast<std::size_t>(m)];
            if (bl.none || bl.full.empty()) continue;
            for (const MPair& pr : mpairs_) {
                const std::size_t i = static_cast<std::size_t>(pr.a), j = static_cast<std::size_t>(pr.b);
                if (!bl.canBeContinuous(pr.a) || !bl.canBeContinuous(pr.b)) continue;
                const scalar lim = scalar(1) - static_cast<scalar>(std::sqrt(1e-15));
                const bool bad = bl.hyperbolic ? bl.full[i] + bl.full[j] < lim
                                               : bl.full[i] + bl.part[j] < lim || bl.full[j] + bl.part[i] < lim;
                if (bad)
                    throw std::runtime_error(src + ": " + (bl.hyperbolic ? "hyperbolic" : "linear") +
                                             " blending for interface " + phases_[i].name + "_" + phases_[j].name +
                                             " creates negative coefficients for sub-modelled values (" +
                                             (bl.hyperbolic
                                                  ? "the minimum continuous alphas must sum to one or more"
                                                  : "each fully continuous alpha must be at least one minus the partly "
                                                    "continuous alpha of the other phase") +
                                             ")");
            }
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
    const SP aa = rd(*phases_[a].alpha);
    const SP ab = rd(*phases_[bi].alpha);
    if (bl.hyperbolic) {
        // f = (1 + tanh((4/s)(alpha - minContinuousAlpha)))/2: f1 of b, f2 of a.
        const scalar c = scalar(4) / bl.scale, ma = bl.full[a], mb = bl.full[bi];
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = (scalar(1) + std::tanh(c * (ab(k, b) - mb))) / scalar(2);
                o2(k, b) = (scalar(1) + std::tanh(c * (aa(k, b) - ma))) / scalar(2);
            });
        return;
    }
    const scalar fa = bl.full[a], qa = bl.part[a], fb = bl.full[bi], qb = bl.part[bi];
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
    if (d12) dragOrCdRe(pr.a, pr.b, pr.dragM[0], pr.aspect[0], pr.sigma, K12, 0);
    if (d21) dragOrCdRe(pr.b, pr.a, pr.dragM[1], pr.aspect[1], pr.sigma, K21, 0);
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
    fv::volScalarField C12 = calculated(ctx, "Cvm12");
    fv::volScalarField C21 = calculated(ctx, "Cvm21");
    if (v12) virtualMassCvm(pr.vmLamb[0], pr.Cvm[0], pr.a, pr.b, pr.aspect[0], pr.sigma, C12);
    if (v21) virtualMassCvm(pr.vmLamb[1], pr.Cvm[1], pr.b, pr.a, pr.aspect[1], pr.sigma, C21);
    const scalar* c12 = C12.internal().data();
    const scalar* c21 = C21.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (v12) x += a1[c] * (c12[c] * r2[c]) * F1[c];
            if (v21) x += a2[c] * (c21[c] * r1[c]) * F2[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::pairHeatTransfer(const MPair& pr, Array<scalar>& Kh) const {
    // The heat transfer model of each ordered side (Pr from Cpv), blended f1
    // and f2.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(2, pr, f1, f2);
    std::array<Array<scalar>, 2> K;
    for (int k = 0; k < 2; ++k) {
        if (!pr.ht[k]) continue;
        const int disp = k == 0 ? pr.a : pr.b, cont = k == 0 ? pr.b : pr.a;
        Array<scalar>& out = K[static_cast<std::size_t>(k)];
        out = Array<scalar>(nc);
        heatTransferK(pr.htType[k], pr.htNu[k], disp, cont, pr.htResidualAlpha[k], true, out.data(), pr.htMinRelax[k]);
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
    cnVmUses_.clear();
    if (cn_) cnVmUses_.resize(static_cast<std::size_t>(np));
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
                if (cn_) cnVmUses_[static_cast<std::size_t>(i)].push_back(Vm.clone());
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
    // PopulationBalancePhaseSystem::solve(): the size groups after the
    // phase fractions.
    solvePopulationBalance(final);
    correctDiameters();
    if (!mrf_->empty())
        for (Phase& ph : phases_)
            if (!ph.stationary) mrf_->correctBoundaryVelocity(*ph.U);
    for (int i = 0; i < np; ++i) continuityErrors(i);
    // PhaseTransferPhaseSystem::correct(): the phase transfer rates.
    correctPhaseTransfer();
    // YEqns.H: the multi-component phases' species.
    solveSpecies(final);
    log_ << "Constructing momentum equations\n";
    for (Phase& ph : phases_) ph.U->updateCoeffs();
    lazyFirstKinematics();
    std::vector<PhaseTransfer> pt;
    std::vector<std::unique_ptr<fv::volScalarField>> pairK;
    multiphaseTransfer(pt, pairK);
    for (int i = 0; i < np; ++i) {
        // Stationary phases have no momentum equation.
        if (phases_[static_cast<std::size_t>(i)].stationary) continue;
        PhaseTransfer& t = pt[static_cast<std::size_t>(i)];
        assembleMomentum(i, t.Kd->internal(), t.Vm, final, &t.VmDDtUOther, mrf_->empty() ? nullptr : &t.VmMrfOther);
    }
    profileMark("momentum");
    const label nE = std::max<label>(1, d->getOrDefault<label>("nEnergyCorrectors", 1));
    for (label e = 0; e < nE; ++e) {
        solveEnergy(final);
        // fluid.correct() at the end of EEqns.H: the diameters again.
        correctLinearTsubDiameters();
        for (int i = 0; i < np; ++i) continuityErrors(i);
        correctPhaseTransfer();
    }
    correctPressureMultiphaseN(pt, final);
    // DUDt (no MRF term in reactingEulerFoam) and K.
    for (int i = 0; i < np; ++i) substantiveDerivative(i, false);
    for (int i = 0; i < np; ++i) updateKineticEnergy(i);
    updateDpdt();
    // if (pimple.turbCorr()) fluid.correctTurbulence();
    if (final) correctPhaseTurbulence(final);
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

bool TwoPhaseEulerSolver::pairBlendedForce(int model, const MPair& pr, fv::volVectorField& x) {
    // The blended lift (model 3) or wall lubrication (4) force of a pair as
    // v1912 applies it to phase a: F_(a in b) f1 - F_(b in a) f2 in the
    // stored pair's orientation, zero where the blended model's first phase
    // has a fixed flux. False when the pair has no such model.
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
    if (!ms[0].present && !ms[1].present) return false;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(model, pr, f1, f2);
    {
        const VW o = wr(x);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = Vec3{}; });
    }
    for (int k = 0; k < 2; ++k) {
        if (!ms[k].present) continue;
        fv::volVectorField Fk = calculatedV(ctx, "Fk");
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        pairForce(model, ms[k], d, c, pr.aspect[k], pr.sigma, Fk);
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
    return true;
}

void TwoPhaseEulerSolver::multiphaseForceFluxes(const std::vector<std::unique_ptr<fv::volScalarField>>& rAU,
                                                std::vector<std::unique_ptr<fv::surfaceScalarField>>& phiF) {
    // MomentumTransferPhaseSystem::phiFs: for every lift pair, then every
    // wall-lubrication pair, the blended force F (x = F_(a in b) f1 -
    // F_(b in a) f2, zero where phase a's flux is fixed) adds flux(rAU_a F)
    // to phase a and -flux(rAU_b F) to phase b.
    const fv::FvContext& ctx = *ctx_;
    phiF.clear();
    phiF.resize(phases_.size());
    for (int model = 3; model <= 4; ++model) {
        for (const MPair& pr : mpairs_) {
            fv::volVectorField x = calculatedV(ctx, "F");
            if (!pairBlendedForce(model, pr, x)) continue;
            addForceFlux(*rAU[static_cast<std::size_t>(pr.a)], x, false, phiF[static_cast<std::size_t>(pr.a)]);
            addForceFlux(*rAU[static_cast<std::size_t>(pr.b)], x, true, phiF[static_cast<std::size_t>(pr.b)]);
        }
    }
    // Turbulent dispersion: with s1 the stored pair's first phase and s2
    // the other, phiF_s1 += interpolate(rAU_s1 D) snGrad(alpha_s1)|Sf| and
    // phiF_s2 -= interpolate(rAU_s2 D) snGrad(alpha_s1)|Sf|.
    const label nf = ctx.nFaces();
    const fv::FvView v = ctx.view();
    for (const MPair& pr : mpairs_) {
        if (!pr.td[0].present && !pr.td[1].present) continue;
        fv::volScalarField D = calculated(ctx, "D");
        pairTurbulentDispersion(pr, D);
        const int s1 = pr.tdStored, s2 = s1 == pr.a ? pr.b : pr.a;
        const fv::volScalarField& a1 = *phases_[static_cast<std::size_t>(s1)].alpha;
        const fv::surfaceScalarField sn =
            fv::fvc::snGrad(a1, schemes_.snGrad("snGrad(" + a1.name() + ")"), schemes_.grad("grad(" + a1.name() + ")"));
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? s1 : s2;
            fv::volScalarField x = calculated(ctx, "rAUD");
            {
                const SP r = rd(*rAU[static_cast<std::size_t>(i)]);
                const SP dd = rd(D);
                const SW o = wr(x);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = r(k, b) * dd(k, b); });
            }
            const fv::surfaceScalarField Df = fv::fvc::interpolate(x);
            const scalar* df = Df.values().data();
            const scalar* g = sn.values().data();
            std::unique_ptr<fv::surfaceScalarField>& out = phiF[static_cast<std::size_t>(i)];
            const bool first = !out;
            if (first) out = std::make_unique<fv::surfaceScalarField>(ctx, "phiF", scalar(0));
            scalar* o = out->values().data();
            if (side == 0) {
                if (first)
                    parallel_for(
                        nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? df[f] * (g[f] * v.m.magSf[f]) : o[f]; });
                else
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) != 0) o[f] = o[f] + df[f] * (g[f] * v.m.magSf[f]);
                        });
            } else {
                if (first)
                    parallel_for(
                        nf,
                        VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -(df[f] * (g[f] * v.m.magSf[f])) : o[f]; });
                else
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) != 0) o[f] = o[f] + -(df[f] * (g[f] * v.m.magSf[f]));
                        });
            }
        }
    }
}

void TwoPhaseEulerSolver::pairTurbulentDispersion(const MPair& pr, fv::volScalarField& D, int only) const {
    // BlendedInterfacialModel::D: D_(a in b) f1 + D_(b in a) f2, zero on the
    // boundary faces where the blended model's first phase has a fixed
    // flux. With d dispersed and c continuous:
    //   constantCoefficient  Ctd alpha_d rho_c k_c
    //   LopezDeBertodano     Ctd rho_c k_c
    //   Burns                0.75 CdRe nu_c nut_c/(sigma d^2) rho_c alpha_d
    //                        (1/max(alpha_d, ra) + 1/max(alpha_c, ra))
    //   Gosman               0.75 CdRe alpha_d nu_c nut_c/(sigma d^2) rho_c
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    {
        const SW o = wr(D);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    pairBlending(5, pr, f1, f2);
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = pr.td[k];
        if (!m.present || (only >= 0 && k != only)) continue;
        const int di = k == 0 ? pr.a : pr.b, ci = k == 0 ? pr.b : pr.a;
        const Phase& pd = phases_[static_cast<std::size_t>(di)];
        const Phase& pc = phases_[static_cast<std::size_t>(ci)];
        const fv::volScalarField* kc = pc.turbulence ? pc.turbulence->findField("k") : nullptr;
        const fv::volScalarField* nutc = pc.turbulence ? pc.turbulence->findField("nut") : nullptr;
        if (m.type <= 1 && !kc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no k");
        if (m.type >= 2 && !nutc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no nut");
        fv::volScalarField cd = calculated(ctx, "CdRe");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField d = calculated(ctx, "d");
        if (m.type >= 2) {
            dragOrCdRe(di, ci, pr.dragM[k], pr.aspect[k], pr.sigma, cd, 1);
            phaseNu(ci, nuc);
            phaseDiameter(di, d);
        }
        const SP ad = rd(*pd.alpha);
        const SP ac = rd(*pc.alpha);
        const SP rc = rd(*pc.thermo->rhoField());
        const SP kk = kc ? rd(*kc) : rc;
        const SP nt = nutc ? rd(*nutc) : rc;
        const SP cdre = rd(cd);
        const SP nu = rd(nuc);
        const SP dd = rd(d);
        const SP w = rd(k == 0 ? f1 : f2);
        const int type = m.type;
        const scalar c1 = m.c1, c2 = m.c2;
        const SW o = wr(D);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label j, bool b) {
                scalar x;
                if (type == 0) {
                    x = c1 * ad(j, b) * rc(j, b) * kk(j, b);
                } else if (type == 1) {
                    x = c1 * rc(j, b) * kk(j, b);
                } else if (type == 2) {
                    x = scalar(0.75) * cdre(j, b) * nu(j, b) * nt(j, b) / (c1 * sqrS(dd(j, b))) * rc(j, b) * ad(j, b) *
                        (scalar(1.0) / maxS(ad(j, b), c2) + scalar(1.0) / maxS(ac(j, b), c2));
                } else {
                    x = scalar(0.75) * cdre(j, b) * ad(j, b) * nu(j, b) * nt(j, b) / (c1 * sqrS(dd(j, b))) * rc(j, b);
                }
                o(j, b) = o(j, b) + x * w(j, b);
            });
    }
    if (nb > 0) {
        const scalar* fx = phases_[static_cast<std::size_t>(pr.tdFixed)].phiFixed.data();
        scalar* db = D.boundary().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fx[b] != 0) db[b] = 0;
            });
    }
}

}  // namespace vela::solvers
