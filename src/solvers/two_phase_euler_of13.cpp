// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// OpenFOAM 13's multiphaseEuler module for the Foundation cases whose models
// it covers (TwoPhaseEulerSolver::of13Supported): one outer corrector of
// prePredictor (phaseSystem::solve, the diameters and the continuity
// errors), momentumPredictor (the phase momentum matrices without the
// interfacial terms), thermophysicalPredictor (the energy equations with the
// interfacial heat transfer) and cellPressureCorrector, where the drag and
// virtual mass couple the phases implicitly through the per-cell and
// per-face inverse of the phase momentum system (invADVs), with the
// optional drag and virtual-mass ddt corrections.
//
// The forms (written here from the module's documented algorithm) are
// summarised in /mnt/project-files/wip/of13-euler/notes.md of the project.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela {
namespace {
// The gradient a div scheme uses: its own named one (linearUpwind <grad>),
// else grad(<field>).
fv::GradScheme of13DivGrad(const fv::FvSchemes& sc, const fv::DivScheme& ds, const std::string& field) {
    return sc.grad(ds.interp.gradName.empty() ? "grad(" + field + ")" : ds.interp.gradName);
}
}  // namespace
}  // namespace vela

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

constexpr int kOf13MaxPhases = 6;
// The corrections and fixed-face flags of each phase, captured by value in
// MULES::limitSumCorr's device lambda (a type local to a function cannot be
// captured by a CUDA extended lambda).
struct Of13CorrPtrs {
    scalar* c[kOf13MaxPhases];
    const scalar* f[kOf13MaxPhases];
};
// OpenFOAM 13's small (machine epsilon), vSmall (the smallest normal
// number) and rootVSmall, for either precision (v1912's are 1e-15, 1e-300).
constexpr scalar kOf13VSmall = std::numeric_limits<scalar>::min();
constexpr scalar kOf13RootVSmall = std::is_same_v<scalar, float> ? scalar(1.0842022e-19) : scalar(1.4916681462400413e-154);
constexpr scalar kOf13Small = std::numeric_limits<scalar>::epsilon();

// The n x n matrices M_ij (pointers to n*n arrays, row-major), inverted in
// place at every index k with OpenFOAM's LUDecompose (Crout with implicit
// row scaling and partial pivoting) and LUBacksubstitute of the unit
// columns.
struct Of13Mats {
    int n = 0;
    scalar* m[kOf13MaxPhases * kOf13MaxPhases] = {};
};

VELA_HD inline void of13InvertOne(int n, scalar (&a)[kOf13MaxPhases][kOf13MaxPhases],
                                  scalar (&inv)[kOf13MaxPhases][kOf13MaxPhases]) {
    scalar vv[kOf13MaxPhases];
    int piv[kOf13MaxPhases];
    for (int i = 0; i < n; ++i) {
        scalar largest = 0;
        for (int j = 0; j < n; ++j) {
            const scalar t = a[i][j] < 0 ? -a[i][j] : a[i][j];
            if (t > largest) largest = t;
        }
        vv[i] = scalar(1.0) / largest;
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < j; ++i) {
            scalar sum = a[i][j];
            for (int k = 0; k < i; ++k) sum -= a[i][k] * a[k][j];
            a[i][j] = sum;
        }
        int iMax = 0;
        scalar largest = 0;
        for (int i = j; i < n; ++i) {
            scalar sum = a[i][j];
            for (int k = 0; k < j; ++k) sum -= a[i][k] * a[k][j];
            a[i][j] = sum;
            const scalar t = vv[i] * (sum < 0 ? -sum : sum);
            if (t >= largest) {
                largest = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (int k = 0; k < n; ++k) {
                const scalar t = a[j][k];
                a[j][k] = a[iMax][k];
                a[iMax][k] = t;
            }
            vv[iMax] = vv[j];
        }
        if (a[j][j] == 0) a[j][j] = kOf13Small;
        if (j != n - 1) {
            const scalar rDiag = scalar(1.0) / a[j][j];
            for (int i = j + 1; i < n; ++i) a[i][j] *= rDiag;
        }
    }
    for (int col = 0; col < n; ++col) {
        scalar s[kOf13MaxPhases];
        for (int i = 0; i < n; ++i) s[i] = i == col ? scalar(1) : scalar(0);
        int ii = 0;
        for (int i = 0; i < n; ++i) {
            const int ip = piv[i];
            scalar sum = s[ip];
            s[ip] = s[i];
            if (ii != 0) {
                for (int j = ii - 1; j < i; ++j) sum -= a[i][j] * s[j];
            } else if (sum != 0) {
                ii = i + 1;
            }
            s[i] = sum;
        }
        for (int i = n - 1; i >= 0; --i) {
            scalar sum = s[i];
            for (int j = i + 1; j < n; ++j) sum -= a[i][j] * s[j];
            s[i] = sum / a[i][i];
        }
        for (int i = 0; i < n; ++i) inv[i][col] = s[i];
    }
}

void of13Invert(label count, const Of13Mats& M) {
    parallel_for(
        count, VELA_LAMBDA(label k) {
            const int n = M.n;
            scalar a[kOf13MaxPhases][kOf13MaxPhases];
            scalar inv[kOf13MaxPhases][kOf13MaxPhases];
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) a[i][j] = M.m[i * n + j][k];
            of13InvertOne(n, a, inv);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) M.m[i * n + j][k] = inv[i][j];
        });
}

// A phase-fraction patch whose value MULES::limitSumCorr treats as fixed
// (fvPatchField::assignable() false).
bool of13AlphaFixed(const fv::PatchField<scalar>& pf) { return pf.fixesValue() && !pf.assignable(); }


// VELA_OF13_DEBUG: sum |x| of a field part (cells or internal faces), to
// compare the pressure corrector stage by stage with an instrumented OpenFOAM.
bool of13Debug() {
    static const bool on = std::getenv("VELA_OF13_DEBUG") != nullptr;
    return on;
}
template <class T>
void of13Dbg(std::ostream& log, const std::string& name, const T* x, label n) {
    if (!of13Debug()) return;
    Array<T> a(n);
    T* o = a.data();
    if (n > 0) parallel_for(n, VELA_LAMBDA(label k) { o[k] = x[k]; });
    const std::vector<T> h = a.toHost();
    long double s = 0;
    for (const T& y : h) {
        if constexpr (std::is_same_v<T, Vec3>)
            s += std::sqrt(static_cast<long double>(dot(y, y)));
        else
            s += std::fabs(static_cast<long double>(y));
    }
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", static_cast<double>(s));
    log << "DBG " << name << " " << buf << "\n";
}

}  // namespace

// ============================================================== selection

void TwoPhaseEulerSolver::of13ReadTurbulenceStabilisation() {
    for (const auto& [name, aInv] : io::foundationFvOptions(case_.dir(), case_.region()).phaseTurbulenceStabilisation) {
        bool found = false;
        for (Phase& ph : phases_)
            if (ph.name == name) {
                ph.of13AlphaInversion = static_cast<scalar>(aInv);
                found = true;
            }
        if (!found)
            io::refuse("phaseTurbulenceStabilisation", "fvModels phaseTurbulenceStabilisation: no phase " + name);
    }
}

void TwoPhaseEulerSolver::of13TurbulenceStabilisation(int i, fv::fvScalarMatrix& eqn) const {
    // phaseTurbulenceStabilisation::addAlphaRhoSup for k, epsilon and omega
    // of the phase: rate_j = alpha_j min(epsilon_j/k_j, 1/deltaT) over the
    // other moving phases, c = max(alphaInversion - alpha, 0) rho;
    // eqn += c sum(rate_j psi_j) - fvm::Sp(c sum(rate_j), psi).
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (ph.of13AlphaInversion < 0) return;
    const std::string& n = eqn.psi().name();
    int kind = -1;
    if (n == "k." + ph.name) kind = 0;
    else if (n == "epsilon." + ph.name) kind = 1;
    else if (n == "omega." + ph.name) kind = 2;
    if (kind < 0) return;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Array<scalar> rate, psiRate;
    zeroedArrayS(rate, nc);
    zeroedArrayS(psiRate, nc);
    const scalar rdt = static_cast<scalar>(1.0 / time_->deltaT());
    const scalar* ai = ph.alpha->internal().data();
    for (int j = 0; j < nPhases(); ++j) {
        if (j == i) continue;
        const Phase& po = phases_[static_cast<std::size_t>(j)];
        if (po.stationary) continue;
        // OpenFOAM 13 tests `movingPhases[phasei] != phase_`, which compares
        // the two phases' fraction values (UList::operator!=), not the
        // phases: another phase whose cell fractions all equal this one's is
        // skipped.
        {
            const scalar* aj = po.alpha->internal().data();
            const label nDiff = parallel_sum<label>(nc, VELA_LAMBDA(label c) { return ai[c] != aj[c] ? 1 : 0; });
            if (nDiff == 0) continue;
        }
        const models::IncompressibleMomentumTransport* t = po.turbulence.get();
        const fv::volScalarField* k = t ? t->findField("k") : nullptr;
        const auto* sst = dynamic_cast<const models::KOmegaSST*>(t);
        const fv::volScalarField* eps = t ? t->findField("epsilon") : nullptr;
        if (!k || (!sst && !eps) || (kind == 2 && !sst))
            io::refuse("phaseTurbulenceStabilisation",
                       "phaseTurbulenceStabilisation of " + ph.name + " with the momentum transport model of " +
                           po.name + " (kOmegaSST-based models, or kEpsilon-based ones for k and epsilon)");
        const scalar* a = po.alpha->internal().data();
        const scalar* kk = k->internal().data();
        const scalar* om = sst ? sst->omega().internal().data() : nullptr;
        const scalar* ep = eps ? eps->internal().data() : nullptr;
        const scalar bs = sst ? sst->betaStar() : scalar(0);
        scalar* r = rate.data();
        scalar* pr = psiRate.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                // kOmegaSST::epsilon() = betaStar k omega.
                const scalar e = om ? bs * kk[c] * om[c] : ep[c];
                const scalar x = a[c] * minS(e / kk[c], rdt);
                const scalar psi = kind == 0 ? kk[c] : kind == 1 ? e : om[c];
                r[c] += x;
                pr[c] += x * psi;
            });
    }
    const scalar* a = ph.alpha->internal().data();
    const scalar* rho = ph.thermo->rhoField()->internal().data();
    const scalar aInv = ph.of13AlphaInversion;
    scalar* r = rate.data();
    scalar* pr = psiRate.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar co = maxS(aInv - a[c], scalar(0)) * rho[c];
            pr[c] = co * pr[c];
            r[c] = co * r[c];
        });
    eqn.addSource(psiRate, 1);
    eqn.addSp(rate);
}

bool TwoPhaseEulerSolver::of13TurbulenceSupported(const Phase& ph) const {
    // RAS models whose OpenFOAM 13 form has been checked on this path.
    if (!ph.turbProps) return false;
    const std::string& m = ph.turbProps->model;
    if (ph.turbProps->simulationType == "LES") {
        // kEqn, and the two-phase continuousGasKEqn and NicenoKEqn (with
        // the other phase's dispersed drag).
        if (m == "kEqn") return true;
        int k = 0;
        const MPair* pr = phases_.size() == 2 ? of13MixturePair(k) : nullptr;
        if (!pr) return false;
        if (m == "continuousGasKEqn") return true;
        return m == "NicenoKEqn" && pr->drag[&ph == &phases_[1] ? k : 1 - k];
    }
    if (ph.turbProps->simulationType != "RAS") return false;
    if (m == "mixtureKEpsilon") {
        // Two phases, the gas first, with the (gas in liquid) drag and
        // constant virtual mass.
        int k = 0;
        const MPair* pr = phases_.size() == 2 && mixture_.on ? of13MixturePair(k) : nullptr;
        return pr && pr->drag[k] && pr->vm[k] && !pr->vmLamb[k] && !pr->dragM[k].swarm;
    }
    // LaheyKEpsilon (with the other phase's dispersed drag) and
    // continuousGasKEpsilon (with this phase's constant dispersed virtual
    // mass), two phases.
    if (m == "LaheyKEpsilon" || m == "continuousGasKEpsilon") {
        int k = 0;
        const MPair* pr = phases_.size() == 2 ? of13MixturePair(k) : nullptr;
        if (!pr) return false;
        const int self = &ph == &phases_[0] ? k : 1 - k;
        if (m == "LaheyKEpsilon") return pr->drag[1 - self];
        return pr->vm[self] && !pr->vmLamb[self];
    }
    // kineticTheory: two phases (the other is the continuous one).
    if (m == "kineticTheory") return phases_.size() == 2;
    return m == "kOmegaSST" || m == "kOmegaSSTSato" || m == "kEpsilon" || m == "RNGkEpsilon" || m == "phasePressure";
}

bool TwoPhaseEulerSolver::of13Supported(std::string& why) const {
    const auto no = [&](const std::string& w) {
        why = w;
        return false;
    };
    if (!multiphaseSystem_) return no("not a multiphase system");
    if (cn_) return no("Crank-Nicolson");
    if (lts_) {
        // Local time stepping (localEuler): the alpha, momentum, energy and
        // phase turbulence equations take the cells' rDeltaT; the models
        // below still use one deltaT.
        if (pb13_.on || popBal_.on) return no("local time stepping with population balances");
        if (mixture_.on) return no("local time stepping with mixtureKEpsilon");
        for (const Phase& ph : phases_) {
            if (ph.iate) return no("local time stepping with IATE");
            if (ph.chemistry) return no("local time stepping with reactions");
        }
    }
    if (bw_) {
        // backward: the alpha, momentum (with virtual mass and ddtCorr),
        // energy, continuity and compressibility terms on a static mesh; the
        // other models' time derivatives are still Euler.
        if (faceMomentum_) return no("backward with faceMomentum");
        if (!mrf_->empty()) return no("backward with MRF zones");
        if (meshMoving()) return no("backward on a moving mesh");
        if (implicitPhasePressure_) return no("backward with implicitPhasePressure");
        if (mixture_.on) return no("backward with mixtureKEpsilon");
        if (pb13_.on || popBal_.on) return no("backward with population balances");
        for (const Phase& ph : phases_) {
            if (ph.turbulence) return no("backward with phase turbulence models");
            if (ph.iate) return no("backward with IATE");
            if (ph.multiComponent || ph.chemistry) return no("backward with multicomponent phases");
            if (ph.stationary) return no("backward with stationary phases");
            if (!ph.isothermalPhase && ph.thermo->he().name()[0] == 'h' && ph.thermo->dpdt())
                return no("backward with enthalpy and dpdt");
        }
    }
    if (faceMomentum_) {
        // facePressureCorrector: dispersed drag (blended), phase pressure
        // and turbulent dispersion force fluxes.
        for (const MPair& pr : mpairs_) {
            if (!pr.dispDrag.empty()) return no("faceMomentum with displaced drag");
        }
    }
    if (popBal_.on || thermalPhaseChange_ || !deposition_.empty()) return no("mass transfer");
    {
        // Decomposed runs: processor patches (their ghosts are filled by the
        // halo exchange) and OpenFOAM 13's non-conformal couples (stitched
        // into the face addressing); cyclic and AMI couples are not ported.
        const Couplings& cp = ctx_->mesh().couplings();
        const auto& pts = ctx_->patches();
        for (std::size_t i = 0; i < cp.patchGhostStart.size(); ++i)
            if (cp.patchGhostStart[i] >= 0 && (cp.patchNeighbProc.empty() || cp.patchNeighbProc[i] < 0) &&
                !(i < pts.size() && pts[i].type == "nonConformalCyclic"))
                return no("coupled patches");
    }
    // fvModels: phase mass sources (continuity, momentum and energy) and
    // phase change (heatTransferLimitedPhaseChange), and scalar
    // semiImplicitSources (OpenFOAM's ignore the phase fraction).
    for (const auto& o : fvOptions_->options())
        if (o->type() != "foundationMassSource" && o->type() != "foundationPhaseChange" &&
            o->type() != "foundationPopulationBalanceSource" && o->type() != "limitTemperature" &&
            o->type() != "scalarSemiImplicitSource")
            return no("fvModels");
    if (static_cast<int>(phases_.size()) > kOf13MaxPhases) return no("more than six phases");
    for (const Phase& ph : phases_) {
        // Stationary phases: pureStationaryPhaseModel (a fixed, pure,
        // incompressible solid with its own energy equation).
        if (ph.stationary && (!ph.solidThermal || faceMomentum_ || implicitPhasePressure_))
            return no("stationary phases of this kind");
        if ((ph.iate && phases_.size() != 2) || (ph.velocityGroup && !pb13_.on) || ph.linearTsub)
            return no("the diameter model of " + ph.name);
        if (ph.reactingPhase) {
            // laminar, or PaSR with a laminar phase or a phase model with an
            // epsilon field
            const std::string& cm = ph.chem.combustionModel;
            if (!ph.chemistry) return no("reacting phases with the chemistry off");
            if (cm != "laminar" && cm != "PaSR") return no("the combustion model " + cm);
            if (cm == "PaSR" && ph.turbulence && !ph.turbulence->findField("epsilon"))
                return no("PaSR with a phase turbulence model without epsilon");
        }
        if (ph.turbProps && ph.turbProps->simulationType != "laminar" && !of13TurbulenceSupported(ph))
            return no("phase turbulence models");
    }
    for (const MPair& pr : mpairs_) {
        if (phases_[static_cast<std::size_t>(pr.a)].stationary && phases_[static_cast<std::size_t>(pr.b)].stationary)
            continue;
        const bool still =
            phases_[static_cast<std::size_t>(pr.a)].stationary || phases_[static_cast<std::size_t>(pr.b)].stationary;
        for (int k = 0; k < 2 && still; ++k)
            if (pr.vm[k] || pr.lift[k].present || pr.wallLub[k].present || pr.td[k].present)
                return no("virtual mass, lift, wall lubrication or turbulent dispersion with a stationary phase");
        for (int k = 0; k < 2; ++k) {
            // drag: every model (OpenFOAM 13 forms), any of them
            // timeScaleFiltered, with or without the Tomiyama swarm
            // correction.
            const int dt = pr.dragM[k].type;
            if (pr.drag[k] && (dt < 0 || dt > 15)) return no("the drag model");
            // virtual mass: constantCoefficient, Lamb; heat transfer:
            // RanzMarshall, spherical (OpenFOAM 13's), constantNu, Gunn.
            if (pr.ht[k] && pr.htType[k] != 0 && pr.htType[k] != 2 && pr.htType[k] != 3 && pr.htType[k] != 4)
                return no("the heat transfer model");
            // lift: constantCoefficient, Tomiyama, LegendreMagnaudet, Moraga,
            // SaffmanMei, wallDamped of the first four; wall lubrication:
            // Antal, Frank, Tomiyama; turbulent dispersion: constantCoefficient,
            // LopezDeBertodano, Burns, Gosman.
            const ForceModel& L = pr.lift[k];
            if (L.present &&
                !((L.type >= 0 && L.type <= 3) || L.type == 5 || (L.type == 4 && L.inner >= 0 && L.inner <= 3)))
                return no("the lift model");
            if (pr.wallLub[k].present && (pr.wallLub[k].type < 0 || pr.wallLub[k].type > 2))
                return no("the wall lubrication model");
            if (pr.td[k].present && (pr.td[k].type < 0 || pr.td[k].type > 3))
                return no("the turbulent dispersion model");
            // aspect ratio: constant, VakhrushevEfremov or Wellek.
            if (pr.aspect[k].type > 1 && pr.aspect[k].type != 3) return no("aspect ratio models");
        }
    }
    return true;
}

// ============================================================== models

void TwoPhaseEulerSolver::of13Blending(int model, const MPair& pr, fv::volScalarField* f1D2,
                                       fv::volScalarField* f2D1) const {
    // f(phaseSet, systemSet) of blendingMethod: 0 when no phase of the set
    // can be continuous, 1 when the set's continuous-capable phases are
    // the system's, else linear's clamp((x - p)/max(f - p, rootVSmall), 0, 1)
    // with x = protected alpha of the set over that of the system and the
    // parameters weighted by the protected fractions of the set.
    const MBlending& bl = mblending_[static_cast<std::size_t>(model)];
    const std::size_t ia = static_cast<std::size_t>(pr.a), ib = static_cast<std::size_t>(pr.b);
    const SP aa = rd(*phases_[ia].alpha);
    const SP ab = rd(*phases_[ib].alpha);
    const scalar ra = phases_[ia].residualAlpha, rb = phases_[ib].residualAlpha;
    for (int side = 0; side < 2; ++side) {
        fv::volScalarField* out = side == 0 ? f1D2 : f2D1;
        if (!out) continue;
        const SW o = wr(*out);
        if (bl.none) {
            // continuous: phase 1 dispersed in 2 when 2 is the continuous one.
            const int cont = side == 0 ? pr.b : pr.a;
            const scalar c = bl.continuous == cont ? scalar(1) : scalar(0);
            cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = c; });
            continue;
        }
        // side 0: phase set {b} (a dispersed in b); side 1: {a}.
        const std::size_t is = side == 0 ? ib : ia;
        const std::size_t io_ = side == 0 ? ia : ib;
        if (!bl.hyperbolic &&
            (!bl.canBeContinuous(static_cast<int>(is)) || !bl.canBeContinuous(static_cast<int>(io_)))) {
            // A set phase that is never continuous: 0; the other one never
            // continuous: 1.
            const scalar c = bl.canBeContinuous(static_cast<int>(is)) ? scalar(1) : scalar(0);
            cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = c; });
            continue;
        }
        const bool first = side == 1;
        if (bl.hyperbolic) {
            // (1 + tanh((4/transitionAlphaScale)(x - a)))/2, a the set's
            // minContinuousAlpha weighted by its protected fraction.
            const scalar mc = bl.full[is];
            const scalar c4 = scalar(4) / bl.scale;
            cellsAndFaces(
                *ctx_, VELA_LAMBDA(label k, bool b) {
                    const scalar pa = maxS(ra, aa(k, b)), pb = maxS(rb, ab(k, b));
                    const scalar ps = first ? pa : pb;
                    const scalar x = ps / (pa + pb);
                    const scalar ap = (ps * mc) / ps;
                    o(k, b) = (scalar(1) + std::tanh(c4 * (x - ap))) / scalar(2);
                });
            continue;
        }
        const scalar full = bl.full[is], part = bl.part[is];
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                const scalar pa = maxS(ra, aa(k, b)), pb = maxS(rb, ab(k, b));
                const scalar ps = first ? pa : pb;
                const scalar sys = pa + pb;
                const scalar x = ps / sys;
                const scalar fp = (ps * full) / ps;
                const scalar pp = (ps * part) / ps;
                o(k, b) = minS(maxS((x - pp) / maxS(fp - pp, kOf13RootVSmall), scalar(0)), scalar(1));
            });
    }
}

void TwoPhaseEulerSolver::of13BlendingDisplaced(int model, const MPair& pr, fv::volScalarField& fD) const {
    // fDisplaced = 1 - f({a, b}, {}): 1 when neither phase can be
    // continuous, else 1 - linear's clamp((x - p)/max(f - p, rootVSmall))
    // with x = alpha_a + alpha_b (not protected) and the parameters
    // weighted by the protected fractions.
    const MBlending& bl = mblending_[static_cast<std::size_t>(model)];
    const SW o = wr(fD);
    const bool ca = bl.canBeContinuous(pr.a), cb = bl.canBeContinuous(pr.b);
    if (!bl.none && !bl.hyperbolic && !ca && !cb) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1); });
        return;
    }
    if (bl.none || bl.hyperbolic || ca != cb)
        throw std::runtime_error(
            "OpenFOAM 13 displaced interfaces: only linear blending with both phases of the "
            "interface able to be continuous is implemented");
    const std::size_t ia = static_cast<std::size_t>(pr.a), ib = static_cast<std::size_t>(pr.b);
    const SP aa = rd(*phases_[ia].alpha);
    const SP ab = rd(*phases_[ib].alpha);
    const scalar ra = phases_[ia].residualAlpha, rb = phases_[ib].residualAlpha;
    const scalar fa = bl.full[ia], fb = bl.full[ib], qa = bl.part[ia], qb = bl.part[ib];
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const scalar pa = maxS(ra, aa(k, b)), pb = maxS(rb, ab(k, b));
            const scalar x = aa(k, b) + ab(k, b);
            const scalar ps = pa + pb;
            const scalar fp = (pa * fa + pb * fb) / ps;
            const scalar pp = (pa * qa + pb * qb) / ps;
            o(k, b) = scalar(1) - minS(maxS((x - pp) / maxS(fp - pp, kOf13RootVSmall), scalar(0)), scalar(1));
        });
}

void TwoPhaseEulerSolver::of13TurbulentDispersion(const MPair& pr, fv::volScalarField& D) {
    // blendedTurbulentDispersionModel::D: f1D2 D_(a in b) + f2D1 D_(b in a),
    // zero on the boundary faces where either phase's flux is fixed. Burns
    // (OpenFOAM 13): Ki nut_c/sigma alpha_d (alpha_d + alpha_c)^2
    // /(max(alpha_d, residualAlpha_d) max(alpha_c, residualAlpha_c)), Ki of
    // the pair's drag.
    const fv::FvContext& ctx = *ctx_;
    {
        const SW o = wr(D);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    of13Blending(5, pr, &f1, &f2);
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = pr.td[k];
        if (!m.present) continue;
        const int di = k == 0 ? pr.a : pr.b, ci = k == 0 ? pr.b : pr.a;
        const Phase& pd = phases_[static_cast<std::size_t>(di)];
        const Phase& pc = phases_[static_cast<std::size_t>(ci)];
        if (m.type == 1 || m.type == 0) {
            // LopezDeBertodano: Ctd rho_c k_c; constantCoefficient: Ctd
            // alpha_d rho_c k_c.
            const fv::volScalarField* kc = pc.turbulence ? pc.turbulence->findField("k") : nullptr;
            if (!kc) throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no k");
            const SP rc = rd(*pc.thermo->rhoField());
            const SP kk = rd(*kc);
            const SP w = rd(k == 0 ? f1 : f2);
            const SP ad = rd(*pd.alpha);
            const scalar Ctd = m.c1;
            const bool constCoeff = m.type == 0;
            const SW o = wr(D);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label j, bool b) {
                    const scalar x = constCoeff ? Ctd * ad(j, b) * rc(j, b) * kk(j, b) : Ctd * rc(j, b) * kk(j, b);
                    o(j, b) = o(j, b) + x * w(j, b);
                });
            continue;
        }
        const fv::volScalarField* nutc = pc.turbulence ? pc.turbulence->findField("nut") : nullptr;
        if (!nutc) throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no nut");
        fv::volScalarField Ki = calculated(ctx, "Ki");
        dragOrCdRe(di, ci, pr.dragM[k], pr.aspect[k], pr.sigma, Ki, 2);
        const SP ad = rd(*pd.alpha);
        const SP ac = rd(*pc.alpha);
        const SP nt = rd(*nutc);
        const SP ki = rd(Ki);
        const SP w = rd(k == 0 ? f1 : f2);
        const scalar sigma = m.c1, rad = pd.residualAlpha, rac = pc.residualAlpha;
        // Gosman: Ki nut_c/sigma alpha_d.
        const bool gosman = m.type == 3;
        const SW o = wr(D);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label j, bool b) {
                const scalar a = ad(j, b), c = ac(j, b);
                const scalar x = gosman ? ki(j, b) * nt(j, b) / sigma * a
                                        : ki(j, b) * nt(j, b) / sigma * a * sqrS(a + c) / (maxS(a, rad) * maxS(c, rac));
                o(j, b) = o(j, b) + x * w(j, b);
            });
    }
    const label nb = ctx.nBoundaryFaces();
    if (nb > 0) {
        const scalar* fa = phases_[static_cast<std::size_t>(pr.a)].phiFixed.data();
        const scalar* fb = phases_[static_cast<std::size_t>(pr.b)].phiFixed.data();
        scalar* db = D.boundary().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fa[b] != 0 || fb[b] != 0) db[b] = 0;
            });
    }
}

void TwoPhaseEulerSolver::of13PairForce(int model, const MPair& pr, fv::volVectorField& F, std::vector<Vec3>* procF,
                                        bool* pinF) {
    // The blended lift (3) or wall lubrication (4) force F of a pair (on
    // its first phase a, minus on b), zero where either phase's flux is fixed.
    // procF/pinF (decomposed runs): F's processor-patch values as OpenFOAM
    // forms them (sum of sgn f Fk with each Fk's patch value, which keeps the
    // neighbour's undamped force; see pairForce), and whether any Fk zeroed
    // its wall cells (then the caller pins them for the flux).
    const fv::FvContext& ctx = *ctx_;
    const label npg = procF ? ctx.nProcessorGhosts() : 0, pg0 = ctx.nCells() + ctx.processorGhostOffset();
    const label nb = ctx.nBoundaryFaces();
    const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    of13Blending(model, pr, &f1, &f2);
    {
        const VW o = wr(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = Vec3{}; });
    }
    for (int k = 0; k < 2; ++k) {
        if (!ms[k].present) continue;
        fv::volVectorField Fk = calculatedV(ctx, "Fk");
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        unzeroedProcGhosts_.clear();
        pairForce(model, ms[k], d, c, pr.aspect[k], pr.sigma, Fk);
        if (npg > 0) {
            fv::volScalarField& wk = k == 0 ? f1 : f2;
            ctx.fillGhosts(wk.internal().data());
            const std::vector<scalar> wh = wk.internal().toHost();
            std::vector<Vec3> fg;
            if (!unzeroedProcGhosts_.empty()) {
                fg = unzeroedProcGhosts_;
                if (pinF) *pinF = true;
            } else {
                ctx.fillGhosts(Fk.internal().data());
                const std::vector<Vec3> fh = Fk.internal().toHost();
                fg.assign(fh.begin() + pg0, fh.begin() + pg0 + npg);
            }
            if (procF->empty()) procF->assign(static_cast<std::size_t>(npg), Vec3{});
            const scalar sg = k == 0 ? scalar(1) : scalar(-1);
            for (label g = 0; g < npg; ++g)
                (*procF)[static_cast<std::size_t>(g)] =
                    (*procF)[static_cast<std::size_t>(g)] +
                    (sg * wh[static_cast<std::size_t>(pg0 + g)]) * fg[static_cast<std::size_t>(g)];
        }
        const VP Fm = rd(Fk);
        const SP w = rd(k == 0 ? f1 : f2);
        const scalar sgn = k == 0 ? scalar(1) : scalar(-1);
        const VW o = wr(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = o(kk, b) + (sgn * w(kk, b)) * Fm(kk, b); });
    }
    evaluateWedgePatches(F);
    // correctFixedFluxBCs: zero where either phase's flux is fixed.
    if (nb > 0) {
        const scalar* fa = phases_[static_cast<std::size_t>(pr.a)].phiFixed.data();
        const scalar* fb = phases_[static_cast<std::size_t>(pr.b)].phiFixed.data();
        Vec3* xb = F.boundary().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fa[b] != 0 || fb[b] != 0) xb[b] = Vec3{};
            });
    }
}

void TwoPhaseEulerSolver::of13ForceFluxes(std::vector<Array<scalar>>& Fg) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    for (const MPair& pr : mpairs_) {
        // Lift (3) and wall lubrication (4): + flux(F) on a, - on b.
        for (int model = 3; model <= 4; ++model) {
            const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
            if (!ms[0].present && !ms[1].present) continue;
            if (faceMomentum_) {
                Array<scalar> Ff;
                of13FaceForce(model, pr, Ff);
                const scalar* pf = Ff.data();
                scalar* ga = Fg[static_cast<std::size_t>(pr.a)].data();
                scalar* gb = Fg[static_cast<std::size_t>(pr.b)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) return;
                        ga[f] += pf[f];
                        gb[f] -= pf[f];
                    });
                continue;
            }
            fv::volVectorField F = calculatedV(ctx, "F");
            std::vector<Vec3> procF;
            bool pinF = false;
            of13PairForce(model, pr, F, &procF, &pinF);
            if (pinF) ctx.pinGhosts(F.internal().data(), ctx.processorGhostOffset(), procF);
            const fv::surfaceScalarField phiF = fv::fvc::flux(F);
            if (pinF) ctx.unpinGhosts(F.internal().data());
            const scalar* pf = phiF.values().data();
            scalar* ga = Fg[static_cast<std::size_t>(pr.a)].data();
            scalar* gb = Fg[static_cast<std::size_t>(pr.b)].data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    ga[f] += pf[f];
                    gb[f] -= pf[f];
                });
        }
    }
    // Phase pressure: pPrimef snGrad(alpha) magSf on each phase with one.
    for (int i = 0; i < nPhases(); ++i) {
        const Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!dynamic_cast<const models::PhasePressure*>(ph.turbulence.get()) &&
            !dynamic_cast<const models::KineticTheory*>(ph.turbulence.get()))
            continue;
        fv::volScalarField pp = calculated(ctx, "pPrime." + ph.name);
        phasePPrime(i, pp);
        const fv::surfaceScalarField ppf = fv::fvc::interpolate(pp);
        const fv::surfaceScalarField sg =
            fv::fvc::snGrad(*ph.alpha, schemes_.snGrad("snGrad(" + ph.alpha->name() + ")"),
                            schemes_.grad("grad(" + ph.alpha->name() + ")"));
        const scalar* s = sg.values().data();
        const scalar* d = ppf.values().data();
        scalar* g = Fg[static_cast<std::size_t>(i)].data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                g[f] += d[f] * s[f] * v.m.magSf[f];
            });
    }
    for (const MPair& pr : mpairs_) {
        // Turbulent dispersion: Df snGrad(alpha_k/max(alpha_a + alpha_b,
        // residualAlpha_k)) magSf on each phase k of the pair.
        if (pr.td[0].present || pr.td[1].present) {
            fv::volScalarField D = calculated(ctx, "D");
            of13TurbulentDispersion(pr, D);
            const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
            for (int side = 0; side < 2; ++side) {
                const int ip = side == 0 ? pr.a : pr.b;
                const Phase& pk = phases_[static_cast<std::size_t>(ip)];
                fv::volScalarField r = calculated(ctx, pk.alpha->name() + "By12");
                {
                    const SP a1 = rd(*phases_[static_cast<std::size_t>(pr.a)].alpha);
                    const SP a2 = rd(*phases_[static_cast<std::size_t>(pr.b)].alpha);
                    const SP ak = rd(*pk.alpha);
                    const scalar ra = pk.residualAlpha;
                    const SW o = wr(r);
                    cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) {
                        o(kk, b) = ak(kk, b) / maxS(a1(kk, b) + a2(kk, b), ra);
                    });
                }
                const fv::surfaceScalarField sg = fv::fvc::snGrad(r, schemes_.snGrad("snGrad(" + r.name() + ")"),
                                                                  schemes_.grad("grad(" + r.name() + ")"));
                const scalar* s = sg.values().data();
                const scalar* d = Df.values().data();
                scalar* g = Fg[static_cast<std::size_t>(ip)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) return;
                        g[f] += d[f] * s[f] * v.m.magSf[f];
                    });
            }
        }
    }
}

void TwoPhaseEulerSolver::of13FaceForce(int model, const MPair& pr, Array<scalar>& Ff) {
    // Ff = interpolate(f1D2) Ff_(a in b) + interpolate(f2D1) Ff_(b in a),
    // Ff_k = sign interpolate(alpha_d) flux(Fi) (a wallDamped lift times
    // interpolate(damping)); zero where either phase's flux is fixed.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    of13Blending(model, pr, ms[0].present ? &f1 : nullptr, ms[1].present ? &f2 : nullptr);
    fillArray(Ff, nf, scalar(0));
    scalar* o = Ff.data();
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = ms[k];
        if (!m.present) continue;
        const int d = k == 0 ? pr.a : pr.b, c = k == 0 ? pr.b : pr.a;
        fv::volVectorField Fi = calculatedV(ctx, "Fi");
        pairForce(model, m, d, c, pr.aspect[k], pr.sigma, Fi, true);
        // Fi's wedge values are products of the factors' transformed values.
        evaluateWedgePatches(Fi);
        const fv::surfaceScalarField fl = fv::fvc::flux(Fi);
        const fv::surfaceScalarField ad = fv::fvc::interpolate(*phases_[static_cast<std::size_t>(d)].alpha);
        const fv::surfaceScalarField wf = fv::fvc::interpolate(k == 0 ? f1 : f2);
        const bool damped = model == 3 && m.type == 4 && m.damping != 0;
        std::unique_ptr<fv::surfaceScalarField> lim;
        if (damped) {
            // wallDampingModel::dampingf: interpolate(damping); the near-wall
            // cells zeroed after the limiter's boundary values were set, so a
            // processor patch keeps the neighbour's unzeroed value.
            ensureWallDistance();
            fv::volScalarField dd = calculated(ctx, "d");
            phaseDiameter(d, dd);
            fv::volScalarField l = calculated(ctx, "limiter");
            {
                const SP dp = rd(dd);
                const SP y = rd(*yWall_);
                const scalar Cd = m.c4, y0 = m.zeroWallDist;
                const int damping = m.damping;
                const scalar pi = scalar(3.14159265358979323846);
                const SW ol = wr(l);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label kk, bool b) {
                        const scalar r = minS(maxS(y(kk, b) - y0, scalar(0)) / (Cd * dp(kk, b)), scalar(1));
                        ol(kk, b) = damping == 1   ? r
                                    : damping == 2 ? scalar(0.5) * (scalar(1) - std::cos(pi * r))
                                                   : std::sin(pi / scalar(2) * r);
                    });
            }
            std::vector<scalar> procL;
            const label npg = ctx.nProcessorGhosts();
            if (m.zeroNearWall) {
                if (npg > 0) {
                    ctx.fillGhosts(l.internal().data());
                    const std::vector<scalar> all = l.internal().toHost();
                    const auto first = all.begin() + ctx.nCells() + ctx.processorGhostOffset();
                    procL.assign(first, first + npg);
                }
                const fv::FvView v = ctx.view();
                scalar* lc = l.internal().data();
                for (const Patch& pt : ctx.patches()) {
                    if (!isWallPatchType(pt.type) || pt.size == 0) continue;
                    const label f0 = pt.start, fn = pt.size;
                    parallel_for(fn, VELA_LAMBDA(label q) { lc[v.m.owner[f0 + q]] = scalar(0); });
                }
            }
            if (!procL.empty()) ctx.pinGhosts(l.internal().data(), ctx.processorGhostOffset(), procL);
            lim = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(l));
            if (!procL.empty()) ctx.unpinGhosts(l.internal().data());
        }
        const scalar sgn = k == 0 ? scalar(1) : scalar(-1);
        const scalar* a = ad.values().data();
        const scalar* x = fl.values().data();
        const scalar* w = wf.values().data();
        const scalar* li = lim ? lim->values().data() : nullptr;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar y = (sgn * a[f]) * x[f];
                o[f] = o[f] + w[f] * (li ? li[f] * y : y);
            });
    }
    // correctFixedFluxBCs.
    const label nb = ctx.nBoundaryFaces();
    if (nb > 0) {
        const scalar* fa = phases_[static_cast<std::size_t>(pr.a)].phiFixed.data();
        const scalar* fb = phases_[static_cast<std::size_t>(pr.b)].phiFixed.data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fa[b] != 0 || fb[b] != 0) o[ni + b] = 0;
            });
    }
}

void TwoPhaseEulerSolver::of13SegregatedDrag(const MPair& pr, fv::volScalarField& K) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const Phase& p1 = phases_[static_cast<std::size_t>(pr.a)];
    const Phase& p2 = phases_[static_cast<std::size_t>(pr.b)];
    const scalar ra = (p1.residualAlpha + p2.residualAlpha) / scalar(2);
    fv::volScalarField I1 = calculated(ctx, "I1");
    fv::volScalarField I2 = calculated(ctx, "I2");
    {
        const SP a1 = rd(*p1.alpha);
        const SP a2 = rd(*p2.alpha);
        const SW o1 = wr(I1);
        const SW o2 = wr(I2);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar s = maxS(a1(k, b) + a2(k, b), ra);
                o1(k, b) = a1(k, b) / s;
                o2(k, b) = a2(k, b) / s;
            });
    }
    const fv::volVectorField g1 = fv::fvc::grad(I1, schemes_.grad("grad(I1)"));
    const fv::volVectorField g2 = fv::fvc::grad(I2, schemes_.grad("grad(I2)"));
    fv::volScalarField nu1 = calculated(ctx, "nu1");
    fv::volScalarField nu2 = calculated(ctx, "nu2");
    phaseNu(pr.a, nu1);
    phaseNu(pr.b, nu2);
    const scalar* n1 = nu1.internal().data();
    const scalar* n2 = nu2.internal().data();
    const scalar* r1 = p1.thermo->rhoField()->internal().data();
    const scalar* r2 = p2.thermo->rhoField()->internal().data();
    const scalar* a1 = p1.alpha->internal().data();
    const scalar* a2 = p2.alpha->internal().data();
    const Vec3* U1 = p1.U->internal().data();
    const Vec3* U2 = p2.U->internal().data();
    const Vec3* gi1 = g1.internal().data();
    const Vec3* gi2 = g2.internal().data();
    const scalar ra1 = p1.residualAlpha, ra2 = p2.residualAlpha;
    const scalar m = pr.segM, n = pr.segN;
    scalar* o = K.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar L = cbrtS(v.m.V[c]);
            const scalar magGradI =
                maxS((r2[c] * magV(gi1[c]) + r1[c] * magV(gi2[c])) / (r1[c] + r2[c]), ra / scalar(2) / L);
            const scalar muI = r1[c] * n1[c] * r2[c] * n2[c] / (r1[c] * n1[c] + r2[c] * n2[c]);
            const scalar l1 = maxS(a1[c], ra1), l2 = maxS(a2[c], ra2);
            const scalar muAlphaI = l1 * r1[c] * n1[c] * l2 * r2[c] * n2[c] / (l2 * r1[c] * n1[c] + l1 * r2[c] * n2[c]);
            const scalar rhoI = a1[c] * r1[c] + a2[c] * r2[c];
            const scalar ReI = (rhoI * magV(U1[c] - U2[c])) / (magGradI * l1 * l2 * muI);
            const scalar lambda = m * ReI + n * muAlphaI / muI;
            o[c] = lambda * sqrS(magGradI) * muI;
        });
    // zeroGradient boundary.
    const label ni = ctx.nInternalFaces(), nb = ctx.nBoundaryFaces();
    scalar* ob = K.boundary().data();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = o[v.m.owner[ni + b]]; });
}

void TwoPhaseEulerSolver::of13Drag(const MPair& pr, fv::volScalarField& K) const {
    // BlendedInterfacialModel::evaluate: 0 + f1D2 K(a in b) + f2D1 K(b in a)
    // + fS K(segregated) + sum_c fGD_c K_c(displaced by c), fS = (1 - f1D2)
    // - f2D1. With displaced models, fGD_c = alpha_c/max(1 - alpha_a -
    // alpha_b, residualAlpha_c) fD and the other coefficients are scaled by
    // 1 - sum_c fGD_c (fS from the unscaled ones).
    const fv::FvContext& ctx = *ctx_;
    const bool d12 = pr.drag[0], d21 = pr.drag[1], s = pr.segregated;
    const bool disp = !pr.dispDrag.empty();
    fv::volScalarField F1 = calculated(ctx, "f1D2");
    fv::volScalarField F2 = calculated(ctx, "f2D1");
    of13Blending(0, pr, (d12 || s) ? &F1 : nullptr, (d21 || s) ? &F2 : nullptr);
    fv::volScalarField K12 = calculated(ctx, "K12");
    fv::volScalarField K21 = calculated(ctx, "K21");
    fv::volScalarField Ks = calculated(ctx, "Ks");
    if (d12) dragOrCdRe(pr.a, pr.b, pr.dragM[0], pr.aspect[0], pr.sigma, K12, 0);
    if (d21) dragOrCdRe(pr.b, pr.a, pr.dragM[1], pr.aspect[1], pr.sigma, K21, 0);
    if (s) of13SegregatedDrag(pr, Ks);
    // Displaced coefficients and models.
    const std::size_t nd = pr.dispDrag.size();
    std::vector<fv::volScalarField> fGD, KD;
    fv::volScalarField sum = calculated(ctx, "fDSum");
    if (disp) {
        fv::volScalarField FD = calculated(ctx, "fD");
        of13BlendingDisplaced(0, pr, FD);
        const SP aa = rd(*phases_[static_cast<std::size_t>(pr.a)].alpha);
        const SP ab = rd(*phases_[static_cast<std::size_t>(pr.b)].alpha);
        const SP fd = rd(FD);
        {
            const SW w = wr(sum);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { w(k, b) = 0; });
        }
        for (const auto& [c, dm] : pr.dispDrag) {
            fGD.push_back(calculated(ctx, "fGD"));
            KD.push_back(calculated(ctx, "KD"));
            dragOrCdRe(pr.a, pr.b, dm, pr.aspect[0], pr.sigma, KD.back(), 0);
            const SP ac = rd(*phases_[static_cast<std::size_t>(c)].alpha);
            const scalar rc = phases_[static_cast<std::size_t>(c)].residualAlpha;
            const SW g = wr(fGD.back());
            const SW w = wr(sum);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    g(k, b) = ac(k, b) / maxS(scalar(1) - aa(k, b) - ab(k, b), rc) * fd(k, b);
                    w(k, b) = w(k, b) + g(k, b);
                });
        }
    }
    const SP f1 = rd(F1);
    const SP f2 = rd(F2);
    const SP k12 = rd(K12);
    const SP k21 = rd(K21);
    const SP ks = rd(Ks);
    const SP sm = rd(sum);
    const SW o = wr(K);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar r = disp ? scalar(1) - sm(k, b) : scalar(1);
            scalar x = 0;
            if (d12) x += (disp ? f1(k, b) * r : f1(k, b)) * k12(k, b);
            if (d21) x += (disp ? f2(k, b) * r : f2(k, b)) * k21(k, b);
            if (s) {
                scalar fs = 1;
                if (d12) fs -= f1(k, b);
                if (d21) fs -= f2(k, b);
                if (disp) fs *= r;
                x += fs * ks(k, b);
            }
            o(k, b) = x;
        });
    for (std::size_t c = 0; c < nd; ++c) {
        const SP g = rd(fGD[c]);
        const SP kd = rd(KD[c]);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + g(k, b) * kd(k, b); });
    }
}

void TwoPhaseEulerSolver::of13FaceDrag(const MPair& pr, fv::surfaceScalarField& Kf) const {
    // 0 + f1D2 Kf(a in b) + f2D1 Kf(b in a), Kf = max(interpolate(alpha_d),
    // residualAlpha_d) interpolate(Ki); f constant under continuous
    // blending, else the interpolated cell blending coefficients.
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const MBlending& bl = mblending_[0];
    scalar* o = Kf.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    std::unique_ptr<fv::surfaceScalarField> Ff[2];
    if (!bl.none) {
        fv::volScalarField F1 = calculated(ctx, "f1D2");
        fv::volScalarField F2 = calculated(ctx, "f2D1");
        of13Blending(0, pr, pr.drag[0] ? &F1 : nullptr, pr.drag[1] ? &F2 : nullptr);
        if (pr.drag[0]) Ff[0] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(F1));
        if (pr.drag[1]) Ff[1] = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(F2));
    }
    for (int k = 0; k < 2; ++k) {
        if (!pr.drag[k]) continue;
        const int disp = k == 0 ? pr.a : pr.b, cont = k == 0 ? pr.b : pr.a;
        const scalar fk = bl.continuous == cont ? scalar(1) : scalar(0);
        const scalar* ff = Ff[k] ? Ff[k]->values().data() : nullptr;
        fv::volScalarField Ki = calculated(ctx, "Ki");
        dragOrCdRe(disp, cont, pr.dragM[k], pr.aspect[k], pr.sigma, Ki, 2);
        const fv::surfaceScalarField Kif = fv::fvc::interpolate(Ki);
        const fv::surfaceScalarField adf = fv::fvc::interpolate(*phases_[static_cast<std::size_t>(disp)].alpha);
        const scalar* ki = Kif.values().data();
        const scalar* ad = adf.values().data();
        const scalar ra = phases_[static_cast<std::size_t>(disp)].residualAlpha;
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + (ff ? ff[f] : fk) * (maxS(ad[f], ra) * ki[f]); });
    }
    if (pr.segregated) {
        // + fS interpolate(K(segregated)), fS = (1 - f1D2) - f2D1 on the
        // faces (of the dispersed models present).
        fv::volScalarField Ks = calculated(ctx, "Ks");
        of13SegregatedDrag(pr, Ks);
        const fv::surfaceScalarField Ksf = fv::fvc::interpolate(Ks);
        const scalar* ks = Ksf.values().data();
        const scalar* f1 = Ff[0] ? Ff[0]->values().data() : nullptr;
        const scalar* f2 = Ff[1] ? Ff[1]->values().data() : nullptr;
        const scalar c1 = pr.drag[0] && bl.continuous == pr.b ? scalar(1) : scalar(0);
        const scalar c2 = pr.drag[1] && bl.continuous == pr.a ? scalar(1) : scalar(0);
        const bool d1 = pr.drag[0], d2 = pr.drag[1];
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                scalar fs = 1;
                if (d1) fs -= f1 ? f1[f] : c1;
                if (d2) fs -= f2 ? f2[f] : c2;
                o[f] = o[f] + fs * ks[f];
            });
    }
}

void TwoPhaseEulerSolver::of13VirtualMass(const MPair& pr, fv::volScalarField& K) const {
    // dispersed: max(alpha_d, residualAlpha_d) (Cvm rho_c), blended.
    const fv::FvContext& ctx = *ctx_;
    const bool v12 = pr.vm[0], v21 = pr.vm[1];
    fv::volScalarField F1 = calculated(ctx, "f1D2");
    fv::volScalarField F2 = calculated(ctx, "f2D1");
    of13Blending(1, pr, v12 ? &F1 : nullptr, v21 ? &F2 : nullptr);
    const Phase& pa = phases_[static_cast<std::size_t>(pr.a)];
    const Phase& pb = phases_[static_cast<std::size_t>(pr.b)];
    const SP f1 = rd(F1);
    const SP f2 = rd(F2);
    const SP a1 = rd(*pa.alpha);
    const SP a2 = rd(*pb.alpha);
    const SP r1 = rd(*pa.thermo->rhoField());
    const SP r2 = rd(*pb.thermo->rhoField());
    // Cvm: constantCoefficient's, or Lamb's from the aspect ratio.
    fv::volScalarField C12 = calculated(ctx, "Cvm12");
    fv::volScalarField C21 = calculated(ctx, "Cvm21");
    if (v12) virtualMassCvm(pr.vmLamb[0], pr.Cvm[0], pr.a, pr.b, pr.aspect[0], pr.sigma, C12);
    if (v21) virtualMassCvm(pr.vmLamb[1], pr.Cvm[1], pr.b, pr.a, pr.aspect[1], pr.sigma, C21);
    const SP c12 = rd(C12);
    const SP c21 = rd(C21);
    const scalar ra1 = pa.residualAlpha, ra2 = pb.residualAlpha;
    const SW o = wr(K);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            scalar x = 0;
            if (v12) x += f1(k, b) * (maxS(a1(k, b), ra1) * (c12(k, b) * r2(k, b)));
            if (v21) x += f2(k, b) * (maxS(a2(k, b), ra2) * (c21(k, b) * r1(k, b)));
            o(k, b) = x;
        });
}

void TwoPhaseEulerSolver::of13HeatTransfer(const MPair& pr, Array<scalar>& H) const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const bool h12 = pr.ht[0], h21 = pr.ht[1];
    fv::volScalarField F1 = calculated(ctx, "f1D2");
    fv::volScalarField F2 = calculated(ctx, "f2D1");
    of13Blending(2, pr, h12 ? &F1 : nullptr, h21 ? &F2 : nullptr);
    Array<scalar> K12, K21;
    if (h12) {
        K12 = Array<scalar>(nc);
        heatTransferK(pr.htType[0], pr.htNu[0], pr.a, pr.b, pr.htResidualAlpha[0], false, K12.data(), pr.htMinRelax[0]);
    }
    if (h21) {
        K21 = Array<scalar>(nc);
        heatTransferK(pr.htType[1], pr.htNu[1], pr.b, pr.a, pr.htResidualAlpha[1], false, K21.data(), pr.htMinRelax[1]);
    }
    H = Array<scalar>(nc);
    scalar* o = H.data();
    const scalar* f1 = F1.internal().data();
    const scalar* f2 = F2.internal().data();
    const scalar* k12 = h12 ? K12.data() : nullptr;
    const scalar* k21 = h21 ? K21.data() : nullptr;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (k12) x += f1[c] * k12[c];
            if (k21) x += f2[c] * k21[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::of13DUDt(int i, fv::volScalarField& A, fv::volVectorField& H, bool ddt) const {
    // fvm::ddt(U) + fvm::div(phi, U) - fvm::Sp(fvc::div(phi), U) (ddt false:
    // UgradU, without the time derivative).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), ni = ctx.nInternalFaces();
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const fv::DivScheme ds = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
    // (UgradU: the absolute flux fvc::absolute(phi, U) on a moving mesh)
    const fv::surfaceScalarField aphi = of13Absolute(*ph.phi);
    fv::fvVectorMatrix M = fv::fvm::div(aphi, U, ds, of13DivGrad(schemes_, ds, un));
    const auto divPhi = fv::fvc::div(aphi);
    const RDt rDt = rdt();
    {
        scalar* D = M.ldu().diag().data();
        Vec3* S = M.source().data();
        const Vec3* u0 = U.oldTime().data();
        const scalar* dp = divPhi.internal().data();
        if (ddt && bw_) {
            // backward fvm::ddt(U): diag c rDeltaT V, source rDeltaT V (c0 U0 -
            // c00 U00).
            Phase& pm = const_cast<Phase&>(ph);
            const BwCoef w = bwCoef(pm.U00.has);
            const Vec3* u00 = pm.U00.use(U.oldTime());
            const scalar cr = w.c * rDt.s, rd = rDt.s;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = cr * V + D[c];
                    S[c] = (rd * V) * (w.c0 * u0[c] - w.c00 * u00[c]) + S[c];
                    D[c] -= V * dp[c];
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    if (ddt) {
                        D[c] = rDt[c] * V + D[c];
                        S[c] = rDt[c] * u0[c] * v.m.V0[c] + S[c];
                    }
                    D[c] -= V * dp[c];
                });
        }
    }
    // + MRF.DDt(U): Omega x U in the zone cells.
    if (!mrf_->empty()) mrf_->addCoriolis(M);
    const Array<scalar> a = M.A();
    const Array<Vec3> h = M.H();
    const scalar* pa = a.data();
    const Vec3* ph2 = h.data();
    const label* own = v.m.owner;
    const SW oa = wr(A);
    const VW oh = wr(H);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const label c = b ? own[ni + k] : k;
            oa(k, b) = pa[c];
            oh(k, b) = ph2[c];
        });
}

// ============================================================== alpha

void TwoPhaseEulerSolver::of13ReferenceAlpha(const std::vector<int>& solve) {
    // referenceAlpha = alphaVoid (1), then -= each solved phase: the cells
    // directly, the boundary faces as the conditions take an assignment and
    // the arithmetic updates (fixed values keep theirs).
    if (of13Reference_ < 0) return;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& r = *phases_[static_cast<std::size_t>(of13Reference_)].alpha;
    {
        scalar* o = r.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = scalar(1); });
        scalar* w = r.boundary().data();
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { w[b] = scalar(1); });
    }
    // Calculated patches (of13ReadControls): every boundary face takes it.
    for (int i : solve) {
        const fv::volScalarField& a = *phases_[static_cast<std::size_t>(i)].alpha;
        scalar* o = r.internal().data();
        const scalar* ai = a.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] - ai[c]; });
        scalar* ob = r.boundary().data();
        const scalar* ab = a.boundary().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) { ob[b] = ob[b] - ab[b]; });
    }
    // The ghost cells of coupled patches (non-conformal couples among them).
    if (ctx.nGhosts() > 0) r.updateGhosts();
}

// phaseSystem::solve interface compression of phase i against phase j:
// phirc = min(cAlpha phic, max(phic)) nHatf(i, j), phic = (|phi| + |phi_i -
// phi_j|)/|Sf| (max over every face), then
// alphaPhi_i += flux(-flux(-phirc, alpha_j), alpha_i), both with the
// div(phir,alpha_j,alpha_i) scheme. Internal faces.
void TwoPhaseEulerSolver::of13Compression(int i, int j, fv::surfaceScalarField& alphaPhi) const {
    const MPair* pr = nullptr;
    for (const MPair& q : mpairs_)
        if ((q.a == i && q.b == j) || (q.a == j && q.b == i)) pr = &q;
    if (!pr || !pr->hasCAlpha) return;
    const scalar cAlpha = pr->cAlpha;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    const label ni = ctx.nInternalFaces();
    const Phase& pi = phases_[static_cast<std::size_t>(i)];
    const Phase& pj = phases_[static_cast<std::size_t>(j)];
    fv::surfaceScalarField nh(ctx, "nHatf", scalar(0));
    pairNHatf(i, j, nh);
    Array<scalar> phic(nf);
    scalar* pc = phic.data();
    const scalar* ph = phi_->values().data();
    const scalar* phI = pi.phi->values().data();
    const scalar* phJ = pj.phi->values().data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            pc[f] = v.active(f) != 0 ? (absS(ph[f]) + absS(phI[f] - phJ[f])) / v.m.magSf[f] : scalar(0);
        });
    const scalar mx = parallel::max(
        parallel_max<scalar>(nf, VELA_LAMBDA(label f) { return v.active(f) != 0 ? pc[f] : scalar(0); }, scalar(0)));
    // -phirc, then the inner flux.
    fv::surfaceScalarField mphirc(ctx, "phirc", scalar(0));
    {
        scalar* o = mphirc.values().data();
        const scalar* n = nh.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -(minS(cAlpha * pc[f], mx) * n[f]) : scalar(0); });
    }
    const fv::volScalarField& ai = *pi.alpha;
    const fv::volScalarField& aj = *pj.alpha;
    const fv::DivScheme ds = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
    const auto ajf = fv::fvc::interpolate(mphirc, aj, ds.interp, schemes_.divGrad(ds, aj.name()));
    fv::surfaceScalarField phiC(ctx, "phiC", scalar(0));
    {
        scalar* o = phiC.values().data();
        const scalar* m = mphirc.values().data();
        const scalar* x = ajf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -(m[f] * x[f]) : scalar(0); });
    }
    const auto aif = fv::fvc::interpolate(phiC, ai, ds.interp, schemes_.divGrad(ds, ai.name()));
    scalar* o = alphaPhi.values().data();
    const scalar* c = phiC.values().data();
    const scalar* x = aif.values().data();
    parallel_for(ni, VELA_LAMBDA(label f) { o[f] += c[f] * x[f]; });
}

void TwoPhaseEulerSolver::of13AlphaDByAf(fv::surfaceScalarField& out) {
    // momentumTransferSystem::alphaDByAf: the phase pressure of each phase
    // with one, then each turbulent dispersion's alpha1f alpha2f/max(alpha1f
    // + alpha2f, residualAlpha1) interpolate(max(rAs1, rAs2) D).
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    scalar* o = out.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
    bool first = true;
    for (int i = 0; i < nPhases(); ++i) {
        const Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!dynamic_cast<const models::PhasePressure*>(ph.turbulence.get()) &&
            !dynamic_cast<const models::KineticTheory*>(ph.turbulence.get()))
            continue;
        fv::volScalarField am = calculated(ctx, ph.alpha->name());
        {
            const SP a = rd(*ph.alpha);
            const SW w = wr(am);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { w(k, b) = maxS(a(k, b), scalar(0)); });
        }
        fv::volScalarField pp = calculated(ctx, "pPrime." + ph.name);
        phasePPrime(i, pp);
        const fv::surfaceScalarField amf = fv::fvc::interpolate(am);
        const fv::surfaceScalarField raf = fv::fvc::interpolate(*of13rAs_[static_cast<std::size_t>(i)]);
        const fv::surfaceScalarField ppf = fv::fvc::interpolate(pp);
        const scalar* x = amf.values().data();
        const scalar* y = raf.values().data();
        const scalar* z = ppf.values().data();
        const bool f0 = first;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar t = x[f] * y[f] * z[f];
                o[f] = f0 ? t : o[f] + t;
            });
        first = false;
    }
    for (const MPair& pr : mpairs_) {
        if (!pr.td[0].present && !pr.td[1].present) continue;
        fv::volScalarField D = calculated(ctx, "D");
        of13TurbulentDispersion(pr, D);
        const Phase& p1 = phases_[static_cast<std::size_t>(pr.a)];
        const Phase& p2 = phases_[static_cast<std::size_t>(pr.b)];
        fv::volScalarField m1 = calculated(ctx, p1.alpha->name());
        fv::volScalarField m2 = calculated(ctx, p2.alpha->name());
        fv::volScalarField rD = calculated(ctx, "rAsD");
        {
            const SP a1 = rd(*p1.alpha);
            const SP a2 = rd(*p2.alpha);
            const SP r1 = rd(*of13rAs_[static_cast<std::size_t>(pr.a)]);
            const SP r2 = rd(*of13rAs_[static_cast<std::size_t>(pr.b)]);
            const SP dd = rd(D);
            const SW w1 = wr(m1);
            const SW w2 = wr(m2);
            const SW w3 = wr(rD);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    w1(k, b) = maxS(a1(k, b), scalar(0));
                    w2(k, b) = maxS(a2(k, b), scalar(0));
                    w3(k, b) = maxS(r1(k, b), r2(k, b)) * dd(k, b);
                });
        }
        const fv::surfaceScalarField a1f = fv::fvc::interpolate(m1);
        const fv::surfaceScalarField a2f = fv::fvc::interpolate(m2);
        const fv::surfaceScalarField rDf = fv::fvc::interpolate(rD);
        const scalar* x = a1f.values().data();
        const scalar* y = a2f.values().data();
        const scalar* z = rDf.values().data();
        const scalar ra1 = p1.residualAlpha;
        const bool f0 = first;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar t = x[f] * y[f] / maxS(x[f] + y[f], ra1) * z[f];
                o[f] = f0 ? t : o[f] + t;
            });
        first = false;
    }
}

namespace {
// Restores the boundary values of the patches whose OpenFOAM patch field
// ignores =, += and the like (fixedValue and mixed, inletOutlet included).
void of13KeepUnassignable(fv::volScalarField& f, const Array<scalar>& keep) {
    for (label pi = 0; pi < f.nPatches(); ++pi) {
        const fv::PatchField<scalar>& pf = f.patchField(pi);
        if (!pf.valueSetOnUpdate() && !(pf.fixesValue() && pf.type() != "calculated")) continue;
        const label s0 = pf.boundaryStart(), sz = pf.size();
        scalar* fb = f.boundary().data();
        const scalar* kb = keep.data();
        parallel_for(sz, VELA_LAMBDA(label k) { fb[s0 + k] = kb[s0 + k]; });
    }
}
}  // namespace

void TwoPhaseEulerSolver::of13SolveAlphas(bool finalIter) {
    // phaseSystem::solve (no stationary phases, no implicit phase pressure,
    // a static mesh): the phases other than the reference one by MULES with
    // the bounded (upwind) predictor, sub-cycled.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), ni = ctx.nInternalFaces(), nb = ctx.nBoundaryFaces();
    const int np = nPhases();
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    const fv::mules::Controls& ctrl = of13Mules_;
    fv::mules::Controls ctrlBD = ctrl;
    ctrlBD.globalBounds = true;
    const bool boundedPredictor = !ctrl.globalBounds && ctrl.extremaCoeff == 0;
    const label nSub = nAlphaSubCycles_;
    const double dt = time_->deltaT();
    const scalar rDtSub = static_cast<scalar>(1.0 / (dt / static_cast<double>(nSub)));
    // Local time stepping: the cells' rDeltaT (times nSub while sub-cycling,
    // localEulerDdt::localRSubDeltaT) replaces rDtSub everywhere.
    Array<scalar> rSubLts;
    const scalar* rC = nullptr;
    if (lts_) {
        if (nSub > 1) {
            rSubLts = rDeltaT_->internal().clone();
            scalar* q = rSubLts.data();
            const scalar ns = static_cast<scalar>(nSub);
            parallel_for(nc, VELA_LAMBDA(label c) { q[c] = q[c] * ns; });
            rC = rSubLts.data();
        } else {
            rC = rDeltaT_->internal().data();
        }
    }
    // The moving phases (stationary ones keep their fractions); the void
    // fraction alphaVoid = 1 - sum of the stationary fractions bounds them,
    // and their effective flux is phiMoving = phi/upwind(phi, alphaVoid).
    std::vector<int> mv, solve;
    for (int i = 0; i < np; ++i)
        if (!phases_[I(i)].stationary) mv.push_back(i);
    for (int i : mv)
        if (i != of13Reference_) solve.push_back(i);
    const int nm = static_cast<int>(mv.size());
    for (Phase& ph : phases_) {
        ph.alpha->correctBoundaryConditions();
        if (ph.alpha0Lazy) {
            ph.alpha0B = ph.alpha->boundary().clone();
            ph.alpha0Lazy = false;
        }
    }
    const bool anyStill = nm != np;
    if (anyStill && of13Reference_ >= 0)
        io::refuse("foundationDialect",
                   "OpenFOAM 13 multiphaseEuler: a referencePhase with stationary phases is not "
                   "implemented yet");
    fv::volScalarField alphaVoid = calculated(ctx, "alphaVoid");
    {
        const SW o = wr(alphaVoid);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1); });
        for (const Phase& ph : phases_) {
            if (!ph.stationary) continue;
            const SP a = rd(*ph.alpha);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) - a(k, b); });
        }
    }
    // The ghost cells of coupled patches: upwind(phi, alphaVoid) on
    // processor faces reads the neighbour's value.
    if (ctx.nGhosts() > 0) alphaVoid.updateGhosts();
    fv::surfaceScalarField phiMovingF(ctx, "phiMoving", scalar(0));
    if (anyStill) {
        scalar* o = phiMovingF.values().data();
        const scalar* p = phi_->values().data();
        const scalar* avc = alphaVoid.internal().data();
        const scalar* avb = alphaVoid.boundary().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const scalar w = f < ni ? (p[f] >= 0 ? avc[v.m.owner[f]] : avc[v.m.neighbour[f]]) : avb[f - ni];
                o[f] = p[f] / w;
            });
    }
    const fv::surfaceScalarField& phi = anyStill ? phiMovingF : *phi_;
    // psiMax of the moving phases: min(alphaVoid, alphaMax) per cell.
    std::vector<Array<scalar>> psiMaxC(I(np));
    if (anyStill)
        for (int i : mv) {
            psiMaxC[I(i)] = Array<scalar>(nc);
            scalar* o = psiMaxC[I(i)].data();
            const scalar* av = alphaVoid.internal().data();
            const scalar mx = phases_[I(i)].alphaMax;
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = minS(av[c], mx); });
        }
    const auto psiMaxOf = [&](int i) { return anyStill ? psiMaxC[I(i)].data() : nullptr; };

    // Sp, Su: min(alpha, 1) div(phi) and the dilatation rates.
    bool dilatation = false;
    for (const Phase& ph : phases_) dilatation = dilatation || !ph.divU.empty();
    std::vector<Array<scalar>> Sp(I(np)), Su(I(np));
    {
        // (fvc::absolute(phi, U_i) on a moving mesh)
        const fv::volScalarField divPhi = fv::fvc::div(of13Absolute(*phi_));
        const scalar* dv = divPhi.internal().data();
        for (int i = 0; i < np; ++i) {
            Sp[I(i)] = Array<scalar>(nc);
            Su[I(i)] = Array<scalar>(nc);
            if (phases_[I(i)].stationary) continue;
            scalar* sp = Sp[I(i)].data();
            scalar* su = Su[I(i)].data();
            const scalar* a = phases_[I(i)].alpha->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    sp[c] = 0;
                    su[c] = minS(a[c], scalar(1)) * dv[c];
                });
            if (!dilatation) continue;
            Array<scalar> vDot(nc);
            scalar* vd = vDot.data();
            parallel_for(nc, VELA_LAMBDA(label c) { vd[c] = 0; });
            const scalar* di = phases_[I(i)].divU.empty() ? nullptr : phases_[I(i)].divU.data();
            for (int j = 0; j < np; ++j) {
                if (j == i) continue;
                const scalar* aj = phases_[I(j)].alpha->internal().data();
                const scalar* dj = phases_[I(j)].divU.empty() ? nullptr : phases_[I(j)].divU.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        if (di) vd[c] += aj[c] * di[c];
                        if (dj) vd[c] -= a[c] * dj[c];
                    });
            }
            const scalar vr = of13VDotResidualAlpha_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    if (vd[c] > 0) {
                        sp[c] -= vd[c] / maxS(scalar(1) - a[c], vr);
                        su[c] += vd[c] / maxS(scalar(1) - a[c], vr);
                    } else if (vd[c] < 0) {
                        sp[c] += vd[c] / maxS(a[c], vr);
                    }
                });
        }
    }

    for (int i = 0; i < np && of13Debug(); ++i)
        for (label pk = 0; pk < static_cast<label>(ctx.patches().size()); ++pk)
            of13Dbg(log_, "aB" + std::to_string(i) + std::to_string(pk),
                    phases_[I(i)].alpha->boundary().data() + (ctx.patches()[pk].start - ni), ctx.patches()[pk].size);
    for (int i = 0; i < np && of13Debug(); ++i) {
        of13Dbg(log_, "aSp" + std::to_string(i), Sp[I(i)].data(), nc);
        of13Dbg(log_, "aSu" + std::to_string(i), Su[I(i)].data(), nc);
    }
    // Boundary faces of each phase where the fraction is fixed (limitSumCorr),
    // rebuilt only when a patch's fixed state changes.
    std::vector<char> sig;
    for (int i = 0; i < np; ++i) {
        const fv::volScalarField& a = *phases_[I(i)].alpha;
        for (label p = 0; p < a.nPatches(); ++p) {
            const fv::PatchField<scalar>& pf = a.patchField(p);
            sig.push_back(pf.size() != 0 && of13AlphaFixed(pf) ? 1 : 0);
        }
    }
    const bool rebuildMasks = sig != of13AlphaFixedSig_ || of13FixedB_.size() != I(np);
    const bool of14 = io::foundationVersion() >= 14;
    std::vector<Array<scalar>>& fixedB = of13FixedB_;
    std::vector<int> patchFixedCount;
    if (rebuildMasks) {
        of13AlphaFixedSig_ = sig;
        fixedB.clear();
        fixedB.resize(I(np));
        const fv::volScalarField& a0 = *phases_[0].alpha;
        patchFixedCount.assign(static_cast<std::size_t>(a0.nPatches()), 0);
        of14ZeroFluxB_.clear();
        of14ZeroFluxB_.resize(I(np));
        for (int i = 0; i < np; ++i) {
            const fv::volScalarField& a = *phases_[I(i)].alpha;
            std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(0));
            std::vector<scalar> zf(static_cast<std::size_t>(nb), scalar(0));
            if (phases_[I(i)].stationary) {
                fixedB[I(i)] = Array<scalar>(h);
                of14ZeroFluxB_[I(i)] = Array<scalar>(zf);
                continue;
            }
            const std::vector<Vec3> ub =
                of14 && phases_[I(i)].U ? phases_[I(i)].U->boundary().toHost() : std::vector<Vec3>();
            for (label p = 0; p < a.nPatches(); ++p) {
                const fv::PatchField<scalar>& pf = a.patchField(p);
                bool fixedFlux = false;
                if (of14 && phases_[I(i)].U) {
                    // OpenFOAM 14: a phase's flux is fixed at zero on walls
                    // and on noSlip, slip, partialSlip and all-zero
                    // fixedValue velocity patches; MULES::limitSum counts
                    // it as fixed there.
                    const std::string ut = phases_[I(i)].U->patchField(p).type();
                    fixedFlux = isWallPatchType(ctx.patches()[static_cast<std::size_t>(p)].type) || ut == "noSlip" ||
                                ut == "slip" || ut == "partialSlip";
                    if (!fixedFlux && ut == "fixedValue") {
                        scalar sm[3] = {0, 0, 0};
                        const label st = pf.boundaryStart();
                        for (label k = 0; k < pf.size(); ++k) {
                            const Vec3& u = ub[static_cast<std::size_t>(st + k)];
                            sm[0] += u.x;
                            sm[1] += u.y;
                            sm[2] += u.z;
                        }
                        parallel::sum(sm, 3);
                        fixedFlux = sm[0] == 0 && sm[1] == 0 && sm[2] == 0;
                    }
                }
                if (fixedFlux) {
                    for (label k = 0; k < pf.size(); ++k) zf[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
                }
                if (pf.size() == 0 || !(fixedFlux || of13AlphaFixed(pf))) continue;
                ++patchFixedCount[static_cast<std::size_t>(p)];
                for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
            }
            fixedB[I(i)] = Array<scalar>(h);
            of14ZeroFluxB_[I(i)] = Array<scalar>(zf);
        }
    }
    // Per boundary face: 1 when every phase's fraction is fixed there (the
    // patch is skipped), else 0.
    Array<scalar>& allFixedB = of13AllFixedB_;
    if (rebuildMasks) {
        std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(0));
        const fv::volScalarField& a0 = *phases_[0].alpha;
        for (label p = 0; p < a0.nPatches(); ++p) {
            const fv::PatchField<scalar>& pf = a0.patchField(p);
            if (pf.size() == 0 || patchFixedCount[static_cast<std::size_t>(p)] < nm) continue;
            for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
        }
        allFixedB = Array<scalar>(h);
    }
    // MULES::limitSumCorr over the given corrections (all moving phases).
    const auto limitSumCorr = [&](std::vector<fv::surfaceScalarField>& corrs) {
        Of13CorrPtrs P{};
        for (int k = 0; k < nm; ++k) {
            P.c[k] = corrs[I(mv[I(k)])].values().data();
            P.f[k] = fixedB[I(mv[I(k)])].data();
        }
        const scalar* all = allFixedB.data();
        const int n = nm;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const bool bf = f >= ni;
                if (bf && (v.boundaryActive[f - ni] == 0 || all[f - ni] != 0)) return;
                scalar sumFixed = 0, sumPos = 0, sumNeg = 0;
                for (int i = 0; i < n; ++i) {
                    const scalar x = P.c[i][f];
                    if (bf && P.f[i][f - ni] != 0) {
                        sumFixed += x;
                        continue;
                    }
                    if (x > 0)
                        sumPos += x;
                    else
                        sumNeg += x;
                }
                const scalar sum = sumPos + sumNeg;
                if (sum > 0 && sumPos > kOf13VSmall) {
                    const scalar lambda = bf ? -(sumNeg + sumFixed) / sumPos : -sumNeg / sumPos;
                    for (int i = 0; i < n; ++i) {
                        if (bf && P.f[i][f - ni] != 0) continue;
                        if (P.c[i][f] > 0) P.c[i][f] *= lambda;
                    }
                } else if (sum < 0 && sumNeg < -kOf13VSmall) {
                    const scalar lambda = bf ? -(sumPos + sumFixed) / sumNeg : -sumPos / sumNeg;
                    for (int i = 0; i < n; ++i) {
                        if (bf && P.f[i][f - ni] != 0) continue;
                        if (P.c[i][f] < 0) P.c[i][f] *= lambda;
                    }
                }
            });
    };
    // upwind(phi).flux(alpha): internal faces, boundary faces phi_b alpha_b.
    const auto upwindFlux = [&](const fv::surfaceScalarField& fl, const fv::volScalarField& a,
                                fv::surfaceScalarField& out) {
        scalar* o = out.values().data();
        const scalar* p = fl.values().data();
        const scalar* ai = a.internal().data();
        const scalar* ab = a.boundary().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                if (f < ni)
                    o[f] = p[f] * (p[f] >= 0 ? ai[v.m.owner[f]] : ai[v.m.neighbour[f]]);
                else
                    o[f] = p[f] * ab[f - ni];
            });
    };
    // OpenFOAM 14 holds a phase's flux at 0 on its zeroFixedValue faces.
    const auto zeroFixedFlux = [&](int i, fv::surfaceScalarField& fl) {
        if (!of14 || nb == 0 || of14ZeroFluxB_.size() != I(np)) return;
        scalar* o = fl.values().data();
        const scalar* z = of14ZeroFluxB_[I(i)].data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (z[b] != 0) o[ni + b] = 0;
            });
    };
    // implicitPhasePressure (once a pressure corrector has made rAs): the
    // explicit phase-pressure diffusion fluxes alphaDByAf snGrad(alpha,
    // bounded) magSf of the start fractions, added to the phase fluxes.
    const bool implicitPP = implicitPhasePressure_ && !of13rAs_.empty();
    const fv::SnGradScheme bsn = schemes_.snGrad("bounded");
    std::vector<fv::surfaceScalarField> alphaPhiDByA;
    if (implicitPP) {
        fv::surfaceScalarField D(ctx, "alphaDByAf", scalar(0));
        of13AlphaDByAf(D);
        const scalar* d = D.values().data();
        for (int i = 0; i < np; ++i) {
            const fv::volScalarField& a = *phases_[I(i)].alpha;
            const fv::surfaceScalarField sg = fv::fvc::snGrad(a, bsn, schemes_.grad("grad(" + a.name() + ")"));
            alphaPhiDByA.emplace_back(ctx, "alphaPhiDByA", scalar(0));
            scalar* o = alphaPhiDByA.back().values().data();
            const scalar* g = sg.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = d[f] * g[f] * v.m.magSf[f]; });
        }
    }

    const auto reportFraction = [&](const Phase& ph, const char* what) {
        const scalar* a = ph.alpha->internal().data();
        const scalar* V = v.m.V;
        const scalar sv = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return V[c]; }));
        const scalar sa = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return V[c] * a[c]; }));
        const scalar mx = parallel::max(
            parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return a[c]; }, std::numeric_limits<scalar>::lowest()));
        log_ << ph.name << what << num(sa / sv) << ' ' << num(minOf(nc, a)) << ' ' << num(mx) << "\n";
    };
    // Sub-cycles: each starts from the fractions of the last.
    std::vector<fv::surfaceScalarField> alphaPhiSum;
    for (int i = 0; i < np; ++i) alphaPhiSum.emplace_back(ctx, "alphaPhiSum", scalar(0));
    std::vector<Array<scalar>> psi0(I(np));
    // OpenFOAM's subCycleFields: from the second sub-step on the fractions
    // store their old levels again, so an existing old-old level takes the
    // old one (the fractions at the start of the sub-step before); only the
    // old level is restored afterwards (backward ddt reads the old-old one).
    std::vector<Array<scalar>> subStartPrev(I(np));
    for (label sub = 1; sub <= nSub; ++sub) {
        if (bw_ && nSub > 1)
            for (int i = 0; i < np; ++i) {
                Phase& ph = phases_[I(i)];
                if (!ph.alpha00.has) continue;
                if (sub == 1) {
                    subStartPrev[I(i)] = ph.alpha0.clone();
                } else {
                    ph.alpha00.v = std::move(subStartPrev[I(i)]);
                    subStartPrev[I(i)] = ph.alpha->internal().clone();
                }
            }
        for (int i : mv) psi0[I(i)] = sub == 1 ? phases_[I(i)].alpha0.clone() : phases_[I(i)].alpha->internal().clone();
        // MULESCorr: a bounded implicit prediction of every solved fraction
        // (Euler ddt + upwind convection by the mixture flux, with the
        // sources), whose fluxes the corrector then corrects.
        std::vector<Array<scalar>> alphaPreds(I(np)), alphaPredsB(I(np));
        std::vector<fv::surfaceScalarField> alphaPhiPreds;
        if (of13MulesCorr_) {
            for (int i = 0; i < np; ++i) alphaPhiPreds.emplace_back(ctx, "alphaPhiPred", scalar(0));
            const fv::DivScheme up = fv::parseDivScheme("Gauss upwind");
            for (int i : solve) {
                Phase& ph = phases_[I(i)];
                fv::volScalarField& a = *ph.alpha;
                fv::fvScalarMatrix M = fv::fvm::div(phi, a, up);
                {
                    scalar* Dg = M.ldu().diag().data();
                    scalar* S = M.source().data();
                    const scalar* a0 = psi0[I(i)].data();
                    const scalar* sp = Sp[I(i)].data();
                    const scalar* su = Su[I(i)].data();
                    const scalar rs = rDtSub;
                    const scalar* rc = rC;
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar r = rc ? rc[c] : rs;
                            Dg[c] += (r - sp[c]) * v.m.V[c];
                            S[c] += (r * a0[c] + su[c]) * v.m.V[c];
                        });
                }
                logSolve(M.solve(linearSolver(finalIter ? a.name() + "Final" : a.name())));
                alphaPreds[I(i)] = a.internal().clone();
                alphaPredsB[I(i)] = a.boundary().clone();
                const auto fl = M.flux();
                const scalar* x = fl.values().data();
                scalar* o = alphaPhiPreds[I(i)].values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = x[f]; });
                reportFraction(ph, " predicted fraction, min, max = ");
            }
            if (of13Reference_ >= 0) {
                of13ReferenceAlpha(solve);
                const int rf = of13Reference_;
                alphaPreds[I(rf)] = phases_[I(rf)].alpha->internal().clone();
                alphaPredsB[I(rf)] = phases_[I(rf)].alpha->boundary().clone();
                scalar* o = alphaPhiPreds[I(rf)].values().data();
                const scalar* p = phi.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = p[f]; });
                for (int i : solve) {
                    const scalar* x = alphaPhiPreds[I(i)].values().data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= x[f]; });
                }
            }
            for (int i : solve) {
                scalar* o = alphaPhiSum[I(i)].values().data();
                const scalar* x = alphaPhiPreds[I(i)].values().data();
                const bool firstSub = sub == 1;
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = firstSub ? x[f] : o[f] + x[f]; });
                // OpenFOAM 14: the phase flux's zeroFixedValue faces ignore it.
                zeroFixedFlux(i, alphaPhiSum[I(i)]);
            }
        }
        for (label acorr = 0; acorr < nAlphaCorr_; ++acorr) {
            std::vector<fv::surfaceScalarField> alphaPhis, alphaPhiBDs;
            for (int i = 0; i < np; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) {
                    // Placeholders keep the per-phase indexing; never used.
                    alphaPhis.emplace_back(ctx, "alphaPhi." + ph.name, scalar(0));
                    if (boundedPredictor) alphaPhiBDs.emplace_back(ctx, "alphaPhiBD." + ph.name, scalar(0));
                    continue;
                }
                fv::volScalarField& a = *ph.alpha;
                const fv::DivScheme ds = schemes_.div("div(phi," + a.name() + ")");
                const auto af = fv::fvc::interpolate(*ph.phi, a, ds.interp, schemes_.divGrad(ds, a.name()));
                alphaPhis.emplace_back(ctx, "alphaPhi." + ph.name, scalar(0));
                scalar* o = alphaPhis.back().values().data();
                const scalar* p = ph.phi->values().data();
                const scalar* x = af.values().data();
                const scalar* ab = a.boundary().data();
                // flux(phi_i, alpha_i), then correctInflowOutflow on the
                // boundary faces (phi_i alpha_i).
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) {
                            o[f] = 0;
                            return;
                        }
                        o[f] = f < ni ? p[f] * x[f] : p[f] * ab[f - ni];
                    });
                // Interface compression with every other phase of a pair with
                // a cAlpha (internal faces: correctInflowOutflow resets the
                // boundary to phi_i alpha_i).
                for (int j = 0; j < np; ++j)
                    if (j != i) of13Compression(i, j, alphaPhis.back());
                // The phase-pressure diffusion flux (internal faces:
                // correctInflowOutflow resets the boundary).
                if (implicitPP) {
                    scalar* h = alphaPhis.back().values().data();
                    const scalar* x = alphaPhiDByA[I(i)].values().data();
                    parallel_for(ni, VELA_LAMBDA(label f) { h[f] += x[f]; });
                }
                zeroFixedFlux(i, alphaPhis.back());
                if (boundedPredictor) {
                    alphaPhiBDs.emplace_back(ctx, "alphaPhiBD." + ph.name, scalar(0));
                    upwindFlux(*ph.phi, a, alphaPhiBDs.back());
                    scalar* bd = alphaPhiBDs.back().values().data();
                    const scalar* hb = alphaPhis.back().values().data();
                    if (nb > 0)
                        parallel_for(
                            nb, VELA_LAMBDA(label b) { bd[ni + b] = hb[ni + b]; });
                }
            }
            std::vector<fv::surfaceScalarField>& lim = boundedPredictor ? alphaPhiBDs : alphaPhis;
            if (of13MulesCorr_) {
                // The bounded (or high-order) flux corrections over the
                // implicit prediction: limitCorr, limitSumCorr, correct.
                for (int i : mv) {
                    Phase& ph = phases_[I(i)];
                    scalar* o = lim[I(i)].values().data();
                    const scalar* x = alphaPhiPreds[I(i)].values().data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= x[f]; });
                    // OpenFOAM 14: the correction set by == stays as it is on
                    // the zeroFixedValue faces (they ignore limitCorr's *=).
                    const bool keepZf = of14 && nb > 0 && of14ZeroFluxB_.size() == I(np);
                    Array<scalar> zfKeep;
                    if (keepZf) zfKeep = lim[I(i)].values().clone();
                    fv::mules::limitCorrector(*ph.alpha, rDtSub, alphaPhiPreds[I(i)], lim[I(i)], ph.alphaMax, scalar(0),
                                              boundedPredictor ? ctrlBD : ctrl, Sp[I(i)].data(), psiMaxOf(i), rC);
                    if (keepZf) {
                        const scalar* z = of14ZeroFluxB_[I(i)].data();
                        const scalar* kp = zfKeep.data();
                        parallel_for(
                            nb, VELA_LAMBDA(label b) {
                                if (z[b] != 0) o[ni + b] = kp[ni + b];
                            });
                    }
                }
                limitSumCorr(lim);
                for (int i : solve) {
                    Phase& ph = phases_[I(i)];
                    log_ << "MULES: Correcting " << ph.alpha->name() << "\n";
                    fv::mules::correctUnlimited(*ph.alpha, rDtSub, lim[I(i)], Sp[I(i)].data(), rC);
                }
            }
            // MULES::limit(..., returnCorr false) of every moving phase.
            for (int i : mv) {
                if (of13MulesCorr_) break;
                Phase& ph = phases_[I(i)];
                fv::surfaceScalarField& ap = lim[I(i)];
                // psiPhi = phiBD + lambda (psiPhi - phiBD), phiBD the
                // mixture's upwind flux (phi alpha_b on boundary faces).
                fv::surfaceScalarField bd(ctx, "phiBD", scalar(0));
                upwindFlux(phi, *ph.alpha, bd);
                fv::mules::limitCorrBD(*ph.alpha, psi0[I(i)], rDtSub, bd, ap, ph.alphaMax, scalar(0),
                                       boundedPredictor ? ctrlBD : ctrl, Sp[I(i)].data(), Su[I(i)].data(), psiMaxOf(i),
                                       rC);
                scalar* o = ap.values().data();
                const scalar* b = bd.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) return;
                        o[f] = b[f] + o[f];
                    });
                zeroFixedFlux(i, ap);
            }
            for (int i : mv)
                if (of13Debug()) {
                    of13Dbg(log_, "aLim" + std::to_string(i), lim[I(i)].values().data(), ni);
                    of13Dbg(log_, "aHO" + std::to_string(i), alphaPhis[I(i)].values().data(), ni);
                }
            // MULES::limitSum(alphas, fluxes, phi): about the mixture's upwind fluxes.
            if (!of13MulesCorr_) {
                std::vector<fv::surfaceScalarField> ups;
                for (int i = 0; i < np; ++i) ups.emplace_back(ctx, "phiBD", scalar(0));
                for (int i : mv) {
                    upwindFlux(phi, *phases_[I(i)].alpha, ups[I(i)]);
                    scalar* o = lim[I(i)].values().data();
                    const scalar* u = ups[I(i)].values().data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= u[f]; });
                }
                limitSumCorr(lim);
                for (int i : mv) {
                    scalar* o = lim[I(i)].values().data();
                    const scalar* u = ups[I(i)].values().data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] += u[f]; });
                }
            }
            for (int i : mv)
                if (of13Debug()) of13Dbg(log_, "aLimS" + std::to_string(i), lim[I(i)].values().data(), ni);
            for (int i : solve) {
                if (of13MulesCorr_) break;
                Phase& ph = phases_[I(i)];
                log_ << "MULES: Solving for " << ph.alpha->name() << "\n";
                fv::mules::explicitUpdate(*ph.alpha, psi0[I(i)], rDtSub, lim[I(i)], Sp[I(i)].data(), Su[I(i)].data(),
                                          rC);
            }
            const auto referenceFromOthers = [&] { of13ReferenceAlpha(solve); };
            referenceFromOthers();
            if (boundedPredictor) {
                // limitSum(alphaPhis HO), then the HO corrections over the
                // bounded fluxes, limited (limitCorr), limitSumCorr, correct.
                {
                    std::vector<fv::surfaceScalarField> ups;
                    for (int i = 0; i < np; ++i) ups.emplace_back(ctx, "phiBD", scalar(0));
                    for (int i : mv) {
                        upwindFlux(phi, *phases_[I(i)].alpha, ups[I(i)]);
                        scalar* o = alphaPhis[I(i)].values().data();
                        const scalar* u = ups[I(i)].values().data();
                        parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= u[f]; });
                    }
                    limitSumCorr(alphaPhis);
                    for (int i : mv) {
                        scalar* o = alphaPhis[I(i)].values().data();
                        const scalar* u = ups[I(i)].values().data();
                        parallel_for(nf, VELA_LAMBDA(label f) { o[f] += u[f]; });
                    }
                }
                for (int i : mv) {
                    scalar* o = alphaPhis[I(i)].values().data();
                    const scalar* b = alphaPhiBDs[I(i)].values().data();
                    const scalar* pr = of13MulesCorr_ ? alphaPhiPreds[I(i)].values().data() : nullptr;
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (pr)
                                o[f] -= pr[f] + b[f];
                            else
                                o[f] -= b[f];
                        });
                }
                for (int i : mv) {
                    Phase& ph = phases_[I(i)];
                    fv::mules::limitCorrector(*ph.alpha, rDtSub,
                                              of13MulesCorr_ ? alphaPhiPreds[I(i)] : alphaPhiBDs[I(i)], alphaPhis[I(i)],
                                              ph.alphaMax, scalar(0), ctrl, Sp[I(i)].data(), psiMaxOf(i), rC);
                }
                for (int i : mv)
                    if (of13Debug()) {
                        of13Dbg(log_, "aCorr" + std::to_string(i), alphaPhis[I(i)].values().data(), ni);
                        of13Dbg(log_, "aEx" + std::to_string(i), phases_[I(i)].alpha->internal().data(), nc);
                    }
                limitSumCorr(alphaPhis);
                for (int i : mv)
                    if (of13Debug()) of13Dbg(log_, "aCorrS" + std::to_string(i), alphaPhis[I(i)].values().data(), ni);
                for (int i : solve) {
                    Phase& ph = phases_[I(i)];
                    log_ << "MULES: Correcting " << ph.alpha->name() << "\n";
                    fv::mules::correctUnlimited(*ph.alpha, rDtSub, alphaPhis[I(i)], Sp[I(i)].data(), rC);
                }
            }
            // The implicit phase-pressure diffusion: ddt(alpha) - ddt0
            // - laplacian(alphaDByAf, alpha, bounded) with the current
            // fractions; its flux goes to the phase flux.
            if (implicitPP) {
                fv::surfaceScalarField D(ctx, "alphaDByAf", scalar(0));
                of13AlphaDByAf(D);
                if (!of13PPSolver_) {
                    const io::Dictionary sd = io::solverDict(case_.fvSolution(), "alpha");
                    const io::Dictionary* pd = sd.findDict("phasePressure");
                    of13PPSolver_ = linalg::makeSolver(fv::solverControls(pd ? *pd : sd));
                }
                for (int i : solve) {
                    Phase& ph = phases_[I(i)];
                    fv::volScalarField& a = *ph.alpha;
                    fv::fvScalarMatrix M(a);
                    {
                        scalar* Dg = M.ldu().diag().data();
                        scalar* S = M.source().data();
                        const scalar* ac = a.internal().data();
                        const scalar* a0 = psi0[I(i)].data();
                        const scalar rs = rDtSub;
                        const scalar* rc = rC;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar r = rc ? rc[c] : rs;
                                Dg[c] = r * v.m.V[c];
                                S[c] = r * a0[c] * v.m.V[c];
                                S[c] += v.m.V[c] * (r * (ac[c] - a0[c]));
                            });
                    }
                    M -= fv::fvm::laplacian(D, a, schemes_.laplacian("bounded"), schemes_.grad("grad(" + a.name() + ")"));
                    logSolve(M.solve(*of13PPSolver_));
                    const auto fl = M.flux();
                    const scalar* x = fl.values().data();
                    scalar* o = alphaPhis[I(i)].values().data();
                    if (of13MulesCorr_ && of14 && nb > 0 && of14ZeroFluxB_.size() == I(np)) {
                        // OpenFOAM 14: += leaves the correction set by == on
                        // the zeroFixedValue faces as it is.
                        const scalar* z = of14ZeroFluxB_[I(i)].data();
                        parallel_for(
                            nf, VELA_LAMBDA(label f) {
                                if (f < ni || z[f - ni] == 0) o[f] += x[f];
                            });
                    } else {
                        parallel_for(nf, VELA_LAMBDA(label f) { o[f] += x[f]; });
                        zeroFixedFlux(i, alphaPhis[I(i)]);
                    }
                }
            }
            for (int i : solve) reportFraction(phases_[I(i)], " fraction, min, max = ");
            referenceFromOthers();
            if (of13Reference_ < 0 && of13Clip_) {
                Array<scalar> sum(nc);
                scalar* s = sum.data();
                parallel_for(nc, VELA_LAMBDA(label c) { s[c] = 0; });
                for (int i : mv) {
                    const scalar* a = phases_[I(i)].alpha->internal().data();
                    parallel_for(nc, VELA_LAMBDA(label c) { s[c] += a[c]; });
                }
                const scalar* av = alphaVoid.internal().data();
                for (int i : mv) {
                    scalar* a = phases_[I(i)].alpha->internal().data();
                    parallel_for(nc, VELA_LAMBDA(label c) { a[c] *= av[c] / s[c]; });
                }
            }
            if (of13MulesCorr_) {
                // Relax the fractions towards the prediction and accumulate
                // the relaxed flux corrections (the semi-implicit form).
                const scalar rx = of13MulesCorrRelax_;
                for (int i : mv) {
                    Phase& ph = phases_[I(i)];
                    scalar* a = ph.alpha->internal().data();
                    scalar* ap = alphaPreds[I(i)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            a[c] += (1 - rx) * (ap[c] - a[c]);
                            ap[c] = a[c];
                        });
                    // The boundary values too, except where the condition
                    // ignores += (OpenFOAM's fixedValue and mixed patch
                    // fields, inletOutlet included).
                    fv::volScalarField& af = *ph.alpha;
                    {
                        const Array<scalar> keep = af.boundary().clone();
                        scalar* fb = af.boundary().data();
                        const scalar* pb = alphaPredsB[I(i)].data();
                        parallel_for(
                            af.boundary().size(), VELA_LAMBDA(label k) { fb[k] += (1 - rx) * (pb[k] - fb[k]); });
                        of13KeepUnassignable(af, keep);
                    }
                    alphaPredsB[I(i)] = af.boundary().clone();
                    scalar* o = alphaPhiSum[I(i)].values().data();
                    scalar* pr = alphaPhiPreds[I(i)].values().data();
                    const scalar* b = boundedPredictor ? alphaPhiBDs[I(i)].values().data() : nullptr;
                    const scalar* h = alphaPhis[I(i)].values().data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            const scalar inc = b ? rx * (b[f] + h[f]) : rx * h[f];
                            o[f] += inc;
                            pr[f] += inc;
                        });
                    zeroFixedFlux(i, alphaPhiSum[I(i)]);
                }
            } else if (acorr == nAlphaCorr_ - 1) {
                for (int i : mv) {
                    scalar* o = alphaPhiSum[I(i)].values().data();
                    const scalar* b = boundedPredictor ? alphaPhiBDs[I(i)].values().data() : nullptr;
                    const scalar* h = alphaPhis[I(i)].values().data();
                    const bool firstSub = sub == 1;
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (b) {
                                o[f] = firstSub ? b[f] : o[f] + b[f];
                                o[f] += h[f];
                            } else {
                                o[f] = firstSub ? h[f] : o[f] + h[f];
                            }
                        });
                }
            }
        }
    }
    for (int i : mv)
        if (of13Debug()) {
            of13Dbg(log_, "aFin" + std::to_string(i), phases_[I(i)].alpha->internal().data(), nc);
            of13Dbg(log_, "aPhiSum" + std::to_string(i), alphaPhiSum[I(i)].values().data(), ni);
        }
    const scalar rn = static_cast<scalar>(nSub);
    for (int i : solve) {
        Phase& ph = phases_[I(i)];
        scalar* o = ph.alphaPhi->values().data();
        const scalar* s = alphaPhiSum[I(i)].values().data();
        if (nSub > 1)
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = s[f] / rn; });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = s[f]; });
    }
    const auto setAlphaRhoPhi = [&](Phase& ph) {
        const auto rf = fv::fvc::interpolate(*ph.thermo->rhoField());
        const scalar* r = rf.values().data();
        const scalar* ap = ph.alphaPhi->values().data();
        scalar* o = ph.alphaRhoPhi->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ap[f] : scalar(0); });
    };
    for (int i : solve) {
        Phase& ph = phases_[I(i)];
        setAlphaRhoPhi(ph);
        if (of13Clip_) {
            // alpha.maxMin(0, alphaMax), boundary values included except
            // where the condition ignores assignment (fixedValue, mixed).
            const Array<scalar> keep = ph.alpha->boundary().clone();
            const SW a = wr(*ph.alpha);
            const scalar mx = ph.alphaMax;
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { a(k, b) = minS(maxS(a(k, b), scalar(0)), mx); });
            of13KeepUnassignable(*ph.alpha, keep);
        }
    }
    if (of13Reference_ >= 0) {
        Phase& r = phases_[I(of13Reference_)];
        scalar* o = r.alphaPhi->values().data();
        // OpenFOAM 14: alphaPhi = phi_ and -= leave the reference phase's
        // zeroFixedValue faces at their old values.
        const bool keepZf = of14 && nb > 0 && of14ZeroFluxB_.size() == I(np);
        Array<scalar> zfKeep;
        if (keepZf) zfKeep = r.alphaPhi->values().clone();
        const scalar* p = phi.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = p[f]; });
        for (int i : solve) {
            const scalar* a = phases_[I(i)].alphaPhi->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] -= a[f]; });
        }
        if (keepZf) {
            const scalar* z = of14ZeroFluxB_[I(of13Reference_)].data();
            const scalar* kp = zfKeep.data();
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (z[b] != 0) o[ni + b] = kp[ni + b];
                });
        }
        setAlphaRhoPhi(r);
        of13ReferenceAlpha(solve);
    }
    profileMark("alpha equation");
}

// ============================================================== momentum

void TwoPhaseEulerSolver::of13Momentum(bool finalIter) {
    // MovingPhaseModel::UEqn: fvm::ddt(alpha, rho, U) + fvm::div(alphaRhoPhi,
    // U) + fvm::SuSp(-contErr, U) + divDevTau(U), relaxed; the interfacial
    // terms enter through the pressure corrector (assembleMomentum leaves
    // them out under of13_). momentumPredictor is off in the cases covered:
    // the matrices only give A and H.
    const label nc = ctx_->nCells();
    Array<scalar> zero(nc);
    scalar* z = zero.data();
    parallel_for(nc, VELA_LAMBDA(label c) { z[c] = scalar(0); });
    log_ << "Constructing momentum equations\n";
    for (int i = 0; i < nPhases() && of13Debug(); ++i) {
        const Phase& ph = phases_[static_cast<std::size_t>(i)];
        const std::string s = std::to_string(i);
        fv::volScalarField d = calculated(*ctx_, "d");
        phaseDiameter(i, d);
        of13Dbg(log_, "mA" + s, ph.alpha->internal().data(), nc);
        of13Dbg(log_, "mRho" + s, ph.thermo->rhoField()->internal().data(), nc);
        of13Dbg(log_, "mU" + s, ph.U->internal().data(), nc);
        of13Dbg(log_, "mPhi" + s, ph.phi->values().data(), ctx_->nInternalFaces());
        of13Dbg(log_, "mD" + s, d.internal().data(), nc);
        of13Dbg(log_, "mT" + s, ph.thermo->T().internal().data(), nc);
        of13Dbg(log_, "mMu" + s, ph.thermo->mu().internal().data(), nc);
        if (!ph.contErr.empty()) of13Dbg(log_, "mCE" + s, ph.contErr.data(), nc);
        of13Dbg(log_, "mARP" + s, ph.alphaRhoPhi->values().data(), ctx_->nInternalFaces());
        of13Dbg(log_, "mAP" + s, ph.alphaPhi->values().data(), ctx_->nInternalFaces());
        of13Dbg(log_, "mU0" + s, ph.U->oldTime().data(), nc);
    }
    for (Phase& ph : phases_)
        if (!ph.stationary) ph.U->updateCoeffs();
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (ph.stationary) continue;
        assembleMomentum(i, zero, zero, finalIter);
        // (assembleMomentum adds MRF.DDt(alpha rho, U) with the zero Vm.)
        ph.U->correctBoundaryConditions();
        // OpenFOAM's first step uses the evaluated U boundary values as the
        // old ones, not a case file's value entry that differs from the
        // evaluated condition (pressureInletOutletVelocity).
        if (!of13U0BEvaluated_) ph.U0B = ph.U->boundary().clone();
    }
    of13U0BEvaluated_ = true;
    profileMark("momentum");
}

// ============================================================== energy

void TwoPhaseEulerSolver::of13Energy(bool finalIter) {
    // energyPredictor: the heat transfer of every interface first (with the
    // temperatures before any solve), then per thermal phase heEqn ==
    // heatTransfer, relaxed and solved; then correctThermo and the
    // continuity errors.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const RDt rDt = rdt();
    const int np = nPhases();
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    for (int i = 0; i < np; ++i)
        if (!phases_[I(i)].isothermalPhase) updatePhaseEnergyBoundaries(i);
    // The heat-transfer matrices: diagonal hD (+= V Hs/Cpv) and source hS
    // (+= V (Hs (T_j - T_i) + Hs/Cpv he)), as they enter heEqn == HT.
    std::vector<Array<scalar>> hD(I(np)), hS(I(np));
    std::vector<std::unique_ptr<fv::volScalarField>> cpv(I(np));
    for (int i = 0; i < np; ++i) {
        const Phase& ph = phases_[I(i)];
        if (ph.isothermalPhase) continue;
        cpv[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "Cpv." + ph.name));
        phaseCp(i, *cpv[I(i)], true);
        const Array<scalar>& st = ph.thermo->storedCpv();
        if (st.size() == nc) cpv[I(i)]->internal() = st.clone();
        // Enthalpy: Cpv = Cp, whose boundary values also stay as of the
        // last correct().
        const Array<scalar>& sb = ph.thermo->storedCpBoundary();
        if (ph.thermo->he().name()[0] == 'h' && !sb.empty()) cpv[I(i)]->boundary() = sb.clone();
        hD[I(i)] = Array<scalar>(nc);
        hS[I(i)] = Array<scalar>(nc);
        scalar* d = hD[I(i)].data();
        scalar* s = hS[I(i)].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                d[c] = 0;
                s[c] = 0;
            });
    }
    for (const MPair& pr : mpairs_) {
        if (pr.htSided) {
            // Two-resistance: HEff (T_j - T_i) + H_i/Cpv he - fvm::Sp(H_i/Cpv, he),
            // HEff = H_a H_b/(H_a + H_b).
            Array<scalar> Ha, Hb;
            of13SideHeatTransfer(pr, pr.a, scalar(-1), Ha);
            of13SideHeatTransfer(pr, pr.b, scalar(-1), Hb);
            for (int side = 0; side < 2; ++side) {
                const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
                const Phase& pi = phases_[I(i)];
                if (pi.isothermalPhase) continue;
                const Phase& pj = phases_[I(j)];
                scalar* d = hD[I(i)].data();
                scalar* s = hS[I(i)].data();
                const scalar* ha = Ha.data();
                const scalar* hb = Hb.data();
                const scalar* hi = side == 0 ? ha : hb;
                const scalar* Tj = pj.thermo->T().internal().data();
                const scalar* Ti = pi.thermo->T().internal().data();
                const scalar* he = pi.thermo->he().internal().data();
                const scalar* cv = cpv[I(i)]->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar hEff = ha[c] * hb[c] / (ha[c] + hb[c]);
                        const scalar x = hi[c] / cv[c];
                        d[c] += V * x;
                        s[c] += V * (hEff * (Tj[c] - Ti[c]) + x * he[c]);
                    });
            }
            continue;
        }
        if (!(pr.ht[0] || pr.ht[1])) continue;
        Array<scalar> H;
        of13HeatTransfer(pr, H);
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            const Phase& pi = phases_[I(i)];
            if (pi.isothermalPhase) continue;
            const Phase& pj = phases_[I(j)];
            scalar* d = hD[I(i)].data();
            scalar* s = hS[I(i)].data();
            const scalar* h = H.data();
            const scalar* aj = pj.alpha->internal().data();
            const scalar raj = pj.residualAlpha;
            const scalar* Tj = pj.thermo->T().internal().data();
            const scalar* Ti = pi.thermo->T().internal().data();
            const scalar* he = pi.thermo->he().internal().data();
            const scalar* cv = cpv[I(i)]->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar Hs = (aj[c] / maxS(aj[c], raj)) * h[c];
                    const scalar x = Hs / cv[c];
                    d[c] += V * x;
                    s[c] += V * (Hs * (Tj[c] - Ti[c]) + x * he[c]);
                });
        }
    }
    const Vec3 g = g_;
    for (int i = 0; i < np; ++i) {
        Phase& ph = phases_[I(i)];
        if (ph.isothermalPhase) continue;
        thermo::FluidThermo& th = *ph.thermo;
        fv::volScalarField& he = th.he();
        const bool enthalpy = th.properties().energy == thermo::ThermoProperties::sensibleEnthalpy;
        const std::string hn = (enthalpy ? "h." : "e.") + ph.name;
        const bool solid = ph.solidThermal;
        if (!solid) createK2412(i);
        const fv::GradScheme gs = schemes_.grad("grad(" + hn + ")");
        fv::fvScalarMatrix M = [&] {
            // SolidThermalPhaseModel::heEqn: fvm::ddt(alpha, rho, he) +
            // divq(he) == alpha Qdot (no transport, no pressure work).
            if (solid) return fv::fvScalarMatrix(he);
            const fv::DivScheme ds = schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + hn + ")");
            return fv::fvm::div(*ph.alphaRhoPhi, he, ds, of13DivGrad(schemes_, ds, hn));
        }();
        if (of13Debug()) {
            const std::string si = std::to_string(i);
            of13Dbg(log_, "eDU" + si, M.ldu().upper().data(), ctx.nInternalFaces());
            of13Dbg(log_, "eDL" + si, M.ldu().lower().data(), ctx.nInternalFaces());
            of13Dbg(log_, "eDD" + si, M.ldu().diag().data(), nc);
            const auto gh = fv::fvc::grad(he, gs);
            of13Dbg(log_, "eGH" + si, gh.internal().data(), nc);
        }
        if (solid) {
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* a0 = ph.alpha0.data();
            const scalar* r = th.rhoField()->internal().data();
            const scalar* r0 = ph.rho0.data();
            const scalar* h0 = he.oldTime().data();
            if (bw_) {
                Phase& pm = phases_[I(i)];
                const BwCoef w = bwCoef(pm.he00.has);
                const scalar* h00 = pm.he00.use(he.oldTime());
                const scalar* a00 = pm.alpha00.use(pm.alpha0);
                const scalar* r00 = pm.rho00.use(pm.rho0);
                const scalar cr = w.c * rDt.s, rd = rDt.s;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] = cr * a[c] * r[c] * V + D[c];
                        S[c] = (rd * V) * (w.c0 * a0[c] * r0[c] * h0[c] - w.c00 * a00[c] * r00[c] * h00[c]) + S[c];
                    });
            } else {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                        S[c] = rDt[c] * a0[c] * r0[c] * h0[c] * V + S[c];
                    });
            }
        }
        if (!solid) {
            const auto divK = [&] {
                const fv::DivScheme ds = schemes_.div("div(" + ph.alphaRhoPhi->name() + ",K." + ph.name + ")");
                return fv::fvc::div(*ph.alphaRhoPhi, *ph.K, ds, of13DivGrad(schemes_, ds, "K." + ph.name));
            }();
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* a = ph.alpha->internal().data();
                const scalar* a0 = ph.alpha0.data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* r0 = ph.rho0.data();
                const scalar* h0 = he.oldTime().data();
                const scalar* ce = ph.contErr.data();
                const scalar* k = ph.K->internal().data();
                const scalar* k0 = ph.K0.data();
                const scalar* dk = divK.internal().data();
                if (bw_) {
                    // backward: fvm::ddt(alpha, rho, he) weighted by he's old
                    // levels, fvc::ddt(alpha, rho, K) by K's.
                    Phase& pm = phases_[I(i)];
                    const BwCoef w = bwCoef(pm.he00.has);
                    const BwCoef wk = bwCoef(pm.K00.has);
                    const scalar* h00 = pm.he00.use(he.oldTime());
                    const scalar* a00 = pm.alpha00.use(pm.alpha0);
                    const scalar* r00 = pm.rho00.use(pm.rho0);
                    const scalar* k00 = pm.K00.use(pm.K0);
                    const scalar cr = w.c * rDt.s, rd = rDt.s;
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar V = v.m.V[c];
                            D[c] = cr * a[c] * r[c] * V + D[c];
                            S[c] = (rd * V) * (w.c0 * a0[c] * r0[c] * h0[c] - w.c00 * a00[c] * r00[c] * h00[c]) + S[c];
                            D[c] -= V * ce[c];
                            const scalar ddtK = rd * (wk.c * a[c] * r[c] * k[c] - wk.c0 * a0[c] * r0[c] * k0[c] +
                                                      wk.c00 * a00[c] * r00[c] * k00[c]);
                            S[c] -= V * ddtK;
                            S[c] -= V * dk[c];
                            S[c] += V * (ce[c] * k[c]);
                        });
                } else
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar V = v.m.V[c];
                            D[c] = rDt[c] * a[c] * r[c] * V + D[c];
                            S[c] = rDt[c] * a0[c] * r0[c] * h0[c] * V + S[c];
                            D[c] -= V * ce[c];
                            const scalar ddtK = rDt[c] * (a[c] * r[c] * k[c] - a0[c] * r0[c] * k0[c]);
                            S[c] -= V * ddtK;
                            S[c] -= V * dk[c];
                            S[c] += V * (ce[c] * k[c]);
                        });
            }
        }
        {
            // + divq: - fvm::laplacian(alpha (kappa/Cpv), he) (unityLewisFourier),
            // - fvm::laplacian(alpha (kappa/Cpv + alphat), he)
            // (unityLewisEddyDiffusivity).
            fv::volScalarField kap = calculated(ctx, "kappa");
            phaseKappa(i, kap);
            fv::volScalarField gam = calculated(ctx, "(" + ph.alpha->name() + "*alphahe)");
            {
                const SP a = rd(*ph.alpha);
                const SP kk = rd(kap);
                const SP cv = rd(*cpv[I(i)]);
                const SW o = wr(gam);
                if (ph.alphat) {
                    const SP at = rd(*ph.alphat);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) {
                        o(k, b) = a(k, b) * (kk(k, b) / cv(k, b) + at(k, b));
                    });
                } else {
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * (kk(k, b) / cv(k, b)); });
                }
            }
            if (!solid && (!ph.turbProps || !ph.turbProps->temperatureGradientHeatFlux)) {
                const auto gf = fv::fvc::interpolate(gam);
                fv::fvScalarMatrix L =
                    fv::fvm::laplacian(gf, he, schemes_.laplacian("laplacian(" + gam.name() + "," + hn + ")"), gs);
                M -= L;
            } else {
                // Fourier, eddyDiffusivity: - fvc::laplacian(alpha kappaEff, T)
                // - fvm::laplacianCorrection(alpha alphaEff, he), kappaEff =
                // kappa + Cp alphat; the correction is the uncorrected Gauss
                // laplacian less itself applied to the current he.
                fv::volScalarField cp = calculated(ctx, "Cp." + ph.name);
                phaseCp(i, cp, false);
                const std::string kn = ph.alphat ? "(" + ph.alpha->name() + "*(kappa." + ph.name + "+(Cp." + ph.name +
                                                       "*" + ph.alphat->name() + ")))"
                                                 : "(" + ph.alpha->name() + "*kappa." + ph.name + ")";
                fv::volScalarField ke = calculated(ctx, kn);
                {
                    const SP a = rd(*ph.alpha);
                    const SP kk = rd(kap);
                    const SP c = rd(cp);
                    const SW o = wr(ke);
                    if (ph.alphat) {
                        const SP at = rd(*ph.alphat);
                        cellsAndFaces(
                            ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * (kk(k, b) + c(k, b) * at(k, b)); });
                    } else {
                        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * kk(k, b); });
                    }
                }
                ke.updateGhosts();
                const fv::volScalarField& T = th.T();
                const fv::volScalarField lapT =
                    fv::fvc::laplacian(ke, T, schemes_.laplacian("laplacian(" + kn + "," + T.name() + ")"),
                                       schemes_.grad("grad(" + T.name() + ")"));
                M.addSource(lapT.internal(), 1);
                fv::LaplacianScheme unc;
                unc.snGrad.kind = fv::SnGradScheme::Kind::uncorrected;
                const auto gf = fv::fvc::interpolate(gam);
                const fv::fvScalarMatrix L = fv::fvm::laplacian(gf, he, unc, gs);
                const Array<scalar> applied = L.applyToPsi();
                M -= L;
                M.addSource(applied, -1);
            }
        }
        if (!solid) {
            // == alpha rho (U & g); e: += filterPressureWork(div(alphaRhoPhi,
            // p/rho) + (ddt(alpha) - contErr/rho) p); h: -= filtered alpha dpdt.
            scalar* S = M.source().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* a0 = ph.alpha0.data();
            const scalar* r = th.rhoField()->internal().data();
            const Vec3* u = ph.U->internal().data();
            const scalar* ce = ph.contErr.data();
            const scalar* p = pStatic_->internal().data();
            const scalar pwL = ph.pressureWorkAlphaLimit;
            Array<scalar> dpw;
            if (!enthalpy) {
                fv::volScalarField pr = calculated(ctx, "(p|rho." + ph.name + ")");
                const SP pp = rd(*pStatic_);
                const SP rr = rd(*th.rhoField());
                const SW o = wr(pr);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = pp(k, b) / rr(k, b); });
                const fv::DivScheme pds = schemes_.div("div(" + ph.alphaRhoPhi->name() + ",(p|rho." + ph.name + "))");
                const auto d =
                    fv::fvc::div(*ph.alphaRhoPhi, pr, pds, of13DivGrad(schemes_, pds, "(p|rho." + ph.name + ")"));
                dpw = d.internal().clone();
            }
            const scalar* dp = dpw.empty() ? nullptr : dpw.data();
            const scalar* dpdt = enthalpy && th.dpdt() ? dpdt_.data() : nullptr;
            // + alpha Qdot of a reacting phase (the combustion model's).
            const scalar* qd = ph.chemistry ? ph.Qdot.data() : nullptr;
            // backward fvc::ddt(alpha): rDeltaT (c alpha - c0 alpha0 + c00
            // alpha00), weighted by alpha's old levels.
            Array<scalar> ddtA;
            if (bw_ && dp) {
                Phase& pm = phases_[I(i)];
                const BwCoef w = bwCoef(pm.alpha00.has);
                const scalar* a00 = pm.alpha00.use(pm.alpha0);
                const scalar rdt0 = rDt.s;
                ddtA = Array<scalar>(nc);
                scalar* o = ddtA.data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rdt0 * (w.c * a[c] - w.c0 * a0[c] + w.c00 * a00[c]); });
            }
            const scalar* da = ddtA.empty() ? nullptr : ddtA.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    if (qd)
                        S[c] += V * (a[c] * r[c] * dot(u[c], g) + a[c] * qd[c]);
                    else
                        S[c] += V * (a[c] * r[c] * dot(u[c], g));
                    scalar pw = 0;
                    if (dp)
                        pw = dp[c] + ((da ? da[c] : rDt[c] * (a[c] - a0[c])) - ce[c] / r[c]) * p[c];
                    else if (dpdt)
                        pw = -(a[c] * dpdt[c]);
                    else
                        return;
                    if (pwL > 0) pw = (maxS(a[c] - pwL, scalar(0)) / maxS(a[c] - pwL, pwL)) * pw;
                    S[c] -= V * pw;
                });
        }
        if (of13Debug()) {
            const std::string si = std::to_string(i);
            of13Dbg(log_, "eHD" + si, M.ldu().diag().data(), nc);
            of13Dbg(log_, "eHS" + si, M.source().data(), nc);
            of13Dbg(log_, "eTD" + si, hD[I(i)].data(), nc);
            of13Dbg(log_, "eTS" + si, hS[I(i)].data(), nc);
            if (!solid) {
                of13Dbg(log_, "eCE" + si, ph.contErr.data(), nc);
                of13Dbg(log_, "eARP" + si, ph.alphaRhoPhi->values().data(), ctx.nInternalFaces());
                of13Dbg(log_, "eAP" + si, ph.alphaPhi->values().data(), ctx.nInternalFaces());
                of13Dbg(log_, "eAl" + si, ph.alpha->internal().data(), nc);
                of13Dbg(log_, "eRhoP" + si, th.rhoField()->internal().data(), nc);
            }
            if (!solid) of13Dbg(log_, "eK" + si, ph.K->internal().data(), nc);
            of13Dbg(log_, "eK0" + si, ph.K0.data(), nc);
            for (label pk = 0; pk < static_cast<label>(ctx.patches().size()); ++pk) {
                const label off = ctx.patches()[pk].start - ctx.nInternalFaces(), sz = ctx.patches()[pk].size;
                of13Dbg(log_, "eHeB" + si + std::to_string(pk), he.boundary().data() + off, sz);
                of13Dbg(log_, "eTB" + si + std::to_string(pk), th.T().boundary().data() + off, sz);
            }
            of13Dbg(log_, "eT" + si, th.T().internal().data(), nc);
            of13Dbg(log_, "eHe" + si, he.internal().data(), nc);
        }
        {
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* d = hD[I(i)].data();
            const scalar* s = hS[I(i)].data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    D[c] += d[c];
                    S[c] += s[c];
                });
        }
        // + populationBalanceSystem::heatTransfer() (several velocity groups)
        if (pb13_.on) addPopBal13Energy(i, M);
        // + fvModels.source(alpha, rho, he)
        if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, M, hn);
        if (!of13Pc_.empty()) of13PhaseChangeEnergy(i, M);
        if (of13Debug()) {
            of13Dbg(log_, "eD" + std::to_string(i), M.ldu().diag().data(), nc);
            of13Dbg(log_, "eS" + std::to_string(i), M.source().data(), nc);
        }
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        if (of13Debug()) {
            const std::string si = std::to_string(i);
            of13Dbg(log_, "eRD" + si, M.ldu().diag().data(), nc);
            of13Dbg(log_, "eRS" + si, M.source().data(), nc);
            of13Dbg(log_, "eRU" + si, M.ldu().upper().data(), ctx_->nInternalFaces());
            of13Dbg(log_, "eRL" + si, M.ldu().lower().data(), ctx_->nInternalFaces());
            of13Dbg(log_, "eRIC" + si, M.internalCoeffs().data(), ctx_->nBoundaryFaces());
            of13Dbg(log_, "eRBC" + si, M.boundaryCoeffs().data(), ctx_->nBoundaryFaces());
        }
        if (!fvOptions_->empty()) fvOptions_->constrain(M, hn);
        auto perf = M.solve(linearSolver(finalIter ? hn + "Final" : hn));
        for (auto& sp : perf) sp.fieldName = hn;
        logSolve(perf);
        // fvConstraints.constrain(he): limitTemperature.
        if (!fvOptions_->empty()) fvOptions_->correct(he, hn);
    }
    // fluid.correctThermo(): the thermal phases' thermo; isothermal phases
    // he = he(p, T) at their fixed T.
    for (int i = 0; i < np; ++i) {
        Phase& ph = phases_[I(i)];
        thermo::FluidThermo& th = *ph.thermo;
        if (!ph.isothermalPhase) {
            th.correct();
        } else {
            const Array<scalar> Tc = th.T().internal().clone();
            const Array<scalar> Tb = th.T().boundary().clone();
            th.setEnergyFrom(th.T());
            th.correct();
            th.T().setInternal(Tc);
            Array<scalar>& tb = th.T().boundary();
            const scalar* src = Tb.data();
            scalar* dst = tb.data();
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { dst[b] = src[b]; });
        }
        of13StoreBoundaryCpKappa(i);
        const scalar* T = th.T().internal().data();
        const scalar mn = -parallel_max<scalar>(
            nc, VELA_LAMBDA(label c) { return -T[c]; }, std::numeric_limits<scalar>::lowest());
        log_ << "min T." << ph.name << " " << num(mn) << "\n";
    }
    for (int i = 0; i < np; ++i) continuityErrors(i);
    of13PublishContinuityErrors();
    (void)nf;
    profileMark("energy");
}

// ============================================================== pressure

void TwoPhaseEulerSolver::of13Pressure(bool finalIter, const io::Dictionary* pd) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const RDt rt = rdt();
    const scalar rDeltaT = rt.s;
    const label* own = v.m.owner;
    const auto I = [](int i) { return static_cast<std::size_t>(i); };
    const int n = nPhases();
    const std::size_t nn = I(n * n);
    const auto at = [n](int i, int j) { return static_cast<std::size_t>(i * n + j); };
    // Stationary phases (StationaryPhaseModel) are not in OpenFOAM's
    // moving-phase system: here their row and column of the phase
    // momentum system are the identity's (exact: the elimination only
    // meets zeros), and their velocity and fluxes stay zero.
    const auto still = [&](int i) { return phases_[static_cast<std::size_t>(i)].stationary; };

    // rho = fluid.rho(); p_rgh = p - rho gh (cellPressureCorrector only).
    mixtureDensity();
    if (!faceMomentum_) pRghFromP();

    // faceMomentum (facePressureCorrector): the face momentum equations,
    // with no cell velocity system, no ddtCorr and U_i = reconstruct(phi_i).
    const bool face = faceMomentum_;
    // alphaf_i = interpolate(max(alpha_i, 0)) (faceMomentum: interpolate(alpha_i)).
    std::vector<fv::surfaceScalarField> af;
    for (const Phase& ph : phases_) {
        if (face) {
            af.push_back(fv::fvc::interpolate(*ph.alpha));
            continue;
        }
        fv::volScalarField x = calculated(ctx, ph.alpha->name());
        const SP a = rd(*ph.alpha);
        const SW o = wr(x);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(a(k, b), scalar(0)); });
        af.push_back(fv::fvc::interpolate(x));
    }
    // (a_j/max(a_j, residualAlpha_j)) x, cells and boundary faces.
    const auto weighted = [&](int j, const fv::volScalarField& x, const std::string& name) {
        fv::volScalarField w = calculated(ctx, name);
        const Phase& pj = phases_[I(j)];
        const SP a = rd(*pj.alpha);
        const SP xx = rd(x);
        const scalar ra = pj.residualAlpha;
        const SW o = wr(w);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = (a(k, b) / maxS(a(k, b), ra)) * xx(k, b); });
        return w;
    };

    // The phase momentum system: cells (Mc), boundary faces (Mb) and faces
    // (Mf), M_ij row-major; inverted in place below (invADVs, invADVfs).
    std::vector<Array<scalar>> Mc(nn), Mb(nn), Mf(nn);
    for (std::size_t q = 0; q < nn; ++q) {
        fillArray(Mc[q], nc, scalar(0));
        fillArray(Mb[q], nb, scalar(0));
        fillArray(Mf[q], nf, scalar(0));
    }
    // M[q] (=|+=|-=) x (mode 0 set, 1 add, 2 subtract, 3 set negated).
    const auto volTo = [&](std::size_t q, const fv::volScalarField& x, int mode) {
        scalar* oc = Mc[q].data();
        scalar* ob = Mb[q].data();
        const scalar* xc = x.internal().data();
        const scalar* xb = x.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                oc[c] = mode == 0 ? xc[c] : mode == 1 ? oc[c] + xc[c] : mode == 2 ? oc[c] - xc[c] : -xc[c];
            });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    ob[b] = mode == 0 ? xb[b] : mode == 1 ? ob[b] + xb[b] : mode == 2 ? ob[b] - xb[b] : -xb[b];
                });
    };
    const auto faceTo = [&](std::size_t q, const fv::surfaceScalarField& x, int mode) {
        scalar* o = Mf[q].data();
        const scalar* xf = x.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                o[f] = mode == 0 ? xf[f] : mode == 1 ? o[f] + xf[f] : mode == 2 ? o[f] - xf[f] : -xf[f];
            });
    };

    // As_i = A_i + byDt(max(residualAlpha - alpha, 0) rho); faces interpolate(As_i).
    for (int i = 0; i < n; ++i) {
        const Phase& ph = phases_[I(i)];
        if (ph.stationary) {
            fillArray(Mc[at(i, i)], nc, scalar(1));
            fillArray(Mb[at(i, i)], nb, scalar(1));
            fillArray(Mf[at(i, i)], nf, scalar(1));
            continue;
        }
        fv::volScalarField As = calculated(ctx, "As." + ph.name);
        const Array<scalar> A = UEqn_[I(i)]->A();
        const scalar* pa = A.data();
        const SP al = rd(*ph.alpha);
        const SP rho = rd(*ph.thermo->rhoField());
        const scalar ra = ph.residualAlpha;
        const SW o = wr(As);
        if (face) {
            // A_i = byDt(max(alpha0_i, residualAlpha_i) rho0_i) + A_i.
            const SP a0 = rd(ph.alpha0, ph.alpha0B);
            const SP r0 = rd(ph.rho0, ph.rho0B);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar Ak = pa[b ? own[ni + k] : k];
                    o(k, b) = rt.byDt(maxS(a0(k, b), ra) * r0(k, b), k, b) + Ak;
                });
        } else {
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar Ak = pa[b ? own[ni + k] : k];
                    o(k, b) = Ak + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b);
                });
        }
        volTo(at(i, i), As, 0);
        faceTo(at(i, i), fv::fvc::interpolate(As), 0);
        if (implicitPhasePressure_) {
            // rA_i = 1/As_i, kept for the next phase-fraction solve.
            if (of13rAs_.size() != I(n)) of13rAs_.resize(I(n));
            of13rAs_[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "rA." + ph.name));
            const SP x = rd(As);
            const SW r = wr(*of13rAs_[I(i)]);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { r(k, b) = scalar(1) / x(k, b); });
        }
        of13Dbg(log_, "As" + std::to_string(i), As.internal().data(), nc);
        of13Dbg(log_, "A" + std::to_string(i), pa, nc);
    }
    // Drag: Kd (zero-gradient to the patches where both velocities fix
    // their values); M_ii += Kd_ij, M_ij = -Kd_ij, Kd_ij = (a_j/max(a_j,
    // residualAlpha_j)) Kd.
    of13Kd_.clear();
    of13Kd_.resize(mpairs_.size());
    for (std::size_t q = 0; q < mpairs_.size(); ++q) {
        const MPair& pr = mpairs_[q];
        if (!(pr.drag[0] || pr.drag[1] || pr.segregated || !pr.dispDrag.empty())) continue;
        if (face) {
            // Kdf = max(interpolate(alpha_d), residualAlpha_d) interpolate(Ki)
            // of the (constant-blended) dispersed models; Kdfij =
            // (alphaf_j/max(alphaf_j, residualAlpha_j)) Kdf.
            fv::surfaceScalarField Kdf(ctx, "Kf", scalar(0));
            of13FaceDrag(pr, Kdf);
            for (int side = 0; side < 2; ++side) {
                const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
                const scalar* aj = af[I(j)].values().data();
                const scalar* kf = Kdf.values().data();
                const scalar raj = phases_[I(j)].residualAlpha;
                scalar* mii = Mf[at(i, i)].data();
                scalar* mij = Mf[at(i, j)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const scalar x = (aj[f] / maxS(aj[f], raj)) * kf[f];
                        mii[f] = mii[f] + x;
                        mij[f] = -x;
                    });
            }
            continue;
        }
        auto Kd = std::make_unique<fv::volScalarField>(calculated(ctx, "Kd"));
        of13Drag(pr, *Kd);
        {
            const fv::volVectorField& Ua = *phases_[I(pr.a)].U;
            const fv::volVectorField& Ub = *phases_[I(pr.b)].U;
            const scalar* kc = Kd->internal().data();
            scalar* kb = Kd->boundary().data();
            for (label pi = 0; pi < Ua.nPatches() && !still(pr.a) && !still(pr.b); ++pi) {
                const fv::PatchField<Vec3>& fa = Ua.patchField(pi);
                if (fa.size() == 0 || !(fa.fixesValue() && Ub.patchField(pi).fixesValue())) continue;
                const label b0 = fa.boundaryStart();
                parallel_for(fa.size(), VELA_LAMBDA(label k) { kb[b0 + k] = kc[own[ni + b0 + k]]; });
            }
        }
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            if (still(i)) continue;
            const fv::volScalarField Kdij = weighted(j, *Kd, "Kdij");
            const fv::surfaceScalarField Kdijf = fv::fvc::interpolate(Kdij);
            volTo(at(i, i), Kdij, 1);
            faceTo(at(i, i), Kdijf, 1);
            if (still(j)) continue;
            volTo(at(i, j), Kdij, 3);
            faceTo(at(i, j), Kdijf, 3);
        }
        if (of13DragCorrection_) of13Kd_[q] = std::move(Kd);
    }
    // Virtual mass: the phases' DUDt A and H, then M_ii += Vm_i ADUDt_i,
    // M_ij -= Vm_i ADUDt_j, HVm_i = Vm_i HDUDt_i - Vm_i HDUDt_j.
    std::vector<std::unique_ptr<fv::volScalarField>> AD(I(n));
    std::vector<std::unique_ptr<fv::volVectorField>> HD(I(n)), HVm(I(n));
    for (const MPair& pr : mpairs_) {
        if (!(pr.vm[0] || pr.vm[1])) continue;
        for (int i : {pr.a, pr.b}) {
            if (AD[I(i)]) continue;
            AD[I(i)] = std::make_unique<fv::volScalarField>(calculated(ctx, "ADUDt"));
            HD[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HDUDt"));
            of13DUDt(i, *AD[I(i)], *HD[I(i)], !face);
        }
    }
    for (int i = 0; i < n && of13Debug(); ++i) {
        if (!AD[I(i)]) continue;
        of13Dbg(log_, "dudtA" + std::to_string(i), AD[I(i)]->internal().data(), nc);
        of13Dbg(log_, "dudtH" + std::to_string(i), HD[I(i)]->internal().data(), nc);
        const fv::surfaceScalarField ap = of13Absolute(*phases_[I(i)].phi);
        of13Dbg(log_, "aphi" + std::to_string(i), ap.values().data(), ctx.nInternalFaces());
        of13Dbg(log_, "dvaphi" + std::to_string(i), fv::fvc::div(ap).internal().data(), nc);
    }
    const auto vmPhase = [&](const MPair& pr, std::vector<fv::volScalarField>& out) {
        fv::volScalarField Vm = calculated(ctx, "Vm");
        of13VirtualMass(pr, Vm);
        out.clear();
        out.push_back(weighted(pr.b, Vm, "VmPhase"));
        out.push_back(weighted(pr.a, Vm, "VmPhase"));
    };
    // faceMomentum (invADVfs): M_ii += byDt(VmPhasef_i) +
    // interpolate(VmPhase_i AUgradU_i), M_ij -= byDt(VmPhasef_i) +
    // interpolate(VmPhase_i AUgradU_j); HVmf_i = VmPhasef_i byDt(phi0_i) +
    // flux(VmPhase_i HUgradU_i) - VmPhasef_i byDt(phi0_j) - flux(VmPhase_i
    // HUgradU_j).
    std::vector<Array<scalar>> HVmf(face ? I(n) : 0);
    const scalar* rDfVm = face && lts_ ? rDeltaTf_.data() : nullptr;
    const scalar dtVm = rt.dt;
    // byDt(MRF.absolute(phi0)) in HVmf.
    std::vector<Array<scalar>> phi0Abs(face && !mrf_->empty() ? I(n) : 0);
    for (std::size_t k = 0; k < phi0Abs.size(); ++k) {
        phi0Abs[k] = phases_[k].phi0.clone();
        mrf_->makeAbsolute(phi0Abs[k]);
    }
    for (const MPair& pr : mpairs_) {
        if (!face || !(pr.vm[0] || pr.vm[1])) continue;
        std::vector<fv::volScalarField> vp;
        vmPhase(pr, vp);
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            const fv::volScalarField& w = vp[I(side)];
            const fv::surfaceScalarField wf = fv::fvc::interpolate(w);
            for (int t = 0; t < 2; ++t) {
                const int k = t == 0 ? i : j;
                fv::volScalarField AVm = calculated(ctx, "AVm");
                fv::volVectorField HVk = calculatedV(ctx, "HVm");
                {
                    const SP x = rd(w);
                    const SP y = rd(*AD[I(k)]);
                    const VP h = rd(*HD[I(k)]);
                    const SW o = wr(AVm);
                    const VW oh = wr(HVk);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label c, bool b) {
                            o(c, b) = x(c, b) * y(c, b);
                            oh(c, b) = x(c, b) * h(c, b);
                        });
                }
                // UgradU.H() takes the wedge patches' transformed values.
                evaluateWedgePatches(HVk);
                const fv::surfaceScalarField AVmf = fv::fvc::interpolate(AVm);
                const fv::surfaceScalarField HVkf = fv::fvc::flux(HVk);
                const scalar* ww = wf.values().data();
                const scalar* av = AVmf.values().data();
                const scalar* hv = HVkf.values().data();
                const scalar* p0 = phi0Abs.empty() ? phases_[I(k)].phi0.data() : phi0Abs[I(k)].data();
                const scalar* rf = rDfVm;
                scalar* m = Mf[at(i, k)].data();
                const bool add = t == 0;
                const bool first = HVmf[I(i)].size() == 0;
                if (first) fillArray(HVmf[I(i)], nf, scalar(0));
                scalar* oh = HVmf[I(i)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        const scalar bw = rf ? rf[f] * ww[f] : ww[f] / dtVm;
                        const scalar x = bw + av[f];
                        m[f] = add ? m[f] + x : m[f] - x;
                        const scalar bp = rf ? rf[f] * p0[f] : p0[f] / dtVm;
                        const scalar h = add ? ww[f] * bp + hv[f] : -ww[f] * bp - hv[f];
                        oh[f] = first ? h : oh[f] + h;
                    });
            }
        }
    }
    if (face && of13Debug()) {
        for (int i = 0; i < n; ++i) {
            if (AD[I(i)]) {
                of13Dbg(log_, "fdudtA" + std::to_string(i), AD[I(i)]->internal().data(), nc);
                of13Dbg(log_, "fdudtH" + std::to_string(i), HD[I(i)]->internal().data(), nc);
            }
            if (HVmf[I(i)].size() != 0)
                of13Dbg(log_, "fhvmf" + std::to_string(i), HVmf[I(i)].data(), ctx.nInternalFaces());
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                of13Dbg(log_, "fM" + std::to_string(i) + std::to_string(j), Mf[at(i, j)].data(), ctx.nInternalFaces());
    }
    for (const MPair& pr : mpairs_) {
        if (face || !(pr.vm[0] || pr.vm[1])) continue;
        std::vector<fv::volScalarField> vp;
        vmPhase(pr, vp);
        for (int side = 0; side < 2; ++side) {
            const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
            const fv::volScalarField& w = vp[I(side)];
            for (int t = 0; t < 2; ++t) {
                const int k = t == 0 ? i : j;
                fv::volScalarField AVm = calculated(ctx, "AVm");
                {
                    const SP x = rd(w);
                    const SP y = rd(*AD[I(k)]);
                    const SW o = wr(AVm);
                    cellsAndFaces(ctx, VELA_LAMBDA(label c, bool b) { o(c, b) = x(c, b) * y(c, b); });
                }
                volTo(at(i, k), AVm, t == 0 ? 1 : 2);
                faceTo(at(i, k), fv::fvc::interpolate(AVm), t == 0 ? 1 : 2);
                const bool first = !HVm[I(i)];
                if (first) HVm[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HVm." + phases_[I(i)].name));
                const SP x = rd(w);
                const VP h = rd(*HD[I(k)]);
                const VW o = wr(*HVm[I(i)]);
                const bool add = t == 0;
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label c, bool b) {
                        const Vec3 y = x(c, b) * h(c, b);
                        o(c, b) = first ? (add ? y : -y) : (add ? o(c, b) + y : o(c, b) - y);
                    });
            }
        }
    }
    // The inverses (identity on the empty faces, which carry no system).
    if (nb > 0)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                scalar* ob = Mb[at(i, j)].data();
                scalar* of = Mf[at(i, j)].data();
                const scalar d = i == j ? scalar(1) : scalar(0);
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (v.boundaryActive[b] != 0) return;
                        ob[b] = d;
                        of[ni + b] = d;
                    });
            }
    {
        Of13Mats mc, mb, mf;
        mc.n = mb.n = mf.n = n;
        for (std::size_t q = 0; q < nn; ++q) {
            mc.m[q] = Mc[q].data();
            mb.m[q] = Mb[q].data();
            mf.m[q] = Mf[q].data();
        }
        if (!face) {
            of13Invert(nc, mc);
            if (nb > 0) of13Invert(nb, mb);
        }
        of13Invert(nf, mf);
    }
    if (of13Debug()) {
        const label b0 = p.patchField(0).boundaryStart(), bn = p.patchField(0).size();
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                const std::string ij = std::to_string(i) + std::to_string(j);
                if (Mc[at(i, j)].size() == nc) of13Dbg(log_, "inv" + ij, Mc[at(i, j)].data(), nc);
                if (Mb[at(i, j)].size() == nb) of13Dbg(log_, "invb" + ij, Mb[at(i, j)].data() + b0, bn);
                if (Mf[at(i, j)].size() == nf) of13Dbg(log_, "invf" + ij, Mf[at(i, j)].data(), ni);
            }
        for (int i = 0; i < n; ++i)
            if (HVm[I(i)]) of13Dbg(log_, "HVm" + std::to_string(i), HVm[I(i)]->internal().data(), nc);
    }
    // invADV & x for vol vectors (cells, boundary faces) and face scalars.
    const auto mulVol = [&](const std::vector<const fv::volVectorField*>& x, int i, fv::volVectorField& out) {
        Vec3* oc = out.internal().data();
        Vec3* ob = out.boundary().data();
        for (int j = 0; j < n; ++j) {
            const Vec3* xc = x[I(j)] ? x[I(j)]->internal().data() : nullptr;
            const Vec3* xb = x[I(j)] ? x[I(j)]->boundary().data() : nullptr;
            const scalar* mc = Mc[at(i, j)].data();
            const scalar* mb = Mb[at(i, j)].data();
            const bool first = j == 0;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Vec3 y = xc ? mc[c] * xc[c] : Vec3{};
                    oc[c] = first ? y : oc[c] + y;
                });
            if (nb > 0)
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        const Vec3 y = xb ? mb[b] * xb[b] : Vec3{};
                        ob[b] = first ? y : ob[b] + y;
                    });
        }
    };
    const auto mulFace = [&](const std::vector<const scalar*>& x, int i, scalar* o) {
        for (int j = 0; j < n; ++j) {
            const scalar* xf = x[I(j)];
            const scalar* m = Mf[at(i, j)].data();
            const bool first = j == 0;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    const scalar y = xf ? m[f] * xf[f] : scalar(0);
                    o[f] = first ? y : o[f] + y;
                });
        }
    };

    // Fg_i = alphaf_i ghSnGradRho - interpolate(max(alpha_i, residualAlpha_i))
    // interpolate(rho_i - rho) (g & Sf); alphaByADf, FgByADf.
    std::vector<Array<scalar>> Fg(I(n)), alphaByADf(I(n)), FgByADf(I(n));
    {
        const fv::surfaceScalarField snGradRho =
            fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
        for (label pk = 0; pk < static_cast<label>(ctx.patches().size()) && of13Debug(); ++pk) {
            const label st = ctx.patches()[pk].start, sz = ctx.patches()[pk].size;
            of13Dbg(log_, "rhoB" + std::to_string(pk), rho_->boundary().data() + (st - ctx.nInternalFaces()), sz);
            std::vector<scalar> t(static_cast<std::size_t>(sz));
            for (label q = 0; q < sz; ++q) t[static_cast<std::size_t>(q)] = ghf_->values().data()[st + q] * snGradRho.values().data()[st + q] * ctx.mesh().view().magSf[st + q];
            of13Dbg(log_, "ghSB" + std::to_string(pk), t.data(), sz);
            for (int i = 0; i < n; ++i)
                of13Dbg(log_, "rhoiB" + std::to_string(i) + std::to_string(pk),
                        phases_[I(i)].thermo->rhoField()->boundary().data() + (st - ctx.nInternalFaces()), sz);
        }
        for (int i = 0; i < n; ++i) {
            const Phase& ph = phases_[I(i)];
            if (ph.stationary) {
                fillArray(Fg[I(i)], nf, scalar(0));
                continue;
            }
            fv::volScalarField ma = calculated(ctx, "max(alpha,residualAlpha)");
            fv::volScalarField dr = calculated(ctx, "rhoDiff");
            {
                const SP a = rd(*ph.alpha);
                const SP r = rd(*ph.thermo->rhoField());
                const SP m = rd(*rho_);
                const scalar ra = ph.residualAlpha;
                const SW o1 = wr(ma);
                const SW o2 = wr(dr);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) {
                        o1(k, b) = maxS(a(k, b), ra);
                        o2(k, b) = r(k, b) - m(k, b);
                    });
            }
            fv::surfaceScalarField maf = fv::fvc::interpolate(ma);
            const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
            if (face) {
                // max(alphaf_i, residualAlpha_i).
                scalar* m = maf.values().data();
                const scalar* a = af[I(i)].values().data();
                const scalar ra = ph.residualAlpha;
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = maxS(a[f], ra); });
            }
            fillArray(Fg[I(i)], nf, scalar(0));
            scalar* o = Fg[I(i)].data();
            const scalar* a = af[I(i)].values().data();
            const scalar* sg = snGradRho.values().data();
            const scalar* gh = ghf_->values().data();
            const scalar* x = maf.values().data();
            const scalar* d = drf.values().data();
            const Vec3 g = g_;
            // Surface tension of the pairs with interfaceCompression entries.
            Array<scalar> st;
            const bool hasSt = surfaceTensionFlux(i, st);
            const scalar* sp = hasSt ? st.data() : nullptr;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    const scalar ghs = gh[f] * sg[f] * v.m.magSf[f];
                    const scalar fs = sp ? sp[f] * v.m.magSf[f] : scalar(0);
                    o[f] = a[f] * (ghs - fs) - x[f] * d[f] * dot(g, v.m.Sf[f]);
                });
        }
        // + Ffs: lift, wall lubrication and turbulent dispersion fluxes.
        of13ForceFluxes(Fg);
        std::vector<const scalar*> xa(I(n)), xg(I(n));
        for (int j = 0; j < n; ++j) {
            xa[I(j)] = af[I(j)].values().data();
            xg[I(j)] = Fg[I(j)].data();
        }
        for (int i = 0; i < n; ++i) {
            alphaByADf[I(i)] = Array<scalar>(nf);
            FgByADf[I(i)] = Array<scalar>(nf);
            mulFace(xa, i, alphaByADf[I(i)].data());
            mulFace(xg, i, FgByADf[I(i)].data());
        }
        for (int i = 0; i < n; ++i) {
            const std::string si = std::to_string(i);
            of13Dbg(log_, "Fg" + si, Fg[I(i)].data(), ni);
            of13Dbg(log_, "alphaByADf" + si, alphaByADf[I(i)].data(), ni);
            of13Dbg(log_, "FgByADf" + si, FgByADf[I(i)].data(), ni);
            of13Dbg(log_, "af" + si, af[I(i)].values().data(), ni);
        }
    }

    const label nCorr = pd ? pd->getOrDefault<label>("nCorrectors", 1) : 1;
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    // The faces of the velocity patches that take no assignment.
    // (Cached; rebuilt when a patch's assignability changes.)
    std::vector<char> usig;
    for (int i = 0; i < n; ++i) {
        const fv::volVectorField& U = *phases_[I(i)].U;
        for (label pi = 0; pi < U.nPatches(); ++pi)
            usig.push_back(U.patchField(pi).size() != 0 && !U.patchField(pi).assignable() ? 1 : 0);
    }
    std::vector<Array<scalar>>& uFixed = of13UFixed_;
    const bool rebuildU = usig != of13UFixedSig_ || uFixed.size() != I(n);
    if (rebuildU) {
        of13UFixedSig_ = usig;
        uFixed.clear();
        uFixed.resize(I(n));
    }
    for (int i = 0; i < n && rebuildU; ++i) {
        std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(0));
        const fv::volVectorField& U = *phases_[I(i)].U;
        for (label pi = 0; pi < U.nPatches(); ++pi) {
            const fv::PatchField<Vec3>& pf = U.patchField(pi);
            if (pf.size() == 0 || pf.assignable()) continue;
            for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
        }
        uFixed[I(i)].assign(h);
    }

    for (label corr = 1; corr <= nCorr; ++corr) {
        const bool finalCorr = corr == nCorr;
        // correctBoundaryFlux: the fixed boundary fluxes from the velocities.
        // With MRF zones: MRF.relative(Sf . U_b).
        if (nb > 0)
            for (Phase& ph : phases_) {
                if (ph.stationary) continue;
                scalar* pf = ph.phi->values().data();
                const scalar* fx = ph.phiFixed.data();
                const Vec3* ub = ph.U->boundary().data();
                Array<scalar> sfu(nb);
                scalar* su = sfu.data();
                parallel_for(nb, VELA_LAMBDA(label b) { su[b] = dot(v.m.Sf[ni + b], ub[b]); });
                if (!mrf_->empty()) mrf_->makeRelativeBoundary(sfu);
                // (not where U is movingWallVelocity or movingWallSlipVelocity)
                const scalar* mw = of13MovingWallMask(ph).data();
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (fx[b] != 0 && mw[b] == 0) pf[ni + b] = su[b];
                    });
            }
        if (!hasPRghOld_) {
            pRghOld_ = p.internal().clone();
            hasPRghOld_ = true;
        }
        // ddtCorr_i = c rDeltaT (interpolate(alpha0 rho0) phi0 - Sf .
        // interpolate(alpha0 rho0 U0)), c = 1 - min(|phi0 - Sf . interpolate(U0)|
        // /(|phi0| + small), 1) (0 on the boundary; OpenFOAM 13's small); VmDdtCorrection adds
        // interpolate(Vm_i) (ddtCorr0_i - ddtCorr0_j), ddtCorr0 = c rDeltaT
        // (phi0 - Sf . interpolate(U0)).
        std::vector<Array<scalar>> ddtC(I(n)), plain(I(n));
        // Local time stepping: the faces' rDeltaT, interpolate(rDeltaT)
        // (localEulerDdtScheme's ddtCorr; trDeltaTf with faceMomentum).
        Array<scalar> rDfLts;
        const scalar* rDf = nullptr;
        if (lts_) {
            if (face) {
                rDf = rDeltaTf_.data();
            } else {
                rDfLts = fv::fvc::interpolate(*rDeltaT_).values().clone();
                rDf = rDfLts.data();
            }
        }
        for (int i = 0; i < n && !face; ++i) {
            const Phase& ph = phases_[I(i)];
            if (ph.stationary) {
                fillArray(ddtC[I(i)], nf, scalar(0));
                fillArray(plain[I(i)], nf, scalar(0));
                continue;
            }
            fv::volVectorField U0 = calculatedV(ctx, "U0");
            U0.internal() = ph.U->oldTime().clone();
            U0.boundary() = ph.U0B.clone();
            const fv::surfaceScalarField flU0 = fv::fvc::flux(U0);
            fv::volScalarField ar0 = calculated(ctx, "alphaRho0");
            fv::volVectorField ar0U0 = calculatedV(ctx, "alphaRho0U0");
            {
                const SP a0 = rd(ph.alpha0, ph.alpha0B);
                const SP r0 = rd(ph.rho0, ph.rho0B);
                const VP u0 = rd(U0);
                const SW o = wr(ar0);
                const VW ou = wr(ar0U0);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) {
                        const scalar x = a0(k, b) * r0(k, b);
                        o(k, b) = x;
                        ou(k, b) = x * u0(k, b);
                    });
            }
            const fv::surfaceScalarField ar0f = fv::fvc::interpolate(ar0);
            const fv::surfaceScalarField flAr = fv::fvc::flux(ar0U0);
            ddtC[I(i)] = Array<scalar>(nf);
            plain[I(i)] = Array<scalar>(nf);
            scalar* o = ddtC[I(i)].data();
            scalar* op = plain[I(i)].data();
            // With MRF zones (Uf valid): Sf . Uf0 for phi0 (fvcDdtUfCorr);
            // on a moving mesh with the moved faces' Sf.
            Array<scalar> sfUf0;
            if (meshMoving()) {
                sfUf0 = Array<scalar>(nf);
                scalar* o2 = sfUf0.data();
                const Vec3* u0f = ph.of13Uf0.data();
                parallel_for(nf, VELA_LAMBDA(label f) { o2[f] = dot(v.m.Sf[f], u0f[f]); });
            }
            const scalar* p0 = meshMoving() ? sfUf0.data() : mrf_->empty() ? ph.phi0.data() : ph.of13PhiUf0.data();
            const scalar* fu = flU0.values().data();
            const scalar* wf = ar0f.values().data();
            const scalar* fa = flAr.values().data();
            const scalar small = kOf13Small;
            const scalar* rf = rDf;
            if (bw_) {
                // backward fvcDdtPhiCorr(alpha, rho, U, phi): c rDeltaT ((c0
                // interpolate(alpha0 rho0) phi0 - c00 interpolate(alpha00
                // rho00) phi00) - Sf . interpolate(c0 alpha0 rho0 U0 - c00
                // alpha00 rho00 U00)), weighted by U's old levels (internal
                // faces; the coupling coefficient is 0 on the boundary).
                Phase& pm = phases_[I(i)];
                const BwCoef w = bwCoef(pm.U00.has);
                const Vec3* u00 = pm.U00.use(pm.U->oldTime());
                const scalar* a00 = pm.alpha00.use(pm.alpha0);
                const scalar* r00 = pm.rho00.use(pm.rho0);
                const scalar* p00 = pm.phi00.use(pm.phi0);
                fv::volScalarField ar00 = calculated(ctx, "alphaRho00");
                fv::volVectorField xU = calculatedV(ctx, "alphaRhoU0");
                // VmDdtCorrection: fvcDdtPhiCorr(U, phi) = c rDeltaT ((c0 phi0 -
                // c00 phi00) - Sf . interpolate(c0 U0 - c00 U00)).
                fv::volVectorField yU = calculatedV(ctx, "U0U00");
                {
                    scalar* o2 = ar00.internal().data();
                    Vec3* ox = xU.internal().data();
                    const scalar* a0c = pm.alpha0.data();
                    const scalar* r0c = pm.rho0.data();
                    const Vec3* u0c = pm.U->oldTime().data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar x0 = a0c[c] * r0c[c], x00 = a00[c] * r00[c];
                            o2[c] = x00;
                            ox[c] = w.c0 * x0 * u0c[c] - w.c00 * x00 * u00[c];
                        });
                    Vec3* oy = yU.internal().data();
                    parallel_for(nc, VELA_LAMBDA(label c) { oy[c] = w.c0 * u0c[c] - w.c00 * u00[c]; });
                }
                const fv::surfaceScalarField flY = fv::fvc::flux(yU);
                const scalar* fy = flY.values().data();
                const fv::surfaceScalarField ar00f = fv::fvc::interpolate(ar00);
                const fv::surfaceScalarField flX = fv::fvc::flux(xU);
                const scalar* wf00 = ar00f.values().data();
                const scalar* fx = flX.values().data();
                const scalar rDt0 = rDeltaT;
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (f >= ni) {
                            o[f] = 0;
                            op[f] = 0;
                            return;
                        }
                        const scalar corr0 = p0[f] - fu[f];
                        const scalar c = scalar(1) - minS(absS(corr0) / (absS(p0[f]) + small), scalar(1));
                        const scalar cr = c * rDt0;
                        o[f] = cr * ((w.c0 * wf[f] * p0[f] - w.c00 * wf00[f] * p00[f]) - fx[f]);
                        op[f] = cr * ((w.c0 * p0[f] - w.c00 * p00[f]) - fy[f]);
                    });
                continue;
            }
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (f >= ni) {
                        o[f] = 0;
                        op[f] = 0;
                        return;
                    }
                    const scalar corr0 = p0[f] - fu[f];
                    const scalar c = scalar(1) - minS(absS(corr0) / (absS(p0[f]) + small), scalar(1));
                    const scalar cr = c * (rf ? rf[f] : rDeltaT);
                    o[f] = cr * (wf[f] * p0[f] - fa[f]);
                    op[f] = cr * corr0;
                });
        }
        if (of13VmDdtCorrection_ && !face)
            for (const MPair& pr : mpairs_) {
                if (!(pr.vm[0] || pr.vm[1])) continue;
                std::vector<fv::volScalarField> vp;
                vmPhase(pr, vp);
                for (int side = 0; side < 2; ++side) {
                    const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
                    const fv::surfaceScalarField wf = fv::fvc::interpolate(vp[I(side)]);
                    scalar* o = ddtC[I(i)].data();
                    const scalar* w = wf.values().data();
                    const scalar* ci = plain[I(i)].data();
                    const scalar* cj = plain[I(j)].data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + w[f] * (ci[f] - cj[f]); });
                }
            }
        // H_i = UEqn_i.H() + byDt(max(residualAlpha - alpha, 0) rho) U0_i +
        // HVm_i; phiH_i = flux(H_i) + ddtCorr_i.
        std::vector<std::unique_ptr<fv::volVectorField>> H(I(n));
        std::vector<Array<scalar>> phiH(I(n));
        for (int i = 0; i < n; ++i) {
            const Phase& ph = phases_[I(i)];
            H[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "H." + ph.name));
            fv::volVectorField& Hv = *H[I(i)];
            if (ph.stationary) {
                const VW o = wr(Hv);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = Vec3{}; });
                fillArray(phiH[I(i)], nf, scalar(0));
                continue;
            }
            {
                const Array<Vec3> h = UEqn_[I(i)]->H();
                const Vec3* hh = h.data();
                const VW o = wr(Hv);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = hh[b ? own[ni + k] : k]; });
            }
            if (!face) {
                const SP al = rd(*ph.alpha);
                const SP rho = rd(*ph.thermo->rhoField());
                const VP u0 = {ph.U->oldTime().data(), ph.U0B.data()};
                const scalar ra = ph.residualAlpha;
                const bool vm = static_cast<bool>(HVm[I(i)]);
                const VP hv = vm ? rd(*HVm[I(i)]) : VP{nullptr, nullptr};
                const VW o = wr(Hv);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) {
                        Vec3 x = o(k, b) + rt.byDt(maxS(ra - al(k, b), scalar(0)) * rho(k, b), k, b) * u0(k, b);
                        if (vm) x = x + hv(k, b);
                        o(k, b) = x;
                    });
            }
            // OpenFOAM's sum takes the constraint values of its terms (H(),
            // U.oldTime(), HVm): the cell values mirrored or rotated.
            evaluateSymmetryPatches(Hv);
            const fv::surfaceScalarField fH = fv::fvc::flux(Hv);
            phiH[I(i)] = Array<scalar>(nf);
            scalar* o = phiH[I(i)].data();
            const scalar* a = fH.values().data();
            if (face) {
                // phiH_i = interpolate(max(alpha0_i, residualAlpha_i) rho0_i)
                // byDt(phi0_i) + flux(H_i).
                fv::volScalarField ar0 = calculated(ctx, "alphaRho0");
                {
                    const SP a0 = rd(ph.alpha0, ph.alpha0B);
                    const SP r0 = rd(ph.rho0, ph.rho0B);
                    const scalar ra = ph.residualAlpha;
                    const SW w = wr(ar0);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { w(k, b) = maxS(a0(k, b), ra) * r0(k, b); });
                }
                const fv::surfaceScalarField ar0f = fv::fvc::interpolate(ar0);
                const scalar* wf = ar0f.values().data();
                // With MRF zones Uf is valid: Sf . Uf0 (the old absolute flux).
                const scalar* p0 = mrf_->empty() ? ph.phi0.data() : ph.of13PhiUf0.data();
                const scalar* rf = rDf;
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = wf[f] * ((rf ? rf[f] : rDeltaT) * p0[f]) + a[f]; });
                if (HVmf.size() > I(i) && HVmf[I(i)].size() != 0) {
                    // phiHs_i += HVmfs_i.
                    const scalar* hv = HVmf[I(i)].data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = o[f] + hv[f]; });
                }
                continue;
            }
            const scalar* c = ddtC[I(i)].data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = a[f] + c[f]; });
        }
        // HbyAD = invADV & H, phiHbyAD = invADVf & phiH; constrained to the
        // velocities' fixed patches; phiHbyAD -= FgByADf.
        std::vector<std::unique_ptr<fv::volVectorField>> HbyAD(I(n));
        std::vector<Array<scalar>> phiHbyAD(I(n));
        {
            std::vector<const fv::volVectorField*> xs(I(n));
            std::vector<const scalar*> xf(I(n));
            for (int j = 0; j < n; ++j) {
                xs[I(j)] = H[I(j)].get();
                xf[I(j)] = phiH[I(j)].data();
            }
            for (int i = 0; i < n; ++i) {
                const Phase& ph = phases_[I(i)];
                HbyAD[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "HbyAD." + ph.name));
                if (ph.stationary) {
                    const VW z = wr(*HbyAD[I(i)]);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { z(k, b) = Vec3{}; });
                    fillArray(phiHbyAD[I(i)], nf, scalar(0));
                    continue;
                }
                if (!face) mulVol(xs, i, *HbyAD[I(i)]);
                phiHbyAD[I(i)] = Array<scalar>(nf);
                scalar* o = phiHbyAD[I(i)].data();
                mulFace(xf, i, o);
                const scalar* fx = uFixed[I(i)].data();
                const Vec3* ub = ph.U->boundary().data();
                Vec3* hb = HbyAD[I(i)]->boundary().data();
                const scalar* fg = FgByADf[I(i)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (f >= ni && fx[f - ni] != 0) {
                            hb[f - ni] = ub[f - ni];
                            o[f] = dot(ub[f - ni], v.m.Sf[f]);
                        }
                        o[f] = v.active(f) != 0 ? o[f] - fg[f] : scalar(0);
                    });
            }
        }
        for (int i = 0; i < n && of13Debug(); ++i) {
            if (phases_[I(i)].stationary) continue;
            const std::string si = std::to_string(i);
            if (!face) of13Dbg(log_, "ddtCorr" + si, ddtC[I(i)].data(), ni);
            of13Dbg(log_, "H" + si, H[I(i)]->internal().data(), nc);
            of13Dbg(log_, "phiH" + si, phiH[I(i)].data(), ni);
            of13Dbg(log_, "HbyAD" + si, HbyAD[I(i)]->internal().data(), nc);
            of13Dbg(log_, "phiHbyAD" + si, phiHbyAD[I(i)].data(), ni);
        }
        // phiHbyA = sum alphaf_i phiHbyAD_i; rAf = sum alphaf_i alphaByADf_i.
        fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
        fv::surfaceScalarField rAf(ctx, "rAf", scalar(0));
        for (int i = 0; i < n; ++i) {
            if (still(i)) continue;
            scalar* o = phiHbyA.values().data();
            scalar* orf = rAf.values().data();
            const scalar* a = af[I(i)].values().data();
            const scalar* h = phiHbyAD[I(i)].data();
            const scalar* r = alphaByADf[I(i)].data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    o[f] = o[f] + a[f] * h[f];
                    orf[f] = orf[f] + a[f] * r[f];
                });
        }
        if (!mrf_->empty()) mrf_->makeRelative(phiHbyA);
        // fvc::makeRelative(phiHbyA, U_0)
        if (meshMoving()) makeRelative(phiHbyA);
        of13Dbg(log_, "phiHbyA", phiHbyA.values().data(), ni);
        of13Dbg(log_, "rAf", rAf.values().data(), ni);
        for (label pk = 0; pk < p.nPatches() && of13Debug(); ++pk) {
            const label s0 = p.patchField(pk).start(), sn = p.patchField(pk).size();
            const std::string k = std::to_string(pk);
            of13Dbg(log_, "phiHbyAb" + k, phiHbyA.values().data() + s0, sn);
            of13Dbg(log_, "rAfb" + k, rAf.values().data() + s0, sn);
            for (int i = 0; i < n; ++i) {
                const std::string ik = std::to_string(i) + k;
                of13Dbg(log_, "Fgb" + ik, FgByADf[I(i)].data() + s0, sn);
                of13Dbg(log_, "aBADb" + ik, alphaByADf[I(i)].data() + s0, sn);
                of13Dbg(log_, "phiHbyADb" + ik, phiHbyAD[I(i)].data() + s0, sn);
                of13Dbg(log_, "afb" + ik, af[I(i)].values().data() + s0, sn);
            }
        }
        // fixedFluxPressure: snGrad = (phiHbyA - sum alphaf_i phi_i)/(|Sf| rAf).
        for (label pi = 0; pi < p.nPatches(); ++pi) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(pi));
            if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
            const label s0 = mp->start();
            const scalar* ph = phiHbyA.values().data();
            const scalar* ra = rAf.values().data();
            Array<scalar> phib(mp->size());
            scalar* pb = phib.data();
            parallel_for(mp->size(), VELA_LAMBDA(label k) { pb[k] = 0; });
            for (int j = 0; j < n; ++j) {
                const scalar* a = af[I(j)].values().data();
                const scalar* fj = phases_[I(j)].phi->values().data();
                parallel_for(
                    mp->size(), VELA_LAMBDA(label k) { pb[k] = pb[k] + a[s0 + k] * fj[s0 + k]; });
            }
            scalar* g = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    g[k] = (ph[f] - pb[k]) / (v.m.magSf[f] * ra[f]);
                });
        }
        // compressibilityEqns (the matrix constructors update p_rgh's
        // conditions first), with the density variation from the current
        // densities.
        p.updateCoeffs();
        for (label pi = 0; pi < p.nPatches(); ++pi) {
            auto* pp = dynamic_cast<fv::PrghPressurePatchField*>(&p.patchField(pi));
            if (!pp || pp->size() == 0) continue;
            const scalar* rv = pp->refValue().data();
            scalar* pb = p.boundary().data() + pp->boundaryStart();
            parallel_for(pp->size(), VELA_LAMBDA(label k) { pb[k] = rv[k]; });
        }
        // Phase change: mDot again before the pressure sources.
        of13PressurePhaseChange();
        std::vector<Array<scalar>> dc(I(n)), sc(I(n));
        for (int i = 0; i < n; ++i) {
            Phase& ph = phases_[I(i)];
            if (ph.stationary) {
                // isochoric, pure and incompressible: an empty pEqnComp.
                fillArray(dc[I(i)], nc, scalar(0));
                fillArray(sc[I(i)], nc, scalar(0));
                continue;
            }
            const Array<scalar> keep = ph.contErr.clone();
            continuityErrors(i);
            phaseCompressibility(i, dc[I(i)], sc[I(i)], finalIter);
            // pEqnComp_i -= fvModels.sourceProxy(alpha, rho, p_rgh)/rho
            addOptionMassToPressure(i, sc[I(i)]);
            of13PressureImplicitPhaseChange(i, dc[I(i)], sc[I(i)]);
            ph.contErr = keep.clone();
        }
        const Array<scalar> pRgh0 = p.internal().clone();
        const Array<scalar> pRgh0B = p.boundary().clone();
        const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
        if (of13Debug()) {
            for (int i = 0; i < n; ++i) {
                of13Dbg(log_, "compD" + std::to_string(i), dc[I(i)].data(), nc);
                of13Dbg(log_, "compS" + std::to_string(i), sc[I(i)].data(), nc);
            }
            of13Dbg(log_, "p_rgh0", p.internal().data(), nc);
            for (label pi : {1, 2, 0})
                of13Dbg(log_, std::string("p_rgh0") + (pi == 1 ? "b" : pi == 2 ? "w" : "i"),
                        p.boundary().data() + p.patchField(pi).boundaryStart(), p.patchField(pi).size());
            of13Dbg(log_, "divPhiHbyA", divPhiHbyA.internal().data(), nc);
        }
        for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
            const bool finalNonOrth = nonOrth == nNonOrth;
            fv::fvScalarMatrix M = fv::fvm::laplacian(rAf, p, lapS, gradP);
            M.negate();
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* dv = divPhiHbyA.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * dv[c]; });
                for (int i = 0; i < n; ++i) {
                    const scalar* a = dc[I(i)].data();
                    const scalar* sa = sc[I(i)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            D[c] = D[c] + a[c];
                            S[c] = S[c] + sa[c];
                        });
                }
            }
            // OpenFOAM 13 pisoControl: the Final solver on the last
            // non-orthogonal corrector of the last PISO corrector, in every
            // outer iteration (isFinal: finalIter || finalPisoIter).
            const bool finalInner = finalCorr && finalNonOrth;
            profileMark("pressure assembly");
            if (of13PRefCell_ >= 0) M.setReference(of13PRefCell_, of13PRefValue_);
            logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
            profileMark("pressure solve");
            if (!finalNonOrth) continue;

            // phi = phiHbyA + flux; mSfGradp = flux/rAf; phi_i = phiHbyAD_i +
            // alphaByADf_i mSfGradp; divU_i = -(pEqnComp_i & p_rgh).
            const auto fl = M.flux();
            Array<scalar> mSfGradp(nf);
            {
                const scalar* a = phiHbyA.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAf.values().data();
                scalar* out = phi_->values().data();
                scalar* m = mSfGradp.data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0);
                        m[f] = v.active(f) != 0 ? b[f] / ra[f] : scalar(0);
                    });
            }
            for (int i = 0; i < n; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) continue;
                const scalar* h = phiHbyAD[I(i)].data();
                const scalar* r = alphaByADf[I(i)].data();
                const scalar* m = mSfGradp.data();
                scalar* o = ph.phi->values().data();
                // phi is fixedValue (assignments ignored) where U is not
                // assignable (MovingPhaseModel phiTypes).
                const scalar* fx = uFixed[I(i)].data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (f >= ni && fx[f - ni] != 0) return;
                        o[f] = v.active(f) != 0 ? h[f] + r[f] * m[f] : scalar(0);
                    });
                if (!mrf_->empty() && nb > 0) {
                    // MRF.makeRelative(phi_i): not on the fixed-value patches.
                    Array<scalar> keep(nb);
                    scalar* kp = keep.data();
                    parallel_for(nb, VELA_LAMBDA(label b) { kp[b] = o[ni + b]; });
                    mrf_->makeRelative(*ph.phi);
                    parallel_for(
                        nb, VELA_LAMBDA(label b) {
                            if (fx[b] != 0) o[ni + b] = kp[b];
                        });
                } else if (!mrf_->empty()) {
                    mrf_->makeRelative(*ph.phi);
                }
                // fvc::makeRelative(phi_i, U_i): not on the fixed-value
                // patches either.
                if (meshMoving()) {
                    const scalar* mp = meshPhi_.data();
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (f >= ni && fx[f - ni] != 0) return;
                            o[f] = o[f] - mp[f];
                        });
                }
                ph.divU = Array<scalar>(nc);
                scalar* gd = ph.divU.data();
                const Array<scalar> ci = compressibilityApply(i, dc[I(i)], sc[I(i)]);
                const scalar* mm = ci.data();
                parallel_for(nc, VELA_LAMBDA(label c) { gd[c] = -mm[c]; });
                of13Dbg(log_, "divU" + std::to_string(i), gd, nc);
            }
            // dragCorrection: dragCorr_i = sum K1 (reconstruct(phi_j) -
            // reconstruct(phi_i)), dragCorrf_i = sum interpolate(K1) (phi_j -
            // phi_i), K1 = (a_j/max(a_j, residualAlpha_j)) Kd.
            std::vector<std::unique_ptr<fv::volVectorField>> dCorr(I(n)), dCorrByAD(I(n));
            std::vector<Array<scalar>> dCorrf(I(n)), dCorrByADf(I(n));
            bool anyCorr = false;
            if (face)
                for (int i = 0; i < n; ++i) {
                    // U_i = reconstruct(MRF.absolute(phi_i)), then correctUf.
                    Phase& ph = phases_[I(i)];
                    std::unique_ptr<fv::surfaceScalarField> abs;
                    if (!mrf_->empty()) {
                        abs = std::make_unique<fv::surfaceScalarField>(ctx, "phiAbs", scalar(0));
                        abs->values() = ph.phi->values().clone();
                        mrf_->makeAbsolute(*abs);
                    }
                    const fv::volVectorField rec = fv::fvc::reconstruct(abs ? *abs : *ph.phi, emulateV1912Aliasing());
                    const VP rc = rd(rec);
                    Array<Vec3> tb(nb);
                    const VW o = {ph.U->internal().data(), tb.data()};
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = rc(k, b); });
                    assignBoundary(*ph.U, tb);
                    ph.U->correctBoundaryConditions();
                    if (abs) ph.of13PhiUf = abs->values().clone();
                    if (ph.of13Uf.size() == ctx.nFaces()) of13CorrectUf(i);
                }
            if (of13DragCorrection_ && !face) {
                std::vector<fv::volVectorField> Uphi;
                for (int i = 0; i < n; ++i) Uphi.push_back(fv::fvc::reconstruct(*phases_[I(i)].phi, emulateV1912Aliasing()));
                for (std::size_t q = 0; q < mpairs_.size(); ++q) {
                    if (!of13Kd_[q]) continue;
                    const MPair& pr = mpairs_[q];
                    for (int side = 0; side < 2; ++side) {
                        const int i = side == 0 ? pr.a : pr.b, j = side == 0 ? pr.b : pr.a;
                        if (still(i)) continue;
                        const fv::volScalarField K1 = weighted(j, *of13Kd_[q], "K1");
                        const fv::surfaceScalarField K1f = fv::fvc::interpolate(K1);
                        const bool first = !dCorr[I(i)];
                        if (first) {
                            dCorr[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "dragCorr"));
                            dCorrf[I(i)] = Array<scalar>(nf);
                        }
                        {
                            const SP k1 = rd(K1);
                            const VP ui = rd(Uphi[I(i)]);
                            const VP uj = rd(Uphi[I(j)]);
                            const VW o = wr(*dCorr[I(i)]);
                            cellsAndFaces(
                                ctx, VELA_LAMBDA(label c, bool b) {
                                    const Vec3 y = k1(c, b) * (uj(c, b) - ui(c, b));
                                    o(c, b) = first ? y : o(c, b) + y;
                                });
                        }
                        scalar* o = dCorrf[I(i)].data();
                        const scalar* k = K1f.values().data();
                        const scalar* fi = phases_[I(i)].phi->values().data();
                        const scalar* fj = phases_[I(j)].phi->values().data();
                        parallel_for(
                            nf, VELA_LAMBDA(label f) {
                                const scalar y = k[f] * (fj[f] - fi[f]);
                                o[f] = first ? y : o[f] + y;
                            });
                        anyCorr = true;
                    }
                }
                if (anyCorr) {
                    std::vector<const fv::volVectorField*> xs(I(n));
                    std::vector<const scalar*> xf(I(n));
                    for (int j = 0; j < n; ++j) {
                        xs[I(j)] = dCorr[I(j)].get();
                        xf[I(j)] = dCorr[I(j)] ? dCorrf[I(j)].data() : nullptr;
                    }
                    for (int i = 0; i < n; ++i) {
                        dCorrByAD[I(i)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, "dragCorrByAD"));
                        mulVol(xs, i, *dCorrByAD[I(i)]);
                        dCorrByADf[I(i)] = Array<scalar>(nf);
                        mulFace(xf, i, dCorrByADf[I(i)].data());
                    }
                }
            }
            // U_i = HbyAD_i + reconstruct(alphaByADf_i mSfGradp - FgByADf_i
            // [+ dragCorrByADf_i]) [- dragCorrByAD_i].
            if (anyCorr && of13Debug())
                for (int i = 0; i < n; ++i) {
                    if (phases_[I(i)].stationary) continue;
                    const std::string s = std::to_string(i);
                    of13Dbg(log_, "dC" + s, dCorr[I(i)]->internal().data(), nc);
                    of13Dbg(log_, "dCf" + s, dCorrf[I(i)].data(), ni);
                    of13Dbg(log_, "dCAD" + s, dCorrByAD[I(i)]->internal().data(), nc);
                    of13Dbg(log_, "dCADf" + s, dCorrByADf[I(i)].data(), ni);
                    of13Dbg(log_, "HbyADz" + s, HbyAD[I(i)]->internal().data(), nc);
                    of13Dbg(log_, "aBADf" + s, alphaByADf[I(i)].data(), ni);
                    of13Dbg(log_, "mSfGradp", mSfGradp.data(), ni);
                    of13Dbg(log_, "FgADf" + s, FgByADf[I(i)].data(), ni);
                    for (label pk = 0; pk < static_cast<label>(ctx.patches().size()); ++pk) {
                        const label st = ctx.patches()[pk].start, sz = ctx.patches()[pk].size;
                        of13Dbg(log_, "phib" + s + std::to_string(pk), phases_[I(i)].phi->values().data() + st, sz);
                        std::vector<Vec3> tmp(static_cast<std::size_t>(sz));
                        const Vec3* bb = dCorr[I(i)]->boundary().data() + (st - ni);
                        for (label q = 0; q < sz; ++q) tmp[static_cast<std::size_t>(q)] = bb[q];
                        of13Dbg(log_, "dCb" + s + std::to_string(pk), tmp.data(), sz);
                    }
                }
            for (int i = 0; i < n && !face; ++i) {
                Phase& ph = phases_[I(i)];
                if (ph.stationary) continue;
                fv::surfaceScalarField q(ctx, "alphaByADfmSfGradp-FgByADf", scalar(0));
                {
                    scalar* o = q.values().data();
                    const scalar* r = alphaByADf[I(i)].data();
                    const scalar* m = mSfGradp.data();
                    const scalar* fg = FgByADf[I(i)].data();
                    const scalar* dcf = anyCorr ? dCorrByADf[I(i)].data() : nullptr;
                    parallel_for(
                        nf, VELA_LAMBDA(label f) {
                            if (v.active(f) == 0) return;
                            scalar x = r[f] * m[f] - fg[f];
                            if (dcf) x = x + dcf[f];
                            o[f] = x;
                        });
                }
                const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
                const VP h = rd(*HbyAD[I(i)]);
                const VP rc = rd(rec);
                const bool dcv = anyCorr && dCorrByAD[I(i)];
                const VP dd = dcv ? rd(*dCorrByAD[I(i)]) : VP{nullptr, nullptr};
                Array<Vec3> tb(nb);
                const VW o = {ph.U->internal().data(), tb.data()};
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) {
                        Vec3 x = h(k, b) + rc(k, b);
                        if (dcv) x = x - dd(k, b);
                        o(k, b) = x;
                    });
                assignBoundary(*ph.U, tb);
                ph.U->correctBoundaryConditions();
                // correctUf: Sf . Uf = MRF.absolute(phi_i).
                if (!mrf_->empty()) {
                    ph.of13PhiUf = ph.phi->values().clone();
                    mrf_->makeAbsolute(ph.of13PhiUf);
                }
                if (meshMoving() || ph.of13Uf.size() == ctx.nFaces()) of13CorrectUf(i);
            }
        }
        of13Dbg(log_, "p_rgh", p.internal().data(), nc);
        for (int i = 0; i < n; ++i) {
            of13Dbg(log_, "U" + std::to_string(i), phases_[I(i)].U->internal().data(), nc);
            of13Dbg(log_, "phi" + std::to_string(i), phases_[I(i)].phi->values().data(), ni);
        }
        // p = max(p_rgh + rho gh, pMin); p_rgh = p - rho gh; the
        // compressible phases' densities follow p_rgh; rho and p_rgh again.
        {
            // (limitPressure: max(p, min), then min(p, max).)
            const scalar pMin = pMin_, pMax = pMax_, pRef = foundationPRef_;
            const SP pr = rd(p);
            const SP r = rd(*rho_);
            const SP gh = rd(*gh_);
            Array<scalar> tb(nb);
            const SW o = {pStatic_->internal().data(), tb.data()};
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    o(k, b) = minS(maxS(pr(k, b) + r(k, b) * gh(k, b) + pRef, pMin), pMax);
                });
            assignBoundary(*pStatic_, tb);
            // The static pressure reference: p += pRefValue - p[pRefCell].
            if (of13PRefCell_ >= 0) {
                const scalar sh = of13PRefValue_ - pStatic_->internal().toHost()[static_cast<std::size_t>(of13PRefCell_)];
                const SW q = {pStatic_->internal().data(), tb.data()};
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { q(k, b) = q(k, b) + sh; });
                assignBoundary(*pStatic_, tb);
            }
        }
        pRghFromP();
        for (Phase& ph : phases_) {
            if (ph.stationary) continue;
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
        // facePressureCorrector (only) evaluates p_rgh's conditions here: a
        // fixedFluxPressure value follows the final p_rgh, not the solved one.
        if (face) p.correctBoundaryConditions();
        if (of13Debug()) {
            for (label pk = 0; pk < static_cast<label>(ctx.patches().size()); ++pk) {
                const label off = ctx.patches()[pk].start - ni, sz = ctx.patches()[pk].size;
                const std::string s = std::to_string(pk);
                of13Dbg(log_, "eP" + s, pStatic_->boundary().data() + off, sz);
                of13Dbg(log_, "ePr" + s, p.boundary().data() + off, sz);
                of13Dbg(log_, "eRho" + s, rho_->boundary().data() + off, sz);
                for (int i = 0; i < n; ++i) {
                    of13Dbg(log_, "eRi" + std::to_string(i) + s, phases_[I(i)].thermo->rhoField()->boundary().data() + off, sz);
                    of13Dbg(log_, "ePsi" + std::to_string(i) + s, phases_[I(i)].thermo->psi().boundary().data() + off, sz);
                }
            }
            of13Dbg(log_, "eP", pStatic_->internal().data(), nc);
            of13Dbg(log_, "ePr", p.internal().data(), nc);
            of13Dbg(log_, "eRho", rho_->internal().data(), nc);
        }
    }
}

// ============================================================== composition

void TwoPhaseEulerSolver::of13Composition(bool finalIter) {
    // compositionPredictor: per multi-component phase and solved specie
    //   fvm::ddt(alpha, rho, Yi) + fvm::div(alphaRhoPhi, Yi) + divj(Yi)
    //     == - correction(fvm::Sp(max(residualAlpha - alpha, 0) rho/deltaT, Yi))
    //        + fvModels.source(alpha, rho, Yi)
    // with divj = -fvm::laplacian(alpha DEff, Yi), DEff = kappa/Cp
    // (unityLewisFourier) + alphat (unityLewisEddyDiffusivity); relaxed,
    // solved with "Yi", then normaliseY.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const RDt rt = rdt();
    // fluid.correctReactions() first.
    of13CorrectReactions();
    bool any = false;
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!ph.multiComponent) continue;
        any = true;
        thermo::FluidThermo& th = *ph.thermo;
        fv::volScalarField gam = calculated(ctx, "(" + ph.alpha->name() + "*DEff)");
        {
            fv::volScalarField kap = calculated(ctx, "kappa");
            fv::volScalarField cp = calculated(ctx, "Cp");
            phaseKappa(i, kap);
            phaseCp(i, cp, false);
            const SP a = rd(*ph.alpha);
            const SP kk = rd(kap);
            const SP cc = rd(cp);
            const SW o = wr(gam);
            if (ph.alphat) {
                const SP at = rd(*ph.alphat);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * (kk(k, b) / cc(k, b) + at(k, b)); });
            } else {
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * (kk(k, b) / cc(k, b)); });
            }
        }
        const auto gf = fv::fvc::interpolate(gam);
        const std::string divName = "div(" + ph.alphaRhoPhi->name() + ",Yi)";
        const scalar rA = ph.residualAlpha;
        for (label k = 0; k < th.nSpecies(); ++k) {
            fv::volScalarField& Y = th.Y(k);
            if (k == ph.inert) {
                Y.correctBoundaryConditions();
                continue;
            }
            const std::string yn = Y.name();
            const fv::GradScheme gs = schemes_.grad("grad(" + yn + ")");
            const fv::DivScheme yds = schemes_.div(divName);
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaRhoPhi, Y, yds, of13DivGrad(schemes_, yds, yn));
            {
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* a = ph.alpha->internal().data();
                const scalar* a0 = ph.alpha0.data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* r0 = ph.rho0.data();
                const scalar* y0 = Y.oldTime().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        D[c] = rt[c] * a[c] * r[c] * V + D[c];
                        S[c] = rt[c] * a0[c] * r0[c] * y0[c] * V + S[c];
                    });
            }
            M -= fv::fvm::laplacian(gf, Y, schemes_.laplacian("laplacian(" + gam.name() + "," + yn + ")"), gs);
            {
                // + correction(fvm::Sp(c, Yi)): diagonal V c, source V c Yi.
                scalar* D = M.ldu().diag().data();
                scalar* S = M.source().data();
                const scalar* a = ph.alpha->internal().data();
                const scalar* r = th.rhoField()->internal().data();
                const scalar* y = Y.internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = v.m.V[c];
                        const scalar x = maxS(rA - a[c], scalar(0)) * r[c] * rt[c];
                        const scalar dv = V * x;
                        D[c] += dv;
                        S[c] += V * (dv * y[c] / V);
                    });
            }
            if (ph.chemistry) {
                // == alpha R(Yi): the reaction rate, kappa-scaled by PaSR.
                scalar* S = M.source().data();
                const scalar* a = ph.alpha->internal().data();
                const scalar* rr = ph.chemistry->RR(k);
                const scalar* kp = ph.combustionKappa ? ph.combustionKappa->internal().data() : nullptr;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar R = kp ? kp[c] * rr[c] : rr[c];
                        S[c] += v.m.V[c] * (a[c] * R);
                    });
            }
            if (!fvOptions_->empty()) addPhaseSources(*fvOptions_, M, yn);
            if (!of13Pc_.empty()) of13PhaseChangeSpecies(i, k, M);
            const double relax = fv::relaxFactor(case_.fvSolution(), "equations", yn, finalIter);
            if (relax > 0) M.relax(static_cast<scalar>(relax));
            if (!fvOptions_->empty()) fvOptions_->constrain(M, yn);
            auto perf = M.solve(linearSolver(finalIter ? "YiFinal" : "Yi"));
            for (auto& sp : perf) sp.fieldName = yn;
            logSolve(perf);
            if (!fvOptions_->empty()) fvOptions_->correct(Y, yn);
        }
    }
    if (!any) return;
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].multiComponent) of13NormaliseY(i);
    profileMark("composition");
}

void TwoPhaseEulerSolver::of13CorrectReactions() {
    // ReactingPhaseModel::correctReactions: reaction->correct(). laminar
    // integrates the chemistry once per time step (its first call), over
    // min(deltaT, maxIntegrationTime), from the step's state (T, Y, and the
    // old-time rho and p); PaSR then kappa = tc/(tc + tk), tk = Cmix
    // sqrt(max(nuEff/(epsilon + small), 0)), 1 where tk <= small, with the
    // phase's nuEff = nut + mu/rho. Qdot = (kappa) chemistry Qdot.
    const label nc = ctx_->nCells();
    const scalar small = std::numeric_limits<scalar>::epsilon();  // OpenFOAM 13 small
    for (int i = 0; i < nPhases(); ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        if (!ph.chemistry) continue;
        if (ph.of13ChemTimeIndex != time_->timeIndex()) {
            ph.of13ChemTimeIndex = time_->timeIndex();
            const scalar mt = ph.chem.maxIntegrationTime >= 0 ? static_cast<scalar>(ph.chem.maxIntegrationTime)
                                                              : std::numeric_limits<scalar>::max() / 10;
            const scalar dt = static_cast<scalar>(time_->deltaT());
            // phaseSurfaceArrhenius: preEvaluate's Av of each surface phase.
            const std::vector<std::string>& sp = ph.chemistry->surfacePhases();
            if (!sp.empty() && ph.chemSurfPhase.empty()) {
                for (const std::string& n : sp) {
                    const int q = phaseIndex(n);
                    if (q < 0)
                        throw std::runtime_error("reactions." + ph.name + ": phaseSurfaceArrhenius phase " + n +
                                                 " is not a phase");
                    ph.chemSurfPhase.push_back(q);
                }
                ph.chemSurfAv.resize(sp.size());
            }
            for (std::size_t k = 0; k < sp.size(); ++k) {
                of13PhaseAv(ph.chemSurfPhase[k], ph.chemSurfAv[k]);
                ph.chemistry->setSurfaceArea(k, ph.chemSurfAv[k].data());
            }
            // (p's old time is the step's starting p: nothing has changed it
            // yet in this step)
            ph.chemistry->solveFoundation(dt < mt ? dt : mt, nullptr, ph.rho0.data(), pStatic_->internal().data());
        }
        if (ph.combustionKappa) {
            const thermo::FluidThermo& th = *ph.thermo;
            const fv::volScalarField* epsF = ph.turbulence ? ph.turbulence->findField("epsilon") : nullptr;
            const fv::volScalarField* nutF = ph.turbulence ? ph.turbulence->findField("nut") : nullptr;
            const scalar* eps = epsF ? epsF->internal().data() : nullptr;
            const scalar* nut = nutF ? nutF->internal().data() : nullptr;
            const scalar* mu = th.mu().internal().data();
            const scalar* rho = th.rhoField()->internal().data();
            Array<scalar> tc(nc);
            ph.chemistry->tc(tc.data());
            const scalar* ptc = tc.data();
            scalar* kap = ph.combustionKappa->internal().data();
            const scalar Cmix = ph.chem.Cmix;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar nuEff = nut ? nut[c] + mu[c] / rho[c] : mu[c] / rho[c];
                    scalar x = nuEff / ((eps ? eps[c] : scalar(0)) + small);
                    x = x > 0 ? x : scalar(0);
                    const scalar tk = Cmix * std::sqrt(x);
                    kap[c] = tk > small ? ptc[c] / (ptc[c] + tk) : scalar(1);
                });
        }
        scalar* q = ph.Qdot.data();
        ph.chemistry->Qdot(q);
        if (ph.combustionKappa) {
            const scalar* kap = ph.combustionKappa->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { q[c] = kap[c] * q[c]; });
        }
        if (ph.QdotField) ph.QdotField->setInternal(ph.Qdot);
    }
}

void TwoPhaseEulerSolver::of13NormaliseY(int i) {
    // multicomponentThermo::normaliseY: each solved Y = max(Y, 0) and Yt =
    // their sum; Y_default = 1 - Yt (cells, and the boundary conditions
    // that accept assignment), then max(0).
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    thermo::FluidThermo& th = *ph.thermo;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    if (ph.inert < 0) throw std::runtime_error("phase " + ph.name + ": a multi-component phase needs a defaultSpecie");
    Array<scalar> tc, tb;
    zeroedArrayS(tc, nc);
    zeroedArrayS(tb, nb);
    for (label k = 0; k < th.nSpecies(); ++k) {
        if (k == ph.inert) continue;
        fv::volScalarField& Y = th.Y(k);
        scalar* yc = Y.internal().data();
        scalar* yb = Y.boundary().data();
        scalar* sc = tc.data();
        scalar* sb = tb.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                yc[c] = maxS(yc[c], scalar(0));
                sc[c] += yc[c];
            });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    yb[b] = maxS(yb[b], scalar(0));
                    sb[b] += yb[b];
                });
        Y.updateGhosts();
    }
    fv::volScalarField& Y = th.Y(ph.inert);
    Array<scalar> rest(nb);
    {
        const scalar* sc = tc.data();
        const scalar* sb = tb.data();
        scalar* yc = Y.internal().data();
        scalar* r = rest.data();
        parallel_for(nc, VELA_LAMBDA(label c) { yc[c] = maxS(scalar(1) - sc[c], scalar(0)); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { r[b] = scalar(1) - sb[b]; });
    }
    scalar* yb = Y.boundary().data();
    for (label p = 0; p < Y.nPatches(); ++p) {
        const fv::PatchField<scalar>& pf = Y.patchField(p);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(rest.data(), yb);
    }
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { yb[b] = maxS(yb[b], scalar(0)); });
    Y.updateGhosts();
}

// ============================================================== step

void TwoPhaseEulerSolver::stepOf13(bool finalIter, const io::Dictionary*) {
    // prePredictor (phaseSystem::solve, fluid.correct(): the diameters, the
    // continuity errors), momentumPredictor, thermophysicalPredictor
    // (nEnergyCorrectors), pressureCorrector, correctKinematics.
    of13StageModels();
    of13StagePre(finalIter);
    of13StageMomentum(finalIter);
    of13StageEnergy(finalIter);
    of13StagePressure(finalIter);
    of13StageTransport(finalIter);
}

const io::Dictionary* TwoPhaseEulerSolver::of13Pimple() const { return case_.fvSolution().findDict(algorithm_); }

void TwoPhaseEulerSolver::of13StageModels() {
    // fvModels.correct(): the phase change rates.
    of13CorrectPhaseChange();
}

void TwoPhaseEulerSolver::of13StagePre(bool finalIter) {
    const io::Dictionary* pimple = of13Pimple();
    if (pimple && pimple->getOrDefault<bool>("momentumPredictor", false))
        io::refuse("multiphaseEulerMomentumPredictor",
                   "system/fvSolution: PIMPLE: momentumPredictor yes is not implemented in OpenFOAM 13's "
                   "multiphaseEuler forms");
    of13SolveAlphas(finalIter);
    // populationBalanceSystem::solve(), then fluid.correct() (the velocity
    // group's correct with the other diameters).
    if (pb13_.on) solvePopBal13(finalIter);
    correctDiameters();
    if (pb13_.on) correctPopBal13(finalIter);
    // IATE: the interfacial area concentration after the diameters.
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].iate) correctIATEOf13(i, finalIter);
    for (int i = 0; i < nPhases(); ++i) continuityErrors(i);
    of13PublishContinuityErrors();
}

void TwoPhaseEulerSolver::of13PublishContinuityErrors() {
    for (Phase& ph : phases_) {
        if (!ph.contErrField || ph.contErr.empty()) continue;
        ph.contErrField->setInternal(ph.contErr);
        ph.contErrField->correctBoundaryConditions();
    }
}

void TwoPhaseEulerSolver::of13StageMomentum(bool finalIter) { of13Momentum(finalIter); }

void TwoPhaseEulerSolver::of13StageEnergy(bool finalIter) {
    const io::Dictionary* pimple = of13Pimple();
    const int np = nPhases();
    const label nE = std::max<label>(1, pimple ? pimple->getOrDefault<label>("nEnergyCorrectors", 1) : 1);
    for (label e = 0; e < nE; ++e) {
        // predictThermophysicalTransport: eddyDiffusivity alphat = rho nut/Prt.
        for (int i = 0; i < np; ++i)
            if (phases_[static_cast<std::size_t>(i)].turbulence) correctEnergyTransport(i);
        of13Composition(finalIter);
        of13Energy(finalIter);
    }
}

void TwoPhaseEulerSolver::of13StagePressure(bool finalIter) {
    of13Pressure(finalIter, of13Pimple());
    for (int i = 0; i < nPhases(); ++i) updateKineticEnergy(i);
    updateDpdt();
}

void TwoPhaseEulerSolver::of13StageTransport(bool finalIter) {
    // momentumTransportCorrector and thermophysicalTransportCorrector when
    // pimple.correctTransport(): on the final outer corrector unless
    // transportCorrectionFinal (turbOnFinalIterOnly) is off.
    const io::Dictionary* pimple = of13Pimple();
    // (transportPredictionFirst: the phases' transport predictors do
    // nothing here, RAS and Stokes predict() are empty and multiphaseEuler
    // moved the thermophysical one into the energy correctors.)
    if (pimple) (void)pimple->getOrDefault<bool>("transportPredictionFirst", true);
    const bool corrFinal = pimple ? (pimple->found("transportCorrectionFinal")
                                         ? pimple->getOrDefault<bool>("transportCorrectionFinal", true)
                                         : pimple->getOrDefault<bool>("turbOnFinalIterOnly", true))
                                  : true;
    if (!corrFinal || finalIter) correctPhaseTurbulence(finalIter);
}

// alphaContactAngle (OpenFOAM 13): contactAngleProperties { <phase> {
// theta0 [deg]; [uTheta; thetaA; thetaR;] } ... }.
void TwoPhaseEulerSolver::of13ReadContactAngles() {
    const scalar deg = scalar(M_PI / 180.0);
    for (Phase& ph : phases_) {
        ph.of13Theta.assign(static_cast<std::size_t>(ph.alpha->nPatches()), {});
        for (label p = 0; p < ph.alpha->nPatches(); ++p) {
            if (ph.alpha->patchField(p).type() != "alphaContactAngle") continue;
            const io::PatchFieldData& pd = ph.alphaData.patches.at(static_cast<std::size_t>(p));
            const io::Dictionary* cd = pd.dict.findDict("contactAngleProperties");
            if (!cd)
                throw std::runtime_error(ph.alpha->name() + ": patch " + pd.name +
                                         ": alphaContactAngle needs contactAngleProperties");
            for (const std::string& o : cd->keys()) {
                const io::Dictionary& d = cd->subDict(o);
                Phase::Of13Theta th;
                th.other = o;
                th.theta0 = d.get<scalar>("theta0") * deg;
                th.dynamic = d.findEntry("uTheta") != nullptr;
                if (th.dynamic) {
                    th.uTheta = d.get<scalar>("uTheta");
                    th.thetaA = d.get<scalar>("thetaA") * deg;
                    th.thetaR = d.get<scalar>("thetaR") * deg;
                }
                ph.of13Theta[static_cast<std::size_t>(p)].push_back(th);
            }
        }
    }
}

// correctContactAngle: on patches where both fractions are alphaContactAngle,
// the angle of phase i against j (or j's against i, reversed: pi - theta),
// dynamic from phase i's wall slip velocity; nHatp = a n + b nHatp,
// normalised with deltaN. nf holds nHatfv . Sf; the boundary nHatfv is
// rebuilt from the same face gradients.
void TwoPhaseEulerSolver::of13ContactAngle(int i, int j, fv::surfaceScalarField& nf) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const Phase& pi = phases_[static_cast<std::size_t>(i)];
    const Phase& pj = phases_[static_cast<std::size_t>(j)];
    if (pi.of13Theta.empty() || pj.of13Theta.empty()) return;
    bool any = false;
    for (std::size_t p = 0; p < pi.of13Theta.size(); ++p)
        any = any || pi.alpha->patchField(static_cast<label>(p)).type() == "alphaContactAngle";
    if (!any) return;
    const fv::volScalarField& ai = *pi.alpha;
    const fv::volScalarField& aj = *pj.alpha;
    const auto gi = fv::fvc::interpolate(fv::fvc::grad(ai, schemes_.grad("grad(" + ai.name() + ")")));
    const auto gj = fv::fvc::interpolate(fv::fvc::grad(aj, schemes_.grad("grad(" + aj.name() + ")")));
    const auto aif = fv::fvc::interpolate(ai);
    const auto ajf = fv::fvc::interpolate(aj);
    const Vec3* gip = gi.values().data();
    const Vec3* gjp = gj.values().data();
    const scalar* aip = aif.values().data();
    const scalar* ajp = ajf.values().data();
    const scalar dN = deltaN_;
    scalar* o = nf.values().data();
    for (std::size_t p = 0; p < pi.of13Theta.size(); ++p) {
        const bool ci = ai.patchField(static_cast<label>(p)).type() == "alphaContactAngle";
        const bool cj = aj.patchField(static_cast<label>(p)).type() == "alphaContactAngle";
        if (!ci && !cj) continue;
        const std::string& pn = ctx.patches()[p].name;
        if (ci != cj)
            throw std::runtime_error("alphaContactAngle boundary condition specified on patch " + pn + " for " +
                                     (ci ? ai.name() : aj.name()) + " but not for " + (ci ? aj.name() : ai.name()));
        const Phase::Of13Theta* a = nullptr;
        const Phase::Of13Theta* b = nullptr;
        for (const auto& t : pi.of13Theta[p])
            if (t.other == pj.name) a = &t;
        for (const auto& t : pj.of13Theta[p])
            if (t.other == pi.name) b = &t;
        if (!a && !b)
            throw std::runtime_error("Neither alphaContactAngle boundary condition specified on patch " + pn +
                                     " for " + ai.name() + " and " + aj.name() +
                                     " contains properties for the other phase");
        Phase::Of13Theta tp;
        if (a) {
            tp = *a;
        } else {
            tp = *b;
            tp.theta0 = scalar(M_PI) - b->theta0;
            tp.thetaA = scalar(M_PI) - b->thetaA;
            tp.thetaR = scalar(M_PI) - b->thetaR;
        }
        if (a && b) {
            const bool same = std::fabs(a->theta0 - (scalar(M_PI) - b->theta0)) < scalar(1e-12) && a->dynamic == b->dynamic &&
                              (!a->dynamic || (a->uTheta == b->uTheta &&
                                               std::fabs(a->thetaA - (scalar(M_PI) - b->thetaA)) < scalar(1e-12) &&
                                               std::fabs(a->thetaR - (scalar(M_PI) - b->thetaR)) < scalar(1e-12)));
            if (!same)
                throw std::runtime_error("The alphaContactAngle boundary conditions specified on patch " + pn + " for " +
                                         ai.name() + " and " + aj.name() + " contain inconsistent properties");
        }
        const label start = ctx.patches()[p].start, nInt = v.m.nInternalFaces;
        const label n = ctx.patches()[p].size;
        const Vec3* Ui = pi.U->internal().data();
        const Vec3* Ub = pi.U->boundary().data();
        const scalar theta0 = tp.theta0, thetaA = tp.thetaA, thetaR = tp.thetaR, uTheta = tp.uTheta;
        const bool dynamic = tp.dynamic;
        parallel_for(
            n, VELA_LAMBDA(label k) {
                const label f = start + k;
                if (v.active(f) == 0) return;
                const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
                Vec3 nP = g / (magV(g) + dN);
                const Vec3 Af = v.m.Sf[f] / v.m.magSf[f];
                scalar theta = theta0;
                if (dynamic) {
                    Vec3 uw = Ui[v.m.owner[f]] - Ub[f - nInt];
                    uw = uw - dot(Af, uw) * Af;
                    Vec3 nw = nP - dot(Af, nP) * Af;
                    nw = nw / (magV(nw) + kSmallValue);
                    theta += (thetaA - thetaR) * std::tanh(dot(nw, uw) / uTheta);
                }
                const scalar a12 = dot(nP, Af);
                const scalar b1 = std::cos(theta);
                const scalar b2 = std::cos(std::acos(a12) - theta);
                const scalar det = scalar(1) - a12 * a12;
                const scalar aa = (b1 - a12 * b2) / det;
                const scalar bb = (b2 - a12 * b1) / det;
                nP = aa * Af + bb * nP;
                nP = nP / (magV(nP) + dN);
                o[f] = dot(nP, v.m.Sf[f]);
            });
    }
}

void TwoPhaseEulerSolver::of13ReadControls() {
    // phaseProperties referencePhase; the alpha controls (nAlphaSubCycles |
    // nSubCycles, nAlphaCorr | nCorrectors, MULESCorr, MULESCorrRelax,
    // vDotResidualAlpha, clip, MULES); PIMPLE dragCorrection and
    // VmDdtCorrection.
    of13ReadContactAngles();
    of13ReadPhaseChange();
    of13Reference_ = -1;
    if (const io::Entry* e = referencePhaseEntry_) {
        e->markUsed();
        const io::TokenList& ts = e->stream();
        if (ts.empty() || (ts.front().type != io::Token::Type::Word && ts.front().type != io::Token::Type::String))
            throw std::runtime_error("phaseProperties: referencePhase must name a phase");
        const std::string r = ts.front().text;
        for (int i = 0; i < nPhases(); ++i)
            if (phases_[static_cast<std::size_t>(i)].name == r) of13Reference_ = i;
        if (of13Reference_ < 0) throw std::runtime_error("phaseProperties: unknown referencePhase " + r);
    }
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), phases_[0].alpha->name());
    {
        // OpenFOAM 13 reads nAlphaSubCycles (or nSubCycles) as a Function1
        // of the Courant number; a constant stays a plain count.
        const std::string k = ad.found("nAlphaSubCycles") ? "nAlphaSubCycles" : "nSubCycles";
        if (!ad.found(k)) {
            nAlphaSubCycles_ = 1;
        } else {
            of13NSubCycles_ = fv::Function1<scalar>::New(k, ad);
            if (of13NSubCycles_->isConstant()) {
                nAlphaSubCycles_ = static_cast<label>(std::ceil(of13NSubCycles_->value(0.0)));
                of13NSubCycles_.reset();
            } else {
                nAlphaSubCycles_ = 1;  // set from the Courant number each step
            }
        }
    }
    // nCorrectors, else the older nAlphaCorr (OpenFOAM 13 ignores
    // nAlphaCorr when both are given).
    if (ad.found("nCorrectors")) {
        nAlphaCorr_ = ad.get<label>("nCorrectors");
        if (const io::Entry* e = ad.findEntry("nAlphaCorr")) e->markUsed();
    } else {
        nAlphaCorr_ = ad.getOrDefault<label>("nAlphaCorr", 1);
    }
    of13MulesCorr_ = ad.getOrDefault<bool>("MULESCorr", false);
    of13MulesCorrRelax_ = static_cast<scalar>(ad.getOrDefault<double>("MULESCorrRelax", 0.5));
    of13VDotResidualAlpha_ = static_cast<scalar>(ad.getOrDefault<double>("vDotResidualAlpha", 1e-4));
    of13Clip_ = ad.getOrDefault<bool>("clip", true);
    of13Mules_ = fv::mules::readFoundationControls(ad);
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        of13DragCorrection_ = d->getOrDefault<bool>("dragCorrection", false);
        of13VmDdtCorrection_ = d->getOrDefault<bool>("VmDdtCorrection", false);
    }
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nSubCycles must be at least 1");
    // pressureReference (PIMPLE pRefCell | pRefPoint, pRefValue), used when
    // every phase is incompressible (rhoConst, incompressiblePerfectGas,
    // icoPolynomial, Boussinesq) and p_rgh needs a reference level.
    of13PRefCell_ = -1;
    of13PRefValue_ = 0;
    {
        bool incompressible = true;
        for (const Phase& ph : phases_) {
            const int e = ph.thermo->properties().eos;
            using P = thermo::ThermoProperties;
            if (!(e == P::rhoConst || e == P::incompressiblePerfectGas || e == P::icoPolynomial || e == P::Boussinesq))
                incompressible = false;
        }
        if (incompressible && p_->needReference()) {
            const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
            if (d && d->found("pRefCell")) {
                of13PRefCell_ = d->get<label>("pRefCell");
            } else if (d && d->found("pRefPoint")) {
                const Vec3 pt = d->get<Vec3>("pRefPoint");
                const auto& C = mesh_->hostGeometry().cellCentres;
                scalar best = std::numeric_limits<scalar>::max();
                for (std::size_t c = 0; c < C.size(); ++c) {
                    const scalar dd = magSqr(C[c] - pt);
                    if (dd < best) {
                        best = dd;
                        of13PRefCell_ = static_cast<label>(c);
                    }
                }
            } else {
                throw std::runtime_error("fvSolution/" + algorithm_ +
                                         ": p_rgh needs a reference level; set pRefCell or pRefPoint, and pRefValue");
            }
            of13PRefValue_ = static_cast<scalar>(d->get<double>("pRefValue"));
            if (of13PRefCell_ < 0 || of13PRefCell_ >= ctx_->nCells())
                throw std::runtime_error("fvSolution/" + algorithm_ + ": pRefCell out of range");
        }
    }
    // OpenFOAM's calculated patches of the static pressure and the mixture
    // density keep the values assigned to them.
    for (fv::volScalarField* f : {pStatic_.get(), rho_.get()}) {
        if (!f) continue;
        for (label pi = 0; pi < f->nPatches(); ++pi)
            if (auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&f->patchField(pi))) mp->setFreeCalculated();
    }
    if (of13Reference_ >= 0) {
        // The reference phase's fraction is not read: calculated patches,
        // 1 - the sum of the others (phaseModel, phaseSystem constructors).
        fv::volScalarField& r = *phases_[static_cast<std::size_t>(of13Reference_)].alpha;
        for (label pi = 0; pi < r.nPatches(); ++pi) {
            const fv::PatchField<scalar>& pf = r.patchField(pi);
            if (pf.isEmpty() || pf.coupled()) continue;
            fv::PatchFieldSpec<scalar> spec;
            spec.type = "calculated";
            spec.fieldName = r.name();
            spec.value.assign(static_cast<std::size_t>(pf.size()), scalar(0));
            r.setPatchField(pi, fv::makePatchField<scalar>(*ctx_, pi, spec));
            if (auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&r.patchField(pi))) mp->setFreeCalculated();
        }
        // phaseSystem builds the mixture flux before it sets the reference
        // fraction, which is still 0 then: the reference phase is not in
        // the first step's phi.
        {
            scalar* ri = r.internal().data();
            scalar* rb = r.boundary().data();
            const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
            parallel_for(nc, VELA_LAMBDA(label c) { ri[c] = scalar(0); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = scalar(0); });
            r.updateGhosts();
            mixtureFlux();
        }
        std::vector<int> solve;
        for (int i = 0; i < nPhases(); ++i)
            if (i != of13Reference_) solve.push_back(i);
        of13ReferenceAlpha(solve);
    }
}

// ============================================================== phase change

void TwoPhaseEulerSolver::of13SideHeatTransfer(const MPair& pr, int phase, scalar residualAlpha,
                                               Array<scalar>& K) const {
    // blendedSidedHeatTransferModel::KinThe(phase): f1D2 K(a in b, in the
    // phase) + f2D1 K(b in a, in the phase).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const int s = phase == pr.a ? 0 : 1;
    const MPair::SideHt& m12 = pr.htSide[s][0];
    const MPair::SideHt& m21 = pr.htSide[s][1];
    fv::volScalarField F1 = calculated(ctx, "f1D2");
    fv::volScalarField F2 = calculated(ctx, "f2D1");
    of13Blending(2, pr, m12.present ? &F1 : nullptr, m21.present ? &F2 : nullptr);
    Array<scalar> K12, K21;
    if (m12.present) {
        K12 = Array<scalar>(nc);
        heatTransferK(m12.type, m12.Nu, pr.a, pr.b, residualAlpha < 0 ? m12.residualAlpha : residualAlpha, false,
                      K12.data());
    }
    if (m21.present) {
        K21 = Array<scalar>(nc);
        heatTransferK(m21.type, m21.Nu, pr.b, pr.a, residualAlpha < 0 ? m21.residualAlpha : residualAlpha, false,
                      K21.data());
    }
    K = Array<scalar>(nc);
    scalar* o = K.data();
    const scalar* f1 = F1.internal().data();
    const scalar* f2 = F2.internal().data();
    const scalar* k12 = m12.present ? K12.data() : nullptr;
    const scalar* k21 = m21.present ? K21.data() : nullptr;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar x = 0;
            if (k12) x += f1[c] * k12[c];
            if (k21) x += f2[c] * k21[c];
            o[c] = x;
        });
}

void TwoPhaseEulerSolver::of13PhaseChangeH(const Of13PhaseChange& pc, scalar residualAlpha, Array<scalar>& H1,
                                           Array<scalar>& H2) const {
    const MPair& pr = mpairs_[static_cast<std::size_t>(pc.mpair)];
    of13SideHeatTransfer(pr, pc.p1, residualAlpha, H1);
    of13SideHeatTransfer(pr, pc.p2, residualAlpha, H2);
}

void TwoPhaseEulerSolver::of13ReadPhaseChange() {
    // fvModels heatTransferLimitedPhaseChange (translated to
    // foundationPhaseChange): phases (p1 p2), energySemiImplicit,
    // pressureImplicit (no), saturationTemperature (constant), the field
    // relaxation factor <name>:mDot (required) and <name>:mDot read if
    // present.
    of13Pc_.clear();
    const label nc = ctx_->nCells();
    for (const auto& o : fvOptions_->options()) {
        if (o->type() != "foundationPhaseChange") continue;
        const io::Dictionary& d = o->optionDict();
        const std::string src = "fvModels/" + o->name();
        const std::string model = d.get<std::string>("model");
        if (model != "heatTransferLimitedPhaseChange" && model != "massDiffusionLimitedPhaseChange" &&
            model != "wallBoiling" && model != "reactionDrivenPhaseChange" && model != "cavitation" &&
            model != "phaseSurfaceBoiling")
            io::refuse("fvModel", src + ": phase change model " + model +
                                      " is not implemented (heatTransferLimitedPhaseChange, "
                                      "massDiffusionLimitedPhaseChange, reactionDrivenPhaseChange, wallBoiling, "
                                      "phaseSurfaceBoiling)");
        Of13PhaseChange pc;
        pc.name = o->name();
        const auto names = d.get<std::vector<std::string>>("phases");
        if (names.size() != 2) throw std::runtime_error(src + ": phases must name two phases");
        pc.p1 = pc.p2 = -1;
        for (int i = 0; i < nPhases(); ++i) {
            if (phases_[static_cast<std::size_t>(i)].name == names[0]) pc.p1 = i;
            if (phases_[static_cast<std::size_t>(i)].name == names[1]) pc.p2 = i;
        }
        if (pc.p1 < 0 || pc.p2 < 0 || pc.p1 == pc.p2) throw std::runtime_error(src + ": unknown phases");
        for (std::size_t q = 0; q < mpairs_.size(); ++q) {
            const MPair& pr = mpairs_[q];
            if ((pr.a == pc.p1 && pr.b == pc.p2) || (pr.a == pc.p2 && pr.b == pc.p1)) pc.mpair = static_cast<int>(q);
        }
        if (model == "cavitation") {
            // multiphaseEuler::cavitation (phases (liquid vapour)): mDot =
            // c (p - pSat) - v (p - pSat) from the compressible cavitation
            // model's mDotcvP (c, v), evaluated where it is used; all the
            // latent heat goes to the liquid (Lfraction 0); the pressure
            // equations of both phases get correction(Sp(c - v, p_rgh)).
            pc.kind = 4;
            pc.semiImplicit = d.get<bool>("energySemiImplicit");
            const std::string cm = d.get<std::string>("cavitationModel");
            if (cm != "Kunz")
                io::refuse("fvModel", src + ": cavitation model " + cm +
                                          " is not implemented on OpenFOAM 13's "
                                          "multiphaseEuler (Kunz)");
            if (d.findDict("pSat"))
                io::refuse("fvModel", src + ": pSat as a saturation pressure model is not implemented (a constant)");
            pc.cav.pSat = static_cast<scalar>(d.get<double>("pSat"));
            pc.cav.UInf = static_cast<scalar>(d.get<double>("UInf"));
            pc.cav.tInf = static_cast<scalar>(d.get<double>("tInf"));
            pc.cav.Cc = static_cast<scalar>(d.get<double>("Cc"));
            pc.cav.Cv = static_cast<scalar>(d.get<double>("Cv"));
            pc.pressureImplicit = true;
            zeroedArrayS(pc.mDot, nc);
            zeroedArrayS(pc.dmDotdp, nc);
            of13Pc_.push_back(std::move(pc));
            continue;
        }
        if (model == "reactionDrivenPhaseChange") {
            // mDot(specie) = alpha1 R(specie) of the first phase's reactions,
            // evaluated where it is used.
            pc.kind = 3;
            pc.semiImplicit = d.get<bool>("energySemiImplicit");
            pc.species = d.get<std::vector<std::string>>("species");
            if (pc.species.empty()) throw std::runtime_error(src + ": species is empty");
            const Phase& r1 = phases_[static_cast<std::size_t>(pc.p1)];
            if (!r1.reactingPhase)
                throw std::runtime_error(src + ": Model " + pc.name + " of type " + model +
                                         " requires the first phase (i.e., " + r1.name + ") to be reacting");
            for (const std::string& sp : pc.species) {
                if (of13PhaseChangeSpecie(pc, 0, sp) < 0)
                    throw std::runtime_error(src + ": specie " + sp + " is not a specie of phase " + r1.name);
                (void)of13PhaseChangeSpecie(pc, 1, sp);
            }
            zeroedArrayS(pc.mDot, nc);
            // cacheTemporaryObjects: the rates OpenFOAM keeps for function
            // objects (writeObjects writes them as tmp<name>).
            std::vector<std::string> cached;
            if (const io::Entry* ce = case_.control().dict.findEntry("cacheTemporaryObjects"); ce && ce->isStream())
                for (const io::Token& t : ce->stream())
                    if (t.isStringOrWord()) cached.push_back(t.text);
            pc.cachedMDot.resize(pc.species.size());
            for (std::size_t q = 0; q < pc.species.size(); ++q) {
                const std::string n = pc.name + ":mDot_" + pc.species[q];
                if (std::find(cached.begin(), cached.end(), n) == cached.end()) continue;
                pc.cachedMDot[q] = std::make_unique<fv::volScalarField>(calculated(*ctx_, n));
                ctx_->registry().add(n, *pc.cachedMDot[q]);
                ctx_->registry().setModelSource(n, {1, -3, -1, 0, 0, 0, 0});
            }
            of13Pc_.push_back(std::move(pc));
            continue;
        }
        if (model == "phaseSurfaceBoiling") {
            pc.kind = 5;
            pc.semiImplicit = d.get<bool>("energySemiImplicit");
            zeroedArrayS(pc.mDot, nc);
            of13ReadPhaseChangeField(pc.name + ":mDot", pc.mDot);
            of13ReadSaturation(pc, d, src);
            of13ReadSurfaceBoiling(pc, d, src);
            of13Pc_.push_back(std::move(pc));
            continue;
        }
        if (model == "wallBoiling") {
            // No interfacial heat transfer is needed; the wall functions
            // give the rate.
            pc.kind = 2;
            pc.semiImplicit = d.get<bool>("energySemiImplicit");
            zeroedArrayS(pc.mDot, nc);
            of13ReadPhaseChangeField(pc.name + ":mDot", pc.mDot);
            of13ReadSaturation(pc, d, src);
            of13ReadWallBoiling(pc, d, src);
            of13Pc_.push_back(std::move(pc));
            continue;
        }
        if (pc.mpair < 0 || !mpairs_[static_cast<std::size_t>(pc.mpair)].htSided)
            throw std::runtime_error(src +
                                     ": no two-resistance heat transfer models found that provide a heat "
                                     "transfer coefficient between phases " +
                                     names[0] + " and " + names[1]);
        pc.semiImplicit = d.get<bool>("energySemiImplicit");
        zeroedArrayS(pc.mDot, nc);
        of13ReadPhaseChangeField(pc.name + ":mDot", pc.mDot);
        if (model == "massDiffusionLimitedPhaseChange") {
            of13ReadMassDiffusion(pc, d, src);
            of13Pc_.push_back(std::move(pc));
            continue;
        }
        pc.pressureImplicit = d.get<bool>("pressureImplicit");
        if (pc.pressureImplicit) zeroedArrayS(pc.dmDotdp, nc);
        of13ReadSaturation(pc, d, src);
        const double r = fv::relaxFactor(case_.fvSolution(), "fields", pc.name + ":mDot", false);
        if (r <= 0)
            throw std::runtime_error(case_.fvSolution().sourceName() +
                                     ": cannot find the field relaxation factor for '" + pc.name +
                                     ":mDot' (relaxationFactors/fields)");
        pc.relax = static_cast<scalar>(r);
        of13Pc_.push_back(std::move(pc));
    }
}

bool TwoPhaseEulerSolver::of13ReadPhaseChangeField(const std::string& fn, Array<scalar>& out) const {
    // A volScalarField::Internal of the start time, if present.
    const label nc = ctx_->nCells();
    if (!case_.hasField(fn, startTimeName_)) return false;
    const io::FieldData f = case_.readField(fn, startTimeName_);
    if (f.internalUniform) {
        const scalar x = f.internal.empty() ? scalar(0) : static_cast<scalar>(f.internal[0]);
        if (out.size() != nc) out = Array<scalar>(nc);
        scalar* m = out.data();
        parallel_for(nc, VELA_LAMBDA(label c) { m[c] = x; });
    } else {
        std::vector<scalar> h(f.internal.begin(), f.internal.end());
        if (static_cast<label>(h.size()) != nc) throw std::runtime_error(fn + ": wrong size");
        out = Array<scalar>(h);
    }
    return true;
}

void TwoPhaseEulerSolver::of13CorrectMDot(Of13PhaseChange& pc) {
    // mDot = (1 - f) mDot + f (H1 (T1 - Tsat) + H2 (T2 - Tsat))/L with
    // L = ha2(p, Tsat) - ha1(p, Tsat) and H at residualAlpha 0.
    const label nc = ctx_->nCells();
    log_ << "heatTransferLimitedPhaseChange: " << pc.name << "\n";
    const Phase& p1 = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& p2 = phases_[static_cast<std::size_t>(pc.p2)];
    Array<scalar> TsA(nc);
    of13Tsat(pc, pStatic_->internal().data(), nc, TsA.data());
    const scalar* TsC = TsA.data();
    {
        // gMin/gAverage/gMax: the average is the sum over the cells over
        // their number.
        const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(nc)));
        scalar mn, mx, sT;
        if (pc.satType == 0) {
            mn = mx = pc.Tsat;
            sT = 0;
            for (label c = 0; c < nc; ++c) sT += pc.Tsat;
        } else {
            // On the device, as the other log statistics of this solver.
            mn = -parallel::max(parallel_max<scalar>(
                nc, VELA_LAMBDA(label c) { return -TsC[c]; }, std::numeric_limits<scalar>::lowest()));
            mx = parallel::max(parallel_max<scalar>(
                nc, VELA_LAMBDA(label c) { return TsC[c]; }, std::numeric_limits<scalar>::lowest()));
            sT = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return TsC[c]; });
        }
        sT = parallel::sum(sT);
        log_ << "    min/mean/max Tsat = " << num(mn) << '/' << num(sT / n) << '/' << num(mx) << "\n";
    }
    Array<scalar> H1, H2;
    of13PhaseChangeH(pc, scalar(0), H1, H2);
    const thermo::FluidThermo::MixtureView m1 = p1.thermo->mixtureView();
    const thermo::FluidThermo::MixtureView m2 = p2.thermo->mixtureView();
    const scalar* p = pStatic_->internal().data();
    const scalar* T1 = p1.thermo->T().internal().data();
    const scalar* T2 = p2.thermo->T().internal().data();
    const scalar* h1 = H1.data();
    const scalar* h2 = H2.data();
    const scalar f = pc.relax;
    scalar* m = pc.mDot.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar Ts = TsC[c];
            const scalar L = m2.cell(c).Ha(p[c], Ts) - m1.cell(c).Ha(p[c], Ts);
            m[c] = (scalar(1) - f) * m[c] + f * (h1[c] * (T1[c] - Ts) + h2[c] * (T2[c] - Ts)) / L;
        });
    const scalar mn = -parallel::max(
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -m[c]; }, std::numeric_limits<scalar>::lowest()));
    const scalar mx = parallel::max(
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return m[c]; }, std::numeric_limits<scalar>::lowest()));
    const scalar sm = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m[c]; }));
    const scalar n = static_cast<scalar>(parallel::sum(static_cast<long long>(nc)));
    log_ << "    min/mean/max mDot = " << num(mn) << '/' << num(sm / n) << '/' << num(mx) << "\n";
    if (pc.pressureImplicit) {
        // TsatPrime = (Tsat(p + dp/2) - Tsat(p - dp/2))/dp, dp = rootSmall
        // gAverage(p) (zero for a constant Tsat); dmDotdp = (1 - f) dmDotdp
        // - f (H1 + H2) TsatPrime/L.
        Array<scalar> Tp(nc);
        scalar* tp = Tp.data();
        if (pc.satType == 0) {
            parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = 0; });
        } else {
            const scalar sp = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return p[c]; }));
            const scalar dp = std::sqrt(std::numeric_limits<scalar>::epsilon()) * (sp / n);
            Array<scalar> pa(nc), pb(nc), Ta(nc), Tb(nc);
            scalar* xa = pa.data();
            scalar* xb = pb.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    xa[c] = p[c] + dp / 2;
                    xb[c] = p[c] - dp / 2;
                });
            of13Tsat(pc, pa.data(), nc, Ta.data());
            of13Tsat(pc, pb.data(), nc, Tb.data());
            const scalar* ta = Ta.data();
            const scalar* tb = Tb.data();
            parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = (ta[c] - tb[c]) / dp; });
        }
        scalar* dd = pc.dmDotdp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar Ts = TsC[c];
                const scalar L = m2.cell(c).Ha(p[c], Ts) - m1.cell(c).Ha(p[c], Ts);
                dd[c] = (scalar(1) - f) * dd[c] - f * (h1[c] + h2[c]) * tp[c] / L;
            });
    }
}

void TwoPhaseEulerSolver::of13CorrectPhaseChange() {
    for (Of13PhaseChange& pc : of13Pc_) {
        if (pc.kind == 3 || pc.kind == 4) continue;
        if (pc.kind == 1)
            of13CorrectMassDiffusion(pc);
        else if (pc.kind == 2)
            of13CorrectWallBoiling(pc);
        else if (pc.kind == 5)
            of13CorrectSurfaceBoiling(pc);
        else
            of13CorrectMDot(pc);
    }
}

void TwoPhaseEulerSolver::of13ReactionMDot(const Of13PhaseChange& pc, int q, Array<scalar>& out) const {
    // reactionDrivenPhaseChange::mDot(specie) = 0 + alpha1 R(specie); q < 0:
    // the sum over the model's species (phaseChange::mDot()).
    const label nc = ctx_->nCells();
    if (out.size() != nc) out = Array<scalar>(nc);
    scalar* o = out.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
    const Phase& r1 = phases_[static_cast<std::size_t>(pc.p1)];
    const scalar* a = r1.alpha->internal().data();
    // The rates as the phase's species equations use them (zero until the
    // first chemistry solve).
    if (!r1.chemistry) return;
    const scalar* kap = r1.combustionKappa ? r1.combustionKappa->internal().data() : nullptr;
    const std::size_t b = q < 0 ? 0 : static_cast<std::size_t>(q);
    const std::size_t e = q < 0 ? pc.species.size() : b + 1;
    for (std::size_t j = b; j < e; ++j) {
        Array<scalar> m(nc);
        scalar* mj = m.data();
        const scalar* RR = r1.chemistry->RR(of13PhaseChangeSpecie(pc, 0, pc.species[j]));
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar R = kap ? kap[c] * RR[c] : RR[c];
                mj[c] = scalar(0) + a[c] * R;
            });
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + mj[c]; });
    }
}

void TwoPhaseEulerSolver::of13CavitationCoeffs(const Of13PhaseChange& pc, Array<scalar>& c, Array<scalar>& v) const {
    // compressible::cavitationModels::Kunz::mDotcvP, as mDot12P (c, v):
    // c = mcCoeff alphav sqr(alphal) pos0(p - pSat)/max(p - pSat, 0.01 pSat),
    // v = -mvCoeff alphal neg(p - pSat); mcCoeff = Cc rhov/tInf, mvCoeff =
    // Cv rhov/(0.5 rhol sqr(UInf) tInf); alphas clipped to [0, 1], p the
    // static pressure.
    const label nc = ctx_->nCells();
    if (c.size() != nc) c = Array<scalar>(nc);
    if (v.size() != nc) v = Array<scalar>(nc);
    const Phase& l = phases_[static_cast<std::size_t>(pc.p1)];
    const Phase& g = phases_[static_cast<std::size_t>(pc.p2)];
    const scalar* al = l.alpha->internal().data();
    const scalar* av = g.alpha->internal().data();
    const scalar* rl = l.thermo->rhoField()->internal().data();
    const scalar* rv = g.thermo->rhoField()->internal().data();
    const scalar* p = pStatic_->internal().data();
    const Of13PhaseChange::Cavitation k = pc.cav;
    // mDot12P: the interface orders its phases by index, so the liquid is
    // its phase 2 (the pair reversed) when it comes after the vapour.
    const bool rev = pc.p1 > pc.p2;
    scalar* oc = c.data();
    scalar* ov = v.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar a1 = minS(maxS(al[i], scalar(0)), scalar(1));
            const scalar a2 = minS(maxS(av[i], scalar(0)), scalar(1));
            const scalar dp = p[i] - k.pSat;
            const scalar mc = (k.Cc * rv[i]) / k.tInf;
            const scalar mv = (k.Cv * rv[i]) / (((scalar(0.5) * rl[i]) * (k.UInf * k.UInf)) * k.tInf);
            const scalar cc =
                (((mc * a2) * (a1 * a1)) * (dp >= 0 ? scalar(1) : scalar(0))) / maxS(dp, scalar(0.01) * k.pSat);
            const scalar vv = -((mv * a1) * (dp < 0 ? scalar(1) : scalar(0)));
            oc[i] = rev ? vv : cc;
            ov[i] = rev ? cc : vv;
        });
}

void TwoPhaseEulerSolver::of13CavitationMDot(const Of13PhaseChange& pc, Array<scalar>& out) const {
    // multiphaseEulerCavitation::mDot() = c (p - pSat1) - v (p - pSat2).
    Array<scalar> c, v;
    of13CavitationCoeffs(pc, c, v);
    const label nc = ctx_->nCells();
    if (out.size() != nc) out = Array<scalar>(nc);
    const scalar* p = pStatic_->internal().data();
    const scalar ps = pc.cav.pSat;
    const scalar* cc = c.data();
    const scalar* vv = v.data();
    scalar* o = out.data();
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = cc[i] * (p[i] - ps) - vv[i] * (p[i] - ps); });
}

const scalar* TwoPhaseEulerSolver::of13PhaseChangeRate(const Of13PhaseChange& pc, Array<scalar>& scratch) const {
    if (pc.kind == 4) {
        of13CavitationMDot(pc, scratch);
        return scratch.data();
    }
    if (pc.kind != 3) return pc.mDot.data();
    of13ReactionMDot(pc, -1, scratch);
    return scratch.data();
}

void TwoPhaseEulerSolver::of13PressurePhaseChange() {
    // addSup(alpha, rho, p_rgh): heatTransferLimitedPhaseChange corrects
    // mDot before the first phase's pressure source of each corrector,
    // massDiffusionLimitedPhaseChange only before the first pressure
    // equation after correct().
    for (Of13PhaseChange& pc : of13Pc_) {
        if (pc.kind == 3) continue;
        if (pc.kind == 4) {
            // The pressure linearisation c - v, from the current state.
            Array<scalar> c, v;
            of13CavitationCoeffs(pc, c, v);
            scalar* dd = pc.dmDotdp.data();
            const scalar* cc = c.data();
            const scalar* vv = v.data();
            parallel_for(ctx_->nCells(), VELA_LAMBDA(label k) { dd[k] = cc[k] - vv[k]; });
            continue;
        }
        if (pc.kind == 1) {
            if (pc.pressureIndex == 0) of13MassDiffusionMDot(pc);
            ++pc.pressureIndex;
        } else if (pc.kind == 2) {
            of13CorrectWallBoiling(pc);
        } else if (pc.kind == 5) {
            of13CorrectSurfaceBoiling(pc);
        } else {
            of13CorrectMDot(pc);
        }
    }
}

bool TwoPhaseEulerSolver::of13PhaseChangeMass(int i, Array<scalar>& m) const {
    // massTransfer S = sign mDot: -1 for the first phase, +1 the second.
    bool any = false;
    const label nc = ctx_->nCells();
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.p1 != i && pc.p2 != i) continue;
        if (m.size() != nc) zeroedArrayS(m, nc);
        const scalar s = pc.p1 == i ? scalar(-1) : scalar(1);
        Array<scalar> rateScratch;
        const scalar* d = of13PhaseChangeRate(pc, rateScratch);
        scalar* o = m.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + s * d[c]; });
        any = true;
    }
    return any;
}

void TwoPhaseEulerSolver::of13PhaseChangeMomentum(int i, fv::fvVectorMatrix& M) const {
    // eqn == posPart(S) U_other + fvm::Sp(negPart(S), U).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.p1 != i && pc.p2 != i) continue;
        const scalar s = pc.p1 == i ? scalar(-1) : scalar(1);
        const Vec3* Uo = phases_[static_cast<std::size_t>(pc.p1 == i ? pc.p2 : pc.p1)].U->internal().data();
        Array<scalar> rateScratch;
        const scalar* d = of13PhaseChangeRate(pc, rateScratch);
        scalar* D = M.ldu().diag().data();
        Vec3* S = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar x = s * d[c];
                const scalar V = v.m.V[c];
                S[c] += (V * maxS(x, scalar(0))) * Uo[c];
                D[c] += V * -minS(x, scalar(0));
            });
    }
}

const TwoPhaseEulerSolver::Of13FieldSource& TwoPhaseEulerSolver::of13FieldSource(const std::string& field,
                                                                                 const std::string& model) const {
    const std::string key = field + "/" + model;
    for (const auto& e : of13FieldSources_)
        if (e.first == key) return e.second;
    const io::FieldData fd = case_.readField(field, startTimeName_);
    const std::string where = startTimeName_ + "/" + field + ": sources/" + model;
    const io::Dictionary* src = fd.extra.findDict("sources");
    const io::Entry* e = src ? src->findEntry(model) : nullptr;
    if (!e || !e->isDict())
        io::refuse("of13PhaseChangeField", "fvModels " + model + ": phase change into " + field +
                                               ": the other phase has no such field, and " + startTimeName_ + "/" +
                                               field + " has no sources/" + model + " entry");
    const io::Dictionary& sd = e->dict();
    const std::string type = sd.get<std::string>("type");
    Of13FieldSource fs;
    if (type == "uniformInletOutlet") {
        fs.type = 0;
        fs.value = fv::Function1<scalar>::New("uniformInletValue", sd);
    } else if (type == "uniformFixedValue") {
        fs.type = 1;
        fs.value = fv::Function1<scalar>::New("uniformValue", sd);
    } else if (type == "internal") {
        fs.type = 2;
    } else {
        io::refuse("of13PhaseChangeField",
                   where + ": type " + type + " is not implemented (uniformInletOutlet, uniformFixedValue, internal)");
    }
    of13FieldSources_.emplace_back(key, std::move(fs));
    return of13FieldSources_.back().second;
}

void TwoPhaseEulerSolver::of13PhaseChangeTurbulence(int i, fv::fvScalarMatrix& M) const {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const std::string& psiName = M.psi().name();
    const std::string& own = phases_[static_cast<std::size_t>(i)].name;
    const std::string suffix = "." + own;
    if (psiName.size() <= suffix.size() || psiName.compare(psiName.size() - suffix.size(), suffix.size(), suffix) != 0)
        return;
    const std::string member = psiName.substr(0, psiName.size() - suffix.size());
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.p1 != i && pc.p2 != i) continue;
        const Phase& other = phases_[static_cast<std::size_t>(pc.p1 == i ? pc.p2 : pc.p1)];
        const fv::volScalarField* of = other.turbulence ? other.turbulence->findField(member) : nullptr;
        const scalar s = pc.p1 == i ? scalar(-1) : scalar(1);
        Array<scalar> rateScratch;
        const scalar* d = of13PhaseChangeRate(pc, rateScratch);
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        if (of) {
            const scalar* fo = of->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar x = s * d[c];
                    const scalar V = v.m.V[c];
                    S[c] += V * maxS(x, scalar(0)) * fo[c];
                    D[c] += V * -minS(x, scalar(0));
                });
            continue;
        }
        // fvSpecificSource: S (1 - ic) value + Sp(S ic, psi), ic the
        // field source's internal coefficient (uniformInletOutlet: neg0(S)).
        const Of13FieldSource& fs = of13FieldSource(psiName, pc.name);
        const int type = fs.type;
        const scalar val = fs.value ? static_cast<scalar>(fs.value->value(time_->value())) : scalar(0);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar x = s * d[c];
                const scalar V = v.m.V[c];
                const scalar ic = type == 2 ? scalar(1) : type == 1 ? scalar(0) : (x <= 0 ? scalar(1) : scalar(0));
                S[c] += V * x * (scalar(1) - ic) * val;
                D[c] -= V * x * ic;
            });
    }
}

void TwoPhaseEulerSolver::of13PhaseChangeEnergy(int i, fv::fvScalarMatrix& M) const {
    // phaseChange::addSup(he): s mDot hs_i(p, Tchange); semi-implicit
    // -fvm::SuSp(-s mDot, he) - s mDot he; - (i == first ? 1 - Lfraction :
    // Lfraction) mDot L(Tchange), Lfraction = H2/(H1 + H2).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    for (const Of13PhaseChange& pc : of13Pc_) {
        if (pc.kind == 5 && (i == pc.wb->solid || i == pc.p1)) {
            // phaseSurfaceBoiling: the liquid gains, the solid loses qE + qQ.
            const scalar sg = i == pc.wb->solid ? scalar(-1) : scalar(1);
            scalar* S = M.source().data();
            const scalar* qe = pc.wb->cQe.data();
            const scalar* qq = pc.wb->cQq.data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (sg * (qe[c] + qq[c])); });
        }
        if (pc.p1 != i && pc.p2 != i) continue;
        const bool first = pc.p1 == i;
        const scalar s = first ? scalar(-1) : scalar(1);
        Array<scalar> H1, H2;
        if (pc.kind == 3) {
            // phaseChange::Lfraction() = kappa2/(kappa1 + kappa2), with H1
            // and H2 standing for the phases' kappa.
            fv::volScalarField k1 = calculated(*ctx_, "kappa1"), k2 = calculated(*ctx_, "kappa2");
            phaseKappa(pc.p1, k1);
            phaseKappa(pc.p2, k2);
            H1 = k1.internal().clone();
            H2 = k2.internal().clone();
        } else if (pc.kind != 2 && pc.kind != 4 && pc.kind != 5) {
            of13PhaseChangeH(pc, scalar(-1), H1, H2);
        }
        // Lfraction 0: wall boiling, cavitation (all the heat to the liquid),
        // phaseSurfaceBoiling.
        const bool wallLf = pc.kind == 2 || pc.kind == 4 || pc.kind == 5;
        Array<scalar> totalRate;
        const scalar* tot = pc.kind == 3 ? of13PhaseChangeRate(pc, totalRate) : nullptr;
        Array<scalar> cavRate;
        if (pc.kind == 4) of13CavitationMDot(pc, cavRate);
        const Phase& p1 = phases_[static_cast<std::size_t>(pc.p1)];
        const Phase& p2 = phases_[static_cast<std::size_t>(pc.p2)];
        const thermo::FluidThermo::MixtureView m1 = p1.thermo->mixtureView();
        const thermo::FluidThermo::MixtureView m2 = p2.thermo->mixtureView();
        const thermo::FluidThermo::MixtureView mi = first ? m1 : m2;
        const scalar* p = pStatic_->internal().data();
        const scalar* T1 = p1.thermo->T().internal().data();
        const scalar* T2 = p2.thermo->T().internal().data();
        const scalar* he = phases_[static_cast<std::size_t>(i)].thermo->he().internal().data();
        const scalar* h1 = H1.data();
        const scalar* h2 = H2.data();
        const bool semi = pc.semiImplicit;
        // massDiffusionLimitedPhaseChange: one source per transferring
        // specie, with mDot(specie) from the mass fractions just solved (not
        // the stored mDot), Tchange = Ts, and the specie's own enthalpies in
        // a multi-component phase (hsi, hai).
        // reactionDrivenPhaseChange: one source per specie, Tchange from the
        // total rate's sign.
        const bool perSpecie = pc.kind == 1 || pc.kind == 3;
        const std::size_t nSp = perSpecie ? pc.species.size() : 1;
        for (std::size_t q = 0; q < nSp; ++q) {
            Array<scalar> mNow;
            if (pc.kind == 1) of13MassDiffusionRate(pc, mNow, pc.species[q]);
            if (pc.kind == 3) {
                of13ReactionMDot(pc, static_cast<int>(q), mNow);
                if (pc.cachedMDot[q]) pc.cachedMDot[q]->setInternal(mNow);
            }
            const scalar* d = perSpecie ? mNow.data() : pc.kind == 4 ? cavRate.data() : pc.mDot.data();
            const scalar* ts = pc.kind == 1 ? pc.Ts.data() : nullptr;
            const label k1 = perSpecie ? of13PhaseChangeSpecie(pc, 0, pc.species[q]) : -1;
            const label k2 = perSpecie ? of13PhaseChangeSpecie(pc, 1, pc.species[q]) : -1;
            const thermo::ThermoProperties sp1 = k1 >= 0 ? p1.thermo->settings().speciesProps[k1] : m1.pure;
            const thermo::ThermoProperties sp2 = k2 >= 0 ? p2.thermo->settings().speciesProps[k2] : m2.pure;
            const bool s1 = k1 >= 0, s2 = k2 >= 0;
            const bool si = first ? s1 : s2;
            const thermo::ThermoProperties spi = first ? sp1 : sp2;
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar md = d[c];
                    const scalar mt = tot ? tot[c] : md;
                    const scalar Tc = ts ? ts[c] : mt > 0 ? T1[c] : mt < 0 ? T2[c] : (T1[c] + T2[c]) / 2;
                    const scalar hs = si ? spi.Hs(p[c], Tc) : mi.cell(c).Hs(p[c], Tc);
                    S[c] += V * ((s * md) * hs);
                    if (semi) {
                        const scalar x = -(s * md);
                        D[c] += V * maxS(x, scalar(0));
                        S[c] -= V * (minS(x, scalar(0)) * he[c]);
                        S[c] -= V * ((s * md) * he[c]);
                    }
                    const scalar Lf = wallLf ? scalar(0) : h2[c] / (h1[c] + h2[c]);
                    const scalar w = first ? scalar(1) - Lf : Lf;
                    const scalar ha2 = s2 ? sp2.Ha(p[c], Tc) : m2.cell(c).Ha(p[c], Tc);
                    const scalar ha1 = s1 ? sp1.Ha(p[c], Tc) : m1.cell(c).Ha(p[c], Tc);
                    const scalar L = ha2 - ha1;
                    S[c] -= V * ((w * md) * L);
                });
            if (pc.kind == 3 && std::getenv("VELA_OF13_DEBUG_CELL")) {
                const label dc = std::atol(std::getenv("VELA_OF13_DEBUG_CELL"));
                const std::vector<scalar> hd = mNow.toHost(), hh1 = H1.toHost(), hh2 = H2.toHost(),
                                          ht1 = p1.thermo->T().internal().toHost(),
                                          ht2 = p2.thermo->T().internal().toHost(), hp = pStatic_->internal().toHost();
                const scalar Tc = hd[dc] > 0 ? ht1[dc] : ht2[dc];
                char buf[400];
                std::snprintf(buf, sizeof buf,
                              "DBG pcE phase %d mDot %.17g k1 %.17g k2 %.17g Tc %.17g hs %.17g L %.17g\n", i,
                              double(hd[dc]), double(hh1[dc]), double(hh2[dc]), double(Tc),
                              double(si ? spi.Hs(hp[dc], Tc) : mi.cell(dc).Hs(hp[dc], Tc)),
                              double((s2 ? sp2.Ha(hp[dc], Tc) : m2.cell(dc).Ha(hp[dc], Tc)) -
                                     (s1 ? sp1.Ha(hp[dc], Tc) : m1.cell(dc).Ha(hp[dc], Tc))));
                log_ << buf;
            }
        }
    }
}

void TwoPhaseEulerSolver::of13PhaseAv(int phase, Array<scalar>& out) const {
    const Phase& ph = phases_[static_cast<std::size_t>(phase)];
    const label nc = ctx_->nCells();
    if (out.size() != nc) out = Array<scalar>(nc);
    scalar* o = out.data();
    const scalar* a = ph.alpha->internal().data();
    if (ph.velocityGroup && pb13_.on) {
        // sumFiAbyV = 0 + sum_i f_i a_i/x_i over the phase's size groups,
        // a_i = kappa_i x_i (fractal) or 6/dSph_i x_i (spherical).
        const PopBal13& q = pb13_;
        Array<scalar> sum(nc);
        scalar* sm = sum.data();
        parallel_for(nc, VELA_LAMBDA(label c) { sm[c] = 0; });
        for (std::size_t i = 0; i < q.x.size(); ++i) {
            if (q.gph[i] != phase) continue;
            const scalar* f = q.f[i]->internal().data();
            const scalar x = q.x[i];
            if (q.fractal) {
                const scalar* k = q.kappa[i]->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { sm[c] = sm[c] + f[c] * (k[c] * x) / x; });
            } else {
                const scalar ai = scalar(6) / q.dSph[i] * x;
                parallel_for(nc, VELA_LAMBDA(label c) { sm[c] = sm[c] + f[c] * ai / x; });
            }
        }
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] * sm[c]; });
        return;
    }
    if (ph.isothermal || ph.iate || ph.velocityGroup || ph.noDiameter || ph.linearTsub)
        io::refuse("reactions", "phaseSurfaceArrhenius on phase " + ph.name +
                                    ": its diameter model's surface area is not implemented (constant diameter, "
                                    "velocityGroup)");
    if (ph.residualDiameter) {
        const scalar d = ph.d, dr = ph.dResidual, ra = ph.residualAlpha;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 6 * a[c] / (a[c] - ra >= 0 ? d : dr); });
        return;
    }
    const scalar d = ph.d;
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 6 * a[c] / d; });
}

// phaseMap (OpenFOAM 13 multiphaseEuler function): alpha.map, 0 plus
// level i times phase i's fraction for each phase in turn (cells and
// patches, as the field sum does), written with calculated patches.
bool TwoPhaseEulerSolver::phaseMapField(io::FieldData& out) const {
    if (!of13_ || phases_.empty()) return false;
    const std::string& first = phases_.front().alpha->name();
    const auto dot = first.find('.');
    fv::volScalarField m = calculated(*ctx_, (dot == std::string::npos ? first : first.substr(0, dot)) + ".map");
    const label nc = ctx_->mesh().nCells();
    const label nb = static_cast<label>(m.boundary().size());
    scalar* mi = m.internal().data();
    scalar* mb = m.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { mi[c] = 0; });
    parallel_for(nb, VELA_LAMBDA(label f) { mb[f] = 0; });
    scalar level = 0;
    for (const Phase& ph : phases_) {
        const scalar* ai = ph.alpha->internal().data();
        const scalar* ab = ph.alpha->boundary().data();
        const scalar l = level;
        parallel_for(nc, VELA_LAMBDA(label c) { mi[c] += l * ai[c]; });
        parallel_for(nb, VELA_LAMBDA(label f) { mb[f] += l * ab[f]; });
        level += 1;
    }
    out = toFieldData(m, io::DimensionSet{{0, 0, 0, 0, 0, 0, 0}}, "calculated");
    return true;
}

}  // namespace vela::solvers
