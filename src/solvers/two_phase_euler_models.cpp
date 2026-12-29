// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-phase Euler-Euler solver: the phase turbulence (kinetic theory,
// phase pressure) and interfacial models (drag, virtual mass, lift, wall
// lubrication, turbulent dispersion, heat transfer) of TwoPhaseEulerSolver.
// Kept apart from two_phase_euler.cpp so that no translation unit grows
// too large for the device compiler.

#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <type_traits>

#include "euler_io.hpp"
#include "vela/io/case.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

namespace {

using namespace euler;  // NOLINT(google-build-using-namespace)

}  // namespace

namespace {

// kineticTheory submodels (OpenFOAM v1912 twoPhaseEulerFoam), in its order
// of operations.
struct KtCoeffs {
    scalar e, alphaMax, alphaMinFriction, residualAlpha, maxNut;
    scalar Fr, eta, p, phi, alphaDeltaMin;
    // Submodels: viscosity (Gidaspow, Syamlal, HrenyaSinclair, none),
    // conductivity (Gidaspow, Syamlal, HrenyaSinclair), granular pressure
    // (Lun, SyamlalRogersOBrien), radial (SinclairJackson, CarnahanStarling,
    // LunSavage), friction (JohnsonJackson, Schaeffer,
    // JohnsonJacksonSchaeffer).
    int visc, cond, press, radial, fric;
    scalar L;  // HrenyaSinclair
};
KtCoeffs ktCoeffs(const models::KineticTheory& m) {
    return {m.e,
            m.alphaMax,
            m.alphaMinFriction,
            m.residualAlpha,
            m.maxNut,
            m.Fr,
            m.eta,
            m.pExp,
            m.phiFric,
            m.alphaDeltaMin,
            m.viscosityModel,
            m.conductivityModel,
            m.granularPressureModel,
            m.radialModel,
            m.frictionalStressModel,
            m.L};
}
constexpr scalar ktSqrtPi = scalar(1.7724538509055159);  // sqrt(pi)
// SinclairJackson g0 = 1/(1 - cbrt(min(alpha, alphaMinFriction)/alphaMax));
// CarnahanStarling 1/(1 - a) + 3a/(2(1 - a)^2) + a^2/(2(1 - a)^3).
VELA_HD inline scalar ktG0(const KtCoeffs& c, scalar a) {
    // LunSavage pow(1 - a/alphaMax, -2.5 alphaMax).
    if (c.radial == 2) return powS(scalar(1) - a / c.alphaMax, scalar(-2.5) * c.alphaMax);
    if (c.radial == 1) {
        const scalar m = scalar(1) - a;
        return ((scalar(1.0) / m) + (3 * a) / (2 * sqrS(m))) + sqrS(a) / (2 * (m * m * m));
    }
    return scalar(1.0) / (scalar(1.0) - cbrtS(minS(a, c.alphaMinFriction) / c.alphaMax));
}
// SinclairJackson g0prime; CarnahanStarling 2.5/(1 - a)^2 + 4a/(1 - a)^3
// + 1.5 a^2/(1 - a)^4.
VELA_HD inline scalar ktG0Prime(const KtCoeffs& c, scalar a) {
    // LunSavage 2.5 pow(1 - a/alphaMax, -2.5 alphaMax - 1).
    if (c.radial == 2) return scalar(2.5) * powS(scalar(1) - a / c.alphaMax, scalar(-2.5) * c.alphaMax - scalar(1));
    if (c.radial == 1) {
        const scalar m = scalar(1) - a;
        const scalar m2 = sqrS(m);
        return ((scalar(2.5) / m2) + (4 * a) / (m2 * m)) + (scalar(1.5) * sqrS(a)) / sqrS(m2);
    }
    const scalar r = cbrtS(minS(maxS(a, scalar(1e-3)), c.alphaMinFriction) / c.alphaMax);
    return (scalar(1.0) / (3 * c.alphaMax)) / sqrS(r - sqrS(r));
}
// HrenyaSinclair's lamda = 1 + da/(6 sqrt(2) (a + 1e-5))/L.
VELA_HD inline scalar ktHsLamda(const KtCoeffs& c, scalar a, scalar da) {
    return scalar(1) + (da / (scalar(6 * 1.4142135623730951) * (a + scalar(1e-5)))) / c.L;
}
// Gidaspow viscosity nu (Syamlal, HrenyaSinclair, none: see below).
VELA_HD inline scalar ktNu(const KtCoeffs& c, scalar a, scalar Theta, scalar g0, scalar da) {
    const scalar e1 = scalar(1.0) + c.e;
    if (c.visc == 3) return scalar(0) * a;  // none
    if (c.visc == 2) {
        // HrenyaSinclair: Syamlal's first two terms, then (1/6) sqrt(pi) a
        // (0.5 lamda + 0.25 (3e - 1))/(0.5 (3 - e) lamda) + (10/96) sqrt(pi)
        // /((1 + e) 0.5 (3 - e) g0 lamda).
        const scalar lam = ktHsLamda(c, a, da);
        const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * (3 * c.e - scalar(1)) * sqrS(a) / (scalar(3) - c.e);
        const scalar t3 = ((scalar(1.0 / 6.0) * ktSqrtPi) * a) *
                          (scalar(0.5) * lam + scalar(0.25) * (3 * c.e - scalar(1))) /
                          ((scalar(0.5) * (scalar(3) - c.e)) * lam);
        const scalar t4 = (scalar(10.0 / 96.0) * ktSqrtPi) / ((e1 * scalar(0.5) * (scalar(3) - c.e)) * g0 * lam);
        return da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
    }
    if (c.visc == 1) {
        // Syamlal: (4/5) a^2 g0 (1 + e)/sqrt(pi) + (1/15) sqrt(pi) g0 (1 + e)
        // (3e - 1) a^2/(3 - e) + (1/6) a sqrt(pi)/(3 - e).
        const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * (3 * c.e - scalar(1)) * sqrS(a) / (scalar(3) - c.e);
        const scalar t3 = (scalar(1.0 / 6.0) * a) * ktSqrtPi / (scalar(3) - c.e);
        return da * sqrtS(Theta) * ((t1 + t2) + t3);
    }
    const scalar t1 = scalar(4.0 / 5.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
    const scalar t2 = (scalar(1.0 / 15.0) * ktSqrtPi) * g0 * e1 * sqrS(a);
    const scalar t3 = (scalar(1.0 / 6.0) * ktSqrtPi) * a;
    const scalar t4 = (scalar(10.0 / 96.0) * ktSqrtPi) / (e1 * g0);
    return da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
}
// Gidaspow conductivity kappa.
VELA_HD inline scalar ktKappa(const KtCoeffs& c, scalar a, scalar Theta, scalar g0, scalar rho, scalar da) {
    const scalar e1 = scalar(1.0) + c.e;
    if (c.cond == 2) {
        // HrenyaSinclair: Syamlal's first two terms, then (15/16) sqrt(pi) a
        // (0.5 e^2 + 0.25 e - 0.75 + lamda)/(den lamda) + (25/64) sqrt(pi)
        // /((1 + e) den lamda g0).
        const scalar lam = ktHsLamda(c, a, da);
        const scalar den = scalar(49.0 / 16.0) - 33 * c.e / scalar(16.0);
        const scalar t1 = 2 * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.25) * sqrS(e1) * (2 * c.e - scalar(1)) * sqrS(a) / den;
        const scalar k0 = (scalar(0.5) * sqrS(c.e) + scalar(0.25) * c.e) - scalar(0.75);
        const scalar t3 = ((scalar(15.0 / 16.0) * ktSqrtPi) * a) * (k0 + lam) / (den * lam);
        const scalar t4 = (scalar(25.0 / 64.0) * ktSqrtPi) / (((e1 * den) * lam) * g0);
        return rho * da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
    }
    if (c.cond == 1) {
        // Syamlal: 2 a^2 g0 (1 + e)/sqrt(pi) + (9/8) sqrt(pi) g0 0.25 (1 + e)^2
        // (2e - 1) a^2/(49/16 - 33e/16) + (15/32) sqrt(pi) a/(49/16 - 33e/16).
        const scalar den = scalar(49.0 / 16.0) - 33 * c.e / scalar(16.0);
        const scalar t1 = 2 * sqrS(a) * g0 * e1 / ktSqrtPi;
        const scalar t2 =
            (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.25) * sqrS(e1) * (2 * c.e - scalar(1)) * sqrS(a) / den;
        const scalar t3 = (scalar(15.0 / 32.0) * ktSqrtPi) * a / den;
        return rho * da * sqrtS(Theta) * ((t1 + t2) + t3);
    }
    const scalar t1 = scalar(2.0) * sqrS(a) * g0 * e1 / ktSqrtPi;
    const scalar t2 = (scalar(9.0 / 8.0) * ktSqrtPi) * g0 * scalar(0.5) * e1 * sqrS(a);
    const scalar t3 = (scalar(15.0 / 16.0) * ktSqrtPi) * a;
    const scalar t4 = (scalar(25.0 / 64.0) * ktSqrtPi) / (e1 * g0);
    return rho * da * sqrtS(Theta) * (((t1 + t2) + t3) + t4);
}
// Bulk viscosity (4/3) alpha^2 da g0 (1 + e) sqrt(Theta)/sqrt(pi).
VELA_HD inline scalar ktLambda(const KtCoeffs& c, scalar a, scalar sqrtTheta, scalar g0, scalar da) {
    return scalar(4.0 / 3.0) * sqrS(a) * da * g0 * (scalar(1.0) + c.e) * sqrtTheta / ktSqrtPi;
}
// Granular pressure coefficient (in front of Theta): Lun rho a (1 + 2 (1 + e)
// a g0), SyamlalRogersOBrien 2 rho (1 + e) a^2 g0.
VELA_HD inline scalar ktPsCoeff(const KtCoeffs& c, scalar a, scalar g0, scalar rho) {
    if (c.press == 1) return 2 * rho * (scalar(1.0) + c.e) * sqrS(a) * g0;
    return rho * a * (scalar(1.0) + 2 * (scalar(1.0) + c.e) * a * g0);
}
// Its alpha derivative: Lun rho (1 + a (1 + e) (4 g0 + 2 g0' a)),
// SyamlalRogersOBrien rho a (1 + e) (4 g0 + 2 g0' a).
VELA_HD inline scalar ktPsCoeffPrime(const KtCoeffs& c, scalar a, scalar g0, scalar g0p, scalar rho) {
    if (c.press == 1) return rho * a * (scalar(1.0) + c.e) * (scalar(4.0) * g0 + scalar(2.0) * g0p * a);
    return rho * (scalar(1.0) + a * (scalar(1.0) + c.e) * (scalar(4.0) * g0 + scalar(2.0) * g0p * a));
}
// Frictional pressure and its alpha derivative: JohnsonJackson, or
// Schaeffer 1e24 max(a - alphaMinFriction, 0)^10 (1e25 ...^9).
VELA_HD inline scalar ktPf(const KtCoeffs& c, scalar a) {
    if (c.fric == 1) return scalar(1e24) * powS(maxS(a - c.alphaMinFriction, scalar(0)), scalar(10.0));
    return c.Fr * powS(maxS(a - c.alphaMinFriction, scalar(0)), c.eta) /
           powS(maxS(c.alphaMax - a, c.alphaDeltaMin), c.p);
}
VELA_HD inline scalar ktPfPrime(const KtCoeffs& c, scalar a) {
    if (c.fric == 1) return scalar(1e25) * powS(maxS(a - c.alphaMinFriction, scalar(0)), scalar(9.0));
    const scalar x = maxS(a - c.alphaMinFriction, scalar(0));
    return c.Fr * (c.eta * powS(x, c.eta - scalar(1.0)) * (c.alphaMax - a) + c.p * powS(x, c.eta)) /
           powS(maxS(c.alphaMax - a, c.alphaDeltaMin), c.p + scalar(1.0));
}

// OpenFOAM's Schaeffer nu(phase, ..., pf/rho, D): in cells where alpha >
// alphaMinFriction 0.5 (pf/rho) sin(phi)/(sqrt(tr(D)^2/3 - II(D)) + SMALL),
// else 0; on (uncoupled) patches (pf/rho) sin(phi)/(|snGrad(U)| + SMALL),
// with U's patch snGrad (value - cell) deltaCoeffs.
void schaefferNu(const fv::FvContext& ctx, const KtCoeffs& kc, const fv::volScalarField& alpha,
                 const fv::volScalarField& rho, const fv::volVectorField& U, const fv::volTensorField& gradU,
                 Array<scalar>& nfI, Array<scalar>& nfB) {
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    nfI = Array<scalar>(nc);
    nfB = Array<scalar>(nb);
    const scalar sinPhi = std::sin(kc.phi);
    {
        scalar* o = nfI.data();
        const scalar* a = alpha.internal().data();
        const scalar* r = rho.internal().data();
        const Tensor* g = gradU.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (!(a[c] > kc.alphaMinFriction)) {
                    o[c] = 0;
                    return;
                }
                const Tensor& G = g[c];
                const scalar xy = scalar(0.5) * (G.xy + G.yx), xz = scalar(0.5) * (G.xz + G.zx);
                const scalar yz = scalar(0.5) * (G.yz + G.zy);
                const scalar tr = (G.xx + G.yy) + G.zz;
                const scalar II = G.xx * G.yy + G.yy * G.zz + G.xx * G.zz - sqrS(xy) - sqrS(yz) - sqrS(xz);
                const scalar pf = ktPf(kc, a[c]) / r[c];
                o[c] = scalar(0.5) * pf * sinPhi / (sqrtS(scalar(1.0 / 3.0) * sqrS(tr) - II) + scalar(1e-15));
            });
    }
    if (nb > 0) {
        scalar* o = nfB.data();
        const scalar* a = alpha.boundary().data();
        const scalar* r = rho.boundary().data();
        const Vec3* ub = U.boundary().data();
        const Vec3* ui = U.internal().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const label f = ni + b;
                const Vec3 sn = (ub[b] - ui[v.m.owner[f]]) * v.m.deltaCoeffs[f];
                const scalar pf = ktPf(kc, a[b]) / r[b];
                o[b] = pf * sinPhi / (sqrtS(dot(sn, sn)) + scalar(1e-15));
            });
    }
    // Coupled patches (cyclic, processor): the coupled evaluation of the
    // cell values (OpenFOAM's nuf.correctBoundaryConditions()). Building
    // the field exchanges halos, so every rank does it.
    bool anyCoupled = false;
    for (label p = 0; p < U.nPatches(); ++p) anyCoupled = anyCoupled || U.patchField(p).coupled();
    if (!parallel::any(anyCoupled)) return;
    fv::volScalarField nuf = calculated(ctx, "Schaeffer:nu");
    nuf.setInternal(nfI);
    if (nb > 0) nuf.boundary() = nfB.clone();
    nuf.evaluateCoupled();
    if (nb > 0) nfB = nuf.boundary().clone();
}

}  // namespace

void TwoPhaseEulerSolver::phasePPrime(int i, fv::volScalarField& out) const {
    // g0 min(exp(preAlphaExp (alpha - alphaMax)), expMax); boundary 0.
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const auto* m = dynamic_cast<const models::PhasePressure*>(ph.turbulence.get());
    scalar* oi = out.internal().data();
    scalar* ob = out.boundary().data();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = 0; });
    if (const auto* kt = dynamic_cast<const models::KineticTheory*>(ph.turbulence.get())) {
        // Theta Lun granularPressureCoeffPrime(alpha, g0, g0prime, rho, e)
        // + JohnsonJackson frictionalPressurePrime, on the raw fraction.
        const KtCoeffs kc = ktCoeffs(*kt);
        const scalar* a = ph.alpha->internal().data();
        const scalar* th = kt->findField("Theta")->internal().data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar g0 = ktG0(kc, a[c]);
                const scalar g0p = ktG0Prime(kc, a[c]);
                oi[c] = th[c] * ktPsCoeffPrime(kc, a[c], g0, g0p, r[c]) + ktPfPrime(kc, a[c]);
            });
        return;
    }
    if (!m) {
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = 0; });
        return;
    }
    const scalar g0 = m->g0(), pre = m->preAlphaExp(), aMax = m->alphaMax(), eMax = m->expMax();
    const scalar* a = ph.alpha->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = g0 * minS(std::exp(pre * (a[c] - aMax)), eMax); });
}

void TwoPhaseEulerSolver::correctKineticTheory(int i, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    const KtCoeffs kc = ktCoeffs(m);
    fv::volScalarField& Theta = m.Theta();
    const std::string tn = Theta.name();
    const bool f13 = of13_;

    // alpha = max(alpha, 0); da; grad(U); D = symm(grad(U)); g0.
    fv::volScalarField alpha = calculated(ctx, "alpha");
    {
        const SP a = rd(*ph.alpha);
        const SW o = wr(alpha);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = maxS(a(k, b), scalar(0)); });
    }
    fv::volScalarField da = calculated(ctx, "d");
    phaseDiameter(i, da);
    const auto gradUp = fv::fvc::gradShared(*ph.U, schemes_.grad("grad(" + ph.U->name() + ")"));
    const fv::volTensorField& gradU = *gradUp;
    fv::volScalarField gs0 = calculated(ctx, "gs0");
    {
        const SP a = rd(alpha);
        const SW o = wr(gs0);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = ktG0(kc, a(k, b)); });
    }
    const SP a = rd(alpha);
    const SP g0 = rd(gs0);
    const SP dd = rd(da);
    const SP rho = rd(*ph.thermo->rhoField());
    fv::volScalarField& nut = m.nutField();
    fv::volScalarField& lambda = m.lambda();
    const SW nutW = wr(nut);
    const SW lamW = wr(lambda);

    if (m.equilibrium) {
        equilibriumTheta(i, alpha, gs0, da, gradU);
    } else {
        {
            // nut and lambda from the old Theta.
            const SP th = rd(Theta);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    nutW(k, b) = ktNu(kc, a(k, b), th(k, b), g0(k, b), dd(k, b));
                    lamW(k, b) = ktLambda(kc, a(k, b), sqrtS(th(k, b)), g0(k, b), dd(k, b));
                });
        }
        // Drag of the phase dispersed in the other (unblended, as
        // lookupSubModel<dragModel>(phase, otherPhase).K()).
        fv::volScalarField beta = calculated(ctx, "beta");
        dispersedDrag(i, beta);
        // The kappa field (cells and faces) for the conduction term.
        fv::volScalarField kappa = calculated(ctx, "kappa." + ph.name);
        {
            const SP th = rd(Theta);
            const SW o = wr(kappa);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    o(k, b) = ktKappa(kc, a(k, b), th(k, b), g0(k, b), rho(k, b), dd(k, b));
                });
        }
        // The model keeps gs0 and kappa (OpenFOAM's gs0_ and kappa_, which the
        // Johnson-Jackson wall conditions read while Theta's equation is built).
        m.gs0().internal() = gs0.internal().clone();
        m.gs0().boundary() = gs0.boundary().clone();
        m.kappa().internal() = kappa.internal().clone();
        m.kappa().boundary() = kappa.boundary().clone();
        // Per cell: the SuSp coefficient (PsCoeff I) && grad(U), the explicit
        // source tau && grad(U), and the implicit coefficients -gammaCoeff - J1 +
        // J2/(Theta + ThetaSmall), each a separate fvm::Sp.
        Array<scalar> susp(nc), tauG(nc), spG(nc), spJ1(nc), spJ2(nc);
        {
            scalar* oSu = susp.data();
            scalar* oTau = tauG.data();
            scalar* oG = spG.data();
            scalar* oJ1 = spJ1.data();
            scalar* oJ2 = spJ2.data();
            const Tensor* g = gradU.internal().data();
            const scalar* th = Theta.internal().data();
            const scalar* nu = nut.internal().data();
            const scalar* lam = lambda.internal().data();
            const scalar* bt = beta.internal().data();
            const Vec3* U = ph.U->internal().data();
            const Vec3* Uc = po.U->internal().data();
            const scalar thSmall = scalar(1.0e-6);
            const scalar thSmallSqrt = sqrtS(thSmall);
            const scalar c12 = scalar(12.0) * (scalar(1.0) - sqrS(kc.e));
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Tensor& G = g[c];
                    const scalar al = a(c, false), r = rho(c, false), gc = g0(c, false), d = dd(c, false);
                    const scalar sqrtTh = sqrtS(th[c]);
                    // D = symm(grad U); tau = rho (2 nut D + (lambda - 2/3 nut) tr(D) I)
                    const scalar Dxx = G.xx, Dyy = G.yy, Dzz = G.zz;
                    const scalar Dxy = scalar(0.5) * (G.xy + G.yx);
                    const scalar Dxz = scalar(0.5) * (G.xz + G.zx);
                    const scalar Dyz = scalar(0.5) * (G.yz + G.zy);
                    const scalar trD = (Dxx + Dyy) + Dzz;
                    const scalar n2 = scalar(2.0) * nu[c];
                    const scalar q = (lam[c] - scalar(2.0 / 3.0) * nu[c]) * trD;
                    const scalar txx = r * (n2 * Dxx + q), tyy = r * (n2 * Dyy + q), tzz = r * (n2 * Dzz + q);
                    const scalar txy = r * (n2 * Dxy), txz = r * (n2 * Dxz), tyz = r * (n2 * Dyz);
                    oTau[c] = txx * G.xx + txy * G.xy + txz * G.xz + txy * G.yx + tyy * G.yy + tyz * G.yz + txz * G.zx +
                              tyz * G.zy + tzz * G.zz;
                    const scalar Ps = ktPsCoeff(kc, al, gc, r);
                    oSu[c] = Ps * G.xx + Ps * G.yy + Ps * G.zz;
                    const scalar gam =
                        c12 * maxS(sqrS(al), kc.residualAlpha) * r * gc * (scalar(1.0) / d) * sqrtTh / ktSqrtPi;
                    oG[c] = -gam;
                    oJ1[c] = -(scalar(3.0) * bt[c]);
                    const Vec3 dU = U[c] - Uc[c];
                    const scalar J2 = scalar(0.25) * sqrS(bt[c]) * d * dot(dU, dU) /
                                      (maxS(al, kc.residualAlpha) * r * ktSqrtPi * (sqrtTh + thSmallSqrt));
                    oJ2[c] = J2 / (th[c] + thSmall);
                });
        }

        // 1.5 (ddt(alpha, rho, Theta) + div(alphaRhoPhi, Theta)
        //      - Sp(ddt(alpha, rho) + div(alphaRhoPhi), Theta))
        // - laplacian(kappa, Theta)
        // == -SuSp(PsCoeff tr(grad U), Theta) + tau && grad(U) + Sp(-gammaCoeff)
        //    + Sp(-J1) + Sp(J2/(Theta + ThetaSmall))
        // alpha here is the local max(alpha, 0), whose old time is itself.
        const fv::GradScheme gs = schemes_.grad("grad(" + tn + ")");
        const fv::DivScheme tds = schemes_.div("div(" + ph.alphaRhoPhi->name() + "," + tn + ")");
        fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaRhoPhi, Theta, tds, schemes_.divGrad(tds, tn));
        {
            const RDt rt = rdt();
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* r0 = ph.rho0.data();
            const scalar* t0 = Theta.oldTime().data();
            const Array<scalar> divARP = fv::fvc::surfaceIntegrate(*ph.alphaRhoPhi);
            const scalar* dv = divARP.data();
            const scalar* th = Theta.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar al = a(c, false), r = rho(c, false);
                    D[c] = rt[c] * al * r * V + D[c];
                    S[c] = rt[c] * al * r0[c] * t0[c] * V + S[c];
                    // - fvc::Sp(ddt(alpha, rho) + div(alphaRhoPhi), Theta)
                    // (OpenFOAM 13: outside the 1.5, - 0.5 fvm::Sp, below)
                    if (f13) return;
                    const scalar x = rt[c] * (al * r - al * r0[c]) + dv[c] / V;
                    S[c] += V * (x * th[c]);
                });
        }
        M.scale(scalar(1.5));
        if (f13) {
            const RDt rt = rdt();
            scalar* D = M.ldu().diag().data();
            const scalar* r0 = ph.rho0.data();
            const Array<scalar> divARP = fv::fvc::surfaceIntegrate(*ph.alphaRhoPhi);
            const scalar* dv = divARP.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar al = a(c, false), r = rho(c, false);
                    const scalar x = rt[c] * (al * r - al * r0[c]) + dv[c] / V;
                    D[c] -= V * (scalar(0.5) * x);
                });
        }
        {
            fv::volScalarField& kap = kappa;
            M -= fv::fvm::laplacian(kap, Theta, schemes_.laplacian("laplacian(kappa,Theta)"), gs);
        }
        {
            // The right-hand side as its own matrix (diagonal and source only),
            // then M -= it.
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* su = susp.data();
            const scalar* tg = tauG.data();
            const scalar* sg = spG.data();
            const scalar* s1 = spJ1.data();
            const scalar* s2 = spJ2.data();
            const scalar* th = Theta.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar mn = su[c] < 0 ? su[c] : scalar(0);
                    const scalar mx = su[c] > 0 ? su[c] : scalar(0);
                    scalar bD = -(V * mx);
                    scalar bS = -(-(V * mn * th[c]));
                    bS -= V * tg[c];
                    bD += V * sg[c];
                    bD += V * s1[c];
                    bD += V * s2[c];
                    D[c] -= bD;
                    S[c] -= bS;
                });
        }
        if (!fvOptions_->empty()) fvOptions_->addSup(M);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", tn, finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        fvOptions_->constrain(M);
        logSolve(M.solve(linearSolver(finalIter ? tn + "Final" : tn)));
        fvOptions_->correct(Theta);
    }  // !equilibrium
    {
        // Theta.max(0), Theta.min(100), cells and boundary faces.
        scalar* ti = Theta.internal().data();
        scalar* tb = Theta.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = minS(maxS(ti[c], scalar(0)), scalar(100)); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = minS(maxS(tb[b], scalar(0)), scalar(100)); });
        Theta.updateGhosts();
    }

    // nut, lambda from the new Theta; the frictional viscosity
    // (JohnsonJackson 0.5 (pf/rho) sin(phi); Schaeffer see schaefferNu);
    // nut = min(nut, maxNut) + min(nuFric, maxNut - nut).
    {
        const SP th = rd(Theta);
        const SP ar = rd(*ph.alpha);
        const SW fr = wr(m.nuFric());
        const scalar sinPhi = std::sin(kc.phi);
        Array<scalar> nfI, nfB;
        // (JohnsonJacksonSchaeffer: JohnsonJackson's pressure, Schaeffer's nu.)
        const bool schaeffer = kc.fric == 1 || kc.fric == 2;
        if (schaeffer) schaefferNu(ctx, kc, *ph.alpha, *ph.thermo->rhoField(), *ph.U, gradU, nfI, nfB);
        const scalar* sfi = schaeffer ? nfI.data() : nullptr;
        const scalar* sfb = schaeffer ? nfB.data() : nullptr;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                scalar n = ktNu(kc, a(k, b), th(k, b), g0(k, b), dd(k, b));
                lamW(k, b) = ktLambda(kc, a(k, b), sqrtS(th(k, b)), g0(k, b), dd(k, b));
                scalar nf;
                if (sfi) {
                    nf = b ? sfb[k] : sfi[k];
                } else {
                    const scalar pf = ktPf(kc, ar(k, b));
                    nf = scalar(0.5) * (pf / rho(k, b)) * sinPhi;
                }
                n = minS(n, kc.maxNut);
                nf = minS(nf, kc.maxNut - n);
                fr(k, b) = nf;
                // (OpenFOAM 13 keeps nut the kinetic part; the stress adds
                // nuFric.)
                nutW(k, b) = f13 ? n : n + nf;
            });
    }
    m.fixNutPatchValues();
    nut.updateGhosts();
}

void TwoPhaseEulerSolver::equilibriumTheta(int i, const fv::volScalarField& alpha, const fv::volScalarField& gs0,
                                           const fv::volScalarField& da, const fv::volTensorField& gradU) {
    // kineticTheoryModel equilibrium on (dissipation = production, Eq. 4.14):
    // K1 = 2 (1 + e) rho g0, K3 = 0.5 da rho (sqrt(pi)/(3 (3 - e)) (1 + 0.4
    // (1 + e) (3e - 1) alpha g0) + 1.6 alpha g0 (1 + e)/sqrt(pi)), K2 = 4 da
    // rho (1 + e) alpha g0/(3 sqrt(pi)) - 2 K3/3, K4 = 12 (1 - e^2) rho g0
    // /(da sqrt(pi)), trD = alpha/(alpha + residualAlpha) div(phi), t1 = K1
    // alpha + rho, Theta = sqr((-t1 trD + sqrt(t1^2 trD^2 + 4 K4 alpha (2 K3
    // tr(D & D) + K2 trD^2)))/(2 max(alpha, residualAlpha) K4)), assigned to
    // Theta (fixed-value patches keep theirs; div(phi) on the boundary is
    // the cell's); then kappa from it.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label ni = ctx.nInternalFaces();
    const label* own = v.m.owner;
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    const KtCoeffs kc = ktCoeffs(m);
    fv::volScalarField& Theta = m.Theta();
    m.gs0().internal() = gs0.internal().clone();
    m.gs0().boundary() = gs0.boundary().clone();
    const SP a = rd(alpha);
    const SP g0 = rd(gs0);
    const SP dd = rd(da);
    const SP rho = rd(*ph.thermo->rhoField());
    const Array<scalar> divPhi = fv::fvc::surfaceIntegrate(*ph.phi);
    const scalar* dp = divPhi.data();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    fv::volScalarField th = calculated(ctx, "Theta");
    {
        const SW o = wr(th);
        const scalar e = kc.e, res = kc.residualAlpha;
        const scalar e1 = scalar(1) + e;
        const scalar c3 = ktSqrtPi / (3 * (scalar(3.0) - e));
        const scalar k34 = (scalar(0.4) * e1) * (3 * e - scalar(1));
        const scalar c4 = 12 * (scalar(1) - sqrS(e));
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar al = a(k, b), r = rho(k, b), gc = g0(k, b), d = dd(k, b);
                const Tensor& G = b ? gb[k] : gi[k];
                const label cc = b ? own[ni + k] : k;
                const scalar dv = dp[cc] / v.m.V[cc];  // surfaceIntegrate: the face sum
                const scalar K1 = (2 * e1) * r * gc;
                const scalar K3 =
                    (scalar(0.5) * d) * r * (c3 * (scalar(1) + k34 * al * gc) + scalar(1.6) * al * gc * e1 / ktSqrtPi);
                const scalar K2 = (4 * d) * r * e1 * al * gc / (3 * ktSqrtPi) - 2 * K3 / scalar(3.0);
                const scalar K4 = c4 * r * gc / (d * ktSqrtPi);
                const scalar trD = (al / (al + res)) * dv;
                const scalar tr2D = sqrS(trD);
                const scalar Dxx = G.xx, Dyy = G.yy, Dzz = G.zz;
                const scalar Dxy = scalar(0.5) * (G.xy + G.yx);
                const scalar Dxz = scalar(0.5) * (G.xz + G.zx);
                const scalar Dyz = scalar(0.5) * (G.yz + G.zy);
                const scalar txx = (Dxx * Dxx + Dxy * Dxy) + Dxz * Dxz;
                const scalar tyy = (Dxy * Dxy + Dyy * Dyy) + Dyz * Dyz;
                const scalar tzz = (Dxz * Dxz + Dyz * Dyz) + Dzz * Dzz;
                const scalar trD2 = (txx + tyy) + tzz;
                const scalar t1 = K1 * al + r;
                const scalar l1 = (-t1) * trD;
                const scalar l2 = sqrS(t1) * tr2D;
                const scalar l3 = (scalar(4.0) * K4) * al * ((2 * K3) * trD2 + K2 * tr2D);
                o(k, b) = sqrS((l1 + sqrtS(l2 + l3)) / ((2 * maxS(al, res)) * K4));
            });
    }
    Theta.setInternal(th.internal());
    assignBoundaryLike(Theta, Theta.boundary().data(), th.boundary());
    {
        const SP t = rd(Theta);
        const SW o = wr(m.kappa());
        cellsAndFaces(
            ctx,
            VELA_LAMBDA(label k, bool b) { o(k, b) = ktKappa(kc, a(k, b), t(k, b), g0(k, b), rho(k, b), dd(k, b)); });
    }
}

void TwoPhaseEulerSolver::kineticTheoryStress(int i, fv::fvVectorMatrix& M) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    auto& m = dynamic_cast<models::KineticTheory&>(*ph.turbulence);
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const std::string rn = "thermo:rho." + ph.name;
    const std::string gname = "(" + rn + "*" + m.nut().name() + ")";
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");
    if (!of13_)
        (void)schemes_.div("div(((" + gname + "*dev2(T(grad(" + un + "))))+(((" + rn + "*" + m.lambda().name() +
                           ")*div(" + ph.phi->name() + "))*I)))");
    fv::volScalarField gamma = calculated(ctx, gname);
    fv::volScalarField bulk = calculated(ctx, "bulk");
    // OpenFOAM 13: rhoNuEff = interpolate(rho (nut + nuFric)), divDevTau =
    // - div(rhoNuEff (Sf & interpolate(dev2(T(grad U)))) + interpolate(rho
    // lambda div(phi)) Sf) - laplacian(rhoNuEff, U).
    const bool f13 = of13_;
    {
        const auto divPhi = fv::fvc::div(*ph.phi);
        const SP r = rd(*ph.thermo->rhoField());
        const SP n = rd(m.nut());
        const SP nf = rd(m.nuFric());
        const SP l = rd(m.lambda());
        const SP dp = rd(divPhi);
        const SW o = wr(gamma);
        const SW ob = wr(bulk);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = r(k, b) * (f13 ? n(k, b) + nf(k, b) : n(k, b));
                ob(k, b) = r(k, b) * l(k, b) * dp(k, b);
            });
    }
    const auto gradUp = fv::fvc::gradShared(U, gs);
    const fv::volTensorField& gradU = *gradUp;
    fv::volTensorField tau(ctx, "tau", Tensor{}, "calculated");
    {
        const scalar* mi = gamma.internal().data();
        const scalar* mb = gamma.boundary().data();
        const scalar* bi = bulk.internal().data();
        const scalar* bb = bulk.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        const auto f = [] VELA_HD(scalar mu, scalar bk, const Tensor& g) {
            Tensor t = muDev2T(mu, g);
            t.xx = t.xx + bk;
            t.yy = t.yy + bk;
            t.zz = t.zz + bk;
            return t;
        };
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = f(mi[c], bi[c], gi[c]); });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = f(mb[b], bb[b], gb[b]); });
    }
    if (f13) {
        // The split form: div(interpolate(gamma) (Sf & interpolate(dev2T)))
        // + div(Sf & interpolate(bulk I)).
        fv::volTensorField dv(ctx, "dev2T", Tensor{}, "calculated");
        fv::volTensorField bk(ctx, "bulkI", Tensor{}, "calculated");
        const scalar* bi = bulk.internal().data();
        const scalar* bb = bulk.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        Tensor* di = dv.internal().data();
        Tensor* db = dv.boundary().data();
        Tensor* ki = bk.internal().data();
        Tensor* kb = bk.boundary().data();
        const auto sph = [] VELA_HD(scalar x) {
            Tensor t{};
            t.xx = x;
            t.yy = x;
            t.zz = x;
            return t;
        };
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                di[c] = muDev2T(scalar(1), gi[c]);
                ki[c] = sph(bi[c]);
            });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    db[b] = muDev2T(scalar(1), gb[b]);
                    kb[b] = sph(bb[b]);
                });
        auto d1 = fv::fvc::div(gamma, dv);
        const auto d2 = fv::fvc::div(bk);
        {
            Vec3* x = d1.internal().data();
            const Vec3* y = d2.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { x[c] = x[c] + y[c]; });
        }
        fv::fvVectorMatrix L =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
        L.addSource(d1.internal(), 1);
        M += L;
        return;
    }
    auto divTau = fv::fvc::div(tau);
    fv::fvVectorMatrix L = -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
    L.addSource(divTau.internal(), 1);
    M += L;
}

void TwoPhaseEulerSolver::updateTurbulenceInputs(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.alphaRho) return;
    {
        const SP a = rd(*ph.alpha);
        const SP r = rd(*ph.thermo->rhoField());
        const SW o = wr(*ph.alphaRho);
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * r(k, b); });
    }
    phaseNu(i, *ph.nu);
}

void TwoPhaseEulerSolver::phaseNuEff(int i, fv::volScalarField& o) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const fv::volScalarField* nut = ph.turbulence ? ph.turbulence->findField("nut") : nullptr;
    const SP mu = rd(ph.thermo->mu());
    const SP r = rd(*ph.thermo->rhoField());
    const SW w = wr(o);
    if (!nut) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = mu(k, b) / r(k, b); });
        return;
    }
    const SP n = rd(*nut);
    const auto* cg = dynamic_cast<const models::PhaseKEpsilon*>(ph.turbulence.get());
    if (cg && !cg->lahey()) {
        // continuousGasKEpsilon::nuEff: blend nut + (1 - blend) rhoEff
        // nutEff/rho + nu, blend = clamp((alpha - 0.5)/(alphaInversion -
        // 0.5), 0, 1), rhoEff = rho + (Cvm + 3/20) rho_other.
        const SP ne = rd(*cg->nutEff());
        const SP a = rd(*ph.alpha);
        const SP ro = rd(*phases_[static_cast<std::size_t>(1 - i)].thermo->rhoField());
        const scalar aInv = cg->alphaInversion();
        scalar Cvm = 0;
        if (of13_) {
            // OpenFOAM 13/14: the (gas in liquid) dispersed virtual mass.
            int k = 0;
            const MPair* pr = of13MixturePair(k);
            if (i == 1) k = 1 - k;
            Cvm = pr->Cvm[k];
        } else {
            if (vmLamb_[static_cast<std::size_t>(i)])
                throw std::runtime_error("continuousGasKEpsilon with Lamb virtual mass is not implemented");
            Cvm = Cvm_[static_cast<std::size_t>(i)];
        }
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                const scalar blend = maxS(minS((a(k, b) - scalar(0.5)) / (aInv - scalar(0.5)), scalar(1)), scalar(0));
                const scalar rhoEff = r(k, b) + (Cvm + scalar(3.0) / scalar(20.0)) * ro(k, b);
                w(k, b) = blend * n(k, b) + (scalar(1.0) - blend) * rhoEff * ne(k, b) / r(k, b) + mu(k, b) / r(k, b);
            });
        return;
    }
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = n(k, b) + mu(k, b) / r(k, b); });
}

void TwoPhaseEulerSolver::phaseMut(int i, fv::volScalarField& o) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const fv::volScalarField* nut = ph.turbulence ? ph.turbulence->findField("nut") : nullptr;
    const SW w = wr(o);
    if (!nut) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = 0; });
        return;
    }
    const SP n = rd(*nut);
    const SP r = rd(*ph.thermo->rhoField());
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { w(k, b) = r(k, b) * n(k, b); });
}

// ============================================================ mixtureKEpsilon

namespace {

// dev(twoSymm(g)) && g, as the RAS models form it.
VELA_HD inline scalar devTwoSymmDdot(const Tensor& g) {
    Tensor t = g + transpose(g);
    const scalar d = tr(t) / scalar(3);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    scalar s = 0;
    for (int i = 0; i < 9; ++i) s += t[i] * g[i];
    return s;
}

models::MixtureKEpsilon& mixtureModel(const std::unique_ptr<models::IncompressibleMomentumTransport>& t) {
    auto* m = dynamic_cast<models::MixtureKEpsilon*>(t.get());
    if (!m) throw std::logic_error("mixtureKEpsilon: phase model missing");
    return *m;
}

// OpenFOAM's field = value: assignable boundary faces take the new values
// (fixed-value patches keep theirs), then the conditions are evaluated.
void assignField(fv::volScalarField& f, const fv::volScalarField& x) {
    f.internal() = x.internal().clone();
    assignBoundaryLike(f, f.boundary().data(), x.boundary());
    f.correctBoundaryConditions();
}

// OpenFOAM's field == value: every boundary face takes the new value, fixed
// values included.
void forceField(fv::volScalarField& f, const fv::volScalarField& x) {
    f.internal() = x.internal().clone();
    f.boundary() = x.boundary().clone();
    for (label i = 0; i < f.nPatches(); ++i) models::EddyViscosity::fixPatchValues(f, i);
    f.updateGhosts();
}

}  // namespace

const TwoPhaseEulerSolver::MPair* TwoPhaseEulerSolver::of13MixturePair(int& k) const {
    for (const MPair& pr : mpairs_) {
        if (pr.a == 0 && pr.b == 1) {
            k = 0;
            return &pr;
        }
        if (pr.a == 1 && pr.b == 0) {
            k = 1;
            return &pr;
        }
    }
    return nullptr;
}

void TwoPhaseEulerSolver::mixtureCt2(fv::volScalarField& out) {
    // beta = (6 Cmu/(4 sqrt(3/2))) Kd/rho_l (k_l/epsilon_l)
    // Ct0 = (3 + beta)/(1 + beta + 2 rho_g/rho_l)
    // fAlphad = (180 + (-4.71e3 + 4.26e4 alpha_g) alpha_g) alpha_g
    const fv::FvContext& ctx = *ctx_;
    models::MixtureKEpsilon& ml = mixtureModel(phases_[1].turbulence);
    fv::volScalarField Kd = calculated(ctx, "Kd");
    if (of13_) {
        // OpenFOAM 13: the (gas in liquid) dispersed drag model's K.
        int k = 0;
        const MPair* pr = of13MixturePair(k);
        dragOrCdRe(0, 1, pr->dragM[k], pr->aspect[k], pr->sigma, Kd, 0);
    } else {
        dragCoefficient(Kd);
    }
    // The coefficients of the phase whose model solves the mixture: the gas
    // on v1912 (mixtureKEpsilon::correct returns for the liquid), the
    // liquid on OpenFOAM 13.
    const models::MixtureKEpsilon& mc = of13_ ? ml : mixtureModel(phases_[0].turbulence);
    const scalar coef = scalar(6) * mc.Cmu() / (scalar(4) * std::sqrt(scalar(3.0) / scalar(2.0)));
    const SP K = rd(Kd);
    const SP rl = rd(*phases_[1].thermo->rhoField());
    const SP rg = rd(*phases_[0].thermo->rhoField());
    const SP kl = rd(ml.kRef());
    const SP el = rd(ml.epsilonRef());
    const SP ag = rd(*phases_[0].alpha);
    const SW o = wr(out);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar beta = coef * K(k, b) / rl(k, b) * (kl(k, b) / el(k, b));
            const scalar Ct0 = (scalar(3) + beta) / (scalar(1) + beta + scalar(2) * rg(k, b) / rl(k, b));
            const scalar a = ag(k, b);
            const scalar fAlphad = (scalar(180) + (scalar(-4.71e3) + scalar(4.26e4) * a) * a) * a;
            const scalar x = scalar(1) + (Ct0 - scalar(1)) * std::exp(-fAlphad);
            o(k, b) = x * x;
        });
}

void TwoPhaseEulerSolver::mixtureBubbleG(Array<scalar>& out) const {
    // Cp alpha_l rho_l (|Ur|^3 + (CdRe nu_l/d_g)^(4/3) |Ur|^(5/3)) alpha_g/d_g,
    // CdRe of the (gas in liquid) drag model.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& pg = phases_[0];
    const Phase& pl = phases_[1];
    const models::MixtureKEpsilon& ml = mixtureModel(pl.turbulence);
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nul = calculated(ctx, "nu");
    phaseDiameter(0, d);
    phaseNu(1, nul);
    fv::volScalarField cdRe = calculated(ctx, "CdRe");
    if (of13_) {
        int k = 0;
        const MPair* pr = of13MixturePair(k);
        dragOrCdRe(0, 1, pr->dragM[k], pr->aspect[k], pr->sigma, cdRe, 1);
    } else {
        dispersedCdRe(0, cdRe);
    }
    const scalar* cd = cdRe.internal().data();
    const scalar* dd = d.internal().data();
    const scalar* nu = nul.internal().data();
    const scalar* al = pl.alpha->internal().data();
    const scalar* ag = pg.alpha->internal().data();
    const scalar* rl = pl.thermo->rhoField()->internal().data();
    const Vec3* Ul = pl.U->internal().data();
    const Vec3* Ug = pg.U->internal().data();
    // Cp of the model that solves the mixture (see mixtureCt2).
    const scalar Cp = (of13_ ? ml : mixtureModel(pg.turbulence)).Cp();
    // OpenFOAM 13: times pos(alphap - alpha_g).
    const bool f13 = of13_;
    const scalar alphap = ml.alphap();
    out = Array<scalar>(nc);
    scalar* o = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            if (f13 && alphap - ag[c] < 0) {
                o[c] = 0;
                return;
            }
            const scalar magUr = magV(Ul[c] - Ug[c]);
            const scalar CdRe = cd[c];
            const scalar ur3 = magUr * magUr * magUr;
            const scalar t =
                ur3 + powS(CdRe * nu[c] / dd[c], scalar(4.0) / scalar(3.0)) * powS(magUr, scalar(5.0) / scalar(3.0));
            o[c] = Cp * al[c] * rl[c] * t * ag[c] / dd[c];
        });
}

void TwoPhaseEulerSolver::correctMixtureKEpsilon(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    Phase& pg = phases_[0];
    Phase& pl = phases_[1];
    models::MixtureKEpsilon& mg = mixtureModel(pg.turbulence);
    models::MixtureKEpsilon& ml = mixtureModel(pl.turbulence);
    MixtureTurbulence& mx = mixture_;
    const bool f13 = of13_;
    scalar Cvm = 0;
    if (f13) {
        // OpenFOAM 13: the (gas in liquid) dispersed virtual mass.
        int k = 0;
        Cvm = of13MixturePair(k)->Cvm[k];
    } else {
        if (vmLamb_[0]) throw std::runtime_error("mixtureKEpsilon with Lamb virtual mass is not implemented");
        Cvm = Cvm_[0];
    }
    const auto rhoEffs = [&](fv::volScalarField& rlE, fv::volScalarField& rgE) {
        const SP rl = rd(*pl.thermo->rhoField());
        const SP rg = rd(*pg.thermo->rhoField());
        const SW a = wr(rlE);
        const SW b = wr(rgE);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                a(k, bf) = rl(k, bf);
                b(k, bf) = rg(k, bf) + Cvm * rl(k, bf);
            });
    };
    fv::volScalarField rlE = calculated(ctx, "rholEff");
    fv::volScalarField rgE = calculated(ctx, "rhogEff");
    rhoEffs(rlE, rgE);
    const SP al = rd(*pl.alpha);
    const SP ag = rd(*pg.alpha);
    const SP rlp = rd(rlE);
    const SP rgp = rd(rgE);
    // rhom = alpha_l rholEff + alpha_g rhogEff
    const auto computeRhom = [&](fv::volScalarField& r) {
        const SW o = wr(r);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = al(k, b) * rlp(k, b) + ag(k, b) * rgp(k, b); });
    };
    // mix(fc, fd) = (alpha_l rholEff fc + alpha_g rhogEff fd)/rhom
    const auto mix = [&](const fv::volScalarField& fc, const fv::volScalarField& fd, fv::volScalarField& o) {
        const SP c = rd(fc);
        const SP d = rd(fd);
        const SP rm = rd(*mx.rhom);
        const SW w = wr(o);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                w(k, b) = (al(k, b) * rlp(k, b) * c(k, b) + ag(k, b) * rgp(k, b) * d(k, b)) / rm(k, b);
            });
    };
    // mixU(fc, fd) = (alpha_l rholEff fc + alpha_g rhogEff Ct2 fd)
    //               /(alpha_l rholEff + alpha_g rhogEff Ct2)
    const auto mixU = [&](const fv::volScalarField& fc, const fv::volScalarField& fd, fv::volScalarField& o) {
        const SP c = rd(fc);
        const SP d = rd(fd);
        const SP ct = rd(*mx.Ct2);
        const SW w = wr(o);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar x = al(k, b) * rlp(k, b);
                const scalar y = ag(k, b) * rgp(k, b) * ct(k, b);
                w(k, b) = (x * c(k, b) + y * d(k, b)) / (x + y);
            });
    };

    // initMixtureFields
    if (!mx.initialised) {
        mx.initialised = true;
        mx.Ct2 = std::make_unique<fv::volScalarField>(calculated(ctx, "Ct2"));
        mixtureCt2(*mx.Ct2);
        // v1912 constructs Ct2 READ_IF_PRESENT at the start time: a restart
        // takes the written Ct2 (the last step's) instead of a fresh one.
        if (!f13 && case_.hasField("Ct2", startTimeName_)) {
            const fv::volScalarField g = makeVolField<scalar>(ctx, case_.readField("Ct2", startTimeName_));
            // Calculated everywhere: the written values, boundary included.
            mx.Ct2->internal() = g.internal().clone();
            mx.Ct2->boundary() = g.boundary().clone();
            mx.Ct2->updateGhosts();
        }
        mx.rhom = std::make_unique<fv::volScalarField>(calculated(ctx, "rhom"));
        computeRhom(*mx.rhom);
        // km and epsilonm with the inletOutlet values of the liquid's k and
        // epsilon (correctInletOutlet; OpenFOAM 13 reads their files).
        for (int f = 0; f < 2 && !f13; ++f) {
            fv::volScalarField& m = f == 0 ? *mx.km : *mx.epsm;
            const fv::volScalarField& ref = f == 0 ? ml.kRef() : ml.epsilonRef();
            for (label i = 0; i < m.nPatches(); ++i) {
                auto* a = dynamic_cast<fv::MixedPatchField<scalar>*>(&m.patchField(i));
                const auto* b = dynamic_cast<const fv::MixedPatchField<scalar>*>(&ref.patchField(i));
                using K = fv::MixedPatchField<scalar>::Kind;
                if (a && b && a->kind() == K::inletOutlet && b->kind() == K::inletOutlet && a->size() > 0)
                    a->refValue() = b->refValue().clone();
            }
        }
    }
    computeRhom(*mx.rhom);

    // Mixture flux phim = mixFlux(phi_l, phi_g)
    {
        const auto alf = fv::fvc::interpolate(*pl.alpha);
        const auto agf = fv::fvc::interpolate(*pg.alpha);
        const auto rlf = fv::fvc::interpolate(rlE);
        const auto rgf = fv::fvc::interpolate(rgE);
        const auto ctf = fv::fvc::interpolate(*mx.Ct2);
        const scalar* a = alf.values().data();
        const scalar* b = agf.values().data();
        const scalar* x = rlf.values().data();
        const scalar* y = rgf.values().data();
        const scalar* ct = ctf.values().data();
        const scalar* fl = pl.phi->values().data();
        const scalar* fg = pg.phi->values().data();
        scalar* o = mx.phim->values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const scalar ax = a[f] * x[f];
                const scalar by = b[f] * y[f] * ct[f];
                o[f] = (ax * fl[f] + by * fg[f]) / (ax + by);
            });
    }
    // Mixture velocity divergence divUm = mixU(div(phi_l), div(phi_g))
    fv::volScalarField divUm = calculated(ctx, "divUm");
    {
        const auto dl = fv::fvc::div(*pl.phi);
        const auto dg = fv::fvc::div(*pg.phi);
        mixU(dl, dg, divUm);
    }
    // Production of each phase, with the wall functions' values in the
    // wall cells (k and epsilon boundaries updated).
    const auto production = [&](models::MixtureKEpsilon& m, const fv::volVectorField& U, fv::volScalarField& G) {
        const auto gradU = fv::fvc::grad(U, schemes_.grad("grad(" + U.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* nu = m.nutRef().internal().data();
        scalar* g = G.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = nu[c] * devTwoSymmDdot(gu[c]); });
        Array<scalar> Gi = G.internal().clone();
        m.epsilonWallFunction(Gi);
        G.internal() = std::move(Gi);
    };
    for (Phase* ph : {&pl, &pg}) ph->turbulence->correctViscosity();
    fv::volScalarField Gc = calculated(ctx, "Gc");
    fv::volScalarField Gd = calculated(ctx, "Gd");
    production(ml, *pl.U, Gc);
    production(mg, *pg.U, Gd);
    fv::volScalarField Gm = calculated(ctx, "Gm");
    mix(Gc, Gd, Gm);
    fv::volScalarField nutm = calculated(ctx, "nutm");
    mixU(ml.nutRef(), mg.nutRef(), nutm);
    // km == mix(k_l, k_g), epsilonm == mix(epsilon_l, epsilon_g), bounded.
    fv::volScalarField& km = *mx.km;
    fv::volScalarField& epsm = *mx.epsm;
    const bool firstStep = km.nOldTimes() == 0;
    {
        fv::volScalarField t = calculated(ctx, "t");
        mix(ml.kRef(), mg.kRef(), t);
        forceField(km, t);
        if (!f13) ml.bound(km, ml.kMin());
        mix(ml.epsilonRef(), mg.epsilonRef(), t);
        forceField(epsm, t);
        if (!f13) ml.bound(epsm, ml.epsilonMin());
    }
    // OpenFOAM creates the mixture fields in the first correct: their old
    // time is their value when the equations first ask for it.
    if (firstStep) {
        km.storeOldTime();
        epsm.storeOldTime();
    }
    Array<scalar> bubbleG;
    mixtureBubbleG(bubbleG);
    const scalar* bg = bubbleG.data();
    const scalar* rm = mx.rhom->internal().data();
    const double dt = time_->deltaT(), dt0 = time_->deltaT0();
    const auto equation = [&](fv::volScalarField& psi, scalar sigma) {
        const std::string n = psi.name();
        fv::volScalarField D = calculated(ctx, n == "km" ? "DkEff" : "DepsilonEff");
        {
            const SP nm = rd(nutm);
            const SW o = wr(D);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = nm(k, b) / sigma; });
        }
        const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
        fv::fvScalarMatrix M =
            fv::fvm::ddt(psi, static_cast<scalar>(dt), schemes_.ddt("ddt(" + n + ")"), static_cast<scalar>(dt0));
        const fv::DivScheme mds = schemes_.div("div(phim," + n + ")");
        M += fv::fvm::div(*mx.phim, psi, mds, schemes_.divGrad(mds, n));
        {
            // - Sp(div(phim)) (v1912), + SuSp(-div(phim)) (OpenFOAM 13).
            const auto dp = fv::fvc::div(*mx.phim);
            Array<scalar> sp = dp.internal().clone();
            scalar* s = sp.data();
            parallel_for(nc, VELA_LAMBDA(label c) { s[c] = -s[c]; });
            if (f13)
                M.addSuSp(sp);
            else
                M.addSp(sp);
        }
        M -= fv::fvm::laplacian(D, psi, schemes_.laplacian("laplacian(" + D.name() + "," + n + ")"), gs);
        return M;
    };
    // OpenFOAM 13: Cc2 = rhom/(alpha_l rholEff + alpha_g rhogEff Ct2) and
    // boundEpsilonm: epsilonm = max(epsilonm, Cmu k_l^2/(nutMaxCoeff Cc2
    // nu_l)), assigned (fixed-value patches keep theirs).
    fv::volScalarField Cc2 = calculated(ctx, "Cc2");
    const auto computeCc2 = [&] {
        const SP rmp = rd(*mx.rhom);
        const SP ct = rd(*mx.Ct2);
        const SW o = wr(Cc2);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = rmp(k, b) / (al(k, b) * rlp(k, b) + ag(k, b) * rgp(k, b) * ct(k, b));
            });
    };
    fv::volScalarField nul13 = calculated(ctx, "nul");
    if (f13) {
        computeCc2();
        phaseNu(1, nul13);
    }
    const auto boundEpsilonm = [&] {
        fv::volScalarField b = calculated(ctx, "epsilonmBound");
        const SP e = rd(epsm);
        const SP kl = rd(ml.kRef());
        const SP cc = rd(Cc2);
        const SP nu = rd(nul13);
        const scalar Cmu = ml.Cmu(), nutMax = ml.nutMaxCoeff();
        const SW o = wr(b);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                o(k, bf) = maxS(e(k, bf), Cmu * (kl(k, bf) * kl(k, bf)) / (nutMax * cc(k, bf) * nu(k, bf)));
            });
        epsm.internal() = b.internal().clone();
        assignBoundaryLike(epsm, epsm.boundary().data(), b.boundary());
        epsm.updateGhosts();
    };
    // The coefficients of the model that solves: the gas's (v1912) or the
    // liquid's (OpenFOAM 13).
    const models::MixtureKEpsilon& mc = f13 ? ml : mg;
    // Dissipation equation.
    {
        fv::fvScalarMatrix M = equation(epsm, mc.sigmaEps());
        const scalar C1 = mc.C1(), C2 = mc.C2(), C3 = mc.C3();
        const scalar* g = Gm.internal().data();
        const scalar* e = epsm.internal().data();
        const scalar* k = km.internal().data();
        const scalar* du = divUm.internal().data();
        Array<scalar> su(nc), susp(nc), sp(nc), src(nc);
        scalar* a = su.data();
        scalar* b = susp.data();
        scalar* c2 = sp.data();
        scalar* d = src.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = C1 * g[c] * e[c] / k[c];
                b[c] = scalar(2.0) / scalar(3.0) * C1 * du[c];
                c2[c] = C2 * e[c] / k[c];
                d[c] = C3 * e[c] * bg[c] / (rm[c] * k[c]);
            });
        M.addSource(su, 1);
        M.addSuSp(susp);
        M.addSp(sp);
        M.addSource(src, 1);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", "epsilonm", finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        // epsilonmWallFunction: the wall cells keep their values.
        if (f13 && !mx.wallPatches.empty()) ml.setWallValues(M, finalIter);
        logSolve(M.solve(linearSolver(finalIter ? "epsilonmFinal" : "epsilonm")));
        if (f13)
            boundEpsilonm();
        else
            ml.bound(epsm, ml.epsilonMin());
    }
    // Turbulent kinetic energy equation.
    {
        fv::fvScalarMatrix M = equation(km, mc.sigmak());
        const scalar* g = Gm.internal().data();
        const scalar* e = epsm.internal().data();
        const scalar* k = km.internal().data();
        const scalar* du = divUm.internal().data();
        Array<scalar> su(nc), susp(nc), sp(nc), src(nc);
        scalar* a = su.data();
        scalar* b = susp.data();
        scalar* c2 = sp.data();
        scalar* d = src.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = g[c];
                b[c] = scalar(2.0) / scalar(3.0) * du[c];
                c2[c] = e[c] / k[c];
                d[c] = bg[c] / rm[c];
            });
        M.addSource(su, 1);
        M.addSuSp(susp);
        M.addSp(sp);
        M.addSource(src, 1);
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", "km", finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        logSolve(M.solve(linearSolver(finalIter ? "kmFinal" : "km")));
        ml.bound(km, ml.kMin());
        km.correctBoundaryConditions();
        if (f13) boundEpsilonm();
    }
    // The phases' fields: k_l = Cc2 km, epsilon_l = Cc2 epsilonm with
    // Cc2 = rhom/(alpha_l rholEff + alpha_g rhogEff Ct2); then Ct2 anew and
    // k_g = Ct2 k_l, epsilon_g = Ct2 epsilon_l, nut_g = Ct2 (nu_l/nu_g) nut_l.
    if (!f13) computeCc2();
    const auto product = [&](const fv::volScalarField& a, const fv::volScalarField& b, fv::volScalarField& o) {
        const SP x = rd(a);
        const SP y = rd(b);
        const SW w = wr(o);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { w(k, bf) = x(k, bf) * y(k, bf); });
    };
    fv::volScalarField t = calculated(ctx, "t");
    product(Cc2, km, t);
    assignField(ml.kRef(), t);
    product(Cc2, epsm, t);
    assignField(ml.epsilonRef(), t);
    ml.correctNut();
    mixtureCt2(*mx.Ct2);
    product(*mx.Ct2, ml.kRef(), t);
    assignField(mg.kRef(), t);
    product(*mx.Ct2, ml.epsilonRef(), t);
    assignField(mg.epsilonRef(), t);
    {
        fv::volScalarField nul = calculated(ctx, "nul");
        fv::volScalarField nug = calculated(ctx, "nug");
        phaseNu(1, nul);
        phaseNu(0, nug);
        const SP ct = rd(*mx.Ct2);
        const SP a = rd(nul);
        const SP b = rd(nug);
        const SP n = rd(ml.nutRef());
        const SW o = wr(t);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = ct(k, bf) * (a(k, bf) / b(k, bf)) * n(k, bf); });
        fv::volScalarField& nutg = mg.nutRef();
        nutg.internal() = t.internal().clone();
        assignBoundaryLike(nutg, nutg.boundary().data(), t.boundary());
        nutg.updateGhosts();
        mg.updateNuEff();
    }
}

void TwoPhaseEulerSolver::blending(int model, fv::volScalarField& f1, fv::volScalarField& f2) const {
    // linear: f1 from phase 1's fraction and limits, f2 from phase 2's.
    const Blending& bl = blending_[static_cast<std::size_t>(model)];
    if (bl.none) {
        const scalar c1 = bl.f1, c2 = bl.f2;
        const SW o1 = wr(f1);
        const SW o2 = wr(f2);
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = c1;
                o2(k, b) = c2;
            });
        return;
    }
    const scalar mf1 = bl.maxFull[0], mp1 = bl.maxPart[0], mf2 = bl.maxFull[1], mp2 = bl.maxPart[1];
    const SP a1 = rd(*phases_[0].alpha);
    const SP a2 = rd(*phases_[1].alpha);
    const SW o1 = wr(f1);
    const SW o2 = wr(f2);
    if (bl.hyperbolic) {
        // reacting: f1 = (1 + tanh((4/s)(alpha2 - minContinuousAlpha2)))/2,
        // f2 the same of phase 1; twoPhaseEulerFoam: f1 from (alpha1 -
        // maxDispersedAlpha1), f2 from (maxDispersedAlpha2 - alpha2).
        const scalar c = scalar(4) / bl.scale;
        const bool re = reacting_;
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                const scalar x1 = re ? a2(k, b) - mf2 : a1(k, b) - mf1;
                const scalar x2 = re ? a1(k, b) - mf1 : mf2 - a2(k, b);
                o1(k, b) = (scalar(1) + std::tanh(c * x1)) / scalar(2);
                o2(k, b) = (scalar(1) + std::tanh(c * x2)) / scalar(2);
            });
        return;
    }
    if (reacting_) {
        // reactingEulerFoam: f1 (the "1 in 2" weight) from phase 2's
        // continuous limits, f2 from phase 1's.
        cellsAndFaces(
            *ctx_, VELA_LAMBDA(label k, bool b) {
                o1(k, b) = minS(maxS((a2(k, b) - mp2) / (mf2 - mp2 + kSmallValue), scalar(0)), scalar(1));
                o2(k, b) = minS(maxS((a1(k, b) - mp1) / (mf1 - mp1 + kSmallValue), scalar(0)), scalar(1));
            });
        return;
    }
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            o1(k, b) = minS(maxS((a1(k, b) - mf1) / (mp1 - mf1 + kSmallValue), scalar(0)), scalar(1));
            o2(k, b) = minS(maxS((mp2 - a2(k, b)) / (mp2 - mf2 + kSmallValue), scalar(0)), scalar(1));
        });
}

void TwoPhaseEulerSolver::dispersedDrag(int disp, fv::volScalarField& K) const { dragOrCdRe(disp, K, false); }

void TwoPhaseEulerSolver::dispersedCdRe(int disp, fv::volScalarField& CdRe) const { dragOrCdRe(disp, CdRe, true); }

void TwoPhaseEulerSolver::dragOrCdRe(int disp, fv::volScalarField& K, bool cdReOnly) const {
    if (of13_) {
        // OpenFOAM 13 two-phase models: the (disp in other) dispersed drag
        // model, unblended.
        int k = 0;
        const MPair* pr = of13MixturePair(k);
        if (disp == 1) k = 1 - k;
        if (!pr || !pr->drag[k])
            throw std::runtime_error("no (" + phases_[static_cast<std::size_t>(disp)].name + " dispersed in " +
                                     phases_[static_cast<std::size_t>(1 - disp)].name + ") drag model");
        dragOrCdRe(disp, 1 - disp, pr->dragM[k], pr->aspect[k], pr->sigma, K, cdReOnly ? 1 : 0);
        return;
    }
    dragOrCdRe(disp, 1 - disp, drag_[static_cast<std::size_t>(disp)], aspect_[static_cast<std::size_t>(disp)], sigma_,
               K, cdReOnly ? 1 : 0);
}

void TwoPhaseEulerSolver::dragOrCdRe(int disp, int cont, const DragModel& dm, const AspectModel& am, scalar sigma,
                                     fv::volScalarField& K, int mode) const {
    const bool cdReOnly = mode == 1, kiOnly = mode == 2;
    if (dm.type == 14) {
        if (cdReOnly)
            io::refuse("AttouFerschneiderCdRe",
                       "the AttouFerschneider drag model defines no drag coefficient (OpenFOAM v1912 stops with "
                       "\"Not implemented\"), so models that need CdRe (turbulent dispersion Burns/Gosman, "
                       "mixtureKEpsilon) cannot use it");
        attouFerschneiderK(dm, disp, cont, K);
        return;
    }
    // dragModel: Ki = 0.75 CdRe Cs rho_c nu_c/d^2 (Cs the swarm correction,
    // 1 without one), K = max(alpha_d, residualAlpha_d) Ki; CdRe per model
    // with Re = |Ur| d/nu_c (the v1912 expressions, in their operation
    // order).
    const fv::FvContext& ctx = *ctx_;
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    const int type = dm.type;
    fv::volScalarField d = calculated(ctx, "d");
    // OpenFOAM 14 adds 1.86e-15 Re^5.756 to Lain's middle range.
    const bool lain14 = of13_ && io::foundationVersion() >= 14;
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseDiameter(disp, d);
    phaseNu(cont, nuc);
    // Eotvos number (IshiiZuber, Tomiyama models) and aspect ratio
    // (TomiyamaAnalytic) of the pair.
    fv::volScalarField Eo = calculated(ctx, "Eo");
    fv::volScalarField E = calculated(ctx, "E");
    if (type == 6 || type == 9 || type == 10 || type == 11) eotvos(disp, cont, sigma, d, Eo);
    if (type == 9) aspectRatio(am, disp, cont, sigma, E);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const SP rc = rd(*pc.thermo->rhoField());
    const SP mud = rd(pd.thermo->mu());
    const SP muc = rd(pc.thermo->mu());
    const SP eo = rd(Eo);
    const SP ee = rd(E);
    const SP ad = rd(*pd.alpha);
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    const scalar resA = pd.residualAlpha, resAc = pc.residualAlpha;
    const scalar resRe = dm.residualRe, resEo = dm.residualEo, resE = dm.residualE, Acoef = dm.A;
    const bool swarm = dm.swarm;
    const scalar swResA = dm.swarmResidualAlpha, swL = dm.swarmL;
    const SP ac = rd(*pc.alpha);
    const SP Tc = rd(pc.thermo->T());
    const SP pp = rd(pc.thermo->p());
    const SP rd_ = rd(*pd.thermo->rhoField());
    const scalar aSig2 = dm.aeroSigma * dm.aeroSigma, aA1 = dm.A1, aA2 = dm.A2, maA3 = -dm.A3;
    const scalar s2pi = static_cast<scalar>(std::sqrt(2.0) * 3.14159265358979323846);
    const scalar tMin = dm.minRelaxTime;
    const SW o = wr(K);
    // OpenFOAM 13's Ergun and WenYu (max(alpha_d, ra_d) and max(alpha_c,
    // ra_c) in place of 1 - alpha_c and 1 - alpha_d).
    const bool f13 = of13_;
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar magUr = magV(Ud(k, b) - Uc(k, b));
            const scalar Re = magUr * dd(k, b) / nu(k, b);
            const auto step = [](bool x) { return x ? scalar(1) : scalar(0); };
            // Ergun: 4/3 (150 max(1 - alpha_c, ra_c)/max(alpha_c, ra_c) + 1.75 Re)
            const auto ergun = [&] {
                if (f13)
                    return (scalar(4.0) / scalar(3.0)) *
                           (scalar(150) * maxS(ad(k, b), resA) / maxS(ac(k, b), resAc) + scalar(1.75) * Re);
                return (scalar(4.0) / scalar(3.0)) *
                       (scalar(150) * maxS(scalar(1) - ac(k, b), resAc) / maxS(ac(k, b), resAc) + scalar(1.75) * Re);
            };
            // WenYu: Res = alpha2 Re, alpha2 = max(1 - alpha_d, ra_c);
            // CdsRes alpha2^-3.65 max(alpha_c, ra_c)
            const auto wenYu = [&] {
                if (f13) {
                    const scalar a2 = maxS(ac(k, b), resAc);
                    const scalar Res = a2 * Re;
                    const scalar n = Res - scalar(1000) < 0 ? scalar(1) : scalar(0);
                    const scalar q = Res - scalar(1000) >= 0 ? scalar(1) : scalar(0);
                    const scalar CdsRes = n * scalar(24) * (scalar(1.0) + scalar(0.15) * powS(Res, scalar(0.687))) +
                                          q * scalar(0.44) * Res;
                    return CdsRes * powS(a2, scalar(-2.65));
                }
                const scalar a2 = maxS(scalar(1) - ad(k, b), resAc);
                const scalar Res = a2 * Re;
                const scalar n = Res - scalar(1000) < 0 ? scalar(1) : scalar(0);
                const scalar q = Res - scalar(1000) >= 0 ? scalar(1) : scalar(0);
                const scalar CdsRes = n * scalar(24.0) * (scalar(1.0) + scalar(0.15) * powS(Res, scalar(0.687))) +
                                      q * scalar(0.44) * maxS(Res, resRe);
                return CdsRes * powS(a2, scalar(-3.65)) * maxS(ac(k, b), resAc);
            };
            // alpha2 = max(1 - alpha_d, residualAlpha_c) of the dense models.
            const scalar a2 = maxS(scalar(1) - ad(k, b), resAc);
            scalar CdRe;
            if (type == 1) {
                CdRe = ergun();
            } else if (type == 2) {
                CdRe = wenYu();
            } else if (type == 3) {
                const scalar x = ac(k, b) - scalar(0.8);
                CdRe = (x >= 0 ? scalar(1) : scalar(0)) * wenYu() + (x < 0 ? scalar(1) : scalar(0)) * ergun();
            } else if (type == 4) {
                // GidaspowSchillerNaumann
                const scalar Res = a2 * Re;
                const scalar CdsRe = step(Res - scalar(1000) < 0) * scalar(24) *
                                         (scalar(1.0) + scalar(0.15) * powS(Res, scalar(0.687))) / a2 +
                                     step(Res - scalar(1000) >= 0) * scalar(0.44) * maxS(Res, resRe);
                CdRe = CdsRe * powS(a2, scalar(-2.65)) * maxS(ac(k, b), resAc);
            } else if (type == 5) {
                // Gibilaro
                CdRe = (scalar(4.0) / scalar(3.0)) * (scalar(17.3) / a2 + scalar(0.336) * Re) * maxS(ac(k, b), resAc) *
                       powS(a2, scalar(-2.8));
            } else if (type == 6) {
                // IshiiZuber
                const scalar md = mud(k, b), mc = muc(k, b);
                const scalar muStar = (md + scalar(0.4) * mc) / (md + mc);
                const scalar muMix = mc * powS(maxS(scalar(1) - ad(k, b), scalar(1e-3)), scalar(-2.5) * muStar);
                const scalar ReM = Re * mc / muMix;
                const scalar CdReS =
                    step(scalar(1000) - ReM >= 0) * scalar(24) * (scalar(1) + scalar(0.1) * powS(ReM, scalar(0.75))) +
                    step(scalar(1000) - ReM < 0) * scalar(0.44) * ReM;
                const scalar F = maxS((mc / muMix) * sqrtS(scalar(1) - ad(k, b)), scalar(1e-3));
                const scalar Ealpha = (scalar(1) + scalar(17.67) * powS(F, scalar(0.8571428))) / (scalar(18.67) * F);
                const scalar CdReEllipse = Ealpha * scalar(0.6666) * sqrtS(eo(k, b)) * Re;
                CdRe = step(CdReEllipse - CdReS >= 0) *
                           minS(CdReEllipse, Re * sqrS(scalar(1) - ad(k, b)) * scalar(2.66667)) +
                       step(CdReEllipse - CdReS < 0) * CdReS;
            } else if (type == 7) {
                // Lain
                CdRe = step(Re - scalar(1.5) < 0) * scalar(16.0) +
                       step(Re - scalar(1.5) >= 0) * step(Re - scalar(80) < 0) * scalar(14.9) * powS(Re, scalar(0.22)) +
                       step(Re - scalar(80) >= 0) * step(Re - scalar(1500) < 0) *
                           (scalar(48) * (scalar(1) - scalar(2.21) / sqrtS(maxS(Re, kSmallValue))) +
                            (lain14 ? scalar(1.86e-15) * powS(Re, scalar(5.756)) : scalar(0))) +
                       step(Re - scalar(1500) >= 0) * scalar(2.61) * Re;
            } else if (type == 8) {
                // SyamlalOBrien
                const scalar A = powS(a2, scalar(4.14));
                const scalar B = step(a2 - scalar(0.85) < 0) * (scalar(0.8) * powS(a2, scalar(1.28))) +
                                 step(a2 - scalar(0.85) >= 0) * powS(a2, scalar(2.65));
                const scalar Vr =
                    scalar(0.5) * (A - scalar(0.06) * Re +
                                   sqrtS(sqrS(scalar(0.06) * Re) + scalar(0.12) * Re * (scalar(2) * B - A) + sqrS(A)));
                const scalar CdsRe = sqrS(scalar(0.63) * sqrtS(Re) + scalar(4.8) * sqrtS(Vr));
                CdRe = CdsRe * maxS(ac(k, b), resAc) / sqrS(Vr);
            } else if (type == 9) {
                // TomiyamaAnalytic
                const scalar Eom = maxS(eo(k, b), resEo);
                const scalar Em = maxS(ee(k, b), resE);
                const scalar OmEsq = maxS(scalar(1) - sqrS(Em), sqrS(resE));
                const scalar rt = sqrtS(OmEsq);
                const scalar F = maxS(std::asin(rt) - Em * rt, resE) / OmEsq;
                CdRe = (scalar(8.0) / scalar(3.0)) * Eom /
                       (Eom * powS(Em, scalar(2.0) / scalar(3.0)) / OmEsq +
                        scalar(16) * powS(Em, scalar(4.0) / scalar(3.0))) /
                       sqrS(F) * maxS(Re, resRe);
            } else if (type == 10) {
                // TomiyamaCorrelated
                CdRe = maxS(Acoef * minS(scalar(1) + scalar(0.15) * powS(Re, scalar(0.687)), scalar(3)),
                            scalar(8) * eo(k, b) * Re / (scalar(3) * eo(k, b) + scalar(12)));
            } else if (type == 11) {
                // TomiyamaKataokaZunSakaguchi
                const scalar Eom = maxS(eo(k, b), resEo);
                if (f13)
                    // OpenFOAM 13: max(24 (1 + 0.15 Re^0.687), 8 Eo Re/(3 (Eo + 4)))
                    CdRe = maxS(scalar(24) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))),
                                scalar(8) * eo(k, b) * Re / (scalar(3) * (eo(k, b) + scalar(4.0))));
                else
                    CdRe = maxS(scalar(24) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))) / maxS(Re, resRe),
                                scalar(8) * Eom / (scalar(3) * (Eom + scalar(4.0)))) *
                           maxS(Re, resRe);
            } else if (type == 12) {
                // Beetstra (alpha1 limited by the continuous residualAlpha;
                // OpenFOAM 13: by the dispersed one)
                const scalar a1 = maxS(ad(k, b), f13 ? resA : resAc);
                const scalar Res = a2 * Re;
                const scalar ResLim = maxS(Res, resRe);
                const scalar F0 = scalar(10) * a1 / sqrS(a2) + sqrS(a2) * (scalar(1) + scalar(1.5) * sqrtS(a1));
                const scalar F1 =
                    scalar(0.413) * Res / (scalar(24) * sqrS(a2)) *
                    (scalar(1.0) / a2 + scalar(3) * a1 * a2 + scalar(8.4) * powS(ResLim, scalar(-0.343))) /
                    (scalar(1) +
                     powS(scalar(10.0), scalar(3) * a1) * powS(ResLim, -(scalar(1) + scalar(4) * a1) / scalar(2.0)));
                CdRe = scalar(24) * a2 * (F0 + F1);
            } else if (type == 13) {
                // Tenneti
                const scalar a1 = maxS(ad(k, b), resAc);
                const scalar Res = a2 * Re;
                const scalar CdReIsolated =
                    step(Res - scalar(1000) < 0) * scalar(24) * (scalar(1) + scalar(0.15) * powS(Res, scalar(0.687))) +
                    step(Res - scalar(1000) >= 0) * scalar(0.44) * maxS(Res, resRe);
                const scalar a13 = a1 * sqrS(a1);
                const scalar F0 = scalar(5.81) * a1 / (a2 * sqrS(a2)) + scalar(0.48) * cbrtS(a1) / sqrS(sqrS(a2));
                const scalar F1 = a13 * Res * (scalar(0.95) + scalar(0.61) * a13 / sqrS(a2));
                CdRe = CdReIsolated + scalar(24) * sqrS(a2) * (F0 + F1);
            } else if (type == 15) {
                // aerosolDrag: 24/(1 + lambda/d (A1 + A2 exp(-A3 d/lambda))),
                // lambda = k T_c/(sqrt(2) pi p sigma^2).
                const scalar lam = (scalar(1.38065e-23) * Tc(k, b)) / ((s2pi * pp(k, b)) * aSig2);
                const scalar dk = dd(k, b);
                CdRe = scalar(24) / (scalar(1) + (lam / dk) * (aA1 + aA2 * std::exp((maA3 * dk) / lam)));
            } else {
                const scalar neg = Re - scalar(1000) < 0 ? scalar(1) : scalar(0);
                const scalar pos0 = Re - scalar(1000) >= 0 ? scalar(1) : scalar(0);
                CdRe = neg * scalar(24.0) * (scalar(1.0) + scalar(0.15) * powS(Re, scalar(0.687))) +
                       pos0 * scalar(0.44) * maxS(Re, resRe);
            }
            if (tMin > 0) {
                // timeScaleFiltered: min(CdRe, d^2 rho_d/0.75/Cs/rho_c/nu_c/minRelaxTime), Cs 1.
                const scalar lim =
                    (((((sqrS(dd(k, b)) * rd_(k, b)) / scalar(0.75)) / scalar(1)) / rc(k, b)) / nu(k, b)) / tMin;
                CdRe = minS(CdRe, lim);
            }
            if (cdReOnly) {
                o(k, b) = CdRe;
                return;
            }
            // Tomiyama swarm correction: Cs = max(alpha_c, residualAlpha)^(3 - 2 l).
            const scalar Cs = swarm ? powS(maxS(ac(k, b), swResA), scalar(3) - scalar(2) * swL) : scalar(1);
            const scalar Ki = scalar(0.75) * CdRe * Cs * rc(k, b) * nu(k, b) / sqrS(dd(k, b));
            o(k, b) = kiOnly ? Ki : maxS(ad(k, b), resA) * Ki;
        });
}

void TwoPhaseEulerSolver::attouFerschneiderK(const DragModel& dm, int a, int b, fv::volScalarField& K) const {
    // v1912 AttouFerschneider::K(), by the pair's phases:
    // gas-liquid E2 mu_g (oms/d_s)^2 R^2/max(a_g, ra_g)
    //            + E2 rho_g |U_g - U_l| (1 - a_g)/d_s R,
    //   oms = max(1 - a_g, ra_l), R = cbrt(max(a_s, ra_s)/oms);
    // gas-solid  E1 mu_g (oms/d_s)^2 R^2/max(a_g, ra_g)
    //            + E2 rho_g |U_g| (1 - a_g)/d_s R, oms = max(1 - a_g, ra_s);
    // liquid-solid E1 mu_l (max(a_s, ra_s)/d_s)^2/max(a_l, ra_l)
    //            + E2 rho_l |U_g| a_s/d_s.
    const fv::FvContext& ctx = *ctx_;
    const int g = dm.afGas, l = dm.afLiquid, so = dm.afSolid;
    const auto is = [&](int x, int y) { return (a == x && b == y) || (a == y && b == x); };
    int kind;
    if (is(g, l))
        kind = 0;
    else if (is(g, so))
        kind = 1;
    else if (is(l, so))
        kind = 2;
    else
        throw std::runtime_error("AttouFerschneider: the pair (" + phases_[static_cast<std::size_t>(a)].name + ", " +
                                 phases_[static_cast<std::size_t>(b)].name +
                                 ") does not contain two of the gas, liquid and solid phases");
    const Phase& pg = phases_[static_cast<std::size_t>(g)];
    const Phase& pl = phases_[static_cast<std::size_t>(l)];
    const Phase& ps = phases_[static_cast<std::size_t>(so)];
    fv::volScalarField ds = calculated(ctx, "d");
    phaseDiameter(so, ds);
    const SP dd = rd(ds);
    const SP ag = rd(*pg.alpha);
    const SP al = rd(*pl.alpha);
    const SP as = rd(*ps.alpha);
    const SP mug = rd(pg.thermo->mu());
    const SP mul = rd(pl.thermo->mu());
    const SP rg = rd(*pg.thermo->rhoField());
    const SP rl = rd(*pl.thermo->rhoField());
    const VP Ug = rd(*pg.U);
    const VP Ul = rd(*pl.U);
    const scalar rag = pg.residualAlpha, ral = pl.residualAlpha, ras = ps.residualAlpha;
    const scalar E1 = dm.E1, E2 = dm.E2;
    const SW o = wr(K);
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool bf) {
            const scalar d = dd(k, bf), aG = ag(k, bf), aS = as(k, bf);
            if (kind == 2) {
                o(k, bf) = E1 * mul(k, bf) * sqrS(maxS(aS, ras) / d) / maxS(al(k, bf), ral) +
                           E2 * rl(k, bf) * magV(Ug(k, bf)) * aS / d;
                return;
            }
            const scalar oms = maxS(scalar(1) - aG, kind == 0 ? ral : ras);
            const scalar R = cbrtS(maxS(aS, ras) / oms);
            const scalar mag = kind == 0 ? magV(Ug(k, bf) - Ul(k, bf)) : magV(Ug(k, bf));
            o(k, bf) = (kind == 0 ? E2 : E1) * mug(k, bf) * sqrS(oms / d) * sqrS(R) / maxS(aG, rag) +
                       E2 * rg(k, bf) * mag * (scalar(1) - aG) / d * R;
        });
}

void TwoPhaseEulerSolver::aspectRatio(const AspectModel& am, int disp, int cont, scalar sigma,
                                      fv::volScalarField& E) const {
    const fv::FvContext& ctx = *ctx_;
    const SW o = wr(E);
    if (am.type <= 0) {
        // constant (E0)
        const scalar E0 = am.E0;
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = E0; });
        return;
    }
    fv::volScalarField d = calculated(ctx, "d");
    phaseDiameter(disp, d);
    if (am.type == 3) {
        // Wellek: 1/(1 + 0.163 Eo^0.757)
        fv::volScalarField Eo = calculated(ctx, "Eo");
        eotvos(disp, cont, sigma, d, Eo);
        const SP eo = rd(Eo);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                o(k, b) = scalar(1) / (scalar(1) + scalar(0.163) * powS(eo(k, b), scalar(0.757)));
            });
        return;
    }
    // VakhrushevEfremov from Ta = Re Mo^0.23, Mo = |g| nu_c (nu_c rho_c/sigma)^3;
    // Tomiyama: VakhrushevEfremov times max(1 - 0.35 y/d, 0.65).
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(cont, nuc);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const SP rc = rd(*pc.thermo->rhoField());
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    const scalar magG = magV(g_), sig = sigma;
    const bool wall = am.type == 2;
    if (wall && !yWall_) throw std::logic_error("Tomiyama aspect ratio: wall distance not initialised");
    const SP y = wall ? rd(*yWall_) : dd;
    cellsAndFaces(
        ctx, VELA_LAMBDA(label k, bool b) {
            const scalar Re = magV(Ud(k, b) - Uc(k, b)) * dd(k, b) / nu(k, b);
            const scalar x = nu(k, b) * rc(k, b) / sig;
            const scalar Mo = magG * nu(k, b) * (x * sqrS(x));
            const scalar Ta = Re * powS(Mo, scalar(0.23));
            const scalar t =
                scalar(0.81) + scalar(0.206) * std::tanh(scalar(1.6) - scalar(2) * std::log10(maxS(Ta, scalar(1))));
            scalar e = (Ta - scalar(1) < 0 ? scalar(1) : scalar(0)) * scalar(1) +
                       (Ta - scalar(1) >= 0 ? scalar(1) : scalar(0)) * (Ta - scalar(39.8) < 0 ? scalar(1) : scalar(0)) *
                           (t * sqrS(t)) +
                       (Ta - scalar(39.8) >= 0 ? scalar(1) : scalar(0)) * scalar(0.24);
            if (wall) e = e * maxS(scalar(1) - scalar(0.35) * y(k, b) / dd(k, b), scalar(0.65));
            o(k, b) = e;
        });
}

void TwoPhaseEulerSolver::virtualMassCvm(bool lamb, scalar Cvm, int disp, int cont, const AspectModel& am, scalar sigma,
                                         fv::volScalarField& out) const {
    const SW o = wr(out);
    if (!lamb) {
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = Cvm; });
        return;
    }
    // Lamb: E = min(max(E, SMALL), 1 - SMALL),
    // Cvm = (sqrt(1 - E^2) - E acos(E))/(E acos(E) - E^2 sqrt(1 - E^2)).
    fv::volScalarField E = calculated(*ctx_, "E");
    aspectRatio(am, disp, cont, sigma, E);
    const SP e = rd(E);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const scalar Em = minS(maxS(e(k, b), kSmallValue), scalar(1) - kSmallValue);
            const scalar rt = sqrtS(scalar(1) - sqrS(Em));
            o(k, b) = (rt - Em * std::acos(Em)) / (Em * std::acos(Em) - sqrS(Em) * rt);
        });
}

void TwoPhaseEulerSolver::heatTransferK(int type, scalar Nu0, int disp, int cont, scalar resA, bool cpv, scalar* o,
                                        scalar minRelaxTime) const {
    // RanzMarshall: 6 max(alpha_d, residualAlpha) kappa_c Nu/d^2 with
    // Nu = 2 + 0.6 sqrt(Re) cbrt(Pr), Pr = nu_c Cp_c rho_c/kappa_c;
    // spherical: 60 max(alpha_d, residualAlpha) kappa_c/d^2 (type 3, OpenFOAM
    // 13's: kappa_d); constantNu: 6 max(alpha_d, residualAlpha) kappa_c Nu/d^2;
    // Gunn (type 4, OpenFOAM 13/14): Nu = (7 - 10 a + 5 a^2)(1 + 0.7 Re^0.2
    // Pr^1/3) + (1.33 - 2.4 a + 1.2 a^2) Re^0.7 Pr^1/3, a = max(alpha_c,
    // residualAlpha_c).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField d = calculated(ctx, "d");
    fv::volScalarField nuc = calculated(ctx, "nu");
    fv::volScalarField cpc = calculated(ctx, "Cp");
    fv::volScalarField kc = calculated(ctx, "kappa");
    phaseDiameter(disp, d);
    phaseKappa(type == 3 || type == 5 ? disp : cont, kc);
    if (type == 0 || type == 4) {
        phaseNu(cont, nuc);
        phaseCp(cont, cpc, cpv);
    }
    const scalar* dd = d.internal().data();
    const scalar* nu = nuc.internal().data();
    const scalar* cp = cpc.internal().data();
    const scalar* ka = kc.internal().data();
    const scalar* rc = pc.thermo->rhoField()->internal().data();
    const scalar* ad = pd.alpha->internal().data();
    const Vec3* Ud = pd.U->internal().data();
    const Vec3* Uc = pc.U->internal().data();
    const scalar* ac = pc.alpha->internal().data();
    const scalar raC = pc.residualAlpha;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            if (type == 4) {
                const scalar a2 = maxS(ac[c], raC);
                const scalar sa2 = sqrS(a2);
                const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                const scalar Nu =
                    (scalar(7) - scalar(10) * a2 + scalar(5) * sa2) *
                        (scalar(1) + scalar(0.7) * powS(Re, scalar(0.2)) * cbrtS(Pr)) +
                    (scalar(1.33) - scalar(2.4) * a2 + scalar(1.2) * sa2) * powS(Re, scalar(0.7)) * cbrtS(Pr);
                o[c] = scalar(6) * maxS(ad[c], resA) * ka[c] * Nu / sqrS(dd[c]);
            } else if (type == 1 || type == 3) {
                o[c] = scalar(60.0) * maxS(ad[c], resA) * ka[c] / sqrS(dd[c]);
            } else if (type == 5) {
                // OpenFOAM 13 nonSpherical: factor (in Nu0) times spherical.
                o[c] = Nu0 * (scalar(60.0) * maxS(ad[c], resA) * ka[c] / sqrS(dd[c]));
            } else if (type == 2) {
                o[c] = scalar(6.0) * maxS(ad[c], resA) * ka[c] * Nu0 / sqrS(dd[c]);
            } else {
                const scalar Re = magV(Ud[c] - Uc[c]) * dd[c] / nu[c];
                const scalar Pr = nu[c] * cp[c] * rc[c] / ka[c];
                const scalar Nu = scalar(2) + scalar(0.6) * sqrtS(Re) * cbrtS(Pr);
                o[c] = scalar(6.0) * maxS(ad[c], resA) * ka[c] * Nu / sqrS(dd[c]);
            }
        });
    if (minRelaxTime > 0) {
        // OpenFOAM 13 timeScaleFiltered: min(K, max(alpha_d, ra) Cp_d rho_d/minRelaxTime).
        fv::volScalarField cpd = calculated(ctx, "Cp");
        phaseCp(disp, cpd, cpv);
        const scalar* cd = cpd.internal().data();
        const scalar* rd_ = pd.thermo->rhoField()->internal().data();
        const scalar tm = minRelaxTime;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar lim = ((maxS(ad[c], resA) * cd[c]) * rd_[c]) / tm;
                o[c] = minS(o[c], lim);
            });
    }
}

TwoPhaseEulerSolver::AspectModel TwoPhaseEulerSolver::readAspectModel(const std::string& src, const io::Dictionary& d,
                                                                      const std::string& pair) const {
    AspectModel a;
    const std::string type = d.get<std::string>("type");
    if (type == "constant") {
        a.type = 0;
        a.E0 = entryValue(d, "E0");
    } else if (type == "VakhrushevEfremov") {
        a.type = 1;
    } else if (type == "Tomiyama") {
        a.type = 2;
    } else if (type == "Wellek") {
        a.type = 3;
    } else {
        io::refuse("aspectRatioModel", src + ": aspect ratio model " + type + " for " + pair +
                                           " is not implemented (constant, VakhrushevEfremov, Tomiyama, "
                                           "Wellek)");
    }
    return a;
}

TwoPhaseEulerSolver::DragModel TwoPhaseEulerSolver::readDragModel(const std::string& src, const io::Dictionary& d,
                                                                  const std::string& pair, int disp) const {
    // v1912's twoPhaseEulerFoam library lacks the last three.
    static const char* const names[] = {"SchillerNaumann",
                                        "Ergun",
                                        "WenYu",
                                        "GidaspowErgunWenYu",
                                        "GidaspowSchillerNaumann",
                                        "Gibilaro",
                                        "IshiiZuber",
                                        "Lain",
                                        "SyamlalOBrien",
                                        "TomiyamaAnalytic",
                                        "TomiyamaCorrelated",
                                        "TomiyamaKataokaZunSakaguchi",
                                        "Beetstra",
                                        "Tenneti",
                                        "AttouFerschneider"};
    // AttouFerschneider needs the gas, liquid and solid phases of a
    // multiphase system.
    const int n = reacting_ ? (multiphaseSystem_ ? 15 : 14) : 11;
    const std::string type = d.get<std::string>("type");
    DragModel m;
    m.present = true;
    m.type = -1;
    if (io::foundationDialect() && type == "timeScaleFiltered") {
        // The inner model's CdRe, limited; the swarm correction is this
        // model's.
        const io::Dictionary* in = d.findDict("dragModel");
        if (!in) throw std::runtime_error(src + ": timeScaleFiltered drag for " + pair + ": dragModel not found");
        m = readDragModel(src, *in, pair, disp);
        if (m.type == 14)
            io::refuse("dragModel",
                       src + ": timeScaleFiltered AttouFerschneider drag for " + pair + " is not implemented");
        m.minRelaxTime = entryValue(d, "minRelaxTime");
        m.swarm = false;
        m.swarmResidualAlpha = m.swarmL = 0;
    } else if (io::foundationDialect() && type == "aerosolDrag") {
        m.type = 15;
        m.aeroSigma = entryValue(d, "sigma");
        if (d.found("A1")) m.A1 = entryValue(d, "A1");
        if (d.found("A2")) m.A2 = entryValue(d, "A2");
        if (d.found("A3")) m.A3 = entryValue(d, "A3");
    }
    if (m.type == 15 || m.minRelaxTime > 0) {
        if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
            const std::string st = s->get<std::string>("type");
            if (st != "none")
                io::refuse("swarmCorrection", src + ": swarm correction " + st + " for " + pair + " with " + type +
                                                  " drag is not implemented (none)");
        }
        return m;
    }
    for (int i = 0; i < n; ++i)
        if (type == names[i]) m.type = i;
    if (m.type < 0) {
        std::string list;
        for (int i = 0; i < n; ++i) list += std::string(i ? ", " : "") + names[i];
        io::refuse("dragModel", src + ": drag model " + type + " for " + pair + " is not implemented (" + list +
                                    (reacting_ ? ", segregated)" : ", segregated)"));
    }
    const int t = m.type;
    if (t == 14) {
        const auto idx = [&](const char* key) {
            const std::string nm = d.get<std::string>(key);
            for (std::size_t i = 0; i < phases_.size(); ++i)
                if (phases_[i].name == nm) return static_cast<int>(i);
            throw std::runtime_error(src + ": AttouFerschneider " + key + " phase " + nm + " is not a phase");
        };
        m.afGas = idx("gas");
        m.afLiquid = idx("liquid");
        m.afSolid = idx("solid");
        m.E1 = entryValue(d, "E1");
        m.E2 = entryValue(d, "E2");
    }
    // OpenFOAM Foundation dropped residualRe from SchillerNaumann, WenYu,
    // GidaspowErgunWenYu and GidaspowSchillerNaumann: v1912's max(Re,
    // residualRe) acts only above Re = 1000, so 0 gives the same drag.
    // It also dropped it (and TomiyamaKataokaZunSakaguchi's residualEo)
    // from the Tomiyama models, Beetstra and Tenneti, where 0 gives
    // OpenFOAM 13's forms (Re >= 0).
    const bool f13Re = io::foundationDialect() && !d.found("residualRe");
    if (f13Re && (t == 0 || t == 2 || t == 3 || t == 4 || t == 9 || t == 11 || t == 12 || t == 13))
        m.residualRe = 0;
    else if (t == 0 || t == 2 || t == 3 || t == 4 || t == 9 || t == 11 || t == 12 || t == 13)
        m.residualRe = entryValue(d, "residualRe");
    if (t == 11 && io::foundationDialect() && !d.found("residualEo"))
        m.residualEo = 0;
    else if (t == 9 || t == 11)
        m.residualEo = entryValue(d, "residualEo");
    if (t == 9) m.residualE = entryValue(d, "residualE");
    if (t == 10) m.A = entryValue(d, "A");
    if (const io::Dictionary* s = d.findDict("swarmCorrection")) {
        const std::string st = s->get<std::string>("type");
        if (st == "Tomiyama") {
            m.swarm = true;
            m.swarmResidualAlpha = s->findEntry("residualAlpha")
                                       ? entryValue(*s, "residualAlpha")
                                       : phases_[static_cast<std::size_t>(disp)].residualAlpha;
            m.swarmL = entryValue(*s, "l");
        } else if (st != "none") {
            io::refuse("swarmCorrection",
                       src + ": swarm correction " + st + " for " + pair + " is not implemented (none, Tomiyama)");
        }
    }
    return m;
}

bool TwoPhaseEulerSolver::hasInterfacialForce() const {
    for (int k = 0; k < 2; ++k)
        if (lift_[static_cast<std::size_t>(k)].present || wallLub_[static_cast<std::size_t>(k)].present) return true;
    return false;
}

bool TwoPhaseEulerSolver::hasTurbulentDispersion() const { return turbDisp_[0].present || turbDisp_[1].present; }

void TwoPhaseEulerSolver::eotvos(int disp, const fv::volScalarField& dd, fv::volScalarField& Eo) const {
    eotvos(disp, 1 - disp, sigma_, dd, Eo);
}

void TwoPhaseEulerSolver::eotvos(int disp, int cont, scalar sigma, const fv::volScalarField& dd,
                                 fv::volScalarField& Eo) const {
    const SP rd_ = rd(*phases_[static_cast<std::size_t>(disp)].thermo->rhoField());
    const SP rc = rd(*phases_[static_cast<std::size_t>(cont)].thermo->rhoField());
    const SP d = rd(dd);
    const scalar magG = magV(g_), sig = sigma;
    const SW o = wr(Eo);
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = absS(rd_(k, b) - rc(k, b)) * magG * sqrS(d(k, b)) / sig; });
}

void TwoPhaseEulerSolver::interfacialForce(fv::volVectorField& F) {
    // twoPhaseSystem::F() = lift F + wall lubrication F, each blended as
    // BlendedInterfacialModel::F: x += F_(1 in 2) (1 - f1); x -= F_(2 in 1) f2;
    // the model F = alpha_d Fi.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    {
        Vec3* fi = F.internal().data();
        Vec3* fb = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { fi[c] = Vec3{}; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { fb[b] = Vec3{}; });
    }
    fv::volVectorField L = calculatedV(ctx, "lift");
    fv::volVectorField W = calculatedV(ctx, "wallLubrication");
    bool anyL = false, anyW = false;
    liftAndWallLubrication(L, W, anyL, anyW);
    const VP l = rd(L);
    const VP w = rd(W);
    const VW o = wr(F);
    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = l(k, b) + w(k, b); });
}

void TwoPhaseEulerSolver::liftAndWallLubrication(fv::volVectorField& L, fv::volVectorField& W, bool& anyL, bool& anyW) {
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    anyL = blendedForce(3, L);
    anyW = blendedForce(4, W);
    // correctFixedFluxBCs: zero where phase 1's flux is fixed; reacting
    // cases take v1912's pair orientation (MPair::forceSign).
    for (auto* x : {&L, &W}) {
        if ((x == &L && !anyL) || (x == &W && !anyW)) continue;
        const std::size_t w = x == &L ? 0 : 1;
        if (reacting_ && forceSign_[w] < 0) {
            const VW o = wr(*x);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = -o(k, b); });
        }
        const scalar* fx = phases_[static_cast<std::size_t>(reacting_ ? forceFixedPhase_[w] : 0)].phiFixed.data();
        Vec3* xb = x->boundary().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (fx[b] != 0) xb[b] = Vec3{};
                });
    }
}

bool TwoPhaseEulerSolver::blendedForce(int model, fv::volVectorField& x) {
    const fv::FvContext& ctx = *ctx_;
    const std::array<ForceModel, 2>& ms = model == 3 ? lift_ : wallLub_;
    bool any = false;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(model, f1, f2);
    const SP bf1 = rd(f1);
    const SP bf2 = rd(f2);
    const bool reacting = reacting_;
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = ms[static_cast<std::size_t>(k)];
        if (!m.present) continue;
        any = true;
        fv::volVectorField Fk = calculatedV(ctx, "F");
        pairForce(model, m, k, 1 - k, aspect_[static_cast<std::size_t>(k)], sigma_, Fk);
        const VP Fm = rd(Fk);
        const VW o = wr(x);
        // twoPhaseEulerFoam weights (1 in 2) by 1 - f1, reactingEulerFoam
        // by f1; (2 in 1) is subtracted, weighted by f2.
        if (k == 0)
            cellsAndFaces(
                ctx, VELA_LAMBDA(label kk, bool b) {
                    o(kk, b) = o(kk, b) + Fm(kk, b) * (reacting ? bf1(kk, b) : scalar(1) - bf1(kk, b));
                });
        else
            cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = o(kk, b) - Fm(kk, b) * bf2(kk, b); });
    }
    return any;
}

void TwoPhaseEulerSolver::zeroGradWallValues(fv::volVectorField& x) {
    const fv::FvContext& ctx = *ctx_;
    const label ni = ctx.nInternalFaces();
    if (!wallBoundaryFaces_) {
        std::vector<label> faces;
        // The fv patches (decomposed runs number processor faces as
        // internal ones, so the poly mesh's starts are off).
        for (const Patch& pt : ctx.patches())
            if (isWallPatchType(pt.type))
                for (label f = pt.start; f < pt.start + pt.size; ++f) faces.push_back(f - ni);
        wallBoundaryFaces_ = std::make_unique<Array<label>>(faces);
    }
    const label n = static_cast<label>(wallBoundaryFaces_->size());
    if (n == 0) return;
    const fv::FvView v = ctx.view();
    const label* wf = wallBoundaryFaces_->data();
    const Vec3* xi = x.internal().data();
    Vec3* xb = x.boundary().data();
    parallel_for(
        n, VELA_LAMBDA(label j) {
            const label b = wf[j];
            xb[b] = xi[v.m.owner[ni + b]];
        });
}

void TwoPhaseEulerSolver::liftCoefficient(const ForceModel& m, int t, int disp, int cont, const AspectModel& am,
                                          scalar sigma, fv::volScalarField& Cl) {
    const fv::FvContext& ctx = *ctx_;
    const SW w = wr(Cl);
    if (t == 0) {
        const scalar c1 = m.c1;
        cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { w(kk, b) = c1; });
        return;
    }
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    fv::volScalarField d = calculated(ctx, "d");
    phaseDiameter(disp, d);
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(cont, nuc);
    const SP dd = rd(d);
    const SP nu = rd(nuc);
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    if (t == 1) {
        // Tomiyama: EoH2 = EoH(d/cbrt(E)), Re = |Ur| d/nu_c.
        fv::volScalarField E = calculated(ctx, "E");
        aspectRatio(am, disp, cont, sigma, E);
        fv::volScalarField dh = calculated(ctx, "dH");
        {
            const SW o = wr(dh);
            const SP e = rd(E);
            cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { o(kk, b) = dd(kk, b) / cbrtS(e(kk, b)); });
        }
        fv::volScalarField Eo = calculated(ctx, "Eo");
        eotvos(disp, cont, sigma, dh, Eo);
        const SP eo = rd(Eo);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const scalar EoH = eo(kk, b);
                const scalar f =
                    ((scalar(0.0010422) * (EoH * EoH * EoH) - scalar(0.0159) * sqrS(EoH)) - scalar(0.0204) * EoH) +
                    scalar(0.474);
                const scalar Re = magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b);
                const scalar x4 = EoH - scalar(4);
                const scalar x10 = EoH - scalar(10.7);
                const scalar a =
                    (x4 < 0 ? scalar(1) : scalar(0)) * minS(scalar(0.288) * std::tanh(scalar(0.121) * Re), f);
                const scalar bb = (x4 >= 0 ? scalar(1) : scalar(0)) * (x10 < 0 ? scalar(1) : scalar(0)) * f;
                const scalar cc = (x10 >= 0 ? scalar(1) : scalar(0)) * scalar(-0.288);
                w(kk, b) = (a + bb) + cc;
            });
        return;
    }
    if (t == 5) {
        // OpenFOAM 13 SaffmanMei: Re = max(|Ur| d/nu_c, residualRe), Rew =
        // |curl(U_c)| d^2/(nu_c + small), Cl = 3/(2 pi sqrt(Rew + small)) Cld.
        const auto gUp = fv::fvc::gradShared(*pc.U, schemes_.grad("curl(" + pc.U->name() + ")"));
        const fv::volTensorField& gU = *gUp;
        const Tensor* gi = gU.internal().data();
        const Tensor* gb = gU.boundary().data();
        const scalar resRe = m.c2;
        const scalar small = std::numeric_limits<scalar>::epsilon();
        const scalar twoPi = scalar(2 * 3.14159265358979323846);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Tensor& G = b ? gb[kk] : gi[kk];
                const scalar syz = scalar(0.5) * (G.yz - G.zy);
                const scalar sxz = scalar(0.5) * (G.xz - G.zx);
                const scalar sxy = scalar(0.5) * (G.xy - G.yx);
                const Vec3 curl{scalar(2.0) * syz, scalar(2.0) * (-sxz), scalar(2.0) * sxy};
                const scalar Re = maxS(magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b), resRe);
                const scalar Rew = (magV(curl) * sqrS(dd(kk, b))) / (nu(kk, b) + small);
                const scalar q = std::sqrt(scalar(0.5) * (Rew / Re));
                const scalar lo = Re - scalar(40) <= 0 ? scalar(1) : scalar(0);
                const scalar hi = Re - scalar(40) > 0 ? scalar(1) : scalar(0);
                const scalar Cld =
                    (lo * scalar(6.46)) *
                        ((scalar(1) - scalar(0.3314) * q) * std::exp(scalar(-0.1) * Re) + scalar(0.3314) * q) +
                    ((hi * scalar(6.46)) * scalar(0.0524)) * std::sqrt((scalar(0.5) * (Rew / Re)) * Re);
                w(kk, b) = (scalar(3) / (twoPi * std::sqrt(Rew + small))) * Cld;
            });
        return;
    }
    // LegendreMagnaudet and Moraga: |grad(U_c)| (fvc::grad).
    const auto gUp = fv::fvc::gradShared(*pc.U, schemes_.grad("grad(" + pc.U->name() + ")"));
    const fv::volTensorField& gU = *gUp;
    const Tensor* gi = gU.internal().data();
    const Tensor* gb = gU.boundary().data();
    if (t == 2) {
        const scalar resRe = m.c2;
        const scalar pi = scalar(3.14159265358979323846);
        const scalar pi4 = sqrS(sqrS(pi));
        const scalar c6 = sqrS(scalar(6) * scalar(2.255));
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Tensor& G = b ? gb[kk] : gi[kk];
                const scalar Re = maxS(magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b), resRe);
                const scalar Sr = sqrS(dd(kk, b)) / (Re * nu(kk, b)) * std::sqrt(magSqrT(G));
                const scalar s = Sr + scalar(0.2) * Re;
                const scalar low = c6 * sqrS(Sr) / ((pi4 * Re) * (s * sqrS(s)));
                const scalar high = sqrS(scalar(0.5) * (Re + scalar(16)) / (Re + scalar(29)));
                w(kk, b) = std::sqrt(low + high);
            });
        return;
    }
    const bool clampRange = io::v2412Dialect() && !io::foundationLibraries();
    cellsAndFaces(
        ctx, VELA_LAMBDA(label kk, bool b) {
            const Tensor& G = b ? gb[kk] : gi[kk];
            scalar Re = magV(Ud(kk, b) - Uc(kk, b)) * dd(kk, b) / nu(kk, b);
            scalar sqrSr = sqrS(dd(kk, b)) / nu(kk, b) * std::sqrt(magSqrT(G));
            if (clampRange) {
                // v2412 clamps to the range [1200, 18800] and [0.0016, 0.04].
                Re = minS(maxS(Re, scalar(1200.0)), scalar(18800.0));
                sqrSr = minS(maxS(sqrSr, scalar(0.0016)), scalar(0.04));
            } else {
                // v1912 clamps with Re.min(1200) then Re.max(18800), i.e.
                // max(min(Re, 1200), 18800) = 18800 (and sqrSr = 0.04).
                Re = maxS(minS(Re, scalar(1200.0)), scalar(18800.0));
                sqrSr = maxS(minS(sqrSr, scalar(0.0016)), scalar(0.04));
            }
            w(kk, b) = scalar(0.2) * std::exp((-Re) * sqrSr / scalar(3.6e5) - scalar(0.12)) *
                       std::exp(Re * sqrSr / scalar(3.0e7));
        });
}

void TwoPhaseEulerSolver::pairForce(int model, const ForceModel& m, int disp, int cont, const AspectModel& am,
                                    scalar sigma, fv::volVectorField& F, bool fiOnly) {
    const fv::FvContext& ctx = *ctx_;
    const Phase& pd = phases_[static_cast<std::size_t>(disp)];
    const Phase& pc = phases_[static_cast<std::size_t>(cont)];
    const SP ad = rd(*pd.alpha);
    const SP rc = rd(*pc.thermo->rhoField());
    const VP Ud = rd(*pd.U);
    const VP Uc = rd(*pc.U);
    fv::volVectorField Fi = calculatedV(ctx, "Fi");
    const VW o = wr(Fi);
    if (model == 3) {
        // Fi = Cl rho_c (Ur ^ curl(U_c)); curl = 2 *skew(grad(U_c)).
        fv::volScalarField Cl = calculated(ctx, "Cl");
        liftCoefficient(m, m.type == 4 ? m.inner : m.type, disp, cont, am, sigma, Cl);
        const auto gUp = fv::fvc::gradShared(*pc.U, schemes_.grad("curl(" + pc.U->name() + ")"));
        const fv::volTensorField& gU = *gUp;
        const SP cl = rd(Cl);
        const Tensor* gi = gU.internal().data();
        const Tensor* gb = gU.boundary().data();
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Tensor& G = b ? gb[kk] : gi[kk];
                // skew, then the Hodge dual (yz, -xz, xy), times 2.
                const scalar syz = scalar(0.5) * (G.yz - G.zy);
                const scalar sxz = scalar(0.5) * (G.xz - G.zx);
                const scalar sxy = scalar(0.5) * (G.xy - G.yx);
                const Vec3 curl{scalar(2.0) * syz, scalar(2.0) * (-sxz), scalar(2.0) * sxy};
                const Vec3 Ur = Ud(kk, b) - Uc(kk, b);
                o(kk, b) = (cl(kk, b) * rc(kk, b)) * cross(Ur, curl);
            });
    } else {
        // Wall lubrication: coefficient rho_c |Ur - (Ur & n) n|^2 n.
        ensureWallDistance();
        fv::volScalarField d = calculated(ctx, "d");
        phaseDiameter(disp, d);
        fv::volScalarField Eo = calculated(ctx, "Eo");
        if (m.type != 0) eotvos(disp, cont, sigma, d, Eo);
        const SP dd = rd(d);
        const SP y = rd(*yWall_);
        const VP n = rd(*nWall_);
        const SP eo = rd(Eo);
        const int type = m.type;
        const scalar c1 = m.c1, c2 = m.c2, c3 = m.c3;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const Vec3 Ur = Ud(kk, b) - Uc(kk, b);
                const Vec3 nn = n(kk, b);
                const Vec3 t = Ur - dot(Ur, nn) * nn;
                const scalar yy = y(kk, b);
                scalar coeff;
                if (type == 0) {
                    coeff = maxS(scalar(0), c1 / dd(kk, b) + c2 / yy);
                } else {
                    const scalar e = eo(kk, b);
                    const scalar fEo =
                        ((e - scalar(1.0) >= 0 ? scalar(1) : scalar(0)) *
                             (e - scalar(5.0) < 0 ? scalar(1) : scalar(0)) *
                             std::exp(scalar(-0.933) * e + scalar(0.179)) +
                         (e - scalar(5.0) >= 0 ? scalar(1) : scalar(0)) *
                             (e - scalar(33.0) < 0 ? scalar(1) : scalar(0)) * (scalar(0.00599) * e - scalar(0.0187))) +
                        (e - scalar(33.0) >= 0 ? scalar(1) : scalar(0)) * scalar(0.179);
                    if (type == 1) {
                        const scalar yT = yy / (c2 * dd(kk, b));
                        coeff = fEo * maxS(scalar(0), (scalar(1.0) - yT) / (c1 * yy * powS(yT, c3 - scalar(1.0))));
                    } else {
                        coeff = fEo * scalar(0.5) * dd(kk, b) * (scalar(1) / sqrS(yy) - scalar(1) / sqrS(c1 - yy));
                    }
                }
                o(kk, b) = ((coeff * rc(kk, b)) * dot(t, t)) * nn;
            });
        if (reacting_ || of13_) zeroGradWallValues(Fi);
    }
    // F = alpha_d Fi, then the wall damping of a wallDamped lift.
    const VP fi = rd(Fi);
    const VW of = wr(F);
    cellsAndFaces(ctx, VELA_LAMBDA(label kk, bool b) { of(kk, b) = fiOnly ? fi(kk, b) : ad(kk, b) * fi(kk, b); });
    if (!fiOnly && model == 3 && m.type == 4 && m.damping != 0) {
        ensureWallDistance();
        fv::volScalarField d = calculated(ctx, "d");
        phaseDiameter(disp, d);
        const SP dd = rd(d);
        const SP y = rd(*yWall_);
        const scalar Cd = m.c4, y0 = m.zeroWallDist;
        const int damping = m.damping;
        const scalar pi = scalar(3.14159265358979323846);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label kk, bool b) {
                const scalar r = minS(maxS(y(kk, b) - y0, scalar(0)) / (Cd * dd(kk, b)), scalar(1));
                scalar l;
                if (damping == 1)
                    l = r;
                else if (damping == 2)
                    l = scalar(0.5) * (scalar(1) - std::cos(pi * r));
                else
                    l = std::sin(pi / scalar(2) * r);
                of(kk, b) = l * of(kk, b);
            });
        // zeroInNearWallCells: the damping is zero in the cells of the walls.
        if (m.zeroNearWall) {
            // OpenFOAM zeroes only the internal values: a processor patch
            // keeps the neighbour's undamped value (wallDampingModel::damping),
            // which fvc::flux takes on processor faces (see of13Forces).
            unzeroedProcGhosts_.clear();
            if (ctx.nProcessorGhosts() > 0) {
                ctx.fillGhosts(F.internal().data());
                const std::vector<Vec3> all = F.internal().toHost();
                const auto first = all.begin() + ctx.nCells() + ctx.processorGhostOffset();
                unzeroedProcGhosts_.assign(first, first + ctx.nProcessorGhosts());
            }
            const label ni = ctx.nInternalFaces();
            if (!wallBoundaryFaces_) {
                std::vector<label> faces;
                // The fv patches (decomposed runs number processor faces
                // as internal ones, so the poly mesh's starts are off).
                for (const Patch& pt : ctx.patches())
                    if (isWallPatchType(pt.type))
                        for (label f = pt.start; f < pt.start + pt.size; ++f) faces.push_back(f - ni);
                wallBoundaryFaces_ = std::make_unique<Array<label>>(faces);
            }
            const label nw = static_cast<label>(wallBoundaryFaces_->size());
            const fv::FvView v = ctx.view();
            const label* wf = wallBoundaryFaces_->data();
            Vec3* fc = F.internal().data();
            parallel_for(nw, VELA_LAMBDA(label q) { fc[v.m.owner[ni + wf[q]]] = Vec3{}; });
        }
    }
}

void TwoPhaseEulerSolver::turbulentDispersion(fv::volScalarField& D, int only) const {
    // BlendedInterfacialModel::D: x += D_(1 in 2) (1 - f1) + D_(2 in 1) f2
    // (reactingEulerFoam: D_(1 in 2) f1), then zero where phase 1's flux is
    // fixed (reacting: the first phase of the turbulentDispersion table).
    const fv::FvContext& ctx = *ctx_;
    const label nb = ctx.nBoundaryFaces();
    {
        const SW o = wr(D);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    if (!hasTurbulentDispersion()) return;
    fv::volScalarField f1 = calculated(ctx, "f1");
    fv::volScalarField f2 = calculated(ctx, "f2");
    blending(5, f1, f2);
    const SP bf1 = rd(f1);
    const SP bf2 = rd(f2);
    for (int k = 0; k < 2; ++k) {
        const ForceModel& m = turbDisp_[static_cast<std::size_t>(k)];
        if (!m.present || (only >= 0 && only != k)) continue;
        const Phase& pd = phases_[static_cast<std::size_t>(k)];
        const Phase& pc = phases_[static_cast<std::size_t>(1 - k)];
        const fv::volScalarField* kc = pc.turbulence ? pc.turbulence->findField("k") : nullptr;
        const fv::volScalarField* nutc = pc.turbulence ? pc.turbulence->findField("nut") : nullptr;
        if (m.type <= 1 && !kc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no k");
        if (m.type >= 2 && !nutc)
            throw std::runtime_error("turbulentDispersion: the continuous phase " + pc.name + " has no nut");
        const SP ad = rd(*pd.alpha);
        const SP ac = rd(*pc.alpha);
        const SP rc = rd(*pc.thermo->rhoField());
        const SP kk = kc ? rd(*kc) : rc;
        const SP nt = nutc ? rd(*nutc) : rc;
        fv::volScalarField cd = calculated(ctx, "CdRe");
        fv::volScalarField nuc = calculated(ctx, "nu");
        fv::volScalarField d = calculated(ctx, "d");
        if (m.type >= 2) {
            dispersedCdRe(k, cd);
            phaseNu(1 - k, nuc);
            phaseDiameter(k, d);
        }
        const SP cdre = rd(cd);
        const SP nu = rd(nuc);
        const SP dd = rd(d);
        const int type = m.type;
        const scalar c1 = m.c1, c2 = m.c2;
        const bool first = k == 0;
        const bool re = reacting_;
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
                // reactingEulerFoam weights the (1 in 2) model by f1.
                o(j, b) = o(j, b) + x * (first ? (re ? bf1(j, b) : scalar(1) - bf1(j, b)) : bf2(j, b));
            });
    }
    const scalar* fx = phases_[static_cast<std::size_t>(reacting_ ? forceFixedPhase_[2] : 0)].phiFixed.data();
    scalar* db = D.boundary().data();
    if (nb > 0)
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (fx[b] != 0) db[b] = 0;
            });
}

}  // namespace vela::solvers
