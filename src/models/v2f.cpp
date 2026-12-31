// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Durbin's v2-f model (Lien & Kalitzin 2001 form), matching OpenFOAM v1912
// v2f: k, epsilon, the wall-normal stress v2 and the elliptic relaxation
// function f, nut = min(CmuKEps k^2/epsilon, Cmu v2 Ts), with the
// epsilonWallFunction, v2WallFunction and fWallFunction wall conditions.
// All field work runs in device kernels.
#include <cmath>
#include <limits>
#include <type_traits>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;
using detail::readModelField;

namespace {

constexpr scalar kN = 6;  // N = 6 so that f = 0 at walls
constexpr scalar kRootVSmallV2f = std::is_same<scalar, float>::value ? scalar(1e-18) : scalar(1e-150);

// Time scale Ts = max(k/epsilon, 6 sqrt(nu/epsilon)).
VELA_HD inline scalar v2fTs(scalar k, scalar epsilon, scalar nu) {
    return maxS(k / epsilon, scalar(6) * std::sqrt(maxS(nu, scalar(0)) / epsilon));
}

// 2 |dev(symm(g))|^2
VELA_HD inline scalar v2fS2(const Tensor& g) { return 2 * magSqr(detail::dev(detail::symm(g))); }

}  // namespace

V2f::V2f(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "v2f"), v2_(readModelField(mc, "v2", v2Data_)), f_(readModelField(mc, "f", fData_)) {
    mc.U.context().registry().add(v2_);
    mc.U.context().registry().add(f_);
    Cmu_ = coeff(coeffs, "Cmu", 0.22);
    CmuKEps_ = coeff(coeffs, "CmuKEps", CmuKEps_);
    C1_ = coeff(coeffs, "C1", 1.4);
    C2_ = coeff(coeffs, "C2", 0.3);
    CL_ = coeff(coeffs, "CL", CL_);
    Ceta_ = coeff(coeffs, "Ceta", Ceta_);
    Ceps2_ = coeff(coeffs, "Ceps2", Ceps2_);
    Ceps3_ = coeff(coeffs, "Ceps3", Ceps3_);
    sigmak_ = coeff(coeffs, "sigmaK", 1.0);
    sigmaEps_ = coeff(coeffs, "sigmaEps", 1.3);

    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& vt = v2Data_.patches[i].type;
        const std::string& ft = fData_.patches[i].type;
        if (vt == "v2WallFunction") {
            const io::Dictionary& d = v2Data_.patches[i].dict;
            v2Walls_.push_back({static_cast<label>(i), coeff(d, "Cv2", 0.193), coeff(d, "Bv2", -0.94)});
        } else if (vt.find("WallFunction") != std::string::npos) {
            throw std::runtime_error("v2f: v2 boundary condition " + vt + " is not implemented");
        }
        if (ft == "fWallFunction") {
            fWalls_.push_back(static_cast<label>(i));
        } else if (ft.find("WallFunction") != std::string::npos) {
            throw std::runtime_error("v2f: f boundary condition " + ft + " is not implemented");
        }
        if ((vt == "v2WallFunction" || ft == "fWallFunction") && !isWallPatchType(patches[i].type)) {
            throw std::runtime_error("v2f: wall function on patch " + patches[i].name + ", which is not of type wall");
        }
    }
    // OpenFOAM 13/14: v2Min is small, which there is the machine epsilon
    // (ESI SMALL is 1e-15).
    if (foundation_ && sizeof(scalar) == 8) v2Min_ = std::numeric_limits<scalar>::epsilon();
    bound(v2_, v2Min_);
    bound(f_, 0);
}

void V2f::validate() { correctNutV2f(); }

void V2f::storeOldTimes() {
    KEpsilon::storeOldTimes();
    v2_.storeOldTime();
}

void V2f::boundEpsilonV2f13() {
    const scalar Cmu = Cmu_;
    Cmu_ = CmuKEps_;
    boundEpsilon13();
    Cmu_ = Cmu;
}

void V2f::correctNutV2f() {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, CmuKEps = CmuKEps_, nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    const scalar* vi = v2_.internal().data();
    const scalar* vb = v2_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    // OpenFOAM 13/14: nut = min(boundEpsilon()/epsilon, Cmu v2 Ts()), whose
    // second argument is evaluated first (GCC, right to left): Ts takes the
    // epsilon before the bound, the first term the bounded one. Cmu v2 Ts
    // goes to nut first, then the bound, then the min.
    const bool f13 = foundation_;
    if (f13) {
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * vi[c] * v2fTs(ki[c], ei[c], vc ? vc[c] : nu0); });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                nb[b] = v.boundaryActive[b] != 0 ? Cmu * vb[b] * v2fTs(kb[b], eb[b], vf ? vf[b] : nu0) : scalar(0);
            });
        boundEpsilonV2f13();
    }
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar b2 = f13 ? ni[c] : Cmu * vi[c] * v2fTs(ki[c], ei[c], vc ? vc[c] : nu0);
            ni[c] = minS(CmuKEps * (ki[c] * ki[c]) / ei[c], b2);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                return;
            }
            const scalar b2 = f13 ? nb[b] : Cmu * vb[b] * v2fTs(kb[b], eb[b], vf ? vf[b] : nu0);
            nb[b] = minS(CmuKEps * (kb[b] * kb[b]) / eb[b], b2);
        });
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void V2f::v2WallFunction() {
    const FvMeshView m = k_.context().mesh().view();
    const scalar nu0 = nu_, kappa = wf_.kappa, ypl = wf_.yPlusLam();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const scalar* ki = k_.internal().data();
    scalar* vb = v2_.boundary().data();
    for (const V2Wall& w : v2Walls_) {
        const Patch& p = k_.context().patches()[w.patch];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        const scalar Cv2 = w.Cv2, Bv2 = w.Bv2;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar uTau = Cmu25 * std::sqrt(ki[m.owner[start + i]]);
                const scalar yPlus = uTau * y[b] / (vf ? vf[b] : nu0);
                scalar v2 = 0;
                if (ypl < yPlus) {
                    v2 = Cv2 / kappa * std::log(yPlus) + Bv2;
                } else {
                    const scalar y2 = yPlus * yPlus;
                    v2 = Cv2 * (y2 * y2);
                }
                vb[b] = v2 * (uTau * uTau);
            });
        fixPatchValues(v2_, w.patch);
    }
}

void V2f::fWallFunction() {
    const FvMeshView m = k_.context().mesh().view();
    const scalar nu0 = nu_, ypl = wf_.yPlusLam();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* v2i = v2_.internal().data();
    scalar* fb = f_.boundary().data();
    for (label pi : fWalls_) {
        const Patch& p = k_.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const label c = m.owner[start + i];
                const scalar uTau = Cmu25 * std::sqrt(ki[c]);
                const scalar yPlus = uTau * y[b] / (vf ? vf[b] : nu0);
                scalar f = 0;
                if (ypl < yPlus) {
                    f = kN * v2i[c] * ei[c] / (ki[c] * ki[c] + kRootVSmallV2f);
                    f /= uTau * uTau + kRootVSmallV2f;
                }
                fb[b] = f;
            });
        fixPatchValues(f_, pi);
    }
}

void V2f::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();

    const auto divU = this->divU();
    // G, Ts, L2, alpha and Ceps1 from the fields before the wall functions.
    Array<scalar> G(nc), Ts(nc), L2(nc), alpha(nc), Ceps1(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* ei = epsilon_.internal().data();
        const scalar* vi = v2_.internal().data();
        const scalar C1 = C1_, CL = CL_, Ceta = Ceta_;
        scalar* g = G.data();
        scalar* ts = Ts.data();
        scalar* l2 = L2.data();
        scalar* al = alpha.data();
        scalar* ce = Ceps1.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar k = ki[c], e = ei[c];
                g[c] = ni[c] * v2fS2(gu[c]);
                const scalar t = v2fTs(k, e, nu);
                ts[c] = t;
                const scalar nuP = maxS(nu, scalar(0));
                const scalar Ls =
                    CL * maxS(std::pow(k, scalar(1.5)) / e, Ceta * std::sqrt(std::sqrt(nuP * nuP * nuP / e)));
                l2[c] = Ls * Ls;
                al[c] = scalar(1) / t * ((C1 - kN) * vi[c] - scalar(2) / scalar(3) * k * (C1 - scalar(1)));
                ce[c] = scalar(1.4) * (scalar(1) + scalar(0.05) * minS(std::sqrt(k / vi[c]), scalar(100)));
            });
    }
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);

    const scalar* dU = divU.internal().data();
    const scalar* ki = k_.internal().data();
    const scalar* g = G.data();
    const scalar* ts = Ts.data();
    const scalar* l2 = L2.data();
    const scalar* al = alpha.data();
    const scalar* ce = Ceps1.data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Dissipation equation.
    {
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        const scalar Ceps2 = Ceps2_, Ceps3 = Ceps3_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = ce[c] * g[c] / ts[c];
                susv[c] = ((scalar(2) / scalar(3)) * ce[c] + Ceps3) * dU[c];
                spp[c] = Ceps2 / ts[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        if (wall_.nMaskedCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        // OpenFOAM 13/14 replace bound(epsilon, epsilonMin) by boundEpsilon.
        if (foundation_)
            boundEpsilonV2f13();
        else
            bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar* ei = epsilon_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = ei[c] / ki[c];
                sup[c] = g[c];  // G stays kinematic for the f and v2 equations
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    // Elliptic relaxation function: -laplacian(f) = -f/L2 - (alpha - C2 G)/(L2 k).
    {
        fWallFunction();
        const std::string n = f_.name();
        fv::fvScalarMatrix eqn = -fv::fvm::laplacian(scalar(1), f_, schemes_.laplacian("laplacian(" + n + ")"),
                                                     schemes_.grad("grad(" + n + ")"));
        const scalar C2 = C2_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                spp[c] = scalar(1) / l2[c];
                sup[c] = -(scalar(1) / l2[c] / ki[c] * (al[c] - C2 * g[c]));
            });
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(f_, 0);
    }

    // Wall-normal stress equation.
    {
        v2WallFunction();
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(v2_, D);
        const scalar C2 = C2_;
        const scalar* ei = epsilon_.internal().data();
        const scalar* fi = f_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = minS(ki[c] * fi[c], C2 * g[c] - al[c]);
                spp[c] = kN * ei[c] / ki[c];
            });
        rhoScale(su);
        rhoScale(sp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(v2_, v2Min_);
    }

    correctNutV2f();
}

std::vector<io::FieldData> V2f::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_),
            solvers::toFieldData(epsilon_, epsData_), solvers::toFieldData(v2_, v2Data_),
            solvers::toFieldData(f_, fData_)};
}

}  // namespace vela::models
