// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-epsilon-phit-f (Laurence, Uribe & Utyuzhnikov 2004), matching OpenFOAM
// v1912 kEpsilonPhitF: k, epsilon, the normalised wall-normal velocity scale
// phit = v2/k and the elliptic relaxation function f, with the time scale T
// stored between iterations and nut = Cmu phit k T. All field work runs in
// device kernels.
#include <cmath>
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

constexpr scalar kSmallPhit = std::is_same<scalar, float>::value ? scalar(1e-6) : scalar(1e-15);  // SMALL

// 2 (dev(symm(g)) && symm(g))
VELA_HD inline scalar twoDevSddotS(const Tensor& g) {
    const Tensor S = detail::symm(g);
    return scalar(2) * detail::ddot(detail::dev(S), S);
}

}  // namespace

KEpsilonPhitF::KEpsilonPhitF(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "kEpsilonPhitF"),
      phit_(readModelField(mc, "phit", phitData_)),
      f_(readModelField(mc, "f", fData_)),
      T_(mc.U.context(), "T", scalar(0), "calculated") {
    mc.U.context().registry().add(phit_);
    mc.U.context().registry().add(f_);
    includeNu_ = coeffs.getOrDefault<bool>("includeNu", true);
    Cmu_ = coeff(coeffs, "Cmu", 0.22);
    Ceps1a_ = coeff(coeffs, "Ceps1a", Ceps1a_);
    Ceps1b_ = coeff(coeffs, "Ceps1b", Ceps1b_);
    Ceps1c_ = coeff(coeffs, "Ceps1c", Ceps1c_);
    Ceps2_ = coeff(coeffs, "Ceps2", Ceps2_);
    Cf1_ = coeff(coeffs, "Cf1", Cf1_);
    Cf2_ = coeff(coeffs, "Cf2", Cf2_);
    CL_ = coeff(coeffs, "CL", CL_);
    Ceta_ = coeff(coeffs, "Ceta", Ceta_);
    CT_ = coeff(coeffs, "CT", CT_);
    sigmak_ = coeff(coeffs, "sigmaK", 1.0);
    sigmaEps_ = coeff(coeffs, "sigmaEps", 1.3);
    sigmaPhit_ = coeff(coeffs, "sigmaPhit", sigmaPhit_);
    if (std::abs(sigmak_) < kSmallPhit || std::abs(sigmaEps_) < kSmallPhit || std::abs(sigmaPhit_) < kSmallPhit) {
        throw std::runtime_error("kEpsilonPhitF: sigmaK, sigmaEps and sigmaPhit must be non-zero");
    }

    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& pt = phitData_.patches[i].type;
        const std::string& ft = fData_.patches[i].type;
        if (pt.find("WallFunction") != std::string::npos) {
            throw std::runtime_error("kEpsilonPhitF: phit boundary condition " + pt + " is not implemented");
        }
        if (ft == "fWallFunction") {
            // (LUU p. 176) f = 0 on these walls.
            fWalls_.push_back(static_cast<label>(i));
        } else if (ft.find("WallFunction") != std::string::npos) {
            throw std::runtime_error("kEpsilonPhitF: f boundary condition " + ft + " is not implemented");
        }
    }
    bound(phit_, kSmallPhit);
    bound(f_, kSmallPhit);
}

void KEpsilonPhitF::validate() { correctNutPhitF(); }

void KEpsilonPhitF::storeOldTimes() {
    KEpsilon::storeOldTimes();
    phit_.storeOldTime();
}

void KEpsilonPhitF::correctNutPhitF() {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_;
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* pi = phit_.internal().data();
    const scalar* pb = phit_.boundary().data();
    const scalar* ti = T_.internal().data();
    const scalar* tb = T_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * pi[c] * ki[c] * ti[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? Cmu * pb[b] * kb[b] * tb[b] : scalar(0); });
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void KEpsilonPhitF::updateT() {
    const fv::FvView v = k_.context().view();
    const scalar CT = CT_, nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ti = T_.internal().data();
    scalar* tb = T_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            ti[c] = maxS(ki[c] / ei[c], CT * std::sqrt(maxS(vc ? vc[c] : nu0, scalar(0)) / ei[c]));
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            tb[b] = v.boundaryActive[b] != 0
                        ? maxS(kb[b] / eb[b], CT * std::sqrt(maxS(vf ? vf[b] : nu0, scalar(0)) / eb[b]))
                        : scalar(0);
        });
    for (label i = 0; i < T_.nPatches(); ++i) fixPatchValues(T_, i);
    bound(T_, kSmallPhit);
}

void KEpsilonPhitF::fWallFunction() {
    const FvMeshView m = k_.context().mesh().view();
    scalar* fb = f_.boundary().data();
    for (label pi : fWalls_) {
        const Patch& p = k_.context().patches()[pi];
        const label bstart = p.start - m.nInternalFaces;
        parallel_for(p.size, VELA_LAMBDA(label i) { fb[bstart + i] = 0; });
        fixPatchValues(f_, pi);
    }
}

void KEpsilonPhitF::correct(bool finalIter) {
    const fv::FvContext& ctx = k_.context();
    const fv::FvView v = ctx.view();
    const label nc = v.m.nCells;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();

    const auto divU = this->divU();
    Array<scalar> G(nc), L2(nc), Ceps1(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = ni[c] * twoDevSddotS(gu[c]); });
    }
    updateT();
    {
        const scalar CL = CL_, Ceta = Ceta_, a = Ceps1a_, b = Ceps1b_, cc = Ceps1c_, L2Min = kSmallPhit;
        const scalar* ki = k_.internal().data();
        const scalar* ei = epsilon_.internal().data();
        const scalar* pi = phit_.internal().data();
        scalar* l2 = L2.data();
        scalar* ce = Ceps1.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nuP = maxS(vc ? vc[c] : nu0, scalar(0));
                const scalar Ls = CL * maxS(std::pow(ki[c], scalar(1.5)) / ei[c],
                                            Ceta * std::sqrt(std::sqrt(nuP * nuP * nuP / ei[c])));
                l2[c] = Ls * Ls + L2Min;
                ce[c] = a * (b + cc * std::sqrt(scalar(1) / pi[c]));
            });
    }
    epsilonWallFunction(G);

    const scalar* dU = divU.internal().data();
    const scalar* ki = k_.internal().data();
    const scalar* g = G.data();
    const scalar* ti = T_.internal().data();
    const scalar* l2 = L2.data();
    const scalar* ce = Ceps1.data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Dissipation equation (LUU Eq. 4).
    {
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        const scalar Ceps2 = Ceps2_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = ce[c] * g[c] / ti[c];
                susv[c] = (scalar(2) / scalar(3) * ce[c]) * dU[c];
                spp[c] = Ceps2 / ti[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn += fv::fvm::SuSp(susp, epsilon_);
        eqn += fv::fvm::Sp(sp, epsilon_);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        if (wall_.nWallCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation (LUU Eq. 3).
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = scalar(1) / ti[c];
                sup[c] = g[c];  // G stays kinematic for the f and phit equations
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn += fv::fvm::SuSp(susp, k_);
        eqn += fv::fvm::Sp(sp, k_);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    // grad(phit) & grad(k), with phit from the previous iteration.
    Array<scalar> gpk(nc);
    {
        const auto gp = fv::fvc::grad(phit_, schemes_.grad("grad(" + phit_.name() + ")"));
        const auto gk = fv::fvc::grad(k_, schemes_.grad("grad(" + k_.name() + ")"));
        const Vec3* a = gp.internal().data();
        const Vec3* b = gk.internal().data();
        scalar* o = gpk.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = dot(a[c], b[c]); });
    }
    const scalar* gp = gpk.data();
    const scalar* pi = phit_.internal().data();

    // Elliptic relaxation function (LUU Eq. 18).
    {
        fWallFunction();
        const std::string n = f_.name();
        const auto lapPhit = fv::fvc::laplacian(scalar(1), phit_, schemes_.laplacian("laplacian(" + phit_.name() + ")"),
                                                schemes_.grad("grad(" + phit_.name() + ")"));
        const scalar* lp = lapPhit.internal().data();
        fv::fvScalarMatrix eqn = -fv::fvm::laplacian(scalar(1), f_, schemes_.laplacian("laplacian(" + n + ")"),
                                                     schemes_.grad("grad(" + n + ")"));
        const scalar Cf1 = Cf1_, Cf2 = Cf2_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar r = (Cf1 - scalar(1)) * (pi[c] - scalar(2) / scalar(3)) / ti[c] - (Cf2 * g[c]) / ki[c] +
                                 (Cf2 * (scalar(2) / scalar(3))) * dU[c] - (scalar(2) * nu * gp[c]) / ki[c] -
                                 nu * lp[c];
                spp[c] = scalar(1) / l2[c];
                sup[c] = -(r / l2[c]);
            });
        eqn += fv::fvm::Sp(sp, f_);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(f_, kSmallPhit);
    }

    // Normalised wall-normal velocity scale (LUU Eq. 17).
    {
        const auto D = includeNu_ ? diffusivity("DphitEff", sigmaPhit_) : scaledDiffusivityNoNu();
        fv::fvScalarMatrix eqn = transportMatrix(phit_, D);
        const scalar sigmaPhit = sigmaPhit_;
        const scalar* fi = f_.internal().data();
        const scalar* ni = nut_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = fi[c];
                susv[c] = g[c] / ki[c] - (scalar(2) / scalar(3)) * dU[c] -
                          (scalar(2) * ni[c] * gp[c]) / (ki[c] * sigmaPhit * pi[c]);
            });
        rhoScale(su);
        rhoScale(susp);
        eqn += fv::fvm::SuSp(susp, phit_);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(phit_, kSmallPhit);
    }

    correctNutPhitF();
}

fv::volScalarField KEpsilonPhitF::scaledDiffusivityNoNu() const {
    fv::volScalarField D(k_.context(), "DphitEff", scalar(0), "calculated");
    const scalar s = scalar(1) / sigmaPhit_;
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { di[c] = ni[c] * s; });
    parallel_for(nut_.boundary().size(), VELA_LAMBDA(label b) { db[b] = nb[b] * s; });
    return D;
}

std::vector<io::FieldData> KEpsilonPhitF::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_),
            solvers::toFieldData(epsilon_, epsData_), solvers::toFieldData(phit_, phitData_),
            solvers::toFieldData(f_, fData_)};
}

}  // namespace vela::models
