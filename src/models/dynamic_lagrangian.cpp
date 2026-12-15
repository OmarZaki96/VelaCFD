// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lagrangian-averaged dynamic Smagorinsky model following OpenFOAM v1912
// dynamicLagrangian. The Germano identity terms L and M come from the test
// filter (simple filter, device cell gathers); flm and fmm are transported
// by implicit convection-relaxation equations.
//
// Filter inputs and their boundary values follow OpenFOAM: sqr(U) and
// |S| S carry the boundary values of U and grad(U); filter(U) is
// extrapolated, so grad(filter(U)) sees the adjacent cell value on boundary
// faces.
#include <cmath>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/les.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::readModelField;

namespace {

// OpenFOAM VSMALL (fmm's lower bound).
constexpr scalar kVSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);

VELA_HD inline scalar magS(const SymmTensor& s) { return std::sqrt(magSqr(s)); }

}  // namespace

DynamicLagrangian::DynamicLagrangian(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "dynamicLagrangian"),
      flm_(readModelField(mc, "flm", flmData_)),
      fmm_(readModelField(mc, "fmm", fmmData_)),
      k_(mc.U.context(), "k", scalar(0), "calculated"),
      filter_(mc.U.context(), schemes_, props.coeffs, "dynamicLagrangian") {
    mc.U.context().registry().add(flm_);
    mc.U.context().registry().add(fmm_);
    theta_ = coeff(props.coeffs, "theta", theta_);
}

void DynamicLagrangian::correctNut(const fv::volTensorField& gradU) {
    const Tensor* g = gradU.internal().data();
    const scalar* fl = flm_.internal().data();
    const scalar* fm = fmm_.internal().data();
    const scalar* d = delta_.data();
    const scalar Ce = Ce_;
    scalar* ni = nut_.internal().data();
    scalar* ki = k_.internal().data();
    parallel_for(
        nut_.internal().size(), VELA_LAMBDA(label c) {
            const SymmTensor S = dev(symm(g[c]));
            const scalar d2 = d[c] * d[c];
            ni[c] = ((fl[c] / fm[c]) * d2) * magS(S);
            ki[c] =
                ((std::pow(scalar(2) * fl[c] / fm[c], scalar(2) / scalar(3)) * std::pow(Ce, scalar(-2) / scalar(3))) *
                 d2) *
                magSqr(S);
        });
    finishNut(k_);
}

void DynamicLagrangian::correctNut() { correctNut(fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"))); }

void DynamicLagrangian::solveAveraged(fv::volScalarField& psi, const Array<scalar>& invT, const Array<scalar>& src,
                                      bool finalIter) {
    const label nc = psi.context().nCells();
    const std::string n = psi.name();
    const fv::DivScheme ds = schemes_.div("div(" + phi_.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    fv::fvScalarMatrix eqn = fv::fvm::div(phi_, psi, ds, gs);
    if (svc_.transient()) {
        if (svc_.rho())
            svc_.addRhoDdt(eqn, psi);  // fvm::ddt(rho, psi)
        else
            eqn += fv::fvm::ddt(psi, static_cast<scalar>(svc_.deltaT()), schemes_.ddt("ddt(" + n + ")"),
                                static_cast<scalar>(svc_.deltaT0()));
    }
    Array<scalar> s(nc);
    {
        const scalar* t = invT.data();
        const scalar* q = src.data();
        scalar* o = s.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = t[c] * q[c]; });
    }
    eqn.addSource(s, 1);
    eqn += fv::fvm::Sp(invT, psi);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
}

void DynamicLagrangian::correct(bool finalIter) {
    correctDelta();
    const fv::FvContext& ctx = U_.context();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Vec3* ui = U_.internal().data();
    const Vec3* ub = U_.boundary().data();

    // filter(U), with extrapolated boundary values, and dev(symm(grad)) of it.
    fv::volVectorField Uf(ctx, "Uf", fv::volVectorField::Unset{}, "calculated");
    {
        CellBoundary<Vec3> f = filter_(ui, ub, U_.name());
        Uf.setInternal(f.cells);  // nCells values: keep the ghost slots
        Uf.boundary() = std::move(f.boundary);
        if (ctx.nGhosts() > 0) Uf.updateGhosts();
    }
    const auto gradUf = fv::fvc::grad(Uf, schemes_.grad("grad(" + Uf.name() + ")"));

    // filter(sqr(U)) and filter(|S| S), S = dev(symm(grad U)).
    Array<SymmTensor> uu(nc), uub(nb), ss(nc), ssb(nb);
    {
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        SymmTensor* a = uu.data();
        SymmTensor* ab = uub.data();
        SymmTensor* s = ss.data();
        SymmTensor* sb = ssb.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = sqr(ui[c]);
                const SymmTensor S = dev(symm(gi[c]));
                s[c] = magS(S) * S;
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                ab[b] = sqr(ub[b]);
                const SymmTensor S = dev(symm(gb[b]));
                sb[b] = magS(S) * S;
            });
    }
    const Array<SymmTensor> fuu = filter_(uu.data(), uub.data(), "sqr(" + U_.name() + ")").cells;
    const Array<SymmTensor> fss = filter_(ss.data(), ssb.data(), "(mag(S)*S)").cells;

    // invT, L && M and M && M (cells).
    Array<scalar> invT(nc), LM(nc), MM(nc);
    {
        const SymmTensor* f = fuu.data();
        const SymmTensor* fs = fss.data();
        const Vec3* uf = Uf.internal().data();
        const Tensor* gf = gradUf.internal().data();
        const scalar* fl = flm_.internal().data();
        const scalar* fm = fmm_.internal().data();
        const scalar* d = delta_.data();
        const scalar theta = theta_;
        // Compressible: invT = alpha*rho*(1/(theta delta))*pow(flm fmm, 1/8).
        const scalar* rho = svc_.rho() ? svc_.rho()->internal().data() : nullptr;
        scalar* it = invT.data();
        scalar* lm = LM.data();
        scalar* mm = MM.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const SymmTensor L = dev(f[c] - sqr(uf[c]));
                const SymmTensor Sf = dev(symm(gf[c]));
                const SymmTensor M = (scalar(2) * (d[c] * d[c])) * (fs[c] - (scalar(4) * magS(Sf)) * Sf);
                const scalar r = scalar(1) / (theta * d[c]);
                it[c] = (rho ? rho[c] * r : r) * std::pow(fl[c] * fm[c], scalar(1) / scalar(8));
                lm[c] = ddot(L, M);
                mm[c] = ddot(M, M);
            });
    }
    solveAveraged(flm_, invT, LM, finalIter);
    bound(flm_, 0);
    solveAveraged(fmm_, invT, MM, finalIter);
    bound(fmm_, kVSmall);
    correctNut(gradU);
}

std::vector<io::FieldData> DynamicLagrangian::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(flm_, flmData_),
            solvers::toFieldData(fmm_, fmmData_)};
}

}  // namespace vela::models
