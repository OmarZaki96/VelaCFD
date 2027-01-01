// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Dynamic one-equation subgrid k model following OpenFOAM v1912
// dynamicKEqn. Ck and Ce are recomputed every time step from test-filtered
// resolved fields; every field operation runs in device kernels, with the
// filters as atomic-free cell gathers.
//
// Boundary values matter here because the simple filter interpolates to
// boundary faces. OpenFOAM's rule, reproduced per expression: a filter input
// built from U, grad(U) or nuEff carries those fields' boundary values; an
// input whose expression reuses a filtered temporary has extrapolated
// patches, which the filter evaluates to the adjacent cell value; the filter
// width's boundary value is LESdelta's SMALL.
#include <cmath>
#include <limits>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/les.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::readModelField;

namespace {

// OpenFOAM SMALL and VSMALL.
constexpr scalar kSmall = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
constexpr scalar kVSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);

VELA_HD inline scalar posPart(scalar x) { return scalar(0.5) * (std::abs(x) + x); }

}  // namespace

DynamicKEqn::DynamicKEqn(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "dynamicKEqn"),
      k_(readModelField(mc, "k", kData_)),
      simpleFilter_(mc.U.context(), "dynamicKEqn"),
      filter_(mc.U.context(), schemes_, props.coeffs, "dynamicKEqn") {
    hasK_ = true;
    mc.U.context().registry().add(k_);
    bound(k_, kMin_);
}

DynamicKEqn::Resolved DynamicKEqn::resolve(const fv::volTensorField& gradU, bool devD, bool boundKK) const {
    const fv::FvContext& ctx = U_.context();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Resolved r;
    r.D.cells.resize(nc);
    r.D.boundary.resize(nb);
    {
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        SymmTensor* di = r.D.cells.data();
        SymmTensor* db = r.D.boundary.data();
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = devD ? dev(symm(gi[c])) : symm(gi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { db[b] = devD ? dev(symm(gb[b])) : symm(gb[b]); });
    }
    // v1912's LESfilter evaluates the boundary conditions of the field it
    // filters (LESfilter::correctBoundaryConditions), so filter(U) updates
    // U's conditions here: at the start time too (validate), before the
    // first time step. Time-dependent conditions (turbulentInlet) see it.
    U_.correctBoundaryConditions();
    const Vec3* ui = U_.internal().data();
    const Vec3* ub = U_.boundary().data();
    r.DName = devD ? "dev(symm(grad(" + U_.name() + ")))" : "symm(grad(" + U_.name() + "))";
    r.fU = filter_(ui, ub, U_.name());
    // filter(magSqr(U))
    Array<scalar> m2(nc), m2b(nb);
    {
        scalar* mi = m2.data();
        scalar* mb = m2b.data();
        parallel_for(nc, VELA_LAMBDA(label c) { mi[c] = magSqr(ui[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { mb[b] = magSqr(ub[b]); });
    }
    const CellBoundary<scalar> fm2 = filter_(m2.data(), m2b.data(), "magSqr(" + U_.name() + ")");
    // KK on cells and boundary faces (the boundary from the filters'
    // boundary values).
    r.KK.cells.resize(nc);
    r.KK.boundary.resize(nb);
    {
        // KK = max(..., small): SMALL in v1912, DBL_EPSILON in OpenFOAM 13.
        const scalar kkMin = foundation_ && sizeof(scalar) == 8 ? std::numeric_limits<scalar>::epsilon() : kSmall;
        const scalar small = boundKK ? kkMin : -std::numeric_limits<scalar>::max();
        const scalar* f = fm2.cells.data();
        const scalar* fb = fm2.boundary.data();
        const Vec3* fu = r.fU.cells.data();
        const Vec3* fub = r.fU.boundary.data();
        scalar* kk = r.KK.cells.data();
        scalar* kkb = r.KK.boundary.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar v = scalar(0.5) * (f[c] - magSqr(fu[c]));
                kk[c] = v > small ? v : small;
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const scalar v = scalar(0.5) * (fb[b] - magSqr(fub[b]));
                kkb[b] = v > small ? v : small;
            });
    }
    r.fD = filter_(r.D, r.DName);
    return r;
}

Array<scalar> DynamicKEqn::Ck(const Resolved& r) const {
    const fv::FvContext& ctx = U_.context();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // LL = simpleFilter(dev(filter(sqr(U)) - sqr(filter(U))))
    Array<SymmTensor> uu(nc), uub(nb);
    {
        const Vec3* ui = U_.internal().data();
        const Vec3* ub = U_.boundary().data();
        SymmTensor* a = uu.data();
        SymmTensor* ab = uub.data();
        parallel_for(nc, VELA_LAMBDA(label c) { a[c] = sqr(ui[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = sqr(ub[b]); });
    }
    const Array<SymmTensor> fuu = filter_(uu.data(), uub.data(), "sqr(" + U_.name() + ")").cells;
    Array<SymmTensor> l(nc), m(nc);
    {
        const SymmTensor* f = fuu.data();
        const Vec3* fu = r.fU.cells.data();
        const SymmTensor* fd = r.fD.cells.data();
        const scalar* kk = r.KK.cells.data();
        const scalar* d = delta_.data();
        SymmTensor* li = l.data();
        SymmTensor* mi = m.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                li[c] = dev(f[c] - sqr(fu[c]));
                const scalar k = kk[c] > 0 ? kk[c] : scalar(0);
                mi[c] = ((scalar(-2) * d[c]) * std::sqrt(k)) * fd[c];
            });
    }
    // Boundary values: both arguments are extrapolated. (OpenFOAM's
    // expression for MM reuses the temporary filter(D), whose
    // extrapolatedCalculated patches the filter then evaluates, so the
    // boundary filter width SMALL never enters.)
    const Array<SymmTensor> lb = boundaryFromCells(ctx, l.data());
    const Array<SymmTensor> mb = boundaryFromCells(ctx, m.data());
    const Array<SymmTensor> LL = simpleFilter_(l.data(), lb.data());
    const Array<SymmTensor> MM = simpleFilter_(m.data(), mb.data());
    Array<scalar> num(nc), den(nc);
    {
        const SymmTensor* L = LL.data();
        const SymmTensor* M = MM.data();
        scalar* n = num.data();
        scalar* dd = den.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                n[c] = scalar(0.5) * ddot(L[c], M[c]);
                dd[c] = magSqr(M[c]);
            });
    }
    const Array<scalar> fn = simpleFilter_(num.data(), boundaryFromCells(ctx, num.data()).data());
    const Array<scalar> fdd = simpleFilter_(den.data(), boundaryFromCells(ctx, den.data()).data());
    Array<scalar> ck(nc);
    {
        const scalar* a = fn.data();
        const scalar* b = fdd.data();
        scalar* o = ck.data();
        const scalar vSmall = kVSmall;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = posPart(a[c] / (b[c] + vSmall)); });
    }
    return ck;
}

Array<scalar> DynamicKEqn::Ce(const Resolved& r) const {
    const fv::FvContext& ctx = U_.context();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // simpleFilter(nuEff (filter(magSqr(D)) - magSqr(filter(D))))
    //   / simpleFilter(pow(KK, 1.5)/(2 delta))
    Array<scalar> d2(nc), d2b(nb);
    {
        const SymmTensor* di = r.D.cells.data();
        const SymmTensor* db = r.D.boundary.data();
        scalar* a = d2.data();
        scalar* ab = d2b.data();
        parallel_for(nc, VELA_LAMBDA(label c) { a[c] = magSqr(di[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = magSqr(db[b]); });
    }
    const CellBoundary<scalar> fd2 = filter_(d2.data(), d2b.data(), "magSqr(" + r.DName + ")");
    Array<scalar> num(nc), numb(nb), den(nc), denb(nb);
    {
        const scalar* f2 = fd2.cells.data();
        const scalar* f2b = fd2.boundary.data();
        const SymmTensor* fd = r.fD.cells.data();
        const SymmTensor* fdb = r.fD.boundary.data();
        const scalar* kk = r.KK.cells.data();
        const scalar* kkb = r.KK.boundary.data();
        const scalar* d = delta_.data();
        const scalar* ne = nuEff_.internal().data();
        const scalar* neb = nuEff_.boundary().data();
        scalar* n = num.data();
        scalar* nbv = numb.data();
        scalar* dd = den.data();
        scalar* ddb = denb.data();
        // LESdelta's boundary value: SMALL in v1912, small (DBL_EPSILON) in
        // OpenFOAM 13.
        const scalar dB = foundation_ && sizeof(scalar) == 8 ? std::numeric_limits<scalar>::epsilon() : kSmall;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                n[c] = ne[c] * (f2[c] - magSqr(fd[c]));
                dd[c] = std::pow(kk[c], scalar(1.5)) / (scalar(2) * d[c]);
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                nbv[b] = neb[b] * (f2b[b] - magSqr(fdb[b]));
                ddb[b] = std::pow(kkb[b], scalar(1.5)) / (scalar(2) * dB);
            });
    }
    const Array<scalar> fn = simpleFilter_(num.data(), numb.data());
    const Array<scalar> fdd = simpleFilter_(den.data(), denb.data());
    Array<scalar> ce(nc);
    {
        const scalar* a = fn.data();
        const scalar* b = fdd.data();
        scalar* o = ce.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = posPart(a[c] / b[c]); });
    }
    return ce;
}

void DynamicKEqn::deriveEpsilon(scalar* k, scalar* epsilon) {
    // v2412 and v2606: LESModel::epsilon() with the constant Ce.
    if (io::esiSince(2112)) return LESEddyViscosity::deriveEpsilon(k, epsilon);
    if (svc_.rho()) updateNuEff();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Array<scalar> ce = Ce(resolve(gradU, true, true));
    const scalar* c = ce.data();
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label i) {
            k[i] = ki[i];
            epsilon[i] = c[i] * ki[i] * std::sqrt(ki[i]) / d[i];
        });
}

void DynamicKEqn::correctNut(const Resolved& r) {
    const Array<scalar> ck = Ck(r);
    const scalar* c = ck.data();
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    scalar* ni = nut_.internal().data();
    parallel_for(k_.internal().size(), VELA_LAMBDA(label i) { ni[i] = (c[i] * std::sqrt(ki[i])) * d[i]; });
    finishNut(k_);
}

void DynamicKEqn::correctNut() {
    // v1912 evaluates KK (whose filter(U) updates U's conditions) before
    // symm(grad(U)) here.
    U_.correctBoundaryConditions();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    // OpenFOAM 13 bounds KK here too (its KK() helper); v1912's correctNut
    // takes the unbounded KK.
    correctNut(resolve(gradU, false, foundation_));
}

void DynamicKEqn::correct(bool finalIter) {
    correctDelta();
    // Ce takes nut + mu/rho as they are now: the viscosity changed with the
    // temperature and pressure since nut was last set.
    if (svc_.rho()) updateNuEff();
    const label nc = k_.context().nCells();
    // div(phi) or, compressible, div(phi/interpolate(rho)).
    const auto divU = this->divU();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Resolved r = resolve(gradU, true, true);
    const Array<scalar> ce = Ce(r);
    Array<scalar> G(nc), sp(nc), susp(nc);
    {
        const Tensor* gu = gradU.internal().data();
        const SymmTensor* D = r.D.cells.data();
        const scalar* ni = nut_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* dU = divU.internal().data();
        const scalar* d = delta_.data();
        const scalar* cep = ce.data();
        // Compressible: alpha*rho*G, (2/3)*alpha*rho*divU and Ce*alpha*rho*sqrt(k)/delta.
        const scalar* rho = svc_.rho() ? svc_.rho()->internal().data() : nullptr;
        scalar* g = G.data();
        scalar* spp = sp.data();
        scalar* sus = susp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                g[c] = (scalar(2) * ni[c]) * ddot(gu[c], D[c]);
                if (rho) {
                    g[c] = rho[c] * g[c];
                    sus[c] = ((scalar(2) / scalar(3)) * rho[c]) * dU[c];
                    spp[c] = (cep[c] * rho[c]) * std::sqrt(ki[c]) / d[c];
                } else {
                    sus[c] = (scalar(2) / scalar(3)) * dU[c];
                    spp[c] = cep[c] * std::sqrt(ki[c]) / d[c];
                }
            });
    }
    const auto Dk = diffusivity("DkEff", 1);
    fv::fvScalarMatrix eqn = transportMatrix(k_, Dk);
    eqn += fv::fvm::SuSp(susp, k_);
    eqn += fv::fvm::Sp(sp, k_);
    eqn.addSource(G, 1);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(k_, kMin_);
    correctNut(r);
}

std::vector<io::FieldData> DynamicKEqn::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_)};
}

}  // namespace vela::models
