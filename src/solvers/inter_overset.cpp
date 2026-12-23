// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The overset parts of the interFoam family (overInterDyMFoam,
// overInterPhaseChangeDyMFoam, overCompressibleInterDyMFoam): the stencil
// update after the motion, the cell and face masks, and the masked Courant
// numbers.
#include <algorithm>
#include <ostream>
#include <string>
#include <vector>

#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }

// dev2(T(g)) scaled: mu (g^T - (2/3) tr(g) I).
VELA_HD inline Tensor muDev2TIO(scalar mu, const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(mu * (g.xx - tr), mu * g.yx, mu * g.zx, mu * g.xy, mu * (g.yy - tr), mu * g.zy, mu * g.xz, mu * g.yz,
                  mu * (g.zz - tr));
}

// Uf = fmo Uf + (1 - fmo) Ui on internal faces, Ui on boundary faces;
// phi = Sf & Uf (zero on empty faces).
void blendUfKernelIO(const fv::FvView v, const scalar* fmo, const Vec3* ui, Vec3* uf, scalar* phi, bool allFaces) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = allFaces || f < v.m.nInternalFaces ? fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ui[f] : ui[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u);
        });
}

void scaleKernelIO(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

void scaleVecKernelIO(label n, const scalar* m, Vec3* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = m[i] * x[i]; });
}

void courantSumKernelIO(const fv::FvView v, const scalar* phi, const scalar* fm, scalar* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(fm[f] * phi[f]);
            }
            out[c] = s;
        });
}

}  // namespace

void InterSolver::setupOverset() {
    if (!meshMoving())
        io::refuse("dynamicMesh",
                   case_.control().application + " needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);  // sets the v2412 dialect
    v24_ = io::v2412Dialect();
    ctx_->setOverset(overset_);
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    interpolatedCells_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
}

bool InterSolver::oversetMeshPatch(label i) const {
    // By name: on a processor mesh the field's face numbering (processor
    // faces first) does not line up with the polyMesh patch starts.
    const std::string& name = ctx_->mesh().patches()[static_cast<std::size_t>(U_->patchField(i).patchIndex())].name;
    for (const auto& p : polyMesh_->patches)
        if (p.name == name) return p.type == "overset";
    return false;
}

Array<scalar> InterSolver::faceMask(const Array<scalar>& cellMask) const {
    Array<scalar> fm(ctx_->nFaces());
    detail::oversetFaceMask(ctx_->view(), cellMask.data(), fm.data());
    // v2412: localMin across the overset patches (coupled, neighbour 0)
    // gives 0 there: phi and rhoPhi vanish on them (phi keeps -meshPhi once
    // made relative). The mask's own condition is overset on every overset
    // mesh patch, whatever condition U has there (`patchType overset;
    // type zeroGradient;`).
    if (v24_) {
        scalar* f = fm.data();
        const label ni = ctx_->nInternalFaces();
        for (label i = 0; i < U_->nPatches(); ++i) {
            const auto& pf = U_->patchField(i);
            if (pf.size() == 0 || !oversetMeshPatch(i)) continue;
            const label f0 = ni + pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { f[f0 + k] = 0; });
        }
    }
    return fm;
}

void InterSolver::updateOverset() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    overset_->printAnalysis(log_);

    // dynamicMotionSolverListFvMesh::update: U.correctBoundaryConditions()
    // (interpolates U), then interpolateFields(): the registered volume
    // fields (values only).
    U_->correctBoundaryConditions();
    if (v24_) {
        // That correctBoundaryConditions() leaves the once-interpolated
        // cell values on the overset patches; interpolateFields() changes
        // the cells only (a fixedFluxPressure gradient on the zone sides
        // reads these patch values).
        std::vector<Vec3> ub = U_->boundary().toHost();
        const std::vector<Vec3> uih = U_->internal().toHost();
        const std::vector<label>& owner = polyMesh_->owner;
        const std::vector<label>& polyFace = ctx_->mesh().polyFaces();
        bool any = false;
        for (label i = 0; i < U_->nPatches(); ++i) {
            const auto& pf = U_->patchField(i);
            if (pf.size() == 0 || pf.type() != "overset") continue;
            for (label j = 0; j < pf.size(); ++j)
                ub[static_cast<std::size_t>(pf.boundaryStart() + j)] =
                    uih[static_cast<std::size_t>(owner[polyFace[static_cast<std::size_t>(pf.start() + j)]])];
            any = true;
        }
        if (any) U_->boundary().assign(ub);
    }
    interpolateOversetFields();

    // gh and ghf on the moved mesh.
    makeGh(false);

    // setCellMask.H / setInterpolatedCells.H; the old mask is the previous
    // step's (the current one at the first step).
    Array<scalar> newMask(nc + ctx_->nGhosts());
    detail::oversetCellMask(nc + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), newMask.data(),
                            interpolatedCells_.data());
    cellMaskOld_ = masksSet_ ? std::move(cellMask_) : newMask.clone();
    cellMask_ = std::move(newMask);
    masksSet_ = true;

    const Array<scalar> fmo = faceMask(cellMaskOld_);
    const Array<scalar> fm = faceMask(cellMask_);
    {
        const auto Ui = fv::fvc::interpolate(*U_);
        // v2412 (correctPhiFaceMask.H) blends the boundary faces too: a wall
        // next to calculated cells keeps its face velocity of the previous
        // step's correction.
        blendUfKernelIO(v, fmo.data(), Ui.values().data(), Uf_.data(), phi_->values().data(), v24_);
    }
    correctMixture();
    scaleKernelIO(ctx.nFaces(), fm.data(), phi_->values().data());
    // U *= cellMask (cells, and the boundary values that accept assignment;
    // not in v2412).
    if (!v24_) scaleVecKernelIO(nc, cellMask_.data(), U_->internal().data());
    if (!v24_) {
        const std::vector<scalar> cm = cellMask_.toHost();
        std::vector<Vec3> ub = U_->boundary().toHost();
        const std::vector<label>& owner = polyMesh_->owner;
        const std::vector<label>& polyFace = ctx_->mesh().polyFaces();
        bool changed = false;
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled()) continue;
            for (label k = 0; k < pf.size(); ++k) {
                const scalar m =
                    cm[static_cast<std::size_t>(owner[polyFace[static_cast<std::size_t>(pf.start() + k)]])];
                if (m == scalar(1)) continue;
                ub[static_cast<std::size_t>(pf.boundaryStart() + k)] =
                    m * ub[static_cast<std::size_t>(pf.boundaryStart() + k)];
                changed = true;
            }
        }
        if (changed) U_->boundary().assign(ub);
    }
    makeRelative(*phi_);
}

Array<scalar> InterSolver::maskedFluxSum(bool v24Courant) const {
    Array<scalar> fm;
    if (v24Courant) {
        // CourantNo.H: localMin(cellMask + interpolatedCells), the sum a field
        // result (interpolated); zero across the overset patches (coupled,
        // neighbour 0).
        const label n = ctx_->nCells() + ctx_->nGhosts();
        Array<scalar> w(n);
        const scalar* cm = cellMask_.data();
        const scalar* ic = interpolatedCells_.data();
        scalar* wp = w.data();
        parallel_for(n, VELA_LAMBDA(label c) { wp[c] = cm[c] + ic[c]; });
        overset_->interpolate(wp);
        if (ctx_->nGhosts() > 0) ctx_->fillGhosts(wp);
        fm = faceMask(w);
    } else {
        fm = faceMask(cellMask_);
    }
    Array<scalar> sumPhi(ctx_->nCells());
    courantSumKernelIO(ctx_->view(), phi_->values().data(), fm.data(), sumPhi.data());
    overset_->interpolate(sumPhi.data());
    return sumPhi;
}

void InterSolver::oversetCourantNumber(scalar& meanCo, scalar& maxCo) const {
    const std::vector<scalar> s = maskedFluxSum(v24_).toHost();
    const std::vector<scalar>& V = ctx_->mesh().hostGeometry().cellVolumes;
    scalar sumS = 0, sumV = 0, mx = 0;
    for (std::size_t c = 0; c < s.size(); ++c) {
        sumS += s[c];
        sumV += V[c];
        mx = std::max(mx, s[c] / V[c]);
    }
    {
        scalar sums[2] = {sumS, sumV};
        parallel::sum(sums, 2);
        sumS = sums[0];
        sumV = sums[1];
        mx = parallel::max(mx);
    }
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sumS / sumV) * dt;
}

void InterSolver::oversetAlphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    // mixture.nearInterface() (0.01 <= alpha1 <= 0.99) times the sum.
    const std::vector<scalar> s = maskedFluxSum().toHost();
    std::vector<scalar> a = alpha1_->internal().toHost();
    if (v24_) {
        // nearInterface() = pos0(alpha1 - 0.01)*pos0(0.99 - alpha1), every
        // operation a field result interpolated at the acceptors.
        const label nc = ctx_->nCells();
        const fv::Overset& ov = *overset_;
        Array<scalar> hi(nc), lo(nc);
        scalar* h = hi.data();
        scalar* l = lo.data();
        const scalar* ai = alpha1_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { h[c] = scalar(0.99) - ai[c]; });
        ov.interpolate(h);
        parallel_for(nc, VELA_LAMBDA(label c) { h[c] = h[c] >= 0 ? scalar(1) : scalar(0); });
        ov.interpolate(h);
        parallel_for(nc, VELA_LAMBDA(label c) { l[c] = ai[c] - scalar(0.01); });
        ov.interpolate(l);
        parallel_for(nc, VELA_LAMBDA(label c) { l[c] = l[c] >= 0 ? scalar(1) : scalar(0); });
        ov.interpolate(l);
        parallel_for(nc, VELA_LAMBDA(label c) { h[c] = l[c] * h[c]; });
        ov.interpolate(h);
        a = hi.toHost();
    }
    const std::vector<scalar>& V = ctx_->mesh().hostGeometry().cellVolumes;
    scalar sumS = 0, sumV = 0, mx = 0;
    for (std::size_t c = 0; c < s.size(); ++c) {
        const scalar near =
            v24_ ? a[c] : ((a[c] - scalar(0.01) >= 0 && scalar(0.99) - a[c] >= 0) ? scalar(1) : scalar(0));
        sumS += near * s[c];
        sumV += V[c];
        mx = std::max(mx, near * s[c] / V[c]);
    }
    {
        scalar sums[2] = {sumS, sumV};
        parallel::sum(sums, 2);
        sumS = sums[0];
        sumV = sums[1];
        mx = parallel::max(mx);
    }
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sumS / sumV) * dt;
}

void InterSolver::oversetPatchFromCells(fv::volScalarField& f) const {
    const fv::FvView v = ctx_->view();
    scalar* b = f.boundary().data();
    const scalar* c = f.internal().data();
    for (label i = 0; i < f.nPatches(); ++i) {
        const auto& pf = f.patchField(i);
        if (pf.size() == 0 || pf.type() != "overset") continue;
        const label b0 = pf.boundaryStart();
        parallel_for(pf.size(), VELA_LAMBDA(label k) { b[b0 + k] = c[v.m.owner[v.m.nInternalFaces + b0 + k]]; });
    }
}

void InterSolver::oversetStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU) {
    // v2412 divDevRhoReff(rho, U): - div((rho*nuEff)*dev2(T(grad(U))))
    // - laplacian(rho*nuEff, U), each result interpolated at the acceptors:
    // rho*nuEff, grad(U) (its own pass, then T and dev2), the product and
    // its divergence.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::Overset& ov = *overset_;
    // nuEff() = nut + nu is itself a field result for an eddy-viscosity
    // model (a laminar model returns a copy of nu).
    if (const fv::volScalarField* nut = turbulence_->findField("nut")) {
        Array<scalar> e(nc);
        scalar* ep = e.data();
        const scalar* ti = nut->internal().data();
        const scalar* ni = nu_->internal().data();
        const scalar* ri = rho_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ep[c] = ni[c] + ti[c]; });
        ov.interpolate(ep);
        scalar* oi = rhoNu_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ri[c] * ep[c]; });
    }
    ov.interpolate(rhoNu_->internal().data());
    {
        // The result's overset patch value is its (interpolated) cell value.
        const scalar* mi = rhoNu_->internal().data();
        scalar* mb = rhoNu_->boundary().data();
        for (label i = 0; i < U_->nPatches(); ++i) {
            const auto& pf = U_->patchField(i);
            if (pf.size() == 0 || pf.type() != "overset") continue;
            const label start = pf.start();
            parallel_for(
                pf.size(), VELA_LAMBDA(label j) {
                    const label f = start + j;
                    mb[f - v.m.nInternalFaces] = mi[v.m.owner[f]];
                });
        }
    }
    if (ctx.nGhosts() > 0) rhoNu_->updateGhosts();
    Array<Tensor> g = gradU.internal().clone();
    ov.interpolate(g.data());
    ov.interpolate(g.data());
    fv::volTensorField tau(ctx, "((rho*nuEff)*dev2(T(grad(U))))", Tensor{}, "calculated");
    {
        const scalar* mi = rhoNu_->internal().data();
        const scalar* mb = rhoNu_->boundary().data();
        const Tensor* gi = g.data();
        const Tensor* gb = gradU.boundary().data();
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2TIO(mi[c], gi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2TIO(mb[b], gb[b]); });
        ov.interpolate(ti);
        // The overset patch value is the (interpolated) cell value.
        for (label i = 0; i < U_->nPatches(); ++i) {
            const auto& pf = U_->patchField(i);
            if (pf.size() == 0 || pf.type() != "overset") continue;
            const label start = pf.start();
            parallel_for(
                pf.size(), VELA_LAMBDA(label j) {
                    const label f = start + j;
                    tb[f - v.m.nInternalFaces] = ti[v.m.owner[f]];
                });
        }
        if (ctx.nGhosts() > 0) tau.updateGhosts();
    }
    auto divTau = fv::fvc::div(tau);
    ov.interpolate(divTau.internal().data());
    const fv::GradScheme gs = schemes_.grad("grad(" + U_->name() + ")");
    fv::fvVectorMatrix L =
        -fv::fvm::laplacian(*rhoNu_, *U_, schemes_.laplacian("laplacian((rho*nuEff)," + U_->name() + ")"), gs);
    L.addSource(divTau.internal(), 1);
    UEqn += L;
}

}  // namespace vela::solvers
