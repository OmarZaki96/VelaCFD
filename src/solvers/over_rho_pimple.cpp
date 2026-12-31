// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overRhoPimpleDyMFoam (OpenFOAM v1912): rhoPimpleFoam on overset meshes
// (the twoSimpleRotors tutorial).
//
// Each time step: divrhoU = div(absolute(phi)) on the mesh before the move
// (with correctPhi); on the first outer corrector the mesh moves
// (dynamicOversetFvMesh with solid-body motions), the stencil is recomputed,
// U's boundary conditions are evaluated (which interpolates U) and every
// registered volume field and its old level are interpolated in the
// interpolated cells; then cellMask is 0 in hole cells, rhoUf keeps its
// value on faces of the old face mask and takes interpolate(rho U)
// elsewhere (and on boundary faces), phi = Sf & rhoUf, correctPhi (pcorr
// with the overset rows), phi *= faceMask, U *= cellMask and phi relative to
// the mesh motion. Then rhoEqn, momentum and energy as rhoPimpleFoam, and
// the pressure corrector with A, H and rAU interpolated, the ddtCorr flux
// masked by the old face mask, rhoEqn right after the pressure solution,
// U = cellMask (HbyA - rAU grad(p)), rhoUf corrected, dpdt with the mesh-flux
// term and phi masked by the face mask at its end.
#include <algorithm>
#include <cstdint>
#include <ostream>
#include <string>
#include <utility>

#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

namespace {

fv::volScalarField scalarTempORP(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

void productORP(fv::volScalarField& out, const fv::volScalarField& a, const fv::volScalarField& b) {
    const label nc = out.context().nCells(), nb = out.context().nBoundaryFaces();
    const scalar* ac = a.internal().data();
    const scalar* bc = b.internal().data();
    const scalar* ab = a.boundary().data();
    const scalar* bb = b.boundary().data();
    scalar* oc = out.internal().data();
    scalar* ob = out.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = ac[c] * bc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * bb[b]; });
}

bool allowOversetORP(bool allow) {
    allowOversetPatches(allow);
    return allow;
}

// rhoEqn rows: D = rDt V, S = rDt rho0 V0 - V div(phi). One kernel per
// time-step kind (nvcc 12.6.3 hangs on the per-cell/uniform choice inside
// the loop).
void continuityKernelORP(const FvMeshView m, label nc, const scalar* rDtCells, scalar rDt, const scalar* r0,
                         const scalar* dp, scalar* D, scalar* S) {
    if (rDtCells) {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                D[c] = rDtCells[c] * V;
                S[c] = rDtCells[c] * r0[c] * m.V0[c] - V * dp[c];
            });
    } else {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                D[c] = rDt * V;
                S[c] = rDt * r0[c] * m.V0[c] - V * dp[c];
            });
    }
}

void reciprocalKernelORP(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

// rhoUf = fmo rhoUf + (1 - fmo) rhoUfint on internal faces, rhoUfint on
// boundary faces; phi = Sf & rhoUf (zero on empty faces).
void blendRhoUfKernelORP(const fv::FvView v, const scalar* fmo, const Vec3* ri, Vec3* uf, scalar* phi) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = f < v.m.nInternalFaces ? fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ri[f] : ri[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u);
        });
}

void scaleVecKernelORP(label n, const scalar* m, Vec3* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = m[i] * x[i]; });
}

void scaleKernelORP(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

// surfaceSum(|phi|) per cell (active faces).
void sumMagPhiKernel(const fv::FvView v, const scalar* phi, scalar* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * (phi[f] < 0 ? -phi[f] : phi[f]);
            }
            out[c] = s;
        });
}

}  // namespace

OverRhoPimpleSolver::OverRhoPimpleSolver(const std::string& caseDir, std::ostream& log)
    : RhoPimpleSolver(caseDir, log, allowOversetORP(true)) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overRhoPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    interpolatedCells_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    // realizableKE is validated here (twoSimpleRotors) but not in
    // overPimpleDyMFoam, which shares the other checks.
    if (const std::string t = turbulence_->type(); t != "realizableKE")
        detail::refuseOversetTurbulence("overRhoPimpleDyMFoam", t);
    if (!mrf_->empty()) io::refuse("MRF", "overRhoPimpleDyMFoam: MRF zones are not supported yet");
    if (lts_) io::refuse("ddtSchemes", "overRhoPimpleDyMFoam: local time stepping is not supported");
    if (transonic_) io::refuse("PIMPLE", "overRhoPimpleDyMFoam: transonic is not validated on overset meshes yet");
    const io::Dictionary& d = algorithmDict();
    if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false))
        io::refuse("overset", "overRhoPimpleDyMFoam: moveMeshOuterCorrectors is not supported");
    if (d.getOrDefault<bool>("consistent", false))
        io::refuse("PIMPLE", "overRhoPimpleDyMFoam: consistent (SIMPLEC) is not supported");
    // createDpdt.H on a dynamic mesh: dpdt is READ_IF_PRESENT.
    if (dpdt_ && thermo_->dpdt() && case_.hasField("dpdt", startTimeName_)) {
        dpdtData_ = case_.readField("dpdt", startTimeName_);
        const fv::volScalarField f = makeVolField<scalar>(*ctx_, dpdtData_);
        linalg::copy(dpdt_->internal().span(), f.internal().cspan());
        linalg::copy(dpdt_->boundary().span(), f.boundary().cspan());
    }
    if (turbulence_->type() != "Stokes") {
        // The stencil exists before turbulence->validate(), unbuilt in
        // v2412 (see validateOnUnbuiltStencil).
        overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        detail::validateOnUnbuiltStencil(*ctx_, overset_, [&] { turbulence_->validate(); });
    }
}

OverRhoPimpleSolver::~OverRhoPimpleSolver() { ctx_->setOverset(nullptr); }

Array<scalar> OverRhoPimpleSolver::faceMask(const Array<scalar>& cellMask) const {
    Array<scalar> fm(ctx_->nFaces());
    detail::oversetFaceMask(ctx_->view(), cellMask.data(), fm.data());
    // v2412: localMin across the overset patches gives 0 there.
    if (io::esiSince(2212)) {
        // On the device (InterSolver::faceMask's form).
        scalar* f = fm.data();
        const label ni = ctx_->nInternalFaces();
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            if (pf.type() != "overset" || pf.size() == 0) continue;
            const label f0 = ni + pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { f[f0 + k] = 0; });
        }
    }
    return fm;
}

void OverRhoPimpleSolver::courantNumberOverset(scalar& meanCo, scalar& maxCo) const {
    // compressibleCourantNo.H: sumPhi = surfaceSum(|phi|)/rho, the
    // surfaceSum field interpolated in the interpolated cells (its boundary
    // evaluation; the stencil exists once the mesh has moved).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    Array<scalar> s(nc);
    sumMagPhiKernel(v, phi_->values().data(), s.data());
    if (overset_->stencil().cellTypes.size() == static_cast<std::size_t>(nc)) overset_->interpolateResult(s.data());
    const scalar* sp = s.data();
    const scalar* r = rho_->internal().data();
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        nc, VELA_LAMBDA(label c) {
            const scalar sr = sp[c] / r[c];
            SumsMaxes<2> e;
            e.v[0] = sr;
            e.v[1] = v.m.V[c];
            e.v[2] = sr / v.m.V[c];
            return e;
        });
    const scalar mx = parallel::max(q.v[2] > 0 ? q.v[2] : scalar(0));
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sums[0] / sums[1]) * dt;
}

void OverRhoPimpleSolver::updateOverset(bool correctPhi) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    overset_->printAnalysis(log_);

    // dynamicMotionSolverListFvMesh::update: U.correctBoundaryConditions()
    // (interpolates U), then interpolateFields(): every registered volume
    // field and old level, values only.
    U_->correctBoundaryConditions();
    const fv::Overset& ov = *overset_;
    const auto interp = [&](const fv::volScalarField& f) {
        ov.interpolate(const_cast<fv::volScalarField&>(f).internal().data());
    };
    const auto interpLevels = [&](auto& t) {
        if (t.has0) ov.interpolate(t.c0.data());
        if (t.has00) ov.interpolate(t.c00.data());
    };
    const auto interpOld = [&](const std::string& name, auto& t) {
        if (detail::oversetOldLevelInterpolated(name)) interpLevels(t);
    };
    ov.interpolate(U_->internal().data());
    if (detail::oversetOldLevelInterpolated(U_->name())) {
        if (U_->oldTimeRef().size() >= nc) ov.interpolate(U_->oldTimeRef().data());
        interpLevels(U0_);
    }
    interp(*p_);
    interpOld(p_->name(), p0_);
    interp(*rho_);
    interpOld(rho_->name(), rho0_);
    interp(*K_);
    interpOld(K_->name(), K0_);
    interp(thermo_->he());
    interpOld(thermo_->he().name(), he0_);
    interp(thermo_->T());
    interp(thermo_->psi());
    interpLevels(psi0_);
    interp(thermo_->mu());
    interp(thermo_->alpha());
    if (thermo_->rhoField()) interp(*thermo_->rhoField());
    if (dpdt_) interp(*dpdt_);
    if (alphat_) interp(*alphat_);
    if (correctPhi && divRhoU_.size() >= nc) ov.interpolate(divRhoU_.data());
    detail::interpolateModelFields(ov, *turbulence_, nc);

    // setCellMask.H; the old mask is the previous step's (the current one
    // at the first step).
    Array<scalar> newMask(nc + ctx_->nGhosts());
    detail::oversetCellMask(nc + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), newMask.data(),
                            interpolatedCells_.data());
    cellMaskOld_ = masksSet_ ? std::move(cellMask_) : newMask.clone();
    cellMask_ = std::move(newMask);
    masksSet_ = true;

    const Array<scalar> fmo = faceMask(cellMaskOld_);
    {
        // rhoUfint = interpolate(rho*U)
        fv::volVectorField rhoU(ctx, "(rho*U)", Vec3{}, "calculated");
        {
            const scalar* rc = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const Vec3* uc = U_->internal().data();
            const Vec3* ub = U_->boundary().data();
            Vec3* oc = rhoU.internal().data();
            Vec3* ob = rhoU.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
            // v2412: the rho*U result is interpolated at the acceptors.
            if (io::esiSince(2212)) ov.interpolate(oc);
        }
        const auto ri = fv::fvc::interpolate(rhoU);
        blendRhoUfKernelORP(v, fmo.data(), ri.values().data(), Uf_.data(), phi_->values().data());
    }
    if (io::esiSince(2212)) {
        // v2412 correctRhoPhiFaceMask.H masks phi, then correctPhi.H adds
        // the pcorr flux unmasked (masked again at the end of pEqn); U is
        // not masked here.
        const Array<scalar> fm = faceMask(cellMask_);
        scaleKernelORP(ctx.nFaces(), fm.data(), phi_->values().data());
        if (correctPhi) correctPhiAfterMotion();
        makeFluxRelative(*phi_);
        return;
    }
    if (correctPhi) correctPhiAfterMotion();
    const Array<scalar> fm = faceMask(cellMask_);
    scaleKernelORP(ctx.nFaces(), fm.data(), phi_->values().data());
    // U *= cellMask (cells, and the boundary values that accept assignment).
    scaleVecKernelORP(nc, cellMask_.data(), U_->internal().data());
    {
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
    makeFluxRelative(*phi_);
}

void OverRhoPimpleSolver::solveContinuityOverset(bool finalIter) {
    // rhoEqn.H: rho carries the overset patch, so ddt(rho) + div(phi) = 0
    // is solved as a matrix with the interpolation rows.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const FvMeshView m = ctx.mesh().view();
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(rho)");
    const fv::volScalarField divPhi = fv::fvc::div(*phi_);
    fv::fvScalarMatrix E(*rho_);
    {
        const scalar* dp = divPhi.internal().data();
        const scalar* r0 = rho0_.c0.data();
        scalar* D = E.ldu().diag().data();
        scalar* S = E.source().data();
        continuityKernelORP(m, nc, k.rDtCells, k.rDt, r0, dp, D, S);
    }
    // OpenFOAM's calculated patches keep their values through the solve's
    // boundary evaluation; keep a copy for every non-overset patch.
    Array<scalar> keep(rho_->boundary().size());
    linalg::copy(keep.span(), std::as_const(*rho_).boundary().cspan());
    logSolve(E.solve(linearSolver(finalIter ? rho_->name() + "Final" : rho_->name())));
    scalar* rb = rho_->boundary().data();
    const scalar* kb = keep.data();
    for (label i = 0; i < rho_->nPatches(); ++i) {
        if (ctx.patches()[i].type == "overset") continue;
        const label b0 = rho_->patchField(i).boundaryStart();
        parallel_for(rho_->patchField(i).size(), VELA_LAMBDA(label f) { rb[b0 + f] = kb[b0 + f]; });
    }
}

void OverRhoPimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o,
                                                 bool ddtCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const bool simpleRho = algorithmDict().getOrDefault<bool>("SIMPLErho", false);
    if (!simpleRho) rhoFromThermo();
    const fv::volScalarField& psi = thermo_->psi();
    fv::volScalarField psip0 = scalarTempORP(ctx, "psip0");
    productORP(psip0, psi, p);
    if (io::esiSince(2212)) overset_->interpolateResult(psip0.internal().data());

    // rAU = 1/A (A interpolated by its boundary evaluation), then
    // mesh.interpolate(rAU).
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernelORP(nc, A.data(), rAU.internal().data());
        rAU.evaluateBoundaries();
        overset_->interpolateResult(rAU.internal().data());
        rAU.correctBoundaryConditions();
    }
    fv::volScalarField rhorAU = scalarTempORP(ctx, "(rho*rAU)");
    productORP(rhorAU, *rho_, rAU);
    // v2412: the rho*rAU result is interpolated at the acceptors.
    if (io::esiSince(2212)) overset_->interpolateResult(rhorAU.internal().data());
    const fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);

    // HbyA = constrainHbyA(rAU*H, U, p), H interpolated.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        Array<Vec3> H = UEqn.H();
        overset_->interpolate(H.data());
        const Vec3* ph = H.data();
        const scalar* ri = rAU.internal().data();
        const scalar* rb = rAU.boundary().data();
        Vec3* hb = HbyA.internal().data();
        Vec3* hbb = HbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = ri[c] * ph[c]; });
        // v2412: rAU*H is interpolated at the acceptors.
        if (io::esiSince(2212)) overset_->interpolateResult(hb);
        parallel_for(nb, VELA_LAMBDA(label b) { hbb[b] = rb[b] * ph[mv.owner[ni + b]]; });
        const Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            // v2412: flux(HbyA) on an overset patch is the cell's value.
            if (io::esiSince(2212) && pf.type() == "overset") {
                const label b0 = pf.boundaryStart();
                parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = hb[mv.owner[ni + b0 + k]]; });
                continue;
            }
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
        detail::assignHbyAThroughU(U, HbyA);
    }

    // phiHbyA = interpolate(rho)*flux(HbyA) (+ faceMaskOld*rhorAUf*ddtCorr)
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        const fv::surfaceScalarField fluxH = fv::fvc::flux(HbyA);
        const scalar* fh = fluxH.values().data();
        const scalar* rf = rhof.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? rf[f] * fh[f] : scalar(0); });
    }
    // v2412 overRhoPimpleDyMFoam's pEqn has no ddtCorr.
    if (ddtCorr && !io::esiSince(2212)) {
        const Array<scalar> fmo = faceMask(cellMaskOld_);
        addRhoDdtCorr(rhorAUf, phiHbyA, fmo.data(), false);
    }
    makeFluxRelative(phiHbyA);
    constrainPressureRho(p, phiHbyA, rhorAUf.values().data() + ni);

    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
    Array<scalar> ddtRho, corrDiag, corrSource;
    pressureDdtTerms(ddtRho, corrDiag, corrSource);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn(p);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* cd = corrDiag.data();
            const scalar* cs = corrSource.data();
            const scalar* dr = ddtRho.data();
            const scalar* dv = divPhiHbyA.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    scalar s = cs[c] - V * dr[c];
                    s = s - V * dv[c];
                    D[c] = cd[c];
                    S[c] = s;
                });
        }
        pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        const bool finalInner =
            o.finalOuter && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        const scalar* a = phiHbyA.values().data();
        const scalar* b = fl.values().data();
        scalar* out = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
    }

    // rhoEqn.H, compressibleContinuityErrs.H, p.relax().
    solveContinuityOverset(o.finalOuter);
    compressibleContinuityErrors();
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, o.finalOuter);
        if (a >= 0 && a != 1) io::refuse("overset", "overRhoPimpleDyMFoam: p field relaxation");
    }
    // U = cellMask*(HbyA - rAU*grad(p)) (grad(p) not interpolated).
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        const scalar* cm = cellMask_.data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = cm[c] * (hb[c] - r[c] * g[c]); });
        const Vec3* gb = gp.boundary().data();
        const Vec3* hbb = HbyA.boundary().data();
        const scalar* rb = rAU.boundary().data();
        Array<Vec3> rhs(nb);
        Vec3* rv = rhs.data();
        parallel_for(nb, VELA_LAMBDA(label bf) { rv[bf] = cm[mv.owner[ni + bf]] * (hbb[bf] - rb[bf] * gb[bf]); });
        Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(rv, ub);
        }
    }
    U.correctBoundaryConditions();
    fvOptions_->correct(U);
    updateK();
    if (limitPressure()) p.correctBoundaryConditions();
    correctThermoRho(psip0);
    rhoFromThermo();
    // v2412: the rho*U result is interpolated at the acceptors.
    correctRhoUf([this](Vec3* c) {
        if (io::esiSince(2212)) overset_->interpolateResult(c);
    });
    updateDpdt();
    const Array<scalar> fm = faceMask(cellMask_);
    scaleKernelORP(nf, fm.data(), phi_->values().data());
}

void OverRhoPimpleSolver::stepOverset() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    // createDyMControls.H: correctPhi defaults to mesh.dynamic() in v2412.
    const bool correctPhi = d.getOrDefault<bool>("correctPhi", io::esiSince(2212));
    // divrhoU on the mesh before the move.
    if (correctPhi) storeDivRhoU();
    storeOldTimesRho();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    const bool ddtCorr = d.getOrDefault<bool>("ddtCorr", true);
    d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        if (outer == 1) {
            overset_->setSolving(true);
            moveMesh(false, final);
            overset_->setSolving(false);
            updateOverset(correctPhi);
            profileMark("mesh motion");
        }
        storePrevIterRho();
        if (outer == 1 && !simpleRho) solveContinuityOverset(final);
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveEnergy(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureOverset(*UEqn, o, ddtCorr);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

int OverRhoPimpleSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberOverset(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberOverset(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        stepOverset();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

void OverRhoPimpleSolver::addWriteData(std::vector<io::FieldData>& data) const {
    detail::writeOversetFields(*ctx_, *overset_, data);
    if (dpdt_ && thermo_->dpdt()) data.push_back(toFieldData(*dpdt_, dimensions(1, -1, -3)));
}

}  // namespace vela::solvers
