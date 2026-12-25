// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overInterDyMFoam (OpenFOAM v1912): interFoam on overset meshes (the
// twoSimpleRotors tutorial).
//
// On the first outer corrector of each time step:
//  - the mesh moves (dynamicOversetFvMesh with a solid-body motion), the
//    stencil is recomputed, U's boundary conditions are evaluated (which
//    interpolates U) and the registered volume fields are interpolated in
//    the interpolated cells; gh and ghf are taken on the moved mesh;
//  - cellMask is 0 in hole cells; Uf keeps its value on faces of the old
//    face mask and takes interpolate(U) elsewhere (and on boundary faces);
//    phi = Sf & Uf, the mixture is corrected, phi *= faceMask, U *=
//    cellMask, phi relative to the mesh motion;
// then the alpha sub-cycles, rhoPhi *= faceMask, the mixture, the momentum
// equation and the p_rgh corrector with A and H interpolated, the ddtCorr
// flux correction masked by the old face mask and U = HbyA + rAU cellMask
// reconstruct((phig - flux)/rAUf).
#include <algorithm>
#include <ostream>
#include <string>
#include <vector>

#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Uf = fmo Uf + (1 - fmo) Ui on internal faces, Ui on boundary faces;
// phi = Sf & Uf (zero on empty faces).
void blendUfKernelOI(const fv::FvView v, const scalar* fmo, const Vec3* ui, Vec3* uf, scalar* phi) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = f < v.m.nInternalFaces ? fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ui[f] : ui[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u);
        });
}

void scaleKernelOI(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

void scaleVecKernelOI(label n, const scalar* m, Vec3* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = m[i] * x[i]; });
}

void shiftKernelOI(label n, scalar d, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] += d; });
}

// d += (rho V - rho0 V0)/(V dt): fvc::ddt(rho) (Euler) added to div(rhoPhi).
void contErrKernelOI(const fv::FvView v, scalar rDt, const scalar* r, const scalar* r0, scalar* d) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { d[c] += rDt * (r[c] * v.m.V[c] - r0[c] * v.m.V0[c]) / v.m.V[c]; });
}

void courantSumKernelOI(const fv::FvView v, const scalar* phi, const scalar* fm, scalar* out) {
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

void reciprocalKernelOI(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

void hbyaKernelOI(const fv::FvView v, const scalar* ri, const scalar* rb, const Vec3* h, Vec3* hb, Vec3* hbb) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { hb[c] = ri[c] * h[c]; });
    const label ni = v.m.nInternalFaces;
    parallel_for(v.m.nFaces - ni, VELA_LAMBDA(label b) { hbb[b] = rb[b] * h[v.m.owner[ni + b]]; });
}

void copyBoundaryKernelOI(label n, label b0, const Vec3* src, Vec3* dst) {
    parallel_for(n, VELA_LAMBDA(label k) { dst[b0 + k] = src[b0 + k]; });
}

void productKernelOI(label n, const scalar* a, const scalar* b, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] * b[i]; });
}

// phiHbyA += fmo rhoRAUf ddtCorr(U, Uf) (Euler): the old flux of the old
// mesh-face velocity through the current faces.
void ddtCorrKernelOI(const fv::FvView v, const Vec3* uf0, const Vec3* uo, const Vec3* uob, const scalar* rf,
                     const scalar* fmo, const scalar* fixMask, scalar rDt, scalar* ph) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                ph[f] = 0;
                return;
            }
            const Vec3 Sf = v.m.Sf[f];
            Vec3 u0f;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                u0f = w * (uo[v.m.owner[f]] - uo[v.m.neighbour[f]]) + uo[v.m.neighbour[f]];
            } else {
                u0f = uob[f - v.m.nInternalFaces];
            }
            const scalar po = dot(Sf, uf0[f]);
            const scalar corrOld = po - dot(Sf, u0f);
            scalar coeff = scalar(1) - minS(absS(corrOld) / (absS(po) + kSmall), scalar(1));
            if (f >= v.m.nInternalFaces) coeff *= fixMask[f - v.m.nInternalFaces];
            ph[f] += rf[f] * (fmo[f] * (coeff * (rDt * corrOld)));
        });
}

void phigKernelOI(const fv::FvView v, const scalar* ra, scalar* pg, scalar* ph) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) return;
            pg[f] = pg[f] * ra[f] * v.m.magSf[f];
            ph[f] += pg[f];
        });
}

void fixedFluxGradKernelOI(const fv::FvView v, label n, label s0, label b0, const scalar* ph, const Vec3* ub,
                           const scalar* ra, scalar* g) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            g[k] = (ph[f] - dot(v.m.Sf[f], ub[b0 + k])) / (v.m.magSf[f] * ra[f]);
        });
}

void phiMinusKernelOI(const fv::FvView v, const scalar* a, const scalar* b, scalar* out) {
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] - b[f] : scalar(0); });
}

void qKernelOI(const fv::FvView v, const scalar* pg, const scalar* b, const scalar* ra, scalar* q) {
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { q[f] = v.active(f) != 0 ? (pg[f] - b[f]) / ra[f] : scalar(0); });
}

void correctUKernelOI(label n, const scalar* cm, const Vec3* hb, const scalar* r, const Vec3* rc, Vec3* u) {
    parallel_for(n, VELA_LAMBDA(label c) { u[c] = cm[c] * (hb[c] + (r[c] * cm[c]) * rc[c]); });
}

}  // namespace

OverInterSolver::OverInterSolver(const std::string& caseDir, std::ostream& log) : InterSolver(caseDir, log, true) {
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    if (d && d->getOrDefault<bool>("correctPhi", true))
        io::refuse("overset", "overInterDyMFoam: correctPhi is not supported yet (set correctPhi no)");
    if (!d || !d->findEntry("correctPhi"))
        io::refuse("overset", "overInterDyMFoam: correctPhi is not supported yet (set correctPhi no)");
    if (d && d->getOrDefault<bool>("massFluxInterpolation", false))
        io::refuse("overset", "overInterDyMFoam: massFluxInterpolation is not supported yet");
    // oversetAdjustPhi yes matches v1912 on the first step only (later steps
    // differ by 10%; the cause is not found yet).
    if (d && d->getOrDefault<bool>("oversetAdjustPhi", false))
        io::refuse("overset", "overInterDyMFoam: oversetAdjustPhi yes is not supported yet");
    if (d && d->getOrDefault<bool>("moveMeshOuterCorrectors", false))
        io::refuse("overset", "overInterDyMFoam: moveMeshOuterCorrectors is not supported");
    if (!mrf_->empty()) io::refuse("MRF", "overInterDyMFoam: MRF zones are not supported yet");
}

Array<scalar> OverInterSolver::faceMask(const Array<scalar>& cellMask) const {
    Array<scalar> fm(ctx_->nFaces());
    detail::oversetFaceMask(ctx_->view(), cellMask.data(), fm.data());
    return fm;
}

void OverInterSolver::updateOverset() {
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
    const fv::Overset& ov = *overset_;
    ov.interpolate(U_->internal().data());
    if (U_->oldTimeRef().size() == nc) ov.interpolate(U_->oldTimeRef().data());
    ov.interpolate(p_->internal().data());
    ov.interpolate(pStatic_->internal().data());
    ov.interpolate(alpha1_->internal().data());
    // alpha's old level: on the first step it does not exist yet when the
    // fields are interpolated (created later from the interpolated alpha);
    // afterwards alpha.water_0 comes before alpha.water in the registry's
    // hash order, so alpha's first change of the step overwrites it with
    // the uninterpolated alpha.
    if (firstOversetUpdate_) {
        ov.interpolate(alphaOld_.data());
        if (alphaStepOld_.size() == nc) ov.interpolate(alphaStepOld_.data());
    }
    firstOversetUpdate_ = false;
    ov.interpolate(alpha2_->internal().data());
    ov.interpolate(rho_->internal().data());
    ov.interpolate(nu_->internal().data());
    detail::interpolateModelFields(ov, *turbulence_, nc);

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
        blendUfKernelOI(v, fmo.data(), Ui.values().data(), Uf_.data(), phi_->values().data());
    }
    correctMixture();
    scaleKernelOI(ctx.nFaces(), fm.data(), phi_->values().data());
    // U *= cellMask (cells, and the boundary values that accept assignment).
    scaleVecKernelOI(nc, cellMask_.data(), U_->internal().data());
    {
        const std::vector<scalar> cm = cellMask_.toHost();
        std::vector<Vec3> ub = U_->boundary().toHost();
        const std::vector<label>& owner = polyMesh_->owner;
        bool changed = false;
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled()) continue;
            for (label k = 0; k < pf.size(); ++k) {
                const scalar m = cm[static_cast<std::size_t>(owner[pf.start() + k])];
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

void OverInterSolver::correctPRghOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o, bool ddtCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    // rAU = 1/A (A interpolated by its boundary evaluation); rAUf.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        // (rAU itself is not interpolated again, unlike overPimpleDyMFoam's.)
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernelOI(nc, A.data(), rAU.internal().data());
        rAU.evaluateBoundaries();
    }
    const fv::surfaceScalarField rAUf = fv::fvc::interpolate(rAU);

    // HbyA = constrainHbyA(rAU H, U, p_rgh), H interpolated.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        Array<Vec3> H = UEqn.H();
        overset_->interpolate(H.data());
        // H is not masked in hole cells (HbyA there enters phiHbyA on the
        // faces of hole cells); U is zeroed there instead.
        hbyaKernelOI(v, rAU.internal().data(), rAU.boundary().data(), H.data(), HbyA.internal().data(),
                     HbyA.boundary().data());
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            copyBoundaryKernelOI(pf.size(), pf.boundaryStart(), ub, hbb);
        }
    }

    // phiHbyA = flux(HbyA) + faceMaskOld interpolate(rho rAU) ddtCorr(U, Uf).
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    if (ddtCorr) {
        if (schemes_.ddt("ddt(" + U.name() + ")").kind != fv::DdtScheme::Kind::Euler)
            io::refuse("overset", "overInterDyMFoam: ddtCorr is implemented for ddt(U) Euler only");
        fv::volScalarField rhoRAU(ctx, "(rho*rAU)", scalar(0), "calculated");
        productKernelOI(nc, rho_->internal().data(), rAU.internal().data(), rhoRAU.internal().data());
        productKernelOI(nb, rho_->boundary().data(), rAU.boundary().data(), rhoRAU.boundary().data());
        rhoRAU.updateGhosts();
        const fv::surfaceScalarField rhoRAUf = fv::fvc::interpolate(rhoRAU);
        std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(1));
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue()) continue;
            for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
        }
        Array<scalar> fixMask(nb);
        fixMask.assign(h);
        const Array<scalar> fmo = faceMask(cellMaskOld_);
        ctx.fillGhosts(U.oldTimeRef().data());  // processor neighbours of the interpolated old values
        ddtCorrKernelOI(v, UfOld_.data(), U.oldTime().data(), UoldB_.data(), rhoRAUf.values().data(), fmo.data(),
                        fixMask.data(), scalar(1) / static_cast<scalar>(time_->deltaT()), phiHbyA.values().data());
    }
    if (p.needReference()) {
        makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        makeRelative(phiHbyA, -1);
    }

    // phig = faceForce rAUf |Sf|; phiHbyA += phig.
    // phig = (surface tension - ghf snGrad(rho)) localMin(cellMask) rAUf |Sf|:
    // zero on the faces of hole cells.
    fv::surfaceScalarField phig = pRghFaceForce();
    {
        const Array<scalar> fm = faceMask(cellMask_);
        scaleKernelOI(nf, fm.data(), phig.values().data());
    }
    phigKernelOI(v, rAUf.values().data(), phig.values().data(), phiHbyA.values().data());

    // constrainPressure (fixedFluxPressure).
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
        fixedFluxGradKernelOI(v, mp->size(), mp->start(), mp->boundaryStart(), phiHbyA.values().data(),
                              U.boundary().data(), rAUf.values().data(), mp->refGrad().data());
        fv::snGradConstrained(*mp);
    }
    correctBoundaryKeepingFixedFluxValues(p);

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(rAUf, p, lapS, gradP) == divPhiHbyA.internal();
        if (p.needReference()) {
            const scalar ref = cellValue(p, pRefCell_);  // collective
            if (pRefCell_ >= 0) pEqn.setReference(pRefCell_, ref);
        }
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner = o.finalCorrector && finalNonOrth;
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        phiMinusKernelOI(v, phiHbyA.values().data(), fl.values().data(), phi_->values().data());
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, o.finalOuter);
        if (alpha >= 0 && alpha != 1) io::refuse("overset", "overInterDyMFoam: p_rgh field relaxation");
        // U = HbyA + rAU cellMask reconstruct((phig - flux)/rAUf)
        fv::surfaceScalarField q(ctx, "(phig-flux)/rAUf");
        qKernelOI(v, phig.values().data(), fl.values().data(), rAUf.values().data(), q.values().data());
        const auto rec = fv::fvc::reconstruct(q);
        correctUKernelOI(nc, cellMask_.data(), HbyA.internal().data(), rAU.internal().data(), rec.internal().data(),
                         U.internal().data());
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }

    // continuityErrs.H: interpolatedCells cellMask div(phi).
    {
        auto contErr = fv::fvc::div(*phi_);
        scaleKernelOI(nc, interpolatedCells_.data(), contErr.internal().data());
        scaleKernelOI(nc, cellMask_.data(), contErr.internal().data());
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> t;
                t.v[0] = v.m.V[c];
                t.v[1] = v.m.V[c] * absS(ce[c]);
                t.v[2] = v.m.V[c] * ce[c];
                return t;
            });
        scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }
    if (time_->writeTime()) {
        lastRAU_ = std::make_unique<fv::volScalarField>(ctx, "rAU", scalar(0), "zeroGradient");
        linalg::copy(lastRAU_->internal().span(), rAU.internal().cspan());
        linalg::copy(lastRAU_->boundary().span(), rAU.boundary().cspan());
    }
    // Uf is corrected with the unmasked absolute flux (v1912 writes the flux
    // through the faces of hole cells into Uf); phi is made relative, then
    // masked (it is zero on the faces of hole cells, also on a moving mesh).
    correctUf();
    makeRelative(*phi_);
    {
        const Array<scalar> fm = faceMask(cellMask_);
        scaleKernelOI(nf, fm.data(), phi_->values().data());
    }
    // v1912 overInterDyMFoam sets the reference level on p_rgh, not on p:
    // p_rgh = pRefValue in the reference cell, p = p_rgh + rho gh.
    if (p_->needReference()) {
        const scalar shift = pRefValue_ - cellValue(*p_, pRefCell_);
        shiftKernelOI(ctx_->nCells(), shift, p_->internal().data());
        shiftKernelOI(ctx_->nBoundaryFaces(), shift, p_->boundary().data());
        if (ctx_->nGhosts() > 0) p_->updateGhosts();
    }
    updateStaticPressure(false);
}

void OverInterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    if (schemes_.ddt("ddt(alpha)").kind == fv::DdtScheme::Kind::CrankNicolson)
        io::refuse("overset", "overInterDyMFoam: Crank-Nicolson ddt(alpha) is not supported");
    rho00_ = std::move(rho0_);
    rho0_ = rho_->internal().clone();
    if (hasAlphaPhi10Old_) alphaPhi10Old_ = alphaPhi10_->values().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool ddtCorr = d->getOrDefault<bool>("ddtCorr", true);
    d->findEntry("checkMeshCourantNo");
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (outer == 1) {
            overset_->setSolving(true);
            moveMesh(false, final);
            overset_->setSolving(false);
            updateOverset();
            profileMark("mesh motion");
        }
        storePrevIter();
        solveAlpha(final);
        {
            const Array<scalar> fm = faceMask(cellMask_);
            scaleKernelOI(ctx_->nFaces(), fm.data(), rhoPhi_->values().data());
        }
        correctMixture();
        // - fvm::Sp(contErr, U), contErr = fvc::ddt(rho) + fvc::div(rhoPhi):
        // non-zero where the overset leaves phi divergent (blade walls).
        {
            const fv::volScalarField d = fv::fvc::div(*rhoPhi_);
            divRhoPhi_ = d.internal().clone();
            const fv::FvView v = ctx_->view();
            contErrKernelOI(v, scalar(1) / static_cast<scalar>(time_->deltaT()), rho_->internal().data(), rho0_.data(),
                            divRhoPhi_.data());
            momentumSp_ = &divRhoPhi_;
        }
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) io::refuse("overset", "overInterDyMFoam: the momentum predictor is not supported yet");
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRghOverset(*UEqn, o, ddtCorr);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

bool OverInterSolver::alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                                   Array<scalar>& divU) {
    const label nc = ctx_->nCells();
    Sp = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)));
    Su = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)));
    // divU = fvc::div(phiCN + meshPhi): the absolute flux, its
    // surfaceIntegrate field interpolated at the acceptor cells.
    fv::surfaceScalarField phiAbs(*ctx_, "phi+meshPhi");
    phiAbs.values() = phiCN.values().clone();
    makeRelative(phiAbs, -1);
    const fv::volScalarField d = fv::fvc::div(phiAbs);
    divU = d.internal().clone();
    return true;
}

Array<scalar> OverInterSolver::maskedFluxSum() const {
    const Array<scalar> fm = faceMask(cellMask_);
    Array<scalar> sumPhi(ctx_->nCells());
    courantSumKernelOI(ctx_->view(), phi_->values().data(), fm.data(), sumPhi.data());
    overset_->interpolate(sumPhi.data());
    return sumPhi;
}

void OverInterSolver::courantNumber(scalar& meanCo, scalar& maxCo) const {
    const std::vector<scalar> s = maskedFluxSum().toHost();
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

void OverInterSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    // mixture.nearInterface() (0.01 <= alpha1 <= 0.99) times the sum.
    const std::vector<scalar> s = maskedFluxSum().toHost();
    const std::vector<scalar> a = alpha1_->internal().toHost();
    const std::vector<scalar>& V = ctx_->mesh().hostGeometry().cellVolumes;
    scalar sumS = 0, sumV = 0, mx = 0;
    for (std::size_t c = 0; c < s.size(); ++c) {
        const scalar near = (a[c] - scalar(0.01) >= 0 && scalar(0.99) - a[c] >= 0) ? scalar(1) : scalar(0);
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

void OverInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    InterSolver::extraWriteData(data);
    detail::writeOversetFields(*ctx_, *overset_, data);
    if (lastRAU_) data.push_back(toFieldData(*lastRAU_, dimensions(-1, 3, 1)));
}

}  // namespace vela::solvers
