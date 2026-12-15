// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overRhoSimpleFoam (OpenFOAM v1912): rhoSimpleFoam on overset meshes (the
// hotCylinder tutorial).
//
// The mesh of the dynamicOversetFvMesh is updated once, before the fields
// exist (the motion solver at the start time and the stencil). Each SIMPLE
// iteration: the relaxed momentum equation solved with -cellMask grad(p),
// rhoSimpleFoam's energy equation, then the pressure corrector with A and H
// interpolated (their boundary evaluation), rhorAUf = faceMask
// interpolate(rho rAU), HbyA = cellMask rAU H, adjustPhi (and
// oversetAdjustPhi), U = HbyA - rAU cellMask grad(p), the pressure limits
// and rho = thermo.rho() relaxed.
#include <memory>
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
#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar absORS(scalar x) { return x < 0 ? -x : x; }

bool allowOversetORS(bool allow) {
    allowOversetPatches(allow);
    return allow;
}

void negScaleKernelORS(label n, const scalar* m, Vec3* g) {
    parallel_for(n, VELA_LAMBDA(label c) { g[c] = -m[c] * g[c]; });
}

void reciprocalKernelORS(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

// rho*rAU, cells and boundary.
void productKernelORS(label nc, label nb, const scalar* ac, const scalar* ab, const scalar* bc, const scalar* bb,
                      scalar* oc, scalar* ob) {
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = ac[c] * bc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * bb[b]; });
}

void scaleFacesKernelORS(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label f) { x[f] = m[f] * x[f]; });
}

// HbyA = (cellMask rAU) H; boundary (cellMask_owner rAU_b) H_owner.
void maskedHbyAKernelORS(const fv::FvView v, const scalar* cm, const scalar* ri, const scalar* rb, const Vec3* h,
                         Vec3* hb, Vec3* hbb) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { hb[c] = (cm[c] * ri[c]) * h[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            const label o = v.m.owner[v.m.nInternalFaces + b];
            hbb[b] = (cm[o] * rb[b]) * h[o];
        });
}

void copyBoundaryKernelORS(label n, label b0, const Vec3* src, Vec3* dst) {
    parallel_for(n, VELA_LAMBDA(label k) { dst[b0 + k] = src[b0 + k]; });
}

// phiHbyA = interpolate(rho) flux(HbyA) (zero on empty faces).
void phiHbyAKernelORS(const fv::FvView v, const scalar* rf, const scalar* fh, scalar* ph) {
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? rf[f] * fh[f] : scalar(0); });
}

void phiPlusKernelORS(const fv::FvView v, const scalar* a, const scalar* b, scalar* out) {
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
}

// U = HbyA - (rAU cellMask) grad(p), internal and boundary right-hand side.
void correctUKernelORS(const fv::FvView v, const scalar* cm, const Vec3* hb, const scalar* ri, const Vec3* g, Vec3* u,
                       const Vec3* hbb, const scalar* rb, const Vec3* gb, Vec3* rhs) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { u[c] = hb[c] - (ri[c] * cm[c]) * g[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { rhs[b] = hbb[b] - (rb[b] * cm[v.m.owner[v.m.nInternalFaces + b]]) * gb[b]; });
}

scalar domainIntegrateORS(const fv::FvContext& ctx, const scalar* f) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return f[c] * m.V[c]; }));
}

void shiftKernelORS(label n, scalar s, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] += s; });
}

}  // namespace

OverRhoSimpleSolver::OverRhoSimpleSolver(const std::string& caseDir, std::ostream& log)
    : RhoSimpleSolver(caseDir, log, allowOversetORS(true)) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overRhoSimpleFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    writeDivRhoU_ = false;
    writeFaceVelocity_ = false;
    // realizableKE is validated here (hotCylinder) too.
    if (const std::string t = turbulence_->type(); t != "realizableKE")
        detail::refuseOversetTurbulence("overRhoSimpleFoam", t);
    if (!mrf_->empty()) io::refuse("MRF", "overRhoSimpleFoam: MRF zones are not supported yet");
    if (transonic_) io::refuse("SIMPLE", "overRhoSimpleFoam: transonic is not validated on overset meshes yet");
    const io::Dictionary& d = algorithmDict();
    if (d.getOrDefault<bool>("consistent", false))
        io::refuse("SIMPLE", "overRhoSimpleFoam has no SIMPLEC (SIMPLE/consistent)");
    d.getOrDefault<bool>("oversetAdjustPhi", false);
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    // createUpdatedDynamicFvMesh.H: mesh.update() once (the motion solver at
    // the start time), before the fields exist: nothing is interpolated.
    overset_->setSolving(true);
    moveMesh(false, false);
    overset_->setSolving(false);
    overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    log_ << "Overset analysis : nCells : " << ctx_->nCells() << "\n"
         << "    calculated   : " << st.count(overset::calculated) << "\n"
         << "    interpolated : " << st.count(overset::interpolated) << "\n"
         << "    hole         : " << st.count(overset::hole) << "\n\n";
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(n);
    interpolatedCells_ = Array<scalar>(n);
    detail::oversetCellMask(n, overset_->cellTypes().data(), cellMask_.data(), interpolatedCells_.data());
    faceMask_ = Array<scalar>(ctx_->nFaces());
    detail::oversetFaceMask(ctx_->view(), cellMask_.data(), faceMask_.data());
    // turbulence->validate() comes after the update.
    if (turbulence_->type() != "Stokes") turbulence_->validate();
}

OverRhoSimpleSolver::~OverRhoSimpleSolver() { ctx_->setOverset(nullptr); }

void OverRhoSimpleSolver::addWriteData(std::vector<io::FieldData>& data) const {
    detail::writeOversetFields(*ctx_, *overset_, data);
}

void OverRhoSimpleSolver::iterate() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    auto UEqn = assembleMomentumRho(false);
    if (d.getOrDefault<bool>("momentumPredictor", true)) {
        // solve(UEqn == -cellMask*grad(p))
        auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
        negScaleKernelORS(ctx_->nCells(), cellMask_.data(), gradp.internal().data());
        profileMark("momentum assembly");
        logSolve(UEqn->solve(linearSolver(U_->name()), gradp.internal()));
        fvOptions_->correct(*U_);
        profileMark("momentum solve");
    }
    solveEnergy(false);
    correctPressureOverset(*UEqn, d.getOrDefault<label>("nNonOrthogonalCorrectors", 0));
    profileMark("pressure correction");
    correctTurbulence(false);
    profileMark("turbulence");
}

void OverRhoSimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, label nNonOrthCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField& psi = thermo_->psi();

    // rAU = 1/A, A interpolated by its boundary evaluation; the boundary
    // values are 1/A of the owner.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernelORS(nc, A.data(), rAU.internal().data());
        rAU.evaluateBoundaries();
    }
    // rhorAUf = faceMask*interpolate(rho*rAU)
    fv::volScalarField rhorAU(ctx, "(rho*rAU)", scalar(0), "calculated");
    productKernelORS(nc, nb, rho_->internal().data(), rho_->boundary().data(), rAU.internal().data(),
                     rAU.boundary().data(), rhorAU.internal().data(), rhorAU.boundary().data());
    fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);
    scaleFacesKernelORS(ctx.nFaces(), faceMask_.data(), rhorAUf.values().data());

    // HbyA = constrainHbyA(cellMask*rAU*H, U, p), H interpolated.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        Array<Vec3> H = UEqn.H();
        overset_->interpolate(H.data());
        maskedHbyAKernelORS(v, cellMask_.data(), rAU.internal().data(), rAU.boundary().data(), H.data(),
                            HbyA.internal().data(), HbyA.boundary().data());
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            copyBoundaryKernelORS(pf.size(), pf.boundaryStart(), ub, hbb);
        }
    }

    // phiHbyA = interpolate(rho)*flux(HbyA)
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        const fv::surfaceScalarField fluxH = fv::fvc::flux(HbyA);
        phiHbyAKernelORS(v, rhof.values().data(), fluxH.values().data(), phiHbyA.values().data());
    }
    constrainPressureRho(p, phiHbyA, rhorAUf.values().data() + ni);
    const bool closedVolume = adjustMassFlux(phiHbyA);
    if (algorithmDict().getOrDefault<bool>("oversetAdjustPhi", false)) {
        overset_->adjustPhi(phiHbyA.values().data(), ni, log_);
    }

    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
    for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth) {
        fv::fvScalarMatrix pEqn(p);
        pEqn.addSource(divPhiHbyA.internal(), -1);
        pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(pName)));
        profileMark("pressure solve");
        if (nonOrth == nNonOrthCorr) {
            const auto fl = pEqn.flux();
            phiPlusKernelORS(v, phiHbyA.values().data(), fl.values().data(), phi_->values().data());
        }
    }

    // incompressible/continuityErrs.H on the mass flux.
    {
        const auto contErr = fv::fvc::div(*phi_);
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> q = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> e;
                e.v[0] = v.m.V[c];
                e.v[1] = v.m.V[c] * absORS(ce[c]);
                e.v[2] = v.m.V[c] * ce[c];
                return e;
            });
        scalar sums[3] = {q.v[0], q.v[1], q.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }

    // p.relax()
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, false);
        if (a >= 0 && pPrevIter_.size() == p.internal().size() && pPrevB_.size() == p.boundary().size())
            relaxField(p, pPrevIter_, pPrevB_, static_cast<scalar>(a));
    }

    // U = HbyA - rAU*cellMask*grad(p); U.correctBoundaryConditions()
    // interpolates U.
    {
        const auto gp = fv::fvc::grad(p, gradP);
        Array<Vec3> rhs(nb);
        correctUKernelORS(v, cellMask_.data(), HbyA.internal().data(), rAU.internal().data(), gp.internal().data(),
                          U.internal().data(), HbyA.boundary().data(), rAU.boundary().data(), gp.boundary().data(),
                          rhs.data());
        Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(rhs.data(), ub);
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }

    const bool pLimited = limitPressure();
    if (closedVolume) {
        // p += (initialMass - domainIntegrate(psi*p))/domainIntegrate(psi)
        fv::volScalarField psiP(ctx, "(psi*p)", scalar(0), "calculated");
        productKernelORS(nc, nb, psi.internal().data(), psi.boundary().data(), p.internal().data(), p.boundary().data(),
                         psiP.internal().data(), psiP.boundary().data());
        const scalar num1 = domainIntegrateORS(ctx, psiP.internal().data());
        const scalar den = domainIntegrateORS(ctx, psi.internal().data());
        const scalar shift = (initialMass_ - num1) / den;
        shiftKernelORS(nc, shift, p.internal().data());
        shiftKernelORS(nb, shift, p.boundary().data());
    }
    if (pLimited || closedVolume) p.correctBoundaryConditions();
    rhoFromThermo();
    const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), false);
    if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
        relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
}

}  // namespace vela::solvers
