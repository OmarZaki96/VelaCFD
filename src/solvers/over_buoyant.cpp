// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overBuoyantPimpleDyMFoam (OpenFOAM v1912): buoyantPimpleFoam on overset
// meshes (the movingBox tutorial).
//
// Each time step, on the first outer corrector:
//  - the mesh moves (dynamicOversetFvMesh with a solid-body motion), the
//    stencil is recomputed, U's boundary conditions are evaluated (which
//    interpolates U) and then every registered volume field and its old
//    level are interpolated in the interpolated cells, gh included (v1912
//    never recomputes gh on a moving mesh);
//  - cellMask is 0 in hole cells; rhoUf keeps its value on faces of the old
//    face mask and takes interpolate(rho U) elsewhere (and on boundary
//    faces); phi = (Sf & rhoUf) faceMask; U *= cellMask; phi relative to
//    the mesh motion;
// then the continuity equation, momentum and energy as buoyantPimpleFoam,
// and its pressure corrector with: A and rAU interpolated, H interpolated,
// the ddtCorr flux correction (with the old flux phi.oldTime(), not rhoUf)
// masked by the old face mask, no reference level on the p_rgh equation,
// U = cellMask (HbyA + rAU reconstruct(...)), rhoUf corrected, dpdt with
// the mesh-flux term and phi masked by the face mask at its end.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <ostream>
#include <stdexcept>
#include <string>

#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/buoyant.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

fv::volScalarField scalarTemp(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// out = a*b on cells and boundary faces.
void product(fv::volScalarField& out, const fv::volScalarField& a, const fv::volScalarField& b) {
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

// sum_c V_c f_c (fvc::domainIntegrate), all ranks.
scalar domainIntegrate(const fv::FvContext& ctx, const scalar* f) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return f[c] * m.V[c]; }));
}


bool allowOverset(bool allow) {
    allowOversetPatches(allow);
    return allow;
}

// rhoEqn rows: D = rDt V, S = rDt rho0 V0 - V div(phi). One kernel per
// time-step kind: nvcc 12.6.3 never finished this loop with the per-cell /
// uniform rDt choice (DdtCoeffs::cell) inside it.
void continuityKernel(const FvMeshView m, label nc, const scalar* rDtCells, scalar rDt, const scalar* r0,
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

void reciprocalKernelOB(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

// rhoUf = fmo rhoUf + (1 - fmo) rhoUfint on internal faces, rhoUfint on
// boundary faces; phi = (Sf & rhoUf) fm (zero on empty faces).
void blendRhoUfKernel(const fv::FvView v, const scalar* fmo, const scalar* fm, const Vec3* ri, Vec3* uf,
                      scalar* phi) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = f < v.m.nInternalFaces ? fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ri[f] : ri[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u) * fm[f];
        });
}

void scaleVecKernel(label n, const scalar* m, Vec3* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = m[i] * x[i]; });
}

void scaleKernelOB(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

// dynamicOversetFvMesh::interpolateFields visits the registered fields in
// hash-table order (Bob Jenkins' lookup3 hash of the name; the class lookup
// table of this case has 64 buckets). The first change of a field in a step
// stores its old level, so an old level X_0 visited BEFORE X is overwritten
// by the uninterpolated X afterwards: only an X_0 visited after X ends up
// interpolated (movingBox: K_0, p_0, h_0, U_0 are; rho_0, p_rgh_0 are not).
std::uint32_t rotl(std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }

// Little-endian word of up to 4 bytes of s from `at`.
std::uint32_t hashWord(const std::string& s, std::size_t at, std::size_t avail) {
    std::uint32_t v = 0;
    for (std::size_t k = 0; k < 4 && k < avail; ++k)
        v |= static_cast<std::uint32_t>(static_cast<unsigned char>(s[at + k])) << (8 * k);
    return v;
}

std::uint32_t lookup3Hash(const std::string& s) {
    std::uint32_t w[3];
    std::uint32_t a, b, c;
    a = b = c = 0xdeadbeefu + static_cast<std::uint32_t>(s.size());
    std::size_t i = 0, n = s.size();
    while (n > 12) {
        a += hashWord(s, i, 4);
        b += hashWord(s, i + 4, 4);
        c += hashWord(s, i + 8, 4);
        a -= c; a ^= rotl(c, 4); c += b;
        b -= a; b ^= rotl(a, 6); a += c;
        c -= b; c ^= rotl(b, 8); b += a;
        a -= c; a ^= rotl(c, 16); c += b;
        b -= a; b ^= rotl(a, 19); a += c;
        c -= b; c ^= rotl(b, 4); b += a;
        n -= 12;
        i += 12;
    }
    if (n == 0) return c;
    for (int k = 0; k < 3; ++k) w[k] = n > std::size_t(4 * k) ? hashWord(s, i + 4 * k, n - 4 * k) : 0;
    a += w[0];
    b += w[1];
    c += w[2];
    c ^= b; c -= rotl(b, 14);
    a ^= c; a -= rotl(c, 11);
    b ^= a; b -= rotl(a, 25);
    c ^= b; c -= rotl(b, 16);
    a ^= c; a -= rotl(c, 4);
    b ^= a; b -= rotl(a, 14);
    c ^= b; c -= rotl(b, 24);
    return c;
}

bool oldLevelInterpolated(const std::string& name) {
    constexpr std::uint32_t kBuckets = 64;
    // Same bucket: the field was registered first and comes first (two
    // newest-first bucket lists, the registry's and the lookup table's).
    return (lookup3Hash(name) & (kBuckets - 1)) <= (lookup3Hash(name + "_0") & (kBuckets - 1));
}

}  // namespace

// v2412 interpolates the registered fields in name order (csorted), so a
// field always comes before its old level and the old level is interpolated.
bool detail::oversetOldLevelInterpolated(const std::string& name) {
    return io::esiSince(2212) || oldLevelInterpolated(name);
}

OverBuoyantPimpleSolver::OverBuoyantPimpleSolver(const std::string& caseDir, std::ostream& log)
    : BuoyantPimpleSolver(caseDir, log, "", allowOverset(true), true) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overBuoyantPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    overset_ = detail::createCaseOverset(case_, *ctx_, startTimeName_);
    // createFields.H of overBuoyantPimpleDyMFoam: grad(p_rgh) instead of
    // grad(p).
    overset_->suppress("grad(p_rgh)");
    ctx_->setOverset(overset_);
    pcorrOversetRows_ = !io::esiSince(2212);
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    interpolatedCells_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    // kOmegaSST and realizableKE are validated here (movingBox) but not in
    // overPimpleDyMFoam, which shares the other checks.
    if (const std::string t = turbulence_->type(); t != "kOmegaSST" && t != "realizableKE")
        detail::refuseOversetTurbulence("overBuoyantPimpleDyMFoam", t);
    if (radiation_) io::refuse("radiation", "overBuoyantPimpleDyMFoam: radiation is not validated on overset meshes yet");
    if (!mrf_->empty()) io::refuse("MRF", "overBuoyantPimpleDyMFoam: MRF zones are not supported yet");
    if (thermo_->he().name() != "h")
        io::refuse("thermophysicalProperties", "overBuoyantPimpleDyMFoam: only sensibleEnthalpy is validated yet");
    // createDpdt.H on a dynamic mesh: dpdt is READ_IF_PRESENT (a restart
    // reads the written field instead of fvc::ddt(p)).
    if (dpdt_ && thermo_->dpdt() && case_.hasField("dpdt", startTimeName_)) {
        dpdtData_ = case_.readField("dpdt", startTimeName_);
        const fv::volScalarField f = makeVolField<scalar>(*ctx_, dpdtData_);
        linalg::copy(dpdt_->internal().span(), f.internal().cspan());
        linalg::copy(dpdt_->boundary().span(), f.boundary().cspan());
    }
    if (turbulence_->type() != "Stokes") {
        // The stencil exists before turbulence->validate() (createFields.H),
        // unbuilt in v2412 (see validateOnUnbuiltStencil).
        overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        detail::validateOnUnbuiltStencil(*ctx_, overset_, [&] { turbulence_->validate(); });
    }
}

OverBuoyantPimpleSolver::~OverBuoyantPimpleSolver() { ctx_->setOverset(nullptr); }

Array<scalar> OverBuoyantPimpleSolver::faceMask(const Array<scalar>& cellMask) const {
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

void OverBuoyantPimpleSolver::updateOverset(bool correctPhi) {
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
        if (oldLevelInterpolated(name)) interpLevels(t);
    };
    ov.interpolate(U_->internal().data());
    if (oldLevelInterpolated(U_->name())) {
        if (U_->oldTimeRef().size() >= nc) ov.interpolate(U_->oldTimeRef().data());
        interpLevels(U0_);
    }
    interp(*p_);
    interpOld(p_->name(), p0_);
    interp(*pt_);
    interpOld(pt_->name(), pt0_);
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
    interp(*gh_);
    if (alphat_) interp(*alphat_);
    if (correctPhi && divRhoU_.size() >= nc) ov.interpolate(divRhoU_.data());
    // The wall distance y is a registered field too (wallDist), so it is
    // interpolated after the motion recomputed it.
    if (const auto* sst = dynamic_cast<const models::KOmegaSST*>(turbulence_.get())) {
        if (sst->yCells().size() >= nc) ov.interpolate(const_cast<scalar*>(sst->yCells().data()));
    }
    detail::interpolateModelFields(ov, *turbulence_, nc);

    // setCellMask.H; the old mask is the previous step's (the current one
    // at the first step: cellMask.oldTime() is created then).
    Array<scalar> newMask(nc + ctx_->nGhosts());
    detail::oversetCellMask(nc + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), newMask.data(),
                            interpolatedCells_.data());
    cellMaskOld_ = masksSet_ ? std::move(cellMask_) : newMask.clone();
    cellMask_ = std::move(newMask);
    masksSet_ = true;

    const Array<scalar> fmo = faceMask(cellMaskOld_);
    const Array<scalar> fm = faceMask(cellMask_);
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
        blendRhoUfKernel(v, fmo.data(), fm.data(), ri.values().data(), Uf_.data(), phi_->values().data());
    }
    if (io::esiSince(2212)) {
        // v2412 correctRhoPhiFaceMask.H masks phi, then correctPhi.H adds
        // the pcorr flux unmasked (masked again at the end of pEqn); U is
        // not masked here.
        if (correctPhi) correctPhiAfterMotion();
        makeFluxRelative(*phi_);
        return;
    }
    // U *= cellMask (cells, and the boundary values that accept assignment).
    scaleVecKernel(nc, cellMask_.data(), U_->internal().data());
    {
        const std::vector<scalar> cm = cellMask_.toHost();
        std::vector<Vec3> ub = U_->boundary().toHost();
        const std::vector<label>& owner = polyMesh_->owner;
        const std::vector<label>& polyFace = ctx_->mesh().polyFaces();
        const label ni = ctx.nInternalFaces();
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
        (void)ni;
        if (changed) U_->boundary().assign(ub);
    }
    makeFluxRelative(*phi_);
}

void OverBuoyantPimpleSolver::solveContinuityOverset(bool finalIter) {
    // rhoEqn.H: rho carries the overset patch (its type wins over
    // calculated), so ddt(rho) + div(phi) = 0 is solved as a matrix with
    // the interpolation rows (solver rho / rhoFinal).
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
        continuityKernel(m, nc, k.rDtCells, k.rDt, r0, dp, D, S);
    }
    // OpenFOAM's calculated patches keep their values through the solve's
    // boundary evaluation; Vela's temporary rho resets them to its stored
    // (zero) value, so keep a copy for every non-overset patch.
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

void OverBuoyantPimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o,
                                                     bool ddtCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& pRgh = *p_;
    const std::string pName = pRgh.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField& psi = thermo_->psi();

    const scalar compressibility = domainIntegrate(ctx, psi.internal().data());
    const bool compressible = compressibility > scalar(1e-15);

    rhoFromThermo();
    fv::volScalarField psip0 = scalarTemp(ctx, "psip0");
    product(psip0, psi, *pt_);
    const bool v24 = io::esiSince(2212);
    // v2412: every field result is interpolated at the acceptors.
    if (v24) overset_->interpolateResult(psip0.internal().data());

    // rAU = 1/A (A interpolated by its boundary evaluation), then
    // mesh.interpolate(rAU).
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernelOB(nc, A.data(), rAU.internal().data());
        rAU.evaluateBoundaries();
        overset_->interpolateResult(rAU.internal().data());
        rAU.correctBoundaryConditions();
    }
    fv::volScalarField rhorAU = scalarTemp(ctx, "(rho*rAU)");
    product(rhorAU, *rho_, rAU);
    if (v24) overset_->interpolateResult(rhorAU.internal().data());
    const fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);

    // HbyA = constrainHbyA(rAU*H, U, p_rgh), H interpolated.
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
        if (v24) overset_->interpolateResult(hb);
        parallel_for(nb, VELA_LAMBDA(label b) { hbb[b] = rb[b] * ph[mv.owner[ni + b]]; });
        const Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            // v2412: an overset patch takes the cell's value.
            if (v24 && pf.type() == "overset") {
                const label b0 = pf.boundaryStart();
                parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = hb[mv.owner[ni + b0 + k]]; });
                continue;
            }
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phig = -rhorAUf*ghf*snGrad(rho)*magSf
    fv::surfaceScalarField phig(ctx, "phig", scalar(0));
    {
        const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(" + rho_->name() + ")"),
                                         schemes_.grad("grad(" + rho_->name() + ")"));
        const scalar* sr = snR.values().data();
        const scalar* rr = rhorAUf.values().data();
        const scalar* gf = ghf_->values().data();
        scalar* pg = phig.values().data();
        parallel_for(
            nf,
            VELA_LAMBDA(label f) { pg[f] = v.active(f) > 0 ? ((-rr[f] * gf[f]) * sr[f]) * mv.magSf[f] : scalar(0); });
    }
    // phiHbyA = flux(rho*HbyA) + phig (+ faceMaskOld*rhorAUf*ddtCorr(rho, U, phi))
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        fv::volVectorField rhoHbyA(ctx, "(rho*HbyA)", Vec3{}, "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Vec3* hc = HbyA.internal().data();
        const Vec3* hb = HbyA.boundary().data();
        Vec3* oc = rhoHbyA.internal().data();
        Vec3* ob = rhoHbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * hc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * hb[b]; });
        if (v24) {
            overset_->interpolateResult(oc);
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (pf.type() != "overset") continue;
                const label b0 = pf.boundaryStart();
                parallel_for(pf.size(), VELA_LAMBDA(label k) { ob[b0 + k] = oc[mv.owner[ni + b0 + k]]; });
            }
        }
        const fv::surfaceScalarField fl = fv::fvc::flux(rhoHbyA);
        const scalar* a = fl.values().data();
        const scalar* pg = phig.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? a[f] + pg[f] : scalar(0); });
    }
    // v2412's overBuoyantPimpleDyMFoam pEqn has no ddtCorr.
    if (ddtCorr && !v24) {
        const Array<scalar> fmo = faceMask(cellMaskOld_);
        addRhoDdtCorr(rhorAUf, phiHbyA, fmo.data(), true);
    }

    constrainPressureRho(pRgh, phiHbyA, rhorAUf.values().data() + ni);

    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
    Array<scalar> ddtRho, corrDiag, corrSource;
    pressureDdtTerms(ddtRho, corrDiag, corrSource);

    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn(pRgh);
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
        pEqn -= fv::fvm::laplacian(rhorAUf, pRgh, lapS, gradP);
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner = o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        if (!finalNonOrth) continue;
        auto fl = pEqn.flux();
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
        }
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, o.finalOuter);
        if (alpha >= 0 && alpha != 1) io::refuse("overset", "overBuoyantPimpleDyMFoam: p_rgh field relaxation");
        // U = cellMask (HbyA + rAU reconstruct((phig + flux)/rhorAUf))
        fv::surfaceScalarField q(ctx, "(phig+flux)/rhorAUf");
        {
            scalar* qo = q.values().data();
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* ra = rhorAUf.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) > 0 ? (pg[f] + b[f]) / ra[f] : scalar(0); });
        }
        // reconstruct's own correctBoundaryConditions interpolates rec.
        auto rec = fv::fvc::reconstruct(q);
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAU.internal().data();
            const Vec3* rc = rec.internal().data();
            const scalar* cm = cellMask_.data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = cm[c] * (hb[c] + r[c] * rc[c]); });
            if (v24) {
                // cellMask*(HbyA + rAU*rec): one pass per operation.
                parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = r[c] * rc[c]; });
                overset_->interpolateResult(ui);
                parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + ui[c]; });
                overset_->interpolateResult(ui);
                parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = cm[c] * ui[c]; });
                overset_->interpolateResult(ui);
            }
            // The boundary values of the product that accept assignment.
            Array<Vec3> rhs(nb);
            Vec3* rv = rhs.data();
            const Vec3* hbb = HbyA.boundary().data();
            const scalar* rb = rAU.boundary().data();
            const Vec3* rcb = rec.boundary().data();
            parallel_for(nb, VELA_LAMBDA(label b) { rv[b] = cm[mv.owner[ni + b]] * (hbb[b] + rb[b] * rcb[b]); });
            Vec3* ub = U.boundary().data();
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
                pf.assign(rhs.data(), ub);
            }
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
        updateK();
    }

    // v2412 decomposed: p_rgh keeps the processor values of its solve (the
    // hole copy is not exchanged), and OpenFOAM's field algebra computes a
    // result's processor values from its operands' processor values, so p,
    // its closed-domain shift and p_rgh = p - rho*gh carry them along. They
    // stay until p_rgh's next evaluation: without them the processor values
    // miss the level shifts and grad(p_rgh) jumps at the cut.
    static const bool heldAlgebra = [] {
        const char* e = std::getenv("VELA_OVERSET_HELD_PRESSURE");  // "0": gate control, exchange instead
        return !(e && std::string(e) == "0");
    }();
    const label g0 = nc + ctx.processorGhostStart(), ng = ctx.nProcessorGhosts();
    const auto heldResult = [&](fv::volScalarField& out, const fv::volScalarField& a, scalar sign) {
        // out = a + sign*rho*gh on the processor values, kept as computed.
        scalar* o = out.internal().data();
        const scalar* x = a.internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* g = gh_->internal().data();
        parallel_for(ng, VELA_LAMBDA(label k) {
            const label j = g0 + k;
            o[j] = sign > 0 ? x[j] + r[j] * g[j] : x[j] - r[j] * g[j];
        });
        out.holdProcessorGhostsAsComputed();
    };
    const auto shiftHeld = [&](scalar shift) {
        // p += shift: the kept processor values shift too.
        if (!heldAlgebra || !pt_->ghostsHeldAtOwn()) return;
        scalar* o = pt_->internal().data();
        parallel_for(ng, VELA_LAMBDA(label k) { o[g0 + k] += shift; });
        pt_->holdProcessorGhostsAsComputed();
    };

    // p = p_rgh + rho*gh
    updateStaticPressure(false);
    if (v24) {
        // rho*gh, then the sum: one pass each.
        Array<scalar> t(nc);
        scalar* tp = t.data();
        const scalar* ri = rho_->internal().data();
        const scalar* gi = gh_->internal().data();
        const scalar* pr = pRgh.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = ri[c] * gi[c]; });
        overset_->interpolateResult(tp);
        scalar* pi = pt_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = pr[c] + tp[c]; });
        overset_->interpolateResult(pi);
    }
    if (v24 && heldAlgebra && ng > 0 && pRgh.ghostsHeldAtOwn()) heldResult(*pt_, pRgh, 1);
    solveContinuityOverset(o.finalOuter);
    compressibleContinuityErrors();
    if (pRgh.needReference()) {
        if (!compressible) {
            const scalar shift = pRefValue_ - cellValue(*pt_, pRefCell_);
            shiftThermoPressure(shift);
            if (v24) shiftHeld(shift);
        } else {
            fv::volScalarField psiP = scalarTemp(ctx, "(psi*p)");
            product(psiP, psi, *pt_);
            if (v24) overset_->interpolateResult(psiP.internal().data());
            const scalar shift = (initialMass_ - domainIntegrate(ctx, psiP.internal().data())) / compressibility;
            shiftThermoPressure(shift);
            if (v24) shiftHeld(shift);
            correctThermoRho(psip0, false);  // thermo.correctRho(psi*p - psip0): no limits
            rhoFromThermo();
            pRghFromP();
            if (v24) {
                // p - rho*gh: one pass each.
                Array<scalar> t(nc);
                scalar* tp = t.data();
                const scalar* ri = rho_->internal().data();
                const scalar* gi = gh_->internal().data();
                const scalar* pi = pt_->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = ri[c] * gi[c]; });
                overset_->interpolateResult(tp);
                scalar* wi = pRgh.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { wi[c] = pi[c] - tp[c]; });
                overset_->interpolateResult(wi);
                if (heldAlgebra && ng > 0 && pt_->ghostsHeldAtOwn()) heldResult(pRgh, *pt_, -1);
            }
        }
    } else {
        correctThermoRho(psip0, false);  // thermo.correctRho(psi*p - psip0): no limits
    }
    rhoFromThermo();
    // v2412: the rho*U result is interpolated at the acceptors.
    correctRhoUf([this](Vec3* c) {
        if (io::esiSince(2212)) overset_->interpolateResult(c);
    });
    updateDpdt();
    const Array<scalar> fm = faceMask(cellMask_);
    scaleKernelOB(nf, fm.data(), phi_->values().data());
}

void OverBuoyantPimpleSolver::stepOverset() {
    clearSolverRecords();
    // divrhoU on the mesh before the move (v2412 correctPhi).
    if (io::esiSince(2212) && algorithmDict().getOrDefault<bool>("correctPhi", true)) storeDivRhoU();
    storeOldTimesRho();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool ddtCorr = d.getOrDefault<bool>("ddtCorr", true);
    // createDyMControls.H: correctPhi defaults to mesh.dynamic() in v2412.
    const bool correctPhi = d.getOrDefault<bool>("correctPhi", io::esiSince(2212));
    if (correctPhi && !io::esiSince(2212))
        io::refuse("overset", "overBuoyantPimpleDyMFoam: correctPhi is not supported yet");
    if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false))
        io::refuse("overset", "overBuoyantPimpleDyMFoam: moveMeshOuterCorrectors is not supported");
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
        if (outer == 1) solveContinuityOverset(final);  // rhoEqn.H
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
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

int OverBuoyantPimpleSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberRho(mean, co);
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

void OverBuoyantPimpleSolver::addWriteData(std::vector<io::FieldData>& data) const {
    detail::writeOversetFields(*ctx_, *overset_, data);
    // createDpdt.H: on a dynamic mesh dpdt is AUTO_WRITE (with dpdt on).
    if (dpdt_ && thermo_->dpdt()) data.push_back(toFieldData(*dpdt_, dimensions(1, -1, -3)));
}

}  // namespace vela::solvers
