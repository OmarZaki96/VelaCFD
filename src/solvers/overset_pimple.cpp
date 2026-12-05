// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overPimpleDyMFoam (OpenFOAM v1912): pimpleFoam on overset meshes.
//
// Each time step:
//  - the mesh moves (dynamicOversetFvMesh with a solid-body motion), the
//    inverseDistance stencil is recomputed and U and p are interpolated
//    in their interpolated cells;
//  - cellMask is 0 in hole cells, 1 elsewhere, faceMask its face minimum
//    (localMin); Uf keeps its value on faces of the old mask and takes
//    interpolate(U) on the others, phi = (Sf & Uf) faceMask, relative to
//    the mesh motion;
//  - PISO/PIMPLE as pimpleFoam with: rAU interpolated in the interpolated
//    cells, the ddtCorr flux correction masked by the old face mask, the
//    pressure equation solved with the overset rows (vela/fv/overset.hpp),
//    U = cellMask (HbyA - rAU grad p) followed by its interpolation, and
//    phi masked after each corrector.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/values.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmallOverset = scalar(1e-15);

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

void cellMaskKernel(label n, const label* types, scalar* mask, scalar* interp) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            mask[c] = types[c] == overset::hole ? scalar(0) : scalar(1);
            interp[c] = types[c] == overset::interpolated ? scalar(0) : scalar(1);
        });
}

void faceMaskKernel(const fv::FvView v, const scalar* cm, scalar* fm) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            const scalar o = cm[v.m.owner[f]];
            fm[f] = f < v.m.nInternalFaces ? minS(o, cm[v.m.neighbour[f]]) : o;
        });
}

// Uf = faceMaskOld Uf + (1 - faceMaskOld) interpolate(U); phi = (Sf & Uf)
// faceMask (zero on empty faces).
void blendUfKernel(const fv::FvView v, const scalar* fmo, const scalar* fm, const Vec3* ui, Vec3* uf, scalar* phi) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ui[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u) * fm[f];
        });
}

void scaleKernel(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

void courantSumKernel(const fv::FvView v, const scalar* phi, const scalar* fm, scalar* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(fm ? fm[f] * phi[f] : phi[f]);
            }
            out[c] = s;
        });
}

void reciprocalKernel(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

// HbyA = rAU H; boundary rAU_b H_owner (OpenFOAM: H extrapolated, rAU's
// boundary from before the interpolation).
void hbyaKernel(const fv::FvView v, const scalar* ri, const scalar* rb, const Vec3* h, Vec3* hb, Vec3* hbb) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { hb[c] = ri[c] * h[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) { hbb[b] = rb[b] * h[v.m.owner[v.m.nInternalFaces + b]]; });
}

void copyBoundaryKernel(label n, label b0, const Vec3* src, Vec3* dst) {
    parallel_for(n, VELA_LAMBDA(label k) { dst[b0 + k] = src[b0 + k]; });
}

// ddtCorr of a moving mesh (Euler, fvcDdtUfCorr) times rAUf and the old face
// mask: rAUf fmo coeff (phiUf0 - Sf & U0_f)/dt with phiUf0 = Sf & Uf.oldTime.
void ddtCorrKernel(const fv::FvView v, const Vec3* uf0, const Vec3* uo, const Vec3* uob, const scalar* ri,
                   const scalar* rb, const scalar* fmo, const scalar* fixMask, scalar rDt, scalar* ph) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            const scalar a = v.active(f);
            if (a == 0) return;
            const Vec3 Sf = v.m.Sf[f];
            const scalar phiUf0 = dot(Sf, uf0[f]);
            Vec3 u0;
            scalar r;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                const label P = v.m.owner[f], N = v.m.neighbour[f];
                u0 = w * uo[P] + (scalar(1) - w) * uo[N];
                r = w * ri[P] + (scalar(1) - w) * ri[N];
            } else {
                const label b = f - v.m.nInternalFaces;
                u0 = uob[b];
                r = rb[b];
            }
            const scalar corr = phiUf0 - dot(Sf, u0);
            scalar coeff = scalar(1) - minS(absS(corr) / (absS(phiUf0) + kSmallOverset), scalar(1));
            if (f >= v.m.nInternalFaces) coeff *= fixMask[f - v.m.nInternalFaces];
            ph[f] += r * fmo[f] * coeff * rDt * corr;
        });
}

// U = cellMask (HbyA - rAU grad p): internal, and the right-hand side on
// the boundary faces (cellMask's boundary is its owner value).
void correctUKernel(const fv::FvView v, const scalar* cm, const Vec3* hb, const scalar* ri, const Vec3* g, Vec3* u,
                    const Vec3* hbb, const scalar* rb, const Vec3* gb, Vec3* rhs) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { u[c] = cm[c] * (hb[c] - ri[c] * g[c]); });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            rhs[b] = cm[v.m.owner[v.m.nInternalFaces + b]] * (hbb[b] - rb[b] * gb[b]);
        });
}

void negScaleKernel(label n, const scalar* m, Vec3* g) {
    parallel_for(n, VELA_LAMBDA(label c) { g[c] = -m[c] * g[c]; });
}

void phiMinusKernel(label n, const scalar* a, const scalar* b, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label f) { out[f] = a[f] - b[f]; });
}

overset::InverseDistanceSettings readOversetSettings(const io::Dictionary& schemes) {
    const io::Dictionary* d = schemes.findDict("oversetInterpolation");
    if (!d) throw std::runtime_error("system/fvSchemes: no oversetInterpolation dictionary");
    const std::string method = d->get<std::string>("method");
    if (method != "inverseDistance") {
        io::refuse("overset", d->path() + "/method: " + method + " is not supported yet (inverseDistance is)");
    }
    overset::InverseDistanceSettings s;
    s.layerRelax = d->getOrDefault<scalar>("layerRelax", 1);
    s.tolerance = d->getOrDefault<scalar>("tolerance", 1e-10);
    if (d->found("searchBox")) {
        io::TokenStream ts(d->lookupStream("searchBox"), d->path() + "/searchBox");
        io::readValue(ts, s.searchBoxMin);
        io::readValue(ts, s.searchBoxMax);
        ts.expectEnd();
        s.hasSearchBox = true;
    }
    if (d->found("searchBoxDivisions")) {
        const Vec3 n = d->get<Vec3>("searchBoxDivisions");
        s.hasSearchBoxDivisions = true;
        s.searchBoxDivisions = {static_cast<label>(n.x), static_cast<label>(n.y), static_cast<label>(n.z)};
    }
    d->findEntry("holeLayers");
    d->findEntry("useLayer");
    return s;
}

// phi[faces[i]] *= s[i] (oversetAdjustPhi's second pass).
void scaleFacesKernel(label n, const label* faces, const scalar* s, scalar* phi) {
    parallel_for(n, VELA_LAMBDA(label i) { phi[faces[i]] *= s[i]; });
}

// The scalar fields of the momentum transport models (findField names).
constexpr const char* kModelFields[] = {"nut", "k", "epsilon", "omega", "nuTilda", "v2", "f", "kl", "kt", "phit"};

}  // namespace

OversetPimpleSolver::OversetPimpleSolver(const std::string& caseDir, std::ostream& log)
    : PimpleSolver(caseDir, log, [] {
          allowOversetPatches(true);
          Setup s;
          s.movingMesh = true;
          s.overset = true;
          return s;
      }()) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    const io::Dictionary& schemes = case_.fvSchemes();
    if (schemes.found("oversetInterpolationRequired")) {
        io::refuse("overset", "system/fvSchemes/oversetInterpolationRequired is not supported yet");
    }
    const overset::InverseDistanceSettings settings = readOversetSettings(schemes);
    const io::FieldData z = case_.readField("zoneID", startTimeName_);
    const std::vector<double> zv = z.internalValues(static_cast<std::size_t>(ctx_->nCells()));
    std::vector<label> zoneID(zv.size());
    for (std::size_t i = 0; i < zv.size(); ++i) zoneID[i] = static_cast<label>(std::lround(zv[i]));
    overset_ = std::make_shared<fv::Overset>(*ctx_, std::move(zoneID), settings);
    // overPimpleDyMFoam's createFields.H.
    for (const char* n : {"HbyA", "grad(p)", "surfaceIntegrate(phi)", "surfaceIntegrate(phiHbyA)", "cellMask",
                          "cellDisplacement", "interpolatedCells", "cellInterpolationWeight"}) {
        overset_->suppress(n);
    }
    // Vela's names of fvc::div(phi) and fvc::div(phiHbyA) (OpenFOAM's
    // surfaceIntegrate(...) fields above).
    overset_->suppress("div(phi)");
    overset_->suppress("div(phiHbyA)");
    if (const io::Dictionary* sup = schemes.findDict("oversetInterpolationSuppressed")) {
        for (const std::string& k : sup->keys()) overset_->suppress(k);
    }
    ctx_->setOverset(overset_);
    // Before the first move every cell is calculated (no stencil yet).
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n), scalar(1)));
    interpolatedCells_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n), scalar(1)));
    {
        const std::string t = turbulence_->type();
        if (t != "Stokes" && t != "kEpsilon") {
            io::refuse("overset", "overPimpleDyMFoam: turbulence model " + t +
                                      " is not validated on overset meshes yet (laminar and kEpsilon are)");
        }
    }
    if (turbulence_->type() != "Stokes") {
        // OpenFOAM builds the stencil of the initial mesh on first use:
        // turbulence->validate()'s nut.correctBoundaryConditions() already
        // interpolates nut in the interpolated cells.
        overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        turbulence_->validate();
    }
}

OversetPimpleSolver::~OversetPimpleSolver() { ctx_->setOverset(nullptr); }

Array<scalar> OversetPimpleSolver::faceMask(const Array<scalar>& cellMask) const {
    const fv::FvView v = ctx_->view();
    Array<scalar> fm(v.m.nFaces);
    faceMaskKernel(v, cellMask.data(), fm.data());
    return fm;
}

void OversetPimpleSolver::updateOverset() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const MeshGeometry g = computeGeometry(*movedMesh_);
    overset_->update(*movedMesh_, g);
    const overset::CellCellStencil& st = overset_->stencil();
    {
        const std::vector<label>& own = movedMesh_->owner;
        const std::vector<label>& nei = movedMesh_->neighbour;
        const std::vector<label>& ct = st.cellTypes;
        const std::vector<label>& zone = overset_->zoneID();
        fringeFaces_.clear();
        fringeZone_.clear();
        fringeSign_.clear();
        for (label f = 0; f < static_cast<label>(nei.size()); ++f) {
            const label to = ct[own[f]], tn = ct[nei[f]];
            const bool ownCalc = to == overset::calculated && tn == overset::interpolated;
            const bool neiCalc = to == overset::interpolated && tn == overset::calculated;
            if (!ownCalc && !neiCalc) continue;
            fringeFaces_.push_back(f);
            fringeSign_.push_back(ownCalc ? 1 : -1);
            fringeZone_.push_back(zone[own[f]]);
        }
        fringeFacesD_.assign(fringeFaces_);
    }
    log_ << "inverseDistance : detected " << st.nZones << " mesh regions\n";
    log_ << "Overset analysis : nCells : " << nc << "\n"
         << "    calculated   : " << st.count(overset::calculated) << "\n"
         << "    interpolated : " << st.count(overset::interpolated) << "\n"
         << "    hole         : " << st.count(overset::hole) << "\n\n";

    // dynamicMotionSolverListFvMesh::update ends with
    // U.correctBoundaryConditions(): with the stencil already moved (a mesh
    // object updated by movePoints), it interpolates U and evaluates its
    // boundary. The old-time U was stored before that.
    U_->correctBoundaryConditions();
    // dynamicOversetFvMesh::interpolateFields: all registered fields' values
    // (not their boundaries), U a second time, U_0 and p once.
    overset_->interpolate(U_->internal().data());
    overset_->interpolate(U_->oldTimeRef().data());
    overset_->interpolate(p_->internal().data());
    interpolateModelFields();

    // setCellMask.H / setInterpolatedCells.H; the old mask is the previous
    // step's (the current one at the first step).
    Array<scalar> newMask(nc);
    cellMaskKernel(nc, overset_->cellTypes().data(), newMask.data(), interpolatedCells_.data());
    cellMaskOld_ = masksSet_ ? std::move(cellMask_) : newMask.clone();
    cellMask_ = std::move(newMask);
    masksSet_ = true;

    const Array<scalar> fmo = faceMask(cellMaskOld_);
    const Array<scalar> fm = faceMask(cellMask_);
    courantMask_ = fm.clone();
    const auto Ui = fv::fvc::interpolate(*U_);
    blendUfKernel(v, fmo.data(), fm.data(), Ui.values().data(), Uf_.data(), phi_->values().data());
    makeRelative(*phi_);
}

void OversetPimpleSolver::solveMomentumOverset(fv::fvVectorMatrix& UEqn, bool finalIter) {
    auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    negScaleKernel(ctx_->nCells(), cellMask_.data(), gradp.internal().data());
    const std::string name = finalIter ? U_->name() + "Final" : U_->name();
    logSolve(UEqn.solve(linearSolver(name), gradp.internal()));
    fvOptions_->correct(*U_);
}

void OversetPimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, bool finalInner, label nNonOrthCorr,
                                                 bool ddtCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const fv::GradScheme gradS = schemes_.grad("grad(p)");

    // rAU = 1/A; its boundary from these values; then mesh.interpolate(rAU)
    // in the interpolated cells.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        // A(U): its correctBoundaryConditions interpolates; rAU's boundary
        // values are those of 1/A on the non-overset patches.
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernel(nc, A.data(), rAU.internal().data());
        rAU.evaluateBoundaries();
        // mesh.interpolate(rAU): interpolate, then correctBoundaryConditions
        // (which interpolates again, rAU having overset patches).
        overset_->interpolate(rAU.internal().data());
        rAU.correctBoundaryConditions();
    }

    // HbyA = constrainHbyA(rAU H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        // H(U): its correctBoundaryConditions interpolates.
        Array<Vec3> H = UEqn.H();
        overset_->interpolate(H.data());
        if (time_->writeTime()) {
            lastH_ = std::make_unique<fv::volVectorField>(ctx, "H", Vec3{}, "zeroGradient");
            lastH_->internal().assign(H.toHost());
            lastH_->evaluateBoundaries();
        }
        hbyaKernel(v, rAU.internal().data(), rAU.boundary().data(), H.data(), HbyA.internal().data(),
                   HbyA.boundary().data());
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty()) continue;
            copyBoundaryKernel(pf.size(), pf.boundaryStart(), ub, hbb);
        }
    }

    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    if (time_->writeTime()) {
        lastRAU_ = std::make_unique<fv::volScalarField>(ctx, "rAU", scalar(0), "zeroGradient");
        linalg::copy(lastRAU_->internal().span(), rAU.internal().cspan());
        linalg::copy(lastRAU_->boundary().span(), rAU.boundary().cspan());
        lastHbyA_ = std::make_unique<fv::volVectorField>(ctx, "HbyA", Vec3{}, "zeroGradient");
        lastHbyA_->internal().assign(HbyA.internal().toHost());
        lastHbyA_->boundary().assign(HbyA.boundary().toHost());
    }
    if (ddtCorr) {
        const fv::DdtScheme ddtU = schemes_.ddt("ddt(" + U.name() + ")");
        if (ddtU.kind != fv::DdtScheme::Kind::Euler) {
            io::refuse("overset", "overPimpleDyMFoam: ddtCorr is implemented for ddt(U) Euler only");
        }
        Array<scalar> fixMask(std::vector<scalar>(static_cast<std::size_t>(nb), scalar(1)));
        {
            std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(1));
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (!pf.fixesValue()) continue;
                for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
            }
            fixMask.assign(h);
        }
        const Array<scalar> fmo = faceMask(cellMaskOld_);
        ddtCorrKernel(v, UfOld_.data(), U.oldTime().data(), UoldB_.data(), rAU.internal().data(),
                      rAU.boundary().data(), fmo.data(), fixMask.data(),
                      scalar(1) / static_cast<scalar>(time_->deltaT()), phiHbyA.values().data());
    }

    if (p.needReference()) {
        makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        makeRelative(phiHbyA, -1);
    }

    if (adjustFringe_) {
        makeRelative(phiHbyA);
        oversetAdjustPhi(phiHbyA);
        makeRelative(phiHbyA, -1);
    }

    fv::volScalarField rAUf(ctx, "rAUf", scalar(0), "zeroGradient");
    linalg::copy(rAUf.internal().span(), rAU.internal().cspan());
    linalg::copy(rAUf.boundary().span(), rAU.boundary().cspan());
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf,p)");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrthCorr;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(rAUf, p, lapS, gradS) == divPhiHbyA.internal();
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? "pFinal" : "p")));
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            phiMinusKernel(nf, phiHbyA.values().data(), fl.values().data(), phi_->values().data());
        }
    }

    // continuityErrs.H: interpolatedCells cellMask div(phi).
    {
        auto contErr = fv::fvc::div(*phi_);
        scaleKernel(nc, interpolatedCells_.data(), contErr.internal().data());
        scaleKernel(nc, cellMask_.data(), contErr.internal().data());
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> t;
                t.v[0] = v.m.V[c];
                t.v[1] = v.m.V[c] * absS(ce[c]);
                t.v[2] = v.m.V[c] * ce[c];
                return t;
            });
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * r.v[1] / r.v[0], gl = dt * r.v[2] / r.v[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }
    if (time_->writeTime()) {
        lastPhiHbyA_ = std::make_unique<fv::surfaceScalarField>(ctx, "phiHbyA");
        linalg::copy(lastPhiHbyA_->values().span(), phiHbyA.values().cspan());
    }
    {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", "p", finalInner);
        if (alpha >= 0 && alpha != 1) io::refuse("overset", "overPimpleDyMFoam: pressure field relaxation");
    }

    // U = cellMask (HbyA - rAU grad p), then its boundary conditions (which
    // interpolate the interpolated cells).
    {
        const auto gp = fv::fvc::grad(p, gradS);
        Array<Vec3> rhs(nb);
        correctUKernel(v, cellMask_.data(), HbyA.internal().data(), rAU.internal().data(), gp.internal().data(),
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
    correctUf();
    makeRelative(*phi_);
    const Array<scalar> fm = faceMask(cellMask_);
    scaleKernel(nf, fm.data(), phi_->values().data());
}

void OversetPimpleSolver::interpolateModelFields() {
    // The momentum transport model's registered fields (OpenFOAM
    // interpolates every volField in the registry), and their old-time
    // values where the model has them (k_0, epsilon_0; nut has none).
    const label n = ctx_->nCells();
    for (const char* name : kModelFields) {
        const fv::volScalarField* f = turbulence_->findField(name);
        if (!f) continue;
        auto& m = const_cast<fv::volScalarField&>(*f);
        overset_->interpolate(m.internal().data());
        if (m.oldTimeRef().size() == n) overset_->interpolate(m.oldTimeRef().data());
    }
}

void OversetPimpleSolver::oversetAdjustPhi(fv::surfaceScalarField& phi) const {
    // Coupled patches are refused on overset meshes, so only internal faces
    // can be fringe faces (OpenFOAM's swapBoundaryCellList gives a plain
    // boundary face its own cell's type).
    const label nIn = ctx_->nInternalFaces();
    const std::vector<scalar> ph = phi.values().toHost();
    label nZones = 0;
    for (label z : overset_->zoneID()) nZones = std::max(nZones, z + 1);
    std::vector<scalar> massIn(static_cast<std::size_t>(nZones), scalar(0));
    std::vector<scalar> massOut(static_cast<std::size_t>(nZones), scalar(0));
    const std::size_t nF = fringeFaces_.size();
    for (std::size_t i = 0; i < nF; ++i) {
        const scalar flux = fringeSign_[i] * ph[fringeFaces_[i]];
        if (flux < 0)
            massIn[fringeZone_[i]] -= flux;
        else
            massOut[fringeZone_[i]] += flux;
    }
    // sum(mag(phi)): the internal faces.
    scalar total = 0;
    for (label f = 0; f < nIn; ++f) total += std::abs(ph[f]);
    total = scalar(1e-300) + total;  // VSMALL + sum(mag(phi))
    std::vector<scalar> corr(static_cast<std::size_t>(nZones), scalar(1));
    for (label z = 0; z < nZones; ++z) {
        const scalar mo = std::abs(massOut[z]);
        if (mo > scalar(1e-300) && mo / total > scalar(1e-15)) {
            corr[z] = massIn[z] / massOut[z];
        } else if (std::abs(massIn[z]) / total > scalar(1e-8)) {
            log_ << "--> VelaCFD warning: oversetAdjustPhi: continuity error cannot be removed by adjusting the flow "
                    "at fringe faces (zone "
                 << z << ")\n";
        }
    }
    std::vector<scalar> scale(nF);
    for (std::size_t i = 0; i < nF; ++i) {
        const scalar flux = fringeSign_[i] * ph[fringeFaces_[i]];
        const scalar r = std::sqrt(corr[fringeZone_[i]]);
        scale[i] = flux < 0 ? scalar(1) / r : r;
    }
    if (nF == 0) return;
    Array<scalar> scaleD;
    scaleD.assign(scale);
    scaleFacesKernel(static_cast<label>(nF), fringeFacesD_.data(), scaleD.data(), phi.values().data());
}

void OversetPimpleSolver::courantNumber(scalar& meanCo, scalar& maxCo) const {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const scalar* phi = phi_->values().data();
    const scalar* fm = masksSet_ ? courantMask_.data() : nullptr;
    Array<scalar> sumPhi(nc);
    courantSumKernel(v, phi, fm, sumPhi.data());
    overset_->interpolate(sumPhi.data());
    const std::vector<scalar> s = sumPhi.toHost();
    const std::vector<scalar>& V = ctx_->mesh().hostGeometry().cellVolumes;
    scalar sumS = 0, sumV = 0, mx = 0;
    for (label c = 0; c < nc; ++c) {
        sumS += s[c];
        sumV += V[c];
        mx = std::max(mx, s[c] / V[c]);
    }
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sumS / sumV) * dt;
}

void OversetPimpleSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    const io::Dictionary& d = dict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool ddtCorr = d.getOrDefault<bool>("ddtCorr", true);
    if (d.getOrDefault<bool>("correctPhi", false)) {
        io::refuse("overset", "overPimpleDyMFoam: correctPhi is not supported yet");
    }
    if (d.getOrDefault<bool>("massFluxInterpolation", false)) {
        io::refuse("overset", "overPimpleDyMFoam: massFluxInterpolation is not supported yet");
    }
    adjustFringe_ = d.getOrDefault<bool>("oversetAdjustPhi", false);
    if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false)) {
        io::refuse("overset", "overPimpleDyMFoam: moveMeshOuterCorrectors is not supported");
    }
    d.findEntry("checkMeshCourantNo");

    // mesh.update(): move, new stencil, interpolated fields (the boundary
    // evaluations of the move do not interpolate yet).
    // overPimpleDyMFoam calls mesh.update() before the PIMPLE loop, outside
    // finalIteration: a motion solve uses the non-Final solver settings.
    overset_->setSolving(true);
    moveMesh(false, false);
    overset_->setSolving(false);
    updateOverset();

    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        auto UEqn = assembleMomentum(true, final);
        if (momentumPredictor) solveMomentumOverset(*UEqn, final);
        for (label corr = 1; corr <= nCorr; ++corr) {
            correctPressureOverset(*UEqn, final && corr == nCorr, nNonOrth, ddtCorr);
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            turbulence_->correct(final);
        }
    }
}

void OversetPimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    const overset::CellCellStencil& st = overset_->stencil();
    const label nc = ctx_->nCells();
    std::vector<scalar> types(static_cast<std::size_t>(nc), scalar(0)), zones(static_cast<std::size_t>(nc));
    if (!st.cellTypes.empty()) {
        for (label c = 0; c < nc; ++c) types[c] = static_cast<scalar>(st.cellTypes[c]);
    }
    for (label c = 0; c < nc; ++c) zones[c] = static_cast<scalar>(overset_->zoneID()[c]);
    const std::vector<fv::PatchFieldSpec<scalar>> none;
    const fv::volScalarField ct(*ctx_, "cellTypes", types, none);
    const fv::volScalarField zi(*ctx_, "zoneID", zones, none);
    data.push_back(toFieldData(ct, dimensions(0, 0, 0), "zeroGradient"));
    data.push_back(toFieldData(zi, dimensions(0, 0, 0), "zeroGradient"));
    if (lastH_) data.push_back(toFieldData(*lastH_, dimensions(0, 1, -2)));
    if (lastRAU_) data.push_back(toFieldData(*lastRAU_, dimensions(0, 0, 1)));
    if (lastHbyA_) data.push_back(toFieldData(*lastHbyA_, dimensions(0, 1, -1)));
    if (lastPhiHbyA_) data.push_back(toFieldData(*lastPhiHbyA_, dimensions(0, 3, -1)));
}

}  // namespace vela::solvers
