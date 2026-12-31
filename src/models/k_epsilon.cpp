// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Linear eddy-viscosity base and the standard k-epsilon model, following
// OpenFOAM v1912 kEpsilon, nutkWallFunction and epsilonWallFunction. All
// field work runs in device kernels.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <unordered_map>
#include <utility>

#include "../mesh/ncc/stitcher.hpp"
#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::assignBoundaryValues;
using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;
using detail::readModelField;

namespace {

// OpenFOAM ROOTVSMALL and GREAT.
constexpr scalar kRootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
constexpr scalar kGreatWf = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);

// nutUBlendedWallFunction::calcUTau on one face, from the wall nut nutw.
// ESI since v2206 (nutUBlendedWallFunction) bounds the log-law argument
// below by logFloor (1 + 1e-4); v1912 has no bound (logFloor 0).
VELA_HD inline scalar blendedUTau(scalar nutw, scalar nu, scalar magGradU, scalar magUp, scalar y, scalar nExp,
                                  scalar kappa, scalar E, scalar logFloor) {
    scalar ut = std::sqrt((nutw + nu) * magGradU);
    if (std::abs(ut) > kRootVSmall) {
        scalar error = kGreatWf;
        int iter = 0;
        while (iter++ < 10 && error > scalar(0.001)) {
            const scalar yPlus = y * ut / nu;
            const scalar uTauVis = magUp / yPlus;
            const scalar Ey = E * yPlus;
            const scalar uTauLog = kappa * magUp / std::log(logFloor > 0 && Ey < logFloor ? logFloor : Ey);
            const scalar utNew = std::pow(std::pow(uTauVis, nExp) + std::pow(uTauLog, nExp), scalar(1.0) / nExp);
            error = std::abs(ut - utNew) / (ut + kRootVSmall);
            ut = scalar(0.5) * (ut + utNew);
        }
    }
    return ut;
}

// nutUSpaldingWallFunction::calcUTau on one face, from the wall nut nutw:
// Spalding's law y+ = u+ + (exp(kappa u+) - 1 - kappa u+ - (kappa u+)^2/2
// - (kappa u+)^3/6)/E solved for u_tau by Newton's method.
// tol: the patch's tolerance (0.01 by default); err (if given) gets the
// last relative change (0 when no iteration ran).
VELA_HD inline scalar spaldingUTau(scalar nutw, scalar nu, scalar magGradU, scalar magUp, scalar y, label maxIter,
                                   scalar kappa, scalar E, scalar tol = scalar(0.01), scalar* errOut = nullptr) {
    scalar ut = std::sqrt((nutw + nu) * magGradU);
    scalar uTau = 0;
    if (errOut) *errOut = 0;
    if (kRootVSmall < ut) {
        label iter = 0;
        scalar err;
        do {
            const scalar kUu = minS(kappa * magUp / ut, scalar(50));
            const scalar fkUu = std::exp(kUu) - 1 - kUu * (1 + scalar(0.5) * kUu);
            const scalar fn = -ut * y / nu + magUp / ut + (fkUu - kUu * kUu * kUu / scalar(6)) / E;
            const scalar df = y / nu + magUp / (ut * ut) + kUu * fkUu / (E * ut);
            const scalar utNew = ut + fn / df;
            err = std::abs((ut - utNew) / ut);
            ut = utNew;
        } while (ut > kRootVSmall && err > tol && ++iter < maxIter);
        uTau = maxS(scalar(0), ut);
        if (errOut) *errOut = err;
    }
    return uTau;
}

}  // namespace

// ================================================================ base

EddyViscosity::EddyViscosity(const ModelContext& mc)
    : IncompressibleMomentumTransport(mc),
      nut_(readModelField(mc, "nut", nutData_)),
      nuEff_(mc.U.context(), "nuEff", mc.nu, "calculated"),
      mc_(mc),
      polyMesh_(mc.polyMesh),
      rebuiltOnChangedMesh_(io::caseOverlay() != nullptr) {}

void EddyViscosity::updateNuEff() {
    const scalar nu = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    scalar* ei = nuEff_.internal().data();
    scalar* eb = nuEff_.boundary().data();
    parallel_for(nut_.internal().size(), VELA_LAMBDA(label c) { ei[c] = ni[c] + (vc ? vc[c] : nu); });
    parallel_for(
        nut_.context().view().nActiveBoundaryFaces, VELA_LAMBDA(label b) { eb[b] = nb[b] + (vf ? vf[b] : nu); });
}

fv::volScalarField EddyViscosity::diffusivity(const std::string& name, scalar sigma) const {
    fv::volScalarField D(nut_.context(), name, fv::volScalarField::Unset{}, "calculated");
    const scalar nu = nu_, rs = scalar(1) / sigma;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    parallel_for(nut_.internal().size(), VELA_LAMBDA(label c) { di[c] = ni[c] * rs + (vc ? vc[c] : nu); });
    parallel_for(
        nut_.context().view().nActiveBoundaryFaces, VELA_LAMBDA(label b) { db[b] = nb[b] * rs + (vf ? vf[b] : nu); });
    const fv::Overset* ov = nut_.context().overset();
    if (io::esiSince(2212) && ov && !ov->solving() && svc_.rho()) {
        // v2412 overset (compressible): nut/sigma, nu = mu/rho and their sum
        // are each field results, interpolated at the acceptors.
        const label nc = nut_.internal().size();
        Array<scalar> q(nc);
        scalar* qp = q.data();
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = ni[c] * rs; });
        ov->interpolateResult(di);
        parallel_for(nc, VELA_LAMBDA(label c) { qp[c] = vc ? vc[c] : nu; });
        ov->interpolateResult(qp);
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = di[c] + qp[c]; });
        ov->interpolateResult(di);
    } else if (io::esiSince(2212) && ov && !ov->solving()) {
        // v2412 overset (incompressible): nut/sigma and the sum with nu are
        // field results. It matters where an acceptor's donor became an
        // acceptor at this mesh update: the update's single pass left the
        // first acceptor with the donor's old value.
        const label nc = nut_.internal().size();
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = ni[c] * rs; });
        ov->interpolateResult(di);
        parallel_for(nc, VELA_LAMBDA(label c) { di[c] = di[c] + (vc ? vc[c] : nu); });
        ov->interpolateResult(di);
    }
    return D;
}

fv::volScalarField EddyViscosity::scaledDiffusivity(const std::string& name, scalar s) const {
    fv::volScalarField D(nut_.context(), name, fv::volScalarField::Unset{}, "calculated");
    const scalar nu = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    parallel_for(nut_.internal().size(), VELA_LAMBDA(label c) { di[c] = s * (ni[c] + (vc ? vc[c] : nu)); });
    parallel_for(
        nut_.context().view().nActiveBoundaryFaces, VELA_LAMBDA(label b) { db[b] = s * (nb[b] + (vf ? vf[b] : nu)); });
    return D;
}

void EddyViscosity::rhoScale(Array<scalar>& a) const {
    const fv::volScalarField* rho = svc_.rho();
    if (!rho) return;
    const scalar* r = rho->internal().data();
    scalar* p = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label c) { p[c] = r[c] * p[c]; });
}

fv::volScalarField EddyViscosity::divU() const {
    if (const fv::surfaceScalarField* phiv = svc_.volumetricFlux()) {
        const scalar* m = svc_.volumetricMeshPhi();
        if (!m) return fv::fvc::div(*phiv);
        fv::surfaceScalarField phiAbs(nut_.context(), "phiAbs", scalar(0));
        const scalar* ph = phiv->values().data();
        scalar* o = phiAbs.values().data();
        parallel_for(nut_.context().nFaces(), VELA_LAMBDA(label f) { o[f] = ph[f] + m[f]; });
        return fv::fvc::div(phiAbs);
    }
    const fv::volScalarField* rho = svc_.rho();
    if (!rho) {
        // fvc::div(fvc::absolute(phi, U))
        const scalar* m = svc_.meshPhi();
        if (!m) return fv::fvc::div(phi_);
        const fv::FvContext& ctx = nut_.context();
        fv::surfaceScalarField phiAbs(ctx, "phiAbs", scalar(0));
        const scalar* ph = phi_.values().data();
        scalar* o = phiAbs.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = ph[f] + m[f]; });
        return fv::fvc::div(phiAbs);
    }
    // fvc::div(fvc::absolute(phi/fvc::interpolate(rho), U))
    const fv::FvContext& ctx = nut_.context();
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho);
    fv::surfaceScalarField phiv(ctx, "phiv", scalar(0));
    const fv::FvView v = ctx.view();
    const scalar* ph = phi_.values().data();
    const scalar* rf = rhof.values().data();
    scalar* o = phiv.values().data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? ph[f] / rf[f] : scalar(0); });
    if (const scalar* m = svc_.meshPhi()) parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] += m[f]; });
    return fv::fvc::div(phiv);
}

void EddyViscosity::updateBoundaryCoeffs(fv::volScalarField& psi) const {
    fv::PatchUpdateArgs args;
    args.phiBoundary = phi_.boundaryData();
    args.phiName = phi_.name().c_str();
    psi.updateCoeffs(args);
}

fv::fvScalarMatrix EddyViscosity::transportMatrix(fv::volScalarField& psi, const fv::volScalarField& D0,
                                                  const Array<label>* procFaces, const Array<scalar>* procD) const {
    const std::string n = psi.name();
    // Compressible: fvm::ddt(rho, psi) and laplacian(rho*D, psi).
    const fv::volScalarField* rho = svc_.rho();
    std::unique_ptr<fv::volScalarField> rhoD;
    if (rho) {
        rhoD = std::make_unique<fv::volScalarField>(D0.context(), "(rho*" + D0.name() + ")", scalar(0), "calculated");
        const scalar* rc = rho->internal().data();
        const scalar* rb = rho->boundary().data();
        const scalar* dc = D0.internal().data();
        const scalar* db = D0.boundary().data();
        scalar* oc = rhoD->internal().data();
        scalar* ob = rhoD->boundary().data();
        parallel_for(D0.internal().size(), VELA_LAMBDA(label c) { oc[c] = rc[c] * dc[c]; });
        parallel_for(D0.boundary().size(), VELA_LAMBDA(label b) { ob[b] = rb[b] * db[b]; });
        // v2412 overset: the rho*D result is interpolated at the acceptors.
        const fv::Overset* ov = D0.context().overset();
        if (io::esiSince(2212) && ov && !ov->solving()) ov->interpolateResult(oc);
        rhoD->updateGhosts();
    }
    const fv::volScalarField& D = rho ? *rhoD : D0;
    kLowReWallFunction(psi);
    const fv::DivScheme ds = schemes_.div("div(" + phi_.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    // psi is fixed while its matrix is assembled: convection and the
    // non-orthogonal laplacian correction share grad(psi).
    const fv::fvc::GradReuse reuse({&psi});
    fv::fvScalarMatrix M = fv::fvm::div(phi_, psi, ds, gs);
    // Steady solvers (SIMPLE) still take the time derivative when the
    // scheme is not steadyState (v1912's models always add fvm::ddt; with
    // Euler it acts as a relaxation by deltaT). The old level is the field
    // as the iteration found it, as OpenFOAM stores it at each time step.
    const bool steadyDdt = !svc_.transient() && schemes_.ddt(rho ? "ddt(rho," + n + ")" : "ddt(" + n + ")").kind !=
                                                    fv::DdtScheme::Kind::steadyState;
    if (steadyDdt) psi.storeOldTime();
    if (svc_.transient() || steadyDdt) {
        if (rho)
            svc_.addRhoDdt(M, psi);
        else
            M += fv::fvm::ddt(psi, static_cast<scalar>(svc_.deltaT()), schemes_.ddt("ddt(" + n + ")"),
                              static_cast<scalar>(svc_.deltaT0()));
    }
    const fv::LaplacianScheme ls = schemes_.laplacian("laplacian(" + D.name() + "," + n + ")");
    if (procFaces && procD && procFaces->size() > 0) {
        // The face value w D_P + (1 - w) D_patch on the processor faces
        // (rho: times the neighbour cell's density, its patch value), or
        // with Gauss harmonic 1/((1 - w)/D_P + w/D_patch).
        const bool harmonic = ls.harmonic;
        fv::surfaceScalarField gf = harmonic ? fv::fvc::interpolateHarmonic(D) : fv::fvc::interpolate(D);
        if (rho) const_cast<fv::volScalarField*>(rho)->updateGhosts();
        const FvMeshView mv = D.context().mesh().view();
        const label* pf = procFaces->data();
        const scalar* pd = procD->data();
        const scalar* dc = D.internal().data();
        const scalar* rc = rho ? rho->internal().data() : nullptr;
        scalar* v = gf.values().data();
        parallel_for(
            procFaces->size(), VELA_LAMBDA(label k) {
                const label fi = pf[k];
                const scalar w = mv.weights[fi];
                const scalar dn = rc ? rc[mv.neighbour[fi]] * pd[k] : pd[k];
                const scalar dp = dc[mv.owner[fi]];
                v[fi] = harmonic ? 1 / ((scalar(1) - w) * (1 / dp) + w * (1 / dn)) : w * dp + (scalar(1) - w) * dn;
            });
        M -= fv::fvm::laplacian(gf, psi, ls, schemes_.grad("grad(" + n + ")"));
        return M;
    }
    M -= fv::fvm::laplacian(D, psi, ls, schemes_.grad("grad(" + n + ")"));
    return M;
}

void EddyViscosity::kLowReWallFunction(fv::volScalarField& k) const {
    if (k.name() != mc_.fieldName("k")) return;
    if (!kLowReRead_) {
        kLowReRead_ = true;
        // Read the coefficients only when a patch has the condition: a
        // second read of k would report its other entries as unread.
        bool any = false;
        for (label i = 0; i < static_cast<label>(k.context().patches().size()); ++i)
            any = any || k.patchField(i).type() == "kLowReWallFunction";
        if (!any) return;
        const io::FieldData kd = mc_.caseRef.readField(mc_.fieldName("k"), mc_.startTime);
        for (std::size_t i = 0; i < kd.patches.size(); ++i) {
            if (kd.patches[i].type != "kLowReWallFunction") continue;
            const io::Dictionary& d = kd.patches[i].dict;
            const label pi = static_cast<label>(i);
            if (std::find(nutkPatches_.begin(), nutkPatches_.end(), pi) == nutkPatches_.end() &&
                std::find(nutLowRePatches_.begin(), nutLowRePatches_.end(), pi) == nutLowRePatches_.end() &&
                std::find(nutUSpaldingPatches_.begin(), nutUSpaldingPatches_.end(), pi) == nutUSpaldingPatches_.end() &&
                std::find(nutUBlendedPatches_.begin(), nutUBlendedPatches_.end(), pi) == nutUBlendedPatches_.end() &&
                std::find(nutUPatches_.begin(), nutUPatches_.end(), pi) == nutUPatches_.end() &&
                std::find(nutkRoughPatches_.begin(), nutkRoughPatches_.end(), pi) == nutkRoughPatches_.end() &&
                std::find(nutkAtmRoughPatches_.begin(), nutkAtmRoughPatches_.end(), pi) == nutkAtmRoughPatches_.end())
                throw std::runtime_error("kLowReWallFunction on patch " + k.context().patches()[i].name +
                                         " needs a nut wall function on the same patch");
            KLowRe w{pi,
                     coeff(d, "Ceps2", scalar(1.9)),
                     coeff(d, "Ck", scalar(-0.416)),
                     coeff(d, "Bk", scalar(8.366)),
                     coeff(d, "C", scalar(11)),
                     false,
                     wf_.Cmu,
                     wf_.kappa,
                     wf_.yPlusLam()};
            if (io::v2412Dialect()) {
                WallFunctionCoeffs own;
                own.Cmu = coeff(d, "Cmu", scalar(0.09));
                own.kappa = coeff(d, "kappa", scalar(0.41));
                own.E = coeff(d, "E", scalar(9.8));
                w.ownCoeffs = true;
                w.Cmu = own.Cmu;
                w.kappa = own.kappa;
                w.yPlusLam = own.yPlusLam();
            }
            kLowRePatches_.push_back(w);
        }
    }
    if (kLowRePatches_.empty()) return;
    const FvMeshView m = k.context().mesh().view();
    const scalar* ki = k.internal().data();
    scalar* kb = k.boundary().data();
    const scalar nu0 = nu_;
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    for (const KLowRe& w : kLowRePatches_) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&k.patchField(w.patch));
        if (!mp) throw std::runtime_error("kLowReWallFunction: unexpected patch field");
        scalar* rv = mp->refValue().data();
        const Patch& p = k.context().patches()[w.patch];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        const KLowRe c = w;
        const scalar kappa = w.kappa, ypl = w.yPlusLam;
        const scalar Cmu25 = std::pow(w.Cmu, scalar(0.25));
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar uTau = Cmu25 * std::sqrt(ki[m.owner[start + i]]);
                const scalar yPlus = uTau * y[b] / nu;
                scalar kw;
                if (ypl < yPlus) {
                    kw = c.Ck / kappa * std::log(yPlus) + c.Bk;
                } else {
                    const scalar Cf = scalar(1) / ((yPlus + c.C) * (yPlus + c.C)) +
                                      scalar(2) * yPlus / (c.C * (c.C * c.C)) - scalar(1) / (c.C * c.C);
                    kw = scalar(2400) / (c.Ceps2 * c.Ceps2) * Cf;
                }
                kw *= uTau * uTau;
                kw = maxS(kw, small);
                kb[b] = kw;
                rv[i] = kw;
            });
    }
}

void EddyViscosity::relax(fv::fvScalarMatrix& eqn, bool finalIter) const {
    // fvOptions sources enter before relaxation, constraints after it.
    svc_.addSources(eqn);
    const double alpha = fv::relaxFactor(svc_.fvSolution(), "equations", eqn.psi().name(), finalIter);
    if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
    svc_.constrain(eqn);
}

void EddyViscosity::lazyWallOldTime(fv::volScalarField& psi) {
    // Only the first step of a run that did not read an old level (the
    // first storeOldTime then leaves one level).
    if (wallOldTimeDone_ || psi.nOldTimes() == 0) return;
    if (rebuiltOnChangedMesh_ && std::getenv("VELA_REBUILT_WALL_OLD_TIME") == nullptr) return;
    wallOldTimeDone_ = true;
    if (psi.nOldTimes() != 1 || wall_.cellFraction.empty()) return;
    const label nc = psi.context().nCells();
    mem::copyBackendToBackend(psi.oldTimeRef().data(), psi.internal().data(),
                              sizeof(scalar) * static_cast<std::size_t>(nc));
}

void EddyViscosity::setWallValues(fv::fvScalarMatrix& eqn, bool finalIter) {
    if (wall_.nMaskedCells == 0) return;
    fv::volScalarField& psi = eqn.psi();
    if (wall_.fractionMask.empty()) {
        eqn.setValues(wall_.wallCellMask, psi.internal());
        return;
    }
    const std::string& n = psi.name();
    const double alpha = fv::relaxFactor(svc_.fvSolution(), "equations", n, finalIter);
    const fv::DdtScheme ds = schemes_.ddt("ddt(" + n + ")");
    const bool ddt = ds.kind != fv::DdtScheme::Kind::steadyState;
    if (ddt && ds.kind != fv::DdtScheme::Kind::Euler && ds.kind != fv::DdtScheme::Kind::backward)
        io::refuse("wallFunction",
                   "OpenFOAM 13 wall functions on non-conformal walls need the Euler, backward or "
                   "steadyState ddt scheme for " +
                       n);
    if (!ddt) {
        eqn.setValuesFraction(wall_.fractionMask, wall_.wallCellValue, static_cast<scalar>(alpha), nullptr);
        return;
    }
    fv::fvScalarMatrix M =
        fv::fvm::ddt(psi, static_cast<scalar>(svc_.deltaT()), ds, static_cast<scalar>(svc_.deltaT0()));
    eqn.setValuesFraction(wall_.fractionMask, wall_.wallCellValue, static_cast<scalar>(alpha), M.ldu().diag().data());
}

void EddyViscosity::relaxWallCells(fv::fvScalarMatrix& eqn, bool finalIter, const fv::volScalarField& f) {
    if (wall_.nMaskedCells == 0) {
        relax(eqn, finalIter);
        return;
    }
    if (!wall_.fractionMask.empty()) {
        // Stitched meshes: OpenFOAM 13's fractional form.
        relax(eqn, finalIter);
        setWallValues(eqn, finalIter);
        return;
    }
    if (!foundation_) {
        relax(eqn, finalIter);
        eqn.setValues(wall_.wallCellMask, f.internal());
        return;
    }
    const Array<scalar> wallValues = f.internal().clone();
    relax(eqn, finalIter);
    eqn.setValues(wall_.wallCellMask, wallValues);
}

void EddyViscosity::solve(fv::fvScalarMatrix& eqn, bool finalIter) {
    eqn.psi().thawGhosts();  // see KEpsilon::epsilonWallFunction
    const std::string& n = eqn.psi().name();
    svc_.logSolve(eqn.solve(svc_.linearSolver(finalIter ? n + "Final" : n)));
    svc_.correctField(eqn.psi());
}

void EddyViscosity::patchInternalStart(fv::volScalarField& psi, const std::vector<label>& patches) {
    const fv::FvView v = psi.context().view();
    const scalar* pi = psi.internal().data();
    scalar* pb = psi.boundary().data();
    for (label i : patches) {
        const label bs = psi.patchField(i).boundaryStart(), n = psi.patchField(i).size();
        const label nIn = v.m.nInternalFaces;
        parallel_for(n, VELA_LAMBDA(label j) { pb[bs + j] = pi[v.m.owner[nIn + bs + j]]; });
    }
}

Array<label> EddyViscosity::processorGhostSlots(Array<label>* owners) const {
    if (!parallel::active()) return Array<label>();
    if (const char* e = std::getenv("VELA_PROCESSOR_V1912"); e && std::string(e) == "0") return Array<label>();
    const FvMesh& fm = nut_.context().mesh();
    const Couplings& cp = fm.couplings();
    std::vector<label> faces;
    for (std::size_t p = 0; p < cp.patchNeighbProc.size(); ++p) {
        if (cp.patchNeighbProc[p] < 0) continue;
        const label n = polyMesh_.patches[p].size;
        for (label i = 0; i < n; ++i) faces.push_back(fm.coupledFace(static_cast<label>(p), i));
    }
    // OpenFOAM 13/14 non-conformal couples across processors
    // (nonConformalProcessorCyclic) are processor patches too
    // (VELA_NCC_PROCESSOR_FORMS=0: not, validation only).
    const char* nccForms = std::getenv("VELA_NCC_PROCESSOR_FORMS");
    if (!cp.stitchedPatchSize.empty() && !(nccForms && std::string(nccForms) == "0"))
        for (std::size_t p = 0; p < polyMesh_.patches.size(); ++p) {
            if (polyMesh_.patches[p].type != "nonConformalProcessorCyclic" || cp.patchGhostStart[p] < 0) continue;
            for (label i = 0; i < cp.stitchedPatchSize[p]; ++i)
                faces.push_back(fm.coupledFace(static_cast<label>(p), i));
        }
    Array<label> slots(static_cast<label>(faces.size()));
    if (faces.empty()) return slots;
    const Array<label> fD(faces);
    const label* f = fD.data();
    label* o = slots.data();
    const fv::FvView v = nut_.context().view();
    parallel_for(slots.size(), VELA_LAMBDA(label j) { o[j] = v.m.neighbour[f[j]]; });
    if (owners) {
        *owners = Array<label>(slots.size());
        label* w = owners->data();
        parallel_for(slots.size(), VELA_LAMBDA(label j) { w[j] = v.m.owner[f[j]]; });
    }
    return slots;
}

void EddyViscosity::boundOversetV2412(fv::volScalarField& psi, scalar psiMin, const fv::Overset& ov) {
    // v2412 overset: max(psi, psiMin) and fvc::average of it are field
    // results, each interpolated at the acceptors; the bounded cell values
    // are then assigned (no pass on the result). It matters where a donor of
    // an acceptor is itself bounded. Cell values only: bound() clips the
    // boundary.
    const fv::FvView v = psi.context().view();
    const label nc = v.m.nCells;
    scalar* pi = psi.internal().data();
    const scalar* pb = psi.boundary().data();
    Array<scalar> m(nc), avg(nc);
    scalar* mp = m.data();
    scalar* ap = avg.data();
    parallel_for(nc, VELA_LAMBDA(label c) { mp[c] = maxS(pi[c], psiMin); });
    ov.interpolateResult(mp);
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0, a = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                scalar val;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    const scalar x = mp[v.m.owner[f]], y = mp[v.m.neighbour[f]];
                    val = w * (x - y) + y;
                } else {
                    const label b = f - v.m.nInternalFaces;
                    if (v.boundaryActive[b] == 0) continue;
                    val = maxS(pb[b], psiMin);
                }
                s += v.m.magSf[f] * val;
                a += v.m.magSf[f];
            }
            ap[c] = s / a;
        });
    ov.interpolateResult(ap);
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar p = pi[c];
            pi[c] = maxS(p <= 0 ? maxS(p, ap[c]) : p, psiMin);
        });
}

void EddyViscosity::boundProcessorValues(fv::volScalarField& psi, scalar psiMin) {
    // Decomposed runs: OpenFOAM clips the processor patches' values as any
    // patch's and evaluates them again only in v2412, so until the field's
    // next evaluation the other processors' bounded cells are seen at
    // max(value before bounding, psiMin). OpenFOAM 13 and 14 raise a
    // non-positive value to the face's own (bounded) cell first.
    if (io::v2412Dialect()) return;
    Array<label> own;
    const Array<label> slots = processorGhostSlots(&own);
    if (!parallel::active()) return;
    const bool foundation = io::foundationDialect();
    scalar* pi = psi.internal().data();
    const label* s = slots.data();
    const label* w = own.data();
    parallel_for(
        slots.size(), VELA_LAMBDA(label j) {
            const scalar x = pi[s[j]];
            pi[s[j]] = maxS(foundation && x <= 0 ? maxS(x, pi[w[j]]) : x, psiMin);
        });
    if (slots.size() > 0) psi.holdProcessorGhostsAsComputed();
}

void EddyViscosity::bound(fv::volScalarField& psi, scalar psiMin) {
    const fv::FvView v = psi.context().view();
    // Faces of trailing empty patches have no values (and are skipped).
    const label nc = v.m.nCells, nb = v.nActiveBoundaryFaces;
    scalar* pi = psi.internal().data();
    scalar* pb = psi.boundary().data();
    const scalar big = scalar(1e30);
    const scalar* act = v.boundaryActive;
    // Cells and active boundary faces in one reduction (one wait).
    const scalar minLocal = -parallel_max<scalar>(
        nc + nb,
        VELA_LAMBDA(label i) {
            if (i < nc) return -pi[i];
            return act[i - nc] != 0 ? -pb[i - nc] : -big;
        },
        -big);
    // Global over all processors in decomposed runs (all must take the same branch).
    const scalar minV = parallel::min(minLocal);
    if (!(minV < psiMin)) return;

    const scalar maxV = parallel::max(parallel_max<scalar>(
        nc + nb,
        VELA_LAMBDA(label i) {
            if (i < nc) return pi[i];
            return act[i - nc] != 0 ? pb[i - nc] : -big;
        },
        -big));
    const scalar avg = parallel::sum(parallel_sum<scalar>(
                           nc, VELA_LAMBDA(label c) { return pi[c]; })) /
                       static_cast<scalar>(parallel::sum(static_cast<long long>(nc)));
    svc_.log() << "bounding " << psi.name() << ", min: " << svc_.num(minV) << " max: " << svc_.num(maxV)
               << " average: " << svc_.num(avg) << "\n";

    // psi = max(max(psi, average(max(psi, psiMin))*pos0(-psi)), psiMin), with
    // fvc::average the face-area weighted mean of the linear face values.
    const fv::Overset* ov = psi.context().overset();
    if (io::esiSince(2212) && ov && !ov->solving()) {
        boundOversetV2412(psi, psiMin, *ov);
    } else {
        Array<scalar> out(nc);
        scalar* o = out.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar p = pi[c];
                scalar r = p;
                if (p <= 0) {
                    scalar s = 0, a = 0;
                    for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                        const label f = v.m.cellFaces[k];
                        scalar val;
                        if (f < v.m.nInternalFaces) {
                            const scalar w = v.m.weights[f];
                            const scalar a = maxS(pi[v.m.owner[f]], psiMin), b = maxS(pi[v.m.neighbour[f]], psiMin);
                            val = w * (a - b) + b;
                        } else {
                            const label b = f - v.m.nInternalFaces;
                            if (v.boundaryActive[b] == 0) continue;
                            val = maxS(pb[b], psiMin);
                        }
                        s += v.m.magSf[f] * val;
                        a += v.m.magSf[f];
                    }
                    r = maxS(p, s / a);
                }
                o[c] = maxS(r, psiMin);
            });
        if (io::foundationDialect()) {
            // OpenFOAM 13 forces (==) every patch, fixed values included, to
            // max(max(psi_b, psi_cell pos0(-psi_b)), psiMin), with the cell
            // values already clipped.
            parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = o[c]; });
            boundProcessorValues(psi, psiMin);
            const label* fc = v.m.owner + v.m.nInternalFaces;
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const scalar x = pb[b];
                    pb[b] = maxS(maxS(x, x <= 0 ? pi[fc[b]] : x), psiMin);
                });
            for (label i = 0; i < psi.nPatches(); ++i) fixPatchValues(psi, i);
            return;
        }
        parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = o[c]; });
        boundProcessorValues(psi, psiMin);
    }
    if (io::foundationDialect()) {
        // OpenFOAM 13: a non-positive face value takes its (bounded) cell's.
        const label* fc = v.m.owner + v.m.nInternalFaces;
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const scalar f = pb[b];
                pb[b] = maxS(f <= 0 ? maxS(f, pi[fc[b]]) : f, psiMin);
            });
    } else {
        Array<scalar> clip(nb);
        scalar* cl = clip.data();
        parallel_for(nb, VELA_LAMBDA(label b) { cl[b] = maxS(pb[b], psiMin); });
        parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = cl[b]; });
        // v1912/v2412 assign the clipped values (=): an inletOutlet-type patch
        // keeps refValue on the faces its last update made inflow
        // (inletOutletFvPatchField::operator=), so those faces are not clipped.
        for (label i = 0; i < psi.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&psi.patchField(i));
            if (mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::inletOutlet) mp->assign(cl, pb);
        }
    }
    // OpenFOAM assigns the clipped boundary values, which fixed-value patches
    // ignore (their assignment operators are disabled): those keep their value.
    for (label i = 0; i < psi.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&psi.patchField(i));
        if (mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::fixedValue) {
            const scalar* rv = mp->refValue().data();
            scalar* b = pb + mp->boundaryStart();
            parallel_for(mp->size(), VELA_LAMBDA(label j) { b[j] = rv[j]; });
        } else {
            fixPatchValues(psi, i);
        }
    }
    // v1912/v2412: assigning to a transform patch (wedge, symmetry,
    // symmetryPlane, partialSlip) re-evaluates it from the bounded cells
    // instead of taking the clipped value (OpenFOAM 13 forces the value).
    if (!io::foundationDialect()) {
        for (label i = 0; i < psi.nPatches(); ++i) {
            const std::string t = psi.patchField(i).type();
            if (t == "wedge" || t == "symmetry" || t == "symmetryPlane" || t == "partialSlip")
                psi.patchField(i).evaluate(pi, pb);
        }
    }
}

void EddyViscosity::fixPatchValues(fv::volScalarField& f, label patchi) {
    auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&f.patchField(patchi));
    if (!mp) return;
    using K = fv::MixedPatchField<scalar>::Kind;
    if (mp->kind() != K::calculated && mp->kind() != K::fixedValue) return;
    // A fixedValue patch keeps its value unless bound() clipped it.
    const scalar* b = f.boundary().data() + mp->boundaryStart();
    scalar* rv = mp->refValue().data();
    parallel_for(mp->size(), VELA_LAMBDA(label i) { rv[i] = b[i]; });
}

void EddyViscosity::fixAlphatPatchValues(fv::volScalarField& f, label patchi) {
    auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&f.patchField(patchi));
    if (mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::fixedValue &&
        typeid(*mp) == typeid(fv::MixedPatchField<scalar>))
        return;  // refValue unchanged: correctBoundaryConditions restores it
    fixPatchValues(f, patchi);
}

void EddyViscosity::fixNutPatchValues() {
    for (label i = 0; i < nut_.nPatches(); ++i) {
        const std::string& t = static_cast<std::size_t>(i) < nutData_.patches.size()
                                   ? nutData_.patches[static_cast<std::size_t>(i)].type
                                   : std::string();
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&nut_.patchField(i));
        const bool userFixed = mp && mp->kind() == fv::MixedPatchField<scalar>::Kind::fixedValue &&
                               t.find("WallFunction") == std::string::npos && t != "calculated" && !t.empty();
        if (!userFixed) {
            fixPatchValues(nut_, i);
            continue;
        }
        const scalar* rv = mp->refValue().data();
        scalar* b = nut_.boundary().data() + mp->boundaryStart();
        parallel_for(mp->size(), VELA_LAMBDA(label j) { b[j] = rv[j]; });
    }
}

void EddyViscosity::nutkWallFunction(const fv::volScalarField& k, const std::vector<label>& patches) {
    const FvMeshView m = k.context().mesh().view();
    const scalar* ki = k.internal().data();
    scalar* nb = nut_.boundary().data();
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E, ypl = wf_.yPlusLam();
    const scalar* vf = nuFaces();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar* y = wall_.y.data();
    const label* bk = nutBlender_.empty() ? nullptr : nutBlender_.data();
    const scalar* bn = nutBlendN_.data();
    for (label pi : patches) {
        const Patch& p = k.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar yPlus = Cmu25 * y[b] * std::sqrt(ki[m.owner[start + i]]) / nu;
                if (bk && bk[b] != blendStepwise) {
                    // v2412: nutLog = nu y+ kappa/log(max(E y+, 1 + 1e-4)).
                    const scalar ey = E * yPlus;
                    const scalar lg = nu * yPlus * kappa / std::log(ey > scalar(1 + 1e-4) ? ey : scalar(1 + 1e-4));
                    nb[b] = wallBlend(bk[b], bn[b], nu, lg, yPlus, scalar(0.01), scalar(5)) - nu;
                    return;
                }
                nb[b] = yPlus > ypl ? nu * (yPlus * kappa / std::log(E * yPlus) - 1) : scalar(0);
            });
    }
}

namespace {

// constant/<uPlusTable> (OpenFOAM uniformInterpolationTable): data, x0, dx,
// log10, bound.
EddyViscosity::UPlusTable readUPlusTable(const io::Dictionary& patchDict, const io::Case& c, label patchi) {
    const std::string name = patchDict.get<std::string>("uPlusTable");
    const std::string path = c.constantDir() + "/" + name;
    const io::Dictionary d = io::readDictionary(path, c.parseOptions());
    std::vector<scalar> data;
    for (const io::Token& t : d.lookupStream("data")) {
        if (t.isCompound()) {
            for (double v : t.compound->data) data.push_back(static_cast<scalar>(v));
        } else if (t.isNumber()) {
            data.push_back(static_cast<scalar>(t.number()));
        }
    }
    // A leading list size ("51 ( ... )") is not a table value.
    const io::TokenList& ts = d.lookupStream("data");
    if (ts.size() > 1 && ts[0].isNumber() && ts[1].isPunct('(')) data.erase(data.begin());
    if (data.size() < 2) throw std::runtime_error(path + ": the table needs at least two values");
    EddyViscosity::UPlusTable t;
    t.patch = patchi;
    t.data.assign(data);
    t.x0 = static_cast<scalar>(d.get<double>("x0"));
    t.dx = static_cast<scalar>(d.get<double>("dx"));
    t.log10 = d.getOrDefault<bool>("log10", false);
    t.bound = d.getOrDefault<bool>("bound", false);
    return t;
}

}  // namespace

// OpenFOAM v2412 wallFunctionBlenders: `blending` (stepwise, max,
// binomial, exponential, tanh) and `n` of nutkWallFunction (and the
// conditions derived from it), nutUWallFunction, epsilonWallFunction and
// omegaWallFunction. v1912 and the Foundation releases have no blenders
// and never read these entries.
std::pair<label, scalar> readWallBlender(const io::Dictionary& d, label def, scalar nDef, const std::string& type,
                                         const std::string& patch) {
    if (!io::v2412Dialect()) {
        // A v1912-dialect case with v2412's keyword: stepwise is v1912's
        // own behaviour; the other blenders need the v2412 rules.
        std::string b = "stepwise";
        if (!io::foundationLibraries() && d.readIfPresent("blending", b) && b != "stepwise")
            io::refuse(type, "blending " + b + " on patch " + patch +
                                 " in a case without a v2412 banner (stepwise only; give the case a v2412 header)");
        return {blendStepwise, nDef};
    }
    static const char* names[] = {"stepwise", "max", "binomial", "exponential", "tanh"};
    std::string b = names[def];
    d.readIfPresent("blending", b);
    label kind = -1;
    for (label k = 0; k < 5; ++k)
        if (b == names[k]) kind = k;
    if (kind < 0)
        throw std::runtime_error(type + " on patch " + patch + ": blending " + b +
                                 " is not one of stepwise, max, binomial, exponential, tanh");
    const scalar n = coeff(d, "n", nDef);
    if (n < 0) throw std::runtime_error(type + " on patch " + patch + ": n must be >= 0");
    return {kind, n};
}

void EddyViscosity::readNutWallFunctions(const std::string& model) {
    const auto& patches = nut_.context().patches();
    const label nIn = nut_.context().nInternalFaces();  // fv numbering, like patches
    std::vector<scalar> blendN(static_cast<std::size_t>(nut_.context().nBoundaryFaces()), 0);
    std::vector<label> blender(blendN.size(), blendStepwise);
    bool anyBlender = false;
    std::vector<label> maxIter(blendN.size(), 0);
    std::vector<scalar> spaldingTol(blendN.size(), scalar(0.01));
    std::vector<scalar> ksH(blendN.size(), 0), csH(blendN.size(), 0), z0H(blendN.size(), 0);
    bool nutCoeffsSet = false;
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& nt = nutData_.patches[i].type;
        const label pi = static_cast<label>(i);
        // The patch entries plus those computed when nut was read (OpenFOAM
        // 14's atmospheric boundary layer z0, Cmu and kappa).
        io::Dictionary withComputed;
        const io::Dictionary* cd = nutData_.computed.findDict(patches[i].name);
        if (cd) {
            withComputed = nutData_.patches[i].dict;
            for (const io::Entry* e : cd->entries()) withComputed.set(e->keyword(), e->stream());
        }
        const io::Dictionary& pdict = cd ? withComputed : nutData_.patches[i].dict;
        if (nt == "nutkWallFunction" || nt == "nutUWallFunction" || nt == "nutkRoughWallFunction") {
            // nutkRoughWallFunction reads them (it is a nutkWallFunction)
            // but its own law has no blending.
            const auto bl = readWallBlender(nutData_.patches[i].dict, blendStepwise, 4, nt, patches[i].name);
            if (bl.first != blendStepwise && nt != "nutkRoughWallFunction") {
                for (label f = patches[i].start; f < patches[i].start + patches[i].size; ++f) {
                    blender[f - nIn] = bl.first;
                    blendN[f - nIn] = bl.second;
                }
                anyBlender = true;
            }
        }
        if (nt == "nutkWallFunction") {
            nutkPatches_.push_back(pi);
        } else if (nt == "nutUBlendedWallFunction") {
            if (io::foundationDialect())
                io::refuse("nut", "nutUBlendedWallFunction on patch " + patches[i].name +
                                      " (not an OpenFOAM 13 or 14 condition)");
            nutUBlendedPatches_.push_back(pi);
            const scalar n = coeff(nutData_.patches[i].dict, "n", 4);
            for (label f = patches[i].start; f < patches[i].start + patches[i].size; ++f) blendN[f - nIn] = n;
        } else if (nt == "nutUSpaldingWallFunction") {
            nutUSpaldingPatches_.push_back(pi);
            const io::Dictionary& d = nutData_.patches[i].dict;
            // maxIter and tolerance are OpenFOAM.com's; the Foundation
            // releases iterate to 0.01 at most 10 times.
            label it = 10;
            double tol = 0.01;
            if (!io::foundationLibraries()) {
                d.readIfPresent("maxIter", it);
                d.readIfPresent("tolerance", tol);
            }
            for (label f = patches[i].start; f < patches[i].start + patches[i].size; ++f) {
                maxIter[f - nIn] = it;
                spaldingTol[f - nIn] = static_cast<scalar>(tol);
            }
        } else if (nt == "nutLowReWallFunction") {
            nutLowRePatches_.push_back(pi);
        } else if (nt == "nutUWallFunction") {
            nutUPatches_.push_back(pi);
        } else if (nt == "nutURoughWallFunction" && io::foundationLibraries()) {
            // OpenFOAM 13/14: per-face Ks and Cs (the nutkRough entries) and
            // their own law (uRough13YPlus).
            const io::Dictionary& d = nutData_.patches[i].dict;
            URough r{};
            r.patch = pi;
            r.foundation = true;
            nutURoughPatches_.push_back(r);
            const auto n = static_cast<std::size_t>(patches[i].size);
            const std::vector<double> ks = io::readPatchEntry(d, "Ks", 1, n);
            const std::vector<double> cs = io::readPatchEntry(d, "Cs", 1, n);
            for (std::size_t j = 0; j < n; ++j) {
                ksH[static_cast<std::size_t>(patches[i].start - nIn) + j] = static_cast<scalar>(ks[j]);
                csH[static_cast<std::size_t>(patches[i].start - nIn) + j] = static_cast<scalar>(cs[j]);
            }
        } else if (nt == "nutURoughWallFunction") {
            const io::Dictionary& d = nutData_.patches[i].dict;
            URough r{};
            r.patch = pi;
            r.height = static_cast<scalar>(d.get<double>("roughnessHeight"));
            r.constant = static_cast<scalar>(d.get<double>("roughnessConstant"));
            r.factor = static_cast<scalar>(d.get<double>("roughnessFactor"));
            r.tolerance = coeff(d, "tolerance", scalar(0.0001));
            r.maxIter = 10;
            d.readIfPresent("maxIter", r.maxIter);
            nutURoughPatches_.push_back(r);
        } else if (nt == "nutTabulatedWallFunction") {
            nutUTabulatedPatches_.push_back(readUPlusTable(nutData_.patches[i].dict, mc_.caseRef, pi));
        } else if (nt == "nutkRoughWallFunction") {
            nutkRoughPatches_.push_back(pi);
            const io::Dictionary& d = nutData_.patches[i].dict;
            const auto n = static_cast<std::size_t>(patches[i].size);
            const std::vector<double> ks = io::readPatchEntry(d, "Ks", 1, n);
            const std::vector<double> cs = io::readPatchEntry(d, "Cs", 1, n);
            for (std::size_t j = 0; j < n; ++j) {
                ksH[static_cast<std::size_t>(patches[i].start - nIn) + j] = static_cast<scalar>(ks[j]);
                csH[static_cast<std::size_t>(patches[i].start - nIn) + j] = static_cast<scalar>(cs[j]);
            }
        } else if (nt == "nutkAtmRoughWallFunction" || nt == "atmNutkWallFunction" ||
                   nt == "nutAtmosphericBoundaryLayerWallFunction") {
            // OpenFOAM 14's nutAtmosphericBoundaryLayerWallFunction is the
            // same law with z0, Cmu and kappa from the boundary layer
            // (constant/atmosphericBoundaryLayerProperties, put on the patch
            // when the field is read).
            // v2412's atmNutkWallFunction is the same law (z0 a
            // PatchFunction1); its boundNut true (nut >= 0) is not ported.
            if (nt == "atmNutkWallFunction") {
                bool bound = false;
                nutData_.patches[i].dict.readIfPresent("boundNut", bound);
                if (bound) io::refuse(model, "atmNutkWallFunction boundNut true on patch " + patches[i].name);
            }
            nutkAtmRoughPatches_.push_back(pi);
            const auto n = static_cast<std::size_t>(patches[i].size);
            const std::vector<double> z0 = nt == "atmNutkWallFunction"
                                               ? io::readPatchFunction1Constant(nutData_.patches[i].dict, "z0", 1, n)
                                               : io::readPatchEntry(pdict, "z0", 1, n);
            // The tutorials #include the whole atmospheric boundary layer
            // dictionary here (OpenFOAM reads z0 only, and ignores the rest).
            for (const char* key : {"flowDir", "zDir", "Uref", "Zref", "zGround"})
                if (const io::Entry* e = nutData_.patches[i].dict.findEntry(key)) e->markUsed();
            for (std::size_t j = 0; j < n; ++j)
                z0H[static_cast<std::size_t>(patches[i].start - nIn) + j] = static_cast<scalar>(z0[j]);
        } else if (nt == "nutkFilmWallFunction") {
            const io::Dictionary& d = nutData_.patches[i].dict;
            if (const std::string f = d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties");
                f != "surfaceFilmProperties")
                io::refuse(model, "nutkFilmWallFunction on patch " + patches[i].name + ": filmRegion " + f +
                                      " (the surfaceFilmProperties film only)");
            nutkFilmPatches_.push_back({pi, coeff(d, "B", scalar(5.5)), coeff(d, "yPlusCrit", scalar(11.05))});
        } else if (nt.find("WallFunction") != std::string::npos || nt.find("LowRe") != std::string::npos) {
            throw std::runtime_error(model + ": nut boundary condition " + nt + " on patch " + patches[i].name +
                                     " is not implemented (use nutkWallFunction, nutkRoughWallFunction,"
                                     " nutkAtmRoughWallFunction,"
                                     " nutUWallFunction, nutURoughWallFunction, nutUBlendedWallFunction,"
                                     " nutUSpaldingWallFunction, nutkFilmWallFunction or nutLowReWallFunction)");
        } else {
            continue;
        }
        // The nut wall functions' Cmu, kappa and E (one set for the model:
        // patches giving different ones are refused).
        const io::Dictionary& d = pdict;
        WallFunctionCoeffs c;
        c.Cmu = static_cast<scalar>(d.getOrDefault<double>("Cmu", 0.09));
        c.kappa = static_cast<scalar>(d.getOrDefault<double>("kappa", 0.41));
        c.E = static_cast<scalar>(d.getOrDefault<double>("E", 9.8));
        // OpenFOAM (ESI) nut wall functions name their velocity field with U
        // (default: the model's); Vela uses the model's velocity only.
        if (!io::foundationDialect() && d.found("U")) {
            const std::string u = d.get<std::string>("U");
            if (u != mc_.U.name())
                io::refuse(model, "nut wall function on patch " + patches[i].name + ": U " + u +
                                      " is not the model's velocity field " + mc_.U.name());
        }
        if (!nutCoeffsSet) {
            wf_ = c;
            nutCoeffsSet = true;
        } else if (c.Cmu != wf_.Cmu || c.kappa != wf_.kappa || c.E != wf_.E) {
            io::refuse(model, "nut wall functions with different Cmu, kappa or E (patch " + patches[i].name + ")");
        }
        if (!isWallPatchType(patches[i].type)) {
            throw std::runtime_error(model + ": wall function on patch " + patches[i].name +
                                     ", which is not of type wall");
        }
    }
    nutBlendN_.assign(blendN);
    if (anyBlender)
        nutBlender_.assign(blender);
    else
        nutBlender_ = Array<label>();
    nutMaxIter_.assign(maxIter);
    nutSpaldingTol_.assign(spaldingTol);
    if (!nutkRoughPatches_.empty() ||
        std::any_of(nutURoughPatches_.begin(), nutURoughPatches_.end(), [](const URough& r) { return r.foundation; })) {
        nutKs_.assign(ksH);
        nutCs_.assign(csH);
    }
    if (!nutkAtmRoughPatches_.empty()) nutZ0_.assign(z0H);
}

void EddyViscosity::nutWallFunctions(const fv::volScalarField& k) {
    nutkWallFunction(k, nutkPatches_);
    for (label pi : nutUBlendedPatches_) nutUBlendedWallFunction(pi);
    for (label pi : nutUSpaldingPatches_) nutUSpaldingWallFunction(pi);
    for (label pi : nutUPatches_) nutUWallFunction(pi, false);
    for (const UPlusTable& t : nutUTabulatedPatches_) nutUTabulatedWallFunction(t.patch);
    for (const URough& r : nutURoughPatches_) nutUWallFunction(r.patch, true);
    if (!nutkRoughPatches_.empty()) nutkRoughWallFunction(k);
    if (!nutkAtmRoughPatches_.empty()) nutkAtmRoughWallFunction(k);
    if (!nutkFilmPatches_.empty()) nutkFilmWallFunction(k);
    scalar* nb = nut_.boundary().data();
    for (label pi : nutLowRePatches_) {
        const Patch& p = nut_.context().patches()[pi];
        const label bstart = p.start - nut_.context().nInternalFaces();
        parallel_for(p.size, VELA_LAMBDA(label i) { nb[bstart + i] = 0; });
    }
}

void EddyViscosity::nutUSpaldingWallFunction(label patchi) {
    // The wall nut of the last update is the starting guess (OpenFOAM's
    // fixedValue-derived patch keeps it when nut is reassigned).
    const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&nut_.patchField(patchi));
    if (!mp) throw std::runtime_error("nutUSpaldingWallFunction: unexpected patch field");
    const scalar* old = mp->refValue().data();
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E;
    const scalar* vf = nuFaces();
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    const scalar* y = wall_.y.data();
    const label* mi = nutMaxIter_.data();
    const scalar* st = nutSpaldingTol_.data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
            const scalar magUp = mag(Ui[c] - Ub[b]);
            const scalar yb = y[b];
            const scalar tol = st[b];
            const scalar uTau = spaldingUTau(old[i], nu, magGradU, magUp, yb, mi[b], kappa, E, tol);
            scalar nw = maxS(scalar(0), uTau * uTau / (magGradU + rootVSmall) - nu);
            if (tol != scalar(0.01)) {
                // (v2412: a user tolerance keeps the current wall nut where
                // one iteration from it already changes u_tau by less.)
                scalar err1;
                spaldingUTau(old[i], nu, magGradU, magUp, yb, 1, kappa, E, tol, &err1);
                if (err1 < tol) nw = old[i];
            }
            nb[b] = nw;
        });
}

namespace {

// OpenFOAM nutUWallFunction::calcYPlus (smooth) and
// nutURoughWallFunction::calcYPlus: fixed-point iteration from yPlusLam.
// OpenFOAM 13/14 nutUWallFunction::yPlus: from yPlusLam, the log-law
// update above yPlusLam and sqrt(Re) below it, to 1e-4 (relative to
// yPlusLam) at most 20 times.
// OpenFOAM 13/14 nutURoughWallFunction::yPlus on a rough face (Ks > 0):
// E lowered by the roughness function, the update limited below by
// sqrt(Re) or e/E.
VELA_HD inline scalar uRough13YPlus(scalar magUp, scalar y, scalar nu, scalar kappa, scalar E0, scalar yPlusLam,
                                    scalar Ks, scalar Cs) {
    const scalar c1 = 1 / (90 - scalar(2.25)) + Cs;
    const scalar c2 = scalar(2.25) / (90 - scalar(2.25));
    const scalar c3 = scalar(2.0) * std::atan(scalar(1.0)) / std::log(90 / scalar(2.25));
    const scalar c4 = c3 * std::log(scalar(2.25));
    const scalar Re = magUp * y / nu;
    const scalar kappaRe = kappa * Re;
    scalar yp = yPlusLam;
    const scalar ryPlusLam = 1 / yp;
    int iter = 0;
    scalar yPlusLast = 0;
    const scalar dKsPlusdYPlus = Ks / y;
    const scalar eConst = scalar(2.718281828459045);
    do {
        yPlusLast = yp;
        const scalar KsPlus = yp * dKsPlusdYPlus;
        scalar yPlusGPrime = 0;
        scalar E = E0;
        if (KsPlus >= 90) {
            const scalar t1 = 1 + Cs * KsPlus;
            E = E0 / t1;
            yPlusGPrime = Cs * KsPlus / t1;
        } else if (KsPlus > scalar(2.25)) {
            const scalar t1 = c1 * KsPlus - c2;
            const scalar t2 = c3 * std::log(KsPlus) - c4;
            const scalar sint2 = std::sin(t2);
            const scalar logt1 = std::log(t1);
            E = E0 / std::pow(t1, sint2);
            yPlusGPrime = (c1 * sint2 * KsPlus / t1) + (c3 * logt1 * std::cos(t2));
        }
        const scalar yPlusMin = eConst / E;
        if (kappa * yPlusMin > 1) {
            const scalar a = (kappaRe + yp * (1 - yPlusGPrime)) / (1 + std::log(E * yp) - yPlusGPrime);
            const scalar b = std::sqrt(Re);
            yp = a > b ? a : b;
        } else if (std::log(E * yp) < kappa * yp) {
            const scalar a = (kappaRe + yp * (1 - yPlusGPrime)) / (1 + std::log(E * yp) - yPlusGPrime);
            yp = a > yPlusMin ? a : yPlusMin;
        } else {
            yp = std::sqrt(Re);
        }
    } while (std::abs(ryPlusLam * (yp - yPlusLast)) > scalar(0.0001) && ++iter < 20);
    return yp;
}

VELA_HD inline scalar uWallYPlus13(scalar magUp, scalar y, scalar nu, scalar kappa, scalar E, scalar yPlusLam) {
    const scalar Re = magUp * y / nu;
    const scalar ryPlusLam = scalar(1) / yPlusLam;
    int iter = 0;
    scalar yp = yPlusLam;
    scalar yPlusLast = yp;
    do {
        yPlusLast = yp;
        if (yp > yPlusLam)
            yp = (kappa * Re + yp) / (1 + std::log(E * yp));
        else
            yp = std::sqrt(Re);
    } while (std::abs(ryPlusLam * (yp - yPlusLast)) > scalar(0.0001) && ++iter < 20);
    return yp;
}

VELA_HD inline scalar uWallYPlus(scalar magUp, scalar y, scalar nu, scalar kappa, scalar E, scalar yPlusLam, bool rough,
                                 scalar height, scalar rc, scalar factor, scalar tol, label maxIter, scalar vSmall) {
    const scalar Re = magUp * y / nu;
    const scalar kappaRe = kappa * Re;
    scalar yp = yPlusLam;
    const scalar ryPlusLam = scalar(1) / yp;
    int iter = 0;
    scalar yPlusLast = 0;
    if (!rough) {
        do {
            yPlusLast = yp;
            yp = (kappaRe + yp) / (scalar(1) + std::log(E * yp));
        } while (std::abs(ryPlusLam * (yp - yPlusLast)) > tol && ++iter < maxIter);
        return maxS(scalar(0), yp);
    }
    const scalar c1 = scalar(1) / (scalar(90) - scalar(2.25)) + rc;
    const scalar c2 = scalar(2.25) / (scalar(90) - scalar(2.25));
    const scalar c3 = scalar(2) * std::atan(scalar(1)) / std::log(scalar(90) / scalar(2.25));
    const scalar c4 = c3 * std::log(scalar(2.25));
    const scalar dKsPlusdYPlus = height / y * factor;
    do {
        yPlusLast = yp;
        const scalar KsPlus = yp * dKsPlusdYPlus;
        scalar G = 0, yPlusGPrime = 0;
        if (KsPlus >= 90) {
            const scalar t1 = 1 + rc * KsPlus;
            G = std::log(t1);
            yPlusGPrime = rc * KsPlus / t1;
        } else if (KsPlus > scalar(2.25)) {
            const scalar t1 = c1 * KsPlus - c2;
            const scalar t2 = c3 * std::log(KsPlus) - c4;
            const scalar sint2 = std::sin(t2);
            const scalar logt1 = std::log(t1);
            G = logt1 * sint2;
            yPlusGPrime = (c1 * sint2 * KsPlus / t1) + (c3 * logt1 * std::cos(t2));
        }
        const scalar denom = scalar(1) + std::log(E * yp) - G - yPlusGPrime;
        if (std::abs(denom) > vSmall) yp = (kappaRe + yp * (1 - yPlusGPrime)) / denom;
    } while (std::abs(ryPlusLam * (yp - yPlusLast)) > tol && ++iter < maxIter && yp > vSmall);
    return maxS(scalar(0), yp);
}

}  // namespace

// OpenFOAM 13/14 nutURoughWallFunction: y+ from the rough law where Ks > 0
// (else the smooth one), nut = nu (y+^2/Re - 1) where y+^2 > Re, else 0.
void EddyViscosity::nutURough13WallFunction(label patchi) {
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E, ypl = wf_.yPlusLam();
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const scalar* ks = nutKs_.data();
    const scalar* cs = nutCs_.data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magUp = mag(Ui[c] - Ub[b]);
            const scalar yp = ks[b] > 0 ? uRough13YPlus(magUp, y[b], nu, kappa, E, ypl, ks[b], cs[b])
                                        : uWallYPlus13(magUp, y[b], nu, kappa, E, ypl);
            const scalar Re = magUp * y[b] / nu;
            nb[b] = yp * yp > Re ? nu * (yp * yp / Re - 1) : scalar(0);
        });
}

void EddyViscosity::nutUWallFunction(label patchi, bool rough) {
    URough r{patchi, 0, 0, 0, scalar(0.01), 10};
    if (rough) {
        for (const URough& u : nutURoughPatches_)
            if (u.patch == patchi) r = u;
    }
    if (rough && r.foundation) {
        nutURough13WallFunction(patchi);
        return;
    }
    // A zero roughness height is the smooth law, with the rough patch's
    // tolerance and maxIter.
    const bool useRough = rough && r.height > 0;
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E, ypl = wf_.yPlusLam();
    const scalar* vf = nuFaces();
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    const scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    const scalar* y = wall_.y.data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    const label* bk = rough || nutBlender_.empty() ? nullptr : nutBlender_.data();
    const bool fdn13 = !rough && io::foundationLibraries();
    const scalar* bn = nutBlendN_.data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magUp = mag(Ui[c] - Ub[b]);
            const scalar yPlus = fdn13 ? uWallYPlus13(magUp, y[b], nu, kappa, E, ypl)
                                       : uWallYPlus(magUp, y[b], nu, kappa, E, ypl, useRough, r.height, r.constant,
                                                    r.factor, r.tolerance, r.maxIter, vSmall);
            if (bk && bk[b] != blendStepwise) {
                const scalar ey = E * yPlus;
                const scalar lg = nu * yPlus * kappa / std::log(ey > scalar(1 + 1e-4) ? ey : scalar(1 + 1e-4));
                nb[b] = wallBlend(bk[b], bn[b], nu, lg, yPlus, scalar(0.01), scalar(5)) - nu;
                return;
            }
            scalar nut = 0;
            if (ypl < yPlus) {
                if (rough) {
                    const scalar Re = magUp * y[b] / nu + rootVSmall;
                    nut = nu * (yPlus * yPlus / Re - 1);
                } else {
                    nut = nu * (yPlus * kappa / std::log(E * yPlus) - scalar(1));
                }
            }
            nb[b] = nut;
        });
}

void EddyViscosity::nutkFilmWallFunction(const fv::volScalarField& k) {
    const FvMeshView m = nut_.context().mesh().view();
    const scalar* ki = k.internal().data();
    const scalar nu0 = nu_;
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    const scalar kappa = wf_.kappa;
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    // Without a film (or before its first step) the mass is zero.
    Array<scalar> zero;
    const scalar* mw = wallMass_;
    if (!mw) {
        zero = Array<scalar>(m.nFaces - m.nInternalFaces);
        fillArray(zero, zero.size(), scalar(0));
        mw = zero.data();
    }
    for (const KFilm& kf : nutkFilmPatches_) {
        const Patch& p = nut_.context().patches()[kf.patch];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        const scalar B = kf.B, crit = kf.yPlusCrit;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i, b = bstart + i, c = m.owner[f];
                const scalar nu = vf ? vf[b] : nu0;
                const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                const scalar ut = Cmu25 * std::sqrt(ki[c]);
                const scalar yPlus = y[b] * ut / nu;
                const scalar mStar = mw[b] / (y[b] * ut);
                scalar factor;
                if (yPlus > crit) {
                    const scalar e = std::exp(minS(scalar(50), B * mStar));
                    factor = mStar / (e * std::pow(yPlus, mStar / kappa) - scalar(1) + rootVSmall);
                } else {
                    const scalar e = std::exp(minS(scalar(50), mStar));
                    factor = mStar / (e * yPlus - scalar(1) + rootVSmall);
                }
                const scalar uTau = std::sqrt(maxS(scalar(0), magGradU * ut * factor));
                nb[b] = maxS(scalar(0), uTau * uTau / (magGradU + rootVSmall) - nu);
            });
    }
}

void EddyViscosity::nutUTabulatedWallFunction(label patchi) {
    const UPlusTable* tp = nullptr;
    for (const UPlusTable& t : nutUTabulatedPatches_)
        if (t.patch == patchi) tp = &t;
    const scalar* tab = tp->data.data();
    const label n = tp->data.size();
    const scalar x0 = tp->x0, dx = tp->dx;
    const bool lg = tp->log10, bound = tp->bound;
    const scalar xMax = x0 + static_cast<scalar>(n - 1) * dx;
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_;
    const scalar* vf = nuFaces();
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    const scalar* y = wall_.y.data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    // Out-of-range values stop OpenFOAM (FatalError); here they are counted
    // and reported after the kernel.
    Array<label> bad(1);
    fillArray(bad, 1, label(0));
    label* badp = bad.data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magUp = mag(Ui[c] - Ub[b]);
            const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
            scalar x = magUp * y[b] / nu;
            if (lg) {
                if (x > 0)
                    x = std::log10(x);
                else if (bound)
                    x = x0;
                else
                    badp[0] = 1;
            }
            if (bound) {
                x = maxS(minS(xMax - small * dx, x), x0);
            } else if (x < x0 || x > xMax) {
                badp[0] = 1;
                x = maxS(minS(x, xMax), x0);
            }
            label j = static_cast<label>((x - x0) / dx);
            if (j > n - 2) j = n - 2;
            const scalar xLo = x0 + static_cast<scalar>(j) * dx;
            const scalar uPlus = (x - xLo) / dx * (tab[j + 1] - tab[j]) + tab[j];
            const scalar r = magUp / (uPlus + rootVSmall);
            nb[b] = maxS(scalar(0), r * r / (magGradU + rootVSmall) - nu);
        });
    if (bad.toHost()[0] != 0)
        throw std::runtime_error("nutTabulatedWallFunction on patch " + p.name +
                                 ": a value is outside the u+ table (and the table has bound no)");
}

void EddyViscosity::nutkRoughWallFunction(const fv::volScalarField& k) {
    const FvMeshView m = k.context().mesh().view();
    const scalar* ki = k.internal().data();
    scalar* nb = nut_.boundary().data();
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E;
    const scalar* vf = nuFaces();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar* y = wall_.y.data();
    const scalar* ks = nutKs_.data();
    const scalar* cs = nutCs_.data();
    const bool foundation = io::foundationDialect();
    for (label pi : nutkRoughPatches_) {
        // The previous wall nut (OpenFOAM's fixedValue-derived patch keeps
        // it when nut is reassigned).
        const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&nut_.patchField(pi));
        if (!mp) throw std::runtime_error("nutkRoughWallFunction: unexpected patch field");
        const scalar* old = mp->refValue().data();
        const Patch& p = k.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar uStar = Cmu25 * std::sqrt(ki[m.owner[start + i]]);
                const scalar yPlus = uStar * y[b] / nu;
                const scalar KsPlus = uStar * ks[b] / nu;
                scalar Edash = E;
                if (scalar(2.25) < KsPlus) {
                    const scalar fn = KsPlus < scalar(90)
                                          ? std::pow((KsPlus - scalar(2.25)) / scalar(87.75) + cs[b] * KsPlus,
                                                     std::sin(scalar(0.4258) * (std::log(KsPlus) - scalar(0.811))))
                                          : scalar(1) + cs[b] * KsPlus;
                    Edash /= fn;
                }
                if (foundation) {
                    // OpenFOAM 13: yPlus >= e/E', the log-law value clipped
                    // at zero, limited to [0.5 old, max(2 old, nu)].
                    const scalar yp = maxS(yPlus, scalar(2.718281828459045235) / Edash);
                    const scalar law = yp * kappa / std::log(Edash * yp) - 1;
                    nb[b] = maxS(minS(nu * maxS(law, scalar(0)), maxS(2 * old[i], nu)), scalar(0.5) * old[i]);
                    return;
                }
                const scalar limiting = maxS(old[i], nu);
                nb[b] = maxS(minS(nu * (yPlus * kappa / std::log(maxS(Edash * yPlus, scalar(1) + scalar(1e-4))) - 1),
                                  2 * limiting),
                             scalar(0.5) * limiting);
            });
    }
}

void EddyViscosity::nutkAtmRoughWallFunction(const fv::volScalarField& k) {
    const FvMeshView m = k.context().mesh().view();
    const scalar* ki = k.internal().data();
    scalar* nb = nut_.boundary().data();
    const scalar nu0 = nu_, kappa = wf_.kappa;
    const scalar* vf = nuFaces();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar* y = wall_.y.data();
    const scalar* z0 = nutZ0_.data();
    for (label pi : nutkAtmRoughPatches_) {
        const Patch& p = k.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar uStar = Cmu25 * std::sqrt(ki[m.owner[start + i]]);
                const scalar yPlus = uStar * y[b] / nu;
                const scalar Edash = (y[b] + z0[b]) / z0[b];
                nb[b] = nu * (yPlus * kappa / std::log(maxS(Edash, scalar(1) + scalar(1e-4))) - 1);
            });
    }
}

bool EddyViscosity::wallFunctionYPlus(label patchi, scalar* out) const {
    constexpr int kNutk = 0, kLowRe = 1, kBlended = 2, kSpalding = 3, kU = 4;
    int mode;
    auto has = [patchi](const std::vector<label>& v) {
        for (label p : v)
            if (p == patchi) return true;
        return false;
    };
    if (has(nutkPatches_)) {
        mode = kNutk;
    } else if (has(nutLowRePatches_)) {
        mode = kLowRe;
    } else if (has(nutUBlendedPatches_)) {
        mode = kBlended;
    } else if (has(nutUSpaldingPatches_)) {
        mode = kSpalding;
    } else if (has(nutkRoughPatches_) || has(nutkAtmRoughPatches_)) {
        mode = kNutk;  // nutkWallFunction::yPlus
    } else if (has(nutUPatches_)) {
        mode = kU;
    } else {
        bool other = false;
        for (const URough& r : nutURoughPatches_) other = other || r.patch == patchi;
        for (const UPlusTable& t : nutUTabulatedPatches_) other = other || t.patch == patchi;
        if (!other) return false;
        mode = kU;
    }
    // ESI since v2112 (and v2606): below the laminar limit nutk's (and
    // nutU's) y+ is the viscous one, y sqrt(nuEff |dU/dn|)/nu; nutLowRe's has
    // nuEff too.
    const bool v24 = io::esiSince(2112);
    if (mode == kU) {
        // y+ of the U-based laws: the iterated smooth or rough law, or
        // Re_y/u+ of the table.
        URough r{patchi, 0, 0, 0, scalar(0.01), 10};
        bool rough = false;
        for (const URough& u : nutURoughPatches_)
            if (u.patch == patchi) r = u, rough = true;
        const UPlusTable* tp = nullptr;
        for (const UPlusTable& t : nutUTabulatedPatches_)
            if (t.patch == patchi) tp = &t;
        const FvMeshView m = nut_.context().mesh().view();
        const Patch& p = nut_.context().patches()[patchi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E, ypl = wf_.yPlusLam();
        const scalar* vf = nuFaces();
        const scalar* y = wall_.y.data();
        const Vec3* Ui = U_.internal().data();
        const Vec3* Ub = U_.boundary().data();
        const scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
        const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
        const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
        const bool useRough = rough && r.height > 0;
        const bool fdn13 = !rough && io::foundationLibraries();
        const scalar* tab = tp ? tp->data.data() : nullptr;
        const label n = tp ? tp->data.size() : 0;
        const scalar x0 = tp ? tp->x0 : 0, dx = tp ? tp->dx : 1;
        const bool lg = tp && tp->log10, bound = tp && tp->bound;
        const scalar xMax = x0 + static_cast<scalar>(n - 1) * dx;
        const bool viscous = v24 && !rough && !tp;
        const scalar* nb = nut_.boundary().data();
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i, b = bstart + i, c = m.owner[f];
                const scalar nu = vf ? vf[b] : nu0;
                const scalar magUp = mag(Ui[c] - Ub[b]);
                if (tab) {
                    const scalar Rey = magUp * y[b] / nu;
                    scalar x = Rey;
                    if (lg) x = x > 0 ? std::log10(x) : x0;
                    x = bound ? maxS(minS(xMax - small * dx, x), x0) : maxS(minS(x, xMax), x0);
                    label j = static_cast<label>((x - x0) / dx);
                    if (j > n - 2) j = n - 2;
                    const scalar uPlus = (x - (x0 + static_cast<scalar>(j) * dx)) / dx * (tab[j + 1] - tab[j]) + tab[j];
                    out[b] = Rey / (uPlus + rootVSmall);
                    return;
                }
                out[b] = fdn13 ? uWallYPlus13(magUp, y[b], nu, kappa, E, ypl)
                               : uWallYPlus(magUp, y[b], nu, kappa, E, ypl, useRough, r.height, r.constant, r.factor,
                                            r.tolerance, r.maxIter, vSmall);
                if (viscous && ypl > out[b]) out[b] = y[b] * std::sqrt((nb[b] + nu) * magUp * m.deltaCoeffs[f]) / nu;
            });
        return true;
    }
    const fv::volScalarField* k = mode == kNutk ? findField("k") : nullptr;
    if (mode == kNutk && !k) return false;
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E;
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25));
    const scalar logFloor = io::esiSince(2206) ? scalar(1 + 1e-4) : scalar(0), ypl = wf_.yPlusLam();
    const scalar* vf = nuFaces();
    const scalar* y = wall_.y.data();
    const scalar* bn = nutBlendN_.data();
    const label* mi = nutMaxIter_.data();
    const scalar* st = nutSpaldingTol_.data();
    const scalar* ki = k ? k->internal().data() : nullptr;
    const scalar* nb = nut_.boundary().data();  // the current wall nut
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
            if (mode == kNutk) {
                out[b] = Cmu25 * y[b] * std::sqrt(ki[c]) / nu;
                if (v24 && ypl > out[b]) out[b] = y[b] * std::sqrt((nb[b] + nu) * magGradU) / nu;
                return;
            }
            if (mode == kLowRe) {
                out[b] = y[b] * std::sqrt((v24 ? nb[b] + nu : nu) * magGradU) / nu;
            } else if (mode == kBlended) {
                const Vec3 n = m.Sf[f] / m.magSf[f];
                Vec3 Up = Ui[c] - Ub[b];
                Up = Up - n * dot(n, Up);
                out[b] = y[b] * blendedUTau(nb[b], nu, magGradU, mag(Up), y[b], bn[b], kappa, E, logFloor) / nu;
            } else {
                out[b] =
                    y[b] * spaldingUTau(nb[b], nu, magGradU, mag(Ui[c] - Ub[b]), y[b], mi[b], kappa, E, st[b]) / nu;
            }
        });
    return true;
}

namespace {

// OpenFOAM's advectionDiffusion patchDistMethod: starting from the meshWave
// distance, iterates
//   div(yPhi, y) - Sp(div(yPhi), y) - epsilon y laplacian(y) == 1,
// yPhi = Sf & interpolate(ny), ny = grad(y)/|grad(y)| (-nf on the walls),
// until the initial residual drops below `tolerance` (maxIter at most).
void advectionDiffusionWallDistance(const ModelContext& mc, const io::Dictionary& coeffs, WallDistance& wd,
                                    bool withNormals, bool fromWave) {
    constexpr scalar small = 1e-15;  // OpenFOAM SMALL
    const scalar epsilon = coeffs.getOrDefault<scalar>("epsilon", 0.1);
    const scalar tolerance = coeffs.getOrDefault<scalar>("tolerance", 1e-3);
    const int maxIter = coeffs.getOrDefault<int>("maxIter", 10);
    const fv::FvContext& ctx = mc.U.context();
    const FvMeshView m = ctx.view().m;
    const label nc = m.nCells, nIF = m.nInternalFaces;
    const auto& patches = ctx.patches();

    // yWall: fixedValue on the walls, zeroGradient elsewhere; values (the
    // boundary ones too) from the meshWave predictor.
    fv::volScalarField y(ctx, "yWall", scalar(0), "zeroGradient");
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        if (!isWallPatchType(patches[pi].type)) continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = "yWall";
        for (label i = 0; i < patches[pi].size; ++i) spec.value.push_back(wd.boundary[patches[pi].start - nIF + i]);
        if (spec.value.empty()) spec.value.push_back(0);
        y.setPatchField(static_cast<label>(pi), fv::makePatchField<scalar>(ctx, static_cast<label>(pi), spec));
    }
    // Per boundary face: 0 on empty patches, 1 on walls, 2 elsewhere.
    const label nB = m.nFaces - nIF;
    std::vector<label> kinds(static_cast<std::size_t>(nB), 0);
    for (const auto& p : patches) {
        if (p.type == "empty") continue;
        std::fill_n(kinds.begin() + (p.start - nIF), p.size, isWallPatchType(p.type) ? 1 : 2);
    }
    const Array<label> kindA(kinds);
    const label* kind = kindA.data();
    y.setInternal(wd.cells);
    {
        const Array<scalar> waveB(wd.boundary);
        const scalar* yw = waveB.data();
        const scalar* yi = std::as_const(y).internal().data();
        scalar* yb = y.boundary().data();
        // v2412's meshWave ends with y.correctBoundaryConditions(): the
        // zeroGradient patches take their cells' values.
        const label cellKind = io::v2412Dialect() ? 2 : -1;
        parallel_for(
            nB, VELA_LAMBDA(label b) {
                if (kind[b] != 0) yb[b] = kind[b] == cellKind ? yi[m.owner[nIF + b]] : yw[b];
            });
    }
    y.updateGhosts();
    // v1912 decomposed runs: meshWave leaves the processor patches of y
    // holding the wave's face distances (v2412 corrects the boundary
    // conditions), and OpenFOAM's processor patch values stand in for the
    // neighbour cells, so the first pass's explicit terms (grad(y), the
    // laplacian's correction) see them until the solve updates y.
    bool pinned = false;
    if (fromWave && !io::v2412Dialect() && ctx.nGhosts() > 0) {
        const FvMesh& fvm = ctx.mesh();
        const PolyMesh& pm = mc.polyMesh;
        const label nG = ctx.nGhosts(), nPolyIF = fvm.nPolyInternalFaces();
        const std::vector<label>& polyFace = fvm.polyFaces();
        std::vector<scalar> ghosts = y.internal().toHost();
        ghosts.erase(ghosts.begin(), ghosts.begin() + nc);
        ghosts.resize(static_cast<std::size_t>(nG));
        for (label g = 0; g < nG; ++g) {
            const label pf = polyFace[static_cast<std::size_t>(nPolyIF + g)];
            for (const Patch& pp : pm.patches)
                if (pf >= pp.start && pf < pp.start + pp.size) {
                    if (pp.type == "processor")
                        ghosts[static_cast<std::size_t>(g)] = wd.boundary[pf - pm.nInternalFaces()];
                    break;
                }
        }
        ctx.pinGhosts(y.internal().data(), 0, ghosts);
        y.updateGhosts();
        pinned = true;
    }

    const io::Dictionary& fvSol = mc.services.fvSolution();
    const fv::DivScheme ds = mc.schemes.div("div(yPhi,yWall)");
    const fv::GradScheme gy = mc.schemes.grad("grad(yWall)");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gy : mc.schemes.grad(ds.interp.gradName);
    const fv::LaplacianScheme ls = mc.schemes.laplacian("laplacian(yWall)");
    const Array<scalar> ones(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(1)));
    fv::volVectorField ny(ctx, "ny", Vec3{}, "calculated");
    int iter = 0;
    scalar initialResidual = 0;
    do {
        // ny = grad(y)/(|grad(y)| + SMALL), the wall values stay -nf.
        const auto g = fv::fvc::grad(y, gy);
        {
            const Vec3* gi = g.internal().data();
            const Vec3* gb = g.boundary().data();
            Vec3* ni = ny.internal().data();
            Vec3* nb = ny.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ni[c] = gi[c] / (mag(gi[c]) + small); });
            parallel_for(
                nB, VELA_LAMBDA(label b) {
                    const label f = nIF + b;
                    if (kind[b] == 1)
                        nb[b] = -(m.Sf[f] / m.magSf[f]);
                    else if (kind[b] == 2)
                        nb[b] = gb[b] / (mag(gb[b]) + small);
                });
        }
        ny.updateGhosts();
        const fv::SurfaceField<Vec3> nf = fv::fvc::interpolate(ny);
        fv::surfaceScalarField yPhi(ctx, "yPhi");
        {
            const Vec3* nv = nf.values().data();
            scalar* phi = yPhi.values().data();
            parallel_for(
                m.nFaces, VELA_LAMBDA(label f) {
                    const Vec3 n = nv[f] / (mag(nv[f]) + small);
                    phi[f] = dot(m.Sf[f], n);
                });
        }
        const auto divPhi = fv::fvc::div(yPhi);
        fv::fvScalarMatrix eqn = fv::fvm::div(yPhi, y, ds, dg);
        if (io::esiSince(2312)) {
            // ESI since v2312: + SuSp(-div(yPhi), y) (explicit where div(yPhi) > 0).
            Array<scalar> negDiv(divPhi.internal().clone());
            scalar* nd = negDiv.data();
            parallel_for(nc, VELA_LAMBDA(label c) { nd[c] = -nd[c]; });
            eqn += fv::fvm::SuSp(negDiv, y);
        } else {
            eqn -= fv::fvm::Sp(divPhi.internal(), y);
        }
        // epsilon*y*laplacian(y): every row scaled by epsilon*y of its cell.
        fv::fvScalarMatrix lap = fv::fvm::laplacian(scalar(1), y, ls, gy);
        {
            Array<scalar> scA(nc);
            scalar* sc = scA.data();
            const scalar* yi = std::as_const(y).internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { sc[c] = epsilon * yi[c]; });
            linalg::LduMatrix& A = lap.ldu();
            const Span<scalar> lo = A.lower();  // the matrix becomes asymmetric (lower starts as a copy of upper)
            const Span<scalar> up = A.upper();
            // Coupled faces (decomposed runs: internal faces whose neighbour
            // is a ghost) are scaled by their own cell, as OpenFOAM scales a
            // processor patch's coefficients by the patch-internal field.
            parallel_for(
                nIF, VELA_LAMBDA(label f) {
                    const scalar so = sc[m.owner[f]];
                    up[f] *= so;
                    lo[f] *= m.neighbour[f] < nc ? sc[m.neighbour[f]] : so;
                });
            const Span<scalar> d = A.diag();
            scalar* src = lap.source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    d[c] *= sc[c];
                    src[c] *= sc[c];
                });
            scalar* ic = lap.internalCoeffs().data();
            scalar* bc = lap.boundaryCoeffs().data();
            parallel_for(
                nB, VELA_LAMBDA(label b) {
                    const scalar s = sc[m.owner[nIF + b]];
                    ic[b] *= s;
                    bc[b] *= s;
                });
        }
        eqn -= lap;
        eqn = std::move(eqn) == ones;
        // ESI since v2312: + fvOptions(scaleDims, y) (scaleDims 1), constrain, correct
        // (topOSource adds its porosity term to yWall).
        const bool opts = io::esiSince(2312);
        if (opts) mc.services.addSources(eqn);
        const double alpha = fv::relaxFactorAsNamed(fvSol, "equations", "yWall");
        if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
        if (opts) mc.services.constrain(eqn);
        const auto perf = eqn.solve(mc.services.linearSolver("yWall"));
        mc.services.logSolve(perf);
        if (opts) mc.services.correctField(y);
        initialResidual = perf.empty() ? 0 : perf[0].initialResidual;
        if (pinned) {
            ctx.unpinGhosts(y.internal().data());
            y.updateGhosts();
            pinned = false;
        }
    } while (initialResidual > tolerance && ++iter < maxIter);

    // y.max(SMALL), cells and boundary faces.
    const std::vector<scalar> yi = y.internal().toHost(), yb = y.boundary().toHost();
    for (label c = 0; c < nc; ++c) wd.cells[c] = std::max(yi[c], small);
    for (label b = 0; b < nB; ++b)
        if (kinds[b] != 0) wd.boundary[b] = std::max(yb[b], small);
    if (withNormals) {
        const std::vector<Vec3> ni = ny.internal().toHost(), nb = ny.boundary().toHost();
        wd.normals.resize(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) wd.normals[c] = -ni[c];
        wd.boundaryNormals.assign(static_cast<std::size_t>(nB), Vec3{});
        for (label b = 0; b < nB; ++b) wd.boundaryNormals[b] = -nb[b];
    }
}

// OpenFOAM's Poisson patch distance: laplacian(yPsi) == -1 with yPsi
// fixedValue 0 on the walls and zeroGradient elsewhere (constraint patches
// keep their types), then y = sqrt(|grad(yPsi)|^2 + 2 yPsi) - |grad(yPsi)|
// and n = -grad(yPsi)/max(|grad(yPsi)|, small), cells and boundary faces.
WallDistance poissonWallDistance(const ModelContext& mc, bool withNormals) {
    const fv::FvContext& ctx = mc.U.context();
    const FvMeshView m = ctx.view().m;
    const label nc = m.nCells, nIF = m.nInternalFaces, nb = m.nFaces - nIF;
    const auto& patches = ctx.patches();
    fv::volScalarField yPsi(ctx, "yPsi", scalar(0), "zeroGradient");
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        if (!isWallPatchType(patches[pi].type)) continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = "yPsi";
        spec.value.push_back(0);
        yPsi.setPatchField(static_cast<label>(pi), fv::makePatchField<scalar>(ctx, static_cast<label>(pi), spec));
    }
    const fv::GradScheme gs = mc.schemes.grad("grad(yPsi)");
    const fv::LaplacianScheme ls = mc.schemes.laplacian("laplacian(yPsi)");
    {
        fv::fvScalarMatrix eqn = fv::fvm::laplacian(scalar(1), yPsi, ls, gs);
        const Array<scalar> minusOne(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(-1)));
        eqn = std::move(eqn) == minusOne;
        const auto perf = eqn.solve(mc.services.linearSolver("yPsi"));
        mc.services.logSolve(perf);
    }
    const auto g = fv::fvc::grad(yPsi, gs);
    WallDistance out;
    out.cells.resize(static_cast<std::size_t>(nc));
    out.boundary.assign(static_cast<std::size_t>(nb), scalar(0));
    const scalar small = std::numeric_limits<scalar>::epsilon();
    if (withNormals) {
        out.normals.resize(static_cast<std::size_t>(nc));
        out.boundaryNormals.assign(static_cast<std::size_t>(nb), Vec3{});
    }
    const std::vector<scalar> yc = yPsi.internal().toHost(), yb = yPsi.boundary().toHost();
    const std::vector<Vec3> gc = g.internal().toHost(), gb = g.boundary().toHost();
    for (label c = 0; c < nc; ++c) {
        const scalar mg = mag(gc[c]);
        out.cells[static_cast<std::size_t>(c)] = std::sqrt(magSqr(gc[c]) + scalar(2) * yc[c]) - mg;
        if (withNormals) out.normals[static_cast<std::size_t>(c)] = -gc[c] / std::max(mg, small);
    }
    for (const auto& p : patches) {
        if (p.type == "empty") continue;
        for (label i = 0; i < p.size; ++i) {
            const label b = p.start - nIF + i;
            const scalar mg = mag(gb[b]);
            out.boundary[static_cast<std::size_t>(b)] = std::sqrt(magSqr(gb[b]) + scalar(2) * yb[b]) - mg;
            if (withNormals) out.boundaryNormals[static_cast<std::size_t>(b)] = -gb[b] / std::max(mg, small);
        }
    }
    return out;
}

}  // namespace

namespace {

// OpenFOAM v2412 meshWave ends with y.correctBoundaryConditions() (v1912
// does not): the wave's face distances stay on wall patches (fixedValue),
// coupled patches evaluate, and every other patch is zeroGradient, so it
// takes the distance of its cell. The wall normals n likewise.
// shared: the patches of the motion diffusivity's wall distance (the
// fixedValue patches then), else the walls.
void v2412WallDistBoundary(const ModelContext& mc, WallDistance& out, const std::vector<std::string>* shared) {
    const fv::FvContext& ctx = mc.U.context();
    fv::volScalarField yf(ctx, "y", scalar(0), "calculated");
    yf.setInternal(out.cells);
    yf.boundary().assign(out.boundary);
    yf.evaluateCoupled();
    const std::vector<scalar> b = yf.boundary().toHost();
    const auto& ps = ctx.patches();
    const label nIn = ctx.nInternalFaces();
    const PolyMesh& pm = mc.polyMesh;
    for (label pi = 0; pi < static_cast<label>(ps.size()); ++pi) {
        const auto& p = ps[static_cast<std::size_t>(pi)];
        const bool listed =
            shared ? std::find(shared->begin(), shared->end(), p.name) != shared->end() : isWallPatchType(p.type);
        if (p.type == "empty" || listed) continue;
        const bool coupled = ctx.coupledPatch(pi);
        for (label f = 0; f < p.size; ++f) {
            const std::size_t i = static_cast<std::size_t>(p.start - nIn + f);
            const auto c = static_cast<std::size_t>(pm.owner[pm.patches[static_cast<std::size_t>(pi)].start + f]);
            out.boundary[i] = coupled ? b[i] : out.cells[c];
            if (!coupled && !out.boundaryNormals.empty() && !out.normals.empty())
                out.boundaryNormals[i] = out.normals[c];
        }
    }
}

}  // namespace

namespace {

// The mesh with the motion diffusivity's patches as its walls (the other
// walls plain patches), kept between moves (only its points change).
const PolyMesh& sharedWallDistMesh(const PolyMesh& mesh, const std::vector<std::string>& patches) {
    struct Kept {
        const PolyMesh* from = nullptr;
        PolyMesh mesh;
    };
    static thread_local Kept k;
    const bool same = k.from == &mesh && k.mesh.nCells == mesh.nCells && k.mesh.owner == mesh.owner &&
                      k.mesh.neighbour == mesh.neighbour && k.mesh.faceOffsets == mesh.faceOffsets &&
                      k.mesh.faceVertices == mesh.faceVertices && k.mesh.patches.size() == mesh.patches.size() &&
                      std::equal(mesh.patches.begin(), mesh.patches.end(), k.mesh.patches.begin(),
                                 [&](const Patch& a, const Patch& b) {
                                     const bool listed =
                                         std::find(patches.begin(), patches.end(), a.name) != patches.end();
                                     return a.name == b.name && a.start == b.start && a.size == b.size &&
                                            (listed ? b.type == "wall" : b.type != "wall");
                                 });
    if (same) {
        k.mesh.points = mesh.points;
        return k.mesh;
    }
    k.from = &mesh;
    k.mesh = mesh;
    for (Patch& p : k.mesh.patches) {
        if (std::find(patches.begin(), patches.end(), p.name) != patches.end())
            p.type = "wall";
        else if (isWallPatchType(p.type))
            p.type = "patch";
    }
    return k.mesh;
}

}  // namespace

WallDistance caseWallDistance(const ModelContext& mc, const std::string& model, bool withNormals,
                              const WallDistance* previous, const PolyMesh* moved) {
    bool correctWalls = true;
    // OpenFOAM 13 corrects the wave by a second, wall-face wave instead
    // (incompressible Foundation cases, as the OpenFOAM 13 RAS forms).
    const bool of13 =
        (io::foundationDialect() && (mc.services.rho() == nullptr || io::foundationCompressibleForms())) ||
        io::foundationLegacy() || io::foundationLibraryOnly();
    label nCorrectors13 = of13 ? 2 : -1;
    scalar minFaceFraction = 0.1;
    const io::Dictionary* adCoeffs = nullptr;
    Vec3 direction{0, 0, 0};
    bool directional = false;
    // OpenFOAM 13/14 wallDist::New reads fvSchemes/wallDist as a mandatory
    // sub-dictionary for the models that construct one.
    if (io::foundationDialect() && !mc.schemes.dict().findDict("wallDist") &&
        (model.rfind("kOmegaSST", 0) == 0 || model.rfind("SpalartAllmaras", 0) == 0 || model == "kkLOmega" ||
         model == "kL"))
        io::refuse("fvSchemes", model + " without a wallDist sub-dictionary (mandatory in OpenFOAM 13 and 14)");
    // A moving mesh whose inverseDistance motion diffusivity made OpenFOAM's
    // one wallDist object (v1912/v2412): the distance to its patches, by its
    // dictionary (patchDist, method meshWave by default).
    const std::vector<std::string>* shared = motionWallDistPatches(&mc.U.context().mesh());
    const char* const distDict = shared ? "patchDist" : "wallDist";
    {
        const io::Dictionary* wd0 = mc.schemes.dict().findDict("wallDist");
        // OpenFOAM v1912/v2412 stop here (patchDistMethod reads `method`
        // without a default); Vela carries on with meshWave and says so.
        if (!shared && !io::foundationDialect() && !io::foundationLegacy() && (!wd0 || !wd0->found("method")))
            io::notices().approximated("system/fvSchemes", "wallDist/method",
                                       model +
                                           " needs the wall distance: OpenFOAM stops without wallDist { method "
                                           "meshWave; } in fvSchemes; VelaCFD uses meshWave");
    }
    if (const io::Dictionary* wd = mc.schemes.dict().findDict(distDict)) {
        const std::string method = wd->getOrDefault<std::string>("method", "meshWave");
        if (shared && method != "meshWave")
            io::refuse(model, std::string("the motion diffusivity's wall distance (fvSchemes ") + distDict +
                                  ") with method " + method + " (only meshWave is supported there)");
        (void)wd->getOrDefault<label>("updateInterval", 1);
        const io::Dictionary* predictor = wd;
        if (method == "advectionDiffusion") {
            adCoeffs = &wd->subDict("advectionDiffusionCoeffs");
            predictor = adCoeffs;
            const std::string pm = adCoeffs->getOrDefault<std::string>("method", "meshWave");
            if (pm != "meshWave")
                throw std::runtime_error(model + ": advectionDiffusion wall distance predictor " + pm +
                                         " is not implemented (use meshWave)");
        } else if (method == "exactDistance") {
#ifdef VELA_SINGLE_PRECISION
            io::refuse(model, "wallDist method exactDistance in single-precision builds (VELA_SINGLE_PRECISION)");
#else
            if (parallel::active()) io::refuse(model, "wallDist method exactDistance in a decomposed run");
            if (withNormals && !io::v2412Dialect())
                io::refuse(model, "wallDist method exactDistance with wall normals (nRequired)");
            if (io::foundationDialect()) io::refuse(model, "wallDist method exactDistance in OpenFOAM 13 cases");
            const FvMesh& fvm = mc.U.context().mesh();
            WallDistance out = exactWallDistance(mc.polyMesh, fvm.hostGeometry().cellCentres, withNormals);
            // Coupled patches evaluate (zeroGradient elsewhere): the field's
            // coupled values.
            fv::volScalarField yf(mc.U.context(), "y", scalar(0), "calculated");
            yf.setInternal(out.cells);
            yf.boundary().assign(out.boundary);
            yf.evaluateCoupled();
            const std::vector<scalar> b = yf.boundary().toHost();
            const auto& ps = mc.U.context().patches();
            const label nIn = mc.U.context().nInternalFaces();
            for (label pi = 0; pi < static_cast<label>(ps.size()); ++pi) {
                if (!mc.U.context().coupledPatch(pi)) continue;
                const auto& p = ps[static_cast<std::size_t>(pi)];
                for (label f = 0; f < p.size; ++f) {
                    const std::size_t i = static_cast<std::size_t>(p.start - nIn + f);
                    out.boundary[i] = b[i];
                }
            }
            (void)wd->getOrDefault<bool>("nRequired", false);
            return out;
#endif
        } else if (method == "directionalMeshWave" && io::esiSince(2006)) {
            // ESI since v2006: the wave picks, for every cell, the wall point nearest
            // with the component along `normal` removed (the wall point
            // "below" it); the distance stored is the full one.
            direction = wd->get<Vec3>("normal");
            directional = true;
        } else if (method == "Poisson") {
            if (!io::foundationDialect()) io::refuse(model, "wallDist method Poisson outside OpenFOAM 13 cases");
            (void)wd->getOrDefault<bool>("nRequired", false);
            return poissonWallDistance(mc, withNormals);
        } else if (method != "meshWave") {
            throw std::runtime_error(model + ": wallDist method " + method +
                                     " is not implemented (use meshWave, advectionDiffusion, Poisson with OpenFOAM "
                                     "13 forms or directionalMeshWave with v2412 forms)");
        }
        correctWalls = predictor->getOrDefault<bool>("correctWalls", true);
        if (of13) nCorrectors13 = predictor->getOrDefault<label>("nCorrectors", 2);
        if (of13) minFaceFraction = predictor->getOrDefault<scalar>("minFaceFraction", minFaceFraction);
        // nRequired: the wall normals are computed whenever a model needs them.
        wd->getOrDefault<bool>("nRequired", false);
    }
    // The wave walks PolyMesh faces: face geometry back in PolyMesh
    // numbering (FvMesh puts the coupled faces after the internal ones).
    const FvMesh& fvm = mc.U.context().mesh();
    const MeshGeometry& geom = fvm.hostGeometry();
    if (adCoeffs && previous && !withNormals) {
        WallDistance out = *previous;
        advectionDiffusionWallDistance(mc, *adCoeffs, out, false, false);
        return out;
    }
    const PolyMesh& pm = shared ? sharedWallDistMesh(mc.polyMesh, *shared) : mc.polyMesh;
    MeshGeometry pg;
    pg.cellCentres = geom.cellCentres;
    pg.cellVolumes = geom.cellVolumes;
    pg.faceCentres.resize(static_cast<std::size_t>(pm.nFaces()));
    pg.faceAreas.resize(pg.faceCentres.size());
    for (label f = 0; f < pm.nFaces(); ++f) {
        const label ff = f < pm.nInternalFaces() ? f : f + fvm.nGhosts();
        pg.faceCentres[f] = geom.faceCentres[ff];
        pg.faceAreas[f] = geom.faceAreas[ff];
    }
    // OpenFOAM 13 meshWave: a wall face that non-conformal couples cover to
    // below minFaceFraction of its area (fv over poly area) seeds neither
    // wave.
    std::vector<char> skip;
    if (of13 && geom.stitch) {
        std::unordered_map<label, double> polyArea;
        for (std::size_t i = 0; i < geom.stitch->changedFaces.size(); ++i)
            polyArea[geom.stitch->changedFaces[i]] = geom.stitch->changedPolyMagArea[i];
        const std::vector<label>& polyFace = fvm.polyFaces();
        for (const Patch& p : pm.patches) {
            if (!isWallPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label ff = f + fvm.nGhosts();
                const auto it = polyArea.find(polyFace[static_cast<std::size_t>(ff)]);
                if (it == polyArea.end()) continue;
                if (double(mag(pg.faceAreas[f])) / it->second < double(minFaceFraction)) {
                    if (skip.empty()) skip.assign(static_cast<std::size_t>(pm.nFaces()), 0);
                    skip[static_cast<std::size_t>(f)] = 1;
                }
            }
        }
    }
    // OpenFOAM 13/14 seed the waves from every fv face of the wall patches,
    // the stitched faces of a nonConformalMappedWall included (after the
    // conformal patches' faces, in patch order).
    ExtraWallSeeds seeds;
    if (of13 && geom.stitch) {
        const ncc::StitchResult& st = *geom.stitch;
        for (std::size_t pi = 0; pi < pm.patches.size() && pi < st.polyFaces.size(); ++pi) {
            if (pm.patches[pi].type != "nonConformalMappedWall") continue;
            for (std::size_t k = 0; k < st.polyFaces[pi].size(); ++k) {
                const label pf = st.polyFaces[pi][k];
                if (pf < pm.nInternalFaces()) continue;
                seeds.face.push_back(pf);
                seeds.centre.push_back(Vec3{scalar(st.Cf[pi][k][0]), scalar(st.Cf[pi][k][1]), scalar(st.Cf[pi][k][2])});
                seeds.area.push_back(Vec3{scalar(st.Sf[pi][k][0]), scalar(st.Sf[pi][k][1]), scalar(st.Sf[pi][k][2])});
            }
        }
        if (!seeds.empty())
            for (std::size_t i = 0; i < st.changedFaces.size(); ++i) {
                seeds.changedFace.push_back(st.changedFaces[i]);
                const auto& q = st.changedPolyCf[i];
                seeds.polyCentre.push_back(Vec3{scalar(q[0]), scalar(q[1]), scalar(q[2])});
            }
    }
    const ExtraWallSeeds* extra = seeds.empty() ? nullptr : &seeds;
    const std::vector<char>* skipWall = skip.empty() ? nullptr : &skip;
    WallDistance out = meshWaveWallDistance(pm, pg, correctWalls && nCorrectors13 < 0, &fvm.couplings(), withNormals,
                                            nullptr, 0, skipWall, directional ? &direction : nullptr, extra);
    if (nCorrectors13 >= 0)
        foundationCorrectWallDistance(moved ? *moved : pm, pg, nCorrectors13, out, &fvm.couplings(), skipWall, nullptr,
                                      0, extra);
    if (adCoeffs)
        advectionDiffusionWallDistance(mc, *adCoeffs, out, withNormals, true);
    else if (io::v2412Dialect() && !io::foundationDialect())
        v2412WallDistBoundary(mc, out, shared);
    // OpenFOAM 13 non-conformal couples: the FvMesh has boundary faces after
    // the PolyMesh's (the wave knows only the latter). They take the
    // distance of their original PolyMesh face (that face's cell for an
    // internal one), so arrays the size of the FvMesh boundary are complete.
    const label nFvB = fvm.nFaces() - fvm.nInternalFaces();
    const label nPolyB = pm.nFaces() - pm.nInternalFaces();
    if (static_cast<label>(out.boundary.size()) == nPolyB && nFvB > nPolyB) {
        const std::vector<label>& polyFace = fvm.polyFaces();
        const label nIF = fvm.nInternalFaces();
        const bool withBN = static_cast<label>(out.boundaryNormals.size()) == nPolyB;
        out.boundary.resize(static_cast<std::size_t>(nFvB));
        if (withBN) out.boundaryNormals.resize(static_cast<std::size_t>(nFvB));
        for (label b = nPolyB; b < nFvB; ++b) {
            const label pf = polyFace[static_cast<std::size_t>(nIF + b)];
            const std::size_t i = static_cast<std::size_t>(b);
            if (pf >= pm.nInternalFaces()) {
                const std::size_t o = static_cast<std::size_t>(pf - pm.nInternalFaces());
                out.boundary[i] = out.boundary[o];
                if (withBN) out.boundaryNormals[i] = out.boundaryNormals[o];
            } else {
                const std::size_t c = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pf)]);
                out.boundary[i] = out.cells[c];
                if (withBN) out.boundaryNormals[i] = c < out.normals.size() ? out.normals[c] : Vec3{};
            }
        }
    }
    return out;
}

void EddyViscosity::nutUBlendedWallFunction(label patchi) {
    const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&nut_.patchField(patchi));
    if (!mp) throw std::runtime_error("nutUBlendedWallFunction: unexpected patch field");
    const FvMeshView m = nut_.context().mesh().view();
    const Patch& p = nut_.context().patches()[patchi];
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E;
    const scalar logFloor = io::esiSince(2206) ? scalar(1 + 1e-4) : scalar(0);
    const scalar* vf = nuFaces();
    // OpenFOAM ROOTVSMALL and GREAT.
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    const scalar* y = wall_.y.data();
    const scalar* bn = nutBlendN_.data();
    const scalar* old = mp->refValue().data();  // nut_w from the last update
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar nu = vf ? vf[b] : nu0;
            const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
            const Vec3 n = m.Sf[f] / m.magSf[f];
            Vec3 Up = Ui[c] - Ub[b];
            Up = Up - n * dot(n, Up);
            const scalar magUp = mag(Up);
            const scalar nExp = bn[b];
            const scalar ut = blendedUTau(old[i], nu, magGradU, magUp, y[b], nExp, kappa, E, logFloor);
            const scalar r = ut * ut / (magGradU + rootVSmall) - nu;
            nb[b] = r > 0 ? r : scalar(0);
        });
}

std::vector<label> epsilonWallFunctionPatches(io::FieldData& epsData, const fv::FvContext& ctx,
                                              const std::string& model, std::vector<bool>& isWall) {
    const auto& patches = ctx.patches();
    isWall.assign(patches.size(), false);
    std::vector<label> out;
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& et = epsData.patches[i].type;
        if (et == "epsilonWallFunction" || (et == "atmEpsilonWallFunction" && io::esiSince(2006))) {
            if (et == "epsilonWallFunction")
                readWallBlender(epsData.patches[i].dict, blendStepwise, 2, et, patches[i].name);  // setWallBlender
            epsData.patches[i].dict.getOrDefault<bool>("lowReCorrection", false);                 // setLowReCorrection
            // Older cases give Cmu, kappa and E here; v1912's
            // epsilonWallFunction takes them from the nut wall function and
            // never reads these entries.
            for (const char* key : {"Cmu", "kappa", "E"}) epsData.patches[i].dict.getOrDefault<double>(key, 0);
            if (!isWallPatchType(patches[i].type)) {
                throw std::runtime_error(model + ": wall function on patch " + patches[i].name +
                                         ", which is not of type wall");
            }
            isWall[i] = true;
            out.push_back(static_cast<label>(i));
        } else if (et.find("WallFunction") != std::string::npos) {
            throw std::runtime_error(model + ": epsilon boundary condition " + et + " is not implemented");
        }
    }
    return out;
}

void EddyViscosity::readEpsilonWallCoeffs(const io::FieldData& epsData, const std::vector<label>& patches,
                                          const std::string& model, const char* bc) {
    epsOwnCoeffs_ = io::esiSince(2206) && !patches.empty();
    if (!epsOwnCoeffs_) return;
    bool first = true;
    for (label pi : patches) {
        const io::Dictionary& d = epsData.patches[static_cast<std::size_t>(pi)].dict;
        WallFunctionCoeffs c;
        c.Cmu = static_cast<scalar>(d.getOrDefault<double>("Cmu", 0.09));
        c.kappa = static_cast<scalar>(d.getOrDefault<double>("kappa", 0.41));
        c.E = static_cast<scalar>(d.getOrDefault<double>("E", 9.8));
        if (first) {
            epsWf_ = c;
            first = false;
        } else if (c.Cmu != epsWf_.Cmu || c.kappa != epsWf_.kappa || c.E != epsWf_.E) {
            io::refuse(model, std::string(bc) + " patches with different Cmu, kappa or E");
        }
    }
}

void setWallRoughness(WallData& wall, const io::FieldData& data, const fv::FvContext& ctx,
                      const std::vector<label>& patches) {
    std::vector<scalar> z0;
    for (label pi : patches) {
        const auto& pd = data.patches[static_cast<std::size_t>(pi)];
        if (pd.type != "atmEpsilonWallFunction" && pd.type != "atmOmegaWallFunction") continue;
        const Patch& p = ctx.patches()[static_cast<std::size_t>(pi)];
        if (z0.empty()) z0.assign(static_cast<std::size_t>(ctx.nBoundaryFaces()), scalar(0));
        const std::vector<double> v =
            io::readPatchFunction1Constant(pd.dict, "z0", 1, static_cast<std::size_t>(p.size));
        const label bstart = p.start - ctx.mesh().view().nInternalFaces;
        for (label i = 0; i < p.size; ++i) {
            if (!(v[static_cast<std::size_t>(i)] > 0))
                throw std::runtime_error(pd.type + " on patch " + p.name + ": z0 can only contain positive values");
            z0[static_cast<std::size_t>(bstart + i)] = static_cast<scalar>(v[static_cast<std::size_t>(i)]);
        }
    }
    if (z0.empty())
        wall.z0 = Array<scalar>();
    else
        wall.z0.assign(z0);
}

void setWallBlender(WallData& wall, const io::FieldData& data, const fv::FvContext& ctx,
                    const std::vector<label>& patches, const char* type, label def) {
    std::vector<label> kind;
    std::vector<scalar> n;
    for (label pi : patches) {
        const io::PatchFieldData& pd = data.patches[static_cast<std::size_t>(pi)];
        if (pd.type != type) continue;
        const Patch& p = ctx.patches()[static_cast<std::size_t>(pi)];
        const auto bl = readWallBlender(pd.dict, def, 2, pd.type, p.name);
        if (bl.first == blendStepwise) continue;
        if (kind.empty()) {
            kind.assign(static_cast<std::size_t>(ctx.nBoundaryFaces()), blendStepwise);
            n.assign(kind.size(), scalar(2));
        }
        const label bstart = p.start - ctx.mesh().view().nInternalFaces;
        for (label i = 0; i < p.size; ++i) {
            kind[static_cast<std::size_t>(bstart + i)] = bl.first;
            n[static_cast<std::size_t>(bstart + i)] = bl.second;
        }
    }
    if (kind.empty()) {
        wall.blender = Array<label>();
        wall.blendN = Array<scalar>();
    } else {
        wall.blender.assign(kind);
        wall.blendN.assign(n);
    }
}

void setLowReCorrection(WallData& wall, const io::FieldData& epsData, const fv::FvContext& ctx,
                        const std::vector<label>& patches) {
    std::vector<scalar> lr;
    for (label pi : patches) {
        if (!epsData.patches[static_cast<std::size_t>(pi)].dict.getOrDefault<bool>("lowReCorrection", false)) continue;
        if (lr.empty()) lr.assign(static_cast<std::size_t>(ctx.nBoundaryFaces()), scalar(0));
        const Patch& p = ctx.patches()[static_cast<std::size_t>(pi)];
        const label bstart = p.start - ctx.mesh().view().nInternalFaces;
        for (label i = 0; i < p.size; ++i) lr[static_cast<std::size_t>(bstart + i)] = 1;
    }
    if (lr.empty())
        wall.lowRe = Array<scalar>();
    else
        wall.lowRe.assign(lr);
}

void epsilonWallFunction(const WallData& wall, const WallFunctionCoeffs& wf, scalar nu0, const scalar* vf,
                         const fv::volScalarField& k, const fv::volScalarField& nut, const fv::volVectorField& U,
                         fv::volScalarField& epsilon, Array<scalar>& G, const std::vector<label>& patches) {
    if (wall.nWallCells == 0) return;
    const FvMeshView m = k.context().mesh().view();
    const scalar kappa = wf.kappa;
    const scalar Cmu25 = std::pow(wf.Cmu, scalar(0.25)), Cmu75 = std::pow(wf.Cmu, scalar(0.75));
    const scalar* y = wall.y.data();
    const scalar* ki = k.internal().data();
    const scalar* nutb = nut.boundary().data();
    const Vec3* Ui = U.internal().data();
    const Vec3* Ub = U.boundary().data();
    const label* cells = wall.wallCells.data();
    const label* off = wall.wallOffsets.data();
    const label* faces = wall.wallFaces.data();
    scalar* ei = epsilon.internal().data();
    scalar* g = G.data();
    const scalar* fw = wall.faceWeight.empty() ? nullptr : wall.faceWeight.data();
    const scalar* lr = wall.lowRe.empty() ? nullptr : wall.lowRe.data();
    const scalar* z0 = wall.z0.empty() ? nullptr : wall.z0.data();
    const label* bk = wall.blender.empty() ? nullptr : wall.blender.data();
    const scalar* bn = wall.blendN.empty() ? nullptr : wall.blendN.data();
    const scalar ypl = wf.yPlusLam();
    parallel_for(
        wall.nWallCells, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar w = scalar(1) / static_cast<scalar>(off[i + 1] - off[i]);
            const scalar kc = ki[c];
            scalar eps = 0, gc = 0;
            for (label j = off[i]; j < off[i + 1]; ++j) {
                const label b = faces[j];
                const label f = m.nInternalFaces + b;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar magGradUw = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                // v2412 atmEpsilonWallFunction: y + z0 in the laws (y+ from y).
                const scalar yz = z0 ? y[b] + z0[b] : y[b];
                if (bk && bk[b] != blendStepwise) {
                    // v2412 blenders: the viscous and log-law values
                    // combined; G as in the stepwise form unless
                    // lowReCorrection drops it below yPlusLam.
                    const scalar yPlus = Cmu25 * y[b] * std::sqrt(kc) / nu;
                    const scalar vis = scalar(2) * kc * nu / (y[b] * y[b]);
                    const scalar lg = Cmu75 * std::pow(kc, scalar(1.5)) / (kappa * y[b]);
                    eps += w * wallBlend(bk[b], bn[b], vis, lg, yPlus, scalar(0.001), scalar(1));
                    if (!(lr && lr[b] > 0) || yPlus > ypl)
                        gc += w * (nutb[b] + nu) * magGradUw * Cmu25 * std::sqrt(kc) / (kappa * y[b]);
                    continue;
                }
                // v1912 lowReCorrection: the viscous-sublayer form below
                // yPlusLam.
                if (lr && lr[b] > 0 && Cmu25 * y[b] * std::sqrt(kc) / nu < ypl) {
                    eps += w * scalar(2) * kc * nu / (yz * yz);
                    continue;
                }
                eps += w * Cmu75 * std::pow(kc, scalar(1.5)) / (kappa * yz);
                gc += w * (nutb[b] + nu) * magGradUw * Cmu25 * std::sqrt(kc) / (kappa * yz);
            }
            applyWallFaceWeights(fw, faces, off[i], off[i + 1], eps, gc, ei[c], g[c]);
        });
    // Wall-face values follow the cell values (weighted faces only where
    // they act).
    scalar* eb = epsilon.boundary().data();
    for (label pi : patches) {
        const Patch& p = k.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                if (!fw || wallFunctionWeightTolerance < fw[bstart + i]) eb[bstart + i] = ei[m.owner[start + i]];
            });
        EddyViscosity::fixPatchValues(epsilon, pi);
    }
}

void foundationEpsilonWallFunction(const WallData& wall, const WallFunctionCoeffs& wf, scalar nu0, const scalar* vf,
                                   const fv::volScalarField& k, const fv::volScalarField& nut,
                                   const fv::volVectorField& U, fv::volScalarField& epsilon, Array<scalar>& G,
                                   const std::vector<label>& patches) {
    if (wall.nWallCells == 0) return;
    if (!wall.faceWeight.empty())
        io::refuse("epsilonWallFunction", "OpenFOAM 13 wall functions on cyclicACMI walls are not supported");
    const FvMeshView m = k.context().mesh().view();
    const scalar kappa = wf.kappa, yPlusLam = wf.yPlusLam();
    const scalar Cmu25 = std::pow(wf.Cmu, scalar(0.25)), Cmu75 = std::pow(wf.Cmu, scalar(0.75));
    const scalar* y = wall.y.data();
    const scalar* ki = k.internal().data();
    const scalar* nutb = nut.boundary().data();
    const Vec3* Ui = U.internal().data();
    const Vec3* Ub = U.boundary().data();
    const label* cells = wall.wallCells.data();
    const label* off = wall.wallOffsets.data();
    const label* faces = wall.wallFaces.data();
    scalar* ei = epsilon.internal().data();
    scalar* g = G.data();
    // Stitched meshes: the fraction of each wall cell the wall functions
    // constrain (OpenFOAM 13 wallCellFraction).
    const scalar* fr = wall.cellFraction.empty() ? nullptr : wall.cellFraction.data();
    scalar* wv = wall.wallCellValue.empty() ? nullptr : wall.wallCellValue.data();
    parallel_for(
        wall.nWallCells, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar kc = ki[c];
            scalar sumSw = 0, sumEps = 0, sumG = 0;
            for (label j = off[i]; j < off[i + 1]; ++j) {
                const label b = faces[j];
                const label f = m.nInternalFaces + b;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar yPlus = Cmu25 * y[b] * std::sqrt(kc) / nu;
                scalar gf = 0, ef = 0;
                if (yPlus > yPlusLam) {
                    const scalar magGradUw = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                    gf = (nutb[b] + nu) * magGradUw * Cmu25 * std::sqrt(kc) / (kappa * y[b]);
                    ef = Cmu75 * kc * std::sqrt(kc) / (kappa * y[b]);
                } else {
                    ef = 2 * kc * nu / (y[b] * y[b]);
                }
                const scalar a = m.magSf[f];
                sumSw += a;
                sumEps += a * ef;
                sumG += a * gf;
            }
            const scalar d = sumSw > scalar(1e-300) ? sumSw : scalar(1e-300);
            const scalar ev = sumEps / d, gv = sumG / d;
            if (fr) {
                const scalar f = fr[i];
                ei[c] = (1 - f) * ei[c] + f * ev;
                g[c] = (1 - f) * g[c] + f * gv;
                wv[c] = ev;
            } else {
                ei[c] = ev;
                g[c] = gv;
            }
        });
    scalar* eb = epsilon.boundary().data();
    for (label pi : patches) {
        const Patch& p = k.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(p.size, VELA_LAMBDA(label i) { eb[bstart + i] = ei[m.owner[start + i]]; });
        EddyViscosity::fixPatchValues(epsilon, pi);
    }
}

// ============================================================ kEpsilon

KEpsilon::KEpsilon(const ModelContext& mc, const io::Dictionary& coeffs) : KEpsilon(mc, FieldsOnly{}, "kEpsilon") {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    C3_ = coeff(coeffs, "C3", C3_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
    // OpenFOAM v2606's two-layer kEpsilon (default off) blends a one-equation
    // near-wall layer in; not implemented.
    if (coeffs.getOrDefault<bool>("twoLayerTreatment", false))
        io::refuse("kEpsilon",
                   "twoLayerTreatment true (OpenFOAM v2606 two-layer near-wall blending) is not implemented");
}

// ======================================================== mixtureKEpsilon

namespace {
// Device lambdas cannot live in constructors (nvcc needs the enclosing
// function's address), so the zeroing is a free function.
void zeroValues(scalar* v, label n) {
    if (n > 0) parallel_for(n, VELA_LAMBDA(label i) { v[i] = 0; });
}
}  // namespace

PhasePressure::PhasePressure(const ModelContext& mc, const io::Dictionary& coeffs) : EddyViscosity(mc) {
    if (!mc.services.volumetricFlux())
        io::refuse("phasePressure", "phasePressure is a two-phase model (twoPhaseEulerFoam phases only)");
    const auto req = [&](const char* k) {
        double x = 0;
        if (!coeffs.readIfPresent(k, x))
            throw std::runtime_error(coeffs.sourceName() + ": phasePressure: " + std::string(k) + " not found");
        return static_cast<scalar>(x);
    };
    // OpenFOAM 13 takes alphaMax from the phase (set by the solver).
    alphaMax_ = io::foundationDialect() && !coeffs.found("alphaMax") ? scalar(1) : req("alphaMax");
    preAlphaExp_ = req("preAlphaExp");
    expMax_ = req("expMax");
    g0_ = req("g0");
    // nut == 0, boundary included.
    zeroValues(nut_.internal().data(), nut_.internal().size());
    zeroValues(nut_.boundary().data(), nut_.boundary().size());
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.updateGhosts();
}

std::vector<io::FieldData> PhasePressure::writeData() const { return {solvers::toFieldData(nut_, nutData_)}; }

KineticTheory::KineticTheory(const ModelContext& mc, const io::Dictionary& coeffs)
    : EddyViscosity(mc),
      Theta_(readModelField(mc, "Theta", thetaData_)),
      lambda_(mc.U.context(), mc.fieldName("lambda"), scalar(0), "calculated"),
      nuFric_(mc.U.context(), mc.fieldName("nuFric"), scalar(0), "calculated"),
      gs0_(mc.U.context(), mc.fieldName("gs0"), scalar(0), "calculated"),
      kappa_(mc.U.context(), mc.fieldName("kappa"), scalar(0), "calculated") {
    if (!mc.services.volumetricFlux())
        io::refuse("kineticTheory", "kineticTheory is a two-phase model (twoPhaseEulerFoam phases only)");
    const auto num = [](const io::Dictionary& d, const char* k) {
        double x = 0;
        if (!d.readIfPresent(k, x))
            throw std::runtime_error(d.sourceName() + ": kineticTheory: " + std::string(k) + " not found");
        return static_cast<scalar>(x);
    };
    const auto model = [&](const char* key, std::initializer_list<const char*> names) {
        const std::string m = coeffs.get<std::string>(key);
        int k = 0;
        std::string list;
        for (const char* n : names) {
            if (m == n) return k;
            list += (k ? ", " : "") + std::string(n);
            ++k;
        }
        io::refuse("kineticTheory " + std::string(key) + " " + m,
                   std::string(key) + " " + m + " is not implemented yet (" + list + " are)");
        return 0;
    };
    equilibrium = coeffs.get<bool>("equilibrium");
    e = num(coeffs, "e");
    // (OpenFOAM 13 takes alphaMax from the phase: the solver sets it.)
    alphaMax = io::foundationDialect() && !coeffs.found("alphaMax") ? scalar(1) : num(coeffs, "alphaMax");
    alphaMinFriction = num(coeffs, "alphaMinFriction");
    residualAlpha = num(coeffs, "residualAlpha");
    maxNut = coeff(coeffs, "maxNut", 1000);
    // (OpenFOAM 13 names them granularViscosityModel and
    // granularConductivityModel.)
    const bool f13 = io::foundationDialect();
    viscosityModel =
        model(f13 ? "granularViscosityModel" : "viscosityModel", {"Gidaspow", "Syamlal", "HrenyaSinclair", "none"});
    conductivityModel =
        model(f13 ? "granularConductivityModel" : "conductivityModel", {"Gidaspow", "Syamlal", "HrenyaSinclair"});
    granularPressureModel = model("granularPressureModel", {"Lun", "SyamlalRogersOBrien"});
    radialModel = model("radialModel", {"SinclairJackson", "CarnahanStarling", "LunSavage"});
    frictionalStressModel = model("frictionalStressModel", {"JohnsonJackson", "Schaeffer", "JohnsonJacksonSchaeffer"});
    if (viscosityModel == 2 || conductivityModel == 2) {
        // HrenyaSinclair: L from HrenyaSinclairCoeffs (or the coefficients).
        const io::Dictionary* hd = coeffs.findDict("HrenyaSinclairCoeffs");
        L = num(hd ? *hd : coeffs, "L");
    }
    static const char* const fricNames[] = {"JohnsonJacksonCoeffs", "SchaefferCoeffs", "JohnsonJacksonSchaefferCoeffs"};
    const char* fricName = fricNames[frictionalStressModel];
    const io::Dictionary* jd = coeffs.findDict(fricName);
    const io::Dictionary& j = jd ? *jd : coeffs;
    if (frictionalStressModel != 1) {
        Fr = num(j, "Fr");
        eta = num(j, "eta");
        pExp = num(j, "p");
        alphaDeltaMin = num(j, "alphaDeltaMin");
    }
    // OpenFOAM: phi *= degToRad() (pi/180).
    phiFric = num(j, "phi");
    phiFric *= static_cast<scalar>(3.14159265358979323846 / 180.0);
    mc.U.context().registry().add(Theta_);
    mc.U.context().registry().add(nut_);
    mc.U.context().registry().add(nuFric_);
    mc.U.context().registry().add(gs0_);
    mc.U.context().registry().add(kappa_);
}

std::vector<io::FieldData> KineticTheory::writeData() const {
    io::FieldData fric = solvers::toFieldData(nuFric_, solvers::dimensions(0, 2, -1), "calculated");
    // (OpenFOAM 13 writes it as kineticTheory:nuFric.<phase>.)
    if (io::foundationDialect()) fric.name = "kineticTheory:" + fric.name;
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(Theta_, thetaData_), std::move(fric)};
}

MixtureKEpsilon::MixtureKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "mixtureKEpsilon") {
    if (!mc.services.volumetricFlux())
        io::refuse("mixtureKEpsilon", "mixtureKEpsilon is a two-phase model (twoPhaseEulerFoam phases only)");
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    C3_ = coeff(coeffs, "C3", C2_);
    Cp_ = coeff(coeffs, "Cp", Cp_);
    alphap_ = coeff(coeffs, "alphap", alphap_);
    correctNutBounds13_ = false;
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
}

// ============================================================ RNGkEpsilon

RNGkEpsilon::RNGkEpsilon(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "RNGkEpsilon") {
    rng_ = true;
    Cmu_ = coeff(coeffs, "Cmu", 0.0845);
    C1_ = coeff(coeffs, "C1", 1.42);
    C2_ = coeff(coeffs, "C2", 1.68);
    C3_ = coeff(coeffs, "C3", 0);
    sigmak_ = coeff(coeffs, "sigmak", 0.71942);
    sigmaEps_ = coeff(coeffs, "sigmaEps", 0.71942);
    eta0_ = coeff(coeffs, "eta0", 4.38);
    beta_ = coeff(coeffs, "beta", 0.012);
}

// ======================================================== buoyantKEpsilon

BuoyantKEpsilon::BuoyantKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "buoyantKEpsilon") {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    C3_ = coeff(coeffs, "C3", C3_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
    Cg_ = coeff(coeffs, "Cg", 1.0);
    buoyant_ = true;
}

Array<scalar> KEpsilon::buoyancyCoeff(bool epsilonEqn) const {
    const fv::volScalarField* rho = svc_.rho();
    const Vec3 g = buoyant_ && rho ? svc_.gravity() : Vec3{};
    // OpenFOAM SMALL.
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    if (!buoyant_ || !rho || !(std::sqrt(dot(g, g)) > small)) return Array<scalar>();
    const label nc = k_.context().nCells();
    const auto gradRho = fv::fvc::grad(*rho, schemes_.grad("grad(" + rho->name() + ")"));
    Array<scalar> out(nc);
    scalar* o = out.data();
    const Vec3* gr = gradRho.internal().data();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const Vec3* Ui = U_.internal().data();
    // OpenFOAM 13 divides by epsilon alone (v1912 epsilon + epsilonMin).
    const scalar cgCmu = Cg_ * Cmu_, epsMin = foundation_ ? scalar(0) : epsilonMin_, C1 = C1_;
    const scalar magG = std::sqrt(dot(g, g));
    const Vec3 gHat = (scalar(1) / magG) * g;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar Gcoef = cgCmu * ki[c] * dot(g, gr[c]) / (ei[c] + epsMin);
            if (epsilonEqn) {
                const scalar vv = dot(gHat, Ui[c]);
                const Vec3 perp = Ui[c] - vv * gHat;
                const scalar u = std::sqrt(dot(perp, perp)) + small;
                o[c] = C1 * std::tanh(std::abs(vv) / u) * Gcoef;
            } else {
                o[c] = Gcoef;
            }
        });
    return out;
}

KEpsilon::KEpsilon(const ModelContext& mc, FieldsOnly, const std::string& model)
    : EddyViscosity(mc), k_(readModelField(mc, "k", kData_)), epsilon_(readModelField(mc, "epsilon", epsData_)) {
    // Boundary conditions such as turbulentMixingLengthDissipationRateInlet read k.
    mc.U.context().registry().add(k_);
    mc.U.context().registry().add(epsilon_);

    readNutWallFunctions(model);
    const auto& patches = mc.U.context().patches();
    std::vector<bool> epsWall;
    epsWallPatches_ = epsilonWallFunctionPatches(epsData_, mc.U.context(), model, epsWall);
    readEpsilonWallCoeffs(epsData_, epsWallPatches_, model);
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& kt = kData_.patches[i].type;
        if (kt.find("WallFunction") != std::string::npos && kt != "kqRWallFunction" && kt != "kLowReWallFunction") {
            throw std::runtime_error(model + ": k boundary condition " + kt + " is not implemented");
        }
    }
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres, epsWall,
                         fixedInternalValuePatches(epsData_), foundation_);
    if (foundation_) setFoundationWallFractions(wall_, polyMesh_, mc.U.context().mesh());
    setWallBlender(wall_, epsData_, mc.U.context(), epsWallPatches_, "epsilonWallFunction", blendStepwise);
    setLowReCorrection(wall_, epsData_, mc.U.context(), epsWallPatches_);
    setWallRoughness(wall_, epsData_, mc.U.context(), epsWallPatches_);

    patchInternalStart(epsilon_, epsWallPatches_);
    bound(k_, kMin_);
    // OpenFOAM 13/14 have no epsilonMin (whose bound() replaces a value below
    // it by a local average): boundEpsilon, which validate() does.
    if (!foundation_) bound(epsilon_, epsilonMin_);
}

void KEpsilon::validate() { correctNut(); }

void freshOldTimeWallCells(fv::volScalarField& f, const WallData& w) {
    if (!f.takeFreshOldTime() || w.nWallCells == 0) return;
    const label* cells = w.wallCells.data();
    const scalar* fi = f.internal().data();
    scalar* fo = f.oldTimeRef().data();
    parallel_for(
        w.nWallCells, VELA_LAMBDA(label i) {
            const label c = cells[i];
            fo[c] = fi[c];
        });
}

void KEpsilon::storeOldTimes() {
    k_.storeOldTime();
    // OpenFOAM 13/14 make the first old level of epsilon when its equation
    // asks for it, after epsilonWallFunction has set the wall cells (only
    // the written ddt0 of a fixed cell sees it). Models with their own
    // correct() keep the old level at the start of the step.
    if (foundation_ && type() == "kEpsilon" && epsilon_.nOldTimes() == 0 && !epsilon_.hasRestartOldTime() &&
        !epsWallPatches_.empty() && (!rebuiltOnChangedMesh_ || std::getenv("VELA_REBUILT_WALL_OLD_TIME") != nullptr))
        lazyOld_ = true;
    else
        epsilon_.storeOldTime();
}

// OpenFOAM 13's boundEpsilon: epsilon >= Cmu k^2/(nutMaxCoeff nu) on the
// cells (nutMaxCoeff 1e5), so that nut stays below nutMaxCoeff nu ...
void KEpsilon::boundEpsilon13() {
    const label nc = k_.context().nCells();
    const scalar Cmu = Cmu_, nutMax = nutMaxCoeff13_, nu0 = nu_;
    const scalar* ki = k_.internal().data();
    const scalar* nuc = nuCells();
    scalar* ei = epsilon_.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar b = (Cmu * (ki[c] * ki[c])) / (nutMax * (nuc ? nuc[c] : nu0));
            if (ei[c] < b) ei[c] = b;
        });
    // ... and on the patches that take an assignment.
    const fv::FvView v = k_.context().view();
    const label nb = v.nBoundaryFaces;
    if (nb == 0) return;
    const scalar* kb = k_.boundary().data();
    const scalar* nub = nuFaces();
    const scalar* eb = epsilon_.boundary().data();
    Array<scalar> vals(nb);
    scalar* o = vals.data();
    parallel_for(
        nb, VELA_LAMBDA(label f) {
            const scalar b = (Cmu * (kb[f] * kb[f])) / (nutMax * (nub ? nub[f] : nu0));
            o[f] = eb[f] < b ? b : eb[f];
        });
    assignBoundaryValues(epsilon_, o);
}

void KEpsilon::correctNutPlus(const fv::volScalarField* extra) {
    const fv::FvView v = k_.context().view();
    if (foundation_ && !extra && correctNutBounds13_) boundEpsilon13();
    const scalar Cmu = Cmu_;
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    // Cmu*sqr(k)/epsilon.
    if (!extra) {
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * (ki[c] * ki[c]) / ei[c]; });
        parallel_for(
            v.nActiveBoundaryFaces,
            VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? Cmu * (kb[b] * kb[b]) / eb[b] : scalar(0); });
        const fv::Overset* ov = nut_.context().overset();
        if (io::esiSince(2212) && ov && !ov->solving()) {
            // v2412 overset: sqr(k), Cmu*sqr(k) and the division by epsilon
            // are each field results, interpolated at the acceptors (an
            // acceptor whose stencil holds another acceptor sees its donor's
            // interpolated value); correctBoundaryConditions adds one more.
            parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ki[c] * ki[c]; });
            ov->interpolateResult(ni);
            parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * ni[c]; });
            ov->interpolateResult(ni);
            parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ni[c] / ei[c]; });
            ov->interpolateResult(ni);
        }
    } else {
        const scalar* xi = extra->internal().data();
        const scalar* xb = extra->boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * (ki[c] * ki[c]) / ei[c] + xi[c]; });
        parallel_for(
            v.nActiveBoundaryFaces, VELA_LAMBDA(label b) {
                nb[b] = v.boundaryActive[b] != 0 ? Cmu * (kb[b] * kb[b]) / eb[b] + xb[b] : scalar(0);
            });
    }
    nutWallFunctions(k_);
    // Calculated and wall-function patches keep these values; other
    // patch types (zeroGradient, ...) are evaluated, as OpenFOAM's
    // nut = ...; nut.correctBoundaryConditions().
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void KEpsilon::epsilonWallFunction(Array<scalar>& G) {
    // Decomposed runs (v1912, OpenFOAM 13/14): epsilon's processor values stay those of its
    // last evaluation while the wall function changes the wall cells, so
    // the epsilon equation (convection limiter, gradients) sees the old
    // ones; solve() thaws them. v2412 evaluates the coupled patches after
    // the wall function (evaluateCoupled<coupledFvPatch>), so there they
    // are the new ones.
    if (!io::v2412Dialect() && !epsWallPatches_.empty()) {
        const Array<label> slots = processorGhostSlots();
        if (slots.size() > 0 && !epsilon_.ghostsFrozen()) epsilon_.freezeGhosts(slots);
    }
    if (foundation_) {
        models::foundationEpsilonWallFunction(wall_, wf_, nu_, nuFaces(), k_, nut_, U_, epsilon_, G, epsWallPatches_);
        lazyWallOldTime(epsilon_);
        return;
    }
    models::epsilonWallFunction(wall_, epsWf(), nu_, nuFaces(), k_, nut_, U_, epsilon_, G, epsWallPatches_);
}

void KEpsilon::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;

    const auto divU = this->divU();
    Array<scalar> G(nc);
    // GbyNu = gradU && dev(twoSymm(gradU)) feeds the epsilon source
    // directly (v1912: C1 GbyNu Cmu k, the RNG model's with R), so neither
    // the wall-function G nor nut reaches it: Euler-Euler phases leave nut
    // at its read values until the first correct, and after a mesh
    // refinement nut is the mapped field.
    nutMapped_ = false;
    Array<scalar> GbyNu(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        scalar* gn = GbyNu.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar gbn = devTwoSymmDdot(gu[c]);
                gn[c] = gbn;
                g[c] = ni[c] * gbn;
            });
    }
    // v2412 atmospheric fvOptions read kEpsilon:GbyNu and the coefficients.
    if (!rng_ && !foundation_) {
        if (auto t = std::dynamic_pointer_cast<fv::TurbulenceSourceTerms>(
                k_.context().registry().object(fv::TurbulenceSourceTerms::registryName))) {
            t->model = "kEpsilon";
            t->epsilon = true;
            t->Cmu = Cmu_;
            t->C1 = C1_;
            t->C2 = C2_;
            t->C3 = C3_;
            t->GbyNu = GbyNu.clone();
        }
    }
    // epsilon.boundaryFieldRef().updateCoeffs(): patch by patch, the first
    // epsilonWallFunction patch setting the wall cells' epsilon for all of
    // them, so a mapped patch before it samples the cells as they were.
    // (The other conditions' updates do not read the cells.)
    if (!epsWallPatches_.empty()) {
        const label first = *std::min_element(epsWallPatches_.begin(), epsWallPatches_.end());
        fv::PatchUpdateArgs args;
        args.internal = epsilon_.internal().data();
        args.boundary = epsilon_.boundary().data();
        for (label p = 0; p < first; ++p)
            if (epsilon_.patchField(p).type() == "mapped") epsilon_.patchField(p).update(args);
    }
    // OpenFOAM 13 RNGkEpsilon: R from the epsilon before the wall functions
    // update it, the source (C1 - R) G epsilon/k after them.
    Array<scalar> R13;
    if (foundation_ && rng_) {
        R13 = Array<scalar>(nc);
        const scalar* gn = GbyNu.data();
        const scalar* ki0 = k_.internal().data();
        const scalar* ei0 = epsilon_.internal().data();
        const scalar eta0 = eta0_, beta = beta_;
        scalar* r = R13.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar eta = std::sqrt(std::abs(gn[c])) * ki0[c] / ei0[c];
                const scalar eta3 = eta * (eta * eta);
                r[c] = (eta * (-eta / eta0 + scalar(1))) / (beta * eta3 + scalar(1));
            });
    }
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);
    if (lazyOld_) {
        epsilon_.storeOldTime();
        lazyOld_ = false;
    }
    if (foundation_) {
        // OpenFOAM 13 caches the model's G (named <type>:G) when controlDict
        // lists it under cacheTemporaryObjects; function objects read it
        // as a volScalarField::Internal of dimensions [0 2 -3].
        const std::string gName = std::string(rng_ ? "RNGkEpsilon" : type()) + ":G";
        if (!cachedG_) {
            cachedG_ = std::make_unique<fv::volScalarField>(k_.context(), gName, scalar(0), "calculated");
            k_.context().registry().add(gName, *cachedG_);
            k_.context().registry().setModelSource(gName, {0, 2, -3, 0, 0, 0, 0});
        }
        const scalar* gs = G.data();
        scalar* gc = cachedG_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { gc[c] = gs[c]; });
    }

    const scalar* dU = divU.internal().data();
    const scalar* ki = k_.internal().data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Dissipation equation.
    {
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        const scalar C1 = C1_, C2 = C2_, C3 = C3_;
        const scalar* ei = epsilon_.internal().data();
        const scalar* gn = GbyNu.data();
        const bool rng = rng_;
        // OpenFOAM 13: C1 G epsilon/k with G after the wall functions (v1912:
        // C1 GbyNu Cmu k).
        const bool of13 = foundation_ && !rng_;
        const scalar* gw = G.data();
        const scalar Cmu = Cmu_, eta0 = eta0_, beta = beta_;
        const scalar* r13 = R13.size() > 0 ? R13.data() : nullptr;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (of13) {
                    sup[c] = ((C1 * gw[c]) * ei[c]) / ki[c];
                } else if (r13) {
                    sup[c] = (((C1 - r13[c]) * gw[c]) * ei[c]) / ki[c];
                } else if (rng) {
                    const scalar eta = std::sqrt(std::abs(gn[c])) * ki[c] / ei[c];
                    const scalar eta3 = eta * (eta * eta);
                    const scalar R = (eta * (-eta / eta0 + scalar(1))) / (beta * eta3 + scalar(1));
                    sup[c] = (C1 - R) * gn[c] * Cmu * ki[c];
                } else {
                    sup[c] = C1 * gn[c] * Cmu * ki[c];
                }
                susv[c] = (scalar(2) / scalar(3) * C1 - C3) * dU[c];
                spp[c] = C2 * ei[c] / ki[c];
            });
        // Compressible: alpha*rho*(...) sources.
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        addEpsilonSource(eqn);
        if (buoyant_) {
            const Array<scalar> b = buoyancyCoeff(true);
            if (b.size() > 0) eqn.addSuSp(b);
        }
        freshOldTimeWallCells(epsilon_, wall_);
        relaxWallCells(eqn, finalIter, epsilon_);
        solve(eqn, finalIter);
        if (foundation_)
            boundEpsilon13();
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
            });
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(G);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(G, 1);
        addKSource(eqn);
        if (buoyant_) {
            const Array<scalar> b = buoyancyCoeff(false);
            if (b.size() > 0) eqn.addSuSp(b);
        }
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    correctNut();
}

PhaseKEpsilon::PhaseKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, std::string type)
    : KEpsilon(mc, coeffs), type_(std::move(type)) {
    if (!mc.services.volumetricFlux()) io::refuse(type_, type_ + " is a two-phase model (Euler-Euler phases only)");
    // v1912: LaheyKEpsilon's C3 defaults to C2, but kEpsilon has already
    // added its own C3 (0) to the coefficients, so both read the same C3.
    alphaInversion_ = coeff(coeffs, "alphaInversion", lahey() ? scalar(0.3) : scalar(0.7));
    if (lahey()) {
        Cp_ = coeff(coeffs, "Cp", Cp_);
        Cmub_ = coeff(coeffs, "Cmub", Cmub_);
        return;
    }
    // nutEff: READ_IF_PRESENT, otherwise a copy of nut (patch types and
    // values included).
    const std::string n = mc.fieldName("nutEff");
    if (mc.caseRef.hasField(n, mc.startTime)) {
        nutEffData_ = mc.caseRef.readField(n, mc.startTime);
    } else {
        nutEffData_ = nutData_;
    }
    nutEffData_.name = n;
    nutEff_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(mc.U.context(), nutEffData_));
}

void PhaseKEpsilon::addKSource(fv::fvScalarMatrix& eqn) {
    if (!kSource) throw std::logic_error(type_ + ": the solver did not set the coupling");
    const label nc = k_.context().nCells();
    Array<scalar> su(nc), sp(nc);
    kSource(su, sp);
    eqn.addSource(su, 1);
    eqn.addSp(sp);
}

void PhaseKEpsilon::addEpsilonSource(fv::fvScalarMatrix& eqn) {
    if (!epsilonSource) throw std::logic_error(type_ + ": the solver did not set the coupling");
    const label nc = k_.context().nCells();
    Array<scalar> su(nc), sp(nc);
    epsilonSource(su, sp);
    eqn.addSource(su, 1);
    eqn.addSp(sp);
}

void PhaseKEpsilon::correctNut() {
    if (lahey()) {
        // nut = Cmu k^2/epsilon + Cmub d_gas alpha_gas |U - U_gas|.
        if (!nutExtra) throw std::logic_error(type_ + ": the solver did not set the coupling");
        fv::volScalarField extra(k_.context(), "nutExtra", scalar(0), "calculated");
        nutExtra(extra);
        correctNutPlus(&extra);
        return;
    }
    correctNutPlus(nullptr);
    if (!nutEffUpdate) throw std::logic_error(type_ + ": the solver did not set the coupling");
    nutEffUpdate();
}

std::vector<io::FieldData> PhaseKEpsilon::writeData() const {
    std::vector<io::FieldData> out = KEpsilon::writeData();
    if (nutEff_) out.push_back(solvers::toFieldData(*nutEff_, nutEffData_));
    return out;
}

std::vector<io::FieldData> KEpsilon::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_),
            solvers::toFieldData(epsilon_, epsData_)};
}

}  // namespace vela::models
