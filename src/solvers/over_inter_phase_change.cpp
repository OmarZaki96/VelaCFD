// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overInterPhaseChangeDyMFoam (vela/solvers/over_inter_phase_change.hpp):
// OpenFOAM v2412's step order (mesh update and overset masks, alpha with the
// mass transfer sources, interface curvature, U equation, p_rgh correctors
// with the vDotP terms, turbulence) on top of OverInterSolver.
#include "vela/solvers/over_inter_phase_change.hpp"

#include <cmath>
#include <ostream>

#include "phase_change_rates.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

OverInterPhaseChangeSolver::OverInterPhaseChangeSolver(const std::string& caseDir, std::ostream& log)
    : OverInterSolver(caseDir, log) {
    if (!v24_)
        io::refuse("overset",
                   "overInterPhaseChangeDyMFoam is an OpenFOAM v2412 solver (holeLayers/useLayer or a v2412 "
                   "banner select its rules)");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("interPhaseChangeFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                      " must be Euler in overInterPhaseChangeDyMFoam cases");
    }
    // createDyMControls.H reads ddtCorr (this solver's pEqn has none).
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) (void)d->getOrDefault<bool>("ddtCorr", true);
    if (!fvOptions_->empty())
        io::refuse("interPhaseChangeFoamFvOptions",
                   "fvOptions in overInterPhaseChangeDyMFoam cases are not implemented yet");
    const phase_change::Params pc =
        phase_change::readParams(*transportDict_, case_.dir() + "/constant/transportProperties", rho1_, rho2_, log_);
    model_ = pc.model;
    if (model_ != 2)
        io::refuse("phaseChangeTwoPhaseMixture",
                   "overInterPhaseChangeDyMFoam: only the SchnerrSauer model is validated on overset meshes so far");
    pSat_ = pc.pSat;
    Cc_ = pc.Cc;
    Cv_ = pc.Cv;
    mc_ = pc.mc;
    mv_ = pc.mv;
    n_ = pc.n;
    dNuc_ = pc.dNuc;
    // interPhaseChangeFoam's alpha equation and controls; no oversetAdjustPhi.
    phaseChange_ = true;
    adjustFringe_ = false;
    alphaApplyPrevCorr_ = false;
    scAlpha_ = 0;
    alphaSourceForm_ = AlphaSourceForm::phaseChange;
    zeroBoundaryPhic_ = false;
    alphaCourantControl_ = false;
    mixtureEnabled_ = false;
}

OverInterPhaseChangeSolver::~OverInterPhaseChangeSolver() = default;

void OverInterPhaseChangeSolver::correctMixture() {
    if (mixtureEnabled_) OverInterSolver::correctMixture();
}

std::unique_ptr<fv::volScalarField> OverInterPhaseChangeSolver::faceForceDensity() const {
    // ghf*fvc::snGrad(rho): rho itself, not cellMask*rho.
    return nullptr;
}

void OverInterPhaseChangeSolver::rates(bool pressure, Array<scalar>& c, Array<scalar>& v) const {
    const label nc = ctx_->nCells();
    const phase_change::Rates r = phase_change::makeRates(model_, rho1_, rho2_, pSat_, Cc_, Cv_, mc_, mv_, n_, dNuc_);
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    const scalar* a = alpha1_->internal().data();
    const scalar* p = pStatic_->internal().data();
    const scalar r1 = scalar(1) / rho1_, d12 = scalar(1) / rho1_ - scalar(1) / rho2_;
    if (overset_ && !overset_->solving()) {
        schnerrSauerPasses(pressure, c, v);
        return;
    }
    if (pressure) {
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                scalar mc, mv;
                r.mDotP(a[i], p[i], mc, mv);
                co[i] = d12 * mc;
                vo[i] = d12 * mv;
            });
    } else {
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                scalar mc, mv;
                r.mDotAlphal(a[i], p[i], mc, mv);
                const scalar k = r1 - a[i] * d12;
                co[i] = k * mc;
                vo[i] = k * mv;
            });
    }
}

// v2412 SchnerrSauer on an overset mesh: every field operation of pCoeff,
// mDotAlphal / mDotP and vDotAlphal / vDotP is a field result whose acceptor
// values are interpolated from the donors (one pass per operation).
void OverInterPhaseChangeSolver::schnerrSauerPasses(bool pressure, Array<scalar>& c, Array<scalar>& v) const {
    const label nc = ctx_->nCells();
    const fv::Overset& ov = *overset_;
    const scalar* a = alpha1_->internal().data();
    const scalar* p = pStatic_->internal().data();
    const scalar pi = scalar(3.14159265358979323846);
    const scalar rho1 = rho1_, rho2 = rho2_, pSat = pSat_, Cc = Cc_, Cv = Cv_;
    const scalar Vnuc = n_ * pi * (dNuc_ * dNuc_ * dNuc_) / scalar(6);
    const scalar aN1 = scalar(1) + Vnuc / (scalar(1) + Vnuc);
    const scalar k4 = (scalar(4) * pi * n_) / scalar(3);
    const scalar K = (scalar(3) * rho1 * rho2) * std::sqrt(scalar(2) / (scalar(3) * rho1));
    const scalar r1 = scalar(1) / rho1, d12 = scalar(1) / rho1 - scalar(1) / rho2;
    Array<scalar> laA(nc), rhoA(nc), tA(nc), uA(nc), pcA(nc), dA(nc), mcA(nc), mvA(nc);
    scalar* la = laA.data();
    scalar* rh = rhoA.data();
    scalar* t = tA.data();
    scalar* u = uA.data();
    scalar* pc = pcA.data();
    scalar* d = dA.data();
    scalar* mc = mcA.data();
    scalar* mv = mvA.data();
    // pCoeff(p): limitedAlpha1, rho, rRb, the pressure part.
    parallel_for(nc, VELA_LAMBDA(label i) { la[i] = a[i] < 0 ? scalar(0) : (a[i] > 1 ? scalar(1) : a[i]); });
    ov.interpolateResult(la);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = la[i] * rho1; });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = scalar(1) - la[i]; });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = u[i] * rho2; });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { rh[i] = t[i] + u[i]; });
    ov.interpolateResult(rh);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = k4 * la[i]; });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = aN1 - la[i]; });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = t[i] / u[i]; });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = std::pow(t[i], scalar(1.0 / 3.0)); });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { pc[i] = K * t[i]; });
    ov.interpolateResult(pc);
    parallel_for(nc, VELA_LAMBDA(label i) { d[i] = p[i] - pSat; });
    ov.interpolateResult(d);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = std::abs(d[i]); });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = u[i] + scalar(0.01) * pSat; });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = std::sqrt(u[i]); });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { u[i] = rh[i] * u[i]; });
    ov.interpolateResult(u);
    parallel_for(nc, VELA_LAMBDA(label i) { pc[i] = pc[i] / u[i]; });
    ov.interpolateResult(pc);
    // p - pSat again (mDot*), the same values as d.
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    if (!pressure) {
        // Cc*la*pCoeff*max(p - pSat, 0); Cv*(1 + alphaNuc - la)*pCoeff*min(p - pSat, 0)
        parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = Cc * la[i]; });
        ov.interpolateResult(mc);
        parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = mc[i] * pc[i]; });
        ov.interpolateResult(mc);
        parallel_for(nc, VELA_LAMBDA(label i) { t[i] = d[i] > 0 ? d[i] : scalar(0); });
        ov.interpolateResult(t);
        parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = mc[i] * t[i]; });
        ov.interpolateResult(mc);
        parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = aN1 - la[i]; });
        ov.interpolateResult(mv);
        parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = Cv * mv[i]; });
        ov.interpolateResult(mv);
        parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = mv[i] * pc[i]; });
        ov.interpolateResult(mv);
        parallel_for(nc, VELA_LAMBDA(label i) { t[i] = d[i] < 0 ? d[i] : scalar(0); });
        ov.interpolateResult(t);
        parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = mv[i] * t[i]; });
        ov.interpolateResult(mv);
        // alphalCoeff = 1/rho1 - alpha1*(1/rho1 - 1/rho2)
        parallel_for(nc, VELA_LAMBDA(label i) { t[i] = a[i] * d12; });
        ov.interpolateResult(t);
        parallel_for(nc, VELA_LAMBDA(label i) { t[i] = r1 - t[i]; });
        ov.interpolateResult(t);
        parallel_for(nc, VELA_LAMBDA(label i) { co[i] = t[i] * mc[i]; });
        ov.interpolateResult(co);
        parallel_for(nc, VELA_LAMBDA(label i) { vo[i] = t[i] * mv[i]; });
        ov.interpolateResult(vo);
        return;
    }
    // apCoeff = la*pCoeff; Cc*(1 - la)*pos0(p - pSat)*apCoeff;
    // (-Cv)*(1 + alphaNuc - la)*neg(p - pSat)*apCoeff; times 1/rho1 - 1/rho2.
    parallel_for(nc, VELA_LAMBDA(label i) { pc[i] = la[i] * pc[i]; });
    ov.interpolateResult(pc);
    parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = scalar(1) - la[i]; });
    ov.interpolateResult(mc);
    parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = Cc * mc[i]; });
    ov.interpolateResult(mc);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = d[i] >= 0 ? scalar(1) : scalar(0); });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = mc[i] * t[i]; });
    ov.interpolateResult(mc);
    parallel_for(nc, VELA_LAMBDA(label i) { mc[i] = mc[i] * pc[i]; });
    ov.interpolateResult(mc);
    parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = aN1 - la[i]; });
    ov.interpolateResult(mv);
    parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = (-Cv) * mv[i]; });
    ov.interpolateResult(mv);
    parallel_for(nc, VELA_LAMBDA(label i) { t[i] = d[i] < 0 ? scalar(1) : scalar(0); });
    ov.interpolateResult(t);
    parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = mv[i] * t[i]; });
    ov.interpolateResult(mv);
    parallel_for(nc, VELA_LAMBDA(label i) { mv[i] = mv[i] * pc[i]; });
    ov.interpolateResult(mv);
    parallel_for(nc, VELA_LAMBDA(label i) { co[i] = d12 * mc[i]; });
    ov.interpolateResult(co);
    parallel_for(nc, VELA_LAMBDA(label i) { vo[i] = d12 * mv[i]; });
    ov.interpolateResult(vo);
}

void OverInterPhaseChangeSolver::alphaEqnStart(const fv::surfaceScalarField& phiCN) {
    // divU = fvc::div(phi + mesh.phi()) (the mesh moves).
    fv::surfaceScalarField phiAbs(*ctx_, "phi+meshPhi");
    phiAbs.values() = phiCN.values().clone();
    makeRelative(phiAbs, -1);
    const fv::volScalarField d = fv::fvc::div(phiAbs);
    divU_ = d.internal().clone();
    Array<scalar> c, v;
    rates(false, c, v);
    const label nc = ctx_->nCells();
    SpAlpha_ = Array<scalar>(nc);
    scalar* sp = SpAlpha_.data();
    const scalar* cc = c.data();
    const scalar* vv = v.data();
    parallel_for(nc, VELA_LAMBDA(label i) { sp[i] = vv[i] - cc[i]; });
    if (!overset_->solving()) overset_->interpolateResult(sp);
    SuAlpha_ = std::move(c);
}

bool OverInterPhaseChangeSolver::alphaSources(const fv::surfaceScalarField& /*phiCN*/, Array<scalar>& Sp,
                                              Array<scalar>& Su, Array<scalar>& divU) {
    Sp = SpAlpha_.clone();
    Su = SuAlpha_.clone();
    divU = divU_.clone();
    return true;
}

void OverInterPhaseChangeSolver::addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) {
    const label nc = ctx_->nCells();
    if (firstNonOrth) {
        Array<scalar> c, v;
        rates(true, c, v);
        pDiag_ = Array<scalar>(nc);
        pSrc_ = Array<scalar>(nc);
        scalar* dg = pDiag_.data();
        scalar* sr = pSrc_.data();
        const scalar* cc = c.data();
        const scalar* vv = v.data();
        const scalar* r = rho_->internal().data();
        const scalar* g = gh_->internal().data();
        const scalar ps = pSat_;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                dg[i] = vv[i] - cc[i];
                sr[i] = dg[i] * (ps - r[i] * g[i]);
            });
    }
    const fv::FvView v = ctx_->view();
    scalar* D = pEqn.ldu().diag().data();
    scalar* S = pEqn.source().data();
    const scalar* dg = pDiag_.data();
    const scalar* sr = pSrc_.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar V = v.m.V[i];
            S[i] -= V * sr[i];
            D[i] -= V * dg[i];
        });
}

void OverInterPhaseChangeSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    rho00_ = std::move(rho0_);
    rho0_ = rho_->internal().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    d->findEntry("checkMeshCourantNo");
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const label nc = ctx_->nCells(), nf = ctx_->nFaces();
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
            scalar* rp = rhoPhi_->values().data();
            const scalar* m = fm.data();
            parallel_for(nf, VELA_LAMBDA(label f) { rp[f] *= m[f]; });
        }
        correctInterface();
        // - fvm::Sp(fvc::ddt(rho) + fvc::div(rhoPhi), U).
        {
            const fv::volScalarField dv = fv::fvc::div(*rhoPhi_);
            Array<scalar>& ce = contErr_;
            ce = dv.internal().clone();
            scalar* o2 = ce.data();
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.data();
            const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
            parallel_for(nc, VELA_LAMBDA(label i) { o2[i] = rDt * (r[i] - r0[i]) + o2[i]; });
            overset_->interpolateResult(o2);
            momentumSp_ = &contErr_;
        }
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor)
            io::refuse("overset", "overInterPhaseChangeDyMFoam: the momentum predictor is not supported yet");
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRghOverset(*UEqn, o, false);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

void OverInterPhaseChangeSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    OverInterSolver::extraWriteData(data);
}

}  // namespace vela::solvers
