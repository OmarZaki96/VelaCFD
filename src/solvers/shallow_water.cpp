// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// shallowWaterFoam (OpenFOAM v1912). Per time step and PIMPLE outer
// corrector:
//   hUEqn = ddt(hU) + div(phiv, hU),  phiv = phi/interpolate(h)
//   solve(hUEqn + (F ^ hU) == -|g| h grad(h + h0))
// then per corrector, with rAU = 1/A and ghrAUf = |g| interpolate(h rAU):
//   HbyA = rAU (H - F ^ hU)
//   phiHbyA = flux(HbyA) + interpolate(rAU) ddtCorr(hU, phi) - ghrAUf |Sf| snGrad(h0)
//   ddt(h) + div(phiHbyA) - laplacian(ghrAUf, h) = 0,  phi = phiHbyA + flux
//   hU = HbyA - rAU h |g| grad(h + h0)
// and after the outer loop U = hU/h and hTotal = h + h0.
#include "vela/solvers/shallow_water.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }

// "g [0 1 -2 0 0 0 0] (0 0 -9.81);", "g g [..] (..);" or "g (..);".
Vec3 readVectorEntry(const io::Dictionary& d, const std::string& key, const std::string& file) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(file + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    std::vector<double> v;
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isPunct(']')) break;
        if (it->isNumber()) v.push_back(it->number());
    }
    if (v.size() != 3) throw std::runtime_error(file + ": cannot read the vector " + key);
    return Vec3{static_cast<scalar>(v[2]), static_cast<scalar>(v[1]), static_cast<scalar>(v[0])};
}

}  // namespace

ShallowWaterSolver::ShallowWaterSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s;
          s.passive = true;
          s.velocityName = "hU";
          s.phiLength = 4;  // phi = fvc::flux(hU)
          return s;
      }()) {
    if (!mrf_->empty()) io::refuse("MRFProperties", "shallowWaterFoam does not use MRF zones");
    const fv::FvContext& ctx = *ctx_;

    log_ << "\nReading gravitationalProperties\n";
    const std::string file = case_.constantDir() + "/gravitationalProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary gp;
    gp = io::readDictionary(file, po);
    io::notices().watch(gp, file, {});
    const Vec3 g = readVectorEntry(gp, "g", file);
    const bool rotating = gp.get<bool>("rotating");
    const Vec3 Omega = rotating ? readVectorEntry(gp, "Omega", file) : Vec3{};
    magg_ = mag(g);
    gHat_ = Vec3{g.x / magg_, g.y / magg_, g.z / magg_};
    const Vec3 twoOmega{scalar(2) * Omega.x, scalar(2) * Omega.y, scalar(2) * Omega.z};
    F_ = dot(twoOmega, gHat_) * gHat_;

    log_ << "Reading field h\n\n";
    hData_ = case_.readField("h", startTimeName_);
    h_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, hData_));
    ctx_->registry().add(*h_);

    log_ << "Reading field h0 if present\n\n";
    if (case_.hasField("h0", "constant")) {
        h0_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, case_.readField("h0", "constant")));
    } else {
        h0_ = std::make_unique<fv::volScalarField>(ctx, "h0", scalar(0), "calculated");
    }

    log_ << "Reading field U\n\n";
    Uplain_ = std::make_unique<fv::volVectorField>(ctx, "U", Vec3{}, "calculated");
    log_ << "Creating field hTotal for post processing\n\n";
    if (case_.hasField("hTotal", startTimeName_)) {
        hTotalFromFile_ = true;
        hTotalData_ = case_.readField("hTotal", startTimeName_);
        hTotal_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, hTotalData_));
    } else {
        hTotal_ = std::make_unique<fv::volScalarField>(ctx, "hTotal", scalar(0), "calculated");
    }
    updateDerived();
    log_ << "Creating Coriolis Force\n";
    reportNotices(false);
}

const fv::volScalarField* ShallowWaterSolver::findExtraScalarField(const std::string& name) const {
    if (name == "h") return h_.get();
    if (name == "h0") return h0_.get();
    if (name == "hTotal") return hTotal_.get();
    return nullptr;
}

void ShallowWaterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*h_, hData_));
    data.push_back(toFieldData(*Uplain_, dimensions(0, 1, -1)));
    data.push_back(hTotalFromFile_ ? toFieldData(*hTotal_, hTotalData_) : toFieldData(*hTotal_, dimensions(0, 1, 0)));
}

fv::volScalarField ShallowWaterSolver::depthPlusBed() const {
    fv::volScalarField s(*ctx_, "(h+h0)", scalar(0), "calculated");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* a = h_->internal().data();
    const scalar* b = h0_->internal().data();
    scalar* o = s.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] + b[c]; });
    const scalar* ab = h_->boundary().data();
    const scalar* bb = h0_->boundary().data();
    scalar* ob = s.boundary().data();
    parallel_for(nb, VELA_LAMBDA(label k) { ob[k] = ab[k] + bb[k]; });
    s.evaluateCoupled();
    return s;
}

void ShallowWaterSolver::updateDerived() {
    // U == hU/h and hTotal == h + h0 (forced assignment, boundaries too).
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const Vec3* hu = U_->internal().data();
    const scalar* h = h_->internal().data();
    const scalar* h0 = h0_->internal().data();
    Vec3* u = Uplain_->internal().data();
    scalar* ht = hTotal_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            u[c] = hu[c] / h[c];
            ht[c] = h[c] + h0[c];
        });
    const Vec3* hub = U_->boundary().data();
    const scalar* hb = h_->boundary().data();
    const scalar* h0b = h0_->boundary().data();
    Vec3* ub = Uplain_->boundary().data();
    scalar* htb = hTotal_->boundary().data();
    parallel_for(
        nb, VELA_LAMBDA(label k) {
            ub[k] = hb[k] != scalar(0) ? hub[k] / hb[k] : Vec3{};
            htb[k] = hb[k] + h0b[k];
        });
    Uplain_->evaluateCoupled();
    hTotal_->evaluateCoupled();
}

void ShallowWaterSolver::logCourant() const {
    // sum |phi| / h per cell (CourantNo.H of shallowWaterFoam) and the
    // gravity-wave number from interpolate(sqrt(h)) |Sf|.
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* h = h_->internal().data();
    fv::volScalarField sqrtH(*ctx_, "sqrt(h)", scalar(0), "calculated");
    {
        const scalar* hb = h_->boundary().data();
        scalar* s = sqrtH.internal().data();
        scalar* sb = sqrtH.boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { s[c] = std::sqrt(h[c]); });
        parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label k) { sb[k] = std::sqrt(hb[k]); });
        sqrtH.evaluateCoupled();
    }
    const auto sqrtHf = fv::fvc::interpolate(sqrtH);
    const scalar* sh = sqrtHf.values().data();
    const SumsMaxes<2> r = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            s /= h[c];
            SumsMaxes<2> t;
            t.v[0] = s;
            t.v[1] = v.m.V[c];
            t.v[2] = s / v.m.V[c];
            return t;
        });
    // Gravity-wave number: max of sum(interpolate(sqrt(h)) |Sf|) / V.
    const SumsMaxes<1> rw = parallel_sum<SumsMaxes<1>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar w = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                w += v.active(f) * sh[f] * v.m.magSf[f];
            }
            SumsMaxes<1> t;
            t.v[0] = 0;
            t.v[1] = w / v.m.V[c];
            return t;
        });
    scalar sums[2] = {r.v[0], r.v[1]};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar co = scalar(0.5) * parallel::max(r.v[2]) * dt;
    const scalar meanCo = scalar(0.5) * (sums[0] / sums[1]) * dt;
    const scalar waveCo = scalar(0.25) * parallel::max(rw.v[1]) * std::sqrt(magg_) * dt;
    log_ << "Courant number mean: " << num(meanCo) << " max: " << num(co) << "\n";
    log_ << "Gravity wave Courant number max: " << num(waveCo) << "\n";
}

void ShallowWaterSolver::constrainToSurface() {
    if (!(ctx_->solveDirection(0) && ctx_->solveDirection(1) && ctx_->solveDirection(2))) return;
    const Vec3 n = gHat_;
    Vec3* hu = U_->internal().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { hu[c] = hu[c] - dot(n, hu[c]) * n; });
}

fv::volVectorField ShallowWaterSolver::hbyA(const fv::fvVectorMatrix& hUEqn, const fv::volScalarField& rAU) const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const fv::FvView v = ctx.view();
    const fv::volVectorField& hU = *U_;
    const Vec3 F = F_;
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    const Array<Vec3> H = hUEqn.H();
    const Vec3* ph = H.data();
    const scalar* r = rAU.internal().data();
    const Vec3* hu = hU.internal().data();
    Vec3* hb = HbyA.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * (ph[c] - cross(F, hu[c])); });
    HbyA.correctBoundaryConditions();
    // HbyA starts as a copy of hU and takes rAU*(H - F ^ hU) by field
    // assignment: fixed-value patches ignore it (they keep hU's values),
    // transform patches (slip, symmetry) re-evaluate from the new internal
    // values, and the others take the assigned boundary values, with H and
    // rAU extrapolated from the cells and hU's own boundary values.
    const Vec3* hub = hU.boundary().data();
    const scalar* rb = rAU.boundary().data();
    Vec3* hbb = HbyA.boundary().data();
    for (label i = 0; i < hU.nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = hU.patchField(i);
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        const label b0 = pf.boundaryStart(), s0 = pf.start();
        if (dynamic_cast<const fv::SymmetryPatchField<Vec3>*>(&pf)) {
            pf.evaluate(HbyA.internal().data(), hbb);
        } else if (!pf.assignable()) {
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = hub[b0 + k]; });
        } else {
            parallel_for(
                pf.size(), VELA_LAMBDA(label k) {
                    const label o = v.m.owner[s0 + k];
                    hbb[b0 + k] = rb[b0 + k] * (ph[o] - cross(F, hub[b0 + k]));
                });
        }
    }
    return HbyA;
}

void ShallowWaterSolver::correctHeight(fv::fvVectorMatrix& hUEqn, bool finalOuter, bool finalCorr, label nNonOrth) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volScalarField& h = *h_;
    const scalar magg = magg_;

    // rAU = 1/A (boundary extrapolated).
    fv::volScalarField rAU(ctx, "(1|A(hU))", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = hUEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // ghrAUf = |g| interpolate(h*rAU).
    fv::surfaceScalarField ghrAUf(ctx, "ghrAUf");
    {
        fv::volScalarField hrAU(ctx, "(h*rAU)", scalar(0), "calculated");
        const scalar* hi = h.internal().data();
        const scalar* hb = h.boundary().data();
        const scalar* ri = rAU.internal().data();
        const scalar* rb = rAU.boundary().data();
        scalar* o = hrAU.internal().data();
        scalar* ob = hrAU.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = hi[c] * ri[c]; });
        parallel_for(nb, VELA_LAMBDA(label k) { ob[k] = hb[k] * rb[k]; });
        hrAU.evaluateCoupled();
        ghrAUf = fv::fvc::interpolate(hrAU);
        scalar* g = ghrAUf.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { g[f] = magg * g[f]; });
    }
    // phiHbyA = flux(HbyA) + interpolate(rAU)*ddtCorr(hU, phi) - phih0.
    fv::volVectorField HbyA = hbyA(hUEqn, rAU);
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    addDdtCorr(phiHbyA, rAU, true);
    {
        const auto sn = fv::fvc::snGrad(*h0_, schemes_.snGrad("snGrad(h0)"));
        const scalar* s = sn.values().data();
        const scalar* g = ghrAUf.values().data();
        scalar* p = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { p[f] -= v.active(f) * ((g[f] * v.m.magSf[f]) * s[f]); });
    }

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(ghrAUf,h)");
    const fv::GradScheme gradH = schemes_.grad("grad(h)");
    const fv::DdtScheme ddtH = schemes_.ddt("ddt(h)");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    Array<scalar> negDiv(nc);
    {
        const scalar* d = divPhiHbyA.internal().data();
        scalar* n = negDiv.data();
        parallel_for(nc, VELA_LAMBDA(label c) { n[c] = -d[c]; });
    }
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        fv::fvScalarMatrix hEqn = fv::fvm::ddt(h, time_->deltaT(), ddtH, time_->deltaT0());
        hEqn -= fv::fvm::laplacian(ghrAUf, h, lapS, gradH);
        hEqn.addSource(negDiv, 1);
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        (void)finalOuter;
        const bool finalInner = finalCorr && finalNonOrth;
        logSolve(hEqn.solve(linearSolver(finalInner ? "hFinal" : "h")));
        if (finalNonOrth) {
            const auto fl = hEqn.flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = a[f] + b[f]; });
        }
    }

    // hU = HbyA - rAU*h*|g|*grad(h + h0).
    {
        const auto gr = fv::fvc::grad(depthPlusBed(), schemes_.grad("grad((h+h0))"));
        const Vec3* g = gr.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        const scalar* hi = h.internal().data();
        Vec3* hu = U_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hu[c] = hb[c] - ((r[c] * hi[c]) * magg) * g[c]; });
    }
    constrainToSurface();
    U_->correctBoundaryConditions();
}

void ShallowWaterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    h_->storeOldTime();
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    static const io::Dictionary empty;
    const io::Dictionary& d = pd ? *pd : empty;
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    fv::volVectorField& hU = *U_;
    const fv::DivScheme ds = schemes_.div("div(phiv,hU)");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(hU)" : ds.interp.gradName);
    const fv::DdtScheme ddtS = schemes_.ddt("ddt(hU)");
    const label nc = ctx_->nCells(), nf = ctx_->nFaces();
    const scalar magg = magg_;
    const Vec3 F = F_;
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        // phiv = phi/interpolate(h).
        fv::surfaceScalarField phiv(*ctx_, "phiv");
        {
            const auto hf = fv::fvc::interpolate(*h_);
            const scalar* a = phi_->values().data();
            const scalar* b = hf.values().data();
            const fv::FvView v = ctx_->view();
            scalar* o = phiv.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? a[f] / b[f] : scalar(0); });
        }
        fv::fvVectorMatrix hUEqn = fv::fvm::ddt(hU, time_->deltaT(), ddtS, time_->deltaT0());
        hUEqn += fv::fvm::div(phiv, hU, ds, dg);
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", hU.name(), final);
        if (alpha > 0) hUEqn.relax(static_cast<scalar>(alpha));
        if (momentumPredictor) {
            // solve(hUEqn + (F ^ hU) == -|g| h grad(h + h0)).
            const auto gr = fv::fvc::grad(depthPlusBed(), schemes_.grad("grad((h+h0))"));
            Array<Vec3> su(nc);
            const Vec3* g = gr.internal().data();
            const scalar* hi = h_->internal().data();
            const Vec3* hu = hU.internal().data();
            Vec3* s = su.data();
            parallel_for(nc, VELA_LAMBDA(label c) { s[c] = ((-magg) * hi[c]) * g[c] - cross(F, hu[c]); });
            logSolve(hUEqn.solve(linearSolver(final ? "hUFinal" : "hU"), su));
            constrainToSurface();
            hU.correctBoundaryConditions();
        }
        for (label corr = 1; corr <= nCorr; ++corr) correctHeight(hUEqn, final, corr == nCorr, nNonOrth);
    }
    updateDerived();
}

int ShallowWaterSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "\n Time = " << time_->timeName() << "\n\n";
        logCourant();
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
