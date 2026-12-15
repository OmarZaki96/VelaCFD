// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// sonicLiquidFoam: the algorithm of OpenFOAM v1912's sonicLiquidFoam.C,
// step by step (written from the documented equations, no OpenFOAM code).
#include "vela/solvers/sonic_liquid.hpp"

#include <chrono>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// "key value;", "key [dims] value;" or "key key [dims] value;" of a
// dictionary file under constant/.
scalar readConstant(const io::Dictionary& d, const std::string& file, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw io::ParseError(file + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw io::ParseError(file + ": cannot read a value for " + key);
}

io::Dictionary readConstantDict(const io::Case& c, const std::string& name) {
    const std::string file = c.constantDir() + "/" + name;
    if (!io::fileExists(file)) throw io::ParseError(c.constantDir() + ": " + name + " not found");
    io::ParseOptions po;
    po.caseDir = c.dir();
    io::Dictionary d = io::readDictionary(file, po);
    io::notices().watch(d, file);
    return d;
}

}  // namespace

SonicLiquidSolver::SonicLiquidSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", Setup{"p", false, true, ""}) {
    const fv::FvContext& ctx = *ctx_;
    ctx_->registry().setMassFlux("phi");  // kg/s

    log_ << "Reading thermodynamicProperties\n\n";
    {
        const std::string file = case_.constantDir() + "/thermodynamicProperties";
        const io::Dictionary d = readConstantDict(case_, "thermodynamicProperties");
        rho0_ = readConstant(d, file, "rho0");
        p0_ = readConstant(d, file, "p0");
        psi_ = readConstant(d, file, "psi");
        rhoO_ = rho0_ - psi_ * p0_;
    }
    log_ << "Reading transportProperties\n\n";
    {
        const std::string file = case_.constantDir() + "/transportProperties";
        const io::Dictionary d = readConstantDict(case_, "transportProperties");
        mu_ = readConstant(d, file, "mu");
    }

    // Unsupported combinations.
    for (const char* term : {"ddt(rho,U)", "ddt(rho)", "ddt(psi,p)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes",
                       std::string("sonicLiquidFoam cases support the Euler time derivative only (") + term + ")");
    }
    if (!mrf_->empty()) io::notices().ignored("constant/MRFProperties", "", "sonicLiquidFoam has no MRF zones");
    if (!fvOptions_->options().empty())
        io::notices().ignored("fvOptions", "", "sonicLiquidFoam applies no finite-volume options");
    if (!turbulenceProps_->file.empty() && turbulenceProps_->simulationType != "laminar")
        io::notices().ignored(turbulenceProps_->file, "simulationType",
                              "sonicLiquidFoam is laminar and reads no momentum transport model");
    for (label i = 0; i < U_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U_->patchField(i);
        const std::string t = pf.type();
        if (t == "partialSlip" || t == "fixedNormalSlip" || t == "wedge" || t == "directionMixed")
            io::refuse("boundaryField", "U patch " + polyMesh_->patches[static_cast<std::size_t>(i)].name + ": type " +
                                            t + " is not supported in sonicLiquidFoam cases yet");
    }

    // rho = rhoO + psi*p (never read).
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", scalar(0), "calculated");
    rhoFromPressure();
    ctx_->registry().add(*rho_);
    // phi = interpolate(rho*U) & Sf unless read.
    if (!case_.hasField("phi", startTimeName_)) initLiquidFlux();
    // Function objects see a laminar momentum transport model.
    muField_ = std::make_unique<fv::volScalarField>(ctx, "mu", mu_, "calculated");
    *turbulenceProps_ = io::TurbulenceProperties{};
    createTurbulence();
    reportNotices(false);
}

SonicLiquidSolver::~SonicLiquidSolver() = default;

void SonicLiquidSolver::initLiquidFlux() {
    const fv::FvContext& ctx = *ctx_;
    fv::volVectorField rhoU(ctx, "rhoU", Vec3{}, "calculated");
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar* rc = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const Vec3* uc = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    Vec3* oc = rhoU.internal().data();
    Vec3* ob = rhoU.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
    const fv::surfaceVectorField rUf = fv::fvc::interpolate(rhoU);
    const fv::FvView v = ctx.view();
    const Vec3* uf = rUf.values().data();
    scalar* ph = phi_->values().data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? dot(uf[f], v.m.Sf[f]) : scalar(0); });
}

const fv::volScalarField* SonicLiquidSolver::findExtraScalarField(const std::string& name) const {
    return name == "rho" ? rho_.get() : nullptr;
}

void SonicLiquidSolver::rhoFromPressure() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* pc = p_->internal().data();
    const scalar* pb = p_->boundary().data();
    scalar* rc = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar a = rhoO_, b = psi_;
    parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = a + b * pc[c]; });
    parallel_for(nb, VELA_LAMBDA(label f) { rb[f] = a + b * pb[f]; });
    rho_->updateGhosts();
}

void SonicLiquidSolver::courantNumberLiquid(scalar& meanCo, scalar& maxCo) const {
    // compressibleCourantNo.H: sumPhi = surfaceSum(|phi|)/rho.
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* r = rho_->internal().data();
    const label nc = v.m.nCells;
    const scalar s0 = parallel_sum<scalar>(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k)
                s += v.active(v.m.cellFaces[k]) * absS(phi[v.m.cellFaces[k]]);
            return s / r[c];
        });
    const scalar mx = parallel_max<scalar>(
        nc,
        VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k)
                s += v.active(v.m.cellFaces[k]) * absS(phi[v.m.cellFaces[k]]);
            return s / r[c] / v.m.V[c];
        },
        scalar(0));
    const scalar vol = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; });
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * parallel::max(mx) * dt;
    meanCo = scalar(0.5) * (parallel::sum(s0) / parallel::sum(vol)) * dt;
}

std::unique_ptr<fv::fvVectorMatrix> SonicLiquidSolver::assembleMomentumLiquid() {
    fv::volVectorField& U = *U_;
    const fv::FvContext& ctx = *ctx_;
    const fv::DivScheme ds = schemes_.div("div(phi," + U.name() + ")");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + U.name() + ")" : ds.interp.gradName);
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*phi_, U, ds, dg));
    {
        // fvm::ddt(rho, U), Euler.
        const FvMeshView m = ctx.mesh().view();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rhoOld_.data();
        const Vec3* u0 = UOld_.data();
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const scalar V = m.V[c];
                D[c] += rDt * r[c] * V;
                S[c] += rDt * r0[c] * u0[c] * V;
            });
    }
    const fv::LaplacianScheme ls = schemes_.laplacian("laplacian(mu," + U.name() + ")");
    *M -= fv::fvm::laplacian(mu_, U, ls, schemes_.grad("grad(" + U.name() + ")"));
    return M;
}

void SonicLiquidSolver::correctPressureLiquid(fv::fvVectorMatrix& UEqn, bool finalOuter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const label nInt = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // rAU = 1/A (extrapolated to the boundary).
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // rhorAUf = interpolate(rho*rAU).
    fv::surfaceScalarField rhorAUf(ctx, "rhorAUf", scalar(0));
    {
        fv::volScalarField rr(ctx, "(rho*rAU)", scalar(0), "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ac = rAU.internal().data();
        const scalar* ab = rAU.boundary().data();
        scalar* oc = rr.internal().data();
        scalar* ob = rr.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * ac[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ab[b]; });
        rhorAUf = fv::fvc::interpolate(rr);
    }
    // U = rAU*UEqn.H(): fixed-value patches keep their values, symmetry and
    // slip patches evaluate on the new cell values, the others take rAU*H of
    // their face cell.
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* uc = U.internal().data();
        Vec3* ub = U.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { uc[c] = r[c] * ph[c]; });
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            const std::string t = pf.type();
            int mode = 0;  // 0: rAU*H, 1: keep, 2: symmetry
            if (t == "slip" || t == "symmetry" || t == "symmetryPlane") {
                mode = 2;
            } else if (const auto* mp = dynamic_cast<const fv::MixedPatchField<Vec3>*>(&pf)) {
                mode = mp->kind() == fv::MixedPatchField<Vec3>::Kind::fixedValue ? 1 : 0;
            } else {
                mode = pf.fixesValue() ? 1 : 0;
            }
            if (mode == 1) continue;
            const label b0 = pf.boundaryStart(), s0 = pf.start();
            parallel_for(
                pf.size(), VELA_LAMBDA(label q) {
                    const label b = b0 + q, f = s0 + q;
                    const Vec3 iF = uc[mv.owner[f]];
                    if (mode == 2) {
                        // (iF + transform(I - 2 n n, iF))/2
                        const Vec3 n = mv.Sf[f] / mv.magSf[f];
                        const Tensor T = Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} - scalar(2) * outer(n, n);
                        ub[b] = (iF + dot(T, iF)) / scalar(2);
                    } else {
                        ub[b] = iF;
                    }
                });
        }
        U.updateGhosts();
    }
    // phid = psi*(flux(U) + rhorAUf*ddtCorr(rho, U, phi)/interpolate(rho)).
    // ddtCorr (Euler): coeff*rDt*(phi0 - interpolate(rho0*U0) & Sf), with
    // coeff = 1 - min(|phiCorr|/(|phi0| + SMALL), 1) and no correction on
    // the boundary faces (rho0*U0 has calculated patches).
    fv::surfaceScalarField phid(ctx, "phid", scalar(0));
    {
        fv::volVectorField rhoU0(ctx, "rhoU0", Vec3{}, "calculated");
        const scalar* r0 = rhoOld_.data();
        const Vec3* u0 = UOld_.data();
        Vec3* oc = rhoU0.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = r0[c] * u0[c]; });
        rhoU0.updateGhosts();
        const fv::surfaceVectorField rhoU0f = fv::fvc::interpolate(rhoU0);
        const fv::surfaceScalarField fluxU = fv::fvc::flux(U);
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        const Vec3* xf = rhoU0f.values().data();
        const scalar* fu = fluxU.values().data();
        const scalar* rf = rhof.values().data();
        const scalar* rr = rhorAUf.values().data();
        const scalar* p0 = phiOld_.data();
        scalar* pd = phid.values().data();
        const scalar psi = psi_;
        // Coupled faces (processor, cyclic) carry the correction; cyclicAMI
        // faces do not (ddtCouplingCoeff).
        const scalar* gmask = ddtCorrGhostMask();
        const label nPolyIn = mesh_->nPolyInternalFaces();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) <= 0) {
                    pd[f] = 0;
                    return;
                }
                scalar corr = 0;
                if (f < nInt) {
                    const scalar phiCorr = p0[f] - dot(mv.Sf[f], xf[f]);
                    scalar coeff = scalar(1) - minS(absS(phiCorr) / (absS(p0[f]) + kSmall), scalar(1));
                    if (gmask && f >= nPolyIn) coeff *= gmask[f - nPolyIn];
                    corr = coeff * rDt * phiCorr;
                }
                pd[f] = psi * (fu[f] + rr[f] * corr / rf[f]);
            });
    }
    // phi = (rhoO/psi)*phid
    {
        const scalar* pd = phid.values().data();
        scalar* ph = phi_->values().data();
        const scalar a = rhoO_ / psi_;
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = a * pd[f]; });
    }
    // fvm::ddt(psi, p) + fvc::div(phi) + fvm::div(phid, p) - fvm::laplacian(rhorAUf, p)
    {
        const fv::DivScheme phidS = schemes_.div("div(phid," + pName + ")");
        const fv::GradScheme phidG =
            schemes_.grad(phidS.interp.gradName.empty() ? "grad(" + pName + ")" : phidS.interp.gradName);
        const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
        fv::fvScalarMatrix pEqn = fv::fvm::div(phid, p, phidS, phidG);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* pp0 = pOld_.data();
            const scalar psi = psi_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    D[c] = rDt * psi * V + D[c];
                    S[c] = rDt * psi * pp0[c] * V + S[c];
                });
        }
        const fv::volScalarField divPhi = fv::fvc::div(*phi_);
        pEqn.addSource(divPhi.internal(), -1);
        pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalOuter ? pName + "Final" : pName)));
        profileMark("pressure solve");
        // phi += pEqn.flux()
        const auto fl = pEqn.flux();
        const scalar* b = fl.values().data();
        scalar* out = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? out[f] + b[f] : scalar(0); });
    }

    solveRho(finalOuter);
    continuityErrorsLiquid();

    // U -= rAU*grad(p)
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const scalar* r = rAU.internal().data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = u[c] - r[c] * g[c]; });
        U.correctBoundaryConditions();
    }
}

void SonicLiquidSolver::solveRho(bool finalOuter) {
    // fvm::ddt(rho) + fvc::div(phi) = 0 (Euler): a diagonal system.
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->mesh().view();
    const fv::volScalarField divPhi = fv::fvc::div(*phi_);
    const scalar* dp = divPhi.internal().data();
    const scalar* r0 = rhoOld_.data();
    scalar* r = rho_->internal().data();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar D = rDt * V;
            const scalar S = rDt * r0[c] * V - V * dp[c];
            r[c] = S / D;
        });
    rho_->updateGhosts();
    linalg::SolverPerformance perf;
    perf.solverName = "diagonal";
    (void)finalOuter;
    perf.fieldName = "rho";
    perf.converged = true;
    logSolve({perf});
}

void SonicLiquidSolver::continuityErrorsLiquid() {
    // sum|rho - rho0 - psi (p - p0)|/sum(rho) and the signed sum.
    const label nc = ctx_->nCells();
    const scalar* r = rho_->internal().data();
    const scalar* pc = p_->internal().data();
    const scalar r0 = rho0_, p0 = p0_, psi = psi_;
    const scalar sAbs = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return absS(r[c] - r0 - psi * (pc[c] - p0)); });
    const scalar sSig = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return r[c] - r0 - psi * (pc[c] - p0); });
    const scalar sRho = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return r[c]; });
    const scalar local = parallel::sum(sAbs) / parallel::sum(sRho);
    const scalar global = parallel::sum(sSig) / parallel::sum(sRho);
    cumulativeContErr_ += global;
    log_ << "time step continuity errors : sum local = " << num(local) << ", global = " << num(global)
         << ", cumulative = " << num(cumulativeContErr_) << "\n";
}

void SonicLiquidSolver::step() {
    clearSolverRecords();
    // Old-time levels: the fields at the start of the step.
    rhoOld_ = rho_->internal().clone();
    pOld_ = p_->internal().clone();
    UOld_ = U_->internal().clone();
    phiOld_ = phi_->values().clone();
    turbulence_->storeOldTimes();

    const io::Dictionary* d = case_.fvSolution().findDict("PIMPLE");
    if (!d) throw std::runtime_error("fvSolution: missing PIMPLE dictionary");
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    if (nNonOrth > 0)
        io::refuse("nNonOrthogonalCorrectors",
                   "sonicLiquidFoam solves the pressure equation once per corrector (no non-orthogonal loop)");

    solveRho(false);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        auto UEqn = assembleMomentumLiquid();
        {
            // solve(UEqn == -grad(p)) (no fvOptions in sonicLiquidFoam).
            auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
            Array<Vec3>& g = gradp.internal();
            Vec3* pg = g.data();
            parallel_for(g.size(), VELA_LAMBDA(label c) { pg[c] = -pg[c]; });
            profileMark("momentum assembly");
            logSolve(UEqn->solve(linearSolver(final ? U_->name() + "Final" : U_->name()), g));
            profileMark("momentum solve");
        }
        for (label corr = 1; corr <= nCorr; ++corr) {
            correctPressureLiquid(*UEqn, final);
            profileMark("pressure correction");
        }
    }
    rhoFromPressure();
}

void SonicLiquidSolver::writeFieldsLiquid() {
    mem::synchronize();
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<io::FieldData> data;
    data.push_back(toFieldData(*U_, Udata_));
    data.push_back(toFieldData(*p_, pdata_));
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    data.push_back(toFieldData(*phi_, dimensions(1, 0, -1)));
    if (functionObjects_) {
        for (auto& f : functionObjects_->writeData()) data.push_back(std::move(f));
    }
    std::vector<const io::FieldData*> ptrs;
    for (const auto& f : data) ptrs.push_back(&f);
    case_.setTimePrecision(time_->control().timePrecision);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());
    case_.purgeOldTimes();
    const auto t1 = std::chrono::steady_clock::now();
    writeSeconds_ += std::chrono::duration<double>(t1 - t0).count();
}

int SonicLiquidSolver::run() {
    scalar mean = 0, co = 0;
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        courantNumberLiquid(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsLiquid();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFieldsLiquid();
            }
            break;
        }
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
