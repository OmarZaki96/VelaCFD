// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The p_rgh formulation shared by the solvers with gravity (interFoam, the
// Boussinesq and buoyant solvers): g and hRef, gh and ghf, the momentum
// solve with the face force, the p_rgh corrector and p = p_rgh + rho gh.
#include <cmath>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

}  // namespace

void IncompressibleSolver::readGravity() {
    io::ParseOptions po;
    po.caseDir = case_.dir();
    log_ << "\nReading g\n";
    std::string gFile = case_.dir() + "/constant/g";
    // OpenFOAM Foundation multi-region cases keep g (and hRef) in each fluid
    // region's constant directory.
    const bool regionLocal =
        io::foundationDialect() && !io::fileExists(gFile) && io::fileExists(case_.constantDir() + "/g");
    if (regionLocal) gFile = case_.constantDir() + "/g";
    if (!io::fileExists(gFile)) throw std::runtime_error(gFile + " not found");
    static thread_local io::Dictionary gd;
    gd = io::readDictionary(gFile, po);
    io::notices().watch(gd, gFile, {{"dimensions", io::UnreadLevel::silent}});
    g_ = gd.get<Vec3>("value");
    gravityRead_ = true;
    log_ << "\nReading hRef\n";
    const std::string hFile = (regionLocal ? case_.constantDir() : case_.dir() + "/constant") + "/hRef";
    if (io::fileExists(hFile)) {
        static thread_local io::Dictionary hd;
        hd = io::readDictionary(hFile, po);
        io::notices().watch(hd, hFile, {{"dimensions", io::UnreadLevel::silent}});
        hRef_ = hd.get<scalar>("value");
    }
}

void IncompressibleSolver::refuseRadiation() {
    // Radiation is not implemented: only "radiation off" / "none" pass.
    const std::string radFile = case_.constantDir() + "/radiationProperties";
    if (io::fileExists(radFile)) {
        io::ParseOptions po;
        po.caseDir = case_.dir();
        static thread_local io::Dictionary rd;
        rd = io::readDictionary(radFile, po);
        bool on = rd.getOrDefault<bool>("radiation", true);
        std::string model = "none";
        rd.readIfPresent("radiationModel", model);
        if (on && model != "none")
            io::refuse("radiation", radFile + ": radiation model " + model + " is not implemented");
    }
}

void IncompressibleSolver::makeGh(bool log) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    // gh = g.C - ghRef, ghf = g.Cf - ghRef.
    if (log) log_ << "Calculating field g.h\n\n";
    {
        const scalar magG = std::sqrt(dot(g_, g_));
        scalar ghRef = 0;
        if (magG > kSmall) {
            const Vec3 dir{std::abs(g_.x) / magG, std::abs(g_.y) / magG, std::abs(g_.z) / magG};
            ghRef = dot(g_, dir * hRef_);
        }
        ctx_->registry().setGravity(g_, ghRef);
        // Conditions that OpenFOAM evaluates from g at construction
        // (uniformDensityHydrostaticPressure without a value) could not be
        // evaluated before g was read.
        if (p_) {
            fv::PatchUpdateArgs a;
            a.internal = p_->internal().data();
            a.boundary = p_->boundary().data();
            for (label i = 0; i < p_->nPatches(); ++i) {
                fv::PatchField<scalar>& pf = p_->patchField(i);
                if (pf.type() != "uniformDensityHydrostaticPressure" || !pf.updateOnConstruction()) continue;
                pf.clearUpdated();
                pf.update(a);
                pf.evaluate(p_->internal().data(), p_->boundary().data());
                pf.clearUpdated();
            }
        }
        // (On a moving mesh the same fields are recomputed.)
        if (!gh_) gh_ = std::make_unique<fv::volScalarField>(calcField(ctx, "gh"));
        if (!ghf_) ghf_ = std::make_unique<fv::surfaceScalarField>(ctx, "ghf", scalar(0));
        const Vec3 g = g_;
        scalar* gi = gh_->internal().data();
        scalar* gb = gh_->boundary().data();
        scalar* gf = ghf_->values().data();
        parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = dot(g, v.m.C[c]) - ghRef; });
        parallel_for(nb, VELA_LAMBDA(label b) { gb[b] = dot(g, v.m.Cf[ni + b]) - ghRef; });
        parallel_for(nf, VELA_LAMBDA(label f) { gf[f] = dot(g, v.m.Cf[f]) - ghRef; });
        ghAcceptorPasses(gi);
        if (ctx.nGhosts() > 0) gh_->updateGhosts();
    }
}

fv::surfaceScalarField IncompressibleSolver::pRghFaceForce() const {
    // - ghf snGrad(rho)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const fv::volScalarField& rho = pRghDensity();
    const auto snR =
        fv::fvc::snGrad(rho, schemes_.snGrad("snGrad(" + rho.name() + ")"), schemes_.grad("grad(" + rho.name() + ")"));
    fv::surfaceScalarField out(ctx, "faceForce");
    scalar* o = out.values().data();
    const scalar* sr = snR.values().data();
    const scalar* gf = ghf_->values().data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? -gf[f] * sr[f] : scalar(0); });
    return out;
}

const fv::volScalarField& IncompressibleSolver::pRghDensity() const {
    throw std::logic_error("pRghDensity: this solver has no p_rgh density");
}

scalar IncompressibleSolver::cellValue(const fv::volScalarField& f, label cell) const {
    scalar v = 0;
    if (cell >= 0) {
        const scalar* d = f.internal().data();
        v = parallel_sum<scalar>(1, VELA_LAMBDA(label) { return d[cell]; });
    }
    return parallel::sum(v);
}

fv::volVectorField IncompressibleSolver::pRghForce() const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const auto ff = pRghFaceForce();
    const auto snP =
        fv::fvc::snGrad(*p_, schemes_.snGrad("snGrad(" + p_->name() + ")"), schemes_.grad("grad(" + p_->name() + ")"));
    fv::surfaceScalarField fl(ctx, "force");
    {
        scalar* o = fl.values().data();
        const scalar* a = ff.values().data();
        const scalar* b = snP.values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? (a[f] - b[f]) * v.m.magSf[f] : scalar(0); });
    }
    return fv::fvc::reconstruct(fl);
}

void IncompressibleSolver::solveMomentumPRgh(fv::fvVectorMatrix& UEqn, bool finalIter) {
    // UEqn == reconstruct((faceForce - snGrad(p_rgh)) |Sf|)
    std::unique_ptr<fv::volVectorField> now;
    if (!netForce_) now = std::make_unique<fv::volVectorField>(pRghForce());
    const fv::volVectorField& rhs = netForce_ ? *netForce_ : *now;
    const std::string name = finalIter ? U_->name() + "Final" : U_->name();
    profileMark("momentum assembly");
    logSolve(UEqn.solve(linearSolver(name), rhs.internal()));
    refreshMovingWallsCN(true);  // fvMatrix::solve ends with U.correctBoundaryConditions()
    fvOptions_->correct(*U_);
    profileMark("momentum solve");
}

void IncompressibleSolver::updateStaticPressure(bool setReferenceLevel) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* pi = pStatic_->internal().data();
    scalar* pb = pStatic_->boundary().data();
    const scalar* qi = p_->internal().data();
    const scalar* qb = p_->boundary().data();
    const fv::volScalarField& rho = pRghDensity();
    const scalar* ri = rho.internal().data();
    const scalar* rb = rho.boundary().data();
    const scalar* gi = gh_->internal().data();
    const scalar* gb = gh_->boundary().data();
    const scalar pRef = foundationPRef_;
    if (pRef == 0) {
        parallel_for(nc, VELA_LAMBDA(label i) { pi[i] = qi[i] + ri[i] * gi[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = qb[i] + rb[i] * gb[i]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { pi[i] = qi[i] + ri[i] * gi[i] + pRef; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = qb[i] + rb[i] * gb[i] + pRef; });
    }
    if (setReferenceLevel && !setup_.noPressureReference && p_->needReference()) {
        const scalar shift = pRefValue_ - cellValue(*pStatic_, pRefCell_);
        parallel_for(nc, VELA_LAMBDA(label i) { pi[i] += shift; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] += shift; });
        // p_rgh = p - rho gh (cells and faces, as OpenFOAM's assignment).
        scalar* wi = p_->internal().data();
        scalar* wb = p_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { wi[i] = pi[i] - ri[i] * gi[i] - pRef; });
        parallel_for(nb, VELA_LAMBDA(label i) { wb[i] = pb[i] - rb[i] * gb[i] - pRef; });
        evaluateTransformPatches(*p_);
        if (ctx_->nGhosts() > 0) p_->updateGhosts();
    }
    if (ctx_->nGhosts() > 0) pStatic_->updateGhosts();
}

void IncompressibleSolver::continuityErrors() {
    if (!logContinuityErrors_) return;
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const auto contErr = fv::fvc::div(*phi_);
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

PRghFluxes IncompressibleSolver::pRghFluxes(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;

    // rAU = 1/A (boundary: cell values), rAUf = interpolate(rAU).
    PRghFluxes out;
    out.rAU = std::make_unique<fv::volScalarField>(ctx, "rAU", scalar(0), "zeroGradient");
    fv::volScalarField& rAU = *out.rAU;
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    out.rAUf = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(rAU));
    const fv::surfaceScalarField& rAUf = *out.rAUf;

    // HbyA = constrainHbyA(rAU H, U, p_rgh).
    out.HbyA = std::make_unique<fv::volVectorField>(ctx, "HbyA", Vec3{}, "zeroGradient");
    fv::volVectorField& HbyA = *out.HbyA;
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phiHbyA = flux(HbyA) + interpolate(rho rAU) ddtCorr(U, phi) (transient).
    out.phiHbyA = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(HbyA));
    fv::surfaceScalarField& phiHbyA = *out.phiHbyA;
    const fv::DdtScheme ddtUScheme = o.transient ? schemes_.ddt("ddt(" + U.name() + ")") : fv::DdtScheme{};
    if (o.transient && ddtUScheme.kind != fv::DdtScheme::Kind::steadyState) {
        // interFoam weights the correction with interpolate(rho rAU), the
        // Boussinesq solvers with rAUf.
        std::unique_ptr<fv::surfaceScalarField> rhoRAUfp;
        if (const fv::volScalarField* rho = ddtCorrDensity()) {
            fv::volScalarField rhoRAU = calcField(ctx, "(rho*rAU)");
            scalar* oi = rhoRAU.internal().data();
            scalar* ob = rhoRAU.boundary().data();
            const scalar* ri = rho->internal().data();
            const scalar* rb = rho->boundary().data();
            const scalar* ai = rAU.internal().data();
            const scalar* ab = rAU.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * ai[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * ab[i]; });
            rhoRAUfp = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(rhoRAU));
        }
        const fv::surfaceScalarField& rhoRAUf = rhoRAUfp ? *rhoRAUfp : rAUf;
        Array<scalar> fixMask(nb);
        {
            scalar* fm = fixMask.data();
            parallel_for(nb, VELA_LAMBDA(label b) { fm[b] = 1; });
            // OpenFOAM Foundation (13): zero on every non-coupled patch.
            const bool foundation = io::foundationDialect();
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (foundation ? pf.coupled() : !pf.fixesValue()) continue;
                const label b0 = pf.boundaryStart();
                parallel_for(pf.size(), VELA_LAMBDA(label k) { fm[b0 + k] = 0; });
            }
        }
        U.updateGhosts();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        // localEuler: 1/deltaT interpolated linearly to the faces (the cell
        // value on boundary faces).
        const scalar* rdc = localRDeltaT();
        // Crank-Nicolson ddt(U): the correction carries the coefficient
        // 1 + psi and the off-centred history of U and phi (shared with the
        // single-phase solvers), from the second step.
        const fv::DdtScheme& ddtU = ddtUScheme;
        scalar cnCoef = 1, cnOff = 0;
        const Vec3* d0 = nullptr;
        const Vec3* d0b = nullptr;
        const scalar* pd0 = nullptr;
        Array<scalar> phiDUf0;
        if (ddtU.kind == fv::DdtScheme::Kind::CrankNicolson) {
            advanceDdtCorrCrankNicolson(ddtU.psi, static_cast<scalar>(time_->deltaT0()));
            if (cnCorrSteps_ > 1) {
                cnCoef = 1 + ddtU.psi;
                cnOff = ddtU.psi;
                d0 = cnCorrU_.data();
                d0b = cnCorrUB_.data();
                pd0 = cnCorrPhi_.data();
                // Moving mesh (fvcDdtUfCorr): Sf & ddtCorrDdt0(Uf).
                if (meshDynamic() && !ddtCorrOldPhiOnMovingMesh_) {
                    phiDUf0 = cnCorrPhiUf();
                    pd0 = phiDUf0.data();
                }
            }
        }
        // backward ddt(U) (v1912 backwardDdtScheme::fvcDdtPhiCorr): Euler
        // weights on the first time step only; after a restart without
        // U_0/phi_0 the old-old levels are copies of the old ones.
        const bool backward = ddtU.kind == fv::DdtScheme::Kind::backward && time_->timeIndex() >= 2;
        scalar c0 = 1, c00 = 0;
        if (backward) {
            const scalar dt = static_cast<scalar>(time_->deltaT());
            const scalar dt0 = static_cast<scalar>(time_->deltaT0());
            const scalar ct = 1 + dt / (dt + dt0);
            c00 = dt * dt / (dt0 * (dt + dt0));
            c0 = ct + c00;
        }
        const Vec3* uo = U.oldTime().data();
        const Vec3* uob = UoldB_.data();
        const Vec3* uoo = backward && U.nOldTimes() >= 2 ? U.oldOldTime().data() : uo;
        const Vec3* uoob = backward && !UoldOldB_.empty() ? UoldOldB_.data() : uob;
        // Moving mesh (fvcDdtUfCorr): the old flux is that of the old
        // mesh-face velocity through the current faces.
        Array<scalar> phiUf0;
        // Solvers whose pressure equation calls fvc::ddtCorr(U, phi) without
        // Uf (v2412 icoReactingMultiphaseInterFoam) take the old flux, the
        // flux relative to the old mesh motion, on a moving mesh too.
        const bool ufForm = (meshDynamic() && !ddtCorrOldPhiOnMovingMesh_) || staticUf_;
        if (ufForm) {
            if (backward && meshDynamic())
                io::refuse("dynamicMesh", "ddt(U): backward is not supported on a moving mesh so far");
            if (backward)
                io::refuse(
                    "ddtSchemes",
                    "ddt(U): backward with the face velocity Uf (compressibleInterIsoFoam) is not supported yet");
            phiUf0 = Array<scalar>(nf);
            const Vec3* uf0 = UfOld_.data();
            scalar* p0 = phiUf0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { p0[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf0[f]) : scalar(0); });
        }
        // OpenFOAM 13 with MRF zones: ddtCorr(U, phi, Uf), Uf's flux being
        // the absolute flux, on every face (no MRF.zeroFilter). On a run's
        // first step Uf is the file's Uf (a restart) or interpolate(U), and
        // its old-old level the file's Uf_0 or a copy of the old one.
        const bool foundationMrf = io::foundationDialect() && !mrf_->empty() && !meshDynamic();
        Array<scalar> phiUf00;
        if (foundationMrf) {
            if (time_->timeIndex() != mrfPIndex_) {
                Array<scalar> np0;
                const std::string ufName = "Uf";
                auto fileFlux = [&](const std::string& name) {
                    Array<Vec3> uf(nf);
                    uf.assign(readSurfaceVectorValues(*ctx_, case_.readField(name, startTimeName_)));
                    Array<scalar> out(nf);
                    const Vec3* r = uf.data();
                    scalar* o = out.data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? dot(v.m.Sf[f], r[f]) : scalar(0); });
                    return out;
                };
                if (mrfPIndex_ < 0) {
                    if (case_.hasField(ufName, startTimeName_)) {
                        np0 = fileFlux(ufName);
                    } else {
                        np0 = Array<scalar>(nf);
                        scalar* o = np0.data();
                        parallel_for(
                            nf, VELA_LAMBDA(label f) {
                                if (v.active(f) == 0) {
                                    o[f] = 0;
                                    return;
                                }
                                Vec3 u0f;
                                if (f < v.m.nInternalFaces) {
                                    const scalar w = v.m.weights[f];
                                    u0f = w * (uo[v.m.owner[f]] - uo[v.m.neighbour[f]]) + uo[v.m.neighbour[f]];
                                } else {
                                    u0f = uob[f - v.m.nInternalFaces];
                                }
                                o[f] = dot(v.m.Sf[f], u0f);
                            });
                    }
                    mrfP00_ = np0.clone();
                    if (ddtU.kind == fv::DdtScheme::Kind::backward && case_.hasField(ufName, startTimeName_) &&
                        case_.hasField(ufName + "_0", startTimeName_))
                        mrfP00_ = fileFlux(ufName + "_0");
                } else {
                    np0 = phiOld_.clone();
                    mrf_->makeAbsolute(np0);
                    mrfP00_ = std::move(mrfP0_);
                }
                mrfP0_ = std::move(np0);
                mrfPIndex_ = time_->timeIndex();
            }
            phiUf0 = mrfP0_.clone();
            phiUf00 = mrfP00_.clone();
        }
        const scalar* po = ufForm || foundationMrf ? phiUf0.data() : phiOld_.data();
        const scalar* poo = backward && foundationMrf                     ? phiUf00.data()
                            : backward && nOldPhi_ >= 2 && !meshDynamic() ? phiOldOld_.data()
                                                                          : po;
        const scalar* rf = rhoRAUf.values().data();
        const scalar* fm = fixMask.data();
        // cyclicAMI faces get no correction either (ddtCouplingCoeff).
        const scalar* gmask = ddtCorrGhostMask();
        const label nPolyIn = mesh_->nPolyInternalFaces();
#ifdef VELA_SINGLE_PRECISION
        const scalar small = kSmall;
#else
        const scalar small = scalar(io::openfoamSmall());
#endif
        // With MRF zones the correction is zeroed on the zone faces
        // (MRF.zeroFilter) before it is added.
        std::unique_ptr<fv::surfaceScalarField> ddtCorr;
        // (OpenFOAM 13/14 on a moving mesh: Uf holds the absolute flux, no
        // zeroFilter either.)
        if (!mrf_->empty() && !foundationMrf && !(io::foundationDialect() && meshDynamic()))
            ddtCorr = std::make_unique<fv::surfaceScalarField>(ctx, "ddtCorr", scalar(0));
        scalar* ph = ddtCorr ? ddtCorr->values().data() : phiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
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
                const scalar corrOld = po[f] - dot(Sf, u0f);
                scalar coeff = scalar(1) - minS(absS(corrOld) / (absS(po[f]) + small), scalar(1));
                if (f >= v.m.nInternalFaces)
                    coeff *= fm[f - v.m.nInternalFaces];
                else if (gmask && f >= nPolyIn)
                    coeff *= gmask[f - nPolyIn];
                scalar rdf = rDt;
                if (rdc) {
                    if (f < v.m.nInternalFaces) {
                        const scalar w = v.m.weights[f];
                        rdf = w * (rdc[v.m.owner[f]] - rdc[v.m.neighbour[f]]) + rdc[v.m.neighbour[f]];
                    } else {
                        rdf = rdc[v.m.owner[f]];
                    }
                }
                scalar corr = cnCoef * rdf * corrOld;
                if (backward) {
                    Vec3 u00f;
                    if (f < v.m.nInternalFaces) {
                        const scalar w = v.m.weights[f];
                        u00f = w * (uoo[v.m.owner[f]] - uoo[v.m.neighbour[f]]) + uoo[v.m.neighbour[f]];
                    } else {
                        u00f = uoob[f - v.m.nInternalFaces];
                    }
                    corr = rdf * ((c0 * po[f] - c00 * poo[f]) - dot(Sf, c0 * u0f - c00 * u00f));
                }
                if (d0) {
                    Vec3 d0f;
                    if (f < v.m.nInternalFaces) {
                        const scalar w = v.m.weights[f];
                        d0f = w * (d0[v.m.owner[f]] - d0[v.m.neighbour[f]]) + d0[v.m.neighbour[f]];
                    } else {
                        d0f = d0b[f - v.m.nInternalFaces];
                    }
                    corr += cnOff * (pd0[f] - dot(Sf, d0f));
                }
                ph[f] += rf[f] * (coeff * corr);
            });
        if (ddtCorr) {
            mrf_->zeroFilter(*ddtCorr);
            const scalar* dc = ddtCorr->values().data();
            scalar* pw = phiHbyA.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { pw[f] += dc[f]; });
        }
    }
    if (!mrf_->empty()) mrf_->makeRelative(phiHbyA);
    // adjustPhi (on a moving mesh, of the flux relative to the mesh).
    if (o.adjustPhi && p.needReference()) {
        if (meshMoving()) makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        if (meshMoving()) makeRelative(phiHbyA, -1);
    }

    // phig = faceForce rAUf |Sf|; phiHbyA += phig.
    out.phig = std::make_unique<fv::surfaceScalarField>(pRghFaceForce());
    fv::surfaceScalarField& phig = *out.phig;
    {
        scalar* pg = phig.values().data();
        scalar* ph = phiHbyA.values().data();
        const scalar* ra = rAUf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                pg[f] = pg[f] * ra[f] * v.m.magSf[f];
                ph[f] += pg[f];
            });
    }

    // constrainPressure: fixedFluxPressure gradient from phiHbyA (with MRF,
    // the boundary flux of U relative to the rotating frames).
    Array<scalar> UbFlux;
    if (!mrf_->empty()) {
        UbFlux.resize(nb);
        scalar* uf = UbFlux.data();
        const Vec3* ub = U.boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { uf[b] = dot(v.m.Sf[v.m.nInternalFaces + b], ub[b]); });
        mrf_->makeRelativeBoundary(UbFlux);
    }
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* uf = UbFlux.empty() ? nullptr : UbFlux.data();
        const scalar* ra = rAUf.values().data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                const scalar ubf = uf ? uf[b0 + k] : dot(v.m.Sf[f], ub[b0 + k]);
                g[k] = (ph[f] - ubf) / (v.m.magSf[f] * ra[f]);
            });
        fv::snGradConstrained(*mp);
    }
    // The other conditions take their values for this step (updateCoeffs);
    // fixedFluxPressure keeps its previous (or, after a mesh refinement,
    // mapped) value until the solve. OpenFOAM 13's prghCyclicPressure looks
    // up phiHbyA, rAUf and ghf while it updates.
    {
        fv::FieldRegistry& reg = ctx_->registry();
        std::vector<std::string> added;
        const std::pair<const char*, const fv::surfaceScalarField*> named[] = {
            {"phiHbyA", &phiHbyA}, {"rAUf", &rAUf}, {"ghf", ghf_.get()}};
        for (const auto& [name, f] : named) {
            if (!f || reg.surfaceScalar(name)) continue;
            reg.add(name, *f);
            added.emplace_back(name);
        }
        correctBoundaryKeepingFixedFluxValues(p);
        for (const std::string& n : added) reg.remove(n);
    }
    return out;
}

void IncompressibleSolver::correctPRgh(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    PRghFluxes fx = pRghFluxes(UEqn, o);
    const fv::volScalarField& rAU = *fx.rAU;
    const fv::surfaceScalarField& rAUf = *fx.rAUf;
    const fv::volVectorField& HbyA = *fx.HbyA;
    const fv::surfaceScalarField& phiHbyA = *fx.phiHbyA;
    const fv::surfaceScalarField& phig = *fx.phig;

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(rAUf, p, lapS, gradP) == divPhiHbyA.internal();
        addPRghSources(pEqn, nonOrth == 0);
        if (p.needReference()) {
            const scalar ref = cellValue(p, pRefCell_);
            if (pRefCell_ >= 0) pEqn.setReference(pRefCell_, ref);
        }
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner =
            o.transient && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            auto fl = pEqn.flux();
            {
                const scalar* a = phiHbyA.values().data();
                const scalar* b = fl.values().data();
                scalar* out = phi_->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] - b[f] : scalar(0); });
            }
            // p_rgh.relax(): cells and boundary values blend with the
            // previous iterate (OpenFOAM's field relaxation does not
            // re-evaluate the boundary); the momentum corrector then uses
            // the flux of the relaxed pressure.
            const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, relaxFinal(o));
            if (alpha >= 0 && alpha != 1 && pPrevIter_.size() == p.internal().size()) {
                const scalar a = static_cast<scalar>(alpha);
                const scalar* prev = pPrevIter_.data();
                scalar* pi = p.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = prev[c] + a * (pi[c] - prev[c]); });
                if (pPrevIterBoundary_.size() == p.boundary().size()) {
                    const scalar* prevB = pPrevIterBoundary_.data();
                    scalar* pb = p.boundary().data();
                    parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = prevB[b] + a * (pb[b] - prevB[b]); });
                    p.evaluateCoupled();
                } else {
                    p.correctBoundaryConditions();
                }
                fl = pEqn.flux();
            }
            // U = HbyA + rAU reconstruct((phig - flux)/rAUf)
            fv::surfaceScalarField q(ctx, "(phig-flux)/rAUf");
            {
                scalar* qo = q.values().data();
                const scalar* pg = phig.values().data();
                const scalar* b = fl.values().data();
                const scalar* ra = rAUf.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) != 0 ? (pg[f] - b[f]) / ra[f] : scalar(0); });
            }
            const auto rec = fv::fvc::reconstruct(q);
            {
                Vec3* ui = U.internal().data();
                const Vec3* hb = HbyA.internal().data();
                const scalar* r = rAU.internal().data();
                const Vec3* rc = rec.internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
            }
            refreshMovingWallsCN(true);
            U.correctBoundaryConditions();
            fvOptions_->correct(U);
        }
    }
    continuityErrors();
    if (motionRAU_) {
        motionRAU_->internal() = rAU.internal().clone();
        motionRAU_->boundary() = rAU.boundary().clone();
        if (ctx.nGhosts() > 0) motionRAU_->updateGhosts();
    }
    if (meshDynamic()) {
        // fvc::correctUf, then the flux relative to the mesh motion. With
        // OpenFOAM 13/14 MRF zones the normal part is MRF.absolute(phi).
        if (foundationDynamicMrfMotion()) {
            fv::surfaceScalarField abs(*ctx_, "phiAbsolute");
            abs.values() = phi_->values().clone();
            mrf_->makeAbsolute(abs);
            correctUf(&abs);
        } else {
            correctUf();
        }
        if (meshMoving()) makeRelative(*phi_);
    }
    updateStaticPressure(true);
}

}  // namespace vela::solvers
