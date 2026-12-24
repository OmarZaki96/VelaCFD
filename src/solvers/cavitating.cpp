// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cavitatingFoam (vela/solvers/cavitating.hpp), OpenFOAM v1912's
// homogeneous-equilibrium cavitation solver on a static mesh.
#include "vela/solvers/cavitating.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <ostream>
#include <stdexcept>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// o = a b on n entries (free functions: nvcc allows no device lambdas in
// constructors).
void multiplyInto(label n, const scalar* a, const scalar* b, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] * b[i]; });
}
// o = 1 - a on n entries.
void oneMinusInto(label n, const scalar* a, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = scalar(1) - a[i]; });
}

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Value of a plain or dimensioned scalar entry.
scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// OpenFOAM's operator== on a scalar field's boundary: every patch takes the
// new values, fixed-value conditions included.
void forceBoundary(fv::volScalarField& f, const Array<scalar>& nb) {
    const scalar* src = nb.data();
    scalar* b = f.boundary().data();
    for (label i = 0; i < f.nPatches(); ++i) {
        fv::PatchField<scalar>& pf = f.patchField(i);
        const label n = pf.size(), b0 = pf.boundaryStart();
        if (n == 0 || pf.isEmpty()) continue;
        parallel_for(n, VELA_LAMBDA(label k) { b[b0 + k] = src[b0 + k]; });
        if (auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&pf)) {
            using K = fv::MixedPatchField<scalar>::Kind;
            if (mp->kind() == K::fixedValue) {
                scalar* rv = mp->refValue().data();
                parallel_for(n, VELA_LAMBDA(label k) { rv[k] = src[b0 + k]; });
            }
        }
    }
}

// incompressibleTwoPhaseMixture::calcNu on n values.
void mixtureNu(label n, const scalar* a, scalar r1, scalar r2, scalar n1, scalar n2, scalar* nu) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar la = minS(maxS(a[i], scalar(0)), scalar(1));
            const scalar mu = la * r1 * n1 + (scalar(1) - la) * r2 * n2;
            nu[i] = mu / (la * r1 + (scalar(1) - la) * r2);
        });
}

// The barotropic compressibility of a vapour fraction g.
VELA_HD inline scalar psiOf(int model, scalar g, scalar psiv, scalar psil, scalar pSat, scalar rholSat,
                            scalar rhovSat) {
    if (model == 1) {  // Chung
        const scalar sfa = std::sqrt(pSat / ((scalar(1) - g) * pSat + g * rholSat / psil));
        const scalar x = ((scalar(1) - g) / std::sqrt(psiv) + g * sfa / std::sqrt(psil)) * std::sqrt(psiv * psil) / sfa;
        return x * x;
    }
    if (model == 2)  // Wallis
        return (g * rhovSat + (scalar(1) - g) * rholSat) * (g / pSat + (scalar(1) - g) * psil / rholSat);
    return g * psiv + (scalar(1) - g) * psil;  // linear
}

// The equilibrium density psi p + alphal rhol0 + ((alphav psiv + alphal psil) - psi) pSat.
VELA_HD inline scalar rhoOf(scalar psi, scalar p, scalar av, scalar al, scalar rhol0, scalar psiv, scalar psil,
                            scalar pSat) {
    return psi * p + al * rhol0 + ((av * psiv + al * psil) - psi) * pSat;
}

// OpenFOAM max(f)/min(f) of a volField: internal and boundary values
// (empty patches hold none).
void logMaxMin(std::ostream& log, const std::string& what, const fv::volScalarField& f,
               const std::function<std::string(double)>& num) {
    const fv::FvView v = f.context().view();
    const scalar* fi = f.internal().data();
    const scalar* fb = f.boundary().data();
    SumsMaxes<0> q = parallel_sum<SumsMaxes<0>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            SumsMaxes<0> e;
            e.v[0] = fi[c];
            e.v[1] = -fi[c];
            return e;
        });
    if (v.nBoundaryFaces > 0) {
        const SumsMaxes<0> qb = parallel_sum<SumsMaxes<0>>(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                SumsMaxes<0> e;
                if (v.boundaryActive[b] != 0) {
                    e.v[0] = fb[b];
                    e.v[1] = -fb[b];
                }
                return e;
            });
        q = q + qb;
    }
    const double mx = parallel::max(static_cast<double>(q.v[0]));
    const double mn = -parallel::max(static_cast<double>(q.v[1]));
    log << what << num(mx) << " " << num(mn) << "\n";
}

double maxMagU(const fv::volVectorField& U) {
    const fv::FvView v = U.context().view();
    const Vec3* ui = U.internal().data();
    const Vec3* ub = U.boundary().data();
    SumsMaxes<0> q = parallel_sum<SumsMaxes<0>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            SumsMaxes<0> e;
            e.v[0] = std::sqrt(dot(ui[c], ui[c]));
            return e;
        });
    if (v.nBoundaryFaces > 0) {
        const SumsMaxes<0> qb = parallel_sum<SumsMaxes<0>>(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                SumsMaxes<0> e;
                if (v.boundaryActive[b] != 0) e.v[0] = std::sqrt(dot(ub[b], ub[b]));
                return e;
            });
        q = q + qb;
    }
    return parallel::max(static_cast<double>(q.v[0]));
}

}  // namespace

// ============================================================== set-up

CavitatingSolver::CavitatingSolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
    : InterSolver(caseDir, log,
                  [&] {
                      DeferSetup d;
                      d.compressible = false;
                      d.pressureReference = false;
                      d.pressureName = "p";
                      d.movingMesh = movingMesh;
                      return d;
                  }()),
      dym_(movingMesh) {
    if (lts_) io::refuse("cavitatingFoamLTS", "local time stepping is not part of cavitatingFoam");
    for (const char* term : {"ddt(rho)", "ddt(rho,U)", "ddt(U)", "ddt(psi,p)", "ddt(alphav)", "ddt(psi)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("cavitatingFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                " must be Euler in cavitatingFoam cases (others not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse("cavitatingFoamFvOptions", "cavitatingFoam takes no fvOptions (OpenFOAM's has none)");
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();

    readThermodynamics();
    log_ << "Reading field rho\n\n";
    rhoData_ = case_.readField("rho", startTimeName_);
    rho_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, rhoData_));
    ctx_->registry().add(*rho_);
    // rhoPhi = interpolate(rho) phi (replaced by the rho equation's flux
    // before it is used).
    {
        rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        multiplyInto(ctx.nFaces(), rf.values().data(), phi_->values().data(), rhoPhi_->values().data());
    }
    readPhases();

    // The mixture: alpha.<phase1> read, alpha.<phase2> = 1 - alpha1, the
    // viscosity (never updated afterwards: v1912's cavitatingFoam does not
    // correct the mixture).
    const std::string a1 = "alpha." + phase1_;
    log_ << "Reading field " << a1 << "\n\n";
    alphaData_ = case_.readField(a1, startTimeName_);
    alpha1_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alphaData_));
    alpha2_ = std::make_unique<fv::volScalarField>(ctx, "alpha." + phase2_, scalar(0), "calculated");
    oneMinusInto(nc, alpha1_->internal().data(), alpha2_->internal().data());
    oneMinusInto(nb, alpha1_->boundary().data(), alpha2_->boundary().data());
    ctx_->registry().add(*alpha1_);
    nu_ = std::make_unique<fv::volScalarField>(ctx, "nu", scalar(0), "calculated");
    mixtureNu(nc, alpha1_->internal().data(), rho1_, rho2_, nu1_, nu2_, nu_->internal().data());
    mixtureNu(nb, alpha1_->boundary().data(), rho1_, rho2_, nu1_, nu2_, nu_->boundary().data());
    rhoNu_ = std::make_unique<fv::volScalarField>(ctx, "(rho*nuEff)", scalar(0), "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "(rho*nu)", scalar(0), "calculated");

    log_ << "Creating compressibilityModel\n\n";
    psi_ = std::make_unique<fv::volScalarField>(ctx, "psi", scalar(0), "calculated");
    correctPsi();
    rhoFromPressure();
    rho0_ = rho_->internal().clone();
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();
    if (dym_) {
        if (!meshMoving())
            io::refuse("dynamicMesh",
                       "cavitatingDyMFoam needs a moving mesh (constant/dynamicMeshDict with a motion solver)");
        // createUf.H; no CorrectPhi at start-up (cavitatingDyMFoam has none).
        setupMeshMotion();
        correctPhiContinuityErrs_ = false;
        // CorrectPhi makes the mass flux interpolate(rho) (Sf & Uf)
        // divergence free (no ddt(psi, pcorr) term, no continuity print).
        correctPhiRho_ = rho_.get();
        // alpha.vapour's old level is created by its first use in the
        // pressure equation (after the rho equation's alphavPsi update).
        alphavOldAtFirstUse_ = true;
    }
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

CavitatingSolver::~CavitatingSolver() {
    ctx_->registry().remove(rho_->name());
    ctx_->registry().remove(alpha1_->name());
}

void CavitatingSolver::readThermodynamics() {
    log_ << "Reading thermodynamicProperties\n\n";
    const std::string file = case_.dir() + "/constant/thermodynamicProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    thread_local io::Dictionary td;  // kept alive for the unread-keyword scan
    io::ParseOptions po;
    po.caseDir = case_.dir();
    td = io::readDictionary(file, po);
    io::notices().watch(td, file, {});
    psil_ = entryValue(td, "psil");
    rholSat_ = entryValue(td, "rholSat");
    psiv_ = entryValue(td, "psiv");
    pSat_ = entryValue(td, "pSat");
    rhovSat_ = psiv_ * pSat_;
    rhol0_ = rholSat_ - pSat_ * psil_;
    rhoMin_ = entryValue(td, "rhoMin");
    const std::string model = td.get<std::string>("barotropicCompressibilityModel");
    if (model == "linear")
        psiModel_ = PsiModel::linear;
    else if (model == "Chung")
        psiModel_ = PsiModel::Chung;
    else if (model == "Wallis")
        psiModel_ = PsiModel::Wallis;
    else
        throw std::runtime_error(file + ": unknown barotropicCompressibilityModel " + model +
                                 " (linear, Chung and Wallis are available)");
    psiOldAtFirstUse_ = psiModel_ != PsiModel::linear;
}

void CavitatingSolver::readPhases() {
    log_ << "Reading transportProperties\n\n";
    const std::string file = case_.dir() + "/constant/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    io::ParseOptions po;
    po.caseDir = case_.dir();
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    transportDict_ = &tp;
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 2) throw std::runtime_error(file + ": phases must name two phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    const auto readPhase = [&](const std::string& name, scalar& rho, scalar& nu) {
        const io::Dictionary* d = tp.findDict(name);
        if (!d) throw std::runtime_error(file + ": no dictionary for phase " + name);
        std::string model = "Newtonian";
        if (!d->readIfPresent("transportModel", model)) d->readIfPresent("viscosityModel", model);
        if (model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel", file + ": phase " + name + " transport model " + model +
                                             " is not implemented for cavitatingFoam (Newtonian only)");
        log_ << "Selecting incompressible transport model " << model << "\n";
        nu = entryValue(*d, "nu");
        rho = entryValue(*d, "rho");
    };
    readPhase(phase1_, rho1_, nu1_);
    readPhase(phase2_, rho2_, nu2_);
}

// ============================================================== mixture

void CavitatingSolver::correctPsi() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const int model = static_cast<int>(psiModel_);
    const scalar psiv = psiv_, psil = psil_, pSat = pSat_, rholSat = rholSat_, rhovSat = rhovSat_;
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    scalar* pi = psi_->internal().data();
    scalar* pb = psi_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = psiOf(model, ai[c], psiv, psil, pSat, rholSat, rhovSat); });
    if (nb > 0)
        parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = psiOf(model, ab[b], psiv, psil, pSat, rholSat, rhovSat); });
    if (ctx_->nGhosts() > 0) psi_->updateGhosts();
}

void CavitatingSolver::correctAlphavPsi() {
    // alphav = max(min((rho - rholSat)/(rhovSat - rholSat), 1), 0), assigned
    // (calculated patches); alphal = 1 - alphav.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar rholSat = rholSat_, d = rhovSat_ - rholSat_;
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    scalar* ai = alpha1_->internal().data();
    scalar* li = alpha2_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            ai[c] = maxS(minS((ri[c] - rholSat) / d, scalar(1)), scalar(0));
            li[c] = scalar(1) - ai[c];
        });
    if (nb > 0) {
        Array<scalar> nbv(nb);
        scalar* o = nbv.data();
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = maxS(minS((rb[b] - rholSat) / d, scalar(1)), scalar(0)); });
        euler::assignBoundary(*alpha1_, nbv);
        const scalar* ab = alpha1_->boundary().data();
        scalar* lb = alpha2_->boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { lb[b] = scalar(1) - ab[b]; });
    }
    if (ctx_->nGhosts() > 0) {
        alpha1_->updateGhosts();
        alpha2_->updateGhosts();
    }
    logMaxMin(log_, "max-min alphav: ", *alpha1_, [this](double x) { return num(x); });
    correctPsi();
}

void CavitatingSolver::rhoFromPressure() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar rhol0 = rhol0_, psiv = psiv_, psil = psil_, pSat = pSat_, rhoMin = rhoMin_;
    const scalar* si = psi_->internal().data();
    const scalar* sb = psi_->boundary().data();
    const scalar* pi = p_->internal().data();
    const scalar* pb = p_->boundary().data();
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* li = alpha2_->internal().data();
    const scalar* lb = alpha2_->boundary().data();
    scalar* ri = rho_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) { ri[c] = maxS(rhoOf(si[c], pi[c], ai[c], li[c], rhol0, psiv, psil, pSat), rhoMin); });
    if (nb > 0) {
        Array<scalar> nbv(nb);
        scalar* o = nbv.data();
        parallel_for(
            nb,
            VELA_LAMBDA(label b) { o[b] = maxS(rhoOf(sb[b], pb[b], ab[b], lb[b], rhol0, psiv, psil, pSat), rhoMin); });
        forceBoundary(*rho_, nbv);
    }
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void CavitatingSolver::pressureFromRho() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar rhol0 = rhol0_, psiv = psiv_, psil = psil_, pSat = pSat_;
    const scalar* si = psi_->internal().data();
    const scalar* sb = psi_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* ai = alpha1_->internal().data();
    const scalar* ab = alpha1_->boundary().data();
    const scalar* li = alpha2_->internal().data();
    const scalar* lb = alpha2_->boundary().data();
    scalar* pi = p_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            pi[c] = (ri[c] - li[c] * rhol0 - ((ai[c] * psiv + li[c] * psil) - si[c]) * pSat) / si[c];
        });
    if (nb > 0) {
        Array<scalar> nbv(nb);
        scalar* o = nbv.data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                o[b] = (rb[b] - lb[b] * rhol0 - ((ab[b] * psiv + lb[b] * psil) - sb[b]) * pSat) / sb[b];
            });
        euler::assignBoundary(*p_, nbv);
    }
    if (ctx_->nGhosts() > 0) p_->updateGhosts();
}

void CavitatingSolver::updateRhoNu() {
    // rho*nuEff with nuEff = nut + the (frozen) mixture viscosity.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* oi = rhoNu_->internal().data();
    scalar* ob = rhoNu_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* ni = nu_->internal().data();
    const scalar* nbv = nu_->boundary().data();
    const fv::volScalarField* nut = turbulence_->findField("nut");
    const scalar* ti = nut ? nut->internal().data() : nullptr;
    const scalar* tb = nut ? nut->boundary().data() : nullptr;
    parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * (ni[i] + (ti ? ti[i] : scalar(0))); });
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * (nbv[i] + (tb ? tb[i] : scalar(0))); });
    if (ctx_->nGhosts() > 0) rhoNu_->updateGhosts();
}

// ============================================================== equations

void CavitatingSolver::solveRho(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const fv::DivScheme ds = schemes_.div("div(phi,rho)");
    const fv::GradScheme gs = schemes_.grad("grad(rho)");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    fv::fvScalarMatrix M = fv::fvm::div(*phi_, *rho_, ds, dg);
    {
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        const scalar* r0 = rho0_.data();
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                D[c] += rDt * v.m.V[c];
                S[c] += rDt * r0[c] * v.m.V0[c];  // V0 is V on a static mesh
            });
    }
    logSolve(M.solve(linearSolver(finalIter ? "rhoFinal" : "rho")));
    *rhoPhi_ = M.flux();
    rhoPhi_->setName("rhoPhi");
    logMaxMin(log_, "max-min rho: ", *rho_, [this](double x) { return num(x); });
    // rho == max(rho, rhoMin)
    const scalar rhoMin = rhoMin_;
    scalar* ri = rho_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ri[c] = maxS(ri[c], rhoMin); });
    const label nb = ctx.nBoundaryFaces();
    if (nb > 0) {
        Array<scalar> nbv(nb);
        scalar* o = nbv.data();
        const scalar* rb = rho_->boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { o[b] = maxS(rb[b], rhoMin); });
        forceBoundary(*rho_, nbv);
    }
    if (ctx.nGhosts() > 0) rho_->updateGhosts();
}

void CavitatingSolver::correctPressureCavitating(fv::fvVectorMatrix& UEqn, bool finalCorr, bool finalOuter,
                                                 label nOuter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;

    // Moving mesh: the reference of the mesh-motion term below is the
    // pressure before the first pressure equation's assignment from rho.
    if (pOldAtFirstUse_ && dym_) {
        pRef_ = p.internal().clone();
        pRefB_ = p.boundary().clone();
        pRefActive_ = true;
    }
    if (nOuter == 1) pressureFromRho();
    if (pOldAtFirstUse_) {
        // The first pressure equation of the run creates p's old level.
        pOld_ = p.internal().clone();
        pOldAtFirstUse_ = false;
    }
    if (alphavOldAtFirstUse_) {
        alphavOld_ = alpha1_->internal().clone();
        alphavOldAtFirstUse_ = false;
    }
    if (psiOldAtFirstUse_) {
        psiOld_ = psi_->internal().clone();
        psiOldAtFirstUse_ = false;
    }

    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    // rAU = 1/A (boundary extrapolated), rho*rAU and its interpolate.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    fv::volScalarField rhoRAU(ctx, "(rho*rAU)", scalar(0), "calculated");
    {
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ai = rAU.internal().data();
        const scalar* ab = rAU.boundary().data();
        scalar* oi = rhoRAU.internal().data();
        scalar* ob = rhoRAU.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ri[c] * ai[c]; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ab[b]; });
        if (ctx.nGhosts() > 0) rhoRAU.updateGhosts();
    }
    fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhoRAU);
    rhorAUf.setName("rhorAUf");

    // HbyA = constrainHbyA(rAU H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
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
            if (pf.isEmpty() || pf.size() == 0 || pf.assignable() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }
    // phi = flux(HbyA) + rhorAUf ddtCorr(U, phi) - phiGradp/rhof.
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    addDdtCorr(phiHbyA, rhoRAU, true);
    fv::surfaceScalarField phiGradp = fv::fvc::snGrad(p, schemes_.snGrad("snGrad(p)"), schemes_.grad("grad(p)"));
    {
        scalar* g = phiGradp.values().data();
        const scalar* ra = rhorAUf.values().data();
        const scalar* rf = rhof.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    g[f] = 0;
                    ph[f] = 0;
                    return;
                }
                g[f] = ra[f] * v.m.magSf[f] * g[f];
                ph[f] -= g[f] / rf[f];
            });
    }
    phi_->values() = phiHbyA.values().clone();

    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf,p)");
    const fv::GradScheme gradS = schemes_.grad("grad(p)");
    const fv::DivScheme divRho = schemes_.div("div(phi,rho)");
    const fv::GradScheme gsRho = schemes_.grad("grad(rho)");
    const fv::GradScheme dgRho = divRho.interp.gradName.empty() ? gsRho : schemes_.grad(divRho.interp.gradName);
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        // fvm::ddt(psi, p) - (rhol0 + (psil - psiv) pSat) fvc::ddt(alphav)
        // - pSat fvc::ddt(psi) + fvc::div(phi, rho) + fvc::div(phiGradp)
        // - fvm::laplacian(rhorAUf, p)
        // Moving mesh: OpenFOAM v1912's equation carries a mesh-motion part,
        // - div(psi_f meshPhi, p - pRef), with p as the previous corrector
        // left it (boundary values not yet updated by this equation) and pRef
        // the pressure the first time step started from (before the first
        // assignment from rho), 0 in later steps. It vanishes on a static
        // mesh. (Black-box fit against v1912; with rho in place of
        // psi p the vapour edges are far off.)
        Array<scalar> meshDivPsiP;
        if (dym_ && meshMoving()) {
            fv::volScalarField pRel(ctx, p.name(), scalar(0), "calculated");
            {
                const bool ref = pRefActive_;
                const scalar* pi = p.internal().data();
                const scalar* pb = p.boundary().data();
                const scalar* ri = ref ? pRef_.data() : nullptr;
                const scalar* rb = ref ? pRefB_.data() : nullptr;
                scalar* qi = pRel.internal().data();
                scalar* qb = pRel.boundary().data();
                parallel_for(nc, VELA_LAMBDA(label c) { qi[c] = ref ? pi[c] - ri[c] : pi[c]; });
                if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { qb[b] = ref ? pb[b] - rb[b] : pb[b]; });
                if (ctx.nGhosts() > 0) pRel.updateGhosts();
            }
            fv::surfaceScalarField psiMeshPhi = fv::fvc::interpolate(*psi_);
            {
                scalar* f = psiMeshPhi.values().data();
                const scalar* mp = meshPhi_.data();
                parallel_for(nf, VELA_LAMBDA(label i) { f[i] *= mp[i]; });
            }
            meshDivPsiP = fv::fvc::div(psiMeshPhi, pRel, divRho, dgRho).internal().clone();
        }
        fv::fvScalarMatrix pEqn = -fv::fvm::laplacian(rhorAUf, p, lapS, gradS);
        const fv::volScalarField divPhiRho = fv::fvc::div(*phi_, *rho_, divRho, dgRho);
        const fv::volScalarField divGradp = fv::fvc::div(phiGradp);
        {
            const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
            const scalar ca = rhol0_ + (psil_ - psiv_) * pSat_, pSat = pSat_;
            const bool moving = meshMoving();
            const scalar* si = psi_->internal().data();
            const scalar* s0 = psiOld_.data();
            const scalar* p0 = pOld_.data();
            const scalar* ai = alpha1_->internal().data();
            const scalar* a0 = alphavOld_.data();
            const scalar* dr = divPhiRho.internal().data();
            const scalar* dg = divGradp.internal().data();
            const scalar* dm = meshDivPsiP.size() > 0 ? meshDivPsiP.data() : nullptr;
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c], r0 = moving ? v.m.V0[c] / V : scalar(1);
                    D[c] += rDt * si[c] * V;
                    S[c] += rDt * s0[c] * p0[c] * v.m.V0[c];
                    // Explicit terms on the left-hand side: minus on the source.
                    S[c] -= (-ca * rDt * (ai[c] - a0[c] * r0) - pSat * rDt * (si[c] - s0[c] * r0) + dr[c] + dg[c] -
                             (dm ? dm[c] : scalar(0))) *
                            V;
                });
        }
        const bool finalInner = finalOuter && finalCorr && finalNonOrth;
        logSolve(pEqn.solve(linearSolver(finalInner ? "pFinal" : "p")));
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            const scalar* b = fl.values().data();
            const scalar* g = phiGradp.values().data();
            const scalar* rf = rhof.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) ph[f] += (g[f] + b[f]) / rf[f];
                });
            // The pressure equation works on the absolute flux; phi is made
            // relative to the mesh motion after its correction.
            if (dym_) makeRelative(*phi_);
        }
    }
    logMaxMin(log_, "Predicted p max-min : ", p, [this](double x) { return num(x); });
    rhoFromPressure();
    correctAlphavPsi();
    pressureFromRho();
    p.correctBoundaryConditions();
    logMaxMin(log_, "Phase-change corrected p max-min : ", p, [this](double x) { return num(x); });

    // U = HbyA - rAU grad(p)
    {
        auto gradp = fv::fvc::grad(p, schemes_.grad("grad(p)"));
        const Vec3* g = gradp.internal().data();
        const Vec3* h = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = h[c] - r[c] * g[c]; });
    }
    if (pd && pd->found("removeSwirl")) {
        const label cmpt = pd->get<label>("removeSwirl");
        if (cmpt < 0 || cmpt > 2) throw std::runtime_error(pd->sourceName() + ": removeSwirl must be 0, 1 or 2");
        log_ << "Removing swirl component-" << cmpt << " of U\n";
        Vec3* u = U.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (cmpt == 0)
                    u[c].x = 0;
                else if (cmpt == 1)
                    u[c].y = 0;
                else
                    u[c].z = 0;
            });
    }
    U.correctBoundaryConditions();
    log_ << "max(U) " << num(maxMagU(U)) << "\n";
    if (dym_) {
        // Uf = interpolate(U) with the normal part of the (relative) phi.
        correctUf(phi_.get());
    }
}

// ============================================================== time loop

void CavitatingSolver::courantNumbers(scalar& mean, scalar& co, scalar& acoustic) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    // sum over a cell's faces of |phi| and of interpolate(1/sqrt(psi))|Sf|.
    fv::volScalarField isq(ctx, "(1|sqrt(psi))", scalar(0), "calculated");
    {
        const scalar* si = psi_->internal().data();
        const scalar* sb = psi_->boundary().data();
        scalar* oi = isq.internal().data();
        scalar* ob = isq.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = scalar(1) / std::sqrt(si[c]); });
        const label nb = ctx.nBoundaryFaces();
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = scalar(1) / std::sqrt(sb[b]); });
        if (ctx.nGhosts() > 0) isq.updateGhosts();
    }
    const fv::surfaceScalarField isqf = fv::fvc::interpolate(isq);
    const scalar* phf = phi_->values().data();
    const scalar* sqf = isqf.values().data();
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0, a = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phf[f]);
                a += v.active(f) * sqf[f] * v.m.magSf[f];
            }
            SumsMaxes<2> e;
            e.v[0] = s;
            e.v[1] = v.m.V[c];
            e.v[2] = s / v.m.V[c];
            e.v[3] = a / v.m.V[c];
            return e;
        });
    const double mx = parallel::max(q.v[2]);
    const double ma = parallel::max(q.v[3]);
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    const double sp = sums[0], sv = sums[1];
    const double dt = time_->deltaT();
    co = static_cast<scalar>(0.5 * mx * dt);
    mean = static_cast<scalar>(0.5 * (sp / sv) * dt);
    acoustic = static_cast<scalar>(0.5 * ma * dt);
}

void CavitatingSolver::setTimeStep(bool initial, scalar co, scalar acoustic) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    const double maxAcousticCo = c.dict.get<double>("maxAcousticCo");
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    const double dt = time_->deltaT();
    const double maxFact = std::min(maxCo / (co + kSmall), maxAcousticCo / (acoustic + kSmall));
    if (initial) {
        if (co > kSmall) time_->setDeltaT(std::min(maxFact * dt, maxDeltaT));
        return;
    }
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

int CavitatingSolver::run() {
    scalar mean = 0, co = 0, ac = 0;
    courantNumbers(mean, co, ac);
    log_ << "phi Courant Number mean: " << num(mean) << " max: " << num(co) << " acoustic max: " << num(ac) << "\n";
    setTimeStep(true, co, ac);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumbers(mean, co, ac);
        log_ << "phi Courant Number mean: " << num(mean) << " max: " << num(co) << " acoustic max: " << num(ac) << "\n";
        setTimeStep(false, co, ac);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        profileMark("other (logging, time control)");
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

void CavitatingSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    rho0_ = rho_->internal().clone();
    if (!psiOldAtFirstUse_) psiOld_ = psi_->internal().clone();
    if (!alphavOldAtFirstUse_) alphavOld_ = alpha1_->internal().clone();
    if (!pOldAtFirstUse_) pOld_ = p_->internal().clone();
    pRefActive_ = false;  // the mesh-motion reference holds in the first time step only
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    if (dym_) {
        // mesh.update() once per time step, before the PIMPLE loop; with
        // correctPhi (default on) phi = Sf & Uf, CorrectPhi with rAUf = 1,
        // made relative.
        const bool correctPhi = d->getOrDefault<bool>("correctPhi", true);
        d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
        moveMesh(correctPhi, false);
        profileMark("mesh motion");
    }
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        solveRho(final);
        correctAlphavPsi();
        if (dym_ && !vapourNoticed_) {
            const scalar* a = alpha1_->internal().data();
            const label nc = ctx_->nCells();
            if (parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return a[c]; }, scalar(0))) > 0) {
                vapourNoticed_ = true;
                io::notices().approximated(case_.dir() + "/constant/dynamicMeshDict", "dynamicFvMesh",
                                           "with vapour present on a moving mesh the pressure next to the "
                                           "cavity edges is not yet OpenFOAM's (~3e-5 in the first step, "
                                           "growing to ~1e-2 within a few steps); liquid regions match");
            }
        }
        updateRhoNu();
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) solveMomentum(*UEqn, final);
        log_ << "max(U) " << num(maxMagU(*U_)) << "\n";
        for (label corr = 1; corr <= nCorr; ++corr) correctPressureCavitating(*UEqn, corr == nCorr, final, nOuter);
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
        }
    }
}

// ============================================================== output

const fv::volScalarField* CavitatingSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho") return rho_.get();
    if (name == alpha1_->name()) return alpha1_.get();
    if (name == "psi") return psi_.get();
    return nullptr;
}

void CavitatingSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*rho_, rhoData_));
    data.push_back(toFieldData(*alpha1_, alphaData_));
}

}  // namespace vela::solvers
