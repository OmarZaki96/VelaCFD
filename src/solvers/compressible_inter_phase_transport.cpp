// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// compressibleInterFoam with simulationType twoPhaseTransport, as OpenFOAM
// v1912's compressibleInterPhaseTransportModel: each phase has its own
// momentum transport model (constant/turbulenceProperties.<phase>) on the
// phase fraction, the phase's density and alphaRhoPhi.<phase>, and the
// momentum equation takes the sum of the phases' stress divergences. The
// phase models implemented are laminar Stokes and the viscoelastic Maxwell
// model (sigma.<phase> transported with alphaRhoPhi, optionally stabilised
// where the phase vanishes by a symmTensorPhaseLimitStabilization option).
// With laminar phases the energy equation's alphaEff is the mixture's.
// OpenFOAM 13's compressibleVoF (constant/momentumTransport.<phase>, the
// phaseLimitStabilisation fvModel) differs in the Stokes stress (its
// linearViscousStress interpolates alpha rho nu and dev2(T(grad(U))) apart),
// in the order of the Maxwell relaxation and stabilisation products and in
// the sigma solver's name ("sigma").
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible_inter.hpp"

namespace vela::solvers {

struct CompressibleInterSolver::PhaseTransport {
    int phase = 1;  // 1 or 2
    std::string name;
    std::string file;
    bool maxwell = false;
    scalar nuM = 0, lambda = 1;
    bool foundation = false;  // OpenFOAM 13 forms
    io::FieldData sigmaData;
    std::unique_ptr<fv::VolField<SymmTensor>> sigma;
    std::unique_ptr<fv::surfaceScalarField> alphaRhoPhi;
    Array<scalar> alphaOld;  // the phase fraction at the step start
    const fv::PhaseLimitStabilization* stabilisation = nullptr;
};

namespace {

// "nuM 0.01;", "nuM [0 2 -1 0 0 0 0] 0.01;" or "nuM nuM [..] 0.01;"
scalar coeffValue(const io::Dictionary& d, const std::string& key, const std::string& file) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(file + ": laminar model Maxwell: " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(file + ": laminar model Maxwell: cannot read a value for " + key);
}

VELA_HD inline Tensor fullT(const SymmTensor& s) {
    return Tensor{s.xx, s.xy, s.xz, s.xy, s.yy, s.yz, s.xz, s.yz, s.zz};
}

// c dev2(T(g)), dev2(A) = A - (2/3) tr(A) I (as the mixture's stress).
VELA_HD inline Tensor cDev2T(scalar c, const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(c * (g.xx - tr), c * g.yx, c * g.zx, c * g.xy, c * (g.yy - tr), c * g.zy, c * g.xz, c * g.yz,
                  c * (g.zz - tr));
}

// st & t
VELA_HD inline Tensor dotST(const SymmTensor& a, const Tensor& t) {
    return Tensor{a.xx * t.xx + a.xy * t.yx + a.xz * t.zx, a.xx * t.xy + a.xy * t.yy + a.xz * t.zy,
                  a.xx * t.xz + a.xy * t.yz + a.xz * t.zz, a.xy * t.xx + a.yy * t.yx + a.yz * t.zx,
                  a.xy * t.xy + a.yy * t.yy + a.yz * t.zy, a.xy * t.xz + a.yy * t.yz + a.yz * t.zz,
                  a.xz * t.xx + a.yz * t.yx + a.zz * t.zx, a.xz * t.xy + a.yz * t.yy + a.zz * t.zy,
                  a.xz * t.xz + a.yz * t.yz + a.zz * t.zz};
}

// t + t^T
VELA_HD inline SymmTensor twoSymmT(const Tensor& t) {
    return {2 * t.xx, t.xy + t.yx, t.xz + t.zx, 2 * t.yy, t.yz + t.zy, 2 * t.zz};
}

// The phase's stress terms on n values (cells or boundary faces): a, r, m
// the phase fraction, density and viscosity; g grad(U); s sigma (Maxwell).
// Stokes: X3 = ((a r) nu) dev2(T(g)), gamma = (a r) nu with nu = m/r.
// Maxwell: X1 = ((a r) nuM) g, X2 = (a r) sigma, X3 as Stokes, gamma =
// (a r) (nu + nuM).
// OpenFOAM 13 Stokes: X3 = dev2(T(g)) (the caller interpolates gamma and X3
// apart).
void phaseStressTerms(label n, bool maxwell, bool stokes13, scalar nuM, const scalar* a, const scalar* r,
                      const scalar* m, const Tensor* g, const SymmTensor* s, Tensor* X1, Tensor* X2, Tensor* X3,
                      scalar* gamma) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar ar = a[i] * r[i];
            const scalar nu = m[i] / r[i];
            X3[i] = cDev2T(stokes13 ? scalar(1) : ar * nu, g[i]);
            if (maxwell) {
                X1[i] = (ar * nuM) * g[i];
                X2[i] = ar * fullT(s[i]);
                gamma[i] = ar * (nu + nuM);
            } else {
                gamma[i] = ar * nu;
            }
        });
}

// F = (d1 + d2) - d3
void maxwellForce(label n, const Vec3* d1, const Vec3* d2, const Vec3* d3, Vec3* F) {
    parallel_for(n, VELA_LAMBDA(label c) { F[c] = (d1[c] + d2[c]) - d3[c]; });
}

// alphaRhoPhi = rhof (phase 1: alphaPhi10; phase 2: phi - alphaPhi10) on
// the first nf faces.
void phaseFlux(label nf, const fv::FvView v, bool phase1, const scalar* rf, const scalar* ap, const scalar* phi,
               scalar* out) {
    parallel_for(
        nf,
        VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? rf[f] * (phase1 ? ap[f] : phi[f] - ap[f]) : scalar(0); });
}

// The Maxwell sigma equation's cell terms: Euler ddt(alpha, rho, sigma),
// Sp(alpha rho rLambda), the stabilisation Sp(max(rA - alpha, 0) rho
// rate) and the source alpha rho P, P = twoSymm(sigma & g) - nuM rLambda
// twoSymm(g). OpenFOAM 13 (f13): Sp((alpha rho)/lambda) and
// Sp(max(rA - alpha, 0) (rho rate)).
void maxwellCellTerms(label nc, const fv::FvView v, scalar rDt, scalar lambda, scalar nuMrL, bool stab, scalar rA,
                      scalar rate, bool f13, const scalar* a, const scalar* r, const scalar* a0, const scalar* r0,
                      const SymmTensor* s0, const SymmTensor* s, const Tensor* g, scalar* D, SymmTensor* S) {
    const scalar rLambda = scalar(1) / lambda;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar ar = a[c] * r[c];
            D[c] += rDt * a[c] * r[c] * V;
            S[c] += (rDt * a0[c] * r0[c]) * s0[c] * v.m.V0[c];
            D[c] += V * (f13 ? ar / lambda : ar * rLambda);
            const SymmTensor P = twoSymmT(dotST(s[c], g[c])) - nuMrL * twoSymmT(g[c]);
            S[c] += V * (ar * P);
            if (stab) {
                const scalar d = rA - a[c];
                const scalar dp = d > 0 ? d : scalar(0);
                D[c] += V * (f13 ? dp * (r[c] * rate) : dp * r[c] * rate);
            }
        });
}

}  // namespace

CompressibleInterSolver::~CompressibleInterSolver() = default;

void CompressibleInterSolver::phaseTransportStepStart() {
    for (auto& pt : phaseTransport_) {
        if (pt->sigma) pt->sigma->storeOldTime();
        if (pt->phase == 1) pt->alphaOld = alpha1_->internal().clone();
    }
}

void CompressibleInterSolver::phaseTransportWriteData(std::vector<io::FieldData>& data) const {
    for (const auto& pt : phaseTransport_) {
        if (pt->sigma) data.push_back(toFieldData(*pt->sigma, pt->sigmaData));
    }
}

void CompressibleInterSolver::readPhaseTransport() {
    const fv::FvContext& ctx = *ctx_;
    const std::string phases[2] = {phase1_, phase2_};
    for (int i = 0; i < 2; ++i) {
        auto pt = std::make_shared<PhaseTransport>();
        pt->phase = i + 1;
        pt->name = phases[i];
        pt->foundation = foundationVoF_;
        pt->file = case_.constantDir() + (pt->foundation ? "/momentumTransport." : "/turbulenceProperties.") + pt->name;
        if (!io::fileExists(pt->file))
            throw std::runtime_error(pt->file + " not found (simulationType twoPhaseTransport)");
        const io::TurbulenceProperties tp = io::readTurbulencePropertiesFile(pt->file, case_.dir());
        if (tp.simulationType != "laminar")
            io::refuse("compressibleInterFoamTurbulence",
                       pt->file + ": simulationType " + tp.simulationType +
                           " in a twoPhaseTransport phase is not implemented yet (laminar Stokes and Maxwell are)");
        log_ << "Selecting laminar stress model " << (tp.model.empty() ? "Stokes" : tp.model) << "\n";
        if (tp.model == "Maxwell") {
            if (tp.coeffs.findEntry("modes"))
                io::refuse("compressibleInterFoamTurbulence",
                           pt->file + ": Maxwell with several modes is not implemented yet");
            pt->maxwell = true;
            pt->nuM = coeffValue(tp.coeffs, "nuM", pt->file);
            pt->lambda = coeffValue(tp.coeffs, "lambda", pt->file);
            const std::string sn = "sigma." + pt->name;
            log_ << "Reading field " << sn << "\n";
            pt->sigmaData = case_.readField(sn, startTimeName_);
            pt->sigmaData.name = sn;
            pt->sigma = std::make_unique<fv::VolField<SymmTensor>>(makeVolField<SymmTensor>(ctx, pt->sigmaData));
        } else if (!tp.model.empty() && tp.model != "Stokes") {
            io::refuse("compressibleInterFoamTurbulence",
                       pt->file + ": laminar model " + tp.model +
                           " in a twoPhaseTransport phase is not implemented yet (Stokes and Maxwell are)");
        }
        pt->alphaRhoPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaRhoPhi." + pt->name, scalar(0));
        phaseTransport_.push_back(std::move(pt));
    }
    log_ << "\n";
    // Phase stress terms: Gauss linear (OpenFOAM reads each from divSchemes).
    for (const auto& pt : phaseTransport_) {
        // OpenFOAM 13 names the thermo fields rho.<phase> and mu.<phase>.
        const std::string th = pt->foundation ? "" : "thermo:";
        const std::string ar = "(alpha." + pt->name + "*" + th + "rho." + pt->name + ")";
        std::vector<std::string> keys;
        if (pt->maxwell) {
            keys = {
                "div(((" + ar + "*nuM)*grad(U)))", "div((" + ar + "*sigma." + pt->name + "))",
                "div(((" + ar + "*(" + th + "mu." + pt->name + "|" + th + "rho." + pt->name + "))*dev2(T(grad(U)))))"};
        } else if (pt->foundation) {
            // OpenFOAM 13's linearViscousStress takes the divergence of a face field.
        } else {
            keys = {"div(((" + ar + "*nuEff." + pt->name + ")*dev2(T(grad(U)))))"};
        }
        for (const std::string& k : keys) {
            const std::string e = schemes_.entry("divSchemes", k);
            if (e != "Gauss linear")
                io::refuse("divSchemes",
                           "twoPhaseTransport: divSchemes " + k + " '" + e + "' is not implemented (Gauss linear)");
        }
    }
    // Options: only the phase-limit stabilisation of a Maxwell phase's sigma.
    for (const auto& o : fvOptions_->options()) {
        if (o->type() == "VoFSolidificationMeltingSource") continue;
        const auto* pl = dynamic_cast<const fv::PhaseLimitStabilization*>(o.get());
        if (!pl)
            io::refuse("compressibleInterFoamFvOptions",
                       "fvOptions in compressibleInterFoam cases are not implemented yet (except the "
                       "phase-limit stabilisation of a Maxwell phase's sigma): " +
                           o->name() + " (" + o->type() + ")");
        for (auto& pt : phaseTransport_) {
            if (!pt->maxwell || pl->field() != pt->sigma->name()) continue;
            if (pl->type() != "symmTensorPhaseLimitStabilization")
                io::refuse("compressibleInterFoamFvOptions",
                           o->name() + ": " + pl->type() + " on the symmetric tensor field " + pl->field());
            if (pl->rate() != "rLambda." + pt->name)
                io::refuse(
                    "compressibleInterFoamFvOptions",
                    o->name() + ": rate " + pl->rate() + " (the Maxwell phase's rate is rLambda." + pt->name + ")");
            if (pt->stabilisation)
                io::refuse("compressibleInterFoamFvOptions", "more than one stabilisation option on " + pl->field());
            pt->stabilisation = pl;
            o->applied()[0] = true;
        }
    }
}

void CompressibleInterSolver::correctPhasePhi() {
    // OpenFOAM assigns alphaRhoPhi.ref() after the phase fraction: the
    // internal faces only. The boundary faces (coupled ones too) keep the values of the
    // model's construction (from the initial alphaPhi10 and densities).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    for (auto& pt : phaseTransport_) {
        const thermo::FluidThermo& th = pt->phase == 1 ? *thermo1_ : *thermo2_;
        auto rf = fv::fvc::interpolate(*th.rhoField());
        phaseFlux(ctx.nFaces(), v, pt->phase == 1, rf.values().data(), alphaPhi10_->values().data(),
                  phi_->values().data(), pt->alphaRhoPhi->values().data());
    }
}

bool CompressibleInterSolver::addPhaseStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU) {
    if (phaseTransport_.empty()) {
        if (!acceptorPasses()) return false;
        oversetStresses(UEqn, gradU);
        return true;
    }
    const fv::FvContext& ctx = *ctx_;
    fv::volVectorField& U = *U_;
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    std::unique_ptr<fv::fvVectorMatrix> sum;
    for (const auto& pt : phaseTransport_) {
        const thermo::FluidThermo& th = pt->phase == 1 ? *thermo1_ : *thermo2_;
        const fv::volScalarField& a = pt->phase == 1 ? *alpha1_ : *alpha2_;
        const fv::volScalarField& r = *th.rhoField();
        const fv::volScalarField& m = th.mu();
        fv::volTensorField X1(ctx, "X1", Tensor{}, "calculated"), X2(ctx, "X2", Tensor{}, "calculated"),
            X3(ctx, "X3", Tensor{}, "calculated");
        fv::volScalarField gamma(ctx, "gamma." + pt->name, scalar(0), "calculated");
        const SymmTensor* si = pt->maxwell ? pt->sigma->internal().data() : nullptr;
        const SymmTensor* sb = pt->maxwell ? pt->sigma->boundary().data() : nullptr;
        const bool stokes13 = pt->foundation && !pt->maxwell;
        phaseStressTerms(nc, pt->maxwell, stokes13, pt->nuM, a.internal().data(), r.internal().data(),
                         m.internal().data(), gradU.internal().data(), si, X1.internal().data(), X2.internal().data(),
                         X3.internal().data(), gamma.internal().data());
        phaseStressTerms(nb, pt->maxwell, stokes13, pt->nuM, a.boundary().data(), r.boundary().data(),
                         m.boundary().data(), gradU.boundary().data(), sb, X1.boundary().data(), X2.boundary().data(),
                         X3.boundary().data(), gamma.boundary().data());
        if (ctx.nGhosts() > 0) {
            X1.updateGhosts();
            X2.updateGhosts();
            X3.updateGhosts();
            gamma.updateGhosts();
        }
        fv::fvVectorMatrix L =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gamma.name() + ",U)"), gs);
        if (pt->maxwell) {
            // fvc::div(X1) + fvc::div(X2) - fvc::div(X3) - fvm::laplacian(gamma, U)
            const auto d1 = fv::fvc::div(X1);
            const auto d2 = fv::fvc::div(X2);
            const auto d3 = fv::fvc::div(X3);
            Array<Vec3> F(nc);
            maxwellForce(nc, d1.internal().data(), d2.internal().data(), d3.internal().data(), F.data());
            L.addSource(F, -1);
        } else if (stokes13) {
            // OpenFOAM 13: divc(-interpolate(gamma) (Sf & interpolate(X3)))
            // - fvm::laplacian(interpolate(gamma), U)
            const auto d3 = fv::fvc::div(gamma, X3);
            L.addSource(d3.internal(), 1);
        } else {
            // - fvc::div(X3) - fvm::laplacian(gamma, U)
            const auto d3 = fv::fvc::div(X3);
            L.addSource(d3.internal(), 1);
        }
        if (!sum)
            sum = std::make_unique<fv::fvVectorMatrix>(std::move(L));
        else
            *sum += L;
    }
    UEqn += *sum;
    return true;
}

void CompressibleInterSolver::correctPhaseTransport(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    for (auto& pt : phaseTransport_) {
        if (!pt->maxwell) continue;
        fv::VolField<SymmTensor>& sigma = *pt->sigma;
        const thermo::FluidThermo& th = pt->phase == 1 ? *thermo1_ : *thermo2_;
        const fv::volScalarField& a = pt->phase == 1 ? *alpha1_ : *alpha2_;
        const fv::volScalarField& r = *th.rhoField();
        const Array<scalar>& r0 = pt->phase == 1 ? rho1Old_ : rho2Old_;
        const Array<scalar>& a0 = pt->phase == 1 ? pt->alphaOld : alpha2Old_;
        const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")"));

        const std::string n = sigma.name();
        const fv::DivScheme ds = schemes_.div("div(" + pt->alphaRhoPhi->name() + "," + n + ")");
        const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
        fv::FvMatrix<SymmTensor> eqn = fv::fvm::div(*pt->alphaRhoPhi, sigma, ds, gs);
        const scalar rLambda = scalar(1) / pt->lambda;
        const fv::PhaseLimitStabilization* st =
            pt->stabilisation && pt->stabilisation->isActive() ? pt->stabilisation : nullptr;
        maxwellCellTerms(nc, v, scalar(1) / static_cast<scalar>(time_->deltaT()), pt->lambda, pt->nuM * rLambda,
                         st != nullptr, st ? st->residualAlpha() : scalar(0), rLambda, pt->foundation,
                         a.internal().data(), r.internal().data(), a0.data(), r0.data(), sigma.oldTime().data(),
                         sigma.internal().data(), gradU.internal().data(), eqn.ldu().diag().data(),
                         eqn.source().data());
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
        if (relax > 0) eqn.relax(static_cast<scalar>(relax));
        // OpenFOAM 13's Maxwell::correct solves with the name "sigma".
        const std::string sn = pt->foundation ? std::string("sigma") : n;
        logSolve(eqn.solve(linearSolver(finalIter ? sn + "Final" : sn)));
    }
}

}  // namespace vela::solvers
