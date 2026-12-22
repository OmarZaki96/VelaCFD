// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 13 incompressibleVoF with simulationType twoPhaseTransport
// (incompressibleInterPhaseTransportModel): each phase has its own laminar
// model (constant/momentumTransport.<phase>) on the phase fraction and the
// phase's alpha flux, with a unit density, and the momentum equation takes
// rho1 divDevSigma_1(U) + rho2 divDevSigma_2(U). The phase models are
// Stokes (OpenFOAM 13's linearViscousStress: the interpolated alpha nu and
// the interpolated dev2(T(grad(U))) apart) and Maxwell (sigma.<phase>
// transported with the phase's alpha flux, optionally stabilised where the
// phase vanishes by a phaseLimitStabilisation fvModel). Each expression
// follows OpenFOAM 13's order of operations.

#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

struct InterSolver::PhaseTransport13 {
    int phase = 1;  // 1 or 2
    std::string name, file;
    bool maxwell = false;
    scalar nu = 0, nuM = 0, lambda = 1;
    io::FieldData sigmaData;
    std::unique_ptr<fv::VolField<SymmTensor>> sigma;
    std::unique_ptr<fv::surfaceScalarField> alphaPhi;  // alphaPhi.<phase>
    Array<scalar> alphaOld;                            // the phase fraction at the step start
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

// c dev2(T(g)), dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor cDev2T(scalar c, const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(c * (g.xx - tr), c * g.yx, c * g.zx, c * g.xy, c * (g.yy - tr), c * g.zy, c * g.xz, c * g.yz,
                  c * (g.zz - tr));
}

// dev2(T(g)).
VELA_HD inline Tensor dev2T(const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(g.xx - tr, g.yx, g.zx, g.xy, g.yy - tr, g.zy, g.xz, g.yz, g.zz - tr);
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

// A phase's stress terms on n values (cells or boundary faces), a the phase
// fraction and g grad(U).
// Stokes: gamma = a nu (interpolated by the caller), X3 = dev2(T(g)).
// Maxwell: X1 = (a nuM) g, X2 = a sigma, X3 = (a nu) dev2(T(g)), gamma =
// a (nu + nuM).
void phaseStressTerms13(label n, bool maxwell, scalar nu, scalar nuM, const scalar* a, const Tensor* g,
                        const SymmTensor* s, Tensor* X1, Tensor* X2, Tensor* X3, scalar* gamma) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (maxwell) {
                X1[i] = (a[i] * nuM) * g[i];
                X2[i] = a[i] * fullT(s[i]);
                X3[i] = cDev2T(a[i] * nu, g[i]);
                gamma[i] = a[i] * (nu + nuM);
            } else {
                X3[i] = dev2T(g[i]);
                gamma[i] = a[i] * nu;
            }
        });
}

// F = (d1 + d2) - d3
void maxwellForce13(label n, const Vec3* d1, const Vec3* d2, const Vec3* d3, Vec3* F) {
    parallel_for(n, VELA_LAMBDA(label c) { F[c] = (d1[c] + d2[c]) - d3[c]; });
}

// The phase flux on all faces: phase 1 alphaPhi1, phase 2 phi - alphaPhi1.
void phaseFlux13(label nf, bool phase1, const scalar* ap, const scalar* phi, scalar* out) {
    parallel_for(nf, VELA_LAMBDA(label f) { out[f] = phase1 ? ap[f] : phi[f] - ap[f]; });
}

// The Maxwell sigma equation's cell terms (unit density): Euler
// ddt(alpha, sigma), Sp(alpha/lambda), the stabilisation Sp(max(rA - alpha,
// 0) rate) and the source alpha P, P = twoSymm(sigma & g) - nuM rLambda
// twoSymm(g).
void maxwellCellTerms13(label nc, const fv::FvView v, scalar rDt, scalar lambda, scalar nuMrL, bool stab, scalar rA,
                        scalar rate, const scalar* a, const scalar* a0, const SymmTensor* s0, const SymmTensor* s,
                        const Tensor* g, scalar* D, SymmTensor* S) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            D[c] += rDt * a[c] * V;
            S[c] += (rDt * a0[c]) * s0[c] * v.m.V0[c];
            D[c] += V * (a[c] / lambda);
            const SymmTensor P = twoSymmT(dotST(s[c], g[c])) - nuMrL * twoSymmT(g[c]);
            S[c] += V * (a[c] * P);
            if (stab) {
                const scalar d = rA - a[c];
                D[c] += V * ((d > 0 ? d : scalar(0)) * rate);
            }
        });
}

}  // namespace

void InterSolver::readPhaseTransport13() {
    const fv::FvContext& ctx = *ctx_;
    const std::string phases[2] = {phase1_, phase2_};
    const scalar nus[2] = {nu1_, nu2_};
    for (int i = 0; i < 2; ++i) {
        auto pt = std::make_shared<PhaseTransport13>();
        pt->phase = i + 1;
        pt->name = phases[i];
        pt->nu = nus[i];
        pt->file = case_.constantDir() + "/momentumTransport." + pt->name;
        if (!io::fileExists(pt->file))
            throw std::runtime_error(pt->file + " not found (simulationType twoPhaseTransport)");
        const io::TurbulenceProperties tp = io::readTurbulencePropertiesFile(pt->file, case_.dir());
        if (tp.simulationType != "laminar")
            io::refuse("twoPhaseTransport",
                       pt->file + ": simulationType " + tp.simulationType +
                           " in a twoPhaseTransport phase is not implemented yet (laminar Stokes and Maxwell are)");
        log_ << "Selecting laminar stress model " << (tp.model.empty() ? "Stokes" : tp.model) << "\n";
        if (tp.model == "Maxwell") {
            if (tp.coeffs.findEntry("modes"))
                io::refuse("twoPhaseTransport", pt->file + ": Maxwell with several modes is not implemented yet");
            pt->maxwell = true;
            pt->nuM = coeffValue(tp.coeffs, "nuM", pt->file);
            pt->lambda = coeffValue(tp.coeffs, "lambda", pt->file);
            const std::string sn = "sigma." + pt->name;
            log_ << "Reading field " << sn << "\n";
            pt->sigmaData = case_.readField(sn, startTimeName_);
            pt->sigmaData.name = sn;
            pt->sigma = std::make_unique<fv::VolField<SymmTensor>>(makeVolField<SymmTensor>(ctx, pt->sigmaData));
        } else if (!tp.model.empty() && tp.model != "Stokes") {
            io::refuse("twoPhaseTransport",
                       pt->file + ": laminar model " + tp.model +
                           " in a twoPhaseTransport phase is not implemented yet (Stokes and Maxwell are)");
        }
        pt->alphaPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi." + pt->name, scalar(0));
        phaseTransport13_.push_back(std::move(pt));
    }
    if (meshMoving()) io::refuse("twoPhaseTransport", "twoPhaseTransport on a moving mesh is not implemented yet");
    if (nAlphaSubCycles_ > 1)
        io::refuse("twoPhaseTransport", "twoPhaseTransport with alpha sub-cycles is not implemented yet");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)"})
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("twoPhaseTransport", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                                " must be Euler with twoPhaseTransport");
    // Maxwell stress terms: Gauss linear (OpenFOAM reads each from
    // divSchemes; the Stokes phases' stress reads none).
    for (const auto& pt : phaseTransport13_) {
        if (!pt->maxwell) continue;
        const std::string a = "alpha." + pt->name;
        for (const std::string& k : {"div(((" + a + "*nuM)*grad(U)))", "div((" + a + "*sigma." + pt->name + "))",
                                     "div(((" + a + "*nu." + pt->name + ")*dev2(T(grad(U)))))"}) {
            const std::string e = schemes_.entry("divSchemes", k);
            if (e != "Gauss linear")
                io::refuse("divSchemes",
                           "twoPhaseTransport: divSchemes " + k + " '" + e + "' is not implemented (Gauss linear)");
        }
    }
    // fvModels: only the phase-limit stabilisation of a Maxwell phase's
    // sigma acts on the phase models.
    for (const auto& o : fvOptions_->options()) {
        const auto* pl = dynamic_cast<const fv::PhaseLimitStabilization*>(o.get());
        if (!pl) continue;
        bool used = false;
        for (auto& pt : phaseTransport13_) {
            if (!pt->maxwell || pl->field() != pt->sigma->name()) continue;
            if (pl->type() != "symmTensorPhaseLimitStabilization")
                io::refuse("twoPhaseTransport",
                           o->name() + ": " + pl->type() + " on the symmetric tensor field " + pl->field());
            if (pl->rate() != "rLambda." + pt->name)
                io::refuse("twoPhaseTransport", o->name() + ": rate " + pl->rate() +
                                                    " (the Maxwell phase's rate is rLambda." + pt->name + ")");
            if (pt->stabilisation)
                io::refuse("twoPhaseTransport", "more than one stabilisation option on " + pl->field());
            pt->stabilisation = pl;
            o->applied()[0] = true;
            used = true;
        }
        if (!used)
            io::refuse("twoPhaseTransport",
                       o->name() + ": phaseLimitStabilisation of " + pl->field() + " (no Maxwell phase stress)");
    }
    log_ << "\n";
}

void InterSolver::phaseTransport13StepStart() {
    for (auto& pt : phaseTransport13_) {
        if (pt->sigma) pt->sigma->storeOldTime();
        pt->alphaOld = (pt->phase == 1 ? alpha1_ : alpha2_)->internal().clone();
    }
}

void InterSolver::phaseTransport13WriteData(std::vector<io::FieldData>& data) const {
    for (const auto& pt : phaseTransport13_)
        if (pt->sigma) data.push_back(toFieldData(*pt->sigma, pt->sigmaData));
}

void InterSolver::phaseTransport13Fluxes() {
    for (auto& pt : phaseTransport13_)
        phaseFlux13(ctx_->nFaces(), pt->phase == 1, alphaPhi10_->values().data(), phi_->values().data(),
                    pt->alphaPhi->values().data());
}

bool InterSolver::addPhaseStresses(fv::fvVectorMatrix& UEqn, const fv::volTensorField& gradU) {
    if (phaseTransport13_.empty()) return false;
    const fv::FvContext& ctx = *ctx_;
    fv::volVectorField& U = *U_;
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    std::unique_ptr<fv::fvVectorMatrix> sum;
    for (const auto& pt : phaseTransport13_) {
        const fv::volScalarField& a = pt->phase == 1 ? *alpha1_ : *alpha2_;
        fv::volTensorField X1(ctx, "X1", Tensor{}, "calculated"), X2(ctx, "X2", Tensor{}, "calculated"),
            X3(ctx, "X3", Tensor{}, "calculated");
        fv::volScalarField gamma(ctx, "gamma." + pt->name, scalar(0), "calculated");
        const SymmTensor* si = pt->maxwell ? pt->sigma->internal().data() : nullptr;
        const SymmTensor* sb = pt->maxwell ? pt->sigma->boundary().data() : nullptr;
        phaseStressTerms13(nc, pt->maxwell, pt->nu, pt->nuM, a.internal().data(), gradU.internal().data(), si,
                           X1.internal().data(), X2.internal().data(), X3.internal().data(), gamma.internal().data());
        phaseStressTerms13(nb, pt->maxwell, pt->nu, pt->nuM, a.boundary().data(), gradU.boundary().data(), sb,
                           X1.boundary().data(), X2.boundary().data(), X3.boundary().data(), gamma.boundary().data());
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
            maxwellForce13(nc, d1.internal().data(), d2.internal().data(), d3.internal().data(), F.data());
            L.addSource(F, -1);
        } else {
            // linearViscousStress: fvm::divc(-interpolate(alpha nu) (Sf &
            // interpolate(dev2(T(grad(U)))))) - fvm::laplacian(interpolate(alpha nu), U)
            const auto d3 = fv::fvc::div(gamma, X3);
            L.addSource(d3.internal(), 1);
        }
        // rho_i divDevSigma_i(U)
        L.scale(pt->phase == 1 ? rho1_ : rho2_);
        if (!sum)
            sum = std::make_unique<fv::fvVectorMatrix>(std::move(L));
        else
            *sum += L;
    }
    UEqn += *sum;
    return true;
}

void InterSolver::correctPhaseTransport13(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    for (auto& pt : phaseTransport13_) {
        if (!pt->maxwell) continue;
        fv::VolField<SymmTensor>& sigma = *pt->sigma;
        const fv::volScalarField& a = pt->phase == 1 ? *alpha1_ : *alpha2_;
        const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")"));
        const std::string n = sigma.name();
        const fv::DivScheme ds = schemes_.div("div(" + pt->alphaPhi->name() + "," + n + ")");
        const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
        fv::FvMatrix<SymmTensor> eqn = fv::fvm::div(*pt->alphaPhi, sigma, ds, gs);
        const scalar rLambda = scalar(1) / pt->lambda;
        const fv::PhaseLimitStabilization* st =
            pt->stabilisation && pt->stabilisation->isActive() ? pt->stabilisation : nullptr;
        maxwellCellTerms13(nc, v, scalar(1) / static_cast<scalar>(time_->deltaT()), pt->lambda, pt->nuM * rLambda,
                           st != nullptr, st ? st->residualAlpha() : scalar(0), rLambda, a.internal().data(),
                           pt->alphaOld.data(), sigma.oldTime().data(), sigma.internal().data(),
                           gradU.internal().data(), eqn.ldu().diag().data(), eqn.source().data());
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
        if (relax > 0) eqn.relax(static_cast<scalar>(relax));
        // Maxwell::correct solves with the name "sigma" (of any phase).
        logSolve(eqn.solve(linearSolver(finalIter ? "sigmaFinal" : "sigma")));
    }
}

}  // namespace vela::solvers
