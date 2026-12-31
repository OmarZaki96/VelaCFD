// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 14 XiFluid: premixed combustion with two gas thermos, the
// unburnt gas (u) and the burnt gas (b), mixed by the regress variable b
// (ubRhoThermo). Each step: continuity, momentum, then (thermophysical
// predictor) the bounded implicit upwind b predictor and its MULES
// corrector, the unburnt and burnt gas enthalpies h.u and h.b, the thermo
// correction, then isothermalFluid's pressure corrector. Supported so far:
// uHomogeneous/bHomogeneous gases, the unstrained (constant) laminar flame
// speed, uniformConstant Xi and bXiIgnited ignition.

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/xi.hpp"
#include "xi_flame_speed.hpp"

namespace vela::solvers {

namespace {

// The heat of formation hf = ha - hs at standard conditions (janaf keeps it in
// its polynomial, the constant models in Hf).
template <class Props>
VELA_HD scalar formationEnthalpy14(const Props& m) {
    const scalar p = 1e5, T = 298.15;
    return m.Ha(p, T) - m.Hs(p, T);
}

constexpr scalar kSmall14 = scalar(2.220446049250313080847e-16);  // OpenFOAM Foundation small (double)

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

fv::volScalarField calcField14(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// A uniform value of a dictionary entry, with or without dimensions
// ("Su 0.3 [m/s];", "Su [0 1 -1 0 0] 0.3;", "Xi 1;").
scalar uniformValue14(const io::Dictionary& d, const std::string& key) {
    // The number outside a dimension set: OpenFOAM 14 writes the value
    // before its units, older forms after the dimension set.
    const io::TokenList& t = d.lookupStream(key);
    scalar v = 0;
    bool inDims = false, found = false;
    for (const io::Token& tok : t) {
        if (tok.isPunct('[')) inDims = true;
        if (tok.isPunct(']')) inDims = false;
        if (!inDims && tok.isNumber()) {
            v = static_cast<scalar>(tok.number());
            found = true;
        }
    }
    if (!found) throw std::runtime_error(d.path() + ": " + key + ": no value");
    return v;
}

// OpenFOAM's field assignment (cells, and the patches that take one).

void assignField14(fv::volScalarField& f, const Array<scalar>& cells, const Array<scalar>& boundary) {
    linalg::copy(f.internal().span(), cells.cspan());
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(boundary.data(), f.boundary().data());
    }
    f.updateGhosts();
}

// fvMatrix *= volScalarField::Internal: each row times the value of its cell
// (OpenFOAM: the diagonal and source of the cell, upper by the owner,
// lower by the neighbour, the boundary coefficients by the face cell).
void scaleRows14(const fv::FvContext& ctx, fv::fvScalarMatrix& M, const Array<scalar>& s) {
    const FvMeshView m = ctx.mesh().view();
    const label nc = ctx.nCells(), ni = m.nInternalFaces, nb = ctx.nBoundaryFaces();
    const scalar* ps = s.data();
    scalar* lo = M.ldu().lower().data();
    scalar* up = M.ldu().upper().data();
    scalar* d = M.ldu().diag().data();
    scalar* src = M.source().data();
    scalar* ic = M.internalCoeffs().data();
    scalar* bc = M.boundaryCoeffs().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            d[c] *= ps[c];
            src[c] *= ps[c];
        });
    parallel_for(
        ni, VELA_LAMBDA(label f) {
            up[f] *= ps[m.owner[f]];
            lo[f] *= ps[m.neighbour[f]];
        });
    parallel_for(
        nb, VELA_LAMBDA(label i) {
            const scalar k = ps[m.owner[ni + i]];
            ic[i] *= k;
            bc[i] *= k;
        });
}

// Euler fvm::ddt(alpha, rho, f) (alpha null: ddt(rho, f)) added to M:
// diag += rDeltaT alpha rho V, source += rDeltaT alpha0 rho0 f0 V0 (the
// old volumes: the same array as V on a static mesh).
void addEulerDdt14(const fv::FvContext& ctx, fv::fvScalarMatrix& M, scalar rDeltaT, const scalar* alpha,
                   const scalar* alpha0, const scalar* rho, const scalar* rho0, const scalar* f0) {
    const FvMeshView m = ctx.mesh().view();
    scalar* d = M.ldu().diag().data();
    scalar* src = M.source().data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            if (alpha) {
                d[c] += ((rDeltaT * alpha[c]) * rho[c]) * m.V[c];
                src[c] += (((rDeltaT * alpha0[c]) * rho0[c]) * f0[c]) * m.V0[c];
            } else {
                d[c] += (rDeltaT * rho[c]) * m.V[c];
                src[c] += ((rDeltaT * rho0[c]) * f0[c]) * m.V0[c];
            }
        });
}

// Upwind weights of a flux (boundary faces 1, as Vela's convection).
Array<scalar> upwindWeights14(const fv::FvContext& ctx, const fv::surfaceScalarField& phi) {
    const FvMeshView m = ctx.mesh().view();
    const label nf = ctx.nFaces(), ni = m.nInternalFaces;
    Array<scalar> w(nf);
    scalar* pw = w.data();
    const scalar* p = phi.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { pw[f] = f < ni ? (p[f] >= 0 ? scalar(1) : scalar(0)) : scalar(1); });
    return w;
}

}  // namespace

const fv::volScalarField* XiSolver::nut14() const {
    return turbulence_ ? turbulence_->findField("nut") : nullptr;
}

fv::volScalarField XiSolver::xiEq14() const {
    // XiEqModel::XiEq(): constant XiEq, or Gulder 1 + XiEqCoeff
    // sqrt(up/max(Su, SuMin)) Reta, up = sqrt(2/3 k), tauEta = sqrt(|mu_u/(rho_u
    // eps)|), Reta = up/sqrt(eps tauEta); cells and boundary faces.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField XiEq = calcField14(ctx, "XiEq");
    if (xiEqModel14_ != 1) {
        linalg::fill(XiEq.internal().span(), XiEq14_);
        linalg::fill(XiEq.boundary().span(), XiEq14_);
        return XiEq;
    }
    const fv::volScalarField& kF = *turbulence_->findField("k");
    // momentumTransport.epsilon(): the kEpsilon family's field or
    // kOmegaSST's betaStar k omega.
    const fv::volScalarField eF = turbulenceEpsilon13();
    const thermo::FluidThermo& u = *uThermo14_;
    const scalar coeff = XiEqCoeff14_, suMin = SuMin14_;
    for (const bool cells : {true, false}) {
        const label N = cells ? ctx.nCells() : ctx.nBoundaryFaces();
        const scalar* kk = cells ? kF.internal().data() : kF.boundary().data();
        const scalar* ee = cells ? eF.internal().data() : eF.boundary().data();
        const scalar* mu = cells ? u.mu().internal().data() : u.mu().boundary().data();
        const scalar* rr = cells ? u.rhoField()->internal().data() : u.rhoField()->boundary().data();
        const scalar* su = cells ? Su_->internal().data() : Su_->boundary().data();
        scalar* o = cells ? XiEq.internal().data() : XiEq.boundary().data();
        parallel_for(
            N, VELA_LAMBDA(label i) {
                const scalar eps = maxS(ee[i], kSmall14);
                const scalar tauEta = std::sqrt(std::abs(mu[i] / (rr[i] * eps)));
                const scalar up = std::sqrt((scalar(2) / scalar(3)) * kk[i]);
                const scalar Reta = up / std::sqrt(eps * tauEta);
                o[i] = 1 + (coeff * std::sqrt(up / maxS(su[i], suMin))) * Reta;
            });
    }
    return XiEq;
}

void XiSolver::correctXi14() {
    // equilibrium: Xi == 1 + profile (XiEq - 1), on cells and boundary faces
    // from b; profile uniform 1, linear 1 + 2 s (0.5 - b), cubic 1 + s (2 (0.5 - b))^3.
    if (xiModel14_ != 1) return;
    // (the Gulder XiEq needs the turbulence, not built yet when the solver
    // is: Xi keeps its start value until the first burn, where OpenFOAM
    // corrects it before any use)
    if (xiEqModel14_ == 1 && !(turbulence_ && Su_ && SuMin14_ >= 0)) return;
    const fv::volScalarField XiEq = xiEq14();
    const int prof = xiProfile14_;
    const scalar s = xiShape14_;
    for (const bool cells : {true, false}) {
        const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
        const scalar* bp = cells ? b14_->internal().data() : b14_->boundary().data();
        const scalar* xe = cells ? XiEq.internal().data() : XiEq.boundary().data();
        scalar* x = cells ? Xi_->internal().data() : Xi_->boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar h = scalar(0.5) - bp[i];
                const scalar pr = prof == 0 ? scalar(1)
                                  : prof == 1 ? 1 + (2 * s) * h
                                              : 1 + s * ((2 * h) * (2 * h) * (2 * h));
                x[i] = 1 + pr * (xe[i] - 1);
            });
    }
    Xi_->updateGhosts();
}

void XiSolver::correctAlphat14() {
    // unityLewisEddyDiffusivity::predict(): alphat = rho_gas nut/Prt, then
    // the boundary conditions (zeroGradient patches take the cell values).
    const fv::volScalarField* nut = nut14();
    if (!nut || !alphatU14_) return;
    for (const bool u : {true, false}) {
        fv::volScalarField& at = u ? *alphatU14_ : *alphatB14_;
        const thermo::FluidThermo& g = u ? *uThermo14_ : *bThermo14_;
        const scalar rPrt = 1 / (u ? PrtU14_ : PrtB14_);
        const std::vector<scalar>& wallPrt = u ? wallPrtU14_ : wallPrtB14_;
        Array<scalar> vc(ctx_->nCells()), vb(ctx_->nBoundaryFaces());
        for (const bool cells : {true, false}) {
            const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
            const scalar* r = cells ? g.rhoField()->internal().data() : g.rhoField()->boundary().data();
            const scalar* nt = cells ? nut->internal().data() : nut->boundary().data();
            scalar* o = cells ? vc.data() : vb.data();
            parallel_for(n, VELA_LAMBDA(label i) { o[i] = (r[i] * nt[i]) * rPrt; });
        }
        {
            // alphatWallFunction patches: rho_w nut_w/Prt of the condition.
            bool anyWall = false;
            for (const scalar w : wallPrt) anyWall = anyWall || w > 0;
            if (anyWall) {
                std::vector<scalar> h = vb.toHost();
                const std::vector<scalar> r = g.rhoField()->boundary().toHost(), nt = nut->boundary().toHost();
                for (label pi = 0; pi < at.nPatches(); ++pi) {
                    const scalar prt = wallPrt[static_cast<std::size_t>(pi)];
                    if (prt <= 0) continue;
                    const fv::PatchField<scalar>& pf = at.patchField(pi);
                    for (label k = 0; k < pf.size(); ++k) {
                        const std::size_t i = static_cast<std::size_t>(pf.boundaryStart() + k);
                        h[i] = (r[i] * nt[i]) / prt;
                    }
                }
                vb.assign(h);
            }
        }
        // Vela's calculated condition re-evaluates to its stored value, so
        // the conditions first, then the assigned values on calculated patches.
        linalg::copy(at.internal().span(), vc.cspan());
        at.correctBoundaryConditions();
        for (label pi = 0; pi < at.nPatches(); ++pi) {
            const fv::PatchField<scalar>& pf = at.patchField(pi);
            if (pf.type() != "calculated" || pf.size() == 0) continue;
            pf.assign(vb.data(), at.boundary().data());
        }
        at.updateGhosts();
    }
}

void XiSolver::correctSu14() {
    // unstrained: Su == Su0 on cells and boundary faces; Gulder Su0 =
    // W Phi^eta exp(-xi (Phi - 1.075)^2) (Tu/300)^alpha (p/1.013e5)^beta.
    // Phi: uHomogeneous's constant, uInhomogeneous's mixture Phi =
    // stoic ft/max(1 - ft, small) of each cell and face, ft = fu (+
    // egr/(stoic + 1) with EGR).
    if (suModel14_ != 1 && suModel14_ != 2) return;
    const thermo::FluidThermo& ut = *uThermo14_;
    const bool inhomogeneous = ut.nSpecies() > 0;
    const scalar stoic = inhomogeneous ? ut.settings().stoicRatio : scalar(0), Phi0 = Phi14_;
    const fv::volScalarField& Tu = ut.T();
    const fv::volScalarField& p = *p_;
    // RaviPetersen tables.
    const scalar* rp = rpP_.data();
    const scalar* eq = rpEqR_.data();
    const scalar* A = rpA_.data();
    const scalar* B = rpB_.data();
    const label* ao = rpAOff_.data();
    const label* al = rpALen_.data();
    const label* bo = rpBOff_.data();
    const label* bl = rpBLen_.data();
    const label np = rpP_.size(), neq = rpEqR_.size();
    const scalar TRef = rpTRef_;
    const bool ravi = suModel14_ == 2;
    const scalar W = gW14_, eta = gEta14_, xi = gXi14_, ga = gAlpha14_, be = gBeta14_, gf = gF14_;
    for (const bool cells : {true, false}) {
        const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
        const scalar* pp = cells ? p.internal().data() : p.boundary().data();
        const scalar* tp = cells ? Tu.internal().data() : Tu.boundary().data();
        const scalar* fu = inhomogeneous ? (cells ? ut.Y(0).internal().data() : ut.Y(0).boundary().data()) : nullptr;
        const scalar* egr =
            ut.nSpecies() > 1 ? (cells ? ut.Y(1).internal().data() : ut.Y(1).boundary().data()) : nullptr;
        scalar* o = cells ? Su_->internal().data() : Su_->boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar ft = fu ? (egr ? fu[i] + egr[i] / (stoic + 1) : fu[i]) : scalar(0);
                const scalar Phi = fu ? (stoic * ft) / maxS(scalar(1) - ft, kSmall14) : Phi0;
                if (ravi) {
                    o[i] = detail::raviPetersenSu(rp, np, eq, neq, A, ao, al, B, bo, bl, TRef, Phi, pp[i], tp[i]);
                    return;
                }
                const scalar suRef =
                    Phi > kSmall14
                        ? W * std::pow(Phi, eta) * std::exp(-xi * ((Phi - scalar(1.075)) * (Phi - scalar(1.075))))
                        : scalar(0);
                // (with an egr specie: the dilution factor max(1 - f egr, 0))
                const scalar dil = egr ? maxS(scalar(1) - gf * egr[i], scalar(0)) : scalar(1);
                o[i] = ((suRef * std::pow(tp[i] / scalar(300), ga)) * std::pow(pp[i] / scalar(1.013e5), be)) * dil;
            });
    }
    Su_->updateGhosts();
}

void XiSolver::solveXi14(const fv::volVectorField& n, const fv::surfaceScalarField& phiSt, const fv::volScalarField& Db,
                         bool finalIter) {
    // XiModels::transport::correct() (OpenFOAM 14).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    fv::volScalarField& Xi = *Xi_;
    const fv::volScalarField& kF = *turbulence_->findField("k");
    // momentumTransport.epsilon(): the kEpsilon family's field or
    // kOmegaSST's betaStar k omega.
    const fv::volScalarField eF = turbulenceEpsilon13();
    const thermo::FluidThermo& u = *uThermo14_;
    // XiEqEta: Gulder 1 + XiEqCoeff sqrt(up/max(Su, SuMin)) Reta, up =
    // sqrt(2/3 k), tauEta = sqrt(|mu_u/(rho_u eps)|), Reta = up/sqrt(eps tauEta).
    fv::volScalarField XiEqEta = calcField14(ctx, "XiEq");
    Array<scalar> GEta(nc);
    {
        const int eqm = xiEqModel14_;
        const scalar coeff = XiEqCoeff14_, suMin = SuMin14_, xeq = XiEq14_, geta = Geta14_;
        for (const bool cells : {true, false}) {
            const label N = cells ? nc : nb;
            const scalar* kk = cells ? kF.internal().data() : kF.boundary().data();
            const scalar* ee = cells ? eF.internal().data() : eF.boundary().data();
            const scalar* mu = cells ? u.mu().internal().data() : u.mu().boundary().data();
            const scalar* rr = cells ? u.rhoField()->internal().data() : u.rhoField()->boundary().data();
            const scalar* su = cells ? Su_->internal().data() : Su_->boundary().data();
            scalar* o = cells ? XiEqEta.internal().data() : XiEqEta.boundary().data();
            scalar* g = cells ? GEta.data() : nullptr;
            parallel_for(
                N, VELA_LAMBDA(label i) {
                    const scalar eps = maxS(ee[i], kSmall14);
                    const scalar tauEta = std::sqrt(std::abs(mu[i] / (rr[i] * eps)));
                    if (eqm == 1) {
                        const scalar up = std::sqrt((scalar(2) / scalar(3)) * kk[i]);
                        const scalar Reta = up / std::sqrt(eps * tauEta);
                        o[i] = 1 + (coeff * std::sqrt(up / maxS(su[i], suMin))) * Reta;
                    } else {
                        o[i] = xeq;
                    }
                    // KTS: Geta/sqrt(|mu_u/(rho_u eps)|).
                    if (g) g[i] = geta / std::sqrt(std::abs(mu[i] / (rr[i] * eps)));
                });
        }
    }
    // R = GEta XiEqEta/(XiEqEta - 0.999), XiEqStar = R/(R - GEta), XiEq = 1 +
    // profile (XiEqStar - 1), G = R (XiEq - 1)/XiEq.
    Array<scalar> rhoR(nc), rhoRG(nc);
    {
        const int prof = xiProfile14_;
        const scalar sh = xiShape14_;
        const scalar* xe = XiEqEta.internal().data();
        const scalar* ge = GEta.data();
        const scalar* bc = b14_->internal().data();
        const scalar* r = rho_->internal().data();
        scalar* o1 = rhoR.data();
        scalar* o2 = rhoRG.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar R = (ge[c] * xe[c]) / (xe[c] - scalar(0.999));
                const scalar XiEqStar = R / (R - ge[c]);
                const scalar h = scalar(0.5) - bc[c];
                const scalar pr = prof == 0   ? scalar(1)
                                  : prof == 1 ? 1 + (2 * sh) * h
                                              : 1 + sh * ((2 * h) * (2 * h) * (2 * h));
                const scalar XiEq = 1 + pr * (XiEqStar - 1);
                const scalar G = (R * (XiEq - 1)) / XiEq;
                o1[c] = r[c] * R;
                o2[c] = r[c] * (R - G);
            });
    }
    // fvm::ddt(rho, Xi) + fvm::div(phi + phiXi, Xi) - fvm::Sp(fvc::div(phiXi), Xi)
    // - fvc::laplacian(Db, Xi) == rho R - fvm::Sp(rho (R - G), Xi); phiXi = phiSt.
    fv::surfaceScalarField F(ctx, "phi+phiXi", scalar(0));
    {
        const scalar* p = phi_->values().data();
        const scalar* st = phiSt.values().data();
        scalar* o = F.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = p[f] + st[f]; });
    }
    const fv::GradScheme gradXi = schemes_.grad("grad(Xi)");
    fv::fvScalarMatrix E = fv::fvm::div(F, Xi, schemes_.div("div(phiXi,Xi)"), gradXi);
    Xi0_14_.ensure0(Xi.internal(), Xi.boundary());
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, E, rDeltaT, nullptr, nullptr, rho_->internal().data(), rho0_.c0.data(), Xi0_14_.c0.data());
    {
        const fv::volScalarField dv = fv::fvc::div(phiSt);
        scalar* d = E.ldu().diag().data();
        const scalar* pd = dv.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { d[c] -= v.m.V[c] * pd[c]; });
    }
    {
        const fv::volScalarField lap = fv::fvc::laplacian(Db, Xi, schemes_.laplacian("laplacian(Db,Xi)"), gradXi);
        E.addSource(lap.internal(), 1);
    }
    E.addSource(rhoR, 1);
    E.addSp(rhoRG);
    if (strainReduction14_) {
        // rhoSigma = rho max((n & n) tr(grad U) - (n & grad U & n), 0):
        // += fvm::Sp(rhoSigma, Xi) - rhoSigma.
        const fv::volTensorField gU = fv::fvc::grad(*U_, schemes_.grad("grad(U)"));
        Array<scalar> rs(nc);
        const Tensor* g = gU.internal().data();
        const Vec3* pn = n.internal().data();
        const scalar* r = rho_->internal().data();
        scalar* o = rs.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const Vec3 nn = pn[c];
                const Tensor& G = g[c];
                const scalar tr = (G.xx + G.yy) + G.zz;
                const Vec3 nG{(nn.x * G.xx + nn.y * G.yx) + nn.z * G.zx, (nn.x * G.xy + nn.y * G.yy) + nn.z * G.zy,
                              (nn.x * G.xz + nn.y * G.yz) + nn.z * G.zz};
                o[c] = r[c] * maxS(dot(nn, nn) * tr - dot(nG, nn), scalar(0));
            });
        E.addSp(rs);
        E.addSource(rs, 1);
    }
    const double a = fv::relaxFactor(case_.fvSolution(), "equations", "Xi", finalIter);
    if (a > 0) E.relax(static_cast<scalar>(a));
    fvOptions_->constrain(E);
    logSolve(E.solve(linearSolver(finalIter ? "XiFinal" : "Xi")));
    fvOptions_->correct(Xi);
    // Xi.max(1) (every value), then Xi = min(Xi, 2 XiEqEta) (an assignment).
    {
        scalar* xc = Xi.internal().data();
        scalar* xb = Xi.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { xc[c] = maxS(xc[c], scalar(1)); });
        parallel_for(nb, VELA_LAMBDA(label i) { xb[i] = maxS(xb[i], scalar(1)); });
        Array<scalar> vc(nc), vb(nb);
        const scalar* ec = XiEqEta.internal().data();
        const scalar* eb = XiEqEta.boundary().data();
        scalar* oc = vc.data();
        scalar* ob = vb.data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = minS(xc[c], 2 * ec[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = minS(xb[i], 2 * eb[i]); });
        assignField14(Xi, vc, vb);
    }
}

bool XiSolver::igniting14(const Ign14& g, double duration) const {
    // bXiTimedIgnition::igniting(duration): rel = fmod(t - start, period).
    if (g.always) return false;
    const double t = time_->value(), dt = time_->deltaT(), r = std::fmod(t - g.start, g.period);
    return r > -0.5 * dt && r < std::max(duration, 0.5 * dt);
}

bool XiSolver::ignited14() const { return ignited14At(time_->value()); }

bool XiSolver::ignited14At(double t) const {
    const double dt = time_->deltaT();
    for (const Ign14& g : ign14_) {
        if (g.always) return true;
        const double r = std::fmod(t - g.start, g.period);
        if (r > -0.5 * dt && r < g.combustionDuration + 0.5 * dt) return true;
    }
    return false;
}

void XiSolver::checkReset14() {
    const double t = time_->value(), dt = time_->deltaT();
    bool reset = false;
    for (Ign14& g : ign14_) {
        if (g.always) continue;
        const double r = std::fmod(t - g.start, g.period);
        if (!g.resetDone && r > g.combustionDuration + 0.5 * dt) {
            g.resetDone = true;
            reset = true;
        }
        if (r > -0.5 * dt && r < std::max(g.duration, 0.5 * dt)) g.resetDone = false;
    }
    if (reset) reset14();
}

void XiSolver::reset14() {
    // XiFluid::reset(): ubRhoThermo::reset() then b's boundary conditions,
    // c = 1 - b and Xi = 1 on every time level.
    thermo::FluidThermo& u = *uThermo14_;
    thermo::FluidThermo& bt = *bThermo14_;
    if (u.nSpecies() < 2 || bt.nSpecies() < 1)
        io::refuse("fvModels",
                   "OpenFOAM 14 XiFluid: the reset after combustionDuration needs the uInhomogeneousEGR unburnt gas "
                   "and the bInhomogeneous burnt gas (OpenFOAM stops here too)");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar stoic = u.settings().stoicRatio;
    fv::volScalarField& b = *b14_;
    // uInhomogeneousEGRbInhomogeneous::reset on one level: the burnt gas's
    // fuel fub = max(ft - (1 - ft)/stoic, 0) and oxidant oxb = 1 - ft -
    // (ft - fub) stoic go back to the unburnt gas: fu = b fu + c fub, egr =
    // b egr + c (1 - fub - oxb).
    const auto mixLevel = [stoic](label n, const scalar* bb, const scalar* ft, scalar* fu, scalar* egr) {
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar c = 1 - bb[i];
                const scalar fub = maxS(ft[i] - (1 - ft[i]) / stoic, scalar(0));
                const scalar oxb = (1 - ft[i]) - (ft[i] - fub) * stoic;
                fu[i] = bb[i] * fu[i] + c * fub;
                egr[i] = bb[i] * egr[i] + c * ((1 - fub) - oxb);
            });
    };
    // URhoFluidMulticomponentThermo::reset: h.u = b h.u + c h.b.
    const auto hLevel = [](label n, const scalar* bb, const scalar* hb, scalar* hu) {
        parallel_for(n, VELA_LAMBDA(label i) { hu[i] = bb[i] * hu[i] + (1 - bb[i]) * hb[i]; });
    };
    if (b0_14_.has0 && Yu0_14_.has0 && Yegr0_14_.has0) {
        Yb0_14_.ensure0(bt.Y(0).internal(), bt.Y(0).boundary());
        mixLevel(nc, b0_14_.c0.data(), Yb0_14_.c0.data(), Yu0_14_.c0.data(), Yegr0_14_.c0.data());
        mixLevel(nb, b0_14_.b0.data(), Yb0_14_.b0.data(), Yu0_14_.b0.data(), Yegr0_14_.b0.data());
    }
    {
        Array<scalar> fc = u.Y(0).internal().clone(), fb = u.Y(0).boundary().clone();
        Array<scalar> ec = u.Y(1).internal().clone(), eb = u.Y(1).boundary().clone();
        mixLevel(nc, b.internal().data(), bt.Y(0).internal().data(), fc.data(), ec.data());
        mixLevel(nb, b.boundary().data(), bt.Y(0).boundary().data(), fb.data(), eb.data());
        assignField14(u.Y(0), fc, fb);
        assignField14(u.Y(1), ec, eb);
    }
    if (hu0_14_.has0 && b0_14_.has0) {
        hb0_14_.ensure0(bt.he().internal(), bt.he().boundary());
        hLevel(nc, b0_14_.c0.data(), hb0_14_.c0.data(), hu0_14_.c0.data());
        hLevel(nb, b0_14_.b0.data(), hb0_14_.b0.data(), hu0_14_.b0.data());
    }
    {
        Array<scalar> hc = u.he().internal().clone(), hb = u.he().boundary().clone();
        hLevel(nc, b.internal().data(), bt.he().internal().data(), hc.data());
        hLevel(nb, b.boundary().data(), bt.he().boundary().data(), hb.data());
        assignField14(u.he(), hc, hb);
    }
    u.correct();
    const auto ones = [](fv::volScalarField& f, TimeLevels<scalar>* f0) {
        Array<scalar> c(f.internal().size()), bb(f.boundary().size());
        linalg::fill(c.span(), scalar(1));
        linalg::fill(bb.span(), scalar(1));
        assignField14(f, c, bb);
        if (f0 && f0->has0) {
            linalg::fill(f0->c0.span(), scalar(1));
            linalg::fill(f0->b0.span(), scalar(1));
        }
    };
    ones(b, &b0_14_);
    b.correctBoundaryConditions();
    ones(*Xi_, xiModel14_ == 2 ? &Xi0_14_ : nullptr);
    ignited14_ = false;
}

void XiSolver::addIgnition14(const fv::volScalarField& mgb, Array<scalar>& srcDiag) {
    // fvModels().source(rho, b): eqn.diag() -= V x per model (a sink x b).
    // The zones are cell lists: host values, then one device update.
    bool any = false;
    for (const Ign14& g : ign14_) any = any || igniting14(g, g.duration);
    for (const KernelCorr14& kc : kernel14_) any = any || igniting14(ign14_[kc.ignition], kc.duration);
    if (!any) return;
    const MeshGeometry& geo = ctx_->mesh().hostGeometry();
    const std::vector<scalar> bh = b14_->internal().toHost();
    const std::vector<scalar> ruh = uThermo14_->rhoField()->internal().toHost();
    const auto apply = [&](const std::vector<label>& cells, const std::vector<scalar>& inc) {
        Array<label> cl;
        cl.assign(cells);
        Array<scalar> ad;
        ad.assign(inc);
        const label* pc = cl.data();
        const scalar* pa = ad.data();
        scalar* D = srcDiag.data();
        const label n = static_cast<label>(cells.size());
        parallel_for(
            1, VELA_LAMBDA(label) {
                for (label i = 0; i < n; ++i) D[pc[i]] -= pa[i];
            });
    };
    for (const Ign14& g : ign14_) {
        if (g.always || g.cells.empty() || !igniting14(g, g.duration)) continue;
        // constantbXiIgnition: rhou strength/(duration (b + 0.001)).
        std::vector<scalar> inc(g.cells.size());
        for (std::size_t i = 0; i < g.cells.size(); ++i) {
            const label c = g.cells[i];
            inc[i] =
                geo.cellVolumes[c] * ruh[c] * g.strength / (static_cast<scalar>(g.duration) * (bh[c] + scalar(0.001)));
        }
        apply(g.cells, inc);
    }
    if (kernel14_.empty()) return;
    const std::vector<scalar> rbh = bThermo14_->rhoField()->internal().toHost();
    const std::vector<scalar> mgh = mgb.internal().toHost();
    const std::vector<scalar> suh = Su_->internal().toHost();
    const std::vector<scalar> xih = Xi_->internal().toHost();
    for (const KernelCorr14& kc : kernel14_) {
        if (!igniting14(ign14_[kc.ignition], kc.duration)) continue;
        // bXiKernelCorr: when the zone's minimum b is in (bMin, 1 - bMin),
        // the sink rhou Su Xi max(Ak f(b)/Vkd - mgb/max(b, bMin), 0), f(b) =
        // (R - (R - 1) b)(1 - b), R = rhou/rhob, Ak the kernel area of
        // Vk = sum((1 - b) V), Vkd = sum(f(b) b V).
        const std::size_t n = kc.cells.size();
        std::vector<scalar> f(n);
        scalar vk = 0, vkd = 0, bMinZ = std::numeric_limits<scalar>::max();
        for (std::size_t i = 0; i < n; ++i) {
            const label c = kc.cells[i];
            const scalar bb = bh[c], R = ruh[c] / rbh[c];
            f[i] = (R - (R - 1) * bb) * (1 - bb);
            bMinZ = std::min(bMinZ, bb);
            vk += (1 - bb) * geo.cellVolumes[c];
            vkd += f[i] * bb * geo.cellVolumes[c];
        }
        scalar sums[2] = {vk, vkd};
        parallel::sum(sums, 2);
        bMinZ = parallel::min(bMinZ);
        if (!(bMinZ < 1 - kc.bMin && bMinZ > kc.bMin)) continue;
        const scalar pi = scalar(3.14159265358979323846);
        scalar Ak = 0;
        if (kc.shape == 0) {
            const scalar rk = std::sqrt(sums[0] / (kc.fraction * pi * kc.thickness));
            Ak = kc.fraction * 2 * pi * rk * kc.thickness;
        } else if (kc.shape == 1) {
            const scalar rk = std::pow((scalar(3) / scalar(4)) * sums[0] / (kc.fraction * pi), scalar(1) / scalar(3));
            Ak = kc.fraction * 4 * pi * (rk * rk);
        } else {
            Ak = 2 * kc.area;
        }
        std::vector<scalar> inc(n);
        for (std::size_t i = 0; i < n; ++i) {
            const label c = kc.cells[i];
            const scalar x = std::max(Ak * f[i] / sums[1] - mgh[c] / std::max(bh[c], kc.bMin), scalar(0));
            inc[i] = geo.cellVolumes[c] * ruh[c] * suh[c] * xih[c] * x;
        }
        apply(kc.cells, inc);
    }
}

void XiSolver::readFoundation14() {
    // The gases' reaction models (constant/reactionProperties.u|b): none
    // only.
    for (const char* g : {"u", "b"}) {
        const std::string f = case_.constantDir() + "/reactionProperties." + g;
        if (!io::fileExists(f)) continue;
        const io::Dictionary d = io::readDictionary(f, case_.parseOptions());
        const std::string m = d.getOrDefault<std::string>("reactionModel", "none");
        if (m != "none")
            io::refuse("reactionProperties", f + ": OpenFOAM 14 XiFluid: reaction model " + m +
                                                 " within the gas is not supported yet (none)");
    }
    const fv::FvContext& ctx = *ctx_;
    if (parallel::active())
        io::refuse("decomposeParDict", "OpenFOAM 14 XiFluid: decomposed runs are not supported yet");
    if (engine_) io::refuse("dynamicMesh", "OpenFOAM 14 XiFluid with the engine mesh classes is not supported yet");
    if (refinement_)
        io::refuse("dynamicMesh", "OpenFOAM 14 XiFluid on a mesh that changes topology is not supported yet");
    if (nut14()) {
        const std::string mt = case_.constantDir() + "/momentumTransport";
        const io::Dictionary md = io::readDictionary(mt, case_.parseOptions());
        if (!md.isDict("RAS"))
            io::refuse("momentumTransport", "OpenFOAM 14 XiFluid: only laminar flow and RAS are supported yet");
        // Each gas's thermophysical transport: unityLewisEddyDiffusivity (the
        // RAS default), alphat.u and alphat.b read from the start time.
        for (const bool u : {true, false}) {
            const std::string ph = u ? "u" : "b";
            const std::string tf = case_.constantDir() + "/thermophysicalTransport." + ph;
            scalar prt = 1;
            if (io::fileExists(tf)) {
                const io::Dictionary td = io::readDictionary(tf, case_.parseOptions());
                if (td.found("RAS")) {
                    const io::Dictionary& r = td.subDict("RAS");
                    const std::string m = r.getOrDefault<std::string>("model", "unityLewisEddyDiffusivity");
                    if (m != "unityLewisEddyDiffusivity")
                        io::refuse("thermophysicalTransport", "OpenFOAM 14 XiFluid: " + tf + ": RAS model " + m +
                                                                  " is not supported yet (unityLewisEddyDiffusivity)");
                    const io::Dictionary& rc = r.isDict(m) ? r.subDict(m) : r;
                    prt = static_cast<scalar>(rc.getOrDefault<double>("Prt", 1.0));
                }
            }
            io::FieldData data = case_.readField("alphat." + ph, startTimeName_);
            // compressible::alphatWallFunction: alphat = rho_gas nut/Prt on
            // the patch (Prt of the condition, default 0.85), set with the
            // cells in correctAlphat14 (the field is built with calculated
            // patches there; the file keeps its own).
            std::vector<scalar>& wallPrt = u ? wallPrtU14_ : wallPrtB14_;
            wallPrt.assign(data.patches.size(), scalar(0));
            io::FieldData built = data;
            for (std::size_t i = 0; i < data.patches.size(); ++i) {
                const std::string& t = data.patches[i].type;
                if (t == "compressible::alphatWallFunction") {
                    wallPrt[i] = static_cast<scalar>(data.patches[i].dict.getOrDefault<double>("Prt", 0.85));
                    built.patches[i].type = "calculated";
                    built.patches[i].dict.setText("type", "calculated");
                } else if (t.find("alphat") != std::string::npos) {
                    io::refuse("bc", "alphat." + ph + " patch " + ctx.patches()[static_cast<label>(i)].name + ": " + t +
                                         " is not supported for OpenFOAM 14 XiFluid yet");
                }
            }
            auto f = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, built));
            ctx_->registry().add(*f);
            (u ? alphatU14Data_ : alphatB14Data_) = std::move(data);
            (u ? alphatU14_ : alphatB14_) = std::move(f);
            (u ? PrtU14_ : PrtB14_) = prt;
        }
    }
    for (const std::string term : {"ddt(rho,U)", "ddt(rho,K)", "ddt(rho,b)", "ddt(b,rho,h.u)", "ddt(c,rho,h.b)"}) {
        const DdtCoeffs k = ddtCoeffs(term);
        if (k.backward || crankNicolson(term))
            io::refuse("ddtSchemes", "OpenFOAM 14 XiFluid: only the Euler ddt scheme is supported yet");
    }
    const std::string file = case_.constantDir() + "/combustionProperties";
    combustionDict_ = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& cp = combustionDict_;
    {
        const io::Dictionary& sd = cp.subDict("laminarFlameSpeed");
        const std::string model = sd.get<std::string>("model");
        if (model != "unstrained")
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: laminarFlameSpeed model " + model +
                                                   " is not supported yet (unstrained)");
        const io::Dictionary& u = sd.subDict("unstrainedLaminarFlameSpeed");
        const std::string m = u.get<std::string>("model");
        if (m == "constant") {
            SuConst_ = uniformValue14(u, "Su");
        } else if (m == "Gulder") {
            // laminarFlameSpeed::New: the coefficients in the fuel's
            // sub-dictionary (of the model's optional type dictionary).
            suModel14_ = 1;
            const io::Dictionary& md = u.isDict("Gulder") ? u.subDict("Gulder") : u;
            const std::string fuel = u.getOrDefault<std::string>("fuel", "unknown");
            const io::Dictionary& c = md.isDict(fuel) ? md.subDict(fuel) : md;
            gW14_ = static_cast<scalar>(c.get<double>("W"));
            gEta14_ = static_cast<scalar>(c.get<double>("eta"));
            gXi14_ = static_cast<scalar>(c.get<double>("xi"));
            gF14_ = static_cast<scalar>(c.get<double>("f"));
            gAlpha14_ = static_cast<scalar>(c.get<double>("alpha"));
            gBeta14_ = static_cast<scalar>(c.get<double>("beta"));
            // uHomogeneous: the equivalence ratio of physicalProperties.u.
            const io::Dictionary pu =
                io::readDictionary(case_.constantDir() + "/physicalProperties.u", case_.parseOptions());
            if (uThermo14_->nSpecies() == 0) Phi14_ = static_cast<scalar>(pu.get<double>("Phi"));
        } else if (m == "RaviPetersen") {
            // OpenFOAM 14 names the equivalence-ratio points PhiPoints.
            suModel14_ = 2;
            // (OpenFOAM 14 stops: "The RaviPetersen model does not support EGR")
            if (uThermo14_->nSpecies() > 1)
                io::refuse("RaviPetersen", "constant/combustionProperties: with an egr specie (OpenFOAM 14's "
                                           "RaviPetersen does not support EGR)");
            const io::Dictionary& md = u.isDict("RaviPetersen") ? u.subDict("RaviPetersen") : u;
            const std::string fuel = u.getOrDefault<std::string>("fuel", "unknown");
            readRaviPetersen(md.isDict(fuel) ? md.subDict(fuel) : md, "PhiPoints");
            const io::Dictionary pu =
                io::readDictionary(case_.constantDir() + "/physicalProperties.u", case_.parseOptions());
            if (uThermo14_->nSpecies() == 0) Phi14_ = static_cast<scalar>(pu.get<double>("Phi"));
        } else {
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: unstrained laminar flame speed model " + m +
                                                   " is not supported yet (constant, Gulder, RaviPetersen)");
        }
    }
    scalar xi = 1;
    {
        const io::Dictionary& fw = cp.subDict("flameWrinkling");
        const std::string model = fw.get<std::string>("model");
        const auto readEq = [&] {
            const io::Dictionary& eq = fw.subDict("eq");
            const std::string em = eq.get<std::string>("model");
            const io::Dictionary& ec = eq.isDict(em) ? eq.subDict(em) : eq;
            if (em == "constant") {
                xiEqModel14_ = 0;
                XiEq14_ = uniformValue14(ec, "XiEq");
            } else if (em == "Gulder") {
                xiEqModel14_ = 1;
                XiEqCoeff14_ = static_cast<scalar>(ec.getOrDefault<double>("XiEqCoeff", 0.62));
                SuMin14_ = -1;  // 0.01 Su.average() unless given
                if (ec.found("SuMin")) SuMin14_ = uniformValue14(ec, "SuMin");
            } else {
                io::refuse("combustionProperties",
                           "OpenFOAM 14 XiFluid: XiEq model " + em + " is not supported yet (constant, Gulder)");
            }
            const io::Dictionary& pr = fw.subDict("profile");
            const std::string pm = pr.get<std::string>("model");
            if (pm == "uniform")
                xiProfile14_ = 0;
            else if (pm == "linear")
                xiProfile14_ = 1;
            else if (pm == "cubic")
                xiProfile14_ = 2;
            else
                io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: XiProfile model " + pm +
                                                       " is not supported yet (uniform, linear, cubic)");
            const io::Dictionary& pc = pr.isDict(pm) ? pr.subDict(pm) : pr;
            xiShape14_ = static_cast<scalar>(pc.getOrDefault<double>("XiShapeCoeff", 1.0));
        };
        if (model == "uniformConstant") {
            xi = uniformValue14(fw, "Xi");
        } else if (model == "equilibrium") {
            // Xi = 1 + profile (XiEq - 1).
            xiModel14_ = 1;
            readEq();
        } else if (model == "transport") {
            xiModel14_ = 2;
            readEq();
            const io::Dictionary& tc = fw.isDict("transport") ? fw.subDict("transport") : fw;
            strainReduction14_ = tc.getOrDefault<bool>("strainReduction", true);
            if (tc.getOrDefault<bool>("curvatureReduction", false) ||
                tc.getOrDefault<bool>("differentialPropagation", false))
                io::refuse("combustionProperties",
                           "OpenFOAM 14 XiFluid: transport Xi with curvatureReduction or "
                           "differentialPropagation is not supported yet");
            const io::Dictionary& gd = fw.subDict("generationRate");
            const std::string gm = gd.get<std::string>("model");
            if (gm != "KTS")
                io::refuse("combustionProperties",
                           "OpenFOAM 14 XiFluid: XiG model " + gm + " is not supported yet (KTS)");
            const io::Dictionary& gc = gd.isDict(gm) ? gd.subDict(gm) : gd;
            Geta14_ = static_cast<scalar>(gc.getOrDefault<double>("Geta", 0.28));
        } else {
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: flameWrinkling model " + model +
                                                   " is not supported yet (uniformConstant, equilibrium, transport)");
        }
        if ((xiEqModel14_ == 1 || xiModel14_ == 2) &&
            (!turbulence_ || !turbulence_->findField("k") ||
             (!turbulence_->findField("epsilon") && !dynamic_cast<const models::KOmegaSST*>(turbulence_.get()))))
            io::refuse("momentumTransport",
                       "OpenFOAM 14 XiFluid: the Gulder and KTS models need a RAS model with "
                       "k and epsilon fields (or kOmegaSST) yet");
        bMin14_ = static_cast<scalar>(fw.getOrDefault<double>("bMin", 1e-3));
        mgbCoeff14_ = static_cast<scalar>(fw.getOrDefault<double>("mgbCoeff", 1e-3));
    }
    // Ignition: bXiIgnited, constantbXiIgnition (timed), and bXiKernelCorr.
    {
        const io::FoundationOptions fo = io::foundationFvOptions(case_.dir());
        const io::MeshExtras& ex = optionsHost_->extras;
        const auto zoneCells = [&](const io::Dictionary& d, const std::string& where) {
            const std::string z = d.get<std::string>("cellZone");
            std::vector<label> cells;
            if (z == "all") {
                for (label c = 0; c < ctx.nCells(); ++c) cells.push_back(c);
                return cells;
            }
            for (const io::Zone& cz : ex.cellZones)
                if (cz.name == z) return std::vector<label>(cz.labels.begin(), cz.labels.end());
            throw std::runtime_error(where + ": cellZone " + z + " not found");
        };
        const double k = time_->userTimeScale();
        for (const auto& [name, path] : fo.bXiIgnition) {
            const io::Dictionary fd = io::readDictionary(path, case_.parseOptions());
            const io::Dictionary& d = fd.subDict(name);
            const std::string type = d.get<std::string>("type");
            Ign14 g;
            g.name = name;
            if (type == "bXiIgnited") {
                g.always = true;
            } else if (type == "constantbXiIgnition") {
                const io::Dictionary& c = d.isDict(type + "Coeffs") ? d.subDict(type + "Coeffs") : d;
                g.cells = zoneCells(c, path + "/" + name);
                g.start = uniformValue14(c, "start") / k;
                g.duration = uniformValue14(c, "duration") / k;
                if (c.found("period")) g.period = uniformValue14(c, "period") / k;
                if (c.found("combustionDuration")) g.combustionDuration = uniformValue14(c, "combustionDuration") / k;
                {
                    // The constructor: reset_ = !ignited() at the start time.
                    const double t0 = time_->value(), dt0 = time_->deltaT();
                    const double r = std::fmod(t0 - g.start, g.period);
                    g.resetDone = !(r > -0.5 * dt0 && r < g.combustionDuration + 0.5 * dt0);
                }
                g.strength = uniformValue14(c, "strength");
            } else {
                io::refuse("fvModels", name + ": OpenFOAM 14 XiFluid ignition " + type +
                                           " is not supported yet (bXiIgnited, constantbXiIgnition)");
            }
            ign14_.push_back(std::move(g));
        }
        if (ign14_.empty())
            io::refuse("fvModels",
                       "OpenFOAM 14 XiFluid without a bXiIgnited or constantbXiIgnition model is not "
                       "supported yet");
        for (const auto& [name, phase] : fo.phaseViscousHeating) {
            if (phase == "u") viscousHeatingU14_ = true;
            if (phase == "b") viscousHeatingB14_ = true;
        }
        for (const auto& [name, path] : fo.bXiKernelCorr) {
            const io::Dictionary fd = io::readDictionary(path, case_.parseOptions());
            const io::Dictionary& d = fd.subDict(name);
            const io::Dictionary& c = d.isDict("bXiKernelCorrCoeffs") ? d.subDict("bXiKernelCorrCoeffs") : d;
            KernelCorr14 kc;
            kc.cells = zoneCells(c, path + "/" + name);
            const std::string ig = c.get<std::string>("ignition");
            bool found = false;
            for (std::size_t i = 0; i < ign14_.size(); ++i)
                if (ign14_[i].name == ig) {
                    kc.ignition = i;
                    found = true;
                }
            if (!found) throw std::runtime_error(path + "/" + name + ": ignition " + ig + " not found");
            kc.duration = uniformValue14(c, "duration") / k;
            kc.bMin = c.found("bMin") ? uniformValue14(c, "bMin") : bMin14_ / 2;
            const io::Dictionary& ks = c.subDict("kernelShape");
            const std::string st = ks.get<std::string>("type");
            const io::Dictionary& kd = ks.isDict(st) ? ks.subDict(st) : ks;
            if (st == "cylindrical") {
                kc.shape = 0;
                kc.thickness = kd.found("thickness") ? uniformValue14(kd, "thickness") : 0;
                kc.fraction = kd.found("cylinderFraction") ? uniformValue14(kd, "cylinderFraction") : 1;
            } else if (st == "spherical") {
                kc.shape = 1;
                kc.fraction = kd.found("sphereFraction") ? uniformValue14(kd, "sphereFraction") : 1;
            } else if (st == "planar") {
                kc.shape = 2;
                kc.area = uniformValue14(kd, "area");
            } else {
                io::refuse("fvModels", name + ": kernelShape " + st + " (cylindrical, spherical, planar)");
            }
            kernel14_.push_back(std::move(kc));
        }
    }
    // Su (the unstrained laminar flame speed) and Xi; the transport model
    // reads Xi (and its conditions) from the start time if present.
    Su_ = std::make_unique<fv::volScalarField>(ctx, "Su", SuConst_, "calculated");
    correctSu14();
    if (SuMin14_ < 0) {
        const scalar* sc = Su_->internal().data();
        scalar s = parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return sc[c]; });
        s = parallel::sum(s);
        const long long n = parallel::sum(static_cast<long long>(ctx.nCells()));
        SuMin14_ = static_cast<scalar>(0.01 * double(s) / double(n));
    }
    if (xiModel14_ == 2 && case_.hasField("Xi", startTimeName_)) {
        Xi14Data_ = case_.readField("Xi", startTimeName_);
        Xi_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Xi14Data_));
    } else {
        Xi_ = std::make_unique<fv::volScalarField>(ctx, "Xi", xi, "calculated");
    }
    if (xiModel14_ == 2) ctx_->registry().add(*Xi_);
    correctXi14();
    St_ = std::make_unique<fv::volScalarField>(calcField14(ctx, "St"));
    bSource14_ = std::make_unique<fv::volScalarField>(ctx, "bSource", scalar(0), "calculated");
    bXiQdot14_ = std::make_unique<fv::volScalarField>(ctx, "bXiQdot", scalar(0), "calculated");
    ctx_->registry().add(*bSource14_);
    ctx_->registry().setModelSource("bSource", {1, -3, -1, 0, 0, 0, 0});
    ctx_->registry().add(*bXiQdot14_);
    alphaPhiu14_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi.u", scalar(0));
    alphaPhib14_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi.b", scalar(0));
    linalg::copy(alphaPhiu14_->values().span(), phi_->values().cspan());
    linalg::copy(alphaPhib14_->values().span(), phi_->values().cspan());
    // The gases' thermos for phase fvConstraints (limitTemperature phase u).
    fvOptions_->setPhaseThermo([this](const std::string& n) -> const thermo::FluidThermo* {
        if (n == "u") return uThermo14_.get();
        if (n == "b") return bThermo14_.get();
        return nullptr;
    });
    // (the gases' inletOutlet conditions name them as their flux)
    ctx_->registry().add(*alphaPhiu14_);
    ctx_->registry().add(*alphaPhib14_);
    b0_14_.ensure0(b14_->internal(), b14_->boundary());
    updateAlphaUb14();
    log_ << "\nOpenFOAM 14 XiFluid: unburnt and burnt gas thermos (ubRhoThermo)\n";
}

void XiSolver::updateAlphaUb14() {
    const label nc = ctx_->nCells();
    alphau14_ = Array<scalar>(nc);
    alphab14_ = Array<scalar>(nc);
    const scalar* r = thermo_->rhoField()->internal().data();
    const scalar* ru = uThermo14_->rhoField()->internal().data();
    const scalar* rb = bThermo14_->rhoField()->internal().data();
    const scalar* b = b14_->internal().data();
    scalar* au = alphau14_.data();
    scalar* ab = alphab14_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            au[c] = (r[c] * b[c]) / ru[c];
            ab[c] = (r[c] * (1 - b[c])) / rb[c];
        });
    // ubRhoThermo::correct() sets the boundary values too: the energy and
    // species equations see these until the next correct(), not the b of
    // the step's own b solve.
    const label nb = ctx_->nBoundaryFaces();
    alphau14B_ = Array<scalar>(nb);
    alphab14B_ = Array<scalar>(nb);
    const scalar* rB = thermo_->rhoField()->boundary().data();
    const scalar* ruB = uThermo14_->rhoField()->boundary().data();
    const scalar* rbB = bThermo14_->rhoField()->boundary().data();
    const scalar* bB = b14_->boundary().data();
    scalar* auB = alphau14B_.data();
    scalar* abB = alphab14B_.data();
    parallel_for(
        nb, VELA_LAMBDA(label i) {
            auB[i] = (rB[i] * bB[i]) / ruB[i];
            abB[i] = (rB[i] * (1 - bB[i])) / rbB[i];
        });
}

fv::volScalarField XiSolver::viscousHeating14(bool unburnt) const {
    // viscousHeating: eqn -= fvc::div(dotInterpolate(magSf devTau, U)) with
    // ubMomentumTransportModel::devTau() = interpolate(alpha rho_gas/rho)
    // times the mixture's linearViscousStress devTau, -interpolate(rho nuEff)
    // ((nf & interpolate(dev2(T(grad(U))))) + snGrad(U)); nuEff = nut + mu/rho
    // of the thermo (alpha the ubRhoThermo gas fraction of the last correct).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::volVectorField& U = *U_;
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const fv::volTensorField gU = fv::fvc::grad(U, gs);
    fv::volTensorField D(ctx, "dev2(T(grad(U)))", Tensor{}, "calculated");
    {
        const Tensor* gc = gU.internal().data();
        const Tensor* gb = gU.boundary().data();
        Tensor* oc = D.internal().data();
        Tensor* ob = D.boundary().data();
        auto dev2T = [] VELA_HD(const Tensor& g) {
            Tensor t = transpose(g);
            const scalar d = (scalar(2) / scalar(3)) * tr(t);
            t.xx -= d;
            t.yy -= d;
            t.zz -= d;
            return t;
        };
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = dev2T(gc[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = dev2T(gb[i]); });
        D.updateGhosts();
    }
    fv::volScalarField muEff = calcField14(ctx, "(rho*nuEff)");
    fv::volScalarField ratio = calcField14(ctx, "((alpha*rho)|rho)");
    {
        fv::volScalarField rhoThermo = calcField14(ctx, "thermo:rho");
        thermo_->rho(rhoThermo);
        const fv::volScalarField* nut = nut14();
        const thermo::FluidThermo& g = unburnt ? *uThermo14_ : *bThermo14_;
        for (const bool cells : {true, false}) {
            const label n = cells ? nc : nb;
            const auto pick = [&](const fv::volScalarField& f) {
                return cells ? f.internal().data() : f.boundary().data();
            };
            const scalar* r = pick(*rho_);
            const scalar* mu = pick(thermo_->mu());
            const scalar* rt = pick(rhoThermo);
            const scalar* nt = nut ? pick(*nut) : nullptr;
            const scalar* al = cells ? (unburnt ? alphau14_ : alphab14_).data() : (unburnt ? alphau14B_ : alphab14B_).data();
            const scalar* rg = pick(*g.rhoField());
            scalar* om = cells ? muEff.internal().data() : muEff.boundary().data();
            scalar* orr = cells ? ratio.internal().data() : ratio.boundary().data();
            parallel_for(
                n, VELA_LAMBDA(label i) {
                    om[i] = r[i] * (nt ? nt[i] + mu[i] / rt[i] : mu[i] / rt[i]);
                    orr[i] = (al[i] * rg[i]) / r[i];
                });
        }
        muEff.updateGhosts();
        ratio.updateGhosts();
    }
    const fv::surfaceScalarField muf = fv::fvc::interpolate(muEff);
    const fv::surfaceScalarField rf = fv::fvc::interpolate(ratio);
    const fv::SurfaceField<Tensor> Df = fv::fvc::interpolate(D);
    const fv::SurfaceField<Vec3> Uf = fv::fvc::interpolate(U);
    const fv::SurfaceField<Vec3> sn = fv::fvc::snGrad(U, schemes_.snGrad("snGrad(" + U.name() + ")"), gs);
    fv::surfaceScalarField F(ctx, "dotInterpolate((magSf*devTau),U)", scalar(0));
    {
        const fv::FvView v = ctx.view();
        const scalar* pm = muf.values().data();
        const scalar* pr = rf.values().data();
        const Tensor* pd = Df.values().data();
        const Vec3* pu = Uf.values().data();
        const Vec3* ps = sn.values().data();
        scalar* o = F.values().data();
        parallel_for(
            ctx.nFaces(), VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const scalar magSf = v.m.magSf[f];
                const Vec3 nf = v.m.Sf[f] / magSf;
                const Vec3 mix = -pm[f] * (dot(nf, pd[f]) + ps[f]);
                const Vec3 gas = pr[f] * mix;
                o[f] = dot(magSf * gas, pu[f]);
            });
    }
    return fv::fvc::div(F);
}

fv::fvScalarMatrix XiSolver::stabMatrix14(const Array<scalar>& stab, const fv::volScalarField& D, fv::volScalarField& f,
                                          const TimeLevels<scalar>& f0) {
    const fv::FvContext& ctx = *ctx_;
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    const Array<scalar> w = upwindWeights14(ctx, *phi_);
    fv::fvScalarMatrix S = fv::fvm::div(*phi_, f, w);
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, S, rDeltaT, nullptr, nullptr, rho_->internal().data(), rho0_.c0.data(), f0.c0.data());
    const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
    S -= fv::fvm::laplacian(Df, f, fv::parseLaplacianScheme("Gauss linear uncorrected"));
    scaleRows14(ctx, S, stab);
    return S;
}

void XiSolver::solveH14(bool unburnt, bool finalIter, const Array<scalar>& stab, const Array<scalar>& bSource) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    thermo::FluidThermo& gas = unburnt ? *uThermo14_ : *bThermo14_;
    fv::volScalarField& h = gas.he();
    const std::string hn = h.name();
    TimeLevels<scalar>& h0 = unburnt ? hu0_14_ : hb0_14_;
    h0.ensure0(h.internal(), h.boundary());
    const fv::surfaceScalarField& alphaPhi = unburnt ? *alphaPhiu14_ : *alphaPhib14_;
    // bc = b (unburnt) or c = 1 - b, cells and boundary; its old level.
    const fv::volScalarField& b = *b14_;
    Array<scalar> bcC(nc), bcB(nb), bc0(nc);
    {
        const scalar* pb = b.internal().data();
        const scalar* pbb = b.boundary().data();
        const scalar* p0 = b0_14_.c0.data();
        scalar* o = bcC.data();
        scalar* ob = bcB.data();
        scalar* o0 = bc0.data();
        const bool u = unburnt;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o[c] = u ? pb[c] : 1 - pb[c];
                o0[c] = u ? p0[c] : 1 - p0[c];
            });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = u ? pbb[i] : 1 - pbb[i]; });
    }
    if (!unburnt) {
        // A mesh swap clears every old level in OpenFOAM, and c (= 1 - b,
        // set in burn() before the burnt equations) gets its old level back
        // at its first use: the c of that outer iteration, kept for the step.
        if (cOldLazy14_) {
            cOld14_ = bcC.clone();
            cOldLazy14_ = false;
            cOldSet14_ = true;
        }
        if (cOldSet14_) linalg::copy(bc0.span(), cOld14_.cspan());
    }
    // D = rho (nut + nu) of the gas (laminar: no nut).
    fv::volScalarField D = calcField14(ctx, unburnt ? "Du" : "Db");
    {
        const scalar* r = rho_->internal().data();
        const scalar* rbnd = rho_->boundary().data();
        const scalar* mu = gas.mu().internal().data();
        const scalar* mub = gas.mu().boundary().data();
        const scalar* rg = gas.rhoField()->internal().data();
        const scalar* rgb = gas.rhoField()->boundary().data();
        scalar* o = D.internal().data();
        scalar* ob = D.boundary().data();
        const fv::volScalarField* nutF = nut14();
        const scalar* nt = nutF ? nutF->internal().data() : nullptr;
        const scalar* ntb = nutF ? nutF->boundary().data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = r[c] * ((nt ? nt[c] : scalar(0)) + mu[c] / rg[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rbnd[i] * ((ntb ? ntb[i] : scalar(0)) + mub[i] / rgb[i]); });
        D.updateGhosts();
    }
    // Diffusive transport: -laplacian(alpha_gas kappa/Cp, h), alpha_gas the
    // ubRhoThermo phase fraction rho b/rho_u (c/rho_b).
    fv::volScalarField G = calcField14(ctx, "(alpha*alphahe)");
    {
        const scalar* al = (unburnt ? alphau14_ : alphab14_).data();
        const scalar* ah = gas.alpha().internal().data();
        const scalar* ahb = gas.alpha().boundary().data();
        scalar* o = G.internal().data();
        scalar* ob = G.boundary().data();
        // alphaEff = kappa/Cp + alphat (RAS: the gas's alphat).
        const fv::volScalarField* atF = unburnt ? alphatU14_.get() : alphatB14_.get();
        const scalar* atc = atF ? atF->internal().data() : nullptr;
        const scalar* atb = atF ? atF->boundary().data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = al[c] * (ah[c] + (atc ? atc[c] : scalar(0))); });
        // The phase fraction's boundary values, rho b/rho_gas on the faces as
        // of the last thermo correct (like the cells).
        const scalar* alb = (unburnt ? alphau14B_ : alphab14B_).data();
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = alb[i] * (ahb[i] + (atb ? atb[i] : scalar(0))); });
        G.updateGhosts();
    }
    // The gas's species first (uSolve/bSolve), then its energy.
    for (label k = 0; k < gas.nSpecies(); ++k) solveY14(unburnt, k, finalIter, stab, bSource, bcC, bcB, bc0, D, G);
    // The energy's conditions update as its equation is built, after the
    // species (their new face values give the faces' energy).
    gas.updateEnergyBoundaries();
    const std::string hBase = unburnt ? "h.u" : "h.b";
    const std::string phiName = unburnt ? "alphaPhi.u" : "alphaPhi.b";
    const fv::DivScheme ds = schemes_.div("div(" + phiName + "," + hBase + ")");
    fv::fvScalarMatrix E = fv::fvm::div(alphaPhi, h, ds, schemes_.grad("grad(" + hBase + ")"));
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, E, rDeltaT, bcC.data(), bc0.data(), rho_->internal().data(), rho0_.c0.data(), h0.c0.data());
    E += stabMatrix14(stab, D, h, h0);
    // fvc::ddt(bc, rho, K) + fvc::div(alphaPhi, K) + (bc + stab) rho/rho_gas (-dpdt)
    {
        K0_.ensure0(K_->internal(), K_->boundary());
        const fv::DivScheme ks = schemes_.div("div(" + phiName + ",K)");
        const fv::volScalarField divK =
            fv::fvc::div(alphaPhi, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
        Array<scalar> a(nc);
        const scalar* bcp = bcC.data();
        const scalar* bc0p = bc0.data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.c0.data();
        const scalar* K = K_->internal().data();
        const scalar* K0 = K0_.c0.data();
        const scalar* vk = divK.internal().data();
        const scalar* st = stab.data();
        const scalar* rt = thermo_->rhoField()->internal().data();
        const scalar* rg = gas.rhoField()->internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        // isothermalFluid::pressureWork on a moving mesh: + the mesh-motion
        // work fvc::div(interpolate(rho) meshPhi, p/rho).
        const bool moving = meshMoving();
        const fv::volScalarField mw = moving ? meshPressureWork13() : calcField14(ctx, "meshWork");
        const scalar* pm = moving ? mw.internal().data() : nullptr;
        const FvMeshView mv = ctx.mesh().view();
        scalar* pa = a.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                // EulerDdtScheme::fvcDdt(alpha, rho, K): the old level by V0/V.
                const scalar old = pm ? (((bc0p[c] * r0[c]) * K0[c]) * mv.V0[c]) / mv.V[c] : (bc0p[c] * r0[c]) * K0[c];
                const scalar ddtK = rDeltaT * ((bcp[c] * r[c]) * K[c] - old);
                scalar w = dp ? -dp[c] : scalar(0);
                if (pm) w += pm[c];
                const scalar pw = ((bcp[c] + st[c]) * (rt[c] / rg[c])) * w;
                pa[c] = (ddtK + vk[c]) + pw;
            });
        E.addSource(a, -1);
    }
    if (unburnt ? viscousHeatingU14_ : viscousHeatingB14_) {
        // == fvModels().source(bc, rho, h): viscousHeating, eqn -= div(...).
        const fv::volScalarField vh = viscousHeating14(unburnt);
        E.addSource(vh.internal(), -1);
    }
    {
        const std::string ln = "laplacian((alpha." + std::string(unburnt ? "u" : "b") + "*alphahe)," + hBase + ")";
        E -= fv::fvm::laplacian(G, h, schemes_.laplacian(ln), schemes_.grad("grad(" + hBase + ")"));
    }
    if (unburnt) {
        // == fvm::Sp(bSource, h.u)
        Array<scalar> sp(nc);
        const scalar* s = bSource.data();
        scalar* o = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -s[c]; });
        E.addSp(sp);
    } else {
        // == -bSource (h.u + hf_u - hf_b), hf of each cell's mixture.
        Array<scalar> su(nc), hfuC, hfuB, hfbC, hfbB;
        hf14(*uThermo14_, hfuC, hfuB);
        hf14(*bThermo14_, hfbC, hfbB);
        const scalar* s = bSource.data();
        const scalar* hu = uThermo14_->he().internal().data();
        const scalar* hfu = hfuC.data();
        const scalar* hfb = hfbC.data();
        scalar* o = su.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -(s[c] * ((hu[c] + hfu[c]) - hfb[c])); });
        E.addSource(su, 1);
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
    if (rf > 0) E.relax(static_cast<scalar>(rf));
    fvOptions_->constrain(E);
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
    // fvConstraints: limitTemperature (phase u or b) clamps h.u/h.b.
    fvOptions_->correct(h);
}

void XiSolver::hf14(const thermo::FluidThermo& gas, Array<scalar>& cells, Array<scalar>& boundary) const {
    const thermo::FluidThermo::MixtureView mv = gas.mixtureView();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    cells = Array<scalar>(nc);
    boundary = Array<scalar>(nb);
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = formationEnthalpy14(mv.cell(c)); });
    parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = formationEnthalpy14(mv.face(i)); });
}

Array<scalar> XiSolver::promptFt14() const {
    const thermo::FluidThermo& u = *uThermo14_;
    Array<scalar> ft = u.Y(0).internal().clone();
    if (u.nSpecies() > 1) {
        const scalar s1 = u.settings().stoicRatio + 1;
        const scalar* egr = u.Y(1).internal().data();
        scalar* o = ft.data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { o[c] = o[c] + egr[c] / s1; });
    }
    return ft;
}

void XiSolver::solveY14(bool unburnt, label k, bool finalIter, const Array<scalar>& stab, const Array<scalar>& bSource,
                        const Array<scalar>& bcC, const Array<scalar>& bcB, const Array<scalar>& bc0,
                        const fv::volScalarField& D, const fv::volScalarField& G) {
    (void)bcB;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    thermo::FluidThermo& gas = unburnt ? *uThermo14_ : *bThermo14_;
    fv::volScalarField& f = gas.Y(k);
    const std::string fn = f.name();
    TimeLevels<scalar>& f0 = !unburnt ? Yb0_14_ : k == 0 ? Yu0_14_ : Yegr0_14_;
    f0.ensure0(f.internal(), f.boundary());
    const fv::surfaceScalarField& alphaPhi = unburnt ? *alphaPhiu14_ : *alphaPhib14_;
    const std::string phiName = unburnt ? "alphaPhi.u" : "alphaPhi.b";
    // fvm::ddt(bc, rho, f) + fvm::div(alphaPhi, f) + fvmStab - divj(f)
    const fv::DivScheme ds = schemes_.div("div(" + phiName + "," + fn + ")");
    fv::fvScalarMatrix E = fv::fvm::div(alphaPhi, f, ds, schemes_.grad("grad(" + fn + ")"));
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, E, rDeltaT, bcC.data(), bc0.data(), rho_->internal().data(), rho0_.c0.data(), f0.c0.data());
    E += stabMatrix14(stab, D, f, f0);
    // unityLewisEddyDiffusivity divj: -laplacian(alpha DEff, f), DEff =
    // kappa/Cp + alphat (the energy equation's alphaEff for sensible
    // enthalpy).
    const std::string ln = "laplacian((alpha." + std::string(unburnt ? "u" : "b") + "*DEff)," + fn + ")";
    E -= fv::fvm::laplacian(G, f, schemes_.laplacian(ln), schemes_.grad("grad(" + fn + ")"));
    if (unburnt) {
        // == fvm::Sp(bSource, fu)
        Array<scalar> sp(nc);
        const scalar* s = bSource.data();
        scalar* o = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -s[c]; });
        E.addSp(sp);
    } else {
        // == fvm::Su(-bSource Yp, ft), Yp the prompt ft
        Array<scalar> su(nc);
        const scalar* s = bSource.data();
        const Array<scalar> Yp = promptFt14();
        const scalar* yp = Yp.data();
        scalar* o = su.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -(s[c] * yp[c]); });
        E.addSource(su, 1);
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", fn, finalIter);
    if (rf > 0) E.relax(static_cast<scalar>(rf));
    fvOptions_->constrain(E);
    logSolve(E.solve(linearSolver(finalIter ? fn + "Final" : fn)));
    fvOptions_->correct(f);
}

void XiSolver::burn14(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    fv::volScalarField& b = *b14_;
    const fv::volScalarField& rhou = *uThermo14_->rhoField();
    const fv::GradScheme gradB = schemes_.grad("grad(b)");

    // n = grad(b), mgb = max(|n|, dMgb).
    fv::volVectorField n = fv::fvc::grad(b, gradB);
    fv::volScalarField mgb = calcField14(ctx, "mgb");
    {
        const Vec3* pc = n.internal().data();
        const Vec3* pb = n.boundary().data();
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = mag(pc[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = mag(pb[i]); });
    }
    scalar dMgb;
    {
        const scalar* bc = b.internal().data();
        const scalar* mc = mgb.internal().data();
        scalar sums[3];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * ((bc[c] * (1 - bc[c])) * mc[c]); });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c])); });
        sums[2] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 3);
        dMgb = (mgbCoeff14_ * (sums[0] / sums[2])) / ((sums[1] / sums[2]) + kSmall14) + kSmall14;
    }
    {
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        const scalar d = dMgb;
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = maxS(mc[c], d); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = maxS(mb[i], d); });
        mgb.updateGhosts();
    }
    fv::surfaceScalarField nf(ctx, "nf", scalar(0));
    {
        const fv::surfaceVectorField nfI = fv::fvc::interpolate(n);
        const fv::surfaceScalarField sn = fv::fvc::snGrad(b, schemes_.snGrad("snGrad(b)"), gradB);
        const Vec3* pi = nfI.values().data();
        const scalar* ps = sn.values().data();
        scalar* o = nf.values().data();
        const scalar d = dMgb;
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const Vec3 Sh = m.Sf[f] / m.magSf[f];
                Vec3 w = pi[f];
                w = w + Sh * (ps[f] - dot(Sh, w));
                w = w / maxS(mag(w), d);
                o[f] = dot(m.Sf[f], w);
            });
    }
    // n /= mgb (cells and boundary faces; the flame normal of the Xi model).
    {
        Vec3* pc = n.internal().data();
        Vec3* pb = n.boundary().data();
        const scalar* mc = mgb.internal().data();
        const scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = pc[c] / mc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { pb[i] = pb[i] / mb[i]; });
    }
    // phiSt = interpolate(rhou Su Xi) nf; alphaPhiu = phi + phiSt.
    fv::surfaceScalarField phiSt(ctx, "phiSt", scalar(0));
    {
        fv::volScalarField F = calcField14(ctx, "rhouSuXi");
        const scalar* rc = rhou.internal().data();
        const scalar* rb = rhou.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        const scalar* xc = Xi_->internal().data();
        const scalar* xb = Xi_->boundary().data();
        scalar* oc = F.internal().data();
        scalar* ob = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = (rc[c] * sc[c]) * xc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = (rb[i] * sb[i]) * xb[i]; });
        F.updateGhosts();
        const fv::surfaceScalarField Fi = fv::fvc::interpolate(F);
        const scalar* pf = Fi.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? pf[f] * pn[f] : scalar(0); });
    }
    const scalar mgbStab = ((2 * dMgb) / bMin14_) / mgbCoeff14_;
    {
        scalar* a = alphaPhiu14_->values().data();
        const scalar* p = phi_->values().data();
        const scalar* s = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { a[f] = p[f] + s[f]; });
    }

    // Bounded implicit b predictor (upwind on alphaPhiu).
    const Array<scalar> w = upwindWeights14(ctx, *alphaPhiu14_);
    fv::surfaceScalarField phiUD(ctx, "bPhiUD", scalar(0)), phiStUD(ctx, "bPhiStUD", scalar(0)),
        lapPhi(ctx, "bLaplacianPhi", scalar(0));
    std::unique_ptr<fv::surfaceScalarField> lapPhiCorr;
    Array<scalar> Su(nc), Sp(nc);
    fv::volScalarField Db = calcField14(ctx, "Db");  // XiModel Db(): rho nut (laminar: 0)
    {
        if (const fv::volScalarField* nut = nut14()) {
            for (const bool cells : {true, false}) {
                const label n = cells ? nc : ctx.nBoundaryFaces();
                const scalar* r = cells ? rho_->internal().data() : rho_->boundary().data();
                const scalar* nt = cells ? nut->internal().data() : nut->boundary().data();
                scalar* o = cells ? Db.internal().data() : Db.boundary().data();
                parallel_for(n, VELA_LAMBDA(label i) { o[i] = r[i] * nt[i]; });
            }
            Db.updateGhosts();
        }
        fv::fvScalarMatrix lap = fv::fvm::laplacian(Db, b, schemes_.laplacian("laplacian(Db,b)"), gradB);
        linalg::fill(lap.source().span(), scalar(0));
        fv::fvScalarMatrix bPhi = fv::fvm::div(*phi_, b, w);
        fv::fvScalarMatrix bPhiSt = fv::fvm::div(phiSt, b, w);
        const fv::volScalarField divPhiSt = fv::fvc::div(phiSt);
        // bSource = -fvm::Sp(rhou Su Xi mgbStab max(bMin - b, 0), b): its
        // diagonal -(V x), Sp() = diag/V.
        Array<scalar> srcDiag(nc);
        {
            const scalar* rc = rhou.internal().data();
            const scalar* sc = Su_->internal().data();
            const scalar* xc = Xi_->internal().data();
            const scalar* bc = b.internal().data();
            const scalar bMin = bMin14_, ms = mgbStab;
            scalar* o = srcDiag.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    o[c] = -(m.V[c] * ((((rc[c] * sc[c]) * xc[c]) * ms) * maxS(bMin - bc[c], scalar(0))));
                });
        }
        // + fvModels().source(rho, b): constantbXiIgnition, bXiKernelCorr.
        addIgnition14(mgb, srcDiag);
        b0_14_.ensure0(b.internal(), b.boundary());
        rho0_.ensure0(rho_->internal(), rho_->boundary());
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, b, w);
        addEulerDdt14(ctx, eqn, rDeltaT, nullptr, nullptr, rho_->internal().data(), rho0_.c0.data(), b0_14_.c0.data());
        eqn += bPhiSt;
        eqn -= lap;
        {
            // - bSource - fvm::Sp(divPhiSt, b)
            scalar* d = eqn.ldu().diag().data();
            const scalar* sd = srcDiag.data();
            const scalar* dv = divPhiSt.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { d[c] = (d[c] - sd[c]) - m.V[c] * dv[c]; });
        }
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "b", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "bFinal" : "b")));
        fvOptions_->correct(b);
        phiUD = bPhi.flux();
        phiStUD = bPhiSt.flux();
        {
            const fv::surfaceScalarField lf = lap.flux();
            const scalar* pl = lf.values().data();
            scalar* o = lapPhi.values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = -pl[f]; });
        }
        if (lap.hasFaceFluxCorrection()) {
            lapPhiCorr = std::make_unique<fv::surfaceScalarField>(ctx, "bLaplacianPhiCorr", scalar(0));
            const scalar* pc = lap.faceFluxCorrectionPtr()->data();
            scalar* o = lapPhiCorr->values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = -pc[f]; });
        }
        // Su = bSource.Su() + divPhiSt b (b of the predictor), Sp = bSource.Sp().
        const scalar* sd = srcDiag.data();
        const scalar* dv = divPhiSt.internal().data();
        const scalar* bc = b.internal().data();
        scalar* osu = Su.data();
        scalar* osp = Sp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                osu[c] = 0 + dv[c] * bc[c];
                osp[c] = sd[c] / m.V[c];
            });
    }

    // MULES corrector with the div(phi,b) scheme's face values.
    const fv::DivScheme divB = schemes_.div("div(phi,b)");
    const fv::surfaceScalarField bf = fv::fvc::interpolate(*alphaPhiu14_, b, divB.interp, gradB);
    fv::surfaceScalarField bPhiCorr(ctx, "bPhiCorr", scalar(0)), bPhiStCorr(ctx, "bPhiStCorr", scalar(0)),
        phiCorr(ctx, "phiCorr", scalar(0)), phiBD(ctx, "phiBD", scalar(0));
    {
        const scalar* p = phi_->values().data();
        const scalar* s = phiSt.values().data();
        const scalar* pf = bf.values().data();
        const scalar* ud = phiUD.values().data();
        const scalar* sud = phiStUD.values().data();
        const scalar* lc = lapPhiCorr ? lapPhiCorr->values().data() : nullptr;
        scalar* o1 = bPhiCorr.values().data();
        scalar* o2 = bPhiStCorr.values().data();
        scalar* o3 = phiCorr.values().data();
        scalar* o4 = phiBD.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                o1[f] = p[f] * pf[f] - ud[f];
                if (lc) o1[f] += lc[f];
                o2[f] = s[f] * pf[f] - sud[f];
                o3[f] = o1[f] + o2[f];
                o4[f] = ud[f] + sud[f];
            });
    }
    {
        fv::mules::Controls mc = fv::mules::readFoundationControls(io::solverDict(case_.fvSolution(), "b"));
        mc.foundation = true;
        mc.foundationRho = true;
        log_ << "MULES: Correcting b\n";
        Array<scalar> lambda;
        fv::mules::correct(b, rDeltaT, phiBD, phiCorr, scalar(1), scalar(0), mc, nullptr, Sp.data(), nullptr,
                           rho_->internal().data(), &lambda);
        const scalar* lam = lambda.data();
        scalar* o1 = bPhiCorr.values().data();
        scalar* o2 = bPhiStCorr.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                o1[f] *= lam[f];
                o2[f] *= lam[f];
            });
    }
    // XiModel correct() with the new b, then the SuModel.
    if (xiModel14_ == 2)
        solveXi14(n, phiSt, Db, finalIter);
    else
        correctXi14();
    correctSu14();
    // alphaPhiu = phiUD + laplacian flux + bPhiCorr; alphaPhib = phi - alphaPhiu.
    {
        scalar* au = alphaPhiu14_->values().data();
        scalar* ab = alphaPhib14_->values().data();
        const scalar* p = phi_->values().data();
        const scalar* ud = phiUD.values().data();
        const scalar* lp = lapPhi.values().data();
        const scalar* pc = bPhiCorr.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                au[f] = (ud[f] + lp[f]) + pc[f];
                ab[f] = p[f] - au[f];
            });
    }
    // bSource = Su + Sp b - div(phiStUD + bPhiStCorr); bStab, cStab.
    Array<scalar> bSource(nc), bStab(nc), cStab(nc);
    {
        fv::surfaceScalarField fs(ctx, "phiStb", scalar(0));
        const scalar* s1 = phiStUD.values().data();
        const scalar* s2 = bPhiStCorr.values().data();
        scalar* o = fs.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = s1[f] + s2[f]; });
        const fv::volScalarField dv = fv::fvc::div(fs);
        const scalar* pd = dv.internal().data();
        const scalar* su = Su.data();
        const scalar* sp = Sp.data();
        const scalar* bc = b.internal().data();
        const scalar bMin = bMin14_;
        scalar* ob = bSource.data();
        scalar* os = bStab.data();
        scalar* oc = cStab.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                ob[c] = (su[c] + sp[c] * bc[c]) - pd[c];
                os[c] = maxS(bMin - bc[c], scalar(0));
                oc[c] = maxS(bMin - (1 - bc[c]), scalar(0));
            });
    }
    solveH14(true, finalIter, bStab, bSource);
    solveH14(false, finalIter, cStab, bSource);
    storeBSource14(&bSource);
    profileMark("b equation");
}

void XiSolver::storeBSource14(const Array<scalar>* bSource) {
    // Before ignition OpenFOAM 14 registers a zero bSource.
    const label nc = ctx_->nCells();
    scalar* os = bSource14_->internal().data();
    scalar* oq = bXiQdot14_->internal().data();
    if (!bSource) {
        linalg::fill(bSource14_->internal().span(), scalar(0));
        linalg::fill(bXiQdot14_->internal().span(), scalar(0));
        return;
    }
    const scalar dhf = formationEnthalpy14(bThermo14_->properties()) - formationEnthalpy14(uThermo14_->properties());
    const scalar* s = bSource->data();
    parallel_for(nc, VELA_LAMBDA(label c) {
        os[c] = s[c];
        oq[c] = s[c] * dhf;
    });
}

void XiSolver::thermophysicalPredictor14(bool finalIter) {
    if (predictTransport14_) correctAlphat14();  // thermophysicalTransportPredictor()
    if (!restartChecked14_) {
        // XiFluid's constructor: a restart (start time != beginTime) that
        // is already ignited at the start time keeps the burnt gas as read
        // (no h.b = h.u + hf_u - hf_b initialisation).
        restartChecked14_ = true;
        const double start = startTimeValue_, begin = time_->beginTime();
        if (std::abs(start - begin) > 1e-12 * std::max(std::abs(start), 1.0) &&
            ignited14At(time_->value() - time_->deltaT()))
            ignited14_ = true;
    }
    const bool ignitedNow = ignited14();
    if (!ignitedNow && !ignited14_) {
        // Before ignition: alphaPhiu = phi, alphaPhib = 0, the unburnt gas
        // only (bStab and bSource 0).
        linalg::copy(alphaPhiu14_->values().span(), phi_->values().cspan());
        linalg::fill(alphaPhib14_->values().span(), scalar(0));
        Array<scalar> zero(ctx_->nCells());
        linalg::fill(zero.span(), scalar(0));
        solveH14(true, finalIter, zero, zero);
        storeBSource14(nullptr);
        thermo_->correct();
        updateAlphaUb14();
        return;
    }
    if (!ignited14_) {
        // At ignition the burnt gas takes the prompt mass fractions (ft.b =
        // fu.u) and h.b = h.u + hf_u - hf_b.
        ignited14_ = true;
        thermo::FluidThermo& u = *uThermo14_;
        thermo::FluidThermo& bt = *bThermo14_;
        if (bt.nSpecies() > 0) {
            fv::volScalarField& ft = bt.Y(0);
            const Array<scalar> Yp = promptFt14();
            linalg::copy(ft.internal().span(), Yp.cspan());
            ft.correctBoundaryConditions();
        }
        Array<scalar> hfuC, hfuB, hfbC, hfbB;
        hf14(u, hfuC, hfuB);
        hf14(bt, hfbC, hfbB);
        Array<scalar> hc = u.he().internal().clone(), hb = u.he().boundary().clone();
        scalar* pc = hc.data();
        scalar* pb = hb.data();
        const scalar* fuc = hfuC.data();
        const scalar* fub = hfuB.data();
        const scalar* fbc = hfbC.data();
        const scalar* fbb = hfbB.data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { pc[c] = (pc[c] + fuc[c]) - fbc[c]; });
        parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label i) { pb[i] = (pb[i] + fub[i]) - fbb[i]; });
        assignField14(bt.he(), hc, hb);
        // The burnt gas fields had no old level before the first ignition:
        // OpenFOAM's first oldTime() copies the values just set. (At a later
        // ignition, after the reset, they keep the level stored at the step.)
        if (!burntOld14_) {
            hb0_14_.c0 = bt.he().internal().clone();
            hb0_14_.b0 = bt.he().boundary().clone();
            if (bt.nSpecies() > 0) {
                Yb0_14_.c0 = bt.Y(0).internal().clone();
                Yb0_14_.b0 = bt.Y(0).boundary().clone();
            }
            burntOld14_ = true;
        }
        bt.correct();
    }
    burn14(finalIter);
    thermo_->correct();
    updateAlphaUb14();
}

void XiSolver::step14() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    // isothermalFluid::preSolve: divrhoU on the mesh before the move; the
    // mesh moves at the first outer iteration (and at every one with
    // moveMeshOuterCorrectors), then motionCorrector's correctPhi.
    const bool correctPhi = meshDynamic() && d.getOrDefault<bool>("correctPhi", true);
    const bool moveMeshOuter = meshMoving() && d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    // (after a mesh swap the rebuilt solver has the old mesh's, mapped)
    if (correctPhi && !(topoChanged_ && divRhoUMapped_)) storeDivRhoU();
    if (meshDynamic()) d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    storeOldTimesRho();
    b0_14_.advance(b14_->internal(), b14_->boundary());
    cOldSet14_ = false;  // c's old level is 1 - b's again from the next step
    hu0_14_.advance(uThermo14_->he().internal(), uThermo14_->he().boundary());
    hb0_14_.advance(bThermo14_->he().internal(), bThermo14_->he().boundary());
    if (uThermo14_->nSpecies() > 0) Yu0_14_.advance(uThermo14_->Y(0).internal(), uThermo14_->Y(0).boundary());
    if (uThermo14_->nSpecies() > 1) Yegr0_14_.advance(uThermo14_->Y(1).internal(), uThermo14_->Y(1).boundary());
    if (bThermo14_->nSpecies() > 0) Yb0_14_.advance(bThermo14_->Y(0).internal(), bThermo14_->Y(0).boundary());
    if (xiModel14_ == 2) Xi0_14_.advance(Xi_->internal(), Xi_->boundary());
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    PressureCorrectorOptions o;
    o.transient = true;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const bool predictFirst = d.getOrDefault<bool>("transportPredictionFirst", true);
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        predictTransport14_ = !predictFirst || outer == 1;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            moveMesh(correctPhi, final);
            profileMark("mesh motion");
        }
        storePrevIterRho();
        if (outer == 1) checkReset14();
        if (outer == 1 && !simpleRho) solveContinuity();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        thermophysicalPredictor14(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    // isothermalFluid::postSolve: rho = thermo.rho(), then rhoUf from it
    // (fvc::correctRhoUf) on a moving mesh; the pressure corrector's rhoUf
    // had the continuity equation's rho (on moving walls, its boundary).
    rhoFromThermo();
    if (meshDynamic()) correctRhoUf();
    topoChanged_ = false;  // the mapped divrhoU served this step only
}

void XiSolver::snapshotData14(std::vector<io::FieldData>& data) const {
    // The thermos' own fields go with their names (thermoMappedU_/B_), the
    // gases' phase fractions as of the last correct (alpha.u, alpha.b).
    data.push_back(uThermo14_->TwriteData());
    data.push_back(bThermo14_->TwriteData());
    data.push_back(toFieldData(*b14_, b14Data_));
    for (const thermo::FluidThermo* t : {uThermo14_.get(), bThermo14_.get()})
        for (label i = 0; i < t->nSpecies(); ++i) data.push_back(toFieldData(t->Y(i), t->Ydata(i)));
    if (alphatU14_) data.push_back(toFieldData(*alphatU14_, alphatU14Data_));
    if (alphatB14_) data.push_back(toFieldData(*alphatB14_, alphatB14Data_));
    data.push_back(Xi14Data_.name.empty() ? toFieldData(*Xi_, dimensions(0, 0, 0)) : toFieldData(*Xi_, Xi14Data_));
    // Su as mapped (it is recomputed only when the flame burns).
    {
        fv::volScalarField su(*ctx_, "thermoMapped_Su", scalar(0), "calculated");
        linalg::copy(su.internal().span(), Su_->internal().cspan());
        linalg::copy(su.boundary().span(), Su_->boundary().cspan());
        data.push_back(toFieldData(su, dimensions(0, 1, -1)));
    }
    const auto copyOf = [&](const std::string& name, const Array<scalar>& c, const Array<scalar>* b) {
        fv::volScalarField f(*ctx_, name, scalar(0), "calculated");
        std::vector<scalar> h = c.toHost();
        h.resize(static_cast<std::size_t>(f.internal().size()), scalar(0));
        f.internal().assign(h);
        if (b) f.boundary().assign(b->toHost());
        data.push_back(toFieldData(f, dimensions(0, 0, 0)));
    };
    for (const bool u : {true, false}) {
        thermo::FluidThermo& t = const_cast<thermo::FluidThermo&>(u ? *uThermo14_ : *bThermo14_);
        for (const char* n : {"he", "psi", "mu", "alpha", "rho"}) {
            const fv::volScalarField* f = t.mappedField(n);
            if (!f) continue;
            copyOf(std::string(u ? "thermoMappedU_" : "thermoMappedB_") + n, f->internal(), &f->boundary());
        }
    }
    if (alphau14_.size() > 0) copyOf("thermoMapped_alpha.u", alphau14_, &alphau14B_);
    if (alphab14_.size() > 0) copyOf("thermoMapped_alpha.b", alphab14_, &alphab14B_);
}

void XiSolver::saveSolverState(std::vector<double>& state) const {
    if (!foundation14_) return;
    state.push_back(ignited14_ ? 1 : 0);
    state.push_back(static_cast<double>(SuMin14_));  // (from the first Su)
    for (const Ign14& g : ign14_) state.push_back(g.resetDone ? 1 : 0);
}

void XiSolver::restoreSolverState(const std::vector<double>& state) {
    if (!foundation14_ || state.empty()) return;
    cOldLazy14_ = true;  // (only a mesh swap saves the state: old levels cleared)
    ignited14_ = state[0] != 0;
    if (state.size() > 1) SuMin14_ = static_cast<scalar>(state[1]);
    restartChecked14_ = true;
    for (std::size_t i = 0; i < ign14_.size() && i + 2 < state.size(); ++i) ign14_[i].resetDone = state[i + 2] != 0;
    const fv::FvContext& ctx = *ctx_;
    const std::string tn = time_->timeName();
    const auto restore = [&](const std::string& file, fv::volScalarField& f) {
        if (!case_.hasField(file, tn)) return;
        const auto m = makeVolField<scalar>(ctx, case_.readField(file, tn));
        linalg::copy(f.internal().span(), m.internal().cspan());
        linalg::copy(f.boundary().span(), m.boundary().cspan());
        f.updateGhosts();
    };
    for (const bool u : {true, false}) {
        thermo::FluidThermo& t = u ? *uThermo14_ : *bThermo14_;
        for (const char* n : {"he", "psi", "mu", "alpha", "rho"})
            if (fv::volScalarField* f = t.mappedField(n))
                restore(std::string(u ? "thermoMappedU_" : "thermoMappedB_") + n, *f);
    }
    restore("thermoMapped_Su", *Su_);
    for (const bool u : {true, false}) {
        const std::string file = std::string("thermoMapped_alpha.") + (u ? "u" : "b");
        if (!case_.hasField(file, tn)) continue;
        const auto m = makeVolField<scalar>(ctx, case_.readField(file, tn));
        std::vector<scalar> h = m.internalToHost();
        h.resize(static_cast<std::size_t>(ctx.nCells()));
        Array<scalar>& a = u ? alphau14_ : alphab14_;
        a = Array<scalar>(ctx.nCells());
        a.assign(h);
        (u ? alphau14B_ : alphab14B_) = m.boundary().clone();
    }
}

}  // namespace vela::solvers
