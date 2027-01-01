// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reynolds-stress RAS models, following OpenFOAM v1912 ReynoldsStress, LRR
// and SSG: the base handles R, k = tr(R)/2, the momentum stress term and the
// wall shear stress; LRR/SSG solve epsilon and R. All field work runs in
// device kernels.
#include <cfloat>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::assignBoundaryValues;
using detail::coeff;
using detail::kSmall;
using detail::maxS;
using detail::minS;
using detail::readModelField;

namespace {

VELA_HD inline Tensor full(const SymmTensor& s) { return Tensor{s.xx, s.xy, s.xz, s.xy, s.yy, s.yz, s.xz, s.yz, s.zz}; }

// st & t (OpenFOAM's summation order).
VELA_HD inline Tensor dotST(const SymmTensor& a, const Tensor& t) {
    return Tensor{a.xx * t.xx + a.xy * t.yx + a.xz * t.zx, a.xx * t.xy + a.xy * t.yy + a.xz * t.zy,
                  a.xx * t.xz + a.xy * t.yz + a.xz * t.zz, a.xy * t.xx + a.yy * t.yx + a.yz * t.zx,
                  a.xy * t.xy + a.yy * t.yy + a.yz * t.zy, a.xy * t.xz + a.yy * t.yz + a.yz * t.zz,
                  a.xz * t.xx + a.yz * t.yx + a.zz * t.zx, a.xz * t.xy + a.yz * t.yy + a.zz * t.zy,
                  a.xz * t.xz + a.yz * t.yz + a.zz * t.zz};
}
// st1 & st2
VELA_HD inline Tensor dotSS(const SymmTensor& a, const SymmTensor& b) {
    return Tensor{a.xx * b.xx + a.xy * b.xy + a.xz * b.xz, a.xx * b.xy + a.xy * b.yy + a.xz * b.yz,
                  a.xx * b.xz + a.xy * b.yz + a.xz * b.zz, a.xy * b.xx + a.yy * b.xy + a.yz * b.xz,
                  a.xy * b.xy + a.yy * b.yy + a.yz * b.yz, a.xy * b.xz + a.yy * b.yz + a.yz * b.zz,
                  a.xz * b.xx + a.yz * b.xy + a.zz * b.xz, a.xz * b.xy + a.yz * b.yy + a.zz * b.yz,
                  a.xz * b.xz + a.yz * b.yz + a.zz * b.zz};
}
// twoSymm(t) = t + t^T
VELA_HD inline SymmTensor twoSymm(const Tensor& t) {
    return {2 * t.xx, t.xy + t.yx, t.xz + t.zx, 2 * t.yy, t.yz + t.zy, 2 * t.zz};
}
// innerSqr(st) = st & st
VELA_HD inline SymmTensor innerSqr(const SymmTensor& s) {
    return {s.xx * s.xx + s.xy * s.xy + s.xz * s.xz, s.xx * s.xy + s.xy * s.yy + s.xz * s.yz,
            s.xx * s.xz + s.xy * s.yz + s.xz * s.zz, s.xy * s.xy + s.yy * s.yy + s.yz * s.yz,
            s.xy * s.xz + s.yy * s.yz + s.yz * s.zz, s.xz * s.xz + s.yz * s.yz + s.zz * s.zz};
}
// symm(t) of a full tensor (OpenFOAM: 0.5*(xy + yx), diagonal unchanged).
VELA_HD inline SymmTensor symmT(const Tensor& t) { return symm(t); }
// nu*dev2(T(g)), dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor nuDev2T(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

// Explicit momentum stress terms of ReynoldsStress::divDevReff: tau =
// nu dev2(T(grad U)), Rt = R + (cf nut) grad U and the scaled nut (1 - cf) nut.
// Compressible (rho cells rc, faces rhob): (rho nu) dev2(T(grad U)),
// rho R + ((cf rho) nut) grad U and ((1 - cf) rho) nut.
void stressFields(const fv::FvView& v, scalar nu0, const scalar* nuc, const scalar* nuf, const Tensor* gi,
                  const Tensor* gb, const SymmTensor* Ri, const SymmTensor* Rb, scalar cf, const scalar* nti,
                  const scalar* ntb, const scalar* rc, const scalar* rhob, Tensor* ti, Tensor* tb, Tensor* ri,
                  Tensor* rb, scalar* si, scalar* sb) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar nu = nuc ? nuc[c] : nu0;
            if (rc) {
                const scalar r = rc[c];
                ti[c] = nuDev2T(r * nu, gi[c]);
                const Tensor rR = full(r * Ri[c]);
                ri[c] = cf > 0 ? rR + ((cf * r) * nti[c]) * gi[c] : rR;
                if (si) si[c] = ((1 - cf) * r) * nti[c];
            } else {
                ti[c] = nuDev2T(nu, gi[c]);
                ri[c] = cf > 0 ? full(Ri[c]) + (cf * nti[c]) * gi[c] : full(Ri[c]);
                if (si) si[c] = (1 - cf) * nti[c];
            }
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            const scalar nu = nuf ? nuf[b] : nu0;
            if (rhob) {
                const scalar r = rhob[b];
                tb[b] = nuDev2T(r * nu, gb[b]);
                const Tensor rR = full(r * Rb[b]);
                rb[b] = cf > 0 ? rR + ((cf * r) * ntb[b]) * gb[b] : rR;
                if (sb) sb[b] = ((1 - cf) * r) * ntb[b];
            } else {
                tb[b] = nuDev2T(nu, gb[b]);
                rb[b] = cf > 0 ? full(Rb[b]) + (cf * ntb[b]) * gb[b] : full(Rb[b]);
                if (sb) sb[b] = (1 - cf) * ntb[b];
            }
        });
}

void combineStress(label n, const Vec3* lap, const Vec3* divR, const Vec3* divTau, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label c) { out[c] = (lap[c] + divR[c]) - divTau[c]; });
}

}  // namespace

// ====================================================== ReynoldsStress

ReynoldsStress::ReynoldsStress(const ModelContext& mc, const io::Dictionary& coeffs, const std::string& model)
    : EddyViscosity(mc),
      RData_(mc.caseRef.readField("R", mc.startTime)),
      R_(solvers::makeVolField<SymmTensor>(mc.U.context(), RData_)),
      k_(mc.U.context(), "k", scalar(0), "calculated") {
    mc.U.context().registry().add(k_);
    // A restart with a backward ddt: OpenFOAM wrote R's old time as R_0 and
    // reads it back (the registry's restart seeding covers scalar and vector
    // fields only).
    if (mc.caseRef.hasField(RData_.name + "_0", mc.startTime))
        solvers::seedOldTime(R_, mc.caseRef.readField(RData_.name + "_0", mc.startTime));
    // OpenFOAM 13 defaults couplingFactor to 1 (v1912: 0).
    couplingFactor_ = coeff(coeffs, "couplingFactor", foundation_ ? 1 : 0);
    if (couplingFactor_ < 0 || couplingFactor_ > 1)
        throw std::runtime_error(model + ": couplingFactor = " + std::to_string(couplingFactor_) +
                                 " is not in range 0 - 1");
    // fvc::div(R) (div(devRhoReff) with a coupling factor) and the laminar
    // stress term are Gauss linear (OpenFOAM reads both from divSchemes and
    // fails without them).
    // Compressible: div((rho*R)) and div(((rho*(thermo:mu|rho))*dev2(T(grad(U))))).
    const bool comp = compressible();
    const std::string divR = couplingFactor_ > 0 ? std::string("div(devRhoReff)")
                             : comp              ? "div((rho*" + R_.name() + "))"
                                                 : "div(" + R_.name() + ")";
    const std::string divTau =
        comp ? std::string("div(((rho*(thermo:mu|rho))*dev2(T(grad(U)))))") : "div((nu*dev2(T(grad(U)))))";
    if (io::foundationDialect()) {
        // OpenFOAM 13 (ReynoldsStress::DivDevTau): div of the face flux
        // Sf & interpolate(R) (+ coupling and laminar terms), so no
        // divSchemes entries; the same as Gauss linear when the faces
        // interpolate linearly.
        const std::string e = schemes_.entry("interpolationSchemes", "interpolate(" + R_.name() + ")");
        if (e != "linear")
            io::refuse("interpolationSchemes", model + ": interpolationSchemes interpolate(" + R_.name() + ") '" + e +
                                                   "' is not implemented (linear)");
    } else {
        for (const std::string& k : {divR, divTau}) {
            const std::string e = schemes_.entry("divSchemes", k);
            if (e != "Gauss linear")
                io::refuse("divSchemes",
                           model + ": divSchemes " + k + " '" + e + "' is not implemented (Gauss linear)");
        }
    }
    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        if (isWallPatchType(patches[i].type)) wallPatches_.push_back(static_cast<label>(i));
        const std::string& rt = RData_.patches[i].type;
        if (rt.find("WallFunction") != std::string::npos && rt != "kqRWallFunction")
            throw std::runtime_error(model + ": R boundary condition " + rt + " is not implemented");
    }
}

void ReynoldsStress::boundNormalStress() {
    const fv::FvView v = R_.context().view();
    const scalar kMin = kMin_;
    SymmTensor* ri = R_.internal().data();
    SymmTensor* rb = R_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            SymmTensor& r = ri[c];
            r.xx = maxS(r.xx, kMin);
            r.yy = maxS(r.yy, kMin);
            r.zz = maxS(r.zz, kMin);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) return;
            SymmTensor& r = rb[b];
            r.xx = maxS(r.xx, kMin);
            r.yy = maxS(r.yy, kMin);
            r.zz = maxS(r.zz, kMin);
        });
    // OpenFOAM's max() changes the stored values of fixed-value patches too,
    // and they keep them.
    using M = fv::MixedPatchField<SymmTensor>;
    for (label i = 0; i < R_.nPatches(); ++i) {
        auto* mp = dynamic_cast<M*>(&R_.patchField(i));
        if (!mp || (mp->kind() != M::Kind::fixedValue && mp->kind() != M::Kind::calculated)) continue;
        const SymmTensor* b = rb + mp->boundaryStart();
        SymmTensor* rv = mp->refValue().data();
        parallel_for(mp->size(), VELA_LAMBDA(label j) { rv[j] = b[j]; });
    }
}

void ReynoldsStress::correctWallShearStress() {
    const FvMeshView m = R_.context().mesh().view();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    const scalar* nutb = nut_.boundary().data();
    SymmTensor* rb = R_.boundary().data();
    for (label pi : wallPatches_) {
        const Patch& p = R_.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i, b = bstart + i;
                const Vec3 snGradU = m.deltaCoeffs[f] * (Ub[b] - Ui[m.owner[f]]);
                const Tensor gradUw = outer(m.Sf[f] / m.magSf[f], snGradU);
                rb[b] = (-nutb[b] * 2) * dev(symmT(gradUw));
            });
    }
}

void ReynoldsStress::updateK() {
    const fv::FvView v = R_.context().view();
    const SymmTensor* ri = R_.internal().data();
    const SymmTensor* rb = R_.boundary().data();
    scalar* ki = k_.internal().data();
    scalar* kb = k_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ki[c] = scalar(0.5) * tr(ri[c]); });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { kb[b] = v.boundaryActive[b] != 0 ? scalar(0.5) * tr(rb[b]) : scalar(0); });
    k_.updateGhosts();
}

fv::fvVectorMatrix ReynoldsStress::divDevReff(fv::volVectorField& U) const {
    const fv::FvContext& ctx = U.context();
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const auto gradUp = fv::fvc::gradShared(U, gs);
    const fv::volTensorField& gradU = *gradUp;
    if (foundation_) return divDevTau13(U, gradU, gs);

    // couplingFactor cf > 0 (OpenFOAM): laplacian((1 - cf) nut, U) +
    // div(R + cf nut grad(U)) instead of laplacian(nut, U) + div(R).
    const scalar cf = couplingFactor_;
    // Compressible (OpenFOAM DivDevRhoReff): every term weighted by alpha*rho.
    const fv::volScalarField* rhoF = svc_.rho();
    const scalar* rc = rhoF ? rhoF->internal().data() : nullptr;
    const scalar* rb = rhoF ? rhoF->boundary().data() : nullptr;
    fv::volTensorField tau(ctx, rhoF ? "((rho*nu)*dev2(T(grad(U))))" : "(nu*dev2(T(grad(U))))", Tensor{}, "calculated");
    fv::volTensorField Rt(ctx, cf > 0 ? "devRhoReff" : R_.name(), Tensor{}, "calculated");
    std::unique_ptr<fv::volScalarField> nutS;
    if (cf > 0 || rhoF) nutS = std::make_unique<fv::volScalarField>(ctx, "nut", scalar(0), "calculated");
    stressFields(ctx.view(), nu_, nuCells(), nuFaces(), gradU.internal().data(), gradU.boundary().data(),
                 R_.internal().data(), R_.boundary().data(), cf, nut_.internal().data(), nut_.boundary().data(), rc, rb,
                 tau.internal().data(), tau.boundary().data(), Rt.internal().data(), Rt.boundary().data(),
                 nutS ? nutS->internal().data() : nullptr, nutS ? nutS->boundary().data() : nullptr);
    tau.updateGhosts();
    Rt.updateGhosts();
    if (nutS) nutS->updateGhosts();
    const auto divTau = fv::fvc::div(tau);
    const auto divR = fv::fvc::div(Rt);
    const fv::LaplacianScheme ls = schemes_.laplacian("laplacian(nuEff," + U.name() + ")");
    const auto lapNut = fv::fvc::laplacian(nutS ? *nutS : nut_, U, ls, gs);

    Array<Vec3> F(ctx.nCells());
    combineStress(ctx.nCells(), lapNut.internal().data(), divR.internal().data(), divTau.internal().data(), F.data());
    std::unique_ptr<fv::volScalarField> muEff;
    if (rhoF) {
        // alpha*rho*nuEff
        muEff = std::make_unique<fv::volScalarField>(ctx, "(rho*nuEff)", scalar(0), "calculated");
        const scalar* ei = nuEff_.internal().data();
        const scalar* eb = nuEff_.boundary().data();
        scalar* oi = muEff->internal().data();
        scalar* ob = muEff->boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = rc[c] * ei[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * eb[b]; });
        muEff->updateGhosts();
    }
    fv::fvVectorMatrix M =
        rhoF ? -fv::fvm::laplacian(*muEff, U, schemes_.laplacian("laplacian((rho*nuEff)," + U.name() + ")"), gs)
             : -fv::fvm::laplacian(nuEff_, U, ls, gs);
    // F - fvm::laplacian(nuEff, U): F goes to the left-hand side.
    M.addSource(F, -1);
    return M;
}

// OpenFOAM 13 ReynoldsStress::DivDevTau:
//   fvc::div(interpolate(alpha rho) Refff(U)) - correction(fvm::laplacian(alpha rho nuEff, U))
// with the face flux
//   Refff = Sf & interpolate(R) + cf Sf & interpolate(nut grad(U))
//         - interpolate(cf nut + nu) |Sf| snGrad(U) - interpolate(nu) Sf & dev2(T(interpolate(grad(U)))).
// correction(M) = M - (M & U): the implicit Laplacian minus its explicit value.
fv::fvVectorMatrix ReynoldsStress::divDevTau13(fv::volVectorField& U, const fv::volTensorField& gradU,
                                               const fv::GradScheme& gs) const {
    const fv::FvContext& ctx = U.context();
    const fv::FvView v = ctx.view();
    const scalar cf = couplingFactor_;
    const scalar nu0 = nu_;
    const scalar* nuc = nuCells();
    const scalar* nuf = nuFaces();
    const fv::volScalarField* rhoF = svc_.rho();
    const scalar* rc = rhoF ? rhoF->internal().data() : nullptr;
    const scalar* rbd = rhoF ? rhoF->boundary().data() : nullptr;
    R_.updateGhosts();
    nut_.updateGhosts();
    U.updateGhosts();
    const auto snGradU = fv::fvc::snGrad(U, schemes_.snGrad("snGrad(" + U.name() + ")"), gs);
    const Vec3* sg = snGradU.values().data();
    const SymmTensor* Ri = R_.internal().data();
    const SymmTensor* Rb = R_.boundary().data();
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    fv::surfaceVectorField F(ctx, "Refff", Vec3{});
    Vec3* fl = F.values().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            SymmTensor Rf;
            Tensor nutGradUf, gradUf;
            // nuF = interpolate(nu); cfNutNu = interpolate(cf nut + nu).
            scalar nuF, cfNutNu, rhof = 1;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                const label o = v.m.owner[f], n = v.m.neighbour[f];
                Rf = w * (Ri[o] - Ri[n]) + Ri[n];
                nutGradUf = w * (ni[o] * gi[o] - ni[n] * gi[n]) + ni[n] * gi[n];
                gradUf = w * (gi[o] - gi[n]) + gi[n];
                const scalar nuo = nuc ? nuc[o] : nu0, nun = nuc ? nuc[n] : nu0;
                nuF = w * (nuo - nun) + nun;
                const scalar ao = cf * ni[o] + nuo, an = cf * ni[n] + nun;
                cfNutNu = w * (ao - an) + an;
                if (rc) rhof = w * (rc[o] - rc[n]) + rc[n];
            } else {
                // The face lists of nu (nuFaces) are boundary-face indexed.
                const label b = f - v.m.nInternalFaces;
                Rf = Rb[b];
                nutGradUf = nb[b] * gb[b];
                gradUf = gb[b];
                nuF = nuf ? nuf[b] : nu0;
                cfNutNu = cf * nb[b] + nuF;
                if (rbd) rhof = rbd[b];
            }
            const Vec3 Sf = v.m.Sf[f];
            // dev2(T(gradUf)) = T(gradUf) - (2/3) tr(gradUf) I
            Tensor dev2T = transpose(gradUf);
            const scalar t3 = (scalar(2) / scalar(3)) * tr(gradUf);
            dev2T.xx -= t3;
            dev2T.yy -= t3;
            dev2T.zz -= t3;
            const Vec3 r =
                (dot(Sf, Rf) + cf * dot(Sf, nutGradUf)) - (cfNutNu * v.m.magSf[f]) * sg[f] - nuF * dot(Sf, dev2T);
            fl[f] = v.active(f) * (rhof * r);
        });
    const Array<Vec3> sum = fv::fvc::surfaceIntegrate(F);
    // M = -fvm::laplacian(nuEff, U) (minus its explicit value) + div(Refff).
    std::unique_ptr<fv::volScalarField> muEff;
    const fv::volScalarField* gamma = &nuEff_;
    std::string lname = "laplacian(nuEff," + U.name() + ")";
    if (rhoF) {
        muEff = std::make_unique<fv::volScalarField>(ctx, "(rho*nuEff)", scalar(0), "calculated");
        const scalar* ei = nuEff_.internal().data();
        const scalar* eb = nuEff_.boundary().data();
        scalar* oi = muEff->internal().data();
        scalar* ob = muEff->boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = rc[c] * ei[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rbd[b] * eb[b]; });
        muEff->updateGhosts();
        gamma = muEff.get();
        lname = "laplacian((rho*nuEff)," + U.name() + ")";
    }
    const fv::LaplacianScheme ls = schemes_.laplacian(lname);
    fv::fvVectorMatrix M = -fv::fvm::laplacian(*gamma, U, ls, gs);
    const auto lapU = fv::fvc::laplacian(*gamma, U, ls, gs);
    // -(M & U) = +laplacian; per cell: V (div(Refff) + laplacian) to the right-hand side as -source.
    Array<Vec3> src(ctx.nCells());
    {
        const Vec3* s = sum.data();
        const Vec3* l = lapU.internal().data();
        const scalar* V = v.m.V;
        Vec3* o = src.data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { o[c] = s[c] / V[c] + l[c]; });
    }
    M.addSource(src, -1);
    return M;
}

fv::FvMatrix<SymmTensor> ReynoldsStress::transportMatrixR(const fv::VolField<SymmTensor>& D) {
    const std::string n = R_.name();
    const fv::DivScheme ds = schemes_.div("div(" + phi_.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    const fv::fvc::GradReuse reuse({&R_});
    fv::FvMatrix<SymmTensor> M = fv::fvm::div(phi_, R_, ds, gs);
    if (svc_.transient() && svc_.rho()) {
        svc_.addRhoDdt(M, R_);  // fvm::ddt(rho, R)
    } else if (svc_.transient()) {
        M += fv::fvm::ddt(R_, static_cast<scalar>(svc_.deltaT()), schemes_.ddt("ddt(" + n + ")"),
                          static_cast<scalar>(svc_.deltaT0()));
    }
    M -= fv::fvm::laplacian(D, R_, schemes_.laplacian("laplacian(" + D.name() + "," + n + ")"),
                            schemes_.grad("grad(" + n + ")"));
    return M;
}

void ReynoldsStress::relaxR(fv::FvMatrix<SymmTensor>& eqn, bool finalIter) const {
    // fvOptions(R) before the relaxation, constraints after it.
    svc_.addSources(eqn);
    const double alpha = fv::relaxFactor(svc_.fvSolution(), "equations", eqn.psi().name(), finalIter);
    if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
    svc_.constrain(eqn);
}

void ReynoldsStress::solveR(fv::FvMatrix<SymmTensor>& eqn, bool finalIter) {
    const std::string& n = eqn.psi().name();
    svc_.logSolve(eqn.solve(svc_.linearSolver(finalIter ? n + "Final" : n)));
    svc_.correctField(eqn.psi());
}

// ================================================================= LRR

LRR::LRR(const ModelContext& mc, const io::Dictionary& coeffs)
    : ReynoldsStress(mc, coeffs, "LRR"), epsilon_(readModelField(mc, "epsilon", epsData_)) {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    Ceps1_ = coeff(coeffs, "Ceps1", Ceps1_);
    Ceps2_ = coeff(coeffs, "Ceps2", Ceps2_);
    Cs_ = coeff(coeffs, "Cs", Cs_);
    Ceps_ = coeff(coeffs, "Ceps", Ceps_);
    wallReflection_ = coeffs.getOrDefault<bool>("wallReflection", true);
    kappa_ = coeff(coeffs, "kappa", kappa_);
    Cref1_ = coeff(coeffs, "Cref1", Cref1_);
    Cref2_ = coeff(coeffs, "Cref2", Cref2_);
    setup(mc, coeffs);
}

LRR::LRR(const ModelContext& mc, const io::Dictionary& coeffs, SSGTag)
    : ReynoldsStress(mc, coeffs, "SSG"), epsilon_(readModelField(mc, "epsilon", epsData_)) {
    ssg_ = true;
    wallReflection_ = false;
    Cmu_ = coeff(coeffs, "Cmu", 0.09);
    C1_ = coeff(coeffs, "C1", 3.4);
    C1s_ = coeff(coeffs, "C1s", 1.8);
    C2_ = coeff(coeffs, "C2", 4.2);
    C3_ = coeff(coeffs, "C3", 0.8);
    C3s_ = coeff(coeffs, "C3s", 1.3);
    C4_ = coeff(coeffs, "C4", 1.25);
    C5_ = coeff(coeffs, "C5", 0.4);
    Ceps1_ = coeff(coeffs, "Ceps1", 1.44);
    Ceps2_ = coeff(coeffs, "Ceps2", 1.92);
    Cs_ = coeff(coeffs, "Cs", 0.25);
    Ceps_ = coeff(coeffs, "Ceps", 0.15);
    setup(mc, coeffs);
}

void LRR::setup(const ModelContext& mc, const io::Dictionary& /*coeffs*/) {
    const std::string model = type();
    mc.U.context().registry().add(epsilon_);
    readNutWallFunctions(model);
    std::vector<bool> epsWall;
    epsWallPatches_ = epsilonWallFunctionPatches(epsData_, mc.U.context(), model, epsWall);
    readEpsilonWallCoeffs(epsData_, epsWallPatches_, model);
    const MeshGeometry& geom = mc.U.context().mesh().hostGeometry();
    wall_ = makeWallData(polyMesh_, geom.cellCentres, epsWall, fixedInternalValuePatches(epsData_), foundation_);
    setWallBlender(wall_, epsData_, mc.U.context(), epsWallPatches_, "epsilonWallFunction", blendStepwise);
    setLowReCorrection(wall_, epsData_, mc.U.context(), epsWallPatches_);

    // Wall faces per cell (the production limiter runs once per wall face).
    // (PolyMesh numbering: same cells and patch sizes as the FvMesh.)
    std::vector<label> nwf(static_cast<std::size_t>(polyMesh_.nCells), 0);
    for (label pi : wallPatches_) {
        const Patch& p = polyMesh_.patches[static_cast<std::size_t>(pi)];
        for (label f = p.start; f < p.start + p.size; ++f) ++nwf[static_cast<std::size_t>(polyMesh_.owner[f])];
    }
    nWallFaces_.assign(nwf);

    if (wallReflection_) {
        const WallDistance wd = caseWallDistance(mc, model, true);
        yWall_.assign(wd.cells);
        nWall_.assign(wd.normals);
    }

    // Constructor: boundNormalStress(R), bound(epsilon), k = tr(R)/2
    // (OpenFOAM 13: boundEpsilon from k = tr(R)/2 of the bounded R).
    boundNormalStress();
    patchInternalStart(epsilon_, epsWallPatches_);
    if (foundation_) {
        updateK();
        boundEpsilon13();
    } else {
        bound(epsilon_, epsilonMin_);
    }
    updateK();
}

void LRR::meshMoved() {
    EddyViscosity::meshMoved();
    if (!wallReflection_ || !wallDistMoveDue(mc_)) return;
    const WallDistance wd = caseWallDistance(mc_, type(), true);
    yWall_.assign(wd.cells);
    nWall_.assign(wd.normals);
}

void LRR::storeOldTimes() {
    R_.storeOldTime();
    epsilon_.storeOldTime();
}

// OpenFOAM 13 LRR/SSG boundEpsilon: epsilon = max(epsilon, Cmu k^2/(nutMaxCoeff nu)),
// in the cells and on the patches that take an assignment (no epsilonMin).
void LRR::boundEpsilon13() {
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

void LRR::correctNut() {
    if (foundation_) boundEpsilon13();
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_;
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Cmu * (ki[c] * ki[c]) / ei[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? Cmu * (kb[b] * kb[b]) / eb[b] : scalar(0); });
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

fv::VolField<SymmTensor> ReynoldsStress::stressDiffusivity(const std::string& name, scalar C,
                                                           const fv::volScalarField& epsilon, bool rhoWeighted) const {
    // Compressible: alpha*rho*D (named (rho*D)).
    const fv::volScalarField* rhoF = rhoWeighted ? svc_.rho() : nullptr;
    const scalar* rc = rhoF ? rhoF->internal().data() : nullptr;
    const scalar* rbd = rhoF ? rhoF->boundary().data() : nullptr;
    fv::VolField<SymmTensor> D(R_.context(), rhoF ? "(rho*" + name + ")" : name, SymmTensor{}, "calculated");
    const fv::FvView v = R_.context().view();
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon.internal().data();
    const scalar* eb = epsilon.boundary().data();
    const SymmTensor* ri = R_.internal().data();
    const SymmTensor* rb = R_.boundary().data();
    SymmTensor* di = D.internal().data();
    SymmTensor* db = D.boundary().data();
    // (C*(k/epsilon))*R + I*nu
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            SymmTensor d = (C * (ki[c] / ei[c])) * ri[c];
            const scalar nu = vc ? vc[c] : nu0;
            d.xx = d.xx + nu;
            d.yy = d.yy + nu;
            d.zz = d.zz + nu;
            di[c] = rc ? rc[c] * d : d;
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) return;
            SymmTensor d = (C * (kb[b] / eb[b])) * rb[b];
            const scalar nu = vf ? vf[b] : nu0;
            d.xx = d.xx + nu;
            d.yy = d.yy + nu;
            d.zz = d.zz + nu;
            db[b] = rbd ? rbd[b] * d : d;
        });
    // Decomposed OpenFOAM 13/14 runs: the result's processor values come
    // from its operands' processor values, and epsilon's are still those of
    // its last evaluation in the epsilon equation (the wall function has
    // changed the wall cells since: LRR::correct).
    const Array<label> slots = foundation_ ? processorGhostSlots() : Array<label>();
    if (slots.size() == 0) {
        D.updateGhosts();
        return D;
    }
    k_.updateGhosts();
    epsilon.updateGhosts();
    R_.updateGhosts();
    if (rhoF) rhoF->updateGhosts();
    const label* sl = slots.data();
    parallel_for(
        slots.size(), VELA_LAMBDA(label j) {
            const label g = sl[j];
            SymmTensor d = (C * (ki[g] / ei[g])) * ri[g];
            const scalar nu = vc ? vc[g] : nu0;
            d.xx = d.xx + nu;
            d.yy = d.yy + nu;
            d.zz = d.zz + nu;
            di[g] = rc ? rc[g] * d : d;
        });
    D.holdProcessorGhostsAsComputed();
    return D;
}

void LRR::production(const Array<Tensor>& gradU, Array<SymmTensor>& P, Array<scalar>& G) const {
    const Tensor* g = gradU.data();
    const SymmTensor* ri = R_.internal().data();
    SymmTensor* p = P.data();
    scalar* gg = G.data();
    parallel_for(
        P.size(), VELA_LAMBDA(label c) {
            const SymmTensor pc = -twoSymm(dotST(ri[c], g[c]));
            p[c] = pc;
            gg[c] = scalar(0.5) * std::abs(tr(pc));
        });
}

fv::fvScalarMatrix LRR::epsilonMatrix(const fv::VolField<SymmTensor>& D) {
    const std::string n = epsilon_.name();
    const fv::DivScheme ds = schemes_.div("div(" + phi_.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    const fv::fvc::GradReuse reuse({&epsilon_});
    fv::fvScalarMatrix M = fv::fvm::div(phi_, epsilon_, ds, gs);
    if (svc_.transient() && svc_.rho()) {
        svc_.addRhoDdt(M, epsilon_);  // fvm::ddt(rho, epsilon)
    } else if (svc_.transient()) {
        M += fv::fvm::ddt(epsilon_, static_cast<scalar>(svc_.deltaT()), schemes_.ddt("ddt(" + n + ")"),
                          static_cast<scalar>(svc_.deltaT0()));
    }
    M -= fv::fvm::laplacian(D, epsilon_, schemes_.laplacian("laplacian(" + D.name() + "," + n + ")"),
                            schemes_.grad("grad(" + n + ")"));
    return M;
}

void LRR::epsilonSources(const Array<scalar>& G, Array<scalar>& sp, Array<scalar>& su) const {
    const scalar Ceps1 = Ceps1_, Ceps2 = Ceps2_;
    const scalar* g = G.data();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* rho = svc_.rho() ? svc_.rho()->internal().data() : nullptr;
    scalar* s = sp.data();
    scalar* u = su.data();
    // == Ceps1 G eps/k - fvm::Sp(Ceps2 eps/k, epsilon) (compressible: alpha*rho after each coefficient)
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            const scalar a1 = rho ? Ceps1 * rho[c] : Ceps1, a2 = rho ? Ceps2 * rho[c] : Ceps2;
            u[c] = a1 * g[c] * ei[c] / ki[c];
            s[c] = a2 * ei[c] / ki[c];
        });
}

void LRR::limitWallProduction(Array<SymmTensor>& P, const Array<scalar>& G) const {
    const label* nw = nWallFaces_.data();
    const scalar* g = G.data();
    SymmTensor* p = P.data();
    const scalar small = foundation_ ? scalar(DBL_EPSILON) : kSmall;
    parallel_for(
        P.size(), VELA_LAMBDA(label c) {
            for (label i = 0; i < nw[c]; ++i) p[c] *= minS(g[c] / (scalar(0.5) * std::abs(tr(p[c])) + small), 1);
        });
}

void LRR::stressSources(const Array<Tensor>& gradU, const Array<SymmTensor>& P, const Array<scalar>& G,
                        Array<scalar>& sp, Array<SymmTensor>& su) const {
    const Tensor* gu = gradU.data();
    const SymmTensor* p = P.data();
    const scalar* g = G.data();
    const scalar* ki = k_.internal().data();
    const scalar* ei = epsilon_.internal().data();
    const SymmTensor* ri = R_.internal().data();
    // Compressible: OpenFOAM's alpha*rho in each term.
    const scalar* rho = svc_.rho() ? svc_.rho()->internal().data() : nullptr;
    scalar* s = sp.data();
    SymmTensor* u = su.data();
    const scalar C1 = C1_, C2 = C2_;
    if (!ssg_) {
        // + fvm::Sp(C1 eps/k, R) == P - (2/3 (1 - C1) I) eps - C2 dev(P)
        const scalar cI = scalar(2.0 / 3.0) * (1 - C1);
        const bool refl = wallReflection_;
        const scalar cw = 3 * std::pow(Cmu_, scalar(0.75)) / kappa_;
        const scalar Cref1 = Cref1_, Cref2C2 = Cref2_ * C2_;
        const scalar* y = refl ? yWall_.data() : nullptr;
        const Vec3* n = refl ? nWall_.data() : nullptr;
        parallel_for(
            sp.size(), VELA_LAMBDA(label c) {
                const scalar k = ki[c], eps = ei[c];
                const scalar rc = rho ? rho[c] : scalar(1);
                s[c] = rho ? (C1 * rc) * eps / k : C1 * eps / k;
                const SymmTensor devP = dev(p[c]);
                const scalar ce = rho ? (cI * rc) * eps : cI * eps;
                SymmTensor r = rho ? rc * p[c] : p[c];
                r.xx = r.xx - ce;
                r.yy = r.yy - ce;
                r.zz = r.zz - ce;
                r = r - (rho ? (C2 * rc) * devP : C2 * devP);
                if (y) {
                    // REqn += ((3 Cmu^0.75/kappa)(sqrt(k)/y)) dev(symm((n & reflect) n)),
                    // reflect = Cref1 R - ((Cref2 C2)(k/eps)) dev(P), on the
                    // left-hand side.
                    const SymmTensor reflect = Cref1 * ri[c] - (Cref2C2 * (k / eps)) * devP;
                    const Vec3 nc = n[c];
                    const scalar wc = rho ? cw * ((rc * std::sqrt(k)) / y[c]) : cw * (std::sqrt(k) / y[c]);
                    const SymmTensor w = wc * dev(symmT(outer(dot(nc, reflect), nc)));
                    r = r - w;
                }
                u[c] = r;
            });
    } else {
        const scalar C1s = C1s_, C3 = C3_, C3s = C3s_, C4 = C4_, C5 = C5_;
        parallel_for(
            sp.size(), VELA_LAMBDA(label c) {
                const scalar k = ki[c], eps = ei[c], Gc = g[c];
                const scalar rc = rho ? rho[c] : scalar(1);
                // fvm::Sp(((C1/2) eps + (C1s/2) G)/k, R) (compressible: (...)*alpha*rho/k)
                s[c] = rho ? (((C1 / 2) * eps + (C1s / 2) * Gc) * rc) / k : ((C1 / 2) * eps + (C1s / 2) * Gc) / k;
                const SymmTensor b = dev(ri[c]) / (2 * k);
                const SymmTensor S = symm(gu[c]);
                const Tensor Om = scalar(0.5) * (gu[c] - transpose(gu[c]));
                const scalar iso = rho ? (scalar(1.0 / 3.0)) * (((2 - C1) * eps - C1s * Gc) * rc)
                                       : (scalar(1.0 / 3.0)) * ((2 - C1) * eps - C1s * Gc);
                SymmTensor r = rho ? rc * p[c] : p[c];
                r.xx = r.xx - iso;
                r.yy = r.yy - iso;
                r.zz = r.zz - iso;
                r = r + (rho ? C2 * (rc * eps) : C2 * eps) * dev(innerSqr(b));
                const SymmTensor bracket =
                    ((C3 - C3s * std::sqrt(magSqr(b))) * dev(S) + C4 * dev(twoSymm(dotSS(b, S)))) +
                    C5 * twoSymm(dotST(b, Om));
                r = r + (rho ? rc * k : k) * bracket;
                u[c] = r;
            });
    }
}

void LRR::correct(bool finalIter) {
    const label nc = R_.context().nCells();
    Array<SymmTensor> P(nc);
    Array<scalar> G(nc);
    const auto gradUf = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Array<Tensor>& gradU = gradUf.internal();
    production(gradU, P, G);
    // Decomposed OpenFOAM 13/14 runs: epsilon's processor values stay those
    // of its last evaluation while the wall function changes the wall cells
    // (as KEpsilon::epsilonWallFunction); the epsilon solve thaws them.
    if (foundation_ && !epsWallPatches_.empty()) {
        const Array<label> slots = processorGhostSlots();
        if (slots.size() > 0 && !epsilon_.ghostsFrozen()) epsilon_.freezeGhosts(slots);
    }
    if (foundation_)
        models::foundationEpsilonWallFunction(wall_, wf_, nu_, nuFaces(), k_, nut_, U_, epsilon_, G, epsWallPatches_);
    else
        epsilonWallFunction(wall_, epsWf(), nu_, nuFaces(), k_, nut_, U_, epsilon_, G, epsWallPatches_);

    // Dissipation equation.
    {
        const auto D = stressDiffusivity("DepsilonEff", Ceps_, epsilon_, true);
        fv::fvScalarMatrix eqn = epsilonMatrix(D);
        Array<scalar> sp(nc), su(nc);
        epsilonSources(G, sp, su);
        eqn += fv::fvm::Sp(sp, epsilon_);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        if (wall_.nMaskedCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        if (foundation_)
            boundEpsilon13();
        else
            bound(epsilon_, epsilonMin_);
    }

    limitWallProduction(P, G);

    // Reynolds-stress equation.
    {
        const auto D = stressDiffusivity("DREff", Cs_, epsilon_, true);
        fv::FvMatrix<SymmTensor> eqn = transportMatrixR(D);
        Array<scalar> sp(nc);
        Array<SymmTensor> su(nc);
        stressSources(gradU, P, G, sp, su);
        eqn += fv::fvm::Sp(sp, R_);
        eqn.addSource(su, 1);
        relaxR(eqn, finalIter);
        solveR(eqn, finalIter);
    }
    boundNormalStress();
    updateK();
    if (ssg_) {
        bound(k_, kMin_);
    }
    correctNut();
    correctWallShearStress();
}

void ReynoldsStress::appendROldTime(std::vector<io::FieldData>& out, std::size_t rIndex) const {
    // With a backward or Crank-Nicolson ddt OpenFOAM also writes R_0.
    const fv::DdtScheme::Kind k = schemes_.ddt("ddt(" + R_.name() + ")").kind;
    if ((k == fv::DdtScheme::Kind::backward || k == fv::DdtScheme::Kind::CrankNicolson) && R_.nOldTimes() >= 1)
        out.push_back(solvers::toOldTimeFieldData(R_, out[rIndex]));
}

std::vector<io::FieldData> LRR::writeData() const {
    std::vector<io::FieldData> out{solvers::toFieldData(nut_, nutData_), solvers::toFieldData(R_, RData_),
                                   solvers::toFieldData(epsilon_, epsData_),
                                   solvers::toFieldData(k_, solvers::dimensions(0, 2, -2))};
    appendROldTime(out, 1);
    return out;
}

// ================================================== DeardorffDiffStress

DeardorffDiffStress::DeardorffDiffStress(const ModelContext& mc, const io::TurbulenceProperties& props)
    : ReynoldsStress(mc, props.coeffs, "DeardorffDiffStress"),
      eps_(mc.U.context(), "epsilon", scalar(0), "calculated") {
    const std::string model = type();
    const io::Dictionary& les = props.dict.subDict("LES");
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
    Cm_ = coeff(props.coeffs, "Cm", Cm_);
    Ce_ = coeff(props.coeffs, "Ce", Ce_);
    // v2412 and v2606: epsilon() is LESModel's, with its own Ce (default 1.048).
    CeEpsilon_ = io::v2412Dialect() ? coeff(les, "Ce", scalar(1.048)) : Ce_;
    Cs_ = coeff(props.coeffs, "Cs", Cs_);
    // OpenFOAM 13 LESModel: kMin defaults to small (DBL_EPSILON).
    if (io::foundationDialect() && sizeof(scalar) == 8) kMin_ = std::numeric_limits<double>::epsilon();
    kMin_ = coeff(les, "kMin", kMin_);
    les_ = les;
    delta_.assign(lesDelta(mc, les, model));
    if (les.get<std::string>("delta") == "vanDriest") vanDriest_ = std::make_unique<VanDriestDelta>(mc, les, model);
    readNutWallFunctions(model);
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(mc.U.context().patches().size(), false), {}, foundation_);
    boundNormalStress();
    updateK();
}

void DeardorffDiffStress::meshMoved() {
    EddyViscosity::meshMoved();
    delta_.assign(lesDelta(mc_, les_, type()));
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, type());
}

DeardorffDiffStress::~DeardorffDiffStress() = default;

void DeardorffDiffStress::updateEpsilon() {
    const fv::FvView v = k_.context().view();
    const scalar Ce = CeEpsilon_, small = foundation_ ? scalar(DBL_EPSILON) : kSmall;  // the delta's boundary value
    const scalar* d = delta_.data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    scalar* ei = eps_.internal().data();
    scalar* eb = eps_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ei[c] = Ce * ki[c] * std::sqrt(ki[c]) / d[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { eb[b] = v.boundaryActive[b] != 0 ? Ce * kb[b] * std::sqrt(kb[b]) / small : scalar(0); });
    // Decomposed OpenFOAM 13/14 runs: the LES delta's boundary values,
    // processor patches included, stay those of its construction (small:
    // the deltas set only the cells), so epsilon = Ce k^1.5/delta has
    // Ce k^1.5/small on the processor faces, k there being the
    // neighbour's. (ESI's deltas correct their boundary conditions.)
    const Array<label> slots = foundation_ ? processorGhostSlots() : Array<label>();
    if (slots.size() == 0) return;
    eps_.thawGhosts();
    eps_.updateGhosts();
    k_.updateGhosts();
    const label* sl = slots.data();
    const scalar* kg = k_.internal().data();
    scalar* eg = eps_.internal().data();
    parallel_for(
        slots.size(), VELA_LAMBDA(label j) {
            const label g = sl[j];
            eg[g] = Ce * kg[g] * std::sqrt(kg[g]) / small;
        });
    eps_.holdProcessorGhostsAsComputed();
}

void DeardorffDiffStress::correctNut() {
    const fv::FvView v = k_.context().view();
    const scalar Ck = Ck_, small = foundation_ ? scalar(DBL_EPSILON) : kSmall;
    const scalar* d = delta_.data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = Ck * std::sqrt(ki[c]) * d[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? Ck * std::sqrt(kb[b]) * small : scalar(0); });
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void DeardorffDiffStress::stressSources(const Array<Tensor>& gradU, Array<scalar>& sp, Array<SymmTensor>& su) const {
    const Tensor* gu = gradU.data();
    const scalar* d = delta_.data();
    const scalar* ki = k_.internal().data();
    const scalar* ei = eps_.internal().data();
    const SymmTensor* ri = R_.internal().data();
    scalar* s = sp.data();
    SymmTensor* u = su.data();
    const scalar Cm = Cm_;
    const scalar cI = scalar(2.0 / 3.0) * (scalar(1) - Cm / Ce_);
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            const scalar k = ki[c];
            // + fvm::Sp(Cm sqrt(k)/delta, R)
            s[c] = Cm * std::sqrt(k) / d[c];
            // == P + (4/5) k D - ((2/3)(1 - Cm/Ce) I) epsilon
            SymmTensor r = -twoSymm(dotST(ri[c], gu[c]));
            r = r + (scalar(4.0 / 5.0) * k) * symm(gu[c]);
            const scalar ce = cI * ei[c];
            r.xx = r.xx - ce;
            r.yy = r.yy - ce;
            r.zz = r.zz - ce;
            u[c] = r;
        });
}

void DeardorffDiffStress::correct(bool finalIter) {
    // LESModel::correct: a flow-dependent delta (vanDriest) first.
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0) {
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    }
    const label nc = R_.context().nCells();
    const auto gradUf = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    updateEpsilon();
    {
        const auto D = stressDiffusivity("DREff", Cs_, eps_);
        fv::FvMatrix<SymmTensor> eqn = transportMatrixR(D);
        Array<scalar> sp(nc);
        Array<SymmTensor> su(nc);
        stressSources(gradUf.internal(), sp, su);
        eqn += fv::fvm::Sp(sp, R_);
        eqn.addSource(su, 1);
        relaxR(eqn, finalIter);
        solveR(eqn, finalIter);
    }
    boundNormalStress();
    updateK();
    correctNut();
}

std::vector<io::FieldData> DeardorffDiffStress::writeData() const {
    // (OpenFOAM's DeardorffDiffStress writes no k.)
    std::vector<io::FieldData> out{solvers::toFieldData(nut_, nutData_), solvers::toFieldData(R_, RData_)};
    appendROldTime(out, 1);
    return out;
}

}  // namespace vela::models
