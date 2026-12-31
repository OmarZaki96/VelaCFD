// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Maxwell laminar (viscoelastic) model, as OpenFOAM v1912's
// laminarModels::Maxwell: the polymer stress sigma has its own transport
// equation and enters the momentum equation explicitly, with an implicit
// laplacian of the total (solvent + polymer) viscosity nu + nuM balanced by
// an explicit div(nuM grad(U)) for stability.
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

namespace {

// "nuM 0.002;", "nuM [0 2 -1 0 0 0 0] 0.002;" or "nuM nuM [..] 0.002;"
scalar dimensionedCoeff(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream())
        throw std::runtime_error("laminar model Maxwell: coefficient " + key + " not found in MaxwellCoeffs");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error("laminar model Maxwell: cannot read a value for " + key);
}

VELA_HD inline Tensor full(const SymmTensor& s) { return Tensor{s.xx, s.xy, s.xz, s.xy, s.yy, s.yz, s.xz, s.yz, s.zz}; }

// st & t
VELA_HD inline Tensor dotST(const SymmTensor& a, const Tensor& t) {
    return Tensor{a.xx * t.xx + a.xy * t.yx + a.xz * t.zx, a.xx * t.xy + a.xy * t.yy + a.xz * t.zy,
                  a.xx * t.xz + a.xy * t.yz + a.xz * t.zz, a.xy * t.xx + a.yy * t.yx + a.yz * t.zx,
                  a.xy * t.xy + a.yy * t.yy + a.yz * t.zy, a.xy * t.xz + a.yy * t.yz + a.yz * t.zz,
                  a.xz * t.xx + a.yz * t.yx + a.zz * t.zx, a.xz * t.xy + a.yz * t.yy + a.zz * t.zy,
                  a.xz * t.xz + a.yz * t.yz + a.zz * t.zz};
}

// t + t^T
VELA_HD inline SymmTensor twoSymm(const Tensor& t) {
    return {2 * t.xx, t.xy + t.yx, t.xz + t.zx, 2 * t.yy, t.yz + t.zy, 2 * t.zz};
}

// nu*dev2(T(g)), dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor nuDev2T(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

}  // namespace

struct LaminarMaxwell::Impl {
    scalar nuM = 0;
    scalar lambda = 1;
    io::FieldData sigmaData;
    fv::VolField<SymmTensor> sigma;
    fv::volScalarField nu0;  // nu + nuM

    Impl(const ModelContext& mc, const io::Dictionary& coeffs)
        : nuM(dimensionedCoeff(coeffs, "nuM")),
          lambda(dimensionedCoeff(coeffs, "lambda")),
          sigmaData(mc.caseRef.readField(mc.fieldName("sigma"), mc.startTime)),
          sigma(solvers::makeVolField<SymmTensor>(mc.U.context(), sigmaData)),
          nu0(mc.U.context(), "(nu+nuM)", scalar(0), "calculated") {
        sigmaData.name = mc.fieldName("sigma");
        // A restart with a backward ddt: OpenFOAM wrote sigma's old time as
        // sigma_0 and reads it back.
        if (mc.caseRef.hasField(sigmaData.name + "_0", mc.startTime))
            solvers::seedOldTime(sigma, mc.caseRef.readField(sigmaData.name + "_0", mc.startTime));
        // Crank-Nicolson: the scheme's state ddt0(sigma).
        const std::string d0 = "ddt0(" + sigmaData.name + ")";
        if (mc.caseRef.hasField(d0, mc.startTime)) {
            std::vector<SymmTensor> c, b;
            solvers::readCellFieldValues<SymmTensor>(mc.U.context(), mc.caseRef.readField(d0, mc.startTime), c, b);
            Array<SymmTensor> ca, ba;
            ca.assign(c);
            ba.assign(b);
            sigma.setCrankNicolsonRestart(std::move(ca), std::move(ba));
        }
    }
};

LaminarMaxwell::LaminarMaxwell(const ModelContext& mc, const io::Dictionary& coeffs)
    : LaminarStokes(mc), impl_(std::make_unique<Impl>(mc, coeffs)) {
    if (coeffs.found("modes"))
        io::refuse("laminarModel", "Maxwell with several modes (the `modes` list) is not supported yet");
    // The momentum stress terms are Gauss linear (OpenFOAM reads each from
    // divSchemes and stops without it).
    for (const std::string& k : {std::string("div((nuM*grad(U)))"), "div(" + impl_->sigma.name() + ")",
                                 std::string("div((nu*dev2(T(grad(U)))))")}) {
        const std::string e = schemes_.entry("divSchemes", k);
        if (e != "Gauss linear")
            io::refuse("divSchemes", "Maxwell: divSchemes " + k + " '" + e + "' is not implemented (Gauss linear)");
    }
    // Registered, as OpenFOAM's: function objects (residuals, sets) find it.
    impl_->sigma.context().registry().add(impl_->sigma);
}

LaminarMaxwell::~LaminarMaxwell() { impl_->sigma.context().registry().remove(impl_->sigma.name()); }

void LaminarMaxwell::storeOldTimes() { impl_->sigma.storeOldTime(); }

std::vector<io::FieldData> LaminarMaxwell::writeData() const {
    std::vector<io::FieldData> out{solvers::toFieldData(impl_->sigma, impl_->sigmaData)};
    // With a backward or Crank-Nicolson ddt OpenFOAM also writes the old
    // time (sigma_0).
    const fv::DdtScheme::Kind k = schemes_.ddt("ddt(" + impl_->sigma.name() + ")").kind;
    if ((k == fv::DdtScheme::Kind::backward || k == fv::DdtScheme::Kind::CrankNicolson) &&
        impl_->sigma.nOldTimes() >= 1)
        out.push_back(solvers::toOldTimeFieldData(impl_->sigma, out[0]));
    // With Crank-Nicolson, its state ddt0(sigma) (per-time dimensions).
    if (const auto& cn = impl_->sigma.crankNicolsonState(); cn.steps > 0) {
        io::DimensionSet d = out[0].dimensions;
        d.exponents[2] -= 1;
        out.push_back(solvers::cellFieldData<SymmTensor>(impl_->sigma.context(), "ddt0(" + impl_->sigma.name() + ")", d,
                                                         cn.ddt0.toHost(), cn.ddt0Boundary.toHost()));
    }
    return out;
}

fv::fvVectorMatrix LaminarMaxwell::divDevReff(fv::volVectorField& U) const {
    const fv::FvContext& ctx = U.context();
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const auto gradUp = fv::fvc::gradShared(U, gs);
    const fv::volTensorField& gradU = *gradUp;

    const label nc = ctx.nCells(), nb = ctx.view().nActiveBoundaryFaces;
    const scalar nuM = impl_->nuM, nuC = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const SymmTensor* si = impl_->sigma.internal().data();
    const SymmTensor* sb = impl_->sigma.boundary().data();

    fv::volTensorField nuMGrad(ctx, "(nuM*grad(U))", fv::volTensorField::Unset{}, "calculated");
    fv::volTensorField sig(ctx, impl_->sigma.name(), fv::volTensorField::Unset{}, "calculated");
    fv::volTensorField tau(ctx, "(nu*dev2(T(grad(U))))", fv::volTensorField::Unset{}, "calculated");
    fv::volScalarField& nu0 = impl_->nu0;
    {
        Tensor* ai = nuMGrad.internal().data();
        Tensor* ab = nuMGrad.boundary().data();
        Tensor* bi = sig.internal().data();
        Tensor* bb = sig.boundary().data();
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        scalar* ni = nu0.internal().data();
        scalar* nbv = nu0.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nuC;
                ai[c] = nuM * gi[c];
                bi[c] = full(si[c]);
                ti[c] = nuDev2T(nu, gi[c]);
                ni[c] = nu + nuM;
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const scalar nu = vf ? vf[b] : nuC;
                ab[b] = nuM * gb[b];
                bb[b] = full(sb[b]);
                tb[b] = nuDev2T(nu, gb[b]);
                nbv[b] = nu + nuM;
            });
    }
    nuMGrad.updateGhosts();
    sig.updateGhosts();
    tau.updateGhosts();
    nu0.updateGhosts();
    const auto d1 = fv::fvc::div(nuMGrad);
    const auto d2 = fv::fvc::div(sig);
    const auto d3 = fv::fvc::div(tau);

    Array<Vec3> F(nc);
    {
        const Vec3* a = d1.internal().data();
        const Vec3* b = d2.internal().data();
        const Vec3* c3 = d3.internal().data();
        Vec3* f = F.data();
        parallel_for(nc, VELA_LAMBDA(label c) { f[c] = (a[c] + b[c]) - c3[c]; });
    }
    fv::fvVectorMatrix M = -fv::fvm::laplacian(nu0, U, schemes_.laplacian("laplacian((nu+nuM)," + U.name() + ")"), gs);
    // F - fvm::laplacian(nu0, U): F goes to the left-hand side.
    M.addSource(F, -1);
    return M;
}

void LaminarMaxwell::correct(bool finalIter) {
    fv::VolField<SymmTensor>& sigma = impl_->sigma;
    const fv::FvContext& ctx = sigma.context();
    const label nc = ctx.nCells();
    const auto gradUf = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Tensor* gu = gradUf.internal().data();

    const scalar rLambda = scalar(1) / impl_->lambda;
    const scalar nuMrL = impl_->nuM * rLambda;
    // P = twoSymm(sigma & grad(U)) - (nuM rLambda) twoSymm(grad(U))
    Array<SymmTensor> P(nc);
    {
        const SymmTensor* s = sigma.internal().data();
        SymmTensor* p = P.data();
        parallel_for(nc, VELA_LAMBDA(label c) { p[c] = twoSymm(dotST(s[c], gu[c])) - nuMrL * twoSymm(gu[c]); });
    }

    const std::string n = sigma.name();
    const fv::DivScheme ds = schemes_.div("div(" + phi_.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    fv::FvMatrix<SymmTensor> eqn = fv::fvm::div(phi_, sigma, ds, gs);
    if (svc_.transient()) {
        eqn += fv::fvm::ddt(sigma, static_cast<scalar>(svc_.deltaT()), schemes_.ddt("ddt(" + n + ")"),
                            static_cast<scalar>(svc_.deltaT0()));
    }
    eqn += fv::fvm::Sp(rLambda, sigma);
    eqn.addSource(P, 1);
    svc_.addSources(eqn);

    const double alpha = fv::relaxFactor(svc_.fvSolution(), "equations", n, finalIter);
    if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
    svc_.constrain(eqn);
    svc_.logSolve(eqn.solve(svc_.linearSolver(finalIter ? n + "Final" : n)));
    svc_.correctField(sigma);
}

}  // namespace vela::models
