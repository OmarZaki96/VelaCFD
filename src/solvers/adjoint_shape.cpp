// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// adjointShapeOptimizationFoam (OpenFOAM v1912): simpleFoam with a porosity
// alpha (the blockage Sp(alpha, U)) driven by the sensitivity Ua & U of the
// adjoint flow (Ua, pa, phia), which is solved after each primal iteration.
#include <ostream>
#include <utility>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Zero the cells next to the faces [start, start + n) (OpenFOAM zeroCells
// on a patch's faceCells).
void zeroPatchCells(const fv::FvView v, label start, label n, scalar* s, Vec3* u) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = v.m.owner[start + i];
            if (s) s[c] = 0;
            if (u) u[c] = Vec3{};
        });
}

// alpha += r (min(max(alpha + lambda (Ua & U), 0), alphaMax) - alpha), on
// n values.
void updateAlpha(label n, scalar r, scalar lambda, scalar alphaMax, const Vec3* U, const Vec3* Ua, scalar* a) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar t = minS(maxS(a[i] + lambda * dot(Ua[i], U[i]), scalar(0)), alphaMax);
            a[i] += r * (t - a[i]);
        });
}

// alpha = lambda max(Ua & U, 0).
void initialAlpha(label n, scalar lambda, const Vec3* U, const Vec3* Ua, scalar* a) {
    parallel_for(n, VELA_LAMBDA(label i) { a[i] = lambda * maxS(dot(Ua[i], U[i]), scalar(0)); });
}

// (grad(Ua) & U)_i = sum_j d_i Ua_j U_j.
void transposeConvection(label n, const Tensor* g, const Vec3* U, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const Tensor& t = g[c];
            const Vec3& u = U[c];
            out[c] = Vec3{t.xx * u.x + t.xy * u.y + t.xz * u.z, t.yx * u.x + t.yy * u.y + t.yz * u.z,
                          t.zx * u.x + t.zy * u.y + t.zz * u.z};
        });
}

void negate(label n, const scalar* a, scalar* b) {
    parallel_for(n, VELA_LAMBDA(label f) { b[f] = -a[f]; });
}

}  // namespace

AdjointShapeSolver::AdjointShapeSolver(const std::string& caseDir, std::ostream& log) : SimpleSolver(caseDir, log) {
    porous_ = true;  // the predictor is always solved, no SIMPLEC
    const fv::FvContext& ctx = *ctx_;
    log_ << "Reading field pa\n\n";
    padata_ = case_.readField("pa", startTimeName_);
    pa_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, padata_));
    log_ << "Reading field Ua\n\n";
    Uadata_ = case_.readField("Ua", startTimeName_);
    Ua_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, Uadata_));
    log_ << "Reading/calculating face flux field phia\n\n";
    if (case_.hasField("phia", startTimeName_)) {
        phia_ =
            std::make_unique<fv::surfaceScalarField>(makeSurfaceField(ctx, case_.readField("phia", startTimeName_)));
    } else {
        phia_ = std::make_unique<fv::surfaceScalarField>(*ctx_, "phia");
        phia_->values() = fv::fvc::flux(*Ua_).values().clone();
    }
    ctx_->registry().add(*pa_);
    ctx_->registry().add(*Ua_);
    ctx_->registry().add(*phia_);
    if (pa_->needReference())
        io::refuse("pa", "adjointShapeOptimizationFoam with a pa that needs a reference level is not implemented");

    // lambda and alphaMax from transportProperties.
    lambda_ = fv::options_detail::readDimensionedScalar(transportProps_->dict, "lambda");
    alphaMax_ = fv::options_detail::readDimensionedScalar(transportProps_->dict, "alphaMax");
    // OpenFOAM's setRefCell for p and pa reads pRefCell/pRefValue (and
    // paRefCell/paRefValue) only when a reference level is needed; they are
    // accepted here as unused.
    if (const io::Dictionary* sd = case_.fvSolution().findDict("SIMPLE")) {
        for (const char* k : {"pRefCell", "pRefValue", "paRefCell", "paRefValue"})
            if (sd->found(k)) (void)sd->get<double>(k);
    }

    // The cells next to the patch "inlet" keep alpha = 0.
    label inlet = -1;
    for (label i = 0; i < static_cast<label>(ctx.patches().size()); ++i)
        if (ctx.patches()[i].name == "inlet") inlet = i;
    if (inlet < 0) throw std::runtime_error("adjointShapeOptimizationFoam: the mesh has no patch 'inlet'");
    inletPatch_ = inlet;

    if (case_.hasField("alpha", startTimeName_)) {
        alpha_ =
            std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, case_.readField("alpha", startTimeName_)));
    } else {
        alpha_ = std::make_unique<fv::volScalarField>(ctx, "alpha", scalar(0), "calculated");
        initialAlpha(ctx.nCells(), lambda_, U_->internal().data(), Ua_->internal().data(), alpha_->internal().data());
        initialAlpha(ctx.view().nActiveBoundaryFaces, lambda_, U_->boundary().data(), Ua_->boundary().data(),
                     alpha_->boundary().data());
    }
    zeroInletCells(alpha_->internal().data(), nullptr);
    ctx_->registry().add(*alpha_);
    reportNotices(false);
}

AdjointShapeSolver::~AdjointShapeSolver() {
    ctx_->registry().remove("alpha");
    ctx_->registry().remove("phia");
    ctx_->registry().remove("Ua");
    ctx_->registry().remove("pa");
}

void AdjointShapeSolver::zeroInletCells(scalar* s, Vec3* u) const {
    const auto& p = ctx_->patches()[inletPatch_];
    if (p.size > 0) zeroPatchCells(ctx_->view(), p.start, p.size, s, u);
}

void AdjointShapeSolver::beginIteration() {
    // pa's previous iteration, for its field relaxation (OpenFOAM's
    // simpleControl stores it for every relaxed field).
    paPrevIter_ = pa_->internal().clone();
    paPrevIterBoundary_ = pa_->boundary().clone();
    const double r = fv::relaxFactor(case_.fvSolution(), "fields", "alpha", false);
    if (r < 0) throw std::runtime_error("fvSolution: relaxationFactors/fields has no factor for alpha");
    const scalar rs = static_cast<scalar>(r);
    updateAlpha(ctx_->nCells(), rs, lambda_, alphaMax_, U_->internal().data(), Ua_->internal().data(),
                alpha_->internal().data());
    updateAlpha(ctx_->view().nActiveBoundaryFaces, rs, lambda_, alphaMax_, U_->boundary().data(),
                Ua_->boundary().data(), alpha_->boundary().data());
    zeroInletCells(alpha_->internal().data(), nullptr);
}

fv::fvVectorMatrix AdjointShapeSolver::momentumStress(fv::volVectorField& U) {
    fv::fvVectorMatrix M = turbulence_->divDevReff(U);
    M += fv::fvm::Sp(alpha_->internal(), U);
    return M;
}

void AdjointShapeSolver::updateDerivedVelocity() {
    fv::volVectorField& Ua = *Ua_;
    const label nc = ctx_->nCells();
    // fvm::div(-phi, Ua) - (grad(Ua) & U) + divDevReff(Ua) + Sp(alpha, Ua).
    fv::surfaceScalarField negPhi(*ctx_, "(-phi)");
    negate(ctx_->nFaces(), phi_->values().data(), negPhi.values().data());
    const fv::DivScheme ds = schemes_.div("div(-phi," + Ua.name() + ")");
    const fv::GradScheme gUa = schemes_.grad("grad(" + Ua.name() + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gUa : schemes_.grad(ds.interp.gradName);
    Array<Vec3> atc(nc);
    {
        const auto g = fv::fvc::grad(Ua, gUa);
        transposeConvection(nc, g.internal().data(), U_->internal().data(), atc.data());
        zeroInletCells(nullptr, atc.data());
    }
    fv::fvVectorMatrix M = fv::fvm::div(negPhi, Ua, ds, dg);
    M.addSource(atc, 1);
    M += turbulence_->divDevReff(Ua);
    M += fv::fvm::Sp(alpha_->internal(), Ua);
    const double r = fv::relaxFactor(case_.fvSolution(), "equations", Ua.name(), false);
    if (r > 0) M.relax(static_cast<scalar>(r));
    fvOptions_->constrain(M);

    // The adjoint SIMPLE corrector: the primal corrector on (Ua, pa, phia),
    // with HbyAa a copy of Ua (no constrainHbyA) and no SIMPLEC.
    std::swap(U_, Ua_);
    std::swap(p_, pa_);
    std::swap(phi_, phia_);
    std::swap(pPrevIter_, paPrevIter_);
    std::swap(pPrevIterBoundary_, paPrevIterBoundary_);
    hbyaCopiesVelocity_ = true;
    try {
        solveMomentum(M, false);
        PressureCorrectorOptions o;
        o.nNonOrthCorr = case_.fvSolution().findDict("SIMPLE")
                             ? case_.fvSolution().findDict("SIMPLE")->getOrDefault<label>("nNonOrthogonalCorrectors", 0)
                             : 0;
        correctPressure(M, o);
    } catch (...) {
        hbyaCopiesVelocity_ = false;
        std::swap(U_, Ua_);
        std::swap(p_, pa_);
        std::swap(phi_, phia_);
        std::swap(pPrevIter_, paPrevIter_);
        std::swap(pPrevIterBoundary_, paPrevIterBoundary_);
        throw;
    }
    hbyaCopiesVelocity_ = false;
    std::swap(U_, Ua_);
    std::swap(p_, pa_);
    std::swap(phi_, phia_);
    std::swap(pPrevIter_, paPrevIter_);
    std::swap(pPrevIterBoundary_, paPrevIterBoundary_);
}

void AdjointShapeSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*pa_, padata_));
    data.push_back(toFieldData(*Ua_, Uadata_));
    data.push_back(toFieldData(*phia_, dimensions(0, 3, -1)));
    data.push_back(toFieldData(*alpha_, dimensions(0, 0, -1)));
}

const fv::volScalarField* AdjointShapeSolver::findExtraScalarField(const std::string& name) const {
    if (name == "pa") return pa_.get();
    if (name == "alpha") return alpha_.get();
    return nullptr;
}

}  // namespace vela::solvers
