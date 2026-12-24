// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// adjointOptimisationFoam: the adjoint Spalart-Allmaras model (OpenFOAM
// v1912's adjointSpalartAllmaras: the adjoint turbulence variable nuaTilda,
// its contributions to the adjoint momentum equation and boundary
// conditions, and to the shape sensitivities) and the adjoint eikonal
// equation of the wall distance (adjointEikonalSolver).
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/adjoint_optimisation.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

constexpr scalar small = 1e-15;  // OpenFOAM SMALL

Vec3 unitNormal(const FvMeshView& m, label f) { return m.Sf[f] / m.magSf[f]; }

Tensor skew(const Tensor& t) {
    return {0, scalar(0.5) * (t.xy - t.yx), scalar(0.5) * (t.xz - t.zx), scalar(0.5) * (t.yx - t.xy),
            0, scalar(0.5) * (t.yz - t.zy), scalar(0.5) * (t.zx - t.xz), scalar(0.5) * (t.zy - t.yz),
            0};
}
scalar magT(const Tensor& t) { return std::sqrt(magSqr(t)); }
// A & B
Tensor innerTT(const Tensor& a, const Tensor& b) {
    return {a.xx * b.xx + a.xy * b.yx + a.xz * b.zx, a.xx * b.xy + a.xy * b.yy + a.xz * b.zy,
            a.xx * b.xz + a.xy * b.yz + a.xz * b.zz, a.yx * b.xx + a.yy * b.yx + a.yz * b.zx,
            a.yx * b.xy + a.yy * b.yy + a.yz * b.zy, a.yx * b.xz + a.yy * b.yz + a.yz * b.zz,
            a.zx * b.xx + a.zy * b.yx + a.zz * b.zx, a.zx * b.xy + a.zy * b.yy + a.zz * b.zy,
            a.zx * b.xz + a.zy * b.yz + a.zz * b.zz};
}
scalar sqrS(scalar x) { return x * x; }
scalar pow3(scalar x) { return x * sqrS(x); }
scalar pow4(scalar x) { return sqrS(sqrS(x)); }
scalar pow5(scalar x) { return x * pow4(x); }
scalar pow6(scalar x) { return pow3(sqrS(x)); }
scalar pos(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }
scalar neg(scalar x) { return x < 0 ? scalar(1) : scalar(0); }

// Whether boundary face b (index into the boundary arrays) carries values.
std::vector<char> activeBoundary(const fv::FvContext& ctx) {
    const label nIF = ctx.view().m.nInternalFaces;
    std::vector<char> a(static_cast<std::size_t>(ctx.view().nBoundaryFaces), 0);
    for (const auto& p : ctx.patches()) {
        if (p.type == "empty") continue;
        for (label i = 0; i < p.size; ++i) a[p.start - nIF + i] = 1;
    }
    return a;
}

// Values of a field over cells then boundary faces.
template <class T>
std::vector<T> gather(const fv::VolField<T>& f) {
    const fv::FvContext& ctx = f.context();
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces;
    std::vector<T> v(static_cast<std::size_t>(nc + nb), T{});
    mem::synchronize();
    const auto act = activeBoundary(ctx);
    for (label c = 0; c < nc; ++c) v[c] = f.internal().data()[c];
    for (label b = 0; b < nb; ++b)
        if (act[b]) v[nc + b] = f.boundary().data()[b];
    return v;
}

// A calculated field holding the values (cells then boundary faces).
template <class T>
fv::VolField<T> scatter(const fv::FvContext& ctx, const std::string& name, const std::vector<T>& v) {
    fv::VolField<T> f(ctx, name, T{}, "calculated");
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces;
    mem::synchronize();
    const auto act = activeBoundary(ctx);
    for (label c = 0; c < nc; ++c) f.internal().data()[c] = v[c];
    for (label b = 0; b < nb; ++b)
        if (act[b]) f.boundary().data()[b] = v[nc + b];
    f.updateGhosts();
    return f;
}

// Decomposed runs: pins the processor ghosts of f to the neighbouring
// processor's value(c) of its cells (other ghosts keep their exchanged
// values). False when the mesh has no processor faces.
template <class T, class Fn>
bool processorGhostsPinned(const fv::FvContext& ctx, const PolyMesh& pm, const fv::VolField<T>& f, Fn value) {
    const FvMesh& fvm = ctx.mesh();
    const label nc = ctx.nCells(), nG = ctx.nGhosts();
    if (nG == 0) return false;
    fv::VolField<T> v(ctx, "ghostValues", T{}, "calculated");
    mem::synchronize();
    for (label c = 0; c < nc; ++c) v.internal().data()[c] = value(c);
    v.updateGhosts();
    mem::synchronize();
    const std::vector<label>& polyFace = fvm.polyFaces();
    std::vector<T> ghosts(static_cast<std::size_t>(nG));
    for (label g = 0; g < nG; ++g) {
        const label pf = polyFace[static_cast<std::size_t>(fvm.nPolyInternalFaces() + g)];
        bool proc = false;
        for (const Patch& pp : pm.patches)
            if (pf >= pp.start && pf < pp.start + pp.size) {
                proc = pp.type == "processor";
                break;
            }
        ghosts[static_cast<std::size_t>(g)] = proc ? v.internal().data()[nc + g] : f.internal().data()[nc + g];
    }
    ctx.pinGhosts(f.internal().data(), 0, ghosts);
    const_cast<fv::VolField<T>&>(f).updateGhosts();
    return true;
}

// adjointInletNuaTilda, adjointOutletNuaTilda, adjointFarFieldNuaTilda and
// v2412's adjointOutletNuaTildaFlux.
class AdjointNuaTildaPatchField : public fv::MixedPatchField<scalar> {
public:
    enum class Kind { inlet, outlet, farField, outletFlux };
    AdjointNuaTildaPatchField(const fv::FvContext& ctx, label patchi, const fv::PatchFieldSpec<scalar>& spec,
                              const AdjointOptimisationSolver& s, Kind kind, std::string typeName)
        : fv::MixedPatchField<scalar>(ctx, patchi, fv::MixedPatchField<scalar>::Kind::fixedValue, spec,
                                      std::move(typeName)),
          s_(s),
          kind_(kind) {}
    void updateCoeffs(const fv::PatchUpdateArgs&) override {
        if (size_ == 0) return;
        Array<scalar>& rv = refValue();
        mem::synchronize();
        if (kind_ == Kind::inlet || kind_ == Kind::outletFlux)
            for (label i = 0; i < size_; ++i) rv.data()[i] = 0;
        else
            s_.adjointOutletNuaTildaValue(patchi_, kind_ == Kind::farField, rv.data());
    }
    bool batchableEvaluate() const override { return false; }
    // adjointInletNuaTilda: valueInternalCoeffs one, valueBoundaryCoeffs zero;
    // adjointFarFieldNuaTilda: the same where the primal flow enters.
    // adjointOutletNuaTildaFlux: value zero and every coefficient zero.
    void valueInternalCoeffs(scalar* out) const override {
        if (kind_ == Kind::outletFlux) {
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
            return;
        }
        if (kind_ == Kind::outlet) return fv::MixedPatchField<scalar>::valueInternalCoeffs(out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i)
            out[bstart_ + i] = (kind_ == Kind::inlet || phi[i] < 0) ? scalar(1) : scalar(0);
    }
    void valueBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (kind_ == Kind::outletFlux) {
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
            return;
        }
        if (kind_ == Kind::outlet) return fv::MixedPatchField<scalar>::valueBoundaryCoeffs(internal, boundary, out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i)
            out[bstart_ + i] = (kind_ == Kind::inlet || phi[i] < 0) ? scalar(0) : boundary[bstart_ + i];
    }
    void gradientInternalCoeffs(scalar* out) const override {
        if (kind_ != Kind::outletFlux) return fv::MixedPatchField<scalar>::gradientInternalCoeffs(out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
    }
    void gradientBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (kind_ != Kind::outletFlux)
            return fv::MixedPatchField<scalar>::gradientBoundaryCoeffs(internal, boundary, out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
    }

private:
    const AdjointOptimisationSolver& s_;
    Kind kind_;
};

// Per-face quantities of the Spalding wall-function adjoint terms
// (adjointWallVelocity::manipulateMatrix and the wall-function part of
// adjointSpalartAllmaras::distanceSensitivities).
struct SpaldingFace {
    label cell;
    Vec3 Uc, tf;
    scalar vtau, uPlus, yPlus, auxA;
};

std::vector<SpaldingFace> spaldingFaces(const FvMeshView& m, label start, label size, const Vec3* Ui, const Vec3* Ub,
                                        const scalar* nuEffB, const scalar* yB, scalar nu, scalar kappa, scalar E) {
    std::vector<SpaldingFace> out(static_cast<std::size_t>(size));
    const label nIF = m.nInternalFaces;
    for (label i = 0; i < size; ++i) {
        const label f = start + i, b = f - nIF, c = m.owner[f];
        const Vec3 nf = unitNormal(m, f);
        SpaldingFace& w = out[i];
        w.cell = c;
        w.Uc = Ui[c];
        const Vec3 Uc_t = w.Uc - dot(w.Uc, nf) * nf;
        w.tf = Uc_t / mag(Uc_t);
        const scalar magGradU = mag((Ub[b] - Ui[c]) * m.deltaCoeffs[f]);
        w.vtau = std::sqrt(nuEffB[b] * magGradU);
        w.uPlus = mag(w.Uc) / w.vtau;
        w.yPlus = yB[b] * w.vtau / nu;
        const scalar kUu = std::min(kappa * w.uPlus, scalar(50));
        w.auxA = (kappa / E) * (std::exp(kUu) - 1 - kUu - scalar(0.5) * kUu * kUu);
    }
    return out;
}

}  // namespace

// ---- set-up ------------------------------------------------------------------------

void AdjointOptimisationSolver::saRead(const io::Dictionary& ar) {
    primalSA_ = dynamic_cast<const models::SpalartAllmaras*>(turbulence_.get());
    if (!primalSA_)
        io::refuse("adjointSpalartAllmaras", "adjointSpalartAllmaras with a primal model other than SpalartAllmaras");
    sa_ = std::make_unique<AdjointSA>();
    AdjointSA& a = *sa_;
    const io::Dictionary* cd = ar.findDict("adjointSpalartAllmarasCoeffs");
    if (cd) {
        a.sigmaNut = cd->getOrDefault<scalar>("sigmaNut", a.sigmaNut);
        a.kappa = cd->getOrDefault<scalar>("kappa", a.kappa);
        a.Cb1 = cd->getOrDefault<scalar>("Cb1", a.Cb1);
        a.Cb2 = cd->getOrDefault<scalar>("Cb2", a.Cb2);
        a.Cw2 = cd->getOrDefault<scalar>("Cw2", a.Cw2);
        a.Cw3 = cd->getOrDefault<scalar>("Cw3", a.Cw3);
        a.Cv1 = cd->getOrDefault<scalar>("Cv1", a.Cv1);
        a.Cs = cd->getOrDefault<scalar>("Cs", a.Cs);
    }
    a.Cw1 = a.Cb1 / sqrS(a.kappa) + (scalar(1.0) + a.Cb2) / a.sigmaNut;
    // The adjoint production mask: ATCModel::createLimiter on the coefficient
    // dictionary (zeroGradient, zero in the cells next to zeroATCPatchTypes).
    const bool limit = cd ? cd->getOrDefault<bool>("limitAdjointProduction", true) : true;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces;
    std::vector<scalar> cells(static_cast<std::size_t>(nc), 1), bvals(static_cast<std::size_t>(nb), 1);
    if (limit && cd) cells = computeAtcLimiter(*cd, &bvals);
    a.mask.assign(static_cast<std::size_t>(nc + nb), 1);
    for (label c = 0; c < nc; ++c) a.mask[c] = cells[c];
    for (label b = 0; b < nb; ++b) a.mask[nc + b] = bvals[b];
    adjMomentumBCSource_.assign(static_cast<std::size_t>(nb), Vec3{});
}

void AdjointOptimisationSolver::saReadFields() {
    const fv::FvContext& ctx = *ctx_;
    // <base><suffix> if that file exists, else the base file, renamed.
    const std::string nuaName = "nuaTilda" + fieldSuffix_;
    nuaData_ = case_.readField(!fieldSuffix_.empty() && case_.hasField(nuaName, startTimeName_) ? nuaName : "nuaTilda",
                               startTimeName_);
    nuaData_.name = nuaName;
    tagAdjointSolverName(nuaData_);
    io::FieldData conv = nuaData_;
    for (auto& pd : conv.patches)
        if (pd.type == "adjointInletNuaTilda" || pd.type == "adjointOutletNuaTilda" ||
            pd.type == "adjointFarFieldNuaTilda" || pd.type == "adjointOutletNuaTildaFlux")
            pd.type = "fixedValue";
    nuaTilda_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, conv));
    for (std::size_t i = 0; i < nuaData_.patches.size(); ++i) {
        const auto& pd = nuaData_.patches[i];
        const label pi = static_cast<label>(i);
        if (pd.type == "adjointOutletFlux")
            io::refuse(pd.type, "patch " + pd.name + ": nuaTilda condition " + pd.type + " is not implemented yet");
        AdjointNuaTildaPatchField::Kind k;
        if (pd.type == "adjointInletNuaTilda")
            k = AdjointNuaTildaPatchField::Kind::inlet;
        else if (pd.type == "adjointOutletNuaTilda")
            k = AdjointNuaTildaPatchField::Kind::outlet;
        else if (pd.type == "adjointFarFieldNuaTilda")
            k = AdjointNuaTildaPatchField::Kind::farField;
        else if (pd.type == "adjointOutletNuaTildaFlux")
            k = AdjointNuaTildaPatchField::Kind::outletFlux;
        else
            continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = nuaName;
        for (double v : nuaData_.patchValues(i, ctx.patches()[i].size)) spec.value.push_back(static_cast<scalar>(v));
        if (spec.value.empty()) spec.value.push_back(0);
        (void)pd.dict.getOrDefault<std::string>("solverName", "");
        nuaTilda_->setPatchField(pi, std::make_unique<AdjointNuaTildaPatchField>(ctx, pi, spec, *this, k, pd.type));
    }
    ctx_->registry().add(*nuaTilda_);
    const double fr = fv::relaxFactor(case_.fvSolution(), "fields", nuaTilda_->name(), false);
    if (fr > 0 && fr != 1) io::refuse("nuaTilda", "field relaxation of nuaTilda");
}

std::vector<scalar> AdjointOptimisationSolver::saNuTilda() const { return gather(primalSA_->nuTilda()); }

std::vector<scalar> AdjointOptimisationSolver::saY() const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces;
    std::vector<scalar> y(static_cast<std::size_t>(nc + nb), 0);
    mem::synchronize();
    const scalar* yc = primalSA_->yCells().data();
    for (label c = 0; c < nc; ++c) y[c] = yc[c];
    const auto& yb = primalSA_->yBoundary();
    for (label b = 0; b < nb && b < static_cast<label>(yb.size()); ++b) y[nc + b] = yb[b];
    return y;
}

void AdjointOptimisationSolver::adjointOutletNuaTildaValue(label patchi, bool farField, scalar* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label b0 = pt.start - m.nInternalFaces;
    const AdjointSA& a = *sa_;
    const scalar* ntb = primalSA_->nuTilda().boundary().data() + b0;
    const scalar nu = turbulence_->nu();
    const Vec3* ub = Up_->boundary().data() + b0;
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* nai = nuaTilda_->internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        if (farField && phib[i] < 0) {
            out[i] = 0;
            continue;
        }
        const Vec3 nf = unitNormal(m, f);
        const scalar nuEff = (ntb[i] + nu) / a.sigmaNut;
        const scalar delta = m.deltaCoeffs[f];
        out[i] = (nuEff * delta * nai[m.owner[f]]) / (dot(ub[i], nf) + nuEff * delta);
    }
}

// ---- primal-based fields -------------------------------------------------------------

void AdjointOptimisationSolver::saUpdatePrimalRelatedFields() {
    AdjointSA& a = *sa_;
    if (!a.primalChanged) return;
    log_ << "Updating primal-based fields of the adjoint turbulence model ...\n";
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces, n = nc + nb;
    const auto act = activeBoundary(ctx);
    const std::vector<Tensor> gU = gather(fv::fvc::grad(*Up_, schemes_.grad("gradUStilda")));
    const std::vector<Tensor> gUp = gather(fv::fvc::grad(*Up_, schemes_.grad("adjointProductionU")));
    a.gradNuTilda = gather(fv::fvc::grad(primalSA_->nuTilda(), schemes_.grad("grad(" + primalName("nuTilda") + ")")));
    const std::vector<scalar> nt = saNuTilda(), y = saY();
    const scalar nu = turbulence_->nu();
    a.gradU.assign(n, Tensor{});
    a.msMult.assign(n, Tensor{});
    a.symmProdU.assign(n, SymmTensor{});
    a.Stilda.assign(n, 0);
    a.r.assign(n, 0);
    a.fw.assign(n, 0);
    a.prodDestr.assign(n, 0);
    a.Cdnut.assign(n, 0);
    a.msMultProc.assign(ctx.nGhosts() > 0 ? static_cast<std::size_t>(nc) : 0, Tensor{});
    const scalar pow3Cv1 = pow3(a.Cv1), pow6Cw3 = pow6(a.Cw3);
    for (label i = 0; i < n; ++i) {
        const bool bnd = i >= nc;
        if (bnd && !act[i - nc]) continue;
        const Tensor g = a.mask[i] * gU[i];
        a.gradU[i] = g;
        const scalar Omega = std::sqrt(2.0) * magT(skew(g));
        const scalar chi = nt[i] / nu;
        const scalar chi3 = pow3(chi);
        const scalar fv1 = chi3 / (chi3 + pow3Cv1);
        const scalar fv2 = scalar(1.0) - chi / (scalar(1.0) + chi * fv1);
        const scalar ky2 = sqrS(a.kappa * y[i]);
        const scalar Stilda = std::max(Omega + fv2 * nt[i] / ky2, a.Cs * Omega);
        a.Stilda[i] = Stilda;
        const scalar r = bnd ? scalar(0) : std::min(nt[i] / (std::max(Stilda, small) * ky2), scalar(10));
        a.r[i] = r;
        const scalar gg = r + a.Cw2 * (pow6(r) - r);
        a.fw[i] = gg * std::pow((scalar(1.0) + pow6Cw3) / (pow6(gg) + pow6Cw3), scalar(1.0) / scalar(6.0));
        const scalar dFv1dChi = scalar(3.0) * pow3Cv1 * sqrS(chi / (chi3 + pow3Cv1));
        const scalar dFv2dChi = (chi * chi * dFv1dChi - scalar(1.)) / sqrS(scalar(1.) + chi * fv1);
        const scalar invDenom = scalar(1.) / ky2;
        const scalar fsN = Omega + fv2 * nt[i] * invDenom - a.Cs * Omega;
        const scalar dStildadNuTilda = pos(fsN) * (dFv2dChi * nt[i] * invDenom / nu + fv2 * invDenom);
        const scalar pow6g = pow6(gg);
        const scalar dfwdr = pow6Cw3 / (pow6g + pow6Cw3) *
                             std::pow((scalar(1.0) + pow6Cw3) / (pow6g + pow6Cw3), scalar(1.0) / scalar(6.0)) *
                             (scalar(1.0) + a.Cw2 * (scalar(6.0) * pow5(r) - scalar(1.0)));
        const scalar lim = (scalar(10) - r) / (scalar(10) - r + small);
        const scalar drdNuTilda = bnd ? scalar(0) : scalar(1.) / (std::max(Stilda, small) * ky2) * lim;
        const scalar drdStilda = bnd ? scalar(0) : -nt[i] / sqrS(std::max(Stilda, small) * a.kappa * y[i]) * lim;
        const scalar dfwdNuTilda = dfwdr * (drdNuTilda + drdStilda * dStildadNuTilda);
        a.symmProdU[i] = symm(a.mask[i] * gUp[i]);
        const scalar dDdNuTilda = a.Cw1 * (nt[i] * dfwdNuTilda + a.fw[i]) / sqrS(y[i]);
        const scalar dPdNuTilda = -a.Cb1 * dStildadNuTilda;
        a.prodDestr[i] = nt[i] * (dDdNuTilda + dPdNuTilda);
        a.Cdnut[i] = dFv1dChi * nt[i] / nu + fv1;
        const scalar fsO = Omega + fv2 * nt[i] / sqrS(a.kappa * y[i]) - a.Cs * Omega;
        const scalar dStildadOmega = pos(fsO) + neg(fsO) * a.Cs;
        const scalar dfwdOmega = dfwdr * drdStilda * dStildadOmega;
        a.msMult[i] = ((scalar(2.) * skew(g)) / (Omega + small)) *
                      (-a.Cb1 * nt[i] * dStildadOmega + a.Cw1 * sqrS(nt[i] / y[i]) * dfwdOmega);
        // On a patch dr/dStilda is zero, so is dfw/dOmega.
        if (!bnd && ctx.nGhosts() > 0)
            a.msMultProc[i] = ((scalar(2.) * skew(g)) / (Omega + small)) * (-a.Cb1 * nt[i] * dStildadOmega);
    }
    a.primalChanged = false;
}

// nuaTilda*grad(nuTilda) - div(momentumSourceMult*nuaTilda); also stores
// the boundary source (nf & momentumSourceMult)*nuaTilda of the adjoint
// velocity and pressure conditions.
Array<Vec3> AdjointOptimisationSolver::saMeanFlowSource() {
    const AdjointSA& a = *sa_;
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces;
    const std::vector<scalar> nua = gather(*nuaTilda_);
    const auto act = activeBoundary(ctx);
    std::vector<Tensor> t(static_cast<std::size_t>(nc + nb), Tensor{});
    if (!a.msMult.empty())
        for (label i = 0; i < nc + nb; ++i)
            if (i < nc || act[i - nc]) t[i] = a.msMult[i] * nua[i];
    for (label b = 0; b < nb; ++b) {
        if (!act[b] || a.msMult.empty()) continue;
        const Vec3 nf = unitNormal(m, m.nInternalFaces + b);
        adjMomentumBCSource_[b] = dot(nf, a.msMult[nc + b]) * nua[nc + b];
    }
    const auto tf = scatter(ctx, "(momentumSourceMult*nuaTilda)", t);
    // Decomposed runs: OpenFOAM interpolates the product at processor faces
    // with the processor patch's own values (momentumSourceMult evaluated
    // with the patch rules, times nuaTilda), not the neighbour cell's.
    const bool pin = !a.msMultProc.empty() &&
                     processorGhostsPinned(ctx, *polyMesh_, tf, [&](label c) { return a.msMultProc[c] * nua[c]; });
    const auto divT = fv::fvc::div(tf);
    if (pin) ctx.unpinGhosts(tf.internal().data());
    mem::synchronize();
    std::vector<Vec3> s(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) {
        const Vec3 gN = a.gradNuTilda.empty() ? Vec3{} : a.gradNuTilda[c];
        s[c] = nua[c] * gN - divT.internal().data()[c];
    }
    return Array<Vec3>(s);
}

// ---- the nuaTilda equation ---------------------------------------------------------

void AdjointOptimisationSolver::saCorrect() {
    saUpdatePrimalRelatedFields();
    const AdjointSA& a = *sa_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::volScalarField& nua = *nuaTilda_;
    const fv::volScalarField& nuTilda = primalSA_->nuTilda();
    const scalar nu = turbulence_->nu();

    // gradNua = grad(nuTilda) & grad(nuaTilda); gradUaR = 2 grad(Ua) && symm(grad(U)).
    const auto gNua = fv::fvc::grad(nua, schemes_.grad("grad(nuaTilda)"));
    const auto gUa = fv::fvc::grad(*Uap_, schemes_.grad("adjointProductionUa"));
    const scalar oneOverSigmaNut = scalar(1.) / a.sigmaNut;
    // DnuTildaEff = (nuTilda + nu)/sigmaNut.
    std::vector<scalar> nt = saNuTilda();
    std::vector<scalar> D(nt.size());
    for (std::size_t i = 0; i < nt.size(); ++i) D[i] = (nt[i] + nu) / a.sigmaNut;
    const auto Dfield = scatter(ctx, "DnuTildaEff", D);
    // 2 Cb2/sigmaNut nuaTilda, for the explicit laplacian.
    std::vector<scalar> nuaV = gather(nua);
    for (auto& v : nuaV) v = scalar(2.0) * a.Cb2 * oneOverSigmaNut * v;
    const auto cField = scatter(ctx, "((2*Cb2)*oneOverSigmaNut*nuaTilda)", nuaV);
    const auto lapExpl = fv::fvc::laplacian(cField, nuTilda, schemes_.laplacian("laplacian(nuaTilda,nuTilda)"),
                                            schemes_.grad("grad(" + primalName("nuTilda") + ")"));
    mem::synchronize();
    std::vector<scalar> gradNua(nc), rhsExpl(nc), destr(nc), cdn(nc);
    const scalar* yc = primalSA_->yCells().data();
    const scalar* nai = nua.internal().data();
    for (label c = 0; c < nc; ++c) {
        gradNua[c] = dot(a.gradNuTilda[c], gNua.internal().data()[c]) * oneOverSigmaNut;
        const scalar gradUaR = ddot(scalar(2.0) * gUa.internal().data()[c], a.symmProdU[c]);
        rhsExpl[c] = a.Cb1 * a.Stilda[c] * nai[c];
        destr[c] = a.Cw1 * a.fw[c] * nt[c] / sqrS(yc[c]);
        cdn[c] = a.Cdnut[c] * gradUaR;
    }

    fv::surfaceScalarField negPhi(ctx, "(-phi)");
    {
        const scalar* ph = phip_->values().data();
        scalar* np = negPhi.values().data();
        for (label f = 0; f < ctx.nFaces(); ++f) np[f] = -ph[f];
    }
    const fv::DivScheme ds = schemes_.div("div(-" + primalName(phip_->name()) + "," + nua.name() + ")");
    const fv::GradScheme gn = schemes_.grad("grad(nuaTilda)");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gn : schemes_.grad(ds.interp.gradName);
    fv::fvScalarMatrix M = fv::fvm::div(negPhi, nua, ds, dg);
    M -= fv::fvm::laplacian(Dfield, nua, schemes_.laplacian("laplacian(DnuTildaEff,nuaTilda)"), gn);
    M.addSuSp(Array<scalar>(std::vector<scalar>(a.prodDestr.begin(), a.prodDestr.begin() + nc)));
    M.addSource(lapExpl.internal(), -1);
    M.addSource(Array<scalar>(gradNua), -1);
    // == Cb1 Stilda nuaTilda - Sp(Cw1 fw nuTilda/y^2, nuaTilda) - Cdnut gradUaR
    M.addSource(Array<scalar>(rhsExpl), 1);
    M.addSp(Array<scalar>(destr));
    M.addSource(Array<scalar>(cdn), -1);
    // objectiveManager::addSource: matrix += weight*dJdTMvar1 (nutSqr, ...).
    for (const Objective& o : objectives_) {
        if (o.dJdTMvar1Cell.empty()) continue;
        std::vector<scalar> src(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) src[c] = o.weight * o.dJdTMvar1Cell[c];
        M.addSource(Array<scalar>(src), -1);
    }
    // + fvOptions(nuaTilda) (v2412 topOSource), constrained after relaxing.
    fvOptions_->addSupKinematic(M);
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", nua.name(), false);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    fvOptions_->constrain(M);
    logSolve(M.solve(linearSolver(nua.name())));
    nua.correctBoundaryConditions();
}

// ---- sensitivities ----------------------------------------------------------------

// adjointSpalartAllmaras::FISensitivityTerm, cells then boundary faces.
std::vector<Tensor> AdjointOptimisationSolver::saFISensitivityTerm() const {
    const AdjointSA& a = *sa_;
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces, n = nc + nb, nIF = m.nInternalFaces;
    const auto act = activeBoundary(ctx);
    const fv::volScalarField& nuTildaF = primalSA_->nuTilda();
    const fv::volScalarField& nuaF = *nuaTilda_;
    const std::vector<Tensor> gU = gather(fv::fvc::grad(*Up_, schemes_.grad("grad(" + primalName(Up_->name()) + ")")));
    std::vector<Vec3> gN = gather(fv::fvc::grad(nuTildaF, schemes_.grad("grad(" + primalName("nuTilda") + ")")));
    std::vector<Vec3> gNa = gather(fv::fvc::grad(nuaF, schemes_.grad("grad(nuaTilda)")));
    const std::vector<scalar> nt = saNuTilda(), nua = gather(nuaF), y = saY();
    const std::vector<Vec3> U = gather(*Up_);
    // On the walls the gradients are nf*snGrad.
    for (const auto& p : ctx.patches()) {
        if (!isWallPatchType(p.type)) continue;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - nIF, c = m.owner[f];
            const Vec3 nf = unitNormal(m, f);
            gN[nc + b] = nf * ((nt[nc + b] - nt[c]) * m.deltaCoeffs[f]);
            gNa[nc + b] = nf * ((nua[nc + b] - nua[c]) * m.deltaCoeffs[f]);
        }
    }
    const scalar nu = turbulence_->nu();
    std::vector<scalar> D(n);
    std::vector<Vec3> DgN(n);
    for (label i = 0; i < n; ++i) {
        D[i] = (nt[i] + nu) / a.sigmaNut;
        DgN[i] = D[i] * gN[i];
    }
    const std::vector<Tensor> gDgN = gather(fv::fvc::grad(scatter(ctx, "(DnuTildaEff*grad(nuTilda))", DgN),
                                                          schemes_.grad("grad((DnuTildaEff*grad(nuTilda)))")));
    const scalar pow3Cv1 = pow3(a.Cv1), pow6Cw3 = pow6(a.Cw3);
    std::vector<Tensor> out(n, Tensor{});
    for (label i = 0; i < n; ++i) {
        const bool bnd = i >= nc;
        if (bnd && !act[i - nc]) continue;
        const Tensor& g = gU[i];
        const scalar Omega = std::sqrt(2.0) * magT(skew(g));
        const Tensor deltaOmega = (transpose(innerTT(g, g)) - innerTT(g, transpose(g))) / (Omega + small);
        const scalar chi = nt[i] / nu;
        const scalar chi3 = pow3(chi);
        const scalar fv1 = chi3 / (chi3 + pow3Cv1);
        const scalar fv2 = scalar(1.0) - chi / (scalar(1.0) + chi * fv1);
        const scalar r = a.r[i];
        const scalar gg = r + a.Cw2 * (pow6(r) - r);
        const scalar pow6g = pow6(gg);
        const scalar dfwdr = pow6Cw3 / (pow6g + pow6Cw3) *
                             std::pow((scalar(1.0) + pow6Cw3) / (pow6g + pow6Cw3), scalar(1.0) / scalar(6.0)) *
                             (scalar(1.0) + a.Cw2 * (scalar(6.0) * pow5(r) - scalar(1.0)));
        const scalar fsO = Omega + fv2 * nt[i] / sqrS(a.kappa * y[i]) - a.Cs * Omega;
        const scalar dStildadOmega = pos(fsO) + neg(fsO) * a.Cs;
        const scalar lim = (scalar(10) - r) / (scalar(10) - r + small);
        const scalar drdStilda = bnd ? scalar(0) : -nt[i] / sqrS(std::max(a.Stilda[i], small) * a.kappa * y[i]) * lim;
        const scalar dfwdOmega = dfwdr * drdStilda * dStildadOmega;
        Tensor t = -(nua[i] * outer(U[i], gN[i]));
        t = t + nua[i] * transpose(gDgN[i]);
        t = t - D[i] * outer(gNa[i], gN[i]);
        t = t + scalar(2.) * nua[i] * a.Cb2 / a.sigmaNut * outer(gN[i], gN[i]);
        t = t + (-a.Cb1 * nt[i] * dStildadOmega + a.Cw1 * sqrS(nt[i] / y[i]) * dfwdOmega) * nua[i] * deltaOmega;
        out[i] = t;
    }
    return out;
}

// adjointSpalartAllmaras::distanceSensitivities (the adjoint eikonal source).
std::vector<scalar> AdjointOptimisationSolver::saDistanceSensitivities() const {
    const AdjointSA& a = *sa_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const std::vector<scalar> nt = saNuTilda(), nua = gather(*nuaTilda_), y = saY();
    const scalar nu = turbulence_->nu();
    const scalar pow3Cv1 = pow3(a.Cv1), pow6Cw3 = pow6(a.Cw3);
    std::vector<scalar> s(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) {
        // v1912 takes |grad(U)| here, not |skew(grad(U))|.
        const scalar Omega = std::sqrt(2.0) * magT(a.gradU[c]);
        const scalar chi = nt[c] / nu;
        const scalar chi3 = pow3(chi);
        const scalar fv1 = chi3 / (chi3 + pow3Cv1);
        const scalar fv2 = scalar(1.0) - chi / (scalar(1.0) + chi * fv1);
        const scalar aux = fv2 * nt[c] / sqrS(a.kappa * y[c]);
        const scalar fs = Omega + aux - a.Cs * Omega;
        const scalar dStildadDelta = -scalar(2.) * pos(fs) * aux / y[c];
        const scalar r = a.r[c];
        const scalar gg = r + a.Cw2 * (pow6(r) - r);
        const scalar pow6g = pow6(gg);
        const scalar dfwdr = pow6Cw3 / (pow6g + pow6Cw3) *
                             std::pow((scalar(1.0) + pow6Cw3) / (pow6g + pow6Cw3), scalar(1.0) / scalar(6.0)) *
                             (scalar(1.0) + a.Cw2 * (scalar(6.0) * pow5(r) - scalar(1.0)));
        const scalar lim = (scalar(10) - r) / (scalar(10) - r + small);
        const scalar St = std::max(a.Stilda[c], small);
        const scalar drdDelta = -scalar(2.) * nt[c] / (St * sqrS(a.kappa * y[c]) * y[c]) * lim;
        const scalar drdStilda = -nt[c] / sqrS(St * a.kappa * y[c]) * lim;
        const scalar dfwdDelta = dfwdr * (drdDelta + drdStilda * dStildadDelta);
        s[c] =
            (-a.Cb1 * nt[c] * dStildadDelta + a.Cw1 * sqrS(nt[c] / y[c]) * (dfwdDelta - scalar(2.) * a.fw[c] / y[c])) *
            nua[c];
    }
    // Wall functions (kappa and E fixed at 0.41 and 9.8 here in v1912).
    if (primalSA_ && !primalSA_->nutUSpaldingPatches().empty()) {
        const FvMeshView m = ctx.view().m;
        const scalar* V = m.V;
        mem::synchronize();
        for (label patchi : primalSA_->nutUSpaldingPatches()) {
            const auto& p = ctx.patches()[patchi];
            if (p.size == 0) continue;
            const auto w =
                spaldingFaces(m, p.start, p.size, Up_->internal().data(), Up_->boundary().data(),
                              turbulence_->nuEff().boundary().data(), primalSA_->wallData().y.data(), nu, 0.41, 9.8);
            const std::vector<Vec3> nsrc = normalVelocitySource(patchi);
            // Ua's boundary values: adjointWallVelocity's, or what another
            // condition holds (a fixedValue wall: its value).
            std::vector<Vec3> uap(static_cast<std::size_t>(p.size));
            if (Uadata_.patches[patchi].type == "adjointWallVelocity") {
                adjointWallVelocityValue(patchi, uap.data());
            } else {
                const Vec3* ub = Uap_->boundary().data() + (p.start - m.nInternalFaces);
                for (label i = 0; i < p.size; ++i) uap[i] = ub[i];
            }
            for (label i = 0; i < p.size; ++i) {
                const SpaldingFace& f = w[i];
                const scalar Cwf_d = sqrS(f.vtau) / nu / (f.yPlus + f.uPlus * (1 + f.auxA));
                const scalar rt = dot(nsrc[i], f.tf);
                const scalar Uap_t = dot(uap[i], f.tf);
                s[f.cell] -= scalar(2.) * (rt + Uap_t) * f.vtau * Cwf_d * m.magSf[p.start + i] / V[f.cell];
            }
        }
    }
    return s;
}

// adjointSpalartAllmaras::wallShapeSensitivities, per boundary face (walls).
std::vector<Vec3> AdjointOptimisationSolver::saWallShapeSensitivities() const {
    const AdjointSA& a = *sa_;
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nb = ctx.view().nBoundaryFaces, nIF = m.nInternalFaces;
    std::vector<Vec3> s(static_cast<std::size_t>(nb), Vec3{});
    mem::synchronize();
    const scalar* nti = primalSA_->nuTilda().internal().data();
    const scalar* ntb = primalSA_->nuTilda().boundary().data();
    const scalar* nai = nuaTilda_->internal().data();
    const scalar* nab = nuaTilda_->boundary().data();
    const scalar nu = turbulence_->nu();
    for (const auto& p : ctx.patches()) {
        if (!isWallPatchType(p.type)) continue;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - nIF, c = m.owner[f];
            const scalar snA = (nab[b] - nai[c]) * m.deltaCoeffs[f];
            const scalar snN = (ntb[b] - nti[c]) * m.deltaCoeffs[f];
            const scalar diff = (ntb[b] + nu) / a.sigmaNut;
            s[b] = -snA * diff * snN * unitNormal(m, f);
        }
    }
    return s;
}

// ---- adjoint eikonal ---------------------------------------------------------------

void AdjointOptimisationSolver::solveAdjointEikonal(const std::vector<scalar>& source) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nIF = m.nInternalFaces;
    const std::vector<scalar> y = saY();
    const auto d = scatter(ctx, "yWall", y);
    // yPhi = Sf & interpolate(ny), ny = grad(d) (-nf on the walls).
    const auto gd = fv::fvc::grad(d, schemes_.grad("grad(yWall)"));
    fv::volVectorField ny(ctx, "ny", Vec3{}, "calculated");
    mem::synchronize();
    for (label c = 0; c < nc; ++c) ny.internal().data()[c] = gd.internal().data()[c];
    for (const auto& p : ctx.patches()) {
        if (p.type == "empty") continue;
        const bool wall = isWallPatchType(p.type);
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - nIF;
            ny.boundary().data()[b] = wall ? -unitNormal(m, f) : gd.boundary().data()[b];
        }
    }
    ny.updateGhosts();
    const auto nfF = fv::fvc::interpolate(ny);
    fv::surfaceScalarField negYPhi(ctx, "(-yPhi)");
    mem::synchronize();
    for (label f = 0; f < m.nFaces; ++f) negYPhi.values().data()[f] = -dot(m.Sf[f], nfF.values().data()[f]);
    const auto lapD =
        fv::fvc::laplacian(scalar(1), d, schemes_.laplacian("laplacian(yWall)"), schemes_.grad("grad(yWall)"));
    mem::synchronize();
    std::vector<scalar> susp(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) susp[c] = -eikonalEpsilon_ * lapD.internal().data()[c];
    const Array<scalar> suspA(susp), srcA(source);
    fv::volScalarField& da = *da_;
    // Scheme, solver and relaxation keys carry the field's name (daas1 when
    // fields take the solver name).
    const std::string daName = da.name();
    const fv::DivScheme ds = schemes_.div("div(-yPhi," + daName + ")");
    const fv::GradScheme gda = schemes_.grad("grad(" + daName + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gda : schemes_.grad(ds.interp.gradName);
    for (label iter = 0; iter < eikonalIters_; ++iter) {
        log_ << "Adjoint Eikonal Iteration : " << iter << "\n";
        fv::fvScalarMatrix M = fv::fvm::div(negYPhi, da, ds, dg);
        M.scale(2);
        M.addSuSp(suspA);
        fv::fvScalarMatrix L = fv::fvm::laplacian(d, da, schemes_.laplacian("laplacian(yWall," + daName + ")"), gda);
        L.scale(eikonalEpsilon_);
        M -= L;
        M.addSource(srcA, -1);
        // == fvOptions(scaleDims, da) (v2412 topOSource; scaleDims 1).
        fvOptions_->addSupKinematic(M);
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", daName, false);
        if (alpha > 0) M.relax(static_cast<scalar>(alpha));
        fvOptions_->constrain(M);
        const auto perf = M.solve(linearSolver(daName));
        logSolve(perf, false);
        fvOptions_->correct(da);
        const scalar residual = perf.empty() ? 0 : perf[0].initialResidual;
        mem::synchronize();
        scalar mx = 0;
        for (label c = 0; c < nc; ++c) mx = std::max(mx, std::abs(da.internal().data()[c]));
        mx = parallel::max(mx);
        log_ << "Max da " << num(mx) << "\n";
        logExecutionTime();
        if (residual < eikonalTolerance_) {
            log_ << "\n***Reached adjoint eikonal convergence limit, iteration " << iter << "***\n\n";
            break;
        }
    }
}

// adjointEikonalSolver::distanceSensitivities, per boundary face of the
// sensitivity patches.
std::vector<Vec3> AdjointOptimisationSolver::eikonalDistanceSensitivities() const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces, nIF = m.nInternalFaces;
    const std::vector<scalar> y = saY();
    std::vector<Vec3> s(static_cast<std::size_t>(nb), Vec3{});
    mem::synchronize();
    const scalar* dab = da_->boundary().data();
    for (label pi : sensPatches_) {
        const auto& p = ctx.patches()[pi];
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - nIF;
            const scalar sn = (y[nc + b] - y[m.owner[f]]) * m.deltaCoeffs[f];
            s[b] = -scalar(2.) * dab[b] * sn * sn * unitNormal(m, f);
        }
    }
    return s;
}

// adjointEikonalSolver::getFISensitivityTerm, cells then boundary faces.
std::vector<Tensor> AdjointOptimisationSolver::eikonalFISensitivityTerm() const {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces, n = nc + nb;
    const auto act = activeBoundary(ctx);
    const std::vector<scalar> y = saY();
    const auto d = scatter(ctx, "yWall", y);
    const auto gradD = fv::fvc::grad(d, schemes_.grad("grad(yWall)"));
    const std::vector<Vec3> gD = gather(gradD);
    const std::vector<scalar> da = gather(*da_);
    std::vector<scalar> dDa(n);
    for (label i = 0; i < n; ++i) dDa[i] = y[i] * da[i];
    std::vector<Vec3> gDDa = gather(fv::fvc::grad(scatter(ctx, "(yWall*da)", dDa), schemes_.grad("grad((yWall*da))")));
    // gradDDa is fixedValue (zero) on the walls: the assignment leaves them.
    const FvMeshView m = ctx.view().m;
    for (const auto& p : ctx.patches())
        if (isWallPatchType(p.type))
            for (label i = 0; i < p.size; ++i) gDDa[nc + p.start - m.nInternalFaces + i] = Vec3{};
    const std::vector<Tensor> ggD = gather(fv::fvc::grad(gradD, schemes_.grad("grad(grad(yWall))")));
    const scalar eps = eikonalEpsilon_;
    std::vector<Tensor> out(n, Tensor{});
    for (label i = 0; i < n; ++i) {
        if (i >= nc && !act[i - nc]) continue;
        out[i] = -scalar(2.) * da[i] * outer(gD[i], gD[i]) - eps * outer(gD[i], gDDa[i]) + eps * da[i] * y[i] * ggD[i];
    }
    return out;
}

bool AdjointOptimisationSolver::isSpaldingPatch(label patchi) const {
    if (!primalSA_) return false;
    const auto& l = primalSA_->nutUSpaldingPatches();
    return std::find(l.begin(), l.end(), patchi) != l.end();
}

// adjointWallVelocity::manipulateMatrix: a raw source (no cell volume) on
// the wall cells of nutUSpaldingWallFunction patches.
void AdjointOptimisationSolver::saWallFunctionMomentumSource(fv::fvVectorMatrix& M) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    mem::synchronize();
    Vec3* src = M.source().data();
    const scalar nu = turbulence_->nu();
    for (label patchi : primalSA_->nutUSpaldingPatches()) {
        const auto& p = ctx.patches()[patchi];
        if (p.size == 0 || Uadata_.patches[patchi].type != "adjointWallVelocity") continue;
        const io::Dictionary& d = Uadata_.patches[patchi].dict;
        const scalar kappa = static_cast<scalar>(d.getOrDefault<double>("kappa", 0.41));
        const scalar E = static_cast<scalar>(d.getOrDefault<double>("E", 9.8));
        const auto w =
            spaldingFaces(m, p.start, p.size, Up_->internal().data(), Up_->boundary().data(),
                          turbulence_->nuEff().boundary().data(), primalSA_->wallData().y.data(), nu, kappa, E);
        const std::vector<Vec3> nsrc = normalVelocitySource(patchi);
        std::vector<Vec3> uap(static_cast<std::size_t>(p.size));
        adjointWallVelocityValue(patchi, uap.data());
        for (label i = 0; i < p.size; ++i) {
            const SpaldingFace& f = w[i];
            const scalar auxB = -(1 + f.auxA) / (f.yPlus + f.uPlus * (1 + f.auxA));
            const scalar rt = dot(nsrc[i], f.tf);
            const scalar Uap_t = dot(uap[i], f.tf);
            src[f.cell] += 2 * auxB * f.vtau * (rt + Uap_t) * (f.Uc / mag(f.Uc)) * m.magSf[p.start + i];
        }
    }
}

}  // namespace vela::solvers
