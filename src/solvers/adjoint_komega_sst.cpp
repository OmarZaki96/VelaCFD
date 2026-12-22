// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// adjointOptimisationFoam: the adjoint k-omega SST model of OpenFOAM v2412
// (adjointkOmegaSST): the adjoint turbulence variables ka and wa, their
// contribution to the adjoint momentum equation (the mean-flow source) and
// to the field-integral shape sensitivities, and their boundary conditions
// (adjointOutletKa/Wa, adjointFarFieldTMVar1/2, kaqRWallFunction,
// waWallFunction, adjointZeroInlet).
//
// The model keeps its primal-based quantities as fields over the cells and
// the boundary faces; their boundary values follow the same expressions
// as the cells' (OpenFOAM's calculated patches), except where the model
// sets them per patch.
#include <algorithm>
#include <cmath>
#include <string>

#include "../models/ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/adjoint_optimisation.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

scalar sq(scalar x) { return x * x; }
scalar cube(scalar x) { return x * sq(x); }
scalar pow4(scalar x) { return sq(sq(x)); }
// OpenFOAM v2412 pos/pos0/neg/neg0.
scalar pos(scalar x) { return x > 0 ? scalar(1) : scalar(0); }
scalar pos0(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }
scalar neg(scalar x) { return x < 0 ? scalar(1) : scalar(0); }
scalar neg0(scalar x) { return x <= 0 ? scalar(1) : scalar(0); }
scalar minS(scalar a, scalar b) { return a < b ? a : b; }
scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

Vec3 unitNormal(const FvMeshView& m, label f) { return m.Sf[f] / m.magSf[f]; }

// OpenFOAM's tensor algebra, in its order of operations.
scalar trT(const Tensor& t) { return t.xx + t.yy + t.zz; }
SymmTensor twoSymmT(const Tensor& t) {
    return {2 * t.xx, t.xy + t.yx, t.xz + t.zx, 2 * t.yy, t.yz + t.zy, 2 * t.zz};
}
SymmTensor devTwoSymmT(const Tensor& t) {
    const scalar sph = (2.0 / 3.0) * trT(t);
    return {2 * t.xx - sph, t.xy + t.yx, t.xz + t.zx, 2 * t.yy - sph, t.yz + t.zy, 2 * t.zz - sph};
}
SymmTensor devS(const SymmTensor& s) {
    const scalar d = (1.0 / 3.0) * (s.xx + s.yy + s.zz);
    return {s.xx - d, s.xy, s.xz, s.yy - d, s.yz, s.zz - d};
}
Tensor dev2T(const Tensor& t) {
    const scalar d = (2.0 / 3.0) * trT(t);
    Tensor r = t;
    r.xx -= d;
    r.yy -= d;
    r.zz -= d;
    return r;
}
SymmTensor scaleS(const SymmTensor& s, scalar a) { return {s.xx * a, s.xy * a, s.xz * a, s.yy * a, s.yz * a, s.zz * a}; }
SymmTensor addS(const SymmTensor& a, const SymmTensor& b) {
    return {a.xx + b.xx, a.xy + b.xy, a.xz + b.xz, a.yy + b.yy, a.yz + b.yz, a.zz + b.zz};
}
scalar ddotTS(const Tensor& t, const SymmTensor& s) {
    return t.xx * s.xx + t.xy * s.xy + t.xz * s.xz + t.yx * s.xy + t.yy * s.yy + t.yz * s.yz + t.zx * s.xz +
           t.zy * s.yz + t.zz * s.zz;
}
scalar ddotTT(const Tensor& a, const Tensor& b) {
    return a.xx * b.xx + a.xy * b.xy + a.xz * b.xz + a.yx * b.yx + a.yy * b.yy + a.yz * b.yz + a.zx * b.zx +
           a.zy * b.zy + a.zz * b.zz;
}
// t & s
Tensor innerTS(const Tensor& t, const SymmTensor& s) {
    return {t.xx * s.xx + t.xy * s.xy + t.xz * s.xz, t.xx * s.xy + t.xy * s.yy + t.xz * s.yz,
            t.xx * s.xz + t.xy * s.yz + t.xz * s.zz, t.yx * s.xx + t.yy * s.xy + t.yz * s.xz,
            t.yx * s.xy + t.yy * s.yy + t.yz * s.yz, t.yx * s.xz + t.yy * s.yz + t.yz * s.zz,
            t.zx * s.xx + t.zy * s.xy + t.zz * s.xz, t.zx * s.xy + t.zy * s.yy + t.zz * s.yz,
            t.zx * s.xz + t.zy * s.yz + t.zz * s.zz};
}
// v & s
Vec3 innerVS(const Vec3& v, const SymmTensor& s) {
    return {v.x * s.xx + v.y * s.xy + v.z * s.xz, v.x * s.xy + v.y * s.yy + v.z * s.yz,
            v.x * s.xz + v.y * s.yz + v.z * s.zz};
}
// v & t
Vec3 innerVT(const Vec3& v, const Tensor& t) {
    return {v.x * t.xx + v.y * t.yx + v.z * t.zx, v.x * t.xy + v.y * t.yy + v.z * t.zy,
            v.x * t.xz + v.y * t.yz + v.z * t.zz};
}
// t & v
Vec3 innerTV(const Tensor& t, const Vec3& v) {
    return {t.xx * v.x + t.xy * v.y + t.xz * v.z, t.yx * v.x + t.yy * v.y + t.yz * v.z,
            t.zx * v.x + t.zy * v.y + t.zz * v.z};
}

// OpenFOAM class of a patch condition: isA<zeroGradient> (0),
// isA<fixedValue> (1), anything else this model knows (2); -1 unknown.
int bcClass(const std::string& t) {
    if (t == "zeroGradient" || t == "kqRWallFunction" || t == "kaqRWallFunction") return 0;
    if (t == "fixedValue" || t == "omegaWallFunction" || t == "nutkWallFunction" || t == "noSlip" ||
        t == "movingWallVelocity" || t == "uniformFixedValue" || t == "flowRateInletVelocity" ||
        t == "surfaceNormalFixedValue" || t == "waWallFunction" || t == "adjointZeroInlet")
        return 1;
    if (t == "inletOutlet" || t == "outletInlet" || t == "freestream" || t == "freestreamVelocity" ||
        t == "freestreamPressure" || t == "calculated" || t == "empty" || t == "symmetry" || t == "symmetryPlane" ||
        t == "slip" || t == "mixed" || t == "wedge")
        return 2;
    return -1;
}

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

template <class T>
std::vector<T> faceValues(const fv::SurfaceField<T>& s) {
    mem::synchronize();
    const label n = static_cast<label>(s.values().size());
    return std::vector<T>(s.values().data(), s.values().data() + n);
}

// The mesh operations the model uses, on host arrays (cells then boundary
// faces for volume fields, all faces for surface fields).
struct Ops {
    const fv::FvContext& ctx;
    FvMeshView m;
    label nc, nb, nIF, nf;
    std::vector<char> act;
    explicit Ops(const fv::FvContext& c)
        : ctx(c),
          m(c.view().m),
          nc(c.nCells()),
          nb(c.view().nBoundaryFaces),
          nIF(c.view().m.nInternalFaces),
          nf(c.nFaces()),
          act(activeBoundary(c)) {}
    bool active(label i) const { return i < nc || act[i - nc] != 0; }
    // OpenFOAM's linear interpolation lambda*(P - N) + N (reverseLinear
    // with 1 - lambda); boundary faces take the boundary values.
    template <class T>
    std::vector<T> interpolate(const std::vector<T>& v, bool reverse = false) const {
        std::vector<T> s(static_cast<std::size_t>(nf), T{});
        for (label f = 0; f < nIF; ++f) {
            const scalar w = reverse ? 1 - m.weights[f] : m.weights[f];
            const T& P = v[m.owner[f]];
            const T& N = v[m.neighbour[f]];
            s[f] = w * (P - N) + N;
        }
        for (label b = 0; b < nb; ++b)
            if (act[b]) s[nIF + b] = v[nc + b];
        return s;
    }
    // fvc::surfaceIntegrate (fvc::div of a flux field); the boundary
    // values are the cells' (extrapolatedCalculated).
    template <class T>
    std::vector<T> div(const std::vector<T>& s) const {
        std::vector<T> v(static_cast<std::size_t>(nc + nb), T{});
        for (label f = 0; f < nIF; ++f) {
            v[m.owner[f]] += s[f];
            v[m.neighbour[f]] -= s[f];
        }
        for (const auto& p : ctx.patches()) {
            if (p.type == "empty") continue;
            for (label i = 0; i < p.size; ++i) v[m.owner[p.start + i]] += s[p.start + i];
        }
        for (label c = 0; c < nc; ++c) v[c] /= m.V[c];
        for (label b = 0; b < nb; ++b)
            if (act[b]) v[nc + b] = v[m.owner[nIF + b]];
        return v;
    }
    // Patch loop: fn(patch index, patch).
    template <class Fn>
    void forPatches(Fn fn) const {
        const auto& ps = ctx.patches();
        for (label pi = 0; pi < static_cast<label>(ps.size()); ++pi)
            if (ps[pi].type != "empty") fn(pi, ps[pi]);
    }
};

// Wall distance over cells then boundary faces as the v2412 adjoint model
// sees it: wallDist y keeps its wall values and is zeroGradient elsewhere.
std::vector<scalar> sstWallDistance(const Ops& o, const models::KOmegaSST& sst) {
    std::vector<scalar> y(static_cast<std::size_t>(o.nc + o.nb), 0);
    mem::synchronize();
    const scalar* yc = sst.yCells().data();
    const scalar* yb = sst.yBoundary().data();
    for (label c = 0; c < o.nc; ++c) y[c] = yc[c];
    o.forPatches([&](label, const Patch& p) {
        const bool wall = isWallPatchType(p.type);
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - o.nIF;
            y[o.nc + b] = wall ? yb[b] : yc[o.m.owner[f]];
        }
    });
    return y;
}

}  // namespace

// ---- boundary conditions of ka and wa ----------------------------------------------------

// adjointOutletKa/Wa, adjointFarFieldTMVar1/2, adjointZeroInlet and
// waWallFunction (a zero value with all coefficients zero; its matrix
// manipulation is part of the wa equation).
class AdjointTMVarPatchField : public fv::MixedPatchField<scalar> {
public:
    enum class Kind { outlet, farField, zero, waWall };
    AdjointTMVarPatchField(const fv::FvContext& ctx, label patchi, const fv::PatchFieldSpec<scalar>& spec,
                           const AdjointOptimisationSolver& s, Kind kind, int var, std::string typeName)
        : fv::MixedPatchField<scalar>(ctx, patchi, fv::MixedPatchField<scalar>::Kind::fixedValue, spec,
                                      std::move(typeName)),
          s_(s),
          kind_(kind),
          var_(var) {}
    void updateCoeffs(const fv::PatchUpdateArgs&) override {
        if (size_ == 0) return;
        Array<scalar>& rv = refValue();
        mem::synchronize();
        if (kind_ == Kind::zero || kind_ == Kind::waWall)
            for (label i = 0; i < size_; ++i) rv.data()[i] = 0;
        else
            s_.adjointTMVarValue(patchi_, var_, kind_ == Kind::farField, rv.data());
    }
    bool batchableEvaluate() const override { return false; }
    // Value coefficients. adjointZeroInlet: value 0, but convection treats
    // the face as taking the cell value (1 and 0). adjointFarFieldTMVar1/2:
    // the cell value where the primal flux enters, the patch value where it
    // leaves (neg(phi) and pos(phi)*value).
    void valueInternalCoeffs(scalar* out) const override {
        if (kind_ == Kind::farField) {
            const scalar* phib = s_.primalPhi() + start_;
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = neg(phib[i]);
            return;
        }
        if (kind_ != Kind::waWall && kind_ != Kind::zero) return fv::MixedPatchField<scalar>::valueInternalCoeffs(out);
        const scalar v = kind_ == Kind::zero ? scalar(1) : scalar(0);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = v;
    }
    void valueBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (kind_ == Kind::farField) {
            const scalar* phib = s_.primalPhi() + start_;
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = pos(phib[i]) * boundary[bstart_ + i];
            return;
        }
        if (kind_ != Kind::waWall && kind_ != Kind::zero)
            return fv::MixedPatchField<scalar>::valueBoundaryCoeffs(internal, boundary, out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
    }
    void gradientInternalCoeffs(scalar* out) const override {
        if (kind_ != Kind::waWall) return fv::MixedPatchField<scalar>::gradientInternalCoeffs(out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
    }
    void gradientBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (kind_ != Kind::waWall)
            return fv::MixedPatchField<scalar>::gradientBoundaryCoeffs(internal, boundary, out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = 0;
    }

private:
    const AdjointOptimisationSolver& s_;
    Kind kind_;
    int var_;
};

std::vector<Tensor> AdjointOptimisationSolver::sstPatchGradU() const {
    const auto g = fv::fvc::grad(*Up_, schemes_.grad("grad(" + Up_->name() + ")"));
    mem::synchronize();
    const label nb = ctx_->view().nBoundaryFaces;
    return std::vector<Tensor>(g.boundary().data(), g.boundary().data() + nb);
}

const scalar* AdjointOptimisationSolver::primalPhi() const {
    mem::synchronize();
    return phip_->values().data();
}

void AdjointOptimisationSolver::adjointTMVarValue(label patchi, int var, bool farField, scalar* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label nc = ctx.nCells(), b0 = pt.start - m.nInternalFaces;
    const AdjointSST& a = *sst_;
    const scalar nu = turbulence_->nu();
    const fv::volScalarField& f = var == 1 ? *ka_ : *wa_;
    const std::vector<scalar>& alpha = var == 1 ? a.alphaK : a.alphaOmega;
    const scalar* nutb = primalSST_->nut().boundary().data() + b0;
    const Vec3* ub = Up_->boundary().data() + b0;
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* fi = f.internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label fc = pt.start + i;
        // diffusionCoeffVar1/2: alpha*nut + nu on the patch.
        const scalar al = alpha.empty() ? scalar(0) : alpha[nc + b0 + i];
        const scalar nuEff = al * nutb[i] + nu;
        const scalar delta = m.deltaCoeffs[fc];
        const scalar intf = fi[m.owner[fc]];
        if (farField)
            out[i] = pos(phib[i]) * ((nuEff * delta * intf) / (phib[i] / m.magSf[fc] + nuEff * delta));
        else
            out[i] = (nuEff * delta * intf - scalar(0)) / (dot(ub[i], unitNormal(m, fc)) + nuEff * delta);
    }
}

// ---- set-up ------------------------------------------------------------------------

void AdjointOptimisationSolver::sstRead(const io::Dictionary& ar) {
    primalSST_ = dynamic_cast<models::KOmegaSST*>(turbulence_.get());
    if (!primalSST_ || primalSST_->type() != "kOmegaSST")
        io::refuse("adjointkOmegaSST", "adjointkOmegaSST with a primal model other than kOmegaSST");
    if (primalSST_->F3()) io::refuse("adjointkOmegaSST", "adjointkOmegaSST with the F3 term of kOmegaSST");
    if (parallel::nRanks() > 1) io::refuse("adjointkOmegaSST", "adjointkOmegaSST in parallel runs");
    if (mean_.average) io::refuse("adjointkOmegaSST", "adjointkOmegaSST with primal averaging");
    sst_ = std::make_unique<AdjointSST>();
    AdjointSST& a = *sst_;
    if (const io::Dictionary* cd = ar.findDict("adjointkOmegaSSTCoeffs")) {
        const auto rd = [&](const char* key, scalar& v) { v = cd->getOrDefault<scalar>(key, v); };
        rd("kappa", a.kappa);
        rd("alphaK1", a.alphaK1);
        rd("alphaK2", a.alphaK2);
        rd("alphaOmega1", a.alphaOmega1);
        rd("alphaOmega2", a.alphaOmega2);
        rd("gamma1", a.gamma1);
        rd("gamma2", a.gamma2);
        rd("beta1", a.beta1);
        rd("beta2", a.beta2);
        rd("betaStar", a.betaStar);
        rd("a1", a.a1);
        rd("b1", a.b1);
        rd("c1", a.c1);
        if (cd->getOrDefault<bool>("F3", false)) io::refuse("adjointkOmegaSST", "adjointkOmegaSST with F3");
    }
    // v2412 uses a scheme named in interpolationSchemes only when that exact
    // key is present (the default entry is not consulted); otherwise
    // reverseLinear.
    const io::Dictionary* is = schemes_.dict().findDict("interpolationSchemes");
    const auto reverseFor = [&](const char* sch) {
        if (!is || !is->found(sch)) return true;
        const std::string e = schemes_.entry("interpolationSchemes", sch);
        if (e == "reverseLinear") return true;
        if (e != "linear")
            io::refuse("adjointkOmegaSST", std::string("interpolation scheme ") + sch + " other than linear (" + e + ")");
        return false;
    };
    a.revCoeffsDiff = reverseFor("coeffsDiff");
    a.revDivDRdGradOmega = reverseFor("div(dR_dGradOmega)");
    a.revDivDRdGradK = reverseFor("div(dR_dGradK)");
    a.revSource = reverseFor("sourceAdjontkOmegaSST");
    const fv::FvContext& ctx = *ctx_;
    const auto& patches = ctx.patches();
    const label np = static_cast<label>(patches.size());
    for (const auto& p : patches)
        if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processor" || p.type == "cyclicACMI")
            io::refuse("adjointkOmegaSST", "adjointkOmegaSST with coupled patches (" + p.name + ")");
    // The conditions of k, omega, nut and U.
    const auto types = [&](const std::string& name, const std::string& fallback, std::vector<int>& cls,
                           std::vector<std::string>* names) {
        const std::string n = case_.hasField(name, startTimeName_) ? name : fallback;
        const io::FieldData fd = case_.readField(n, startTimeName_);
        cls.assign(static_cast<std::size_t>(np), 2);
        if (names) names->assign(static_cast<std::size_t>(np), "");
        for (std::size_t i = 0; i < fd.patches.size() && i < static_cast<std::size_t>(np); ++i) {
            const std::string& t = fd.patches[i].type;
            const int c = bcClass(t);
            if (c < 0)
                io::refuse("adjointkOmegaSST",
                           "patch " + fd.patches[i].name + ": condition " + t + " of " + n + " with adjointkOmegaSST");
            cls[i] = c;
            if (names) (*names)[i] = t;
        }
    };
    std::vector<std::string> omegaTypes, nutTypes;
    types(primalSST_->k().name(), "k", a.kBc, nullptr);
    types(primalSST_->omega().name(), "omega", a.omegaBc, &omegaTypes);
    types(primalSST_->nut().name(), "nut", a.nutBc, &nutTypes);
    types(U_ ? U_->name() : std::string("U"), "U", a.UBc, nullptr);
    a.omegaWF.assign(static_cast<std::size_t>(np), 0);
    a.nutkWF.assign(static_cast<std::size_t>(np), 0);
    for (label pi = 0; pi < np; ++pi) {
        a.omegaWF[pi] = omegaTypes[pi] == "omegaWallFunction";
        a.nutkWF[pi] = nutTypes[pi] == "nutkWallFunction";
    }
    // zeroFirstCell: zero in the cells next to omegaWallFunction patches and
    // on those patches, one elsewhere.
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells(), nb = ctx.view().nBoundaryFaces, nIF = m.nInternalFaces;
    a.zeroFirstCell.assign(static_cast<std::size_t>(nc + nb), 1);
    a.firstCells.clear();
    for (label pi = 0; pi < np; ++pi) {
        if (!a.omegaWF[pi]) continue;
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, c = m.owner[f];
            a.zeroFirstCell[c] = 0;
            a.zeroFirstCell[nc + f - nIF] = 0;
            a.firstCells.push_back(c);
        }
    }
    const auto act = activeBoundary(ctx);
    for (label b = 0; b < nb; ++b)
        if (!act[b]) a.zeroFirstCell[nc + b] = 0;
    adjMomentumBCSource_.assign(static_cast<std::size_t>(nb), Vec3{});
}

void AdjointOptimisationSolver::sstReadFields() {
    const fv::FvContext& ctx = *ctx_;
    const auto readOne = [&](const std::string& base, int var, io::FieldData& data,
                             std::unique_ptr<fv::volScalarField>& field) {
        const std::string name = base + fieldSuffix_;
        data = case_.readField(!fieldSuffix_.empty() && case_.hasField(name, startTimeName_) ? name : base,
                               startTimeName_);
        data.name = name;
        tagAdjointSolverName(data);
        io::FieldData conv = data;
        if (var == 1) {
            sst_->kaqRWF.assign(conv.patches.size(), 0);
            for (std::size_t i = 0; i < conv.patches.size(); ++i)
                sst_->kaqRWF[i] = conv.patches[i].type == "kaqRWallFunction";
        }
        for (auto& pd : conv.patches) {
            if (pd.type == "kaqRWallFunction")
                pd.type = "zeroGradient";
            else if (pd.type == "adjointOutletKa" || pd.type == "adjointOutletWa" ||
                     pd.type == "adjointFarFieldTMVar1" || pd.type == "adjointFarFieldTMVar2" ||
                     pd.type == "adjointZeroInlet" || pd.type == "waWallFunction")
                pd.type = "fixedValue";
        }
        field = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, conv));
        for (std::size_t i = 0; i < data.patches.size(); ++i) {
            const auto& pd = data.patches[i];
            const label pi = static_cast<label>(i);
            AdjointTMVarPatchField::Kind k;
            const std::string want = var == 1 ? "Ka" : "Wa";
            if (pd.type == "adjointOutlet" + want)
                k = AdjointTMVarPatchField::Kind::outlet;
            else if (pd.type == (var == 1 ? "adjointFarFieldTMVar1" : "adjointFarFieldTMVar2"))
                k = AdjointTMVarPatchField::Kind::farField;
            else if (pd.type == "adjointZeroInlet")
                k = AdjointTMVarPatchField::Kind::zero;
            else if (var == 2 && pd.type == "waWallFunction")
                k = AdjointTMVarPatchField::Kind::waWall;
            else if (pd.type == "kaqRWallFunction" && var == 1)
                continue;
            else if (pd.type == "adjointOutletKa" || pd.type == "adjointOutletWa" ||
                     pd.type == "adjointFarFieldTMVar1" || pd.type == "adjointFarFieldTMVar2" ||
                     pd.type == "waWallFunction" || pd.type == "kaqRWallFunction")
                io::refuse(pd.type, "patch " + pd.name + ": " + pd.type + " on " + base);
            else
                continue;
            fv::PatchFieldSpec<scalar> spec;
            spec.type = "fixedValue";
            spec.fieldName = name;
            for (double v : data.patchValues(i, ctx.patches()[i].size)) spec.value.push_back(static_cast<scalar>(v));
            if (spec.value.empty()) spec.value.push_back(0);
            field->setPatchField(pi, std::make_unique<AdjointTMVarPatchField>(ctx, pi, spec, *this, k, var, pd.type));
        }
        ctx_->registry().add(*field);
        const double fr = fv::relaxFactor(case_.fvSolution(), "fields", field->name(), false);
        if (fr > 0 && fr != 1) io::refuse(base, "field relaxation of " + base);
    };
    readOne("ka", 1, kaData_, ka_);
    readOne("wa", 2, waData_, wa_);
    // The constructor computes the primal-based fields from the start-time
    // fields; the first adjoint iteration after each primal solution still
    // uses the previous ones (they are updated in correct()).
    sstUpdatePrimalRelatedFields();
}

// ---- primal-based fields -------------------------------------------------------------

void AdjointOptimisationSolver::sstUpdatePrimalRelatedFields() {
    AdjointSST& a = *sst_;
    if (!a.primalChanged) return;
    log_ << "Updating primal-based fields of the adjoint turbulence model ...\n";
    const fv::FvContext& ctx = *ctx_;
    const Ops o(ctx);
    const label nc = o.nc, nb = o.nb, n = nc + nb;
    models::KOmegaSST& sst = *primalSST_;
    a.gradU = gather(fv::fvc::grad(*Up_, schemes_.grad("grad(" + Up_->name() + ")")));
    a.gradOmega = gather(fv::fvc::grad(sst.omega(), schemes_.grad("grad(" + sst.omega().name() + ")")));
    a.gradK = gather(fv::fvc::grad(sst.k(), schemes_.grad("grad(" + sst.k().name() + ")")));
    a.S2.assign(n, 0);
    a.S.assign(n, 0);
    a.GbyNu0.assign(n, 0);
    for (label i = 0; i < n; ++i) {
        if (!o.active(i)) continue;
        const Tensor& g = a.gradU[i];
        const SymmTensor s = symm(g);
        // 2*magSqr(symm(gradU)) + 1e-21
        const scalar ms = sq(s.xx) + 2 * sq(s.xy) + 2 * sq(s.xz) + sq(s.yy) + 2 * sq(s.yz) + sq(s.zz);
        a.S2[i] = 2 * ms + scalar(1.e-21);
        a.S[i] = std::sqrt(a.S2[i]);
        a.GbyNu0[i] = ddotTS(g, devTwoSymmT(g));
    }
    // G = nut*GbyNu0 in the cells, then omega.correctBoundaryConditions():
    // the omegaWallFunction patches set G and omega in the wall cells.
    std::vector<scalar> G(static_cast<std::size_t>(n), 0);
    {
        mem::synchronize();
        const scalar* nuti = sst.nut().internal().data();
        Array<scalar> Gc(nc);
        for (label c = 0; c < nc; ++c) Gc.data()[c] = nuti[c] * a.GbyNu0[c];
        sst.omegaWallFunction(Gc);
        mem::synchronize();
        for (label c = 0; c < nc; ++c) G[c] = Gc.data()[c];
        // zeroGradient patches of omega take the (new) cell values.
        fv::volScalarField& om = sst.omegaRef();
        scalar* wb = om.boundary().data();
        const scalar* wi = om.internal().data();
        o.forPatches([&](label pi, const Patch& p) {
            if (a.omegaBc[pi] != 0) return;
            for (label i = 0; i < p.size; ++i) wb[p.start - o.nIF + i] = wi[o.m.owner[p.start + i]];
        });
        om.updateGhosts();
    }
    const std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega()), nut = gather(sst.nut());
    const std::vector<scalar> y = sstWallDistance(o, sst);
    const scalar nu = turbulence_->nu();
    for (auto* v : {&a.CDkOmega, &a.CDkOmegaPlus, &a.F1, &a.F2, &a.c1Pk, &a.c2Pk, &a.c3Pk, &a.alphaK, &a.alphaOmega,
                    &a.beta, &a.gamma, &a.c1F1, &a.c2F1, &a.c3F1, &a.c4F1, &a.c1nut, &a.c2nut, &a.c3nut, &a.c1GP,
                    &a.c2GP, &a.dnutdomega, &a.dnutdk, &a.DOmegaEff, &a.DkEff})
        v->assign(static_cast<std::size_t>(n), 0);
    const scalar bs = a.betaStar, aW2 = a.alphaOmega2;
    for (label i = 0; i < n; ++i) {
        if (!o.active(i)) continue;
        const scalar ki = k[i], wi = om[i], yi = y[i];
        a.CDkOmega[i] = ((2 * aW2) * dot(a.gradK[i], a.gradOmega[i])) / wi;
        a.CDkOmegaPlus[i] = maxS(a.CDkOmega[i], scalar(1.0e-10));
        const scalar cdp = a.CDkOmegaPlus[i];
        const scalar t1 = (scalar(1) / bs) * std::sqrt(ki) / (wi * yi);
        const scalar t2 = scalar(500) * nu / (sq(yi) * wi);
        const scalar t3 = (4 * aW2) * ki / (cdp * sq(yi));
        const scalar arg1 = minS(minS(maxS(t1, t2), t3), scalar(10));
        a.F1[i] = std::tanh(pow4(arg1));
        const scalar u1 = (scalar(2) / bs) * std::sqrt(ki) / (wi * yi);
        const scalar arg2 = minS(maxS(u1, t2), scalar(100));
        const scalar F2 = std::tanh(sq(arg2));
        a.F2[i] = F2;
        const scalar ckw = a.c1 * bs * ki * wi;
        a.c1Pk[i] = neg(G[i] - ckw);
        a.c2Pk[i] = pos0(G[i] - ckw);
        a.c3Pk[i] = neg(a.a1 * wi - a.b1 * F2 * a.S[i]);
        const scalar F1 = a.F1[i];
        a.alphaK[i] = F1 * (a.alphaK1 - a.alphaK2) + a.alphaK2;
        a.alphaOmega[i] = F1 * (a.alphaOmega1 - a.alphaOmega2) + a.alphaOmega2;
        a.beta[i] = F1 * (a.beta1 - a.beta2) + a.beta2;
        a.gamma[i] = F1 * (a.gamma1 - a.gamma2) + a.gamma2;
        {
            const scalar C3 = t1 - t2;
            const scalar C2 = maxS(t1, t2) - t3;
            const scalar C1 = minS(maxS(t1, t2), t3) - scalar(10);
            const scalar CDC1 = a.CDkOmega[i] - scalar(1.0e-10);
            a.c1F1[i] = pos(C3) * neg(C2) * neg(C1);
            a.c2F1[i] = neg0(C3) * neg(C2) * neg(C1);
            a.c3F1[i] = pos0(C2) * neg(C1) * pos(CDC1);
            a.c4F1[i] = pos0(C2) * neg(C1);
        }
        {
            const scalar nutC1 = a.a1 * wi - a.b1 * F2 * a.S[i];
            const scalar C2 = u1 - t2;
            const scalar C1 = maxS(u1, t2) - scalar(100);
            a.c1nut[i] = pos(nutC1);
            a.c2nut[i] = neg0(nutC1) * pos(C2) * neg(C1);
            a.c3nut[i] = neg0(nutC1) * neg0(C2) * neg(C1);
        }
        {
            const scalar GP = a.GbyNu0[i] - (a.c1 / a.a1) * bs * wi * maxS(a.a1 * wi, a.b1 * F2 * a.S[i]);
            a.c1GP[i] = neg(GP);
            a.c2GP[i] = pos0(GP);
        }
        // dnut_domega, dnut_dk (dF2_domega, dF2_dk).
        const scalar oneMinusF2 = 1 - F2 * F2;
        const scalar dF2domega = -scalar(2) * arg2 * oneMinusF2 *
                                 (a.c2nut[i] * scalar(2) * std::sqrt(ki) / (bs * sq(wi) * yi) +
                                  a.c3nut[i] * scalar(500) * nu / sq(wi * yi));
        const scalar dF2dk = a.c2nut[i] * scalar(2) * arg2 * oneMinusF2 / (bs * wi * yi * std::sqrt(ki));
        const scalar mult = a.a1 * ki / (a.b1 * a.S[i] * F2 * F2);
        a.dnutdomega[i] = -(a.c1nut[i] * ki / sq(wi)) - mult * dF2domega;
        a.dnutdk[i] = a.a1 / maxS(a.a1 * wi, a.b1 * F2 * a.S[i]) - mult * dF2dk;
        a.DOmegaEff[i] = a.alphaOmega[i] * nut[i] + nu;
        a.DkEff[i] = a.alphaK[i] * nut[i] + nu;
    }
    a.primalChanged = false;
}

// ---- helper terms --------------------------------------------------------------------

namespace {

// Inputs shared by the model's terms.
struct SstFields {
    const std::vector<scalar>& k;
    const std::vector<scalar>& omega;
    const std::vector<scalar>& y;
    const std::vector<scalar>& nut;
    scalar nu;
};

// arg1 of F1.
scalar arg1Of(const AdjointOptimisationSolver::AdjointSST& a, scalar k, scalar w, scalar y, scalar cdp, scalar nu) {
    return minS(minS(maxS((scalar(1) / a.betaStar) * std::sqrt(k) / (w * y), scalar(500) * nu / (sq(y) * w)),
                     (4 * a.alphaOmega2) * k / (cdp * sq(y))),
                scalar(10));
}

}  // namespace

// ---- the mean-flow source and the ka/wa equations ----------------------------------------

namespace {

// snGrad(f)*magSf over all faces (boundary: the patch snGrad).
template <class T>
std::vector<T> snGradMagSf(const Ops& o, const fv::VolField<T>& f, const fv::FvSchemes& schemes) {
    const auto sg = fv::fvc::snGrad(f, schemes.snGrad("snGrad(" + f.name() + ")"),
                                    schemes.grad("grad(" + f.name() + ")"));
    std::vector<T> v = faceValues(sg);
    for (label fc = 0; fc < o.nf; ++fc) v[fc] = v[fc] * o.m.magSf[fc];
    return v;
}

}  // namespace

// The adjoint mean-flow source of the adjoint momentum equation
// (adjointkOmegaSST::adjointMeanFlowSource).
Array<Vec3> AdjointOptimisationSolver::sstMeanFlowSource() {
    const AdjointSST& a = *sst_;
    const fv::FvContext& ctx = *ctx_;
    const Ops o(ctx);
    const FvMeshView& m = o.m;
    const label nc = o.nc, nb = o.nb, n = nc + nb, nIF = o.nIF;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega()), nut = gather(sst.nut());
    const std::vector<scalar> ka = gather(*ka_), wa = gather(*wa_);
    const std::vector<Vec3> Ua = gather(*Uap_);
    std::vector<scalar> zwa(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i) zwa[i] = a.zeroFirstCell[i] * wa[i];
    std::vector<Vec3> src(static_cast<std::size_t>(n), Vec3{});
    const auto addTo = [&](const std::vector<Vec3>& t) {
        for (label c = 0; c < nc; ++c) src[c] += t[c];
    };
    // convectionMeanFlowSource(primal, adjoint)
    const auto convection = [&](const fv::volScalarField& primal, const std::vector<scalar>& adj) {
        const fv::DivScheme ds = schemes_.div("div(" + phip_->name() + "," + primal.name() + ")");
        const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + primal.name() + ")"
                                                                           : ds.interp.gradName);
        const std::vector<scalar> pf = faceValues(fv::fvc::interpolate(*phip_, primal, ds.interp, gs));
        const std::vector<scalar> af = o.interpolate(adj);
        std::vector<Vec3> ip(static_cast<std::size_t>(o.nf)), flux(static_cast<std::size_t>(o.nf));
        for (label f = 0; f < o.nf; ++f) {
            ip[f] = pf[f] * m.Sf[f];
            flux[f] = af[f] * ip[f];
        }
        o.forPatches([&](label pi, const Patch& p) {
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                if (a.UBc[pi] == 0) {
                    flux[f] = Vec3{};
                } else if (a.UBc[pi] == 1) {
                    ip[f] = Vec3{};
                    flux[f] = Vec3{};
                }
            }
        });
        const std::vector<Vec3> dF = o.div(flux), dI = o.div(ip);
        std::vector<Vec3> r(static_cast<std::size_t>(n));
        for (label c = 0; c < nc; ++c) r[c] = -dF[c] + adj[c] * dI[c];
        return r;
    };
    {
        const std::vector<Vec3> t1 = convection(sst.omega(), zwa), t2 = convection(sst.k(), ka);
        for (label c = 0; c < nc; ++c) src[c] += t1[c] + t2[c];
    }
    // Flux of a symmetric tensor field with the U patch rules (GMeanFlowSource,
    // nutMeanFlowSource): Sf & reverseLinear(M); zeroGradient U patches 0,
    // fixedValue ones Sf & M of the cell.
    const auto symmFluxDiv = [&](const std::vector<SymmTensor>& M) {
        const std::vector<SymmTensor> Mf = o.interpolate(M, true);
        std::vector<Vec3> flux(static_cast<std::size_t>(o.nf));
        for (label f = 0; f < o.nf; ++f) flux[f] = innerVS(m.Sf[f], Mf[f]);
        o.forPatches([&](label pi, const Patch& p) {
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                if (a.UBc[pi] == 0)
                    flux[f] = Vec3{};
                else if (a.UBc[pi] == 1)
                    flux[f] = innerVS(m.Sf[f], M[m.owner[f]]);
            }
        });
        return o.div(flux);
    };
    {
        std::vector<SymmTensor> GM(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            if (!o.active(i)) continue;
            const SymmTensor tsg = twoSymmT(a.gradU[i]);
            const scalar A = wa[i] * a.gamma[i] * a.c1GP[i] + ka[i] * nut[i] * a.c1Pk[i];
            const SymmTensor t1 = scaleS(scaleS(scaleS(devS(tsg), scalar(2.)), a.zeroFirstCell[i]), A);
            const scalar m2 = wa[i] * a.zeroFirstCell[i] * a.gamma[i] * a.c2GP[i] * (1. - a.c1nut[i]) * a.c1 / a.a1 *
                              a.betaStar * om[i] * a.b1 * a.F2[i] / a.S[i];
            GM[i] = addS(t1, scaleS(tsg, m2));
        }
        addTo(symmFluxDiv(GM));
    }
    {
        // divUMeanFlowSource: -div(Sf*reverseLinear(divUMult)).
        std::vector<scalar> dm(static_cast<std::size_t>(n), 0);
        for (label i = 0; i < n; ++i)
            if (o.active(i)) dm[i] = (2.0 / 3.0) * (a.zeroFirstCell[i] * wa[i] * om[i] * a.gamma[i] + ka[i] * k[i]);
        const std::vector<scalar> df = o.interpolate(dm, true);
        std::vector<Vec3> flux(static_cast<std::size_t>(o.nf));
        for (label f = 0; f < o.nf; ++f) flux[f] = m.Sf[f] * df[f];
        o.forPatches([&](label pi, const Patch& p) {
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                if (a.UBc[pi] == 0)
                    flux[f] = Vec3{};
                else if (a.UBc[pi] == 1)
                    flux[f] = m.Sf[f] * dm[m.owner[f]];
            }
        });
        const std::vector<Vec3> d = o.div(flux);
        for (label c = 0; c < nc; ++c) src[c] += -d[c];
    }
    {
        // nutMeanFlowSource(mult): mult = diffusion terms of k and omega +
        // dNutdbMult(U, Ua) - ka*case_1_Pk*zeroFirstCell*GbyNu0.
        const auto diffusionMult = [&](const fv::volScalarField& primal, const std::vector<scalar>& adj,
                                       const std::vector<scalar>& coeff) {
            std::vector<scalar> sn = snGradMagSf(o, primal, schemes_);
            const std::vector<scalar> af = o.interpolate(adj, true);
            std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
            for (label f = 0; f < o.nf; ++f) flux[f] = af[f] * sn[f];
            for (label b = 0; b < nb; ++b) {
                flux[nIF + b] = 0;
                sn[nIF + b] = 0;
            }
            const std::vector<scalar> dF = o.div(flux), dS = o.div(sn);
            std::vector<scalar> r(static_cast<std::size_t>(n), 0);
            for (label i = 0; i < n; ++i)
                if (o.active(i)) r[i] = (dF[i] - adj[i] * dS[i]) * coeff[i];
            return r;
        };
        const std::vector<scalar> dk = diffusionMult(sst.k(), ka, a.alphaK);
        const std::vector<scalar> dw = diffusionMult(sst.omega(), zwa, a.alphaOmega);
        const std::vector<scalar> du = sstDNutdbMultU(Ua);
        std::vector<SymmTensor> M(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            if (!o.active(i)) continue;
            const scalar mult = dk[i] + dw[i] + du[i] - ka[i] * a.c1Pk[i] * a.zeroFirstCell[i] * a.GbyNu0[i];
            const scalar s = mult * a.a1 * k[i] * (1 - a.c1nut[i]) / (a.b1 * a.F2[i] * a.S[i] * a.S[i] * a.S[i]);
            M[i] = scaleS(twoSymmT(a.gradU[i]), s);
        }
        addTo(symmFluxDiv(M));
    }
    // omegaWallFunction patches: the wall-function production.
    {
        const auto& wf = sst.wallFunctionCoeffs();
        const scalar Cmu25 = std::pow(wf.Cmu, scalar(0.25));
        mem::synchronize();
        const scalar* yw = sst.wallData().y.data();
        const scalar nuw = turbulence_->nu();
        o.forPatches([&](label pi, const Patch& p) {
            if (!a.omegaWF[pi]) return;
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i, b = f - nIF, c = m.owner[f];
                Vec3 sg = (Up_->boundary().data()[b] - Up_->internal().data()[c]) * m.deltaCoeffs[f];
                const scalar ms = mag(sg);
                sg = ms < scalar(1e-150) ? Vec3{} : sg / ms;
                src[c] += ka[c] * a.c1Pk[c] * (nut[nc + b] + nuw) * sg * Cmu25 * std::sqrt(k[c]) * m.deltaCoeffs[f] /
                          (wf.kappa * yw[b]);
            }
        });
    }
    return Array<Vec3>(std::vector<Vec3>(src.begin(), src.begin() + nc));
}

// dNutdbMult(U, Ua, nut, "coeffsDiff") over cells then boundary faces.
std::vector<scalar> AdjointOptimisationSolver::sstDNutdbMultU(const std::vector<Vec3>& Ua) const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const FvMeshView& m = o.m;
    const label nc = o.nc, n = nc + o.nb;
    std::vector<Vec3> snU = snGradMagSf(o, *Up_, schemes_);
    const std::vector<Vec3> Uaf = o.interpolate(Ua, a.revCoeffsDiff);
    std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nf; ++f) flux[f] = dot(Uaf[f], snU[f]);
    o.forPatches([&](label pi, const Patch& p) {
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            if (a.nutBc[pi] == 0) {
                flux[f] = 0;
            } else if (a.nutBc[pi] == 1) {
                snU[f] = Vec3{};
                flux[f] = 0;
            }
        }
    });
    // fluxTranspose = reverseLinear(Ua)*Sf; boundary: the cells' Ua.
    const std::vector<Vec3> Uar = o.interpolate(Ua, true);
    std::vector<Tensor> fT(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nIF; ++f) fT[f] = outer(Uar[f], m.Sf[f]);
    o.forPatches([&](label, const Patch& p) {
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            fT[f] = outer(Ua[m.owner[f]], m.Sf[f]);
        }
    });
    const std::vector<Tensor> dfT = o.div(fT);
    std::vector<scalar> M(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i)
        if (o.active(i)) M[i] = ddotTT(dev2T(a.gradU[i]), dfT[i]);
    o.forPatches([&](label pi, const Patch& p) {
        if (a.nutBc[pi] != 0) return;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, c = m.owner[f];
            M[c] -= dot(innerVT(Ua[c], dev2T(a.gradU[c])), m.Sf[f]) / m.V[c];
        }
    });
    const std::vector<scalar> dF = o.div(flux);
    const std::vector<Vec3> dS = o.div(snU);
    std::vector<scalar> r(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i)
        if (o.active(i)) r[i] = dF[i] - dot(Ua[i], dS[i]) + M[i];
    return r;
}

// dNutdbMult(primal, adjoint, coeff, nut) over cells then boundary faces.
std::vector<scalar> AdjointOptimisationSolver::sstDNutdbMult(const fv::volScalarField& primal,
                                                             const std::vector<scalar>& adj,
                                                             const std::vector<scalar>& coeff) const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const label nc = o.nc, n = nc + o.nb;
    std::vector<scalar> sn = snGradMagSf(o, primal, schemes_);
    const std::vector<scalar> af = o.interpolate(adj, a.revCoeffsDiff);
    std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nf; ++f) flux[f] = af[f] * sn[f];
    o.forPatches([&](label pi, const Patch& p) {
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - o.nIF;
            if (a.nutBc[pi] == 0) {
                sn[f] *= coeff[nc + b] / coeff[o.m.owner[f]];
                flux[f] = 0;
            } else if (a.nutBc[pi] == 1) {
                sn[f] = 0;
                flux[f] = 0;
            }
        }
    });
    const std::vector<scalar> dF = o.div(flux), dS = o.div(sn);
    std::vector<scalar> r(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i)
        if (o.active(i)) r[i] = coeff[i] * (dF[i] - adj[i] * dS[i]);
    return r;
}

// coeffsDifferentiation(primal, adjoint).
std::vector<scalar> AdjointOptimisationSolver::sstCoeffsDifferentiation(const fv::volScalarField& primal,
                                                                        const std::vector<scalar>& adj,
                                                                        const std::vector<int>& bc) const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const label nc = o.nc, n = nc + o.nb;
    std::vector<scalar> sn = snGradMagSf(o, primal, schemes_);
    const std::vector<scalar> af = o.interpolate(adj, a.revCoeffsDiff);
    std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nf; ++f) flux[f] = af[f] * sn[f];
    o.forPatches([&](label pi, const Patch& p) {
        if (bc[pi] == 2) return;
        for (label i = 0; i < p.size; ++i) {
            sn[p.start + i] = 0;
            flux[p.start + i] = 0;
        }
    });
    const std::vector<scalar> dF = o.div(flux), dS = o.div(sn);
    std::vector<scalar> r(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i)
        if (o.active(i)) r[i] = dF[i] - adj[i] * dS[i];
    return r;
}

// dR_dnut over cells then boundary faces (the nutkWallFunction patches set
// per face).
std::vector<scalar> AdjointOptimisationSolver::sstDRdnut() const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const FvMeshView& m = o.m;
    const label nc = o.nc, n = nc + o.nb;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> ka = gather(*ka_), wa = gather(*wa_);
    const std::vector<Vec3> Ua = gather(*Uap_);
    std::vector<scalar> zwa(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i) zwa[i] = a.zeroFirstCell[i] * wa[i];
    const std::vector<scalar> du = sstDNutdbMultU(Ua);
    const std::vector<scalar> dk = sstDNutdbMult(sst.k(), ka, a.alphaK);
    const std::vector<scalar> dw = sstDNutdbMult(sst.omega(), zwa, a.alphaOmega);
    std::vector<scalar> r(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i)
        if (o.active(i)) r[i] = du[i] + dk[i] + dw[i] - a.c1Pk[i] * ka[i] * a.GbyNu0[i] * a.zeroFirstCell[i];
    // nutkWallFunction patches.
    mem::synchronize();
    const scalar* kb = sst.k().boundary().data();
    const scalar* ki = sst.k().internal().data();
    const scalar* wb = sst.omega().boundary().data();
    const scalar* wi = sst.omega().internal().data();
    const Vec3* Ub = Up_->boundary().data();
    const Vec3* Ui = Up_->internal().data();
    o.forPatches([&](label pi, const Patch& p) {
        if (!a.nutkWF[pi]) return;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - o.nIF, c = m.owner[f];
            // patch snGrads: fixedValue-like (b - c)*deltaCoeffs, zeroGradient-like 0.
            const scalar kSn = a.kBc[pi] == 1 ? (kb[b] - ki[c]) * m.deltaCoeffs[f] : scalar(0);
            const scalar wSn = a.omegaBc[pi] == 1 ? (wb[b] - wi[c]) * m.deltaCoeffs[f] : scalar(0);
            if (a.kBc[pi] == 2 || a.omegaBc[pi] == 2 || a.UBc[pi] != 1)
                io::refuse("adjointkOmegaSST", "nutkWallFunction patch " + p.name + " with other k/omega/U conditions");
            const Vec3 USn = (Ub[b] - Ui[c]) * m.deltaCoeffs[f];
            const Vec3 nf = unitNormal(m, f);
            r[nc + b] = -wa[c] * a.zeroFirstCell[c] * a.alphaOmega[nc + b] * wSn - ka[c] * a.alphaK[nc + b] * kSn -
                        dot(Ua[c], USn + innerTV(dev2T(a.gradU[nc + b]), nf));
        }
    });
    return r;
}

// dR_dF1 over cells then boundary faces.
std::vector<scalar> AdjointOptimisationSolver::sstDRdF1() const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const label nc = o.nc, n = nc + o.nb;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega()), nut = gather(sst.nut());
    const std::vector<scalar> ka = gather(*ka_), wa = gather(*wa_);
    std::vector<scalar> zwa(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i) zwa[i] = a.zeroFirstCell[i] * wa[i];
    // divU = div(phi), boundary: the cells'.
    const std::vector<scalar> divU = o.div(faceValues(*phip_));
    const std::vector<scalar> cdk = sstCoeffsDifferentiation(sst.k(), ka, a.kBc);
    const std::vector<scalar> cdw = sstCoeffsDifferentiation(sst.omega(), zwa, a.omegaBc);
    std::vector<scalar> r(static_cast<std::size_t>(n), 0), coeffs(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i) {
        if (!o.active(i)) continue;
        r[i] = nut[i] * (cdk[i] * (a.alphaK1 - a.alphaK2) + cdw[i] * (a.alphaOmega1 - a.alphaOmega2));
        const scalar GP = minS(a.GbyNu0[i], (a.c1 / a.a1) * a.betaStar * om[i] *
                                                maxS(a.a1 * om[i], a.b1 * a.F2[i] * std::sqrt(a.S2[i])));
        coeffs[i] = a.zeroFirstCell[i] * wa[i] *
                    ((a.gamma1 - a.gamma2) * ((2.0 / 3.0) * om[i] * divU[i] - GP) +
                     om[i] * om[i] * (a.beta1 - a.beta2) + a.CDkOmega[i]);
    }
    const auto sameAsCell = [&](label pi) { return a.kBc[pi] == 0 && (a.omegaBc[pi] == 0 || a.omegaWF[pi]); };
    const auto bothFixed = [&](label pi) { return a.kBc[pi] == 1 && a.omegaBc[pi] == 1; };
    o.forPatches([&](label pi, const Patch& p) {
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - o.nIF, c = o.m.owner[f];
            if (sameAsCell(pi) || bothFixed(pi)) r[nc + b] = r[c];
            if (sameAsCell(pi))
                coeffs[nc + b] = 0;
            else if (bothFixed(pi))
                coeffs[nc + b] = coeffs[c];
        }
    });
    for (label i = 0; i < n; ++i) r[i] += coeffs[i];
    return r;
}

// The F1 sources of the wa (var 2) or ka (var 1) equation, cells only:
// dR_dF1*dF1_dX - div(interpolate(dR_dF1*dF1_dGradX) & Sf).
std::vector<scalar> AdjointOptimisationSolver::sstF1Source(int var) const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const FvMeshView& m = o.m;
    const label nc = o.nc, n = nc + o.nb;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega());
    const std::vector<scalar> y = sstWallDistance(o, sst);
    const scalar nu = turbulence_->nu();
    const std::vector<scalar> dR = sstDRdF1();
    std::vector<scalar> dX(static_cast<std::size_t>(n), 0);
    std::vector<Vec3> dG(static_cast<std::size_t>(n), Vec3{});
    for (label i = 0; i < n; ++i) {
        if (!o.active(i)) continue;
        const scalar arg1 = arg1Of(a, k[i], om[i], y[i], a.CDkOmegaPlus[i], nu);
        const scalar pre = 4 * cube(arg1) * (scalar(1) - a.F1[i] * a.F1[i]);
        if (var == 2) {
            dX[i] = pre * (-a.c1F1[i] * std::sqrt(k[i]) / (a.betaStar * om[i] * om[i] * y[i]) -
                           a.c2F1[i] * scalar(500) * nu / sq(om[i] * y[i]) +
                           a.c3F1[i] * scalar(4) * a.alphaOmega2 * k[i] / sq(a.CDkOmegaPlus[i] * y[i]) *
                               a.CDkOmega[i] / om[i]);
        } else {
            dX[i] = pre * (a.c1F1[i] * 0.5 / (a.betaStar * om[i] * std::sqrt(k[i]) * y[i]) +
                           a.c4F1[i] * scalar(4) * a.alphaOmega2 / (a.CDkOmegaPlus[i] * sq(y[i])));
        }
        const scalar g = -a.c3F1[i] * scalar(4) * cube(arg1) * (scalar(1) - a.F1[i] * a.F1[i]) * scalar(8) * k[i] *
                         sq(a.alphaOmega2 / (a.CDkOmegaPlus[i] * y[i])) / om[i];
        dG[i] = dR[i] * (g * (var == 2 ? a.gradK[i] : a.gradOmega[i]));
    }
    const std::vector<Vec3> dGf = o.interpolate(dG, var == 2 ? a.revDivDRdGradOmega : a.revDivDRdGradK);
    std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nf; ++f) flux[f] = dot(dGf[f], m.Sf[f]);
    const std::vector<scalar> d = o.div(flux);
    std::vector<scalar> r(static_cast<std::size_t>(nc));
    for (label c = 0; c < nc; ++c) r[c] = dR[c] * dX[c] - d[c];
    return r;
}

// The CDkOmega source of the wa (var 2) or ka (var 1) equation, cells only:
// div(interpolate(2 zeroFirstCell (1 - F1) alphaOmega2/omega wa grad(k or omega)) & Sf).
std::vector<scalar> AdjointOptimisationSolver::sstCDkOmegaSource(int var) const {
    const AdjointSST& a = *sst_;
    const Ops o(*ctx_);
    const FvMeshView& m = o.m;
    const label nc = o.nc, n = nc + o.nb;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> om = gather(sst.omega()), wa = gather(*wa_);
    std::vector<Vec3> s(static_cast<std::size_t>(n), Vec3{});
    for (label i = 0; i < n; ++i)
        if (o.active(i))
            s[i] = (2. * a.zeroFirstCell[i] * (1. - a.F1[i]) * a.alphaOmega2 / om[i] * wa[i]) *
                   (var == 2 ? a.gradK[i] : a.gradOmega[i]);
    o.forPatches([&](label pi, const Patch& p) {
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, b = f - o.nIF;
            if (var == 2) {
                if (a.omegaBc[pi] == 0 || a.omegaWF[pi])
                    s[nc + b] = Vec3{};
                else if (a.omegaBc[pi] == 1)
                    s[nc + b] = s[m.owner[f]];
            } else {
                if (a.kBc[pi] == 0)
                    s[nc + b] = Vec3{};
                else if (a.kBc[pi] == 1)
                    s[nc + b] = s[m.owner[f]];
            }
        }
    });
    const std::vector<Vec3> sf = o.interpolate(s, a.revSource);
    std::vector<scalar> flux(static_cast<std::size_t>(o.nf));
    for (label f = 0; f < o.nf; ++f) flux[f] = dot(sf[f], m.Sf[f]);
    const std::vector<scalar> d = o.div(flux);
    return std::vector<scalar>(d.begin(), d.begin() + nc);
}

void AdjointOptimisationSolver::sstCorrect() {
    sstUpdatePrimalRelatedFields();
    const AdjointSST& a = *sst_;
    const fv::FvContext& ctx = *ctx_;
    const Ops o(ctx);
    const FvMeshView& m = o.m;
    const label nc = o.nc, nIF = o.nIF;
    models::KOmegaSST& sst = *primalSST_;
    for (const Objective& ob : objectives_)
        if (!ob.dJdTMvar1Cell.empty())
            io::refuse("adjointkOmegaSST", "objectives with turbulence-model sources and adjointkOmegaSST");
    const std::vector<scalar> dRdnut = sstDRdnut();
    const std::vector<scalar> divU = o.div(faceValues(*phip_));
    std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega());
    fv::surfaceScalarField negPhi(ctx, "(-phi)");
    {
        const scalar* ph = phip_->values().data();
        scalar* np = negPhi.values().data();
        for (label f = 0; f < ctx.nFaces(); ++f) np[f] = -ph[f];
    }
    const auto solveEqn = [&](fv::fvScalarMatrix& M, fv::volScalarField& psi) {
        logSolve(M.solve(linearSolver(psi.name())));
        psi.correctBoundaryConditions();
    };
    const auto relax = [&](fv::fvScalarMatrix& M, const fv::volScalarField& psi) {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", psi.name(), false);
        if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    };
    const auto convection = [&](fv::volScalarField& psi) {
        const fv::DivScheme ds = schemes_.div("div(-" + phip_->name() + "," + psi.name() + ")");
        const fv::GradScheme gn = schemes_.grad("grad(" + psi.name() + ")");
        const fv::GradScheme dg = ds.interp.gradName.empty() ? gn : schemes_.grad(ds.interp.gradName);
        return fv::fvm::div(negPhi, psi, ds, dg);
    };
    // dGPrime_domega, dGPrime_dk (cells).
    std::vector<scalar> dGPdw(static_cast<std::size_t>(nc)), dGPdk(static_cast<std::size_t>(nc));
    {
        std::vector<scalar> y(static_cast<std::size_t>(nc));
        mem::synchronize();
        for (label c = 0; c < nc; ++c) y[c] = sst.yCells().data()[c];
        const scalar nu = turbulence_->nu();
        for (label c = 0; c < nc; ++c) {
            const scalar ki = k[c], wi = om[c], F2 = a.F2[c], S = a.S[c];
            const scalar arg2 = minS(maxS((scalar(2) / a.betaStar) * std::sqrt(ki) / (wi * y[c]),
                                          scalar(500) * nu / (sq(y[c]) * wi)),
                                     scalar(100));
            const scalar dF2dw = -scalar(2) * arg2 * (1 - F2 * F2) *
                                 (a.c2nut[c] * scalar(2) * std::sqrt(ki) / (a.betaStar * sq(wi) * y[c]) +
                                  a.c3nut[c] * scalar(500) * nu / sq(wi * y[c]));
            const scalar dF2dk = a.c2nut[c] * scalar(2) * arg2 * (1 - F2 * F2) / (a.betaStar * wi * y[c] * std::sqrt(ki));
            const scalar pre = a.c2GP[c] * a.c1 * a.betaStar / a.a1;
            dGPdw[c] = pre * (maxS(a.a1 * wi, a.b1 * F2 * S) + a.c1nut[c] * a.a1 * wi +
                              (scalar(1) - a.c1nut[c]) * wi * a.b1 * S * dF2dw);
            dGPdk[c] = pre * wi * a.b1 * S * dF2dk;
        }
    }

    // ---- wa
    {
        fv::volScalarField& wa = *wa_;
        const std::vector<scalar> ka = gather(*ka_);
        const auto Dw = scatter(ctx, "DomegaEff", a.DOmegaEff);
        fv::fvScalarMatrix M = convection(wa);
        {
            std::vector<scalar> s(static_cast<std::size_t>(nc));
            for (label c = 0; c < nc; ++c) s[c] = a.zeroFirstCell[c] * divU[c];
            M.addSuSp(Array<scalar>(s));
        }
        M -= fv::fvm::laplacian(Dw, wa, schemes_.laplacian("laplacian(DomegaEff," + wa.name() + ")"),
                                schemes_.grad("grad(" + wa.name() + ")"));
        {
            // waEqnSourceFromCDkOmega: SuSp(zeroFirstCell (1 - F1) CDkOmega/omega) + div(...).
            std::vector<scalar> s(static_cast<std::size_t>(nc));
            for (label c = 0; c < nc; ++c) s[c] = a.zeroFirstCell[c] * (1. - a.F1[c]) * a.CDkOmega[c] / om[c];
            M.addSuSp(Array<scalar>(s));
            M.addSource(Array<scalar>(sstCDkOmegaSource(2)), -1);
        }
        M.addSource(Array<scalar>(sstF1Source(2)), -1);
        std::vector<scalar> s1(static_cast<std::size_t>(nc)), sp(static_cast<std::size_t>(nc)),
            susp(static_cast<std::size_t>(nc)), s2(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) {
            s1[c] = dRdnut[c] * a.dnutdomega[c];
            sp[c] = a.zeroFirstCell[c] * scalar(2.) * a.beta[c] * om[c];
            susp[c] = a.zeroFirstCell[c] * a.gamma[c] * ((2.0 / 3.0) * divU[c] - dGPdw[c]);
            s2[c] = (a.c2Pk[c] * a.c1 - scalar(1)) * a.betaStar * k[c] * ka[c];
        }
        M.addSource(Array<scalar>(s1), -1);
        M.addSp(Array<scalar>(sp));
        M.addSuSp(Array<scalar>(susp));
        M.addSource(Array<scalar>(s2), 1);
        fvOptions_->addSupKinematic(M);
        // waWallFunction::manipulateMatrix: the first cells' diagonal one,
        // their columns and boundary coefficients zero.
        if (!a.firstCells.empty()) {
            mem::synchronize();
            auto& A = M.ldu();
            Span<scalar> diag = A.diag();
            Span<scalar> up = A.upper();
            Span<scalar> lo = A.lower();
            scalar* ic = M.internalCoeffs().data();
            scalar* bc = M.boundaryCoeffs().data();
            for (label c : a.firstCells) diag[c] = 1;
            for (label c : a.firstCells) {
                for (label j = m.cellFaceOffsets[c]; j < m.cellFaceOffsets[c + 1]; ++j) {
                    const label f = m.cellFaces[j];
                    if (f < nIF) {
                        if (c == m.owner[f])
                            lo[f] = 0;
                        else
                            up[f] = 0;
                    } else {
                        ic[f - nIF] = 0;
                        bc[f - nIF] = 0;
                    }
                }
            }
        }
        relax(M, wa);
        fvOptions_->constrain(M);
        solveEqn(M, wa);
    }

    // ---- ka
    {
        fv::volScalarField& ka = *ka_;
        const std::vector<scalar> wa = gather(*wa_);
        const auto Dk = scatter(ctx, "DkEff", a.DkEff);
        fv::fvScalarMatrix M = convection(ka);
        M.addSuSp(Array<scalar>(std::vector<scalar>(divU.begin(), divU.begin() + nc)));
        M -= fv::fvm::laplacian(Dk, ka, schemes_.laplacian("laplacian(DkEff," + ka.name() + ")"),
                                schemes_.grad("grad(" + ka.name() + ")"));
        std::vector<scalar> sp(static_cast<std::size_t>(nc)), s1(static_cast<std::size_t>(nc)),
            susp(static_cast<std::size_t>(nc)), s2(static_cast<std::size_t>(nc)), s3(static_cast<std::size_t>(nc));
        mem::synchronize();
        const scalar* kai = ka.internal().data();
        for (label c = 0; c < nc; ++c) {
            sp[c] = a.betaStar * om[c];
            s1[c] = a.c2Pk[c] * a.c1 * a.betaStar * om[c] * kai[c];
            susp[c] = scalar(2.0 / 3.0) * divU[c];
            s2[c] = dRdnut[c] * a.dnutdk[c];
            s3[c] = a.zeroFirstCell[c] * a.gamma[c] * dGPdk[c] * wa[c];
        }
        M.addSp(Array<scalar>(sp));
        M.addSource(Array<scalar>(s1), 1);
        M.addSuSp(Array<scalar>(susp));
        M.addSource(Array<scalar>(sstCDkOmegaSource(1)), -1);
        M.addSource(Array<scalar>(sstF1Source(1)), -1);
        M.addSource(Array<scalar>(s2), -1);
        M.addSource(Array<scalar>(s3), 1);
        fvOptions_->addSupKinematic(M);
        relax(M, ka);
        // addWallFunctionTerms (nutkWallFunction patches).
        {
            const auto& wf = sst.wallFunctionCoeffs();
            const scalar Cmu25 = std::pow(wf.Cmu, scalar(0.25)), kappa = wf.kappa, E = wf.E, ypl = wf.yPlusLam();
            mem::synchronize();
            const scalar* yw = sst.wallData().y.data();
            const scalar nuw = turbulence_->nu();
            const scalar* nutb = sst.nut().boundary().data();
            const Vec3* Ub = Up_->boundary().data();
            const Vec3* Ui = Up_->internal().data();
            scalar* src = M.source().data();
            const std::vector<scalar> kaV = gather(ka);
            o.forPatches([&](label pi, const Patch& p) {
                if (!a.nutkWF[pi]) return;
                for (label i = 0; i < p.size; ++i) {
                    const label f = p.start + i, b = f - nIF, c = m.owner[f];
                    const scalar sqrtk = std::sqrt(k[c]);
                    const scalar yPlus = Cmu25 * yw[b] * sqrtk / nuw;
                    const scalar logEyPlus = std::log(E * yPlus);
                    const scalar dnut_dyPlus = nuw * kappa * (logEyPlus - 1) / sq(logEyPlus);
                    const scalar dyPlus_dk = Cmu25 * yw[b] / (2 * nuw * sqrtk);
                    const scalar dnut_dk = dnut_dyPlus * dyPlus_dk;
                    // kaqRWallFunction::manipulateMatrix: the objectives' dJ/dnut.
                    if (ypl < yPlus && a.kaqRWF[pi]) {
                        scalar dJdnut = 0;
                        for (const Objective& ob : objectives_)
                            if (!ob.dJdnut.empty()) dJdnut += ob.weight * ob.dJdnut[b];
                        src[c] -= dJdnut * dnut_dk * m.magSf[f];
                    }
                    if (ypl < yPlus) src[c] -= dRdnut[nc + b] * dnut_dk * m.magSf[f];
                    if (a.omegaWF[pi]) {
                        const scalar magGradUw = mag((Ub[b] - Ui[c]) * m.deltaCoeffs[f]);
                        const scalar denom = Cmu25 * kappa * yw[b];
                        const scalar omegaLog = sqrtk / denom;
                        src[c] += wa[c] * omegaLog / om[c] / (2 * sqrtk * denom);
                        src[c] += a.c1Pk[c] * kaV[c] * m.V[c] *
                                  ((nutb[b] + nuw) * magGradUw * Cmu25 / (2.0 * sqrtk * kappa * yw[b]));
                        if (ypl < yPlus)
                            src[c] += a.c1Pk[c] * kaV[c] * m.V[c] * dnut_dk * magGradUw * Cmu25 * sqrtk /
                                      (kappa * yw[b]);
                    }
                }
            });
        }
        fvOptions_->constrain(M);
        solveEqn(M, ka);
    }
}

// ---- sensitivities ----------------------------------------------------------------

// adjointkOmegaSST::FISensitivityTerm, cells then boundary faces (the
// boundary values are not used: the term has zeroGradient patches).
std::vector<Tensor> AdjointOptimisationSolver::sstFISensitivityTerm() const {
    const AdjointSST& a = *sst_;
    const fv::FvContext& ctx = *ctx_;
    const Ops o(ctx);
    const FvMeshView& m = o.m;
    const label nc = o.nc, n = nc + o.nb;
    const models::KOmegaSST& sst = *primalSST_;
    const std::vector<scalar> k = gather(sst.k()), om = gather(sst.omega()), nut = gather(sst.nut());
    const std::vector<scalar> ka = gather(*ka_), wa = gather(*wa_);
    const std::vector<scalar> y = sstWallDistance(o, sst);
    const scalar nu = turbulence_->nu();
    // -X*div(scheme(primal)*linear(U)*Sf)
    const std::vector<Vec3> Uf = o.interpolate(gather(*Up_));
    const auto convDiv = [&](const fv::volScalarField& primal) {
        const fv::DivScheme ds = schemes_.div("div(" + phip_->name() + "," + primal.name() + ")");
        const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + primal.name() + ")"
                                                                           : ds.interp.gradName);
        const std::vector<scalar> pf = faceValues(fv::fvc::interpolate(*phip_, primal, ds.interp, gs));
        std::vector<Tensor> flux(static_cast<std::size_t>(o.nf));
        for (label f = 0; f < o.nf; ++f) flux[f] = outer(pf[f] * Uf[f], m.Sf[f]);
        return o.div(flux);
    };
    const std::vector<Tensor> cK = convDiv(sst.k()), cW = convDiv(sst.omega());
    // T(grad(D*grad(X)))
    const auto gradOf = [&](const std::string& name, const std::vector<Vec3>& v) {
        return gather(fv::fvc::grad(scatter(ctx, name, v), schemes_.grad("grad(" + name + ")")));
    };
    std::vector<Vec3> DkGk(static_cast<std::size_t>(n)), DwGw(static_cast<std::size_t>(n));
    std::vector<scalar> zwa(static_cast<std::size_t>(n), 0);
    for (label i = 0; i < n; ++i) {
        DkGk[i] = a.DkEff[i] * a.gradK[i];
        DwGw[i] = a.DOmegaEff[i] * a.gradOmega[i];
        zwa[i] = wa[i] * a.zeroFirstCell[i];
    }
    const std::vector<Tensor> gDk = gradOf("(DkEff*rasModel::gradK)", DkGk);
    const std::vector<Tensor> gDw = gradOf("(DomegaEff*rasModel::gradOmega)", DwGw);
    const std::vector<Vec3> gKa = gather(fv::fvc::grad(*ka_, schemes_.grad("grad(" + ka_->name() + ")")));
    const std::vector<Vec3> gZwa = gather(
        fv::fvc::grad(scatter(ctx, "(" + wa_->name() + "*zeroFirstCell)", zwa),
                      schemes_.grad("grad((" + wa_->name() + "*zeroFirstCell))")));
    const std::vector<scalar> dRdnut = sstDRdnut(), dRdF1 = sstDRdF1();
    std::vector<Tensor> out(static_cast<std::size_t>(n), Tensor{});
    for (label c = 0; c < nc; ++c) {
        const Tensor& g = a.gradU[c];
        const scalar arg1 = arg1Of(a, k[c], om[c], y[c], a.CDkOmegaPlus[c], nu);
        const scalar pre = scalar(4) * cube(arg1) * (scalar(1) - a.F1[c] * a.F1[c]) * scalar(8) * k[c] *
                           sq(a.alphaOmega2 / (a.CDkOmegaPlus[c] * y[c])) / om[c];
        const Vec3 dF1dGradK = (-a.c3F1[c] * pre) * a.gradOmega[c];
        const Vec3 dF1dGradOmega = (-a.c3F1[c] * pre) * a.gradK[c];
        Tensor t = -(ka[c] * cK[c]);
        t = t + ka[c] * transpose(gDk[c]);
        t = t - a.DkEff[c] * outer(gKa[c], a.gradK[c]);
        t = t - wa[c] * a.zeroFirstCell[c] * cW[c];
        t = t + wa[c] * a.zeroFirstCell[c] * transpose(gDw[c]);
        t = t - a.DOmegaEff[c] * outer(gZwa[c], a.gradOmega[c]);
        t = t + ((a.c1GP[c] * wa[c] * a.gamma[c] + a.c1Pk[c] * ka[c] * nut[c]) * 2.) *
                    transpose(innerTS(g, devTwoSymmT(g))) * a.zeroFirstCell[c];
        t = t + ((dRdnut[c] * a.a1 * k[c] / (a.b1 * a.S[c] * a.S[c] * a.S[c] * a.F2[c]) +
                  wa[c] * a.zeroFirstCell[c] * a.gamma[c] * a.c2GP[c] * (a.c1 / a.a1) * a.betaStar * om[c] * a.b1 *
                      a.F2[c] / a.S[c]) *
                 transpose(innerTS(g, twoSymmT(g)))) *
                    (1. - a.c1nut[c]);
        t = t + (2. * wa[c] * (1. - a.F1[c]) * a.alphaOmega2 / om[c] * a.zeroFirstCell[c]) *
                    (outer(a.gradOmega[c], a.gradK[c]) + outer(a.gradK[c], a.gradOmega[c]));
        t = t - dRdF1[c] * (outer(dF1dGradK, a.gradK[c]) + outer(dF1dGradOmega, a.gradOmega[c]));
        out[c] = t;
    }
    // zeroGradient patches.
    for (label b = 0; b < o.nb; ++b)
        if (o.act[b]) out[nc + b] = out[m.owner[o.nIF + b]];
    return out;
}

}  // namespace vela::solvers
