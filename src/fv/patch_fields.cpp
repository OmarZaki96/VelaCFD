// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/patch_fields.hpp"

#include <cstdio>
#include <stdexcept>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/electrostatic_deposition_patch_field.hpp"
#include "vela/fv/expr_patch_fields.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/mapped_mixed_field_patch_field.hpp"
#include "vela/fv/thermal_shell_patch_field.hpp"
#include "vela/fv/time_varying_mapped_patch_field.hpp"
#include "vela/fv/turbulent_inlet_patch_fields.hpp"
#include "vela/fv/velocity_film_shell_patch_field.hpp"
#include "vela/fv/vibration_shell_patch_field.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

template <class T>
std::vector<T> expand(const std::vector<T>& v, label n, const T& def, const char* what, const std::string& patch,
                      bool required) {
    // Patches without faces on this processor (decomposed cases) have
    // empty lists ("value nonuniform 0()").
    if (n == 0) return {};
    if (v.empty()) {
        if (required) {
            throw std::runtime_error("patch " + patch + ": missing entry '" + what + "'");
        }
        return std::vector<T>(n, def);
    }
    if (v.size() == 1) return std::vector<T>(n, v[0]);
    if (static_cast<label>(v.size()) != n) {
        throw std::runtime_error("patch " + patch + ": entry '" + what + "' has wrong size (" +
                                 std::to_string(v.size()) + " values, " + std::to_string(n) + " faces)");
    }
    return v;
}

template <class T>
T zeroOf() {
    return FieldTraits<T>::uniform(0);
}

// Mirror of an internal value across a plane with unit normal n.
VELA_HD inline scalar mirrorHalf(const Vec3&, scalar v) { return v; }
VELA_HD inline Vec3 mirrorHalf(const Vec3& n, const Vec3& v) { return v - n * dot(n, v); }
// Tensors: average of the value and its mirror image R v R^T, R = I - 2 n n.
VELA_HD inline Tensor mirrorHalf(const Vec3& n, const Tensor& v) {
    const scalar nn[3] = {n.x, n.y, n.z};
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k)
                for (int l = 0; l < 3; ++l) {
                    const scalar Rik = (i == k ? scalar(1) : scalar(0)) - 2 * nn[i] * nn[k];
                    const scalar Rjl = (j == l ? scalar(1) : scalar(0)) - 2 * nn[j] * nn[l];
                    s += Rik * v[3 * k + l] * Rjl;
                }
            r[3 * i + j] = scalar(0.5) * (v[3 * i + j] + s);
        }
    return r;
}

// snGradTransformDiag of basicSymmetry: |n| per component for vectors;
// scalars (and, as a simplification, tensors) behave as zeroGradient.
VELA_HD inline scalar transformDiag(const Vec3&, scalar) { return 0; }
VELA_HD inline Vec3 transformDiag(const Vec3& n, const Vec3&) {
    return {n.x < 0 ? -n.x : n.x, n.y < 0 ? -n.y : n.y, n.z < 0 ? -n.z : n.z};
}
VELA_HD inline Tensor transformDiag(const Vec3&, const Tensor&) { return Tensor{}; }
// symmTensors (OpenFOAM basicSymmetry): the mirror average with
// R = I - 2 n n, and snGradTransformDiag sqr(|n| per component).
VELA_HD inline SymmTensor mirrorHalf(const Vec3& n, const SymmTensor& v) {
    const Tensor t = mirrorHalf(n, Tensor{v.xx, v.xy, v.xz, v.xy, v.yy, v.yz, v.xz, v.yz, v.zz});
    return {t.xx, t.xy, t.xz, t.yy, t.yz, t.zz};
}
VELA_HD inline SymmTensor transformDiag(const Vec3& n, const SymmTensor&) {
    return sqr(Vec3{n.x < 0 ? -n.x : n.x, n.y < 0 ? -n.y : n.y, n.z < 0 ? -n.z : n.z});
}
// Gradients of symmTensors are never on symmetry patches' equations; they
// behave as zeroGradient there (as tensors).
VELA_HD inline SymmTensorGrad mirrorHalf(const Vec3&, const SymmTensorGrad& v) { return v; }
VELA_HD inline SymmTensorGrad transformDiag(const Vec3&, const SymmTensorGrad&) { return SymmTensorGrad{}; }

}  // namespace

template <class T>
PatchField<T>::PatchField(const FvContext& ctx, label patchi) : ctx_(ctx), patchi_(patchi) {
    const Patch& p = ctx.patches().at(patchi);
    start_ = p.start;
    size_ = p.size;
    bstart_ = p.start - ctx.nInternalFaces();
}

template <class T>
const scalar* PatchField<T>::patchFlux(const PatchUpdateArgs& args, const std::string& phiName) const {
    if (args.phiBoundary && (!args.phiName || phiName == args.phiName)) return args.phiBoundary + bstart_;
    const SurfaceField<scalar>* phi = ctx_.registry().surfaceScalar(phiName);
    if (!phi && args.phiBoundary) return args.phiBoundary + bstart_;
    if (!phi) {
        throw std::runtime_error("patch " + ctx_.patches()[patchi_].name + " (" + type() + "): flux field '" + phiName +
                                 "' is not available");
    }
    return phi->boundaryData() + bstart_;
}

template <class T>
const scalar* PatchField<T>::patchValues(const std::string& name) const {
    const VolField<scalar>* f = ctx_.registry().scalarField(name);
    if (!f) {
        throw std::runtime_error("patch " + ctx_.patches()[patchi_].name + " (" + type() + "): field '" + name +
                                 "' is not available");
    }
    return f->boundary().data() + bstart_;
}

template <class T>
const Vec3* PatchField<T>::patchVectorValues(const std::string& name) const {
    const VolField<Vec3>* f = ctx_.registry().vectorField(name);
    if (!f) {
        throw std::runtime_error("patch " + ctx_.patches()[patchi_].name + " (" + type() + "): vector field '" + name +
                                 "' is not available");
    }
    return f->boundary().data() + bstart_;
}

// ------------------------------------------------------------ mixed
// Sets a patch array from a dictionary entry (one value or one per face)
// without a host copy when the value is uniform.
template <class T>
void setPatchArray(Array<T>& dst, const std::vector<T>& v, label n, const T& def, const char* what,
                   const std::string& patch, bool required) {
    if (n == 0) {
        dst = Array<T>(0);
        return;
    }
    if (v.size() > 1) {
        dst.assign(expand(v, n, def, what, patch, required));
    } else {
        if (v.empty() && required) throw std::runtime_error("patch " + patch + ": missing entry '" + what + "'");
        fillArray(dst, n, v.empty() ? def : v[0]);
    }
}

template <class T>
MixedPatchField<T>::MixedPatchField(const FvContext& ctx, label patchi, Kind kind, const PatchFieldSpec<T>& spec)
    : PatchField<T>(ctx, patchi), kind_(kind), typeName_(spec.type) {
    const label n = this->size_;
    const std::string& pn = ctx.patches()[patchi].name;
    const T z = zeroOf<T>();
    // Uniform parameters stay implicit (no arrays, no fill kernels) until
    // someone asks for the arrays; per-face entries are stored at once.
    const auto uniform = [&](const std::vector<T>& v, const char* what, bool required) {
        if (v.empty() && required && n > 0) throw std::runtime_error("patch " + pn + ": missing entry '" + what + "'");
        return v.size() <= 1;
    };
    const auto first = [&](const std::vector<T>& v) { return v.empty() ? z : v[0]; };
    fileValueAndGradient_ = kind == Kind::fixedGradient &&
                            (spec.type == "fixedFluxPressure" || spec.type == "fixedFluxExtrapolatedPressure") &&
                            !spec.value.empty() && spec.dict && spec.dict->found("value") &&
                            spec.dict->found("gradient");
    switch (kind) {
        case Kind::fixedValue:
        case Kind::calculated:
            if (uniform(spec.value, "value", kind == Kind::fixedValue)) {
                setImplicit(first(spec.value), z, 1);
            } else {
                setPatchArray(refValue_, spec.value, n, z, "value", pn, kind == Kind::fixedValue);
                fillArray(refGrad_, n, z);
                fillArray(valueFraction_, n, scalar(1));
            }
            break;
        case Kind::zeroGradient:
            setImplicit(z, z, 0);
            break;
        case Kind::fixedGradient:
            if (uniform(spec.gradient, "gradient", true)) {
                setImplicit(z, first(spec.gradient), 0);
            } else {
                fillArray(refValue_, n, z);
                setPatchArray(refGrad_, spec.gradient, n, z, "gradient", pn, true);
                fillArray(valueFraction_, n, scalar(0));
            }
            break;
        case Kind::inletOutlet:
        case Kind::outletInlet: {
            const char* key = kind == Kind::inletOutlet ? "inletValue" : "outletValue";
            // valueFraction 1 until the first updateCoeffs with a flux: the
            // patch starts at inletValue when it has no "value" entry. In
            // v2412 inletOutlet and outletInlet start from the cell values
            // instead (extrapolateInternal), so valueFraction 0.
            const bool fromCells =
                spec.value.empty() && io::v2412Dialect() && (spec.type == "inletOutlet" || spec.type == "outletInlet");
            const scalar vf0 = fromCells ? scalar(0) : scalar(1);
            if (uniform(spec.inletValue, key, true)) {
                setImplicit(first(spec.inletValue), z, vf0);
            } else {
                setPatchArray(refValue_, spec.inletValue, n, z, key, pn, true);
                fillArray(refGrad_, n, z);
                fillArray(valueFraction_, n, vf0);
            }
            break;
        }
        case Kind::mixed:
            setPatchArray(refValue_, spec.refValue, n, z, "refValue", pn, true);
            setPatchArray(refGrad_, spec.refGradient, n, z, "refGradient", pn, true);
            setPatchArray(valueFraction_, spec.valueFraction, n, scalar(0), "valueFraction", pn, true);
            break;
    }
    if (typeName_.empty()) typeName_ = "mixed";
    if (spec.dict && spec.dict->found("phi")) phiName_ = spec.dict->template get<std::string>("phi");
}

template <class T>
void MixedPatchField<T>::setImplicit(const T& rv, const T& rg, scalar vf) {
    implicit_ = this->size_ > 0;
    rv0_ = rv;
    rg0_ = rg;
    vf0_ = vf;
}

template <class T>
MixedPatchField<T>::MixedPatchField(const FvContext& ctx, label patchi, Kind kind, const PatchFieldSpec<T>& spec,
                                    std::string typeName)
    : MixedPatchField(ctx, patchi, kind, spec) {
    typeName_ = std::move(typeName);
    coeffSnGrad_ = typeName_ == "multiphaseExternalTemperature";
}

template <class T>
void MixedPatchField<T>::materialise() const {
    if (!implicit_) return;
    implicit_ = false;
    fillArray(refValue_, this->size_, rv0_);
    fillArray(refGrad_, this->size_, rg0_);
    fillArray(valueFraction_, this->size_, vf0_);
}

template <class T>
void MixedPatchField<T>::startFromCells() {
    if (implicit_)
        vf0_ = 0;
    else
        fillArray(valueFraction_, this->size_, scalar(0));
}

template <class T>
std::string MixedPatchField<T>::type() const {
    return typeName_;
}

template <class T>
void MixedPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (kind_ != Kind::inletOutlet && kind_ != Kind::outletInlet) return;
    if (this->size_ == 0) return;
    // Without a flux (fields used outside a flow solver) the valueFraction
    // stays as it is.
    if (!args.phiBoundary && !this->ctx_.registry().surfaceScalar(phiName_)) {
        this->updated_ = false;
        return;
    }
    const scalar* phi = this->patchFlux(args, phiName_);
    fluxSeen_ = true;
    coeffsSinceEval_ = true;
    materialise();
    scalar* vf = valueFraction_.data();
    const bool inlet = kind_ == Kind::inletOutlet;
    // inletOutlet: fixed value where flow enters (phi < 0), zero gradient where it leaves.
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar ph = phi[i];
            vf[i] = inlet ? (ph >= 0 ? scalar(0) : scalar(1)) : (ph >= 0 ? scalar(1) : scalar(0));
        });
}

template <class T>
void MixedPatchField<T>::evaluate(const T* internal, T* boundary) const {
    fromFile_ = coeffsSinceEval_ = mapped_ = false;
    if (freeCalculated_) return;
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* b = boundary + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    const T rv0 = rv0_, rg0 = rg0_;
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar w = vf ? vf[i] : vf0;
            const T iF = internal[m.owner[f]];
            b[i] = w * (rv ? rv[i] : rv0) + (scalar(1) - w) * (iF + (rg ? rg[i] : rg0) / m.deltaCoeffs[f]);
        });
}

template <class T>
void PatchField<T>::assign(const T* values, T* boundary) const {
    const label b0 = bstart_;
    parallel_for(size_, VELA_LAMBDA(label i) { boundary[b0 + i] = values[b0 + i]; });
}

template <class T>
bool MixedPatchField<T>::fixesValue() const {
    if (kind_ == Kind::mixed && typeName_ == "externalWallHeatFluxTemperature" && !io::foundationLibraries())
        return false;
    if (freeCalculated_ || notFixing_) return false;
    return kind_ == Kind::fixedValue || kind_ == Kind::calculated || kind_ == Kind::mixed ||
           kind_ == Kind::inletOutlet || kind_ == Kind::outletInlet;
}

template <class T>
void MixedPatchField<T>::assign(const T* values, T* boundary) const {
    if (kind_ != Kind::inletOutlet) {
        PatchField<T>::assign(values, boundary);
        return;
    }
    // Never updated with a flux: OpenFOAM's valueFraction is still the
    // constructor's 0, so the values are taken as they are.
    if (!fluxSeen_) {
        PatchField<T>::assign(values, boundary);
        return;
    }
    const label b0 = this->bstart_;
    const T* rv = refValue_.data();
    const scalar* vf = valueFraction_.data();
    const T rv0 = rv0_;
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar w = vf ? vf[i] : vf0;
            boundary[b0 + i] = w * (rv ? rv[i] : rv0) + (scalar(1) - w) * values[b0 + i];
        });
}

template <class T>
MixedEval<T> MixedPatchField<T>::evalParams() const {
    MixedEval<T> e;
    e.start = this->start_;
    e.bstart = this->bstart_;
    e.size = this->size_;
    e.rv = refValue_.data();
    e.rg = refGrad_.data();
    e.vf = valueFraction_.data();
    e.rv0 = rv0_;
    e.rg0 = rg0_;
    e.vf0 = vf0_;
    return e;
}

template <class T>
struct MixedBatch {
    MixedEval<T> p[maxMixedBatch];
    label end[maxMixedBatch] = {};  // running face count
    int n = 0;
    int unused = 0;  // no padding bytes (see Word)
};

template <class T>
void mixedBatch(const FvContext& ctx, const MixedEval<T>* patches, int n, MixedOp operation, const T* internal,
                T* out) {
    const Word<MixedOp> op{operation};
    MixedBatch<T> B;
    label total = 0;
    for (int k = 0; k < n; ++k) {
        B.p[k] = patches[k];
        total += patches[k].size;
        B.end[k] = total;
    }
    B.n = n;
    if (total == 0) return;
    const FvMeshView m = ctx.mesh().view();
    // Same arithmetic as the MixedPatchField member of each operation.
    parallel_for(
        total, VELA_LAMBDA(label j) {
            int k = 0;
            while (j >= B.end[k]) ++k;
            const MixedEval<T>& e = B.p[k];
            const label i = j - (k > 0 ? B.end[k - 1] : 0);
            const label f = e.start + i;
            const scalar w = e.vf ? e.vf[i] : e.vf0;
            T& o = out[e.bstart + i];
            switch (op) {
                case MixedOp::evaluate:
                    o = w * (e.rv ? e.rv[i] : e.rv0) +
                        (scalar(1) - w) * (internal[m.owner[f]] + (e.rg ? e.rg[i] : e.rg0) / m.deltaCoeffs[f]);
                    break;
                case MixedOp::valueInternalCoeffs:
                    o = FieldTraits<T>::uniform(scalar(1) - w);
                    break;
                case MixedOp::valueBoundaryCoeffs:
                    o = w * (e.rv ? e.rv[i] : e.rv0) + (scalar(1) - w) * (e.rg ? e.rg[i] : e.rg0) / m.deltaCoeffs[f];
                    break;
                case MixedOp::gradientInternalCoeffs:
                    o = FieldTraits<T>::uniform(-w * m.deltaCoeffs[f]);
                    break;
                case MixedOp::gradientBoundaryCoeffs:
                    o = (w * m.deltaCoeffs[f]) * (e.rv ? e.rv[i] : e.rv0) + (scalar(1) - w) * (e.rg ? e.rg[i] : e.rg0);
                    break;
            }
        });
}

template <class T>
void MixedPatchField<T>::valueInternalCoeffs(T* out) const {
    T* o = out + this->bstart_;
    const scalar* vf = valueFraction_.data();
    const scalar vf0 = vf0_;
    parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(scalar(1) - (vf ? vf[i] : vf0)); });
}

template <class T>
void MixedPatchField<T>::valueBoundaryCoeffs(const T*, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    const T rv0 = rv0_, rg0 = rg0_;
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar w = vf ? vf[i] : vf0;
            o[i] = w * (rv ? rv[i] : rv0) + (scalar(1) - w) * (rg ? rg[i] : rg0) / m.deltaCoeffs[start + i];
        });
}

template <class T>
void MixedPatchField<T>::gradientInternalCoeffs(T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const scalar* vf = valueFraction_.data();
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_,
        VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(-(vf ? vf[i] : vf0) * m.deltaCoeffs[start + i]); });
}

template <class T>
void MixedPatchField<T>::gradientBoundaryCoeffs(const T*, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    const T rv0 = rv0_, rg0 = rg0_;
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar w = vf ? vf[i] : vf0;
            o[i] = (w * m.deltaCoeffs[start + i]) * (rv ? rv[i] : rv0) + (scalar(1) - w) * (rg ? rg[i] : rg0);
        });
}

template <class T>
void MixedPatchField<T>::snGrad(const T* internal, T* out) const {
    T* o = out + this->bstart_;
    const T* rg = refGrad_.data();
    const T rg0 = rg0_;
    if (kind_ != Kind::inletOutlet && kind_ != Kind::outletInlet && kind_ != Kind::mixed) {
        parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = rg ? rg[i] : rg0; });
        return;
    }
    if (fromFile_ && !fluxSeen_ && plainFlux()) {
        // OpenFOAM's constructor coefficients (valueFraction 0, refGradient 0).
        parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = T{}; });
        return;
    }
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    const T* rv = refValue_.data();
    const scalar* vf = valueFraction_.data();
    const T rv0 = rv0_;
    const scalar vf0 = vf0_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar w = vf ? vf[i] : vf0;
            o[i] = w * ((rv ? rv[i] : rv0) - internal[m.owner[f]]) * m.deltaCoeffs[f] +
                   (scalar(1) - w) * (rg ? rg[i] : rg0);
        });
}

// ------------------------------------------------------------ empty
// Empty faces take no part in the discretisation: every kernel skips them
// or multiplies them by FvView::boundaryActive = 0, so their values and
// coefficients are never set (in a 2D case they are about half of all
// faces). VELA_POISON_ALLOC=1 on the CPU backend checks that none is read.
template <class T>
void EmptyPatchField<T>::evaluate(const T*, T*) const {}

template <class T>
void EmptyPatchField<T>::valueInternalCoeffs(T*) const {}
template <class T>
void EmptyPatchField<T>::valueBoundaryCoeffs(const T*, const T*, T* out) const {
    valueInternalCoeffs(out);
}
template <class T>
void EmptyPatchField<T>::gradientInternalCoeffs(T* out) const {
    valueInternalCoeffs(out);
}
template <class T>
void EmptyPatchField<T>::gradientBoundaryCoeffs(const T*, const T*, T* out) const {
    valueInternalCoeffs(out);
}

// --------------------------------------------------------- symmetry
template <class T>
void SymmetryPatchField<T>::evaluate(const T* internal, T* boundary) const {
    mapped_ = false;
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* b = boundary + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            b[i] = mirrorHalf(m.Sf[f] / m.magSf[f], internal[m.owner[f]]);
        });
}

template <class T>
void SymmetryPatchField<T>::snGrad(const T* internal, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const T iF = internal[m.owner[f]];
            o[i] = (mirrorHalf(m.Sf[f] / m.magSf[f], iF) - iF) * m.deltaCoeffs[f];
        });
}

template <class T>
void SymmetryPatchField<T>::valueInternalCoeffs(T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = FieldTraits<T>::uniform(1) - transformDiag(m.Sf[f] / m.magSf[f], T{});
        });
}

template <class T>
void SymmetryPatchField<T>::valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const {
    // transformFvPatchField: the stored boundary value (of the last
    // evaluation; on a moving mesh it keeps the old face normals until the
    // field is next corrected), minus the implicit part.
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    const T* bv = boundary + this->bstart_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const T iF = internal[m.owner[f]];
            const T vic = FieldTraits<T>::uniform(1) - transformDiag(n, T{});
            o[i] = bv[i] - cmptMultiply(vic, iF);
        });
}

template <class T>
void SymmetryPatchField<T>::gradientInternalCoeffs(T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = -m.deltaCoeffs[f] * transformDiag(m.Sf[f] / m.magSf[f], T{});
        });
}

template <class T>
void SymmetryPatchField<T>::gradientBoundaryCoeffs(const T* internal, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const scalar dc = m.deltaCoeffs[f];
            const T iF = internal[m.owner[f]];
            const T snGrad = (mirrorHalf(n, iF) - iF) * dc;
            const T gic = -dc * transformDiag(n, T{});
            o[i] = snGrad - cmptMultiply(gic, iF);
        });
}

// ---------------------------------------------------------- coupled
template <class T>
CoupledPatchField<T>::CoupledPatchField(const FvContext& ctx, label patchi, std::string typeName)
    : PatchField<T>(ctx, patchi), typeName_(std::move(typeName)) {
    if (!ctx.coupledPatch(patchi)) {
        throw std::runtime_error("patch " + ctx.patches()[patchi].name + ": " + typeName_ +
                                 " condition on a patch of type " + ctx.patches()[patchi].type);
    }
    cstart_ = ctx.mesh().coupledFace(patchi, 0);
}

template <class T>
void CoupledPatchField<T>::evaluate(const T* internal, T* boundary) const {
    if (this->size_ == 0) return;
    const FvMeshView m = this->ctx_.mesh().view();
    const label cs = cstart_, bs = this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = cs + i;
            const scalar w = m.weights[f];
            boundary[bs + i] = w * (internal[m.owner[f]] - internal[m.neighbour[f]]) + internal[m.neighbour[f]];
        });
}

namespace {
template <class T>
void zeroPatch(label bs, label n, T* out) {
    const T z = FieldTraits<T>::uniform(0);
    parallel_for(n, VELA_LAMBDA(label i) { out[bs + i] = z; });
}
}  // namespace

template <class T>
void CoupledPatchField<T>::valueInternalCoeffs(T* out) const {
    zeroPatch(this->bstart_, this->size_, out);
}
template <class T>
void CoupledPatchField<T>::valueBoundaryCoeffs(const T*, const T*, T* out) const {
    zeroPatch(this->bstart_, this->size_, out);
}
template <class T>
void CoupledPatchField<T>::gradientInternalCoeffs(T* out) const {
    zeroPatch(this->bstart_, this->size_, out);
}
template <class T>
void CoupledPatchField<T>::gradientBoundaryCoeffs(const T*, const T*, T* out) const {
    zeroPatch(this->bstart_, this->size_, out);
}

// ---------------------------------------------------------- factory
namespace {
thread_local bool regionCoupling = false;
thread_local bool regionSolverWalls = false;  // see setRegionCouplingActive
thread_local bool filmPyrolysisCoupling = false;
thread_local bool singleRegionExternalTemperature = false;
thread_local bool multiphaseExternalTemperature = false;
}  // namespace
void setMultiphaseExternalTemperatureActive(bool active) { multiphaseExternalTemperature = active; }
void setRegionCouplingActive(bool active, bool solverWalls) {
    regionCoupling = active;
    regionSolverWalls = active && solverWalls;
}
void setSingleRegionExternalTemperatureActive(bool active) { singleRegionExternalTemperature = active; }
void setFilmPyrolysisCouplingActive(bool active) { filmPyrolysisCoupling = active; }

bool isConstraintPatchType(const std::string& t) {
    return t == "empty" || t == "symmetryPlane" || t == "symmetry" || t == "wedge" || t == "cyclic" ||
           t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processor" ||
           t == "processorCyclic" || t == "nonConformalCyclic" || t == "nonConformalError" ||
           t == "nonConformalProcessorCyclic";
}

std::vector<std::string> supportedPatchFieldTypes() {
    return {"fixedValue",
            "uniformFixedValue",
            "zeroGradient",
            "fixedInternalValue",
            "fixedGradient",
            "calculated",
            "extrapolatedCalculated",
            "noSlip",
            "MRFnoSlip (OpenFOAM Foundation)",
            "filmContactAngle (OpenFOAM Foundation isothermalFilm)",
            "alphaOne (OpenFOAM Foundation isothermalFilm)",
            "filmSurfaceVelocity (OpenFOAM Foundation film regions)",
            "mappedFilmPressure (OpenFOAM Foundation film regions)",
            "movingWallVelocity",
            "movingWallSlipVelocity (OpenFOAM Foundation)",
            "movingMappedWallVelocity (OpenFOAM Foundation foamMultiRun)",
            "rotatingWallVelocity",
            "translatingWallVelocity",
            "fixedShearStress",
            "cylindricalInletVelocity",
            "swirlInletVelocity",
            "swirlFlowRateInletVelocity",
            "atmBoundaryLayerInletVelocity",
            "atmBoundaryLayerInletK",
            "atmBoundaryLayerInletEpsilon",
            "atmBoundaryLayerInletOmega",
            "inletOutlet",
            "zeroInletOutlet (OpenFOAM 13)",
            "uniformInletOutlet",
            "outletInlet",
            "mixed",
            "empty",
            "symmetryPlane",
            "symmetry",
            "slip",
            "wedge",
            "cyclic",
            "fixedJump",
            "uniformJump",
            "fixedJumpAMI, uniformJumpAMI (scalars)",
            "swirlFanVelocity",
            "fan",
            "fanPressureJump",
            "prghCyclicPressure (OpenFOAM 13 p_rgh)",
            "porousBafflePressure",
            "activeBaffleVelocity, activePressureForceBaffleVelocity (pimpleFoam, simpleFoam, PDRFoam)",
            "fanPressure",
            "outletMachNumberPressure",
            "phaseHydrostaticPressure",
            "cyclicAMI",
            "cyclicACMI",
            "processor",
            "processorCyclic",
            "overset (overPimpleDyMFoam)",
            "fixedFluxPressure",
            "fixedFluxExtrapolatedPressure",
            "tractionDisplacement (solidDisplacementFoam)",
            "fixedIncidentRadiation (pyrolysis regions of fireFoam)",
            "totalFlowRateAdvectiveDiffusive (fireFoam)",
            "semiPermeableBaffleMassFraction, semiPermeableBaffleVelocity (reactingFoam)",
            "specieTransferVelocity, specieTransferTemperature (OpenFOAM 13 multicomponentFluid)",
            "mappedFlowRate (fireFoam with a pyrolysis region)",
            "filmPyrolysisVelocityCoupled (fireFoam with a surface film over a pyrolysis region)",
            "totalPressure",
            "uniformTotalPressure",
            "rotatingTotalPressure",
            "plenumPressure (compressible solvers)",
            "prghTotalHydrostaticPressure (fireFoam)",
            "prghPermeableAlphaTotalPressure, permeableAlphaPressureInletOutletVelocity (OpenFOAM v2412 interFoam)",
            "totalTemperature",
            "outletMappedUniformInletHeatAddition",
            "wallHeatTransfer",
            "copiedFixedValue (scalars)",
            "fixedMultiPhaseHeatFlux (reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam)",
            "partialSlip (vectors)",
            "maxwellSlipU",
            "smoluchowskiJumpT",
            "JohnsonJacksonParticleSlip, JohnsonJacksonParticleTheta (kineticTheory phases)",
            "supersonicFreestream",
            "pressureInletOutletVelocity",
            "rotatingPressureInletOutletVelocity",
            "pressureInletVelocity, pressureInletUniformVelocity",
            "pressureDirectedInletVelocity, pressureDirectedInletOutletVelocity",
            "pressureNormalInletOutletVelocity",
            "pressureInletOutletParSlipVelocity",
            "fixedNormalInletOutletVelocity",
            "waveSurfacePressure (potentialFreeSurfaceFoam)",
            "freeSurfacePressure, freeSurfaceVelocity (interfaceTrackingFvMesh)",
            "waveVelocity, waveAlpha (interFoam family; constant/waveProperties)",
            "fluxCorrectedVelocity",
            "flowRateInletVelocity",
            "flowRateOutletVelocity",
            "interstitialInletVelocity (DPMFoam, MPPICFoam)",
            "variableHeightFlowRateInletVelocity",
            "outletPhaseMeanVelocity",
            "variableHeightFlowRate",
            "interfaceCompression (OpenFOAM 13)",
            "surfaceNormalFixedValue",
            "fixedMean",
            "timeVaryingMappedFixedValue (scalars and vectors)",
            "fixedMeanOutletInlet",
            "uniformFixedGradient",
            "fixedProfile",
            "outletMappedUniformInlet",
            "uniformNormalFixedValue (vectors)",
            "turbulentDFSEMInlet",
            "turbulentDigitalFilterInlet",
            "turbulentInlet (scalars, vectors)",
            "matchedFlowRateOutletVelocity",
            "inletOutletTotalTemperature",
            "meanInletOutlet (scalars; OpenFOAM Foundation)",
            "uniformDensityHydrostaticPressure",
            "syringePressure",
            "scaledFixedValue",
            "exprFixedValue, exprMixed (scalars and vectors)",
            "uniformMixed (scalars and vectors; OpenFOAM v2412)",
            "mapped",
            "mappedMixedField (OpenFOAM v2412, between worlds: -world)",
            "mappedValue (OpenFOAM Foundation)",
            "mappedFixedInternalValue",
            "mappedFixedPushedInternalValue",
            "mappedVelocityFlux",
            "velocityFilmShell (OpenFOAM v2412 kinematicThinFilm)",
            "vibrationShell (OpenFOAM v2412 KirchhoffShell)",
            "electrostaticDeposition (OpenFOAM v2412)",
            "compressible::thermalShell (OpenFOAM v2412)",
            "pressurePIDControlInletVelocity",
            "codedFixedValue",
            "codedMixed",
            "freestream",
            "freestreamVelocity",
            "MRFFreestreamVelocity (OpenFOAM Foundation)",
            "MRFslip (OpenFOAM Foundation)",
            "freestreamPressure",
            "prghPressure",
            "prghTotalPressure",
            "prghEntrainmentPressure (OpenFOAM Foundation)",
            "advective",
            "waveTransmissive",
            "acousticWaveTransmissive",
            "SRFVelocity, SRFWallVelocity, SRFFreestreamVelocity (SRFSimpleFoam, SRFPimpleFoam)",
            "adjointOutletPressure, adjointOutletVelocity (adjointShapeOptimizationFoam)",
            "compressible::turbulentTemperatureCoupledBaffleMixed (multi-region cases)",
            "compressible::turbulentTemperatureRadCoupledMixed (multi-region cases)",
            "humidityTemperatureCoupledMixed (multi-region cases)",
            "compressible::turbulentTemperatureTwoPhaseRadCoupledMixed (chtMultiRegionTwoPhaseEulerFoam cases)",
            "externalWallHeatFluxTemperature (multi-region cases)",
            "externalTemperature (OpenFOAM Foundation multi-region cases)",
            "filmPyrolysisRadiativeCoupledMixed (fireFoam with a surface film over a pyrolysis region)",
            "inclinedFilmNusseltHeight, inclinedFilmNusseltInletVelocity, filmHeightInletVelocity (surface-film "
            "region inlets)",
            "greyDiffusiveRadiationViewFactor (viewFactor radiation)",
            "MarshakRadiation (P1 radiation)",
            "MarshakRadiationFixedTemperature (P1 radiation)",
            "greyDiffusiveRadiation (fvDOM radiation)",
            "wideBandDiffusiveRadiation (fvDOM radiation with bands)",
            "compressible::thermalBaffle1D<hConstSolidThermoPhysics> (temperature, compressible fluid solvers)",
            "compressible::thermalBaffle1D<hPowerSolidThermoPhysics> (temperature, compressible fluid solvers)",
            "compressible::thermalBaffle1D<eConstSolidThermoPhysics>, <ePowerSolidThermoPhysics> (OpenFOAM 13 "
            "names of the same baffles)",
            "compressible::thermalBaffle (temperature, the thermalBaffle region model)",
            "constantAlphaContactAngle",
            "timeVaryingAlphaContactAngle",
            "dynamicAlphaContactAngle",
            "contactAngle (OpenFOAM Foundation, constant theta0)",
            "alphaContactAngle (multiphaseInterFoam)",
            "turbulentIntensityKineticEnergyInlet",
            "turbulentMixingLengthDissipationRateInlet",
            "turbulentMixingLengthFrequencyInlet",
            "wall functions (nutkWallFunction, nutkRoughWallFunction, nutkAtmRoughWallFunction, nutkFilmWallFunction, "
            "nutUWallFunction, "
            "nutURoughWallFunction, "
            "nutTabulatedWallFunction, nutUBlendedWallFunction, nutUSpaldingWallFunction, "
            "nutLowReWallFunction, kqRWallFunction, kLowReWallFunction, "
            "epsilonWallFunction, omegaWallFunction, v2WallFunction, fWallFunction) as their base types"};
}

namespace {

const char* rankName(int nc) { return nc == 1 ? "scalar" : nc == 3 ? "vector" : "tensor"; }

template <class T>
[[noreturn]] void wrongRank(const std::string& t, const Patch& p, const char* needed) {
    throw std::runtime_error("boundary condition " + t + " on patch " + p.name + " applies to " + needed +
                             " fields, not " + rankName(FieldTraits<T>::nComponents) + " fields");
}

// overset: zero gradient. OpenFOAM v2412's oversetFvPatchField is a
// coupled patch with a zero neighbour: no convection through it, and its
// laplacian coefficients those of a zero value on the face; v1912's acts
// as zero gradient.
template <class T>
class OversetPatchField : public MixedPatchField<T> {
public:
    OversetPatchField(const FvContext& ctx, label patchi, typename MixedPatchField<T>::Kind kind,
                      const PatchFieldSpec<T>& spec, const std::string& type)
        : MixedPatchField<T>(ctx, patchi, kind, spec, type) {
        if (spec.dict) {
            const io::Dictionary& d = *spec.dict;
            if (d.found("fluxCorrection"))
                fluxCorrection_ = d.template get<bool>("fluxCorrection");
            else if (d.found("massCorrection"))
                fluxCorrection_ = d.template get<bool>("massCorrection");
            if (d.found("zone")) zone_ = d.template get<label>("zone");
            if (d.found("setHoleCellValue") && d.template get<bool>("setHoleCellValue")) {
                if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
                    holeValue_ = d.template get<T>("holeCellValue");
                    setHole_ = true;
                } else {
                    io::refuse("overset", "overset setHoleCellValue: only scalar and vector fields");
                }
            }
        }
        if (fluxCorrection_ && FieldTraits<T>::nComponents != 1)
            io::refuse("overset", "overset fluxCorrection: only scalar fields");
    }
    bool oversetFluxCorrection(label& zone) const override {
        zone = zone_;
        return fluxCorrection_;
    }
    const T* oversetHoleCellValue() const override { return setHole_ ? &holeValue_ : nullptr; }

private:
    bool fluxCorrection_ = false;
    label zone_ = -1;
    bool setHole_ = false;
    T holeValue_{};

public:
    void valueInternalCoeffs(T* out) const override {
        if (io::esiSince(2212)) {
            zeroPatch(this->bstart_, this->size_, out);
        } else {
            MixedPatchField<T>::valueInternalCoeffs(out);
        }
    }
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override {
        if (io::esiSince(2212)) {
            zeroPatch(this->bstart_, this->size_, out);
        } else {
            MixedPatchField<T>::valueBoundaryCoeffs(internal, boundary, out);
        }
    }
    // v2412 laplacian: coupledFvPatchField's -deltaCoeffs on the diagonal,
    // with the (zero) neighbour value as the boundary side.
    void gradientInternalCoeffs(T* out) const override {
        if (!io::esiSince(2212)) {
            MixedPatchField<T>::gradientInternalCoeffs(out);
            return;
        }
        const FvMeshView m = this->ctx_.mesh().view();
        const label start = this->start_;
        T* o = out + this->bstart_;
        parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(-m.deltaCoeffs[start + i]); });
    }
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override {
        if (io::esiSince(2212)) {
            zeroPatch(this->bstart_, this->size_, out);
        } else {
            MixedPatchField<T>::gradientBoundaryCoeffs(internal, boundary, out);
        }
    }
};

}  // namespace

template <class T>
std::unique_ptr<PatchField<T>> makePatchFieldImpl(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& specIn);

// Errors in a patch entry name the field file and the patch, as OpenFOAM's
// "0/U/boundaryField/outlet" does.
template <class T>
std::unique_ptr<PatchField<T>> makePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec) {
    try {
        return makePatchFieldImpl(ctx, patchi, spec);
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::runtime_error& e) {
        const std::string what = e.what();
        const std::string file = spec.dict ? spec.dict->sourceName() : std::string();
        if (file.empty() || what.find(file) != std::string::npos) throw;
        const std::string& pn = ctx.patches().at(patchi).name;
        std::string msg = what;
        if (msg.rfind("patch " + pn + ": ", 0) == 0) msg = msg.substr(pn.size() + 8);
        throw std::runtime_error(file + ": boundaryField/" + pn + ": " + msg);
    }
}

template <class T>
std::unique_ptr<PatchField<T>> makePatchFieldImpl(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& specIn) {
    using M = MixedPatchField<T>;
    using K = typename M::Kind;
    PatchFieldSpec<T> spec = specIn;
    const Patch& p = ctx.patches().at(patchi);
    // OpenFOAM 13 reads the conditions' functions of time with the time's
    // user unit (crank-angle degrees in an engine case): a table without
    // units, as decomposePar writes it, has its arguments in that unit.
    const Function1ArgumentUnit userTime(io::foundationDialect() ? io::userTimeUnitSeconds() : 1.0);
    std::string t = spec.type;
    if (t.empty()) {
        t = isConstraintPatchType(p.type) ? p.type : "zeroGradient";
        spec.type = t;
    }
    // OpenFOAM 14 renamed the turbulence inlet conditions (the old names
    // stay as aliases); the conditions are unchanged.
    if (io::foundationDialect()) {
        if (t == "turbulentKineticEnergy")
            t = "turbulentIntensityKineticEnergyInlet";
        else if (t == "turbulentEpsilon")
            t = "turbulentMixingLengthDissipationRateInlet";
        else if (t == "turbulentOmega")
            t = "turbulentMixingLengthFrequencyInlet";
        // Its value function was evaluated when the field was read.
        else if (t == "functionalFixedValue")
            t = "fixedValue";
        spec.type = t;
    }
    // OpenFOAM Foundation's coupledTemperature: v1912's radiative coupled
    // condition (kappa from the region's own model, qr/qrNbr none by default).
    if (t == "coupledTemperature" && io::foundationDialect()) {
        t = radCoupledTemperatureType();
        spec.type = t;
    }
    // Constraint patches always use the constraint condition.
    if (p.type == "empty") return std::make_unique<EmptyPatchField<T>>(ctx, patchi);
    // OpenFOAM 13's nonConformalError patches: no faces here (the uncovered
    // area stays on the original patch). A zero gradient condition, as
    // OpenFOAM 13's: it does not fix the level of a pressure.
    if (p.type == "nonConformalError") {
        spec.type = "nonConformalError";
        return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec);
    }
    if (p.type == "wedge") {
        if constexpr (std::is_same_v<T, SymmTensorGrad>) {
            // Gradients of symmTensors (linearUpwind on a stress) are only read on
            // coupled patches; on a wedge they behave as zeroGradient, as on symmetry.
            return std::make_unique<SymmetryPatchField<T>>(ctx, patchi, "symmetry");
        } else {
            return std::make_unique<WedgePatchField<T>>(ctx, patchi);
        }
    }
    if (ctx.coupledPatch(patchi)) {
        // Jump cyclics (OpenFOAM's jumpCyclic family).
        if constexpr (std::is_same_v<T, scalar>) {
            if (t == "energyJump" || t == "energyJumpAMI")
                return std::make_unique<JumpCyclicPatchField>(ctx, patchi, spec, JumpCyclicPatchField::Kind::energyJump,
                                                              t == "energyJumpAMI");
        }
        if (t == "prghCyclicPressure") {
            if constexpr (std::is_same_v<T, scalar>) {
                if (p.type != "cyclic")
                    io::refuse("jumpCyclic", "patch " + p.name + ": prghCyclicPressure needs a cyclic patch");
                return std::make_unique<JumpCyclicPatchField>(ctx, patchi, spec,
                                                              JumpCyclicPatchField::Kind::prghCyclicPressure);
            } else {
                wrongRank<T>(t, p, "scalar");
            }
        }
        if (t == "fixedJump" || t == "uniformJump" || t == "fan" || t == "fanPressureJump" ||
            t == "porousBafflePressure") {
            if constexpr (std::is_same_v<T, scalar>) {
                using J = JumpCyclicPatchField;
                const J::Kind k = t == "fixedJump"         ? J::Kind::fixedJump
                                  : t == "uniformJump"     ? J::Kind::uniformJump
                                  : t == "fan"             ? J::Kind::fan
                                  : t == "fanPressureJump" ? J::Kind::fanPressureJump
                                                           : J::Kind::porousBafflePressure;
                return std::make_unique<J>(ctx, patchi, spec, k);
            } else if constexpr (std::is_same_v<T, Vec3>) {
                using J = JumpCyclicVectorPatchField;
                if (t == "fixedJump") return std::make_unique<J>(ctx, patchi, spec, J::Kind::fixedJump);
                if (t == "uniformJump") return std::make_unique<J>(ctx, patchi, spec, J::Kind::uniformJump);
                io::refuse("jumpCyclic", "patch " + p.name + ": " + t +
                                             " on vector fields is not available (v1912 "
                                             "defines it for scalar fields only)");
            } else {
                io::refuse("jumpCyclic", "patch " + p.name + ": " + t + " on " + rankName(FieldTraits<T>::nComponents) +
                                             " fields is not implemented (scalar and vector fields only)");
            }
        }
        if (t == "swirlFanVelocity") {
            if constexpr (std::is_same_v<T, Vec3>) {
                return std::make_unique<JumpCyclicVectorPatchField>(ctx, patchi, spec,
                                                                    JumpCyclicVectorPatchField::Kind::swirlFan);
            } else {
                wrongRank<T>(t, p, "vector");
            }
        }
        if (t == "fixedJumpAMI" || t == "uniformJumpAMI") {
            if constexpr (std::is_same_v<T, scalar>) {
                using J = JumpCyclicPatchField;
                return std::make_unique<J>(ctx, patchi, spec,
                                           t == "fixedJumpAMI" ? J::Kind::fixedJump : J::Kind::uniformJump, true);
            } else {
                io::refuse("jumpCyclic", "patch " + p.name + ": " + t + " on " + rankName(FieldTraits<T>::nComponents) +
                                             " fields: OpenFOAM v1912 implements its matrix coupling for scalar "
                                             "fields only (a vector solve stops there with 'not implemented')");
            }
        }
        if (t == "activeBaffleVelocity" || t == "activePressureForceBaffleVelocity") {
            io::refuse("jumpCyclic", "patch " + p.name + ": boundary condition " + t + " is not implemented");
        }
        auto f = std::make_unique<CoupledPatchField<T>>(ctx, patchi, p.type);
        if (spec.dict && spec.dict->template getOrDefault<bool>("useImplicit", false)) {
            if (p.type != "cyclicAMI")
                io::refuse("useImplicit", "patch " + p.name + ": useImplicit true on a " + p.type + " patch");
            if constexpr (!std::is_same_v<T, scalar>) {
                io::refuse("useImplicit", "patch " + p.name + ": useImplicit true for a " +
                                              rankName(FieldTraits<T>::nComponents) + " field (scalar fields only)");
            }
            f->setUseImplicit(true);
        }
        return f;
    }
    if (t == "cyclic") {
        throw std::runtime_error("patch " + p.name + ": cyclic condition on a patch of type " + p.type +
                                 " (the mesh patch must be of type cyclic)");
    }

    if (t == "empty") return std::make_unique<EmptyPatchField<T>>(ctx, patchi);
    if (t == "wedge") {
        throw std::runtime_error("patch " + p.name + ": wedge condition on a patch of type " + p.type +
                                 " (the mesh patch must be of type wedge)");
    }
    if (t == "symmetryPlane" || t == "symmetry" || t == "slip") {
        return std::make_unique<SymmetryPatchField<T>>(ctx, patchi, t);
    }
    if (t == "fixedValue" || t == "movingWallVelocity") {
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
    }
    // OpenFOAM 13 movingMappedWallVelocity: a fixed value the moving-mesh
    // solver sets from the neighbour region's wall motion.
    if (t == "movingMappedWallVelocity") {
        if constexpr (FieldTraits<T>::nComponents != 3) {
            wrongRank<T>(t, p, "vector");
        } else {
            return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
        }
    }
    if (t == "kLowReWallFunction") return std::make_unique<M>(ctx, patchi, K::fixedValue, spec, t);
    if (t == "timeVaryingMassSorption") {
        if constexpr (std::is_same_v<T, scalar>) {
            return std::make_unique<TimeVaryingMassSorptionPatchField>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar");
        }
    }
    if (t == "uniformFixedValue") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            // Fields built in code may give just a value.
            if (!spec.dict || !spec.dict->found("uniformValue"))
                return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
            return std::make_unique<UniformFixedValuePatchField<T>>(ctx, patchi, spec);
        }
    }
    // v2412's turbulentDigitalFilterInlet also takes scalar fields (the
    // vector form is with the other velocity conditions).
    if (t == "turbulentDigitalFilterInlet" && io::v2412Dialect()) {
        if constexpr (std::is_same_v<T, scalar>)
            return std::make_unique<TurbulentDigitalFilterInlet2412PatchField<scalar>>(ctx, patchi, spec);
    }
    if (t == "codedFixedValue" || t == "codedMixed") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<CodedPatchField<T>>(ctx, patchi, spec, t == "codedMixed");
        }
    }
    if (t == "pressurePIDControlInletVelocity") {
        if constexpr (!std::is_same_v<T, Vec3>) {
            wrongRank<T>(t, p, "vector");
        } else {
            return std::make_unique<PressurePIDControlInletVelocityPatchField>(ctx, patchi, spec);
        }
    }
    if (t == "electrostaticDeposition") {
        if constexpr (!std::is_same_v<T, scalar>) {
            wrongRank<T>(t, p, "scalar");
        } else {
            return std::make_unique<ElectrostaticDepositionPatchField>(ctx, patchi, spec);
        }
    }
    if (t == "vibrationShell") {
        if constexpr (!std::is_same_v<T, scalar>) {
            wrongRank<T>(t, p, "scalar");
        } else {
            return std::make_unique<VibrationShellPatchField>(ctx, patchi, spec);
        }
    }
    if (t == "compressible::thermalShell") {
        if constexpr (!std::is_same_v<T, scalar>) {
            wrongRank<T>(t, p, "scalar");
        } else {
            return std::make_unique<ThermalShellPatchField>(ctx, patchi, spec);
        }
    }
    if (t == "velocityFilmShell") {
        if constexpr (!std::is_same_v<T, Vec3>) {
            wrongRank<T>(t, p, "vector");
        } else {
            return std::make_unique<VelocityFilmShellPatchField>(ctx, patchi, spec);
        }
    }
    if (t == "mappedVelocityFlux") {
        if constexpr (!std::is_same_v<T, Vec3>) {
            wrongRank<T>(t, p, "vector");
        } else {
            return std::make_unique<MappedPatchField<T>>(ctx, patchi, spec, true);
        }
    }
    if (t == "mappedFixedInternalValue" || t == "mappedFixedPushedInternalValue") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<MappedInternalValuePatchField<T>>(ctx, patchi, spec,
                                                                      t == "mappedFixedPushedInternalValue");
        }
    }
    // OpenFOAM 13 film/fluid region coupling: conditions a multi-region
    // solver updates from the other region (RegionHookPatchField).
    if (regionCoupling && io::foundationDialect()) {
        if constexpr (std::is_same_v<T, Vec3>) {
            if (t == "filmSurfaceVelocity") {
                // As OpenFOAM 13: the file's value, refValue/refGrad 0,
                // value fraction 0 until the first update.
                spec.refValue = {FieldTraits<T>::uniform(0)};
                spec.refGradient = {FieldTraits<T>::uniform(0)};
                spec.valueFraction = {scalar(0)};
                if (spec.dict)
                    if (const io::Entry* e = spec.dict->findEntry("Cs")) e->markUsed();
                return std::make_unique<RegionHookPatchField<T>>(ctx, patchi, K::mixed, spec, t);
            }
            if (t == "mappedValue" && !p.mapping.sampleRegion.empty())
                return std::make_unique<RegionHookPatchField<T>>(ctx, patchi, K::fixedValue, spec, t);
        }
        if constexpr (std::is_same_v<T, scalar>) {
            // The film solver maps the fluid's pressure (patch and face cells).
            if (t == "mappedFilmPressure") return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec, t);
        }
    }
    // OpenFOAM Foundation (v10+) names v1912's mapped condition mappedValue.
    // OpenFOAM 13's mappedInternalValue: the same on a mappedInternal patch.
    if (t == "mapped" || ((t == "mappedValue" || t == "mappedInternalValue") && io::foundationDialect())) {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<MappedPatchField<T>>(ctx, patchi, spec, false,
                                                         t == "mapped"        ? nullptr
                                                         : t == "mappedValue" ? "mappedValue"
                                                                              : "mappedInternalValue");
        }
    }
    if (t == "uniformMixed") {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            return std::make_unique<UniformMixedPatchField<T>>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar or vector");
        }
    }
    if (t == "exprFixedValue" || t == "exprMixed") {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            return std::make_unique<ExprPatchField<T>>(ctx, patchi, spec, t == "exprMixed");
        } else {
            wrongRank<T>(t, p, "scalar or vector");
        }
    }
    if (t == "scaledFixedValue") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<ScaledFixedValuePatchField<T>>(ctx, patchi, spec);
        }
    }
    if (t == "mappedMixedField") {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            return std::make_unique<MappedMixedFieldPatchField<T>>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar or vector");
        }
    }
    if (t == "timeVaryingMappedFixedValue") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<TimeVaryingMappedPatchField<T>>(ctx, patchi, spec);
        }
    }
    if (t == "fixedMean") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<FixedMeanPatchField<T>>(ctx, patchi, spec);
        }
    }
    if (t == "activeBaffleVelocity" || t == "activePressureForceBaffleVelocity") {
        // A zero fixedValue (OpenFOAM sets it to zero whatever its value
        // entry); the solver rescales the baffle face areas
        // (IncompressibleSolver::updateActiveBaffles).
        if constexpr (FieldTraits<T>::nComponents != 3) {
            wrongRank<T>(t, p, "vector");
        } else {
            spec.value = {FieldTraits<T>::uniform(0)};
            return std::make_unique<M>(ctx, patchi, K::fixedValue, spec, t);
        }
    }
    if (t == "atmTurbulentHeatFluxTemperature" && io::v2412Dialect()) {
        if constexpr (std::is_same_v<T, scalar>) {
            return std::make_unique<AtmTurbulentHeatFluxTemperaturePatchField>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar");
        }
    }
    if (t == "fixedMeanOutletInlet" || t == "uniformFixedGradient" || t == "fixedProfile" ||
        t == "outletMappedUniformInlet") {
        if constexpr (FieldTraits<T>::nComponents > 3) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            if (t == "fixedMeanOutletInlet") return std::make_unique<FixedMeanPatchField<T>>(ctx, patchi, spec, true);
            if (t == "uniformFixedGradient")
                return std::make_unique<UniformFixedGradientPatchField<T>>(ctx, patchi, spec);
            if (t == "fixedProfile") return std::make_unique<FixedProfilePatchField<T>>(ctx, patchi, spec);
            return std::make_unique<OutletMappedUniformInletPatchField<T>>(ctx, patchi, spec);
        }
    }
    if (t == "turbulentInlet") {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            return std::make_unique<RandomTurbulentInletPatchField<T>>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar or vector");
        }
    }
    // OpenFOAM Foundation's MRFnoSlip: zero relative velocity, the MRF
    // zone's rotation on its faces (as v1912's MRF correctBoundaryVelocity
    // sets on fixed-value walls of the zone).
    if (t == "noSlip" || (t == "MRFnoSlip" && io::foundationDialect())) {
        spec.value = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
    }
    if (t == "zeroGradient" || t == "kqRWallFunction") {
        return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec);
    }
    // OpenFOAM 13 film conditions: filmContactAngle (delta) is zero gradient,
    // its contactAngle dictionary is read by the isothermalFilm solver;
    // alphaOne (the film's alpha on its wall and surface) is 1.
    if (io::foundationDialect() && t == "filmContactAngle" && std::is_same_v<T, scalar>)
        return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec, t);
    if (io::foundationDialect() && t == "alphaOne" && std::is_same_v<T, scalar>) {
        spec.value = {FieldTraits<T>::uniform(1)};
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec, t);
    }
    // OpenFOAM 13's internal patch (faces inside the mesh, usually none).
    if (t == "internal" && p.type == "internal") return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec, t);
    // fixedInternalValue: zero gradient; the turbulence models that
    // manipulate their epsilon/omega matrices at the boundary also fix the
    // patch's face cells at their current values (WallData::wallCellMask).
    if (t == "fixedInternalValue") return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec, t);
    // overset: zero gradient; the field's interpolated cells are updated
    // before its patches are evaluated (VolField::correctBoundaryConditions).
    if (t == "overset") {
        if (p.type != "overset") {
            throw std::runtime_error("patch " + p.name + ": overset condition on a patch of type " + p.type +
                                     " (the mesh patch must be of type overset)");
        }
        return std::make_unique<OversetPatchField<T>>(ctx, patchi, K::zeroGradient, spec, t);
    }
    if (t == "fixedGradient") return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec);
    // fixedFluxPressure: the gradient is set by the pressure solver each
    // iteration through MixedPatchField::refGrad(); starts at zero.
    // tractionDisplacement (solidDisplacementFoam): the gradient is set by
    // the solver from the traction and pressure before each D equation.
    // fixedIncidentRadiation (pyrolysis regions): a fixed gradient the
    // region model sets each step; zero until then.
    if (t == "fixedIncidentRadiation") {
        if (spec.gradient.empty()) spec.gradient = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec, t);
    }
    if (t == "tractionDisplacement") {
        if (spec.gradient.empty()) spec.gradient = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec, t);
    }
    // OpenFOAM (v1912 to 14): read with both "value" and "gradient", the
    // file's value stays until the first evaluation (initialValueFromFile);
    // without either, the value is the cells' and the gradient zero.
    if (t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure") {
        if (spec.dict && (spec.value.empty() || spec.gradient.empty())) spec.value.clear();
        if (spec.value.empty() || spec.gradient.empty()) spec.gradient = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec, t);
    }
    // interfaceTrackingFvMesh's free surface: the gradient (velocity) and
    // the value (pressure) are set by the solver at each mesh update
    // (solvers::InterfaceTracking). The pressure starts at pa.
    if (t == "freeSurfaceVelocity") {
        if constexpr (!std::is_same_v<T, Vec3>) wrongRank<T>(t, p, "vector");
        if (spec.gradient.empty()) spec.gradient = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec, t);
    }
    if (t == "freeSurfacePressure") {
        if constexpr (!std::is_same_v<T, scalar>) wrongRank<T>(t, p, "scalar");
        if (!spec.dict || !spec.dict->found("pa"))
            throw std::runtime_error("patch " + p.name + ": freeSurfacePressure needs pa");
        if (spec.value.empty()) {
            const std::vector<double> pa = io::readPatchEntry(*spec.dict, "pa", 1, static_cast<std::size_t>(p.size));
            spec.value.resize(pa.size());
            for (std::size_t k = 0; k < pa.size(); ++k)
                spec.value[k] = FieldTraits<T>::uniform(static_cast<scalar>(pa[k]));
        }
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec, t);
    }
    if (t == "extrapolatedCalculated") return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec);
    if (t == "calculated" || t == "nutkWallFunction" || t == "nutUWallFunction" || t == "nutUBlendedWallFunction" ||
        t == "nutUSpaldingWallFunction" || t == "nutLowReWallFunction" || t == "nutkRoughWallFunction" ||
        t == "nutkAtmRoughWallFunction" || t == "atmNutkWallFunction" || t == "nutURoughWallFunction" ||
        t == "nutTabulatedWallFunction" || t == "epsilonWallFunction" || t == "omegaWallFunction" ||
        t == "atmEpsilonWallFunction" || t == "atmOmegaWallFunction" || t == "atmAlphatkWallFunction" ||
        t == "v2WallFunction" || t == "fWallFunction" || t == "compressible::alphatWallFunction" ||
        t == "compressible::alphatJayatillekeWallFunction" || t == "alphatJayatillekeWallFunction" ||
        t == "compressible::alphatPhaseChangeJayatillekeWallFunction" ||
        t == "compressible::alphatWallBoilingWallFunction" || t == "nutkFilmWallFunction" ||
        t == "alphatFilmWallFunction" || t == "nutAtmosphericBoundaryLayerWallFunction" ||
        (multiphaseExternalTemperature && isWallBoilingAlphatType(t))) {
        return std::make_unique<M>(ctx, patchi, K::calculated, spec);
    }
    if (t == "inletOutlet") {
        auto f = std::make_unique<M>(ctx, patchi, K::inletOutlet, spec);
        if (spec.value.empty() && io::v2412Dialect()) f->startFromCells();
        return f;
    }
    if (t == "atmosphericBoundaryLayerVelocity" || t == "atmosphericBoundaryLayerTurbulentKineticEnergy" ||
        t == "atmosphericBoundaryLayerTurbulentEpsilon") {
        // OpenFOAM 14: inletOutlet towards the layer's log-law profile on the
        // patch faces (computed when the field is read, as inletValue).
        if (spec.inletValue.empty() && p.size > 0)
            throw std::runtime_error("patch " + p.name + ": " + t +
                                     " needs constant/atmosphericBoundaryLayerProperties (OpenFOAM 14 case)");
        if (spec.inletValue.empty()) spec.inletValue = {T{}};
        return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec, t);
    }
    if (t == "zeroInletOutlet") {
        // OpenFOAM 13: inletOutlet towards zero (flux `phi`).
        spec.inletValue = {T{}};
        return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec, "zeroInletOutlet");
    }
    if (t == "uniformInletOutlet") {
        // inletOutlet towards uniformInletValue, a Function1 of time
        // (refValue = uniformInletValue(t) at each update).
        if constexpr (FieldTraits<T>::nComponents > 3) {
            // Tensors (PDRFoam's obstacle fields): a constant value only,
            // "uniformInletValue constant (xx xy ...);".
            const io::Entry* e = spec.dict ? spec.dict->findEntry("uniformInletValue") : nullptr;
            if (!e || !e->isStream())
                throw std::runtime_error("patch " + p.name + ": uniformInletOutlet needs uniformInletValue");
            std::vector<double> nums;
            for (const io::Token& tok : e->stream()) {
                if (tok.isNumber()) {
                    nums.push_back(tok.number());
                } else if (tok.isWord() && tok.toString() != "constant" && tok.toString() != "uniform") {
                    io::refuse("uniformInletOutlet", "patch " + p.name +
                                                         ": uniformInletOutlet of a tensor field "
                                                         "with a " +
                                                         tok.toString() + " uniformInletValue");
                }
            }
            if (static_cast<int>(nums.size()) != FieldTraits<T>::nComponents)
                throw std::runtime_error("patch " + p.name + ": cannot read uniformInletValue");
            T v{};
            for (int k = 0; k < FieldTraits<T>::nComponents; ++k)
                FieldTraits<T>::setCmpt(v, k, static_cast<scalar>(nums[k]));
            spec.inletValue = {v};
            return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec, "uniformInletOutlet");
        } else {
            if (!spec.dict || !spec.dict->found("uniformInletValue"))
                throw std::runtime_error("patch " + p.name + ": uniformInletOutlet needs uniformInletValue");
            const auto f = Function1<T>::New("uniformInletValue", *spec.dict);
            if (!f->isConstant())
                io::refuse("uniformInletOutlet", "patch " + p.name +
                                                     ": uniformInletOutlet with a time-varying uniformInletValue "
                                                     "is not supported yet");
            spec.inletValue = {f->value(ctx.registry().time())};
            return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec, "uniformInletOutlet");
        }
    }
    if (t == "outletInlet") {
        if (spec.inletValue.empty()) spec.inletValue = spec.value;
        auto f = std::make_unique<M>(ctx, patchi, K::outletInlet, spec);
        if (spec.value.empty() && io::v2412Dialect()) f->startFromCells();
        return f;
    }
    if (t == "mixed") return std::make_unique<M>(ctx, patchi, K::mixed, spec);
    if (t == filmPyrolysisTemperatureType()) {
        if (!filmPyrolysisCoupling)
            io::refuse("coupledTemperature",
                       "patch " + p.name + ": " + t + " couples fireFoam's gas, surface film and pyrolysis regions");
        if (spec.refValue.empty()) {
            spec.refValue = spec.value.empty() ? std::vector<T>(1, FieldTraits<T>::uniform(0)) : spec.value;
            spec.refGradient = {FieldTraits<T>::uniform(0)};
            spec.valueFraction = {scalar(1)};
        }
        return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
    }
    if (t == "externalCoupled" || t == "externalCoupledTemperature") {
        if constexpr (std::is_same_v<T, scalar>) {
            return std::make_unique<ExternalCoupledMixedPatchField>(ctx, patchi, spec, t);
        } else {
            io::refuse("externalCoupled", "patch " + p.name + ": " + t +
                                              " of a non-scalar field (the externalCoupled function object "
                                              "exchanges scalar fields in VelaCFD)");
        }
    }
    if (isCoupledTemperatureType(t)) {
        if constexpr (std::is_same_v<T, scalar>) {
            if ((t == radCoupledTemperatureType() || t == coupledTemperatureType()) && mapsToOtherWorld(ctx, patchi))
                return std::make_unique<WorldCoupledTemperaturePatchField>(ctx, patchi, spec, t);
        }
        if (!regionCoupling)
            io::refuse("coupledTemperature", "patch " + p.name + ": " + t +
                                                 " couples the regions of a multi-region case "
                                                 "(chtMultiRegionSimpleFoam, chtMultiRegionFoam, "
                                                 "chtMultiRegionTwoPhaseEulerFoam)");
        // As OpenFOAM's constructor without refValue: the value, zero
        // gradient, value fraction 1; the solver sets the coefficients.
        if (spec.refValue.empty()) {
            spec.refValue = spec.value.empty() ? std::vector<T>(1, FieldTraits<T>::uniform(0)) : spec.value;
            spec.refGradient = {FieldTraits<T>::uniform(0)};
            spec.valueFraction = {scalar(1)};
        }
        return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
    }
    if (t == "advective" || t == "waveTransmissive" || t == "acousticWaveTransmissive") {
        if constexpr (std::is_same_v<T, Tensor> || std::is_same_v<T, SymmTensor> || std::is_same_v<T, SymmTensorGrad>) {
            wrongRank<T>(t, p, "scalar or vector");
        } else {
            return std::make_unique<AdvectivePatchField<T>>(ctx, patchi, spec, t == "waveTransmissive",
                                                            t == "acousticWaveTransmissive");
        }
    }
    if (t == "multiphaseExternalTemperature" && multiphaseExternalTemperature) {
        // OpenFOAM 13 multiphaseEuler: the solver sets the coefficients
        // (TwoPhaseEulerSolver::of13ExternalWallCoeffs).
        if constexpr (std::is_same_v<T, scalar>) {
            if (spec.refValue.empty()) {
                spec.refValue = spec.value.empty() ? std::vector<T>(1, T(0)) : spec.value;
                spec.refGradient = {T(0)};
                spec.valueFraction = {scalar(1)};
            }
            if (spec.dict)
                for (const char* k : {"Q", "q", "h", "Ta", "thicknessLayers", "kappaLayers", "relaxation", "emissivity",
                                      "refValue", "refGradient", "valueFraction"})
                    if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
            return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
        } else {
            wrongRank<T>(t, p, "scalar");
        }
    }
    if (t == externalWallTemperatureType() || t == foundationExternalTemperatureType()) {
        // OpenFOAM 13/14 externalTemperature on a single-region fluid outside
        // the buoyant solver (which handles it itself): the same condition
        // as externalWallHeatFluxTemperature, its alias there.
        const bool singleRegionFoundation =
            !regionSolverWalls && t == foundationExternalTemperatureType() && !singleRegionExternalTemperature;
        if (singleRegionFoundation && !io::foundationLibraries())
            io::refuse(t, "patch " + p.name +
                              ": supported in multi-region cases (chtMultiRegionSimpleFoam, "
                              "chtMultiRegionFoam) only");
        if (!regionSolverWalls && (t == externalWallTemperatureType() || singleRegionFoundation)) {
            if constexpr (std::is_same_v<T, scalar>) {
                if (spec.refValue.empty()) {
                    spec.refValue = spec.value.empty() ? std::vector<T>(1, T(0)) : spec.value;
                    spec.refGradient = {T(0)};
                    spec.valueFraction = {scalar(1)};
                }
                return std::make_unique<ExternalWallHeatFluxTemperaturePatchField>(ctx, patchi, spec);
            } else {
                wrongRank<T>(t, p, "scalar");
            }
        }
        // As v1912: a restart's refValue/refGradient/valueFraction, else
        // the value with value fraction 1; the solver sets the coefficients.
        if (spec.refValue.empty()) {
            spec.refValue = spec.value.empty() ? std::vector<T>(1, FieldTraits<T>::uniform(0)) : spec.value;
            spec.refGradient = {FieldTraits<T>::uniform(0)};
            spec.valueFraction = {scalar(1)};
        }
        // The solver reads the coefficients (OpenFOAM 13's externalTemperature
        // has no mode and takes the region's own conductivity).
        const bool v1912 = t == externalWallTemperatureType();
        if (spec.dict)
            for (const char* k : {"Q", "q", "h", "Ta", "thicknessLayers", "kappaLayers", "relaxation", "emissivity",
                                  "qrRelaxation", "qr", "qrPrevious"})
                if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
        if (spec.dict && v1912)
            for (const char* k : {"mode", "kappaMethod", "kappa"})
                if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
        return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
    }
    if (t == lumpedMassWallTemperatureType()) {
        // As v1912: refValue and value from "value", refGrad 0, value
        // fraction 1 (a restart's written coefficients are not read).
        if (spec.value.empty() && p.size > 0) throw std::runtime_error("patch " + p.name + ": missing entry 'value'");
        spec.refValue = spec.value;
        spec.refGradient = {FieldTraits<T>::uniform(0)};
        spec.valueFraction = {scalar(1)};
        if (spec.dict)
            for (const char* k : {"Cp", "mass", "kappaMethod", "kappa", "refValue", "refGradient", "valueFraction"})
                if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
        // Multi-region solvers update the condition themselves.
        if (regionSolverWalls) return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
        if constexpr (std::is_same_v<T, scalar>) {
            return std::make_unique<LumpedMassWallTemperaturePatchField>(ctx, patchi, spec);
        } else {
            wrongRank<T>(t, p, "scalar");
        }
    }
    if (t == "greyDiffusiveRadiationViewFactor") {
        // qr of the viewFactor radiation model, which sets the values.
        if (spec.dict)
            for (const char* k : {"emissivityMode", "emissivity", "qro"})
                if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
        return std::make_unique<M>(ctx, patchi, K::calculated, spec, t);
    }
    if (t == "MarshakRadiation" || t == "MarshakRadiationFixedTemperature" || t == "greyDiffusiveRadiation" ||
        t == "wideBandDiffusiveRadiation" || t.rfind("compressible::thermalBaffle1D", 0) == 0 ||
        t == "compressible::thermalBaffle") {
        // The incident radiation G of the P1 model and the fvDOM ray
        // intensities, and the 1D thermal baffles: mixed conditions whose
        // coefficients the solver sets before every solve
        // (vela/solvers/radiation.hpp, thermal_baffle.hpp), so the written
        // coefficients of a restart are not needed.
        if (spec.dict) {
            for (const char* k : {"refValue", "refGradient", "valueFraction"})
                if (const io::Entry* e = spec.dict->findEntry(k)) e->markUsed();
        }
        if (spec.refValue.empty()) {
            spec.refValue = spec.value.empty() ? std::vector<T>(1, FieldTraits<T>::uniform(0)) : spec.value;
            spec.refGradient = {FieldTraits<T>::uniform(0)};
            spec.valueFraction = {scalar(1)};
        }
        return std::make_unique<M>(ctx, patchi, K::mixed, spec, t);
    }
    if (t == "freestream") {
        // inletOutlet towards freestreamValue.
        if (spec.dict && spec.dict->found("freestreamBC") && !spec.dict->found("freestreamValue")) {
            if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
                return std::make_unique<FreestreamBCPatchField<T>>(ctx, patchi, spec);
            } else {
                io::refuse("freestreamBC",
                           "patch " + p.name + ": freestream with freestreamBC on tensor fields is not supported");
            }
        }
        if (!spec.dict || !spec.dict->found("freestreamValue")) {
            throw std::runtime_error("patch " + p.name + ": freestream needs freestreamValue");
        }
        spec.inletValue = readPatchValues<T>(*spec.dict, "freestreamValue", p.size);
        return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec, "freestream");
    }

    if constexpr (std::is_same_v<T, scalar>) {
        using TI = TurbulentInletPatchField;
        if (t == "totalPressure") return std::make_unique<TotalPressurePatchField>(ctx, patchi, spec);
        if (t == "fanPressure") return std::make_unique<FanPressurePatchField>(ctx, patchi, spec);
        if (t == "phaseHydrostaticPressure")
            return std::make_unique<PhaseHydrostaticPressurePatchField>(ctx, patchi, spec);
        if (t == "totalFlowRateAdvectiveDiffusive")
            return std::make_unique<TotalFlowRateAdvectiveDiffusivePatchField>(ctx, patchi, spec);
        // OpenFOAM 13's specieTransfer forms (mapped neighbour, flux limited
        // by the diffusion on both sides).
        if (t == "semiPermeableBaffleMassFraction" && io::foundationDialect())
            return std::make_unique<SpecieTransferMassFraction13PatchField>(ctx, patchi, spec);
        if (t == "specieTransferTemperature" && io::foundationDialect())
            return std::make_unique<SpecieTransferTemperature13PatchField>(ctx, patchi, spec);
        if (t == "semiPermeableBaffleMassFraction")
            return std::make_unique<SemiPermeableBaffleMassFractionPatchField>(ctx, patchi, spec);
        if (t == "speciesSorption") return std::make_unique<SpeciesSorptionPatchField>(ctx, patchi, spec);
        if (t == "enthalpySorption") return std::make_unique<EnthalpySorptionPatchField>(ctx, patchi, spec);
        if (t == "outletMachNumberPressure")
            return std::make_unique<OutletMachNumberPressurePatchField>(ctx, patchi, spec);
        if (t == "variableHeightFlowRate") return std::make_unique<VariableHeightFlowRatePatchField>(ctx, patchi, spec);
        if (t == "interfaceCompression" && io::foundationDialect())
            return std::make_unique<InterfaceCompressionPatchField>(ctx, patchi, spec);
        if (t == "prghTotalHydrostaticPressure")
            return std::make_unique<PrghTotalHydrostaticPressurePatchField>(ctx, patchi, spec);
        if (t == "adjointOutletPressure") return std::make_unique<AdjointOutletPressurePatchField>(ctx, patchi, spec);
        if (t == "uniformTotalPressure") return std::make_unique<TotalPressurePatchField>(ctx, patchi, spec, true);
        if (t == "rotatingTotalPressure")
            return std::make_unique<TotalPressurePatchField>(ctx, patchi, spec, false, "rotatingTotalPressure", true);
        if (t == "plenumPressure") return std::make_unique<PlenumPressurePatchField>(ctx, patchi, spec);
        if (t == "freestreamPressure") return std::make_unique<FreestreamPressurePatchField>(ctx, patchi, spec);
        if (t == "prghPressure") return std::make_unique<PrghPressurePatchField>(ctx, patchi, spec);
        if (t == "waveSurfacePressure") return std::make_unique<WaveSurfacePressurePatchField>(ctx, patchi, spec);
        if (t == "waveAlpha") {
            if (io::foundationDialect())
                return std::make_unique<Wave13PatchField<scalar>>(ctx, patchi, spec, "waveAlpha");
            return std::make_unique<WaveAlphaPatchField>(ctx, patchi, spec);
        }
        if (t == "prghTotalPressure") return std::make_unique<PrghPressurePatchField>(ctx, patchi, spec, true);
        if (t == "prghPermeableAlphaTotalPressure")
            return std::make_unique<PrghPermeableAlphaTotalPressurePatchField>(ctx, patchi, spec);
        if (t == "prghEntrainmentPressure")
            return std::make_unique<PrghPressurePatchField>(ctx, patchi, spec, false, true);
        if (t == "entrainmentPressure") return std::make_unique<EntrainmentPressurePatchField>(ctx, patchi, spec);
        if (t == "totalTemperature") return std::make_unique<TotalTemperaturePatchField>(ctx, patchi, spec);
        if (t == "inletOutletTotalTemperature")
            return std::make_unique<InletOutletTotalTemperaturePatchField>(ctx, patchi, spec);
        if (t == "meanInletOutlet") return std::make_unique<MeanInletOutletPatchField>(ctx, patchi, spec);
        if (t == "fixedPressureCompressibleDensity")
            return std::make_unique<FixedPressureCompressibleDensityPatchField>(ctx, patchi, spec);
        if (t == "uniformDensityHydrostaticPressure")
            return std::make_unique<UniformDensityHydrostaticPressurePatchField>(ctx, patchi, spec);
        if (t == "syringePressure") return std::make_unique<SyringePressurePatchField>(ctx, patchi, spec);
        if (t == "outletMappedUniformInletHeatAddition")
            return std::make_unique<OutletMappedUniformInletHeatAdditionPatchField>(ctx, patchi, spec);
        if (t == "wallHeatTransfer") return std::make_unique<WallHeatTransferPatchField>(ctx, patchi, spec);
        if (t == "copiedFixedValue") return std::make_unique<CopiedFixedValuePatchField>(ctx, patchi, spec);
        if (t == "fixedMultiPhaseHeatFlux")
            return std::make_unique<FixedMultiPhaseHeatFluxPatchField>(ctx, patchi, spec);
        if (t == "smoluchowskiJumpT") return std::make_unique<SmoluchowskiJumpTPatchField>(ctx, patchi, spec);
        if (t == "JohnsonJacksonParticleTheta")
            return std::make_unique<JohnsonJacksonParticleThetaPatchField>(ctx, patchi, spec);
        if (t == "constantAlphaContactAngle" || t == "timeVaryingAlphaContactAngle" || t == "dynamicAlphaContactAngle")
            return std::make_unique<AlphaContactAnglePatchField>(ctx, patchi, spec);
        // OpenFOAM Foundation's contactAngle with an inline theta0 (its
        // constant contactAngleModel) is v1912's constantAlphaContactAngle.
        if (t == "contactAngle" && io::foundationDialect() && spec.dict && !spec.dict->isDict("contactAngle") &&
            spec.dict->found("theta0"))
            return std::make_unique<AlphaContactAnglePatchField>(ctx, patchi, spec);
        // The same condition as OpenFOAM 13/14 write it back at a write
        // time: contactAngle { type constant; theta0 ...; }.
        if (t == "contactAngle" && io::foundationDialect() && spec.dict && spec.dict->isDict("contactAngle")) {
            const io::Dictionary& m = spec.dict->subDict("contactAngle");
            if (m.get<std::string>("type") == "constant" && m.found("theta0")) {
                PatchFieldSpec<scalar> s = spec;
                auto d = std::make_shared<io::Dictionary>(*spec.dict);
                char buf[40];
                std::snprintf(buf, sizeof buf, "%.17g", static_cast<double>(m.get<scalar>("theta0")));
                d->setText("theta0", buf);
                s.dict = d;
                return std::make_unique<AlphaContactAnglePatchField>(ctx, patchi, s);
            }
        }
        // multiphaseInterFoam's alphaContactAngle: zero gradient for the
        // phase fraction; the angles (thetaProperties) turn the interface
        // normal in the solver.
        // (OpenFOAM v2412 names multiphaseEulerFoam's "multiphaseEuler::alphaContactAngle".)
        if (t == "alphaContactAngle" || t == "multiphaseEuler::alphaContactAngle") {
            if (spec.dict) (void)spec.dict->findEntry("thetaProperties");
            return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec, "alphaContactAngle");
        }
        if (t == "atmBoundaryLayerInletK")
            return std::make_unique<AtmBoundaryLayerInletPatchField<scalar>>(
                ctx, patchi, spec, AtmBoundaryLayerInletPatchField<scalar>::Quantity::k);
        if (t == "atmBoundaryLayerInletEpsilon")
            return std::make_unique<AtmBoundaryLayerInletPatchField<scalar>>(
                ctx, patchi, spec, AtmBoundaryLayerInletPatchField<scalar>::Quantity::epsilon);
        if (t == "atmBoundaryLayerInletOmega")
            return std::make_unique<AtmBoundaryLayerInletPatchField<scalar>>(
                ctx, patchi, spec, AtmBoundaryLayerInletPatchField<scalar>::Quantity::omega);
        if (t == "turbulentIntensityKineticEnergyInlet")
            return std::make_unique<TI>(ctx, patchi, TI::Model::intensityK, spec);
        if (t == "turbulentMixingLengthDissipationRateInlet")
            return std::make_unique<TI>(ctx, patchi, TI::Model::mixingLengthEpsilon, spec);
        if (t == "turbulentMixingLengthFrequencyInlet")
            return std::make_unique<TI>(ctx, patchi, TI::Model::mixingLengthOmega, spec);
    } else {
        if (t == "totalPressure" || t == "fanPressure" || t == "outletMachNumberPressure" ||
            t == "phaseHydrostaticPressure" || t == "uniformTotalPressure" || t == "freestreamPressure" ||
            t == "prghPressure" || t == "prghTotalPressure" || t == "prghEntrainmentPressure" ||
            t == "entrainmentPressure" || t == "prghTotalHydrostaticPressure" || t == "totalTemperature" ||
            t == "inletOutletTotalTemperature" || t == "uniformDensityHydrostaticPressure" || t == "syringePressure" ||
            t == "waveSurfacePressure" || t == "waveAlpha" || t == "smoluchowskiJumpT" ||
            t == "outletMappedUniformInletHeatAddition" || t == "wallHeatTransfer" || t == "copiedFixedValue" ||
            t == "fixedMultiPhaseHeatFlux" || t == "JohnsonJacksonParticleTheta" || t == "constantAlphaContactAngle" ||
            t == "timeVaryingAlphaContactAngle" || t == "dynamicAlphaContactAngle" || t == "alphaContactAngle" ||
            t == "variableHeightFlowRate" || t == "multiphaseEuler::alphaContactAngle" ||
            t == "turbulentIntensityKineticEnergyInlet" || t == "turbulentMixingLengthDissipationRateInlet" ||
            t == "turbulentMixingLengthFrequencyInlet" || t == "adjointOutletPressure" ||
            t == "atmBoundaryLayerInletK" || t == "atmBoundaryLayerInletEpsilon" || t == "atmBoundaryLayerInletOmega" ||
            t == "rotatingTotalPressure" || t == "plenumPressure")
            wrongRank<T>(t, p, "scalar");
    }
    if constexpr (std::is_same_v<T, Vec3>) {
        if (t == "permeableAlphaPressureInletOutletVelocity")
            return std::make_unique<PermeableAlphaPressureInletOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "pressureInletOutletVelocity")
            return std::make_unique<PressureInletOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "movingWallSlipVelocity") return std::make_unique<MovingWallSlipVelocityPatchField>(ctx, patchi, spec);
        if (t == "rotatingPressureInletOutletVelocity")
            return std::make_unique<RotatingPressureInletOutletVelocityPatchField>(ctx, patchi, spec);
        {
            using PM = PressureInletVelocityPatchField::Mode;
            const PM* mode = nullptr;
            static const PM modes[] = {PM::inlet, PM::uniformInlet, PM::directedInlet, PM::directedInletOutlet,
                                       PM::normalInletOutlet};
            if (t == "pressureInletVelocity") mode = &modes[0];
            if (t == "pressureInletUniformVelocity") mode = &modes[1];
            if (t == "pressureDirectedInletVelocity") mode = &modes[2];
            if (t == "pressureDirectedInletOutletVelocity") mode = &modes[3];
            if (t == "pressureNormalInletOutletVelocity") mode = &modes[4];
            if (mode) return std::make_unique<PressureInletVelocityPatchField>(ctx, patchi, spec, *mode);
        }
        if (t == "flowRateInletVelocity") return std::make_unique<FlowRateInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "flowRateOutletVelocity") return std::make_unique<FlowRateOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "specieTransferVelocity" && io::foundationDialect())
            return std::make_unique<SpecieTransferVelocity13PatchField>(ctx, patchi, spec);
        if (t == "semiPermeableBaffleVelocity")
            return std::make_unique<SemiPermeableBaffleVelocityPatchField>(ctx, patchi, spec);
        if (t == "mappedFlowRate") return std::make_unique<MappedFlowRatePatchField>(ctx, patchi, spec);
        if (t == "filmPyrolysisVelocityCoupled") {
            if (!filmPyrolysisCoupling)
                io::refuse(
                    "filmPyrolysisVelocityCoupled",
                    "patch " + p.name + ": " + t + " couples fireFoam's gas to its surface film and pyrolysis regions");
            return std::make_unique<FilmPyrolysisVelocityPatchField>(ctx, patchi, spec);
        }
        if (t == "interstitialInletVelocity")
            return std::make_unique<InterstitialInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "variableHeightFlowRateInletVelocity")
            return std::make_unique<VariableHeightFlowRateInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "outletPhaseMeanVelocity")
            return std::make_unique<OutletPhaseMeanVelocityPatchField>(ctx, patchi, spec);
        if (t == "surfaceNormalFixedValue")
            return std::make_unique<SurfaceNormalFixedValuePatchField>(ctx, patchi, spec);
        if (t == "uniformNormalFixedValue")
            return std::make_unique<UniformNormalFixedValuePatchField>(ctx, patchi, spec);
        if (t == "matchedFlowRateOutletVelocity")
            return std::make_unique<MatchedFlowRateOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "turbulentDFSEMInlet") return std::make_unique<TurbulentDfsemInletPatchField>(ctx, patchi, spec);
        if (t == "turbulentDigitalFilterInlet") {
            if (io::v2412Dialect())
                return std::make_unique<TurbulentDigitalFilterInlet2412PatchField<Vec3>>(ctx, patchi, spec);
            return std::make_unique<TurbulentDigitalFilterInletPatchField>(ctx, patchi, spec);
        }
        if (t == "freestreamVelocity") return std::make_unique<FreestreamVelocityPatchField>(ctx, patchi, spec);
        if (t == "MRFslip" && io::foundationDialect()) return std::make_unique<MrfSlipPatchField>(ctx, patchi, spec);
        if (t == "MRFFreestreamVelocity" && io::foundationDialect())
            return std::make_unique<MrfFreestreamVelocityPatchField>(ctx, patchi, spec);
        if (t == "fluxCorrectedVelocity") return std::make_unique<FluxCorrectedVelocityPatchField>(ctx, patchi, spec);
        if (t == "partialSlip") return std::make_unique<PartialSlipPatchField>(ctx, patchi, spec);
        if (t == "pressureInletOutletParSlipVelocity")
            return std::make_unique<PressureInletOutletParSlipVelocityPatchField>(ctx, patchi, spec);
        if (t == "fixedNormalInletOutletVelocity")
            return std::make_unique<FixedNormalInletOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "waveVelocity") {
            if (io::foundationDialect())
                return std::make_unique<Wave13PatchField<Vec3>>(ctx, patchi, spec, "waveVelocity");
            return std::make_unique<WaveVelocityPatchField>(ctx, patchi, spec);
        }
        if (t == "maxwellSlipU") return std::make_unique<MaxwellSlipUPatchField>(ctx, patchi, spec);
        if (t == "JohnsonJacksonParticleSlip")
            return std::make_unique<JohnsonJacksonParticleSlipPatchField>(ctx, patchi, spec);
        if (t == "supersonicFreestream") return std::make_unique<SupersonicFreestreamPatchField>(ctx, patchi, spec);
        if (t == "SRFVelocity") return std::make_unique<SrfVelocityPatchField>(ctx, patchi, spec);
        if (t == "SRFWallVelocity") return std::make_unique<SrfVelocityPatchField>(ctx, patchi, spec, true);
        if (t == "adjointOutletVelocity") return std::make_unique<AdjointOutletVelocityPatchField>(ctx, patchi, spec);
        if (t == "SRFFreestreamVelocity") return std::make_unique<SrfFreestreamVelocityPatchField>(ctx, patchi, spec);
        if (t == "rotatingWallVelocity") return std::make_unique<RotatingWallVelocityPatchField>(ctx, patchi, spec);
        if (t == "translatingWallVelocity")
            return std::make_unique<TranslatingWallVelocityPatchField>(ctx, patchi, spec);
        if (t == "fixedShearStress") return std::make_unique<FixedShearStressPatchField>(ctx, patchi, spec);
        if (t == "cylindricalInletVelocity")
            return std::make_unique<CylindricalInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "swirlInletVelocity") return std::make_unique<SwirlInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "swirlFlowRateInletVelocity")
            return std::make_unique<SwirlFlowRateInletVelocityPatchField>(ctx, patchi, spec);
        if (t == "atmBoundaryLayerInletVelocity")
            return std::make_unique<AtmBoundaryLayerInletPatchField<Vec3>>(
                ctx, patchi, spec, AtmBoundaryLayerInletPatchField<Vec3>::Quantity::velocity);
    } else {
        if (t == "pressureInletOutletVelocity" || t == "movingWallSlipVelocity" || t == "flowRateInletVelocity" ||
            t == "surfaceNormalFixedValue" || t == "mappedFlowRate" || t == "freestreamVelocity" ||
            t == "filmPyrolysisVelocityCoupled" || t == "fluxCorrectedVelocity" || t == "interstitialInletVelocity" ||
            t == "freestreamVelocity" || t == "partialSlip" || t == "maxwellSlipU" || t == "supersonicFreestream" ||
            t == "SRFVelocity" || t == "SRFWallVelocity" || t == "SRFFreestreamVelocity" ||
            t == "adjointOutletVelocity" || t == "rotatingWallVelocity" || t == "cylindricalInletVelocity" ||
            t == "swirlInletVelocity" || t == "swirlFlowRateInletVelocity" || t == "fixedShearStress" ||
            t == "pressureInletOutletParSlipVelocity" || t == "fixedNormalInletOutletVelocity" || t == "waveVelocity" ||
            t == "atmBoundaryLayerInletVelocity" || t == "rotatingPressureInletOutletVelocity" ||
            t == "pressureInletVelocity" || t == "pressureInletUniformVelocity" ||
            t == "pressureDirectedInletVelocity" || t == "pressureDirectedInletOutletVelocity" ||
            t == "pressureNormalInletOutletVelocity" || t == "uniformNormalFixedValue" ||
            t == "matchedFlowRateOutletVelocity" || t == "turbulentDFSEMInlet" || t == "turbulentDigitalFilterInlet" ||
            t == "JohnsonJacksonParticleSlip" || t == "flowRateOutletVelocity" || t == "translatingWallVelocity" ||
            t == "variableHeightFlowRateInletVelocity" || t == "outletPhaseMeanVelocity")
            wrongRank<T>(t, p, "vector");
    }
    std::vector<std::string> names;
    for (const auto& n : supportedPatchFieldTypes()) names.push_back(n);
    const std::string near = io::closestNames(t, names);
    throw std::runtime_error("unsupported boundary condition type '" + t + "' on patch " + p.name +
                             (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                             "; docs/numerics.md (Boundary conditions) lists the supported types");
}

#define VELA_INSTANTIATE_PATCH(T)                                                                   \
    template class PatchField<T>;                                                                   \
    template class MixedPatchField<T>;                                                              \
    template void mixedBatch<T>(const FvContext&, const MixedEval<T>*, int, MixedOp, const T*, T*); \
    template class EmptyPatchField<T>;                                                              \
    template class SymmetryPatchField<T>;                                                           \
    template class CoupledPatchField<T>;                                                            \
    template std::unique_ptr<PatchField<T>> makePatchField<T>(const FvContext&, label, const PatchFieldSpec<T>&);
VELA_INSTANTIATE_PATCH(scalar)
VELA_INSTANTIATE_PATCH(Vec3)
VELA_INSTANTIATE_PATCH(Tensor)
VELA_INSTANTIATE_PATCH(SymmTensor)
VELA_INSTANTIATE_PATCH(SymmTensorGrad)
#undef VELA_INSTANTIATE_PATCH

}  // namespace vela::fv
