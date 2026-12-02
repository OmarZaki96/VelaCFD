// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/patch_fields.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"

namespace vela::fv {

namespace {

template <class T>
std::vector<T> expand(const std::vector<T>& v, label n, const T& def, const char* what, const std::string& patch,
                      bool required) {
    if (v.empty()) {
        if (required) {
            throw std::runtime_error("patch " + patch + ": missing entry '" + what + "'");
        }
        return std::vector<T>(n, def);
    }
    if (v.size() == 1) return std::vector<T>(n, v[0]);
    if (static_cast<label>(v.size()) != n) {
        throw std::runtime_error("patch " + patch + ": entry '" + what + "' has wrong size");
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
VELA_HD inline Tensor mirrorHalf(const Vec3&, const Tensor& v) { return v; }

// snGradTransformDiag of basicSymmetry: |n| per component for vectors;
// scalars (and, as a simplification, tensors) behave as zeroGradient.
VELA_HD inline scalar transformDiag(const Vec3&, scalar) { return 0; }
VELA_HD inline Vec3 transformDiag(const Vec3& n, const Vec3&) {
    return {n.x < 0 ? -n.x : n.x, n.y < 0 ? -n.y : n.y, n.z < 0 ? -n.z : n.z};
}
VELA_HD inline Tensor transformDiag(const Vec3&, const Tensor&) { return Tensor{}; }

}  // namespace

template <class T>
PatchField<T>::PatchField(const FvContext& ctx, label patchi) : ctx_(ctx), patchi_(patchi) {
    const Patch& p = ctx.patches().at(patchi);
    start_ = p.start;
    size_ = p.size;
    bstart_ = p.start - ctx.nInternalFaces();
}

// ------------------------------------------------------------ mixed
// Sets a patch array from a dictionary entry (one value or one per face)
// without a host copy when the value is uniform.
template <class T>
void setPatchArray(Array<T>& dst, const std::vector<T>& v, label n, const T& def, const char* what,
                   const std::string& patch, bool required) {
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
    switch (kind) {
        case Kind::fixedValue:
        case Kind::calculated:
            setPatchArray(refValue_, spec.value, n, z, "value", pn, kind == Kind::fixedValue);
            fillArray(refGrad_, n, z);
            fillArray(valueFraction_, n, scalar(1));
            break;
        case Kind::zeroGradient:
            fillArray(refValue_, n, z);
            fillArray(refGrad_, n, z);
            fillArray(valueFraction_, n, scalar(0));
            break;
        case Kind::fixedGradient:
            fillArray(refValue_, n, z);
            setPatchArray(refGrad_, spec.gradient, n, z, "gradient", pn, true);
            fillArray(valueFraction_, n, scalar(0));
            break;
        case Kind::inletOutlet:
        case Kind::outletInlet: {
            const char* key = kind == Kind::inletOutlet ? "inletValue" : "outletValue";
            setPatchArray(refValue_, spec.inletValue, n, z, key, pn, true);
            fillArray(refGrad_, n, z);
            fillArray(valueFraction_, n, scalar(1));  // until the first updateCoeffs with a flux
            break;
        }
        case Kind::mixed:
            setPatchArray(refValue_, spec.refValue, n, z, "refValue", pn, true);
            setPatchArray(refGrad_, spec.refGradient, n, z, "refGradient", pn, true);
            setPatchArray(valueFraction_, spec.valueFraction, n, scalar(0), "valueFraction", pn, true);
            break;
    }
    if (typeName_.empty()) typeName_ = "mixed";
}

template <class T>
std::string MixedPatchField<T>::type() const {
    return typeName_;
}

template <class T>
void MixedPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (kind_ != Kind::inletOutlet && kind_ != Kind::outletInlet) return;
    if (!args.phiBoundary) return;
    const scalar* phi = args.phiBoundary + this->bstart_;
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
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* b = boundary + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar w = vf[i];
            const T iF = internal[m.owner[f]];
            b[i] = w * rv[i] + (scalar(1) - w) * (iF + rg[i] / m.deltaCoeffs[f]);
        });
}

template <class T>
void MixedPatchField<T>::valueInternalCoeffs(T* out) const {
    T* o = out + this->bstart_;
    const scalar* vf = valueFraction_.data();
    parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(scalar(1) - vf[i]); });
}

template <class T>
void MixedPatchField<T>::valueBoundaryCoeffs(const T*, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar w = vf[i];
            o[i] = w * rv[i] + (scalar(1) - w) * rg[i] / m.deltaCoeffs[start + i];
        });
}

template <class T>
void MixedPatchField<T>::gradientInternalCoeffs(T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const scalar* vf = valueFraction_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(-vf[i] * m.deltaCoeffs[start + i]); });
}

template <class T>
void MixedPatchField<T>::gradientBoundaryCoeffs(const T*, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const T* rv = refValue_.data();
    const T* rg = refGrad_.data();
    const scalar* vf = valueFraction_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const scalar w = vf[i];
            o[i] = (w * m.deltaCoeffs[start + i]) * rv[i] + (scalar(1) - w) * rg[i];
        });
}

// ------------------------------------------------------------ empty
template <class T>
void EmptyPatchField<T>::evaluate(const T* internal, T* boundary) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* b = boundary + this->bstart_;
    parallel_for(this->size_, VELA_LAMBDA(label i) { b[i] = internal[m.owner[start + i]]; });
}

template <class T>
void EmptyPatchField<T>::valueInternalCoeffs(T* out) const {
    T* o = out + this->bstart_;
    parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(0); });
}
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
void SymmetryPatchField<T>::valueBoundaryCoeffs(const T* internal, const T*, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const T iF = internal[m.owner[f]];
            const T vic = FieldTraits<T>::uniform(1) - transformDiag(n, T{});
            o[i] = mirrorHalf(n, iF) - cmptMultiply(vic, iF);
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

// ---------------------------------------------------------- factory
std::vector<std::string> supportedPatchFieldTypes() {
    return {"fixedValue",
            "uniformFixedValue",
            "zeroGradient",
            "fixedGradient",
            "calculated",
            "extrapolatedCalculated",
            "noSlip",
            "movingWallVelocity",
            "inletOutlet",
            "outletInlet",
            "mixed",
            "empty",
            "symmetryPlane",
            "symmetry",
            "slip",
            "fixedFluxPressure",
            "wall functions (nutkWallFunction, nutUBlendedWallFunction, kqRWallFunction, "
            "epsilonWallFunction, omegaWallFunction) as their base types"};
}

template <class T>
std::unique_ptr<PatchField<T>> makePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& specIn) {
    using M = MixedPatchField<T>;
    using K = typename M::Kind;
    PatchFieldSpec<T> spec = specIn;
    const Patch& p = ctx.patches().at(patchi);
    std::string t = spec.type;
    if (t.empty()) {
        if (p.type == "empty" || p.type == "symmetryPlane" || p.type == "symmetry") {
            t = p.type;
        } else {
            t = "zeroGradient";
        }
        spec.type = t;
    }
    // Constraint patches always use the constraint condition.
    if (p.type == "empty") return std::make_unique<EmptyPatchField<T>>(ctx, patchi);

    if (t == "empty") return std::make_unique<EmptyPatchField<T>>(ctx, patchi);
    if (t == "symmetryPlane" || t == "symmetry" || t == "slip") {
        return std::make_unique<SymmetryPatchField<T>>(ctx, patchi, t);
    }
    if (t == "fixedValue" || t == "uniformFixedValue" || t == "movingWallVelocity") {
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
    }
    if (t == "noSlip") {
        spec.value = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedValue, spec);
    }
    if (t == "zeroGradient" || t == "kqRWallFunction") {
        return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec);
    }
    if (t == "fixedGradient") return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec);
    // fixedFluxPressure: the gradient is set by the pressure solver each
    // iteration through MixedPatchField::refGrad(); starts at zero.
    if (t == "fixedFluxPressure") {
        if (spec.gradient.empty()) spec.gradient = {FieldTraits<T>::uniform(0)};
        return std::make_unique<M>(ctx, patchi, K::fixedGradient, spec);
    }
    if (t == "extrapolatedCalculated") return std::make_unique<M>(ctx, patchi, K::zeroGradient, spec);
    if (t == "calculated" || t == "nutkWallFunction" || t == "nutUWallFunction" || t == "nutUBlendedWallFunction" ||
        t == "epsilonWallFunction" || t == "omegaWallFunction") {
        return std::make_unique<M>(ctx, patchi, K::calculated, spec);
    }
    if (t == "inletOutlet") return std::make_unique<M>(ctx, patchi, K::inletOutlet, spec);
    if (t == "outletInlet") {
        if (spec.inletValue.empty()) spec.inletValue = spec.value;
        return std::make_unique<M>(ctx, patchi, K::outletInlet, spec);
    }
    if (t == "mixed") return std::make_unique<M>(ctx, patchi, K::mixed, spec);
    throw std::runtime_error("Unsupported boundary condition type '" + t + "' on patch " + p.name);
}

#define VELA_INSTANTIATE_PATCH(T)         \
    template class PatchField<T>;         \
    template class MixedPatchField<T>;    \
    template class EmptyPatchField<T>;    \
    template class SymmetryPatchField<T>; \
    template std::unique_ptr<PatchField<T>> makePatchField<T>(const FvContext&, label, const PatchFieldSpec<T>&);
VELA_INSTANTIATE_PATCH(scalar)
VELA_INSTANTIATE_PATCH(Vec3)
VELA_INSTANTIATE_PATCH(Tensor)
#undef VELA_INSTANTIATE_PATCH

}  // namespace vela::fv
