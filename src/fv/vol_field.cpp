// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/vol_field.hpp"

#include <stdexcept>

#include "vela/core/fill.hpp"

namespace vela::fv {

template <class T>
VolField<T>::VolField(const FvContext& ctx, std::string name, const std::vector<T>& internal,
                      const std::vector<PatchFieldSpec<T>>& patches)
    : ctx_(&ctx), name_(std::move(name)) {
    if (static_cast<label>(internal.size()) != ctx.nCells()) {
        throw std::runtime_error("VolField " + name_ + ": internal field size mismatch");
    }
    internal_.assign(internal);
    boundary_ = Array<T>(ctx.nBoundaryFaces());
    const label np = static_cast<label>(ctx.patches().size());
    for (label i = 0; i < np; ++i) {
        const PatchFieldSpec<T> spec = i < static_cast<label>(patches.size()) ? patches[i] : PatchFieldSpec<T>{};
        patches_.push_back(makePatchField<T>(ctx, i, spec));
    }
    correctBoundaryConditions();
}

template <class T>
VolField<T>::VolField(const FvContext& ctx, std::string name, const T& uniformValue,
                      const std::string& defaultPatchType)
    : ctx_(&ctx), name_(std::move(name)) {
    fillArray(internal_, ctx.nCells(), uniformValue);
    boundary_ = Array<T>(ctx.nBoundaryFaces());
    for (label i = 0; i < static_cast<label>(ctx.patches().size()); ++i) {
        PatchFieldSpec<T> spec;
        const std::string& pt = ctx.patches()[i].type;
        const bool constraint = pt == "empty" || pt == "symmetryPlane" || pt == "symmetry";
        spec.type = constraint ? pt : defaultPatchType;
        spec.value = {uniformValue};
        patches_.push_back(makePatchField<T>(ctx, i, spec));
    }
    correctBoundaryConditions();
}

template <class T>
void VolField<T>::setPatchField(label i, std::unique_ptr<PatchField<T>> pf) {
    patches_.at(i) = std::move(pf);
}

template <class T>
void VolField<T>::correctBoundaryConditions() {
    for (auto& p : patches_) p->evaluate(internal_.data(), boundary_.data());
}

template <class T>
void VolField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    for (auto& p : patches_) p->updateCoeffs(args);
}

template <class T>
bool VolField<T>::needReference() const {
    for (const auto& p : patches_) {
        if (p->fixesValue()) return false;
    }
    return true;
}

namespace {
template <class T>
void ensure(Array<T>& a, label n) {
    if (a.size() != n) a = Array<T>(n);
}
}  // namespace

template <class T>
void VolField<T>::valueInternalCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    for (const auto& p : patches_) p->valueInternalCoeffs(out.data());
}
template <class T>
void VolField<T>::valueBoundaryCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    for (const auto& p : patches_) p->valueBoundaryCoeffs(internal_.data(), boundary_.data(), out.data());
}
template <class T>
void VolField<T>::gradientInternalCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    for (const auto& p : patches_) p->gradientInternalCoeffs(out.data());
}
template <class T>
void VolField<T>::gradientBoundaryCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    for (const auto& p : patches_) p->gradientBoundaryCoeffs(internal_.data(), boundary_.data(), out.data());
}

template <class T>
void VolField<T>::storeOldTime() {
    if (nOld_ >= 1) oldOld_ = std::move(old_);
    old_ = internal_.clone();
    nOld_ = nOld_ >= 1 ? 2 : 1;
}

template <class T>
SurfaceField<T>::SurfaceField(const FvContext& ctx, std::string name)
    : ctx_(&ctx), name_(std::move(name)), values_(ctx.nFaces()) {}

template <class T>
SurfaceField<T>::SurfaceField(const FvContext& ctx, std::string name, const T& v) : ctx_(&ctx), name_(std::move(name)) {
    fillArray(values_, ctx.nFaces(), v);
}

template class VolField<scalar>;
template class VolField<Vec3>;
template class VolField<Tensor>;
template class SurfaceField<scalar>;
template class SurfaceField<Vec3>;
template class SurfaceField<Tensor>;

}  // namespace vela::fv
