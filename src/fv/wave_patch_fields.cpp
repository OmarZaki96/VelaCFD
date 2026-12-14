// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// waveVelocity and waveAlpha: fixed values from the patch's wave model
// (vela/fv/wave_models.hpp).
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/wave_models.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fv {

namespace {

template <class T>
const PatchFieldSpec<T>& needValue(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec,
                                   const char* type) {
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + ctx.patches()[patchi].name + ": " + type + " needs a value");
    return spec;
}

std::string waveDictName(const PatchFieldSpec<Vec3>& s) {
    return s.dict ? s.dict->getOrDefault<std::string>("waveDict", "waveProperties") : "waveProperties";
}
std::string waveDictName(const PatchFieldSpec<scalar>& s) {
    return s.dict ? s.dict->getOrDefault<std::string>("waveDict", "waveProperties") : "waveProperties";
}

}  // namespace

WaveVelocityPatchField::WaveVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValue(ctx, patchi, spec, "waveVelocity"),
                            "waveVelocity"),
      dictName_(waveDictName(spec)) {
    // Written by OpenFOAM v1912 (and read by nothing).
    if (spec.dict)
        if (const io::Entry* e = spec.dict->findEntry("waveDictName")) e->markUsed();
}
WaveVelocityPatchField::~WaveVelocityPatchField() = default;

void WaveVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const auto model = waves::WaveModel::lookupOrCreate(ctx_, patchi_, dictName_);
    model->correct(ctx_.registry().time());
    if (size_ == 0) return;
    std::vector<Vec3> v(static_cast<std::size_t>(size_));
    const auto& u = model->U();
    for (label i = 0; i < size_; ++i)
        v[i] = Vec3{static_cast<scalar>(u[i].x), static_cast<scalar>(u[i].y), static_cast<scalar>(u[i].z)};
    refValue().assign(v);
}

WaveAlphaPatchField::WaveAlphaPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, needValue(ctx, patchi, spec, "waveAlpha"), "waveAlpha"),
      dictName_(waveDictName(spec)) {
    if (spec.dict)
        if (const io::Entry* e = spec.dict->findEntry("waveDictName")) e->markUsed();
}
WaveAlphaPatchField::~WaveAlphaPatchField() = default;

void WaveAlphaPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const auto model = waves::WaveModel::lookupOrCreate(ctx_, patchi_, dictName_);
    model->correct(ctx_.registry().time());
    if (size_ == 0) return;
    const auto& a = model->alpha();
    refValue().assign(std::vector<scalar>(a.begin(), a.end()));
}

}  // namespace vela::fv
