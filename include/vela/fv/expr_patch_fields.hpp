// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Expression boundary conditions of OpenFOAM v1912 (exprFixedValue,
// exprMixed): patch expressions of the run's fields, evaluated on the host
// at every update.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

// exprFixedValue (fixed value = valueExpr) and exprMixed (refValue =
// valueExpr, refGradient = gradientExpr, valueFraction = fractionExpr).
// The `variables` are evaluated again before each update; field names give
// the field's values on this patch (vol fields, and surface scalar fields
// such as phi), "name{patch} = expr" the plain average of expr on another
// patch (or on the cells with {internalField}).
template <class T>
class ExprPatchField : public MixedPatchField<T> {
public:
    ExprPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool mixed);
    // OpenFOAM v2412's PatchFunction1 `expression` (the `uniformValue` of
    // uniformFixedValue): fixed value = the sub-dictionary's `expression`,
    // with its `variables`.
    ExprPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, const io::Dictionary& function1);
    ~ExprPatchField() override;
    bool initialValueFromFile() const override { return !mixed_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct Impl;

private:
    bool mixed_ = false;
    std::unique_ptr<Impl> impl_;
};

// An OpenFOAM v2412 patch expression PatchFunction1 (`type expression;`,
// PatchFunction1Types::PatchExprField): `expression` with its `variables`,
// evaluated on one patch with the run's fields (the same language as
// exprFixedValue, plus internalField(f), snGrad(f), deltaT() and arg()).
// Its `functions<scalar>`/`functions<vector>` entries are accepted when the
// expression does not call them, and refused otherwise.
template <class T>
class PatchExpression {
public:
    PatchExpression(const FvContext& ctx, label patchi, const io::Dictionary& d, std::string fieldName,
                    std::string where);
    ~PatchExpression();
    // The values on the patch at argument x (the time), with `self` the
    // condition that owns the expression (its field's own patch values and
    // snGrad).
    std::vector<T> evaluate(const PatchUpdateArgs& args, const PatchField<T>& self, double x) const;

    struct Impl;

private:
    std::unique_ptr<Impl> impl_;
};

// OpenFOAM v2412 uniformMixed: refValue = uniformValue, refGradient =
// uniformGradient, valueFraction = uniformValueFraction (both given), 1
// (value only) or 0 (gradient only). Each is a PatchFunction1: a Function1
// of time, or an `expression` on the patch as for exprFixedValue.
template <class T>
class UniformMixedPatchField : public MixedPatchField<T> {
public:
    UniformMixedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~UniformMixedPatchField() override;
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct Impl;

private:
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::fv
