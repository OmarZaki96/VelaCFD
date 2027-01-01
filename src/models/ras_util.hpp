// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Helpers shared by the RAS model sources (internal to the models library).

#include <cstdlib>
#include <string>

#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models::detail {

// ESI v2306 and later push the dissipation field's cells to its coupled
// neighbours right after the wall update (boundaryFieldRef()
// .evaluateCoupled<coupledFvPatch>() in every RAS model's correct()), so
// processor values the last topology change left as mapped (stale) are
// the cells across from here on. (Earlier releases and OpenFOAM 13/14 keep
// them until the equation is solved.)
inline void evaluateCoupledAfterWallUpdate(const fv::volScalarField& f) {
    // VELA_RAS_MAPPED_PROCESSOR=1 keeps them (validation only).
    if (!io::esiSince(2306) || std::getenv("VELA_RAS_MAPPED_PROCESSOR")) return;
    const fv::FvContext& ctx = f.context();
    if (!ctx.ghostsPinned(f.internal().data())) return;
    ctx.unpinGhosts(f.internal().data());
    f.updateGhosts();
}

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Reads <startTime>/<name> and makes the device field from it.
inline fv::volScalarField readModelField(const ModelContext& mc, const std::string& name, io::FieldData& data) {
    const std::string base = mc.fieldName(name);
    const std::string own = base + mc.solverSuffix;
    data = mc.caseRef.readField(!mc.solverSuffix.empty() && mc.caseRef.hasField(own, mc.startTime) ? own : base,
                                mc.startTime);
    // OpenFOAM names the field after its file, whatever the header says
    // (the LES bubbleColumn's k.air reads "object k;").
    data.name = own;
    const fv::FvContext& ctx = mc.U.context();
    fv::volScalarField f = solvers::makeVolField<scalar>(ctx, data);
    solvers::holdReadProcessorValues(f, data);
    return f;
}

inline scalar coeff(const io::Dictionary& d, const char* key, scalar def) {
    double v = def;
    d.readIfPresent(key, v);
    return static_cast<scalar>(v);
}

// dev(twoSymm(g)) && g
VELA_HD inline scalar devTwoSymmDdot(const Tensor& g) {
    Tensor t = g + transpose(g);
    const scalar d = tr(t) / scalar(3);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    scalar s = 0;
    for (int i = 0; i < 9; ++i) s += t[i] * g[i];
    return s;
}

// OpenFOAM SMALL and ROOTVSMALL for the build's scalar type.
constexpr scalar kSmall = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
constexpr scalar kRootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);

VELA_HD inline scalar sqr(scalar a) { return a * a; }

// symm(g) = (g + g^T)/2
VELA_HD inline Tensor symm(const Tensor& g) { return scalar(0.5) * (g + transpose(g)); }
// skew(g) = (g - g^T)/2
VELA_HD inline Tensor skew(const Tensor& g) { return scalar(0.5) * (g - transpose(g)); }
// dev(t) = t - tr(t)/3 I
VELA_HD inline Tensor dev(Tensor t) {
    const scalar d = tr(t) / scalar(3);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return t;
}
// Inner product a & b.
VELA_HD inline Tensor dot(const Tensor& a, const Tensor& b) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += a[3 * i + k] * b[3 * k + j];
            r[3 * i + j] = s;
        }
    return r;
}
// Double inner product a && b.
VELA_HD inline scalar ddot(const Tensor& a, const Tensor& b) {
    scalar s = 0;
    for (int i = 0; i < 9; ++i) s += a[i] * b[i];
    return s;
}

// OpenFOAM's `field = max(field, ...)` on the patch values: GeometricField's
// operator= copies values (a full boundary-face array) into every patch
// whose condition does not ignore it. fixedValue, mixed, directionMixed,
// partialSlip and fixedNormalSlip and the conditions derived from them
// ignore it (OpenFOAM 13: slip does not; inletOutlet blends).
inline void assignBoundaryValues(fv::volScalarField& f, const scalar* values) {
    scalar* b = f.boundary().data();
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (pf.size() == 0 || pf.isEmpty() || pf.coupled()) continue;
        if (!pf.assignable() && pf.type() != "slip") continue;
        // The epsilon/omega (and v2, f) wall functions are fixedValue
        // conditions in OpenFOAM; Vela stores them as calculated patches.
        const std::string& t = pf.type();
        if (t == "epsilonWallFunction" || t == "omegaWallFunction" || t == "atmEpsilonWallFunction" ||
            t == "atmOmegaWallFunction" || t == "v2WallFunction" || t == "fWallFunction")
            continue;
        pf.assign(values, b);
    }
}

}  // namespace vela::models::detail
