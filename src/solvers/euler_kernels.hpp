// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Field kernels shared by the Euler-Euler solvers (twoPhaseEulerFoam,
// multiphaseEulerFoam): scalar helpers, cell-and-boundary views, and
// OpenFOAM's assignment semantics for boundary values.

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <type_traits>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/vol_field.hpp"

namespace vela::solvers::euler {

inline constexpr scalar kSmallValue = scalar(1e-15);  // OpenFOAM SMALL

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar a) { return a < 0 ? -a : a; }
VELA_HD inline scalar sqrS(scalar a) { return a * a; }
VELA_HD inline scalar magV(const Vec3& a) {
#if defined(__CUDA_ARCH__)
    return sqrt(dot(a, a));
#else
    return std::sqrt(dot(a, a));
#endif
}
VELA_HD inline scalar cbrtS(scalar a) {
#if defined(__CUDA_ARCH__)
    return cbrt(a);
#else
    return std::cbrt(a);
#endif
}
VELA_HD inline scalar sqrtS(scalar a) {
#if defined(__CUDA_ARCH__)
    return sqrt(a);
#else
    return std::sqrt(a);
#endif
}
VELA_HD inline scalar powS(scalar a, scalar b) {
#if defined(__CUDA_ARCH__)
    return pow(a, b);
#else
    return std::pow(a, b);
#endif
}

// dev2(T(g)) scaled: mu (g^T - (2/3) tr(g) I).
VELA_HD inline Tensor muDev2T(scalar mu, const Tensor& g) {
    const scalar tr = (g.xx + g.yy + g.zz) * (scalar(2) / scalar(3));
    return Tensor(mu * (g.xx - tr), mu * g.yx, mu * g.zx, mu * g.xy, mu * (g.yy - tr), mu * g.zy, mu * g.xz, mu * g.yz,
                  mu * (g.zz - tr));
}

inline fv::volScalarField calculated(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}
inline fv::volVectorField calculatedV(const fv::FvContext& ctx, const std::string& name) {
    return fv::volVectorField(ctx, name, Vec3{}, "calculated");
}
// Re-evaluates the symmetry / symmetryPlane and wedge patches of a vector field
// whose boundary was filled by hand: OpenFOAM's temporaries (fvMatrix::H(),
// HbyA) take the constraint condition there, so their face values are the
// mirrored cell values and carry no flux through the patch.
inline void evaluateSymmetryPatches(fv::volVectorField& f) {
    for (label i = 0; i < f.nPatches(); ++i) {
        auto& p = f.patchField(i);
        if (dynamic_cast<fv::SymmetryPatchField<Vec3>*>(&p) || dynamic_cast<fv::WedgePatchField<Vec3>*>(&p))
            p.evaluate(f.internal().data(), f.boundary().data());
    }
}

// Re-evaluates only the wedge patches of a vector field computed from other
// fields (an interfacial force): OpenFOAM's result takes the operands' wedge
// values, the cell values rotated into the wedge plane, so it carries no
// flux through the wedge.
inline void evaluateWedgePatches(fv::volVectorField& f) {
    for (label i = 0; i < f.nPatches(); ++i) {
        auto& p = f.patchField(i);
        if (dynamic_cast<fv::WedgePatchField<Vec3>*>(&p)) p.evaluate(f.internal().data(), f.boundary().data());
    }
}

// Read-only and writable views of a cell field and its boundary faces.
struct SP {
    const scalar* c;
    const scalar* b;
    VELA_HD scalar operator()(label k, bool bf) const { return bf ? b[k] : c[k]; }
};
struct SW {
    scalar* c;
    scalar* b;
    VELA_HD scalar& operator()(label k, bool bf) const { return bf ? b[k] : c[k]; }
};
struct VP {
    const Vec3* c;
    const Vec3* b;
    VELA_HD Vec3 operator()(label k, bool bf) const { return bf ? b[k] : c[k]; }
};
struct VW {
    Vec3* c;
    Vec3* b;
    VELA_HD Vec3& operator()(label k, bool bf) const { return bf ? b[k] : c[k]; }
};
inline SP rd(const fv::volScalarField& f) { return {f.internal().data(), f.boundary().data()}; }
inline SW wr(fv::volScalarField& f) { return {f.internal().data(), f.boundary().data()}; }
inline VP rd(const fv::volVectorField& f) { return {f.internal().data(), f.boundary().data()}; }
inline VW wr(fv::volVectorField& f) { return {f.internal().data(), f.boundary().data()}; }
inline SP rd(const Array<scalar>& c, const Array<scalar>& b) { return {c.data(), b.data()}; }
// byDt of a face value: rDeltaTf x with local time stepping (rf non-null),
// else x/deltaT.
VELA_HD VELA_NOINLINE inline scalar byDtf(const scalar* rf, label f, scalar x, scalar dt) {
    return rf ? rf[f] * x : x / dt;
}

// fvOptions(alpha, rho, psi) of a phase field (the options name the field
// with its phase, e.g. U.air, e.air, thermo:rho.air): adds the sources of
// the active options applied to `field`; true if any.
template <class T>
inline bool addPhaseSources(const fv::FvOptions& opts, fv::FvMatrix<T>& eqn, const std::string& field) {
    bool any = false;
    for (const auto& o : opts.options()) {
        if (!o->isActive()) continue;
        const label fi = o->applyToField(field);
        if (fi < 0) continue;
        o->applied()[static_cast<std::size_t>(fi)] = true;
        o->addSup(eqn, fi);
        any = true;
    }
    return any;
}

inline void zeroedArrayS(Array<scalar>& a, label n) {
    a = Array<scalar>(n);
    scalar* o = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = 0; });
}

inline scalar minOf(label n, const scalar* a) {
    return -parallel_max<scalar>(n, VELA_LAMBDA(label i) { return -a[i]; }, std::numeric_limits<scalar>::lowest());
}

// f(k, isBoundaryFace) on every cell and every boundary face.
template <class F>
void cellsAndFaces(const fv::FvContext& ctx, F f) {
    parallel_for(ctx.nCells(), VELA_LAMBDA(label k) { f(k, false); });
    const label nb = ctx.nBoundaryFaces();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label k) { f(k, true); });
}

// OpenFOAM's assignment of new values to a field's boundary faces
// (fvPatchField::operator=): fixedValue, plain mixed and directionMixed
// conditions keep theirs; inletOutlet and outletInlet blend
// valueFraction refValue + (1 - valueFraction) new; pressureInletOutletVelocity
// keeps only the normal component on inflow faces; wall functions other than
// kqRWallFunction keep theirs (fixedValue in OpenFOAM); the others take the new
// values.
// Wall-function patch types that OpenFOAM derives from fixedValue (all but
// kqRWallFunction, which is zeroGradient).
inline bool isFixedWallFunction(const std::string& t) {
    const std::string w = "WallFunction";
    return t.size() > w.size() && t.compare(t.size() - w.size(), w.size(), w) == 0 && t != "kqRWallFunction";
}

template <class T>
void assignBoundaryLike(const fv::VolField<T>& f, T* out, const Array<T>& newB) {
    const fv::FvView v = f.context().view();
    const T* nb = newB.data();
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        const label n = pf.size(), b0 = pf.boundaryStart();
        if (n == 0) continue;
        if constexpr (std::is_same_v<T, Vec3>) {
            if (auto* pio = dynamic_cast<const fv::PressureInletOutletVelocityPatchField*>(&pf)) {
                const scalar* w = const_cast<fv::PressureInletOutletVelocityPatchField*>(pio)->inflow().data();
                const Vec3* rv = const_cast<fv::PressureInletOutletVelocityPatchField*>(pio)->refValue().data();
                const label s0 = pf.start();
                parallel_for(
                    n, VELA_LAMBDA(label k) {
                        // valueFraction = inflow (I - n n)
                        const Vec3 nf = v.m.Sf[s0 + k] / v.m.magSf[s0 + k];
                        const Vec3 x = nb[b0 + k];
                        const Vec3 r = rv[k];
                        const Vec3 vr = w[k] * (r - nf * dot(nf, r));
                        const Vec3 gx = x - w[k] * (x - nf * dot(nf, x));
                        out[b0 + k] = vr + gx;
                    });
                continue;
            }
            // OpenFOAM's partialSlip (and JohnsonJacksonParticleSlip) ignores
            // every assignment: the field's copy keeps its slip values.
            if (dynamic_cast<const fv::PartialSlipPatchField*>(&pf)) continue;
        }
        if (auto* mp = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
            using K = typename fv::MixedPatchField<T>::Kind;
            const K kind = mp->kind();
            if (kind == K::fixedValue || kind == K::mixed) continue;
            // OpenFOAM's wall functions of nut, epsilon, omega, ... (Vela's
            // calculated patches) derive from fixedValue: they ignore it too.
            if (kind == K::calculated && isFixedWallFunction(pf.type())) continue;
            if (kind == K::inletOutlet || kind == K::outletInlet) {
                // OpenFOAM's inletOutlet assignment: valueFraction refValue +
                // (1 - valueFraction) value, the valueFraction being the
                // constructor's 0 until a flux has updated it.
                mp->assign(nb, out);
                continue;
            }
            parallel_for(n, VELA_LAMBDA(label k) { out[b0 + k] = nb[b0 + k]; });
            continue;
        }
        if (pf.isEmpty() || (pf.fixesValue() && !pf.assignable())) continue;
        parallel_for(n, VELA_LAMBDA(label k) { out[b0 + k] = nb[b0 + k]; });
    }
}
template <class T>
void assignBoundary(fv::VolField<T>& f, const Array<T>& newB) {
    assignBoundaryLike(f, f.boundary().data(), newB);
}

// 1 on boundary faces whose value an arithmetic update (+=, -=, *=) changes:
// OpenFOAM's fixedValue, mixed and directionMixed conditions (and the ones
// derived from them) ignore these updates. The mask depends only on the
// patch layout and on which patches ignore the updates, so it is uploaded
// once per layout and kept (an upload every call made the device wait and
// split the recorded graphs of each alpha and pressure corrector).
template <class T>
const Array<scalar>& reactingArithmeticFaces(const fv::VolField<T>& f) {
    std::vector<label> key;
    key.reserve(static_cast<std::size_t>(3 * f.nPatches() + 1));
    key.push_back(f.context().nBoundaryFaces());
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        bool ignores = pf.fixesValue() && !pf.assignable();
        if (auto* mp = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
            using K = typename fv::MixedPatchField<T>::Kind;
            const K k = mp->kind();
            ignores = k == K::fixedValue || k == K::mixed || k == K::inletOutlet || k == K::outletInlet;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (dynamic_cast<const fv::PressureInletOutletVelocityPatchField*>(&pf)) ignores = true;
            if (dynamic_cast<const fv::PartialSlipPatchField*>(&pf)) ignores = true;
        }
        if (!ignores) continue;
        key.push_back(pf.boundaryStart());
        key.push_back(pf.size());
    }
    // Per thread (ensemble runs); never destroyed, like the device block cache.
    thread_local auto* cache = new std::map<std::vector<label>, Array<scalar>>;
    auto it = cache->find(key);
    if (it != cache->end()) return it->second;
    std::vector<scalar> m(static_cast<std::size_t>(key[0]), scalar(1));
    for (std::size_t j = 1; j + 1 < key.size(); j += 2) {
        for (label k = 0; k < key[j + 1]; ++k) m[static_cast<std::size_t>(key[j] + k)] = 0;
    }
    return cache->emplace(std::move(key), Array<scalar>(m)).first->second;
}

}  // namespace vela::solvers::euler
