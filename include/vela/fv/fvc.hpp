// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Explicit finite-volume calculus (OpenFOAM fvc::). Every operator is a
// face loop and/or an atomic-free cell gather on the device.

#include <initializer_list>
#include <memory>
#include <vector>

#include "vela/fv/schemes.hpp"
#include "vela/fv/vol_field.hpp"

namespace vela::fv::fvc {

// Linear interpolation to faces; boundary faces take the boundary values.
template <class T>
SurfaceField<T> interpolate(const VolField<T>& vf);

// Interpolation with an arbitrary convection scheme driven by flux phi
// (upwind, linearUpwind, TVD limiters, ...).
template <class T>
SurfaceField<T> interpolate(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& scheme,
                            const GradScheme& gradScheme = {});

// CoBlended's face blending factor of scheme1 for the flux phi (scheme
// kind Interp::CoBlended, its LocalBlendedScheme).
Array<scalar> coBlendedFactor(const surfaceScalarField& phi, const LocalBlendedScheme& d);

// Face flux interpolate(U) & Sf (zero on empty faces); with
// skew-corrected default interpolation (FvContext) the skewness correction
// is added to interpolate(U).
surfaceScalarField flux(const volVectorField& U);

// "Gauss harmonic" of a diffusivity: 1/(reverse-linear interpolate of 1/gamma).
surfaceScalarField interpolateHarmonic(const volScalarField& gamma);

// OpenFOAM skewCorrected: adds skewCorrectionVectors & linear(Gauss linear
// grad of each component) to the internal face values. Returns false (and
// adds nothing) on a mesh that is not skew (max |scv| deltaCoeffs < 1e-5).
// Scalar and vector fields.
template <class T>
bool addSkewCorrection(const VolField<T>& vf, T* faceValues);
// The same for a field given by its cell (nCells) and boundary values.
template <class T>
bool addSkewCorrection(const FvContext& ctx, const std::string& name, const T* internal, const T* boundary,
                       T* faceValues);
// interpolate(vf) with the case's default interpolation scheme: linear,
// or skewCorrected linear (FvContext::skewCorrectedInterpolation).
template <class T>
SurfaceField<T> interpolateDefault(const VolField<T>& vf);

// The face blending factor sigma of a DEShybrid scheme (scheme 2's share),
// from the current U and turbulence fields.
SurfaceField<scalar> desHybridBlendingFactor(const FvContext& ctx, const DesHybridScheme& d);

// Gradient (Gauss linear or least squares, optionally cellLimited).
// Boundary values: patch-internal gradient with its normal component
// replaced by the patch snGrad (OpenFOAM gaussGrad::correctBoundaryConditions).
template <class T>
VolField<GradType<T>> grad(const VolField<T>& vf, const GradScheme& scheme = {});

// Gradient reuse. While a GradReuse that lists a field is alive,
// gradShared() of that field with the same scheme is computed once and
// shared (OpenFOAM's convection, stress and non-orthogonal correction terms
// of one equation each take grad(U)). The listed fields must not change
// while it is alive. Scopes nest; fields not listed are always recomputed.
class GradReuse {
public:
    explicit GradReuse(std::initializer_list<const void*> fields);
    ~GradReuse();
    GradReuse(const GradReuse&) = delete;
    GradReuse& operator=(const GradReuse&) = delete;

    // Implementation (used by gradShared).
    struct Entry {
        const void* field;
        GradScheme scheme;
        std::shared_ptr<const void> grad;
    };
    static GradReuse* innermost();
    bool lists(const void* field) const;
    std::shared_ptr<const void> find(const void* field, const GradScheme& s) const;
    void add(const void* field, const GradScheme& s, std::shared_ptr<const void> g);
    GradReuse* outer() const { return outer_; }

private:
    std::vector<const void*> fields_;
    std::vector<Entry> entries_;
    GradReuse* outer_;
};

// grad(vf, scheme), shared within a GradReuse that lists vf.
template <class T>
std::shared_ptr<const VolField<GradType<T>>> gradShared(const VolField<T>& vf, const GradScheme& scheme = {});

// DEShybrid blending factor sigma on the faces (internal, coupled and
// boundary), as the scheme uses it (OpenFOAM DEShybrid::blendingFactor).
SurfaceField<scalar> desHybridBlendingFactor(const FvContext& ctx, const DesHybridScheme& d);

// Surface-normal gradient on faces.
template <class T>
SurfaceField<T> snGrad(const VolField<T>& vf, const SnGradScheme& scheme = {}, const GradScheme& gradScheme = {});

// sum_f(phi_f) / V
// reconstruct(ssf): cell vector from face fluxes,
// inv(sum_f n_f Sf^T) & sum_f n_f ssf_f over the faces of each cell
// (OpenFOAM fvc::reconstruct). Directions without faces (the empty
// direction of 2D cases) get zero. Boundary values: the cell values.
// v1912Aliasing (validation only) reproduces a defect of the Debian
// OpenFOAM v1912 build, whose tensor & vector product writes into the
// vector's storage: in every odd cell y uses the new x, and z the new x, y.
// VELA_EMULATE_V1912_ALIASING turns it on for every call with envAliasing
// (see fvc_reconstruct.cpp).
volVectorField reconstruct(const surfaceScalarField& ssf, bool v1912Aliasing = false, bool envAliasing = true);

volScalarField div(const surfaceScalarField& phi);
// div(phi vf) with given face weights (a multivariate scheme's, see
// fvm::multivariateWeights).
volScalarField div(const surfaceScalarField& phi, const volScalarField& vf, const Array<scalar>& weights);
// sum_f(phi_f * vf_f) / V with the given convection scheme.
template <class T>
VolField<T> div(const surfaceScalarField& phi, const VolField<T>& vf, const DivScheme& scheme,
                const GradScheme& gradScheme = {});
// div(Sf & ssf): divergence of a face-vector field.
volScalarField div(const surfaceVectorField& ssf);
// Gauss linear divergence of a cell tensor field: sum_f(Sf & T_f)/V with
// T_f linearly interpolated (boundary faces take the boundary values). Used
// for the explicit div(nuEff*dev2(T(grad(U)))) stress term.
volVectorField div(const volTensorField& vf);
// The same with Gauss cubic face values when `cubic` (linear plus
// OpenFOAM's cubic correction of each component; boundary faces keep their
// values).
volVectorField div(const volTensorField& vf, bool cubic);
// OpenFOAM-13 linearViscousStress form: sum over faces of
// interpolate(gamma) (Sf & interpolate(vf)), both linearly interpolated
// (boundary faces take the boundary values). v1912 interpolates the product.
volVectorField div(const volScalarField& gamma, const volTensorField& vf);

// laplacian(gamma, vf) with gamma uniform, a face field, or a cell field
// (linearly interpolated).
template <class T>
VolField<T> laplacian(scalar gamma, const VolField<T>& vf, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
template <class T>
VolField<T> laplacian(const surfaceScalarField& gammaf, const VolField<T>& vf, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
template <class T>
VolField<T> laplacian(const volScalarField& gamma, const VolField<T>& vf, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
// laplacian with a face tensor diffusivity (nFaces values): the face-normal
// part with the snGrad scheme, the tangential part through the
// interpolated gradient (OpenFOAM gaussLaplacianScheme, surface tensor gamma).
volScalarField laplacian(const Array<SymmTensor>& gammaFaces, const volScalarField& vf,
                         const LaplacianScheme& scheme = {}, const GradScheme& gradScheme = {});

// sum over faces of sign*ssf (no division by V): OpenFOAM fvc::surfaceSum
// with owner/neighbour signs, i.e. V*div for flux fields.
template <class T>
Array<T> surfaceIntegrate(const SurfaceField<T>& ssf);

}  // namespace vela::fv::fvc
