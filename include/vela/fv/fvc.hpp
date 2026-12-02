// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Explicit finite-volume calculus (OpenFOAM fvc::). Every operator is a
// face loop and/or an atomic-free cell gather on the device.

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

// Face flux interpolate(U) & Sf (zero on empty faces).
surfaceScalarField flux(const volVectorField& U);

// Gradient (Gauss linear or least squares, optionally cellLimited).
// Boundary values: patch-internal gradient with its normal component
// replaced by the patch snGrad (OpenFOAM gaussGrad::correctBoundaryConditions).
template <class T>
VolField<GradType<T>> grad(const VolField<T>& vf, const GradScheme& scheme = {});

// Surface-normal gradient on faces.
template <class T>
SurfaceField<T> snGrad(const VolField<T>& vf, const SnGradScheme& scheme = {}, const GradScheme& gradScheme = {});

// sum_f(phi_f) / V
volScalarField div(const surfaceScalarField& phi);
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

// sum over faces of sign*ssf (no division by V): OpenFOAM fvc::surfaceSum
// with owner/neighbour signs, i.e. V*div for flux fields.
template <class T>
Array<T> surfaceIntegrate(const SurfaceField<T>& ssf);

}  // namespace vela::fv::fvc
