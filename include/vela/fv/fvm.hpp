// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Implicit finite-volume operators (OpenFOAM fvm::), assembling FvMatrix
// coefficients with face loops and atomic-free cell gathers.

#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/schemes.hpp"

namespace vela::fv::fvm {

// laplacian(gamma, psi): Gauss linear with the given snGrad treatment.
// Orthogonal part implicit; non-orthogonal correction explicit (deferred),
// stored as faceFluxCorrection like OpenFOAM.
template <class T>
FvMatrix<T> laplacian(scalar gamma, VolField<T>& psi, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
template <class T>
FvMatrix<T> laplacian(const surfaceScalarField& gammaf, VolField<T>& psi, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
template <class T>
FvMatrix<T> laplacian(const volScalarField& gamma, VolField<T>& psi, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});
// Anisotropic diffusivity (OpenFOAM gaussLaplacianScheme with a tensor
// gamma): gamma linearly interpolated; the face normal part Sf & gamma_f & n
// is implicit as for a scalar gamma, the tangential part
// (Sf & gamma_f) - (Sf & gamma_f & n) n times the interpolated gradient
// (component by component) is an explicit flux added to the face flux
// correction.
template <class T>
FvMatrix<T> laplacian(const VolField<SymmTensor>& gamma, VolField<T>& psi, const LaplacianScheme& scheme = {},
                      const GradScheme& gradScheme = {});

// The same with the diffusivity given on the faces (a surfaceSymmTensorField:
// nFaces values, boundary faces after the internal ones).
fvScalarMatrix laplacian(const Array<SymmTensor>& gammaFaces, volScalarField& psi, const LaplacianScheme& scheme = {},
                         const GradScheme& gradScheme = {});

// laplacian(gamma, psi) with a tensor diffusivity (OpenFOAM's generic Gauss
// laplacian): the face-normal part of Sf & gamma is implicit, the rest
// explicit through interpolate(grad(psi.component(0))) with cmptGradScheme.
fvScalarMatrix laplacian(const volTensorField& gamma, volScalarField& psi, const LaplacianScheme& scheme,
                         const GradScheme& gradScheme, const GradScheme& cmptGradScheme);

// div(phi, psi): Gauss convection. Weights from the interpolation scheme
// are implicit; explicit parts (linearUpwind/LUST gradient corrections)
// go to the source. "bounded" subtracts fvm::Sp(fvc::div(phi), psi).
// Updates flux-dependent boundary conditions of psi (inletOutlet).
template <class T>
FvMatrix<T> div(const surfaceScalarField& phi, VolField<T>& psi, const DivScheme& scheme,
                const GradScheme& gradScheme = {});

// div(phi, psi) with given face weights (convection of one field of a
// multivariate scheme, OpenFOAM's multivariateGaussConvectionScheme).
FvMatrix<scalar> div(const surfaceScalarField& phi, volScalarField& psi, const Array<scalar>& weights,
                     bool bounded = false);
// Face weights of a multivariate scheme (OpenFOAM multivariateScheme):
// linear and upwind as usual; a TVD-limited scheme takes, per face, the
// smallest limiter over all the fields (each with its gradient scheme).
// perField (OpenFOAM multivariateSelection): one limited scheme per field
// instead of `scheme`, the limiter again the smallest over the fields.
Array<scalar> multivariateWeights(const surfaceScalarField& phi, const std::vector<const volScalarField*>& fields,
                                  const InterpScheme& scheme, const std::vector<GradScheme>& gradSchemes,
                                  const std::vector<InterpScheme>& perField = {});

// Sources: Sp adds V*sp to the diagonal; Su subtracts V*su from the
// source (i.e. the term +su on the left-hand side); SuSp is implicit
// where susp > 0 and explicit otherwise.
template <class T>
FvMatrix<T> Sp(scalar sp, VolField<T>& psi);
template <class T>
FvMatrix<T> Sp(const Array<scalar>& sp, VolField<T>& psi);
template <class T>
FvMatrix<T> Su(const Array<T>& su, VolField<T>& psi);
template <class T>
FvMatrix<T> SuSp(const Array<scalar>& susp, VolField<T>& psi);

// ddt(psi) using psi's stored old times. backward falls back to Euler
// until two old levels exist. dt0 is the previous step size (backward).
template <class T>
FvMatrix<T> ddt(VolField<T>& psi, scalar dt, const DdtScheme& scheme = {}, scalar dt0 = -1);

// Crank-Nicolson state of psi for the current time step (Euler on the first
// step after the start, then coef = 1 + psiCoeff, offCentre = psiCoeff).
// From the second step on every call advances ddt0, as OpenFOAM v1912's
// CrankNicolsonDdtScheme does: an equation assembled in several PIMPLE outer
// correctors advances it once per assembly. Used by fvm::ddt.
template <class T>
const typename VolField<T>::CrankNicolson& crankNicolsonState(VolField<T>& psi, scalar psiCoeff, scalar dt0);

}  // namespace vela::fv::fvm
