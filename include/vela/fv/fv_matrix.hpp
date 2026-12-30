// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <vector>

#include "vela/fv/vol_field.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::fv {

// Within this scope (per thread), implicit Laplacians add their
// non-orthogonal correction to the source only and keep no face-flux
// correction on the matrix, as OpenFOAM's gaussLaplacianScheme does for a
// field that is not fluxRequired; flux() of such a matrix leaves the
// correction out. For equations whose flux() is never taken (the momentum
// equation of the incompressible solvers): the correction field, one value
// per face, is then not kept with the matrix.
class NoFaceFluxCorrection {
public:
    NoFaceFluxCorrection() noexcept;
    ~NoFaceFluxCorrection();
    NoFaceFluxCorrection(const NoFaceFluxCorrection&) = delete;
    NoFaceFluxCorrection& operator=(const NoFaceFluxCorrection&) = delete;
    static bool active() noexcept;

private:
    bool previous_;
};

namespace detail {
template <class T>
struct FvMatrixArrays;
}

// Finite-volume equation for field psi (OpenFOAM fvMatrix<Type>).
//
// Represents  A psi - source, with A an LDU matrix of scalar coefficients
// shared by all components, and per-boundary-face coefficients of type T:
//   internalCoeffs  added to the diagonal of the face's cell at solve time
//   boundaryCoeffs  added to the source of the face's cell at solve time
// so solving means  (A + diag(internalCoeffs)) psi = source + boundaryCoeffs,
// exactly as OpenFOAM. Sign conventions also follow OpenFOAM, so
// fvm::Su(s) subtracts V*s from source and `eqn == f` adds V*f.
template <class T>
class FvMatrix {
public:
    explicit FvMatrix(VolField<T>& psi);
    FvMatrix(FvMatrix&&) noexcept = default;
    FvMatrix& operator=(FvMatrix&&) noexcept = default;
    FvMatrix(const FvMatrix&) = delete;

    VolField<T>& psi() const { return *psi_; }
    const FvContext& context() const { return psi_->context(); }

    linalg::LduMatrix& ldu() { return A_; }
    const linalg::LduMatrix& ldu() const { return A_; }
    Array<T>& source() { return source_; }
    const Array<T>& source() const { return source_; }
    Array<T>& internalCoeffs() { return internalCoeffs_; }
    const Array<T>& internalCoeffs() const { return internalCoeffs_; }
    Array<T>& boundaryCoeffs() { return boundaryCoeffs_; }
    const Array<T>& boundaryCoeffs() const { return boundaryCoeffs_; }

    // Explicit face-flux corrections from deferred-correction schemes
    // (non-orthogonal Laplacian, linearUpwind, ...); used by flux().
    bool hasFaceFluxCorrection() const { return static_cast<bool>(faceFluxCorrection_); }
    Array<T>& faceFluxCorrection();  // created on first access, size nFaces
    const Array<T>* faceFluxCorrectionPtr() const { return faceFluxCorrection_.get(); }

    FvMatrix& operator+=(const FvMatrix& o);
    FvMatrix& operator-=(const FvMatrix& o);
    void negate();
    // Every coefficient and source times a.
    void scale(scalar a);
    // source += coeff * V * su   (eqn == su  ->  coeff = +1)
    void addSource(const Array<T>& su, scalar coeff = 1);
    // In place of `*this += fvm::Sp(sp, psi)` and `*this += fvm::SuSp(susp,
    // psi)` (same arithmetic), without building and adding a whole matrix.
    void addSp(const Array<scalar>& sp);
    void addSuSp(const Array<scalar>& susp);

    // Implicit under-relaxation with diagonal-dominance enforcement
    // (OpenFOAM fvMatrix::relax).
    void relax(scalar alpha);

    // Pins the solution at one cell (pressure reference), as OpenFOAM
    // fvMatrix::setReference. Only meaningful for scalar equations.
    void setReference(label celli, scalar value);

    // Fixes psi in the cells where mask[c] != 0 to value[c] by eliminating
    // their equations (OpenFOAM fvMatrix::setValues, used by
    // epsilonWallFunction / omegaWallFunction boundaryManipulate). Both
    // arrays have one entry per cell.
    void setValues(const Array<scalar>& mask, const Array<T>& value);
    // OpenFOAM 13's fvMatrix::setValues with fractions: cells with fraction
    // 1 (within rootSmall) are fixed at their current psi as above, cells
    // with fraction 0 are left, and the others are fixed in part,
    // psi = (1 - f) psi + f value, diag and source += c (1, value) with
    // c = f/(1 - f) (diag - ddtDiag), ddtDiag = (1 - alpha) diag (alpha
    // the relaxation factor, 0 for none) + ddtDiag (the diagonal of the time
    // derivative, null for none). OpenFOAM's diagonal excludes the coupled
    // patches' internal coefficients, which this matrix holds in its
    // diagonal, so they are taken out of diag here.
    void setValuesFraction(const Array<scalar>& fraction, const Array<T>& value, scalar alpha, const scalar* ddtDiag);

    // Solves for psi (each component of vector fields separately, skipping
    // empty directions) and updates its boundary values.
    std::vector<linalg::SolverPerformance> solve(const linalg::SolverControls& controls);
    // Same, reusing a solver object across calls (keeps AMG hierarchies).
    std::vector<linalg::SolverPerformance> solve(linalg::LinearSolver& solver);
    // Solves (this == su), i.e. with V*su added to the source, without
    // modifying the stored equation (OpenFOAM solve(UEqn == -grad(p))).
    std::vector<linalg::SolverPerformance> solve(linalg::LinearSolver& solver, const Array<T>& su);

    // Central coefficient A = (diag + cmptAv(internalCoeffs)) / V.
    Array<scalar> A() const;
    // OpenFOAM H(): (source + boundary sources - offdiag*psi + boundary
    // diagonal remainder) / V, so that psi = H/A.
    Array<T> H() const;
    // OpenFOAM H(1): -(sum of the off-diagonal coefficients of each row)/V,
    // used by SIMPLEC (consistent) as rAtU = 1/(A - H1).
    Array<scalar> H1() const;
    // OpenFOAM (M & psi): the operator applied to psi per unit volume,
    // ((diag + internalCoeffs) psi + offdiag psi_N - source - boundaryCoeffs)/V.
    Array<T> applyToPsi() const;
    // Face flux of the operator, for scalar (pressure) equations:
    // internal upper*psiN - lower*psiP, boundary ic*psiP - bc, plus
    // faceFluxCorrection.
    SurfaceField<T> flux() const;

    // solverInfo writeResidualFields: stores b - A x (the initial residual
    // of a GAMG or PBiCGStab solve) in the registry's residual field.
    // Public: nvcc's extended __device__ lambdas need a public enclosing
    // function.
    // With `name` and `diag` (vector components, v2412): the component's
    // field name ("Ux") and its own diagonal.
    void storeInitialResidual(const linalg::LinearSolver& solver, const Array<scalar>& x, const Array<scalar>& b,
                              const std::string& name = {}, const scalar* diag = nullptr) const;

    // Solve without the overset interpolation rows even when psi has an
    // overset patch (OpenFOAM mesh.fvMesh::solve); the patch still
    // interpolates psi afterwards (correctBoundaryConditions).
    void setPlainSolve(bool on) { plainSolve_ = on; }
    // (public: it holds extended device lambdas, which nvcc refuses in
    // private members) The overset flux correction rows of a zone.
    void setOversetFluxCorrection(linalg::LduMatrix& M, const Overset& ov, label zone,
                                  const linalg::LinearSolver& solver) const;

private:
    std::vector<linalg::SolverPerformance> solveImpl(linalg::LinearSolver& solver, const Array<T>* su);
    // The solve of a field with an overset patch (vela/fv/overset.hpp).
    std::vector<linalg::SolverPerformance> solveOverset(linalg::LinearSolver& solver, const Array<T>* su,
                                                        const Overset& ov);
    // Every coefficient array, for the fused whole-matrix updates.
    detail::FvMatrixArrays<T> arrays();
    // this += a * o in one kernel.
    void axpy(scalar a, const FvMatrix& o);

    VolField<T>* psi_;
    linalg::LduMatrix A_;
    Array<T> source_, internalCoeffs_, boundaryCoeffs_;
    std::unique_ptr<Array<T>> faceFluxCorrection_;
    bool plainSolve_ = false;
};

template <class T>
FvMatrix<T> operator+(FvMatrix<T>&& a, const FvMatrix<T>& b) {
    a += b;
    return std::move(a);
}
template <class T>
FvMatrix<T> operator-(FvMatrix<T>&& a, const FvMatrix<T>& b) {
    a -= b;
    return std::move(a);
}
template <class T>
FvMatrix<T> operator-(FvMatrix<T>&& a) {
    a.negate();
    return std::move(a);
}
// eqn == su  (su is a cell field)
template <class T>
FvMatrix<T> operator==(FvMatrix<T>&& a, const Array<T>& su) {
    a.addSource(su, 1);
    return std::move(a);
}

using fvScalarMatrix = FvMatrix<scalar>;
using fvVectorMatrix = FvMatrix<Vec3>;

}  // namespace vela::fv
