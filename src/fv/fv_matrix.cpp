// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_matrix.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::fv {

namespace {

template <class T>
void fillT(Array<T>& a, const T& v) {
    T* p = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label i) { p[i] = v; });
}

template <class T>
void axpyT(Array<T>& y, scalar a, const Array<T>& x) {
    T* py = y.data();
    const T* px = x.data();
    parallel_for(y.size(), VELA_LAMBDA(label i) { py[i] += a * px[i]; });
}

template <class T>
void scaleT(Array<T>& y, scalar a) {
    T* py = y.data();
    parallel_for(y.size(), VELA_LAMBDA(label i) { py[i] *= a; });
}

void axpyS(Span<scalar> y, scalar a, Span<const scalar> x) { linalg::axpy(y, a, x); }

// Per-cell sum of a boundary-face quantity f(bf) over the cell's active
// boundary faces (gather; no atomics).
template <class F>
void boundaryGather(const FvView v, scalar* out, F f, bool accumulate) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces) {
                    const label bf = fc - v.m.nInternalFaces;
                    s += v.boundaryActive[bf] * f(bf);
                }
            }
            out[c] = accumulate ? out[c] + s : s;
        });
}

template <class T>
void extractComponent(const T* src, scalar* dst, label n, int d) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = FieldTraits<T>::cmpt(src[i], d); });
}

template <class T>
void insertComponent(T* dst, const scalar* src, label n, int d) {
    parallel_for(n, VELA_LAMBDA(label i) { FieldTraits<T>::setCmpt(dst[i], d, src[i]); });
}

// diagD = diag0 + sum_b ic_d ; bD = source_d + sum_b bc_d
template <class T>
void componentSystem(const FvView v, const scalar* diag0, const T* source, const T* ic, const T* bc, const T* su, int d,
                     scalar* diagD, scalar* bD) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar sd = 0, sb = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces) {
                    const label bf = fc - v.m.nInternalFaces;
                    const scalar a = v.boundaryActive[bf];
                    sd += a * FieldTraits<T>::cmpt(ic[bf], d);
                    sb += a * FieldTraits<T>::cmpt(bc[bf], d);
                }
            }
            diagD[c] = diag0[c] + sd;
            scalar src = FieldTraits<T>::cmpt(source[c], d);
            if (su) src += v.m.V[c] * FieldTraits<T>::cmpt(su[c], d);
            bD[c] = src + sb;
        });
}

template <class T>
void addVolSource(const FvView v, T* source, const T* su, scalar coeff) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { source[c] += (coeff * v.m.V[c]) * su[c]; });
}

template <class T>
void relaxKernel(const FvView v, const linalg::LduMatrixView A, scalar* D, T* S, const T* psi, const T* ic,
                 scalar alpha) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar D0 = D[c];
            scalar sumOff = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const scalar a = A.offDiag(A.addr.rowEntries[k]);
                sumOff += a < 0 ? -a : a;
            }
            // Maximum-magnitude boundary diagonal contribution (non-coupled).
            scalar bDiag = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces) {
                    const label bf = fc - v.m.nInternalFaces;
                    bDiag += v.boundaryActive[bf] * cmptMaxMag(ic[bf]);
                }
            }
            scalar Dn = D0 + bDiag;
            const scalar magD = Dn < 0 ? -Dn : Dn;
            Dn = magD > sumOff ? magD : sumOff;
            Dn /= alpha;
            Dn -= bDiag;
            D[c] = Dn;
            S[c] += (Dn - D0) * psi[c];
        });
}

template <class T>
void HKernel(const FvView v, const linalg::LduMatrixView A, const T* psi, const T* source, const T* ic, const T* bc,
             T* H) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            T h = source[c];
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                h -= A.offDiag(A.addr.rowEntries[k]) * psi[A.addr.rowCols[k]];
            }
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces) {
                    const label bf = fc - v.m.nInternalFaces;
                    const scalar a = v.boundaryActive[bf];
                    // (cmptAv(ic) - ic) * psi + bc
                    h += a * (cmptMultiply(FieldTraits<T>::uniform(cmptAv(ic[bf])) - ic[bf], psi[c]) + bc[bf]);
                }
            }
            H[c] = h / v.m.V[c];
        });
}

template <class T>
void fluxKernel(const FvView v, const linalg::LduMatrixView A, const T* psi, const T* ic, const T* bc, const T* corr,
                T* out) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            T r;
            if (f < v.m.nInternalFaces) {
                r = A.upper[f] * psi[v.m.neighbour[f]] - A.lower[f] * psi[v.m.owner[f]];
            } else {
                const label bf = f - v.m.nInternalFaces;
                r = v.boundaryActive[bf] * (cmptMultiply(ic[bf], psi[v.m.owner[f]]) - bc[bf]);
            }
            if (corr) r += corr[f];
            out[f] = r;
        });
}

}  // namespace

template <class T>
FvMatrix<T>::FvMatrix(VolField<T>& psi)
    : psi_(&psi),
      A_(psi.context().ldu()),
      source_(psi.context().nCells()),
      internalCoeffs_(psi.context().nBoundaryFaces()),
      boundaryCoeffs_(psi.context().nBoundaryFaces()) {
    const T z = FieldTraits<T>::uniform(0);
    fillT(source_, z);
    fillT(internalCoeffs_, z);
    fillT(boundaryCoeffs_, z);
}

template <class T>
Array<T>& FvMatrix<T>::faceFluxCorrection() {
    if (!faceFluxCorrection_) {
        faceFluxCorrection_ = std::make_unique<Array<T>>(context().nFaces());
        fillT(*faceFluxCorrection_, FieldTraits<T>::uniform(0));
    }
    return *faceFluxCorrection_;
}

template <class T>
FvMatrix<T>& FvMatrix<T>::operator+=(const FvMatrix& o) {
    if (o.psi_ != psi_) throw std::runtime_error("FvMatrix: adding equations for different fields");
    axpyS(A_.diag(), 1, o.A_.diag());
    if (o.A_.asymmetric() || A_.asymmetric()) {
        axpyS(A_.lower(), 1, o.A_.lower());
    }
    axpyS(A_.upper(), 1, o.A_.upper());
    axpyT(source_, 1, o.source_);
    axpyT(internalCoeffs_, 1, o.internalCoeffs_);
    axpyT(boundaryCoeffs_, 1, o.boundaryCoeffs_);
    if (o.faceFluxCorrection_) axpyT(faceFluxCorrection(), 1, *o.faceFluxCorrection_);
    return *this;
}

template <class T>
FvMatrix<T>& FvMatrix<T>::operator-=(const FvMatrix& o) {
    if (o.psi_ != psi_) throw std::runtime_error("FvMatrix: subtracting equations for different fields");
    axpyS(A_.diag(), -1, o.A_.diag());
    if (o.A_.asymmetric() || A_.asymmetric()) {
        axpyS(A_.lower(), -1, o.A_.lower());
    }
    axpyS(A_.upper(), -1, o.A_.upper());
    axpyT(source_, -1, o.source_);
    axpyT(internalCoeffs_, -1, o.internalCoeffs_);
    axpyT(boundaryCoeffs_, -1, o.boundaryCoeffs_);
    if (o.faceFluxCorrection_) axpyT(faceFluxCorrection(), -1, *o.faceFluxCorrection_);
    return *this;
}

template <class T>
void FvMatrix<T>::negate() {
    linalg::scale(A_.diag(), -1, A_.diag());
    linalg::scale(A_.upper(), -1, A_.upper());
    if (A_.asymmetric()) linalg::scale(A_.lower(), -1, A_.lower());
    scaleT(source_, -1);
    scaleT(internalCoeffs_, -1);
    scaleT(boundaryCoeffs_, -1);
    if (faceFluxCorrection_) scaleT(*faceFluxCorrection_, -1);
}

template <class T>
void FvMatrix<T>::addSource(const Array<T>& su, scalar coeff) {
    addVolSource(context().view(), source_.data(), su.data(), coeff);
}

template <class T>
void FvMatrix<T>::relax(scalar alpha) {
    if (alpha <= 0) return;
    relaxKernel(context().view(), A_.view(), A_.diag().data(), source_.data(), psi_->internal().data(),
                internalCoeffs_.data(), alpha);
}

template <class T>
void FvMatrix<T>::setReference(label celli, scalar value) {
    if (celli < 0 || celli >= context().nCells()) return;
    // source[c] += diag[c]*value; diag[c] += diag[c]  (host round trip of
    // two values; done once per pressure solve).
    scalar d;
    mem::copyBackendToHost(&d, A_.diag().data() + celli, sizeof(scalar));
    T s;
    mem::copyBackendToHost(&s, source_.data() + celli, sizeof(T));
    s += FieldTraits<T>::uniform(d * value);
    d += d;
    mem::copyHostToBackend(A_.diag().data() + celli, &d, sizeof(scalar));
    mem::copyHostToBackend(source_.data() + celli, &s, sizeof(T));
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(const linalg::SolverControls& controls) {
    auto solver = linalg::makeSolver(controls);
    return solve(*solver);
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(linalg::LinearSolver& solver) {
    return solveImpl(solver, nullptr);
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(linalg::LinearSolver& solver, const Array<T>& su) {
    return solveImpl(solver, &su);
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solveImpl(linalg::LinearSolver& solver, const Array<T>* su) {
    const FvContext& ctx = context();
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    std::vector<linalg::SolverPerformance> perfs;

    Array<scalar> diag0(n);
    linalg::copy(diag0.span(), A_.diag());
    Array<scalar> x(n), b(n);

    constexpr int nc = FieldTraits<T>::nComponents;
    static const char* names[] = {"x", "y", "z"};
    for (int d = 0; d < nc; ++d) {
        if (nc == 3 && !ctx.solveDirection(d)) continue;
        componentSystem(v, diag0.data(), source_.data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
                        su ? su->data() : nullptr, d, A_.diag().data(), b.data());
        extractComponent(psi_->internal().data(), x.data(), n, d);
        linalg::SolverPerformance perf = solver.solve(A_, x.span(), b.cspan());
        perf.fieldName = nc == 1 ? psi_->name() : psi_->name() + names[d];
        insertComponent(psi_->internal().data(), x.data(), n, d);
        perfs.push_back(perf);
    }
    linalg::copy(A_.diag(), diag0.cspan());
    psi_->correctBoundaryConditions();
    return perfs;
}

template <class T>
Array<scalar> FvMatrix<T>::A() const {
    const FvView v = context().view();
    Array<scalar> out(context().nCells());
    linalg::copy(out.span(), A_.diag());
    const T* ic = internalCoeffs_.data();
    boundaryGather(v, out.data(), VELA_LAMBDA(label bf) { return cmptAv(ic[bf]); }, true);
    scalar* po = out.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { po[c] /= v.m.V[c]; });
    return out;
}

template <class T>
Array<T> FvMatrix<T>::H() const {
    Array<T> out(context().nCells());
    HKernel(context().view(), A_.view(), psi_->internal().data(), source_.data(), internalCoeffs_.data(),
            boundaryCoeffs_.data(), out.data());
    return out;
}

template <class T>
Array<scalar> FvMatrix<T>::H1() const {
    const FvView v = context().view();
    const linalg::LduMatrixView A = A_.view();
    Array<scalar> out(context().nCells());
    scalar* po = out.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                s -= A.offDiag(A.addr.rowEntries[k]);
            }
            po[c] = s / v.m.V[c];
        });
    return out;
}

template <class T>
SurfaceField<T> FvMatrix<T>::flux() const {
    SurfaceField<T> out(context(), "flux(" + psi_->name() + ")");
    fluxKernel(context().view(), A_.view(), psi_->internal().data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
               faceFluxCorrection_ ? faceFluxCorrection_->data() : nullptr, out.values().data());
    return out;
}

template class FvMatrix<scalar>;
template class FvMatrix<Vec3>;

}  // namespace vela::fv
