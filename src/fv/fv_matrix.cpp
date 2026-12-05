// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_matrix.hpp"

#include <stdexcept>
#include <type_traits>
#include <utility>

#include "vela/core/exec.hpp"
#include "vela/fv/overset.hpp"
#include "vela/linalg/vector_ops.hpp"

namespace vela::fv {

namespace detail {
// The arrays of one FvMatrix, for the fused whole-matrix updates below.
template <class T>
struct FvMatrixArrays {
    scalar* diag = nullptr;
    scalar* upper = nullptr;
    scalar* lower = nullptr;  // null when symmetric
    T* source = nullptr;
    T* ic = nullptr;
    T* bc = nullptr;
    T* corr = nullptr;  // null when absent
    label nDiag = 0, nUpper = 0, nSource = 0, nBoundary = 0, nCorr = 0;
    label size() const {
        label n = nDiag;
        if (nUpper > n) n = nUpper;
        if (nSource > n) n = nSource;
        if (nBoundary > n) n = nBoundary;
        if (corr && nCorr > n) n = nCorr;
        return n;
    }
};

template <class T>
struct ConstMatrixArrays {
    const scalar* diag = nullptr;
    const scalar* upper = nullptr;
    const scalar* lower = nullptr;
    const T* source = nullptr;
    const T* ic = nullptr;
    const T* bc = nullptr;
    const T* corr = nullptr;
};

// y += a * x over every array of the matrix in one kernel; the same
// per-entry expression as separate axpy launches (bit-identical).
template <class T>
void axpyMatrix(const FvMatrixArrays<T> y, scalar a, const ConstMatrixArrays<T> x) {
    parallel_for(
        y.size(), VELA_LAMBDA(label i) {
            if (i < y.nDiag) y.diag[i] += a * x.diag[i];
            if (i < y.nUpper) {
                y.upper[i] += a * x.upper[i];
                if (y.lower) y.lower[i] += a * x.lower[i];
            }
            if (i < y.nSource) y.source[i] += a * x.source[i];
            if (i < y.nBoundary) {
                y.ic[i] += a * x.ic[i];
                y.bc[i] += a * x.bc[i];
            }
            if (y.corr && i < y.nCorr) y.corr[i] += a * x.corr[i];
        });
}

// y = a * y (a = 0 zeroes) over every array of the matrix in one kernel.
template <class T>
void scaleMatrix(const FvMatrixArrays<T> y, scalar a, bool zero) {
    const T z = FieldTraits<T>::uniform(0);
    parallel_for(
        y.size(), VELA_LAMBDA(label i) {
            if (i < y.nDiag) y.diag[i] = zero ? scalar(0) : a * y.diag[i];
            if (i < y.nUpper) {
                y.upper[i] = zero ? scalar(0) : a * y.upper[i];
                if (y.lower) y.lower[i] = zero ? scalar(0) : a * y.lower[i];
            }
            if (i < y.nSource) {
                if (zero)
                    y.source[i] = z;
                else
                    y.source[i] *= a;
            }
            if (i < y.nBoundary) {
                if (zero) {
                    y.ic[i] = z;
                    y.bc[i] = z;
                } else {
                    y.ic[i] *= a;
                    y.bc[i] *= a;
                }
            }
            if (y.corr && i < y.nCorr) {
                if (zero)
                    y.corr[i] = z;
                else
                    y.corr[i] *= a;
            }
        });
}
}  // namespace detail

namespace {

// The first n entries (all by default). Boundary-face arrays pass
// FvView::nActiveBoundaryFaces: the trailing empty-patch faces are never
// read (cell face lists leave them out).
template <class T>
void fillT(Array<T>& a, const T& v, label n = -1) {
    T* p = a.data();
    parallel_for(n < 0 ? a.size() : n, VELA_LAMBDA(label i) { p[i] = v; });
}

// Per-cell sum of a boundary-face quantity f(bf) over the cell's active
// boundary faces (gather; no atomics).
template <class F>
void boundaryGather(const FvView v, scalar* out, F f, bool accumulateOut) {
    const Word<bool> accumulate{accumulateOut};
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
void extractComponent(const T* src, scalar* dst, label n, int cmpt) {
    const Word<int> d{cmpt};
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = FieldTraits<T>::cmpt(src[i], d); });
}

template <class T>
void insertComponent(T* dst, const scalar* src, label n, int cmpt) {
    const Word<int> d{cmpt};
    parallel_for(n, VELA_LAMBDA(label i) { FieldTraits<T>::setCmpt(dst[i], d, src[i]); });
}

// diagD = diag0 + sum_b ic_d ; bD = source_d + sum_b bc_d
template <class T>
void componentSystem(const FvView v, const scalar* diag0, const T* source, const T* ic, const T* bc, const T* su,
                     int cmpt, scalar* diagD, scalar* bD) {
    const Word<int> d{cmpt};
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

// ---- overset solve (OpenFOAM dynamicOversetFvMesh::solve) ----

// norm = diag + the boundary's diagonal coefficients, summed over the
// components (OpenFOAM's normalisation).
template <class T>
void oversetNorm(const FvView v, const scalar* diag0, const T* ic, scalar* norm) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = diag0[c];
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc < v.m.nInternalFaces) continue;
                const label bf = fc - v.m.nInternalFaces;
                if (v.boundaryActive[bf] == 0) continue;
                for (int d = 0; d < FieldTraits<T>::nComponents; ++d) s += FieldTraits<T>::cmpt(ic[bf], Word<int>{d});
            }
            norm[c] = s;
        });
}

// Off-diagonals of the extended matrix: rows of interpolated cells scaled
// by 1 - f, hole rows zero, donor entries -norm f w.
void oversetOffDiag(label nFaces, const label* lowerAddr, const label* upperAddr, const scalar* u0, const scalar* l0,
                    const label* type, const scalar* factor, scalar* u, scalar* l) {
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            const label o = lowerAddr[f], nb = upperAddr[f];
            scalar uu = u0[f], ll = l0[f];
            if (type[nb] == 1) ll *= scalar(1) - factor[nb];
            if (type[o] == 1) uu *= scalar(1) - factor[o];
            if (type[o] == 2) uu = 0;
            if (type[nb] == 2) ll = 0;
            u[f] = uu;
            l[f] = ll;
        });
}

void oversetDonorCoeffs(label nEntries, label base, const label* rows, const scalar* norm, const scalar* factor,
                        const scalar* w, scalar* u, scalar* l) {
    parallel_for(
        nEntries, VELA_LAMBDA(label k) {
            const label c = rows[k];
            const scalar a = -norm[c] * factor[c] * w[k];
            u[base + k] = a;
            l[base + k] = a;
        });
}

// Diagonal and source of one component.
void oversetRows(label n, const label* type, const scalar* factor, const label* offs, const scalar* w,
                 const scalar* norm, const scalar* psi, scalar* d, scalar* b) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            if (type[c] == 2) {
                d[c] = norm[c];
                b[c] = norm[c] * psi[c];
            } else if (type[c] == 1) {
                const scalar f = factor[c];
                scalar sw = 0;
                for (label k = offs[c]; k < offs[c + 1]; ++k) sw += norm[c] * f * w[k];
                d[c] = d[c] * (scalar(1) - f) + sw;
                b[c] *= scalar(1) - f;
            }
        });
}

// Couplings with a rotation (rotational cyclic/AMI), component d of a
// segregated solve, as OpenFOAM's solveSegregated: the coupling keeps only
// R_dd times the neighbour's own component implicitly; the cross terms
// sum_{m != d} R_dm x_m of the current solution go to the source.
template <class T>
void rotatedCouplingSource(const linalg::LduMatrixView A, const GhostView gv, const T* psi, int d, scalar* b) {
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const label e = A.addr.rowEntries[k];
                const label j = A.addr.rowCols[k];
                if (!A.addr.isInterfaceEntry(e)) continue;
                const label t = gv.transform[e - A.addr.nFaces];
                if (t < 0) continue;
                const Tensor& R = gv.transforms[t];
                scalar cross = 0;
                if (j < A.addr.nCells) {
                    for (int m = 0; m < FieldTraits<T>::nComponents; ++m) {
                        if (m != d) cross += R[3 * d + m] * FieldTraits<T>::cmpt(psi[j], m);
                    }
                } else {
                    // Halo column (split cyclicAMI): the ghost holds R (sum
                    // w x), so the interpolated x is R^T times it.
                    for (int m = 0; m < FieldTraits<T>::nComponents; ++m) {
                        if (m == d) continue;
                        scalar xm = 0;
                        for (int q = 0; q < FieldTraits<T>::nComponents; ++q)
                            xm += R[3 * q + m] * FieldTraits<T>::cmpt(psi[j], q);
                        cross += R[3 * d + m] * xm;
                    }
                }
                s += A.rowCoeff(k) * cross;
            }
            b[c] -= s;
        });
}

// Interface coefficients of rotated couplings scaled by R_dd (from the
// unscaled copy u0).
inline void scaleRotatedCoefficients(label nFaces, const GhostView gv, const scalar* u0, scalar* u, int d) {
    parallel_for(
        gv.nGhosts, VELA_LAMBDA(label g) {
            const label t = gv.transform[g];
            u[nFaces + g] = t < 0 ? u0[nFaces + g] : u0[nFaces + g] * gv.transforms[t][4 * d];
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
                const label e = A.addr.rowEntries[k];
                if (A.addr.isInterfaceEntry(e)) continue;  // coupled faces below, once each
                const scalar a = A.offDiag(e);
                sumOff += a < 0 ? -a : a;
            }
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces - v.m.nGhosts && fc < v.m.nInternalFaces) {
                    const scalar a = A.upper[fc];  // coupled face: coefficient index = face index
                    sumOff += a < 0 ? -a : a;
                }
            }
            // Non-coupled boundaries: the maximum-magnitude diagonal
            // contribution is added for the dominance check, and the
            // smallest component removed again after relaxing (OpenFOAM).
            scalar bMax = 0, bMin = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces) {
                    const label bf = fc - v.m.nInternalFaces;
                    bMax += v.boundaryActive[bf] * cmptMaxMag(ic[bf]);
                    bMin += v.boundaryActive[bf] * cmptMin(ic[bf]);
                }
            }
            scalar Dn = D0 + bMax;
            const scalar magD = Dn < 0 ? -Dn : Dn;
            Dn = magD > sumOff ? magD : sumOff;
            Dn /= alpha;
            Dn -= bMin;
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
                const label e = A.addr.rowEntries[k];
                if (A.addr.isInterfaceEntry(e)) continue;
                h -= A.offDiag(e) * psi[A.addr.rowCols[k]];
            }
            // Coupled faces with the neighbour value as seen from this side
            // (the ghost: weighted and transformed), as OpenFOAM's
            // addBoundarySource with patchNeighbourField.
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces - v.m.nGhosts && fc < v.m.nInternalFaces) {
                    h -= A.upper[fc] * psi[v.m.neighbour[fc]];
                }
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
        v.nActiveFaces, VELA_LAMBDA(label f) {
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
      A_(psi.context().ldu(), linalg::LduMatrix::Unset{}),
      source_(psi.context().nCells()),
      internalCoeffs_(psi.context().nBoundaryFaces()),
      boundaryCoeffs_(psi.context().nBoundaryFaces()) {
    // As OpenFOAM's fvMatrix constructor: boundary coefficients are brought
    // up to date before any operator reads them.
    psi.updateCoeffs();
    // diag, upper, source and the active boundary coefficients zeroed in
    // one kernel.
    detail::scaleMatrix(arrays(), 0, true);
}

template <class T>
detail::FvMatrixArrays<T> FvMatrix<T>::arrays() {
    detail::FvMatrixArrays<T> m;
    m.diag = A_.diag().data();
    m.nDiag = A_.diag().size();
    const Span<scalar> u = A_.upper();
    m.upper = u.data();
    m.nUpper = u.size();
    if (A_.asymmetric()) m.lower = A_.lower().data();
    m.source = source_.data();
    m.nSource = source_.size();
    m.ic = internalCoeffs_.data();
    m.bc = boundaryCoeffs_.data();
    const FvView v = context().view();
    m.nBoundary = v.nActiveBoundaryFaces;
    if (faceFluxCorrection_) {
        m.corr = faceFluxCorrection_->data();
        m.nCorr = v.nActiveFaces;
    }
    return m;
}

template <class T>
Array<T>& FvMatrix<T>::faceFluxCorrection() {
    if (!faceFluxCorrection_) {
        faceFluxCorrection_ = std::make_unique<Array<T>>(context().nFaces());
        fillT(*faceFluxCorrection_, FieldTraits<T>::uniform(0), context().view().nActiveFaces);
    }
    return *faceFluxCorrection_;
}

template <class T>
void FvMatrix<T>::axpy(scalar a, const FvMatrix& o) {
    if (o.A_.asymmetric() && !A_.asymmetric()) A_.lower();  // becomes asymmetric
    if (o.faceFluxCorrection_) faceFluxCorrection();
    detail::FvMatrixArrays<T> y = arrays();
    detail::ConstMatrixArrays<T> x;
    x.diag = o.A_.diag().data();
    x.upper = o.A_.upper().data();
    x.lower = o.A_.lower().data();  // aliases upper when o is symmetric
    x.source = o.source_.data();
    x.ic = o.internalCoeffs_.data();
    x.bc = o.boundaryCoeffs_.data();
    if (o.faceFluxCorrection_) {
        x.corr = o.faceFluxCorrection_->data();
    } else {
        y.corr = nullptr;
    }
    detail::axpyMatrix(y, a, x);
}

template <class T>
FvMatrix<T>& FvMatrix<T>::operator+=(const FvMatrix& o) {
    if (o.psi_ != psi_) throw std::runtime_error("FvMatrix: adding equations for different fields");
    axpy(1, o);
    return *this;
}

template <class T>
FvMatrix<T>& FvMatrix<T>::operator-=(const FvMatrix& o) {
    if (o.psi_ != psi_) throw std::runtime_error("FvMatrix: subtracting equations for different fields");
    axpy(-1, o);
    return *this;
}

template <class T>
void FvMatrix<T>::negate() {
    detail::scaleMatrix(arrays(), -1, false);
}

template <class T>
void FvMatrix<T>::scale(scalar a) {
    detail::scaleMatrix(arrays(), a, false);
}

template <class T>
void FvMatrix<T>::addSource(const Array<T>& su, scalar coeff) {
    addVolSource(context().view(), source_.data(), su.data(), coeff);
}

// a * b rounded on its own: the separate-matrix form these updates replace
// stored the product before adding it, so it must not be fused into a
// multiply-add (nvcc contracts a * b + c by default).
VELA_HD inline double mulRn(double a, double b) {
#if defined(__CUDA_ARCH__)
    return __dmul_rn(a, b);
#else
    return a * b;
#endif
}
VELA_HD inline float mulRn(float a, float b) {
#if defined(__CUDA_ARCH__)
    return __fmul_rn(a, b);
#else
    return a * b;
#endif
}
template <class T>
VELA_HD inline T mulRn(scalar a, const T& b) {
    T r = b;
    for (int d = 0; d < FieldTraits<T>::nComponents; ++d)
        FieldTraits<T>::setCmpt(r, d, mulRn(a, FieldTraits<T>::cmpt(b, d)));
    return r;
}

template <class T>
void FvMatrix<T>::addSp(const Array<scalar>& sp) {
    const FvView v = context().view();
    scalar* d = A_.diag().data();
    const scalar* s = sp.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { d[c] += mulRn(s[c], v.m.V[c]); });
}

template <class T>
void FvMatrix<T>::addSuSp(const Array<scalar>& susp) {
    const FvView v = context().view();
    scalar* d = A_.diag().data();
    T* src = source_.data();
    const scalar* s = susp.data();
    const T* pi = psi_->internal().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar sc = s[c];
            d[c] += mulRn(V, sc > 0 ? sc : scalar(0));
            src[c] += mulRn(-(V * (sc < 0 ? sc : scalar(0))), pi[c]);
        });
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
    // source[c] += diag[c]*value; diag[c] += diag[c], in one kernel (no
    // host round trip). The product is rounded on its own, as the host
    // computation this replaces.
    scalar* d = A_.diag().data() + celli;
    T* s = source_.data() + celli;
    const scalar v = value;
    parallel_for(
        1, VELA_LAMBDA(label) {
            const scalar dc = *d;
            *s += FieldTraits<T>::uniform(mulRn(dc, v));
            *d = dc + dc;
        });
}

template <class T>
void FvMatrix<T>::setValues(const Array<scalar>& maskA, const Array<T>& valueA) {
    const FvView v = context().view();
    const scalar* mask = maskA.data();
    const T* val = valueA.data();
    T* psi = psi_->internal().data();
    T* src = source_.data();
    const scalar* D = A_.diag().data();
    {
        const linalg::LduMatrixView A = A_.view();
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) {
                if (mask[c] != 0) {
                    psi[c] = val[c];
                    src[c] = D[c] * val[c];
                    return;
                }
                T s = src[c];
                for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                    // Coupled-patch entries keep their coefficient, as in
                    // OpenFOAM (setValues eliminates internal faces only).
                    if (A.addr.isInterfaceEntry(A.addr.rowEntries[k])) continue;
                    const label n = A.addr.rowCols[k];
                    if (mask[n] != 0) s -= A.offDiag(A.addr.rowEntries[k]) * val[n];
                }
                src[c] = s;
            });
    }
    scalar* up = A_.upper().data();
    scalar* lo = A_.asymmetric() ? A_.lower().data() : nullptr;
    const label nTwoSided = A_.nFaces();
    parallel_for(
        v.m.nInternalFaces, VELA_LAMBDA(label f) {
            // Coupled faces (f >= nTwoSided): only the patch cell's own row
            // is eliminated (OpenFOAM zeroes the patch coefficients of
            // masked face cells); the ghost side has no row.
            const bool coupledFace = f >= nTwoSided;
            if (mask[v.m.owner[f]] != 0 || (!coupledFace && mask[v.m.neighbour[f]] != 0)) {
                up[f] = 0;
                if (lo) lo[f] = 0;
            }
        });
    T* ic = internalCoeffs_.data();
    T* bc = boundaryCoeffs_.data();
    const T z = FieldTraits<T>::uniform(0);
    parallel_for(
        v.nActiveBoundaryFaces, VELA_LAMBDA(label b) {
            if (mask[v.m.owner[v.m.nInternalFaces + b]] != 0) {
                ic[b] = z;
                bc[b] = z;
            }
        });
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
    if (const Overset* ov = ctx.overset()) {
        for (label i = 0; i < psi_->nPatches(); ++i) {
            if (psi_->patchField(i).type() == "overset") return solveOverset(solver, su, *ov);
        }
    }
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    std::vector<linalg::SolverPerformance> perfs;

    Array<scalar> diag0(n);
    linalg::copy(diag0.span(), A_.diag());

    constexpr int nc = FieldTraits<T>::nComponents;
    static const char* names3[] = {"x", "y", "z"};
    static const char* names6[] = {"xx", "xy", "xz", "yy", "yz", "zz"};
    const char* const* names = nc == 6 ? names6 : names3;
    if constexpr (nc == 1) {
        Array<scalar> x(n), b(n);
        componentSystem(v, diag0.data(), source_.data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
                        su ? su->data() : nullptr, 0, A_.diag().data(), b.data());
        extractComponent(psi_->internal().data(), x.data(), n, 0);
        linalg::SolverPerformance perf = solver.solve(A_, x.span(), b.cspan());
        perf.fieldName = psi_->name();
        insertComponent(psi_->internal().data(), x.data(), n, 0);
        perfs.push_back(perf);
    } else {
        // All solved components at once: they share the off-diagonal
        // coefficients, so the solver can sweep them in the same kernels.
        std::vector<int> dirs;
        // OpenFOAM validComponents: vectors skip the empty directions;
        // symmTensors skip the components whose two directions differ in
        // being solved (sqr(solutionD) < 0), e.g. xz and yz in x-y 2-D.
        static const int symmI[] = {0, 0, 0, 1, 1, 2}, symmJ[] = {0, 1, 2, 1, 2, 2};
        for (int d = 0; d < nc; ++d) {
            if (nc == 3 && !ctx.solveDirection(d)) continue;
            if (nc == 6 && ctx.solveDirection(symmI[d]) != ctx.solveDirection(symmJ[d])) continue;
            dirs.push_back(d);
        }
        std::vector<Array<scalar>> xs, bs, ds;
        std::vector<Span<scalar>> xsp;
        std::vector<Span<const scalar>> bsp, dsp;
        for (int d : dirs) {
            xs.emplace_back(n);
            bs.emplace_back(n);
            ds.emplace_back(n);
            componentSystem(v, diag0.data(), source_.data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
                            su ? su->data() : nullptr, d, ds.back().data(), bs.back().data());
            extractComponent(psi_->internal().data(), xs.back().data(), n, d);
        }
        for (std::size_t k = 0; k < dirs.size(); ++k) {
            xsp.push_back(xs[k].span());
            bsp.push_back(bs[k].cspan());
            dsp.push_back(ds[k].cspan());
        }
        std::vector<linalg::SolverPerformance> res;
        const FvMesh& mesh = ctx.mesh();
        if (mesh.couplings().transforms.empty()) {
            res = solver.solveComponents(A_, dsp, xsp, bsp);
        } else {
            // Rotated couplings: the components see different coupling
            // coefficients, so they are solved one at a time.
            if constexpr (nc != 3) {
                throw std::logic_error("FvMatrix: rotational couplings are only implemented for vector equations");
            } else {
                psi_->updateGhosts();
                const GhostView gv = mesh.ghostView();
                const label nF = A_.nFaces();
                Array<scalar> u0(A_.upper().size());
                linalg::copy(u0.span(), std::as_const(A_).upper());
                // Sources first, from the unscaled coefficients.
                for (std::size_t k = 0; k < dirs.size(); ++k) {
                    rotatedCouplingSource(std::as_const(A_).view(), gv, psi_->internal().data(), dirs[k], bs[k].data());
                }
                for (std::size_t k = 0; k < dirs.size(); ++k) {
                    const int d = dirs[k];
                    scaleRotatedCoefficients(nF, gv, u0.data(), A_.upper().data(), d);
                    auto r = solver.solveComponents(A_, {dsp[k]}, {xsp[k]}, {bsp[k]});
                    res.push_back(r.at(0));
                }
                linalg::copy(A_.upper(), u0.cspan());
            }
        }
        for (std::size_t k = 0; k < dirs.size(); ++k) {
            res[k].fieldName = psi_->name() + names[dirs[k]];
            insertComponent(psi_->internal().data(), xs[k].data(), n, dirs[k]);
            perfs.push_back(res[k]);
        }
    }
    linalg::copy(A_.diag(), diag0.cspan());
    psi_->correctBoundaryConditions();
    return perfs;
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solveOverset(linalg::LinearSolver& solver, const Array<T>* su,
                                                                 const Overset& ov) {
    const FvContext& ctx = context();
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    if (ov.nBaseCoeffs() != A_.nFaces()) {
        throw std::logic_error("FvMatrix: overset solve with coupled patches is not supported");
    }
    Array<scalar> norm(n);
    oversetNorm(v, A_.diag().data(), internalCoeffs_.data(), norm.data());
    {
        const std::vector<scalar> h = norm.toHost();
        for (scalar x : h) {
            if (x * x < scalar(1e-30)) {
                throw std::runtime_error("overset solve of " + psi_->name() +
                                         ": a zero diagonal (OpenFOAM extrapolates it from the neighbours; not "
                                         "supported yet)");
            }
        }
    }
    const linalg::LduAddressing& ext = ov.extendedAddressing();
    linalg::LduMatrix M(ext);
    {
        const linalg::LduAddressingView av = ext.view();
        Span<scalar> u = M.upper();
        Span<scalar> l = M.lower();
        oversetOffDiag(A_.nFaces(), av.lowerAddr, av.upperAddr, std::as_const(A_).upper().data(),
                       std::as_const(A_).lower().data(), ov.cellTypes().data(), ov.factor().data(), u.data(),
                       l.data());
        oversetDonorCoeffs(ov.stencilCells().size(), ov.nBaseCoeffs(), ov.entryRows().data(), norm.data(),
                           ov.factor().data(), ov.stencilWeights().data(), u.data(), l.data());
    }

    constexpr int nc = FieldTraits<T>::nComponents;
    if constexpr (nc != 1 && nc != 3) {
        throw std::runtime_error("overset solve of " + psi_->name() + ": only scalar and vector fields");
    }
    static const char* names3[] = {"x", "y", "z"};
    std::vector<int> dirs;
    for (int d = 0; d < nc; ++d) {
        if (nc == 3 && !ctx.solveDirection(d)) continue;
        dirs.push_back(d);
    }
    std::vector<Array<scalar>> xs, bs, ds;
    for (int d : dirs) {
        xs.emplace_back(n);
        bs.emplace_back(n);
        ds.emplace_back(n);
        componentSystem(v, A_.diag().data(), source_.data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
                        su ? su->data() : nullptr, d, ds.back().data(), bs.back().data());
        extractComponent(psi_->internal().data(), xs.back().data(), n, d);
        oversetRows(n, ov.cellTypes().data(), ov.factor().data(), ov.stencilOffsets().data(),
                    ov.stencilWeights().data(), norm.data(), xs.back().data(), ds.back().data(), bs.back().data());
    }
    std::vector<linalg::SolverPerformance> perfs;
    for (std::size_t k = 0; k < dirs.size(); ++k) {
        linalg::copy(M.diag(), ds[k].cspan());
        linalg::SolverPerformance perf = solver.solve(M, xs[k].span(), bs[k].cspan());
        perf.fieldName = nc == 1 ? psi_->name() : psi_->name() + names3[dirs[k] % 3];
        insertComponent(psi_->internal().data(), xs[k].data(), n, dirs[k]);
        perfs.push_back(perf);
    }
    ov.setSolving(true);
    psi_->correctBoundaryConditions();
    ov.setSolving(false);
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
    psi_->updateGhosts();
    Array<T> out(context().nCells());
    HKernel(context().view(), A_.view(), psi_->internal().data(), source_.data(), internalCoeffs_.data(),
            boundaryCoeffs_.data(), out.data());
    if constexpr (std::is_same_v<T, Vec3>) {
        // Components in empty directions are zero (OpenFOAM fvMatrix::H
        // replaces them), so round-off there cannot grow in 2D cases.
        const bool sx = context().solveDirection(0), sy = context().solveDirection(1), sz = context().solveDirection(2);
        if (!(sx && sy && sz)) {
            Vec3* o = out.data();
            parallel_for(
                out.size(), VELA_LAMBDA(label c) {
                    if (!sx) o[c].x = 0;
                    if (!sy) o[c].y = 0;
                    if (!sz) o[c].z = 0;
                });
        }
    }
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
                const label e = A.addr.rowEntries[k];
                if (!A.addr.isInterfaceEntry(e)) s -= A.offDiag(e);
            }
            // Coupled faces once each, untransformed (OpenFOAM H1).
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces - v.m.nGhosts && fc < v.m.nInternalFaces) s -= A.upper[fc];
            }
            po[c] = s / v.m.V[c];
        });
    return out;
}

template <class T>
SurfaceField<T> FvMatrix<T>::flux() const {
    psi_->updateGhosts();
    SurfaceField<T> out(context(), "flux(" + psi_->name() + ")");
    fluxKernel(context().view(), A_.view(), psi_->internal().data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
               faceFluxCorrection_ ? faceFluxCorrection_->data() : nullptr, out.values().data());
    return out;
}

template class FvMatrix<scalar>;
template class FvMatrix<Vec3>;
template class FvMatrix<SymmTensor>;

}  // namespace vela::fv
