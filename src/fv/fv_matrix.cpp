// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <set>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>

#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/parallel/comm.hpp"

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
// OpenFOAM selects the linear solver by the matrix kind (lduMatrix::solver::
// New): a matrix with off-diagonal coefficients that is symmetric only takes
// the symmetric table (no DILU, no PBiCG), an asymmetric one the asymmetric
// table. Checked once per field and kind.
// OpenFOAM solves a field with an overset patch through
// oversetFvMeshBase::solveOverset, whose addInterpolation makes the matrix
// asymmetric (other fields of an overset mesh, such as cellDisplacement,
// are solved as they are).
template <class T>
bool hasOversetPatch(const VolField<T>& psi) {
    // (pcorr: OpenFOAM's overset solvers give it overset patches where p
    // has them; Vela's pcorr is zero-gradient there.)
    const bool pcorr = psi.name().rfind("pcorr", 0) == 0;
    for (label i = 0; i < static_cast<label>(psi.context().patches().size()); ++i)
        if (psi.context().patches()[i].type == "overset" && (pcorr || psi.patchField(i).type() == "overset"))
            return true;
    return false;
}

// On an overset mesh OpenFOAM solves through oversetFvMeshBase::solveOverset,
// whose addInterpolation makes every matrix asymmetric.
void checkSolverKind(const linalg::SolverControls& c, const linalg::LduMatrix& A, const std::string& field,
                     bool overset) {
    // Once per field and solver entry. The key holds nothing a process
    // knows on its own (a decomposed matrix can be asymmetric on one
    // process only), so that every process makes the same reductions.
    static std::set<std::string> done;
    const std::string key =
        field + "/" + c.solver + "/" + c.dictSolver + "/" + c.dictPreconditioner + "/" + c.dictSmoother;
    if (!done.insert(key).second) return;
    const Span<const scalar> u = A.upper();
    const Span<const scalar> l = A.lower();
    const scalar* pu = u.data();
    const scalar* pl = l.data();
    const scalar any = parallel_sum_global<scalar>(
        A.nFaces(), VELA_LAMBDA(label f) { return (pu[f] != 0 || pl[f] != 0) ? scalar(1) : scalar(0); });
    const bool asymmetric = overset || parallel::max(A.asymmetric() ? scalar(1) : scalar(0)) > 0;
    if (any == 0 && !overset) return;  // OpenFOAM's diagonal matrix: diagonalSolver
    linalg::checkMatrixKind(c, asymmetric, field);
}
}  // namespace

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
// OpenFOAM's lduMatrix::solver::New: PCG, PPCG and PPCR are solvers for
// symmetric matrices, and an asymmetric equation (a convection term) is
// refused with them. Checked on the coefficients (VelaCFD may keep a lower
// triangle equal to the upper one), only for those solvers.
void checkSymmetricSolver(const linalg::SolverControls& c, const linalg::LduMatrix& A, const std::string& field) {
    if (c.solver != "PCG" && c.solver != "PPCG" && c.solver != "PPCR") return;
    if (A.symmetric()) return;
    const scalar* lo = A.lower().data();
    const scalar* up = A.upper().data();
    scalar asym = parallel_max<scalar>(
        A.nFaces(), VELA_LAMBDA(label f) { return lo[f] != up[f] ? scalar(1) : scalar(0); }, scalar(0));
    globalSumInPlace(&asym);  // every process decides the same
    if (asym > 0)
        io::refuse("fvSolution", "solvers/" + field + ": " + c.solver +
                                     " is a solver for symmetric matrices, and the " + field +
                                     " equation is asymmetric (OpenFOAM refuses it too; use PBiCGStab, PBiCG, "
                                     "smoothSolver or GAMG)");
}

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

// norm = diag + the boundary's diagonal coefficients, summed component by
// component (OpenFOAM's normalisation: components outer, then the patches).
template <class T>
void oversetNorm(const FvView v, const scalar* diag0, const T* ic, scalar* norm) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = diag0[c];
            for (int d = 0; d < FieldTraits<T>::nComponents; ++d) {
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label fc = v.m.cellFaces[k];
                    if (fc < v.m.nInternalFaces) continue;
                    const label bf = fc - v.m.nInternalFaces;
                    if (v.boundaryActive[bf] == 0) continue;
                    s += FieldTraits<T>::cmpt(ic[bf], Word<int>{d});
                }
            }
            norm[c] = s;
        });
}

// Base faces into the extended addressing: rows of interpolated cells
// scaled by 1 - f, hole rows zero (the extra faces start at zero).
void oversetOffDiag(label nFaces, const label* lowerAddr, const label* upperAddr, const label* faceMap,
                    const scalar* u0, const scalar* l0, const label* type, const scalar* factor, scalar* u, scalar* l) {
    parallel_for(
        nFaces, VELA_LAMBDA(label f) {
            const label o = lowerAddr[f], nb = upperAddr[f];
            scalar uu = u0[f], ll = l0[f];
            if (type[nb] == 1) ll *= scalar(1) - factor[nb];
            if (type[o] == 1) uu *= scalar(1) - factor[o];
            if (type[o] == 2) uu = 0;
            if (type[nb] == 2) ll = 0;
            u[faceMap[f]] = uu;
            l[faceMap[f]] = ll;
        });
}

// Interface (processor) coefficients into the extended addressing: as the
// base faces, rows of interpolated cells scaled by 1 - f, hole rows zero
// (OpenFOAM scales the processor patches' internal and boundary
// coefficients of those cells).
void oversetIfCoeffs(label nIf, label baseFaces, label extFaces, const label* rows, const scalar* u0, const scalar* l0,
                     const label* type, const scalar* factor, scalar* u, scalar* l) {
    parallel_for(
        nIf, VELA_LAMBDA(label i) {
            const label c = rows[i];
            scalar sc = 1;
            if (type[c] == 1) sc = scalar(1) - factor[c];
            if (type[c] == 2) sc = 0;
            u[extFaces + i] = u0[baseFaces + i] * sc;
            l[extFaces + i] = l0[baseFaces + i];
        });
}

// The interpolated rows: diag (1 - f) + sum_k norm f w_k in stencil order,
// the donor coefficients -norm f w_k on the acceptor's side of their face.
void oversetInterpRows(label nI, const label* cells, const label* offs, const scalar* w, const label* entryFace,
                       const label* entryUpper, const scalar* norm, const scalar* factor, scalar* d, scalar* u,
                       scalar* l) {
    parallel_for(
        nI, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar f = factor[c];
            scalar dc = d[c] * (scalar(1) - f);
            for (label k = offs[c]; k < offs[c + 1]; ++k) {
                const scalar s = norm[c] * f * w[k];
                dc += s;
                if (entryUpper[k])
                    u[entryFace[k]] += -s;
                else
                    l[entryFace[k]] += -s;
            }
            d[c] = dc;
        });
}

// Diagonal (before the boundary's), source (with V su), and boundary
// coefficients of the overset rows: holes norm psi = norm psi_old and no
// boundary coefficients; interpolated rows scaled by 1 - f.
template <class T>
void oversetRowsAndBoundary(const FvView v, const label* type, const scalar* factor, const scalar* norm, const T* psi,
                            const T* source, const T* su, const T* ic, const T* bc, scalar* d, T* src, T* icM, T* bcM) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            T b = source[c];
            if (su) b = b + v.m.V[c] * su[c];
            scalar sc = 1;
            if (type[c] == 2) {
                d[c] = norm[c];
                b = norm[c] * psi[c];
                sc = 0;
            } else if (type[c] == 1) {
                sc = scalar(1) - factor[c];
                b = b * sc;
            }
            src[c] = b;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc < v.m.nInternalFaces) continue;
                const label bf = fc - v.m.nInternalFaces;
                icM[bf] = type[c] == 0 ? ic[bf] : ic[bf] * sc;
                bcM[bf] = type[c] == 0 ? bc[bf] : bc[bf] * sc;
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

// Couplings whose donors carry their own rotation (v2412 cyclicPeriodicAMI
// with a rotational periodic patch, GhostView::donorTransform), component d
// of a segregated solve: OpenFOAM's source holds the coupling with the
// rotated interpolation of the current solution (addBoundarySource), less
// the plain one that the component's interface adds back implicitly.
template <class T>
void donorRotatedCouplingSource(const linalg::LduMatrixView A, const GhostView gv, const T* psi, int d, scalar* b) {
    parallel_for(
        A.addr.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const label e = A.addr.rowEntries[k];
                if (!A.addr.isInterfaceEntry(e)) continue;
                // Each ghost once (its donors are entries of this row).
                bool seen = false;
                for (label q = A.addr.rowOffsets[c]; q < k; ++q) seen = seen || A.addr.rowEntries[q] == e;
                if (seen) continue;
                const label g = e - A.addr.nFaces;
                scalar extra = 0;
                for (label m = gv.donorOffsets[g]; m < gv.donorOffsets[g + 1]; ++m) {
                    const label t = gv.donorTransform[m];
                    if (t < 0) continue;
                    const T x = psi[gv.donorCells[m]];
                    const T rx = transform(gv.transforms[t], x);
                    extra += gv.donorWeights[m] * (FieldTraits<T>::cmpt(rx, d) - FieldTraits<T>::cmpt(x, d));
                }
                s += A.offDiag(e) * extra;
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
                 scalar alpha, const scalar* coupledOff) {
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
                    // v2412 overset patches are coupled: their boundary
                    // coefficient (that of the zero neighbour, the
                    // diagonal's magnitude) counts as off-diagonal.
                    if (coupledOff && coupledOff[bf] != 0) {
                        const scalar a = FieldTraits<T>::cmpt(ic[bf], 0);
                        sumOff += a < 0 ? -a : a;
                    }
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

// b -= upper*(stale - fresh) of component d across the processor faces
// (the coupled source a segregated vector solve keeps after a topology
// change of a decomposed run).
template <class T>
void staleCoupledSource(const FvView v, label n, int d, const T* st, const T* fr, const scalar* up, scalar* b,
                        const label* type = nullptr, const scalar* factor = nullptr) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            // Overset rows (OpenFOAM addInterpolation): the processor
            // coefficients of interpolated rows are scaled by 1 - f, those
            // of hole rows are zero.
            if (type && type[c] == 2) return;
            const scalar sc = type && type[c] == 1 ? scalar(1) - factor[c] : scalar(1);
            scalar s = 0;
            for (label j = v.m.cellFaceOffsets[c]; j < v.m.cellFaceOffsets[c + 1]; ++j) {
                const label fc = v.m.cellFaces[j];
                if (fc < v.m.nInternalFaces - v.m.nGhosts || fc >= v.m.nInternalFaces) continue;
                const label nb = v.m.neighbour[fc];
                const scalar ds = d == 0 ? st[nb].x - fr[nb].x : d == 1 ? st[nb].y - fr[nb].y : st[nb].z - fr[nb].z;
                s -= up[fc] * ds;
            }
            b[c] += sc * s;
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

namespace {
thread_local bool noFaceFluxCorrection = false;
}
NoFaceFluxCorrection::NoFaceFluxCorrection() noexcept : previous_(noFaceFluxCorrection) {
    noFaceFluxCorrection = true;
}
NoFaceFluxCorrection::~NoFaceFluxCorrection() { noFaceFluxCorrection = previous_; }
bool NoFaceFluxCorrection::active() noexcept { return noFaceFluxCorrection; }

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
    Array<scalar> coupledOff;
    if (io::esiSince(2212) && context().overset()) {
        for (label i = 0; i < psi_->nPatches(); ++i) {
            const PatchField<T>& pf = psi_->patchField(i);
            if (pf.size() == 0 || pf.type() != "overset") continue;
            if (coupledOff.size() == 0) {
                coupledOff = Array<scalar>(context().nBoundaryFaces());
                scalar* z = coupledOff.data();
                parallel_for(coupledOff.size(), VELA_LAMBDA(label k) { z[k] = 0; });
            }
            scalar* c = coupledOff.data() + pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { c[k] = 1; });
        }
    }
    relaxKernel(context().view(), A_.view(), A_.diag().data(), source_.data(), psi_->internal().data(),
                internalCoeffs_.data(), alpha, coupledOff.size() ? coupledOff.data() : nullptr);
}

template <class T>
void FvMatrix<T>::setReference(label celli, scalar value) {
    if (celli < 0 || celli >= context().nCells()) return;
    // source[c] += diag[c]*value; diag[c] += diag[c], in one kernel (no
    // host round trip). The product is rounded on its own, as the host
    // computation this replaces.
    // OpenFOAM's diagonal here excludes the coupled patches' internal
    // coefficients (added at the solve), which this matrix holds in its
    // diagonal: take them out again (minus the interface entries of the
    // row, whose weights sum to one). With a symmetric matrix the solution
    // does not depend on it; with non-conforming cyclicAMI faces the
    // level of p does.
    scalar* d = A_.diag().data() + celli;
    T* s = source_.data() + celli;
    const scalar v = value;
    const linalg::LduMatrixView A = A_.view();
    parallel_for(
        1, VELA_LAMBDA(label) {
            scalar dc = *d;
            const scalar full = dc;
            for (label k = A.addr.rowOffsets[celli]; k < A.addr.rowOffsets[celli + 1]; ++k) {
                if (A.addr.isInterfaceEntry(A.addr.rowEntries[k])) dc += A.rowCoeff(k);
            }
            *s += FieldTraits<T>::uniform(mulRn(dc, v));
            *d = full + dc;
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
void FvMatrix<T>::setValuesFraction(const Array<scalar>& fractionA, const Array<T>& valueA, scalar alpha,
                                    const scalar* ddtDiag) {
    const FvView v = context().view();
    const label nc = v.m.nCells;
    const scalar rootSmall = std::sqrt(std::numeric_limits<double>::epsilon());
    const scalar* fr = fractionA.data();
    const T* val = valueA.data();
    const scalar* dd = ddtDiag;
    T* psi = psi_->internal().data();
    T* src = source_.data();
    scalar* D = A_.diag().data();
    const scalar* lo = A_.asymmetric() ? A_.lower().data() : A_.upper().data();
    Array<scalar> fullA(nc);
    scalar* full = fullA.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar f = fr[c];
            full[c] = (1 - rootSmall < f && f < 1 + rootSmall) ? scalar(1) : scalar(0);
            if (full[c] != 0 || (-rootSmall < f && f < rootSmall)) return;
            // Coupled faces of the cell: their diagonal share is minus the
            // face's lower coefficient (see LduMatrix::negSumDiag).
            scalar Dc = D[c];
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces - v.m.nGhosts && fc < v.m.nInternalFaces) Dc += lo[fc];
            }
            scalar ddt = 0;
            if (alpha > 0) ddt += (1 - alpha) * Dc;
            if (dd) ddt += dd[c];
            psi[c] = (1 - f) * psi[c] + f * val[c];
            const scalar coeff = f / (1 - f) * (Dc - ddt);
            D[c] += coeff;
            src[c] += coeff * val[c];
        });
    Array<T> psiCopy(nc);
    mem::copyBackendToBackend(psiCopy.data(), psi, sizeof(T) * static_cast<std::size_t>(nc));
    setValues(fullA, psiCopy);
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(const linalg::SolverControls& controls) {
    auto solver = linalg::makeSolver(controls);
    return solve(*solver);
}

namespace {
// A residual that is not a number means the solution has diverged: OpenFOAM
// stops there (FOAM_SIGFPE traps the first invalid operation). Carrying on
// writes NaN fields from a run that ends normally, so stop as well.
std::vector<linalg::SolverPerformance> stopIfNotFinite(std::vector<linalg::SolverPerformance> perfs) {
    for (const auto& p : perfs) {
        if (std::isfinite(static_cast<double>(p.initialResidual)) && std::isfinite(static_cast<double>(p.finalResidual)))
            continue;
        throw std::runtime_error(p.str(6) +
                                 ": the residual is not a number, so the solution has diverged (OpenFOAM stops here "
                                 "too, with a floating-point exception)");
    }
    return perfs;
}
}  // namespace

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(linalg::LinearSolver& solver) {
    return stopIfNotFinite(solveImpl(solver, nullptr));
}

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solve(linalg::LinearSolver& solver, const Array<T>& su) {
    return stopIfNotFinite(solveImpl(solver, &su));
}

// v1912 lduMatrix::setResidualField(initial = true): GAMG and PBiCGStab
// hand b - A x of their start vector to "initialResidual:<field>" while the
// solution control's firstIteration flag is set (the other solvers pass
// initial = false, which a mesh with solution data never stores). In v2412
// smoothSolver, PCG and PBiCG pass initial = true as well.
template <class T>
void FvMatrix<T>::storeInitialResidual(const linalg::LinearSolver& solver, const Array<scalar>& x,
                                       const Array<scalar>& b, const std::string& name, const scalar* diag) const {
    FieldRegistry& reg = context().registry();
    if (!reg.hasResidualFields()) return;
    std::vector<scalar>* out = reg.residualField("initialResidual:" + (name.empty() ? psi_->name() : name));
    if (!out) return;
    const std::string& s = solver.controls().dictSolver;
    // (smoothSolver, PCG and PBiCG since v2106, FPCG since v2306)
    const bool sets = s == "GAMG" || s == "PBiCGStab" ||
                      (io::esiSince(2106) && (s == "smoothSolver" || s == "PCG" || s == "PBiCG")) ||
                      (io::esiSince(2306) && s == "FPCG");
    if (!sets || !reg.firstIteration()) return;
    const label n = context().nCells();
    Array<scalar> ax(n);
    A_.Amul(ax.span(), x.cspan());
    scalar* pa = ax.data();
    const scalar* pb = b.data();
    const scalar* px = x.data();
    const scalar* d0 = std::as_const(A_).diag().data();
    if (diag) {
        // A_ holds another diagonal: swap in the component's.
        parallel_for(n, VELA_LAMBDA(label c) { pa[c] = pb[c] - (pa[c] + (diag[c] - d0[c]) * px[c]); });
    } else {
        parallel_for(n, VELA_LAMBDA(label c) { pa[c] = pb[c] - pa[c]; });
    }
    *out = ax.toHost();
}

namespace {

// OpenFOAM v2412 cyclicAMI `useImplicit` (lduPrimitiveMeshAssembly with
// cyclicAMIFvPatchField::manipulateMatrix): every overlap of an owner-side
// (source) face i with a target face j becomes a matrix face between their
// cells with coefficient w_ij a_i (a_i the source face's coefficient), in
// both rows, and the two patches leave the interfaces. The source rows are
// those of the explicit coupling; the target rows take the source sides'
// coefficients, so the equation is conservative across the interface.
struct ImplicitAmi {
    // Per overlap: source and target ghosts (coupled faces), cells and
    // the face coefficient w_ij a_i.
    std::vector<label> srcGhost, tgtGhost, srcCell, tgtCell;
    std::vector<scalar> a;
    std::vector<char> implicitGhost;  // per ghost: on an implicit patch
    bool empty() const { return a.empty(); }
};

template <class T>
ImplicitAmi implicitAmiPairs(const VolField<T>& psi, const linalg::LduMatrix& A) {
    ImplicitAmi out;
    if constexpr (!std::is_same_v<T, scalar>) {
        return out;
    } else {
        const FvContext& ctx = psi.context();
        const FvMesh& mesh = ctx.mesh();
        const Couplings& cp = mesh.couplings();
        const auto& patches = mesh.patches();
        std::vector<char> implicitPatch(patches.size(), 0);
        bool any = false;
        for (label i = 0; i < psi.nPatches(); ++i) {
            const auto* f = dynamic_cast<const CoupledPatchField<scalar>*>(&psi.patchField(i));
            if (f && f->useImplicit()) implicitPatch[static_cast<std::size_t>(i)] = 1, any = true;
        }
        if (!any) return out;
        if (dist::active())
            io::refuse("useImplicit", "field " + psi.name() + ": cyclicAMI useImplicit true in a decomposed run");
        out.implicitGhost.assign(static_cast<std::size_t>(cp.nGhosts), 0);
        const std::vector<scalar> up = [&] {
            Array<scalar> u(A.addressing().nCoeffs());
            linalg::copy(u.span(), A.upper());
            return u.toHost();
        }();
        const label nTwo = A.nFaces();
        const label nPolyIn = mesh.nPolyInternalFaces();
        if (nTwo != nPolyIn) throw std::logic_error("useImplicit: unexpected coupled face numbering");
        std::unordered_map<label, label> ghostOfFace;  // polyMesh face -> ghost
        for (label g = 0; g < cp.nGhosts; ++g) ghostOfFace[cp.ghostFace[static_cast<std::size_t>(g)]] = g;
        // The cell of each coupled face: the row of its interface entries.
        const linalg::InterfaceAddressing& ifc = A.addressing().interfaces();
        std::vector<label> ghostCell(static_cast<std::size_t>(cp.nGhosts), -1);
        for (std::size_t e = 0; e < ifc.row.size(); ++e)
            if (ifc.coeff[e] < cp.nGhosts) ghostCell[static_cast<std::size_t>(ifc.coeff[e])] = ifc.row[e];
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            if (!implicitPatch[pi]) continue;
            const Patch& p = patches[pi];
            label nbr = -1;
            for (std::size_t q = 0; q < patches.size(); ++q)
                if (patches[q].name == p.coupling.neighbourPatch) nbr = static_cast<label>(q);
            if (nbr < 0 || !implicitPatch[static_cast<std::size_t>(nbr)])
                io::refuse("useImplicit", "field " + psi.name() + ", patch " + p.name +
                                              ": useImplicit true on one side of the cyclicAMI pair only");
            const label g0 = cp.patchGhostStart[pi];
            for (label k = 0; k < p.size; ++k) out.implicitGhost[static_cast<std::size_t>(g0 + k)] = 1;
            if (static_cast<label>(pi) > nbr) continue;  // the owner (source) side makes the pairs
            const Patch& q = patches[static_cast<std::size_t>(nbr)];
            const label gq = cp.patchGhostStart[static_cast<std::size_t>(nbr)];
            for (label k = 0; k < p.size; ++k) {
                const label g = g0 + k;
                const scalar ai = up[static_cast<std::size_t>(nTwo + g)];
                const label cs = ghostCell[static_cast<std::size_t>(g)];
                for (label d = cp.donorOffsets[static_cast<std::size_t>(g)];
                     d < cp.donorOffsets[static_cast<std::size_t>(g) + 1]; ++d) {
                    const label tf = cp.donorFaces[static_cast<std::size_t>(d)];
                    if (tf < 0)
                        io::refuse("useImplicit", "patch " + p.name +
                                                      ": useImplicit true with faces below "
                                                      "lowWeightCorrection");
                    out.srcGhost.push_back(g);
                    const auto it = ghostOfFace.find(tf);
                    if (it == ghostOfFace.end() || it->second < gq || it->second >= gq + q.size)
                        throw std::logic_error("useImplicit: AMI donor face not on the neighbour patch");
                    out.tgtGhost.push_back(it->second);
                    out.srcCell.push_back(cs);
                    out.tgtCell.push_back(cp.donorCells[static_cast<std::size_t>(d)]);
                    out.a.push_back(cp.donorWeights[static_cast<std::size_t>(d)] * ai);
                }
            }
        }
        return out;
    }
}

// The solve of an equation with implicitly coupled cyclicAMI pairs: the
// matrix of v2412's assembly (the mesh's faces and one face per overlap,
// in upper-triangular order, which the preconditioners see), the
// remaining coupled patches as interfaces.
std::vector<linalg::SolverPerformance> solveImplicitAmi(FvMatrix<scalar>& M, linalg::LinearSolver& solver,
                                                        const Array<scalar>* su, const ImplicitAmi& im) {
    const FvContext& ctx = M.context();
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    const linalg::LduMatrix& A0 = std::as_const(M).ldu();
    if (A0.asymmetric())
        io::refuse("useImplicit", "field " + M.psi().name() +
                                      ": cyclicAMI useImplicit true in an asymmetric equation (laplacian-type "
                                      "equations only)");
    linalg::SolverControls controls = solver.controls();
    // PCG's GAMG preconditioner of small systems (VELA_PCG_GAMG) is not
    // used below gamgMinCells.
    if (controls.preconditioner == "GAMG" && !controls.smallMeshPreconditioner.empty() && n < controls.gamgMinCells)
        controls.preconditioner = controls.smallMeshPreconditioner;
    if (controls.solver == "GAMG" || controls.preconditioner == "GAMG")
        io::refuse("useImplicit", "field " + M.psi().name() + ": GAMG with cyclicAMI useImplicit true");
    const linalg::LduAddressing& a0 = A0.addressing();
    const label nTwo = a0.nFaces();
    // The system with the boundary coefficients (as the explicit solve).
    Array<scalar> dD(n), bD(n);
    componentSystem(v, A0.diag().data(), M.source().data(), M.internalCoeffs().data(), M.boundaryCoeffs().data(),
                    su ? su->data() : nullptr, 0, dD.data(), bD.data());
    std::vector<scalar> d = dD.toHost();
    const std::vector<scalar> up = [&] {
        Array<scalar> u(a0.nCoeffs());
        linalg::copy(u.span(), A0.upper());
        return u.toHost();
    }();
    // The explicit coupling of the implicit patches leaves the diagonal
    // (negSumDiag put -coefficient * share there) and the interfaces.
    const linalg::InterfaceAddressing& ifc = a0.interfaces();
    linalg::InterfaceAddressing keep;
    keep.nCoeffs = ifc.nCoeffs;
    for (std::size_t e = 0; e < ifc.row.size(); ++e) {
        const label g = ifc.coeff[e];
        const scalar w = ifc.weight.empty() ? scalar(1) : ifc.weight[e];
        const scalar share = ifc.diagShare.empty() ? w : ifc.diagShare[e];
        if (g < static_cast<label>(im.implicitGhost.size()) && im.implicitGhost[static_cast<std::size_t>(g)]) {
            d[static_cast<std::size_t>(ifc.row[e])] += up[static_cast<std::size_t>(nTwo + g)] * share;
            continue;
        }
        keep.row.push_back(ifc.row[e]);
        keep.col.push_back(ifc.col[e]);
        keep.coeff.push_back(g);
        keep.weight.push_back(w);
        keep.diagShare.push_back(share);
    }
    // One face per overlap; both cells' diagonals take -w_ij a_i.
    std::vector<label> lo(a0.hostLower()), upA(a0.hostUpper());
    std::vector<scalar> fc(up.begin(), up.begin() + nTwo);
    for (std::size_t k = 0; k < im.a.size(); ++k) {
        const label s = im.srcCell[k], t = im.tgtCell[k];
        lo.push_back(std::min(s, t));
        upA.push_back(std::max(s, t));
        fc.push_back(im.a[k]);
        d[static_cast<std::size_t>(s)] -= im.a[k];
        d[static_cast<std::size_t>(t)] -= im.a[k];
    }
    std::vector<label> order(lo.size());
    for (std::size_t k = 0; k < order.size(); ++k) order[k] = static_cast<label>(k);
    std::stable_sort(order.begin(), order.end(), [&](label x, label y) {
        const std::size_t i = static_cast<std::size_t>(x), j = static_cast<std::size_t>(y);
        return lo[i] != lo[j] ? lo[i] < lo[j] : upA[i] < upA[j];
    });
    std::vector<label> slo(lo.size()), sup(lo.size());
    const label nF = static_cast<label>(lo.size());
    if (keep.row.empty()) keep = linalg::InterfaceAddressing{};
    const label nIfc = keep.nCoeffs;
    std::vector<scalar> U(static_cast<std::size_t>(nF + nIfc), 0);
    for (std::size_t k = 0; k < order.size(); ++k) {
        const std::size_t o = static_cast<std::size_t>(order[k]);
        slo[k] = lo[o];
        sup[k] = upA[o];
        U[k] = fc[o];
    }
    for (label g = 0; g < nIfc; ++g) U[static_cast<std::size_t>(nF + g)] = up[static_cast<std::size_t>(nTwo + g)];
    const linalg::LduAddressing addr(n, slo, sup, std::move(keep));
    linalg::LduMatrix A(addr);
    {
        Array<scalar> dA(d), uA(U);
        linalg::copy(A.diag(), dA.cspan());
        linalg::copy(A.upper(), uA.cspan());
    }
    Array<scalar> x(n);
    extractComponent(M.psi().internal().data(), x.data(), n, 0);
    // A solver of its own: its caches belong to this addressing.
    auto own = linalg::makeSolver(controls);
    linalg::SolverPerformance perf = own->solve(A, x.span(), bD.cspan());
    perf.fieldName = M.psi().name();
    perf.requireFinite();
    insertComponent(M.psi().internal().data(), x.data(), n, 0);
    M.psi().correctBoundaryConditions();
    return {perf};
}

}  // namespace

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solveImpl(linalg::LinearSolver& solver, const Array<T>* su) {
    const mem::MemOwner memOwner_("solve work arrays");
    // OpenFOAM fvMatrix::solveSegregatedOrCoupled: maxIter 0 skips the
    // solution altogether (the field, its boundary values included, stays
    // as it is, and nothing is logged).
    if (solver.controls().maxIter == 0) return {};
    const FvContext& ctx = context();
    if (const Overset* ov = plainSolve_ ? nullptr : ctx.overset()) {
        for (label i = 0; i < psi_->nPatches(); ++i) {
            if (psi_->patchField(i).type() == "overset") return solveOverset(solver, su, *ov);
        }
    }
    if constexpr (std::is_same_v<T, scalar>) {
        if (ImplicitAmi im = implicitAmiPairs(*psi_, A_); !im.empty()) return solveImplicitAmi(*this, solver, su, im);
    }
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    std::vector<linalg::SolverPerformance> perfs;
    // v2412 `norm none` for every solve below (reset on any return).
    struct NoNormScope {
        linalg::LduMatrix& a;
        ~NoNormScope() { a.setNoNorm(false); }
    } noNormScope{A_};
    A_.setNoNorm(solver.controls().noNorm);

    Array<scalar> diag0(n);
    linalg::copy(diag0.span(), A_.diag());

    constexpr int nc = FieldTraits<T>::nComponents;
    static const char* names3[] = {"x", "y", "z"};
    static const char* names6[] = {"xx", "xy", "xz", "yy", "yz", "zz"};
    const char* const* names = nc == 6 ? names6 : names3;
    const bool coupledSolve = solver.controls().coupled;
    checkSymmetricSolver(solver.controls(), A_, psi_->name());
    if (coupledSolve) {
        // OpenFOAM fvMatrix::solveCoupled, as far as it is supported.
        if (nc != 3) {
            io::refuse("fvSolution", "solvers/" + psi_->name() + ": type coupled for a field that is not a vector");
        }
        if (ctx.mesh().couplings().nGhosts > 0 || dist::active()) {
            io::refuse("fvSolution",
                       "solvers/" + psi_->name() + ": type coupled on a mesh with coupled or processor patches");
        }
    }
    if constexpr (nc == 1) {
        Array<scalar> x(n), b(n);
        componentSystem(v, diag0.data(), source_.data(), internalCoeffs_.data(), boundaryCoeffs_.data(),
                        su ? su->data() : nullptr, 0, A_.diag().data(), b.data());
        extractComponent(psi_->internal().data(), x.data(), n, 0);
        // Jump cyclics: the jump enters as a source (OpenFOAM adds it to
        // A psi in updateInterfaceMatrix), and the normalisation sees it.
        Array<scalar> shift;
        if constexpr (std::is_same_v<T, scalar>) {
            for (label i = 0; i < psi_->nPatches(); ++i) {
                const auto* j = dynamic_cast<const JumpCyclicPatchField*>(&psi_->patchField(i));
                if (!j || !j->owner()) continue;
                if (shift.size() == 0) fillArray(shift, n, scalar(0));
                j->addJumpSource(A_, b.data(), shift.data());
            }
        }
        A_.setNormShift(shift.size() ? shift.data() : nullptr);
        storeInitialResidual(solver, x, b);
        checkSolverKind(solver.controls(), A_, psi_->name(), hasOversetPatch(*psi_));
        linalg::SolverPerformance perf = solver.solve(A_, x.span(), b.cspan());
        A_.setNormShift(nullptr);
        perf.fieldName = psi_->name();
        insertComponent(psi_->internal().data(), x.data(), n, 0);
        perfs.push_back(perf);
        perfs.back().requireFinite();
    } else {
        const bool componentResiduals = io::esiSince(2006);  // (solverInfo validComponents, since v2006)
        if (context().registry().hasResidualFields() && !componentResiduals) {
            for (int d = 0; d < nc; ++d) {
                const std::string r = "initialResidual:" + psi_->name() + names[d];
                if (context().registry().residualField(r))
                    io::refuse("functionObjects", "solverInfo writeResidualFields of the components of " +
                                                      psi_->name() + " (" + r + ")");
            }
        }
        // All solved components at once: they share the off-diagonal
        // coefficients, so the solver can sweep them in the same kernels.
        std::vector<int> dirs;
        // OpenFOAM validComponents: vectors skip the empty directions;
        // symmTensors skip the components whose two directions differ in
        // being solved (sqr(solutionD) < 0), e.g. xz and yz in x-y 2-D.
        static const int symmI[] = {0, 0, 0, 1, 1, 2}, symmJ[] = {0, 1, 2, 1, 2, 2};
        for (int d = 0; d < nc; ++d) {
            // The coupled solve takes every component, empty directions too.
            if (nc == 3 && !coupledSolve && !ctx.solveDirection(d)) continue;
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
        if (coupledSolve) {
            // One diagonal for all components: the matrix diagonal plus the
            // x component of the boundary's internal coefficients
            // (OpenFOAM's addBoundaryDiag(diag, 0)).
            for (std::size_t k = 1; k < ds.size(); ++k) linalg::copy(ds[k].span(), ds[0].cspan());
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            // Vector jump cyclics: the jump enters the source only.
            for (label i = 0; i < psi_->nPatches(); ++i) {
                const auto* j = dynamic_cast<const JumpCyclicVectorPatchField*>(&psi_->patchField(i));
                if (!j || !j->owner()) continue;
                for (std::size_t k = 0; k < dirs.size(); ++k) j->addJumpSource(A_, dirs[k], bs[k].data());
            }
        }
        if constexpr (nc == 3) {
            if (ctx.ghostsPinned(psi_->internal().data()) || psi_->ghostsFrozen()) {
                // After a topology change of a decomposed run, OpenFOAM's
                // segregated vector solve adds the coupled boundary source
                // from the processor patches' stored (mapped) values and
                // removes it again with the current values across
                // (fvMatrix::solveSegregated's explicit coupled part): the
                // difference remains in the source.
                Array<T> fresh = psi_->internal().clone();
                ctx.fillGhosts(fresh.data());
                psi_->updateGhosts();
                const T* st = psi_->internal().data();
                const T* fr = fresh.data();
                const scalar* up = std::as_const(A_).upper().data();
                for (std::size_t k = 0; k < dirs.size(); ++k)
                    staleCoupledSource(v, n, dirs[k], st, fr, up, bs[k].data());
            }
        }
        for (std::size_t k = 0; k < dirs.size(); ++k) {
            xsp.push_back(xs[k].span());
            bsp.push_back(bs[k].cspan());
            dsp.push_back(ds[k].cspan());
        }
        std::vector<linalg::SolverPerformance> res;
        const FvMesh& mesh = ctx.mesh();
        if (componentResiduals && context().registry().hasResidualFields() && !coupledSolve) {
            // v2412: each component's solve stores its b - A x.
            for (std::size_t k = 0; k < dirs.size(); ++k)
                storeInitialResidual(solver, xs[k], bs[k], psi_->name() + names[dirs[k]], ds[k].data());
        }
        if (mesh.couplings().transforms.empty()) {
            checkSolverKind(solver.controls(), A_, psi_->name(), hasOversetPatch(*psi_));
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
                    if (gv.donorTransform)
                        donorRotatedCouplingSource(std::as_const(A_).view(), gv, psi_->internal().data(), dirs[k],
                                                   bs[k].data());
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
            perfs.back().requireFinite();
        }
    }
    linalg::copy(A_.diag(), diag0.cspan());
    psi_->correctBoundaryConditions();
    return perfs;
}

template <class T>
void FvMatrix<T>::setOversetFluxCorrection(linalg::LduMatrix& M, const Overset& ov, label zone,
                                           const linalg::LinearSolver& solver) const {
    if (!io::esiSince(2212) || ov.distributed())
        io::refuse("overset", "overset fluxCorrection: only OpenFOAM v2212 or later cases on one processor");
    if (solver.controls().solver != "PBiCGStab")
        io::refuse("overset",
                   "overset fluxCorrection: only the PBiCGStab solver (OpenFOAM v2412 does not support "
                   "GAMG with it)");
    const std::vector<label>& ct = ov.stencil().cellTypes;
    const std::vector<label>& zid = ov.zoneID();
    const std::vector<label>& own = ov.owners();
    const std::vector<label>& nei = ov.neighbours();
    auto spanToHost = [](Span<const scalar> x) {
        std::vector<scalar> h(static_cast<std::size_t>(x.size()));
        if (!h.empty()) mem::copyBackendToHost(h.data(), x.data(), h.size() * sizeof(scalar));
        return h;
    };
    const std::vector<scalar> up = spanToHost(std::as_const(A_).upper());
    const std::vector<scalar> lo = spanToHost(std::as_const(A_).lower());
    std::vector<label> fo, fn;
    std::vector<scalar> fu, fl;
    scalar offDiag = 0;
    for (std::size_t f = 0; f < nei.size(); ++f) {
        const label o = own[f], nb = nei[f];
        const bool ownCalc = ct[o] == overset::calculated && ct[nb] == overset::interpolated;
        const bool neiCalc = ct[o] == overset::interpolated && ct[nb] == overset::calculated;
        if (!(ownCalc || neiCalc) || (zone != -1 && zid[o] != zone)) continue;
        // massIn += sign*(u psi_nei - l psi_own); sign -1 if the owner is
        // the interpolated cell.
        const scalar sg = neiCalc ? scalar(-1) : scalar(1);
        fo.push_back(o);
        fn.push_back(nb);
        fu.push_back(sg * up[f]);
        fl.push_back(sg * lo[f]);
        offDiag += neiCalc ? lo[f] : up[f];
    }
    std::vector<label> cells;
    for (std::size_t c = 0; c < ct.size(); ++c)
        if (ct[c] == overset::interpolated && (zone == -1 || zid[c] == zone)) cells.push_back(static_cast<label>(c));
    struct Fringe {
        Array<label> o, n, cells;
        Array<scalar> u, l;
        scalar offDiag;
    };
    auto fr = std::make_shared<Fringe>();
    fr->o.assign(fo);
    fr->n.assign(fn);
    fr->u.assign(fu);
    fr->l.assign(fl);
    fr->cells.assign(cells);
    fr->offDiag = offDiag;
    M.setPsiAdjust([fr](scalar* psi) {
        const label nf = static_cast<label>(fr->o.size()), ncl = static_cast<label>(fr->cells.size());
        const label* po = fr->o.data();
        const label* pn = fr->n.data();
        const scalar* pu = fr->u.data();
        const scalar* pl = fr->l.data();
        const scalar massIn =
            parallel_sum_global<scalar>(nf, VELA_LAMBDA(label i) { return pu[i] * psi[pn[i]] - pl[i] * psi[po[i]]; });
        const scalar corr = -massIn / fr->offDiag;
        const label* pc = fr->cells.data();
        parallel_for(ncl, VELA_LAMBDA(label i) { psi[pc[i]] += corr; });
    });
}

namespace {
// Whether any |norm| < SMALL (x^2 < 1e-30), reduced on the backend.
bool anyTinyNorm(label n, const scalar* nm) {
    return parallel_max<scalar>(
               n, VELA_LAMBDA(label c) { return nm[c] * nm[c] < scalar(1e-30) ? scalar(1) : scalar(0); }, scalar(0)) >
           0;
}
}  // namespace

template <class T>
std::vector<linalg::SolverPerformance> FvMatrix<T>::solveOverset(linalg::LinearSolver& solver, const Array<T>* su,
                                                                 const Overset& ov) {
    const FvContext& ctx = context();
    const FvView v = ctx.view();
    const label n = ctx.nCells();
    if (ov.nBaseCoeffs() != A_.nFaces() && !ov.distributed()) {
        throw std::logic_error("FvMatrix: overset solve with coupled patches is not supported");
    }
    Array<scalar> norm(n);
    oversetNorm(v, A_.diag().data(), internalCoeffs_.data(), norm.data());
    {
        // Any |norm| < SMALL: checked on the device (one number back).
        const bool zero = anyTinyNorm(n, norm.data());
        if (zero || ov.distributed()) {
            std::vector<scalar> h = norm.toHost();
            ov.stabiliseNorm(h);
            norm.assign(h);
        }
    }
    constexpr int nc = FieldTraits<T>::nComponents;
    if constexpr (nc != 1 && nc != 3) {
        throw std::runtime_error("overset solve of " + psi_->name() + ": only scalar and vector fields");
    }

    // OpenFOAM addInterpolation, then fvMatrix::solveSegregated.
    const linalg::LduAddressing& ext = ov.extendedAddressing();
    linalg::LduMatrix M(ext);
    Array<scalar> dMod(n);
    linalg::copy(dMod.span(), std::as_const(A_).diag());
    const label nb = static_cast<label>(internalCoeffs_.size());
    Array<T> srcMod(n), icMod(nb), bcMod(nb);
    {
        const linalg::LduAddressingView bv = ctx.ldu().view();
        Span<scalar> u = M.upper();
        Span<scalar> l = M.lower();
        linalg::fill(u, scalar(0));
        linalg::fill(l, scalar(0));
        oversetOffDiag(A_.nFaces(), bv.lowerAddr, bv.upperAddr, ov.faceMap().data(), std::as_const(A_).upper().data(),
                       std::as_const(A_).lower().data(), ov.cellTypes().data(), ov.factor().data(), u.data(), l.data());
        if (ov.nBaseInterfaceCoeffs() > 0)
            oversetIfCoeffs(ov.nBaseInterfaceCoeffs(), A_.nFaces(), ext.nFaces(), ov.interfaceCoeffRows().data(),
                            std::as_const(A_).upper().data(), std::as_const(A_).lower().data(), ov.cellTypes().data(),
                            ov.factor().data(), u.data(), l.data());
        oversetRowsAndBoundary(v, ov.cellTypes().data(), ov.factor().data(), norm.data(), psi_->internal().data(),
                               source_.data(), su ? su->data() : nullptr, internalCoeffs_.data(),
                               boundaryCoeffs_.data(), dMod.data(), srcMod.data(), icMod.data(), bcMod.data());
        oversetInterpRows(static_cast<label>(ov.interpolationCells().size()), ov.interpolationCells().data(),
                          ov.stencilOffsets().data(), ov.stencilWeights().data(), ov.entryFaces().data(),
                          ov.entryUpper().data(), norm.data(), ov.factor().data(), dMod.data(), u.data(), l.data());
    }

    // v2412 fluxCorrection on the overset patch: after every matrix product
    // the solver's vector is shifted in the interpolated cells of the zone
    // by -massIn/offDiag, massIn the net flux (original upper/lower) through
    // the internal faces between calculated and interpolated cells.
    if constexpr (nc == 1) {
        label zone = -1;
        bool fc = false;
        for (label i = 0; i < psi_->nPatches() && !fc; ++i) {
            const auto& pf = psi_->patchField(i);
            if (pf.size() > 0 && pf.type() == "overset") fc = pf.oversetFluxCorrection(zone);
        }
        if (fc) setOversetFluxCorrection(M, ov, zone, solver);
    }

    static const char* names3[] = {"x", "y", "z"};
    std::vector<linalg::SolverPerformance> perfs;
    Array<T> staleFresh;
    if constexpr (nc == 3) {
        if (ctx.ghostsPinned(psi_->internal().data()) || psi_->ghostsFrozen()) {
            staleFresh = psi_->internal().clone();
            ctx.fillGhosts(staleFresh.data());
            psi_->updateGhosts();
        }
    }
    for (int d = 0; d < nc; ++d) {
        if (nc == 3 && !ctx.solveDirection(d)) continue;
        Array<scalar> x(n), b(n), dd(n);
        componentSystem(v, dMod.data(), srcMod.data(), icMod.data(), bcMod.data(), static_cast<const T*>(nullptr), d,
                        dd.data(), b.data());
        extractComponent(psi_->internal().data(), x.data(), n, d);
        if constexpr (nc == 3) {
            // As in the plain solve (fvMatrix::solveSegregated): the coupled
            // boundary source from the processor patches' stored values,
            // removed again with the current values across. The processor
            // values are stale here when the field kept them (v2412
            // decomposed overset: through mesh.update, after the hole copy).
            if (staleFresh.size() > 0)
                staleCoupledSource(v, n, d, psi_->internal().data(), staleFresh.data(),
                                   std::as_const(A_).upper().data(), b.data(), ov.cellTypes().data(),
                                   ov.factor().data());
        }
        linalg::copy(M.diag(), dd.cspan());
        checkSolverKind(solver.controls(), M, psi_->name(), hasOversetPatch(*psi_));
        linalg::SolverPerformance perf = solver.solve(M, x.span(), b.cspan());
        perf.fieldName = nc == 1 ? psi_->name() : psi_->name() + names3[d % 3];
        insertComponent(psi_->internal().data(), x.data(), n, d);
        perfs.push_back(perf);
        perfs.back().requireFinite();
    }
    ov.setSolving(true);
    psi_->correctBoundaryConditions();
    ov.setSolving(false);
    // OpenFOAM v2412 (oversetFvMeshBase::solveOverset): a hole cell next
    // to a calculated cell takes that cell's value, in internal-face order
    // (decomposed: this processor's internal faces, not its processor faces).
    // No boundary update follows, so decomposed, the processor values stay
    // those of the solve until the field's next evaluation.
    if constexpr (nc == 1 || nc == 3) {
        if (io::esiSince(2212)) {
            static const bool fresh = [] {
                const char* e = std::getenv("VELA_OVERSET_PROCESSOR_FRESH");  // control: exchange after the copy
                return e && std::string(e) == "1";
            }();
            // Every process takes part (the halo is collective), also one
            // without such hole cells.
            if (ov.distributed() && !fresh) psi_->holdProcessorGhostsUntilEvaluated();
            const bool copied = ov.copyHoleNeighbours(psi_->internal().data());
            if (copied || ov.distributed()) psi_->updateGhosts();
        }
    }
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
Array<T> FvMatrix<T>::applyToPsi() const {
    psi_->updateGhosts();
    const FvView v = context().view();
    const linalg::LduMatrixView A = A_.view();
    Array<T> out(context().nCells());
    T* o = out.data();
    const T* psi = psi_->internal().data();
    const T* src = source_.data();
    const T* ic = internalCoeffs_.data();
    const T* bc = boundaryCoeffs_.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            // -(diag + internalCoeffs) psi + (H(psi) + source) + boundaryCoeffs,
            // divided by -V (fvMatrix operator&).
            T bd = FieldTraits<T>::uniform(A.diag[c]);
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces && v.boundaryActive[fc - v.m.nInternalFaces] != 0)
                    bd = bd + ic[fc - v.m.nInternalFaces];
            }
            T h{};
            for (label k = A.addr.rowOffsets[c]; k < A.addr.rowOffsets[c + 1]; ++k) {
                const label e = A.addr.rowEntries[k];
                if (A.addr.isInterfaceEntry(e)) continue;
                h -= A.offDiag(e) * psi[A.addr.rowCols[k]];
            }
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces - v.m.nGhosts && fc < v.m.nInternalFaces)
                    h -= A.upper[fc] * psi[v.m.neighbour[fc]];
            }
            T m = -cmptMultiply(bd, psi[c]) + (h + src[c]);
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc >= v.m.nInternalFaces && v.boundaryActive[fc - v.m.nInternalFaces] != 0)
                    m += bc[fc - v.m.nInternalFaces];
            }
            o[c] = m / (-v.m.V[c]);
        });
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
    if constexpr (std::is_same_v<T, scalar>) {
        // useImplicit cyclicAMI: a target face's flux is the sum over its
        // overlaps of w_ij a_i (psi_source - psi_target) (fvMatrix::flux's
        // mapContributions); source faces keep the explicit form, which is
        // the same.
        const ImplicitAmi im = implicitAmiPairs(*psi_, A_);
        if (!im.empty()) {
            const label n = context().nCells();
            const label nPolyIn = context().mesh().nPolyInternalFaces();
            const std::vector<scalar> x = psi_->internal().toHost();
            std::vector<scalar> phi = out.values().toHost();
            const std::vector<scalar> up = [&] {
                Array<scalar> u(A_.addressing().nCoeffs());
                linalg::copy(u.span(), std::as_const(A_).upper());
                return u.toHost();
            }();
            const label nTwo = A_.nFaces();
            std::vector<char> done(im.implicitGhost.size(), 0);
            for (std::size_t k = 0; k < im.a.size(); ++k) {
                const std::size_t g = static_cast<std::size_t>(im.tgtGhost[k]);
                const std::size_t f = static_cast<std::size_t>(nPolyIn) + g;
                const scalar xt = x[static_cast<std::size_t>(im.tgtCell[k])];
                if (!done[g]) {
                    // take the explicit coupling out (symmetric: a (ghost - own))
                    phi[f] -= up[static_cast<std::size_t>(nTwo) + g] * (x[static_cast<std::size_t>(n) + g] - xt);
                    done[g] = 1;
                }
                phi[f] += im.a[k] * (x[static_cast<std::size_t>(im.srcCell[k])] - xt);
            }
            out.values().assign(phi);
        }
    }
    return out;
}

template class FvMatrix<scalar>;
template class FvMatrix<Vec3>;
template class FvMatrix<SymmTensor>;

}  // namespace vela::fv
