// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fvc:: and fvm:: operators. Conventions:
//  * face loops write face quantities (no conflicts);
//  * cell results are gathers over FvMeshView::cellFaces with owner sign;
//  * faces of empty patches are multiplied by FvView::active() = 0.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>

#include "../functionObjects/point_interpolation.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

constexpr scalar smallNum = 1e-15;    // OpenFOAM SMALL (double)
constexpr scalar vSmallNum = 1e-300;  // OpenFOAM VSMALL (double)

// Operator result: every caller writes all internal values and then all
// boundary values (correctBoundaryConditions, gradBoundaryKernel, ...).
template <class T>
VolField<T> derivedField(const FvContext& ctx, const std::string& name) {
    return VolField<T>(ctx, name, typename VolField<T>::Unset{}, "extrapolatedCalculated");
}

VELA_HD inline scalar pos0(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar signOf(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

VELA_HD inline Vec3 symMul(const scalar* s, const Vec3& d) {
    return {s[0] * d.x + s[1] * d.y + s[2] * d.z, s[1] * d.x + s[3] * d.y + s[4] * d.z,
            s[2] * d.x + s[4] * d.y + s[5] * d.z};
}

VELA_HD inline void scaleGradCmpt(Vec3& g, int, scalar s) { g *= s; }
VELA_HD inline void scaleGradCmpt(Tensor& g, int j, scalar s) {
    g[j] *= s;
    g[3 + j] *= s;
    g[6 + j] *= s;
}
VELA_HD inline void scaleGradCmpt(SymmTensorGrad& g, int j, scalar s) { g.c[j] *= s; }
// The gradient of component j of the field (a vector).
VELA_HD inline Vec3 gradCmpt(const Vec3& g, int) { return g; }
VELA_HD inline Vec3 gradCmpt(const Tensor& g, int j) { return {g[j], g[3 + j], g[6 + j]}; }
VELA_HD inline Vec3 gradCmpt(const SymmTensorGrad& g, int j) { return g.c[j]; }
VELA_HD inline void setGradCmpt(Vec3& g, int, const Vec3& v) { g = v; }
VELA_HD inline void setGradCmpt(Tensor& g, int j, const Vec3& v) {
    g[j] = v.x;
    g[3 + j] = v.y;
    g[6 + j] = v.z;
}
VELA_HD inline void setGradCmpt(SymmTensorGrad& g, int j, const Vec3& v) { g.c[j] = v; }

// ------------------------------------------------------- interpolation
template <class T>
void interpLinear(const FvView v, const T* vi, const T* vb, T* out) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                out[f] = w * (vi[v.m.owner[f]] - vi[v.m.neighbour[f]]) + vi[v.m.neighbour[f]];
            } else {
                out[f] = vb[f - v.m.nInternalFaces];
            }
        });
}

// ----------------------------------------------------------- gradient
template <class T>
void gaussGradKernel(const FvView v, const T* vi, const T* vb, GradType<T>* g, const T* corr = nullptr) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            GradType<T> G{};
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFacesFoam[k];
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    T vf = w * (vi[v.m.owner[f]] - vi[v.m.neighbour[f]]) + vi[v.m.neighbour[f]];
                    if (corr) vf += corr[f];
                    const scalar s = v.m.owner[f] == c ? scalar(1) : scalar(-1);
                    G += s * outerProduct(v.m.Sf[f], vf);
                } else {
                    const label bf = f - v.m.nInternalFaces;
                    G += v.boundaryActive[bf] * outerProduct(v.m.Sf[f], vb[bf]);
                }
            }
            g[c] = G / v.m.V[c];
        });
}

// OpenFOAM skewCorrectionVectors on internal faces (zero on uncoupled
// boundary faces) dotted with the linear face value of the gradient g:
// the iterativeGauss face correction.
template <class T>
void skewGradCorrKernel(const FvView v, const GradType<T>* g, T* corr) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                corr[f] = FieldTraits<T>::uniform(0);
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const Vec3 d = v.m.C[n] - v.m.C[o];
            const Vec3 cpf = v.m.Cf[f] - v.m.C[o];
            const Vec3 skv = cpf - (dot(v.m.Sf[f], cpf) / dot(v.m.Sf[f], d)) * d;
            const scalar w = v.m.weights[f];
            const GradType<T> gf = w * (g[o] - g[n]) + g[n];
            corr[f] = dot(skv, gf);
        });
}

template <class T>
void lsGradKernel(const FvView v, const T* vi, const T* vb, GradType<T>* g) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            GradType<T> G{};
            const scalar* inv = v.lsInvDd + 6 * c;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                T dv;
                if (f < v.m.nInternalFaces) {
                    dv = vi[v.m.otherCell(c, f)] - vi[c];
                } else {
                    const label bf = f - v.m.nInternalFaces;
                    if (v.boundaryActive[bf] == 0) continue;
                    dv = vb[bf] - vi[c];
                }
                const Vec3 d = lsDelta(v, c, f);
                const Vec3 lsv = symMul(inv, d) * (lsFaceWeight(v, c, f) / magSqr(d));
                G += outerProduct(lsv, dv);
            }
            g[c] = G;
        });
}

// cellLimitedGrad's limiter functions of the ratio r: minmod min(r, 1)
// (applied as r: the running limiter is never above 1), cubic below rt
// ((a r + b) r + 1) r, Venkatakrishnan (r^2 + 2r)/(r^2 + r + 2).
struct GradLimiterFn {
    int fn = 0;  // 0 minmod, 1 cubic, 2 Venkatakrishnan
    scalar rt = 0, a = 0, b = 0;
    VELA_HD scalar operator()(scalar r) const {
        if (fn == 1) return r < rt ? ((a * r + b) * r + 1) * r : scalar(1);
        if (fn == 2) return (r * r + 2 * r) / (r * r + r + 2);
        return r;
    }
};

template <class T>
void cellLimitKernel(const FvView v, const T* vi, const T* vb, scalar k, scalar small, GradType<T>* g,
                     GradLimiterFn lf = {}) {
    constexpr int nc = FieldTraits<T>::nComponents;
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const T vP = vi[c];
            scalar mx[nc], mn[nc], lim[nc];
            for (int d = 0; d < nc; ++d) {
                mx[d] = mn[d] = FieldTraits<T>::cmpt(vP, d);
                lim[d] = 1;
            }
            for (label q = v.m.cellFaceOffsets[c]; q < v.m.cellFaceOffsets[c + 1]; ++q) {
                const label f = v.m.cellFaces[q];
                T vn;
                if (f < v.m.nInternalFaces) {
                    vn = vi[v.m.otherCell(c, f)];
                } else {
                    const label bf = f - v.m.nInternalFaces;
                    if (v.boundaryActive[bf] == 0) continue;
                    vn = vb[bf];
                }
                for (int d = 0; d < nc; ++d) {
                    const scalar x = FieldTraits<T>::cmpt(vn, d);
                    mx[d] = maxS(mx[d], x);
                    mn[d] = minS(mn[d], x);
                }
            }
            for (int d = 0; d < nc; ++d) {
                if (k < 1) {
                    const scalar mm = (scalar(1) / k - 1) * (mx[d] - mn[d]);
                    mx[d] += mm;
                    mn[d] -= mm;
                }
                mx[d] -= FieldTraits<T>::cmpt(vP, d);
                mn[d] -= FieldTraits<T>::cmpt(vP, d);
            }
            const GradType<T> G = g[c];
            for (label q = v.m.cellFaceOffsets[c]; q < v.m.cellFaceOffsets[c + 1]; ++q) {
                const label f = v.m.cellFaces[q];
                if (f >= v.m.nInternalFaces && v.boundaryActive[f - v.m.nInternalFaces] == 0) continue;
                const T ext = dotGrad(v.m.Cf[f] - v.m.C[c], G);
                for (int d = 0; d < nc; ++d) {
                    const scalar e = FieldTraits<T>::cmpt(ext, d);
                    // cellLimitedGrad::limitFaceCmpt (minmod): extrapolations
                    // within small of zero are not limited
                    if (e > small)
                        lim[d] = minS(lim[d], lf(mx[d] / e));
                    else if (e < -small)
                        lim[d] = minS(lim[d], lf(mn[d] / e));
                }
            }
            GradType<T> Gl = G;
            for (int d = 0; d < nc; ++d) scaleGradCmpt(Gl, d, lim[d]);
            g[c] = Gl;
        });
}

// OpenFOAM cellMDLimitedGrad: per cell, max/min of the neighbours less the
// cell value, widened by (1/k - 1)(max - min); then, face by face in face
// order, each component's gradient g moves along d = Cf - C by
// d (limit - d.g)/|d|^2 when d.g leaves [min, max].
template <class T>
void cellMDLimitKernel(const FvView v, const T* vi, const T* vb, scalar k, GradType<T>* g) {
    constexpr int nc = FieldTraits<T>::nComponents;
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const T vP = vi[c];
            scalar mx[nc], mn[nc];
            for (int d = 0; d < nc; ++d) mx[d] = mn[d] = FieldTraits<T>::cmpt(vP, d);
            for (label q = v.m.cellFaceOffsets[c]; q < v.m.cellFaceOffsets[c + 1]; ++q) {
                const label f = v.m.cellFaces[q];
                T vn;
                if (f < v.m.nInternalFaces) {
                    vn = vi[v.m.otherCell(c, f)];
                } else {
                    const label bf = f - v.m.nInternalFaces;
                    if (v.boundaryActive[bf] == 0) continue;
                    vn = vb[bf];
                }
                for (int d = 0; d < nc; ++d) {
                    const scalar x = FieldTraits<T>::cmpt(vn, d);
                    mx[d] = maxS(mx[d], x);
                    mn[d] = minS(mn[d], x);
                }
            }
            for (int d = 0; d < nc; ++d) {
                mx[d] -= FieldTraits<T>::cmpt(vP, d);
                mn[d] -= FieldTraits<T>::cmpt(vP, d);
                if (k < 1) {
                    const scalar mm = (scalar(1) / k - 1) * (mx[d] - mn[d]);
                    mx[d] += mm;
                    mn[d] -= mm;
                }
            }
            GradType<T> G = g[c];
            // Face by face in OpenFOAM's order (coupled faces with their
            // patch): each projection starts from the previous one.
            for (label q = v.m.cellFaceOffsets[c]; q < v.m.cellFaceOffsets[c + 1]; ++q) {
                const label f = v.m.cellFacesFoam[q];
                if (f >= v.m.nInternalFaces && v.boundaryActive[f - v.m.nInternalFaces] == 0) continue;
                const Vec3 dcf = v.m.Cf[f] - v.m.C[c];
                for (int d = 0; d < nc; ++d) {
                    Vec3 gi = gradCmpt(G, d);
                    const scalar e = dot(dcf, gi);
                    if (e > mx[d]) {
                        gi = gi + dcf * (mx[d] - e) / magSqr(dcf);
                        setGradCmpt(G, d, gi);
                    } else if (e < mn[d]) {
                        gi = gi + dcf * (mn[d] - e) / magSqr(dcf);
                        setGradCmpt(G, d, gi);
                    }
                }
            }
            g[c] = G;
        });
}

// OpenFOAM faceLimitedGrad (faceMD = false) and faceMDLimitedGrad (true):
// each face's bounds are its two cell values (boundary faces only where
// fixed, the patch value), widened by (1/k - 1)(max - min). faceLimited
// scales each cell's gradient by the smallest ratio over its faces, from
// the unlimited gradient; for vectors the bounds are projected on
// gradf = (Cf - C).g, and OpenFOAM widens them only on the owner side.
// faceMDLimited moves the gradient face by face as cellMDLimited does.
// fixedB marks boundary faces that take part (fixesValue patches).
template <class T>
void faceLimitKernel(const FvView v, const T* vi, const T* vb, const scalar* fixedB, scalar k, bool md,
                     GradType<T>* g) {
    constexpr int nc = FieldTraits<T>::nComponents;
    const scalar rk = scalar(1) / k - scalar(1);
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const T vc = vi[c];
            GradType<T> G = g[c];
            scalar lim = 1;
            // faceMDLimited projects face by face: OpenFOAM's face order.
            for (label q = v.m.cellFaceOffsets[c]; q < v.m.cellFaceOffsets[c + 1]; ++q) {
                const label f = v.m.cellFacesFoam[q];
                T vo, vn;
                bool ownerSide = true;
                if (f < v.m.nInternalFaces) {
                    vo = vi[v.m.owner[f]];
                    vn = vi[v.m.neighbour[f]];
                    ownerSide = v.m.owner[f] == c;
                } else {
                    const label bf = f - v.m.nInternalFaces;
                    if (v.boundaryActive[bf] == 0 || fixedB[bf] == 0) continue;
                    vo = vc;
                    vn = vb[bf];
                }
                const Vec3 dcf = v.m.Cf[f] - v.m.C[c];
                if (md) {
                    for (int d = 0; d < nc; ++d) {
                        const scalar a = FieldTraits<T>::cmpt(vo, d), b = FieldTraits<T>::cmpt(vn, d);
                        scalar mx = maxS(a, b), mn = minS(a, b);
                        if (k < 1) {
                            const scalar mm = rk * (mx - mn);
                            mx += mm;
                            mn -= mm;
                        }
                        const scalar x = FieldTraits<T>::cmpt(vc, d);
                        mx -= x;
                        mn -= x;
                        Vec3 gi = gradCmpt(G, d);
                        const scalar e = dot(dcf, gi);
                        if (e > mx) {
                            gi = gi + dcf * (mx - e) / magSqr(dcf);
                            setGradCmpt(G, d, gi);
                        } else if (e < mn) {
                            gi = gi + dcf * (mn - e) / magSqr(dcf);
                            setGradCmpt(G, d, gi);
                        }
                    }
                } else {
                    scalar a, b, x, e;
                    bool widen = true;
                    if constexpr (std::is_same_v<T, scalar>) {
                        a = vo;
                        b = vn;
                        x = vc;
                        e = dot(dcf, G);
                    } else {
                        const Vec3 gf = dot(dcf, G);
                        a = dot(gf, vo);
                        b = dot(gf, vn);
                        x = dot(gf, vc);
                        e = magSqr(gf);
                        widen = ownerSide;
                    }
                    scalar mx = maxS(a, b), mn = minS(a, b);
                    if (widen) {
                        const scalar mm = rk * (mx - mn);
                        mx += mm;
                        mn -= mm;
                    }
                    mx -= x;
                    mn -= x;
                    if (e > mx + vSmallNum)
                        lim = minS(lim, mx / e);
                    else if (e < mn - vSmallNum)
                        lim = minS(lim, mn / e);
                }
            }
            g[c] = md ? G : lim * G;
        });
}

template <class T>
void gradBoundaryKernel(const FvView v, const T* vi, const T* vb, const GradType<T>* g, GradType<T>* gb) {
    parallel_for(
        v.nActiveBoundaryFaces, VELA_LAMBDA(label bf) {
            const label f = v.m.nInternalFaces + bf;
            const label c = v.m.owner[f];
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            const T snG = (vb[bf] - vi[c]) * v.m.deltaCoeffs[f];
            gb[bf] = g[c] + outerProduct(n, snG - dotGrad(n, g[c]));
        });
}

// ------------------------------------------------- convection weights
// Limiter functions of OpenFOAM's limited schemes, of the TVD ratio r.
VELA_HD inline scalar tvdLimiter(Interp kind, scalar r, scalar k) {
    switch (kind) {
        case Interp::limitedLinear: {
            const scalar twoByk = scalar(2) / maxS(k, smallNum);
            return maxS(minS(twoByk * r, 1), 0);
        }
        case Interp::vanLeer:
            return (r + absS(r)) / (1 + absS(r));
        case Interp::MUSCL:
            return maxS(minS(minS(2 * r, scalar(0.5) * r + scalar(0.5)), 2), 0);
        case Interp::Minmod:
            return maxS(minS(minS(r, 1), 2), 0);
        case Interp::vanAlbada:
            // van Albada: (r^2 + r)/(r^2 + 1), not clipped at r < 0 (as OpenFOAM v1912).
            return r * (r + 1) / (r * r + 1);
        case Interp::vanAlbadaClipped: {
            const scalar rc = maxS(r, 0);
            return rc * (rc + 1) / (rc * rc + 1);
        }
        case Interp::SuperBee:
            return maxS(maxS(minS(2 * r, 1), minS(r, 2)), 0);
        case Interp::UMIST:
            return maxS(minS(minS(minS(2 * r, scalar(0.75) * r + scalar(0.25)), scalar(0.25) * r + scalar(0.75)), 2),
                        0);
        default:
            return 1;
    }
}

// The TVD ratio r and the NVD normalised upwind value phict from the face
// difference gradf and the upwind-cell gradient along d, gradcf (OpenFOAM's
// NVDTVD / NVDVTVDV: both switch to a +-1000 cap when gradcf or gradf is
// tiny next to the other).
VELA_HD inline scalar tvdR(scalar gradf, scalar gradcf) {
    if (absS(gradcf) >= 1000 * absS(gradf)) return 2 * 1000 * signOf(gradcf) * signOf(gradf) - 1;
    return 2 * (gradcf / gradf) - 1;
}
VELA_HD inline scalar nvdPhict(scalar gradf, scalar gradcf) {
    if (absS(gradf) >= 1000 * absS(gradcf)) return 1 - scalar(0.5) * 1000 * signOf(gradcf) * signOf(gradf);
    return 1 - scalar(0.5) * gradf / gradcf;
}
// OpenFOAM stabilise(s, tol): s moved away from zero by tol.
VELA_HD inline scalar stabiliseS(scalar s, scalar tol) { return s >= 0 ? s + tol : s - tol; }

// QUICK: the limiter that makes limiter*linear + (1 - limiter)*upwind equal
// the quadratic-upwind face value (phiCD central value, phiU upwind value,
// phif the QUICK value from the upwind gradient), kept in [0, 2]. The
// scalar and V forms share this once the values are projected.
VELA_HD inline scalar quickLimiter(scalar phiCD, scalar phiU, scalar phif) {
    const scalar q = (phif - phiU) / stabiliseS(phiCD - phiU, smallNum);
    return maxS(minS(q, 2), 0);
}
// SFCD: from phict clipped to [0, 0.5].
VELA_HD inline scalar sfcdLimiter(scalar phict) {
    const scalar l = minS(maxS(phict, 0), scalar(0.5));
    return l / (1 - l);
}

// limitedCubic: the cubic face value phif as a limiter, capped by 2r/k and
// kept in [0, 2].
VELA_HD inline scalar cubicLimiter(scalar k, scalar r, scalar phiCD, scalar phiU, scalar phif) {
    const scalar twor = scalar(2) / maxS(k, smallNum) * r;
    const scalar c = (phif - phiU) / stabiliseS(phiCD - phiU, smallNum);
    return maxS(minS(minS(twor, c), 2), 0);
}
// filteredLinear2 k l: 1 + l, less k times the part of the face difference
// df that both cell gradients (tdcP, tdcN: twice d.grad) overshoot, kept
// in [0, 1].
VELA_HD inline scalar filteredLimiter(scalar k, scalar l, scalar df, scalar tdcP, scalar tdcN, scalar tiny) {
    const scalar den = maxS(absS(df), maxS(absS(tdcP), absS(tdcN))) + tiny;
    const scalar over =
        df > 0 ? minS(maxS(df - tdcP, 0), maxS(df - tdcN, 0)) : minS(maxS(tdcP - df, 0), maxS(tdcN - df, 0));
    return maxS(minS(1 + l - k * over / den, 1), 0);
}

// The cubic through both cell values with both cell gradients (projected on
// d), at the face: the face value of v2606's limitedCubic.
VELA_HD inline scalar hermiteFace(scalar w, scalar pP, scalar pN, scalar dgP, scalar dgN) {
    const scalar x = 1 - w;
    return (w * pP + x * pN) + w * x * ((x - w) * (pN - pP) + (w * dgP - x * dgN));
}

// Limiter of a scalar face: w the linear (owner) weight, dgP/dgN the cell
// gradients projected on d = C_N - C_P. Callers project with dotRounded:
// where both cell values are equal, the TVD ratio takes the sign of that
// projection alone, which is then round-off.
VELA_HD inline scalar faceLimiter(Interp kind, scalar k, scalar w, scalar flux, scalar pP, scalar pN, scalar dgP,
                                  scalar dgN, scalar l = 0) {
    const scalar gradf = pN - pP;
    const scalar gradcf = flux > 0 ? dgP : dgN;
    if (kind == Interp::limitedCubic) {
        const scalar phiU = flux > 0 ? pP : pN;
        const scalar phif = w * (pP - scalar(0.25) * dgN) + (1 - w) * (pN + scalar(0.25) * dgP);
        return cubicLimiter(k, tvdR(gradf, gradcf), w * pP + (1 - w) * pN, phiU, phif);
    }
    if (kind == Interp::limitedCubicHermite)
        return cubicLimiter(k, tvdR(gradf, gradcf), w * pP + (1 - w) * pN, flux > 0 ? pP : pN,
                            hermiteFace(w, pP, pN, dgP, dgN));
    if (kind == Interp::filteredLinear2) return filteredLimiter(k, l, gradf, 2 * dgP, 2 * dgN, smallNum);
    if (kind == Interp::QUICK) {
        const scalar phiCD = w * pP + (1 - w) * pN;
        if (flux > 0) return quickLimiter(phiCD, pP, scalar(0.5) * (phiCD + pP + (1 - w) * dgP));
        return quickLimiter(phiCD, pN, scalar(0.5) * (phiCD + pN - w * dgN));
    }
    if (kind == Interp::SFCD) return sfcdLimiter(nvdPhict(gradf, gradcf));
    return tvdLimiter(kind, tvdR(gradf, gradcf), k);
}

// Limiter of a vector face with a V scheme (direction of steepest change):
// values projected on gradfV = N - P (OpenFOAM's NVDVTVDV and QUICKV).
VELA_HD inline scalar faceLimiterV(Interp kind, scalar k, scalar w, scalar flux, const Vec3& pP, const Vec3& pN,
                                   const Tensor& gP, const Tensor& gN, const Vec3& d, scalar l = 0) {
    const Vec3 gradfV = pN - pP;
    if (kind == Interp::limitedCubic) {
        // Projected on the central value fV (OpenFOAM's limitedCubicV).
        const Vec3 fV = w * pP + (1 - w) * pN;
        const scalar fP = dot(fV, pP), fN = dot(fV, pN);
        const scalar phiU = flux > 0 ? fP : fN;
        const scalar phif =
            w * (fP - scalar(0.25) * dot(fV, dot(d, gN))) + (1 - w) * (fN + scalar(0.25) * dot(fV, dot(d, gP)));
        const scalar gradf = dot(gradfV, gradfV);
        const scalar gradcf = flux > 0 ? dot(gradfV, dot(d, gP)) : dot(gradfV, dot(d, gN));
        return cubicLimiter(k, tvdR(gradf, gradcf), w * fP + (1 - w) * fN, phiU, phif);
    }
    if (kind == Interp::limitedCubicHermite) {
        const Vec3 fV = w * pP + (1 - w) * pN;
        const scalar fP = dot(fV, pP), fN = dot(fV, pN);
        const scalar gradcf = flux > 0 ? dot(gradfV, dot(d, gP)) : dot(gradfV, dot(d, gN));
        return cubicLimiter(k, tvdR(dot(gradfV, gradfV), gradcf), w * fP + (1 - w) * fN, flux > 0 ? fP : fN,
                            hermiteFace(w, fP, fN, dot(fV, dot(d, gP)), dot(fV, dot(d, gN))));
    }
    if (kind == Interp::filteredLinear2)
        return filteredLimiter(k, l, dot(gradfV, gradfV), 2 * dot(gradfV, dot(d, gP)), 2 * dot(gradfV, dot(d, gN)),
                               vSmallNum);
    if (kind == Interp::QUICK) {
        const scalar phiCD = dot(gradfV, w * pP + (1 - w) * pN);
        if (flux > 0) {
            const scalar phiU = dot(gradfV, pP);
            return quickLimiter(phiCD, phiU, scalar(0.5) * (phiCD + phiU + (1 - w) * dot(gradfV, dot(d, gP))));
        }
        const scalar phiU = dot(gradfV, pN);
        return quickLimiter(phiCD, phiU, scalar(0.5) * (phiCD + phiU - w * dot(gradfV, dot(d, gN))));
    }
    const scalar gradf = dot(gradfV, gradfV);
    const scalar gradcf = flux > 0 ? dot(gradfV, dot(d, gP)) : dot(gradfV, dot(d, gN));
    if (kind == Interp::SFCD) return sfcdLimiter(nvdPhict(gradf, gradcf));
    return tvdLimiter(kind, tvdR(gradf, gradcf), k);
}

// OpenFOAM's Limited01Limiter (LimitedLimiter with bounds lo, hi): upwind
// (limiter 0) where the upwind or downwind value is outside [lo, hi].
VELA_HD inline bool outside01(scalar flux, scalar pP, scalar pN, scalar lo = 0, scalar hi = 1) {
    return (flux > 0 && (pP < lo || pN > hi)) || (flux < 0 && (pN < lo || pP > hi));
}

void tvdWeightsScalar(const FvView v, const scalar* phi, const scalar* vi, const Vec3* g, Interp kind, scalar k,
                      scalar* w, bool b01 = false, scalar l = 0, scalar lo = 0, scalar hi = 1) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                w[f] = 1;
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const Vec3 d = v.m.C[n] - v.m.C[o];
            const scalar lim =
                b01 && outside01(phi[f], vi[o], vi[n], lo, hi)
                    ? scalar(0)
                    : faceLimiter(kind, k, v.m.weights[f], phi[f], vi[o], vi[n], dotRounded(d, g[o]), dotRounded(d, g[n]), l);
            w[f] = lim * v.m.weights[f] + (1 - lim) * pos0(phi[f]);
        });
}

void tvdWeightsVector(const FvView v, const scalar* phi, const Vec3* vi, const Tensor* g, Interp kind, scalar k,
                      scalar* w, scalar l = 0) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                w[f] = 1;
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const scalar lim =
                faceLimiterV(kind, k, v.m.weights[f], phi[f], vi[o], vi[n], g[o], g[n], v.m.C[n] - v.m.C[o], l);
            w[f] = lim * v.m.weights[f] + (1 - lim) * pos0(phi[f]);
        });
}

// interfaceCompression: limiter from the owner and neighbour values.
void interfaceCompressionWeights(const FvView v, const scalar* phi, const scalar* vi, scalar* w) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                w[f] = 1;
                return;
            }
            const scalar pP = vi[v.m.owner[f]], pN = vi[v.m.neighbour[f]];
            const scalar a = 1 - 4 * pP * (1 - pP), b = 1 - 4 * pN * (1 - pN);
            const scalar lim = minS(maxS(1 - maxS(a * a, b * b), scalar(0)), scalar(1));
            w[f] = lim * v.m.weights[f] + (1 - lim) * pos0(phi[f]);
        });
}

void simpleWeights(const FvView v, const scalar* phi, scalar linearFrac, scalar* w) {
    // w = a*linear + (1-a)*upwind
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                w[f] = 1;
                return;
            }
            w[f] = linearFrac * v.m.weights[f] + (1 - linearFrac) * pos0(phi[f]);
        });
}

template <class T>
void linearUpwindCorr(const FvView v, const scalar* phi, const GradType<T>* g, scalar factor, T* corr) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                corr[f] = FieldTraits<T>::uniform(0);
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            corr[f] = factor * (phi[f] > 0 ? dotGrad(v.m.Cf[f] - v.m.C[o], g[o]) : dotGrad(v.m.Cf[f] - v.m.C[n], g[n]));
        });
}

// linearUpwindV: the upwind-gradient correction, removed where it opposes
// the linear-interpolation correction and scaled down where it exceeds it.
void linearUpwindVCorr(const FvView v, const scalar* phi, const Vec3* vi, const Tensor* g, Vec3* corr) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                corr[f] = Vec3{0, 0, 0};
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const scalar w = v.m.weights[f];
            const bool fromOwner = phi[f] > 0;
            const Vec3 linCorr = fromOwner ? (vi[n] - vi[o]) * (1 - w) : (vi[o] - vi[n]) * w;
            Vec3 c = fromOwner ? dot(v.m.Cf[f] - v.m.C[o], g[o]) : dot(v.m.Cf[f] - v.m.C[n], g[n]);
            const scalar cc = magSqr(c);
            const scalar cl = dot(c, linCorr);
            if (cc > 0) {
                if (cl < 0)
                    c = Vec3{0, 0, 0};
                else if (cc > cl)
                    c = c * (cl / (cc + std::numeric_limits<scalar>::min()));
            }
            corr[f] = c;
        });
}

// OpenFOAM's cubic correction on internal and coupled faces (0 on other
// boundary faces): kSc (P - N) + sum over the components c of
// ((kP grad(P)_c + kN grad(N)_c) & Sf)/|Sf| |d|, with kSc = w(1 - w(3 - 2w)),
// kP = (1 - w)^2 w and kN = w^2 (w - 1), grad the Gauss linear gradient.
// That is the cubic through both cells only for w = 1/2. OpenFOAM 14 and
// v2606 (hermite) have it for every w: kSc (N - P), kP = w^2 (1 - w) and
// kN = -(1 - w)^2 w, with the gradients along the cell-centre vector d.
VELA_HD inline scalar cubicGradTerm(const Vec3& gP, const Vec3& gN, scalar kP, scalar kN, const Vec3& Sf) {
    const Vec3 gf = kP * gP + kN * gN;
    return dot(gf, Sf);
}
VELA_HD inline scalar cubicCorrComponent(scalar vP, scalar vN, const Vec3& gP, const Vec3& gN, scalar w, const Vec3& Sf,
                                         scalar magSf, scalar rdc, bool hermite, const Vec3& d) {
    const scalar kSc = w * (scalar(1) - w * (scalar(3) - scalar(2) * w));
    if (hermite)
        return kSc * (vN - vP) +
               cubicGradTerm(gP, gN, w * w * (scalar(1) - w), -((scalar(1) - w) * (scalar(1) - w) * w), d);
    const scalar kP = (scalar(1) - w) * (scalar(1) - w) * w;
    const scalar kN = (w * w) * (w - scalar(1));
    return (kSc * vP + (-kSc) * vN) + cubicGradTerm(gP, gN, kP, kN, Sf) / magSf / rdc;
}
VELA_HD inline Vec3 gradColumn(const Tensor& g, int c) {
    return c == 0 ? Vec3{g.xx, g.yx, g.zx} : c == 1 ? Vec3{g.xy, g.yy, g.zy} : Vec3{g.xz, g.yz, g.zz};
}

// The correction of one face (overloads: CUDA device lambdas cannot use
// if constexpr on their captures).
VELA_HD inline scalar cubicFace(const scalar* vi, const Vec3* g, label o, label n, scalar w, const Vec3& Sf, scalar ms,
                                scalar dc, bool hermite, const Vec3& d) {
    return cubicCorrComponent(vi[o], vi[n], g[o], g[n], w, Sf, ms, dc, hermite, d);
}
VELA_HD inline Vec3 cubicFace(const Vec3* vi, const Tensor* g, label o, label n, scalar w, const Vec3& Sf, scalar ms,
                              scalar dc, bool hermite, const Vec3& d) {
    const Vec3 a = vi[o], b = vi[n];
    return Vec3{cubicCorrComponent(a.x, b.x, gradColumn(g[o], 0), gradColumn(g[n], 0), w, Sf, ms, dc, hermite, d),
                cubicCorrComponent(a.y, b.y, gradColumn(g[o], 1), gradColumn(g[n], 1), w, Sf, ms, dc, hermite, d),
                cubicCorrComponent(a.z, b.z, gradColumn(g[o], 2), gradColumn(g[n], 2), w, Sf, ms, dc, hermite, d)};
}

template <class T>
void cubicCorr(const FvView v, const T* vi, const GradType<T>* g, T* corr) {
    const bool hermite = io::foundation14Case() || io::esiVersion() >= 2606;
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                corr[f] = FieldTraits<T>::uniform(0);
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const Vec3 d = v.m.C[n] - v.m.C[o];
            corr[f] = cubicFace(vi, g, o, n, v.m.weights[f], v.m.Sf[f], v.m.magSf[f], scalar(1) / mag(d), hermite, d);
        });
}

// OpenFOAM limitFuncs::magSqr: magSqr for vectors, the trace for tensors.
VELA_HD inline scalar limitFunc(const Vec3& v) { return magSqr(v); }
VELA_HD inline scalar limitFunc(const SymmTensor& t) { return tr(t); }

template <class T>
void magSqrField(const VolField<T>& U, volScalarField& out) {
    const T* ui = U.internal().data();
    const T* ub = U.boundary().data();
    scalar* oi = out.internal().data();
    scalar* ob = out.boundary().data();
    parallel_for(U.internal().size(), VELA_LAMBDA(label i) { oi[i] = limitFunc(ui[i]); });
    parallel_for(U.boundary().size(), VELA_LAMBDA(label i) { ob[i] = limitFunc(ub[i]); });
}

template <class T>
void convectionScheme(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& s, const GradScheme& gs,
                      Array<scalar>& w, std::unique_ptr<Array<T>>& corr);

// OpenFOAM's skew(t): (t - t^T)/2.
VELA_HD inline Tensor skewOf(const Tensor& t) {
    return Tensor{0, scalar(0.5) * (t.xy - t.yx), scalar(0.5) * (t.xz - t.zx), scalar(0.5) * (t.yx - t.xy),
                  0, scalar(0.5) * (t.yz - t.zy), scalar(0.5) * (t.zx - t.xz), scalar(0.5) * (t.zy - t.yz),
                  0};
}

// DEShybrid blending factor sigma on the faces (Travin et al. 2000, the
// form of OpenFOAM v1912): per cell, from S = sqrt(2)|symm(grad U)| and
// Omega = sqrt(2)|skew(grad U)|,
//   B = 2 Omega max(S, Omega) / max((S^2 + Omega^2)/2, (OmegaLim/tau0)^2),
//   K = max(sqrt((S^2 + Omega^2)/2), 0.1/tau0),  tau0 = L0/U0,
//   lTurb = sqrt(max(nuEff/(0.09^1.5 K), 0)),  g = tanh(B^4),
//   A = max(0, CDES delta/max(lTurb g, 1e-15 L0) - 0.5),
//   sigma = max(sigmaMax tanh(A^3), sigmaMin),
// recomputed at every use from the current U and nuEff, then linearly
// interpolated to the faces (coupled faces from both sides).
// OpenFOAM v2412 takes lTurb from max(nut, min((Cs delta)^2 S, nutLim nut))
// + nu (Cs 0.18), which is nuEff for nutLim 1.
struct DesSigmaCoeffs {
    scalar omegaLimSqr, kMin, c09, lMin, CDES, sMin, sMax, nutLim;
};

// sigma of one cell or boundary face; gam: the v2412 form, from nut and nu
// (else from nuEff).
VELA_HD inline scalar desSigma(const DesSigmaCoeffs& k, const Tensor& g, bool gam, scalar nuEff, scalar nut, scalar nu,
                               scalar delta) {
    const scalar CH1 = 3, CH2 = 1, CH3 = 2, Cs = scalar(0.18);
    const scalar sqrt2 = std::sqrt(scalar(2));
    const scalar S = sqrt2 * std::sqrt(magSqr(symm(g)));
    const scalar Om = sqrt2 * std::sqrt(magSqr(skewOf(g)));
    const scalar S2O2 = scalar(0.5) * (S * S + Om * Om);
    const scalar B = CH3 * Om * maxS(S, Om) / maxS(S2O2, k.omegaLimSqr);
    const scalar K = maxS(std::sqrt(S2O2), k.kMin);
    scalar nuT = nuEff;
    if (gam) {
        const scalar csd = Cs * delta;
        nuT = maxS(nut, minS(csd * csd * S, k.nutLim * nut)) + nu;
    }
    const scalar lTurb = std::sqrt(maxS(nuT / (k.c09 * K), scalar(0)));
    const scalar B2 = B * B;
    const scalar gB = std::tanh(B2 * B2);
    const scalar A = CH2 * maxS(scalar(0), k.CDES * delta / maxS(lTurb * gB, k.lMin) - scalar(0.5));
    return maxS(k.sMax * std::tanh(std::pow(A, CH1)), k.sMin);
}

SurfaceField<scalar> desHybridFactor(const FvContext& ctx, const DesHybridScheme& d) {
    const FieldRegistry& reg = ctx.registry();
    const VolField<Vec3>* U = reg.vectorField("U");
    // The momentum transport model's nuEff (models' kNuEffRegistryName).
    const VolField<scalar>* nuEff = reg.scalarField("turbulence:nuEff");
    if (!U || !nuEff)
        throw std::runtime_error(
            "DEShybrid scheme requires a turbulence model (velocity U and nuEff); not "
            "available in this solver");
    const bool v2412 = io::v2412Dialect();
    const VolField<scalar>* nutF = v2412 ? reg.scalarField("turbulence:nut") : nullptr;
    if (v2412 && !nutF) throw std::runtime_error("DEShybrid scheme: the turbulence model's nut is not registered");
    const VolField<scalar>* nuF = v2412 ? reg.turbulenceNuField() : nullptr;
    const scalar nuConst = static_cast<scalar>(reg.turbulenceNu());
    const Array<scalar>* delta = reg.lesDelta(d.deltaName);
    if (!delta)
        throw std::runtime_error("DEShybrid scheme: the turbulence model has no LES delta field '" + d.deltaName +
                                 "' (available: delta, and hmax with IDDESDelta)");
    const GradScheme gsU = reg.schemes() ? reg.schemes()->grad("grad(" + U->name() + ")") : GradScheme{};
    const auto gU = fvc::gradShared(*U, gsU);
    auto factor = derivedField<scalar>(ctx, "DEShybrid:Factor");
    const Tensor* g = gU->internal().data();
    const scalar* nu = nuEff->internal().data();
    const scalar* nut = nutF ? nutF->internal().data() : nullptr;
    const scalar* nuL = nuF ? nuF->internal().data() : nullptr;
    const scalar* dl = delta->data();
    scalar* fc = factor.internal().data();
    DesSigmaCoeffs k;
    const scalar tau0 = d.L0 / d.U0;
    const scalar omegaLim = d.OmegaLim / tau0;
    k.omegaLimSqr = omegaLim * omegaLim;
    k.kMin = scalar(0.1) / tau0;
    k.c09 = std::pow(scalar(0.09), scalar(1.5));
    k.lMin = scalar(1.0e-15) * d.L0;
    k.CDES = d.CDES;
    k.sMin = d.sigmaMin;
    k.sMax = d.sigmaMax;
    k.nutLim = d.nutLim;
    const bool gam = nut != nullptr;
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            const scalar nuT = gam ? scalar(0) : nu[c];
            fc[c] = desSigma(k, g[c], gam, nuT, gam ? nut[c] : scalar(0), nuL ? nuL[c] : nuConst, dl[c]);
        });
    factor.correctBoundaryConditions();
    // Boundary values only feed boundary faces, where both schemes take the
    // boundary value (coupled faces read the neighbour cells), but they are
    // part of the field the blendingFactor function object reduces: on the
    // uncoupled patches OpenFOAM evaluates the expression with the patch
    // values of grad(U), nut, nu and the LES delta, which keeps its
    // constructed value SMALL there.
    {
        const auto& patches = ctx.patches();
        const label nIn = ctx.nInternalFaces();
        const Tensor* gb = gU->boundary().data();
        const scalar* nub = nuEff->boundary().data();
        const scalar* nutb = nutF ? nutF->boundary().data() : nullptr;
        const scalar* nuLb = nuF ? nuF->boundary().data() : nullptr;
        scalar* fb = factor.boundary().data();
        const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);  // OpenFOAM SMALL
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            const Patch& p = patches[pi];
            if (ctx.coupledPatch(static_cast<label>(pi)) || p.type == "empty" || p.size == 0) continue;
            const label b0 = p.start - nIn;
            parallel_for(
                p.size, VELA_LAMBDA(label i) {
                    const label b = b0 + i;
                    const scalar nuT = gam ? scalar(0) : nub[b];
                    fb[b] = desSigma(k, gb[b], gam, nuT, gam ? nutb[b] : scalar(0), nuLb ? nuLb[b] : nuConst, small);
                });
        }
    }
    return fvc::interpolate(factor);
}

// DEShybrid: (1 - sigma) scheme1 + sigma scheme2 in weights and explicit
// corrections.
template <class T>
void desHybridScheme(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& s, const GradScheme& gs,
                     Array<scalar>& w, std::unique_ptr<Array<T>>& corr) {
    const DesHybridScheme& d = *s.des;
    const FvContext& ctx = vf.context();
    const SurfaceField<scalar> bf = desHybridFactor(ctx, d);
    Array<scalar> w1, w2;
    std::unique_ptr<Array<T>> c1, c2;
    convectionScheme(phi, vf, d.scheme1, gs, w1, c1);
    convectionScheme(phi, vf, d.scheme2, gs, w2, c2);
    const FvView v = ctx.view();
    w = Array<scalar>(ctx.nFaces());
    scalar* pw = w.data();
    const scalar* pb = bf.values().data();
    const scalar* pw1 = w1.data();
    const scalar* pw2 = w2.data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { pw[f] = (scalar(1) - pb[f]) * pw1[f] + pb[f] * pw2[f]; });
    if (!c1 && !c2) return;
    corr = std::make_unique<Array<T>>(ctx.nFaces());
    T* pc = corr->data();
    const T* pc1 = c1 ? c1->data() : nullptr;
    const T* pc2 = c2 ? c2->data() : nullptr;
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (pc1 && pc2)
                pc[f] = (scalar(1) - pb[f]) * pc1[f] + pb[f] * pc2[f];
            else if (pc1)
                pc[f] = (scalar(1) - pb[f]) * pc1[f];
            else
                pc[f] = pb[f] * pc2[f];
        });
}

// CoBlended's face factor (OpenFOAM v1912 and v2412): 1 - clamp((Co - Co1)/
// (Co2 - Co1), 0, 1), Co = deltaT deltaCoeffs |phi|/|Sf|, phi divided by
// the linear interpolate of the registered rho when it is a mass flux.
Array<scalar> coBlendedFactor(const surfaceScalarField& phi, const FvContext& ctx, const LocalBlendedScheme& d) {
    const FvView v = ctx.view();
    Array<scalar> bf(ctx.nFaces());
    std::unique_ptr<SurfaceField<scalar>> rhof;
    if (ctx.registry().massFlux(phi.name())) {
        const VolField<scalar>* rho = ctx.registry().scalarField("rho");
        if (!rho) throw std::runtime_error("CoBlended on the mass flux " + phi.name() + ": no field rho");
        rhof = std::make_unique<SurfaceField<scalar>>(fvc::interpolate(*rho));
    }
    const scalar* pr = rhof ? rhof->values().data() : nullptr;
    const scalar* pphi = phi.values().data();
    const scalar* dc = v.m.deltaCoeffs;
    const scalar* ms = v.m.magSf;
    // (Solvers publish their time step to the registry every step.)
    if (ctx.registry().timeName().empty())
        throw std::runtime_error("CoBlended scheme: this solver does not publish its time step");
    const scalar dt = static_cast<scalar>(ctx.registry().deltaT());
    const scalar Co1 = d.Co1, dCo = d.Co2 - d.Co1;
    scalar* pb = bf.data();
    parallel_for(
        ctx.nFaces(), VELA_LAMBDA(label f) {
            const scalar u = pr ? pphi[f] / pr[f] : pphi[f];
            const scalar x = (dt * dc[f] * (u < 0 ? -u : u) / ms[f] - Co1) / dCo;
            pb[f] = scalar(1) - (x < 0 ? scalar(0) : (x > 1 ? scalar(1) : x));
        });
    return bf;
}

// cellCoBlended's factor of scheme1 (LocalBlendedScheme::cellCo).
SurfaceField<scalar> cellCoBlendingFactor(const FvContext& ctx, const surfaceScalarField& phi,
                                          const LocalBlendedScheme& d) {
    const FvView v = ctx.view();
    const label nf = ctx.nFaces();
    Array<scalar> magU(nf);
    scalar* pm = magU.data();
    const scalar* pphi = phi.values().data();
    if (ctx.registry().massFlux(phi.name())) {
        const VolField<scalar>* rho = ctx.registry().scalarField("rho");
        if (!rho) throw std::runtime_error("cellCoBlended: mass flux " + phi.name() + " without a density field rho");
        const SurfaceField<scalar> rhof = fvc::interpolate(*rho);
        const scalar* pr = rhof.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { pm[f] = std::abs(pphi[f] / pr[f]); });
    } else {
        parallel_for(nf, VELA_LAMBDA(label f) { pm[f] = std::abs(pphi[f]); });
    }
    // fvc::surfaceSum(mag(phi)) / V * 0.5 deltaT.
    auto Co = derivedField<scalar>(ctx, "Co");
    scalar* pc = Co.internal().data();
    if (!ctx.registry().hasTimeStep())
        throw std::runtime_error(
            "cellCoBlended scheme: not available in this solver (no time step reaches the schemes)");
    const scalar half = scalar(0.5) * ctx.registry().deltaT();
    // Overset: fvc::surfaceSum's field corrects its boundary conditions,
    // which interpolates the acceptors (Co's own pass is its
    // correctBoundaryConditions below).
    const Overset* ov = ctx.overset();
    const bool oversetPasses = ov && !ov->solving();
    Array<scalar> sums(oversetPasses ? v.m.nCells : 0);
    scalar* ps = sums.data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar sum = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFacesFoam[k];
                sum += f < v.m.nInternalFaces ? pm[f] : v.boundaryActive[f - v.m.nInternalFaces] * pm[f];
            }
            if (ps)
                ps[c] = sum;
            else
                pc[c] = sum / v.m.V[c] * half;
        });
    if (oversetPasses) {
        ov->interpolate(ps);
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { pc[c] = ps[c] / v.m.V[c] * half; });
    }
    Co.correctBoundaryConditions();
    SurfaceField<scalar> f = fvc::interpolate(Co);
    scalar* pf = f.values().data();
    const scalar Co1 = d.Co1, dCo = d.Co2 - d.Co1;
    parallel_for(
        nf, VELA_LAMBDA(label i) {
            const scalar r = (pf[i] - Co1) / dCo;
            pf[i] = scalar(1) - (r > 1 ? scalar(1) : (r < 0 ? scalar(0) : r));
        });
    return f;
}

// localBlended: f scheme1 + (1 - f) scheme2 in weights and explicit
// corrections, f the registered face field <field>BlendingFactor (OpenFOAM
// v1912 looks it up at every use and fails when it is missing).
template <class T>
void localBlendedScheme(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& s,
                        const GradScheme& gs, Array<scalar>& w, std::unique_ptr<Array<T>>& corr) {
    const LocalBlendedScheme& d = *s.local;
    const FvContext& ctx = vf.context();
    Array<scalar> coBf;
    const scalar* pb = nullptr;
    std::optional<SurfaceField<scalar>> coFactor;
    if (s.kind == Interp::CoBlended) {
        coBf = coBlendedFactor(phi, ctx, d);
        pb = coBf.data();
    } else {
        const std::string bfName = vf.name() + "BlendingFactor";
        if (d.cellCo) coFactor.emplace(cellCoBlendingFactor(ctx, phi, d));
        const SurfaceField<scalar>* bf = coFactor ? &*coFactor : ctx.registry().surfaceScalar(bfName);
        if (!bf)
            throw std::runtime_error("localBlended scheme for " + vf.name() + ": face field " + bfName +
                                     " not found (it is made by a stabilityBlendingFactor function object with "
                                     "result " +
                                     bfName + ")");
        pb = bf->values().data();
    }
    Array<scalar> w1, w2;
    std::unique_ptr<Array<T>> c1, c2;
    convectionScheme(phi, vf, d.scheme1, gs, w1, c1);
    convectionScheme(phi, vf, d.scheme2, gs, w2, c2);
    const FvView v = ctx.view();
    w = Array<scalar>(ctx.nFaces());
    scalar* pw = w.data();
    const scalar* pw1 = w1.data();
    const scalar* pw2 = w2.data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { pw[f] = pb[f] * pw1[f] + (scalar(1) - pb[f]) * pw2[f]; });
    if (!c1 && !c2) return;
    corr = std::make_unique<Array<T>>(ctx.nFaces());
    T* pc = corr->data();
    const T* pc1 = c1 ? c1->data() : nullptr;
    const T* pc2 = c2 ? c2->data() : nullptr;
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (pc1 && pc2)
                pc[f] = pb[f] * pc1[f] + (scalar(1) - pb[f]) * pc2[f];
            else if (pc1)
                pc[f] = pb[f] * pc1[f];
            else
                pc[f] = (scalar(1) - pb[f]) * pc2[f];
        });
}

// Weights (and optional explicit correction) of a convection scheme.
template <class T>
void convectionScheme(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& s, const GradScheme& gs,
                      Array<scalar>& w, std::unique_ptr<Array<T>>& corr) {
    const FvContext& ctx = vf.context();
    if (s.skewCorrected) {
        // skewCorrected <scheme>: the inner scheme's weights and correction
        // plus the skewness correction (none on a mesh that is not skew).
        InterpScheme inner = s;
        inner.skewCorrected = false;
        convectionScheme(phi, vf, inner, gs, w, corr);
        const label nf = ctx.nFaces();
        auto sc = std::make_unique<Array<T>>(nf);
        T* c = sc->data();
        parallel_for(nf, VELA_LAMBDA(label f) { c[f] = FieldTraits<T>::uniform(0); });
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (!fvc::addSkewCorrection(vf, c)) return;
        } else {
            throw std::runtime_error("skewCorrected applies to scalar and vector fields (field " + vf.name() + ")");
        }
        if (corr) {
            const T* a = corr->data();
            parallel_for(nf, VELA_LAMBDA(label f) { c[f] = a[f] + c[f]; });
        }
        corr = std::move(sc);
        return;
    }
    if (s.kind == Interp::DEShybrid) {
        desHybridScheme(phi, vf, s, gs, w, corr);
        return;
    }
    if (s.kind == Interp::localBlended || s.kind == Interp::CoBlended) {
        localBlendedScheme(phi, vf, s, gs, w, corr);
        return;
    }
    const FvView v = ctx.view();
    w = Array<scalar>(ctx.nFaces());
    const scalar* pphi = phi.values().data();
    switch (s.kind) {
        case Interp::linear:
            linalg::copy(w.span(), Span<const scalar>(v.m.weights, ctx.nFaces()));
            return;
        case Interp::upwind:
            simpleWeights(v, pphi, 0, w.data());
            return;
        case Interp::midPoint: {
            scalar* pw = w.data();
            const label nInt = v.m.nInternalFaces;
            parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { pw[f] = f < nInt ? scalar(0.5) : scalar(1); });
            return;
        }
        case Interp::interfaceCompression:
            if constexpr (std::is_same_v<T, scalar>) {
                interfaceCompressionWeights(v, pphi, vf.internal().data(), w.data());
                return;
            } else {
                throw std::runtime_error("interfaceCompression interpolation applies to scalar fields (field " +
                                         vf.name() + ")");
            }
        case Interp::cubic: {
            linalg::copy(w.span(), Span<const scalar>(v.m.weights, ctx.nFaces()));
            if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
                const auto g = fvc::grad(vf, GradScheme{});
                corr = std::make_unique<Array<T>>(ctx.nFaces());
                cubicCorr<T>(v, vf.internal().data(), g.internal().data(), corr->data());
            } else {
                throw std::runtime_error("cubic interpolation is implemented for scalar and vector fields (field " +
                                         vf.name() + ")");
            }
            return;
        }
        case Interp::linearUpwind:
        case Interp::LUST: {
            const bool lust = s.kind == Interp::LUST;
            simpleWeights(v, pphi, lust ? scalar(0.75) : scalar(0), w.data());
            const auto gp = fvc::gradShared(vf, gs);
            const auto& g = *gp;
            corr = std::make_unique<Array<T>>(ctx.nFaces());
            if (s.vectorLimiter && !lust) {
                if constexpr (std::is_same_v<T, Vec3>) {
                    linearUpwindVCorr(v, pphi, vf.internal().data(), g.internal().data(), corr->data());
                    return;
                } else {
                    throw std::runtime_error("linearUpwindV applies to vector fields only (field " + vf.name() + ")");
                }
            }
            linearUpwindCorr<T>(v, pphi, g.internal().data(), lust ? scalar(0.25) : scalar(1), corr->data());
            return;
        }
        default:
            break;
    }
    // TVD
    if constexpr (std::is_same_v<T, scalar>) {
        const auto gp = fvc::gradShared(vf, gs);
        const auto& g = *gp;
        tvdWeightsScalar(v, pphi, vf.internal().data(), g.internal().data(), s.kind, s.coeff, w.data(), s.bounded01,
                         s.coeff2, s.boundLo, s.boundHi);
    } else if constexpr (std::is_same_v<T, Vec3> || std::is_same_v<T, SymmTensor>) {
        // OpenFOAM builds the bounded (...01) limited schemes for scalars
        // only: "Unknown discretisation scheme" for any other field.
        if (s.bounded01)
            io::refuse("divSchemes", "a bounded (01) limited scheme for the non-scalar field " + vf.name() +
                                         " (OpenFOAM has them for scalar fields only)");
        if constexpr (std::is_same_v<T, Vec3>) {
            if (s.vectorLimiter) {
                const auto gp = fvc::gradShared(vf, gs);
                const auto& g = *gp;
                tvdWeightsVector(v, pphi, vf.internal().data(), g.internal().data(), s.kind, s.coeff, w.data(),
                                 s.coeff2);
                return;
            }
        } else if (s.vectorLimiter) {
            throw std::runtime_error("vector-limited (V) schemes apply to vector fields only (field " + vf.name() +
                                     ")");
        }
        // OpenFOAM limits vector fields on magSqr(vf) and tensor fields on
        // tr(vf) by default (limitFuncs::magSqr).
        // The limited field has calculated patches, as OpenFOAM's
        // magSqr(U)/tr(sigma) result: they fix the value, so faceLimited and
        // faceMDLimited gradients of it limit on those boundary faces too.
        volScalarField l(ctx, std::string(std::is_same_v<T, Vec3> ? "magSqr(" : "tr(") + vf.name() + ")",
                         volScalarField::Unset{}, "calculated");
        magSqrField(vf, l);
        // v2412: the result of a field function corrects its local
        // boundary conditions, and the overset patch's initEvaluate then
        // interpolates the result (GeometricField::correctLocalBoundaryConditions).
        if (io::v2412Dialect()) {
            const Overset* ov = ctx.overset();
            if (ov && !ov->solving() && !ov->suppressed(l.name())) {
                // Decomposed: the processor values stay magSqr of the
                // operand's processor values (evaluateLocal leaves them),
                // so the limiter and grad(l) see them, not the other rank's
                // interpolated result.
                if (ov->distributed() && !std::getenv("VELA_OVERSET_LIMITED_FRESH")) l.holdProcessorGhostsAsComputed();
                ov->interpolate(l.internal().data());
            }
        }
        // OpenFOAM's LimitedScheme takes fvc::grad of the limited field
        // itself: the scheme of grad(magSqr(U)) (the default, usually), not
        // grad(U)'s.
        const FvSchemes* sc = ctx.registry().schemes();
        const auto g = fvc::grad(l, sc ? sc->grad("grad(" + l.name() + ")") : gs);
        tvdWeightsScalar(v, pphi, l.internal().data(), g.internal().data(), s.kind, s.coeff, w.data(), false, s.coeff2);
    } else {
        throw std::runtime_error("TVD schemes are implemented for scalar, vector and symmTensor fields");
    }
}

// ------------------------------------------------------ face gamma
Array<scalar> gammaMagSfUniform(const FvContext& ctx, scalar gamma) {
    const FvView v = ctx.view();
    Array<scalar> out(ctx.nFaces());
    scalar* o = out.data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { o[f] = gamma * v.m.magSf[f]; });
    return out;
}

Array<scalar> gammaMagSfFace(const surfaceScalarField& g) {
    const FvView v = g.context().view();
    Array<scalar> out(g.context().nFaces());
    scalar* o = out.data();
    const scalar* pg = g.values().data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { o[f] = pg[f] * v.m.magSf[f]; });
    return out;
}

Array<scalar> gammaMagSfVol(const volScalarField& g, bool harmonic = false) {
    return gammaMagSfFace(harmonic ? fvc::interpolateHarmonic(g) : fvc::interpolate(g));
}

// OpenFOAM v2412 relaxedSnGrad::correction: relax*corr + (1 - relax)*old,
// where old is the previous call's unrelaxed correction of the same field
// (the first call uses the correction itself) and relax is the field
// relaxation factor snGrad(<field>) (fatal when none applies). Wrapped in
// limited, limitedSnGrad's limiter then acts on the relaxed correction.
template <class T>
void relaxSnGradCorrection(const VolField<T>& vf, const SnGradScheme& s, Array<T>& corr) {
    const FvContext& ctx = vf.context();
    FieldRegistry& reg = ctx.registry();
    const std::string key = "snGrad(" + vf.name() + ")";
    if (!reg.fvSolution())
        io::refuse("snGradSchemes", "the relaxed scheme (" + key + ") is not supported in this application yet");
    const double relax = relaxFactor(*reg.fvSolution(), "fields", key);
    if (relax < 0)
        throw std::runtime_error("Cannot find field relaxation factor for '" + key +
                                 "' or a suitable default value (fvSolution relaxationFactors/fields)");
    auto& store = reg.snGradRelaxOld()[vf.name()];
    auto old = std::static_pointer_cast<Array<T>>(store);
    if (!old || old->size() != corr.size()) old = std::make_shared<Array<T>>(corr.clone());
    store = old;
    const label n = static_cast<label>(corr.size());
    T* c = corr.data();
    T* o = old->data();
    const scalar r = static_cast<scalar>(relax);
    parallel_for(
        n, VELA_LAMBDA(label f) {
            const T unrelaxed = c[f];
            T x = unrelaxed;
            x *= r;
            x += (scalar(1) - r) * o[f];
            c[f] = x;
            o[f] = unrelaxed;
        });
    if (s.kind != SnGradScheme::Kind::limited) return;
    const FvView v = ctx.view();
    const T* vi = vf.internal().data();
    const T* vb = vf.boundary().data();
    const scalar lc = s.limitCoeff;
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            T unc;
            if (f >= v.m.nInternalFaces) {
                const Vec3 k = v.corrVecs[f];
                if (k.x == 0 && k.y == 0 && k.z == 0) return;
                const label bf = f - v.m.nInternalFaces;
                unc = v.m.deltaCoeffs[f] * (vb[bf] - vi[v.m.owner[f]]);
            } else {
                unc = v.m.nonOrthDeltaCoeffs[f] * (vi[v.m.neighbour[f]] - vi[v.m.owner[f]]);
            }
            const scalar lim = minS(lc * std::sqrt(magSqrT(unc)) / ((1 - lc) * std::sqrt(magSqrT(c[f])) + smallNum), 1);
            c[f] = lim * c[f];
        });
}

// Non-orthogonal snGrad correction per internal face:
// k & interpolate(grad(vf)), optionally limited (OpenFOAM limitedSnGrad).
template <class T>
std::unique_ptr<Array<T>> snGradCorrection(const VolField<T>& vf, const SnGradScheme& s, const GradScheme& gs) {
    if (s.kind == SnGradScheme::Kind::uncorrected || s.kind == SnGradScheme::Kind::orthogonal) {
        return nullptr;
    }
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    const auto g = fvc::gradShared(vf, gs);
    const GradType<T>* gi = g->internal().data();
    const GradType<T>* gb = g->boundary().data();
    const BoundaryCoupledView bv = ctx.mesh().boundaryCoupledView();
    const T* vi = vf.internal().data();
    const T* vb = vf.boundary().data();
    auto corr = std::make_unique<Array<T>>(ctx.nFaces());
    T* c = corr->data();
    // relaxed (v2412 relaxedSnGrad): the limiter acts on the relaxed
    // correction, so it is applied after the blend below.
    const bool limited = s.kind == SnGradScheme::Kind::limited && !s.relaxed;
    const scalar lc = s.limitCoeff;
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                // Boundary faces have no correction, except the
                // boundary-coupled ones (FvMesh::boundaryCorrVecs).
                const Vec3 k = v.corrVecs[f];
                if (k.x == 0 && k.y == 0 && k.z == 0) {
                    c[f] = FieldTraits<T>::uniform(0);
                    return;
                }
                const label bf = f - v.m.nInternalFaces;
                const label o = v.m.owner[f];
                GradType<T> gf = gb[bf];
                if (bv.offsets) {
                    // Interpolated across, as the gradient field keeps the
                    // coupled patch.
                    GradType<T> gn = FieldTraits<GradType<T>>::uniform(0);
                    for (label j = bv.offsets[bf]; j < bv.offsets[bf + 1]; ++j) gn += bv.weights[j] * gi[bv.cells[j]];
                    const scalar w = bv.ownerWeight[bf];
                    gf = w * gi[o] + (1 - w) * gn;
                }
                T cr = dotGrad(k, gf);
                if (limited) {
                    const T unc = v.m.deltaCoeffs[f] * (vb[bf] - vi[o]);
                    const scalar lim =
                        minS(lc * std::sqrt(magSqrT(unc)) / ((1 - lc) * std::sqrt(magSqrT(cr)) + smallNum), 1);
                    cr = lim * cr;
                }
                c[f] = cr;
                return;
            }
            const label o = v.m.owner[f], n = v.m.neighbour[f];
            const scalar w = v.m.weights[f];
            const GradType<T> gf = w * (gi[o] - gi[n]) + gi[n];
            T cr = dotGrad(v.corrVecs[f], gf);
            if (limited) {
                const T unc = v.m.nonOrthDeltaCoeffs[f] * (vi[n] - vi[o]);
                const scalar lim =
                    minS(lc * std::sqrt(magSqrT(unc)) / ((1 - lc) * std::sqrt(magSqrT(cr)) + smallNum), 1);
                cr = lim * cr;
            }
            c[f] = cr;
        });
    if (s.relaxed) relaxSnGradCorrection(vf, s, *corr);
    return corr;
}

// Cell gather: out[c] (+)= coeff * sum_f sign * faceVal[f] (active faces).
template <class T>
void surfaceSumKernel(const FvView v, const T* faceVal, scalar coeff, bool divideByVol, bool accumulateOut, T* out) {
    const Word<bool> divideByV{divideByVol}, accumulate{accumulateOut};
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            T s = FieldTraits<T>::uniform(0);
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFacesFoam[k];
                if (f < v.m.nInternalFaces) {
                    s += (v.m.owner[f] == c ? scalar(1) : scalar(-1)) * faceVal[f];
                } else {
                    s += v.boundaryActive[f - v.m.nInternalFaces] * faceVal[f];
                }
            }
            s *= coeff;
            if (divideByV) s /= v.m.V[c];
            out[c] = accumulate ? out[c] + s : s;
        });
}

// Explicit convective face flux phi * (w vP + (1-w) vN + corr)
template <class T>
void convFluxKernel(const FvView v, const scalar* phi, const scalar* w, const T* corr, const T* vi, const T* vb,
                    T* out) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                T val = w[f] * vi[v.m.owner[f]] + (scalar(1) - w[f]) * vi[v.m.neighbour[f]];
                if (corr) val += corr[f];
                out[f] = phi[f] * val;
            } else {
                out[f] = phi[f] * vb[f - v.m.nInternalFaces];
            }
        });
}

template <class T>
void snGradKernel(const FvView v, const T* vi, const T* vb, const T* corr, bool orthogonal, T* out) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                const scalar dc = orthogonal ? v.m.deltaCoeffs[f] : v.m.nonOrthDeltaCoeffs[f];
                T s = dc * (vi[v.m.neighbour[f]] - vi[v.m.owner[f]]);
                if (corr) s += corr[f];
                out[f] = s;
            } else {
                const label bf = f - v.m.nInternalFaces;
                out[f] = v.boundaryActive[bf] * v.m.deltaCoeffs[f] * (vb[bf] - vi[v.m.owner[f]]);
            }
        });
}

// Boundary snGrad of patches whose snGrad is not (face - cell) * deltaCoeffs
// (wedge): overwrites their faces of `out` (indexed by face).
template <class T>
bool overrideSnGrad(const VolField<T>& vf, T* out) {
    bool any = false;
    for (label i = 0; i < vf.nPatches(); ++i) {
        const PatchField<T>& pf = vf.patchField(i);
        if (pf.snGradFromValue() || pf.size() == 0) continue;
        pf.snGrad(vf.internal().data(), out + vf.context().nInternalFaces());
        any = true;
    }
    return any;
}

// Boundary gradient on a constraint patch (symmetry, wedge), as OpenFOAM:
// the gradient's own constraint value (already in gb), corrected so that
// its normal component is the field's snGrad. snb is that snGrad per
// boundary face, or null for (face - cell) * deltaCoeffs.
template <class T>
void gradConstraintPatchKernel(const FvView v, label start, label n, const T* snb, const T* vi, const T* vb,
                               GradType<T>* gb) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const label bf = f - v.m.nInternalFaces;
            const Vec3 nf = v.m.Sf[f] / v.m.magSf[f];
            const T sn = snb ? snb[bf] : (vb[bf] - vi[v.m.owner[f]]) * v.m.deltaCoeffs[f];
            const GradType<T> base = gb[bf];
            gb[bf] = base + outerProduct(nf, sn - dotGrad(nf, base));
        });
}

// Boundary gradient on a patch whose snGrad is zero (zeroGradient), as
// OpenFOAM: the cell gradient minus its normal component, whatever the face
// values (they may be stale, e.g. after an overset interpolation).
template <class T>
void gradZeroSnGradPatchKernel(const FvView v, label start, label n, const GradType<T>* g, GradType<T>* gb) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const label bf = f - v.m.nInternalFaces;
            const Vec3 nf = v.m.Sf[f] / v.m.magSf[f];
            const GradType<T>& gc = g[v.m.owner[f]];
            gb[bf] = gc + outerProduct(nf, T{} - dotGrad(nf, gc));
        });
}

// OpenFOAM v2412 overset patches: the gradient's patch field is itself a
// coupled overset field with unit weights, so its value is the cell's.
template <class T>
void gradCellValuePatchKernel(const FvView v, label start, label n, const GradType<T>* g, GradType<T>* gb) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            gb[f - v.m.nInternalFaces] = g[v.m.owner[f]];
        });
}

template <class T>
VolField<T> laplacianExplicit(const Array<scalar>& gms, const VolField<T>& vf, const LaplacianScheme& s,
                              const GradScheme& gs, const Array<T>* extraFlux = nullptr) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    auto corr = snGradCorrection(vf, s.snGrad, gs);
    Array<T> sn(ctx.nFaces());
    snGradKernel(v, vf.internal().data(), vf.boundary().data(), corr ? corr->data() : nullptr,
                 s.snGrad.kind == SnGradScheme::Kind::orthogonal, sn.data());
    overrideSnGrad(vf, sn.data());
    T* ps = sn.data();
    const scalar* pg = gms.data();
    if (extraFlux) {
        const T* pe = extraFlux->data();
        parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { ps[f] = pg[f] * ps[f] + pe[f]; });
    } else {
        parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { ps[f] = pg[f] * ps[f]; });
    }
    auto out = derivedField<T>(ctx, "laplacian(" + vf.name() + ")");
    surfaceSumKernel(v, sn.data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

// --------------------------------------------------- implicit kernels
template <class T>
void subtractVolumeScaledKernel(const FvView v, const T* d, T* src) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { src[c] -= v.m.V[c] * d[c]; });
}

template <class T>
FvMatrix<T> laplacianImplicit(const Array<scalar>& gms, VolField<T>& psi, const LaplacianScheme& s,
                              const GradScheme& gs, const Array<T>* extraFlux = nullptr) {
    psi.updateGhosts();
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    FvMatrix<T> M(psi);
    const bool orth = s.snGrad.kind == SnGradScheme::Kind::orthogonal;
    {
        scalar* up = M.ldu().upper().data();
        const scalar* pg = gms.data();
        parallel_for(
            v.m.nInternalFaces,
            VELA_LAMBDA(label f) { up[f] = pg[f] * (orth ? v.m.deltaCoeffs[f] : v.m.nonOrthDeltaCoeffs[f]); });
    }
    M.ldu().negSumDiag();

    // Boundary: internalCoeffs = gms*GIC, boundaryCoeffs = -gms*GBC
    Array<T> gic, gbc;
    psi.gradientInternalCoeffs(gic);
    psi.gradientBoundaryCoeffs(gbc);
    {
        T* ic = M.internalCoeffs().data();
        T* bc = M.boundaryCoeffs().data();
        const T* pgic = gic.data();
        const T* pgbc = gbc.data();
        const scalar* pg = gms.data();
        parallel_for(
            v.nActiveBoundaryFaces, VELA_LAMBDA(label bf) {
                const scalar g = v.boundaryActive[bf] * pg[v.m.nInternalFaces + bf];
                ic[bf] = g * pgic[bf];
                bc[bf] = -g * pgbc[bf];
            });
    }

    auto corr = snGradCorrection(psi, s.snGrad, gs);
    if (corr || extraFlux) {
        // Kept with the matrix (for flux()) unless NoFaceFluxCorrection;
        // then the correction's own array takes it (each face reads only
        // its own value), or a local one with an extra flux.
        Array<T> local;
        const bool inPlace = NoFaceFluxCorrection::active() && corr && !extraFlux;
        if (NoFaceFluxCorrection::active() && !inPlace) local = Array<T>(ctx.nFaces());
        Array<T>& ffc = inPlace ? *corr : NoFaceFluxCorrection::active() ? local : M.faceFluxCorrection();
        T* pf = ffc.data();
        const T* pc = corr ? corr->data() : nullptr;
        const T* pe = extraFlux ? extraFlux->data() : nullptr;
        const scalar* pg = gms.data();
        parallel_for(
            v.nActiveFaces, VELA_LAMBDA(label f) {
                if (pe && pc) {
                    pf[f] = pe[f] + pg[f] * pc[f];
                } else if (pe) {
                    pf[f] = pe[f];
                } else {
                    pf[f] = pg[f] * pc[f];
                }
            });
        // source -= V * div(faceFluxCorrection)
        const Overset* ov = ctx.overset();
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (ov && !ov->solving()) {
                // Overset: fvc::div's surfaceIntegrate field interpolates its
                // interpolated cells (correctBoundaryConditions).
                Array<T> d(ctx.nCells());
                surfaceSumKernel(v, ffc.data(), 1, true, false, d.data());
                ov->interpolate(d.data());
                subtractVolumeScaledKernel(v, d.data(), M.source().data());
                return M;
            }
        }
        surfaceSumKernel(v, ffc.data(), -1, false, true, M.source().data());
    }
    return M;
}

// Sf & gamma_f & n (implicit part) and (Sf & gamma_f) - that n (tangential
// part) per face.
void anisotropicGammaKernel(const FvView v, const SymmTensor* gf, scalar* gms, Vec3* corrV) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            const Vec3 Sn = v.m.Sf[f] / v.m.magSf[f];
            const Vec3 SfGamma = dot(v.m.Sf[f], gf[f]);
            const scalar s = dot(SfGamma, Sn);
            gms[f] = s;
            corrV[f] = SfGamma - s * Sn;
        });
}

// corrV & grad(psi)_f with the gradient linearly interpolated (boundary
// faces: the gradient's boundary value).
template <class T>
void tangentialFluxKernel(const FvView v, const Vec3* corrV, const GradType<T>* gi, const GradType<T>* gb, T* out) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                const GradType<T> g = w * (gi[v.m.owner[f]] - gi[v.m.neighbour[f]]) + gi[v.m.neighbour[f]];
                out[f] = dotGrad(corrV[f], g);
            } else {
                out[f] = dotGrad(corrV[f], gb[f - v.m.nInternalFaces]);
            }
        });
}

// The cubic correction is zero on boundary faces here, as OpenFOAM has it
// on uncoupled patches; on coupled ones (cyclic*, processor) it is not, so
// Gauss cubic gradients and divergences refuse those meshes.
void refuseCubicOnCoupled(const FvContext& ctx, const std::string& what) {
    for (const auto& p : ctx.patches()) {
        if (p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0) {
            io::refuse("gradSchemes", what + " on a mesh with the coupled patch " + p.name + " (" + p.type +
                                          "; Gauss cubic is supported on uncoupled meshes)");
        }
    }
}

// Row r of each tensor as a vector.
void tensorRowKernel(label n, const Tensor* t, int r, Vec3* out) {
    if (n <= 0) return;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor& a = t[i];
            out[i] = r == 0 ? Vec3{a.xx, a.xy, a.xz} : r == 1 ? Vec3{a.yx, a.yy, a.yz} : Vec3{a.zx, a.zy, a.zz};
        });
}

}  // namespace

// ==================================================================== fvc
namespace fvc {

SurfaceField<scalar> desHybridBlendingFactor(const FvContext& ctx, const DesHybridScheme& d) {
    return desHybridFactor(ctx, d);
}

template <class T>
SurfaceField<T> interpolate(const VolField<T>& vf) {
    vf.updateGhosts();
    SurfaceField<T> out(vf.context(), "interpolate(" + vf.name() + ")");
    interpLinear(vf.context().view(), vf.internal().data(), vf.boundary().data(), out.values().data());
    return out;
}

template <class T>
SurfaceField<T> interpolate(const surfaceScalarField& phi, const VolField<T>& vf, const InterpScheme& s,
                            const GradScheme& gs) {
    vf.updateGhosts();
    Array<scalar> w;
    std::unique_ptr<Array<T>> corr;
    convectionScheme(phi, vf, s, gs, w, corr);
    const FvView v = vf.context().view();
    SurfaceField<T> out(vf.context(), "interpolate(" + vf.name() + ")");
    T* o = out.values().data();
    const scalar* pw = w.data();
    const T* pc = corr ? corr->data() : nullptr;
    const T* vi = vf.internal().data();
    const T* vb = vf.boundary().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                T val = pw[f] * vi[v.m.owner[f]] + (scalar(1) - pw[f]) * vi[v.m.neighbour[f]];
                if (pc) val += pc[f];
                o[f] = val;
            } else {
                o[f] = vb[f - v.m.nInternalFaces];
            }
        });
    return out;
}

volScalarField div(const surfaceScalarField& phi, const volScalarField& vf, const Array<scalar>& weights) {
    vf.updateGhosts();
    const FvView v = vf.context().view();
    surfaceScalarField flux(vf.context(), "phi*" + vf.name(), scalar(0));
    scalar* o = flux.values().data();
    const scalar* pw = weights.data();
    const scalar* ph = phi.values().data();
    const scalar* vi = vf.internal().data();
    const scalar* vb = vf.boundary().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            o[f] =
                ph[f] * (f < v.m.nInternalFaces ? pw[f] * vi[v.m.owner[f]] + (scalar(1) - pw[f]) * vi[v.m.neighbour[f]]
                                                : vb[f - v.m.nInternalFaces]);
        });
    return div(flux);
}

// OpenFOAM skewCorrectionVectors: Cpf - ((Sf & Cpf)/(Sf & d)) d per
// internal face (Cpf = Cf - C_owner, d = C_neighbour - C_owner); the mesh is
// skew when max(|scv| deltaCoeffs) >= 1e-5 over all processors. Returns
// false, with no vectors, on a mesh that is not skew. Coupled (processor,
// cyclic) faces are internal faces with a ghost neighbour: OpenFOAM's
// coupled-patch vectors, with the patch delta C_ghost - C_owner.
bool skewCorrectionVectors(const FvContext& ctx, Array<Vec3>& scv) {
    const FvView v = ctx.view();
    const label nIn = v.m.nInternalFaces;
    scv = Array<Vec3>(nIn);
    Array<scalar> coeff(nIn);
    Vec3* s = scv.data();
    scalar* k = coeff.data();
    parallel_for(
        nIn, VELA_LAMBDA(label f) {
            const label o = v.m.owner[f];
            const Vec3 d = v.m.C[v.m.neighbour[f]] - v.m.C[o];
            const Vec3 Cpf = v.m.Cf[f] - v.m.C[o];
            const Vec3 Sf = v.m.Sf[f];
            s[f] = Cpf - (dot(Sf, Cpf) / dot(Sf, d)) * d;
            k[f] = mag(s[f]) * (scalar(1) / mag(d));
        });
    double skew = nIn == 0 ? 0.0 : static_cast<double>(linalg::maxMag(coeff.span()));
    if (parallel::active()) {
        const std::vector<double> all = parallel::allGathervOf(std::vector<double>{skew});
        skew = *std::max_element(all.begin(), all.end());
    }
    if (nIn == 0 || skew < 1e-5) {
        scv = Array<Vec3>();
        return false;
    }
    return true;
}

// skewCorrected: adds scv & linear(gaussGrad(vf.component(i))) to the
// internal face values (OpenFOAM skewCorrected::skewCorrection). The
// gradient is Gauss linear whatever gradSchemes says. Returns false (adds
// nothing) on a mesh that is not skew.
template <class T>
bool addSkewCorrection(const VolField<T>& vf, T* faceValues) {
    // Instantiated for scalar and vector fields only.
    const FvContext& ctx = vf.context();
    Array<Vec3> scv;
    if (!skewCorrectionVectors(ctx, scv)) return false;
    vf.updateGhosts();
    const auto g = grad(vf, GradScheme{});
    g.updateGhosts();  // coupled faces interpolate with the other side's gradient
    const GradType<T>* gi = g.internal().data();
    const Vec3* s = scv.data();
    const FvView v = ctx.view();
    parallel_for(
        v.m.nInternalFaces, VELA_LAMBDA(label f) {
            const scalar w = v.m.weights[f];
            const GradType<T> gn = gi[v.m.neighbour[f]];
            const GradType<T> gf = w * (gi[v.m.owner[f]] - gn) + gn;
            faceValues[f] += dotGrad(s[f], gf);
        });
    return true;
}

template <class T>
bool addSkewCorrection(const FvContext& ctx, const std::string& name, const T* internal, const T* boundary,
                       T* faceValues) {
    auto f = derivedField<T>(ctx, name);
    T* fi = f.internal().data();
    T* fb = f.boundary().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { fi[c] = internal[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { fb[b] = boundary[b]; });
    return addSkewCorrection(f, faceValues);
}

template <class T>
SurfaceField<T> interpolateDefault(const VolField<T>& vf) {
    auto out = interpolate(vf);
    if (vf.context().skewCorrectedInterpolation()) addSkewCorrection(vf, out.values().data());
    return out;
}

// harmonic: 1/(reverse-linear interpolate of 1/gamma), with OpenFOAM's
// arithmetic (the reciprocals are taken of the boundary values too).
surfaceScalarField interpolateHarmonic(const volScalarField& g) {
    g.updateGhosts();
    const FvView v = g.context().view();
    surfaceScalarField out(g.context(), "harmonic(" + g.name() + ")");
    const scalar* gi = g.internal().data();
    const scalar* gb = g.boundary().data();
    scalar* o = out.values().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f < v.m.nInternalFaces) {
                const scalar lambda = 1 - v.m.weights[f];
                const scalar iP = 1 / gi[v.m.owner[f]], iN = 1 / gi[v.m.neighbour[f]];
                o[f] = 1 / (lambda * (iP - iN) + iN);
            } else {
                o[f] = 1 / (1 / gb[f - v.m.nInternalFaces]);
            }
        });
    return out;
}

surfaceScalarField flux(const volVectorField& U) {
    U.updateGhosts();
    const FvContext& ctx = U.context();
    const FvView v = ctx.view();
    auto Uf = interpolate(U);
    surfaceScalarField phi(ctx, "phi");
    scalar* p = phi.values().data();
    const Vec3* u = Uf.values().data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { p[f] = v.active(f) * dot(u[f], v.m.Sf[f]); });
    if (ctx.skewCorrectedInterpolation()) {
        // dotInterpolate: Sf & linear + Sf & skew correction.
        Array<Vec3> c(ctx.nFaces());
        Vec3* pc = c.data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { pc[f] = Vec3{}; });
        if (addSkewCorrection(U, pc))
            parallel_for(v.m.nInternalFaces, VELA_LAMBDA(label f) { p[f] += dot(v.m.Sf[f], pc[f]); });
    }
    return phi;
}

// OpenFOAM v1912 pointLinear::correction on internal faces: the face is
// fanned into triangles (the linear-interpolation point between the two
// cell centres, and each edge); the face value is the area-weighted mean of
// the triangle averages (linear face value + the two point values, from
// volPointInterpolation), and the correction is that mean minus the linear
// face value. Boundary faces get none (coupled patches are refused). Host
// work: the cell-to-point interpolation is the sampling one.
// The processor patches of the context's mesh as the point interpolation
// needs them (rebuilt from the couplings: the neighbouring process and the
// message tag of each processor patch).
std::vector<parallel::ProcessorPatch> contextProcessorPatches(const FvContext& ctx) {
    std::vector<parallel::ProcessorPatch> out;
    const PolyMesh& pm = *ctx.registry().polyMesh();
    const Couplings& cp = ctx.mesh().couplings();
    label ghost = 0;
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const Patch& p = pm.patches[i];
        if (p.type != "processor") continue;
        parallel::ProcessorPatch pp;
        pp.patchi = static_cast<label>(i);
        pp.neighbProcNo = i < cp.patchNeighbProc.size() ? cp.patchNeighbProc[i] : -1;
        pp.tag = i < cp.patchProcTag.size() ? cp.patchProcTag[i] : 0;
        pp.start = p.start;
        pp.size = p.size;
        pp.ghostStart = ghost;
        ghost += p.size;
        out.push_back(pp);
    }
    return out;
}

functionObjects::CellPointInterpolation makePointInterpolation(const FvContext& ctx) {
    const PolyMesh& pm = *ctx.registry().polyMesh();
    if (dist::active()) return functionObjects::CellPointInterpolation(pm, contextProcessorPatches(ctx));
    return functionObjects::CellPointInterpolation(pm);
}

class PointLinearData : public RegistryObject {
public:
    explicit PointLinearData(const FvContext& ctx)
        : interp(makePointInterpolation(ctx)), version(ctx.mesh().geometryVersion()) {
        const label nf = ctx.nFaces();
        Array<scalar> w(nf);
        linalg::copy(w.span(), Span<const scalar>(ctx.view().m.weights, nf));
        weights = w.toHost();
        // fv face of each internal poly face (for the owner-cell-numbered weight).
        const std::vector<label>& polyFace = ctx.mesh().polyFaces();
        const label nInt = ctx.nInternalFaces();
        fvFace.assign(static_cast<std::size_t>(nInt), -1);
        for (label f = 0; f < nInt; ++f) {
            const label pf = polyFace[static_cast<std::size_t>(f)];
            if (pf < nInt) fvFace[static_cast<std::size_t>(pf)] = f;
        }
        for (label f = 0; f < nInt; ++f)
            if (fvFace[static_cast<std::size_t>(f)] < 0) fvFace[static_cast<std::size_t>(f)] = f;
        // Processor faces: mesh.C()'s processor patch values, which are the
        // neighbouring cells' centres as received (an evaluated processor
        // patch field holds the neighbour's values), by poly face.
        if (dist::active()) {
            const PolyMesh& pm = *ctx.registry().polyMesh();
            const std::vector<Vec3>& C = ctx.mesh().hostGeometry().cellCentres;
            const std::vector<parallel::ProcessorPatch> procs = contextProcessorPatches(ctx);
            label n = 0;
            for (const auto& pp : procs) n += pp.size;
            std::vector<Vec3> own(static_cast<std::size_t>(n));
            for (const auto& pp : procs)
                for (label k = 0; k < pp.size; ++k)
                    own[static_cast<std::size_t>(pp.ghostStart + k)] =
                        C[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pp.start + k)])];
            const std::vector<Vec3> nbr = parallel::exchangeFaceVectors(procs, own);
            for (const auto& pp : procs)
                for (label k = 0; k < pp.size; ++k)
                    procNbrC[pp.start + k] = nbr[static_cast<std::size_t>(pp.ghostStart + k)];
        }
    }
    functionObjects::CellPointInterpolation interp;
    std::uint64_t version;  // mesh geometry it was built for (moving meshes rebuild)
    std::vector<scalar> weights;
    std::vector<label> fvFace;
    std::unordered_map<label, Vec3> procNbrC;
};

template <class T>
Array<T> pointLinearCorrection(const VolField<T>& vf) {
    const FvContext& ctx = vf.context();
    const PolyMesh* pm = ctx.registry().polyMesh();
    const Couplings& cp = ctx.mesh().couplings();
    // Cyclic and processor patches only (OpenFOAM's coupled-patch
    // correction below); the point interpolation across the others
    // (AMI, ACMI, processorCyclic, non-conformal couples) is not checked.
    bool other = !pm || ctx.overset();
    if (pm)
        for (const Patch& p : pm->patches)
            other = other || ((isCoupledPatchType(p.type) || p.type == "processorCyclic") && p.type != "cyclic" &&
                              p.type != "processor");
    for (const char g : cp.ghostPlaceholder) other = other || g;
    if (other)
        io::refuse("gradSchemes", "Gauss pointLinear gradient of " + vf.name() +
                                      " on a mesh with coupled patches other than cyclic and processor ones");
    FieldRegistry& reg = ctx.registry();
    auto data = std::dynamic_pointer_cast<PointLinearData>(reg.object("fv:pointLinear"));
    if (!data || data->version != ctx.mesh().geometryVersion()) {
        data = std::make_shared<PointLinearData>(ctx);
        reg.storeObject("fv:pointLinear", data);
    }
    const std::vector<T> cv = vf.internalToHost();
    const std::vector<T> pv = data->interp.pointValues(cv, vf.boundaryToHost());
    // Coupled faces (internal faces with a ghost neighbour): the ghost
    // values (transformed) and centres, the faces' own centres.
    const label nG = cp.nGhosts;
    std::vector<T> gv;
    std::vector<Vec3> gCf;
    std::vector<label> fvNbr;
    if (nG > 0) {
        vf.updateGhosts();
        gv = vf.internal().toHost();
        const FvView fvv = ctx.view();
        gCf.resize(static_cast<std::size_t>(ctx.nFaces()));
        mem::copyBackendToHost(gCf.data(), fvv.m.Cf, gCf.size() * sizeof(Vec3));
        fvNbr.resize(static_cast<std::size_t>(ctx.nInternalFaces()));
        mem::copyBackendToHost(fvNbr.data(), fvv.m.neighbour, fvNbr.size() * sizeof(label));
    }
    const label nPolyInt = pm->nInternalFaces();
    const std::vector<Vec3>& C = ctx.mesh().hostGeometry().cellCentres;
    const std::vector<label>& polyFace = ctx.mesh().polyFaces();
    const label nf = ctx.nFaces(), nInt = ctx.nInternalFaces();
    std::vector<T> corr(static_cast<std::size_t>(nf), T{});
    const auto triMag = [](const Vec3& a, const Vec3& b, const Vec3& c) {
        const Vec3 x = cross(b - a, c - a);
        return scalar(0.5) * std::sqrt(x.x * x.x + x.y * x.y + x.z * x.z);
    };
    for (label f = 0; f < nInt; ++f) {
        const label pf = polyFace[static_cast<std::size_t>(f)];
        if (pf >= nPolyInt) {
            // A coupled face, from this side (OpenFOAM's coupled-patch loop):
            // the fan point between the owner centre and the patch value of
            // mesh.C(), which is the face centre on a cyclic patch (C's
            // cyclic patches are sliced face centres) and the neighbouring
            // cell's centre on a processor patch (an evaluated processor
            // patch field holds the neighbour's values); the face value is
            // the linear interpolate with the ghost value.
            const label o = pm->owner[static_cast<std::size_t>(pf)];
            const label j = fvNbr[static_cast<std::size_t>(f)];
            const scalar w = data->weights[static_cast<std::size_t>(f)];
            const Vec3& Co = C[static_cast<std::size_t>(o)];
            const auto pc = data->procNbrC.find(pf);
            const Vec3 nbrC = pc != data->procNbrC.end() ? pc->second : gCf[static_cast<std::size_t>(f)];
            const Vec3 pi = w * Co + (scalar(1) - w) * nbrC;
            const T sf = w * cv[static_cast<std::size_t>(o)] + (scalar(1) - w) * gv[static_cast<std::size_t>(j)];
            const label* v = pm->face(pf);
            const label nv = pm->faceSize(pf);
            const auto P = [&](label k) { return pm->points[static_cast<std::size_t>(v[k])]; };
            const auto V = [&](label k) { return pv[static_cast<std::size_t>(v[k])]; };
            scalar at = triMag(pi, P(0), P(nv - 1));
            scalar sumAt = at;
            T sumPsip = at * (scalar(1) / scalar(3)) * (sf + V(0) + V(nv - 1));
            for (label k = 1; k < nv; ++k) {
                at = triMag(pi, P(k), P(k - 1));
                sumAt += at;
                sumPsip = sumPsip + at * (scalar(1) / scalar(3)) * (sf + V(k) + V(k - 1));
            }
            corr[static_cast<std::size_t>(f)] = sumPsip / sumAt - sf;
            continue;
        }
        const label o = pm->owner[static_cast<std::size_t>(pf)], n = pm->neighbour[static_cast<std::size_t>(pf)];
        // OpenFOAM (v1912 to v2412) places the fan point with the weight of
        // the face numbered like the OWNER CELL (w[owner[facei]]), not this
        // face's own weight; the face value itself uses the right weight.
        const label wf = o < nInt ? data->fvFace[static_cast<std::size_t>(o)] : f;
        const scalar w = data->weights[static_cast<std::size_t>(wf)];
        const scalar wOwn = data->weights[static_cast<std::size_t>(f)];
        const Vec3 pi = w * C[static_cast<std::size_t>(o)] + (scalar(1) - w) * C[static_cast<std::size_t>(n)];
        const T sf = wOwn * cv[static_cast<std::size_t>(o)] + (scalar(1) - wOwn) * cv[static_cast<std::size_t>(n)];
        const label* v = pm->face(pf);
        const label nv = pm->faceSize(pf);
        const auto P = [&](label k) { return pm->points[static_cast<std::size_t>(v[k])]; };
        const auto V = [&](label k) { return pv[static_cast<std::size_t>(v[k])]; };
        scalar at = triMag(pi, P(0), P(nv - 1));
        scalar sumAt = at;
        T sumPsip = at * (scalar(1) / scalar(3)) * (sf + V(0) + V(nv - 1));
        for (label k = 1; k < nv; ++k) {
            at = triMag(pi, P(k), P(k - 1));
            sumAt += at;
            sumPsip = sumPsip + at * (scalar(1) / scalar(3)) * (sf + V(k) + V(k - 1));
        }
        corr[static_cast<std::size_t>(f)] = sumPsip / sumAt - sf;
    }
    return Array<T>(corr);
}

// OpenFOAM's pointCellsLeastSquares: least squares over every cell that
// shares a point with the cell, and every boundary face (not empty, not
// coupled) that does, with weights 1/|d|^2 (d to the cell or face centre).
// Per cell the stencil is the cell itself, then the other cells and the
// boundary faces (as nCells + boundary face index) in increasing order; the
// vectors are OpenFOAM's LeastSquaresVectors, computed once on the host.
class PointCellsLSData : public RegistryObject {
public:
    explicit PointCellsLSData(const FvContext& ctx) {
        const PolyMesh& pm = *ctx.registry().polyMesh();
        const label nCells = pm.nCells, nInt = pm.nInternalFaces(), nb = pm.nBoundaryFaces();
        const MeshGeometry& geo = ctx.mesh().hostGeometry();
        // Boundary faces that join the stencils, and their fv numbers.
        const std::vector<label>& polyFace = ctx.mesh().polyFaces();
        std::vector<label> fvOf(static_cast<std::size_t>(pm.nFaces()), -1);
        for (std::size_t f = 0; f < polyFace.size(); ++f)
            if (polyFace[f] >= 0) fvOf[static_cast<std::size_t>(polyFace[f])] = static_cast<label>(f);
        // Valid boundary faces: not empty, not processor (coupled) faces.
        std::vector<char> valid(static_cast<std::size_t>(nb), 1);
        std::vector<char> onProc(static_cast<std::size_t>(pm.nPoints()), 0);
        for (const Patch& p : pm.patches) {
            const bool proc = p.type == "processor" || p.type == "processorCyclic";
            if (p.type == "empty" || proc)
                for (label i = 0; i < p.size; ++i) valid[static_cast<std::size_t>(p.start - nInt + i)] = 0;
            if (proc)
                for (label f = p.start; f < p.start + p.size; ++f)
                    for (label k = 0; k < pm.faceSize(f); ++k) onProc[static_cast<std::size_t>(pm.face(f)[k])] = 1;
        }
        const bool decomposed = ctx.processorHalo() && parallel::nRanks() > 1;
        long long keyOffset = 0;
        if (decomposed) {
            const std::vector<long long> sizes =
                parallel::allGathervOf(std::vector<long long>{static_cast<long long>(nCells + nb)});
            for (int r = 0; r < parallel::myRank(); ++r) keyOffset += sizes[static_cast<std::size_t>(r)];
        }
        // Point -> cells and point -> valid boundary faces (local id, key).
        std::vector<std::vector<std::pair<label, long long>>> pointMembers(static_cast<std::size_t>(pm.nPoints()));
        for (label f = 0; f < pm.nFaces(); ++f) {
            const label* fv = pm.face(f);
            for (label k = 0; k < pm.faceSize(f); ++k) {
                auto& m = pointMembers[static_cast<std::size_t>(fv[k])];
                const label o = pm.owner[static_cast<std::size_t>(f)];
                m.emplace_back(o, keyOffset + o);
                if (f < nInt) {
                    const label n = pm.neighbour[static_cast<std::size_t>(f)];
                    m.emplace_back(n, keyOffset + n);
                } else if (valid[static_cast<std::size_t>(f - nInt)]) {
                    const label fvf = fvOf[static_cast<std::size_t>(f)];
                    m.emplace_back(nCells + (fvf >= 0 ? fvf - ctx.nInternalFaces() : f - nInt),
                                   keyOffset + nCells + (f - nInt));
                }
            }
        }
        std::vector<std::vector<label>> cellPoints(static_cast<std::size_t>(nCells));
        for (label f = 0; f < pm.nFaces(); ++f) {
            const label* fv = pm.face(f);
            for (label k = 0; k < pm.faceSize(f); ++k) {
                cellPoints[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])].push_back(fv[k]);
                if (f < nInt)
                    cellPoints[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])].push_back(fv[k]);
            }
        }
        // Boundary face centres by fv boundary index.
        std::vector<Vec3> bCf(static_cast<std::size_t>(ctx.nBoundaryFaces()));
        for (label f = nInt; f < pm.nFaces(); ++f) {
            const label fvf = fvOf[static_cast<std::size_t>(f)];
            const label b = fvf >= 0 ? fvf - ctx.nInternalFaces() : f - nInt;
            if (b >= 0 && b < static_cast<label>(bCf.size()))
                bCf[static_cast<std::size_t>(b)] =
                    geo.faceCentres[static_cast<std::size_t>(fvf >= 0 ? fvf : f)];  // fv numbering
        }
        // Decomposed runs: the cells and boundary faces of the other
        // processors that share a point with this one (OpenFOAM's
        // CPCCellToCellStencil collects them through the coupled points).
        // Points are matched by their coordinates, which decomposePar writes
        // identically on every processor. Remote members get local ids from
        // nCells + nBoundaryFaces on.
        const label nLocal = nCells + ctx.nBoundaryFaces();
        std::vector<std::vector<std::pair<label, long long>>> remoteOfPoint;
        if (decomposed) {
            struct Rec {
                double px, py, pz, cx, cy, cz;
                long long key;
            };
            std::vector<Rec> mine;
            for (label pt = 0; pt < pm.nPoints(); ++pt) {
                if (!onProc[static_cast<std::size_t>(pt)]) continue;
                const Vec3 x = pm.points[static_cast<std::size_t>(pt)];
                std::vector<std::pair<label, long long>> mem = pointMembers[static_cast<std::size_t>(pt)];
                std::sort(mem.begin(), mem.end());
                mem.erase(std::unique(mem.begin(), mem.end()), mem.end());
                for (const auto& [m, key] : mem) {
                    const Vec3 c = m < nCells ? geo.cellCentres[static_cast<std::size_t>(m)]
                                              : bCf[static_cast<std::size_t>(m - nCells)];
                    mine.push_back(Rec{x.x, x.y, x.z, c.x, c.y, c.z, key});
                    publishedLocal.push_back(m);
                }
            }
            std::vector<int> counts;
            const std::vector<Rec> all = parallel::allGathervOf(mine, &counts);
            std::vector<long long> first(counts.size() + 1, 0);
            for (std::size_t r = 0; r < counts.size(); ++r) first[r + 1] = first[r] + counts[r];
            const int me = parallel::myRank();
            std::map<std::array<double, 3>, label> pointOf;
            for (label pt = 0; pt < pm.nPoints(); ++pt)
                if (onProc[static_cast<std::size_t>(pt)]) {
                    const Vec3 x = pm.points[static_cast<std::size_t>(pt)];
                    pointOf[{x.x, x.y, x.z}] = pt;
                }
            remoteOfPoint.resize(static_cast<std::size_t>(pm.nPoints()));
            std::map<long long, label> remoteId;
            for (std::size_t r = 0; r < counts.size(); ++r) {
                if (static_cast<int>(r) == me) continue;
                for (long long i = first[r]; i < first[r + 1]; ++i) {
                    const Rec& q = all[static_cast<std::size_t>(i)];
                    const auto it = pointOf.find({q.px, q.py, q.pz});
                    if (it == pointOf.end()) continue;
                    auto [rit, fresh] = remoteId.emplace(q.key, static_cast<label>(remoteSource.size()));
                    if (fresh) {
                        remoteSource.push_back(i);
                        remoteCentre.push_back(
                            Vec3{static_cast<scalar>(q.cx), static_cast<scalar>(q.cy), static_cast<scalar>(q.cz)});
                    }
                    remoteOfPoint[static_cast<std::size_t>(it->second)].emplace_back(nLocal + rit->second, q.key);
                }
            }
        }
        // dd0: 1 on the diagonal of the directions not solved (2D).
        const scalar e0 = ctx.solveDirection(0) ? 0 : 1, e1 = ctx.solveDirection(1) ? 0 : 1,
                     e2 = ctx.solveDirection(2) ? 0 : 1;
        std::vector<label> off(1, 0), ent;
        std::vector<Vec3> vec;
        for (label c = 0; c < nCells; ++c) {
            // Stencil members in increasing key (global number) order.
            std::vector<std::pair<long long, label>> keyed;
            for (label pt : cellPoints[static_cast<std::size_t>(c)]) {
                for (const auto& [m, key] : pointMembers[static_cast<std::size_t>(pt)])
                    if (m != c) keyed.emplace_back(key, m);
                if (!remoteOfPoint.empty())
                    for (const auto& [m, key] : remoteOfPoint[static_cast<std::size_t>(pt)]) keyed.emplace_back(key, m);
            }
            std::sort(keyed.begin(), keyed.end());
            keyed.erase(std::unique(keyed.begin(), keyed.end()), keyed.end());
            std::vector<label> st(keyed.size());
            for (std::size_t j = 0; j < keyed.size(); ++j) st[j] = keyed[j].second;
            const Vec3 c0 = geo.cellCentres[static_cast<std::size_t>(c)];
            std::vector<Vec3> l(st.size());
            scalar xx = e0, xy = 0, xz = 0, yy = e1, yz = 0, zz = e2;
            for (std::size_t j = 0; j < st.size(); ++j) {
                const label m = st[j];
                const Vec3 x = m < nCells   ? geo.cellCentres[static_cast<std::size_t>(m)]
                               : m < nLocal ? bCf[static_cast<std::size_t>(m - nCells)]
                                            : remoteCentre[static_cast<std::size_t>(m - nLocal)];
                Vec3 d = x - c0;
                const scalar m2 = d.x * d.x + d.y * d.y + d.z * d.z;
                xx += d.x * d.x / m2;
                xy += d.x * d.y / m2;
                xz += d.x * d.z / m2;
                yy += d.y * d.y / m2;
                yz += d.y * d.z / m2;
                zz += d.z * d.z / m2;
                l[j] = d / m2;
            }
            // inv: adjunct / det (OpenFOAM's SymmTensor::inv), less dd0.
            const scalar det = xx * yy * zz + xy * yz * xz + xz * xy * yz - xx * yz * yz - xy * xy * zz - xz * yy * xz;
            const scalar ixx = (yy * zz - yz * yz) / det - e0, ixy = (xz * yz - xy * zz) / det,
                         ixz = (xy * yz - xz * yy) / det, iyy = (xx * zz - xz * xz) / det - e1,
                         iyz = (xy * xz - xx * yz) / det, izz = (xx * yy - xy * xy) / det - e2;
            ent.push_back(c);
            vec.push_back(Vec3{});
            const std::size_t self = vec.size() - 1;
            for (std::size_t j = 0; j < st.size(); ++j) {
                const Vec3 d = l[j];
                const Vec3 w{ixx * d.x + ixy * d.y + ixz * d.z, ixy * d.x + iyy * d.y + iyz * d.z,
                             ixz * d.x + iyz * d.y + izz * d.z};
                ent.push_back(st[j]);
                vec.push_back(w);
                vec[self] = vec[self] - w;
            }
            off.push_back(static_cast<label>(ent.size()));
        }
        offsets = Array<label>(off);
        entries = Array<label>(ent);
        vectors = Array<Vec3>(vec);
    }
    Array<label> offsets, entries;
    Array<Vec3> vectors;
    // Decomposed runs: the local members this processor publishes (one per
    // coupled point and member, in the gathered order), and for each remote
    // member its position in the gathered list and its centre.
    std::vector<label> publishedLocal;
    std::vector<long long> remoteSource;
    std::vector<Vec3> remoteCentre;
};

template <class T>
void pointCellsLSGrad(const VolField<T>& vf, GradType<T>* g) {
    const FvContext& ctx = vf.context();
    const label nProcGhosts = ctx.processorHalo() ? ctx.processorHalo()->nGhosts() : 0;
    if (!ctx.registry().polyMesh() || ctx.mesh().couplings().nGhosts != nProcGhosts || ctx.overset() ||
        ctx.mesh().moving())
        io::refuse("gradSchemes", "pointCellsLeastSquares gradient of " + vf.name() +
                                      " on a moving mesh or one with cyclic or overset patches (supported on "
                                      "static uncoupled and decomposed meshes)");
    for (const Patch& p : ctx.registry().polyMesh()->patches)
        if (p.type == "wedge")
            io::refuse("gradSchemes", "pointCellsLeastSquares gradient of " + vf.name() + " on a wedge mesh");
    FieldRegistry& reg = ctx.registry();
    auto data = std::dynamic_pointer_cast<PointCellsLSData>(reg.object("fv:pointCellsLS"));
    if (!data) {
        data = std::make_shared<PointCellsLSData>(ctx);
        reg.storeObject("fv:pointCellsLS", data);
    }
    const label nCells = ctx.nCells();
    const label nLocal = nCells + ctx.nBoundaryFaces();
    // Values of the other processors' members (collective in decomposed runs).
    Array<T> remote(static_cast<label>(data->remoteSource.size()));
    if (ctx.processorHalo() && parallel::nRanks() > 1) {
        const std::vector<T> hi = vf.internalToHost(), hb = vf.boundaryToHost();
        std::vector<T> pub;
        pub.reserve(data->publishedLocal.size());
        for (label m : data->publishedLocal)
            pub.push_back(m < nCells ? hi[static_cast<std::size_t>(m)] : hb[static_cast<std::size_t>(m - nCells)]);
        const std::vector<T> all = parallel::allGathervOf(pub);
        std::vector<T> rv(data->remoteSource.size());
        for (std::size_t i = 0; i < rv.size(); ++i) rv[i] = all[static_cast<std::size_t>(data->remoteSource[i])];
        if (!rv.empty()) remote = Array<T>(rv);
    }
    const label* off = data->offsets.data();
    const label* ent = data->entries.data();
    const Vec3* w = data->vectors.data();
    const T* vi = vf.internal().data();
    const T* vb = vf.boundary().data();
    const T* vr = remote.data();
    parallel_for(
        nCells, VELA_LAMBDA(label c) {
            GradType<T> G{};
            for (label k = off[c]; k < off[c + 1]; ++k) {
                const label e = ent[k];
                G += outerProduct(w[k], e < nCells ? vi[e] : e < nLocal ? vb[e - nCells] : vr[e - nLocal]);
            }
            g[c] = G;
        });
}

// OpenFOAM's fourthGrad: the leastSquares gradient g2, then per internal
// face, with dd = 0.5 d.(g2_N - g2_P), the owner loses lambda lsP dd and the
// neighbour (1 - lambda) lsN dd (lsP/lsN the leastSquares vectors), in face
// order (internal faces, then coupled faces: a coupled face's neighbour is
// a ghost cell holding the other side's g2).
template <class T>
void fourthGradKernel(const FvView v, const GradType<T>* g2, GradType<T>* g) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            GradType<T> G = g2[c];
            const scalar* inv = v.lsInvDd + 6 * c;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFacesFoam[k];  // internal, then coupled faces
                if (f >= v.m.nInternalFaces) continue;
                const label o = v.m.owner[f], n = v.m.neighbour[f];
                const T dd = scalar(0.5) * dotGrad(v.m.C[n] - v.m.C[o], g2[n] - g2[o]);
                const Vec3 d = lsDelta(v, c, f);
                const Vec3 lsv = symMul(inv, d) * (lsFaceWeight(v, c, f) / magSqr(d));
                const scalar lambda = o == c ? v.m.weights[f] : scalar(1) - v.m.weights[f];
                G -= outerProduct(lambda * lsv, dd);
            }
            g[c] = G;
        });
}

template <class T>
VolField<GradType<T>> gradUncached(const VolField<T>& vf, const GradScheme& s) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    if (s.kind == GradScheme::Kind::leastSquares) ctx.leastSquares();
    const FvView v = ctx.view();
    auto g = derivedField<GradType<T>>(ctx, "grad(" + vf.name() + ")");
    const T* vi = vf.internal().data();
    const T* vb = vf.boundary().data();
    // v2412: the overset patch is coupled with weights 1, so its face
    // value in the interpolation is the current cell value, not the
    // stored patch value (stale after the mesh update's interpolation).
    // Derived fields (magSqr(U) of the limiters, ...) have the overset
    // patch too, since it is a constraint type: go by the mesh patch.
    // leastSquares instead takes the patch field's patchNeighbourField,
    // which v2412's overset condition returns as zero, with the face
    // vectors of an uncoupled patch (the weights' patch is calculated).
    const bool lsZero = s.kind == GradScheme::Kind::leastSquares && !std::getenv("VELA_OVERSET_LS_CELL");
    Array<T> vbOverset;
    if (io::v2412Dialect() && ctx.overset()) {
        const auto& mp = ctx.mesh().patches();
        bool any = false;
        for (label i = 0; i < vf.nPatches(); ++i) any = any || (vf.patchField(i).size() > 0 && mp[i].type == "overset");
        if (any) {
            vbOverset = vf.boundary().clone();
            T* ob = vbOverset.data();
            for (label i = 0; i < vf.nPatches(); ++i) {
                const PatchField<T>& pf = vf.patchField(i);
                if (pf.size() == 0 || mp[i].type != "overset") continue;
                const label start = pf.start();
                parallel_for(
                    pf.size(), VELA_LAMBDA(label j) {
                        const label f = start + j;
                        ob[f - v.m.nInternalFaces] = lsZero ? FieldTraits<T>::uniform(0) : vi[v.m.owner[f]];
                    });
            }
            vb = vbOverset.data();
        }
    }
    if (s.kind == GradScheme::Kind::leastSquares) {
        lsGradKernel(v, vi, vb, g.internal().data());
    } else if (s.kind == GradScheme::Kind::pointCellsLeastSquares) {
        pointCellsLSGrad(vf, g.internal().data());
    } else if (s.kind == GradScheme::Kind::fourth) {
        if (ctx.overset()) io::refuse("gradSchemes", "fourth gradient of " + vf.name() + " on an overset mesh");
        ctx.leastSquares();
        GradScheme ls;
        ls.kind = GradScheme::Kind::leastSquares;
        const auto g2 = gradUncached(vf, ls);
        // Coupled faces (internal faces with a ghost neighbour) take the
        // neighbour's leastSquares gradient: OpenFOAM's patchNeighbourField.
        g2.updateGhosts();
        fourthGradKernel<T>(ctx.view(), g2.internal().data(), g.internal().data());
    } else if (s.kind == GradScheme::Kind::gaussCubic) {
        // Face values linear + the cubic correction, which takes the Gauss
        // linear gradient of the field (OpenFOAM's cubic::correction).
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            refuseCubicOnCoupled(ctx, "Gauss cubic gradient of " + vf.name());
            const auto g0 = gradUncached(vf, GradScheme{});
            Array<T> corr(ctx.nFaces());
            cubicCorr<T>(v, vi, g0.internal().data(), corr.data());
            gaussGradKernel(v, vi, vb, g.internal().data(), corr.data());
        } else {
            io::refuse("gradSchemes", "Gauss cubic gradient of " + vf.name() + " (scalars and vectors are supported)");
        }
    } else if (s.pointLinear) {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            const Array<T> corr = pointLinearCorrection(vf);
            gaussGradKernel(v, vi, vb, g.internal().data(), corr.data());
        } else {
            io::refuse("gradSchemes",
                       "Gauss pointLinear gradient of " + vf.name() + " (scalars and vectors are supported)");
        }
    } else if (s.skewCorrected) {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            Array<T> corr(ctx.nFaces());
            T* c = corr.data();
            parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { c[f] = FieldTraits<T>::uniform(0); });
            addSkewCorrection(vf, c);  // nothing on a mesh that is not skew
            gaussGradKernel(v, vi, vb, g.internal().data(), c);
        } else {
            io::refuse("gradSchemes",
                       "Gauss skewCorrected gradient of " + vf.name() + " (scalars and vectors are supported)");
        }
    } else if (s.iterations > 0) {
        // OpenFOAM v2412 iterativeGaussGrad (a gradient relaxation factor in
        // fvSolution, which no tutorial sets, is not applied).
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (ctx.mesh().couplings().nGhosts > 0 || dist::active() || ctx.overset())
                io::refuse("gradSchemes", "iterativeGauss gradient of " + vf.name() +
                                              " on a mesh with coupled or processor patches (supported on uncoupled "
                                              "meshes)");
            gaussGradKernel(v, vi, vb, g.internal().data());
            Array<T> corr(ctx.nFaces());
            for (int it = 0; it < s.iterations; ++it) {
                skewGradCorrKernel<T>(v, g.internal().data(), corr.data());
                gaussGradKernel(v, vi, vb, g.internal().data(), corr.data());
            }
        } else {
            io::refuse("gradSchemes",
                       "iterativeGauss gradient of " + vf.name() + " (scalars and vectors are supported)");
        }
    } else {
        gaussGradKernel(v, vi, vb, g.internal().data());
    }
    // Overset: the gradient's correctBoundaryConditions interpolates its
    // interpolated cells (unless the name, e.g. grad(p), is suppressed);
    // cellLimited does it again after limiting.
    const Overset* ov = ctx.overset();
    if (ov && (ov->solving() || ov->suppressed(g.name()))) ov = nullptr;
    if constexpr (!std::is_same_v<T, scalar> && !std::is_same_v<T, Vec3>) {
        if (ov) io::refuse("overset", "overset: gradients of " + vf.name() + " are not interpolated yet");
    }
    auto interp = [&] {
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (ov) ov->interpolate(g.internal().data());
        }
    };
    interp();
    if (s.faceLimited) {
        // OpenFOAM returns the unlimited gradient for k < SMALL.
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            // Coupled and processor faces are internal faces whose
            // neighbour is the ghost (patchNeighbourField, transformed),
            // limited from this side only, in OpenFOAM's face order: as
            // OpenFOAM's coupled-patch loop. Not checked: ACMI, moving
            // non-conformal couples (placeholder ghosts) and overset.
            const auto& gp = ctx.mesh().couplings().ghostPlaceholder;
            bool acmi = false;
            if (const PolyMesh* pm = ctx.registry().polyMesh())
                for (const Patch& p : pm->patches) acmi = acmi || p.type == "cyclicACMI";
            if (acmi || ctx.overset() || std::find(gp.begin(), gp.end(), char(1)) != gp.end())
                io::refuse("gradSchemes", std::string(s.multiDirectional ? "faceMDLimited" : "faceLimited") +
                                              " gradient of " + vf.name() +
                                              " on a mesh with ACMI, moving non-conformal or overset patches");
            if (s.limitCoeff >= smallNum) {
                std::vector<scalar> fixedB(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
                // OpenFOAM 13 and 14's calculatedFvPatchField does not fix the
                // value (the ESI one does), so a calculated patch, such as a
                // thermodynamic density's, does not bound the gradient there.
                const bool calculatedFree = io::foundationDialect();
                for (label i = 0; i < vf.nPatches(); ++i) {
                    const PatchField<T>& pf = vf.patchField(i);
                    if (!pf.fixesValue()) continue;
                    if (calculatedFree && pf.type() == "calculated") continue;
                    for (label j = 0; j < pf.size(); ++j)
                        fixedB[static_cast<std::size_t>(pf.start() - ctx.nInternalFaces() + j)] = 1;
                }
                const Array<scalar> fb(fixedB);
                faceLimitKernel(v, vi, vb, fb.data(), s.limitCoeff, s.multiDirectional, g.internal().data());
            }
        } else {
            io::refuse("gradSchemes", std::string(s.multiDirectional ? "faceMDLimited" : "faceLimited") +
                                          " gradient of " + vf.name() + " (scalars and vectors are supported)");
        }
    }
    // v2412: the limiters bound by the coupled patches' patchNeighbourField,
    // which the overset condition returns as zero.
    Array<T> vbLimit;
    const T* vl = vb;
    if (s.cellLimited && vbOverset.size() > 0 && !lsZero && !std::getenv("VELA_OVERSET_LIMIT_CELL")) {
        vbLimit = vbOverset.clone();
        T* lb = vbLimit.data();
        const auto& mp = ctx.mesh().patches();
        for (label i = 0; i < vf.nPatches(); ++i) {
            const PatchField<T>& pf = vf.patchField(i);
            if (pf.size() == 0 || mp[i].type != "overset") continue;
            const label off = pf.start() - v.m.nInternalFaces;
            parallel_for(pf.size(), VELA_LAMBDA(label j) { lb[off + j] = FieldTraits<T>::uniform(0); });
        }
        vl = vbLimit.data();
    }
    if (s.cellLimited && s.multiDirectional) {
        // OpenFOAM returns the unlimited gradient for k < SMALL.
        if (s.limitCoeff >= smallNum) cellMDLimitKernel(v, vi, vl, s.limitCoeff, g.internal().data());
        interp();
    } else if (s.cellLimited) {
        // OpenFOAM's small: DBL_EPSILON in OpenFOAM 13, SMALL (1e-15) in
        // the ESI versions (FLT_EPSILON / 1e-6 in single precision).
        const scalar small = io::foundationDialect()
                                 ? std::numeric_limits<scalar>::epsilon()
                                 : (sizeof(scalar) == sizeof(double) ? scalar(1e-15) : scalar(1e-6));
        GradLimiterFn lf;
        if (s.limiter == GradScheme::Limiter::cubic) {
            lf.fn = 1;
            lf.rt = s.cubicRt;
            const scalar rt = lf.rt, rt2 = rt * rt, rt3 = rt * rt * rt;
            if (io::foundationDialect()) {  // OpenFOAM 13/14
                lf.a = 1 / rt2 - 2 / rt3;
                lf.b = -(scalar(3) / scalar(2)) * lf.a * rt - (scalar(1) / scalar(2)) / rt;
            } else if (io::esiSince(2106)) {  // ESI since v2106 (the same curve, other round-off)
                lf.a = (rt - 2) / rt3;
                lf.b = -(3 * lf.a * rt2 + 1) / (2 * rt);
            } else {  // v1912: a curve that does not reach 1 at rt
                lf.a = 2 / rt2 - 2 / rt3;
                lf.b = -(scalar(3) / scalar(2)) * lf.a * rt;
            }
        } else if (s.limiter == GradScheme::Limiter::Venkatakrishnan) {
            lf.fn = 2;
        }
        cellLimitKernel(v, vi, vl, s.limitCoeff, small, g.internal().data(), lf);
        interp();
    }
    // Coupled patches: the gradient across the coupling (OpenFOAM evaluates
    // the gradient's coupled patch fields, i.e. the neighbour's gradient).
    ctx.fillGhosts(g.internal().data());
    gradBoundaryKernel(v, vi, vb, g.internal().data(), g.boundary().data());
    // Coupled patches (cyclic, cyclicAMI, processor): the gradient's
    // correctBoundaryConditions evaluates them as coupled patch fields,
    // w gP + (1 - w) gN with the neighbour's (transformed) gradient, and
    // gaussGrad::correctBoundaryConditions leaves them alone (OpenFOAM
    // v1912, v2412 and 13).
    for (label i = 0; i < g.nPatches(); ++i) {
        const PatchField<T>& pf = vf.patchField(i);
        const std::string t = pf.type();
        if (pf.size() == 0 || !ctx.coupledPatch(i) ||
            !(t == "cyclic" || t == "cyclicAMI" || t == "processor" || t == "processorCyclic"))
            continue;
        const FvMeshView m = ctx.mesh().view();
        const label cs = ctx.mesh().coupledFace(i, 0), bs = pf.boundaryStart();
        const GradType<T>* gi = g.internal().data();
        GradType<T>* gb = g.boundary().data();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                const label f = cs + k;
                const scalar w = m.weights[f];
                gb[bs + k] = w * (gi[m.owner[f]] - gi[m.neighbour[f]]) + gi[m.neighbour[f]];
            });
    }
    // Constraint patches start from the gradient's own transformed value.
    for (label i = 0; i < g.nPatches(); ++i) {
        const PatchField<GradType<T>>& gp = g.patchField(i);
        const std::string t = gp.type();
        if (gp.size() == 0 || !(t == "symmetryPlane" || t == "symmetry" || t == "wedge")) continue;
        gp.evaluate(g.internal().data(), g.boundary().data());
        const PatchField<T>& pf = vf.patchField(i);
        std::unique_ptr<Array<T>> snb;
        if (!pf.snGradFromValue()) {
            snb = std::make_unique<Array<T>>(ctx.nBoundaryFaces());
            pf.snGrad(vi, snb->data());
        }
        gradConstraintPatchKernel(v, pf.start(), pf.size(), snb ? snb->data() : nullptr, vi, vb, g.boundary().data());
    }
    // Other patches whose snGrad is not (face - cell)*deltaCoeffs
    // (inletOutlet): the normal component is that snGrad.
    std::unique_ptr<Array<T>> snb;
    for (label i = 0; i < g.nPatches(); ++i) {
        const PatchField<T>& pf = vf.patchField(i);
        if (pf.size() > 0 && io::v2412Dialect() && pf.type() == "overset") {
            gradCellValuePatchKernel<T>(v, pf.start(), pf.size(), g.internal().data(), g.boundary().data());
            continue;
        }
        if (pf.size() == 0 || pf.snGradFromValue() || pf.isEmpty()) continue;
        const std::string t = g.patchField(i).type();
        if (t == "symmetryPlane" || t == "symmetry" || t == "wedge") continue;
        if (pf.snGradZero()) {
            gradZeroSnGradPatchKernel<T>(v, pf.start(), pf.size(), g.internal().data(), g.boundary().data());
            continue;
        }
        if (!snb) snb = std::make_unique<Array<T>>(ctx.nBoundaryFaces());
        pf.snGrad(vi, snb->data());
        gradConstraintPatchKernel(v, pf.start(), pf.size(), snb->data(), vi, vb, g.boundary().data());
    }
    return g;
}

namespace {
thread_local GradReuse* innermostReuse = nullptr;

bool sameScheme(const GradScheme& a, const GradScheme& b) {
    return a.kind == b.kind && a.cellLimited == b.cellLimited && a.multiDirectional == b.multiDirectional &&
           a.limitCoeff == b.limitCoeff && a.pointLinear == b.pointLinear && a.iterations == b.iterations &&
           a.faceLimited == b.faceLimited && a.skewCorrected == b.skewCorrected && a.limiter == b.limiter &&
           a.cubicRt == b.cubicRt;
}
}  // namespace

GradReuse::GradReuse(std::initializer_list<const void*> fields) : fields_(fields), outer_(innermostReuse) {
    innermostReuse = this;
}
GradReuse::~GradReuse() { innermostReuse = outer_; }
GradReuse* GradReuse::innermost() { return innermostReuse; }
bool GradReuse::lists(const void* field) const {
    return std::find(fields_.begin(), fields_.end(), field) != fields_.end();
}
std::shared_ptr<const void> GradReuse::find(const void* field, const GradScheme& s) const {
    for (const Entry& e : entries_) {
        if (e.field == field && sameScheme(e.scheme, s)) return e.grad;
    }
    return nullptr;
}
void GradReuse::add(const void* field, const GradScheme& s, std::shared_ptr<const void> g) {
    entries_.push_back({field, s, std::move(g)});
}

template <class T>
VolField<GradType<T>> grad(const VolField<T>& vf, const GradScheme& s) {
    // fvSolution's cache dictionary (OpenFOAM gradScheme::grad with
    // solution::cache): a listed gradient is stored and returned again while
    // the field keeps the event number it was computed at, even if a
    // coefficient update has since changed boundary values (as OpenFOAM's
    // fvMatrix constructor does for pressureInletOutletVelocity). A moving
    // mesh always recomputes, except in v2606, where a cached gradient is
    // valid until the points move.
    const FvContext& ctx = vf.context();
    FieldRegistry& reg = ctx.registry();
    const std::string name = "grad(" + vf.name() + ")";
    if (!reg.cached(name)) return gradUncached(vf, s);
    auto& cache = reg.gradCache();
    const bool untilMotion = io::esiSince(2512) && !reg.gradCacheAcrossMotion();
    const std::uint64_t geometry = untilMotion ? ctx.mesh().geometryVersion() : 0;
    if (ctx.mesh().moving() && !untilMotion && !reg.gradCacheAcrossMotion()) {
        cache.erase(name);
        return gradUncached(vf, s);
    }
    using G = VolField<GradType<T>>;
    const int kind = static_cast<int>(s.kind) + (s.multiDirectional ? 16 : 0) + (s.faceLimited ? 32 : 0) +
                     (s.pointLinear ? 64 : 0) + 128 * s.iterations + (s.skewCorrected ? (1 << 20) : 0) +
                     (static_cast<int>(s.limiter) << 21);
    const auto it = cache.find(name);
    if (it != cache.end() && it->second.field == &vf && it->second.eventNo == vf.eventNo() && it->second.kind == kind &&
        it->second.geometry == geometry && it->second.cellLimited == s.cellLimited &&
        it->second.limitCoeff == s.limitCoeff) {
        const G& c = *std::static_pointer_cast<const G>(it->second.grad);
        auto g = derivedField<GradType<T>>(ctx, c.name());
        g.internal() = c.internal().clone();
        g.boundary() = c.boundary().clone();
        return g;
    }
    // OpenFOAM v2606 updates a cached gradient in place (calcGrad(res,
    // vsf)), which iterativeGauss does not override: an update of a bare
    // iterativeGauss gradient after its first evaluation is the plain Gauss
    // gradient. (cellMDLimited and the face limiters keep the iterations:
    // they fall back to the full evaluation.)
    GradScheme su = s;
    if (it != cache.end() && io::esiSince(2512) && !s.cellLimited && !s.faceLimited) su.iterations = 0;
    auto stored = std::make_shared<G>(gradUncached(vf, su));
    auto g = derivedField<GradType<T>>(ctx, stored->name());
    g.internal() = stored->internal().clone();
    g.boundary() = stored->boundary().clone();
    cache[name] = {&vf, vf.eventNo(), kind, s.cellLimited, s.limitCoeff, geometry, std::shared_ptr<const void>(stored)};
    return g;
}

template <class T>
std::shared_ptr<const VolField<GradType<T>>> gradShared(const VolField<T>& vf, const GradScheme& s) {
    using G = VolField<GradType<T>>;
    // A gradient an enclosing scope already holds (one given with add()).
    for (GradReuse* r = GradReuse::innermost(); r; r = r->outer())
        if (r->lists(&vf))
            if (auto g = r->find(&vf, s)) return std::static_pointer_cast<const G>(g);
    for (GradReuse* r = GradReuse::innermost(); r; r = r->outer()) {
        if (!r->lists(&vf)) continue;
        if (auto g = r->find(&vf, s)) return std::static_pointer_cast<const G>(g);
        auto g = std::make_shared<const G>(grad(vf, s));
        r->add(&vf, s, g);
        return g;
    }
    return std::make_shared<const G>(grad(vf, s));
}

template <class T>
SurfaceField<T> snGrad(const VolField<T>& vf, const SnGradScheme& s, const GradScheme& gs) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    auto corr = snGradCorrection(vf, s, gs);
    SurfaceField<T> out(ctx, "snGrad(" + vf.name() + ")");
    snGradKernel(ctx.view(), vf.internal().data(), vf.boundary().data(), corr ? corr->data() : nullptr,
                 s.kind == SnGradScheme::Kind::orthogonal, out.values().data());
    overrideSnGrad(vf, out.values().data());
    return out;
}

volScalarField div(const surfaceScalarField& phi) {
    const FvContext& ctx = phi.context();
    auto out = derivedField<scalar>(ctx, "div(" + phi.name() + ")");
    surfaceSumKernel(ctx.view(), phi.values().data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

volScalarField div(const surfaceVectorField& ssf) {
    const FvContext& ctx = ssf.context();
    const FvView v = ctx.view();
    Array<scalar> fl(ctx.nFaces());
    scalar* pf = fl.data();
    const Vec3* ps = ssf.values().data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { pf[f] = dot(v.m.Sf[f], ps[f]); });
    auto out = derivedField<scalar>(ctx, "div(" + ssf.name() + ")");
    surfaceSumKernel(v, fl.data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

volVectorField div(const volTensorField& vf) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    Array<Vec3> fl(ctx.nFaces());
    Vec3* pf = fl.data();
    const Tensor* vi = vf.internal().data();
    const Tensor* vb = vf.boundary().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            Tensor tf;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                tf = w * (vi[v.m.owner[f]] - vi[v.m.neighbour[f]]) + vi[v.m.neighbour[f]];
            } else {
                tf = vb[f - v.m.nInternalFaces];
            }
            pf[f] = v.active(f) * dot(v.m.Sf[f], tf);
        });
    auto out = derivedField<Vec3>(ctx, "div(" + vf.name() + ")");
    surfaceSumKernel(v, fl.data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

volVectorField div(const volTensorField& vf, bool cubic) {
    if (!cubic) return div(vf);
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    refuseCubicOnCoupled(ctx, "Gauss cubic divergence of " + vf.name());
    const FvView v = ctx.view();
    // The cubic correction of each tensor row (a vector field: its Gauss
    // linear gradient per component, as OpenFOAM's cubic::correction).
    Array<Vec3> corr[3] = {Array<Vec3>(ctx.nFaces()), Array<Vec3>(ctx.nFaces()), Array<Vec3>(ctx.nFaces())};
    for (int r = 0; r < 3; ++r) {
        volVectorField row(ctx, vf.name() + "_row", Vec3{}, "calculated");
        tensorRowKernel(vf.internal().size(), vf.internal().data(), r, row.internal().data());
        tensorRowKernel(vf.boundary().size(), vf.boundary().data(), r, row.boundary().data());
        const auto g = grad(row, GradScheme{});
        cubicCorr<Vec3>(v, row.internal().data(), g.internal().data(), corr[r].data());
    }
    Array<Vec3> fl(ctx.nFaces());
    Vec3* pf = fl.data();
    const Tensor* vi = vf.internal().data();
    const Tensor* vb = vf.boundary().data();
    const Vec3 *c0 = corr[0].data(), *c1 = corr[1].data(), *c2 = corr[2].data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            Tensor tf;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                tf = w * (vi[v.m.owner[f]] - vi[v.m.neighbour[f]]) + vi[v.m.neighbour[f]];
                tf = tf + Tensor(c0[f].x, c0[f].y, c0[f].z, c1[f].x, c1[f].y, c1[f].z, c2[f].x, c2[f].y, c2[f].z);
            } else {
                tf = vb[f - v.m.nInternalFaces];
            }
            pf[f] = v.active(f) * dot(v.m.Sf[f], tf);
        });
    auto out = derivedField<Vec3>(ctx, "div(" + vf.name() + ")");
    surfaceSumKernel(v, fl.data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

volVectorField div(const volScalarField& gamma, const volTensorField& vf) {
    gamma.updateGhosts();
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    Array<Vec3> fl(ctx.nFaces());
    Vec3* pf = fl.data();
    const scalar* gi = gamma.internal().data();
    const scalar* gb = gamma.boundary().data();
    const Tensor* vi = vf.internal().data();
    const Tensor* vb = vf.boundary().data();
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            Tensor tf;
            scalar gf;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                const label o = v.m.owner[f], n = v.m.neighbour[f];
                tf = w * (vi[o] - vi[n]) + vi[n];
                gf = w * (gi[o] - gi[n]) + gi[n];
            } else {
                tf = vb[f - v.m.nInternalFaces];
                gf = gb[f - v.m.nInternalFaces];
            }
            pf[f] = v.active(f) * (gf * dot(v.m.Sf[f], tf));
        });
    auto out = derivedField<Vec3>(ctx, "div(" + gamma.name() + "*" + vf.name() + ")");
    surfaceSumKernel(v, fl.data(), 1, true, false, out.internal().data());
    out.correctBoundaryConditions();
    return out;
}

template <class T>
VolField<T> div(const surfaceScalarField& phi, const VolField<T>& vf, const DivScheme& s, const GradScheme& gs) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    Array<scalar> w;
    std::unique_ptr<Array<T>> corr;
    convectionScheme(phi, vf, s.interp, gs, w, corr);
    Array<T> fl(ctx.nFaces());
    convFluxKernel(v, phi.values().data(), w.data(), corr ? corr->data() : nullptr, vf.internal().data(),
                   vf.boundary().data(), fl.data());
    auto out = derivedField<T>(ctx, "div(" + phi.name() + "," + vf.name() + ")");
    surfaceSumKernel(v, fl.data(), 1, true, false, out.internal().data());
    if (s.bounded) {
        // - div(phi) * vf
        Array<scalar> dphi(ctx.nCells());
        surfaceSumKernel(v, phi.values().data(), 1, true, false, dphi.data());
        T* o = out.internal().data();
        const scalar* d = dphi.data();
        const T* vi = vf.internal().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { o[c] -= d[c] * vi[c]; });
    }
    out.correctBoundaryConditions();
    return out;
}

template <class T>
VolField<T> laplacian(scalar gamma, const VolField<T>& vf, const LaplacianScheme& s, const GradScheme& gs) {
    return laplacianExplicit(gammaMagSfUniform(vf.context(), gamma), vf, s, gs);
}
template <class T>
VolField<T> laplacian(const surfaceScalarField& gammaf, const VolField<T>& vf, const LaplacianScheme& s,
                      const GradScheme& gs) {
    return laplacianExplicit(gammaMagSfFace(gammaf), vf, s, gs);
}
template <class T>
VolField<T> laplacian(const volScalarField& gamma, const VolField<T>& vf, const LaplacianScheme& s,
                      const GradScheme& gs) {
    return laplacianExplicit(gammaMagSfVol(gamma, s.harmonic), vf, s, gs);
}

volScalarField laplacian(const Array<SymmTensor>& gammaFaces, const volScalarField& vf, const LaplacianScheme& s,
                         const GradScheme& gs) {
    vf.updateGhosts();
    const FvContext& ctx = vf.context();
    const FvView v = ctx.view();
    Array<scalar> gms(ctx.nFaces());
    Array<Vec3> corrV(ctx.nFaces());
    anisotropicGammaKernel(v, gammaFaces.data(), gms.data(), corrV.data());
    const auto g = fvc::grad(vf, gs);
    Array<scalar> flux(ctx.nFaces());
    tangentialFluxKernel<scalar>(v, corrV.data(), g.internal().data(), g.boundary().data(), flux.data());
    return laplacianExplicit(gms, vf, s, gs, &flux);
}

Array<scalar> coBlendedFactor(const surfaceScalarField& phi, const LocalBlendedScheme& d) {
    return fv::coBlendedFactor(phi, phi.context(), d);
}

template <class T>
Array<T> surfaceIntegrate(const SurfaceField<T>& ssf) {
    Array<T> out(ssf.context().nCells());
    surfaceSumKernel(ssf.context().view(), ssf.values().data(), 1, false, false, out.data());
    return out;
}

}  // namespace fvc

// ==================================================================== fvm
namespace fvm {

template <class T>
FvMatrix<T> laplacian(scalar gamma, VolField<T>& psi, const LaplacianScheme& s, const GradScheme& gs) {
    return laplacianImplicit(gammaMagSfUniform(psi.context(), gamma), psi, s, gs);
}
template <class T>
FvMatrix<T> laplacian(const surfaceScalarField& gammaf, VolField<T>& psi, const LaplacianScheme& s,
                      const GradScheme& gs) {
    return laplacianImplicit(gammaMagSfFace(gammaf), psi, s, gs);
}
template <class T>
FvMatrix<T> laplacian(const volScalarField& gamma, VolField<T>& psi, const LaplacianScheme& s, const GradScheme& gs) {
    return laplacianImplicit(gammaMagSfVol(gamma, s.harmonic), psi, s, gs);
}

// Tensor diffusivity, as OpenFOAM's generic gaussLaplacianScheme: with
// gammaf the linear interpolate of gamma, SfGamma = Sf & gammaf is split
// into its normal part SfGammaSn = SfGamma & Sn (implicit, like a scalar
// gamma*magSf) and the rest SfGammaCorr, explicit through the face
// gradient of psi: faceFluxCorrection = SfGammaCorr & interpolate(grad(psi))
// + SfGammaSn*(non-orthogonal correction).
fvScalarMatrix laplacian(const volTensorField& gamma, volScalarField& psi, const LaplacianScheme& s,
                         const GradScheme& gs, const GradScheme& cmptGs) {
    if (s.harmonic)
        throw std::runtime_error("laplacian of " + psi.name() +
                                 ": Gauss harmonic interpolates scalar diffusivities only (" + gamma.name() +
                                 " is a tensor)");
    gamma.updateGhosts();
    psi.updateGhosts();
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    const label nf = ctx.nFaces();
    Array<scalar> gms(nf);
    Array<Vec3> sfGammaCorr(nf);
    {
        const Tensor* gi = gamma.internal().data();
        const Tensor* gb = gamma.boundary().data();
        scalar* pg = gms.data();
        Vec3* pc = sfGammaCorr.data();
        parallel_for(
            v.nActiveFaces, VELA_LAMBDA(label f) {
                Tensor g;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    g = w * (gi[v.m.owner[f]] - gi[v.m.neighbour[f]]) + gi[v.m.neighbour[f]];
                } else {
                    g = gb[f - v.m.nInternalFaces];
                }
                const Vec3 sn = v.m.Sf[f] / v.m.magSf[f];
                const Vec3 sfG = dot(v.m.Sf[f], g);
                const scalar sgs = dot(sfG, sn);
                pg[f] = sgs;
                pc[f] = sfG - sgs * sn;
            });
    }
    // gammaSnGradCorr: SfGammaCorr & interpolate(grad(psi.component(0))),
    // the component field having calculated patches.
    Array<scalar> extra(nf);
    {
        volScalarField cmpt(ctx, psi.name() + ".component(0)", scalar(0), "calculated");
        const scalar* si = psi.internal().data();
        const scalar* sb = psi.boundary().data();
        scalar* ci = cmpt.internal().data();
        scalar* cb = cmpt.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { ci[c] = si[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { cb[b] = sb[b]; });
        const auto g = fvc::grad(cmpt, cmptGs);
        const Vec3* gi = g.internal().data();
        const Vec3* gb = g.boundary().data();
        const Vec3* pc = sfGammaCorr.data();
        scalar* pe = extra.data();
        parallel_for(
            v.nActiveFaces, VELA_LAMBDA(label f) {
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    pe[f] = dot(pc[f], w * (gi[v.m.owner[f]] - gi[v.m.neighbour[f]]) + gi[v.m.neighbour[f]]);
                } else {
                    pe[f] = dot(pc[f], gb[f - v.m.nInternalFaces]);
                }
            });
    }
    return laplacianImplicit(gms, psi, s, gs, &extra);
}

template <class T>
FvMatrix<T> laplacian(const VolField<SymmTensor>& gamma, VolField<T>& psi, const LaplacianScheme& s,
                      const GradScheme& gs) {
    if (s.harmonic)
        throw std::runtime_error("laplacian of " + psi.name() +
                                 ": Gauss harmonic interpolates scalar diffusivities only (" + gamma.name() +
                                 " is a tensor)");
    gamma.updateGhosts();
    psi.updateGhosts();
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    Array<SymmTensor> gf(ctx.nFaces());
    interpLinear(v, gamma.internal().data(), gamma.boundary().data(), gf.data());
    Array<scalar> gms(ctx.nFaces());
    Array<Vec3> corrV(ctx.nFaces());
    anisotropicGammaKernel(v, gf.data(), gms.data(), corrV.data());
    const auto g = fvc::grad(psi, gs);
    Array<T> flux(ctx.nFaces());
    tangentialFluxKernel<T>(v, corrV.data(), g.internal().data(), g.boundary().data(), flux.data());
    return laplacianImplicit(gms, psi, s, gs, &flux);
}

fvScalarMatrix laplacian(const Array<SymmTensor>& gammaFaces, volScalarField& psi, const LaplacianScheme& s,
                         const GradScheme& gs) {
    psi.updateGhosts();
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    Array<scalar> gms(ctx.nFaces());
    Array<Vec3> corrV(ctx.nFaces());
    anisotropicGammaKernel(v, gammaFaces.data(), gms.data(), corrV.data());
    const auto g = fvc::grad(psi, gs);
    Array<scalar> flux(ctx.nFaces());
    tangentialFluxKernel<scalar>(v, corrV.data(), g.internal().data(), g.boundary().data(), flux.data());
    return laplacianImplicit(gms, psi, s, gs, &flux);
}

namespace {
// Gauss convection with the given face weights (and explicit correction).
template <class T>
FvMatrix<T> assembleDiv(const surfaceScalarField& phi, VolField<T>& psi, const Array<scalar>& w,
                        const std::unique_ptr<Array<T>>& corr, bool bounded) {
    const FvContext& ctx = psi.context();
    const FvView v = ctx.view();
    FvMatrix<T> M(psi);
    {
        scalar* lo = M.ldu().lower().data();  // asymmetric
        scalar* up = M.ldu().upper().data();
        const scalar* pw = w.data();
        const scalar* pphi = phi.values().data();
        parallel_for(
            v.m.nInternalFaces, VELA_LAMBDA(label f) {
                const scalar l = -pw[f] * pphi[f];
                lo[f] = l;
                up[f] = l + pphi[f];
            });
    }
    M.ldu().negSumDiag();

    Array<T> vic, vbc;
    psi.valueInternalCoeffs(vic);
    psi.valueBoundaryCoeffs(vbc);
    {
        T* ic = M.internalCoeffs().data();
        T* bc = M.boundaryCoeffs().data();
        const T* pvic = vic.data();
        const T* pvbc = vbc.data();
        const scalar* pphi = phi.boundaryData();
        parallel_for(
            v.nActiveBoundaryFaces, VELA_LAMBDA(label bf) {
                const scalar pf = v.boundaryActive[bf] * pphi[bf];
                ic[bf] = pf * pvic[bf];
                bc[bf] = -pf * pvbc[bf];
            });
    }

    // OpenFOAM adds the explicit scheme correction as a source
    // (fvm += fvc::surfaceIntegrate(phi*correction)), not as the matrix's
    // faceFluxCorrection, so fvMatrix::flux() leaves it out.
    if (corr) {
        Array<T> ffc(ctx.nFaces());
        T* pf = ffc.data();
        const T* pc = corr->data();
        const scalar* pphi = phi.values().data();
        parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { pf[f] = pphi[f] * pc[f]; });
        // Overset: fvc::surfaceIntegrate's field interpolates its
        // interpolated cells (correctBoundaryConditions), so an acceptor
        // row takes its donors' correction.
        const Overset* ov = ctx.overset();
        bool done = false;
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (ov && !ov->solving()) {
                Array<T> d(ctx.nCells());
                surfaceSumKernel(v, ffc.data(), 1, true, false, d.data());
                ov->interpolate(d.data());
                subtractVolumeScaledKernel(v, d.data(), M.source().data());
                done = true;
            }
        }
        if (!done) surfaceSumKernel(v, ffc.data(), -1, false, true, M.source().data());
    }

    if (bounded) {
        // - fvm::Sp(fvc::div(phi), psi): diag -= sum_f sign*phi
        Array<scalar> sumPhi(ctx.nCells());
        surfaceSumKernel(v, phi.values().data(), 1, false, false, sumPhi.data());
        linalg::axpy(M.ldu().diag(), -1, sumPhi.cspan());
    }
    return M;
}

template <class T>
void prepareDiv(const surfaceScalarField& phi, VolField<T>& psi) {
    psi.updateGhosts();
    PatchUpdateArgs args;
    args.phiBoundary = phi.boundaryData();
    args.phiName = phi.name().c_str();
    // Coefficients only: the stored boundary values stay as they are until
    // psi is next evaluated, as in OpenFOAM (fvPatchField::updateCoeffs).
    psi.updateCoeffs(args);
}
}  // namespace

template <class T>
FvMatrix<T> div(const surfaceScalarField& phi, VolField<T>& psi, const DivScheme& s, const GradScheme& gs) {
    prepareDiv(phi, psi);
    Array<scalar> w;
    std::unique_ptr<Array<T>> corr;
    convectionScheme(phi, psi, s.interp, gs, w, corr);
    return assembleDiv(phi, psi, w, corr, s.bounded);
}

FvMatrix<scalar> div(const surfaceScalarField& phi, volScalarField& psi, const Array<scalar>& weights, bool bounded) {
    prepareDiv(phi, psi);
    return assembleDiv<scalar>(phi, psi, weights, nullptr, bounded);
}

Array<scalar> multivariateWeights(const surfaceScalarField& phi, const std::vector<const volScalarField*>& fields,
                                  const InterpScheme& s, const std::vector<GradScheme>& gradSchemes,
                                  const std::vector<InterpScheme>& perField) {
    if (fields.empty()) throw std::runtime_error("multivariate convection: no fields");
    if (!perField.empty() && perField.size() != fields.size())
        throw std::runtime_error("multivariate convection: one scheme per field expected");
    if (s.skewCorrected) io::refuse("fvSchemes", "skewCorrected in a multivariate convection scheme");
    for (const InterpScheme& si : perField)
        if (si.skewCorrected) io::refuse("fvSchemes", "skewCorrected in a multivariate convection scheme");
    const FvContext& ctx = fields.front()->context();
    const FvView v = ctx.view();
    const label nf = ctx.nFaces();
    Array<scalar> w(nf);
    scalar* pw = w.data();
    const scalar* pphi = phi.values().data();
    switch (perField.empty() ? s.kind : Interp::limitedLinear) {
        case Interp::linear:
            linalg::copy(w.span(), Span<const scalar>(v.m.weights, nf));
            return w;
        case Interp::upwind:
            simpleWeights(v, pphi, 0, pw);
            return w;
        default:
            break;
    }
    if (perField.empty() && !s.isTVD())
        throw std::runtime_error("multivariate convection: only linear, upwind and TVD-limited schemes are supported");
    // multivariateScheme: the smallest limiter over all fields per face,
    // then limiter*linear + (1 - limiter)*upwind.
    Array<scalar> lim(nf);
    scalar* pl = lim.data();
    parallel_for(nf, VELA_LAMBDA(label f) { pl[f] = std::numeric_limits<scalar>::max(); });
    for (std::size_t i = 0; i < fields.size(); ++i) {
        const volScalarField& vf = *fields[i];
        const InterpScheme& si = perField.empty() ? s : perField.at(i);
        if (!si.isTVD() && si.kind != Interp::linear && si.kind != Interp::upwind && si.kind != Interp::linearUpwind)
            throw std::runtime_error("multivariate convection: field " + vf.name() +
                                     ": only linear, upwind, linearUpwind and TVD-limited schemes are supported");
        const Interp kind = si.kind;
        const scalar k = si.coeff;
        const scalar l2 = si.coeff2;
        const bool b01 = si.bounded01;
        const scalar lo = si.boundLo, hi = si.boundHi;
        // linear: limiter 1 (no effect on the minimum); upwind: 0. OpenFOAM's
        // multivariateSelection takes only each scheme's limiter, and
        // linearUpwind's is upwind's (0): its gradient correction is never
        // applied there.
        if (kind == Interp::linear) continue;
        if (kind == Interp::upwind || kind == Interp::linearUpwind) {
            parallel_for(v.m.nInternalFaces, VELA_LAMBDA(label f) { pl[f] = 0; });
            continue;
        }
        const auto gp = fvc::gradShared(vf, gradSchemes.at(i));
        const scalar* vi = vf.internal().data();
        const Vec3* g = gp->internal().data();
        parallel_for(
            v.m.nInternalFaces, VELA_LAMBDA(label f) {
                const label o = v.m.owner[f], n = v.m.neighbour[f];
                const Vec3 d = v.m.C[n] - v.m.C[o];
                const scalar l =
                    b01 && outside01(pphi[f], vi[o], vi[n], lo, hi)
                        ? scalar(0)
                        : faceLimiter(kind, k, v.m.weights[f], pphi[f], vi[o], vi[n], dotRounded(d, g[o]), dotRounded(d, g[n]), l2);
                pl[f] = l < pl[f] ? l : pl[f];
            });
    }
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            if (f >= v.m.nInternalFaces) {
                pw[f] = 1;
                return;
            }
            pw[f] = pl[f] * v.m.weights[f] + (1 - pl[f]) * pos0(pphi[f]);
        });
    return w;
}

template <class T>
FvMatrix<T> Sp(scalar sp, VolField<T>& psi) {
    FvMatrix<T> M(psi);
    const FvView v = psi.context().view();
    scalar* d = M.ldu().diag().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { d[c] = sp * v.m.V[c]; });
    return M;
}

template <class T>
FvMatrix<T> Sp(const Array<scalar>& sp, VolField<T>& psi) {
    FvMatrix<T> M(psi);
    const FvView v = psi.context().view();
    scalar* d = M.ldu().diag().data();
    const scalar* s = sp.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { d[c] = s[c] * v.m.V[c]; });
    return M;
}

template <class T>
FvMatrix<T> Su(const Array<T>& su, VolField<T>& psi) {
    FvMatrix<T> M(psi);
    M.addSource(su, -1);
    return M;
}

template <class T>
FvMatrix<T> SuSp(const Array<scalar>& susp, VolField<T>& psi) {
    FvMatrix<T> M(psi);
    const FvView v = psi.context().view();
    scalar* d = M.ldu().diag().data();
    T* src = M.source().data();
    const scalar* s = susp.data();
    const T* pi = psi.internal().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            d[c] = V * maxS(s[c], 0);
            src[c] = -(V * minS(s[c], 0)) * pi[c];
        });
    return M;
}

namespace {
// ddt0 = coef*(o - oo)*rDt0 - offCentre*ddt0, on n values.
template <class T>
void advanceDdt0(Array<T>& ddt0, const Array<T>& o, const Array<T>& oo, scalar coef, scalar offCentre, scalar rDt0) {
    const label n = o.size();
    if (ddt0.size() != n) {
        ddt0 = Array<T>(n);
        T* d = ddt0.data();
        parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
    }
    if (oo.size() != n) return;
    T* d = ddt0.data();
    const T* a = o.data();
    const T* b = oo.data();
    parallel_for(n, VELA_LAMBDA(label i) { d[i] = coef * rDt0 * (a[i] - b[i]) - offCentre * d[i]; });
}
// Moving mesh (OpenFOAM's CrankNicolsonDdtScheme with mesh.moving()):
// ddt0 = (coef*rDt0*(V0 o - V00 oo) - V00 offCentre ddt0)/V0 on the first
// nCells values (the rest as on a static mesh).
template <class T>
void advanceDdt0Moving(Array<T>& ddt0, const Array<T>& o, const Array<T>& oo, scalar coef, scalar offCentre,
                       scalar rDt0, const scalar* V0, const scalar* V00, label nCells) {
    const label n = o.size();
    if (ddt0.size() != n) {
        ddt0 = Array<T>(n);
        T* d = ddt0.data();
        parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
    }
    if (oo.size() != n) return;
    T* d = ddt0.data();
    const T* a = o.data();
    const T* b = oo.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (i < nCells)
                d[i] = (coef * rDt0 * (V0[i] * a[i] - V00[i] * b[i]) - V00[i] * offCentre * d[i]) / V0[i];
            else
                d[i] = coef * rDt0 * (a[i] - b[i]) - offCentre * d[i];
        });
}
template <class T>
void zeroArray(Array<T>& a, label n) {
    a = Array<T>(n);
    T* d = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
}
}  // namespace

template <class T>
const typename VolField<T>::CrankNicolson& crankNicolsonState(VolField<T>& f, scalar psi, scalar dt0) {
    // OpenFOAM v1912 re-evaluates ddt0 on every call from the second step
    // on (its DDt0Field keeps the time index it was created with), so a
    // field whose equation is assembled in several outer correctors
    // advances it once per assembly:
    //   ddt0 = coef0 (psi0 - psi00)/dt0 - offCentre ddt0,
    // coef0 = 1 in the second step and 1 + offCentre after it.
    // OpenFOAM v2412's evaluate() stamps the time index, so ddt0 advances
    // only at the first call of each step; later calls reuse it.
    auto& cn_ = f.crankNicolsonState();
    const long long timeIndex_ = f.timeIndex();
    if (cn_.index != timeIndex_) {
        ++cn_.steps;
        cn_.index = timeIndex_;
    } else if (cn_.evaluatedOnce && io::esiSince(2012)) {
        return cn_;
    }
    cn_.evaluatedOnce = true;
    // OpenFOAM's scheme asks for V00 on every call on a moving mesh (it is
    // created from V0 on the first one).
    const FvMesh& mesh = f.context().mesh();
    const bool moving = mesh.moving();
    if (moving) mesh.requestV00();
    const auto advance = [&](Array<T>& d, const Array<T>& o, const Array<T>& oo, scalar coef, scalar rDt0) {
        if (moving) {
            const FvMeshView mv = mesh.view();
            advanceDdt0Moving(d, o, oo, coef, psi, rDt0, mv.V0, mv.V00cn, mv.nCells);
        } else {
            advanceDdt0(d, o, oo, coef, psi, rDt0);
        }
    };
    if (cn_.restarted && f.nOldTimes() < 2 && dt0 > 0) {
        // A restart without <name>_0: the old-old level is a copy of the
        // old one, so ddt0 = -offCentre ddt0.
        const scalar rDt0r = scalar(1) / dt0;
        advance(cn_.ddt0, f.oldTime(), f.oldTime(), 1 + psi, rDt0r);
        advanceDdt0(cn_.ddt0Boundary, f.oldTimeBoundary(), f.oldTimeBoundary(), 1 + psi, psi, rDt0r);
        cn_.coef = 1 + psi;
        cn_.offCentre = psi;
        return cn_;
    }
    if (cn_.steps == 1 || f.nOldTimes() < 2 || dt0 <= 0) {
        zeroArray(cn_.ddt0, f.internal().size());
        zeroArray(cn_.ddt0Boundary, f.boundary().size());
        cn_.coef = 1;
        cn_.offCentre = 0;
        return cn_;
    }
    // OpenFOAM 13 and ESI since v2012 advance ddt0 once per time step, at its first
    // use (v2412's evaluate() stamps it with the time index; v1912's does
    // not).
    const bool once = io::foundationDialect() || io::esiSince(2012);
    if (once && cn_.evaluated == timeIndex_) return cn_;
    cn_.evaluated = timeIndex_;
    const scalar rDt0 = scalar(1) / dt0;
    const scalar coef0 = cn_.steps == 2 ? scalar(1) : 1 + psi;
    advance(cn_.ddt0, f.oldTime(), f.oldOldTime(), coef0, rDt0);
    advanceDdt0(cn_.ddt0Boundary, f.oldTimeBoundary(), f.oldOldTimeBoundary(), coef0, psi, rDt0);
    cn_.coef = 1 + psi;
    cn_.offCentre = psi;
    return cn_;
}

template <class T>
FvMatrix<T> ddt(VolField<T>& psi, scalar dt, const DdtScheme& s, scalar dt0) {
    FvMatrix<T> M(psi);
    if (s.kind == DdtScheme::Kind::steadyState) return M;
    const VolField<scalar>* rDeltaT = nullptr;
    if (s.kind == DdtScheme::Kind::localEuler) {
        // The per-cell reciprocal time step a solver with local time
        // stepping registers (OpenFOAM's localEulerDdt "rDeltaT").
        rDeltaT = psi.context().registry().scalarField("rDeltaT");
        if (!rDeltaT)
            io::refuse("localEuler", "ddt(" + psi.name() +
                                         "): localEuler (local time stepping) is only implemented for interFoam "
                                         "and rhoPimpleFoam cases so far");
    }
    if (psi.nOldTimes() < 1) throw std::runtime_error("ddt(" + psi.name() + "): no old-time level stored");
    if (psi.context().mesh().moving() &&
        ((s.kind != DdtScheme::Kind::Euler && s.kind != DdtScheme::Kind::CrankNicolson &&
          !(s.kind == DdtScheme::Kind::backward && psi.context().backwardOnMovingMesh())) ||
         rDeltaT)) {
        io::refuse("dynamicMesh", "ddt(" + psi.name() +
                                      "): only the Euler, CrankNicolson and backward schemes are supported on a "
                                      "moving mesh so far");
    }
    const FvView v = psi.context().view();
    scalar* d = M.ldu().diag().data();
    T* src = M.source().data();
    const T* o = psi.oldTime().data();
    const scalar rDt = scalar(1) / dt;
    if (rDeltaT) {
        const scalar* rd = rDeltaT->internal().data();
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label i) {
                const scalar Vr = rd[i] * v.m.V[i];
                d[i] = Vr;
                src[i] = Vr * o[i];
            });
        return M;
    }
    if (s.kind == DdtScheme::Kind::CrankNicolson) {
        // D = coef*(psi - psi0)/dt - offCentre*ddt0.
        const auto& cn = crankNicolsonState(psi, s.psi, dt0);
        const scalar c = cn.coef * rDt, oc = cn.offCentre;
        const T* d0 = cn.ddt0.data();
        // Moving mesh: the old part fills the old volume (V0 is V on a
        // static mesh).
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label i) {
                d[i] = c * v.m.V[i];
                src[i] = v.m.V0[i] * (c * o[i] + oc * d0[i]);
            });
        return M;
    }
    // backwardDdtScheme: Euler weights on the first time step only (time
    // index 1), even when a <field>_0 was read at the start. The first step
    // after a restart is backward, with the old-old level a copy of the old
    // one unless the restart's <field>_0 was read. (A registry without a time
    // index, 0: backward once two levels exist.)
    const long long ti = psi.context().registry().timeIndex();
    // OpenFOAM 13: Euler only for the field's first ddt of the first step
    // (see VolField::markBackwardDdt), and the same on the first step of a
    // restart without the field's <field>_0.
    const bool seen = s.kind == DdtScheme::Kind::backward && io::foundationDialect() && psi.backwardDdtSeen();
    if (s.kind == DdtScheme::Kind::backward) psi.markBackwardDdt();
    // (OpenFOAM 13/14 decide by the field's old levels alone: GREAT while
    // it has fewer than two, whatever the time index. A restart's
    // <field>_0 gives the second on its first step, also where the start
    // has no time index, as a decomposed case's processor directories.)
    const bool twoLevels =
        io::foundationDialect() ? psi.nOldTimes() >= 2 || seen : ti >= 2 || (ti == 0 && psi.nOldTimes() >= 2) || seen;
    if (s.kind == DdtScheme::Kind::backward && twoLevels) {
        if (dt0 <= 0) dt0 = dt;
        const scalar c = 1 + dt / (dt + dt0);
        const scalar c00 = dt * dt / (dt0 * (dt + dt0));
        const scalar c0 = c + c00;
        const T* oo = psi.nOldTimes() >= 2 ? psi.oldOldTime().data() : o;
        if (v.m.V0 != v.m.V) {
            // Moving mesh: each old level fills its own volume.
            parallel_for(
                v.m.nCells, VELA_LAMBDA(label i) {
                    d[i] = c * rDt * v.m.V[i];
                    src[i] = rDt * (c0 * v.m.V0[i] * o[i] - c00 * v.m.V00[i] * oo[i]);
                });
        } else {
            parallel_for(
                v.m.nCells, VELA_LAMBDA(label i) {
                    const scalar Vr = rDt * v.m.V[i];
                    d[i] = c * Vr;
                    src[i] = Vr * (c0 * o[i] - c00 * oo[i]);
                });
        }
    } else {
        // Moving mesh: the old value fills the old volume (V0 is V on a
        // static mesh).
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label i) {
                d[i] = rDt * v.m.V[i];
                src[i] = (rDt * v.m.V0[i]) * o[i];
            });
    }
    return M;
}

}  // namespace fvm

// ------------------------------------------------------ instantiation
#define VELA_FV_INSTANTIATE(T)                                                                                       \
    template SurfaceField<T> fvc::interpolate<T>(const VolField<T>&);                                                \
    template SurfaceField<T> fvc::interpolate<T>(const surfaceScalarField&, const VolField<T>&, const InterpScheme&, \
                                                 const GradScheme&);                                                 \
    template VolField<GradType<T>> fvc::grad<T>(const VolField<T>&, const GradScheme&);                              \
    template std::shared_ptr<const VolField<GradType<T>>> fvc::gradShared<T>(const VolField<T>&, const GradScheme&); \
    template SurfaceField<T> fvc::snGrad<T>(const VolField<T>&, const SnGradScheme&, const GradScheme&);             \
    template VolField<T> fvc::div<T>(const surfaceScalarField&, const VolField<T>&, const DivScheme&,                \
                                     const GradScheme&);                                                             \
    template VolField<T> fvc::laplacian<T>(scalar, const VolField<T>&, const LaplacianScheme&, const GradScheme&);   \
    template VolField<T> fvc::laplacian<T>(const surfaceScalarField&, const VolField<T>&, const LaplacianScheme&,    \
                                           const GradScheme&);                                                       \
    template VolField<T> fvc::laplacian<T>(const volScalarField&, const VolField<T>&, const LaplacianScheme&,        \
                                           const GradScheme&);                                                       \
    template Array<T> fvc::surfaceIntegrate<T>(const SurfaceField<T>&);                                              \
    template FvMatrix<T> fvm::laplacian<T>(scalar, VolField<T>&, const LaplacianScheme&, const GradScheme&);         \
    template FvMatrix<T> fvm::laplacian<T>(const surfaceScalarField&, VolField<T>&, const LaplacianScheme&,          \
                                           const GradScheme&);                                                       \
    template FvMatrix<T> fvm::laplacian<T>(const volScalarField&, VolField<T>&, const LaplacianScheme&,              \
                                           const GradScheme&);                                                       \
    template FvMatrix<T> fvm::laplacian<T>(const VolField<SymmTensor>&, VolField<T>&, const LaplacianScheme&,        \
                                           const GradScheme&);                                                       \
    template FvMatrix<T> fvm::div<T>(const surfaceScalarField&, VolField<T>&, const DivScheme&, const GradScheme&);  \
    template FvMatrix<T> fvm::Sp<T>(scalar, VolField<T>&);                                                           \
    template FvMatrix<T> fvm::Sp<T>(const Array<scalar>&, VolField<T>&);                                             \
    template FvMatrix<T> fvm::Su<T>(const Array<T>&, VolField<T>&);                                                  \
    template FvMatrix<T> fvm::SuSp<T>(const Array<scalar>&, VolField<T>&);                                           \
    template FvMatrix<T> fvm::ddt<T>(VolField<T>&, scalar, const DdtScheme&, scalar);                                \
    template const VolField<T>::CrankNicolson& fvm::crankNicolsonState<T>(VolField<T>&, scalar, scalar);

VELA_FV_INSTANTIATE(scalar)
VELA_FV_INSTANTIATE(Vec3)
VELA_FV_INSTANTIATE(SymmTensor)
#undef VELA_FV_INSTANTIATE
// Linear interpolation of a full tensor field (viscousHeating's
// dev2(T(grad(U)))).
template SurfaceField<Tensor> fvc::interpolate<Tensor>(const VolField<Tensor>&);

#define VELA_FV_SKEW(T)                                                                                    \
    template bool fvc::addSkewCorrection<T>(const VolField<T>&, T*);                                       \
    template bool fvc::addSkewCorrection<T>(const FvContext&, const std::string&, const T*, const T*, T*); \
    template SurfaceField<T> fvc::interpolateDefault<T>(const VolField<T>&);
VELA_FV_SKEW(scalar)
VELA_FV_SKEW(Vec3)
#undef VELA_FV_SKEW

}  // namespace vela::fv
