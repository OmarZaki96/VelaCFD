// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// IsoAdvection::advectDevice: the isoAdvector step with the fields on the
// device. The work over all cells, faces and points (upwind volumes, point
// values, the surface-cell search, the divergence, the update, extrema,
// snapping and clipping) runs as kernels in the FvContext's numbering, with
// the same arithmetic per element as the host version and its sums in the
// same order. The surface cells are cut on the host from the few values
// they need, and the conservative bounding runs there on the cells around
// them; only those values cross between host and device. The results are
// those of advect / advectV2412.

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <string>

#include "../functionObjects/point_interpolation.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/iso_advection.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;
#else
constexpr scalar kSmall = 1e-15;
#endif

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }

VELA_HD inline label isoAtomicAdd(label* p, label v) {
#if defined(__CUDA_ARCH__)
    return atomicAdd(p, v);
#else
    return __atomic_fetch_add(p, v, __ATOMIC_RELAXED);
#endif
}

void sortUnique(std::vector<label>& v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

std::vector<label> merged(std::vector<label> a, const std::vector<label>& b) {
    a.insert(a.end(), b.begin(), b.end());
    sortUnique(a);
    return a;
}

template <class T>
void copyKernel(label n, const T* src, T* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// out[i] = src[idx[i]] on the host.
template <class T>
std::vector<T> gather(const T* src, const std::vector<label>& idx) {
    const label n = static_cast<label>(idx.size());
    if (n == 0) return {};
    const Array<label> id(idx);
    Array<T> out(n);
    const label* ip = id.data();
    T* op = out.data();
    parallel_for(n, VELA_LAMBDA(label i) { op[i] = src[ip[i]]; });
    return out.toHost();
}

// dst[idx[i]] = vals[i].
template <class T>
void scatter(T* dst, const std::vector<label>& idx, const std::vector<T>& vals) {
    const label n = static_cast<label>(idx.size());
    if (n == 0) return;
    const Array<label> id(idx);
    const Array<T> v(vals);
    const label* ip = id.data();
    const T* vp = v.data();
    parallel_for(n, VELA_LAMBDA(label i) { dst[ip[i]] = vp[i]; });
}

// Kinds of FvContext faces.
enum : label {
    kInternal = 0,  // internal PolyMesh face
    kCoupled = 1,   // internal (ghost) copy of a coupled face
    kPatch = 2,     // uncoupled boundary face
    kEmpty = 3,     // empty-patch face
    kCopy = 4       // inactive boundary copy of a coupled face
};

// upwindVolumes: phi (w (aP - aN) + aN) dt on internal faces, phi (w aP +
// (1 - w) aN) dt on coupled ones (aN the ghost cell), the boundary value
// on uncoupled patches, zero on empty faces. Copies are set afterwards.
void upwindKernel(label nF, const label* kind, const label* own, const label* nei, label nIntFv, const scalar* phi,
                  const scalar* alpha, const scalar* alphaB, scalar dt, scalar* dVf) {
    parallel_for(
        nF, VELA_LAMBDA(label f) {
            const scalar ph = phi[f];
            const label k = kind[f];
            const scalar w = ph >= 0 ? scalar(1) : scalar(0);
            if (k == kInternal) {
                const scalar aP = alpha[own[f]], aN = alpha[nei[f]];
                dVf[f] = ph * (w * (aP - aN) + aN) * dt;
            } else if (k == kCoupled) {
                dVf[f] = ph * (w * alpha[own[f]] + (1 - w) * alpha[nei[f]]) * dt;
            } else if (k == kPatch) {
                dVf[f] = ph * alphaB[f - nIntFv] * dt;
            } else if (k == kEmpty) {
                dVf[f] = 0;
            }
        });
}

// The inactive boundary copies of coupled faces take their internal copy's
// value (the host version writes one value per PolyMesh face to both).
void copyFacesKernel(label n, const label* dst, const label* src, scalar* v) {
    parallel_for(n, VELA_LAMBDA(label i) { v[dst[i]] = v[src[i]]; });
}

// CellPointInterpolation::pointValues without the coupled sums and the
// constraints (applied on the host to the points used).
template <class T>
void pointKernel(label nP, const label* off, const label* src, const scalar* w, const T* cv, const T* bv, T* out) {
    parallel_for(
        nP, VELA_LAMBDA(label p) {
            T v{};
            for (label i = off[p]; i < off[p + 1]; ++i) {
                const label k = src[i];
                const T s = k >= 0 ? cv[k] : bv[-k - 1];
                v = v + w[i] * s;
            }
            out[p] = v;
        });
}

// surfaceIntegrate: each cell's faces in ascending PolyMesh order (the
// host's scatter order), divided by the volume.
void divKernel(label nC, const label* off, const label* face, const label* isOwn, const scalar* V, const scalar* s,
               scalar* out) {
    parallel_for(
        nC, VELA_LAMBDA(label c) {
            scalar d = 0;
            for (label i = off[c]; i < off[c + 1]; ++i) {
                if (isOwn[i] != 0) {
                    d += s[face[i]];
                } else {
                    d -= s[face[i]];
                }
            }
            out[c] = d / V[c];
        });
}

label surfaceCells(label nC, const scalar* alpha, scalar tol, label* count, label* list) {
    parallel_for(1, VELA_LAMBDA(label) { count[0] = 0; });
    parallel_for(
        nC, VELA_LAMBDA(label c) {
            const scalar a = alpha[c];
            if (tol < a && a < 1 - tol) list[isoAtomicAdd(count, 1)] = c;
        });
    label n = 0;
    mem::copyBackendToHost(&n, count, sizeof(label));
    return n;
}

void extrema(label nC, const scalar* a, const scalar* sub, scalar& mx, scalar& mn) {
    const scalar big = std::numeric_limits<scalar>::max();
    if (sub) {
        mx = parallel_max(nC, VELA_LAMBDA(label c) { return a[c] - sub[c]; }, -big);
        mn = -parallel_max(nC, VELA_LAMBDA(label c) { return -(a[c] - sub[c]); }, -big);
    } else {
        mx = parallel_max(nC, VELA_LAMBDA(label c) { return a[c]; }, -big);
        mn = -parallel_max(nC, VELA_LAMBDA(label c) { return -a[c]; }, -big);
    }
}

void subtractKernel(label nC, const scalar* div, scalar* alpha) {
    parallel_for(nC, VELA_LAMBDA(label c) { alpha[c] = alpha[c] - div[c]; });
}

// advectV2412's update with Sp = Su = 0.
void updateV2412Kernel(label nC, const scalar* alphaOld, const scalar* div, scalar rDeltaT, scalar* alpha) {
    parallel_for(
        nC, VELA_LAMBDA(label c) {
            const scalar d = div[c] * rDeltaT;
            alpha[c] = (alphaOld[c] * rDeltaT + scalar(0) - d) / (rDeltaT - scalar(0));
        });
}

void snapClipKernel(label nC, scalar snap, bool clip, scalar* alpha) {
    if (snap > 0) {
        parallel_for(
            nC, VELA_LAMBDA(label c) {
                const scalar a = alpha[c];
                const scalar p0 = a - snap >= 0 ? scalar(1) : scalar(0);
                const scalar n0 = a - (scalar(1.0) - snap) <= 0 ? scalar(1) : scalar(0);
                const scalar p1 = a - (scalar(1.0) - snap) >= 0 ? scalar(1) : scalar(0);
                alpha[c] = a * p0 * n0 + p1;
            });
    }
    if (clip) {
        parallel_for(
            nC, VELA_LAMBDA(label c) {
                const scalar a = alpha[c];
                alpha[c] = a < scalar(1) ? (scalar(0) > a ? scalar(0) : a) : scalar(1);
            });
    }
}

}  // namespace

struct IsoAdvection::DeviceState {
    label nCells = 0, nFaces = 0, nInt = 0, nPoints = 0, nFv = 0, nIntFv = 0, nCopy = 0;
    std::vector<label> fvOfPoly;  // PolyMesh face -> FvContext face (the internal copy of a coupled face)
    Array<label> kind, own, nei;  // per FvContext face
    Array<label> copyDst, copySrc;
    Array<label> pOff, pSrc, pSrcA;  // point sources of U (boundary slots) and alpha (ghost cells on coupled faces)
    std::vector<label> syncPts;      // points the coupled point sums read or write
    std::vector<scalar> apH;         // full-size mirror of the point values of alpha
    Array<scalar> pW;
    Array<label> cOff, cFace, cOwn;
    Array<scalar> V;
    Array<scalar> ap, alphaOld, div;
    Array<Vec3> Up;
    Array<label> count, list;
    // Host mirrors in PolyMesh numbering; only the entries the host work
    // reads are filled.
    std::vector<scalar> alphaH, alpha2H, alphaOldH, zero, phiH, dVfH, corrH;
    std::vector<Vec3> UH, UpH;
    std::vector<char> updated;
    std::vector<label> lastSurf;
};

void IsoAdvection::DeviceStateDelete::operator()(DeviceState* d) const { delete d; }

bool IsoAdvection::deviceCapable(const FvContext& ctx) const {
    static const bool off = [] {
        const char* e = std::getenv("VELA_ISO_HOST");
        return e && std::string(e) == "1";
    }();
    if (off || ctx.mesh().moving()) return false;
    if (controls_.gradAlphaNormal || controls_.plicGradAlpha || controls_.plicRDF || !porosity_.empty()) return false;
    // Coupled patches: processor and plain cyclic ones (not AMI).
    for (const Patch& p : mesh_.patches) {
        if (!functionObjects::isCoupledPatchType(p.type)) continue;
        if (p.type != "processor" && p.type != "processorCyclic" && p.type != "cyclic") return false;
    }
    if (interp_->coupledPoints() || interp_->amiPoints()) return false;
    if (parallel::nRanks() > 1 && procPatches_.empty()) return false;
    const std::vector<label>& pf = ctx.mesh().polyFaces();
    const label nIntFv = ctx.nInternalFaces(), nBoundary = mesh_.nFaces() - nInternal_;
    if (ctx.nCells() != mesh_.nCells || ctx.nFaces() - nIntFv != nBoundary || pf.size() != sz(ctx.nFaces()))
        return false;
    // Boundary faces in the same order (the boundary values are indexed
    // so); the ghost copies of the coupled faces in the ghost cell order.
    for (label b = 0; b < nBoundary; ++b)
        if (pf[sz(nIntFv + b)] != nInternal_ + b) return false;
    for (label i = 0; i < nIntFv; ++i) {
        const label p = pf[sz(i)];
        if ((i < nInternal_) != (p < nInternal_)) return false;
        if (p >= nInternal_ && !faceCoupled_[sz(p - nInternal_)]) return false;
    }
    if (nIntFv - nInternal_ != ctx.nGhosts()) return false;
    return true;
}

IsoAdvection::DeviceState& IsoAdvection::deviceState(const FvContext& ctx) {
    if (dev_) return *dev_;
    dev_.reset(new DeviceState);
    DeviceState& d = *dev_;
    const std::vector<label>& pf = ctx.mesh().polyFaces();
    d.nCells = mesh_.nCells;
    d.nFaces = mesh_.nFaces();
    d.nInt = nInternal_;
    d.nPoints = mesh_.nPoints();
    d.nFv = ctx.nFaces();
    d.nIntFv = ctx.nInternalFaces();
    // PolyMesh face -> FvContext face: the internal copy of a coupled face
    // (its flux is the one used, as in the host version).
    d.fvOfPoly.assign(sz(d.nFaces), -1);
    for (label i = d.nIntFv; i < d.nFv; ++i) d.fvOfPoly[sz(pf[sz(i)])] = i;
    for (label i = 0; i < d.nIntFv; ++i) d.fvOfPoly[sz(pf[sz(i)])] = i;
    // Kind, owner and neighbour (the ghost cell of a coupled copy) of each
    // FvContext face.
    std::vector<label> kind(sz(d.nFv)), own(sz(d.nFv)), nei(sz(d.nFv), 0), copyDst, copySrc;
    for (label i = 0; i < d.nFv; ++i) {
        const label p = pf[sz(i)];
        own[sz(i)] = mesh_.owner[sz(p)];
        if (p < d.nInt) {
            kind[sz(i)] = kInternal;
            nei[sz(i)] = mesh_.neighbour[sz(p)];
        } else if (i < d.nIntFv) {
            kind[sz(i)] = kCoupled;
            nei[sz(i)] = d.nCells + i - d.nInt;
        } else if (faceCoupled_[sz(p - d.nInt)]) {
            kind[sz(i)] = kCopy;
            copyDst.push_back(i);
            copySrc.push_back(d.fvOfPoly[sz(p)]);
        } else {
            kind[sz(i)] = emptyFace(p) ? kEmpty : kPatch;
        }
    }
    d.kind.assign(kind);
    d.own.assign(own);
    d.nei.assign(nei);
    d.nCopy = static_cast<label>(copyDst.size());
    d.copyDst.assign(copyDst.empty() ? std::vector<label>{0} : copyDst);
    d.copySrc.assign(copySrc.empty() ? std::vector<label>{0} : copySrc);
    d.pOff.assign(interp_->pointOffsets());
    d.pSrc.assign(interp_->pointSources().empty() ? std::vector<label>{0} : interp_->pointSources());
    {
        // alpha: a coupled face's boundary value is the ghost cell's.
        std::vector<label> srcA = interp_->pointSources();
        for (label& k : srcA) {
            if (k >= 0) continue;
            const label b = -k - 1;
            if (faceCoupled_[sz(b)]) k = d.nCells + d.fvOfPoly[sz(d.nInt + b)] - d.nInt;
        }
        d.pSrcA.assign(srcA.empty() ? std::vector<label>{0} : srcA);
    }
    d.syncPts = interp_->synchronisedPoints();
    d.apH.assign(sz(d.nPoints), 0);
    d.pW.assign(interp_->pointWeights().empty() ? std::vector<scalar>{0} : interp_->pointWeights());
    // Faces of each cell in ascending PolyMesh order (empty faces left out).
    std::vector<label> cOff(sz(d.nCells) + 1, 0), cFace, cOwn, faces;
    for (label c = 0; c < d.nCells; ++c) {
        faces.clear();
        for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
            const label f = cellFaces_[sz(i)];
            if (!emptyFace(f)) faces.push_back(f);
        }
        std::sort(faces.begin(), faces.end());
        for (label f : faces) {
            cFace.push_back(d.fvOfPoly[sz(f)]);
            cOwn.push_back(mesh_.owner[sz(f)] == c ? 1 : 0);
        }
        cOff[sz(c) + 1] = static_cast<label>(cFace.size());
    }
    d.cOff.assign(cOff);
    d.cFace.assign(cFace.empty() ? std::vector<label>{0} : cFace);
    d.cOwn.assign(cOwn.empty() ? std::vector<label>{0} : cOwn);
    d.V.assign(geo_.cellVolumes);
    d.ap = Array<scalar>(d.nPoints);
    d.Up = Array<Vec3>(d.nPoints);
    d.alphaOld = Array<scalar>(d.nCells);
    d.div = Array<scalar>(d.nCells);
    d.count = Array<label>(1);
    d.list = Array<label>(std::max<label>(d.nCells, 1));
    d.alphaH.assign(sz(d.nCells), 0);
    d.alpha2H.assign(sz(d.nCells), 0);
    d.alphaOldH.assign(sz(d.nCells), 0);
    d.zero.assign(sz(d.nCells), 0);
    d.UH.assign(sz(d.nCells), Vec3{});
    d.UpH.assign(sz(d.nPoints), Vec3{});
    d.phiH.assign(sz(d.nFaces), 0);
    d.dVfH.assign(sz(d.nFaces), 0);
    d.corrH.assign(sz(d.nFaces), 0);
    d.updated.assign(sz(d.nFaces), 0);
    return d;
}

IsoAdvection::Stats IsoAdvection::advectDevice(const FvContext& ctx, Array<scalar>& alpha, const Array<scalar>& alphaB,
                                               const Array<Vec3>& U, const Array<Vec3>& UB, const Array<scalar>& phi,
                                               scalar dt, Array<scalar>& dVf) {
    DeviceState& d = deviceState(ctx);
    const bool v2412 = controls_.v2412;
    const label nC = d.nCells, nF = d.nFv;
    const bool par = parallel::nRanks() > 1;
    Stats stats;
    if (dVf.size() != nF) dVf = Array<scalar>(nF);
    scalar* a = alpha.data();
    scalar* dv = dVf.data();
    const scalar* ph = phi.data();
    if (v2412) copyKernel(nC, a, d.alphaOld.data());

    upwindKernel(nF, d.kind.data(), d.own.data(), d.nei.data(), d.nIntFv, ph, a, alphaB.data(), dt, dv);
    pointKernel(d.nPoints, d.pOff.data(), d.pSrcA.data(), d.pW.data(), a, alphaB.data(), d.ap.data());
    pointKernel(d.nPoints, d.pOff.data(), d.pSrc.data(), d.pW.data(), U.data(), UB.data(), d.Up.data());

    // The surface cells, ascending (the host's loop order).
    const label nS = surfaceCells(nC, a, controls_.surfCellTol, d.count.data(), d.list.data());
    std::vector<label> surf(sz(nS));
    if (nS > 0) mem::copyBackendToHost(surf.data(), d.list.data(), sz(nS) * sizeof(label));
    std::sort(surf.begin(), surf.end());

    // What cutting them reads: alpha and U of the cells, the point values
    // of their points, phi on their faces.
    std::vector<label> pts;
    for (label c : surf)
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k)
            pts.push_back(cellPoints_[sz(k)]);
    sortUnique(pts);
    // The coupled point sums need the values at the points they read.
    const std::vector<label> pullPts = d.syncPts.empty() ? pts : merged(pts, d.syncPts);
    const std::vector<label> sFaces = facesOf(surf);
    std::vector<label> sFacesFv(sFaces.size());
    for (std::size_t i = 0; i < sFaces.size(); ++i) sFacesFv[i] = d.fvOfPoly[sz(sFaces[i])];
    {
        const std::vector<scalar> av = gather(static_cast<const scalar*>(a), surf);
        const std::vector<Vec3> uv = gather(U.data(), surf);
        for (std::size_t i = 0; i < surf.size(); ++i) {
            d.alphaH[sz(surf[i])] = av[i];
            d.UH[sz(surf[i])] = uv[i];
        }
        const std::vector<scalar> apv = gather(static_cast<const scalar*>(d.ap.data()), pullPts);
        const std::vector<Vec3> upv = gather(static_cast<const Vec3*>(d.Up.data()), pullPts);
        for (std::size_t i = 0; i < pullPts.size(); ++i) {
            d.apH[sz(pullPts[i])] = apv[i];
            d.UpH[sz(pullPts[i])] = upv[i];
        }
        if (!d.syncPts.empty() || par) {
            interp_->synchronise(d.apH);
            interp_->synchronise(d.UpH);
        }
        interp_->constrainPoints(d.UpH, pts);
        std::vector<scalar> apPts(pts.size());
        for (std::size_t i = 0; i < pts.size(); ++i) apPts[i] = d.apH[sz(pts[i])];
        setCutPointValues(pts, apPts);
        const std::vector<scalar> pv = gather(ph, sFacesFv);
        for (std::size_t i = 0; i < sFaces.size(); ++i) d.phiH[sz(sFaces[i])] = pv[i];
    }
    if (v2412) {
        if (interfaceNormal_.size() != sz(nC)) {
            interfaceNormal_.assign(sz(nC), Vec3{});
            interfaceCentre_.assign(sz(nC), Vec3{});
        }
        for (label c : d.lastSurf) {
            interfaceNormal_[sz(c)] = Vec3{};
            interfaceCentre_[sz(c)] = Vec3{};
        }
    }
    std::vector<label> cutFaces;
    const std::vector<label> cut = cutCells(surf, d.alphaH, d.UH, d.UpH, d.phiH, dt, d.dVfH, cutFaces);
    syncProcPatches(d.dVfH, &cutFaces);
    sortUnique(cutFaces);
    {
        std::vector<label> idx(cutFaces.size());
        std::vector<scalar> val(cutFaces.size());
        for (std::size_t i = 0; i < cutFaces.size(); ++i) {
            idx[i] = d.fvOfPoly[sz(cutFaces[i])];
            val[i] = d.dVfH[sz(cutFaces[i])];
        }
        scatter(dv, idx, val);
    }
    stats.nSurfaceCells = v2412 ? static_cast<label>(cut.size()) : nS;
    if (par && !v2412) stats.nSurfaceCells = static_cast<label>(parallel::sum(static_cast<long long>(nS)));
    if (v2412) d.lastSurf = cut;

    // Gathers a PolyMesh-numbered face list's values of an FvContext face
    // array into a host mirror.
    const auto pullFaces = [&](const scalar* src, const std::vector<label>& faces, std::vector<scalar>& mirror) {
        std::vector<label> fv(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) fv[i] = d.fvOfPoly[sz(faces[i])];
        const std::vector<scalar> v = gather(src, fv);
        for (std::size_t i = 0; i < faces.size(); ++i) mirror[sz(faces[i])] = v[i];
    };
    const auto pullCells = [&](const scalar* src, const std::vector<label>& cells, std::vector<scalar>& mirror) {
        const std::vector<scalar> v = gather(src, cells);
        for (std::size_t i = 0; i < cells.size(); ++i) mirror[sz(cells[i])] = v[i];
    };
    const auto pushFaces = [&](const std::vector<label>& faces) {
        std::vector<label> idx(faces.size());
        std::vector<scalar> val(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) {
            idx[i] = d.fvOfPoly[sz(faces[i])];
            val[i] = d.dVfH[sz(faces[i])];
        }
        scatter(dv, idx, val);
    };
    const auto div = [&] { divKernel(nC, d.cOff.data(), d.cFace.data(), d.cOwn.data(), d.V.data(), dv, d.div.data()); };

    scalar mx = 0, mn = 0;
    if (!v2412) {
        // limitFluxes on the cells timeIntegratedFlux marked.
        div();
        extrema(nC, a, d.div.data(), mx, mn);
        if (par) {
            mx = parallel::max(mx);
            mn = parallel::min(mn);
        }
        const scalar maxAlphaMinus1 = mx - 1, minAlpha = mn;
        stats.minBefore = minAlpha;
        stats.maxBefore = maxAlphaMinus1;
        const scalar aTol = scalar(1.0e-12);
        if (controls_.nAlphaBounds > 0 && (maxAlphaMinus1 > aTol || minAlpha < -aTol)) {
            const std::vector<label> B = merged(surf, boundingCellsV1912(cut));
            const std::vector<label> FB = facesOf(B);
            pullCells(a, B, d.alphaH);
            pullFaces(ph, FB, d.phiH);
            pullFaces(dv, FB, d.dVfH);
            std::vector<label> corrected, changed;
            for (label n = 0; n < controls_.nAlphaBounds; ++n) {
                if (maxAlphaMinus1 > aTol) {
                    for (label f : FB) d.corrH[sz(f)] = d.dVfH[sz(f)];
                    boundFromAboveCells(d.alphaH, d.phiH, dt, d.corrH, B, corrected);
                    for (label f : corrected) {
                        if (emptyFace(f)) continue;
                        d.dVfH[sz(f)] = d.corrH[sz(f)];
                        changed.push_back(f);
                    }
                    syncProcPatches(d.dVfH, &changed);
                }
                if (minAlpha < -aTol) {
                    for (label c : B) d.alpha2H[sz(c)] = scalar(1.0) - d.alphaH[sz(c)];
                    for (label f : FB) d.corrH[sz(f)] = d.phiH[sz(f)] * dt - d.dVfH[sz(f)];
                    boundFromAboveCells(d.alpha2H, d.phiH, dt, d.corrH, B, corrected);
                    for (label f : corrected) {
                        if (emptyFace(f)) continue;
                        d.dVfH[sz(f)] = d.phiH[sz(f)] * dt - d.corrH[sz(f)];
                        changed.push_back(f);
                    }
                    syncProcPatches(d.dVfH, &changed);
                }
            }
            sortUnique(changed);
            pushFaces(changed);
        }
        div();
        subtractKernel(nC, d.div.data(), a);
        extrema(nC, a, nullptr, mx, mn);
        if (par) {
            mx = parallel::max(mx);
            mn = parallel::min(mn);
        }
    } else {
        const scalar rDeltaT = scalar(1.0) / dt;
        div();
        updateV2412Kernel(nC, d.alphaOld.data(), d.div.data(), rDeltaT, a);
        // limitFluxesV2412 on the surface cells and their face neighbours.
        const scalar aTol = 100 * kSmall;
        // v2412's gMax/gMin: every processor takes the same number of passes.
        const auto globalExtrema = [&] {
            extrema(nC, a, nullptr, mx, mn);
            if (par) {
                mx = parallel::max(mx);
                mn = parallel::min(mn);
            }
        };
        globalExtrema();
        if (controls_.nAlphaBounds > 0 && (mx - 1 > aTol || mn < -aTol)) {
            const std::vector<label> B = boundingCellsV2412(cut);
            const std::vector<label> FB = facesOf(B);
            std::vector<label> B3 = merged(faceCellsOf(FB), B);
            // A cyclic face's correction also reaches the owner of the
            // neighbour patch's face.
            for (label f : FB) {
                if (f < d.nInt) continue;
                const label nb = cyclicNbr_[sz(f - d.nInt)];
                if (nb >= 0) B3.push_back(mesh_.owner[sz(nb)]);
            }
            sortUnique(B3);
            pullCells(a, B3, d.alphaH);
            pullCells(d.alphaOld.data(), B, d.alphaOldH);
            pullFaces(ph, FB, d.phiH);
            pullFaces(dv, FB, d.dVfH);
            std::vector<label> cells, faces;
            for (label n = 0; n < controls_.nAlphaBounds; ++n) {
                if (!(mx - 1 > aTol || mn < -aTol)) break;
                for (label f : FB) d.corrH[sz(f)] = 0;
                cells.clear();
                faces.clear();
                boundPassV2412(d.alphaH, d.alphaOldH, d.zero, d.zero, d.phiH, dt, d.dVfH, d.corrH, B, d.updated, &cells,
                               &faces);
                sortUnique(cells);
                sortUnique(faces);
                std::vector<scalar> av(cells.size());
                for (std::size_t i = 0; i < cells.size(); ++i) av[i] = d.alphaH[sz(cells[i])];
                scatter(a, cells, av);
                pushFaces(faces);
                globalExtrema();
            }
        }
    }
    stats.minAfter = mn;
    stats.maxAfter = mx - 1;
    snapClipKernel(nC, controls_.snapTol, controls_.clip, a);
    if (d.nCopy > 0) copyFacesKernel(d.nCopy, d.copyDst.data(), d.copySrc.data(), dv);
    return stats;
}

}  // namespace vela::fv
