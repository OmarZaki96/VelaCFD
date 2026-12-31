// OpenFOAM v2412's iso cuts of cells by a point field (cutFaceIso /
// cutCellIso): shared by the adjoint topology iso-surface and the
// interfaceHeatResistance phase-change model.
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv::isocut {

#ifdef VELA_SINGLE_PRECISION
inline constexpr scalar kSmall = 1e-6f;
inline constexpr scalar kVSmall = 1e-37f;
inline constexpr scalar kRootVSmall = 1e-18f;
#else
inline constexpr scalar kSmall = 1e-15;
inline constexpr scalar kVSmall = 1e-300;
inline constexpr scalar kRootVSmall = 1e-150;
#endif

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }
inline scalar signOf(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }

// Sub-face of a polygon cut by a point field (cutFace::calcSubFace with
// cutFaceIso's point status): status -1 (in the fluid), 1 (none of it) or
// 0 (cut: the sub-face points, the points on the surface, the sub-face
// centre and area).
struct IsoFaceCut {
    int status = 1;
    Vec3 centre{}, area{};
    std::vector<Vec3> sub, surface;
};

inline void subFaceCentreAndArea(const std::vector<Vec3>& p, Vec3& centre, Vec3& area) {
    const std::size_t n = p.size();
    if (n == 3) {
        centre = scalar(1.0 / 3.0) * (p[0] + p[1] + p[2]);
        area = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
        return;
    }
    Vec3 fc = p[0];
    for (std::size_t i = 1; i < n; ++i) fc = fc + p[i];
    fc = fc / static_cast<scalar>(n);
    Vec3 sumN{}, sumAc{};
    scalar sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& next = p[(i + 1) % n];
        const Vec3 c = p[i] + next + fc;
        const Vec3 nv = cross(next - p[i], fc - p[i]);
        const scalar a = mag(nv);
        sumN = sumN + nv;
        sumA += a;
        sumAc = sumAc + a * c;
    }
    if (sumA < kRootVSmall) {
        centre = fc;
        area = Vec3{};
    } else {
        centre = scalar(1.0 / 3.0) * sumAc / sumA;
        area = scalar(0.5) * sumN;
    }
}

class IsoCutter {
public:
    IsoCutter(const PolyMesh& m, const MeshGeometry& g, const std::vector<scalar>& pointValues)
        : mesh_(m), geo_(g), f_(pointValues) {}

    // cutFaceIso::calcSubFace.
    int cutFace(label face, scalar iso, IsoFaceCut& r) const {
        r.sub.clear();
        r.surface.clear();
        r.centre = r.area = Vec3{};
        const label n = mesh_.faceSize(face);
        const label* v = mesh_.face(face);
        st_.resize(sz(n));
        label inLiquid = 0, first = -1;
        for (label i = 0; i < n; ++i) {
            scalar s = f_[sz(v[i])] - iso;
            if (std::abs(s) < 10 * kSmall) s = 0;
            st_[sz(i)] = s;
            if (s > 10 * kSmall) {
                ++inLiquid;
                if (first == -1) first = i;
            }
        }
        if (inLiquid == n) {
            r.centre = geo_.faceCentres[sz(face)];
            r.area = geo_.faceAreas[sz(face)];
            return r.status = -1;
        }
        if (inLiquid == 0) return r.status = 1;
        for (label i = first; i < first + n; ++i) {
            const label idx = i % n, next = (i + 1) % n;
            const Vec3& P = mesh_.points[sz(v[idx])];
            const scalar a = st_[sz(idx)], b = st_[sz(next)];
            if (a > 0) {
                r.sub.push_back(P);
            } else if (a == 0) {
                r.sub.push_back(P);
                r.surface.push_back(P);
            }
            if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
                const scalar w = (scalar(0.0) - a) / (b - a);
                const Vec3 q = P + w * (mesh_.points[sz(v[next])] - P);
                r.sub.push_back(q);
                r.surface.push_back(q);
            }
        }
        if (r.sub.size() >= 3) {
            subFaceCentreAndArea(r.sub, r.centre, r.area);
            return r.status = 0;
        }
        return r.status = -1;
    }

    // cutCellIso::calcSubCell (the iso-face only): 0 when the cell is cut,
    // with the iso-face centre, area and edges.
    int cutCell(const std::vector<label>& cellFaces, scalar iso) {
        centres_.clear();
        edges_.clear();
        facePoints_.clear();
        faceCentre_ = faceArea_ = Vec3{};
        bool below = true, above = true;
        label nBelow = 0;
        IsoFaceCut r;
        for (label f : cellFaces) {
            const int s = cutFace(f, iso, r);
            if (s == 0) {
                centres_.push_back(r.centre);
                edges_.push_back(r.surface);
                below = above = false;
            } else if (s == -1) {
                centres_.push_back(r.centre);
                above = false;
                ++nBelow;
            } else {
                below = false;
            }
        }
        if (below || above) return below ? -1 : 1;
        // calcGeomDataCutFace about the average of the cut face centres.
        Vec3 subEst{};
        for (const Vec3& c : centres_) subEst = subEst + c;
        subEst = subEst / static_cast<scalar>(centres_.size());
        Vec3 fCentre{};
        label nEdgePoints = 0;
        for (const auto& e : edges_)
            for (const Vec3& q : e) {
                fCentre = fCentre + q;
                ++nEdgePoints;
            }
        if (nEdgePoints > 0) fCentre = fCentre / static_cast<scalar>(nEdgePoints);
        Vec3 sumN{}, sumAc{};
        scalar sumA = 0;
        for (const auto& e : edges_)
            for (std::size_t k = 0; k + 1 < e.size(); ++k) {
                const Vec3& next = e[k + 1];
                const Vec3 c = e[k] + next + fCentre;
                const Vec3 nv = cross(next - e[k], fCentre - e[k]);
                const scalar a = mag(nv);
                sumN = sumN + signOf(dot(nv, sumN)) * nv;
                sumA += a;
                sumAc = sumAc + a * c;
            }
        if (sumA < kRootVSmall) {
            faceCentre_ = fCentre;
        } else {
            faceCentre_ = scalar(1.0 / 3.0) * sumAc / sumA;
            faceArea_ = scalar(0.5) * sumN;
        }
        if (dot(faceArea_, faceCentre_ - subEst) >= 0) faceArea_ = scalar(-1) * faceArea_;
        if (mag(faceArea_) < kRootVSmall) return nBelow == 0 ? 1 : -1;
        return 0;
    }

    const Vec3& faceCentre() const { return faceCentre_; }
    const Vec3& faceArea() const { return faceArea_; }

    // cutCell::calcIsoFacePointsFromEdges: the edge points ordered by angle
    // about the face centre, repeats (within 1e-8 rad) dropped.
    const std::vector<Vec3>& facePoints() {
        if (!facePoints_.empty() || mag(faceArea_) < kVSmall) return facePoints_;
        const Vec3 zhat = faceArea_ / mag(faceArea_);
        Vec3 xhat = edges_[0][0] - faceCentre_;
        xhat = xhat - dot(xhat, zhat) * zhat;
        if (mag(xhat) < kVSmall) return facePoints_;
        xhat = xhat / mag(xhat);
        // normalised(zhat ^ xhat), then normalised again (as v2412: the
        // second pass changes the last bits, which decide angles of +-pi).
        Vec3 yhat = cross(zhat, xhat);
        if (mag(yhat) < kVSmall) return facePoints_;
        yhat = yhat / mag(yhat);
        yhat = yhat / mag(yhat);
        std::vector<Vec3> pts;
        std::vector<scalar> angles;
        for (const auto& e : edges_)
            for (const Vec3& p : e) {
                pts.push_back(p);
                angles.push_back(std::atan2(dot(p - faceCentre_, yhat), dot(p - faceCentre_, xhat)));
            }
        std::vector<std::size_t> order(pts.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return angles[a] < angles[b]; });
        facePoints_.push_back(pts[order[0]]);
        for (std::size_t i = 1; i < order.size(); ++i)
            if (std::abs(angles[order[i]] - angles[order[i - 1]]) > 1e-8) facePoints_.push_back(pts[order[i]]);
        return facePoints_;
    }

private:
    const PolyMesh& mesh_;
    const MeshGeometry& geo_;
    const std::vector<scalar>& f_;
    mutable std::vector<scalar> st_;
    std::vector<Vec3> centres_;
    std::vector<std::vector<Vec3>> edges_;
    std::vector<Vec3> facePoints_;
    Vec3 faceCentre_{}, faceArea_{};
};

}  // namespace vela::fv::isocut
