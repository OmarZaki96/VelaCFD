// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's MPLIC and PLIC face values (see mplic.hpp). Written from
// the algorithm's description; the evaluation order follows OpenFOAM's so
// that the iso-values, volumes and areas agree to round-off.

#include "vela/fv/mplic.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <map>
#include <utility>

#include "vela/lagrangian/tracking.hpp"

namespace vela::fv {

namespace {

constexpr scalar kVSmall = DBL_MIN;
constexpr scalar kSmall = DBL_EPSILON;
const scalar kRootSmall = std::sqrt(DBL_EPSILON);

std::size_t sz(label i) { return static_cast<std::size_t>(i); }
scalar signOf(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }
Vec3 normalisedOf(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : Vec3{};
}

// cubicEqn(a, b, c, d).roots() of OpenFOAM 13 (values of every root, of
// whatever type: the scheme looks at the values only).
void cubicRoots13(scalar a, scalar b, scalar c, scalar d, scalar out[3]) {
    using namespace vela::lagrangian;
    if (d == 0 && a != 0) {
        Root1 r[2];
        quadraticRoots(a, b, c, r);
        out[0] = 0;
        out[1] = r[0].v;
        out[2] = r[1].v;
        return;
    }
    const Roots3 r = cubicRoots(a, b, c, d);
    out[0] = r.v[0];
    out[1] = r.v[1];
    out[2] = r.v[2];
}

// Polygon area vector (face::area of a point list).
Vec3 polygonArea(const std::vector<Vec3>& ps) {
    if (ps.size() == 3) return (1.0 / 2.0) * cross(ps[1] - ps[0], ps[2] - ps[0]);
    Vec3 pAvg{};
    for (const Vec3& p : ps) pAvg += p;
    pAvg /= static_cast<scalar>(ps.size());
    Vec3 sumA{};
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const Vec3& p = ps[i];
        const Vec3& pNext = ps[i + 1 == ps.size() ? 0 : i + 1];
        sumA += cross(pNext - p, pAvg - p);
    }
    return (1.0 / 2.0) * sumA;
}

// Polygon centre from its area vector (MPLICface::Cf).
Vec3 polygonCentre(const std::vector<Vec3>& ps, const Vec3& area) {
    if (ps.size() == 3) return (1.0 / 3.0) * (ps[0] + ps[1] + ps[2]);
    Vec3 pAvg{};
    for (const Vec3& p : ps) pAvg += p;
    pAvg /= static_cast<scalar>(ps.size());
    const Vec3 sumAHat = normalisedOf(area);
    scalar sumAn = 0;
    Vec3 sumAnc{};
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const Vec3& p = ps[i];
        const Vec3& pNext = ps[i + 1 == ps.size() ? 0 : i + 1];
        const Vec3 a = cross(pNext - p, pAvg - p);
        const Vec3 c = p + pNext + pAvg;
        const scalar an = dot(a, sumAHat);
        sumAn += an;
        sumAnc += an * c;
    }
    if (sumAn > kVSmall) return (1.0 / 3.0) * sumAnc / sumAn;
    return pAvg;
}

// One cell (MPLICcellStorage).
struct CellInfo {
    const PolyMesh* mesh = nullptr;
    const std::vector<scalar>* pointsAlpha = nullptr;
    const label* faces = nullptr;  // the cell's faces, OpenFOAM's order
    label nFaces = 0;
    const label* points = nullptr;  // ascending
    label nPoints = 0;
    std::vector<char> owns;
    scalar cellAlpha = 0, V = 0;
    Vec3 C{};
    std::vector<Vec3> Sf, Cf;
    std::vector<scalar> magSf, facesAlphaMin, facesAlphaMax;
    scalar alphaMin = 0, alphaMax = 0;

    label size() const { return nFaces; }
    const label* faceVerts(label i, label& n) const {
        const label f = faces[i];
        const label s = mesh->faceOffsets[sz(f)];
        n = mesh->faceOffsets[sz(f) + 1] - s;
        return mesh->faceVertices.data() + s;
    }
    scalar pA(label p) const { return (*pointsAlpha)[sz(p)]; }
    const Vec3& pt(label p) const { return mesh->points[sz(p)]; }
};

// MPLICface: cuts a face at an iso-value; the submerged part's points.
struct FaceCutter {
    std::vector<Vec3> cutPoints, subPoints;
    std::vector<label> cutEdges;
    bool flipped = false;

    // Single cut (the cut cell, the tetrahedra): 1 one cut, -1 more, 0 none.
    template <class PointAt, class AlphaAt>
    int cut(const label* f, label n, PointAt pointAt, AlphaAt alphaAt, scalar target, bool ow) {
        cutPoints.clear();
        subPoints.clear();
        flipped = !ow;
        label fp = 0;
        for (label i = 1; i < n; ++i)
            if (alphaAt(f[i]) < alphaAt(f[fp])) fp = i;
        const auto fc = [n](label i) { return i == n - 1 ? label(0) : i + 1; };
        const auto rc = [n](label i) { return i != 0 ? i - 1 : n - 1; };
        label nextFp = flipped ? rc(fp) : fc(fp);
        for (label i = 0; i < n; ++i) {
            const scalar fl = alphaAt(f[fp]);
            const scalar fk = alphaAt(f[nextFp]);
            const Vec3 pL = pointAt(f[fp]);
            const Vec3 pK = pointAt(f[nextFp]);
            if (fl >= target && !cutPoints.empty()) subPoints.push_back(pL);
            if ((fl < target && fk >= target) || (fl >= target && fk < target)) {
                const scalar coeff = (target - fk) / (fl - fk);
                const Vec3 c = pK + coeff * (pL - pK);
                cutPoints.push_back(c);
                subPoints.push_back(c);
            }
            if (flipped) {
                fp = rc(fp);
                nextFp = rc(fp);
            } else {
                fp = fc(fp);
                nextFp = fc(fp);
            }
        }
        if (cutPoints.size() == 2) return 1;
        if (cutPoints.size() > 2) return -1;
        return 0;
    }

    // Face-edge walk (multiple cuts): starts at edge faceEdgei of the face
    // (or the minimum point when -1); stops at the second cut, returning 1
    // and the cut edge's index in faceEdgei.
    int cutWalk(const CellInfo& ci, const label* f, label n, const std::vector<label>& faceEdges,
                const std::vector<char>& isEdgeCutOld, std::vector<char>& isEdgeCut, label& faceEdgei, scalar target,
                bool ow) {
        cutPoints.clear();
        subPoints.clear();
        cutEdges.clear();
        flipped = false;
        const auto fc = [n](label i) { return i == n - 1 ? label(0) : i + 1; };
        const auto rc = [n](label i) { return i != 0 ? i - 1 : n - 1; };
        label fp;
        if (faceEdgei == -1) {
            fp = 0;
            for (label i = 1; i < n; ++i)
                if (ci.pA(f[i]) < ci.pA(f[fp])) fp = i;
            flipped = !ow;
        } else {
            const label startPoint = faceEdgei;
            const label fwd = fc(startPoint);
            const label back = rc(startPoint);
            const label lEdgeP = f[fwd] == f[fc(faceEdgei)] ? fwd : back;
            fp = ci.pA(f[startPoint]) < ci.pA(f[lEdgeP]) ? startPoint : lEdgeP;
            if (!((lEdgeP == fwd && ci.pA(f[startPoint]) < ci.pA(f[lEdgeP])) ||
                  (lEdgeP == back && ci.pA(f[startPoint]) > ci.pA(f[lEdgeP]))))
                flipped = true;
        }
        label nextFp, edgei;
        if (flipped) {
            nextFp = rc(fp);
            edgei = nextFp;
        } else {
            nextFp = fc(fp);
            edgei = fp;
        }
        for (label i = 0; i < n; ++i) {
            const scalar fl = ci.pA(f[fp]);
            const scalar fk = ci.pA(f[nextFp]);
            const Vec3& pL = ci.pt(f[fp]);
            const Vec3& pK = ci.pt(f[nextFp]);
            const label edg = faceEdges[sz(edgei)];
            if (fl >= target && !cutPoints.empty()) subPoints.push_back(pL);
            if (!isEdgeCutOld[sz(edg)] && ((fl < target && fk >= target) || (fl >= target && fk < target))) {
                const scalar coeff = (target - fk) / (fl - fk);
                const Vec3 c = pK + coeff * (pL - pK);
                cutPoints.push_back(c);
                subPoints.push_back(c);
                cutEdges.push_back(edg);
                isEdgeCut[sz(edg)] = 1;
            }
            if (cutPoints.size() == 2) {
                faceEdgei = edgei;
                return 1;
            }
            if (flipped) {
                fp = rc(fp);
                nextFp = rc(fp);
                edgei = nextFp;
            } else {
                fp = fc(fp);
                nextFp = fc(fp);
                edgei = fp;
            }
        }
        return 0;
    }

    Vec3 Sf() const { return polygonArea(subPoints); }
    Vec3 Cf(const Vec3& area) const { return polygonCentre(subPoints, area); }
};

// MPLICcell with unweighted (area) face values.
class CellCutter {
public:
    CellCutter(bool multiCut, scalar gMin, scalar gMax) : multiCut_(multiCut), gMin_(gMin), gMax_(gMax) {}

    bool matchAlpha(const CellInfo& ci) {
        addressing_ = false;
        int status = calcMatchAlphaCutCell(ci, false);
        if (status == 0 && multiCut_) status = calcMatchAlphaCutCell(ci, true);
        return status == 1;
    }
    const std::vector<scalar>& alphaf() const { return alphaf_; }

private:
    bool multiCut_;
    scalar gMin_, gMax_;  // over every mesh point (the tetrahedra's test)
    std::vector<scalar> alphaf_;
    scalar cutAlpha_ = -1;
    Vec3 cutSf_{};
    scalar subCellVolume_ = 0;
    FaceCutter fc_;
    std::vector<Vec3> cutPoints_;
    std::vector<label> cutEdges_;
    std::vector<Vec3> subFaceAreas_, subFaceCentres_;
    std::vector<scalar> subFaceMagSf_;
    scalar pC_[4] = {0, 0, 0, 0}, cC_[4] = {0, 0, 0, 0};
    scalar tetPA_[4] = {0, 0, 0, 0};
    Vec3 tetPoints_[4], tetSf_[4], tetCf_[4];
    const label tetFaces_[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    bool addressing_ = false;
    std::vector<std::vector<label>> localEdgeFaces_, localFaceEdges_;
    std::vector<scalar> cellPointsAlpha_, pointsAlpha_;

    void clearOneCut() {
        cutPoints_.clear();
        cutEdges_.clear();
        subFaceAreas_.clear();
        subFaceCentres_.clear();
    }
    void clear() {
        clearOneCut();
        subFaceMagSf_.clear();
        cutAlpha_ = -1;
        cutSf_ = Vec3{};
        subCellVolume_ = 0;
    }
    void resetFaceFields(label n) {
        alphaf_.assign(sz(n), 0);
        subFaceMagSf_.assign(sz(n), 0);
    }
    void appendSfCf(const Vec3& Sf, const Vec3& Cf, scalar magSf, bool own = true) {
        if (magSf > 0) {
            subFaceAreas_.push_back(own ? Sf : -Sf);
            subFaceCentres_.push_back(Cf);
        }
    }
    Vec3 cutAverage() const {
        Vec3 s{};
        for (const Vec3& p : cutPoints_) s += p;
        return s / static_cast<scalar>(cutPoints_.size());
    }
    bool cutStatusCalcSf() {
        bool differs = false;
        const Vec3 pAvg = cutAverage();
        for (std::size_t i = 0; i < cutPoints_.size(); i += 2) {
            const Vec3 area = cross(cutPoints_[i] - pAvg, cutPoints_[i + 1] - pAvg);
            cutSf_ += area;
            if (signOf(area.x * cutSf_.x) == -1 || signOf(area.y * cutSf_.y) == -1 || signOf(area.z * cutSf_.z) == -1)
                differs = true;
        }
        cutSf_ *= 0.5;
        return differs;
    }
    Vec3 calcCutSf() const {
        Vec3 a{};
        const Vec3 pAvg = cutAverage();
        for (std::size_t i = 0; i < cutPoints_.size(); i += 2)
            a += cross(cutPoints_[i] - pAvg, cutPoints_[i + 1] - pAvg);
        a *= 0.5;
        return a;
    }
    Vec3 calcCutCf(const Vec3& cutSf) const {
        const Vec3 sumAHat = normalisedOf(cutSf);
        const Vec3 pAvg = cutAverage();
        scalar sumAn = 0;
        Vec3 sumAnc{};
        for (std::size_t i = 0; i < cutPoints_.size(); i += 2) {
            const Vec3 a = cross(cutPoints_[i] - pAvg, cutPoints_[i + 1] - pAvg);
            const Vec3 c = cutPoints_[i] + cutPoints_[i + 1] + pAvg;
            const scalar an = dot(a, sumAHat);
            sumAn += an;
            sumAnc += an * c;
        }
        if (sumAn > kVSmall) return (1.0 / 3.0) * sumAnc / sumAn;
        return pAvg;
    }
    void calcSubCellVolume() {
        Vec3 cEst = subFaceCentres_[0];
        for (std::size_t i = 1; i < subFaceCentres_.size(); ++i) cEst += subFaceCentres_[i];
        cEst /= static_cast<scalar>(subFaceCentres_.size());
        subCellVolume_ = 0;
        for (std::size_t i = 0; i < subFaceAreas_.size(); ++i)
            subCellVolume_ += dot(subFaceAreas_[i], subFaceCentres_[i] - cEst);
        subCellVolume_ /= 3.0;
    }
    void calcAlphaf(const CellInfo& ci) {
        const label n = ci.size();
        alphaf_.resize(sz(n));
        for (label i = 0; i < n; ++i) {
            if (ci.magSf[sz(i)] > kVSmall) {
                scalar a = subFaceMagSf_[sz(i)] / ci.magSf[sz(i)];
                alphaf_[sz(i)] = a > 1 ? scalar(1) : a;
            } else {
                alphaf_[sz(i)] = 0;
            }
        }
    }

    void calcAddressing(const CellInfo& ci) {
        // Edges of the cell numbered locally (identity only matters).
        std::map<std::pair<label, label>, label> edges;
        localFaceEdges_.assign(sz(ci.size()), {});
        std::vector<std::vector<label>> edgeFaces;
        for (label i = 0; i < ci.size(); ++i) {
            label n;
            const label* f = ci.faceVerts(i, n);
            for (label k = 0; k < n; ++k) {
                const label a = f[k], b = f[k + 1 == n ? 0 : k + 1];
                const auto key = std::make_pair(std::min(a, b), std::max(a, b));
                auto it = edges.find(key);
                if (it == edges.end()) {
                    it = edges.emplace(key, static_cast<label>(edgeFaces.size())).first;
                    edgeFaces.emplace_back();
                }
                edgeFaces[sz(it->second)].push_back(i);
                localFaceEdges_[sz(i)].push_back(it->second);
            }
        }
        localEdgeFaces_ = std::move(edgeFaces);
        addressing_ = true;
    }

    int calcMatchAlphaCutCell(const CellInfo& ci, bool tetDecom) {
        clear();
        const scalar cellAlpha = ci.cellAlpha;
        if (std::fabs(ci.alphaMax - ci.alphaMin) < kVSmall) return -1;
        findPointAlphaBounds(ci, tetDecom);
        if (std::fabs(pC_[0] - pC_[3]) < kVSmall) return -1;
        for (int i = 1; i <= 2; ++i) {
            pC_[i] = pC_[0] + (pC_[3] - pC_[0]) * (i / 3.0);
            cC_[i] = calcAlpha(ci, pC_[i], tetDecom);
        }
        const scalar* b = cC_;
        const scalar coeffs[4] = {scalar(-4.5 * b[0] + 13.5 * b[1] - 13.5 * b[2] + 4.5 * b[3]),
                                  scalar(9.0 * b[0] - 22.5 * b[1] + 18.0 * b[2] - 4.5 * b[3]),
                                  scalar(-5.5 * b[0] + 9.0 * b[1] - 4.5 * b[2] + 1.0 * b[3]), scalar(1.0 * b[0])};
        findRoots(ci, coeffs, tetDecom);
        if (std::fabs(cutAlpha_) > kRootSmall && (1 - std::fabs(cellAlpha / cutAlpha_)) > 0.1) return 0;
        calcAlphaf(ci);
        return 1;
    }

    void findPointAlphaBounds(const CellInfo& ci, bool tetDecom) {
        const scalar cellAlpha = ci.cellAlpha;
        cellPointsAlpha_.clear();
        for (label i = 0; i < ci.nPoints; ++i) cellPointsAlpha_.push_back(ci.pA(ci.points[i]));
        if (tetDecom) cellPointsAlpha_.push_back(cellAlpha);
        std::sort(cellPointsAlpha_.begin(), cellPointsAlpha_.end());
        pointsAlpha_.clear();
        pointsAlpha_.push_back(cellPointsAlpha_[0]);
        for (std::size_t i = 1; i < cellPointsAlpha_.size(); ++i)
            if (std::fabs(cellPointsAlpha_[i - 1] - cellPointsAlpha_[i]) > kVSmall)
                pointsAlpha_.push_back(cellPointsAlpha_[i]);
        const label nAlphas = static_cast<label>(pointsAlpha_.size());
        if (nAlphas < 2) {
            pC_[0] = pC_[3] = -1;
            cC_[0] = cC_[3] = -1;
        } else if (nAlphas == 2) {
            pC_[0] = pointsAlpha_.front();
            pC_[3] = pointsAlpha_.back();
            cC_[0] = 1;
            cC_[3] = 0;
        } else {
            label index = static_cast<label>(std::round(nAlphas / 2.0)) - 1;
            scalar target = pointsAlpha_[sz(index)];
            scalar cutAlpha = calcAlpha(ci, target, tetDecom);
            scalar targetOld = target;
            scalar cutAlphaOld = cutAlpha;
            for (label i = 1; i < nAlphas - 1; ++i) {
                (cutAlpha >= cellAlpha) ? ++index : --index;
                if (index == nAlphas - 1) {
                    cC_[0] = cutAlpha;
                    cC_[3] = 0;
                    pC_[0] = target;
                    pC_[3] = pointsAlpha_[sz(index)];
                    break;
                } else if (index == 0) {
                    cC_[0] = 1;
                    cC_[3] = cutAlpha;
                    pC_[0] = pointsAlpha_[sz(index)];
                    pC_[3] = target;
                    break;
                }
                target = pointsAlpha_[sz(index)];
                cutAlpha = calcAlpha(ci, target, tetDecom);
                if (cutAlphaOld > cellAlpha && cutAlpha < cellAlpha) {
                    cC_[0] = cutAlphaOld;
                    cC_[3] = cutAlpha;
                    pC_[0] = targetOld;
                    pC_[3] = target;
                    break;
                } else if (cutAlphaOld < cellAlpha && cutAlpha > cellAlpha) {
                    cC_[0] = cutAlpha;
                    cC_[3] = cutAlphaOld;
                    pC_[0] = target;
                    pC_[3] = targetOld;
                    break;
                }
                targetOld = target;
                cutAlphaOld = cutAlpha;
            }
        }
    }

    void findRoots(const CellInfo& ci, const scalar coeff[4], bool tetDecom) {
        const scalar cellAlpha = ci.cellAlpha;
        scalar roots[3];
        cubicRoots13(coeff[0], coeff[1], coeff[2], coeff[3] - cellAlpha, roots);
        scalar rootOld = kSmall;
        scalar target = 0;
        label nRoots = 0;
        scalar selected[3] = {0, 0, 0};
        const scalar pMax = std::max(std::max(std::max(pC_[0], pC_[1]), pC_[2]), pC_[3]);
        const scalar pMin = std::min(std::min(std::min(pC_[0], pC_[1]), pC_[2]), pC_[3]);
        const scalar sFactor = pC_[3] - pC_[0];
        for (int i = 0; i < 3; ++i) {
            const scalar root = roots[i] * sFactor + pC_[0];
            if (root < pMax && root > pMin && rootOld != root) {
                target = (target == 0) ? root : target;
                selected[nRoots++] = root;
            }
            rootOld = root;
        }
        cutAlpha_ = calcAlpha(ci, target, tetDecom);
        scalar error = std::fabs(cutAlpha_ - cellAlpha);
        if (nRoots > 0 && error > 1e-3) {
            scalar minError = error;
            label minIndex = 0;
            for (label r = 1; r < nRoots; ++r) {
                const scalar a = calcAlpha(ci, selected[r], tetDecom);
                error = std::fabs(cellAlpha - a);
                if (error < minError) {
                    minError = error;
                    minIndex = r;
                }
            }
            cutAlpha_ = calcAlpha(ci, selected[minIndex], tetDecom);
        }
    }

    scalar calcAlpha(const CellInfo& ci, scalar target, bool tetDecom) {
        return tetDecom ? calcTetCutCellVolumeAlpha(ci, target) : calcCutCellVolumeAlpha(ci, target);
    }

    scalar calcCutCellVolumeAlpha(const CellInfo& ci, scalar target) {
        const scalar V = ci.V;
        if (ci.alphaMax > target && ci.alphaMin < target) {
            const bool status = singleCutCell(ci, target);
            if (!status && multiCut_) multiCutCell(ci, target);
            if (!subFaceCentres_.empty()) calcSubCellVolume();
            if (subCellVolume_ <= 0) {
                resetFaceFields(ci.size());
                subCellVolume_ = 0;
                return 0;
            }
            return std::min(subCellVolume_, V) / V;
        } else if (target <= ci.alphaMin) {
            subFaceMagSf_ = ci.magSf;
            subCellVolume_ = V;
            return 1;
        }
        resetFaceFields(ci.size());
        subCellVolume_ = 0;
        return 0;
    }

    scalar calcTetCutCellVolumeAlpha(const CellInfo& ci, scalar target) {
        clear();
        resetFaceFields(ci.size());
        // OpenFOAM 13 replaces the work list of point values by every mesh
        // point's value and the target (findPointAlphaBounds goes on
        // reading it); its minimum and maximum decide the cut.
        pointsAlpha_.assign(ci.pointsAlpha->begin(), ci.pointsAlpha->end());
        pointsAlpha_.push_back(target);
        const scalar pMin = std::min(gMin_, target), pMax = std::max(gMax_, target);
        scalar cellVolume = 0;
        if (pMin < target && pMax > target) {
            const Vec3 a = ci.C;
            tetPA_[0] = ci.cellAlpha;
            std::vector<label> f;
            for (label fi = 0; fi < ci.size(); ++fi) {
                label n;
                const label* fv = ci.faceVerts(fi, n);
                f.assign(fv, fv + n);
                if (!ci.owns[sz(fi)] && n > 2)
                    for (label i = 1; i < (n + 1) / 2; ++i) std::swap(f[sz(i)], f[sz(n - i)]);
                const label bL = f[0];
                const Vec3 b = ci.pt(bL);
                tetPA_[1] = ci.pA(bL);
                for (label i = 1; i < n - 1; ++i) {
                    const label cL = f[sz(i)], dL = f[sz(i + 1)];
                    const Vec3 c = ci.pt(cL);
                    const Vec3 d = ci.pt(dL);
                    tetPA_[2] = ci.pA(cL);
                    tetPA_[3] = ci.pA(dL);
                    const scalar tetMax = std::max(std::max(std::max(tetPA_[0], tetPA_[1]), tetPA_[2]), tetPA_[3]);
                    const scalar tetMin = std::min(std::min(std::min(tetPA_[0], tetPA_[1]), tetPA_[2]), tetPA_[3]);
                    const scalar tetMag = (1.0 / 6.0) * dot(cross(b - a, c - a), d - a);
                    const Vec3 Sa = 0.5 * cross(c - b, d - b);
                    cellVolume += tetMag;
                    if (tetMin < target && tetMax > target) {
                        tetPoints_[0] = a;
                        tetPoints_[1] = b;
                        tetPoints_[2] = c;
                        tetPoints_[3] = d;
                        tetSf_[0] = Sa;
                        tetSf_[1] = 0.5 * cross(d - a, c - a);
                        tetSf_[2] = 0.5 * cross(b - a, d - a);
                        tetSf_[3] = 0.5 * cross(c - a, b - a);
                        tetCf_[0] = (1.0 / 3.0) * (b + c + d);
                        tetCf_[1] = (1.0 / 3.0) * (a + d + c);
                        tetCf_[2] = (1.0 / 3.0) * (a + b + d);
                        tetCf_[3] = (1.0 / 3.0) * (a + c + b);
                        cutTetCell(target, fi);
                        if (!subFaceCentres_.empty()) calcSubCellVolume();
                    } else if (tetMin >= target) {
                        subCellVolume_ += tetMag;
                        subFaceMagSf_[sz(fi)] += mag(Sa);
                    }
                }
            }
            if (subCellVolume_ <= 0) {
                resetFaceFields(ci.size());
                subCellVolume_ = 0;
                return 0;
            }
            return std::min(subCellVolume_, cellVolume) / cellVolume;
        } else if (target <= pMin) {
            subFaceMagSf_ = ci.magSf;
            subCellVolume_ = cellVolume;
            return 1;
        }
        resetFaceFields(ci.size());
        subCellVolume_ = 0;
        return 0;
    }

    bool singleCutCell(const CellInfo& ci, scalar target) {
        clear();
        resetFaceFields(ci.size());
        bool moreCutsPerFace = false;
        for (label fi = 0; fi < ci.size(); ++fi) {
            if (ci.facesAlphaMin[sz(fi)] >= target) {
                appendSfCf(ci.Sf[sz(fi)], ci.Cf[sz(fi)], ci.magSf[sz(fi)], ci.owns[sz(fi)] != 0);
                subFaceMagSf_[sz(fi)] = ci.magSf[sz(fi)];
                continue;
            } else if (ci.facesAlphaMax[sz(fi)] < target) {
                continue;
            }
            label n;
            const label* f = ci.faceVerts(fi, n);
            const int cutType = fc_.cut(
                f, n, [&ci](label p) { return ci.pt(p); }, [&ci](label p) { return ci.pA(p); }, target,
                ci.owns[sz(fi)] != 0);
            if (cutType == -1) {
                moreCutsPerFace = true;
            } else if (cutType == 1) {
                cutPoints_.insert(cutPoints_.end(), fc_.cutPoints.begin(), fc_.cutPoints.end());
                if (fc_.subPoints.size() > 2) {
                    const Vec3 Sf = fc_.Sf();
                    const Vec3 Cf = fc_.Cf(Sf);
                    const scalar magSf = mag(Sf);
                    appendSfCf(Sf, Cf, magSf);
                    subFaceMagSf_[sz(fi)] += magSf;
                }
            }
        }
        bool differs = false;
        if (cutPoints_.size() > 2) {
            differs = cutStatusCalcSf();
            const Vec3 Cf = calcCutCf(cutSf_);
            appendSfCf(cutSf_, Cf, mag(cutSf_));
        }
        return !(differs || moreCutsPerFace);
    }

    void multiCutCell(const CellInfo& ci, scalar target) {
        clear();
        resetFaceFields(ci.size());
        if (!addressing_) calcAddressing(ci);
        std::vector<char> isEdgeCutOld(localEdgeFaces_.size(), 0), isEdgeCut(localEdgeFaces_.size(), 0);
        std::vector<char> submerged(sz(ci.size()), 0);
        label facei, nextFace, faceEdgei;
        int status;
        for (label cutI = 0; cutI < ci.size(); ++cutI) {
            faceEdgei = -1;
            facei = 0;
            nextFace = 0;
            status = 0;
            label j = 0;
            while (j < ci.size()) {
                facei = (status == 0) ? j : nextFace;
                if (ci.facesAlphaMin[sz(facei)] >= target && !submerged[sz(facei)]) {
                    submerged[sz(facei)] = 1;
                    appendSfCf(ci.Sf[sz(facei)], ci.Cf[sz(facei)], ci.magSf[sz(facei)], ci.owns[sz(facei)] != 0);
                    subFaceMagSf_[sz(facei)] = ci.magSf[sz(facei)];
                }
                label n;
                const label* f = ci.faceVerts(facei, n);
                status = fc_.cutWalk(ci, f, n, localFaceEdges_[sz(facei)], isEdgeCutOld, isEdgeCut, faceEdgei, target,
                                     ci.owns[sz(facei)] != 0);
                if (status) {
                    const label edgei = localFaceEdges_[sz(facei)][sz(faceEdgei)];
                    const std::vector<label>& edgeFaces = localEdgeFaces_[sz(edgei)];
                    nextFace = edgeFaces[edgeFaces[0] == facei ? 1 : 0];
                    const std::vector<label>& nfe = localFaceEdges_[sz(nextFace)];
                    faceEdgei = -1;
                    for (std::size_t k = 0; k < nfe.size(); ++k)
                        if (nfe[k] == edgei) {
                            faceEdgei = static_cast<label>(k);
                            break;
                        }
                }
                cutPoints_.insert(cutPoints_.end(), fc_.cutPoints.begin(), fc_.cutPoints.end());
                cutEdges_.insert(cutEdges_.end(), fc_.cutEdges.begin(), fc_.cutEdges.end());
                if (fc_.subPoints.size() > 2 && !submerged[sz(facei)]) {
                    const Vec3 Sf = fc_.Sf();
                    const Vec3 Cf = fc_.Cf(Sf);
                    const scalar magSf = mag(Sf);
                    appendSfCf(Sf, Cf, magSf);
                    subFaceMagSf_[sz(facei)] += magSf;
                }
                if (!cutEdges_.empty() && cutEdges_.front() == cutEdges_.back()) break;
                if (status == 0) ++j;
            }
            isEdgeCutOld = isEdgeCut;
            if (cutPoints_.empty()) break;
            const Vec3 Sf = calcCutSf();
            const Vec3 Cf = calcCutCf(Sf);
            appendSfCf(Sf, Cf, mag(Sf));
            cutSf_ += Sf;
            cutPoints_.clear();
            cutEdges_.clear();
        }
    }

    void cutTetCell(scalar target, label faceOrig) {
        clearOneCut();
        for (int k = 0; k < 4; ++k) {
            const label* f = tetFaces_[k];
            if (std::min(std::min(tetPA_[f[0]], tetPA_[f[1]]), tetPA_[f[2]]) >= target) {
                const Vec3 Sf = tetSf_[k];
                const Vec3 Cf = tetCf_[k];
                appendSfCf(Sf, Cf, mag(Sf));
                if (k == 0) subFaceMagSf_[sz(faceOrig)] += mag(Sf);
                continue;
            } else if (std::max(std::max(tetPA_[f[0]], tetPA_[f[1]]), tetPA_[f[2]]) < target) {
                continue;
            }
            fc_.cut(
                f, 3, [this](label p) { return tetPoints_[p]; }, [this](label p) { return tetPA_[p]; }, target, true);
            cutPoints_.insert(cutPoints_.end(), fc_.cutPoints.begin(), fc_.cutPoints.end());
            if (fc_.subPoints.size() > 2) {
                const Vec3 Sf = fc_.Sf();
                const Vec3 Cf = fc_.Cf(Sf);
                const scalar magSf = mag(Sf);
                appendSfCf(Sf, Cf, magSf);
                if (k == 0) subFaceMagSf_[sz(faceOrig)] += magSf;
            }
        }
        if (cutPoints_.size() > 2) {
            const Vec3 Sf = calcCutSf();
            const Vec3 Cf = calcCutCf(Sf);
            appendSfCf(Sf, Cf, mag(Sf));
            cutSf_ += Sf;
        }
    }
};

}  // namespace

Mplic::Mplic(const PolyMesh& mesh, const MeshGeometry& geometry) : mesh_(mesh), geo_(geometry) {
    const label nc = mesh.nCells, nf = mesh.nFaces(), nInt = mesh.nInternalFaces();
    cellFaceOffsets_.assign(sz(nc) + 1, 0);
    for (label f = 0; f < nf; ++f) {
        ++cellFaceOffsets_[sz(mesh.owner[sz(f)]) + 1];
        if (f < nInt) ++cellFaceOffsets_[sz(mesh.neighbour[sz(f)]) + 1];
    }
    for (label c = 0; c < nc; ++c) cellFaceOffsets_[sz(c) + 1] += cellFaceOffsets_[sz(c)];
    cellFaces_.assign(sz(cellFaceOffsets_.back()), 0);
    std::vector<label> fill(cellFaceOffsets_.begin(), cellFaceOffsets_.end() - 1);
    for (label f = 0; f < nf; ++f) cellFaces_[sz(fill[sz(mesh.owner[sz(f)])]++)] = f;
    for (label f = 0; f < nInt; ++f) cellFaces_[sz(fill[sz(mesh.neighbour[sz(f)])]++)] = f;

    cellPointOffsets_.assign(sz(nc) + 1, 0);
    std::vector<label> pts;
    for (label c = 0; c < nc; ++c) {
        pts.clear();
        for (label k = cellFaceOffsets_[sz(c)]; k < cellFaceOffsets_[sz(c) + 1]; ++k) {
            const label f = cellFaces_[sz(k)];
            for (label q = mesh.faceOffsets[sz(f)]; q < mesh.faceOffsets[sz(f) + 1]; ++q)
                pts.push_back(mesh.faceVertices[sz(q)]);
        }
        std::sort(pts.begin(), pts.end());
        pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
        cellPoints_.insert(cellPoints_.end(), pts.begin(), pts.end());
        cellPointOffsets_[sz(c) + 1] = static_cast<label>(cellPoints_.size());
    }
    magSf_.resize(sz(nf));
    for (label f = 0; f < nf; ++f) magSf_[sz(f)] = mag(geo_.faceAreas[sz(f)]);
}

void Mplic::correct(const std::vector<scalar>& alpha, const std::vector<scalar>& pointAlpha,
                    const std::vector<scalar>& phi, bool multiCut, std::vector<scalar>& faceAlpha) const {
    const scalar tol = 1e-6;
    const label nc = mesh_.nCells;
    scalar gMin = pointAlpha.empty() ? 0 : pointAlpha[0], gMax = gMin;
    for (const scalar a : pointAlpha) {
        gMin = std::min(gMin, a);
        gMax = std::max(gMax, a);
    }
    std::vector<scalar> alphaf(faceAlpha.size(), 0);
    std::vector<char> corrected(faceAlpha.size(), 0);
    CellCutter cutter(multiCut, gMin, gMax);
    CellInfo ci;
    ci.mesh = &mesh_;
    ci.pointsAlpha = &pointAlpha;
    for (label c = 0; c < nc; ++c) {
        const scalar a = alpha[sz(c)];
        if (!(a < (1 - tol) && a > tol)) continue;
        const label f0 = cellFaceOffsets_[sz(c)], nF = cellFaceOffsets_[sz(c) + 1] - f0;
        ci.faces = cellFaces_.data() + f0;
        ci.nFaces = nF;
        const label p0 = cellPointOffsets_[sz(c)];
        ci.points = cellPoints_.data() + p0;
        ci.nPoints = cellPointOffsets_[sz(c) + 1] - p0;
        ci.cellAlpha = a;
        ci.V = geo_.cellVolumes[sz(c)];
        ci.C = geo_.cellCentres[sz(c)];
        ci.owns.assign(sz(nF), 0);
        ci.Sf.resize(sz(nF));
        ci.Cf.resize(sz(nF));
        ci.magSf.resize(sz(nF));
        ci.facesAlphaMin.resize(sz(nF));
        ci.facesAlphaMax.resize(sz(nF));
        for (label i = 0; i < nF; ++i) {
            const label f = ci.faces[i];
            ci.owns[sz(i)] = mesh_.owner[sz(f)] == c ? 1 : 0;
            ci.Sf[sz(i)] = geo_.faceAreas[sz(f)];
            ci.Cf[sz(i)] = geo_.faceCentres[sz(f)];
            ci.magSf[sz(i)] = magSf_[sz(f)];
            label n;
            const label* fv = ci.faceVerts(i, n);
            scalar mn = pointAlpha[sz(fv[0])], mx = mn;
            for (label k = 1; k < n; ++k) {
                mn = std::min(mn, pointAlpha[sz(fv[k])]);
                mx = std::max(mx, pointAlpha[sz(fv[k])]);
            }
            ci.facesAlphaMin[sz(i)] = mn;
            ci.facesAlphaMax[sz(i)] = mx;
        }
        // OpenFOAM 13 (MPLICcellStorage): from the mesh's first point, then
        // the cell's points but its first.
        scalar mn = pointAlpha[0], mx = pointAlpha[0];
        for (label i = 1; i < ci.nPoints; ++i) {
            mn = std::min(mn, pointAlpha[sz(ci.points[i])]);
            mx = std::max(mx, pointAlpha[sz(ci.points[i])]);
        }
        ci.alphaMin = mn;
        ci.alphaMax = mx;
        if (!cutter.matchAlpha(ci)) continue;
        const std::vector<scalar>& af = cutter.alphaf();
        for (label i = 0; i < nF; ++i) {
            const label f = ci.faces[i];
            const scalar s = signOf(phi[sz(f)]);
            if ((ci.owns[sz(i)] && s == 1) || (!ci.owns[sz(i)] && s == -1)) {
                alphaf[sz(f)] = af[sz(i)];
                corrected[sz(f)] = 1;
            }
        }
    }
    for (std::size_t f = 0; f < faceAlpha.size(); ++f)
        if (corrected[f]) faceAlpha[f] = alphaf[f];
}

}  // namespace vela::fv
