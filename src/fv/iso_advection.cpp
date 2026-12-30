// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/iso_advection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;
constexpr scalar kVSmall = 1e-37f;
constexpr scalar kRootVSmall = 1e-18f;
#else
constexpr scalar kSmall = 1e-15;
constexpr scalar kVSmall = 1e-300;
constexpr scalar kRootVSmall = 1e-150;
#endif

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }
// OpenFOAM's sign (sign(0) = 1), pos0 and neg0.
inline scalar sgn(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }
inline scalar pos0(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }
inline scalar neg0(scalar x) { return x <= 0 ? scalar(1) : scalar(0); }

// Stable sort permutation (OpenFOAM's sortedOrder).
std::vector<label> sortedOrder(const std::vector<scalar>& v) {
    std::vector<label> o(v.size());
    std::iota(o.begin(), o.end(), label(0));
    std::stable_sort(o.begin(), o.end(), [&](label a, label b) { return v[sz(a)] < v[sz(b)]; });
    return o;
}

// v / |v|, or zero for a vanishing vector.
Vec3 normalised(const Vec3& v) {
    const scalar s = mag(v);
    return s < kRootVSmall ? Vec3{} : v / s;
}

// Sum of points in order, from zero.
Vec3 sumOf(const std::vector<Vec3>& p) {
    Vec3 s{};
    for (const Vec3& x : p) s = s + x;
    return s;
}

// Centre and area vector of a polygon (a sub-face): a triangle directly,
// else a fan of triangles about the vertex average weighted by the squared
// triangle areas.
void polygonCentreAndArea(const std::vector<Vec3>& p, Vec3& centre, Vec3& area) {
    const std::size_t n = p.size();
    centre = Vec3{};
    area = Vec3{};
    if (n == 3) {
        centre = sumOf(p) / scalar(3);
        area = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
    } else if (n > 0) {
        const Vec3 fc = sumOf(p) / static_cast<scalar>(n);
        Vec3 sumN{}, sumAc{};
        scalar sumA = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3& next = p[(i + 1) % n];
            const Vec3 c = p[i] + next + fc;
            const Vec3 nv = cross(next - p[i], fc - p[i]);
            const scalar a = magSqr(nv);
            sumN = sumN + nv;
            sumA += a;
            sumAc = sumAc + a * c;
        }
        if (sumA < kRootVSmall) {
            centre = fc;
        } else {
            centre = (scalar(1.0 / 3.0) * sumAc) / sumA;
            area = scalar(0.5) * sumN;
        }
    }
}

// A face cut by an isovalue of point values: -1 fully submerged (values
// above the isovalue), 0 cut, 1 fully above the surface (dry).
struct FaceCut {
    int status = 1;
    Vec3 surface[2];           // the face-interface line (cut faces)
    std::vector<Vec3> points;  // the submerged sub-face (cut faces)

    // n points P(i) with values F(i).
    template <class PointAt, class ValueAt>
    int cut(label n, PointAt P, ValueAt F, scalar iso) {
        points.clear();
        scalar firstEdgeCut = -1, lastEdgeCut = -1;
        label firstSub = -1, nSub = 0;
        // Values within 10 SMALL of the isovalue are lifted off it.
        const auto lifted = [&](scalar f) {
            return std::abs(f - iso) < 10 * kSmall ? f + sgn(f - iso) * 10 * kSmall : f;
        };
        scalar f1 = lifted(F(0));
        for (label i = 0; i < n; ++i) {
            const label i2 = (i + 1) % n;
            const scalar f2 = lifted(F(i2));
            if (f1 > iso) {
                ++nSub;
                if (f2 < iso) lastEdgeCut = (iso - f1) / (f2 - f1);
            } else if (f1 < iso && f2 > iso) {
                if (firstSub == -1) {
                    firstSub = i2;
                    firstEdgeCut = (iso - f1) / (f2 - f1);
                }
            }
            f1 = f2;
        }
        if (firstSub != -1) {
            status = 0;
            const label e = firstSub + nSub;
            label a = (e - 1) % n, b = e % n;
            surface[0] = P(a) + lastEdgeCut * (P(b) - P(a));
            a = (firstSub - 1 + n) % n;
            b = firstSub;
            surface[1] = P(a) + firstEdgeCut * (P(b) - P(a));
            points.push_back(surface[0]);
            points.push_back(surface[1]);
            for (label k = 0; k < nSub; ++k) points.push_back(P((firstSub + k) % n));
        } else if (f1 < iso) {
            status = 1;
        } else {
            status = -1;
        }
        return status;
    }

    // Area vector of the submerged sub-face (zero unless cut).
    Vec3 subArea() const {
        Vec3 c, a;
        polygonCentreAndArea(points, c, a);
        return a;
    }
};

// Points where the line of value f0 crosses the polygon edges (a vertex at
// f0 counts once).
void cutPoints(const std::vector<Vec3>& pts, const std::vector<scalar>& f, scalar f0, std::vector<Vec3>& out) {
    out.clear();
    const std::size_t n = pts.size();
    const auto snapped = [&](scalar v) { return std::abs(v - f0) < 10 * kSmall ? f0 : v; };
    scalar f1 = snapped(f[0]);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t i2 = (i + 1) % n;
        const scalar f2 = snapped(f[i2]);
        if ((f1 < f0 && f2 > f0) || (f1 > f0 && f2 < f0)) {
            const scalar s = (f0 - f1) / (f2 - f1);
            out.push_back(pts[i] + s * (pts[i2] - pts[i]));
        } else if (f1 == f0) {
            out.push_back(pts[i]);
        }
        f1 = f2;
    }
}

// OpenFOAM v2412's cutFace::calcSubFaceCentreAndArea: a triangle directly,
// else a fan about the vertex average weighted by the triangle areas.
void subFaceCentreAndArea2412(const std::vector<Vec3>& p, Vec3& centre, Vec3& area) {
    const std::size_t n = p.size();
    centre = Vec3{};
    area = Vec3{};
    if (n == 3) {
        centre = scalar(1.0 / 3.0) * (p[0] + p[1] + p[2]);
        area = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
    } else if (n > 0) {
        const Vec3 fc = sumOf(p) / static_cast<scalar>(n);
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
        } else {
            centre = (scalar(1.0 / 3.0) * sumAc) / sumA;
            area = scalar(0.5) * sumN;
        }
    }
}

// OpenFOAM v2412's face cut (cutFace::calcSubFace with its callers' point
// status): st holds each point's signed distance from the surface, already
// snapped to zero where tiny; a point is in the liquid when st > liquidTol.
// Returns -1 all in the liquid (the caller takes the whole face), 1 none,
// 0 cut (sub-face centre and area, and the points on the surface). A "cut"
// face with fewer than three sub-face points is -1 with a zero sub-face, as
// OpenFOAM leaves it.
struct FaceCut2412 {
    int status = 1;
    Vec3 centre{}, area{};
    std::vector<Vec3> sub, surface;

    template <class PointAt>
    int cut(label n, PointAt P, const std::vector<scalar>& st, scalar liquidTol) {
        sub.clear();
        surface.clear();
        centre = area = Vec3{};
        label inLiquid = 0, first = -1;
        for (label i = 0; i < n; ++i) {
            if (st[sz(i)] > liquidTol) {
                ++inLiquid;
                if (first == -1) first = i;
            }
        }
        if (inLiquid == n) return status = -1;
        if (inLiquid == 0) return status = 1;
        for (label i = first; i < first + n; ++i) {
            const label idx = i % n, next = (i + 1) % n;
            const scalar a = st[sz(idx)], b = st[sz(next)];
            if (a > 0) {
                sub.push_back(P(idx));
            } else if (a == 0) {
                sub.push_back(P(idx));
                surface.push_back(P(idx));
            }
            if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
                const scalar w = (scalar(0.0) - a) / (b - a);
                const Vec3 q = P(idx) + w * (P(next) - P(idx));
                sub.push_back(q);
                surface.push_back(q);
            }
        }
        if (sub.size() >= 3) {
            subFaceCentreAndArea2412(sub, centre, area);
            return status = 0;
        }
        return status = -1;
    }
};

// Area of the quadrilateral swept between two face-interface lines, as
// area(t) = alpha t^2 + beta t over the normalised interval.
void quadAreaCoeffs(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, scalar& alpha, scalar& beta) {
    alpha = 0;
    beta = 0;
    if (p0.empty() || p1.empty()) return;
    const Vec3 A = p0[0];
    Vec3 B = p0[0], C = p1[0], D = p1[0];
    if (p0.size() == 2) B = p0[1];
    if (p1.size() == 2) D = p1[1];
    if (dot(B - A, D - C) > 0) std::swap(C, D);
    const scalar Bx = mag(B - A);
    Vec3 xhat;
    if (Bx > 10 * kSmall) {
        xhat = normalised(B - A);
    } else if (mag(C - D) > 10 * kSmall) {
        xhat = normalised(C - D);
    } else {
        return;
    }
    Vec3 yhat = D - A;
    yhat = yhat - dot(yhat, xhat) * xhat;
    if (mag(yhat) > 10 * kSmall) {
        yhat = yhat / mag(yhat);
        const scalar Cx = dot(C - A, xhat);
        const scalar Cy = std::abs(dot(C - A, yhat));
        const scalar Dx = dot(D - A, xhat);
        const scalar Dy = std::abs(dot(D - A, yhat));
        alpha = scalar(0.5) * ((Cx - Bx) * Dy - Dx * Cy);
        beta = scalar(0.5) * Bx * (Dy + Cy);
    }
}

// The time integral over [0, dt] of the submerged area of a polygon whose
// points the interface reaches at pTimes.
// v2412: the initial submerged area by its face cut; triangle2412 (the
// triangles of a face whose arrival times change direction more than
// twice) reproduces v2412's pointField overload, which cuts with the
// unsigned arrival times and takes the sorted point indices as the times.
scalar timeIntegratedArea(const std::vector<Vec3>& pts, const std::vector<scalar>& pTimes, scalar dt, scalar magSf,
                          scalar Un0, bool v2412 = false, bool triangle2412 = false) {
    const std::vector<label> order = sortedOrder(pTimes);
    const scalar firstTime = pTimes[sz(order.front())];
    const scalar lastTime = pTimes[sz(order.back())];
    // Swept before the step: full if the cell fills, else empty.
    if (lastTime <= 0) return magSf * dt * pos0(Un0);
    // Not reached within the step: empty if the cell fills, else full.
    if (firstTime >= dt) return magSf * dt * (1 - pos0(Un0));

    std::vector<Vec3> line, newLine;
    scalar initialArea = 0, time = 0, tIntArea = 0;
    if (firstTime > 0) {
        time = firstTime;
        initialArea = magSf * (scalar(1.0) - pos0(Un0));
        tIntArea = initialArea * time;
        cutPoints(pts, pTimes, time, line);
    } else {
        // Cut at the start: the submerged part is where -sign(Un0) pTimes
        // lies above zero.
        std::vector<scalar> g(pTimes.size());
        const scalar s = triangle2412 ? scalar(1) : -sgn(Un0);
        for (std::size_t i = 0; i < g.size(); ++i) g[i] = s * pTimes[i];
        if (v2412) {
            for (scalar& x : g)
                if (std::abs(x) < 10 * kSmall) x = 0;
            FaceCut2412 fc;
            const label n = static_cast<label>(pts.size());
            if (fc.cut(n, [&](label i) { return pts[sz(i)]; }, g, 10 * kSmall) == -1 && fc.sub.empty()) {
                initialArea = magSf;  // the whole face
            } else {
                initialArea = mag(fc.area);
            }
        } else {
            FaceCut fc;
            fc.cut(
                static_cast<label>(pts.size()), [&](label i) { return pts[sz(i)]; },
                [&](label i) { return g[sz(i)]; }, scalar(0));
            initialArea = mag(fc.subArea());
        }
        cutPoints(pts, pTimes, time, line);
    }

    std::vector<scalar> sortedTimes;
    {
        scalar prev = time;
        const scalar tSmall = std::max(scalar(1e-6) * dt, 10 * kSmall);
        for (label o : order) {
            const scalar t = triangle2412 ? static_cast<scalar>(o) : pTimes[sz(o)];
            if (t > prev + tSmall && t <= dt) {
                sortedTimes.push_back(t);
                prev = t;
            }
        }
    }
    const scalar sU = sgn(Un0);
    for (scalar newTime : sortedTimes) {
        cutPoints(pts, pTimes, newTime, newLine);
        scalar alpha = 0, beta = 0;
        quadAreaCoeffs(line, newLine, alpha, beta);
        tIntArea += (newTime - time) * (initialArea + sU * (alpha / scalar(3.0) + scalar(0.5) * beta));
        initialArea += sU * (alpha + beta);
        line = newLine;
        time = newTime;
    }
    if (lastTime > dt) {
        cutPoints(pts, pTimes, dt, newLine);
        scalar alpha = 0, beta = 0;
        quadAreaCoeffs(line, newLine, alpha, beta);
        tIntArea += (dt - time) * (initialArea + sU * (alpha / scalar(3.0) + scalar(0.5) * beta));
    } else {
        tIntArea += magSf * (dt - lastTime) * pos0(Un0);
    }
    return tIntArea;
}

// Gaussian elimination with implicitly scaled partial pivoting (Crout LU,
// OpenFOAM's LUsolve), for the 4x4 Vandermonde system of the cubic fit and
// the least-squares gradient fit.
template <int m>
void luSolve(scalar (&M)[m][m], scalar (&b)[m]) {
    scalar vv[m];
    int pivot[m];
    for (int i = 0; i < m; ++i) {
        scalar largest = 0;
        for (int j = 0; j < m; ++j) {
            const scalar t = std::abs(M[i][j]);
            if (t > largest) largest = t;
        }
        if (largest == 0) throw std::runtime_error("isoAdvection: singular matrix (cubic or least-squares fit)");
        vv[i] = scalar(1.0) / largest;
    }
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < j; ++i) {
            scalar s = M[i][j];
            for (int k = 0; k < i; ++k) s -= M[i][k] * M[k][j];
            M[i][j] = s;
        }
        int iMax = 0;
        scalar largest = 0;
        for (int i = j; i < m; ++i) {
            scalar s = M[i][j];
            for (int k = 0; k < j; ++k) s -= M[i][k] * M[k][j];
            M[i][j] = s;
            const scalar t = vv[i] * std::abs(s);
            if (t >= largest) {
                largest = t;
                iMax = i;
            }
        }
        pivot[j] = iMax;
        if (j != iMax) {
            for (int k = 0; k < m; ++k) std::swap(M[j][k], M[iMax][k]);
            vv[iMax] = vv[j];
        }
        if (M[j][j] == 0) M[j][j] = kSmall;
        if (j != m - 1) {
            const scalar rDiag = scalar(1.0) / M[j][j];
            for (int i = j + 1; i < m; ++i) M[i][j] *= rDiag;
        }
    }
    int ii = 0;
    for (int i = 0; i < m; ++i) {
        const int ip = pivot[i];
        scalar s = b[ip];
        b[ip] = b[i];
        if (ii != 0) {
            for (int j = ii - 1; j < i; ++j) s -= M[i][j] * b[j];
        } else if (s != 0) {
            ii = i + 1;
        }
        b[i] = s;
    }
    for (int i = m - 1; i >= 0; --i) {
        scalar s = b[i];
        for (int j = i + 1; j < m; ++j) s -= M[i][j] * b[j];
        b[i] = s / M[i][i];
    }
}

}  // namespace

// ============================================================== cell cutting

// A cell cut by an isovalue of the point field: the isoface, the
// submerged sub-cell and its volume fraction.
struct IsoAdvection::Cutter {
    const PolyMesh& mesh;
    const MeshGeometry& geo;
    const std::vector<label>& cellFaceOffsets;
    const std::vector<label>& cellFaces;
    const std::vector<label>& cellPointOffsets;
    const std::vector<label>& cellPoints;
    std::vector<scalar> ap;  // point values
    // Worker cutters (cutCells on several threads) read the main cutter's.
    const std::vector<scalar>* apShared = nullptr;
    scalar apAt(label p) const { return apShared ? (*apShared)[sz(p)] : ap[sz(p)]; }

    label cell = -1;
    scalar isoValue = 0;
    int status = -1;
    std::vector<Vec3> cutCentres, cutAreas;
    std::vector<std::array<Vec3, 2>> edges;
    std::vector<label> fullySub;
    Vec3 isoCentre{}, isoArea{}, subCentre{};
    scalar subVolume = 0, vof = 0;
    bool vofDone = false;
    FaceCut fc;
    // v2412 (cutCellIso / cutCellPLIC); plic: the plane normal (unit) of the
    // cell being cut, its base C + n cutValue.
    bool v2412 = false, plic = false;
    Vec3 plicN{};
    FaceCut2412 fc2;
    std::vector<scalar> st2;
    std::vector<Vec3> cutFaceCentres2, cutFaceAreas2;
    std::vector<std::vector<Vec3>> edges2;

    Cutter(const PolyMesh& m, const MeshGeometry& g, const std::vector<label>& cfo, const std::vector<label>& cf,
           const std::vector<label>& cpo, const std::vector<label>& cp)
        : mesh(m), geo(g), cellFaceOffsets(cfo), cellFaces(cf), cellPointOffsets(cpo), cellPoints(cp) {}

    int cutMeshFace(label f, scalar iso) {
        const label* v = mesh.face(f);
        return fc.cut(
            mesh.faceSize(f), [&](label i) { return mesh.points[sz(v[i])]; }, [&](label i) { return apAt(v[i]); }, iso);
    }

    void subCellCentreAndVolume() {
        vofDone = true;
        if (status == 0) {
            subCentre = Vec3{};
            subVolume = 0;
            const label nCellFaces = 1 + static_cast<label>(cutCentres.size() + fullySub.size());
            Vec3 cEst = isoCentre + sumOf(cutCentres);
            for (label f : fullySub) cEst = cEst + geo.faceCentres[sz(f)];
            cEst = cEst / static_cast<scalar>(nCellFaces);
            const auto add = [&](const Vec3& fCentre, const Vec3& fArea) {
                const scalar pyr3Vol = std::max(std::abs(dot(fArea, fCentre - cEst)), kVSmall);
                const Vec3 pc = scalar(0.75) * fCentre + scalar(0.25) * cEst;
                subCentre = subCentre + pyr3Vol * pc;
                subVolume += pyr3Vol;
            };
            add(isoCentre, isoArea);
            for (std::size_t i = 0; i < cutCentres.size(); ++i) add(cutCentres[i], cutAreas[i]);
            for (label f : fullySub) add(geo.faceCentres[sz(f)], geo.faceAreas[sz(f)]);
            subCentre = subCentre / subVolume;
            subVolume /= scalar(3);
            vof = subVolume / geo.cellVolumes[sz(cell)];
        } else if (status == 1) {
            subCentre = Vec3{};
            subVolume = 0;
            vof = 0;
        } else {
            subCentre = geo.cellCentres[sz(cell)];
            subVolume = geo.cellVolumes[sz(cell)];
            vof = 1;
        }
    }

    void isoFaceCentreAndArea() {
        Vec3 fCentre{};
        label nEdgePoints = 0;
        for (const auto& e : edges) {
            fCentre = fCentre + e[0];
            fCentre = fCentre + e[1];
            nEdgePoints += 2;
        }
        if (nEdgePoints > 0) fCentre = fCentre / static_cast<scalar>(nEdgePoints);
        Vec3 sumN{}, sumAc{};
        scalar sumA = 0;
        for (const auto& e : edges) {
            const Vec3 c = e[0] + e[1] + fCentre;
            const Vec3 n = cross(e[1] - e[0], fCentre - e[0]);
            const scalar a = mag(n);
            // Edges may be oriented either way.
            sumN = sumN + sgn(dot(n, sumN)) * n;
            sumA += a;
            sumAc = sumAc + a * c;
        }
        if (sumA < kRootVSmall) {
            isoCentre = fCentre;
            isoArea = Vec3{};
        } else {
            isoCentre = sumAc / sumA / scalar(3);
            isoArea = scalar(0.5) * sumN;
        }
        // Point out of the submerged sub-cell (its centre is evaluated now,
        // with this isoface, and kept).
        if (!vofDone) subCellCentreAndVolume();
        if (dot(isoArea, isoCentre - subCentre) < 0) isoArea = scalar(-1) * isoArea;
    }

    // OpenFOAM v2412's cutCellIso/cutCellPLIC::calcSubCell.
    int calcSubCell2412(label c, scalar cutValue) {
        cell = c;
        isoValue = cutValue;
        cutFaceCentres2.clear();
        cutFaceAreas2.clear();
        edges2.clear();
        isoCentre = isoArea = subCentre = Vec3{};
        subVolume = vof = 0;
        vofDone = true;
        bool fullyBelow = true, fullyAbove = true;
        label nBelow = 0;
        const Vec3 base = geo.cellCentres[sz(c)] + plicN * cutValue;
        for (label i = cellFaceOffsets[sz(c)]; i < cellFaceOffsets[sz(c) + 1]; ++i) {
            const label f = cellFaces[sz(i)];
            const label n = mesh.faceSize(f);
            const label* v = mesh.face(f);
            st2.resize(sz(n));
            for (label k = 0; k < n; ++k) {
                scalar val;
                if (plic) {
                    val = dot(mesh.points[sz(v[k])] - base, plicN);
                    if (std::abs(val) < kSmall) val = 0;
                } else {
                    val = apAt(v[k]) - cutValue;
                    if (std::abs(val) < 10 * kSmall) val = 0;
                }
                st2[sz(k)] = val;
            }
            const int fs =
                fc2.cut(n, [&](label k) { return mesh.points[sz(v[k])]; }, st2, plic ? scalar(0) : 10 * kSmall);
            if (fs == 0) {
                cutFaceCentres2.push_back(fc2.centre);
                cutFaceAreas2.push_back(fc2.area);
                edges2.push_back(fc2.surface);
                fullyBelow = fullyAbove = false;
            } else if (fs == -1) {
                if (fc2.sub.empty()) {
                    cutFaceCentres2.push_back(geo.faceCentres[sz(f)]);
                    cutFaceAreas2.push_back(geo.faceAreas[sz(f)]);
                } else {
                    cutFaceCentres2.push_back(Vec3{});
                    cutFaceAreas2.push_back(Vec3{});
                }
                fullyAbove = false;
                ++nBelow;
            } else {
                fullyBelow = false;
            }
        }
        if (!fullyBelow && !fullyAbove) {
            status = 0;
            // calcGeomDataCutFace: the surface face from the edges, its area
            // turned into the sub-cell.
            const Vec3 subEst = sumOf(cutFaceCentres2) / static_cast<scalar>(cutFaceCentres2.size());
            Vec3 fCentre{};
            label nEdgePoints = 0;
            for (const auto& e : edges2)
                for (const Vec3& q : e) {
                    fCentre = fCentre + q;
                    ++nEdgePoints;
                }
            if (nEdgePoints > 0) fCentre = fCentre / static_cast<scalar>(nEdgePoints);
            Vec3 sumN{}, sumAc{};
            scalar sumA = 0;
            for (const auto& e : edges2) {
                for (std::size_t k = 0; k + 1 < e.size(); ++k) {
                    const Vec3& next = e[k + 1];
                    const Vec3 cc = e[k] + next + fCentre;
                    const Vec3 nv = cross(next - e[k], fCentre - e[k]);
                    const scalar a = mag(nv);
                    sumN = sumN + sgn(dot(nv, sumN)) * nv;
                    sumA += a;
                    sumAc = sumAc + a * cc;
                }
            }
            Vec3 fArea{}, fC{};
            if (sumA < kRootVSmall) {
                fC = fCentre;
            } else {
                fC = (scalar(1.0 / 3.0) * sumAc) / sumA;
                fArea = scalar(0.5) * sumN;
            }
            if (dot(fArea, fC - subEst) >= 0) fArea = scalar(-1) * fArea;
            if (mag(fArea) < kRootVSmall) {
                if (nBelow == 0) {
                    status = 1;
                    vof = 0;
                } else {
                    status = -1;
                    subCentre = geo.cellCentres[sz(c)];
                    subVolume = geo.cellVolumes[sz(c)];
                    vof = 1;
                }
                return status;
            }
            cutFaceCentres2.push_back(fC);
            cutFaceAreas2.push_back(fArea);
            // calcCellData.
            const Vec3 cEst = sumOf(cutFaceCentres2) / static_cast<scalar>(cutFaceCentres2.size());
            for (std::size_t k = 0; k < cutFaceCentres2.size(); ++k) {
                const scalar pyr3Vol = std::max(std::abs(dot(cutFaceAreas2[k], cutFaceCentres2[k] - cEst)), kVSmall);
                const Vec3 pc = scalar(0.75) * cutFaceCentres2[k] + scalar(0.25) * cEst;
                subCentre = subCentre + pyr3Vol * pc;
                subVolume += pyr3Vol;
            }
            subCentre = subCentre / subVolume;
            subVolume /= scalar(3);
            vof = subVolume / geo.cellVolumes[sz(c)];
            // The isoface: its area pointing out of the liquid.
            isoCentre = fC;
            isoArea = scalar(-1) * fArea;
        } else if (fullyAbove) {
            status = 1;
            vof = 0;
        } else {
            status = -1;
            subCentre = geo.cellCentres[sz(c)];
            subVolume = geo.cellVolumes[sz(c)];
            vof = 1;
        }
        return status;
    }

    int calcSubCell(label c, scalar iso) {
        if (v2412) return calcSubCell2412(c, iso);
        cell = c;
        isoValue = iso;
        cutCentres.clear();
        cutAreas.clear();
        edges.clear();
        fullySub.clear();
        isoCentre = isoArea = subCentre = Vec3{};
        subVolume = vof = 0;
        vofDone = false;
        status = -1;
        for (label i = cellFaceOffsets[sz(c)]; i < cellFaceOffsets[sz(c) + 1]; ++i) {
            const label f = cellFaces[sz(i)];
            const int st = cutMeshFace(f, iso);
            if (st == 0) {
                Vec3 ctr, area;
                polygonCentreAndArea(fc.points, ctr, area);
                cutCentres.push_back(ctr);
                cutAreas.push_back(area);
                edges.push_back({fc.surface[0], fc.surface[1]});
            } else if (st == -1) {
                fullySub.push_back(f);
            }
        }
        if (!cutCentres.empty()) {
            status = 0;
            isoFaceCentreAndArea();
            // Touched only at a point or along a line: empty or full.
            if (mag(isoArea) < 10 * kSmall) status = fullySub.empty() ? 1 : -1;
        } else {
            status = fullySub.empty() ? 1 : -1;
        }
        return status;
    }

    scalar volumeOfFluid() {
        if (!vofDone) subCellCentreAndVolume();
        return vof;
    }

    // Finds the isovalue that cuts cell c into the volume fraction alpha1.
    int vofCutCell(label c, scalar alpha1, scalar tol, label maxIter) {
        std::vector<scalar> fvert;
        for (label i = cellPointOffsets[sz(c)]; i < cellPointOffsets[sz(c) + 1]; ++i)
            fvert.push_back(apAt(cellPoints[sz(i)]));
        const std::vector<label> order = sortedOrder(fvert);
        scalar f1 = fvert[sz(order.front())];
        scalar f2 = fvert[sz(order.back())];
        if (v2412) {
            if (alpha1 < tol) return status = -1;
            if (1 - alpha1 < tol) return status = 1;
        }
        if (alpha1 < tol) return calcSubCell(c, f2);
        if (1 - alpha1 < tol) return calcSubCell(c, f1);

        // Bracket the isovalue between two point values.
        label L1 = 0, L2 = static_cast<label>(fvert.size()) - 1;
        scalar a1 = 1, a2 = 0;
        while (L2 - L1 > 1) {
            const label L3 = static_cast<label>(std::round(0.5 * static_cast<double>(L1 + L2)));
            const scalar f3 = fvert[sz(order[sz(L3)])];
            calcSubCell(c, f3);
            const scalar a3 = volumeOfFluid();
            if (a3 > alpha1) {
                L1 = L3;
                f1 = f3;
                a1 = a3;
            } else if (a3 < alpha1) {
                L2 = L3;
                f2 = f3;
                a2 = a3;
            } else {
                // An exact hit (OpenFOAM would not leave this loop).
                return calcSubCell(c, f3);
            }
        }
        if (std::abs(f1 - f2) < 10 * kSmall) return calcSubCell(c, f1);
        if (std::abs(a1 - a2) < tol) return calcSubCell(c, scalar(0.5) * (f1 + f2));

        // Cubic alpha(f) through four cuts on the normalised interval.
        scalar f3 = f1 + (f2 - f1) / scalar(3);
        calcSubCell(c, f3);
        scalar a3 = volumeOfFluid();
        const scalar f4 = f1 + (f2 - f1) * scalar(2) / scalar(3);
        calcSubCell(c, f4);
        const scalar a4 = volumeOfFluid();
        const scalar a[4] = {a1, a3, a4, a2};
        const scalar f[4] = {0, (f3 - f1) / (f2 - f1), (f4 - f1) / (f2 - f1), 1};
        scalar M[4][4];
        scalar C[4];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) M[i][j] = std::pow(f[i], static_cast<scalar>(3 - j));
            C[i] = a[i];
        }
        luSolve<4>(M, C);

        // Newton on the cubic.
        f3 = f[1];
        a3 = a[1];
        label nIter = 0;
        scalar res = std::abs(a3 - alpha1);
        while (res > tol && nIter < 10 * maxIter) {
            const scalar s = f3 * f3;
            f3 -= (C[0] * (s * f3) + C[1] * s + C[2] * f3 + C[3] - alpha1) / (3 * C[0] * s + 2 * C[1] * f3 + C[2]);
            const scalar s2 = f3 * f3;
            a3 = C[0] * (s2 * f3) + C[1] * s2 + C[2] * f3 + C[3];
            res = std::abs(a3 - alpha1);
            ++nIter;
        }
        f3 = f3 * (f2 - f1) + f1;
        calcSubCell(c, f3);
        const scalar VOF = volumeOfFluid();
        res = std::abs(VOF - alpha1);
        if (!(res > tol)) return status;

        // Secant iterations from the Newton estimate.
        scalar x2 = f3, g2 = VOF - alpha1;
        scalar x1 = std::max(scalar(1e-3) * (f2 - f1), 100 * kSmall);
        x1 = std::min(std::max(x1, f1), f2);
        calcSubCell(c, x1);
        scalar g1 = volumeOfFluid() - alpha1;
        nIter = 0;
        while (res > tol && nIter < maxIter && g1 != g2) {
            const scalar x0 = (x2 * g1 - x1 * g2) / (g1 - g2);
            calcSubCell(c, x0);
            const scalar g0 = volumeOfFluid() - alpha1;
            res = std::abs(g0);
            x2 = x1;
            g2 = g1;
            x1 = x0;
            g1 = g0;
            ++nIter;
        }
        return status;
    }

    // Fluid volume through face f over dt for an isoface at x0 with unit
    // normal n0 moving at Un0 along it.
    // v2412: cutFaceAdvect's tolerances (|Un0| > 1e-12, arrival times
    // within 10 SMALL of zero are zero, a face without direction changes is
    // swept as a whole) and a stationary isoface cuts the face with its
    // plane.
    scalar timeIntegratedFaceFlux(label f, const Vec3& x0, const Vec3& n0, scalar Un0, scalar f0, scalar dt, scalar phi,
                                  scalar magSf, bool v2412 = false) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        std::vector<Vec3> pts(sz(n));
        for (label i = 0; i < n; ++i) pts[sz(i)] = mesh.points[sz(v[i])];
        if (std::abs(Un0) > (v2412 ? scalar(1e-12) : 10 * kSmall)) {
            // Arrival times of the isoface at the face points.
            std::vector<scalar> pTimes(sz(n));
            for (label i = 0; i < n; ++i) {
                pTimes[sz(i)] = dot(pts[sz(i)] - x0, n0) / Un0;
                if (v2412 && std::abs(pTimes[sz(i)]) < 10 * kSmall) pTimes[sz(i)] = 0;
            }
            scalar dVf = 0;
            label nShifts = 0;
            for (label i = 0; i < n; ++i) {
                const scalar oldSign = sgn(pTimes[sz((i + 1) % n)] - pTimes[sz(i)]);
                const scalar newSign = sgn(pTimes[sz((i + 2) % n)] - pTimes[sz((i + 1) % n)]);
                if (newSign != oldSign) ++nShifts;
            }
            if (nShifts == 2 || (v2412 && nShifts == 0)) {
                dVf = phi / magSf * timeIntegratedArea(pts, pTimes, dt, magSf, Un0, v2412);
            } else if (nShifts > 2) {
                // A non-convex arrival pattern: triangles about the face
                // centre.
                std::vector<Vec3> tri(3);
                std::vector<scalar> triTimes(3);
                tri[0] = geo.faceCentres[sz(f)];
                triTimes[0] = dot(tri[0] - x0, n0) / Un0;
                for (label i = 0; i < n; ++i) {
                    tri[1] = pts[sz(i)];
                    triTimes[1] = pTimes[sz(i)];
                    tri[2] = pts[sz((i + 1) % n)];
                    triTimes[2] = pTimes[sz((i + 1) % n)];
                    const scalar magSfTri = mag(cross(scalar(0.5) * (tri[2] - tri[0]), tri[1] - tri[0]));
                    const scalar phiTri = phi * magSfTri / magSf;
                    dVf += phiTri / magSfTri * timeIntegratedArea(tri, triTimes, dt, magSfTri, Un0, v2412, v2412);
                }
            }
            return dVf;
        }
        // A still isoface: the submerged fraction of the face.
        if (v2412) {
            // cutFaceAdvect::calcSubFace(face, -n0, x0).
            std::vector<scalar> stv(sz(n));
            for (label i = 0; i < n; ++i) {
                scalar val = dot(pts[sz(i)] - x0, scalar(-1) * n0);
                if (std::abs(val) < 10 * kSmall) val = 0;
                stv[sz(i)] = val;
            }
            FaceCut2412 pc;
            const int fs = pc.cut(n, [&](label i) { return pts[sz(i)]; }, stv, 10 * kSmall);
            const Vec3 a = fs == -1 && pc.sub.empty() ? geo.faceAreas[sz(f)] : pc.area;
            return phi * dt * mag(a / magSf);
        }
        cutMeshFace(f, f0);
        const scalar alphaf = mag(fc.subArea() / magSf);
        return phi * dt * alphaf;
    }
};

// ============================================================== IsoAdvection

IsoAdvection::IsoAdvection(const PolyMesh& mesh, const Controls& controls)
    : mesh_(mesh), controls_(controls), geo_(computeGeometry(mesh)) {
    const label nFaces = mesh.nFaces(), nCells = mesh.nCells, nPoints = mesh.nPoints();
    nInternal_ = mesh.nInternalFaces();
    magSf_.resize(sz(nFaces));
    for (label f = 0; f < nFaces; ++f) magSf_[sz(f)] = mag(geo_.faceAreas[sz(f)]);
    faceEmpty_.assign(sz(nFaces - nInternal_), 0);
    faceCoupled_.assign(sz(nFaces - nInternal_), 0);
    for (const Patch& p : mesh.patches) {
        if (!functionObjects::isCoupledPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) faceCoupled_[sz(f - nInternal_)] = 1;
    }
    for (const Patch& p : mesh.patches) {
        if (p.type != "empty" && p.size > 0) continue;
        for (label f = p.start; f < p.start + p.size; ++f) faceEmpty_[sz(f - nInternal_)] = 1;
    }
    cyclicNbr_.assign(sz(nFaces - nInternal_), -1);
    for (const Patch& p : mesh.patches) {
        if (p.type != "cyclic") continue;
        for (const Patch& q : mesh.patches) {
            if (q.name != p.coupling.neighbourPatch) continue;
            for (label i = 0; i < p.size && i < q.size; ++i) cyclicNbr_[sz(p.start + i - nInternal_)] = q.start + i;
        }
    }
    rdfMirror_.assign(sz(nFaces - nInternal_), 0);
    for (const Patch& p : mesh.patches) {
        if (p.type != "symmetry" && p.type != "symmetryPlane" && p.type != "wedge") continue;
        for (label f = p.start; f < p.start + p.size; ++f) rdfMirror_[sz(f - nInternal_)] = 1;
    }

    // Cell faces: owned faces in order, then neighbour faces in order.
    cellFaceOffsets_.assign(sz(nCells) + 1, 0);
    for (label f = 0; f < nFaces; ++f) ++cellFaceOffsets_[sz(mesh.owner[sz(f)]) + 1];
    for (label f = 0; f < nInternal_; ++f) ++cellFaceOffsets_[sz(mesh.neighbour[sz(f)]) + 1];
    for (label c = 0; c < nCells; ++c) cellFaceOffsets_[sz(c) + 1] += cellFaceOffsets_[sz(c)];
    cellFaces_.resize(sz(cellFaceOffsets_.back()));
    {
        std::vector<label> fill(cellFaceOffsets_.begin(), cellFaceOffsets_.end() - 1);
        for (label f = 0; f < nFaces; ++f) cellFaces_[sz(fill[sz(mesh.owner[sz(f)])]++)] = f;
        for (label f = 0; f < nInternal_; ++f) cellFaces_[sz(fill[sz(mesh.neighbour[sz(f)])]++)] = f;
    }
    // Cell points (ascending) and the cells sharing an internal face.
    cellPointOffsets_.assign(sz(nCells) + 1, 0);
    {
        std::vector<label> mark(sz(nPoints), -1), pts;
        for (label c = 0; c < nCells; ++c) {
            pts.clear();
            for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
                const label f = cellFaces_[sz(i)];
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    if (mark[sz(v[k])] == c) continue;
                    mark[sz(v[k])] = c;
                    pts.push_back(v[k]);
                }
            }
            std::sort(pts.begin(), pts.end());
            cellPoints_.insert(cellPoints_.end(), pts.begin(), pts.end());
            cellPointOffsets_[sz(c) + 1] = static_cast<label>(cellPoints_.size());
        }
    }
    cellCellOffsets_.assign(sz(nCells) + 1, 0);
    for (label f = 0; f < nInternal_; ++f) {
        ++cellCellOffsets_[sz(mesh.owner[sz(f)]) + 1];
        ++cellCellOffsets_[sz(mesh.neighbour[sz(f)]) + 1];
    }
    for (label c = 0; c < nCells; ++c) cellCellOffsets_[sz(c) + 1] += cellCellOffsets_[sz(c)];
    cellCells_.resize(sz(cellCellOffsets_.back()));
    {
        std::vector<label> fill(cellCellOffsets_.begin(), cellCellOffsets_.end() - 1);
        for (label f = 0; f < nInternal_; ++f) {
            const label o = mesh.owner[sz(f)], n = mesh.neighbour[sz(f)];
            cellCells_[sz(fill[sz(o)]++)] = n;
            cellCells_[sz(fill[sz(n)]++)] = o;
        }
    }

    interp_ = std::make_unique<functionObjects::CellPointInterpolation>(mesh);
    cutter_ = std::make_unique<Cutter>(mesh_, geo_, cellFaceOffsets_, cellFaces_, cellPointOffsets_, cellPoints_);
    cutter_->v2412 = controls_.v2412;
    cutter_->plic = controls_.plicGradAlpha || controls_.plicRDF;
}

IsoAdvection::~IsoAdvection() = default;

void IsoAdvection::setProcessorPatches(std::vector<parallel::ProcessorPatch> patches) {
    procPatches_ = std::move(patches);
    stencilOffsets_.clear();  // rebuilt with the processors' stencil entries
    const label nb = mesh_.nFaces() - nInternal_;
    procFace_.assign(sz(nb), 0);
    procMark_.assign(sz(nb), 0);
    for (const auto& p : procPatches_)
        for (label k = 0; k < p.size; ++k) procFace_[sz(p.start + k - nInternal_)] = 1;
    // Point values add the copies across processor and processorCyclic
    // patches (collective).
    if (parallel::nRanks() > 1)
        interp_ = std::make_unique<functionObjects::CellPointInterpolation>(mesh_, procPatches_);
}

void IsoAdvection::syncProcPatches(std::vector<scalar>& dVf, std::vector<label>* received) const {
    if (parallel::nRanks() <= 1) return;
    label n = 0;
    for (const auto& p : procPatches_) n = std::max(n, p.ghostStart + p.size);
    std::vector<Vec3> send(sz(n));
    for (const auto& p : procPatches_) {
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const bool m = procMark_[sz(f - nInternal_)] != 0;
            send[sz(p.ghostStart + k)] = Vec3{m ? scalar(1) : scalar(0), m ? dVf[sz(f)] : scalar(0), 0};
        }
    }
    const std::vector<Vec3> recv = parallel::exchangeFaceVectors(procPatches_, send);
    for (const auto& p : procPatches_) {
        for (label k = 0; k < p.size; ++k) {
            const Vec3& r = recv[sz(p.ghostStart + k)];
            if (r.x != 0) {
                dVf[sz(p.start + k)] = -r.y;
                if (received) received->push_back(p.start + k);
            }
        }
    }
    std::fill(procMark_.begin(), procMark_.end(), 0);
}

std::vector<label> IsoAdvection::syncProcPatchesFaces(std::vector<scalar>& dVf) const {
    std::vector<label> synced;
    if (parallel::nRanks() <= 1) return synced;
    label n = 0;
    for (const auto& p : procPatches_) n = std::max(n, p.ghostStart + p.size);
    std::vector<Vec3> send(sz(n));
    for (const auto& p : procPatches_) {
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const bool m = procMark_[sz(f - nInternal_)] != 0;
            send[sz(p.ghostStart + k)] = Vec3{m ? scalar(1) : scalar(0), m ? dVf[sz(f)] : scalar(0), 0};
        }
    }
    const std::vector<Vec3> recv = parallel::exchangeFaceVectors(procPatches_, send);
    for (const auto& p : procPatches_) {
        for (label k = 0; k < p.size; ++k) {
            const Vec3& r = recv[sz(p.ghostStart + k)];
            if (r.x == 0) continue;
            dVf[sz(p.start + k)] = -r.y;
            synced.push_back(p.start + k);
        }
    }
    std::fill(procMark_.begin(), procMark_.end(), 0);
    return synced;
}

void IsoAdvection::orProcFaces(std::vector<char>& faceFlags) const {
    if (parallel::nRanks() <= 1) return;
    label n = 0;
    for (const auto& p : procPatches_) n = std::max(n, p.ghostStart + p.size);
    std::vector<Vec3> send(sz(n));
    for (const auto& p : procPatches_)
        for (label k = 0; k < p.size; ++k)
            send[sz(p.ghostStart + k)] = Vec3{faceFlags[sz(p.start + k)] ? scalar(1) : scalar(0), 0, 0};
    const std::vector<Vec3> recv = parallel::exchangeFaceVectors(procPatches_, send);
    for (const auto& p : procPatches_)
        for (label k = 0; k < p.size; ++k)
            if (recv[sz(p.ghostStart + k)].x != 0) faceFlags[sz(p.start + k)] = 1;
}

void IsoAdvection::meshMoved() {
    dev_.reset();
    geo_ = computeGeometry(mesh_);
    for (label f = 0; f < mesh_.nFaces(); ++f) magSf_[sz(f)] = mag(geo_.faceAreas[sz(f)]);
    // Same topology: the interpolation keeps its sources and renews its
    // weights (AMI sides are rebuilt).
    if (interp_ && !interp_->amiPoints()) {
        interp_->meshMoved(geo_);
    } else {
        interp_ = parallel::nRanks() > 1 && !procPatches_.empty()
                      ? std::make_unique<functionObjects::CellPointInterpolation>(mesh_, procPatches_)
                      : std::make_unique<functionObjects::CellPointInterpolation>(mesh_);
    }
    cutter_ = std::make_unique<Cutter>(mesh_, geo_, cellFaceOffsets_, cellFaces_, cellPointOffsets_, cellPoints_);
    cutter_->v2412 = controls_.v2412;
    cutter_->plic = controls_.plicGradAlpha || controls_.plicRDF;
}

std::vector<scalar> IsoAdvection::isoFaceAreaDensity(const std::vector<scalar>& alpha,
                                                     const std::vector<scalar>& alphaB, scalar iso,
                                                     std::vector<char>* cut) {
    cutter_->ap = interp_->pointValues(alpha, alphaB);
    std::vector<scalar> out(sz(mesh_.nCells), scalar(0));
    if (cut) cut->assign(sz(mesh_.nCells), 0);
    for (label c = 0; c < mesh_.nCells; ++c)
        if (cutter_->calcSubCell(c, iso) == 0) {
            out[sz(c)] = mag(cutter_->isoArea) / geo_.cellVolumes[sz(c)];
            if (cut) (*cut)[sz(c)] = 1;
        }
    return out;
}

std::vector<scalar> IsoAdvection::surfaceIntegrate(const std::vector<scalar>& s) const {
    const label nCells = mesh_.nCells, nFaces = mesh_.nFaces();
    std::vector<scalar> out(sz(nCells), 0);
    for (label f = 0; f < nInternal_; ++f) {
        out[sz(mesh_.owner[sz(f)])] += s[sz(f)];
        out[sz(mesh_.neighbour[sz(f)])] -= s[sz(f)];
    }
    for (label f = nInternal_; f < nFaces; ++f) {
        if (emptyFace(f)) continue;
        out[sz(mesh_.owner[sz(f)])] += s[sz(f)];
    }
    const std::vector<scalar>& V = vsc_ && !vsc_->empty() ? *vsc_ : geo_.cellVolumes;
    for (label c = 0; c < nCells; ++c) out[sz(c)] /= V[sz(c)];
    return out;
}

scalar IsoAdvection::netFlux(const std::vector<scalar>& dVf, label cell) const {
    scalar dV = 0;
    for (label i = cellFaceOffsets_[sz(cell)]; i < cellFaceOffsets_[sz(cell) + 1]; ++i) {
        const label f = cellFaces_[sz(i)];
        const scalar v = emptyFace(f) ? scalar(0) : dVf[sz(f)];
        if (mesh_.owner[sz(f)] == cell) {
            dV += v;
        } else {
            dV -= v;
        }
    }
    return dV;
}

// The cut of surface cell c by the reconstruction (plicRDF: its plane;
// gradAlpha: a plane normal to the least-squares gradient; else the
// isosurface of the point values), left in the cutter; false when the cell
// has no interface.
bool IsoAdvection::cutSurfaceCell(label c, const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB) {
    Cutter& cut = *cutter_;
    constexpr label maxIter = 100;
    if (controls_.plicRDF) {
        // The planes of the reconstruction (the cut is not redone).
        if (mag(rdfNormal_[sz(c)]) == 0) return false;
        cut.isoArea = scalar(-1) * rdfNormal_[sz(c)];
        cut.isoCentre = rdfCentre_[sz(c)];
        cut.isoValue = 0;
    } else if (controls_.plicGradAlpha) {
        // A plane normal to the least-squares gradient: the point
        // values are the distances (x_point - C) . n.
        Vec3 n = lsGradient(c, alpha, alphaB);
        const scalar mn = mag(n);
        if (mn == 0) return false;
        n = n / mn;
        cut.plicN = n;
        const Vec3 C = geo_.cellCentres[sz(c)];
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
            const label pt = cellPoints_[sz(k)];
            cut.ap[sz(pt)] = dot(mesh_.points[sz(pt)] - C, n);
        }
    } else if (controls_.gradAlphaNormal) {
        // Signed distances from the plane through the cell centre
        // normal to the smoothed gradient (the other cells' points keep
        // their last values, as OpenFOAM's ap_).
        const Vec3 C = geo_.cellCentres[sz(c)], n = cellN_[sz(c)];
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
            const label pt = cellPoints_[sz(k)];
            cut.ap[sz(pt)] = dot(mesh_.points[sz(pt)] - C, n);
        }
    }
    if (!controls_.plicRDF && cut.vofCutCell(c, alpha[sz(c)], controls_.isoFaceTol, maxIter) != 0) return false;
    return true;
}

void IsoAdvection::reconstructV2412(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                    const std::vector<Vec3>& U, scalar dt) {
    if (!controls_.v2412) return;
    if (controls_.plicGradAlpha || controls_.plicRDF) {
        cutter_->ap.resize(mesh_.points.size(), scalar(0));
        if (stencilOffsets_.empty()) buildStencil();
        if (controls_.plicRDF)
            reconstructPlicRdf(alpha, alphaB, U, dt);
        else
            fetchRemoteValues(alpha, alphaB);
    } else {
        cutter_->ap = interp_->pointValues(alpha, alphaB);
    }
    interfaceNormal_.assign(sz(mesh_.nCells), Vec3{});
    interfaceCentre_.assign(sz(mesh_.nCells), Vec3{});
    const scalar tol = controls_.surfCellTol;
    for (label c = 0; c < mesh_.nCells; ++c) {
        if (!(tol < alpha[sz(c)] && alpha[sz(c)] < 1 - tol)) continue;
        if (!cutSurfaceCell(c, alpha, alphaB)) continue;
        interfaceNormal_[sz(c)] = scalar(-1) * cutter_->isoArea;
        interfaceCentre_[sz(c)] = cutter_->isoCentre;
    }
}

label IsoAdvection::timeIntegratedFlux(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                       const std::vector<Vec3>& U, const std::vector<Vec3>& UB,
                                       const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                       std::vector<char>& checkBounding, std::vector<label>* surfCells) {
    Cutter& cut = *cutter_;
    const bool v2412 = controls_.v2412;
    const std::vector<Vec3> Up = interp_->pointValues(U, UB);
    const scalar tol = controls_.surfCellTol;
    label nSurfaceCells = 0;
    std::vector<BoundaryFace> bsFaces;
    if (v2412) {
        // reconstructionSchemes' normal_ and centre_: the isoface of each
        // cut surface cell, zero elsewhere. v2412 orients the written area
        // into the liquid sub-cell, the opposite of the advection normal.
        interfaceNormal_.assign(sz(mesh_.nCells), Vec3{});
        interfaceCentre_.assign(sz(mesh_.nCells), Vec3{});
    }
    for (label c = 0; c < mesh_.nCells; ++c) {
        if (!(tol < alpha[sz(c)] && alpha[sz(c)] < 1 - tol)) continue;
        if (!v2412) {
            ++nSurfaceCells;
            checkBounding[sz(c)] = 1;
        }
        if (!cutSurfaceCell(c, alpha, alphaB)) continue;
        if (v2412) {
            ++nSurfaceCells;
            surfCells->push_back(c);
            interfaceNormal_[sz(c)] = scalar(-1) * cut.isoArea;
            interfaceCentre_[sz(c)] = cut.isoCentre;
        }
        cutCellFaceFluxes(cut, c, U, Up, phi, dt, dVf, &checkBounding, bsFaces, nullptr);
    }
    boundaryFaceFluxes(bsFaces, phi, dt, dVf, nullptr);
    syncProcPatches(dVf);
    return nSurfaceCells;
}

void IsoAdvection::cutCellFaceFluxes(Cutter& cut, label c, const std::vector<Vec3>& U, const std::vector<Vec3>& Up,
                                     const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                     std::vector<char>* checkBounding, std::vector<BoundaryFace>& bsFaces,
                                     std::vector<label>* cutFaces) const {
    const bool v2412 = controls_.v2412;
    const scalar f0 = cut.isoValue;
    const Vec3 x0 = cut.isoCentre;
    Vec3 n0 = cut.isoArea;
    n0 = n0 / mag(n0);
    // Isoface speed: the velocity interpolated to its centre, along n0.
    const auto w = interp_->weights(x0, c);
    scalar Un0 = dot(functionObjects::CellPointInterpolation::interpolate(w, U, Up), n0);
    if (!porosity_.empty()) Un0 /= porosity_[sz(c)];  // v2412 porosity
    for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
        const label f = cellFaces_[sz(i)];
        if (f < nInternal_) {
            const bool own = mesh_.owner[sz(f)] == c;
            const scalar ph = phi[sz(f)];
            const bool downwind = v2412 ? (own ? ph >= 0 : ph < 0) : (own ? ph > 10 * kSmall : ph < -10 * kSmall);
            const label other = own ? mesh_.neighbour[sz(f)] : mesh_.owner[sz(f)];
            if (downwind) {
                dVf[sz(f)] = cut.timeIntegratedFaceFlux(f, x0, n0, Un0, f0, dt, ph, magSf_[sz(f)], v2412);
                if (cutFaces) cutFaces->push_back(f);
            }
            if (!v2412 && checkBounding) {
                // Neighbours and their neighbours may need bounding too.
                (*checkBounding)[sz(other)] = 1;
                for (label k = cellCellOffsets_[sz(other)]; k < cellCellOffsets_[sz(other) + 1]; ++k)
                    (*checkBounding)[sz(cellCells_[sz(k)])] = 1;
            }
        } else {
            bsFaces.push_back({f, x0, n0, Un0, f0});
        }
    }
}

std::vector<label> IsoAdvection::cutCells(const std::vector<label>& cells, const std::vector<scalar>& alpha,
                                          const std::vector<Vec3>& U, const std::vector<Vec3>& Up,
                                          const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                          std::vector<label>& cutFaces) {
    // timeIntegratedFlux's loop with the default normals, over the
    // surface cells only, in chunks on several threads: each cell writes
    // its own downwind faces (one upwind cell per face) and its own
    // interface entries; the lists are joined in cell order.
    constexpr label maxIter = 100;
    const label n = static_cast<label>(cells.size());
    const label nt = std::max<label>(1, std::min<label>(hostThreads(), n / 256));
    struct Part {
        std::vector<BoundaryFace> bsFaces;
        std::vector<label> done, faces;
    };
    std::vector<Part> parts(sz(nt));
    hostParallelFor(
        nt,
        [&](label t) {
            Cutter own(mesh_, geo_, cellFaceOffsets_, cellFaces_, cellPointOffsets_, cellPoints_);
            Cutter& cut = t == 0 ? *cutter_ : own;
            if (t != 0) {
                own.v2412 = cutter_->v2412;
                own.plic = cutter_->plic;
                own.apShared = &cutter_->ap;
            }
            Part& part = parts[sz(t)];
            const label b = static_cast<label>(static_cast<long long>(n) * t / nt);
            const label e = static_cast<label>(static_cast<long long>(n) * (t + 1) / nt);
            for (label i = b; i < e; ++i) {
                const label c = cells[sz(i)];
                if (cut.vofCutCell(c, alpha[sz(c)], controls_.isoFaceTol, maxIter) != 0) continue;
                part.done.push_back(c);
                if (controls_.v2412) {
                    interfaceNormal_[sz(c)] = scalar(-1) * cut.isoArea;
                    interfaceCentre_[sz(c)] = cut.isoCentre;
                }
                cutCellFaceFluxes(cut, c, U, Up, phi, dt, dVf, nullptr, part.bsFaces, &part.faces);
            }
        },
        1);
    std::vector<BoundaryFace> bsFaces;
    std::vector<label> done;
    for (const Part& part : parts) {
        bsFaces.insert(bsFaces.end(), part.bsFaces.begin(), part.bsFaces.end());
        done.insert(done.end(), part.done.begin(), part.done.end());
        cutFaces.insert(cutFaces.end(), part.faces.begin(), part.faces.end());
    }
    boundaryFaceFluxes(bsFaces, phi, dt, dVf, &cutFaces);
    return done;
}

namespace {
void sortUnique(std::vector<label>& v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}
}  // namespace

std::vector<label> IsoAdvection::boundingCellsV1912(const std::vector<label>& surfCells) const {
    // The cut cells' face neighbours (internal faces) and their
    // neighbours (timeIntegratedFlux's checkBounding without the surface
    // cells themselves).
    std::vector<label> out;
    for (label c : surfCells) {
        for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
            const label f = cellFaces_[sz(i)];
            if (f >= nInternal_) continue;
            const label other = mesh_.owner[sz(f)] == c ? mesh_.neighbour[sz(f)] : mesh_.owner[sz(f)];
            out.push_back(other);
            for (label k = cellCellOffsets_[sz(other)]; k < cellCellOffsets_[sz(other) + 1]; ++k)
                out.push_back(cellCells_[sz(k)]);
        }
    }
    sortUnique(out);
    return out;
}

std::vector<label> IsoAdvection::boundingCellsV2412(const std::vector<label>& surfCells) const {
    std::vector<label> out = faceCellsOf(facesOf(surfCells));
    out.insert(out.end(), surfCells.begin(), surfCells.end());
    sortUnique(out);
    return out;
}

void IsoAdvection::setCutPointValues(const std::vector<label>& points, const std::vector<scalar>& values) {
    cutter_->ap.resize(mesh_.points.size(), scalar(0));
    for (std::size_t i = 0; i < points.size(); ++i) cutter_->ap[sz(points[i])] = values[i];
}

std::vector<label> IsoAdvection::facesOf(const std::vector<label>& cells) const {
    std::vector<label> out;
    for (label c : cells)
        for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) out.push_back(cellFaces_[sz(i)]);
    sortUnique(out);
    return out;
}

std::vector<label> IsoAdvection::faceCellsOf(const std::vector<label>& faces) const {
    std::vector<label> out;
    for (label f : faces) {
        out.push_back(mesh_.owner[sz(f)]);
        if (f < nInternal_) out.push_back(mesh_.neighbour[sz(f)]);
    }
    sortUnique(out);
    return out;
}

void IsoAdvection::boundaryFaceFluxes(const std::vector<BoundaryFace>& bsFaces, const std::vector<scalar>& phi,
                                      scalar dt, std::vector<scalar>& dVf, std::vector<label>* cutFaces) const {
    const bool v2412 = controls_.v2412;
    for (const BoundaryFace& b : bsFaces) {
        if (emptyFace(b.f)) continue;
        const scalar ph = phi[sz(b.f)];
        if (v2412 ? ph >= 0 : ph > 10 * kSmall) {
            dVf[sz(b.f)] =
                cutter_->timeIntegratedFaceFlux(b.f, b.x0, b.n0, b.Un0, b.f0, dt, ph, magSf_[sz(b.f)], v2412);
            if (cutFaces) cutFaces->push_back(b.f);
            // v2412: the upwind cyclic face's flux leaves through the
            // neighbour patch's face too (v1912 does not pass it on).
            if (v2412) {
                const label nb = cyclicNbr_[sz(b.f - nInternal_)];
                if (nb >= 0) {
                    dVf[sz(nb)] = -dVf[sz(b.f)];
                    if (cutFaces) cutFaces->push_back(nb);
                }
            }
            markProc(b.f);
        }
    }
}

void IsoAdvection::boundFromAbove(const std::vector<scalar>& a, const std::vector<scalar>& phi, scalar dt,
                                  std::vector<scalar>& dVf, const std::vector<char>& checkBounding,
                                  std::vector<label>& correctedFaces) const {
    std::vector<label> cells;
    for (label c = 0; c < mesh_.nCells; ++c)
        if (checkBounding[sz(c)]) cells.push_back(c);
    boundFromAboveCells(a, phi, dt, dVf, cells, correctedFaces);
}

void IsoAdvection::boundFromAboveCells(const std::vector<scalar>& a, const std::vector<scalar>& phi, scalar dt,
                                       std::vector<scalar>& dVf, const std::vector<label>& cells,
                                       std::vector<label>& correctedFaces) const {
    correctedFaces.clear();
    const scalar aTol = 10 * kSmall;
    std::vector<label> faces;
    std::vector<scalar> dVfmax, phis;
    for (label c : cells) {
        const scalar Vi = geo_.cellVolumes[sz(c)];
        scalar alphaOvershoot = (a[sz(c)] - netFlux(dVf, c) / Vi) - scalar(1.0);
        scalar fluidToPassOn = alphaOvershoot * Vi;
        label nFacesToPass = 1;
        bool firstLoop = true;
        // Pass the surplus on through downwind faces that can take more.
        while (alphaOvershoot > aTol && nFacesToPass > 0) {
            faces.clear();
            dVfmax.clear();
            phis.clear();
            scalar dVftot = 0;
            nFacesToPass = 0;
            for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
                const label f = cellFaces_[sz(i)];
                const scalar ph = emptyFace(f) ? scalar(0) : phi[sz(f)];
                const bool downwind = mesh_.owner[sz(f)] == c ? ph > 10 * kSmall : ph < -10 * kSmall;
                if (!downwind) continue;
                const scalar dVff = emptyFace(f) ? scalar(0) : dVf[sz(f)];
                const scalar maxExtra = std::abs(ph * dt - dVff);
                if (maxExtra / Vi > aTol) {
                    faces.push_back(f);
                    phis.push_back(ph);
                    dVfmax.push_back(maxExtra);
                    dVftot += std::abs(ph * dt);
                }
            }
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const label f = faces[k];
                scalar pass = fluidToPassOn * std::abs(phis[k] * dt) / dVftot;
                nFacesToPass += static_cast<label>(pos0(dVfmax[k] - pass));
                pass = std::min(pass, dVfmax[k]);
                if (!emptyFace(f)) dVf[sz(f)] += sgn(phis[k]) * pass;
                if (firstLoop) {
                    markProc(f);
                    correctedFaces.push_back(f);
                }
            }
            firstLoop = false;
            alphaOvershoot = (a[sz(c)] - netFlux(dVf, c) / Vi) - scalar(1.0);
            fluidToPassOn = alphaOvershoot * Vi;
        }
    }
}

void IsoAdvection::limitFluxes(const std::vector<scalar>& alpha, const std::vector<scalar>& phi, scalar dt,
                               std::vector<scalar>& dVf, const std::vector<char>& checkBounding, Stats& stats) const {
    const std::vector<scalar> div = surfaceIntegrate(dVf);
    scalar mx = -std::numeric_limits<scalar>::max(), mn = std::numeric_limits<scalar>::max();
    for (label c = 0; c < mesh_.nCells; ++c) {
        const scalar an = alpha[sz(c)] - div[sz(c)];
        mx = std::max(mx, an);
        mn = std::min(mn, an);
    }
    if (parallel::nRanks() > 1) {
        mx = parallel::max(mx);
        mn = parallel::min(mn);
    }
    const scalar maxAlphaMinus1 = mx - 1;
    const scalar minAlpha = mn;
    stats.minBefore = minAlpha;
    stats.maxBefore = maxAlphaMinus1;
    const scalar aTol = scalar(1.0e-12);
    std::vector<label> corrected;
    for (label n = 0; n < controls_.nAlphaBounds; ++n) {
        if (maxAlphaMinus1 > aTol) {
            std::vector<scalar> corr = dVf;
            boundFromAbove(alpha, phi, dt, corr, checkBounding, corrected);
            for (label f : corrected)
                if (!emptyFace(f)) dVf[sz(f)] = corr[sz(f)];
            syncProcPatches(dVf);
        }
        if (minAlpha < -aTol) {
            std::vector<scalar> alpha2(alpha.size());
            for (std::size_t c = 0; c < alpha.size(); ++c) alpha2[c] = scalar(1.0) - alpha[c];
            std::vector<scalar> corr(dVf.size());
            for (std::size_t f = 0; f < dVf.size(); ++f) corr[f] = phi[f] * dt - dVf[f];
            boundFromAbove(alpha2, phi, dt, corr, checkBounding, corrected);
            for (label f : corrected)
                if (!emptyFace(f)) dVf[sz(f)] = phi[sz(f)] * dt - corr[sz(f)];
            syncProcPatches(dVf);
        }
    }
}

void IsoAdvection::setGradAlpha(const std::vector<Vec3>& cellGrad, const std::vector<Vec3>& boundaryGrad) {
    const label nCells = mesh_.nCells;
    std::vector<Vec3> cellN(sz(nCells));
    for (label c = 0; c < nCells; ++c) cellN[sz(c)] = cellGrad[sz(c)] / (mag(cellGrad[sz(c)]) + kSmall);
    std::vector<Vec3> vertexN = interp_->pointValues(cellN, boundaryGrad);
    for (Vec3& v : vertexN) v = v / (mag(v) + kSmall);
    for (label c = 0; c < nCells; ++c) {
        const Vec3 C = geo_.cellCentres[sz(c)];
        Vec3 sum{0, 0, 0};
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
            const label pt = cellPoints_[sz(k)];
            const scalar w = scalar(1.0) / mag(mesh_.points[sz(pt)] - C);
            sum = sum + w * vertexN[sz(pt)];
        }
        cellN[sz(c)] = sum / (mag(sum) + kSmall);
    }
    cellN_ = std::move(cellN);
}

void IsoAdvection::upwindVolumes(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                 const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf) const {
    const label nFaces = mesh_.nFaces();
    // Upwind volumes phi alpha_upwind dt (interpolated as OpenFOAM's
    // upwind weights: w (aP - aN) + aN).
    dVf.assign(sz(nFaces), 0);
    for (label f = 0; f < nInternal_; ++f) {
        const scalar ph = phi[sz(f)];
        const scalar aP = alpha[sz(mesh_.owner[sz(f)])], aN = alpha[sz(mesh_.neighbour[sz(f)])];
        const scalar w = pos0(ph);
        dVf[sz(f)] = ph * (w * (aP - aN) + aN) * dt;
    }
    for (label f = nInternal_; f < nFaces; ++f) {
        if (emptyFace(f)) continue;
        const scalar ph = phi[sz(f)];
        if (faceCoupled_[sz(f - nInternal_)]) {
            // Coupled patch: lambda patchInternal + (1 - lambda)
            // patchNeighbour, the neighbour cell value given in alphaB.
            const scalar w = pos0(ph);
            dVf[sz(f)] = ph * (w * alpha[sz(mesh_.owner[sz(f)])] + (1 - w) * alphaB[sz(f - nInternal_)]) * dt;
        } else {
            dVf[sz(f)] = ph * alphaB[sz(f - nInternal_)] * dt;
        }
    }
}

IsoAdvection::Stats IsoAdvection::advect(std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                         const std::vector<Vec3>& U, const std::vector<Vec3>& UB,
                                         const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                         const std::vector<scalar>* Vsc0, const std::vector<scalar>* Vsc) {
    const label nCells = mesh_.nCells;
    Stats stats;
    upwindVolumes(alpha, alphaB, phi, dt, dVf);

    // The isosurface fluxes of the interface cells.
    if (controls_.gradAlphaNormal) {
        if (cellN_.size() != sz(nCells))
            throw std::logic_error("IsoAdvection: gradAlphaNormal needs setGradAlpha() before advect()");
        cutter_->ap.resize(mesh_.points.size(), scalar(0));
    } else {
        cutter_->ap = interp_->pointValues(alpha, alphaB);
    }
    std::vector<char> checkBounding(sz(nCells), 0);
    stats.nSurfaceCells = timeIntegratedFlux(alpha, alphaB, U, UB, phi, dt, dVf, checkBounding);
    if (Vsc0 && Vsc) {
        for (label c = 0; c < nCells; ++c) alpha[sz(c)] *= (*Vsc0)[sz(c)] / (*Vsc)[sz(c)];
        vsc_ = Vsc;
    }

    limitFluxes(alpha, phi, dt, dVf, checkBounding, stats);

    const std::vector<scalar> div = surfaceIntegrate(dVf);
    vsc_ = nullptr;
    for (label c = 0; c < nCells; ++c) alpha[sz(c)] = alpha[sz(c)] - div[sz(c)];
    scalar mx = -std::numeric_limits<scalar>::max(), mn = std::numeric_limits<scalar>::max();
    for (label c = 0; c < nCells; ++c) {
        mx = std::max(mx, alpha[sz(c)]);
        mn = std::min(mn, alpha[sz(c)]);
    }
    if (parallel::nRanks() > 1) {
        mx = parallel::max(mx);
        mn = parallel::min(mn);
        stats.nSurfaceCells = static_cast<label>(parallel::sum(static_cast<long long>(stats.nSurfaceCells)));
    }
    stats.minAfter = mn;
    stats.maxAfter = mx - 1;

    // Non-conservative bounding: snapping and clipping.
    const scalar snap = controls_.snapTol;
    if (snap > 0) {
        for (label c = 0; c < nCells; ++c) {
            const scalar a = alpha[sz(c)];
            alpha[sz(c)] = a * pos0(a - snap) * neg0(a - (scalar(1.0) - snap)) + pos0(a - (scalar(1.0) - snap));
        }
    }
    if (controls_.clip) {
        for (label c = 0; c < nCells; ++c) alpha[sz(c)] = std::min(scalar(1), std::max(scalar(0), alpha[sz(c)]));
    }
    return stats;
}

// ============================================================== v2412

void IsoAdvection::buildStencil() {
    // zoneCPCStencil: the cell, the cells sharing a point with it and, at
    // points on the (non-empty, non-coupled) boundary, the boundary faces
    // using the point. OpenFOAM orders all but the first entry by hashing;
    // here they are ascending (round-off only in the fit's sums).
    const label nCells = mesh_.nCells, nPoints = mesh_.nPoints(), nFaces = mesh_.nFaces();
    std::vector<std::vector<label>> pointCells(sz(nPoints));
    for (label c = 0; c < nCells; ++c)
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k)
            pointCells[sz(cellPoints_[sz(k)])].push_back(c);
    std::vector<std::vector<label>> pointBFaces(sz(nPoints));
    for (label f = nInternal_; f < nFaces; ++f) {
        if (faceEmpty_[sz(f - nInternal_)] || faceCoupled_[sz(f - nInternal_)]) continue;
        const label* v = mesh_.face(f);
        for (label i = 0; i < mesh_.faceSize(f); ++i) pointBFaces[sz(v[i])].push_back(nCells + f - nInternal_);
    }
    // The geometric directions: not normal to the empty patches.
    Vec3 emptyDir{};
    for (label f = nInternal_; f < nFaces; ++f) {
        if (!faceEmpty_[sz(f - nInternal_)]) continue;
        const Vec3& a = geo_.faceAreas[sz(f)];
        emptyDir = emptyDir + Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
    }
    const scalar me = mag(emptyDir);
    if (me > kVSmall) emptyDir = emptyDir / me;
    geomD_[0] = !(emptyDir.x > scalar(1e-6));
    geomD_[1] = !(emptyDir.y > scalar(1e-6));
    geomD_[2] = !(emptyDir.z > scalar(1e-6));

    // v2412 zoneCPCStencil: at the boundary points the cells and boundary
    // faces of every point coupled to it across a cyclic count too
    // (syncTools::syncPointMap), so cells next to a cyclic reach the cells
    // on the far side.
    std::vector<label> root(sz(nPoints));
    for (label pt = 0; pt < nPoints; ++pt) root[sz(pt)] = pt;
    const auto find = [&](label pt) {
        while (root[sz(pt)] != pt) pt = root[sz(pt)] = root[sz(root[sz(pt)])];
        return pt;
    };
    bool anyCyclic = false;
    std::vector<char> boundaryPoint(sz(nPoints), 0);
    for (const Patch& p : mesh_.patches) {
        if (p.type == "empty") continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh_.face(f);
            for (label i = 0; i < mesh_.faceSize(f); ++i) boundaryPoint[sz(v[i])] = 1;
        }
        if (p.type != "cyclic") continue;
        for (const Patch& q : mesh_.patches) {
            if (q.name != p.coupling.neighbourPatch) continue;
            anyCyclic = true;
            for (label i = 0; i < p.size && i < q.size; ++i) {
                const label fa = p.start + i, fb = q.start + i;
                const label n = mesh_.faceSize(fa);
                if (mesh_.faceSize(fb) != n) continue;
                const label* va = mesh_.face(fa);
                const label* vb = mesh_.face(fb);
                for (label k = 0; k < n; ++k) {
                    const label a = find(va[k]), b = find(vb[(n - k) % n]);
                    if (a != b) root[sz(std::max(a, b))] = std::min(a, b);
                }
            }
        }
    }
    std::vector<std::vector<label>> groupCells, groupBFaces;
    if (anyCyclic) {
        groupCells.resize(sz(nPoints));
        groupBFaces.resize(sz(nPoints));
        for (label pt = 0; pt < nPoints; ++pt) {
            if (!boundaryPoint[sz(pt)]) continue;
            const label r = find(pt);
            groupCells[sz(r)].insert(groupCells[sz(r)].end(), pointCells[sz(pt)].begin(), pointCells[sz(pt)].end());
            groupBFaces[sz(r)].insert(groupBFaces[sz(r)].end(), pointBFaces[sz(pt)].begin(), pointBFaces[sz(pt)].end());
        }
    }
    stencilOffsets_.assign(sz(nCells) + 1, 0);
    stencil_.clear();
    localNbrOffsets_.assign(sz(nCells) + 1, 0);
    localNbrs_.clear();
    std::vector<label> cells, bfaces;
    for (label c = 0; c < nCells; ++c) {
        cells.clear();
        bfaces.clear();
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
            const label pt = cellPoints_[sz(k)];
            for (label o : pointCells[sz(pt)])
                if (o != c) cells.push_back(o);
            for (label b : pointBFaces[sz(pt)]) bfaces.push_back(b);
        }
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        localNbrs_.insert(localNbrs_.end(), cells.begin(), cells.end());
        localNbrOffsets_[sz(c) + 1] = static_cast<label>(localNbrs_.size());
        if (anyCyclic) {
            for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
                const label pt = cellPoints_[sz(k)];
                if (!boundaryPoint[sz(pt)]) continue;
                const label r = find(pt);
                for (label o : groupCells[sz(r)])
                    if (o != c) cells.push_back(o);
                for (label b : groupBFaces[sz(r)]) bfaces.push_back(b);
            }
            std::sort(cells.begin(), cells.end());
            cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        }
        std::sort(bfaces.begin(), bfaces.end());
        bfaces.erase(std::unique(bfaces.begin(), bfaces.end()), bfaces.end());
        stencil_.push_back(c);
        stencil_.insert(stencil_.end(), cells.begin(), cells.end());
        stencil_.insert(stencil_.end(), bfaces.begin(), bfaces.end());
        stencilOffsets_[sz(c) + 1] = static_cast<label>(stencil_.size());
    }
    if (parallel::nRanks() > 1) {
        if (anyCyclic)
            io::refuse("isoAdvectionV2412Cyclic",
                       "the v2412 isoAdvection (reconstructionScheme) with cyclic patches on decomposed meshes is "
                       "not implemented yet");
        buildRemoteStencil(pointCells, pointBFaces);
    }
    cellCyclicPatches_.assign(sz(nCells), {});
    cyclicSeparation_.assign(mesh_.patches.size(), Vec3{});
    cyclicNbrPatch_.assign(mesh_.patches.size(), -1);
    cyclicFaceCell_.assign(mesh_.patches.size(), {});
    if (!anyCyclic) return;
    for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
        const Patch& p = mesh_.patches[pi];
        if (p.type != "cyclic") continue;
        for (std::size_t qi = 0; qi < mesh_.patches.size(); ++qi) {
            const Patch& q = mesh_.patches[qi];
            if (q.name != p.coupling.neighbourPatch || q.size != p.size || p.size == 0) continue;
            cyclicNbrPatch_[pi] = static_cast<label>(qi);
            // coupledPolyPatch: separation = (nf & (Cr - Cf)) nf.
            const Vec3 sf = geo_.faceAreas[sz(p.start)];
            const Vec3 nf = sf / mag(sf);
            const Vec3 d = geo_.faceCentres[sz(q.start)] - geo_.faceCentres[sz(p.start)];
            cyclicSeparation_[pi] = dot(nf, d) * nf;
        }
        cyclicFaceCell_[pi].assign(sz(nCells), 0);
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label o = mesh_.owner[sz(f)];
            cyclicFaceCell_[pi][sz(o)] = 1;
            auto& cp = cellCyclicPatches_[sz(o)];
            if (std::find(cp.begin(), cp.end(), static_cast<label>(pi)) == cp.end())
                cp.push_back(static_cast<label>(pi));
        }
    }
    for (auto& cp : cellCyclicPatches_) std::sort(cp.begin(), cp.end());
}

// v2412 zoneCPCStencil across processors: the cells and (non-empty,
// non-coupled) boundary faces of every processor that share a point with
// the cell (globalIndex stencil of zoneDistribute). Each processor lists,
// per shared point, its cells and boundary faces using the point; every
// processor gets all lists and takes the entries of the points it holds.
// What processor s sends to r is the sorted list of s's cells (boundary
// faces) at the points both hold, so both sides know the slot order.
void IsoAdvection::buildRemoteStencil(const std::vector<std::vector<label>>& pointCells,
                                      const std::vector<std::vector<label>>& pointBFaces) {
    const label nCells = mesh_.nCells, nB = mesh_.nFaces() - nInternal_;
    const int nr = parallel::nRanks(), me = parallel::myRank();
    sharedPoints_ = std::make_unique<parallel::SharedPoints>(mesh_, procPatches_);
    const std::vector<label>& pts = sharedPoints_->points();
    const std::vector<long long>& gids = sharedPoints_->gids();
    // Records: gid, nCells, cells..., nBFaces, bfaces... (bface: index
    // from 0 among the boundary faces).
    std::vector<long long> rec;
    for (std::size_t k = 0; k < pts.size(); ++k) {
        rec.push_back(gids[k]);
        const auto& pc = pointCells[sz(pts[k])];
        rec.push_back(static_cast<long long>(pc.size()));
        for (label c : pc) rec.push_back(c);
        const auto& pb = pointBFaces[sz(pts[k])];
        rec.push_back(static_cast<long long>(pb.size()));
        for (label b : pb) rec.push_back(b - nCells);
    }
    std::vector<int> counts;
    const std::vector<long long> all = parallel::allGathervOf(rec, &counts);
    // Per rank: gid -> (cells, bfaces).
    struct Entry {
        std::vector<label> cells, bfaces;
    };
    std::vector<std::map<long long, Entry>> byRank(sz(nr));
    {
        std::size_t i = 0;
        for (int r = 0; r < nr; ++r) {
            const std::size_t end = i + static_cast<std::size_t>(counts[sz(r)]);
            while (i < end) {
                Entry e;
                const long long g = all[i++];
                const long long nc = all[i++];
                for (long long j = 0; j < nc; ++j) e.cells.push_back(static_cast<label>(all[i++]));
                const long long nb = all[i++];
                for (long long j = 0; j < nb; ++j) e.bfaces.push_back(static_cast<label>(all[i++]));
                byRank[sz(r)][g] = std::move(e);
            }
        }
    }
    const auto& mine = byRank[sz(me)];
    // The sorted unique list of what processor s sends to processor r.
    const auto listOf = [&](int s, int r, bool cells) {
        std::vector<label> out;
        for (const auto& [g, e] : byRank[sz(s)]) {
            if (!byRank[sz(r)].count(g)) continue;
            const auto& v = cells ? e.cells : e.bfaces;
            out.insert(out.end(), v.begin(), v.end());
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    };
    std::vector<std::vector<label>> sendC(sz(nr)), sendB(sz(nr)), recvC(sz(nr)), recvB(sz(nr));
    std::vector<label> countC(sz(nr), 0), countB(sz(nr), 0);
    for (int r = 0; r < nr; ++r) {
        if (r == me) continue;
        sendC[sz(r)] = listOf(me, r, true);
        sendB[sz(r)] = listOf(me, r, false);
        recvC[sz(r)] = listOf(r, me, true);
        recvB[sz(r)] = listOf(r, me, false);
        countC[sz(r)] = static_cast<label>(recvC[sz(r)].size());
        countB[sz(r)] = static_cast<label>(recvB[sz(r)].size());
    }
    remoteCells_ = std::make_unique<parallel::RemoteCells>(std::move(sendC), countC, nCells, 9311);
    remoteBFaces_ = std::make_unique<parallel::RemoteCells>(std::move(sendB), countB, nB, 9313);
    remoteCellBase_ = nCells + nB;
    remoteBFaceBase_ = remoteCellBase_ + remoteCells_->nSlots();
    // Positions.
    remoteCC_.assign(sz(remoteCells_->nSlots()), Vec3{});
    remoteCells_->fetchHost(geo_.cellCentres.data(), remoteCC_.data());
    std::vector<Vec3> bfc(sz(nB));
    for (label b = 0; b < nB; ++b) bfc[sz(b)] = geo_.faceCentres[sz(nInternal_ + b)];
    remoteFC_.assign(sz(remoteBFaces_->nSlots()), Vec3{});
    remoteBFaces_->fetchHost(bfc.data(), remoteFC_.data());
    // Per local shared point, the remote stencil entries.
    const auto slot = [&](const std::vector<std::vector<label>>& lists, const parallel::RemoteCells& rc, int r,
                          label id) {
        const auto& v = lists[sz(r)];
        const auto it = std::lower_bound(v.begin(), v.end(), id);
        return rc.slotStart(r) + static_cast<label>(it - v.begin());
    };
    std::vector<std::vector<label>> pointRemote(sz(mesh_.nPoints()));
    for (std::size_t k = 0; k < pts.size(); ++k) {
        const long long g = gids[k];
        if (!mine.count(g)) continue;
        auto& out = pointRemote[sz(pts[k])];
        for (int r = 0; r < nr; ++r) {
            if (r == me) continue;
            const auto it = byRank[sz(r)].find(g);
            if (it == byRank[sz(r)].end()) continue;
            for (label c : it->second.cells) out.push_back(remoteCellBase_ + slot(recvC, *remoteCells_, r, c));
            for (label b : it->second.bfaces) out.push_back(remoteBFaceBase_ + slot(recvB, *remoteBFaces_, r, b));
        }
    }
    // Append each cell's remote entries (cells, then boundary faces) after
    // its local ones.
    std::vector<label> offsets(sz(nCells) + 1, 0), stencil;
    std::vector<label> extra;
    for (label c = 0; c < nCells; ++c) {
        stencil.insert(stencil.end(), stencil_.begin() + stencilOffsets_[sz(c)],
                       stencil_.begin() + stencilOffsets_[sz(c) + 1]);
        extra.clear();
        for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k)
            for (label e : pointRemote[sz(cellPoints_[sz(k)])]) extra.push_back(e);
        std::sort(extra.begin(), extra.end());
        extra.erase(std::unique(extra.begin(), extra.end()), extra.end());
        stencil.insert(stencil.end(), extra.begin(), extra.end());
        offsets[sz(c) + 1] = static_cast<label>(stencil.size());
    }
    stencil_ = std::move(stencil);
    stencilOffsets_ = std::move(offsets);
}

void IsoAdvection::fetchRemoteValues(const std::vector<scalar>& cells, const std::vector<scalar>& bfaces) {
    if (!remoteStencil()) return;
    remoteCellVals_.assign(sz(remoteCells_->nSlots()), scalar(0));
    remoteCells_->fetchHost(cells.data(), remoteCellVals_.data());
    const label nB = mesh_.nFaces() - nInternal_;
    std::vector<scalar> b(sz(nB), scalar(0));
    for (label i = 0; i < nB && sz(i) < bfaces.size(); ++i) b[sz(i)] = bfaces[sz(i)];
    remoteBFVals_.assign(sz(remoteBFaces_->nSlots()), scalar(0));
    remoteBFaces_->fetchHost(b.data(), remoteBFVals_.data());
}

void IsoAdvection::fetchRemotePlanes() {
    if (!remoteStencil()) return;
    remoteNormal_.assign(sz(remoteCells_->nSlots()), Vec3{});
    remoteCentre_.assign(sz(remoteCells_->nSlots()), Vec3{});
    remoteCells_->fetchHost(rdfNormal_.data(), remoteNormal_.data());
    remoteCells_->fetchHost(rdfCentre_.data(), remoteCentre_.data());
}

// zoneDistribute::getCyclicPatches + getPosition (translational cyclics).
Vec3 IsoAdvection::stencilPosition(label c, label e, const Vec3& x) const {
    if (cellCyclicPatches_.empty() || e >= mesh_.nCells) return x;
    const std::vector<label>& cp = cellCyclicPatches_[sz(c)];
    if (cp.empty()) return x;
    const auto b = localNbrs_.begin() + localNbrOffsets_[sz(c)];
    const auto en = localNbrs_.begin() + localNbrOffsets_[sz(c) + 1];
    if (e == c || std::binary_search(b, en, e)) return x;
    Vec3 out = x;
    for (label pi : cp) {
        const label qi = cyclicNbrPatch_[sz(pi)];
        if (qi < 0 || !cyclicFaceCell_[sz(qi)][sz(e)]) continue;
        out = out - cyclicSeparation_[sz(pi)];
    }
    return out;
}

Vec3 IsoAdvection::lsGradient(label c, const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB) {
    if (stencilOffsets_.empty()) buildStencil();
    const label nCells = mesh_.nCells;
    const Vec3 C = geo_.cellCentres[sz(c)];
    int dirs[3];
    int nDims = 0;
    for (int d = 0; d < 3; ++d)
        if (geomD_[d]) dirs[nDims++] = d;
    // polyDegree1: terms (1, x_d...) of the position relative to C; the
    // normal equations A = sum t t^T, b = sum t value, solved by LU.
    const auto fit = [&](auto& A, auto& b, int m) {
        for (label k = stencilOffsets_[sz(c)]; k < stencilOffsets_[sz(c) + 1]; ++k) {
            const label e = stencil_[sz(k)];
            Vec3 x;
            scalar value;
            if (e < nCells) {
                x = stencilPosition(c, e, geo_.cellCentres[sz(e)]);
                value = alpha[sz(e)];
            } else if (remoteStencil() && e >= remoteBFaceBase_) {
                x = remoteFC_[sz(e - remoteBFaceBase_)];
                value = remoteBFVals_[sz(e - remoteBFaceBase_)];
            } else if (remoteStencil() && e >= remoteCellBase_) {
                x = remoteCC_[sz(e - remoteCellBase_)];
                value = remoteCellVals_[sz(e - remoteCellBase_)];
            } else {
                x = geo_.faceCentres[sz(e - nCells + nInternal_)];
                value = alphaB[sz(e - nCells)];
            }
            x = x - C;
            scalar t[4] = {1, 0, 0, 0};
            for (int d = 0; d < nDims; ++d) t[d + 1] = dirs[d] == 0 ? x.x : dirs[d] == 1 ? x.y : x.z;
            for (int i = 0; i < m; ++i) {
                b[i] += t[i] * value;
                for (int j = 0; j < m; ++j) A[i][j] += t[i] * t[j];
            }
        }
    };
    Vec3 g{};
    if (nDims == 3) {
        scalar A[4][4] = {}, b[4] = {};
        fit(A, b, 4);
        luSolve<4>(A, b);
        g = Vec3{b[1], b[2], b[3]};
    } else if (nDims == 2) {
        scalar A[3][3] = {}, b[3] = {};
        fit(A, b, 3);
        luSolve<3>(A, b);
        for (int d = 0; d < 2; ++d) (dirs[d] == 0 ? g.x : dirs[d] == 1 ? g.y : g.z) = b[d + 1];
    } else {
        throw std::runtime_error("isoAdvection gradAlpha: needs a 2-D or 3-D mesh");
    }
    return g;
}

void IsoAdvection::plicPlane(label c, scalar a1, Vec3 n, Vec3& area, Vec3& centre) {
    Cutter& cut = *cutter_;
    area = centre = Vec3{};
    const scalar mn = mag(n);
    if (mn == 0) return;
    n = n / mn;
    cut.plicN = n;
    const Vec3 C = geo_.cellCentres[sz(c)];
    for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k) {
        const label pt = cellPoints_[sz(k)];
        cut.ap[sz(pt)] = dot(mesh_.points[sz(pt)] - C, n);
    }
    if (cut.vofCutCell(c, a1, controls_.isoFaceTol, 100) != 0) return;
    if (mag(cut.isoArea) == 0) return;
    area = scalar(-1) * cut.isoArea;
    centre = cut.isoCentre;
}

void IsoAdvection::constructRdf(const std::vector<char>& next) {
    const label nCells = mesh_.nCells, nFaces = mesh_.nFaces();
    // The distance of x to the planes of the stencil cells of cell c,
    // weighted by the squared cosine between the plane normal and the
    // direction to the plane centre; false when no stencil cell has one.
    const auto average = [&](label c, const Vec3& x, scalar& out) {
        scalar sumD = 0, sumW = 0;
        for (label k = stencilOffsets_[sz(c)]; k < stencilOffsets_[sz(c) + 1]; ++k) {
            const label e = stencil_[sz(k)];
            if (!stencilIsCell(e)) continue;  // boundary planes are zero
            const bool local = e < nCells;
            Vec3 n = scalar(-1) * (local ? rdfNormal_[sz(e)] : remoteNormal_[sz(e - remoteCellBase_)]);
            const scalar mn = mag(n);
            if (mn == 0) continue;
            n = n / mn;
            Vec3 d = (local ? stencilPosition(c, e, rdfCentre_[sz(e)]) : remoteCentre_[sz(e - remoteCellBase_)]) - x;
            const scalar dist = dot(d, n);
            scalar w;
            const scalar md = mag(d);
            if (md != 0) {
                d = d / md;
                const scalar dn = std::abs(dot(d, n));
                w = dn * dn;
            } else {
                w = 1;
            }
            sumD += dist * w;
            sumW += w;
        }
        if (sumW == 0) return false;
        out = sumD / sumW;
        return true;
    };
    for (label c = 0; c < nCells; ++c) {
        if (!next[sz(c)]) {
            rdf_[sz(c)] = 0;
        } else if (mag(rdfNormal_[sz(c)]) != 0) {
            const Vec3 n = scalar(-1) * rdfNormal_[sz(c)] / mag(rdfNormal_[sz(c)]);
            rdf_[sz(c)] = dot(rdfCentre_[sz(c)] - geo_.cellCentres[sz(c)], n);
        } else {
            // A cell without a value keeps its last one (as OpenFOAM's
            // persistent RDF field).
            average(c, geo_.cellCentres[sz(c)], rdf_[sz(c)]);
        }
    }
    for (label f = nInternal_; f < nFaces; ++f) {
        const std::size_t b = sz(f - nInternal_);
        if (faceEmpty_[b] || faceCoupled_[b]) continue;
        const label o = mesh_.owner[sz(f)];
        if (rdfMirror_[b]) {
            rdfB_[b] = rdf_[sz(o)];
        } else {
            scalar v = 0;
            if (next[sz(o)] && !average(o, geo_.faceCentres[sz(f)], v)) v = 0;
            rdfB_[b] = v;
        }
    }
}

void IsoAdvection::reconstructBeforeMeshUpdate(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                               const std::vector<Vec3>& U, scalar dt) {
    if (!controls_.plicRDF) return;
    cutter_->ap.resize(mesh_.points.size(), scalar(0));
    reconstructPlicRdf(alpha, alphaB, U, dt);
}

void IsoAdvection::restorePlicState(std::vector<Vec3> normal, std::vector<Vec3> centre, std::vector<scalar> rdf,
                                    std::vector<scalar> rdfB) {
    rdfNormal_ = std::move(normal);
    rdfCentre_ = std::move(centre);
    rdf_ = std::move(rdf);
    rdfB_ = std::move(rdfB);
    rdfNormal_.resize(sz(mesh_.nCells), Vec3{});
    rdfCentre_.resize(sz(mesh_.nCells), Vec3{});
    rdf_.resize(sz(mesh_.nCells), scalar(0));
    rdfB_.resize(sz(mesh_.nFaces() - nInternal_), scalar(0));
    rdfReady_ = true;
}

void IsoAdvection::mapAlphaField(std::vector<scalar>& alpha) {
    Cutter& cut = *cutter_;
    const bool plic = cut.plic;
    cut.plic = true;
    for (label c = 0; c < mesh_.nCells; ++c) {
        const Vec3& a = rdfNormal_[sz(c)];
        const scalar ma = mag(a);
        if (ma == 0) continue;
        const Vec3 n = a / ma;
        cut.plicN = n;
        cut.calcSubCell2412(c, dot(rdfCentre_[sz(c)] - geo_.cellCentres[sz(c)], n));
        alpha[sz(c)] = cut.vof;
    }
    cut.plic = plic;
}

void IsoAdvection::interfaceSurface(std::vector<label>& cells, std::vector<std::vector<Vec3>>& faces) const {
    cells.clear();
    faces.clear();
    if (interfaceNormal_.size() != sz(mesh_.nCells)) return;
    Cutter& cut = *cutter_;
    const bool plic = cut.plic;
    const Vec3 plicN = cut.plicN;
    cut.plic = true;
    for (label c = 0; c < mesh_.nCells; ++c) {
        const Vec3& a = interfaceNormal_[sz(c)];
        const scalar ma = mag(a);
        if (ma == 0) continue;
        const Vec3 n = scalar(-1) * a / ma;
        cut.plicN = n;
        cut.calcSubCell2412(c, dot(interfaceCentre_[sz(c)] - geo_.cellCentres[sz(c)], n));
        std::vector<Vec3> pts;
        // The cut face's area and centre (faceArea_, faceCentre_ of
        // cutCellPLIC; zero when the cell was not cut).
        const Vec3 faceArea = scalar(-1) * cut.isoArea;
        const Vec3 faceCentre = cut.isoCentre;
        const scalar mfa = mag(faceArea);
        if (cut.status == 0 && mfa >= kVSmall && !cut.edges2.empty() && !cut.edges2[0].empty()) {
            const Vec3 zhat = faceArea / mfa;
            Vec3 xhat = cut.edges2[0][0] - faceCentre;
            xhat = xhat - dot(xhat, zhat) * zhat;
            const scalar mx = mag(xhat);
            if (mx > 0) {
                xhat = xhat / mx;
                Vec3 yhat = cross(zhat, xhat);
                const scalar my = mag(yhat);
                if (my > 0) {
                    // normalised(), then normalise() again, as v2412 does
                    // (the second pass can move the last bit).
                    yhat = yhat / my;
                    yhat = normalised(yhat);
                    std::vector<Vec3> unsorted;
                    std::vector<scalar> angles;
                    for (const auto& e : cut.edges2)
                        for (const Vec3& q : e) {
                            unsorted.push_back(q);
                            angles.push_back(std::atan2(dot(q - faceCentre, yhat), dot(q - faceCentre, xhat)));
                        }
                    const std::vector<label> order = sortedOrder(angles);
                    pts.push_back(unsorted[sz(order[0])]);
                    for (std::size_t k = 1; k < order.size(); ++k)
                        if (std::abs(angles[sz(order[k])] - angles[sz(order[k - 1])]) > scalar(1e-8))
                            pts.push_back(unsorted[sz(order[k])]);
                }
            }
        }
        cells.push_back(c);
        faces.push_back(std::move(pts));
    }
    cut.plic = plic;
    cut.plicN = plicN;
}

void IsoAdvection::initPlicRdf(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB) {
    // The first planes (OpenFOAM's constructor, on the mesh of that time):
    // normal to grad(alpha).
    if (stencilOffsets_.empty()) buildStencil();
    fetchRemoteValues(alpha, alphaB);
    if (cutter_->ap.size() != mesh_.points.size()) cutter_->ap.resize(mesh_.points.size(), scalar(0));
    const label nCells = mesh_.nCells;
    const scalar tol = controls_.surfCellTol;
    rdfNormal_.assign(sz(nCells), Vec3{});
    rdfCentre_.assign(sz(nCells), Vec3{});
    rdf_.assign(sz(nCells), scalar(0));
    rdfB_.assign(sz(mesh_.nFaces() - nInternal_), scalar(0));
    for (label c = 0; c < nCells; ++c)
        if (tol < alpha[sz(c)] && alpha[sz(c)] < 1 - tol)
            plicPlane(c, alpha[sz(c)], lsGradient(c, alpha, alphaB), rdfNormal_[sz(c)], rdfCentre_[sz(c)]);
    rdfReady_ = true;
}

void IsoAdvection::reconstructPlicRdf(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                      const std::vector<Vec3>& U, scalar dt) {
    if (stencilOffsets_.empty()) buildStencil();
    const label nCells = mesh_.nCells;
    const scalar tol = controls_.surfCellTol;
    std::vector<label> cells;
    for (label c = 0; c < nCells; ++c)
        if (tol < alpha[sz(c)] && alpha[sz(c)] < 1 - tol) cells.push_back(c);
    const std::size_t nI = cells.size();
    // The interface cells and the cells sharing a point with one.
    std::vector<char> next(sz(nCells), 0);
    for (label c : cells)
        for (label k = stencilOffsets_[sz(c)]; k < stencilOffsets_[sz(c) + 1]; ++k)
            if (stencil_[sz(k)] < nCells) next[sz(stencil_[sz(k)])] = 1;
    if (remoteStencil()) {
        // markCellsNearSurf: the cells at the points of interface cells,
        // also of other processors (syncPointMap of the coupled points).
        std::vector<char> pointMark(sz(mesh_.nPoints()), 0);
        for (label c : cells)
            for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k)
                pointMark[sz(cellPoints_[sz(k)])] = 1;
        sharedPoints_->orFlags(pointMark);
        for (label c = 0; c < nCells; ++c)
            for (label k = cellPointOffsets_[sz(c)]; k < cellPointOffsets_[sz(c) + 1]; ++k)
                if (pointMark[sz(cellPoints_[sz(k)])]) next[sz(c)] = 1;
    }
    std::vector<Vec3> guess(nI);
    fetchRemoteValues(alpha, alphaB);
    if (!rdfReady_) initPlicRdf(alpha, alphaB);
    fetchRemotePlanes();
    for (std::size_t i = 0; i < nI; ++i) {
        const label c = cells[i];
        if (!controls_.rdfInterpolateNormal) {
            guess[i] = lsGradient(c, alpha, alphaB);
            continue;
        }
        // The last planes of the neighbourhood, weighted by the inverse
        // distance of C - U dt from each plane (within it).
        const Vec3 p = geo_.cellCentres[sz(c)] - U[sz(c)] * dt;
        Vec3 est{};
        scalar weight = 0;
        std::vector<Vec3> found;
        for (label k = stencilOffsets_[sz(c)]; k < stencilOffsets_[sz(c) + 1]; ++k) {
            const label e = stencil_[sz(k)];
            if (!stencilIsCell(e)) continue;
            const bool local = e < nCells;
            Vec3 n = local ? rdfNormal_[sz(e)] : remoteNormal_[sz(e - remoteCellBase_)];
            const scalar mn = mag(n);
            if (mn == 0) continue;
            n = n / mn;
            const Vec3 v =
                p - (local ? stencilPosition(c, e, rdfCentre_[sz(e)]) : remoteCentre_[sz(e - remoteCellBase_)]);
            // (I - n n) & v, row by row.
            const Vec3 inPlane{(1 - n.x * n.x) * v.x + (-n.x * n.y) * v.y + (-n.x * n.z) * v.z,
                               (-n.y * n.x) * v.x + (1 - n.y * n.y) * v.y + (-n.y * n.z) * v.z,
                               (-n.z * n.x) * v.x + (-n.z * n.y) * v.y + (1 - n.z * n.z) * v.z};
            const scalar d = std::max(mag(inPlane), kSmall);
            est = est + n / d;
            weight += 1 / d;
            found.push_back(n);
        }
        if (weight != 0 && mag(est) != 0) {
            est = est / weight;
            est = est / mag(est);
        }
        // Too coarse: a neighbour's normal more than ~10 degrees off.
        bool tooCoarse = true;
        if (found.size() > 1 && mag(est) != 0) {
            tooCoarse = false;
            for (const Vec3& n : found)
                if (dot(est, n) <= scalar(0.98)) tooCoarse = true;
        }
        guess[i] = mag(est) != 0 && !tooCoarse ? est : lsGradient(c, alpha, alphaB);
    }

    std::fill(rdfNormal_.begin(), rdfNormal_.end(), Vec3{});
    std::fill(rdfCentre_.begin(), rdfCentre_.end(), Vec3{});
    std::vector<char> tooCoarse(sz(nCells), 0);
    std::vector<scalar> normalRes(nI), avgAngle(nI);
    for (label iter = 0; iter < controls_.rdfIterations; ++iter) {
        for (std::size_t i = 0; i < nI; ++i) {
            const label c = cells[i];
            if (mag(guess[i]) == 0 || tooCoarse[sz(c)]) continue;
            plicPlane(c, alpha[sz(c)], guess[i], rdfNormal_[sz(c)], rdfCentre_[sz(c)]);
        }
        fetchRemotePlanes();
        constructRdf(next);
        fetchRemoteValues(rdf_, rdfB_);
        for (std::size_t i = 0; i < nI; ++i) guess[i] = lsGradient(cells[i], rdf_, rdfB_);
        // Residuals: the change of each normal and the mean angle to the
        // neighbouring normals (weighted by their areas).
        for (std::size_t i = 0; i < nI; ++i) {
            const label c = cells[i];
            normalRes[i] = avgAngle[i] = 0;
            if (mag(rdfNormal_[sz(c)]) == 0 || mag(guess[i]) == 0) continue;
            const Vec3 cn = rdfNormal_[sz(c)] / mag(rdfNormal_[sz(c)]);
            scalar avg = 0, w = 0;
            for (label k = stencilOffsets_[sz(c)] + 1; k < stencilOffsets_[sz(c) + 1]; ++k) {
                const label e = stencil_[sz(k)];
                if (!stencilIsCell(e)) continue;
                const Vec3& ne = e < nCells ? rdfNormal_[sz(e)] : remoteNormal_[sz(e - remoteCellBase_)];
                const scalar m = mag(ne);
                if (m == 0) continue;
                const scalar cosA = std::min(scalar(1), std::max(scalar(-1), dot(cn, ne / m)));
                avg += std::acos(cosA) * m;
                w += m;
            }
            avgAngle[i] = w != 0 ? avg / w : scalar(0);
            normalRes[i] = 1 - dot(cn, guess[i] / mag(guess[i]));
        }
        label count = 0;
        scalar avgRes = 0, avgNormRes = 0;
        for (std::size_t i = 0; i < nI; ++i) {
            if (avgAngle[i] > scalar(0.26) && iter > 0) {  // 15 degrees
                tooCoarse[sz(cells[i])] = 1;
                continue;
            }
            avgRes += normalRes[i];
            const scalar discreteError = scalar(0.01) * avgAngle[i] * avgAngle[i];
            avgNormRes += discreteError != 0 ? normalRes[i] / std::max(discreteError, controls_.rdfTol)
                                             : normalRes[i] / controls_.rdfTol;
            ++count;
        }
        if (parallel::nRanks() > 1) {
            avgRes = parallel::sum(avgRes);
            avgNormRes = parallel::sum(avgNormRes);
            count = static_cast<label>(parallel::sum(static_cast<long long>(count)));
        }
        if (count == 0) {
            count = 1;
            avgRes = avgNormRes = 0;
        }
        const scalar n = static_cast<scalar>(count);
        if (((avgNormRes / n < controls_.rdfRelTol || avgRes / n < controls_.rdfTol) && iter >= 1) ||
            iter + 1 == controls_.rdfIterations)
            break;
    }
}

void IsoAdvection::limitFluxesV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld,
                                    const std::vector<scalar>& Sp, const std::vector<scalar>& Su,
                                    const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                    const std::vector<label>& surfCells) const {
    const label nCells = mesh_.nCells, nFaces = mesh_.nFaces();
    const scalar aTol = 100 * kSmall;
    const auto extrema = [&](scalar& maxM1, scalar& mn) {
        scalar mx = -std::numeric_limits<scalar>::max();
        mn = std::numeric_limits<scalar>::max();
        for (label c = 0; c < nCells; ++c) {
            mx = std::max(mx, alpha[sz(c)]);
            mn = std::min(mn, alpha[sz(c)]);
        }
        if (parallel::nRanks() > 1) {  // gMax, gMin
            mx = parallel::max(mx);
            mn = parallel::min(mn);
        }
        maxM1 = mx - 1;
    };
    scalar maxAlphaMinus1, minAlpha;
    extrema(maxAlphaMinus1, minAlpha);
    // The surface cells and the cells sharing a face with one.
    std::vector<char> needBounding(sz(nCells), 0);
    for (label c : surfCells) needBounding[sz(c)] = 1;
    {
        std::vector<char> markedFace(sz(nFaces), 0);
        for (label c = 0; c < nCells; ++c)
            if (needBounding[sz(c)])
                for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i)
                    markedFace[sz(cellFaces_[sz(i)])] = 1;
        orProcFaces(markedFace);  // syncFaceList orEqOp
        for (label f = 0; f < nFaces; ++f) {
            if (!markedFace[sz(f)]) continue;
            needBounding[sz(mesh_.owner[sz(f)])] = 1;
            if (f < nInternal_) needBounding[sz(mesh_.neighbour[sz(f)])] = 1;
        }
    }
    std::vector<label> cells;
    for (label c = 0; c < nCells; ++c)
        if (needBounding[sz(c)]) cells.push_back(c);
    std::vector<scalar> corr(sz(nFaces));
    std::vector<char> updated(sz(nFaces), 0);
    for (label n = 0; n < controls_.nAlphaBounds; ++n) {
        if (!(maxAlphaMinus1 > aTol || minAlpha < -aTol)) break;
        std::fill(corr.begin(), corr.end(), scalar(0));
        boundPassV2412(alpha, alphaOld, Sp, Su, phi, dt, dVf, corr, cells, updated, nullptr, nullptr);
        extrema(maxAlphaMinus1, minAlpha);
    }
}

void IsoAdvection::boundPassV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld,
                                  const std::vector<scalar>& Sp, const std::vector<scalar>& Su,
                                  const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                                  std::vector<scalar>& corr, const std::vector<label>& cells,
                                  std::vector<char>& updated, std::vector<label>* changedCells,
                                  std::vector<label>* changedFaces) const {
    const scalar aTol = 100 * kSmall;
    const scalar rDeltaT = scalar(1.0) / dt;
    const auto faceValue = [&](const std::vector<scalar>& v, label f) { return emptyFace(f) ? scalar(0) : v[sz(f)]; };
    std::vector<label> correctedFaces, faces;
    std::vector<scalar> dVfmax, phis;
    {
        // boundFlux: pass each over- or undershoot on through the
        // downwind faces that can take more.
        for (label c : cells) {
            const scalar a = alpha[sz(c)];
            if (!(a < -aTol || a > 1 + aTol)) continue;
            const scalar Vi = poreVolume(c);
            scalar alphaOvershoot = pos0(a - 1) * (a - 1) + neg0(a) * a;
            scalar fluidToPassOn = alphaOvershoot * Vi;
            label nFacesToPass = 1;
            bool firstLoop = true;
            for (label iter = 0; iter < 10; ++iter) {
                if (std::abs(alphaOvershoot) < aTol || nFacesToPass == 0) break;
                faces.clear();
                dVfmax.clear();
                phis.clear();
                scalar dVftot = 0;
                nFacesToPass = 0;
                for (label i = cellFaceOffsets_[sz(c)]; i < cellFaceOffsets_[sz(c) + 1]; ++i) {
                    const label f = cellFaces_[sz(i)];
                    const scalar phif = faceValue(phi, f);
                    const bool downwind = mesh_.owner[sz(f)] == c ? phif >= 0 : phif < 0;
                    if (!downwind) continue;
                    const scalar dVff = faceValue(dVf, f) + faceValue(corr, f);
                    const scalar maxExtra = std::abs(pos0(fluidToPassOn) * phif * dt - dVff);
                    if (maxExtra / Vi > aTol) {
                        faces.push_back(f);
                        phis.push_back(phif);
                        dVfmax.push_back(maxExtra);
                        dVftot += std::abs(phif * dt);
                    }
                }
                for (std::size_t k = 0; k < faces.size(); ++k) {
                    const label f = faces[k];
                    scalar pass = std::abs(fluidToPassOn) * std::abs(phis[k] * dt) / dVftot;
                    nFacesToPass += static_cast<label>(pos0(dVfmax[k] - pass));
                    pass = std::min(pass, dVfmax[k]);
                    if (!emptyFace(f)) corr[sz(f)] += sgn(phis[k]) * pass * sgn(fluidToPassOn);
                    if (firstLoop) {
                        markProc(f);  // checkIfOnProcPatch
                        correctedFaces.push_back(f);
                    }
                }
                firstLoop = false;
                const scalar alpha1New = (alphaOld[sz(c)] * rDeltaT + Su[sz(c)] - netFlux(dVf, c) / Vi * rDeltaT -
                                          netFlux(corr, c) / Vi * rDeltaT) /
                                         (rDeltaT - Sp[sz(c)]);
                alphaOvershoot = pos0(alpha1New - 1) * (alpha1New - 1) + neg0(alpha1New) * alpha1New;
                fluidToPassOn = alphaOvershoot * Vi;
            }
        }
        // The neighbour processors' corrections on the processor faces.
        for (label f : syncProcPatchesFaces(corr)) correctedFaces.push_back(f);
        // The corrections move fluid between the face's cells.
        for (label f : correctedFaces) {
            if (updated[sz(f)]) continue;
            updated[sz(f)] = 1;
            markProc(f);
            const scalar cv = faceValue(corr, f);
            const label own = mesh_.owner[sz(f)];
            alpha[sz(own)] -= cv / poreVolume(own);
            if (changedCells) changedCells->push_back(own);
            if (f < nInternal_) {
                const label nei = mesh_.neighbour[sz(f)];
                alpha[sz(nei)] += cv / poreVolume(nei);
                if (changedCells) changedCells->push_back(nei);
            }
            if (!emptyFace(f)) {
                dVf[sz(f)] = faceValue(dVf, f) + cv;
                if (changedFaces) changedFaces->push_back(f);
            }
            // A cyclic face: the neighbour patch's face and its owner cell.
            if (f >= nInternal_) {
                const label nb = cyclicNbr_[sz(f - nInternal_)];
                if (nb >= 0) {
                    dVf[sz(nb)] = -dVf[sz(f)];
                    const label nbOwn = mesh_.owner[sz(nb)];
                    alpha[sz(nbOwn)] += cv / poreVolume(nbOwn);
                    if (changedCells) changedCells->push_back(nbOwn);
                    if (changedFaces) changedFaces->push_back(nb);
                }
            }
        }
        syncProcPatches(dVf);
        for (label f : correctedFaces) updated[sz(f)] = 0;
    }
}

IsoAdvection::Stats IsoAdvection::advectV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld,
                                              const std::vector<scalar>& alphaB, const std::vector<Vec3>& U,
                                              const std::vector<Vec3>& UB, const std::vector<scalar>& phi, scalar dt,
                                              const std::vector<scalar>& Sp, const std::vector<scalar>& Su,
                                              std::vector<scalar>& dVf, const std::vector<scalar>* Vsc) {
    if (!controls_.v2412) throw std::logic_error("IsoAdvection::advectV2412 needs Controls::v2412");
    const label nCells = mesh_.nCells;
    Stats stats;
    upwindVolumes(alpha, alphaB, phi, dt, dVf);
    if (controls_.plicGradAlpha || controls_.plicRDF) {
        cutter_->ap.resize(mesh_.points.size(), scalar(0));
        if (stencilOffsets_.empty()) buildStencil();
        if (controls_.plicRDF)
            reconstructPlicRdf(alpha, alphaB, U, dt);
        else
            fetchRemoteValues(alpha, alphaB);
    } else {
        cutter_->ap = interp_->pointValues(alpha, alphaB);
    }
    std::vector<char> checkBounding(sz(nCells), 0);
    std::vector<label> surfCells;
    stats.nSurfaceCells = timeIntegratedFlux(alpha, alphaB, U, UB, phi, dt, dVf, checkBounding, &surfCells);

    // alpha = (alphaOld/dt + Su - div(dVf)/dt)/(1/dt - Sp). On a moving
    // mesh fvc::surfaceIntegrate divides by Vsc; v2412's alpha *= Vsc0/Vsc
    // is overwritten by this update, so it has no effect.
    const scalar rDeltaT = scalar(1.0) / dt;
    vsc_ = Vsc;
    const std::vector<scalar> div = surfaceIntegrate(dVf);
    vsc_ = nullptr;
    // With porosity: the divergence over the pore volume.
    for (label c = 0; c < nCells; ++c) {
        const scalar d = porosity_.empty() ? div[sz(c)] * rDeltaT : div[sz(c)] * rDeltaT / porosity_[sz(c)];
        alpha[sz(c)] = (alphaOld[sz(c)] * rDeltaT + Su[sz(c)] - d) / (rDeltaT - Sp[sz(c)]);
    }

    limitFluxesV2412(alpha, alphaOld, Sp, Su, phi, dt, dVf, surfCells);

    scalar mx = -std::numeric_limits<scalar>::max(), mn = std::numeric_limits<scalar>::max();
    for (label c = 0; c < nCells; ++c) {
        mx = std::max(mx, alpha[sz(c)]);
        mn = std::min(mn, alpha[sz(c)]);
    }
    stats.minAfter = mn;
    stats.maxAfter = mx - 1;

    const scalar snap = controls_.snapTol;
    if (snap > 0) {
        for (label c = 0; c < nCells; ++c) {
            const scalar a = alpha[sz(c)];
            alpha[sz(c)] = a * pos0(a - snap) * neg0(a - (scalar(1.0) - snap)) + pos0(a - (scalar(1.0) - snap));
        }
    }
    if (controls_.clip) {
        for (label c = 0; c < nCells; ++c) alpha[sz(c)] = std::min(scalar(1), std::max(scalar(0), alpha[sz(c)]));
    }
    return stats;
}

}  // namespace vela::fv
