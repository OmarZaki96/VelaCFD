// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "mesh_quality.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "foam_constants.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities::quality {

namespace {

constexpr double kPi = 3.14159265358979323846;

double degToRad(double d) { return d * (kPi / 180.0); }

struct V {
    double x, y, z;
};
V v3(const Vec3& a) { return {a.x, a.y, a.z}; }
V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V operator*(double s, V a) { return {s * a.x, s * a.y, s * a.z}; }
V operator/(V a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(V a) { return std::sqrt(dot(a, a)); }
V normalised(V a) {
    const double s = mag(a);
    return s < fk::rootVSmall() ? V{0, 0, 0} : a / s;
}

// triangle (a, b, c): area normal and centre as OpenFOAM's triangle class.
V triAreaNormal(V a, V b, V c) { return 0.5 * cross(b - a, c - a); }
V triCentre(V a, V b, V c) { return (1.0 / 3.0) * (a + b + c); }

double tetMag(V a, V b, V c, V d) { return (1.0 / 6.0) * dot(cross(b - a, c - a), d - a); }
double tetCircumRadius(V a0, V b0, V c0, V d0) {
    const V a = b0 - a0, b = c0 - a0, c = d0 - a0;
    const double lambda = dot(c, c) - dot(a, c);
    const double mu = dot(b, b) - dot(a, b);
    const V ba = cross(b, a), ca = cross(c, a);
    const V num = lambda * ba - mu * ca;
    const double denom = dot(c, ba);
    if (std::abs(denom) < fk::rootVSmall()) return fk::great();
    return mag(0.5 * (a + num / denom));
}
double tetQuality(V a, V b, V c, V d) {
    const double r = std::min(tetCircumRadius(a, b, c, d), fk::great());
    // OpenFOAM 13 writes the normalisation as (8/27)*sqrt(3) (round-off).
    if (foundationGeometry())
        return tetMag(a, b, c, d) / ((8.0 / 27.0) * std::sqrt(3.0) * (r * r * r) + fk::rootVSmall());
    return tetMag(a, b, c, d) / (8.0 / (9.0 * std::sqrt(3.0)) * (r * r * r) + fk::rootVSmall());
}

// face::centre / face::areaNormal (the pyramid check uses these, not the
// mesh's face geometry).
V faceCentre(const PolyMesh& m, label f) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    auto p = [&](label i) { return v3(m.points[static_cast<std::size_t>(v[i])]); };
    if (n == 3) return (1.0 / 3.0) * (p(0) + p(1) + p(2));
    V cp{0, 0, 0};
    for (label i = 0; i < n; ++i) cp = cp + p(i);
    cp = cp / static_cast<double>(n);
    if (foundationGeometry()) {
        // OpenFOAM 13 face::areaAndCentre.
        V sA{0, 0, 0};
        for (label i = 0; i < n; ++i) sA = sA + cross(p((i + 1) % n) - p(i), cp - p(i));
        const double mA = mag(sA);
        const V hat = mA > 0 ? sA / mA : V{0, 0, 0};
        double sumAn = 0;
        V sumAnc{0, 0, 0};
        for (label i = 0; i < n; ++i) {
            const V next = p((i + 1) % n);
            const double an = dot(cross(next - p(i), cp - p(i)), hat);
            sumAn += an;
            sumAnc = sumAnc + an * (p(i) + next + cp);
        }
        return sumAn > fk::vSmall() ? (1.0 / 3.0) * sumAnc / sumAn : cp;
    }
    double sumA = 0;
    V sumAc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const V next = p((i + 1) % n);
        const V ttc = p(i) + next + cp;
        const double ta = mag(cross(p(i) - cp, next - cp));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    return sumA > fk::vSmall() ? sumAc / (3.0 * sumA) : cp;
}
V faceAreaNormal(const PolyMesh& m, label f) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    auto p = [&](label i) { return v3(m.points[static_cast<std::size_t>(v[i])]); };
    if (n == 3) return triAreaNormal(p(0), p(1), p(2));
    V cp{0, 0, 0};
    for (label i = 0; i < n; ++i) cp = cp + p(i);
    cp = cp / static_cast<double>(n);
    V s{0, 0, 0};
    if (foundationGeometry()) {
        // OpenFOAM 13 face::area: halved after summing.
        for (label i = 0; i < n; ++i) s = s + cross(p(i < n - 1 ? i + 1 : 0) - p(i), cp - p(i));
        return 0.5 * s;
    }
    for (label i = 0; i < n; ++i) s = s + triAreaNormal(p(i), p(i < n - 1 ? i + 1 : 0), cp);
    return s;
}
double pyramidMag(const PolyMesh& m, label f, V apex) {
    return (1.0 / 3.0) * dot(faceAreaNormal(m, f), apex - faceCentre(m, f));
}

// polyMeshTetDecomposition::minQuality
double minQualityTets(const PolyMesh& m, V cC, label f, bool isOwner, label base) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    auto p = [&](label i) { return v3(m.points[static_cast<std::size_t>(v[i])]); };
    const V basePt = p(base);
    double q = fk::vGreat();
    for (label t = 1; t < n - 1; ++t) {
        const label a = (t + base) % n, b = (a + 1) % n;
        const V pA = isOwner ? p(a) : p(b), pB = isOwner ? p(b) : p(a);
        q = std::min(q, tetQuality(cC, basePt, pA, pB));
    }
    return q;
}

label findSharedBasePoint(const PolyMesh& m, const MeshGeometry& g, label f, V nCc, double tol) {
    const V oCc = v3(g.cellCentres[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])]);
    for (label b = 0; b < m.faceSize(f); ++b) {
        double q = minQualityTets(m, oCc, f, true, b);
        q = std::min(q, minQualityTets(m, nCc, f, false, b));
        if (q > tol) return b;
    }
    return -1;
}
label findBasePoint(const PolyMesh& m, const MeshGeometry& g, label f, double tol) {
    const V cC = v3(g.cellCentres[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])]);
    for (label b = 0; b < m.faceSize(f); ++b)
        if (minQualityTets(m, cC, f, true, b) > tol) return b;
    return -1;
}

// checkFaceTet: (p0, p1, a, b) per face edge, true when one is below tol.
bool faceTetBad(const PolyMesh& m, double minQ, label f, V a, V b) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    for (label i = 0; i < n; ++i) {
        const V p0 = v3(m.points[static_cast<std::size_t>(v[i])]);
        const V p1 = v3(m.points[static_cast<std::size_t>(v[(i + 1) % n])]);
        if (tetQuality(p0, p1, a, b) < minQ) return true;
    }
    return false;
}

double faceSkewness(const PolyMesh& m, const MeshGeometry& g, label f, V ownCc, V neiCc) {
    const V fc = v3(g.faceCentres[static_cast<std::size_t>(f)]), fa = v3(g.faceAreas[static_cast<std::size_t>(f)]);
    const V Cpf = fc - ownCc;
    const V d = neiCc - ownCc;
    const V sv = Cpf - (dot(fa, Cpf) / (dot(fa, d) + fk::rootVSmall())) * d;
    const V svHat = sv / (mag(sv) + fk::rootVSmall());
    double fd = 0.2 * mag(d) + fk::rootVSmall();
    for (label i = 0; i < m.faceSize(f); ++i)
        fd = std::max(fd, std::abs(dot(svHat, v3(m.points[static_cast<std::size_t>(m.face(f)[i])]) - fc)));
    return mag(sv) / fd;
}
double boundaryFaceSkewness(const PolyMesh& m, const MeshGeometry& g, label f, V ownCc) {
    const V fc = v3(g.faceCentres[static_cast<std::size_t>(f)]), fa = v3(g.faceAreas[static_cast<std::size_t>(f)]);
    const V Cpf = fc - ownCc;
    const V normal = normalised(fa);
    const V d = dot(normal, Cpf) * normal;
    const V sv = Cpf - (dot(fa, Cpf) / (dot(fa, d) + fk::rootVSmall())) * d;
    const V svHat = sv / (mag(sv) + fk::rootVSmall());
    double fd = 0.4 * mag(d) + fk::rootVSmall();
    for (label i = 0; i < m.faceSize(f); ++i)
        fd = std::max(fd, std::abs(dot(svHat, v3(m.points[static_cast<std::size_t>(m.face(f)[i])]) - fc)));
    return mag(sv) / fd;
}

}  // namespace

Controls readControls(const io::Dictionary& dict, bool of13) {
    Controls c;
    // Looked up here, then in the parent dictionaries.
    auto find = [&](const char* k) -> const io::Dictionary* {
        for (const io::Dictionary* d = &dict; d; d = d->parent())
            if (d->found(k)) return d;
        return nullptr;
    };
    auto get = [&](const char* k) {
        const io::Dictionary* d = find(k);
        if (!d) throw std::runtime_error(std::string("Entry '") + k + "' not found in dictionary " + dict.path());
        return d->get<double>(k);
    };
    c.maxNonOrtho = get("maxNonOrtho");
    c.minVol = get("minVol");
    // (VELA_QUALITY_ABSOLUTE_MINVOL: the gates' must-fail control)
    c.relativeMinVol = of13 && !std::getenv("VELA_QUALITY_ABSOLUTE_MINVOL");
    c.minTetQuality = get("minTetQuality");
    c.maxConcave = get("maxConcave");
    c.minArea = of13 ? -1 : get("minArea");
    c.maxIntSkew = get("maxInternalSkewness");
    c.maxBounSkew = get("maxBoundarySkewness");
    c.minWeight = get("minFaceWeight");
    c.minVolRatio = get("minVolRatio");
    c.minTwist = get("minTwist");
    c.minTriangleTwist = of13 ? -1 : get("minTriangleTwist");
    c.minFaceFlatness = find("minFaceFlatness") ? get("minFaceFlatness") : -1;
    c.minDet = get("minDeterminant");
    return c;
}

std::vector<std::vector<label>> cellFaces(const PolyMesh& mesh) {
    // Each cell's faces in face order, owned faces first: gathered into
    // one flat list, then copied into the per-cell lists on several
    // threads (the allocations dominate; their order does not matter).
    const std::size_t nC = static_cast<std::size_t>(mesh.nCells);
    const std::size_t nF = static_cast<std::size_t>(mesh.nFaces());
    const std::size_t nI = static_cast<std::size_t>(mesh.nInternalFaces());
    std::vector<std::size_t> start(nC + 1, 0);
    for (std::size_t f = 0; f < nF; ++f) ++start[static_cast<std::size_t>(mesh.owner[f]) + 1];
    for (std::size_t f = 0; f < nI; ++f) ++start[static_cast<std::size_t>(mesh.neighbour[f]) + 1];
    for (std::size_t c = 0; c < nC; ++c) start[c + 1] += start[c];
    std::vector<label> flat(start[nC]);
    {
        std::vector<std::size_t> fill(start.begin(), start.end() - 1);
        for (std::size_t f = 0; f < nF; ++f)
            flat[fill[static_cast<std::size_t>(mesh.owner[f])]++] = static_cast<label>(f);
        for (std::size_t f = 0; f < nI; ++f)
            flat[fill[static_cast<std::size_t>(mesh.neighbour[f])]++] = static_cast<label>(f);
    }
    std::vector<std::vector<label>> cells(nC);
    hostParallelFor(static_cast<label>(nC), [&](label c) {
        const std::size_t i = static_cast<std::size_t>(c);
        cells[i].assign(flat.begin() + static_cast<std::ptrdiff_t>(start[i]),
                        flat.begin() + static_cast<std::ptrdiff_t>(start[i + 1]));
    });
    return cells;
}

label checkMesh(const PolyMesh& m, const MeshGeometry& g, const std::vector<std::vector<label>>& cells,
                const Controls& c, const std::vector<label>& checkFaces,
                const std::vector<std::pair<label, label>>& baffles, std::vector<char>& wrong, std::string& log,
                std::vector<label>* insertOrder, bool leftAligned, const CoupledFaces* coupled) {
    if (insertOrder) insertOrder->clear();
    wrong.assign(static_cast<std::size_t>(m.nFaces()), 0);
    const label nInt = m.nInternalFaces();
    auto own = [&](label f) { return m.owner[static_cast<std::size_t>(f)]; };
    auto nei = [&](label f) { return m.neighbour[static_cast<std::size_t>(f)]; };
    auto cc = [&](label cell) { return v3(g.cellCentres[static_cast<std::size_t>(cell)]); };
    auto fa = [&](label f) { return v3(g.faceAreas[static_cast<std::size_t>(f)]); };
    auto fcen = [&](label f) { return v3(g.faceCentres[static_cast<std::size_t>(f)]); };
    auto pt = [&](label p) { return v3(m.points[static_cast<std::size_t>(p)]); };
    auto isCoupled = [&](label f) { return coupled && f >= nInt && coupled->is(f); };
    auto ncc = [&](label f) { return v3(coupled->neiCc[static_cast<std::size_t>(f)]); };
    label nWrong = 0;
    auto insert = [&](label f) {
        if (!wrong[static_cast<std::size_t>(f)]) {
            wrong[static_cast<std::size_t>(f)] = 1;
            if (insertOrder) insertOrder->push_back(f);
            ++nWrong;
        }
    };
    std::ostringstream os;
    os << std::left;
    // Numbers as OpenFOAM's Info prints them (6 significant digits).
    auto num = [leftAligned](double v, int w) {
        std::ostringstream s;
        if (leftAligned) s << std::left;
        s << std::setw(w) << v;
        return s.str();
    };
    os << "Checking faces in error :\n";
    label nReported = 0;
    auto report = [&](const std::string& head, const std::string& tail) {
        os << head << tail << (c.sum ? c.sum(nWrong - nReported) : nWrong - nReported) << "\n";
        nReported = nWrong;
    };
    // A check over checkFaces: bad(f) evaluated on several threads, the
    // faces inserted in checkFaces order (insertOrder stays as serial).
    std::vector<char> hit;
    auto markFaces = [&](const auto& bad) {
        const label n = static_cast<label>(checkFaces.size());
        hit.assign(checkFaces.size(), 0);
        hostParallelFor(n, [&](label i) {
            hit[static_cast<std::size_t>(i)] = bad(checkFaces[static_cast<std::size_t>(i)]) ? 1 : 0;
        });
        for (std::size_t i = 0; i < checkFaces.size(); ++i)
            if (hit[i]) insert(checkFaces[i]);
    };

    if (c.maxNonOrtho < 180.0 - fk::small()) {
        const double thr = std::cos(degToRad(c.maxNonOrtho));
        auto bad = [&](V s, V d) { return dot(d, s) / (mag(d) * mag(s) + fk::vSmall()) < thr; };
        markFaces([&](label f) {
            if (f < nInt) return bad(fa(f), cc(nei(f)) - cc(own(f)));
            if (isCoupled(f)) return bad(fa(f), ncc(f) - cc(own(f)));
            return false;
        });
        for (const auto& [f0, f1] : baffles)
            if (bad(fa(f0), cc(own(f1)) - cc(own(f0)))) insert(f0);
        report("    non-orthogonality > " + num(c.maxNonOrtho, 3), " degrees                        : ");
    }
    if (c.minVol > -fk::great()) {
        // (OpenFOAM 13/14: minVol*pow3(mesh.bounds().minDim()))
        double minVol = c.minVol;
        if (c.relativeMinVol) {
            double lo[3] = {fk::great(), fk::great(), fk::great()}, hi[3] = {-fk::great(), -fk::great(), -fk::great()};
            for (const auto& q : m.points) {
                const V p = v3(q);
                lo[0] = std::min(lo[0], p.x), lo[1] = std::min(lo[1], p.y), lo[2] = std::min(lo[2], p.z);
                hi[0] = std::max(hi[0], p.x), hi[1] = std::max(hi[1], p.y), hi[2] = std::max(hi[2], p.z);
            }
            double minDim = fk::great();
            for (int k = 0; k < 3; ++k) {
                if (c.gmax) lo[k] = -c.gmax(-lo[k]), hi[k] = c.gmax(hi[k]);
                minDim = std::min(minDim, hi[k] - lo[k]);
            }
            minVol *= minDim * minDim * minDim;
        }
        markFaces([&](label f) {
            return pyramidMag(m, f, cc(own(f))) > -minVol || (f < nInt && pyramidMag(m, f, cc(nei(f))) < minVol);
        });
        for (const auto& [f0, f1] : baffles) {
            if (pyramidMag(m, f0, cc(own(f0))) > -minVol) insert(f0);
            if (pyramidMag(m, f0, cc(own(f1))) < minVol) insert(f0);
        }
        report("    faces with face pyramid volume < " + num(c.minVol, 5), "                 : ");
    }
    if (c.minTetQuality > -fk::great()) {
        markFaces([&](label f) {
            // OpenFOAM passes the owner centre as the "face centre" here.
            if (faceTetBad(m, c.minTetQuality, f, cc(own(f)), fcen(f))) return true;
            if (f < nInt)
                return faceTetBad(m, c.minTetQuality, f, fcen(f), cc(nei(f))) ||
                       findSharedBasePoint(m, g, f, cc(nei(f)), c.minTetQuality) == -1;
            if (isCoupled(f)) return findSharedBasePoint(m, g, f, ncc(f), c.minTetQuality) == -1;
            return findBasePoint(m, g, f, c.minTetQuality) == -1;
        });
        for (const auto& [f0, f1] : baffles) {
            if (faceTetBad(m, c.minTetQuality, f0, cc(own(f0)), fcen(f0))) insert(f0);
            if (faceTetBad(m, c.minTetQuality, f0, fcen(f0), cc(own(f1)))) insert(f0);
            if (findSharedBasePoint(m, g, f0, cc(own(f1)), c.minTetQuality) == -1) insert(f0);
        }
        report("    faces with face-decomposition tet quality < " + num(c.minTetQuality, 5), "      : ");
    }
    if (c.maxConcave < 180.0 - fk::small()) {
        const double maxSin = std::sin(degToRad(c.maxConcave));
        markFaces([&](label f) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            const V faceNormal = normalised(fa(f));
            V ePrev = pt(v[0]) - pt(v[n - 1]);
            double magEPrev = mag(ePrev);
            ePrev = ePrev / (magEPrev + fk::vSmall());
            for (label i = 0; i < n; ++i) {
                V e10 = pt(v[(i + 1) % n]) - pt(v[i]);
                const double magE10 = mag(e10);
                e10 = e10 / (magE10 + fk::vSmall());
                if (magEPrev > fk::small() && magE10 > fk::small()) {
                    V edgeNormal = cross(ePrev, e10);
                    const double magEdgeNormal = mag(edgeNormal);
                    if (!(magEdgeNormal < maxSin)) {
                        edgeNormal = edgeNormal / magEdgeNormal;
                        if (dot(edgeNormal, faceNormal) < fk::small()) return true;
                    }
                }
                ePrev = e10;
                magEPrev = magE10;
            }
            return false;
        });
        report("    faces with concavity > " + num(c.maxConcave, 3), " degrees                     : ");
    }
    if (c.minArea > -fk::small()) {
        markFaces([&](label f) { return mag(fa(f)) < c.minArea; });
        report("    faces with area < " + num(c.minArea, 5), " m^2                            : ");
    }
    if (c.maxIntSkew > 0 || c.maxBounSkew > 0) {
        markFaces([&](label f) {
            if (f < nInt) return faceSkewness(m, g, f, cc(own(f)), cc(nei(f))) > c.maxIntSkew;
            if (isCoupled(f)) return faceSkewness(m, g, f, cc(own(f)), ncc(f)) > c.maxIntSkew;
            return boundaryFaceSkewness(m, g, f, cc(own(f))) > c.maxBounSkew;
        });
        for (const auto& [f0, f1] : baffles)
            if (faceSkewness(m, g, f0, cc(own(f0)), cc(own(f1))) > c.maxIntSkew) insert(f0);
        os << "    faces with skewness > " << num(c.maxIntSkew, 3) << " (internal) or " << num(c.maxBounSkew, 3)
           << " (boundary) : " << (c.sum ? c.sum(nWrong - nReported) : nWrong - nReported) << "\n";
        nReported = nWrong;
    }
    if (c.minWeight >= 0 && c.minWeight < 1) {
        auto bad = [&](label f, V ownC, V neiC) {
            const V fc = fcen(f), a = fa(f);
            const double dOwn = std::abs(dot(a, fc - ownC));
            const double dNei = std::abs(dot(a, neiC - fc));
            const double w = std::min(dNei, dOwn) / (dNei + dOwn + fk::vSmall());
            return w < c.minWeight;
        };
        markFaces([&](label f) {
            if (f < nInt) return bad(f, cc(own(f)), cc(nei(f)));
            if (isCoupled(f)) return bad(f, cc(own(f)), ncc(f));
            return false;
        });
        for (const auto& [f0, f1] : baffles)
            if (bad(f0, cc(own(f0)), cc(own(f1)))) insert(f0);
        report("    faces with interpolation weights (0..1)  < " + num(c.minWeight, 5), "       : ");
    }
    if (c.minVolRatio >= 0) {
        auto vol = [&](label cell) { return std::abs(g.cellVolumes[static_cast<std::size_t>(cell)]); };
        auto bad = [&](double a, double b) { return std::min(a, b) / (std::max(a, b) + fk::vSmall()) < c.minVolRatio; };
        markFaces([&](label f) {
            if (f < nInt) return bad(vol(own(f)), vol(nei(f)));
            if (isCoupled(f)) return bad(vol(own(f)), std::abs(coupled->neiVol[static_cast<std::size_t>(f)]));
            return false;
        });
        for (const auto& [f0, f1] : baffles)
            if (bad(vol(own(f0)), vol(own(f1)))) insert(f0);
        report("    faces with volume ratio of neighbour cells < " + num(c.minVolRatio, 5), "     : ");
    }
    if (c.minTwist > -1) {
        markFaces([&](label f) {
            const label n = m.faceSize(f);
            if (n <= 3) return false;
            const V nf = f < nInt       ? normalised(cc(nei(f)) - cc(own(f)))
                         : isCoupled(f) ? normalised(ncc(f) - cc(own(f)))
                                        : normalised(fcen(f) - cc(own(f)));
            if (nf.x == 0 && nf.y == 0 && nf.z == 0) return false;
            const label* v = m.face(f);
            for (label i = 0; i < n; ++i) {
                const V tri = triAreaNormal(pt(v[i]), pt(v[(i + 1) % n]), fcen(f));
                const double magTri = mag(tri);
                if (magTri > fk::vSmall() && dot(nf, tri / magTri) < c.minTwist) return true;
            }
            return false;
        });
        report("    faces with face twist < " + num(c.minTwist, 5), "                          : ");
    }
    if (c.minTriangleTwist > -1) {
        markFaces([&](label f) {
            const label n = m.faceSize(f);
            if (n <= 3) return false;
            const label* v = m.face(f);
            const V fc = fcen(f);
            label start = -1;
            V prevN{0, 0, 0};
            for (label i = 0; i < n; ++i) {
                prevN = triAreaNormal(pt(v[i]), pt(v[(i + 1) % n]), fc);
                const double magTri = mag(prevN);
                if (magTri > fk::vSmall()) {
                    start = i;
                    prevN = prevN / magTri;
                    break;
                }
            }
            if (start == -1) return false;
            label i = start;
            do {
                i = (i + 1) % n;
                V triN = triAreaNormal(pt(v[i]), pt(v[(i + 1) % n]), fc);
                const double magTri = mag(triN);
                if (magTri > fk::vSmall()) {
                    triN = triN / magTri;
                    if (dot(prevN, triN) < c.minTriangleTwist) return true;
                    prevN = triN;
                } else if (c.minTriangleTwist > 0) {
                    return true;
                }
            } while (i != start);
            return false;
        });
        report("    faces with triangle twist < " + num(c.minTriangleTwist, 5), "                      : ");
    }
    if (c.minFaceFlatness > -fk::small()) {
        markFaces([&](label f) {
            const label n = m.faceSize(f);
            if (n <= 3) return false;
            const label* v = m.face(f);
            double sumArea = 0;
            for (label i = 0; i < n; ++i) sumArea += mag(triAreaNormal(pt(v[i]), pt(v[(i + 1) % n]), fcen(f)));
            return sumArea / mag(fa(f)) < c.minFaceFlatness;
        });
        report("    faces with flatness < " + num(c.minFaceFlatness, 5), "                      : ");
    }
    if (c.minDet > -1) {
        std::vector<char> affected(static_cast<std::size_t>(m.nCells), 0);
        for (label f : checkFaces) {
            affected[static_cast<std::size_t>(own(f))] = 1;
            if (f < nInt) affected[static_cast<std::size_t>(nei(f))] = 1;
        }
        std::vector<char> badCell(static_cast<std::size_t>(m.nCells), 0);
        hostParallelFor(m.nCells, [&](label cell) {
            if (!affected[static_cast<std::size_t>(cell)]) return;
            double t[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
            double magAreaSum = 0;
            for (label f : cells[static_cast<std::size_t>(cell)]) {
                const V a = fa(f);
                const double magArea = mag(a);
                magAreaSum += magArea;
                const V b = a / (magArea + fk::vSmall());
                const double av[3] = {a.x, a.y, a.z}, bv[3] = {b.x, b.y, b.z};
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) t[3 * i + j] += av[i] * bv[j];
            }
            for (double& x : t) x /= (magAreaSum + fk::vSmall());
            const double det = t[0] * t[4] * t[8] + t[1] * t[5] * t[6] + t[2] * t[3] * t[7] - t[0] * t[5] * t[7] -
                               t[1] * t[3] * t[8] - t[2] * t[4] * t[6];
            const double scaledDet = det / 0.037037037037037;
            if (scaledDet < c.minDet) badCell[static_cast<std::size_t>(cell)] = 1;
        });
        for (label cell = 0; cell < m.nCells; ++cell)
            if (badCell[static_cast<std::size_t>(cell)])
                for (label f : cells[static_cast<std::size_t>(cell)]) insert(f);
        report("    faces on cells with determinant < " + num(c.minDet, 5), "                : ");
    }
    log = os.str();
    return nWrong;
}

std::vector<label> faceBasePoints(const PolyMesh& m, const MeshGeometry& g) {
    const double tol = fk::small() * fk::small();
    std::vector<label> base(static_cast<std::size_t>(m.nFaces()), -1);
    for (label f = 0; f < m.nFaces(); ++f)
        base[static_cast<std::size_t>(f)] =
            f < m.nInternalFaces()
                ? findSharedBasePoint(
                      m, g, f, v3(g.cellCentres[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])]),
                      tol)
                : findBasePoint(m, g, f, tol);
    return base;
}

std::vector<label> faceBasePoints(const PolyMesh& m, const MeshGeometry& g, const std::vector<char>& coupled,
                                  const std::vector<Vec3>& nbrCc) {
    const double tol = fk::small() * fk::small();
    std::vector<label> base = faceBasePoints(m, g);
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
        const std::size_t b = static_cast<std::size_t>(f - m.nInternalFaces());
        if (coupled[b]) base[static_cast<std::size_t>(f)] = findSharedBasePoint(m, g, f, v3(nbrCc[b]), tol);
    }
    return base;
}

bool pointInCell(const PolyMesh& m, const std::vector<std::vector<label>>& cells, const std::vector<label>& basePts,
                 label cell, const Vec3& p0) {
    const V p = v3(p0);
    for (label f : cells[static_cast<std::size_t>(cell)]) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        label b = basePts[static_cast<std::size_t>(f)];
        if (b < 0) b = 0;
        for (label t = 1; t < n - 1; ++t) {
            label a = (t + b) % n, o = (a + 1) % n;
            if (m.owner[static_cast<std::size_t>(f)] != cell) std::swap(a, o);
            const V A = v3(m.points[static_cast<std::size_t>(v[b])]);
            const V B = v3(m.points[static_cast<std::size_t>(v[a])]);
            const V C = v3(m.points[static_cast<std::size_t>(v[o])]);
            if (dot(triAreaNormal(A, B, C), p - triCentre(A, B, C)) > 0) return false;
        }
    }
    return true;
}

bool pointInCellTets(const PolyMesh& m, const MeshGeometry& g, const std::vector<std::vector<label>>& cells,
                     const std::vector<label>& basePts, label cell, const Vec3& p0, double small) {
    const V pt = v3(p0);
    const V a = v3(g.cellCentres[static_cast<std::size_t>(cell)]);
    auto outside = [&](const V& base, const V& x, const V& y, const V& z) {
        V n = triAreaNormal(x, y, z);
        n = n / (std::sqrt(dot(n, n)) + 1e-300);
        return dot(pt - base, n) > small;
    };
    for (label f : cells[static_cast<std::size_t>(cell)]) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        label base = basePts[static_cast<std::size_t>(f)];
        if (base < 0) base = 0;
        for (label t = 1; t < n - 1; ++t) {
            label fp = (t + base) % n, op = (fp + 1) % n;
            if (m.owner[static_cast<std::size_t>(f)] != cell) std::swap(fp, op);
            const V b = v3(m.points[static_cast<std::size_t>(v[base])]);
            const V c = v3(m.points[static_cast<std::size_t>(v[fp])]);
            const V d = v3(m.points[static_cast<std::size_t>(v[op])]);
            // tetrahedron::inside: Sa(b,c,d)@b, Sb(a,d,c)@c, Sc(a,b,d)@b, Sd(a,c,b)@b
            if (outside(b, b, c, d) || outside(c, a, d, c) || outside(b, a, b, d) || outside(b, a, c, b)) continue;
            return true;
        }
    }
    return false;
}

label findCell(const PolyMesh& m, const MeshGeometry& g, const std::vector<std::vector<label>>& cells,
               const std::vector<label>& basePts, const Vec3& p0) {
    if (m.nCells == 0) return -1;
    const V p = v3(p0);
    auto inCell = [&](label cell) {
        for (label f : cells[static_cast<std::size_t>(cell)]) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            label b = basePts[static_cast<std::size_t>(f)];
            if (b < 0) b = 0;
            for (label t = 1; t < n - 1; ++t) {
                label a = (t + b) % n, o = (a + 1) % n;
                if (m.owner[static_cast<std::size_t>(f)] != cell) std::swap(a, o);
                const V A = v3(m.points[static_cast<std::size_t>(v[b])]);
                const V B = v3(m.points[static_cast<std::size_t>(v[a])]);
                const V C = v3(m.points[static_cast<std::size_t>(v[o])]);
                if (dot(triAreaNormal(A, B, C), p - triCentre(A, B, C)) > 0) return false;
            }
        }
        return true;
    };
    label nearest = 0;
    auto d2 = [&](label cell) {
        const V d = v3(g.cellCentres[static_cast<std::size_t>(cell)]) - p;
        return dot(d, d);
    };
    double best = d2(0);
    for (label cell = 1; cell < m.nCells; ++cell) {
        const double d = d2(cell);
        if (d < best) {
            best = d;
            nearest = cell;
        }
    }
    if (inCell(nearest)) return nearest;
    for (label cell = 0; cell < m.nCells; ++cell)
        if (inCell(cell)) return cell;
    return -1;
}

double tetQualityOf(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    return tetQuality(v3(a), v3(b), v3(c), v3(d));
}

// fvSchemes geometry highAspectRatio (OpenFOAM v2006 and later,
// highAspectRatioFvGeometryScheme): the face and cell centres blended
// towards averages (face: edge-length-weighted edge midpoints, triangles
// their centroid; cell: face-area-weighted face averages, empty and wedge
// faces left out) by a weight from the cell aspect ratio (2 max|Cf - C| /
// (V / mean|Sf|), with the basic geometry), 0 at minAspect to 1 at
// maxAspect; a face takes the larger weight of its cells. Areas and
// volumes stay.
void highAspectRatioGeometry(const PolyMesh& mesh, MeshGeometry& geo, scalar minAspect, scalar maxAspect,
                             const std::string& tool) {
    // OpenFOAM ROOTVSMALL, VSMALL, SMALL of the precision.
    constexpr scalar rootVSmall = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);
    constexpr scalar vSmall = sizeof(scalar) == 8 ? scalar(1e-300) : scalar(1e-37);
    constexpr scalar small = sizeof(scalar) == 8 ? scalar(1e-15) : scalar(1e-6);
    const label nCells = mesh.nCells, nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
    for (const Patch& p : mesh.patches)
        if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicSlip" ||
            p.type == "cyclicPeriodicAMI" || p.type == "processor" || p.type == "processorCyclic" ||
            p.type == "nonConformalCyclic" || p.type == "overset")
            io::refuse(tool, "fvSchemes geometry highAspectRatio with coupled patch " + p.name);
    auto mag = [](const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); };
    // Aspect ratio (cellAspectRatio), each cell's faces as cells() has them
    // (owned faces, then the neighbour ones).
    std::vector<scalar> sumA(static_cast<std::size_t>(nCells), scalar(0)),
        maxMag(static_cast<std::size_t>(nCells), scalar(0));
    std::vector<label> nCellFaces(static_cast<std::size_t>(nCells), 0);
    auto addFace = [&](label c, label f) {
        sumA[c] += mag(geo.faceAreas[f]);
        const Vec3 d = geo.faceCentres[f] - geo.cellCentres[c];
        maxMag[c] = std::max(maxMag[c], d.x * d.x + d.y * d.y + d.z * d.z);
        ++nCellFaces[c];
    };
    for (label f = 0; f < nFaces; ++f) addFace(mesh.owner[f], f);
    for (label f = 0; f < nInt; ++f) addFace(mesh.neighbour[f], f);
    scalar delta = maxAspect - minAspect;
    if (delta < rootVSmall) delta = small;
    std::vector<scalar> cellWeight(static_cast<std::size_t>(nCells));
    for (label c = 0; c < nCells; ++c) {
        scalar ar = 1;
        const scalar a = sumA[c] / static_cast<scalar>(nCellFaces[c]);
        if (a > rootVSmall) {
            const scalar length = geo.cellVolumes[c] / a;
            if (length > rootVSmall) ar = scalar(2) * std::sqrt(maxMag[c]) / length;
        }
        cellWeight[c] = std::min(std::max((ar - minAspect) / delta, scalar(0)), scalar(1));
    }
    std::vector<scalar> faceWeight(static_cast<std::size_t>(nFaces));
    for (label f = 0; f < nFaces; ++f)
        faceWeight[f] =
            f < nInt ? std::max(cellWeight[mesh.owner[f]], cellWeight[mesh.neighbour[f]]) : cellWeight[mesh.owner[f]];
    // Average face centres.
    std::vector<Vec3> avgFc(static_cast<std::size_t>(nFaces));
    for (label f = 0; f < nFaces; ++f) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        const auto& P = mesh.points;
        if (n == 3) {
            const Vec3 s3 = P[v[0]] + P[v[1]] + P[v[2]];
            avgFc[f] = {(scalar(1) / scalar(3)) * s3.x, (scalar(1) / scalar(3)) * s3.y, (scalar(1) / scalar(3)) * s3.z};
            continue;
        }
        scalar sA = 0;
        Vec3 sAc{0, 0, 0};
        for (label k = 0; k < n; ++k) {
            const Vec3& a = P[v[k]];
            const Vec3& b = P[v[k == n - 1 ? 0 : k + 1]];
            const Vec3 ab = a + b;
            const Vec3 mid{scalar(0.5) * ab.x, scalar(0.5) * ab.y, scalar(0.5) * ab.z};
            const scalar len = mag(b - a);
            sAc = sAc + Vec3{len * mid.x, len * mid.y, len * mid.z};
            sA += len;
        }
        if (sA >= rootVSmall) {
            avgFc[f] = {sAc.x / sA, sAc.y / sA, sAc.z / sA};
        } else {
            Vec3 sum{0, 0, 0};
            for (label k = 0; k < n; ++k) sum = sum + P[v[k]];
            avgFc[f] = {sum.x / static_cast<scalar>(n), sum.y / static_cast<scalar>(n), sum.z / static_cast<scalar>(n)};
        }
    }
    // Average cell centres.
    std::vector<Vec3> avgCc(static_cast<std::size_t>(nCells), Vec3{0, 0, 0});
    std::vector<scalar> w(static_cast<std::size_t>(nCells), scalar(0));
    auto addCell = [&](label c, label f) {
        const scalar m = mag(geo.faceAreas[f]);
        avgCc[c] = avgCc[c] + Vec3{m * avgFc[f].x, m * avgFc[f].y, m * avgFc[f].z};
        w[c] += m;
    };
    for (label f = 0; f < nInt; ++f) {
        addCell(mesh.owner[f], f);
        addCell(mesh.neighbour[f], f);
    }
    for (const Patch& p : mesh.patches) {
        if (p.type == "empty" || p.type == "wedge") continue;
        for (label f = p.start; f < p.start + p.size; ++f) addCell(mesh.owner[f], f);
    }
    for (label c = 0; c < nCells; ++c)
        if (std::abs(w[c]) > vSmall) avgCc[c] = {avgCc[c].x / w[c], avgCc[c].y / w[c], avgCc[c].z / w[c]};
    auto blend = [](scalar wt, const Vec3& a, const Vec3& b) {
        const scalar u = scalar(1) - wt;
        return Vec3{u * a.x + wt * b.x, u * a.y + wt * b.y, u * a.z + wt * b.z};
    };
    for (label f = 0; f < nFaces; ++f) geo.faceCentres[f] = blend(faceWeight[f], geo.faceCentres[f], avgFc[f]);
    for (label c = 0; c < nCells; ++c) geo.cellCentres[c] = blend(cellWeight[c], geo.cellCentres[c], avgCc[c]);
}

}  // namespace vela::utilities::quality
