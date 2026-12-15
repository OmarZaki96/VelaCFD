// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/coupling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_map>

#include "vela/io/notices.hpp"

namespace vela {

namespace {

constexpr scalar pi = 3.14159265358979323846;

Tensor identity() { return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1); }

scalar maxDiff(const Tensor& a, const Tensor& b) {
    scalar m = 0;
    for (int k = 0; k < 9; ++k) m = std::max(m, std::abs(a[k] - b[k]));
    return m;
}

// Tensor whose rows are a, b, c (OpenFOAM tensor(vector, vector, vector)).
Tensor rows(const Vec3& a, const Vec3& b, const Vec3& c) { return Tensor(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z); }

Tensor mul(const Tensor& A, const Tensor& B) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += A[3 * i + k] * B[3 * k + j];
            r[3 * i + j] = s;
        }
    return r;
}

Vec3 normalised(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : v;
}

// (Cf - centre) ^ axis of the patch face furthest from the axis (OpenFOAM
// cyclicPolyPatch::findFaceMaxRadius).
Vec3 faceNormalMaxRadius(const MeshGeometry& g, const Patch& p, const Vec3& centre, const Vec3& axis) {
    Vec3 best{};
    scalar bestR = -1;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 n = cross(g.faceCentres[p.start + i] - centre, axis);
        const scalar r = magSqr(n);
        if (r > bestR) {
            bestR = r;
            best = n;
        }
    }
    return best;
}

// Rotation taking the neighbour side onto this side (OpenFOAM forwardT),
// or identity for translational / collocated couplings. `isIdentity` tells
// which.
Tensor forwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                        bool& isIdentity) {
    const PatchCoupling& c = p.coupling;
    isIdentity = true;
    if (c.transform == "translational") return identity();
    if (c.transform == "rotational") {
        isIdentity = false;
        const Vec3 axis = normalised(c.rotationAxis);
        if (mag(axis) == 0) throw std::runtime_error("patch " + p.name + ": rotational transform without rotationAxis");
        if (p.type != "cyclic" && c.hasRotationAngle) {
            // cyclicAMIPolyPatch: both signs of the angle are tried and the
            // one that makes the transformed areas cancel is kept.
            const scalar ang = c.rotationAngle * pi / 180;
            const Tensor T = outer(axis, axis);
            const Tensor S(0, -axis.z, axis.y, axis.z, 0, -axis.x, -axis.y, axis.x, 0);
            const Tensor I = identity();
            const Tensor pos = T + std::cos(ang) * (I - T) + std::sin(ang) * S;
            const Tensor neg = T + std::cos(-ang) * (I - T) + std::sin(-ang) * S;
            Vec3 a0{}, a1p{}, a1n{};
            for (label i = 0; i < p.size; ++i) a0 += g.faceAreas[p.start + i];
            for (label i = 0; i < nbr.size; ++i) {
                a1p += dot(g.faceAreas[nbr.start + i], pos);
                a1n += dot(g.faceAreas[nbr.start + i], neg);
            }
            const Tensor revT = mag(a1p + a0) > mag(a1n + a0) ? neg : pos;
            return transpose(revT);
        }
        const Vec3 n0 = normalised(faceNormalMaxRadius(g, p, c.rotationCentre, axis));
        const Vec3 n1 = normalised(-faceNormalMaxRadius(g, nbr, c.rotationCentre, axis));
        const Tensor E0 = rows(axis, cross(n0, axis), n0);
        const Tensor E1 = rows(axis, cross(-n1, axis), -n1);
        const Tensor revT = mul(transpose(E1), E0);
        return transpose(revT);
    }
    if (p.type != "cyclic") return identity();  // AMI: collocated (OpenFOAM default)

    // cyclic with transform unknown/coincidentFullMatch/noOrdering: from the
    // face normals (coupledPolyPatch::calcTransformTensors). Opposed normals
    // mean a translation (or none); otherwise a single rotation.
    (void)mesh;
    Tensor R0 = identity();
    bool first = true;
    scalar dev = 0;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 nf = normalised(g.faceAreas[p.start + i]);
        const Vec3 nr = normalised(g.faceAreas[nbr.start + i]);
        const Tensor R = rotationOnto(-nr, nf);
        if (first) {
            R0 = R;
            first = false;
        } else {
            dev = std::max(dev, maxDiff(R, R0));
        }
    }
    if (dev > 1e-6) {
        io::refuse("cyclicNonuniformTransform",
                   "patch " + p.name +
                       ": the faces of this cyclic need different rotations; give transform "
                       "rotational with rotationAxis/rotationCentre, or translational");
    }
    if (maxDiff(R0, identity()) < 1e-10) return identity();
    isIdentity = false;
    return R0;
}

// --- AMI overlap areas ---------------------------------------------------

using Pt2 = std::array<double, 2>;
using Poly2 = std::vector<Pt2>;

double cross2(const Pt2& o, const Pt2& a, const Pt2& b) {
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

double area2(const Poly2& p) {
    double a = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const Pt2& u = p[i];
        const Pt2& v = p[(i + 1) % p.size()];
        a += u[0] * v[1] - v[0] * u[1];
    }
    return 0.5 * a;
}

// Sutherland-Hodgman: polygon `subject` clipped by the convex,
// counter-clockwise polygon `clip`.
Poly2 clipConvex(Poly2 subject, const Poly2& clip) {
    for (std::size_t e = 0; e < clip.size() && !subject.empty(); ++e) {
        const Pt2& a = clip[e];
        const Pt2& b = clip[(e + 1) % clip.size()];
        Poly2 in = std::move(subject);
        subject.clear();
        for (std::size_t i = 0; i < in.size(); ++i) {
            const Pt2& p = in[i];
            const Pt2& q = in[(i + 1) % in.size()];
            const double dp = cross2(a, b, p), dq = cross2(a, b, q);
            if (dp >= 0) subject.push_back(p);
            if ((dp >= 0) != (dq >= 0)) {
                const double t = dp / (dp - dq);
                subject.push_back({p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])});
            }
        }
    }
    return subject;
}

// Fan triangles of a planar polygon around its average point, each
// counter-clockwise.
std::vector<Poly2> fanTriangles(const Poly2& p) {
    Pt2 c{0, 0};
    for (const Pt2& q : p) {
        c[0] += q[0] / double(p.size());
        c[1] += q[1] / double(p.size());
    }
    std::vector<Poly2> t;
    for (std::size_t i = 0; i < p.size(); ++i) {
        Poly2 tri{c, p[i], p[(i + 1) % p.size()]};
        const double a = area2(tri);
        if (a < 0) std::swap(tri[1], tri[2]);
        if (a != 0) t.push_back(tri);
    }
    return t;
}

// Area of the overlap of two planar polygons projected onto the plane with
// unit normal n through o (the source face's plane); works for non-convex
// faces by intersecting their fan triangles pairwise.
double overlapArea(const std::vector<Vec3>& a, const std::vector<Vec3>& b, const Vec3& o, const Vec3& n) {
    Vec3 e1 = std::abs(n.x) < 0.9 ? cross(n, Vec3{1, 0, 0}) : cross(n, Vec3{0, 1, 0});
    e1 = e1 / mag(e1);
    const Vec3 e2 = cross(n, e1);
    auto project = [&](const std::vector<Vec3>& poly) {
        Poly2 r;
        for (const Vec3& x : poly) r.push_back({double(dot(x - o, e1)), double(dot(x - o, e2))});
        return r;
    };
    const std::vector<Poly2> ta = fanTriangles(project(a)), tb = fanTriangles(project(b));
    double s = 0;
    for (const Poly2& t : ta)
        for (const Poly2& u : tb) {
            const Poly2 c = clipConvex(t, u);
            if (c.size() >= 3) s += std::abs(area2(c));
        }
    return s;
}

// Unit normal of a polygon (its area vector, fanned around the vertex
// average, normalised).
Vec3 polygonNormal(const std::vector<Vec3>& p) {
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    c /= scalar(p.size());
    Vec3 a{0, 0, 0};
    for (std::size_t k = 0; k < p.size(); ++k) a += cross(p[(k + 1) % p.size()] - p[k], c - p[k]);
    const scalar m = mag(a);
    return m > 0 ? a / m : a;
}

struct Box {
    Vec3 lo, hi;
};

Box bounds(const std::vector<Vec3>& p) {
    Box b{p[0], p[0]};
    for (const Vec3& x : p) {
        b.lo = Vec3{std::min(b.lo.x, x.x), std::min(b.lo.y, x.y), std::min(b.lo.z, x.z)};
        b.hi = Vec3{std::max(b.hi.x, x.x), std::max(b.hi.y, x.y), std::max(b.hi.z, x.z)};
    }
    return b;
}

std::vector<Vec3> facePoints(const PolyMesh& m, label f) {
    std::vector<Vec3> p;
    for (label k = 0; k < m.faceSize(f); ++k) p.push_back(m.points[m.face(f)[k]]);
    return p;
}

// Edge neighbours of the faces of a patch (local face indices).
std::vector<std::vector<label>> patchFaceNeighbours(const PolyMesh& m, const Patch& p) {
    std::unordered_map<unsigned long long, std::vector<label>> edgeFaces;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const label n = m.faceSize(f);
        for (label k = 0; k < n; ++k) {
            label a = m.face(f)[k], b = m.face(f)[(k + 1) % n];
            if (a > b) std::swap(a, b);
            edgeFaces[(static_cast<unsigned long long>(a) << 32) | static_cast<unsigned long long>(b)].push_back(i);
        }
    }
    std::vector<std::vector<label>> nbr(static_cast<std::size_t>(p.size));
    for (const auto& e : edgeFaces)
        for (label a : e.second)
            for (label b : e.second)
                if (a != b) nbr[static_cast<std::size_t>(a)].push_back(b);
    for (auto& v : nbr) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }
    return nbr;
}

// A periodic image of the neighbour patch (cyclicPeriodicAMI): the
// transform of the periodic patch (OpenFOAM transformPosition: the rotation
// about the rotation centre, or minus the separation) applied k times, its
// inverse for k < 0. k = 0 is the patch itself.
struct PeriodicImage {
    int k = 0;
    bool rotational = false;
    Tensor R;
    Vec3 centre{0, 0, 0}, separation{0, 0, 0};
    Vec3 operator()(Vec3 x) const {
        for (int i = 0; i < std::abs(k); ++i) {
            if (rotational) {
                x = centre + (k > 0 ? dot(R, x - centre) : dot(transpose(R), x - centre));
            } else {
                x = k > 0 ? x - separation : x + separation;
            }
        }
        return x;
    }
    // The translation of the image (zero for a rotation).
    Vec3 shift() const { return rotational ? Vec3{0, 0, 0} : scalar(-k) * separation; }
};

// The overlaps of the faces of patch p with those of its neighbour nb (its
// points mapped to p's side by `toThisSide`, then by `image`): face i of
// p, face j of nb, and the area (OpenFOAM's face area intersection, which
// drops overlaps below 1e-6 of the face).
struct Overlap {
    label i, j;
    double area;
};

template <class Map>
std::vector<Overlap> amiOverlaps(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                                 const Map& toThisSide, const PeriodicImage& image) {
    // Neighbour faces on this side, binned on a uniform grid of about one
    // face per bin.
    const label nPoly = nb.size;
    std::vector<std::vector<Vec3>> nbPoly(nPoly);
    std::vector<Box> nbBox(nPoly);
    const scalar big = std::numeric_limits<scalar>::max();
    Box all{Vec3{big, big, big}, Vec3{-big, -big, -big}};
    double meanSize = 0;
    for (label j = 0; j < nPoly; ++j) {
        for (const Vec3& x : facePoints(mesh, nb.start + j)) nbPoly[j].push_back(image(toThisSide(x)));
        nbBox[j] = bounds(nbPoly[j]);
        all.lo = Vec3{std::min(all.lo.x, nbBox[j].lo.x), std::min(all.lo.y, nbBox[j].lo.y),
                      std::min(all.lo.z, nbBox[j].lo.z)};
        all.hi = Vec3{std::max(all.hi.x, nbBox[j].hi.x), std::max(all.hi.y, nbBox[j].hi.y),
                      std::max(all.hi.z, nbBox[j].hi.z)};
        meanSize += std::sqrt(double(mag(g.faceAreas[nb.start + j])));
    }
    meanSize = nPoly > 0 ? meanSize / nPoly : 1;
    const double h = std::max(meanSize, 1e-300);
    // Snapped surfaces leave small normal gaps between the two sides: the
    // candidate boxes are padded by 1% of the face size (the overlap is a
    // projection, so the gap itself does not matter).
    const double tol = 1e-2 * h;
    auto key = [&](long i, long j, long k) { return (i * 73856093) ^ (j * 19349663) ^ (k * 83492791); };
    auto cellOf = [&](scalar v, scalar lo) { return long(std::floor((double(v) - double(lo)) / h)); };
    std::unordered_map<long, std::vector<label>> grid;
    for (label j = 0; j < nPoly; ++j) {
        const Box& b = nbBox[j];
        for (long i0 = cellOf(b.lo.x, all.lo.x); i0 <= cellOf(b.hi.x, all.lo.x); ++i0)
            for (long j0 = cellOf(b.lo.y, all.lo.y); j0 <= cellOf(b.hi.y, all.lo.y); ++j0)
                for (long k0 = cellOf(b.lo.z, all.lo.z); k0 <= cellOf(b.hi.z, all.lo.z); ++k0)
                    grid[key(i0, j0, k0)].push_back(j);
    }

    std::vector<Overlap> all_;
    std::vector<label> cand;
    const bool pIsSource = &p < &nb;  // both are entries of mesh.patches
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const std::vector<Vec3> poly = facePoints(mesh, f);
        Box b = bounds(poly);
        // Outside the bins altogether: no candidates (keeps the bin range
        // finite for far images).
        if (b.lo.x > all.hi.x + tol || b.hi.x < all.lo.x - tol || b.lo.y > all.hi.y + tol || b.hi.y < all.lo.y - tol ||
            b.lo.z > all.hi.z + tol || b.hi.z < all.lo.z - tol) {
            continue;
        }
        cand.clear();
        for (long i0 = cellOf(b.lo.x - tol, all.lo.x); i0 <= cellOf(b.hi.x + tol, all.lo.x); ++i0)
            for (long j0 = cellOf(b.lo.y - tol, all.lo.y); j0 <= cellOf(b.hi.y + tol, all.lo.y); ++j0)
                for (long k0 = cellOf(b.lo.z - tol, all.lo.z); k0 <= cellOf(b.hi.z + tol, all.lo.z); ++k0) {
                    auto it = grid.find(key(i0, j0, k0));
                    if (it != grid.end()) cand.insert(cand.end(), it->second.begin(), it->second.end());
                }
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        const scalar magSf = mag(g.faceAreas[f]);
        const Vec3 n = g.faceAreas[f] / magSf;
        for (label j : cand) {
            const Box& c = nbBox[j];
            if (c.lo.x > b.hi.x + tol || c.hi.x < b.lo.x - tol || c.lo.y > b.hi.y + tol || c.hi.y < b.lo.y - tol ||
                c.lo.z > b.hi.z + tol || c.hi.z < b.lo.z - tol) {
                continue;
            }
            // OpenFOAM faceAreaWeightAMI clips the target face with the
            // prism of the source face along the two faces' mean normal
            // ("crude resultant norm") and measures the clipped part on
            // the target face: the overlap of the two faces projected
            // along that direction, over its cosine with either face
            // (the bisector makes the same angle with both).
            const Vec3 nt = polygonNormal(nbPoly[j]);
            Vec3 d = dot(n, nt) < 0 ? n - nt : n + nt;
            const scalar magD = mag(d);
            d = magD > scalar(1e-150) ? d / magD : n;
            const double a = overlapArea(poly, nbPoly[j], g.faceCentres[f], d) / std::abs(double(dot(d, n)));
            // OpenFOAM (faceAreaIntersect::tolerance) drops overlaps below
            // 1e-6 of the source face: the face of the owner patch (the
            // lower patch index), on both sides of the pair.
            const double magSrc = pIsSource ? double(magSf) : double(mag(g.faceAreas[nb.start + j]));
            if (a > 1e-6 * magSrc) all_.push_back({i, j, a});
        }
    }
    // OpenFOAM's faceAreaWeightAMI walks the target faces of each source
    // face as an advancing front from a seed: only target faces that
    // overlap are expanded, and an edge neighbour joins the front only if
    // its normal is within 89 degrees of the face it is reached from
    // (AMIMethod::appendNbrFaces). Overlaps across sharp patch edges (a
    // cylinder side against its end cap) are therefore never counted.
    // Seed: the overlapping target face nearest the source face centre
    // (among those within 89 degrees of the source face).
    const scalar cos89 = std::cos(scalar(89) * scalar(3.14159265358979323846) / scalar(180));
    // Source face s, target face t of a pair; target normals and
    // adjacency on the target patch.
    std::vector<Vec3> nbNormal(static_cast<std::size_t>(nPoly));
    for (label j = 0; j < nPoly; ++j) nbNormal[static_cast<std::size_t>(j)] = polygonNormal(nbPoly[j]);
    auto pNormal = [&](label i) { return g.faceAreas[p.start + i] / mag(g.faceAreas[p.start + i]); };
    const std::vector<std::vector<label>> tgtNbr =
        pIsSource ? patchFaceNeighbours(mesh, nb) : patchFaceNeighbours(mesh, p);
    auto tgtNormal = [&](label t) { return pIsSource ? nbNormal[static_cast<std::size_t>(t)] : pNormal(t); };
    auto srcNormal = [&](label s) { return pIsSource ? pNormal(s) : nbNormal[static_cast<std::size_t>(s)]; };
    std::vector<Vec3> nbCentre(static_cast<std::size_t>(nPoly));
    for (label j = 0; j < nPoly; ++j) {
        Vec3 c{0, 0, 0};
        for (const Vec3& x : nbPoly[j]) c += x;
        nbCentre[static_cast<std::size_t>(j)] = c / scalar(nbPoly[j].size());
    }
    auto pCentre = [&](label i) { return g.faceCentres[p.start + i]; };
    auto tgtCentre = [&](label t) { return pIsSource ? nbCentre[static_cast<std::size_t>(t)] : pCentre(t); };
    auto srcCentre = [&](label s) { return pIsSource ? pCentre(s) : nbCentre[static_cast<std::size_t>(s)]; };
    std::unordered_map<label, std::vector<std::size_t>> bySource;
    for (std::size_t k = 0; k < all_.size(); ++k) bySource[pIsSource ? all_[k].i : all_[k].j].push_back(k);
    std::vector<char> keep(all_.size(), 0);
    std::unordered_map<label, std::size_t> pairOf;
    std::vector<label> front;
    std::unordered_map<label, char> visited;
    for (auto& [src, ks] : bySource) {
        pairOf.clear();
        for (std::size_t k : ks) pairOf[pIsSource ? all_[k].j : all_[k].i] = k;
        const Vec3 ns = srcNormal(src);
        std::size_t seed = ks[0];
        double best = std::numeric_limits<double>::max();
        const Vec3 xs = srcCentre(src);
        for (std::size_t k : ks) {
            const label t = pIsSource ? all_[k].j : all_[k].i;
            if (std::abs(dot(ns, tgtNormal(t))) <= cos89) continue;
            const double d = double(magSqr(tgtCentre(t) - xs));
            if (d < best) best = d, seed = k;
        }
        visited.clear();
        front.assign(1, pIsSource ? all_[seed].j : all_[seed].i);
        visited[front[0]] = 1;
        while (!front.empty()) {
            const label t = front.back();
            front.pop_back();
            const auto it = pairOf.find(t);
            if (it == pairOf.end()) continue;  // no overlap: not expanded
            keep[it->second] = 1;
            const Vec3 nt = tgtNormal(t);
            for (label u : tgtNbr[static_cast<std::size_t>(t)]) {
                if (visited.count(u)) continue;
                visited[u] = 1;
                if (dot(nt, tgtNormal(u)) > cos89) front.push_back(u);
            }
        }
    }
    std::vector<Overlap> out;
    for (std::size_t k = 0; k < all_.size(); ++k)
        if (keep[k]) out.push_back(all_[k]);
    return out;
}

// AMI weights of patch p over the faces of its neighbour nb (whose points
// map to p's side by `toThisSide`): for each face of p, the faces of nb it
// overlaps and the overlap areas normalised by their sum (OpenFOAM
// faceAreaWeightAMI, conformal normalisation), plus the covered fraction
// sum(areas)/|Sf|.
// With periodic images (cyclicPeriodicAMI), the overlaps with each image
// in turn; `image` gives the image of each overlap.
struct AmiWeights {
    std::vector<label> offsets{0}, faces, image;
    std::vector<scalar> weights, coverage;
};

template <class Map>
AmiWeights amiWeights(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                      const Map& toThisSide, const std::vector<PeriodicImage>& images = {PeriodicImage{}}) {
    std::vector<std::vector<std::pair<label, Overlap>>> perFace(static_cast<std::size_t>(p.size));
    for (std::size_t m = 0; m < images.size(); ++m)
        for (const Overlap& o : amiOverlaps(mesh, g, p, nb, toThisSide, images[m]))
            perFace[static_cast<std::size_t>(o.i)].push_back({static_cast<label>(m), o});
    AmiWeights w;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const scalar magSf = mag(g.faceAreas[f]);
        double sum = 0;
        const std::size_t first = w.faces.size();
        for (const auto& [m, o] : perFace[static_cast<std::size_t>(i)]) {
            w.faces.push_back(o.j);
            w.image.push_back(m);
            w.weights.push_back(scalar(o.area));
            sum += o.area;
        }
        for (std::size_t k = first; k < w.weights.size(); ++k) w.weights[k] = scalar(w.weights[k] / sum);
        w.coverage.push_back(scalar(sum / double(magSf)));
        w.offsets.push_back(static_cast<label>(w.faces.size()));
    }
    return w;
}

Vec3 areaCentroid(const MeshGeometry& g, const Patch& p) {
    Vec3 s{0, 0, 0};
    scalar a = 0;
    for (label i = 0; i < p.size; ++i) {
        const scalar m = mag(g.faceAreas[p.start + i]);
        s += m * g.faceCentres[p.start + i];
        a += m;
    }
    return a > 0 ? s / a : s;
}

// Ghosts of a cyclicAMI patch: donors and weights from the face overlaps
// with the neighbour patch (moved to this side), and the patch weights and
// delta of OpenFOAM's cyclicAMIFvPatch (the neighbour's quantities
// AMI-interpolated). With lowWeightCorrection > 0, faces covered less than
// that fraction use their own cell (OpenFOAM's default values).
// The map of the neighbour side's points onto this side: x + shift for a
// translation (or none), the rotation about the rotation centre otherwise.
struct PointMap {
    bool isIdentity = true;
    Tensor R;
    Vec3 shift{0, 0, 0}, centre{0, 0, 0};
    Vec3 operator()(const Vec3& x) const { return isIdentity ? x + shift : centre + dot(R, x - centre); }
    Vec3 pointShift() const { return isIdentity ? shift : centre - dot(R, centre); }
};

PointMap pointMap(const MeshGeometry& g, const Patch& p, const Patch& nb, const Tensor& R, bool isIdentity) {
    const PatchCoupling& c = p.coupling;
    PointMap m;
    m.isIdentity = isIdentity;
    m.R = R;
    m.centre = c.rotationCentre;
    if (c.transform == "translational") {
        const Vec3 gap = areaCentroid(g, p) - areaCentroid(g, nb);
        m.shift = gap;
        if (c.hasSeparation) {
            m.shift = mag(gap - c.separation) <= mag(gap + c.separation) ? c.separation : -c.separation;
        }
    }
    return m;
}

// cyclicACMI (OpenFOAM cyclicACMIPolyPatch::tolerance_): the overlap
// fraction is kept within [tol, 1 - tol].
constexpr scalar acmiTolerance = 1e-10;
scalar acmiMask(scalar coverage) { return std::min(1 - acmiTolerance, std::max(acmiTolerance, coverage)); }

// A copy of the geometry with the face areas of two cyclicACMI patches
// before their scaling by the overlap (the AMI is computed on those).
MeshGeometry unscaledAcmiFaces(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb) {
    MeshGeometry u = g;
    Vec3 c;
    for (const Patch* q : {&p, &nb})
        for (label i = 0; i < q->size; ++i) faceCentreAndArea(mesh, q->start + i, c, u.faceAreas[q->start + i]);
    return u;
}

// The cyclicACMI ghosts differ from the cyclicAMI ones (cyclicACMIFvPatch):
// the weights are renormalised over the covered part (the overlap is in the
// face areas instead), a face without overlap interpolates to zero (no
// donor value; weight 1, so the ghost is never used), and the weight is 1
// where the interpolated neighbour distance is below the tolerance.
void addAmiGhosts(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb, const Tensor& R,
                  bool isIdentity, label tIndex, Couplings& cp,
                  const std::vector<PeriodicImage>& images = {PeriodicImage{}}) {
    const PatchCoupling& c = p.coupling;
    const bool acmi = p.type == "cyclicACMI";
    const PointMap toThisSide = pointMap(g, p, nb, R, isIdentity);
    if (cp.patchPointShift.empty()) cp.patchPointShift.assign(mesh.patches.size(), Vec3{0, 0, 0});
    cp.patchPointShift[static_cast<std::size_t>(&p - mesh.patches.data())] = toThisSide.pointShift();
    const AmiWeights w = amiWeights(mesh, g, p, nb, toThisSide, images);
    const bool periodic = p.type == "cyclicPeriodicAMI";
    if (periodic) cp.donorPointShift.resize(cp.donorCells.size(), Vec3{0, 0, 0});
    const scalar lwc = acmi ? scalar(-1) : c.lowWeightCorrection;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const label o = mesh.owner[f];
        const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
        const Vec3 d = g.faceCentres[f] - g.cellCentres[o];
        const label k0 = w.offsets[i], k1 = w.offsets[i + 1];
        const bool lowWeight = lwc > 0 && w.coverage[i] < lwc;
        if (acmi && k0 == k1) {
            // Uncovered: interpolates to zero (OpenFOAM's AMI with no weights).
            cp.uncoveredGhosts.push_back(cp.nGhosts);
            cp.donorCells.push_back(o);
            cp.donorWeights.push_back(0);
            cp.donorFaces.push_back(-1);
            cp.weight.push_back(1);
            cp.delta.push_back(d);
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
            continue;
        }
        if (k0 == k1 && !lowWeight) {
            throw std::runtime_error("cyclicAMI patch " + p.name + ": face " + std::to_string(i) +
                                     " does not overlap the neighbour patch " + nb.name +
                                     " (set lowWeightCorrection to allow uncovered faces)");
        }
        Vec3 dn{0, 0, 0};
        scalar dni = 0;
        if (lowWeight) {
            // OpenFOAM's defaults: neighbour delta 0, neighbour normal
            // distance 1, own cell value.
            dni = 1;
            cp.donorCells.push_back(o);
            cp.donorWeights.push_back(1);
            cp.donorFaces.push_back(-1);
            if (periodic) cp.donorPointShift.push_back(Vec3{0, 0, 0});
        } else {
            for (label k = k0; k < k1; ++k) {
                const label fn = nb.start + w.faces[k];
                const label on = mesh.owner[fn];
                const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
                const Vec3 dk = g.faceCentres[fn] - g.cellCentres[on];
                dn += w.weights[k] * dk;
                dni += w.weights[k] * dot(nn, dk);
                cp.donorCells.push_back(on);
                cp.donorWeights.push_back(w.weights[k]);
                cp.donorFaces.push_back(fn);
                if (periodic) cp.donorPointShift.push_back(images[static_cast<std::size_t>(w.image[k])].shift());
            }
        }
        const scalar di = dot(nf, d);
        cp.weight.push_back(acmi && dni < acmiTolerance ? scalar(1) : dni / (di + dni));
        cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
        cp.ghostFace.push_back(f);
        cp.ghostTransform.push_back(tIndex);
        cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
        ++cp.nGhosts;
    }
}

// cyclicPeriodicAMI (OpenFOAM cyclicPeriodicAMIPolyPatch::resetAMI): the
// owner patch starts from the stored number of periodic transforms
// (nTransforms) and appends the overlaps of further images of one side or
// the other until the average covered fractions of both patches are within
// matchTolerance of one. The side alternates when an image adds less than
// the previous one (or nothing); the stored number becomes the mean of the
// old one and the final position. Moving this side by the transform is the
// neighbour's image by its inverse, so both are images of the neighbour
// here: k = (neighbour moves) - (own moves). The neighbour patch uses the
// owner's images, inverted.
template <class Find, class Map>
std::vector<PeriodicImage> periodicImages(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nb,
                                          const Find& findPatch, const Map& toThisSide) {
    const PatchCoupling& c = p.coupling;
    const std::string& name = c.periodicPatch;
    const label pi = findPatch(name);
    if (pi < 0)
        throw std::runtime_error("cyclicPeriodicAMI patch " + p.name + ": periodicPatch '" + name + "' not found");
    const Patch& per = mesh.patches[static_cast<std::size_t>(pi)];
    const label qi = findPatch(per.coupling.neighbourPatch);
    if (per.type != "cyclic" || qi < 0) {
        io::refuse("cyclicPeriodicAMI", "patch " + p.name + ": periodicPatch " + name +
                                            " is not a cyclic patch (only a cyclic periodicPatch is supported)");
    }
    const Patch& perNb = mesh.patches[static_cast<std::size_t>(qi)];
    PeriodicImage base;
    bool isIdentity = true;
    base.R = forwardTransform(mesh, g, per, perNb, isIdentity);
    base.rotational = !isIdentity;
    base.centre = per.coupling.rotationCentre;
    if (isIdentity) {
        base.separation = areaCentroid(g, perNb) - areaCentroid(g, per);
        if (per.coupling.hasSeparation) base.separation = per.coupling.separation;
        if (!(mag(base.separation) > 0))
            throw std::runtime_error("cyclicPeriodicAMI patch " + p.name + ": periodicPatch " + name +
                                     " has no period");
    }
    auto image = [&](int k) {
        PeriodicImage im = base;
        im.k = k;
        return im;
    };

    // The stored count as it was before this geometry: building the
    // couplings again for the same points gives the same images.
    std::size_t h = 1469598103934665603ull;
    for (const Patch* q : {&p, &nb})
        for (label i = 0; i < q->size; ++i)
            for (const Vec3& x : facePoints(mesh, q->start + i))
                for (scalar v : {x.x, x.y, x.z}) h = (h ^ std::hash<scalar>{}(v)) * 1099511628211ull;
    if (!c.hasGeometryHash || c.geometryHash != h) {
        c.nTransformsIn = c.nTransforms;
        c.geometryHash = h;
        c.hasGeometryHash = true;
    }
    int nT = c.nTransformsIn;
    if (c.nSectors > 0) {
        if (nT > c.nSectors / 2) {
            nT -= c.nSectors;
        } else if (nT < -c.nSectors / 2) {
            nT += c.nSectors;
        }
    }
    const int a0 = nT > 0 ? nT : 0, b0 = nT < 0 ? -nT : 0;

    std::vector<double> srcArea(static_cast<std::size_t>(p.size), 0), tgtArea(static_cast<std::size_t>(nb.size), 0);
    auto add = [&](int k) {
        for (const Overlap& o : amiOverlaps(mesh, g, p, nb, toThisSide, image(k))) {
            srcArea[static_cast<std::size_t>(o.i)] += o.area;
            tgtArea[static_cast<std::size_t>(o.j)] += o.area;
        }
    };
    auto average = [&](const Patch& q, const std::vector<double>& area) {
        double s = 0;
        for (label i = 0; i < q.size; ++i)
            s += area[static_cast<std::size_t>(i)] / double(mag(g.faceAreas[q.start + i]));
        return q.size > 0 ? s / q.size : 0.0;
    };
    std::vector<PeriodicImage> images{image(b0 - a0)};
    add(b0 - a0);
    double srcSum = average(p, srcArea), tgtSum = average(nb, tgtArea);
    bool direction = nT >= 0;
    double srcSumDiff = 0;
    const int nTOld = nT;
    int ownMoves = a0, nbMoves = b0, iter = 0;
    const double tol = c.matchTolerance;
    while (iter < c.maxIter && (1 - srcSum > tol || 1 - tgtSum > tol)) {
        if (direction) {
            ++ownMoves;
            images.push_back(image(b0 - ownMoves));
        } else {
            ++nbMoves;
            images.push_back(image(nbMoves - a0));
        }
        add(images.back().k);
        const double srcSumNew = average(p, srcArea);

        const double srcSumDiffNew = srcSumNew - srcSum;
        if (srcSumDiffNew < srcSumDiff || srcSumDiffNew < 1e-15) {
            direction = !direction;
            srcSumDiff = srcSumDiffNew;
        }
        srcSum = srcSumNew;
        tgtSum = average(nb, tgtArea);
        nT += direction ? +1 : -1;
        ++iter;
    }
    nT = (nT + nTOld) / 2;
    // (OpenFOAM reports a serious error when maxIter is reached, and goes on.)
    c.nTransforms = nT;
    return images;
}

}  // namespace

bool Couplings::weighted() const {
    for (label g = 0; g < nGhosts; ++g) {
        const label n = donorOffsets[g + 1] - donorOffsets[g];
        if (n > 1) return true;
        if (n == 1 && donorWeights[donorOffsets[g]] != scalar(1)) return true;
    }
    return false;
}

bool isCoupledPatchType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI";
}

Tensor rotationAbout(const Vec3& axisIn, scalar angle) {
    const Vec3 a = normalised(axisIn);
    const scalar c = std::cos(angle), s = std::sin(angle);
    const Tensor T = outer(a, a);
    const Tensor S(0, -a.z, a.y, a.z, 0, -a.x, -a.y, a.x, 0);
    return T + c * (identity() - T) + s * S;
}

Tensor rotationOnto(const Vec3& n1, const Vec3& n2) {
    const scalar s = dot(n1, n2);
    const Vec3 n3 = cross(n1, n2);
    const scalar m = magSqr(n3);
    if (m > scalar(1e-15)) {
        return s * identity() + (1 - s) * outer(n3, n3) / m + (outer(n2, n1) - outer(n1, n2));
    }
    if (s < 0) return identity() + 2 * outer(n1, n2);
    return identity();
}

std::vector<std::pair<label, scalar>> acmiFaceScales(const PolyMesh& mesh, const MeshGeometry& g) {
    std::vector<std::pair<label, scalar>> out;
    auto findPatch = [&](const std::string& name) -> const Patch* {
        for (const Patch& q : mesh.patches)
            if (q.name == name) return &q;
        return nullptr;
    };
    for (const Patch& p : mesh.patches) {
        if (p.type != "cyclicACMI") continue;
        const Patch* nb = findPatch(p.coupling.neighbourPatch);
        const Patch* no = findPatch(p.coupling.nonOverlapPatch);
        if (!nb || nb->type != "cyclicACMI") {
            throw std::runtime_error("cyclicACMI patch " + p.name + ": neighbourPatch '" + p.coupling.neighbourPatch +
                                     "' is not a cyclicACMI patch");
        }
        if (!no || no->size != p.size) {
            throw std::runtime_error("cyclicACMI patch " + p.name + ": nonOverlapPatch '" + p.coupling.nonOverlapPatch +
                                     "' not found or of a different size");
        }
        bool isIdentity = true;
        const Tensor R = forwardTransform(mesh, g, p, *nb, isIdentity);
        const AmiWeights w = amiWeights(mesh, g, p, *nb, pointMap(g, p, *nb, R, isIdentity));
        for (label i = 0; i < p.size; ++i) {
            const scalar m = acmiMask(w.coverage[static_cast<std::size_t>(i)]);
            out.emplace_back(p.start + i, m);
            out.emplace_back(no->start + i, scalar(1) - m);
        }
    }
    return out;
}

std::vector<scalar> acmiNonOverlapWeights(const PolyMesh& mesh) {
    std::vector<char> nonOverlap(mesh.patches.size(), 0);
    bool any = false;
    for (const Patch& p : mesh.patches) {
        if (p.type != "cyclicACMI") continue;
        any = true;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
            if (mesh.patches[q].name == p.coupling.nonOverlapPatch) nonOverlap[q] = 1;
    }
    if (!any) return {};
    MeshGeometry g;
    g.faceCentres.resize(static_cast<std::size_t>(mesh.nFaces()));
    g.faceAreas.resize(g.faceCentres.size());
    for (label f = 0; f < mesh.nFaces(); ++f) faceCentreAndArea(mesh, f, g.faceCentres[f], g.faceAreas[f]);
    const label nIn = mesh.nInternalFaces();
    std::vector<scalar> w(static_cast<std::size_t>(mesh.nFaces() - nIn), scalar(1));
    std::vector<char> isNonOverlapFace(w.size(), 0);
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        if (!nonOverlap[q]) continue;
        const Patch& p = mesh.patches[q];
        for (label i = 0; i < p.size; ++i) isNonOverlapFace[static_cast<std::size_t>(p.start + i - nIn)] = 1;
    }
    for (const auto& [f, s] : acmiFaceScales(mesh, g)) {
        const std::size_t b = static_cast<std::size_t>(f - nIn);
        if (isNonOverlapFace[b]) w[b] = s;
    }
    return w;
}

AmiFaceStats amiFaceStats(const PolyMesh& mesh, const MeshGeometry& g, label patchIndex) {
    const Patch& p = mesh.patches[static_cast<std::size_t>(patchIndex)];
    const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                 [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
    if (it == mesh.patches.end())
        throw std::runtime_error("patch " + p.name + ": neighbourPatch '" + p.coupling.neighbourPatch + "' not found");
    const Patch& nb = *it;
    bool isIdentity = true;
    const Tensor R = forwardTransform(mesh, g, p, nb, isIdentity);
    const AmiWeights w = amiWeights(mesh, g, p, nb, pointMap(g, p, nb, R, isIdentity));
    AmiFaceStats st;
    for (label i = 0; i < p.size; ++i) {
        st.weightSum.push_back(double(w.coverage[i]));
        st.nNeighbours.push_back(w.offsets[i + 1] - w.offsets[i]);
    }
    return st;
}

double polygonOverlapArea(const std::vector<Vec3>& a, const std::vector<Vec3>& b, const Vec3& o, const Vec3& n) {
    return overlapArea(a, b, o, n);
}

Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& g) { return buildCouplings(mesh, g, {}); }

namespace {
thread_local bool oversetPatchesAllowed = false;
}

void allowOversetPatches(bool allow) { oversetPatchesAllowed = allow; }

Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<char>& skip) {
    Couplings cp;
    const label np = static_cast<label>(mesh.patches.size());
    cp.patchGhostStart.assign(np, -1);
    cp.donorOffsets.push_back(0);

    auto findPatch = [&](const std::string& name) -> label {
        for (label i = 0; i < np; ++i)
            if (mesh.patches[i].name == name) return i;
        return -1;
    };

    for (const Patch& p : mesh.patches) {
        if (p.type == "overset" && !oversetPatchesAllowed) {
            io::refuse("overset", "patch " + p.name + " is of type overset: run the case with an overset solver (overPimpleDyMFoam, overBuoyantPimpleDyMFoam)");
        }
        for (const char* t : {"cyclicSlip", "cyclicRepeatAMI", "nonuniformTransformCyclic", "nonConformalCyclic"}) {
            if (p.type == t) {
                io::refuse(
                    p.type,
                    "patch " + p.name + " is of type " + p.type +
                        ", which is not supported yet (cyclic, cyclicAMI, cyclicACMI and cyclicPeriodicAMI are)");
            }
        }
    }

    std::unordered_map<label, std::vector<PeriodicImage>> periodicOwnerImages;
    for (label pi = 0; pi < np; ++pi) {
        const Patch& p = mesh.patches[pi];
        if (!isCoupledPatchType(p.type)) continue;
        if (static_cast<std::size_t>(pi) < skip.size() && skip[pi]) continue;
        const label ni = findPatch(p.coupling.neighbourPatch);
        if (ni < 0) {
            throw std::runtime_error("patch " + p.name + " (" + p.type + "): neighbourPatch '" +
                                     p.coupling.neighbourPatch + "' not found");
        }
        const Patch& nb = mesh.patches[ni];
        if (nb.type != p.type || nb.coupling.neighbourPatch != p.name) {
            throw std::runtime_error("patch " + p.name + ": neighbour patch " + nb.name + " is not a matching " +
                                     p.type + " patch");
        }
        const bool ami = p.type != "cyclic";
        // cyclicACMI: transform and weights from the face areas before their
        // scaling by the overlap.
        const MeshGeometry* ga = &g;
        MeshGeometry unscaled;
        if (p.type == "cyclicACMI") {
            unscaled = unscaledAcmiFaces(mesh, g, p, nb);
            ga = &unscaled;
        }
        if (!ami && p.size != nb.size) {
            throw std::runtime_error("cyclic patch " + p.name + " has " + std::to_string(p.size) +
                                     " faces but its neighbour " + nb.name + " has " + std::to_string(nb.size));
        }
        bool isIdentity = true;
        const Tensor R = forwardTransform(mesh, *ga, p, nb, isIdentity);
        label tIndex = -1;
        if (!isIdentity) {
            tIndex = static_cast<label>(cp.transforms.size());
            cp.transforms.push_back(R);
        }

        cp.patchGhostStart[pi] = cp.nGhosts;
        if (ami) {
            std::vector<PeriodicImage> images{PeriodicImage{}};
            if (p.type == "cyclicPeriodicAMI") {
                // The owner (the lower index) replicates; the neighbour
                // uses the same images, inverted.
                if (pi < ni) {
                    images = periodicImages(mesh, g, p, nb, findPatch, pointMap(g, p, nb, R, isIdentity));
                    periodicOwnerImages[pi] = images;
                } else {
                    auto it = periodicOwnerImages.find(ni);
                    if (it != periodicOwnerImages.end()) {
                        images = it->second;
                    } else {
                        // The owner was skipped: its images, as it would make them.
                        bool idn = true;
                        const Tensor Rn = forwardTransform(mesh, *ga, nb, p, idn);
                        images = periodicImages(mesh, g, nb, p, findPatch, pointMap(g, nb, p, Rn, idn));
                    }
                    for (PeriodicImage& im : images) im.k = -im.k;
                }
            }
            addAmiGhosts(mesh, *ga, p, nb, R, isIdentity, tIndex, cp, images);
            continue;
        }
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, fn = nb.start + i;
            const label o = mesh.owner[f], on = mesh.owner[fn];
            const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
            const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
            const Vec3 d = g.faceCentres[f] - g.cellCentres[o];     // coupledFvPatch::delta
            const Vec3 dn = g.faceCentres[fn] - g.cellCentres[on];  // neighbour's
            // cyclicFvPatch::makeWeights and ::delta
            const scalar di = dot(nf, d), dni = dot(nn, dn);
            cp.weight.push_back(dni / (di + dni));
            cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorCells.push_back(on);
            cp.donorWeights.push_back(1);
            cp.donorFaces.push_back(fn);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
        }
    }
    if (!cp.donorPointShift.empty()) cp.donorPointShift.resize(cp.donorCells.size(), Vec3{0, 0, 0});
    return cp;
}

Tensor cyclicForwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                              bool& isIdentity) {
    return forwardTransform(mesh, g, p, nbr, isIdentity);
}

}  // namespace vela
