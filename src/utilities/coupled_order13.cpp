// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "coupled_order13.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <unordered_map>
#include <sstream>
#include <stdexcept>

namespace vela::utilities {

// OpenFOAM 13's ordering of a pair of cyclic patches
// (coupledPolyPatch::initOrder/order): each edge-connected region of the
// owner patch is walked from its face of largest size (the largest distance
// from the face centre to a point), turning at every edge shared by two
// faces numbered the same way; the neighbour patch is walked the other way
// from the face matching the owner's seed. Faces take the walk's order and
// start at the point the walk entered them from.

// face::areaAndCentre (OpenFOAM 13): triangles around the point average,
// weighted by their area projected on the face normal.
Vec3 faceCentre13(const std::vector<Vec3>& pts, const std::vector<label>& f) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const Vec3& { return pts[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return (1.0 / 3.0) * (P(0) + P(1) + P(2));
    Vec3 avg{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) avg = avg + P(i);
    const double dn = static_cast<double>(n);
    avg = Vec3{static_cast<scalar>(avg.x / dn), static_cast<scalar>(avg.y / dn), static_cast<scalar>(avg.z / dn)};
    Vec3 sumA{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) sumA = sumA + cross(P((i + 1) % n) - P(i), avg - P(i));
    const double magA = std::sqrt(dot(sumA, sumA));
    const Vec3 hat = magA > 0 ? Vec3{static_cast<scalar>(sumA.x / magA), static_cast<scalar>(sumA.y / magA),
                                     static_cast<scalar>(sumA.z / magA)}
                              : Vec3{0, 0, 0};
    double sumAn = 0;
    Vec3 sumAnc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 a = cross(P((i + 1) % n) - P(i), avg - P(i));
        const Vec3 c = P(i) + P((i + 1) % n) + avg;
        const double an = dot(a, hat);
        sumAn += an;
        sumAnc = sumAnc + an * c;
    }
    if (sumAn > 1e-300) {
        const Vec3 t = (1.0 / 3.0) * sumAnc;
        return Vec3{static_cast<scalar>(t.x / sumAn), static_cast<scalar>(t.y / sumAn),
                    static_cast<scalar>(t.z / sumAn)};
    }
    return avg;
}

// The face area vector (face::areaAndCentre, OpenFOAM 13).
Vec3 faceArea13(const std::vector<Vec3>& pts, const std::vector<label>& f) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const Vec3& { return pts[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return (1.0 / 2.0) * cross(P(1) - P(0), P(2) - P(0));
    Vec3 avg{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) avg = avg + P(i);
    const double dn = static_cast<double>(n);
    avg = Vec3{static_cast<scalar>(avg.x / dn), static_cast<scalar>(avg.y / dn), static_cast<scalar>(avg.z / dn)};
    Vec3 sumA{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) sumA = sumA + cross(P((i + 1) % n) - P(i), avg - P(i));
    return (1.0 / 2.0) * sumA;
}

namespace {

struct Walker {
    const FaceVerts& faces;
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
    explicit Walker(const FaceVerts& fs) : faces(fs) {
        for (std::size_t i = 0; i < fs.size(); ++i) {
            const auto& f = fs[i];
            for (std::size_t k = 0; k < f.size(); ++k) {
                auto& v = edgeFaces[key(f[k], f[(k + 1) % f.size()])];
                if (v.empty() || v.back() != static_cast<label>(i)) v.push_back(static_cast<label>(i));
            }
        }
    }
    static std::pair<label, label> key(label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); }
    label size(label f) const { return static_cast<label>(faces[static_cast<std::size_t>(f)].size()); }
    label pt(label f, label i) const { return faces[static_cast<std::size_t>(f)][static_cast<std::size_t>(i)]; }
    label which(label f, label p) const {
        const auto& v = faces[static_cast<std::size_t>(f)];
        return static_cast<label>(std::find(v.begin(), v.end(), p) - v.begin());
    }
    void walk(bool dir, label seed, label seedPt, std::vector<label>& faceMap, std::vector<label>& facePointMap,
              label& mapFacei) const {
        label fi = seed, fp = seedPt;
        faceMap[static_cast<std::size_t>(fi)] = mapFacei++;
        facePointMap[static_cast<std::size_t>(fi)] = fp;
        do {
            const label n = size(fi);
            const label fp1 = dir ? (fp + 1) % n : (fp - 1 + n) % n;
            const label fe = dir ? fp : (fp - 1 + n) % n;
            const auto& ef = edgeFaces.at(key(pt(fi, fe), pt(fi, (fe + 1) % n)));
            if (ef.size() != 2) {
                fp = fp1;
                continue;
            }
            const label fj = ef[ef[0] == fi ? 1 : 0];
            const label nj = size(fj);
            const label fpj = which(fj, pt(fi, fp));
            const label fpj1 = dir ? (fpj - 1 + nj) % nj : (fpj + 1) % nj;
            if (pt(fi, fp1) != pt(fj, fpj1)) {
                fp = fp1;
                continue;
            }
            if (faceMap[static_cast<std::size_t>(fj)] == -1) {
                fi = fj;
                fp = fpj;
                faceMap[static_cast<std::size_t>(fi)] = mapFacei++;
                facePointMap[static_cast<std::size_t>(fi)] = fp;
            } else if (facePointMap[static_cast<std::size_t>(fi)] != fp1 || fi == seed) {
                fp = fp1;
            } else {
                fi = fj;
                fp = fpj;
            }
        } while (fi != seed || fp != seedPt);
    }
};

// faceMap (old -> new position) and the first point of each face, for the
// owner patch `own` and its neighbour `nbr`.
}  // namespace

void order13(const std::vector<Vec3>& pts, const FaceVerts& own, const FaceVerts& nbr, std::vector<label>& ownMap,
             std::vector<label>& ownPt, std::vector<label>& nbrMap, std::vector<label>& nbrPt,
             const CyclicTransform13* nbrTransform) {
    const Walker wo(own), wn(nbr);
    const std::size_t n = own.size();
    // initOrder: regions, and the seed of each (largest tolerance).
    std::vector<label> region(n, -1), fm(n, -1), fpm(n, -1);
    label mapFacei = 0, nRegions = 0, seed = 0;
    while (mapFacei < static_cast<label>(n)) {
        wo.walk(true, seed, 0, fm, fpm, mapFacei);
        for (std::size_t i = 0; i < n; ++i)
            if (region[i] == -1 && fm[i] != -1) region[i] = nRegions;
        ++nRegions;
        for (std::size_t i = 0; i < n; ++i)
            if (fm[i] == -1) {
                seed = static_cast<label>(i);
                break;
            }
    }
    std::vector<label> seeds(static_cast<std::size_t>(nRegions), -1);
    std::vector<double> maxTol(static_cast<std::size_t>(nRegions), -1e300);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 cc = faceCentre13(pts, own[i]);
        double maxLenSqr = -1e300, maxCmpt = -1e300;
        for (label v : own[i]) {
            const Vec3& p = pts[static_cast<std::size_t>(v)];
            const Vec3 d = p - cc;
            maxLenSqr = std::max(maxLenSqr, static_cast<double>(dot(d, d)));
            maxCmpt =
                std::max(maxCmpt, static_cast<double>(std::max(std::abs(p.x), std::max(std::abs(p.y), std::abs(p.z)))));
        }
        const double tol = std::max(1e-15, std::max(1e-15 * maxCmpt, std::sqrt(maxLenSqr)));
        const auto r = static_cast<std::size_t>(region[i]);
        if (tol > maxTol[r]) {
            seeds[r] = static_cast<label>(i);
            maxTol[r] = tol;
        }
    }
    // order: the owner walks from its seeds.
    ownMap.assign(n, -1);
    ownPt.assign(n, -1);
    mapFacei = 0;
    for (label s : seeds) wo.walk(true, s, 0, ownMap, ownPt, mapFacei);
    // The neighbour: the face and point best matching each owner seed.
    const std::size_t m = nbr.size();
    nbrMap.assign(m, -1);
    nbrPt.assign(m, -1);
    mapFacei = 0;
    for (label s : seeds) {
        const auto& of = own[static_cast<std::size_t>(s)];
        double best = 1e300;
        label bf = -1, bp = -1;
        for (std::size_t j = 0; j < m; ++j) {
            const auto& f = nbr[j];
            if (f.size() != of.size()) continue;
            const std::size_t k = f.size();
            for (std::size_t p = 0; p < k; ++p) {
                // rotateList(reverseList(f), p + 1) - owner points
                double sum = 0;
                for (std::size_t i = 0; i < k; ++i) {
                    const std::size_t src = (i + k - (p + 1) % k) % k;  // index into reversed list
                    const label v = f[k - 1 - src];
                    const Vec3& o = pts[static_cast<std::size_t>(of[i])];
                    const Vec3 d =
                        pts[static_cast<std::size_t>(v)] - (nbrTransform ? nbrTransform->transformPosition(o) : o);
                    sum += dot(d, d);
                }
                if (sum < best) {
                    best = sum;
                    bf = static_cast<label>(j);
                    bp = static_cast<label>(p);
                }
            }
        }
        wn.walk(false, bf, bp, nbrMap, nbrPt, mapFacei);
    }
}

// ------------------------------------------------------------ transforms

namespace {

constexpr double kPi13 = 3.14159265358979323846;
const double kRootSmall = std::sqrt(std::numeric_limits<double>::epsilon());

Vec3 normalised(const Vec3& v) {
    const double m = mag(v);
    return m > 0 ? Vec3{static_cast<scalar>(v.x / m), static_cast<scalar>(v.y / m), static_cast<scalar>(v.z / m)}
                 : Vec3{0, 0, 0};
}

struct T3 {
    double xx, xy, xz, yx, yy, yz, zx, zy, zz;
    Vec3 dot(const Vec3& v) const {
        return {static_cast<scalar>(xx * v.x + xy * v.y + xz * v.z),
                static_cast<scalar>(yx * v.x + yy * v.y + yz * v.z),
                static_cast<scalar>(zx * v.x + zy * v.y + zz * v.z)};
    }
};

// quaternion(d, theta).R() (OpenFOAM 13).
T3 rotationTensor(const Vec3& d, double theta) {
    const double w = std::cos(0.5 * theta);
    const double s = std::sin(0.5 * theta) / mag(d);
    const Vec3 v{static_cast<scalar>(s * d.x), static_cast<scalar>(s * d.y), static_cast<scalar>(s * d.z)};
    const double w2 = w * w, x2 = v.x * v.x, y2 = v.y * v.y, z2 = v.z * v.z;
    const double txy = 2 * v.x * v.y, twz = 2 * w * v.z, txz = 2 * v.x * v.z, twy = 2 * w * v.y, tyz = 2 * v.y * v.z,
                 twx = 2 * w * v.x;
    return {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
            tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
}

std::string num16(double v) {
    std::ostringstream o;
    o.precision(16);
    o << v;
    return o.str();
}

}  // namespace

CyclicTransform13 CyclicTransform13::fromDict(const io::Dictionary& d, bool defaultIsNone) {
    CyclicTransform13 t;
    std::string type = defaultIsNone ? "none" : "unspecified";
    if (d.found("transformType"))
        type = d.get<std::string>("transformType");
    else if (d.found("transform"))
        type = d.get<std::string>("transform");
    if (type == "none" || type == "noOrdering" || type == "coincidentFullMatch")
        t.type = Type::none;
    else if (type == "rotational")
        t.type = Type::rotational;
    else if (type == "translational")
        t.type = Type::translational;
    else if (type == "unspecified" || type == "unknown")
        t.type = Type::unspecified;
    else
        throw std::runtime_error("unknown transformType " + type);
    if (t.type == Type::rotational) {
        t.axis = normalised(d.get<Vec3>("rotationAxis"));
        t.centre = d.get<Vec3>("rotationCentre");
        if (d.found("rotationAngle")) t.angle = d.get<double>("rotationAngle") * (kPi13 / 180);
        t.complete = d.found("rotationAngle");
    } else if (t.type == Type::translational) {
        const char* k = d.found("separation") ? "separation" : "separationVector";
        t.complete = d.found(k);
        if (t.complete) t.separation = d.get<Vec3>(k);
    } else {
        t.complete = t.type == Type::none;
    }
    return t;
}

CyclicTransform13 CyclicTransform13::inverse() const {
    CyclicTransform13 t = *this;
    if (t.complete && t.type == Type::rotational) t.angle = -t.angle;
    if (t.complete && t.type == Type::translational)
        t.separation = Vec3{-t.separation.x, -t.separation.y, -t.separation.z};
    return t;
}

Vec3 CyclicTransform13::transformPosition(const Vec3& p) const {
    if (!complete) return p;
    if (type == Type::translational) return mag(separation) == 0 ? p : p + separation;
    if (type == Type::rotational && angle != 0) {
        const T3 R = rotationTensor(axis, angle);
        if (mag(centre) == 0) return R.dot(p);
        const Vec3 t = R.dot(Vec3{-centre.x, -centre.y, -centre.z}) + centre;
        return R.dot(p) + t;
    }
    return p;
}

CyclicTransform13 CyclicTransform13::scaled(double s) const {
    // (s I) & v, with OpenFOAM's zero off-diagonal products.
    auto T = [s](const Vec3& v) {
        const double z = 0;
        return Vec3{static_cast<scalar>(s * v.x + z * v.y + z * v.z), static_cast<scalar>(z * v.x + s * v.y + z * v.z),
                    static_cast<scalar>(z * v.x + z * v.y + s * v.z)};
    };
    CyclicTransform13 c = *this;
    if (c.type == Type::rotational) {
        c.axis = normalised(T(c.axis));
        c.centre = T(c.centre);
    }
    if (c.type == Type::translational && c.complete) c.separation = T(c.separation);
    return c;
}

void CyclicTransform13::write(io::Dictionary& d) const {
    auto vec = [](const Vec3& v) { return "(" + num16(v.x) + " " + num16(v.y) + " " + num16(v.z) + ")"; };
    // (Kept verbatim: the writer would round numbers to the write precision.)
    auto put = [&d](const char* k, const std::string& text) {
        io::TokenList one;
        one.push_back(io::Token::makeWord(text, 0));
        d.set(k, std::move(one));
    };
    switch (type) {
        case Type::unspecified:
            return;
        case Type::none:
            d.setText("transformType", "none");
            return;
        case Type::rotational:
            d.setText("transformType", "rotational");
            put("rotationAxis", vec(axis));
            put("rotationCentre", vec(centre));
            if (complete) put("rotationAngle", num16(angle / (kPi13 / 180)));
            return;
        case Type::translational:
            d.setText("transformType", "translational");
            if (complete) put("separation", vec(separation));
            return;
    }
}

CyclicTransform13 calcTransform13(const std::string& name, const std::vector<Vec3>& ctrs,
                                  const std::vector<Vec3>& areas, const CyclicTransform13& self,
                                  const std::string& nbrName, const std::vector<Vec3>& nbrCtrs,
                                  const std::vector<Vec3>& nbrAreas, const CyclicTransform13& nbr,
                                  double matchTolerance) {
    CyclicTransform13 t = self;
    using Type = CyclicTransform13::Type;
    Vec3 area{0, 0, 0};
    for (const Vec3& a : areas) area = area + a;
    {
        // Copy what the neighbour knows (set(inv(nbrTransform))).
        const double lengthScale = std::sqrt(mag(area));
        const CyclicTransform13 n = nbr.inverse();
        if (!t.complete && n.type != Type::unspecified) {
            if (t.type != Type::unspecified) {
                bool ok = t.type == n.type;
                const double tol = lengthScale * matchTolerance;
                if (ok && t.type == Type::rotational) {
                    const double dt = dot(t.axis, n.axis);
                    ok = std::abs(dt) >= 1 - matchTolerance && dot(t.axis, t.centre - n.centre) <= tol;
                }
                if (!ok)
                    throw std::runtime_error("patch " + name + " and neighbour patch " + nbrName +
                                             " have incompatible transforms");
            }
            if (n.complete) t = n;
        }
    }
    if (areas.empty() || nbrAreas.empty()) return t;
    Vec3 nbrArea{0, 0, 0};
    for (const Vec3& a : nbrAreas) nbrArea = nbrArea + a;
    double sumMag = 0, sumMagN = 0;
    Vec3 sc{0, 0, 0}, scN{0, 0, 0};
    for (std::size_t i = 0; i < areas.size(); ++i) {
        const double m = mag(areas[i]);
        sumMag += m;
        sc = sc + ctrs[i] * m;
    }
    for (std::size_t i = 0; i < nbrAreas.size(); ++i) {
        const double m = mag(nbrAreas[i]);
        sumMagN += m;
        scN = scN + nbrCtrs[i] * m;
    }
    const Vec3 ctr = sc / sumMag, nbrCtr = scN / sumMagN;
    const double lengthScale = std::sqrt(sumMag);
    if (!t.complete) {
        const Type old = t.type;
        const Vec3 normal = normalised(area);
        const Vec3 nn = normalised(nbrArea);
        const Vec3 negNbrNormal{-nn.x, -nn.y, -nn.z};
        const double dt = dot(normal, negNbrNormal);
        const Vec3 delta = ctr - nbrCtr;
        if (t.type == Type::unspecified)
            t.type = dt < 1 - kRootSmall                     ? Type::rotational
                     : mag(delta) > lengthScale * kRootSmall ? Type::translational
                                                             : Type::none;
        if (t.type == Type::rotational) {
            if (t.type != old) {
                const Vec3 midNormal = normalised(normal + negNbrNormal);
                const Vec3 axis =
                    cross(ctr - nbrCtr, normal * dot(negNbrNormal, midNormal) - negNbrNormal * dot(normal, midNormal));
                const Vec3 axis180 = cross(ctr - nbrCtr, normal - negNbrNormal);
                t.axis = normalised(mag(axis) > lengthScale * kRootSmall ? axis : axis180);
            }
            const Vec3& a = t.axis;
            const T3 perp{1 - a.x * a.x, -(a.x * a.y), -(a.x * a.z), -(a.y * a.x), 1 - a.y * a.y,
                          -(a.y * a.z),  -(a.z * a.x), -(a.z * a.y), 1 - a.z * a.z};
            const Vec3 nP = normalised(perp.dot(normal));
            const Vec3 nnP = normalised(perp.dot(negNbrNormal));
            const double theta = std::acos(std::min(std::max(static_cast<double>(dot(nP, nnP)), -1.0), 1.0));
            t.angle = -(dot(cross(nP, nnP), a) >= 0 ? 1.0 : -1.0) * theta;
            if (t.type != old) {
                const T3 R = rotationTensor(a, theta);
                T3 A{1 - R.xx, -R.xy, -R.xz, -R.yx, 1 - R.yy, -R.yz, -R.zx, -R.zy, 1 - R.zz};
                Vec3 b = ctr - R.dot(nbrCtr);
                const double ca[3] = {std::abs(a.x), std::abs(a.y), std::abs(a.z)};
                int i = 0;
                for (int k = 1; k < 3; ++k)
                    if (ca[k] > ca[i]) i = k;
                double* rows[3] = {&A.xx, &A.yx, &A.zx};
                for (int j = 0; j < 3; ++j) rows[i][j] = j == i ? 1 : 0;
                (i == 0 ? b.x : i == 1 ? b.y : b.z) = 0;
                const double det = A.xx * A.yy * A.zz + A.xy * A.yz * A.zx + A.xz * A.yx * A.zy - A.xx * A.yz * A.zy -
                                   A.xy * A.yx * A.zz - A.xz * A.yy * A.zx;
                const T3 inv{(A.yy * A.zz - A.zy * A.yz) / det, (A.xz * A.zy - A.xy * A.zz) / det,
                             (A.xy * A.yz - A.xz * A.yy) / det, (A.zx * A.yz - A.yx * A.zz) / det,
                             (A.xx * A.zz - A.xz * A.zx) / det, (A.yx * A.xz - A.xx * A.yz) / det,
                             (A.yx * A.zy - A.yy * A.zx) / det, (A.xy * A.zx - A.xx * A.zy) / det,
                             (A.xx * A.yy - A.yx * A.xy) / det};
                t.centre = inv.dot(b);
            }
        }
        if (t.type == Type::translational) t.separation = delta;
        t.complete = true;
    }
    const Vec3 nbrCtrT = t.transformPosition(nbrCtr);
    const double dist = mag(ctr - nbrCtrT);
    if (dist > lengthScale * matchTolerance)
        throw std::runtime_error("patches " + name + " and " + nbrName +
                                 " are potentially not geometrically similar enough to be coupled (distance between "
                                 "the transformed centres " +
                                 num16(dist) + " > " + num16(lengthScale * matchTolerance) + ")");
    return t;
}

std::vector<label> orderCyclics13(PolyMesh& m, const io::MeshExtras& extras) {
    std::vector<label> perm(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) perm[static_cast<std::size_t>(f)] = f;
    std::vector<label> rotateBy(static_cast<std::size_t>(m.nFaces()), 0);
    bool any = false;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (m.patches[p].type != "cyclic") continue;
        std::size_t q = m.patches.size();
        for (std::size_t j = 0; j < m.patches.size(); ++j)
            if (m.patches[j].name == m.patches[p].coupling.neighbourPatch) q = j;
        if (q == m.patches.size())
            throw std::runtime_error("cyclic patch " + m.patches[p].name + ": no neighbourPatch");
        if (q < p) continue;
        const Patch& po = m.patches[p];
        const Patch& pn = m.patches[q];
        if (po.size != pn.size || po.size == 0) continue;
        const auto faceList = [&](const Patch& pp) {
            FaceVerts fl;
            for (label f = pp.start; f < pp.start + pp.size; ++f) fl.emplace_back(m.face(f), m.face(f) + m.faceSize(f));
            return fl;
        };
        const FaceVerts fo = faceList(po), fn = faceList(pn);
        const CyclicTransform13 tN = CyclicTransform13::fromDict(extras.patches[q].dict, false);
        std::vector<label> om, op, nm, np;
        order13(m.points, fo, fn, om, op, nm, np, &tN);
        for (label k = 0; k < po.size; ++k) {
            const std::size_t K = static_cast<std::size_t>(k);
            perm[static_cast<std::size_t>(po.start + k)] = po.start + om[K];
            rotateBy[static_cast<std::size_t>(po.start + om[K])] = op[K];
            perm[static_cast<std::size_t>(pn.start + k)] = pn.start + nm[K];
            rotateBy[static_cast<std::size_t>(pn.start + nm[K])] = np[K];
        }
        any = true;
    }
    if (!any) return {};
    std::vector<label> oldOf(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) oldOf[static_cast<std::size_t>(perm[static_cast<std::size_t>(f)])] = f;
    PolyMesh re = m;
    re.faceVertices.resize(static_cast<std::size_t>(m.faceOffsets[static_cast<std::size_t>(m.nInternalFaces())]));
    re.faceOffsets.resize(static_cast<std::size_t>(m.nInternalFaces()) + 1);
    re.owner.resize(static_cast<std::size_t>(m.nInternalFaces()));
    for (label nf = m.nInternalFaces(); nf < m.nFaces(); ++nf) {
        const label f = oldOf[static_cast<std::size_t>(nf)];
        const label n = m.faceSize(f);
        const label r = rotateBy[static_cast<std::size_t>(nf)];
        for (label k = 0; k < n; ++k) re.faceVertices.push_back(m.face(f)[(k + r) % n]);
        re.faceOffsets.push_back(static_cast<label>(re.faceVertices.size()));
        re.owner.push_back(m.owner[static_cast<std::size_t>(f)]);
    }
    m = std::move(re);
    return oldOf;
}


void setCyclicPositionSync13(HexRefinement& hex, const io::MeshExtras& extras) {
    const PolyMesh& mesh = hex.mesh();
    struct State {
        std::vector<CyclicTransform13> toSide;  // partner -> this side
        std::vector<label> facePatch;
        std::vector<char> onFirst;
        std::unordered_map<std::uint64_t, label> edgePatch;  // a cyclic face's edge -> its patch
    };
    auto st = std::make_shared<State>();
    st->toSide.resize(mesh.patches.size());
    st->facePatch.assign(static_cast<std::size_t>(mesh.nFaces()), -1);
    st->onFirst.assign(mesh.points.size(), 0);
    const auto ekey = [](label a, label b) {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
    };
    bool anyCyclic = false;
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& pa = mesh.patches[pi];
        for (label f = pa.start; f < pa.start + pa.size; ++f) st->facePatch[static_cast<std::size_t>(f)] = static_cast<label>(pi);
        if (pa.type != "cyclic" || pa.size == 0 || pi >= extras.patches.size()) continue;
        std::size_t q = mesh.patches.size();
        for (std::size_t j = 0; j < mesh.patches.size(); ++j)
            if (mesh.patches[j].name == pa.coupling.neighbourPatch) q = j;
        if (q == mesh.patches.size()) continue;
        const CyclicTransform13 t = CyclicTransform13::fromDict(extras.patches[pi].dict, false);
        const auto centre = [&](label f) {
            return faceCentre13(mesh.points, std::vector<label>(mesh.face(f), mesh.face(f) + mesh.faceSize(f)));
        };
        const Vec3 ca = centre(pa.start), cb = centre(mesh.patches[q].start);
        const CyclicTransform13 ti = t.inverse();
        st->toSide[pi] = mag(t.transformPosition(cb) - ca) <= mag(ti.transformPosition(cb) - ca) ? t : ti;
        anyCyclic = true;
        for (label f = pa.start; f < pa.start + pa.size; ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            for (label k = 0; k < n; ++k) {
                st->edgePatch.emplace(ekey(v[k], v[(k + 1) % n]), static_cast<label>(pi));
                if (q > pi) st->onFirst[static_cast<std::size_t>(v[k])] = 1;
            }
        }
    }
    if (!anyCyclic) {
        hex.setCoupledPositionSync(nullptr, nullptr);
        return;
    }
    const auto cmax = [](const Vec3& x, const Vec3& y) {
        return Vec3{std::max(x.x, y.x), std::max(x.y, y.y), std::max(x.z, y.z)};
    };
    hex.setCoupledPositionSync(
        [st, cmax, ekey](label p0, label p1, label q0, label q1, Vec3& x, Vec3& y) {
            const bool xFirst = st->onFirst[static_cast<std::size_t>(p0)] && st->onFirst[static_cast<std::size_t>(p1)];
            const auto ix = st->edgePatch.find(ekey(p0, p1)), iy = st->edgePatch.find(ekey(q0, q1));
            if (ix == st->edgePatch.end() || iy == st->edgePatch.end()) return;
            const label px = ix->second, py = iy->second;
            Vec3& m = xFirst ? x : y;
            Vec3& sl = xFirst ? y : x;
            const label pm = xFirst ? px : py, ps = xFirst ? py : px;
            m = cmax(m, st->toSide[static_cast<std::size_t>(pm)].transformPosition(sl));
            sl = st->toSide[static_cast<std::size_t>(ps)].transformPosition(m);
        },
        [st, cmax](label fa, label fb, Vec3& x, Vec3& y) {
            const label pa = st->facePatch[static_cast<std::size_t>(fa)];
            const label pb = st->facePatch[static_cast<std::size_t>(fb)];
            const Vec3 xb = st->toSide[static_cast<std::size_t>(pb)].transformPosition(x);
            x = cmax(x, st->toSide[static_cast<std::size_t>(pa)].transformPosition(y));
            y = cmax(y, xb);
        });
}

}  // namespace vela::utilities
