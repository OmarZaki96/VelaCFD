// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/lagrangian/pair_collision.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>

#include "vela/io/case.hpp"

#ifndef VELA_SINGLE_PRECISION
#include "../utilities/foam_octree.hpp"  // double only
#endif
#include "buckets.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::lagrangian {

#ifndef VELA_SINGLE_PRECISION
namespace oct = utilities::octree;
#endif

namespace {

constexpr scalar kVSmall = scalar(1e-300);
constexpr scalar kRootVSmall = scalar(1e-150);
constexpr scalar kSmall = scalar(1e-15);
constexpr scalar kPi = scalar(3.14159265358979323846);

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

struct BBox {
    Vec3 lo, hi;
};

bool overlaps(const BBox& a, const BBox& b) {
    return a.lo.x <= b.hi.x && a.lo.y <= b.hi.y && a.lo.z <= b.hi.z && b.lo.x <= a.hi.x && b.lo.y <= a.hi.y &&
           b.lo.z <= a.hi.z;
}

// face::centre: area-weighted triangle centres around the point average.
Vec3 faceCentreOF(const PolyMesh& m, label f) {
    const label* v = m.face(f);
    const label n = m.faceSize(f);
    auto P = [&](label i) { return m.points[static_cast<std::size_t>(v[i])]; };
    if (n == 3) return (scalar(1) / scalar(3)) * (P(0) + P(1) + P(2));
    Vec3 c{0, 0, 0};
    for (label i = 0; i < n; ++i) c += P(i);
    c /= scalar(n);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const Vec3 next = P((i + 1) % n);
        const Vec3 ttc = P(i) + next + c;
        const scalar ta = mag(crossOF(P(i) - c, next - c));
        sumA += ta;
        sumAc += ta * ttc;
    }
    return sumA > kVSmall ? sumAc / (3 * sumA) : c;
}

// OpenFOAM 13 face::centre (face::areaAndCentre): triangle centres around
// the point average, weighted by their area projected on the face normal.
Vec3 faceCentre13(const PolyMesh& m, label f) {
    const label* v = m.face(f);
    const label n = m.faceSize(f);
    auto P = [&](label i) { return m.points[static_cast<std::size_t>(v[i])]; };
    if (n == 3) return (scalar(1) / scalar(3)) * (P(0) + P(1) + P(2));
    Vec3 c{0, 0, 0};
    for (label i = 0; i < n; ++i) c += P(i);
    c /= scalar(n);
    Vec3 sumA{0, 0, 0};
    for (label i = 0; i < n; ++i) sumA += crossOF(P((i + 1) % n) - P(i), c - P(i));
    const scalar mA = mag(sumA);
    const Vec3 hat = mA > 0 ? sumA / mA : Vec3{0, 0, 0};
    scalar sumAn = 0;
    Vec3 sumAnc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const Vec3 next = P((i + 1) % n);
        const Vec3 a = crossOF(next - P(i), c - P(i));
        const Vec3 tc = P(i) + next + c;
        const scalar an = dotOF(a, hat);
        sumAn += an;
        sumAnc += an * tc;
    }
    return sumAn > kVSmall ? (scalar(1) / scalar(3)) * sumAnc / sumAn : c;
}

// triangle::nearestPointClassify (distance and nearest point only).
VELA_HD inline void nearestOnTri(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p, Vec3& near, scalar& dist) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = dotOF(ab, ap), d2 = dotOF(ac, ap);
    if (d1 <= 0 && d2 <= 0) {
        near = a;
        dist = mag(a - p);
        return;
    }
    const Vec3 bp = p - b;
    const scalar d3 = dotOF(ab, bp), d4 = dotOF(ac, bp);
    if (d3 >= 0 && d4 <= d3) {
        near = b;
        dist = mag(b - p);
        return;
    }
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        if ((d1 - d3) < kRootVSmall) {
            near = a;
            dist = mag(a - p);
            return;
        }
        const scalar v = d1 / (d1 - d3);
        near = a + v * ab;
        dist = mag(near - p);
        return;
    }
    const Vec3 cp = p - c;
    const scalar d5 = dotOF(ab, cp), d6 = dotOF(ac, cp);
    if (d6 >= 0 && d5 <= d6) {
        near = c;
        dist = mag(c - p);
        return;
    }
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        if ((d2 - d6) < kRootVSmall) {
            near = a;
            dist = mag(a - p);
            return;
        }
        const scalar w = d2 / (d2 - d6);
        near = a + w * ac;
        dist = mag(near - p);
        return;
    }
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        if (((d4 - d3) + (d5 - d6)) < kRootVSmall) {
            near = b;
            dist = mag(b - p);
            return;
        }
        const scalar w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        near = b + w * (c - b);
        dist = mag(near - p);
        return;
    }
    if ((va + vb + vc) < kRootVSmall) {
        near = (scalar(1) / scalar(3)) * (a + b + c);
        dist = mag(near - p);
        return;
    }
    const scalar denom = scalar(1) / (va + vb + vc);
    const scalar v = vb * denom, w = vc * denom;
    near = a + ab * v + ac * w;
    dist = mag(near - p);
}

// face::nearestPoint: the nearest of the triangles (f[i], f[i+1], centre);
// P(i): the face's i-th point.
template <class Pts>
VELA_HD inline void nearestOnPoints(Pts P, label n, const Vec3& ctr, const Vec3& p, Vec3& near, scalar& dist) {
    if (n == 3) {
        nearestOnTri(P(0), P(1), P(2), p, near, dist);
        return;
    }
    dist = scalar(1e15);  // GREAT
    near = p;
    for (label i = 0; i < n; ++i) {
        const Vec3 next = P(i + 1 < n ? i + 1 : 0);
        Vec3 q;
        scalar d;
        nearestOnTri(P(i), next, ctr, p, q, d);
        if (d < dist) {
            dist = d;
            near = q;
        }
    }
}

VELA_HD inline void nearestOnFace(const TrackMeshView& m, label f, const Vec3& ctr, const Vec3& p, Vec3& near,
                                  scalar& dist) {
    const label o = m.faceOffsets[f];
    const label* v = m.faceVertices + o;
    const Vec3* pts = m.points;
    nearestOnPoints([&](label i) { return pts[v[i]]; }, m.faceOffsets[f + 1] - o, ctr, p, near, dist);
}

// face::centre and face::unitNormal of a face given by its points.
[[maybe_unused]] Vec3 faceCentreOf(const std::vector<Vec3>& P) {
    const std::size_t n = P.size();
    if (n == 3) return (scalar(1) / scalar(3)) * (P[0] + P[1] + P[2]);
    Vec3 c{0, 0, 0};
    for (const Vec3& q : P) c += q;
    c /= scalar(n);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 next = P[(i + 1) % n];
        const Vec3 ttc = P[i] + next + c;
        const scalar ta = mag(crossOF(P[i] - c, next - c));
        sumA += ta;
        sumAc += ta * ttc;
    }
    return sumA > kVSmall ? sumAc / (3 * sumA) : c;
}

[[maybe_unused]] Vec3 faceUnitNormalOf(const std::vector<Vec3>& P) {
    const std::size_t n = P.size();
    Vec3 a{0, 0, 0};
    if (n == 3) {
        a = scalar(0.5) * crossOF(P[1] - P[0], P[2] - P[0]);
    } else {
        Vec3 c{0, 0, 0};
        for (const Vec3& q : P) c += q;
        c /= scalar(n);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3 next = i + 1 < n ? P[i + 1] : P[0];
            a += scalar(0.5) * crossOF(next - P[i], c - P[i]);
        }
    }
    const scalar m = mag(a);
    return m < kRootVSmall ? Vec3{0, 0, 0} : a / m;
}

// HashTable<label> iteration (toc) of the keys inserted in this order into
// a table first sized for `sizeHint` entries.
std::vector<label> hashToc(const std::vector<label>& keys, label sizeHint) {
    auto canonical = [](label n) -> label {
        if (n < 1) return 0;
        label p = 8;
        while (p < n) p <<= 1;
        return p;
    };
    label cap = canonical(sizeHint);
    std::vector<std::vector<label>> b(static_cast<std::size_t>(cap));  // chain head at the back
    std::size_t size = 0;
    auto resize = [&](label newCap) {
        newCap = canonical(newCap);
        std::vector<std::vector<label>> nb(static_cast<std::size_t>(newCap));
        for (auto& chain : b)
            for (auto it = chain.rbegin(); it != chain.rend(); ++it)
                nb[static_cast<std::size_t>(*it & (newCap - 1))].push_back(*it);
        b.swap(nb);
        cap = newCap;
    };
    for (label k : keys) {
        if (cap == 0) resize(2);
        b[static_cast<std::size_t>(k & (cap - 1))].push_back(k);
        ++size;
        if (static_cast<double>(size) / static_cast<double>(cap) > 0.8) resize(2 * cap);
    }
    std::vector<label> out;
    out.reserve(keys.size());
    for (const auto& chain : b)
        for (auto it = chain.rbegin(); it != chain.rend(); ++it) out.push_back(*it);
    return out;
}

// Its first key.
[[maybe_unused]] label hashTocFirst(const std::vector<label>& keys, label sizeHint) {
    const std::vector<label> t = hashToc(keys, sizeHint);
    return t.empty() ? -1 : t.front();
}

#ifndef VELA_SINGLE_PRECISION
// InteractionLists' procBbRndExt: treeBoundBox(points) extended by
// Random(419715) (treeBoundBox::extend(rndGen, 1e-4)).
oct::Box procBoxRndExt(const PolyMesh& pm) {
    Vec3 lo{scalar(1e300), scalar(1e300), scalar(1e300)}, hi{scalar(-1e300), scalar(-1e300), scalar(-1e300)};
    for (const Vec3& p : pm.points) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    oct::Box root{lo, hi};
    CloudRandom rnd(419715);
    const double s = 1e-4;
    Vec3 span = root.max - root.min;
    const double minSpan = s * std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
    span =
        Vec3{std::max(span.x, scalar(minSpan)), std::max(span.y, scalar(minSpan)), std::max(span.z, scalar(minSpan))};
    Vec3 r1;
    r1.x = rnd.sample01();
    r1.y = rnd.sample01();
    r1.z = rnd.sample01();
    r1 = scalar(s) * r1;
    root.min = root.min - Vec3{r1.x * span.x, r1.y * span.y, r1.z * span.z};
    Vec3 r2;
    r2.x = rnd.sample01();
    r2.y = rnd.sample01();
    r2.z = rnd.sample01();
    r2 = scalar(s) * r2;
    root.max = root.max + Vec3{r2.x * span.x, r2.y * span.y, r2.z * span.z};
    return root;
}
#endif

// Byte buffers to and from the given ranks (sizes first).
std::vector<std::vector<unsigned char>> exchangeBytes(const std::vector<std::vector<unsigned char>>& out,
                                                      const std::vector<char>& sendTo,
                                                      const std::vector<char>& recvFrom, int tag) {
    // This rank's own part (referral through cyclic transforms) is copied.
    const int nr = parallel::nRanks(), me = parallel::myRank();
    std::vector<long long> nOut(static_cast<std::size_t>(nr)), nIn(static_cast<std::size_t>(nr), 0);
    for (int q = 0; q < nr; ++q)
        nOut[static_cast<std::size_t>(q)] = static_cast<long long>(out[static_cast<std::size_t>(q)].size());
    std::vector<std::vector<unsigned char>> in(static_cast<std::size_t>(nr));
    if (sendTo[static_cast<std::size_t>(me)] && recvFrom[static_cast<std::size_t>(me)])
        in[static_cast<std::size_t>(me)] = out[static_cast<std::size_t>(me)];
    if (!parallel::active()) return in;
    {
        parallel::Exchange ex;
        for (int q = 0; q < nr; ++q)
            if (q != me && recvFrom[static_cast<std::size_t>(q)])
                ex.receive(q, tag, &nIn[static_cast<std::size_t>(q)], sizeof(long long));
        for (int q = 0; q < nr; ++q)
            if (q != me && sendTo[static_cast<std::size_t>(q)])
                ex.send(q, tag, &nOut[static_cast<std::size_t>(q)], sizeof(long long));
        ex.waitAll();
    }
    parallel::Exchange ex;
    for (int q = 0; q < nr; ++q) {
        if (q == me) continue;
        in[static_cast<std::size_t>(q)].resize(static_cast<std::size_t>(nIn[static_cast<std::size_t>(q)]));
        if (nIn[static_cast<std::size_t>(q)] > 0)
            ex.receive(q, tag + 1, in[static_cast<std::size_t>(q)].data(), in[static_cast<std::size_t>(q)].size());
    }
    for (int q = 0; q < nr; ++q)
        if (q != me && sendTo[static_cast<std::size_t>(q)] && !out[static_cast<std::size_t>(q)].empty())
            ex.send(q, tag + 1, out[static_cast<std::size_t>(q)].data(), out[static_cast<std::size_t>(q)].size());
    ex.waitAll();
    return in;
}

template <class T>
void putBytes(std::vector<unsigned char>& b, const T& v) {
    const auto* p = reinterpret_cast<const unsigned char*>(&v);
    b.insert(b.end(), p, p + sizeof(T));
}
template <class T>
T getBytes(const unsigned char*& p) {
    T v;
    std::memcpy(&v, p, sizeof(T));
    p += sizeof(T);
    return v;
}

// A parcel as referred to another processor.
struct RefParcel {
    Vec3 pos, U, L;
    scalar d, rho, nParticle, age;
    label origProc, origId;
};

VELA_HD inline Vec3 normalisedOF(const Vec3& v) {
    const scalar s = mag(v);
    return s < kRootVSmall ? Vec3{0, 0, 0} : v / s;
}

VELA_HD inline scalar pow025(scalar x) { return std::sqrt(std::sqrt(x)); }

// Collision records of one parcel while it is evaluated.
struct Records {
    label nP = 0, nW = 0;
    long long pId[kPairRecords];
    Vec3 pData[kPairRecords];
    bool pAcc[kPairRecords];
    Vec3 wRel[kWallRecords], wData[kWallRecords];
    bool wAcc[kWallRecords];
    bool overflow = false;

    // CollisionRecordList::matchPairRecord (index, -1 on overflow).
    VELA_HD int matchPair(long long id) {
        for (int i = 0; i < nP; ++i)
            if (pId[i] == id) {
                pAcc[i] = true;
                return i;
            }
        if (nP == kPairRecords) {
            overflow = true;
            return -1;
        }
        pId[nP] = id;
        pData[nP] = Vec3{0, 0, 0};
        pAcc[nP] = true;
        return nP++;
    }
    // matchWallRecord: aligned within the angle given by |pRel|/radius.
    VELA_HD int matchWall(const Vec3& pRel, scalar radius, bool& bad) {
        for (int i = 0; i < nW; ++i) {
            const scalar m0 = mag(wRel[i]), m1 = mag(pRel);
            const scalar cosAcc = m1 / radius;
            if (cosAcc > scalar(1) + scalar(1e-6)) bad = true;
            if (dotOF(pRel, wRel[i]) / (m0 * m1) > cosAcc) {
                wRel[i] = pRel;
                wAcc[i] = true;
                return i;
            }
        }
        if (nW == kWallRecords) {
            overflow = true;
            return -1;
        }
        wRel[nW] = pRel;
        wData[nW] = Vec3{0, 0, 0};
        wAcc[nW] = true;
        return nW++;
    }
};

}  // namespace

PairCollision::PairCollision(const io::Dictionary& coeffs, const TrackMesh& mesh, scalar E, scalar nu,
                             const std::string& file, const std::vector<parallel::ProcessorPatch>* procPatches)
    : mesh_(mesh), file_(file) {
    const PolyMesh& pm = mesh.mesh();
    for (const Patch& p : pm.patches) {
        const std::string& t = p.type;
        // An untransformed cyclicAMI adds no referred interactions in a
        // serial run (InteractionLists only refers cells through coupling
        // transforms); the direct lists are geometric.
        const std::string& tr = p.coupling.transform;
        if (t == "cyclicAMI" && (tr.empty() || tr == "unknown" || tr == "coincidentFullMatch" || tr == "noOrdering"))
            continue;
        if (t == "processor" && parallel::active()) continue;  // referred parcels (InteractionLists)
        // Translational cyclics: referred parcels through the separation
        // (processorPatches() refuses rotational processorCyclics).
        if (t == "processorCyclic" && parallel::active()) continue;
        if (t == "cyclic") {
            const Patch* nbr = nullptr;
            for (const Patch& q : pm.patches)
                if (q.name == p.coupling.neighbourPatch) nbr = &q;
            bool identity = true;
            if (nbr && p.size > 0 && nbr->size == p.size)
                (void)cyclicForwardTransform(pm, mesh.geometry(), p, *nbr, identity);
            if (identity) continue;
        }
        if (t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "processor" || t == "processorCyclic" ||
            t == "cyclicSlip")
            refuse("pairCollision",
                   file + ": pair collisions across coupled patches (" + p.name + ") are not supported yet");
    }
    maxInteractionDistance_ = coeffs.get<scalar>("maxInteractionDistance");
    (void)coeffs.getOrDefault<bool>("writeReferredParticleCloud", false);
    UName_ = coeffs.getOrDefault<std::string>("U", "U");
    const std::string pairModel = coeffs.get<std::string>("pairModel");
    if (pairModel != "pairSpringSliderDashpot")
        refuse("pairModel", file + ": pair model " + pairModel + " is not supported yet (pairSpringSliderDashpot)");
    const io::Dictionary& pc = coeffs.subDict(pairModel + "Coeffs");
    forceRampTime_ = pc.getOrDefault<scalar>("forceRampTime", scalar(-1));
    alpha_ = pc.get<scalar>("alpha");
    b_ = pc.get<scalar>("b");
    mu_ = pc.get<scalar>("mu");
    cohesionEnergyDensity_ = pc.get<scalar>("cohesionEnergyDensity");
    collisionResolutionSteps_ = pc.get<scalar>("collisionResolutionSteps");
    useEquivalentSize_ = pc.get<bool>("useEquivalentSize");
    if (useEquivalentSize_) volumeFactor_ = pc.get<scalar>("volumeFactor");
    Estar_ = E / (scalar(2) * (scalar(1) - nu * nu));
    const scalar G = E / (scalar(2) * (scalar(1) + nu));
    Gstar_ = G / (scalar(2) * (scalar(2) - nu));
    cohesion_ = std::abs(cohesionEnergyDensity_) > kVSmall;
    if (cohesion_)
        refuse("cohesionEnergyDensity", file +
                                            ": cohesion between parcels (pairSpringSliderDashpot "
                                            "cohesionEnergyDensity) is not supported yet");

    const std::string wallModel = coeffs.get<std::string>("wallModel");
    if (wallModel != "wallLocalSpringSliderDashpot" && wallModel != "wallSpringSliderDashpot")
        refuse("wallModel", file + ": wall model " + wallModel +
                                " is not supported yet (wallSpringSliderDashpot, wallLocalSpringSliderDashpot)");
    wallLocal_ = wallModel == "wallLocalSpringSliderDashpot";
    const io::Dictionary& wc = coeffs.subDict(wallModel + "Coeffs");
    wallCollisionResolutionSteps_ = wc.get<scalar>("collisionResolutionSteps");
    wallUseEquivalentSize_ = wc.get<bool>("useEquivalentSize");
    if (wallUseEquivalentSize_) wallVolumeFactor_ = wc.get<scalar>("volumeFactor");
    // The wall properties: per wall patch (local), or one set for all walls.
    auto wallProps = [&](const io::Dictionary& d) {
        const scalar wnu = d.get<scalar>("poissonsRatio"), wE = d.get<scalar>("youngsModulus");
        WallProps w;
        w.Estar = scalar(1) / ((scalar(1) - nu * nu) / E + (scalar(1) - wnu * wnu) / wE);
        w.Gstar = scalar(1) / (scalar(2) * ((scalar(2) + nu - nu * nu) / E + (scalar(2) + wnu - wnu * wnu) / wE));
        w.alpha = d.get<scalar>("alpha");
        w.b = d.get<scalar>("b");
        w.mu = d.get<scalar>("mu");
        w.cohesionEnergyDensity = d.get<scalar>("cohesionEnergyDensity");
        w.cohesion = std::abs(w.cohesionEnergyDensity) > kVSmall ? 1 : 0;
        return w;
    };
    patchMap_.assign(pm.patches.size(), -1);
    if (!wallLocal_) {
        wallPropsHost_.push_back(wallProps(wc));
        maxEstarIndex_ = 0;
        for (std::size_t i = 0; i < pm.patches.size(); ++i)
            if (pm.patches[i].type == "wall") patchMap_[i] = 0;
    }
    scalar maxEstar = scalar(-1e15);
    for (std::size_t i = 0; wallLocal_ && i < pm.patches.size(); ++i) {
        if (pm.patches[i].type != "wall") continue;
        const WallProps w = wallProps(wc.subDict(pm.patches[i].name));
        patchMap_[i] = static_cast<label>(wallPropsHost_.size());
        if (w.Estar > maxEstar) {
            maxEstarIndex_ = static_cast<label>(wallPropsHost_.size());
            maxEstar = w.Estar;
        }
        wallPropsHost_.push_back(w);
    }
    wallProps_.assign(wallPropsHost_);
    patchMapDev_.assign(patchMap_);
    failed_ = Array<label>(1);
    par_ = parallel::active();
    buildInteractionLists();
    findTransforms(procPatches);
    refer_ = par_ || !transforms_.empty();
    if (refer_) buildReferredLists();
}

void PairCollision::findTransforms(const std::vector<parallel::ProcessorPatch>* procPatches) {
    // globalIndexAndTransform::determineTransforms for translational
    // couplings: each coupled patch's uniform separation (neighbour face
    // centre - face centre, face 0), patch by patch, kept unless it matches
    // one already listed (same sign, matchTolerance 1e-4); then all ranks'
    // lists in rank order, kept unless they match either sign.
    using sz = std::size_t;
    const PolyMesh& pm = mesh_.mesh();
    const std::vector<Vec3>& Cf = mesh_.geometry().faceCentres;
    const scalar tol = scalar(1e-4), kSmall = scalar(1e-15), kVSmallT = scalar(1e-300);
    auto match = [&](const std::vector<Vec3>& list, const Vec3& t, bool bothSigns) {
        for (const Vec3& r : list) {
            const scalar m = std::sqrt(std::max(dot(t, t), dot(r, r)));
            if (mag(r - t) / (m + kVSmallT) / tol < 1) return true;
            if (bothSigns && mag(r + t) / (m + kVSmallT) / tol < 1) return true;
        }
        return false;
    };
    // processorCyclic: the neighbour's face-0 centre, for both halves of
    // the cyclic it refers to.
    std::vector<Vec3> procSep(pm.patches.size(), Vec3{});
    std::vector<char> hasProcSep(pm.patches.size(), 0);
    if (par_ && procPatches && parallel::rotationalProcessorCyclics(*procPatches, mesh_.geometry()))
        refuse("pairCollision",
               file_ + ": pair collisions across rotational cyclic patches split between processors are not "
                       "supported yet");
    if (par_ && procPatches) {
        std::vector<Vec3> mine, theirs;
        std::vector<const parallel::ProcessorPatch*> cyc;
        for (const auto& pp : *procPatches)
            if (pp.tag != 0 && pp.size > 0) cyc.push_back(&pp);
        mine.resize(cyc.size());
        theirs.resize(cyc.size());
        {
            parallel::Exchange ex;
            for (sz i = 0; i < cyc.size(); ++i) {
                mine[i] = Cf[static_cast<sz>(cyc[i]->start)];
                ex.receive(cyc[i]->neighbProcNo, 7591 + cyc[i]->tag, &theirs[i], sizeof(Vec3));
            }
            for (sz i = 0; i < cyc.size(); ++i) ex.send(cyc[i]->neighbProcNo, 7591 + cyc[i]->tag, &mine[i], sizeof(Vec3));
            ex.waitAll();
        }
        for (sz i = 0; i < cyc.size(); ++i) {
            const label r = cyc[i]->referPatch;
            const Vec3 sep = theirs[i] - mine[i];
            procSep[static_cast<sz>(r)] = sep;
            hasProcSep[static_cast<sz>(r)] = 1;
            for (sz k = 0; k < pm.patches.size(); ++k)
                if (pm.patches[k].name == pm.patches[static_cast<sz>(r)].coupling.neighbourPatch) {
                    procSep[k] = Vec3{} - sep;
                    hasProcSep[k] = 1;
                }
        }
    }
    std::vector<Vec3> local;
    for (sz i = 0; i < pm.patches.size(); ++i) {
        const Patch& p = pm.patches[i];
        Vec3 sep{};
        bool has = false;
        if (p.type == "cyclic" && p.coupling.hasSeparation) {
            // a specified separationVector replaces the computed one
            sep = p.coupling.separation;
            has = p.size > 0 || hasProcSep[i];
        } else if (p.type == "cyclic" && p.size > 0) {
            for (const Patch& q : pm.patches)
                if (q.name == p.coupling.neighbourPatch && q.size == p.size) {
                    sep = Cf[static_cast<sz>(q.start)] - Cf[static_cast<sz>(p.start)];
                    has = true;
                }
        } else if (p.type == "cyclic" && hasProcSep[i]) {
            sep = procSep[i];
            has = true;
        }
        if (!has || mag(sep) <= kSmall) continue;
        if (!match(local, sep, false)) local.push_back(sep);
    }
    std::vector<Vec3> all = local;
    if (par_) all = parallel::allGathervOf(local);  // rank order
    transforms_.clear();
    for (const Vec3& t : all)
        if (mag(t) > kSmall && !match(transforms_, t, true)) transforms_.push_back(t);
    if (transforms_.size() > 3)
        refuse("pairCollision", file_ + ": pair collisions with more than 3 independent cyclic transforms");
    // determineTransformPermutations: t &= transforms_[b] (or its inverse).
    std::size_t nP = 1;
    for (std::size_t b = 0; b < transforms_.size(); ++b) nP *= 3;
    permutation_.assign(nP, Vec3{});
    for (std::size_t k = 0; k < nP; ++k) {
        Vec3 t{};
        std::size_t idx = k;
        for (std::size_t b = 0; b < transforms_.size(); ++b) {
            const int w = static_cast<int>(idx % 3) - 1;
            idx /= 3;
            if (w > 0) t = t + transforms_[b];
            if (w < 0) t = t + (Vec3{} - transforms_[b]);
        }
        permutation_[k] = t;
    }
}

void PairCollision::buildInteractionLists() {
    using sz = std::size_t;
    const PolyMesh& pm = mesh_.mesh();
    const label nc = pm.nCells, ni = pm.nInternalFaces();
    const auto& co = mesh_.cellOffsets();
    const auto& cf = mesh_.cellFaces();
    // Cell bounding boxes (of the cell points).
    std::vector<BBox> bb(static_cast<sz>(nc));
    for (label c = 0; c < nc; ++c) {
        BBox b{{scalar(1e300), scalar(1e300), scalar(1e300)}, {scalar(-1e300), scalar(-1e300), scalar(-1e300)}};
        for (label k = co[static_cast<sz>(c)]; k < co[static_cast<sz>(c) + 1]; ++k) {
            const label f = cf[static_cast<sz>(k)];
            const label* v = pm.face(f);
            for (label j = 0; j < pm.faceSize(f); ++j) {
                const Vec3& p = pm.points[static_cast<sz>(v[j])];
                b.lo = Vec3{std::min(b.lo.x, p.x), std::min(b.lo.y, p.y), std::min(b.lo.z, p.z)};
                b.hi = Vec3{std::max(b.hi.x, p.x), std::max(b.hi.y, p.y), std::max(b.hi.z, p.z)};
            }
        }
        bb[static_cast<sz>(c)] = b;
    }
    const Vec3 ext{maxInteractionDistance_, maxInteractionDistance_, maxInteractionDistance_};
    // Uniform bins of cell boxes (by box centre), sized by the largest box.
    BBox all{{scalar(1e300), scalar(1e300), scalar(1e300)}, {scalar(-1e300), scalar(-1e300), scalar(-1e300)}};
    Vec3 maxSize{0, 0, 0};
    for (const BBox& b : bb) {
        all.lo = Vec3{std::min(all.lo.x, b.lo.x), std::min(all.lo.y, b.lo.y), std::min(all.lo.z, b.lo.z)};
        all.hi = Vec3{std::max(all.hi.x, b.hi.x), std::max(all.hi.y, b.hi.y), std::max(all.hi.z, b.hi.z)};
        maxSize = Vec3{std::max(maxSize.x, b.hi.x - b.lo.x), std::max(maxSize.y, b.hi.y - b.lo.y),
                       std::max(maxSize.z, b.hi.z - b.lo.z)};
    }
    int nb[3];
    scalar h[3];
    const scalar lo[3] = {all.lo.x, all.lo.y, all.lo.z},
                 span[3] = {all.hi.x - all.lo.x, all.hi.y - all.lo.y, all.hi.z - all.lo.z};
    const scalar ms[3] = {maxSize.x, maxSize.y, maxSize.z};
    for (int d = 0; d < 3; ++d) {
        h[d] = std::max(ms[d] + 2 * maxInteractionDistance_, span[d] / 256 + scalar(1e-300));
        nb[d] = std::max(1, std::min(256, static_cast<int>(span[d] / h[d]) + 1));
    }
    auto binOf = [&](scalar x, int d) {
        const int i = static_cast<int>((x - lo[d]) / h[d]);
        return std::max(0, std::min(nb[d] - 1, i));
    };
    std::vector<std::vector<label>> bins(static_cast<sz>(nb[0]) * nb[1] * nb[2]);
    auto binIndex = [&](int i, int j, int k) { return (static_cast<sz>(k) * nb[1] + j) * nb[0] + i; };
    for (label c = 0; c < nc; ++c) {
        const BBox& b = bb[static_cast<sz>(c)];
        bins[binIndex(binOf((b.lo.x + b.hi.x) / 2, 0), binOf((b.lo.y + b.hi.y) / 2, 1),
                      binOf((b.lo.z + b.hi.z) / 2, 2))]
            .push_back(c);
    }
    // The direct interaction list of a cell: the higher cells whose boxes
    // overlap its extended box, in the order v1912 finds them
    // (indexedOctree<treeDataCell> over all cells, findBox: a labelHashSet
    // sized for nCells/100, v2412 max(128, nCells/100), listed in
    // hash-table order). The pairs, and so
    // the order of the collision records, follow it.
    std::vector<label> dOff(static_cast<sz>(nc) + 1, 0), dl;
    std::vector<std::vector<label>> rd(static_cast<sz>(nc));
    std::vector<label> found;
#ifndef VELA_SINGLE_PRECISION
    const oct::Box root = procBoxRndExt(pm);
    auto cellOverlaps = [&](label shape, const oct::Box& box) {
        const BBox& b = bb[static_cast<sz>(shape)];
        return box.overlaps(oct::Box{b.lo, b.hi});
    };
    oct::Tree tree;
    tree.build(root, nc, cellOverlaps, 8, 10, 100.0);
    // v2412's findBox reserves max(128, nCells/100) entries first.
    const label dilHint = io::v2412Dialect() ? std::max<label>(128, nc / 100) : nc / 100;
    for (label c = 0; c < nc; ++c) {
        const BBox& b = bb[static_cast<sz>(c)];
        tree.findBox(oct::Box{b.lo - ext, b.hi + ext}, cellOverlaps, found);
        for (label o : hashToc(found, dilHint)) {
            if (o <= c) continue;
            dl.push_back(o);
            rd[static_cast<sz>(o)].push_back(c);
        }
        dOff[static_cast<sz>(c) + 1] = static_cast<label>(dl.size());
    }
#else
    // Without the (double-precision) octree: ascending cell order.
    for (label c = 0; c < nc; ++c) {
        const BBox& b = bb[static_cast<sz>(c)];
        const BBox e{b.lo - ext, b.hi + ext};
        // Candidate centres lie within half the largest box of e.
        const int i0 = binOf(e.lo.x - ms[0] / 2, 0), i1 = binOf(e.hi.x + ms[0] / 2, 0);
        const int j0 = binOf(e.lo.y - ms[1] / 2, 1), j1 = binOf(e.hi.y + ms[1] / 2, 1);
        const int k0 = binOf(e.lo.z - ms[2] / 2, 2), k1 = binOf(e.hi.z + ms[2] / 2, 2);
        found.clear();
        for (int k = k0; k <= k1; ++k)
            for (int j = j0; j <= j1; ++j)
                for (int i = i0; i <= i1; ++i)
                    for (label o : bins[binIndex(i, j, k)])
                        if (o > c && overlaps(e, bb[static_cast<sz>(o)])) found.push_back(o);
        std::sort(found.begin(), found.end());
        for (label o : found) {
            dl.push_back(o);
            rd[static_cast<sz>(o)].push_back(c);
        }
        dOff[static_cast<sz>(c) + 1] = static_cast<label>(dl.size());
    }
#endif
    std::vector<label> rOff(static_cast<sz>(nc) + 1, 0), rl;
    for (label c = 0; c < nc; ++c) {
        auto& r = rd[static_cast<sz>(c)];
        std::sort(r.begin(), r.end());
        rl.insert(rl.end(), r.begin(), r.end());
        rOff[static_cast<sz>(c) + 1] = static_cast<label>(rl.size());
    }
    dilOffsets_.assign(dOff);
    dil_.assign(dl);
    rdilOffsets_.assign(rOff);
    rdil_.assign(rl);

    // Wall faces near each cell (face boxes against the extended cell box;
    // OpenFOAM's exact face/box test only removes faces too far to touch).
    std::vector<label> wallFaces;
    for (std::size_t i = 0; i < pm.patches.size(); ++i)
        if (pm.patches[i].type == "wall")
            for (label f = pm.patches[i].start; f < pm.patches[i].start + pm.patches[i].size; ++f)
                wallFaces.push_back(f);
    std::vector<Vec3> centre(static_cast<sz>(pm.nFaces())), normal(static_cast<sz>(pm.nFaces()));
    std::vector<std::vector<label>> perCell(static_cast<sz>(nc));
    const auto& Sf = mesh_.geometry().faceAreas;
    for (label f : wallFaces) {
        centre[static_cast<sz>(f)] = io::foundationDialect() ? faceCentre13(pm, f) : faceCentreOF(pm, f);
        const Vec3 s = Sf[static_cast<sz>(f)];
        normal[static_cast<sz>(f)] = normalisedOF(s);
        BBox fb{{scalar(1e300), scalar(1e300), scalar(1e300)}, {scalar(-1e300), scalar(-1e300), scalar(-1e300)}};
        const label* v = pm.face(f);
        for (label j = 0; j < pm.faceSize(f); ++j) {
            const Vec3& p = pm.points[static_cast<sz>(v[j])];
            fb.lo = Vec3{std::min(fb.lo.x, p.x), std::min(fb.lo.y, p.y), std::min(fb.lo.z, p.z)};
            fb.hi = Vec3{std::max(fb.hi.x, p.x), std::max(fb.hi.y, p.y), std::max(fb.hi.z, p.z)};
        }
        const BBox q{fb.lo - ext, fb.hi + ext};
        const int i0 = binOf(q.lo.x - ms[0] / 2, 0), i1 = binOf(q.hi.x + ms[0] / 2, 0);
        const int j0 = binOf(q.lo.y - ms[1] / 2, 1), j1 = binOf(q.hi.y + ms[1] / 2, 1);
        const int k0 = binOf(q.lo.z - ms[2] / 2, 2), k1 = binOf(q.hi.z + ms[2] / 2, 2);
        for (int k = k0; k <= k1; ++k)
            for (int j = j0; j <= j1; ++j)
                for (int i = i0; i <= i1; ++i)
                    for (label c : bins[binIndex(i, j, k)]) {
                        const BBox& b = bb[static_cast<sz>(c)];
                        if (overlaps(BBox{b.lo - ext, b.hi + ext}, fb)) perCell[static_cast<sz>(c)].push_back(f);
                    }
    }
    std::vector<label> wOff(static_cast<sz>(nc) + 1, 0), wl;
    for (label c = 0; c < nc; ++c) {
        auto& w = perCell[static_cast<sz>(c)];
        std::sort(w.begin(), w.end());
        w.erase(std::unique(w.begin(), w.end()), w.end());
        wl.insert(wl.end(), w.begin(), w.end());
        wOff[static_cast<sz>(c) + 1] = static_cast<label>(wl.size());
    }
    wfOffsets_.assign(wOff);
    wf_.assign(wl);
    faceCentre_.assign(centre);
    faceNormal_.assign(normal);
    (void)ni;
}

#ifdef VELA_SINGLE_PRECISION
void PairCollision::buildReferredLists() {
    // The referral search uses the double-precision octree of the mesh
    // utilities.
    refuse("parallel", file_ +
                           ": pair collisions in decomposed (-parallel) runs need a double-precision build "
                           "(VELA_SINGLE_PRECISION)");
}
#else
void PairCollision::buildReferredLists() {
    // InteractionLists::buildInteractionLists, the referred part, for
    // processors without coupling transforms: a cell (wall face) whose box
    // overlaps another processor's box extended by the interaction
    // distance is offered to it; that processor keeps the ones whose
    // extended box overlaps one of its cells, and tells the sender.
    using sz = std::size_t;
    const PolyMesh& pm = mesh_.mesh();
    const label nc = pm.nCells;
    const int nr = parallel::nRanks(), me = parallel::myRank();
    const auto& co = mesh_.cellOffsets();
    const auto& cf = mesh_.cellFaces();
    auto pointsBox = [&](const label* v, label n, BBox& b) {
        for (label j = 0; j < n; ++j) {
            const Vec3& p = pm.points[static_cast<sz>(v[j])];
            b.lo = Vec3{std::min(b.lo.x, p.x), std::min(b.lo.y, p.y), std::min(b.lo.z, p.z)};
            b.hi = Vec3{std::max(b.hi.x, p.x), std::max(b.hi.y, p.y), std::max(b.hi.z, p.z)};
        }
    };
    const BBox empty{{scalar(1e300), scalar(1e300), scalar(1e300)}, {scalar(-1e300), scalar(-1e300), scalar(-1e300)}};
    std::vector<BBox> bb(static_cast<sz>(nc), empty);
    for (label c = 0; c < nc; ++c)
        for (label k = co[static_cast<sz>(c)]; k < co[static_cast<sz>(c) + 1]; ++k) {
            const label f = cf[static_cast<sz>(k)];
            pointsBox(pm.face(f), pm.faceSize(f), bb[static_cast<sz>(c)]);
        }
    BBox procBb = empty;
    for (const Vec3& p : pm.points) {
        procBb.lo = Vec3{std::min(procBb.lo.x, p.x), std::min(procBb.lo.y, p.y), std::min(procBb.lo.z, p.z)};
        procBb.hi = Vec3{std::max(procBb.hi.x, p.x), std::max(procBb.hi.y, p.y), std::max(procBb.hi.z, p.z)};
    }
    const Vec3 ext{maxInteractionDistance_, maxInteractionDistance_, maxInteractionDistance_};
    const std::vector<BBox> allExt =
        par_ ? parallel::allGathervOf(std::vector<BBox>{BBox{procBb.lo - ext, procBb.hi + ext}})
             : std::vector<BBox>{BBox{procBb.lo - ext, procBb.hi + ext}};
    // findExtendedProcBbsInRange: every processor's extended box, moved by
    // each sign permutation of the transforms (this processor's own only
    // when moved), that overlaps this processor's box; in processor order,
    // the permutations with the first transform's sign outermost.
    struct InRange {
        BBox box;
        label trans;
        int proc;
    };
    std::vector<InRange> ePB;
    const std::size_t nT = transforms_.size();
    for (int q = 0; q < nr; ++q) {
        const BBox& e = allExt[static_cast<sz>(q)];
        if (nT == 0) {
            if (q != me && overlaps(procBb, e)) ePB.push_back({e, 0, q});
            continue;
        }
        const int n0 = 1, n1 = nT > 1 ? 1 : 0, n2 = nT > 2 ? 1 : 0;
        for (int i = -n0; i <= n0; ++i)
            for (int j = -n1; j <= n1; ++j)
                for (int k = -n2; k <= n2; ++k) {
                    if (i == 0 && j == 0 && k == 0 && q == me) continue;
                    const label tI = (i + 1) + (nT > 1 ? 3 * (j + 1) : 0) + (nT > 2 ? 9 * (k + 1) : 0);
                    const Vec3& t = permutation_[static_cast<sz>(tI)];
                    const BBox moved{e.lo + t, e.hi + t};
                    if (overlaps(procBb, moved)) ePB.push_back({moved, tI, q});
                }
    }

    // Cells in range of an extended box (the octree's cells), offered to
    // its processor with its transform.
    std::vector<std::vector<label>> offerCells(static_cast<sz>(nr)), offerCellT(static_cast<sz>(nr));
    std::vector<char> inRangeCell(static_cast<sz>(nc), 0);
    for (const InRange& r : ePB)
        for (label c = 0; c < nc; ++c)
            if (overlaps(bb[static_cast<sz>(c)], r.box)) {
                offerCells[static_cast<sz>(r.proc)].push_back(c);
                offerCellT[static_cast<sz>(r.proc)].push_back(r.trans);
                inRangeCell[static_cast<sz>(c)] = 1;
            }
    std::vector<label> rangeCells;
    for (label c = 0; c < nc; ++c)
        if (inRangeCell[static_cast<sz>(c)]) rangeCells.push_back(c);
    // indexedOctree<treeDataCell> over them, in treeBoundBox(points)
    // extended by Random(419715) (InteractionLists' procBbRndExt).
    const oct::Box root = procBoxRndExt(pm);
    auto shapeOverlaps = [&](label shape, const oct::Box& box) {
        const BBox& b = bb[static_cast<sz>(rangeCells[static_cast<sz>(shape)])];
        return box.overlaps(oct::Box{b.lo, b.hi});
    };
    oct::Tree tree;
    tree.build(root, static_cast<label>(rangeCells.size()), shapeOverlaps, 8, 10, 100.0);
    const label hint = static_cast<label>(rangeCells.size()) / 100;

    auto boxBytes = [](const std::vector<BBox>& v) {
        std::vector<unsigned char> b(v.size() * sizeof(BBox));
        if (!v.empty()) std::memcpy(b.data(), v.data(), b.size());
        return b;
    };
    // Offers (possibly empty) are exchanged with every other processor, and
    // with this one when there are transforms. Each offered box carries
    // its transform (the receiver moves it back: invTransformPosition).
    std::vector<char> talk(static_cast<sz>(nr), 1);
    talk[static_cast<sz>(me)] = nT > 0 ? 1 : 0;
    auto offerBytes = [&](const std::vector<BBox>& v, const std::vector<label>& t) {
        std::vector<unsigned char> b = boxBytes(v);
        for (label x : t) putBytes(b, x);
        return b;
    };
    auto bytesOffer = [&](const std::vector<unsigned char>& b, std::vector<label>& t) {
        const sz n = b.size() / (sizeof(BBox) + sizeof(label));
        std::vector<BBox> v(n);
        if (n) std::memcpy(v.data(), b.data(), n * sizeof(BBox));
        t.assign(n, 0);
        if (n) std::memcpy(t.data(), b.data() + n * sizeof(BBox), n * sizeof(label));
        for (sz i = 0; i < n; ++i) {
            const Vec3& tr = permutation_.empty() ? Vec3{} : permutation_[static_cast<sz>(t[i])];
            v[i] = BBox{v[i].lo - tr, v[i].hi - tr};
        }
        return v;
    };

    // Cells: offer, find the interacting real cells, answer.
    std::vector<std::vector<unsigned char>> out(static_cast<sz>(nr));
    for (int q = 0; q < nr; ++q) {
        std::vector<BBox> v;
        for (label c : offerCells[static_cast<sz>(q)]) v.push_back(bb[static_cast<sz>(c)]);
        out[static_cast<sz>(q)] = offerBytes(v, offerCellT[static_cast<sz>(q)]);
    }
    auto in = exchangeBytes(out, talk, talk, 7601);
    std::vector<std::vector<label>> rilInvTmp(static_cast<sz>(nc));
    std::vector<label> found;
    recvCells_.assign(static_cast<sz>(nr), 0);
    refCellFirst_.clear();
    std::vector<label> offT;
    for (int q = 0; q < nr; ++q) {
        const std::vector<BBox> offered = bytesOffer(in[static_cast<sz>(q)], offT);
        std::vector<unsigned char> keep(offered.size(), 0);
        for (std::size_t i = 0; i < offered.size(); ++i) {
            const oct::Box e{offered[i].lo - ext, offered[i].hi + ext};
            tree.findBox(e, shapeOverlaps, found);
            if (found.empty()) continue;
            keep[i] = 1;
            const label ref = static_cast<label>(refCellFirst_.size());
            refCellFirst_.push_back(rangeCells[static_cast<sz>(hashTocFirst(found, hint))]);
            for (label sh : found) rilInvTmp[static_cast<sz>(rangeCells[static_cast<sz>(sh)])].push_back(ref);
            ++recvCells_[static_cast<sz>(q)];
        }
        out[static_cast<sz>(q)] = keep;
    }
    in = exchangeBytes(out, talk, talk, 7603);
    sendCells_.assign(static_cast<sz>(nr), {});
    sendCellT_.assign(static_cast<sz>(nr), {});
    for (int q = 0; q < nr; ++q) {
        const auto& keep = in[static_cast<sz>(q)];
        for (std::size_t i = 0; i < keep.size(); ++i)
            if (keep[i]) {
                sendCells_[static_cast<sz>(q)].push_back(offerCells[static_cast<sz>(q)][i]);
                sendCellT_[static_cast<sz>(q)].push_back(offerCellT[static_cast<sz>(q)][i]);
            }
    }
    {
        std::vector<label> off(static_cast<sz>(nc) + 1, 0), list;
        for (label c = 0; c < nc; ++c) {
            auto& r = rilInvTmp[static_cast<sz>(c)];
            std::sort(r.begin(), r.end());
            list.insert(list.end(), r.begin(), r.end());
            off[static_cast<sz>(c) + 1] = static_cast<label>(list.size());
        }
        rilInvOff_.assign(off);
        if (list.empty()) list.push_back(0);
        rilInv_.assign(list);
    }

    // Wall faces: the same, then the kept faces' points and patches.
    std::vector<label> wallFaces;
    for (std::size_t i = 0; i < pm.patches.size(); ++i)
        if (pm.patches[i].type == "wall")
            for (label f = pm.patches[i].start; f < pm.patches[i].start + pm.patches[i].size; ++f)
                wallFaces.push_back(f);
    std::vector<std::vector<label>> offerFaces(static_cast<sz>(nr)), offerFaceT(static_cast<sz>(nr));
    {
        std::vector<std::vector<BBox>> v(static_cast<sz>(nr));
        for (const InRange& r : ePB)
            for (label f : wallFaces) {
                BBox fb = empty;
                pointsBox(pm.face(f), pm.faceSize(f), fb);
                if (!overlaps(fb, r.box)) continue;
                offerFaces[static_cast<sz>(r.proc)].push_back(f);
                offerFaceT[static_cast<sz>(r.proc)].push_back(r.trans);
                v[static_cast<sz>(r.proc)].push_back(fb);
            }
        for (int q = 0; q < nr; ++q)
            out[static_cast<sz>(q)] = offerBytes(v[static_cast<sz>(q)], offerFaceT[static_cast<sz>(q)]);
    }
    in = exchangeBytes(out, talk, talk, 7605);
    std::vector<std::vector<label>> rwInvTmp(static_cast<sz>(nc));
    recvWallFaces_.assign(static_cast<sz>(nr), 0);
    label nRw = 0;
    for (int q = 0; q < nr; ++q) {
        const std::vector<BBox> offered = bytesOffer(in[static_cast<sz>(q)], offT);
        std::vector<unsigned char> keep(offered.size(), 0);
        for (std::size_t i = 0; i < offered.size(); ++i) {
            const oct::Box e{offered[i].lo - ext, offered[i].hi + ext};
            tree.findBox(e, shapeOverlaps, found);
            if (found.empty()) continue;
            keep[i] = 1;
            for (label sh : found) rwInvTmp[static_cast<sz>(rangeCells[static_cast<sz>(sh)])].push_back(nRw);
            ++nRw;
            ++recvWallFaces_[static_cast<sz>(q)];
        }
        out[static_cast<sz>(q)] = keep;
    }
    in = exchangeBytes(out, talk, talk, 7607);
    sendWallFaces_.assign(static_cast<sz>(nr), {});
    sendWallT_.assign(static_cast<sz>(nr), {});
    for (int q = 0; q < nr; ++q) {
        const auto& keep = in[static_cast<sz>(q)];
        for (std::size_t i = 0; i < keep.size(); ++i)
            if (keep[i]) {
                sendWallFaces_[static_cast<sz>(q)].push_back(offerFaces[static_cast<sz>(q)][i]);
                sendWallT_[static_cast<sz>(q)].push_back(offerFaceT[static_cast<sz>(q)][i]);
            }
        std::vector<unsigned char> b;
        for (std::size_t w = 0; w < sendWallFaces_[static_cast<sz>(q)].size(); ++w) {
            const label f = sendWallFaces_[static_cast<sz>(q)][w];
            const Vec3 tr = permutation_.empty() ? Vec3{}
                                                 : permutation_[static_cast<sz>(sendWallT_[static_cast<sz>(q)][w])];
            label patch = -1;
            for (std::size_t i = 0; i < pm.patches.size(); ++i)
                if (f >= pm.patches[i].start && f < pm.patches[i].start + pm.patches[i].size)
                    patch = static_cast<label>(i);
            putBytes(b, patch);
            putBytes(b, pm.faceSize(f));
            const label* v = pm.face(f);
            // referredWallFace: transform.invTransformPosition(f.points)
            for (label j = 0; j < pm.faceSize(f); ++j) putBytes(b, Vec3(pm.points[static_cast<sz>(v[j])] - tr));
        }
        out[static_cast<sz>(q)] = b;
    }
    in = exchangeBytes(out, talk, talk, 7609);
    std::vector<label> ptOff{0}, patches;
    std::vector<Vec3> pts, centres, normals;
    for (int q = 0; q < nr; ++q) {
        const unsigned char* p = in[static_cast<sz>(q)].data();
        for (label i = 0; i < recvWallFaces_[static_cast<sz>(q)]; ++i) {
            patches.push_back(getBytes<label>(p));
            const label n = getBytes<label>(p);
            std::vector<Vec3> P(static_cast<sz>(n));
            for (label j = 0; j < n; ++j) P[static_cast<sz>(j)] = getBytes<Vec3>(p);
            pts.insert(pts.end(), P.begin(), P.end());
            ptOff.push_back(static_cast<label>(pts.size()));
            centres.push_back(faceCentreOf(P));
            normals.push_back(faceUnitNormalOf(P));
        }
    }
    nRefWall_ = static_cast<label>(patches.size());
    if (patches.empty()) {
        patches.push_back(0);
        pts.push_back(Vec3{});
        centres.push_back(Vec3{});
        normals.push_back(Vec3{});
    }
    rwPtOff_.assign(ptOff);
    rwPatch_.assign(patches);
    rwPts_.assign(pts);
    rwCentre_.assign(centres);
    rwNormal_.assign(normals);
    rwU_ = Array<Vec3>(static_cast<label>(centres.size()));
    {
        std::vector<label> off(static_cast<sz>(nc) + 1, 0), list;
        for (label c = 0; c < nc; ++c) {
            auto& r = rwInvTmp[static_cast<sz>(c)];
            std::sort(r.begin(), r.end());
            list.insert(list.end(), r.begin(), r.end());
            off[static_cast<sz>(c) + 1] = static_cast<label>(list.size());
        }
        rwInvOff_.assign(off);
        if (list.empty()) list.push_back(0);
        rwInv_.assign(list);
    }
}
#endif  // VELA_SINGLE_PRECISION

namespace {

// particle::correctAfterInteractionListReferral: the referred position
// located in the first tet of a nearby real cell (its first face, tet
// point 1), from which position() is evaluated again.
VELA_HD inline Vec3 referredPosition(const TrackMeshView& m, const Vec3& pos, label cell, label face) {
    TrackState s;
    s.cell = cell;
    s.tetFace = face;
    s.tetPt = 1;
    Vec3 A_a, A_b, A_c, A_d;
    tetGeometry(m, s, A_a, A_b, A_c, A_d);
    const Vec3 ab = A_b - A_a, ac = A_c - A_a, ad = A_d - A_a, bc = A_c - A_b, bd = A_d - A_b;
    const scalar detA = dotOF(ab, crossOF(ac, ad));
    const Vec3 T[4] = {crossOF(bd, bc), crossOF(ac, ad), crossOF(ad, ab), crossOF(ab, ac)};
    const Vec3 r = pos - A_a;
    scalar y[4];
    for (int i = 0; i < 4; ++i) y[i] = dotOF(r, T[i] / detA);
    s.y.a = scalar(1) + y[0];
    s.y.b = scalar(0) + y[1];
    s.y.c = scalar(0) + y[2];
    s.y.d = scalar(0) + y[3];
    return position(m, s);
}

template <class T>
void growKeep(Array<T>& a, label need, label keep) {
    if (a.size() >= need) return;
    Array<T> b(need);
    const T* src = a.data();
    T* dst = b.data();
    parallel_for(keep, VELA_LAMBDA(label i) { dst[i] = src[i]; });
    a = std::move(b);
}

// The referred parcels' entries (after the n real ones) of the arrays the
// pair loop reads.
void fillReferred(const TrackMeshView m, label n, label nRef, const Vec3* pp, const Vec3* pu, const Vec3* pl,
                  const scalar* pd, const scalar* prho, const scalar* pnp, const scalar* pa, const long long* pk,
                  const label* pc, const label* pf, bool eq, scalar vf, Vec3* xs, Vec3* om, scalar* de, scalar* ms,
                  Vec3* AU, scalar* AA, long long* AK) {
    parallel_for(
        nRef, VELA_LAMBDA(label j) {
            const label i = n + j;
            xs[i] = referredPosition(m, pp[j], pc[j], pf[j]);
            const scalar di = pd[j];
            const scalar mi = prho[j] * (kPi / scalar(6) * (di * di * di));
            ms[i] = mi;
            om[i] = pl[j] / (scalar(0.1) * mi * (di * di));
            scalar dEff = di;
            if (eq) dEff *= std::cbrt(pnp[j] * vf);
            de[i] = dEff;
            AU[i] = pu[j];
            AA[i] = pa[j];
            AK[i] = pk[j];
        });
}

}  // namespace

void PairCollision::referParcels(const ParcelArrays& P, const Array<Vec3>& wallU) {
    using sz = std::size_t;
    const int nr = parallel::nRanks();
    const label n = P.size();
    std::vector<char> sendTo(static_cast<sz>(nr), 0), recvFrom(static_cast<sz>(nr), 0);
    for (int q = 0; q < nr; ++q) {
        sendTo[static_cast<sz>(q)] =
            !sendCells_[static_cast<sz>(q)].empty() || !sendWallFaces_[static_cast<sz>(q)].empty();
        recvFrom[static_cast<sz>(q)] = recvCells_[static_cast<sz>(q)] > 0 || recvWallFaces_[static_cast<sz>(q)] > 0;
    }
    // InteractionLists::prepareParticlesToRefer, prepareWallDataToRefer.
    std::vector<std::vector<unsigned char>> out(static_cast<sz>(nr));
    {
        std::vector<label> occOff, occ;
        std::vector<Vec3> xs, U, L;
        std::vector<scalar> d, rho, np, age;
        std::vector<label> opr, oid;
        bool any = false;
        for (int q = 0; q < nr; ++q) any = any || !sendCells_[static_cast<sz>(q)].empty();
        if (any && n > 0) {
            occOff = occOffsets_.toHost();
            occ = occ_.toHost();
            xs = pos_.toHost();
            U = P.U.toHost();
            L = P.angularMomentum.toHost();
            d = P.d.toHost();
            rho = P.rho.toHost();
            np = P.nParticle.toHost();
            age = P.age.toHost();
            opr = P.origProc.toHost();
            oid = P.origId.toHost();
        }
        std::vector<Vec3> Uw;
        bool anyWall = false;
        for (int q = 0; q < nr; ++q) anyWall = anyWall || !sendWallFaces_[static_cast<sz>(q)].empty();
        if (anyWall) Uw = wallU.toHost();
        const label ni = mesh_.mesh().nInternalFaces();
        for (int q = 0; q < nr; ++q) {
            auto& b = out[static_cast<sz>(q)];
            for (std::size_t e = 0; e < sendCells_[static_cast<sz>(q)].size(); ++e) {
                const label c = sendCells_[static_cast<sz>(q)][e];
                // prepareForInteractionListReferral: the position moved
                // back by the transform (invTransformPosition).
                const Vec3 tr =
                    permutation_.empty() ? Vec3{} : permutation_[static_cast<sz>(sendCellT_[static_cast<sz>(q)][e])];
                const label cnt = n > 0 ? occOff[static_cast<sz>(c) + 1] - occOff[static_cast<sz>(c)] : 0;
                putBytes(b, cnt);
                for (label j = 0; j < cnt; ++j) {
                    const auto k = static_cast<sz>(occ[static_cast<sz>(occOff[static_cast<sz>(c)] + j)]);
                    RefParcel r{xs[k] - tr, U[k], L[k], d[k], rho[k], np[k], age[k], opr[k], oid[k]};
                    putBytes(b, r);
                }
            }
            for (label f : sendWallFaces_[static_cast<sz>(q)]) putBytes(b, Uw[static_cast<sz>(f - ni)]);
        }
    }
    const auto in = exchangeBytes(out, sendTo, recvFrom, 7611);
    // receiveReferredData: referred cells in rank order.
    std::vector<label> refOff{0};
    std::vector<RefParcel> ref;
    std::vector<label> refCell;  // ril[refCell][0] of each referred parcel
    std::vector<Vec3> rwU;
    label refCellI = 0;
    for (int q = 0; q < nr; ++q) {
        const unsigned char* p = in[static_cast<sz>(q)].data();
        for (label i = 0; i < recvCells_[static_cast<sz>(q)]; ++i, ++refCellI) {
            const label cnt = getBytes<label>(p);
            for (label j = 0; j < cnt; ++j) {
                ref.push_back(getBytes<RefParcel>(p));
                refCell.push_back(refCellFirst_[static_cast<sz>(refCellI)]);
            }
            refOff.push_back(static_cast<label>(ref.size()));
        }
        for (label i = 0; i < recvWallFaces_[static_cast<sz>(q)]; ++i) rwU.push_back(getBytes<Vec3>(p));
    }
    if (!rwU.empty()) rwU_.assign(rwU);
    refOff_.assign(refOff);
    nRef_ = static_cast<label>(ref.size());
    if (nRef_ == 0) return;
    // The referred parcels' values after the real ones'.
    std::vector<Vec3> rp, rU, rL;
    std::vector<scalar> rd, rrho, rnp, rage;
    std::vector<long long> rkey;
    std::vector<label> rcell, rface;
    const auto& co = mesh_.cellOffsets();
    const auto& cf = mesh_.cellFaces();
    for (sz k = 0; k < ref.size(); ++k) {
        const RefParcel& r = ref[k];
        rp.push_back(r.pos);
        rU.push_back(r.U);
        rL.push_back(r.L);
        rd.push_back(r.d);
        rrho.push_back(r.rho);
        rnp.push_back(r.nParticle);
        rage.push_back(r.age);
        rkey.push_back(pairKey(r.origProc, r.origId));
        rcell.push_back(refCell[k]);
        rface.push_back(cf[static_cast<sz>(co[static_cast<sz>(refCell[k])])]);
    }
    const Array<Vec3> dP(rp), dU(rU), dL(rL);
    const Array<scalar> dd(rd), drho(rrho), dnp(rnp), dage(rage);
    const Array<long long> dkey(rkey);
    const Array<label> dcell(rcell), dface(rface);
    const label need = n + nRef_;
    growKeep(pos_, need, n);
    growKeep(omega_, need, n);
    growKeep(dEff_, need, n);
    growKeep(mass_, need, n);
    growKeep(allU_, need, n);
    growKeep(allAge_, need, n);
    growKeep(allKey_, need, n);
    fillReferred(mesh_.view(), n, nRef_, dP.data(), dU.data(), dL.data(), dd.data(), drho.data(), dnp.data(),
                 dage.data(), dkey.data(), dcell.data(), dface.data(), useEquivalentSize_, volumeFactor_, pos_.data(),
                 omega_.data(), dEff_.data(), mass_.data(), allU_.data(), allAge_.data(), allKey_.data());
}

label PairCollision::nSubCycles(const ParcelArrays& P, double deltaT) const {
    const label n = P.size();
    if (n == 0) return 1;
    const scalar* d = P.d.data();
    const scalar* rho = P.rho.data();
    const scalar* nP = P.nParticle.data();
    const Vec3* U = P.U.data();
    const Vec3* L = P.angularMomentum.data();
    const bool eqP = useEquivalentSize_, eqW = wallUseEquivalentSize_;
    const scalar vfP = volumeFactor_, vfW = wallVolumeFactor_;
    auto props = [&](bool eq, scalar vf, scalar& dMin, scalar& rhoMax, scalar& uMax) {
        dMin = -parallel_max<scalar>(
            n,
            VELA_LAMBDA(label i) {
                scalar de = d[i];
                if (eq) de *= std::cbrt(nP[i] * vf);
                return -de;
            },
            scalar(-1e300));
        rhoMax = parallel_max<scalar>(n, VELA_LAMBDA(label i) { return rho[i]; }, scalar(-1e300));
        uMax = parallel_max<scalar>(
            n,
            VELA_LAMBDA(label i) {
                scalar de = d[i];
                if (eq) de *= std::cbrt(nP[i] * vf);
                const scalar mass = rho[i] * (kPi / scalar(6) * (d[i] * d[i] * d[i]));
                const Vec3 omega = L[i] / (scalar(0.1) * mass * (d[i] * d[i]));
                return mag(U[i]) + mag(omega) * de / 2;
            },
            scalar(-1e300));
    };
    label nSub = 1;
    {
        scalar RMin, rhoMax, UMagMax;
        props(eqP, vfP, RMin, rhoMax, UMagMax);
        RMin /= scalar(4);
        UMagMax = 2 * UMagMax;
        const double minDt = 5.429675 * RMin * std::pow(rhoMax / (Estar_ * std::sqrt(UMagMax) + kVSmall), 0.4) /
                             collisionResolutionSteps_;
        nSub = std::max(nSub, static_cast<label>(std::ceil(deltaT / minDt)));
    }
    if (maxEstarIndex_ >= 0) {
        scalar rMin, rhoMax, UMagMax;
        props(eqW, vfW, rMin, rhoMax, UMagMax);
        rMin /= scalar(2);
        const scalar Estar = wallPropsHost_[static_cast<std::size_t>(maxEstarIndex_)].Estar;
        const double minDt = 5.429675 * rMin * std::pow(rhoMax / (Estar * std::sqrt(UMagMax) + kVSmall), 0.4) /
                             wallCollisionResolutionSteps_;
        nSub = std::max(nSub, static_cast<label>(std::ceil(deltaT / minDt)));
    }
    return nSub;
}

namespace {

// Parcels by cell, each cell in parcel order (a free function: extended
// device lambdas cannot sit in a private member function).
void occupancyLists(const ParcelArrays& P, label nCells, Array<label>& off, Array<label>& list, Array<label>& fill,
                    Array<label>& tot) {
    const TrackState* st = P.state.data();
    detail::deviceBuckets(P.size(), nCells, VELA_LAMBDA(label k) { return st[k].cell; }, off, list, fill, tot);
}

}  // namespace

void PairCollision::cellOccupancy(const ParcelArrays& P) {
    // Parcels by cell, each cell in parcel order (Cloud::cellOccupancy),
    // built on the device.
    occupancyLists(P, mesh_.mesh().nCells, occOffsets_, occ_, occFill_, occTot_);
}

void PairCollision::meshMoved() {
    if (!par_ && refer_)
        refuse("pairCollision", file_ + ": pair collisions across cyclic patches on a moving mesh are not supported yet");
    if (par_)
        refuse("pairCollision", file_ +
                                    ": pair collisions on a moving mesh in decomposed (-parallel) runs are not "
                                    "supported yet");
    // InteractionLists::sendReferredData: on a changing mesh v1912 rebuilds
    // the interaction lists from scratch (at the current points) before
    // every collision.
    buildInteractionLists();
}

void PairCollision::collide(ParcelArrays& P, scalar deltaT, const Array<Vec3>& wallU) {
    const label n = P.size();
    if (n == 0 && !refer_) return;
    if (n > 0) cellOccupancy(P);
    const TrackMeshView m = mesh_.view();
    const TrackState* st = P.state.data();
    const Vec3* U = P.U.data();
    const Vec3* L = P.angularMomentum.data();
    const scalar* dP = P.d.data();
    const scalar* rhoP = P.rho.data();
    const scalar* nPart = P.nParticle.data();
    const scalar* age = P.age.data();
    const label* oid = P.origId.data();
    const label* opr = P.origProc.data();
    Vec3* f = P.f.data();
    Vec3* torque = P.torque.data();
    label* nPair = P.nPair.data();
    long long* pairId = P.pairId.data();
    Vec3* pairData = P.pairData.data();
    label* nWall = P.nWall.data();
    Vec3* wallRel = P.wallPRel.data();
    Vec3* wallData = P.wallData.data();
    const label* occOff = occOffsets_.data();
    const label* occ = occ_.data();
    const label* dOff = dilOffsets_.data();
    const label* dl = dil_.data();
    const label* rOff = rdilOffsets_.data();
    const label* rl = rdil_.data();
    const label* wOff = wfOffsets_.data();
    const label* wl = wf_.data();
    const Vec3* fCentre = faceCentre_.data();
    const Vec3* fNormal = faceNormal_.data();
    const Vec3* Uw = wallU.data();
    const label* patchMap = patchMapDev_.data();
    const WallProps* wp = wallProps_.data();
    const bool local = wallLocal_;
    const scalar Estar = Estar_, Gstar = Gstar_, alpha = alpha_, b = b_, muP = mu_;
    const scalar vf = volumeFactor_, wvf = wallVolumeFactor_, ramp = forceRampTime_;
    const bool eq = useEquivalentSize_, weq = wallUseEquivalentSize_;
    const scalar dt = deltaT;
    label* failed = failed_.data();
    if (pos_.size() < n || allU_.size() < n) {
        const label cap = n > 0 ? n : 1;
        pos_ = Array<Vec3>(cap);
        omega_ = Array<Vec3>(cap);
        dEff_ = Array<scalar>(cap);
        mass_ = Array<scalar>(cap);
        allU_ = Array<Vec3>(cap);
        allAge_ = Array<scalar>(cap);
        allKey_ = Array<long long>(cap);
    }
    {
        Vec3* xs = pos_.data();
        Vec3* om = omega_.data();
        // OpenFOAM 13 sub-cycles end at step fractions k/n: the last one's
        // positions come from the current mesh (particle::position).
        const bool atEnd = foundation_;
        scalar* de = dEff_.data();
        scalar* ms = mass_.data();
        Vec3* AU = allU_.data();
        scalar* AA = allAge_.data();
        long long* AK = allKey_.data();
        // Each parcel's position and size once, not once per neighbour.
        parallel_for(
            n, VELA_LAMBDA(label i) {
                xs[i] = atEnd ? positionAtEnd(m, st[i]) : position(m, st[i]);
                const scalar di = dP[i];
                const scalar mi = rhoP[i] * (kPi / scalar(6) * (di * di * di));
                ms[i] = mi;
                om[i] = L[i] / (scalar(0.1) * mi * (di * di));
                scalar dEff = di;
                if (eq) dEff *= std::cbrt(nPart[i] * vf);
                de[i] = dEff;
                AU[i] = U[i];
                AA[i] = age[i];
                AK[i] = pairKey(opr[i], oid[i]);
            });
    }
    nRef_ = 0;
    if (refer_) referParcels(P, wallU);
    if (n == 0) return;
    const bool par = refer_ && nRef_ > 0;
    const bool parWall = refer_ && nRefWall_ > 0;
    const label* riOff = rilInvOff_.data();
    const label* ri = rilInv_.data();
    const label* rOffP = refOff_.data();
    const label* rwInvOff = rwInvOff_.data();
    const label* rwInv = rwInv_.data();
    const label* rwPtOff = rwPtOff_.data();
    const Vec3* rwPts = rwPts_.data();
    const Vec3* rwCentre = rwCentre_.data();
    const Vec3* rwNormal = rwNormal_.data();
    const label* rwPatch = rwPatch_.data();
    const Vec3* rwU = rwU_.data();
    Vec3* xs = pos_.data();
    Vec3* om = omega_.data();
    scalar* de = dEff_.data();
    scalar* ms = mass_.data();
    const Vec3* AU = allU_.data();
    const scalar* AA = allAge_.data();
    const long long* AK = allKey_.data();
    // The flat-wall tolerances: v1912 SMALL 1e-15, OpenFOAM 13 small
    // (DBL_EPSILON), which also normalises the real-wall direction with
    // |pW| + small and the referred one with |pW|.
    const bool f13 = foundation_;
    const scalar wallSmall = f13 ? scalar(2.220446049250313e-16) : kSmall;
    parallel_for(
        n, VELA_LAMBDA(label me) {
            Records R;
            R.nP = nPair[me];
            for (int i = 0; i < R.nP; ++i) {
                R.pId[i] = pairId[me * kPairRecords + i];
                R.pData[i] = pairData[me * kPairRecords + i];
                R.pAcc[i] = false;
            }
            R.nW = nWall[me];
            for (int i = 0; i < R.nW; ++i) {
                R.wRel[i] = wallRel[me * kWallRecords + i];
                R.wData[i] = wallData[me * kWallRecords + i];
                R.wAcc[i] = false;
            }
            const label cell = st[me].cell;
            const Vec3 xMe = xs[me];
            const scalar dMe = dP[me];
            const scalar massMe = ms[me];
            const Vec3 omegaMe = om[me];
            const scalar dEffMe = de[me];
            Vec3 F{0, 0, 0}, T{0, 0, 0};

            // PairSpringSliderDashpot::evaluatePair seen from this parcel
            // (as pA); for the other side the forces are exactly opposite.
            auto pair = [&](label o) {
                const Vec3 rAB = xMe - xs[o];
                const scalar dEffO = de[o];
                const scalar rMag = mag(rAB);
                const scalar overlap = scalar(0.5) * (dEffMe + dEffO) - rMag;
                if (!(overlap > 0)) return;
                scalar forceCoeff = 1;
                if (ramp >= 0) {
                    const scalar a = AA[me] < AA[o] ? AA[me] : AA[o];
                    forceCoeff = a / ramp < 1 ? a / ramp : scalar(1);
                }
                const Vec3 rHat = rAB / (rMag + kVSmall);
                const Vec3 UAB = AU[me] - AU[o];
                const scalar Rr = scalar(0.5) * dEffMe * dEffO / (dEffMe + dEffO);
                const scalar massO = ms[o];
                const scalar M = massMe * massO / (massMe + massO);
                const scalar kN = (scalar(4) / scalar(3)) * std::sqrt(Rr) * Estar;
                const scalar etaN = alpha * std::sqrt(M * kN) * pow025(overlap);
                Vec3 fN = rHat * (kN * std::pow(overlap, b) - etaN * dotOF(UAB, rHat));
                fN *= forceCoeff;
                F += fN;
                const Vec3 omegaO = om[o];
                const Vec3 USlip =
                    UAB - dotOF(UAB, rHat) * rHat - crossOF(dEffMe / 2 * omegaMe + dEffO / 2 * omegaO, rHat);
                const int rec = R.matchPair(AK[o]);
                if (rec < 0) return;
                Vec3& tO = R.pData[rec];
                tO += USlip * dt;
                const scalar tOMag = mag(tO);
                if (tOMag > kVSmall) {
                    const scalar kT = scalar(8) * std::sqrt(Rr * overlap) * Gstar;
                    const scalar etaT = etaN;
                    Vec3 fT;
                    if (kT * tOMag > muP * mag(fN)) {
                        fT = -muP * mag(fN) * USlip / mag(USlip);
                        tO = Vec3{0, 0, 0};
                    } else {
                        fT = -kT * tO - etaT * USlip;
                    }
                    fT *= forceCoeff;
                    F += fT;
                    T += crossOF(dEffMe / 2 * -rHat, fT);
                }
            };
            // 1. Pairs evaluated before this parcel's own turn: parcels of
            // earlier cells whose interaction list holds this cell, then
            // earlier parcels of the same cell.
            for (label k = rOff[cell]; k < rOff[cell + 1]; ++k) {
                const label c = rl[k];
                for (label j = occOff[c]; j < occOff[c + 1]; ++j) pair(occ[j]);
            }
            for (label j = occOff[cell]; j < occOff[cell + 1] && occ[j] < me; ++j) pair(occ[j]);
            // 2. Its own turn: the cells of its interaction list, then the
            // later parcels of its cell.
            for (label k = dOff[cell]; k < dOff[cell + 1]; ++k) {
                const label c = dl[k];
                for (label j = occOff[c]; j < occOff[c + 1]; ++j) pair(occ[j]);
            }
            for (label j = occOff[cell]; j < occOff[cell + 1]; ++j)
                if (occ[j] > me) pair(occ[j]);
            // 2b. Referred parcels (realReferredInteraction: by referred
            // cell, then its parcels in order).
            if (par)
                for (label k = riOff[cell]; k < riOff[cell + 1]; ++k) {
                    const label rc = ri[k];
                    for (label j = rOffP[rc]; j < rOffP[rc + 1]; ++j) pair(n + j);
                }

            // 3. Walls (PairCollision::wallInteraction).
            scalar r = dMe / 2;
            if (weq) r = dMe / 2 * std::cbrt(nPart[me] * wvf);
            constexpr int kSites = 16;
            Vec3 flatPt[kSites], otherPt[kSites], sharpPt[kSites];
            scalar flatEx[kSites], otherDist[kSites], sharpEx[kSites];
            label flatF[kSites], otherF[kSites], sharpF[kSites];
            int nFlat = 0, nOther = 0, nSharp = 0;
            bool overflowSites = false;
            const scalar flatExcl = std::sqrt(3 * wallSmall);
            // A wall site: fc is the face, or -1 - k for referred wall face k.
            auto addSite = [&](const Vec3& nearPt, scalar dist, const Vec3& normal, label fc) {
                if (!(dist < r)) return;
                Vec3 pW = nearPt - xMe;
                if (f13) {
                    const scalar mp = std::sqrt(dotOF(pW, pW));
                    pW = pW / (fc >= 0 ? mp + wallSmall : mp);
                } else {
                    pW = normalisedOF(pW);
                }
                const scalar align = dotOF(normal, pW);
                if (align > scalar(1) - wallSmall) {
                    bool dup = false;
                    const scalar rng = (r * flatExcl) * (r * flatExcl);
                    for (int i = 0; i < nFlat && !dup; ++i) dup = magSqr(flatPt[i] - nearPt) < rng;
                    if (!dup) {
                        if (nFlat == kSites) {
                            overflowSites = true;
                            return;
                        }
                        flatPt[nFlat] = nearPt;
                        flatEx[nFlat] = r * r - dist * dist;
                        flatF[nFlat++] = fc;
                    }
                } else {
                    if (nOther == kSites) {
                        overflowSites = true;
                        return;
                    }
                    otherPt[nOther] = nearPt;
                    otherDist[nOther] = dist;
                    otherF[nOther++] = fc;
                }
            };
            for (label k = wOff[cell]; k < wOff[cell + 1]; ++k) {
                const label fc = wl[k];
                Vec3 nearPt;
                scalar dist;
                nearestOnFace(m, fc, fCentre[fc], xMe, nearPt, dist);
                addSite(nearPt, dist, fNormal[fc], fc);
            }
            // Referred wall faces (rwfilInverse).
            if (parWall)
                for (label k = rwInvOff[cell]; k < rwInvOff[cell + 1]; ++k) {
                    const label w = rwInv[k];
                    const Vec3* wp0 = rwPts + rwPtOff[w];
                    Vec3 nearPt;
                    scalar dist;
                    nearestOnPoints([&](label i) { return wp0[i]; }, rwPtOff[w + 1] - rwPtOff[w], rwCentre[w], xMe,
                                    nearPt, dist);
                    addSite(nearPt, dist, rwNormal[w], -1 - w);
                }
            // sortedOrder (stable) of the other sites by distance
            int order[kSites];
            for (int i = 0; i < nOther; ++i) order[i] = i;
            for (int i = 1; i < nOther; ++i) {
                const int v = order[i];
                int j = i - 1;
                while (j >= 0 && otherDist[order[j]] > otherDist[v]) {
                    order[j + 1] = order[j];
                    --j;
                }
                order[j + 1] = v;
            }
            for (int oi = 0; oi < nOther; ++oi) {
                const int i = order[oi];
                bool dup = false;
                for (int j = 0; j < nFlat && !dup; ++j) dup = magSqr(flatPt[j] - otherPt[i]) < flatEx[j];
                for (int j = 0; j < nSharp && !dup; ++j) dup = magSqr(sharpPt[j] - otherPt[i]) < sharpEx[j];
                if (dup) continue;
                sharpPt[nSharp] = otherPt[i];
                sharpEx[nSharp] = r * r - otherDist[i] * otherDist[i];
                sharpF[nSharp++] = otherF[i];
            }
            bool badWallRecord = false;
            // WallLocalSpringSliderDashpot::evaluateWall
            auto wall = [&](const Vec3& site, label fc, bool cohesion) {
                const label patch = fc >= 0 ? m.facePatch[fc - m.nInternalFaces] : rwPatch[-1 - fc];
                const WallProps w = wp[patchMap[patch]];
                const bool useCoh = cohesion && w.cohesion;
                const Vec3 rPW = xMe - site;
                const Vec3 UPW = U[me] - (fc >= 0 ? Uw[fc - m.nInternalFaces] : rwU[-1 - fc]);
                const scalar rMag = mag(rPW);
                const scalar ov0 = r - rMag;
                const scalar overlap = ov0 > 0 ? ov0 : scalar(0);
                const Vec3 rHat = rPW / (rMag + kVSmall);
                const scalar kN = (scalar(4) / scalar(3)) * std::sqrt(r) * w.Estar;
                const scalar etaN = w.alpha * std::sqrt(massMe * kN) * pow025(overlap);
                Vec3 fN = rHat * (kN * std::pow(overlap, w.b) - etaN * dotOF(UPW, rHat));
                if (useCoh)
                    fN += -w.cohesionEnergyDensity * scalar(3.14159265358979323846) * (r * r - rMag * rMag) * rHat;
                F += fN;
                const Vec3 USlip = UPW - dotOF(UPW, rHat) * rHat + crossOF(omegaMe, r * -rHat);
                const int ri = R.matchWall(-rPW, r, badWallRecord);
                if (ri < 0) return;
                Vec3& tO = R.wData[ri];
                tO += USlip * dt;
                const scalar tOMag = mag(tO);
                if (tOMag > kVSmall) {
                    const scalar kT = scalar(8) * std::sqrt(r * overlap) * w.Gstar;
                    const scalar etaT = etaN;
                    Vec3 fT;
                    if (kT * tOMag > w.mu * mag(fN)) {
                        fT = -w.mu * mag(fN) * USlip / mag(USlip);
                        tO = Vec3{0, 0, 0};
                    } else {
                        // WallLocalSpringSliderDashpot and
                        // WallSpringSliderDashpot round differently.
                        fT = local ? -kT * tOMag * tO / tOMag - etaT * USlip : -kT * tO - etaT * USlip;
                    }
                    F += fT;
                    T += crossOF(r * -rHat, fT);
                }
            };
            for (int i = 0; i < nFlat; ++i) wall(flatPt[i], flatF[i], true);
            for (int i = 0; i < nSharp; ++i) wall(sharpPt[i], sharpF[i], false);

            // postInteraction: keep the accessed records, in order.
            int w0 = 0;
            for (int i = 0; i < R.nP; ++i)
                if (R.pAcc[i]) {
                    pairId[me * kPairRecords + w0] = R.pId[i];
                    pairData[me * kPairRecords + w0] = R.pData[i];
                    ++w0;
                }
            nPair[me] = w0;
            w0 = 0;
            for (int i = 0; i < R.nW; ++i)
                if (R.wAcc[i]) {
                    wallRel[me * kWallRecords + w0] = R.wRel[i];
                    wallData[me * kWallRecords + w0] = R.wData[i];
                    ++w0;
                }
            nWall[me] = w0;
            f[me] = F;
            torque[me] = T;
            if (R.overflow || overflowSites) failed[0] = 1;
            if (badWallRecord) failed[0] = 2;
        });
}

void PairCollision::resetStatus() {
    label* failed = failed_.data();
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
}

void PairCollision::checkStatus() {
    const label fl = failed_.toHost()[0];
    if (fl == 1)
        throw std::runtime_error(file_ + ": a parcel has more collision contacts than VelaCFD keeps (" +
                                 std::to_string(kPairRecords) + " pairs, " + std::to_string(kWallRecords) +
                                 " wall records, 16 wall sites)");
    if (fl == 2) throw std::runtime_error(file_ + ": problem with matching a WallCollisionRecord (as OpenFOAM)");
}

}  // namespace vela::lagrangian
