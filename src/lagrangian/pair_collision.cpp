// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/lagrangian/pair_collision.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "buckets.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"

namespace vela::lagrangian {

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

// triangle::nearestPointClassify (distance and nearest point only).
VELA_HD inline void nearestOnTri(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p, Vec3& near,
                                 scalar& dist) {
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

// face::nearestPoint: the nearest of the triangles (f[i], f[i+1], centre).
VELA_HD inline void nearestOnFace(const TrackMeshView& m, label f, const Vec3& ctr, const Vec3& p, Vec3& near,
                                  scalar& dist) {
    const label o = m.faceOffsets[f];
    const label n = m.faceOffsets[f + 1] - o;
    const label* v = m.faceVertices + o;
    if (n == 3) {
        nearestOnTri(m.points[v[0]], m.points[v[1]], m.points[v[2]], p, near, dist);
        return;
    }
    dist = scalar(1e15);  // GREAT
    near = p;
    for (label i = 0; i < n; ++i) {
        const Vec3 next = m.points[v[i + 1 < n ? i + 1 : 0]];
        Vec3 q;
        scalar d;
        nearestOnTri(m.points[v[i]], next, ctr, p, q, d);
        if (d < dist) {
            dist = d;
            near = q;
        }
    }
}

VELA_HD inline Vec3 normalisedOF(const Vec3& v) {
    const scalar s = mag(v);
    return s < kRootVSmall ? Vec3{0, 0, 0} : v / s;
}

VELA_HD inline scalar pow025(scalar x) { return std::sqrt(std::sqrt(x)); }

// Collision records of one parcel while it is evaluated.
struct Records {
    label nP = 0, nW = 0;
    label pId[kPairRecords];
    Vec3 pData[kPairRecords];
    bool pAcc[kPairRecords];
    Vec3 wRel[kWallRecords], wData[kWallRecords];
    bool wAcc[kWallRecords];
    bool overflow = false;

    // CollisionRecordList::matchPairRecord (index, -1 on overflow).
    VELA_HD int matchPair(label id) {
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
                             const std::string& file)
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
        if (t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "processor" || t == "processorCyclic" ||
            t == "cyclicSlip")
            refuse("pairCollision", file + ": pair collisions across coupled patches (" + p.name +
                                        ") are not supported yet");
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
        refuse("cohesionEnergyDensity", file + ": cohesion between parcels (pairSpringSliderDashpot "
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
    buildInteractionLists();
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
    const scalar lo[3] = {all.lo.x, all.lo.y, all.lo.z}, span[3] = {all.hi.x - all.lo.x, all.hi.y - all.lo.y,
                                                                    all.hi.z - all.lo.z};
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
    std::vector<label> dOff(static_cast<sz>(nc) + 1, 0), dl;
    std::vector<std::vector<label>> rd(static_cast<sz>(nc));
    for (label c = 0; c < nc; ++c) {
        const BBox& b = bb[static_cast<sz>(c)];
        const BBox e{b.lo - ext, b.hi + ext};
        // Candidate centres lie within half the largest box of e.
        const int i0 = binOf(e.lo.x - ms[0] / 2, 0), i1 = binOf(e.hi.x + ms[0] / 2, 0);
        const int j0 = binOf(e.lo.y - ms[1] / 2, 1), j1 = binOf(e.hi.y + ms[1] / 2, 1);
        const int k0 = binOf(e.lo.z - ms[2] / 2, 2), k1 = binOf(e.hi.z + ms[2] / 2, 2);
        std::vector<label> found;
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
        centre[static_cast<sz>(f)] = faceCentreOF(pm, f);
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
        const double minDt =
            5.429675 * rMin * std::pow(rhoMax / (Estar * std::sqrt(UMagMax) + kVSmall), 0.4) / wallCollisionResolutionSteps_;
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
    // InteractionLists::sendReferredData: on a changing mesh v1912 rebuilds
    // the interaction lists from scratch (at the current points) before
    // every collision.
    buildInteractionLists();
}

void PairCollision::collide(ParcelArrays& P, scalar deltaT, const Array<Vec3>& wallU) {
    const label n = P.size();
    if (n == 0) return;
    cellOccupancy(P);
    const TrackMeshView m = mesh_.view();
    const TrackState* st = P.state.data();
    const Vec3* U = P.U.data();
    const Vec3* L = P.angularMomentum.data();
    const scalar* dP = P.d.data();
    const scalar* rhoP = P.rho.data();
    const scalar* nPart = P.nParticle.data();
    const scalar* age = P.age.data();
    const label* oid = P.origId.data();
    Vec3* f = P.f.data();
    Vec3* torque = P.torque.data();
    label* nPair = P.nPair.data();
    label* pairId = P.pairId.data();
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
    if (pos_.size() < n) {
        pos_ = Array<Vec3>(n);
        omega_ = Array<Vec3>(n);
        dEff_ = Array<scalar>(n);
        mass_ = Array<scalar>(n);
    }
    Vec3* xs = pos_.data();
    Vec3* om = omega_.data();
    scalar* de = dEff_.data();
    scalar* ms = mass_.data();
    // Each parcel's position and size once, not once per neighbour.
    parallel_for(
        n, VELA_LAMBDA(label i) {
            xs[i] = position(m, st[i]);
            const scalar di = dP[i];
            const scalar mi = rhoP[i] * (kPi / scalar(6) * (di * di * di));
            ms[i] = mi;
            om[i] = L[i] / (scalar(0.1) * mi * (di * di));
            scalar dEff = di;
            if (eq) dEff *= std::cbrt(nPart[i] * vf);
            de[i] = dEff;
        });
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
                    const scalar a = age[me] < age[o] ? age[me] : age[o];
                    forceCoeff = a / ramp < 1 ? a / ramp : scalar(1);
                }
                const Vec3 rHat = rAB / (rMag + kVSmall);
                const Vec3 UAB = U[me] - U[o];
                const scalar Rr = scalar(0.5) * dEffMe * dEffO / (dEffMe + dEffO);
                const scalar massO = ms[o];
                const scalar M = massMe * massO / (massMe + massO);
                const scalar kN = (scalar(4) / scalar(3)) * std::sqrt(Rr) * Estar;
                const scalar etaN = alpha * std::sqrt(M * kN) * pow025(overlap);
                Vec3 fN = rHat * (kN * std::pow(overlap, b) - etaN * dotOF(UAB, rHat));
                fN *= forceCoeff;
                F += fN;
                const Vec3 omegaO = om[o];
                const Vec3 USlip = UAB - dotOF(UAB, rHat) * rHat - crossOF(dEffMe / 2 * omegaMe + dEffO / 2 * omegaO, rHat);
                const int ri = R.matchPair(oid[o]);
                if (ri < 0) return;
                Vec3& tO = R.pData[ri];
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

            // 3. Walls (PairCollision::wallInteraction).
            scalar r = dMe / 2;
            if (weq) r = dMe / 2 * std::cbrt(nPart[me] * wvf);
            constexpr int kSites = 16;
            Vec3 flatPt[kSites], otherPt[kSites], sharpPt[kSites];
            scalar flatEx[kSites], otherDist[kSites], sharpEx[kSites];
            label flatF[kSites], otherF[kSites], sharpF[kSites];
            int nFlat = 0, nOther = 0, nSharp = 0;
            bool overflowSites = false;
            const scalar flatExcl = std::sqrt(3 * kSmall);
            for (label k = wOff[cell]; k < wOff[cell + 1]; ++k) {
                const label fc = wl[k];
                Vec3 nearPt;
                scalar dist;
                nearestOnFace(m, fc, fCentre[fc], xMe, nearPt, dist);
                if (!(dist < r)) continue;
                const Vec3 pW = normalisedOF(nearPt - xMe);
                const scalar align = dotOF(fNormal[fc], pW);
                if (align > scalar(1) - kSmall) {
                    bool dup = false;
                    const scalar rng = (r * flatExcl) * (r * flatExcl);
                    for (int i = 0; i < nFlat && !dup; ++i) dup = magSqr(flatPt[i] - nearPt) < rng;
                    if (!dup) {
                        if (nFlat == kSites) {
                            overflowSites = true;
                            continue;
                        }
                        flatPt[nFlat] = nearPt;
                        flatEx[nFlat] = r * r - dist * dist;
                        flatF[nFlat++] = fc;
                    }
                } else {
                    if (nOther == kSites) {
                        overflowSites = true;
                        continue;
                    }
                    otherPt[nOther] = nearPt;
                    otherDist[nOther] = dist;
                    otherF[nOther++] = fc;
                }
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
                const label patch = m.facePatch[fc - m.nInternalFaces];
                const WallProps w = wp[patchMap[patch]];
                const bool useCoh = cohesion && w.cohesion;
                const Vec3 rPW = xMe - site;
                const Vec3 UPW = U[me] - Uw[fc - m.nInternalFaces];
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
