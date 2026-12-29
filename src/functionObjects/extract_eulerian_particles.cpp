// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// extractEulerianParticles (OpenFOAM v1912): particles of a phase that
// cross a faceZone, collected into the injectedParticle cloud
// lagrangian/eulerianParticleCloud.
//
// At every execute:
//  - the faceZone faces where the linearly interpolated phase fraction
//    exceeds alphaThreshold are "blocked"; faces on non-coupled patches
//    take the patch value, faces on empty patches never block;
//  - the blocked faces split into regions connected through shared edges
//    (regionSplit2D), numbered in the order of their first face;
//  - regions are matched with those of the previous execute through faces
//    that belong to both (calculateAddressing, op for op, with its slot
//    numbering); an old region with no successor has left the zone: its
//    particle is collected (diameter cbrt(6V/pi) within minDiameter and
//    maxDiameter) at the volume-weighted face centre and velocity, with
//    the start-of-injection time soi = the current time and tag = the
//    coarse face (pairPatchAgglomeration into nLocations bins) of its first
//    face, or -1;
//  - every region accumulates |phi| deltaT (V), V Cf and V Uf of its faces.
//    On patch faces v1912 reads the patch values only when the patch index
//    is not 0 (patch 0 contributes zero): kept; v2412 when the face has a
//    patch (not -1).
// Decomposed runs (v2412 only): processor faces count on the owner side
// (the lower processor); the other side never blocks. Blocked faces seed
// their global index (zone faces of the lower processors first) and edge-
// connected sets, across processors through edges whose two points are
// shared, take their smallest seed; regions are numbered by the processor
// holding it, then by first face. The slot lists are max-reduced, each
// collected particle is reduced over OpenFOAM's tree (sumParticleOp) and
// only the master holds the cloud and the collected volume; nLocations is
// split per processor as ceil(share x nLocations), coarse faces numbered
// after the lower processors'. Every processor writes cloudProperties with
// all processors' particle counts.
// At every write: the cloud (positions with cell -1, tag, soi, d, U, origId,
// origProcId; an empty cloud writes only tag, soi, d and U, as empty
// lists, so with several objects the later ones overwrite those files) and
// the counters in uniform/functionObjects/functionObjectProperties (written
// by FunctionObjectList with the other objects' entries).
// particleCount and origId count the particles of all such objects
// (OpenFOAM's static particle counter).

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>

#include "../utilities/pair_patch_agglomeration.hpp"
#include "../utilities/primitive_patch.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela::functionObjects {

namespace {

constexpr double kRootVSmall = 1e-150;
constexpr double kGreat = 1e15;
constexpr double kPi = 3.14159265358979323846;

template <class T>
void gather(label n, const label* idx, const T* src, T* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[idx[i]]; });
}

template <class T>
std::vector<T> gatherHost(const Array<label>& idx, const T* src) {
    const label n = idx.size();
    if (n == 0) return {};
    Array<T> out(n);
    gather(n, idx.data(), src, out.data());
    return out.toHost();
}

// All objects of this type, in creation order: they share OpenFOAM's
// static particle counter and the functionObjectProperties file.
std::vector<const ExtractEulerianParticles*>& instances() {
    static thread_local std::vector<const ExtractEulerianParticles*> v;
    return v;
}
label& particleCounter() {
    static thread_local label n = 0;
    return n;
}

std::string num(double v) {
    std::string s;
    io::appendScalar(s, v, 0);
    return s;
}

}  // namespace

// OpenFOAM's sumParticleOp: the particle that has hit a face, or of the two
// the one with the larger volume, with the volumes and moments summed.
ExtractEulerianParticles::Particle ExtractEulerianParticles::sumParticles(const Particle& a, const Particle& b) {
    if (a.faceIHit != -1 && b.faceIHit == -1) return a;
    if (a.faceIHit == -1 && b.faceIHit != -1) return b;
    if (a.faceIHit != -1 && b.faceIHit != -1) {
        Particle s = a.V > b.V ? a : b;
        s.V = a.V + b.V;
        s.VC = a.VC + b.VC;
        s.VU = a.VU + b.VU;
        return s;
    }
    return Particle{};
}

ExtractEulerianParticles::ExtractEulerianParticles(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const bool decomposed = parallel::nRanks() > 1;
    // (v1912's faceValue reads patch -1 for the neighbour side of a
    // processor face; only v2412's form is ported for decomposed runs.)
    if (decomposed && !(io::v2412Dialect() && !io::foundationDialect()))
        io::refuse("functionObjects", dict.path() + ": extractEulerianParticles in decomposed runs before v2412");
    const PolyMesh& mesh = host.polyMesh();
    const auto& extras = host.caseRef().meshExtras();
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const std::string& t = mesh.patches[p].type;
        if (t == "empty" || t == "wedge")
            throw std::runtime_error(dict.path() + ": " + name_ + " function object only applicable to 3-D cases");
    }
    zoneName_ = dict.get<std::string>("faceZone");
    alphaName_ = dict.get<std::string>("alpha");
    dict.readIfPresent("alphaThreshold", alphaThreshold_);
    dict.readIfPresent("U", UName_);
    dict.readIfPresent("rho", rhoName_);
    dict.readIfPresent("phi", phiName_);
    dict.readIfPresent("nLocations", nLocations_);
    minDiameter_ = kRootVSmall;
    maxDiameter_ = kGreat;
    dict.readIfPresent("minDiameter", minDiameter_);
    dict.readIfPresent("maxDiameter", maxDiameter_);

    const io::Zone* zone = nullptr;
    for (const auto& z : extras.faceZones)
        if (z.name == zoneName_) zone = &z;
    if (!zone) {
        std::string names;
        for (const auto& z : extras.faceZones) names += " " + z.name;
        throw std::runtime_error(dict.path() + ": Unable to find faceZone " + zoneName_ +
                                 ". Available faceZones are: (" + names + " )");
    }
    const label nZ = static_cast<label>(zone->labels.size());
    // OpenFOAM's globalIndex of the zone faces (processor faces counted on
    // both sides).
    long long nAll = nZ;
    if (decomposed) {
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(nZ));
        nAll = 0;
        for (std::size_t r = 0; r < counts.size(); ++r) {
            if (static_cast<int>(r) < parallel::myRank()) zoneOffset_ += counts[r];
            nAll += counts[r];
        }
    }
    if (nAll < nLocations_) {
        throw std::runtime_error(dict.path() + ": faceZone " + zoneName_ + ": Number of faceZone faces (" +
                                 std::to_string(nAll) + ") is less than the number of requested locations (" +
                                 std::to_string(nLocations_) + ").");
    }
    if (log_) {
        host.log() << "extractEulerianParticles " << name_ << " output:\n    faceZone : " << zoneName_
                   << "\n    faces    : " << nAll << "\n\n";
    }
    std::vector<parallel::ProcessorPatch> procPatches;
    if (decomposed) procPatches = parallel::processorPatches(mesh, extras);

    // Zone faces: FvMesh face (-1 on empty patches), patch, centre.
    const FvMesh& fm = host.context().mesh();
    const std::vector<label>& polyOf = fm.polyFaces();
    std::vector<label> fvOf(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (std::size_t f = 0; f < polyOf.size(); ++f)
        if (polyOf[f] >= 0) fvOf[static_cast<std::size_t>(polyOf[f])] = static_cast<label>(f);
    const label nIntPoly = mesh.nInternalFaces();
    const label nInt = fm.nInternalFaces();
    const MeshGeometry geo = computeGeometry(mesh);
    std::vector<label> idx;
    std::vector<std::vector<label>> faces;
    for (label pf : zone->labels) {
        const label f = fvOf[static_cast<std::size_t>(pf)];
        label patchi = -1;
        if (pf >= nIntPoly) {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& pp = mesh.patches[p];
                if (pf >= pp.start && pf < pp.start + pp.size) patchi = static_cast<label>(p);
            }
            if (f >= 0 && f < nInt) {
                io::refuse("functionObjects", dict.path() + ": extractEulerianParticles faceZone " + zoneName_ +
                                                  " with faces on coupled patches");
            }
        }
        // A processor face: the owner side (lower processor) uses the patch
        // value; the other side never blocks and gives zero (patch -1).
        bool nbrSide = false;
        for (const auto& pp : procPatches)
            if (pp.patchi == patchi && pp.neighbProcNo < parallel::myRank()) nbrSide = true;
        procNeighbour_.push_back(nbrSide ? 1 : 0);
        zoneFv_.push_back(f);
        patchId_.push_back(f >= 0 && !nbrSide ? patchi : -1);
        idx.push_back(f >= 0 ? f : 0);
        Cf_.push_back(geo.faceCentres[static_cast<std::size_t>(pf)]);
        const label* v = mesh.face(pf);
        faces.emplace_back(v, v + mesh.faceSize(pf));
    }
    zoneIdx_.assign(idx);
    utilities::PrimitivePatch patch(faces);
    edgeFaces_ = patch.edgeFaces;
    faceEdges_ = patch.faceEdges;
    edgeKey_.assign(patch.edges.size(), {-1, -1});
    if (decomposed) {
        // The patch edges that may be copies of another processor's
        // (PatchEdgeFaceWave syncs coupled edges): both points shared.
        const parallel::SharedPoints shared(mesh, procPatches);
        std::map<label, long long> gid;
        for (std::size_t k = 0; k < shared.points().size(); ++k) gid[shared.points()[k]] = shared.gids()[k];
        for (std::size_t e = 0; e < patch.edges.size(); ++e) {
            const auto a = gid.find(patch.meshPoints[static_cast<std::size_t>(patch.edges[e][0])]);
            const auto b = gid.find(patch.meshPoints[static_cast<std::size_t>(patch.edges[e][1])]);
            if (a == gid.end() || b == gid.end()) continue;
            edgeKey_[e] = {std::min(a->second, b->second), std::max(a->second, b->second)};
        }
    }
    if (nLocations_ > 0) {
        std::vector<utilities::PPoint> lp(patch.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) {
            const Vec3& x = mesh.points[static_cast<std::size_t>(patch.meshPoints[i])];
            lp[i] = {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)};
        }
        // Decomposed: ceil(this processor's share of the faces x nLocations)
        // locations per processor, numbered after the lower processors'.
        label nLoc = nLocations_;
        if (decomposed)
            nLoc = static_cast<label>(std::ceil(static_cast<double>(nZ) / static_cast<double>(nAll) * nLocations_));
        label nCoarse = 0;
        if (nZ > 0) {
            fineToCoarse_ = utilities::agglomeratePatch(patch.localFaces, lp, nLoc, 180.0, 10, zoneName_);
            for (label c : fineToCoarse_) nCoarse = std::max(nCoarse, c + 1);
        }
        long long nCoarseAll = nCoarse;
        if (decomposed) {
            const std::vector<long long> counts = parallel::allGather(static_cast<long long>(nCoarse));
            nCoarseAll = 0;
            for (std::size_t r = 0; r < counts.size(); ++r) {
                if (static_cast<int>(r) < parallel::myRank()) coarseOffset_ += counts[r];
                nCoarseAll += counts[r];
            }
        }
        if (log_) host.log() << "Created " << nCoarseAll << " coarse faces\n";
    }
    regions0_.assign(static_cast<std::size_t>(nZ), -1);

    // Counters of a restart (functionObjectProperties of the start time).
    const std::string props =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (std::filesystem::exists(props)) {
        const io::Dictionary d = io::readDictionary(props, host.caseRef().parseOptions());
        if (const io::Dictionary* s = d.findDict(name_)) {
            s->readIfPresent("nCollectedParticles", nCollected_);
            s->readIfPresent("collectedVolume", collectedVolume_);
            s->readIfPresent("nDiscardedParticles", nDiscarded_);
            s->readIfPresent("discardedVolume", discardedVolume_);
        }
    }
    const std::string cloudDir =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/lagrangian/eulerianParticleCloud";
    if (std::filesystem::exists(cloudDir + "/positions")) {
        io::refuse("functionObjects",
                   dict.path() + ": extractEulerianParticles restarted from a time with an eulerianParticleCloud");
    }
    instances().push_back(this);
}

ExtractEulerianParticles::~ExtractEulerianParticles() {
    auto& v = instances();
    v.erase(std::remove(v.begin(), v.end(), this), v.end());
}

void ExtractEulerianParticles::collect(double time, label region) {
    Particle p = particles_[static_cast<std::size_t>(regionToParticle_.at(region))];
    if (p.faceIHit != -1 && nLocations_)
        p.faceIHit = static_cast<label>(coarseOffset_) + fineToCoarse_[static_cast<std::size_t>(p.faceIHit)];
    // reduce(p, sumParticleOp) over OpenFOAM's tree: process q combines
    // (its value, that of q + 2^j) for 2^j below q's lowest set bit.
    if (parallel::nRanks() > 1) {
        const std::vector<double> mine = {
            static_cast<double>(p.faceIHit), p.V, p.VC.x, p.VC.y, p.VC.z, p.VU.x, p.VU.y, p.VU.z};
        const std::vector<double> all = parallel::allGathervOf(mine);
        const std::size_t np = all.size() / 8;
        std::vector<Particle> q(np);
        for (std::size_t r = 0; r < np; ++r) {
            const double* a = &all[8 * r];
            q[r].faceIHit = static_cast<label>(a[0]);
            q[r].V = a[1];
            q[r].VC = Vec3{static_cast<scalar>(a[2]), static_cast<scalar>(a[3]), static_cast<scalar>(a[4])};
            q[r].VU = Vec3{static_cast<scalar>(a[5]), static_cast<scalar>(a[6]), static_cast<scalar>(a[7])};
        }
        for (std::size_t step = 1; step < np; step *= 2)
            for (std::size_t k = 0; k + step < np; k += 2 * step) q[k] = sumParticles(q[k], q[k + step]);
        p = q[0];
    }
    const double d = std::cbrt(6.0 * p.V / kPi);
    if (d > minDiameter_ && d < maxDiameter_) {
        // (the master holds the cloud and the collected volume)
        if (parallel::master()) {
            Injected ip;
            ip.position = p.VC / (p.V + kRootVSmall);
            ip.U = p.VU / (p.V + kRootVSmall);
            ip.tag = nLocations_ ? p.faceIHit : -1;
            ip.soi = time;
            ip.d = std::cbrt(6 * p.V / kPi);
            ip.origId = particleCounter()++;
            cloud_.push_back(ip);
            collectedVolume_ += p.V;
        }
        ++nCollected_;
    } else {
        ++nDiscarded_;
        discardedVolume_ += p.V;
    }
}

void ExtractEulerianParticles::execute() {
    if (log_) host_.log() << "extractEulerianParticles " << name_ << " output:\n";
    const fv::volScalarField* alpha = scalarField(alphaName_);
    if (!alpha) throw std::runtime_error("function object " + name_ + ": field " + alphaName_ + " not found");
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error("function object " + name_ + ": field " + UName_ + " not found");
    const std::size_t nZ = zoneFv_.size();
    const double time = host_.time();

    // Blocked faces.
    const auto alphaf = fv::fvc::interpolate(*alpha);
    const std::vector<scalar> af = gatherHost(zoneIdx_, alphaf.values().data());
    std::vector<char> blocked(nZ, 0);
    for (std::size_t i = 0; i < nZ; ++i)
        if (zoneFv_[i] >= 0 && !procNeighbour_[i] && static_cast<double>(af[i]) > alphaThreshold_) blocked[i] = 1;

    // regionSplit2D: each blocked face seeds its global index among the
    // blocked faces (offset by the zone faces of the lower processors); the
    // edge wave leaves every set of edge-connected blocked faces, across
    // processors too, with its smallest seed. Regions are numbered by
    // processor (the one holding the seed), then in the order of their
    // first face there.
    const bool decomposed = parallel::nRanks() > 1;
    std::vector<label> comp(nZ, -1);
    std::vector<long long> compMin;
    {
        long long next = zoneOffset_;
        std::vector<long long> seed(nZ, -1);
        for (std::size_t f = 0; f < nZ; ++f)
            if (blocked[f]) seed[f] = next++;
        for (std::size_t s0 = 0; s0 < nZ; ++s0) {
            if (!blocked[s0] || comp[s0] >= 0) continue;
            const label id = static_cast<label>(compMin.size());
            long long lo = seed[s0];
            std::vector<std::size_t> stack{s0};
            comp[s0] = id;
            while (!stack.empty()) {
                const std::size_t f = stack.back();
                stack.pop_back();
                lo = std::min(lo, seed[f]);
                for (label e : faceEdges_[f]) {
                    for (label g : edgeFaces_[static_cast<std::size_t>(e)]) {
                        const auto gi = static_cast<std::size_t>(g);
                        if (blocked[gi] && comp[gi] < 0) {
                            comp[gi] = id;
                            stack.push_back(gi);
                        }
                    }
                }
            }
            compMin.push_back(lo);
        }
    }
    if (decomposed) {
        // Components joined through coupled edges (the same two shared
        // points on several processors) take the smallest seed of all.
        std::vector<long long> rec;  // k0 k1 rank comp min
        const long long me = parallel::myRank();
        for (std::size_t e = 0; e < edgeKey_.size(); ++e) {
            if (edgeKey_[e][0] < 0) continue;
            std::vector<label> cs;
            for (label g : edgeFaces_[e])
                if (comp[static_cast<std::size_t>(g)] >= 0) cs.push_back(comp[static_cast<std::size_t>(g)]);
            std::sort(cs.begin(), cs.end());
            cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
            for (label c : cs) {
                rec.insert(rec.end(), {edgeKey_[e][0], edgeKey_[e][1], me, static_cast<long long>(c),
                                       compMin[static_cast<std::size_t>(c)]});
            }
        }
        const std::vector<long long> all = parallel::allGathervOf(rec);
        std::map<std::pair<long long, long long>, std::size_t> node;
        std::vector<std::size_t> parent;
        std::vector<long long> lo;
        auto find = [&](std::size_t x) {
            while (parent[x] != x) x = parent[x] = parent[parent[x]];
            return x;
        };
        std::map<std::pair<long long, long long>, std::size_t> byEdge;
        for (std::size_t i = 0; i + 4 < all.size(); i += 5) {
            const auto key = std::make_pair(all[i + 2], all[i + 3]);
            auto it = node.find(key);
            if (it == node.end()) {
                it = node.emplace(key, parent.size()).first;
                parent.push_back(parent.size());
                lo.push_back(all[i + 4]);
            }
            const auto ek = std::make_pair(all[i], all[i + 1]);
            auto jt = byEdge.find(ek);
            if (jt == byEdge.end()) {
                byEdge.emplace(ek, it->second);
            } else {
                const std::size_t ra = find(it->second), rb = find(jt->second);
                if (ra != rb) {
                    parent[ra] = rb;
                    lo[rb] = std::min(lo[rb], lo[ra]);
                }
            }
        }
        for (std::size_t c = 0; c < compMin.size(); ++c) {
            const auto it = node.find(std::make_pair(me, static_cast<long long>(c)));
            if (it != node.end()) compMin[c] = lo[find(it->second)];
        }
    }
    std::vector<label> region(nZ, -1);
    label nRegions = 0;
    {
        const long long nZl = static_cast<long long>(nZ);
        std::map<long long, label> local;
        std::vector<long long> order;
        for (std::size_t f = 0; f < nZ; ++f) {
            if (comp[f] < 0) continue;
            const long long r = compMin[static_cast<std::size_t>(comp[f])];
            if (r >= zoneOffset_ && r < zoneOffset_ + nZl && local.emplace(r, static_cast<label>(order.size())).second)
                order.push_back(r);
        }
        std::map<long long, label> compact;
        if (decomposed) {
            long long myOffset = 0;
            const std::vector<long long> counts = parallel::allGather(static_cast<long long>(order.size()));
            for (int r = 0; r < parallel::myRank(); ++r) myOffset += counts[static_cast<std::size_t>(r)];
            std::vector<long long> pairs;
            for (std::size_t k = 0; k < order.size(); ++k)
                pairs.insert(pairs.end(), {order[k], myOffset + static_cast<long long>(k)});
            const std::vector<long long> all = parallel::allGathervOf(pairs);
            for (std::size_t i = 0; i + 1 < all.size(); i += 2) compact[all[i]] = static_cast<label>(all[i + 1]);
        } else {
            for (std::size_t k = 0; k < order.size(); ++k) compact[order[k]] = static_cast<label>(k);
        }
        nRegions = static_cast<label>(compact.size());
        for (std::size_t f = 0; f < nZ; ++f)
            if (comp[f] >= 0) region[f] = compact.at(compMin[static_cast<std::size_t>(comp[f])]);
    }

    // calculateAddressing.
    {
        std::vector<label> oldToNew(particles_.size(), -1);
        std::vector<label> newToNew(static_cast<std::size_t>(nRegions));
        for (label i = 0; i < nRegions; ++i) newToNew[static_cast<std::size_t>(i)] = i;
        for (std::size_t f = 0; f < nZ; ++f) {
            const label nr = region[f], orr = regions0_[f];
            if (nr != -1 && orr != -1) {
                // (v1912 has no bounds check here; the list always covers
                // the old regions since particles_ has one slot per region)
                const auto o = static_cast<std::size_t>(orr);
                newToNew[static_cast<std::size_t>(nr)] = std::max(nr, oldToNew.at(o));
                oldToNew.at(o) = nr;
            }
        }
        // (listCombineReduce with maxEqOp)
        const auto maxOver = [&](std::vector<label>& v) {
            if (!decomposed) return;
            const std::vector<label> all = parallel::allGathervOf(v);
            for (std::size_t i = 0; i < all.size(); ++i) v[i % v.size()] = std::max(v[i % v.size()], all[i]);
        };
        maxOver(newToNew);
        label nParticle = -1;
        std::vector<char> seen(static_cast<std::size_t>(nRegions) + 1, 0);
        std::map<label, label> newMap;
        for (label r0 = 0; r0 < nRegions; ++r0) {
            const label r = newToNew[static_cast<std::size_t>(r0)];
            if (!seen[static_cast<std::size_t>(r)]) {
                seen[static_cast<std::size_t>(r)] = 1;
                ++nParticle;
            }
            newMap[r0] = nParticle;
        }
        maxOver(oldToNew);
        std::vector<Particle> newParticles(newMap.size());
        for (std::size_t o = 0; o < oldToNew.size(); ++o) {
            const label nr = oldToNew[o];
            if (nr == -1) {
                collect(time, static_cast<label>(o));
            } else {
                const label np = newMap.at(nr);
                const label op = regionToParticle_.at(static_cast<label>(o));
                Particle& a = newParticles[static_cast<std::size_t>(np)];
                const Particle& b = particles_[static_cast<std::size_t>(op)];
                a = sumParticles(a, b);
            }
        }
        particles_ = std::move(newParticles);
        regionToParticle_ = std::move(newMap);
        regions0_ = region;
    }

    // accumulateParticleInfo.
    {
        const fv::surfaceScalarField* phiReg = host_.context().registry().surfaceScalar(phiName_);
        const fv::surfaceScalarField& phi = phiReg ? *phiReg : host_.phi();
        std::vector<scalar> ph = gatherHost(zoneIdx_, phi.values().data());
        if (host_.compressible()) {
            // a mass flux: phi/interpolate(rho)
            const fv::volScalarField* rho = scalarField(rhoName_);
            if (!rho) throw std::runtime_error("function object " + name_ + ": field " + rhoName_ + " not found");
            const auto rhof = fv::fvc::interpolate(*rho);
            const std::vector<scalar> rf = gatherHost(zoneIdx_, rhof.values().data());
            for (std::size_t i = 0; i < nZ; ++i) ph[i] /= rf[i];
        }
        const auto Uf = fv::fvc::interpolate(*U);
        const std::vector<Vec3> uf = gatherHost(zoneIdx_, Uf.values().data());
        const double deltaT = host_.deltaT();
        const label nInt = host_.context().mesh().nInternalFaces();
        const bool v2412 = io::v2412Dialect() && !io::foundationDialect();
        for (std::size_t f = 0; f < nZ; ++f) {
            const label nr = region[f];
            if (nr == -1) continue;
            Particle& p = particles_[static_cast<std::size_t>(regionToParticle_.at(nr))];
            if (p.faceIHit < 0) {
                p.faceIHit = static_cast<label>(f);
                p.V = 0;
                p.VC = Vec3{};
                p.VU = Vec3{};
            }
            // faceValue on patch faces: zero for patch 0 in v1912 (patchi !=
            // 0), for faces without a patch (patch -1) in v2412.
            const bool zero = zoneFv_[f] >= nInt && patchId_[f] == (v2412 ? -1 : 0);
            const double magPhi = zero ? 0.0 : std::abs(static_cast<double>(ph[f]));
            const Vec3 u = zero ? Vec3{} : uf[f];
            const double dV = magPhi * deltaT;
            p.V += dV;
            p.VC = p.VC + static_cast<scalar>(dV) * Cf_[f];
            p.VU = p.VU + static_cast<scalar>(dV) * u;
        }
    }
    if (log_) {
        host_.log() << "    Collected particles   : " << nCollected_
                    << "\n    Collected volume      : " << host_.num(collectedVolume_)
                    << "\n    Discarded particles   : " << nDiscarded_
                    << "\n    Discarded volume      : " << host_.num(discardedVolume_)
                    << "\n    Particles in progress : " << particles_.size() << "\n\n";
    }
}

void ExtractEulerianParticles::write() {
    const io::ControlDict& control = host_.caseRef().control();
    io::WriteOptions opts;
    opts.precision = std::max(1, control.writePrecision);
    const std::string tn = host_.timeName();
    const std::string dir = host_.caseRef().dataDir() + "/" + tn;
    const std::string loc = tn + "/lagrangian/eulerianParticleCloud";
    std::filesystem::create_directories(dir + "/lagrangian/eulerianParticleCloud");
    const auto sc = [&](double v) {
        std::string s;
        io::appendScalar(s, v, opts.precision);
        return s;
    };
    const auto vec = [&](const Vec3& v) { return "(" + sc(v.x) + " " + sc(v.y) + " " + sc(v.z) + ")"; };
    // UList::writeList: uniform lists of more than one entry as N{v}, up
    // to 10 entries on one line, else one per line.
    const auto list = [&](const std::string& cls, const std::string& obj, const std::vector<std::string>& v,
                          bool uniformCompare) {
        std::string s = io::fileHeader(cls, loc, obj, opts);
        bool uniform = uniformCompare && v.size() > 1;
        for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = v[k] == v[0];
        s += std::to_string(v.size());
        if (uniform) {
            s += "{" + v[0] + "}";
        } else if (v.size() <= 10) {
            s += "(";
            for (std::size_t k = 0; k < v.size(); ++k) s += (k ? " " : "") + v[k];
            s += ")";
        } else {
            s += "\n(\n";
            for (const auto& x : v) s += x + "\n";
            s += ")";
        }
        s += io::fileFooter();
        io::writeFileContents(dir + "/lagrangian/eulerianParticleCloud/" + obj, s, false);
    };
    // cloudProperties (all particles made so far, as v1912's counter).
    {
        std::string s =
            io::fileHeader("dictionary", tn + "/uniform/lagrangian/eulerianParticleCloud", "cloudProperties", opts);
        // (every processor lists all processors' counts)
        std::vector<long long> counts{static_cast<long long>(particleCounter())};
        if (parallel::nRanks() > 1) counts = parallel::allGather(counts[0]);
        s += "geometry        positions;\n";
        for (std::size_t r = 0; r < counts.size(); ++r)
            s += "\nprocessor" + std::to_string(r) + "\n{\n    particleCount   " + std::to_string(counts[r]) + ";\n}\n";
        s += io::fileFooter();
        std::filesystem::create_directories(dir + "/uniform/lagrangian/eulerianParticleCloud");
        io::writeFileContents(dir + "/uniform/lagrangian/eulerianParticleCloud/cloudProperties", s, false);
    }
    // (scalars compared as values for the uniform form, by their text here:
    // the text is the shortest form of the value at this precision)
    if (!cloud_.empty()) {
        std::string s = io::fileHeader("Cloud", loc, "positions", opts);
        s += std::to_string(cloud_.size()) + "\n(\n";
        for (const Injected& p : cloud_) s += vec(p.position) + " -1\n";
        s += ")\n" + io::fileFooter();
        io::writeFileContents(dir + "/lagrangian/eulerianParticleCloud/positions", s, false);
        std::vector<std::string> pid(cloud_.size(), "0"), oid;
        for (const Injected& p : cloud_) oid.push_back(std::to_string(p.origId));
        list("labelField", "origProcId", pid, true);
        list("labelField", "origId", oid, true);
    }
    std::vector<std::string> tag, soi, d, U;
    for (const Injected& p : cloud_) {
        tag.push_back(std::to_string(p.tag));
        soi.push_back(sc(p.soi));
        d.push_back(sc(p.d));
        U.push_back(vec(p.U));
    }
    list("labelField", "tag", tag, true);
    list("scalarField", "soi", soi, true);
    list("scalarField", "d", d, true);
    list("vectorField", "U", U, true);
}

std::string ExtractEulerianParticles::stateEntry() const {
    return name_ + "\n{\n    nCollectedParticles " + std::to_string(nCollected_) + ";\n    collectedVolume " +
           num(collectedVolume_) + ";\n    nDiscardedParticles " + std::to_string(nDiscarded_) +
           ";\n    discardedVolume " + num(discardedVolume_) + ";\n}\n";
}

}  // namespace vela::functionObjects
