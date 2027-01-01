// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "point_interpolation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/split_ami.hpp"

namespace vela::functionObjects {

bool isCoupledPatchType(const std::string& type) {
    return type == "cyclic" || type == "cyclicAMI" || type == "cyclicACMI" || type == "cyclicPeriodicAMI" ||
           type == "cyclicSlip" || type == "processor" || type == "processorCyclic" || type == "cyclicRepeatAMI";
}

namespace {

template <class T>
constexpr int nComp() {
    if constexpr (std::is_arithmetic_v<T>)
        return 1;
    else
        return static_cast<int>(sizeof(T) / sizeof(scalar));
}
// Components by name (tensors index themselves): reading a struct through a
// scalar* past its first member is undefined behaviour.
inline scalar& vecComponent(Vec3& x, int c) { return c == 0 ? x.x : c == 1 ? x.y : x.z; }
template <class T>
scalar component(const T& x, int c) {
    if constexpr (std::is_arithmetic_v<T>)
        return static_cast<scalar>(x);
    else if constexpr (std::is_same_v<T, Vec3>)
        return vecComponent(const_cast<Vec3&>(x), c);
    else
        return x[c];
}
template <class T>
void setComponent(T& x, int c, scalar v) {
    if constexpr (std::is_arithmetic_v<T>)
        x = static_cast<T>(v);
    else if constexpr (std::is_same_v<T, Vec3>)
        vecComponent(x, c) = v;
    else
        x[c] = v;
}

constexpr int kProcCyclicTag = 7471;  // + 4 * ProcessorPatch::tag

}  // namespace

CellPointInterpolation::CellPointInterpolation(const PolyMesh& mesh) : mesh_(mesh), geo_(computeGeometry(mesh)) {
    build(nullptr);
}

CellPointInterpolation::CellPointInterpolation(const PolyMesh& mesh,
                                               const std::vector<parallel::ProcessorPatch>& processorPatches)
    : mesh_(mesh), geo_(computeGeometry(mesh)) {
    build(&processorPatches);
}

template <class T>
void CellPointInterpolation::sumShared(std::vector<T>& v, bool masterOnly) const {
    constexpr int nc = nComp<T>();
    std::vector<scalar> shared(static_cast<std::size_t>(nShared_) * nc, 0);
    for (std::size_t p = 0; p < v.size(); ++p) {
        const label e = sharedEntry_[p];
        if (e < 0 || (masterOnly && !sharedMaster_[p])) continue;
        for (int c = 0; c < nc; ++c) shared[static_cast<std::size_t>(e) * nc + c] += component(v[p], c);
    }
    parallel::sum(shared.data(), static_cast<int>(shared.size()));
    for (std::size_t p = 0; p < v.size(); ++p) {
        const label e = sharedEntry_[p];
        if (e < 0) continue;
        for (int c = 0; c < nc; ++c) setComponent(v[p], c, shared[static_cast<std::size_t>(e) * nc + c]);
    }
}

template <class T>
void CellPointInterpolation::syncPoints(std::vector<T>& v, bool maxCopy) const {
    // Collocated copies (processor patches) summed.
    if (nShared_ > 0) sumShared(v, false);
    // The other sides of the processorCyclic patches, as they are now.
    std::vector<std::vector<T>> in(procCyclic_.size()), out(procCyclic_.size());
    if (!procCyclic_.empty()) {
        parallel::Exchange ex;
        for (std::size_t i = 0; i < procCyclic_.size(); ++i) {
            const ProcCyclic& pc = procCyclic_[i];
            in[i].resize(pc.slotPoints.size());
            ex.receive(pc.neighbProcNo, kProcCyclicTag + 4 * pc.tag, in[i].data(), in[i].size() * sizeof(T));
        }
        for (std::size_t i = 0; i < procCyclic_.size(); ++i) {
            const ProcCyclic& pc = procCyclic_[i];
            for (label p : pc.slotPoints) out[i].push_back(v[static_cast<std::size_t>(p)]);
            ex.send(pc.neighbProcNo, kProcCyclicTag + 4 * pc.tag, out[i].data(), out[i].size() * sizeof(T));
        }
        ex.waitAll();
    }
    // Separated contributions: cyclic patches, then processorCyclic ones
    // (patch order).
    addCyclic(v);
    addAmi(v);
    for (std::size_t i = 0; i < procCyclic_.size(); ++i)
        for (const auto& [p, slot] : procCyclic_[i].add)
            v[static_cast<std::size_t>(p)] = v[static_cast<std::size_t>(p)] + in[i][static_cast<std::size_t>(slot)];
    // Every copy takes its master's (lowest process's) value; with
    // decomposed cyclicAMI pairs the copies differ before (v2412 keeps the
    // master's too).
    if (nShared_ <= 0) return;
    if constexpr (std::is_arithmetic_v<T>) {
        if (maxCopy) {
            // (Interpolated ones: positive.)
            std::vector<scalar> shared(static_cast<std::size_t>(nShared_), -std::numeric_limits<scalar>::max());
            for (std::size_t p = 0; p < v.size(); ++p) {
                const label e = sharedEntry_[p];
                if (e >= 0)
                    shared[static_cast<std::size_t>(e)] =
                        std::max(shared[static_cast<std::size_t>(e)], static_cast<scalar>(v[p]));
            }
            parallel::max(shared.data(), static_cast<int>(shared.size()));
            for (std::size_t p = 0; p < v.size(); ++p)
                if (sharedEntry_[p] >= 0) v[p] = static_cast<T>(shared[static_cast<std::size_t>(sharedEntry_[p])]);
            return;
        }
    }
    sumShared(v, true);
}

void CellPointInterpolation::build(const std::vector<parallel::ProcessorPatch>* processorPatches) {
    const PolyMesh& mesh = mesh_;
    foundationRules_ = io::foundationDialect() || io::foundationLegacy();
    const label nPoints = mesh.nPoints(), nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };

    // Boundary faces whose patch values define the point values, and points
    // touching coupled faces.
    std::vector<char> patchFace(sz(nFaces - nInt), 0);
    std::vector<char> patchPoint(sz(nPoints), 0), coupledPoint(sz(nPoints), 0), procPoint(sz(nPoints), 0);
    for (const Patch& p : mesh.patches) {
        const bool coupled = isCoupledPatchType(p.type);
        const bool proc = p.type == "processor";
        if (p.type == "empty") continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                (proc ? procPoint : coupled ? coupledPoint : patchPoint)[sz(v[i])] = 1;
            }
            if (!coupled) patchFace[sz(f - nInt)] = 1;
        }
    }

    // Points on processor patches are shared with other processors: they
    // are matched by their coordinates and numbered by the sorted list of all
    // shared points, so that every processor adds its contributions to the
    // same entry. decomposePar copies the points exactly, but on a moving
    // mesh each processor moves its copy of a point itself, so copies can
    // differ by round-off: points closer than a tolerance (1e-9 of the
    // mesh's extent, far below any edge length) are the same point. A shared
    // point is a patch point if it is one on any processor.
    std::vector<label> sharedLocal;  // this processor's shared points, by entry
    if (parallel::nRanks() > 1 && processorPatches) {
        // Matched through the processor faces (face i of the patch against
        // face i of the neighbour's, vertex j against vertex (n - j) % n),
        // as OpenFOAM's globalPoints: coincident points that are not the
        // same point (the two sides of a cyclicAMI, e.g. on a processor
        // boundary) stay apart. Points are numbered across processors
        // (rank-major); an entry is a set of linked points, numbered by its
        // lowest number.
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(nPoints));
        long long offset = 0;
        for (int r = 0; r < parallel::myRank(); ++r) offset += counts[static_cast<std::size_t>(r)];
        // Per neighbour (its plain processor patches, in patch order): our
        // points in our vertex order (sent), and in the neighbour's (vertex j
        // of its copy of a face is our vertex (n - j) % n), which pair with
        // the points it sends.
        std::map<int, std::pair<std::vector<long long>, std::vector<long long>>> slots;
        for (const parallel::ProcessorPatch& pp : *processorPatches) {
            if (pp.tag != 0) continue;  // processorCyclic: separated (below)
            auto& [own, mine] = slots[pp.neighbProcNo];
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                for (label j = 0; j < n; ++j) {
                    own.push_back(offset + v[j]);
                    mine.push_back(offset + v[(n - j) % n]);
                }
            }
        }
        std::vector<long long> links;  // pairs (own, neighbour's), own < neighbour's
        for (const auto& [nbr, lists] : slots) {
            const auto& [own, mine] = lists;
            const std::vector<long long> theirs = parallel::swap(nbr, 9377, own, own.size());
            for (std::size_t k = 0; k < mine.size(); ++k)
                if (mine[k] < theirs[k]) links.insert(links.end(), {mine[k], theirs[k]});
        }
        const std::vector<long long> all = parallel::allGathervOf(links);
        std::map<long long, long long> parent;
        const std::function<long long(long long)> root = [&](long long x) {
            auto it = parent.find(x);
            if (it == parent.end()) return x;
            const long long r = root(it->second);
            it->second = r;
            return r;
        };
        for (std::size_t i = 0; i + 1 < all.size(); i += 2) {
            const long long a = root(all[i]), b = root(all[i + 1]);
            if (a != b) parent[std::max(a, b)] = std::min(a, b);
        }
        std::vector<long long> roots;
        for (std::size_t i = 0; i < all.size(); ++i) roots.push_back(root(all[i]));
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        nShared_ = static_cast<label>(roots.size());
        sharedEntry_.assign(sz(nPoints), -1);
        std::vector<scalar> flags(roots.size(), 0);
        for (label p = 0; p < nPoints; ++p) {
            if (!procPoint[sz(p)]) continue;
            const long long r = root(offset + p);
            const auto it = std::lower_bound(roots.begin(), roots.end(), r);
            if (it == roots.end() || *it != r) continue;  // linked to no other processor
            const label e = static_cast<label>(it - roots.begin());
            sharedEntry_[sz(p)] = e;
            if (patchPoint[sz(p)]) flags[sz(e)] = 1;
        }
        parallel::max(flags.data(), static_cast<int>(flags.size()));
        for (label p = 0; p < nPoints; ++p) {
            if (sharedEntry_[sz(p)] >= 0 && flags[sz(sharedEntry_[sz(p)])] > 0) patchPoint[sz(p)] = 1;
        }
    } else if (parallel::nRanks() > 1) {
        std::vector<scalar> mine;
        const scalar big = std::numeric_limits<scalar>::max();
        Vec3 lo{big, big, big}, hi{-big, -big, -big};
        for (label p = 0; p < nPoints; ++p) {
            const Vec3 x = mesh.points[sz(p)];
            lo = Vec3{std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
            hi = Vec3{std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
            if (!procPoint[sz(p)]) continue;
            mine.insert(mine.end(), {x.x, x.y, x.z});
        }
        scalar ext = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, scalar(0)});
        parallel::max(&ext, 1);
        const scalar tol = 1e-9 * ext;
        std::vector<int> counts;
        const std::vector<scalar> all = parallel::allGatherv(mine, &counts);
        const std::size_t n = all.size() / 3;
        const auto X = [&](std::size_t i) { return Vec3{all[3 * i], all[3 * i + 1], all[3 * i + 2]}; };
        // Cluster: sort by x, join points within tol in every coordinate.
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            const Vec3 xa = X(a), xb = X(b);
            return std::tie(xa.x, xa.y, xa.z) < std::tie(xb.x, xb.y, xb.z);
        });
        std::vector<std::size_t> root(n);
        for (std::size_t i = 0; i < n; ++i) root[i] = i;
        const auto find = [&](std::size_t i) {
            while (root[i] != i) i = root[i] = root[root[i]];
            return i;
        };
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 a = X(order[k]);
            for (std::size_t j = k + 1; j < n; ++j) {
                const Vec3 b = X(order[j]);
                if (b.x - a.x > tol) break;
                if (std::abs(b.y - a.y) <= tol && std::abs(b.z - a.z) <= tol) {
                    const std::size_t ra = find(order[k]), rb = find(order[j]);
                    if (ra != rb) root[std::max(ra, rb)] = std::min(ra, rb);
                }
            }
        }
        // Entries numbered by their smallest member in sorted order.
        std::vector<label> entryOf(n, -1), clusterEntry(n, -1);
        label nEntries = 0;
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t r = find(order[k]);
            if (clusterEntry[r] < 0) clusterEntry[r] = nEntries++;
            entryOf[order[k]] = clusterEntry[r];
        }
        nShared_ = nEntries;
        sharedEntry_.assign(sz(nPoints), -1);
        std::vector<scalar> flags(sz(nEntries), 0);
        std::size_t first = 0;
        for (int r = 0; r < parallel::myRank(); ++r) first += static_cast<std::size_t>(counts[sz(r)]) / 3;
        std::size_t i = first;
        for (label p = 0; p < nPoints; ++p) {
            if (!procPoint[sz(p)]) continue;
            const label e = entryOf[i++];
            sharedEntry_[sz(p)] = e;
            if (patchPoint[sz(p)]) flags[sz(e)] = 1;
        }
        parallel::max(flags.data(), static_cast<int>(flags.size()));
        for (label p = 0; p < nPoints; ++p) {
            if (sharedEntry_[sz(p)] >= 0 && flags[sz(sharedEntry_[sz(p)])] > 0) patchPoint[sz(p)] = 1;
        }
    }

    // The master copy of a shared point is the one on the lowest processor.
    if (nShared_ > 0) {
        std::vector<scalar> lowest(sz(nShared_), scalar(-1e30));
        for (label p = 0; p < nPoints; ++p)
            if (sharedEntry_[sz(p)] >= 0) lowest[sz(sharedEntry_[sz(p)])] = -static_cast<scalar>(parallel::myRank());
        parallel::max(lowest.data(), static_cast<int>(lowest.size()));
        sharedMaster_.assign(sz(nPoints), 0);
        for (label p = 0; p < nPoints; ++p) {
            const label e = sharedEntry_[sz(p)];
            if (e >= 0 && -lowest[sz(e)] == static_cast<scalar>(parallel::myRank())) sharedMaster_[sz(p)] = 1;
        }
    }

    // Matched points of translational cyclic patches (OpenFOAM
    // cyclicPolyPatch::coupledPoints: face i of one side against face i of
    // the other, vertex j against vertex (n - j) % n), for the owner side
    // (the patch listed first). Patch points keep their patch values.
    std::vector<char> cyclicPoint(sz(nPoints), 0);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type != "cyclic" || p.coupling.transform == "rotational") continue;
        std::size_t ni = mesh.patches.size();
        for (std::size_t k = 0; k < mesh.patches.size(); ++k)
            if (mesh.patches[k].name == p.coupling.neighbourPatch) ni = k;
        if (ni == mesh.patches.size() || ni < pi) continue;
        const Patch& n = mesh.patches[ni];
        if (n.size != p.size) continue;
        std::vector<std::pair<label, label>> pairs;
        std::vector<char> seen(sz(nPoints), 0);
        for (label i = 0; i < p.size; ++i) {
            const label fa = p.start + i, fb = n.start + i;
            const label na = mesh.faceSize(fa), nb = mesh.faceSize(fb);
            if (na != nb) continue;
            const label* va = mesh.face(fa);
            const label* vb = mesh.face(fb);
            for (label j = 0; j < na; ++j) {
                const label a = va[j], b = vb[(na - j) % na];
                if (a == b) continue;  // a point both halves share (coupledPoints filters it)
                if (seen[sz(a)]) continue;
                seen[sz(a)] = 1;
                pairs.emplace_back(a, b);
                cyclicPoint[sz(a)] = cyclicPoint[sz(b)] = 1;
            }
        }
        cyclicPairs_.push_back(std::move(pairs));
    }

    // processorCyclic patches of translational cyclics: the neighbour lists
    // face i's vertices reversed (vertex j against (n - j) % n). Points that
    // are patch points on either side take nothing across, as in-processor
    // cyclic pairs.
    if (processorPatches && parallel::nRanks() > 1) {
        std::vector<ProcCyclic> pcs;
        std::vector<std::vector<label>> nbrSlot;  // per patch: own slot -> the neighbour's slot
        for (const parallel::ProcessorPatch& pp : *processorPatches) {
            if (pp.tag == 0 || pp.referPatch < 0 || mesh.patches[sz(pp.referPatch)].coupling.transform == "rotational")
                continue;
            ProcCyclic pc;
            pc.neighbProcNo = pp.neighbProcNo;
            pc.tag = pp.tag;
            std::vector<label> slotOf;
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                const label first = static_cast<label>(pc.slotPoints.size());
                for (label j = 0; j < n; ++j) {
                    pc.slotPoints.push_back(v[j]);
                    slotOf.push_back(first + (n - j) % n);
                }
            }
            pcs.push_back(std::move(pc));
            nbrSlot.push_back(std::move(slotOf));
        }
        // The neighbours' patch-point flags.
        std::vector<std::vector<char>> nbrFlag(pcs.size()), myFlag(pcs.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < pcs.size(); ++i) {
                nbrFlag[i].resize(pcs[i].slotPoints.size());
                ex.receive(pcs[i].neighbProcNo, kProcCyclicTag + 4 * pcs[i].tag, nbrFlag[i].data(), nbrFlag[i].size());
            }
            for (std::size_t i = 0; i < pcs.size(); ++i) {
                for (label p : pcs[i].slotPoints) myFlag[i].push_back(patchPoint[sz(p)]);
                ex.send(pcs[i].neighbProcNo, kProcCyclicTag + 4 * pcs[i].tag, myFlag[i].data(), myFlag[i].size());
            }
            ex.waitAll();
        }
        for (std::size_t i = 0; i < pcs.size(); ++i) {
            std::vector<char> seen(sz(nPoints), 0);
            for (std::size_t k = 0; k < pcs[i].slotPoints.size(); ++k) {
                const label p = pcs[i].slotPoints[k];
                cyclicPoint[sz(p)] = 1;
                if (seen[sz(p)]) continue;
                seen[sz(p)] = 1;
                const label slot = nbrSlot[i][k];
                if (!foundationRules_ && (patchPoint[sz(p)] || nbrFlag[i][sz(slot)])) continue;
                pcs[i].add.emplace_back(p, slot);
            }
        }
        procCyclic_ = std::move(pcs);
    }

    // Sources of every point: the boundary faces of patch points, else the
    // cells around the point.
    std::vector<std::vector<label>> src(sz(nPoints));
    for (label f = 0; f < nFaces; ++f) {
        const label* v = mesh.face(f);
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            auto& s = src[sz(v[i])];
            if (patchPoint[sz(v[i])]) {
                if (f >= nInt && patchFace[sz(f - nInt)]) s.push_back(-(f - nInt) - 1);
            } else {
                s.push_back(mesh.owner[sz(f)]);
                if (f < nInt) s.push_back(mesh.neighbour[sz(f)]);
            }
        }
    }
    // cyclicAMI point patches count as coupled from v2012
    // (cyclicAMIPointPatchField::coupled).
    if (io::esiSince(2012)) buildAmi();
    // Inverse-distance weights; those of shared points are normalised by
    // the sum over all processors.
    pointOffsets_.assign(sz(nPoints) + 1, 0);
    std::vector<double> raw, sums(sz(nPoints), 0);
    for (label p = 0; p < nPoints; ++p) {
        auto& s = src[sz(p)];
        std::sort(s.begin(), s.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        if (!patchPoint[sz(p)] && coupledPoint[sz(p)] && !cyclicPoint[sz(p)] && amiPairs_.empty())
            coupledPoints_ = true;
        const Vec3 x = mesh.points[sz(p)];
        for (label k : s) {
            const Vec3 c = k >= 0 ? geo_.cellCentres[sz(k)] : geo_.faceCentres[sz(nInt - k - 1)];
            raw.push_back(1.0 / std::sqrt(static_cast<double>(magSqr(x - c))));
            sums[sz(p)] += raw.back();
            pointSources_.push_back(k);
        }
        pointOffsets_[sz(p) + 1] = static_cast<label>(pointSources_.size());
    }
    // Patch points take no contributions across cyclics (v1912). OpenFOAM
    // 13 sums every point across them (volPointInterpolation syncs the
    // weighted values and the weight sums of all points, the boundary-face
    // ones of patch points included).
    if (!foundationRules_)
        for (auto& pairs : cyclicPairs_) {
            pairs.erase(std::remove_if(pairs.begin(), pairs.end(),
                                       [&](const std::pair<label, label>& q) {
                                           return patchPoint[sz(q.first)] || patchPoint[sz(q.second)];
                                       }),
                        pairs.end());
        }
    syncPoints(sums);
    pointWeights_.resize(raw.size());
    for (label p = 0; p < nPoints; ++p) {
        for (label i = pointOffsets_[sz(p)]; i < pointOffsets_[sz(p) + 1]; ++i) {
            pointWeights_[sz(i)] = static_cast<scalar>(raw[sz(i)] / sums[sz(p)]);
        }
    }

    // From v2012 (volPointInterpolation::makeWeights): with separated coupled
    // patches (any coupled point patch but processor), every boundary
    // point's value is divided by the interpolation of one there (the
    // normalised weights summed, synchronised and added across the
    // separated patches, like the values).
    if (io::esiSince(2012)) {
        bool separated = false;
        for (const Patch& p : mesh.patches)
            separated = separated || (isCoupledPatchType(p.type) && p.type != "processor");
        if (parallel::nRanks() > 1) separated = parallel::any(separated);
        if (separated) {
            std::vector<char> boundaryPoint(sz(nPoints), 0);
            for (label f = nInt; f < nFaces; ++f) {
                const label* v = mesh.face(f);
                for (label i = 0; i < mesh.faceSize(f); ++i) boundaryPoint[sz(v[i])] = 1;
            }
            std::vector<scalar> one(sz(nPoints), 0);
            for (label p = 0; p < nPoints; ++p) {
                if (!boundaryPoint[sz(p)]) continue;
                scalar sum = 0;
                for (label i = pointOffsets_[sz(p)]; i < pointOffsets_[sz(p) + 1]; ++i) sum += pointWeights_[sz(i)];
                one[sz(p)] = sum;
            }
            syncPoints(one, true);
            separatedNorm_.assign(sz(nPoints), 1);
            for (label p = 0; p < nPoints; ++p)
                if (boundaryPoint[sz(p)]) separatedNorm_[sz(p)] = scalar(1) / one[sz(p)];
        }
    }

    makeConstraints();

    // Faces of every cell.
    cellFaceOffsets_.assign(sz(mesh.nCells) + 1, 0);
    for (label f = 0; f < nFaces; ++f) {
        ++cellFaceOffsets_[sz(mesh.owner[sz(f)]) + 1];
        if (f < nInt) ++cellFaceOffsets_[sz(mesh.neighbour[sz(f)]) + 1];
    }
    for (label c = 0; c < mesh.nCells; ++c) cellFaceOffsets_[sz(c) + 1] += cellFaceOffsets_[sz(c)];
    cellFaces_.assign(sz(cellFaceOffsets_.back()), 0);
    std::vector<label> fill(cellFaceOffsets_.begin(), cellFaceOffsets_.end() - 1);
    for (label f = 0; f < nFaces; ++f) {
        cellFaces_[sz(fill[sz(mesh.owner[sz(f)])]++)] = f;
        if (f < nInt) cellFaces_[sz(fill[sz(mesh.neighbour[sz(f)])]++)] = f;
    }
}

template <class T>
void CellPointInterpolation::addCyclic(std::vector<T>& v) const {
    for (const auto& pairs : cyclicPairs_) {
        std::vector<T> a(pairs.size()), b(pairs.size());
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            a[i] = v[static_cast<std::size_t>(pairs[i].first)];
            b[i] = v[static_cast<std::size_t>(pairs[i].second)];
        }
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            v[static_cast<std::size_t>(pairs[i].first)] = a[i] + b[i];
            v[static_cast<std::size_t>(pairs[i].second)] = b[i] + a[i];
        }
    }
}

void CellPointInterpolation::buildAmi() {
    const PolyMesh& mesh = mesh_;
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const bool par = parallel::nRanks() > 1;
    bool any = false;
    for (const Patch& p : mesh.patches) any = any || p.type == "cyclicAMI";
    if (par) any = parallel::any(any);
    if (!any) return;
    const auto patchIndex = [&](const std::string& name) {
        for (std::size_t k = 0; k < mesh.patches.size(); ++k)
            if (mesh.patches[k].name == name) return static_cast<label>(k);
        return label(-1);
    };
    // One side's patch interpolation (PrimitivePatchInterpolation, over
    // this process's faces of the patch) and its AMI donors on the other
    // side: the ghosts of its faces start at g0 in `cp`, whose donor faces
    // of the other side are [n0, n0 + nn) (as this process's faces of it,
    // or the gathered faces of every process).
    const auto side = [&](label pi, const Couplings& cp, label g0, label n0, label nn) {
        const Patch& p = mesh.patches[sz(pi)];
        AmiSide s;
        s.gathered = par;
        std::vector<label> local(sz(mesh.nPoints()), -1);
        s.facePoints.resize(sz(p.size));
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            const label* v = mesh.face(f);
            for (label j = 0; j < mesh.faceSize(f); ++j) {
                label& l = local[sz(v[j])];
                if (l < 0) {
                    l = static_cast<label>(s.points.size());
                    s.points.push_back(v[j]);
                }
                s.facePoints[sz(i)].push_back(l);
            }
        }
        std::vector<std::vector<label>> pf(s.points.size());
        for (label i = 0; i < p.size; ++i)
            for (label l : s.facePoints[sz(i)]) pf[sz(l)].push_back(i);
        s.pointFaceOffsets.assign(s.points.size() + 1, 0);
        for (std::size_t l = 0; l < s.points.size(); ++l) {
            double sum = 0;
            std::vector<double> w;
            for (label i : pf[l]) {
                const Vec3 d = geo_.faceCentres[sz(p.start + i)] - mesh.points[sz(s.points[l])];
                w.push_back(1.0 / std::sqrt(static_cast<double>(magSqr(d))));
                sum += w.back();
            }
            for (std::size_t k = 0; k < pf[l].size(); ++k) {
                s.pointFaces.push_back(pf[l][k]);
                s.pointFaceWeights.push_back(static_cast<scalar>(w[k] / sum));
            }
            s.pointFaceOffsets[l + 1] = static_cast<label>(s.pointFaces.size());
        }
        for (label i = 0; i < p.size; ++i) {
            const label g = g0 + i;
            for (label k = cp.donorOffsets[sz(g)]; k < cp.donorOffsets[sz(g) + 1]; ++k) {
                const label df = cp.donorFaces.empty() ? -1 : cp.donorFaces[sz(k)];
                s.donorFaces.push_back(df >= n0 && df < n0 + nn ? df - n0 : -1);
                s.donorWeights.push_back(cp.donorWeights[sz(k)]);
            }
            s.donorOffsets.push_back(static_cast<label>(s.donorFaces.size()));
        }
        return s;
    };
    const auto transformedGhosts = [&](const Couplings& cp, label g0, label n) {
        bool t = false;
        for (label i = 0; i < n; ++i) t = t || cp.ghostTransform[sz(g0 + i)] >= 0;
        return t;
    };
    if (!par) {
        const Couplings cp = buildCouplings(mesh, geo_);
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            const Patch& p = mesh.patches[pi];
            if (p.type != "cyclicAMI") continue;
            const label ni = patchIndex(p.coupling.neighbourPatch);
            if (ni < 0 || sz(ni) <= pi) continue;  // the owner side is the lower patch
            const Patch& n = mesh.patches[sz(ni)];
            const label g0 = cp.patchGhostStart[pi], h0 = cp.patchGhostStart[sz(ni)];
            if (g0 < 0 || h0 < 0) continue;
            if (transformedGhosts(cp, g0, p.size)) {
                coupledPoints_ = true;  // not added (rotational AMI)
                continue;
            }
            amiPairs_.emplace_back(side(static_cast<label>(pi), cp, g0, n.start, n.size),
                                   side(ni, cp, h0, p.start, p.size));
        }
        return;
    }
    // Decomposed: the weights of the pair gathered from every process (as
    // the solver's split pairs); the other side's face values are gathered
    // too (OpenFOAM's distributed AMI interpolation), the patch
    // interpolations are this process's faces'. Every process holds every
    // patch, in the same order.
    const int me = parallel::myRank();
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type != "cyclicAMI") continue;
        const label ni = patchIndex(p.coupling.neighbourPatch);
        if (ni < 0 || sz(ni) <= pi) continue;
        const parallel::GatheredAmiPair gp = parallel::gatherAmiPair(mesh, geo_, static_cast<label>(pi), ni);
        const Couplings cp = buildCouplings(gp.mesh, gp.geometry);
        const label nA = gp.nA, nB = gp.mesh.nCells - gp.nA;
        const label g0 = cp.patchGhostStart[0], h0 = cp.patchGhostStart[1];
        if (g0 < 0 || h0 < 0) continue;
        if (transformedGhosts(cp, g0, nA)) {
            coupledPoints_ = true;
            continue;
        }
        amiPairs_.emplace_back(side(static_cast<label>(pi), cp, g0 + gp.globalA[sz(me)], nA, nB),
                               side(ni, cp, h0 + gp.globalB[sz(me)] - nA, 0, nA));
    }
}

template <class T>
void CellPointInterpolation::addAmi(std::vector<T>& v) const {
    // fromSide's point values -> its faces -> toSide's faces -> toSide's points.
    const auto transfer = [&](const AmiSide& to, const AmiSide& from, const std::vector<T>& toPts,
                              const std::vector<T>& fromPts) {
        const auto faceValues = [](const AmiSide& s, const std::vector<T>& pts) {
            std::vector<T> fv(s.facePoints.size(), T{});
            for (std::size_t i = 0; i < s.facePoints.size(); ++i) {
                T sum{};
                for (label l : s.facePoints[i]) sum = sum + pts[static_cast<std::size_t>(l)];
                fv[i] = sum / static_cast<scalar>(s.facePoints[i].size());
            }
            return fv;
        };
        std::vector<T> fromF = faceValues(from, fromPts);
        if (to.gathered) fromF = parallel::allGathervOf(fromF);
        std::vector<T> ownF;
        std::vector<T> toF(to.facePoints.size(), T{});
        for (std::size_t i = 0; i < to.facePoints.size(); ++i) {
            T sum{};
            for (label k = to.donorOffsets[i]; k < to.donorOffsets[i + 1]; ++k) {
                const label df = to.donorFaces[static_cast<std::size_t>(k)];
                if (df < 0) {  // under lowWeightCorrection: the face's own value
                    if (ownF.empty()) ownF = faceValues(to, toPts);
                    sum = ownF[i];
                    break;
                }
                sum = sum + to.donorWeights[static_cast<std::size_t>(k)] * fromF[static_cast<std::size_t>(df)];
            }
            toF[i] = sum;
        }
        std::vector<T> add(to.points.size(), T{});
        for (std::size_t l = 0; l < to.points.size(); ++l) {
            T sum{};
            for (label k = to.pointFaceOffsets[l]; k < to.pointFaceOffsets[l + 1]; ++k)
                sum = sum + to.pointFaceWeights[static_cast<std::size_t>(k)] *
                                toF[static_cast<std::size_t>(to.pointFaces[static_cast<std::size_t>(k)])];
            add[l] = sum;
        }
        return add;
    };
    for (const auto& [a, b] : amiPairs_) {
        std::vector<T> pa(a.points.size()), pb(b.points.size());
        for (std::size_t l = 0; l < a.points.size(); ++l) pa[l] = v[static_cast<std::size_t>(a.points[l])];
        for (std::size_t l = 0; l < b.points.size(); ++l) pb[l] = v[static_cast<std::size_t>(b.points[l])];
        const std::vector<T> toA = transfer(a, b, pa, pb);
        const std::vector<T> toB = transfer(b, a, pb, pa);
        for (std::size_t l = 0; l < a.points.size(); ++l)
            v[static_cast<std::size_t>(a.points[l])] = v[static_cast<std::size_t>(a.points[l])] + toA[l];
        for (std::size_t l = 0; l < b.points.size(); ++l)
            v[static_cast<std::size_t>(b.points[l])] = v[static_cast<std::size_t>(b.points[l])] + toB[l];
    }
}

// OpenFOAM v1912 volPointInterpolation applies the point constraints
// after the averaging (pointConstraints::constrain): first the constraint
// point patch fields evaluate, patch by patch (symmetry: the mean of the
// value and its reflection in the point normal, the normalised sum of the
// unit normals of the patch faces around the point; symmetryPlane: the
// same with the patch normal, the mean of the face unit normals; wedge:
// the projection onto the plane of the normal of the patch's first point),
// then the points on the edges of the non-empty, uncoupled patches get the
// combined constraint of the constraint patches there (plane, line or
// fixed). Scalars are unchanged.
void CellPointInterpolation::makeConstraints() {
    const PolyMesh& mesh = mesh_;
    const label nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const auto unit = [&](label f) {
        const Vec3 a = geo_.faceAreas[sz(f)];
        const scalar m = std::sqrt(magSqr(a));
        return m > 0 ? a / m : Vec3{0, 0, 0};
    };
    const auto normalise = [](Vec3 v) {
        const scalar m = std::sqrt(magSqr(v));
        return m < scalar(1e-150) ? Vec3{0, 0, 0} : v / m;
    };
    // Per patch: local points (first appearance), point normals, faces of
    // each point, boundary points (on edges with one face of the patch).
    struct PatchPoints {
        std::vector<label> points;
        std::vector<Vec3> normals;
        std::vector<char> onEdge;
    };
    const auto patchPoints = [&](const Patch& p) {
        PatchPoints r;
        std::vector<label> local(sz(mesh.nPoints()), -1);
        std::vector<Vec3> sum;
        std::map<std::pair<label, label>, int> edges;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            const Vec3 u = unit(f);
            for (label i = 0; i < n; ++i) {
                label& l = local[sz(v[i])];
                if (l < 0) {
                    l = static_cast<label>(r.points.size());
                    r.points.push_back(v[i]);
                    sum.push_back(Vec3{0, 0, 0});
                }
                sum[sz(l)] = sum[sz(l)] + u;
                const label a = v[i], b = v[(i + 1) % n];
                ++edges[{std::min(a, b), std::max(a, b)}];
            }
        }
        for (const Vec3& x : sum) r.normals.push_back(normalise(x));
        r.onEdge.assign(r.points.size(), 0);
        for (const auto& [e, count] : edges) {
            if (count != 1) continue;
            r.onEdge[sz(local[sz(e.first)])] = 1;
            r.onEdge[sz(local[sz(e.second)])] = 1;
        }
        return r;
    };
    const auto meanNormal = [&](const Patch& p) {
        Vec3 n{0, 0, 0};
        for (label f = p.start; f < p.start + p.size; ++f) n = n + unit(f);
        return p.size > 0 ? n / static_cast<scalar>(p.size) : n;
    };
    (void)nInt;

    // Corner constraints: rank (0..3) and direction per point.
    std::map<label, std::pair<int, Vec3>> corner;
    const auto apply = [](std::pair<int, Vec3>& pc, const Vec3& cd) {
        if (pc.first == 0) {
            pc = {1, cd};
        } else if (pc.first == 1) {
            const Vec3 pn = cross(cd, pc.second);
            const scalar m = std::sqrt(magSqr(pn));
            if (m > scalar(1e-3)) pc = {2, pn / m};
        } else if (pc.first == 2) {
            if (std::abs(dot(cd, pc.second)) > scalar(1e-3)) pc = {3, Vec3{0, 0, 0}};
        }
    };
    for (const Patch& p : mesh.patches) {
        const bool sym = p.type == "symmetry", plane = p.type == "symmetryPlane", wedge = p.type == "wedge";
        if (p.type == "empty" || isCoupledPatchType(p.type)) continue;
        const PatchPoints pp = patchPoints(p);
        const Vec3 pn = (plane || wedge) ? meanNormal(p) : Vec3{0, 0, 0};
        if (sym || plane || wedge) {
            PointOp op;
            op.project = wedge;
            for (std::size_t i = 0; i < pp.points.size(); ++i) {
                op.points.push_back(pp.points[i]);
                op.normals.push_back(sym ? pp.normals[i] : plane ? pn : pp.normals[0]);
            }
            patchOps_.push_back(std::move(op));
        }
        for (std::size_t i = 0; i < pp.points.size(); ++i) {
            if (!pp.onEdge[i]) continue;
            auto& pc = corner[pp.points[i]];  // unconstrained when new
            if (sym) apply(pc, pp.normals[i]);
            if (plane || wedge) apply(pc, pn);
        }
    }
    for (const auto& [pt, pc] : corner) {
        if (pc.first == 0) continue;
        cornerPoints_.push_back(pt);
        cornerRank_.push_back(pc.first);
        cornerDir_.push_back(pc.second);
    }
}

void CellPointInterpolation::constrain(std::vector<Vec3>& v) const {
    for (const PointOp& op : patchOps_) {
        for (std::size_t i = 0; i < op.points.size(); ++i) {
            Vec3& x = v[static_cast<std::size_t>(op.points[i])];
            const Vec3& n = op.normals[i];
            if (op.project) {
                // transform(I - n n, x)
                x = Vec3{(1 - n.x * n.x) * x.x + (-n.x * n.y) * x.y + (-n.x * n.z) * x.z,
                         (-n.y * n.x) * x.x + (1 - n.y * n.y) * x.y + (-n.y * n.z) * x.z,
                         (-n.z * n.x) * x.x + (-n.z * n.y) * x.y + (1 - n.z * n.z) * x.z};
            } else {
                // (x + transform(I - 2 n n, x))/2
                const Vec3 r{(1 - 2 * n.x * n.x) * x.x + (-2 * n.x * n.y) * x.y + (-2 * n.x * n.z) * x.z,
                             (-2 * n.y * n.x) * x.x + (1 - 2 * n.y * n.y) * x.y + (-2 * n.y * n.z) * x.z,
                             (-2 * n.z * n.x) * x.x + (-2 * n.z * n.y) * x.y + (1 - 2 * n.z * n.z) * x.z};
                x = (x + r) / scalar(2);
            }
        }
    }
    for (std::size_t i = 0; i < cornerPoints_.size(); ++i) {
        Vec3& x = v[static_cast<std::size_t>(cornerPoints_[i])];
        const Vec3& d = cornerDir_[i];
        if (cornerRank_[i] == 1) {
            x = Vec3{(1 - d.x * d.x) * x.x + (-d.x * d.y) * x.y + (-d.x * d.z) * x.z,
                     (-d.y * d.x) * x.x + (1 - d.y * d.y) * x.y + (-d.y * d.z) * x.z,
                     (-d.z * d.x) * x.x + (-d.z * d.y) * x.y + (1 - d.z * d.z) * x.z};
        } else if (cornerRank_[i] == 2) {
            x = Vec3{(d.x * d.x) * x.x + (d.x * d.y) * x.y + (d.x * d.z) * x.z,
                     (d.y * d.x) * x.x + (d.y * d.y) * x.y + (d.y * d.z) * x.z,
                     (d.z * d.x) * x.x + (d.z * d.y) * x.y + (d.z * d.z) * x.z};
        } else {
            x = Vec3{0, 0, 0};
        }
    }
}

namespace {
// OpenFOAM's transform(tensor, symmTensor) (rot & st & rot.T()), with its
// order of operations; tt symmetric (I - n n, I - 2 n n or d d).
SymmTensor transformSymm(const Tensor& tt, const SymmTensor& st) {
    const scalar ax = tt.xx * st.xx + tt.xy * st.xy + tt.xz * st.xz;
    const scalar bx = tt.xx * st.xy + tt.xy * st.yy + tt.xz * st.yz;
    const scalar cx = tt.xx * st.xz + tt.xy * st.yz + tt.xz * st.zz;
    const scalar ay = tt.yx * st.xx + tt.yy * st.xy + tt.yz * st.xz;
    const scalar by = tt.yx * st.xy + tt.yy * st.yy + tt.yz * st.yz;
    const scalar cy = tt.yx * st.xz + tt.yy * st.yz + tt.yz * st.zz;
    const scalar az = tt.zx * st.xx + tt.zy * st.xy + tt.zz * st.xz;
    const scalar bz = tt.zx * st.xy + tt.zy * st.yy + tt.zz * st.yz;
    const scalar cz = tt.zx * st.xz + tt.zy * st.yz + tt.zz * st.zz;
    return SymmTensor(ax * tt.xx + bx * tt.xy + cx * tt.xz, ax * tt.yx + bx * tt.yy + cx * tt.yz,
                      ax * tt.zx + bx * tt.zy + cx * tt.zz, ay * tt.yx + by * tt.yy + cy * tt.yz,
                      ay * tt.zx + by * tt.zy + cy * tt.zz, az * tt.zx + bz * tt.zy + cz * tt.zz);
}
// I - c n n
Tensor minusSqr(const Vec3& n, scalar c) {
    return Tensor{1 - c * (n.x * n.x), -c * (n.x * n.y), -c * (n.x * n.z), -c * (n.y * n.x),   1 - c * (n.y * n.y),
                  -c * (n.y * n.z),    -c * (n.z * n.x), -c * (n.z * n.y), 1 - c * (n.z * n.z)};
}
}  // namespace

// The same constraints for symmetric tensors (pointConstraints::
// constrainCorners and the constraint point patch fields transform them).
void CellPointInterpolation::constrain(std::vector<SymmTensor>& v) const {
    for (const PointOp& op : patchOps_) {
        for (std::size_t i = 0; i < op.points.size(); ++i) {
            SymmTensor& x = v[static_cast<std::size_t>(op.points[i])];
            const Vec3& n = op.normals[i];
            if (op.project) {
                x = transformSymm(minusSqr(n, 1), x);
            } else {
                x = (x + transformSymm(minusSqr(n, 2), x)) / scalar(2);
            }
        }
    }
    for (std::size_t i = 0; i < cornerPoints_.size(); ++i) {
        SymmTensor& x = v[static_cast<std::size_t>(cornerPoints_[i])];
        const Vec3& d = cornerDir_[i];
        if (cornerRank_[i] == 1) {
            x = transformSymm(minusSqr(d, 1), x);
        } else if (cornerRank_[i] == 2) {
            const Tensor dd{d.x * d.x, d.x * d.y, d.x * d.z, d.y * d.x, d.y * d.y,
                            d.y * d.z, d.z * d.x, d.z * d.y, d.z * d.z};
            x = transformSymm(dd, x);
        } else {
            x = SymmTensor{};
        }
    }
}

void CellPointInterpolation::meshMoved(const MeshGeometry& g) {
    if (!amiPairs_.empty()) throw std::logic_error("CellPointInterpolation::meshMoved: AMI sides need a rebuild");
    geo_ = g;
    const label nPoints = mesh_.nPoints(), nInt = mesh_.nInternalFaces();
    // build()'s inverse-distance weights over the same sources, per point
    // in source order.
    std::vector<double> raw(pointSources_.size()), sums(static_cast<std::size_t>(nPoints), 0);
    hostParallelFor(nPoints, [&](label p) {
        const Vec3 x = mesh_.points[static_cast<std::size_t>(p)];
        double s = 0;
        for (label i = pointOffsets_[static_cast<std::size_t>(p)]; i < pointOffsets_[static_cast<std::size_t>(p) + 1];
             ++i) {
            const label k = pointSources_[static_cast<std::size_t>(i)];
            const Vec3 c = k >= 0 ? geo_.cellCentres[static_cast<std::size_t>(k)]
                                  : geo_.faceCentres[static_cast<std::size_t>(nInt - k - 1)];
            raw[static_cast<std::size_t>(i)] = 1.0 / std::sqrt(static_cast<double>(magSqr(x - c)));
            s += raw[static_cast<std::size_t>(i)];
        }
        sums[static_cast<std::size_t>(p)] = s;
    });
    syncPoints(sums);
    hostParallelFor(nPoints, [&](label p) {
        for (label i = pointOffsets_[static_cast<std::size_t>(p)]; i < pointOffsets_[static_cast<std::size_t>(p) + 1];
             ++i)
            pointWeights_[static_cast<std::size_t>(i)] =
                static_cast<scalar>(raw[static_cast<std::size_t>(i)] / sums[static_cast<std::size_t>(p)]);
    });
    patchOps_.clear();
    cornerPoints_.clear();
    cornerRank_.clear();
    cornerDir_.clear();
    pointOpOffsets_.clear();
    pointOps_.clear();
    pointCorner_.clear();
    makeConstraints();
}

void CellPointInterpolation::constrainPoints(std::vector<Vec3>& v, const std::vector<label>& points) const {
    const std::size_t nPoints = static_cast<std::size_t>(mesh_.nPoints());
    if (pointOpOffsets_.size() != nPoints + 1) {
        std::vector<label> count(nPoints + 1, 0);
        for (const PointOp& op : patchOps_)
            for (label p : op.points) ++count[static_cast<std::size_t>(p) + 1];
        for (std::size_t p = 0; p < nPoints; ++p) count[p + 1] += count[p];
        pointOpOffsets_ = count;
        pointOps_.assign(static_cast<std::size_t>(count[nPoints]), {0, 0});
        std::vector<label> fill(count.begin(), count.end() - 1);
        for (std::size_t o = 0; o < patchOps_.size(); ++o)
            for (std::size_t i = 0; i < patchOps_[o].points.size(); ++i)
                pointOps_[static_cast<std::size_t>(fill[static_cast<std::size_t>(patchOps_[o].points[i])]++)] = {
                    static_cast<label>(o), static_cast<label>(i)};
        pointCorner_.assign(nPoints, -1);
        for (std::size_t i = 0; i < cornerPoints_.size(); ++i)
            pointCorner_[static_cast<std::size_t>(cornerPoints_[i])] = static_cast<label>(i);
    }
    for (label pt : points) {
        Vec3& x = v[static_cast<std::size_t>(pt)];
        for (label k = pointOpOffsets_[static_cast<std::size_t>(pt)];
             k < pointOpOffsets_[static_cast<std::size_t>(pt) + 1]; ++k) {
            const PointOp& op = patchOps_[static_cast<std::size_t>(pointOps_[static_cast<std::size_t>(k)].first)];
            const Vec3& n = op.normals[static_cast<std::size_t>(pointOps_[static_cast<std::size_t>(k)].second)];
            if (op.project) {
                x = Vec3{(1 - n.x * n.x) * x.x + (-n.x * n.y) * x.y + (-n.x * n.z) * x.z,
                         (-n.y * n.x) * x.x + (1 - n.y * n.y) * x.y + (-n.y * n.z) * x.z,
                         (-n.z * n.x) * x.x + (-n.z * n.y) * x.y + (1 - n.z * n.z) * x.z};
            } else {
                const Vec3 r{(1 - 2 * n.x * n.x) * x.x + (-2 * n.x * n.y) * x.y + (-2 * n.x * n.z) * x.z,
                             (-2 * n.y * n.x) * x.x + (1 - 2 * n.y * n.y) * x.y + (-2 * n.y * n.z) * x.z,
                             (-2 * n.z * n.x) * x.x + (-2 * n.z * n.y) * x.y + (1 - 2 * n.z * n.z) * x.z};
                x = (x + r) / scalar(2);
            }
        }
        const label ci = pointCorner_[static_cast<std::size_t>(pt)];
        if (ci < 0) continue;
        const Vec3& d = cornerDir_[static_cast<std::size_t>(ci)];
        const int rank = cornerRank_[static_cast<std::size_t>(ci)];
        if (rank == 1) {
            x = Vec3{(1 - d.x * d.x) * x.x + (-d.x * d.y) * x.y + (-d.x * d.z) * x.z,
                     (-d.y * d.x) * x.x + (1 - d.y * d.y) * x.y + (-d.y * d.z) * x.z,
                     (-d.z * d.x) * x.x + (-d.z * d.y) * x.y + (1 - d.z * d.z) * x.z};
        } else if (rank == 2) {
            x = Vec3{(d.x * d.x) * x.x + (d.x * d.y) * x.y + (d.x * d.z) * x.z,
                     (d.y * d.x) * x.x + (d.y * d.y) * x.y + (d.y * d.z) * x.z,
                     (d.z * d.x) * x.x + (d.z * d.y) * x.y + (d.z * d.z) * x.z};
        } else {
            x = Vec3{0, 0, 0};
        }
    }
}

bool CellPointInterpolation::foundationNonConformal(const FvMesh& fvm) {
    const PolyMesh& mesh = mesh_;
    const Couplings& cp = fvm.couplings();
    if (cp.ghostOwnGeometry.empty()) return true;
    if (parallel::nRanks() > 1) return false;
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const label nPoints = mesh.nPoints(), nInt = mesh.nInternalFaces();
    const MeshGeometry& fg = fvm.hostGeometry();

    // Per poly boundary face: its stitched parts (ghosts), and its patch.
    std::vector<std::vector<label>> parts(sz(mesh.nFaces() - nInt));
    for (label g = 0; g < cp.nGhosts; ++g) {
        if (sz(g) >= cp.ghostOwnGeometry.size() || !cp.ghostOwnGeometry[sz(g)] ||
            (!cp.ghostPlaceholder.empty() && cp.ghostPlaceholder[sz(g)]))
            continue;
        parts[sz(cp.ghostFace[sz(g)] - nInt)].push_back(g);
    }
    std::vector<label> facePatch(sz(mesh.nFaces() - nInt), -1);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        for (label f = p.start; f < p.start + p.size; ++f) facePatch[sz(f - nInt)] = static_cast<label>(pi);
    }
    // The points of faces with stitched parts, and the boundary faces and
    // cells around every point.
    std::vector<char> touched(sz(nPoints), 0);
    std::vector<std::vector<label>> pFaces(sz(nPoints)), pCells(sz(nPoints));
    bool any = false;
    for (label f = 0; f < mesh.nFaces(); ++f) {
        const label* v = mesh.face(f);
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            const label p = v[i];
            pCells[sz(p)].push_back(mesh.owner[sz(f)]);
            if (f < nInt) {
                pCells[sz(p)].push_back(mesh.neighbour[sz(f)]);
                continue;
            }
            pFaces[sz(p)].push_back(f);
            if (!parts[sz(f - nInt)].empty()) touched[sz(p)] = 1, any = true;
        }
    }
    if (!any) return true;
    for (std::size_t g = 0; g < parts.size(); ++g)
        for (label k : parts[g])
            if (cp.ghostTransform[sz(k)] >= 0) return false;  // rotational couples: not done

    const auto mag = [](const Vec3& a) { return std::sqrt(static_cast<double>(magSqr(a))); };
    // The poly face's own area (OpenFOAM's polyMesh magFaceAreas; the
    // stitched geometry replaces it in geo_): triangles about the average
    // of its points.
    const auto polyFaceArea = [&](label f) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        Vec3 c{0, 0, 0};
        for (label i = 0; i < n; ++i) c = c + mesh.points[sz(v[i])];
        c = c / static_cast<scalar>(n);
        Vec3 a{0, 0, 0};
        for (label i = 0; i < n; ++i) {
            const Vec3 e0 = mesh.points[sz(v[i])] - c, e1 = mesh.points[sz(v[(i + 1) % n])] - c;
            a = a + Vec3{e0.y * e1.z - e0.z * e1.y, e0.z * e1.x - e0.x * e1.z, e0.x * e1.y - e0.y * e1.x};
        }
        return 0.5 * mag(a);
    };
    const double rootSmall = 1.4901161193847656e-08;  // sqrt(DBL_EPSILON)
    std::vector<label> offsets{0}, sources;
    std::vector<scalar> weights;
    for (label p = 0; p < nPoints; ++p) {
        if (!touched[sz(p)]) {
            for (label i = pointOffsets_[sz(p)]; i < pointOffsets_[sz(p) + 1]; ++i) {
                sources.push_back(pointSources_[sz(i)]);
                weights.push_back(pointWeights_[sz(i)]);
            }
            offsets.push_back(static_cast<label>(sources.size()));
            continue;
        }
        const Vec3 x = mesh.points[sz(p)];
        // Boundary factor: the largest uncoupled share of the point's
        // non-coupled poly faces (empty faces have no fv face: 0).
        auto uncoupledShare = [&](label f) -> double {
            const label pi = facePatch[sz(f - nInt)];
            const Patch& pp = mesh.patches[sz(pi)];
            if (pp.type == "empty") return 0;
            const double polyArea = polyFaceArea(f);
            const label fvFace = fvm.patches()[sz(pi)].start + (f - pp.start);
            return mag(fg.faceAreas[sz(fvFace)]) / polyArea;
        };
        double fp = 0;
        for (label f : pFaces[sz(p)]) {
            const Patch& pp = mesh.patches[sz(facePatch[sz(f - nInt)])];
            if (isCoupledPatchType(pp.type)) continue;
            fp = std::max(fp, uncoupledShare(f));
        }
        std::vector<std::pair<label, double>> raw;
        double sum = 0;
        if (fp <= 1 - rootSmall) {
            auto& cs = pCells[sz(p)];
            std::sort(cs.begin(), cs.end());
            cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
            for (label c : cs) raw.emplace_back(c, (1 - fp) / mag(x - geo_.cellCentres[sz(c)]));
        }
        for (label f : pFaces[sz(p)]) {
            const label pi = facePatch[sz(f - nInt)];
            const Patch& pp = mesh.patches[sz(pi)];
            if (isCoupledPatchType(pp.type) || pp.type == "empty") continue;
            const double polyArea = polyFaceArea(f);
            for (label g : parts[sz(f - nInt)]) {
                const Vec3 C = fg.cellCentres[sz(mesh.owner[sz(f)])] + cp.delta[sz(g)];
                const double a = mag(cp.ghostSf[sz(g)]) / polyArea;
                raw.emplace_back(cp.donorCells[sz(cp.donorOffsets[sz(g)])], (1 - fp) * a / mag(x - C));
            }
            const label fvFace = fvm.patches()[sz(pi)].start + (f - pp.start);
            const double a = mag(fg.faceAreas[sz(fvFace)]) / polyArea;
            raw.emplace_back(-(f - nInt) - 1, fp * a / mag(x - fg.faceCentres[sz(fvFace)]));
        }
        for (const auto& r : raw) sum += r.second;
        for (const auto& [k, w] : raw) {
            if (w == 0) continue;
            sources.push_back(k);
            weights.push_back(static_cast<scalar>(w / sum));
        }
        offsets.push_back(static_cast<label>(sources.size()));
    }
    pointOffsets_ = std::move(offsets);
    pointSources_ = std::move(sources);
    pointWeights_ = std::move(weights);
    return true;
}

template <class T>
std::vector<T> CellPointInterpolation::pointValues(const std::vector<T>& cellValues,
                                                   const std::vector<T>& boundaryValues) const {
    const label nPoints = mesh_.nPoints();
    std::vector<T> out(static_cast<std::size_t>(nPoints), T{});
    for (label p = 0; p < nPoints; ++p) {
        T v{};
        for (label i = pointOffsets_[static_cast<std::size_t>(p)]; i < pointOffsets_[static_cast<std::size_t>(p) + 1];
             ++i) {
            const label k = pointSources_[static_cast<std::size_t>(i)];
            const T& s =
                k >= 0 ? cellValues[static_cast<std::size_t>(k)] : boundaryValues[static_cast<std::size_t>(-k - 1)];
            v = v + pointWeights_[static_cast<std::size_t>(i)] * s;
        }
        out[static_cast<std::size_t>(p)] = v;
    }
    syncPoints(out);
    if (!separatedNorm_.empty())
        for (label p = 0; p < nPoints; ++p)
            out[static_cast<std::size_t>(p)] =
                out[static_cast<std::size_t>(p)] * separatedNorm_[static_cast<std::size_t>(p)];
    if constexpr (std::is_same_v<T, Vec3> || std::is_same_v<T, SymmTensor>) constrain(out);
    return out;
}

template <class T>
std::vector<T> CellPointInterpolation::pointValues(const fv::VolField<T>& f) const {
    return pointValues(f.internalToHost(), f.boundaryToHost());
}

template <class T>
void CellPointInterpolation::synchronise(std::vector<T>& v) const {
    syncPoints(v);
}
template void CellPointInterpolation::synchronise(std::vector<scalar>&) const;
template void CellPointInterpolation::synchronise(std::vector<Vec3>&) const;

std::vector<label> CellPointInterpolation::synchronisedPoints() const {
    std::vector<label> out;
    for (std::size_t p = 0; p < sharedEntry_.size(); ++p)
        if (sharedEntry_[p] >= 0) out.push_back(static_cast<label>(p));
    for (const auto& pairs : cyclicPairs_)
        for (const auto& [a, b] : pairs) {
            out.push_back(a);
            out.push_back(b);
        }
    for (const ProcCyclic& pc : procCyclic_) {
        out.insert(out.end(), pc.slotPoints.begin(), pc.slotPoints.end());
        for (const auto& [p, slot] : pc.add) out.push_back(p);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

template std::vector<scalar> CellPointInterpolation::pointValues(const std::vector<scalar>&,
                                                                 const std::vector<scalar>&) const;
template std::vector<Vec3> CellPointInterpolation::pointValues(const std::vector<Vec3>&,
                                                               const std::vector<Vec3>&) const;
template std::vector<SymmTensor> CellPointInterpolation::pointValues(const std::vector<SymmTensor>&,
                                                                     const std::vector<SymmTensor>&) const;
template std::vector<scalar> CellPointInterpolation::pointValues(const fv::VolField<scalar>&) const;
template std::vector<Vec3> CellPointInterpolation::pointValues(const fv::VolField<Vec3>&) const;

CellPointInterpolation::Weights CellPointInterpolation::weights(const Vec3& x, label cell) const {
    // Tetrahedra (cell centre, face fan triangle from the face's first
    // vertex). The first one holding x is used; if none does (x slightly
    // outside the cell) the one with the largest smallest weight.
    Weights best;
    best.cell = cell;
    double bestMin = -1e300;
    const Vec3 c = geo_.cellCentres[static_cast<std::size_t>(cell)];
    for (label i = cellFaceOffsets_[static_cast<std::size_t>(cell)];
         i < cellFaceOffsets_[static_cast<std::size_t>(cell) + 1]; ++i) {
        const label f = cellFaces_[static_cast<std::size_t>(i)];
        const label n = mesh_.faceSize(f);
        const label* v = mesh_.face(f);
        for (label k = 1; k + 1 < n; ++k) {
            const label ids[3] = {v[0], v[k], v[k + 1]};
            const Vec3 a = mesh_.points[static_cast<std::size_t>(ids[0])] - c;
            const Vec3 b = mesh_.points[static_cast<std::size_t>(ids[1])] - c;
            const Vec3 d = mesh_.points[static_cast<std::size_t>(ids[2])] - c;
            const Vec3 r = x - c;
            const double det = static_cast<double>(dot(a, cross(b, d)));
            if (std::abs(det) < 1e-300) continue;
            const double l1 = static_cast<double>(dot(r, cross(b, d))) / det;
            const double l2 = static_cast<double>(dot(a, cross(r, d))) / det;
            const double l3 = static_cast<double>(dot(a, cross(b, r))) / det;
            const double l0 = 1 - l1 - l2 - l3;
            const double mn = std::min(std::min(l0, l1), std::min(l2, l3));
            if (mn > bestMin) {
                bestMin = mn;
                best.p[0] = ids[0];
                best.p[1] = ids[1];
                best.p[2] = ids[2];
                best.w[0] = static_cast<scalar>(l0);
                best.w[1] = static_cast<scalar>(l1);
                best.w[2] = static_cast<scalar>(l2);
                best.w[3] = static_cast<scalar>(l3);
            }
            if (mn >= -1e-10) return best;
        }
    }
    return best;
}

CellPointInterpolation::Weights CellPointInterpolation::weightsV2412(const Vec3& x, label cell,
                                                                     const std::vector<label>& base) const {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    constexpr double tol = 1e-15;  // cellPointWeight::tol (small)
    struct Tet {
        label t[3];
    };
    std::vector<Tet> tets;
    const label k0 = cellFaceOffsets_[sz(cell)], k1 = cellFaceOffsets_[sz(cell) + 1];
    for (int pass = 0; pass < 2; ++pass) {
        for (label k = k0; k < k1; ++k) {
            const label f = cellFaces_[sz(k)];
            const bool own = mesh_.owner[sz(f)] == cell;
            if (own != (pass == 0)) continue;
            const label n = mesh_.faceSize(f);
            const label* v = mesh_.face(f);
            const label b = base[sz(f)] < 0 ? 0 : base[sz(f)];
            for (label t = 1; t < n - 1; ++t) {
                label a = (t + b) % n, o = a == n - 1 ? 0 : a + 1;
                if (!own) std::swap(a, o);
                tets.push_back({{v[b], v[a], v[o]}});
            }
        }
    }
    const Vec3 c = geo_.cellCentres[sz(cell)];
    const double V = static_cast<double>(geo_.cellVolumes[sz(cell)]);
    const auto P = [&](label i) { return mesh_.points[sz(i)]; };
    Weights w;
    w.cell = cell;
    const auto take = [&](const Tet& t, const double bary[4]) {
        for (int i = 0; i < 3; ++i) w.p[i] = t.t[i];
        for (int i = 0; i < 4; ++i) w.w[i] = static_cast<scalar>(bary[i]);
        return w;
    };
    double bary[4];
    for (const Tet& t : tets) {
        const double det = tetBarycentricOF(c, P(t.t[0]), P(t.t[1]), P(t.t[2]), x, bary, true);
        if (std::abs(det / V) > tol && bary[0] + tol > 0 && bary[1] + tol > 0 && bary[2] + tol > 0 &&
            bary[0] + bary[1] + bary[2] < 1 + tol)
            return take(t, bary);
    }
    double best = 1e300;
    std::size_t bi = 0;
    for (std::size_t i = 0; i < tets.size(); ++i) {
        const double d = tetNearestDistanceOF(c, P(tets[i].t[0]), P(tets[i].t[1]), P(tets[i].t[2]), x);
        if (d < best) {
            best = d;
            bi = i;
        }
    }
    tetBarycentricOF(c, P(tets[bi].t[0]), P(tets[bi].t[1]), P(tets[bi].t[2]), x, bary, true);
    return take(tets[bi], bary);
}

}  // namespace vela::functionObjects
