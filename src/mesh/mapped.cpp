// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/mapped.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela {

// ("mapped": OpenFOAM Foundation's name of mappedPatch.)
bool isMappedPatchType(const std::string& type) {
    return type == "mappedPatch" || type == "mappedWall" || type == "mapped" || type == "mappedInternal";
}

std::vector<Vec3> mappedSamplePoints(const Patch& p, const MeshGeometry& g) {
    const PatchMapping& m = p.mapping;
    std::vector<Vec3> x(static_cast<std::size_t>(p.size));
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        Vec3 s = g.faceCentres[f];
        if (m.offsetMode == "uniform") {
            s += m.offset;
        } else if (m.offsetMode == "nonuniform") {
            if (static_cast<label>(m.offsets.size()) != p.size)
                throw std::runtime_error("patch " + p.name + ": offsets has " + std::to_string(m.offsets.size()) +
                                         " entries for " + std::to_string(p.size) + " faces");
            s += m.offsets[static_cast<std::size_t>(i)];
        } else if (m.offsetMode == "normal") {
            s += g.faceAreas[f] * (m.distance / mag(g.faceAreas[f]));
        } else {
            throw std::runtime_error("patch " + p.name + ": unknown offsetMode " + m.offsetMode);
        }
        x[static_cast<std::size_t>(i)] = s;
    }
    return x;
}

namespace {

bool insideCell(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<label>& faces, label c, const Vec3& x) {
    for (label f : faces) {
        const Vec3 n = mesh.owner[f] == c ? g.faceAreas[f] : -g.faceAreas[f];
        const scalar m = mag(n);
        // Signed distance from the face plane, positive outside; a point
        // on a face counts as inside both cells (the lower-numbered one wins).
        if (dot(x - g.faceCentres[f], n) / m > 1e-12 * std::sqrt(m)) return false;
    }
    return true;
}

// Squared distance from x to triangle (a, b, c).
scalar triangleDistanceSqr(const Vec3& x, const Vec3& a, const Vec3& b, const Vec3& c) {
    // Closest point by region (Ericson, Real-Time Collision Detection 5.1.5).
    const Vec3 ab = b - a, ac = c - a, ap = x - a;
    const scalar d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return magSqr(x - a);
    const Vec3 bp = x - b;
    const scalar d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return magSqr(x - b);
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return magSqr(x - (a + ab * (d1 / (d1 - d3))));
    const Vec3 cp = x - c;
    const scalar d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return magSqr(x - c);
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return magSqr(x - (a + ac * (d2 / (d2 - d6))));
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return magSqr(x - (b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))));
    const scalar denom = 1 / (va + vb + vc);
    return magSqr(x - (a + ab * (vb * denom) + ac * (vc * denom)));
}

}  // namespace

scalar faceDistanceSqr(const PolyMesh& mesh, const MeshGeometry& g, label f, const Vec3& x) {
    const label n = mesh.faceSize(f);
    const auto* pts = mesh.face(f);
    const Vec3 c = g.faceCentres[f];
    scalar best = std::numeric_limits<scalar>::max();
    for (label k = 0; k < n; ++k) {
        const Vec3& a = mesh.points[pts[k]];
        const Vec3& b = mesh.points[pts[(k + 1) % n]];
        best = std::min(best, triangleDistanceSqr(x, c, a, b));
    }
    return best;
}

label findContainingCell(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<std::vector<label>>& cellFaces,
                         const Vec3& x, bool /*lowest*/) {
    const label n = mesh.nCells;
    std::vector<std::pair<scalar, label>> d(static_cast<std::size_t>(n));
    for (label c = 0; c < n; ++c) d[static_cast<std::size_t>(c)] = {magSqr(g.cellCentres[c] - x), c};
    const std::size_t k = std::min<std::size_t>(64, d.size());
    std::partial_sort(d.begin(), d.begin() + static_cast<std::ptrdiff_t>(k), d.end());
    // OpenFOAM's cellTree findInside returns the first containing cell of
    // the octree leaf, in ascending cell order: a point on a shared face (an
    // offset of a whole number of cells) goes to the lower-numbered cell.
    label found = -1;
    for (std::size_t i = 0; i < k; ++i) {
        const label c = d[i].second;
        if ((found < 0 || c < found) && insideCell(mesh, g, cellFaces[static_cast<std::size_t>(c)], c, x)) found = c;
    }
    return found;
}

std::string resolveMappedPatches(PolyMesh& mesh, const std::string& region) {
    bool any = false;
    for (const Patch& p : mesh.patches) any = any || isMappedPatchType(p.type);
    if (!any) return {};
    const MeshGeometry g = computeGeometry(mesh);
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        if (f < mesh.nInternalFaces()) cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
    }
    // Bounds of this mesh, to skip other ranks' points quickly.
    Vec3 lo{std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max()};
    Vec3 hi = -lo;
    for (const Vec3& q : mesh.points) {
        lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
        hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
    }
    const scalar tol = 1e-6 * std::max<scalar>(mag(hi - lo), std::numeric_limits<scalar>::min());
    auto inBox = [&](const Vec3& q) {
        return q.x >= lo.x - tol && q.x <= hi.x + tol && q.y >= lo.y - tol && q.y <= hi.y + tol && q.z >= lo.z - tol &&
               q.z <= hi.z + tol;
    };
    const bool distributed = parallel::nRanks() > 1;
    const int me = parallel::myRank();
    const std::string thisRegion = region.empty() ? "region0" : region;
    std::string missing;
    for (Patch& p : mesh.patches) {
        if (!isMappedPatchType(p.type)) continue;
        PatchMapping& m = p.mapping;
        // Patches sampling another world (multi-world runs) are coupled by
        // their boundary conditions.
        if (!m.sampleWorld.empty() && m.sampleWorld != parallel::worldName()) {
            m.sampleCells.clear();
            continue;
        }
        // Patches sampling another region (multi-region cases) are coupled
        // by the multi-region solver; they have no sample cells here.
        // (Likewise patches sampling another world, v2412 multiWorld.)
        if (p.type == "mappedInternal" && !m.sampleRegion.empty() && m.sampleRegion != thisRegion)
            io::refuse("mappedSampleMode", "patch " + p.name + ": a mappedInternal patch sampling another region (" +
                                               m.sampleRegion + ") is not supported yet");
        if ((!m.sampleRegion.empty() && m.sampleRegion != thisRegion) || !m.sampleWorld.empty()) {
            m.sampleCells.clear();
            continue;
        }
        if (m.sampleMode != "nearestCell" && m.sampleMode != "nearestPatchFace" && m.sampleMode != "nearestFace") {
            io::refuse("mappedSampleMode", "patch " + p.name + ": sampleMode " + m.sampleMode +
                                               " is not supported yet (nearestCell, nearestPatchFace and "
                                               "nearestFace are)");
        }
        const bool anyFace = m.sampleMode == "nearestFace";
        m.samplesFaces = m.sampleMode == "nearestPatchFace" || anyFace;
        if (anyFace && !m.samplePatch.empty() && m.samplePatch != "none")
            throw std::runtime_error("patch " + p.name + ": no samplePatch is needed with sampleMode nearestFace");
        const Patch* sp = nullptr;
        if (m.samplesFaces && !anyFace) {
            const std::string& name = m.samplePatch.empty() ? p.name : m.samplePatch;
            for (const Patch& q : mesh.patches)
                if (q.name == name) sp = &q;
            if (!sp) throw std::runtime_error("patch " + p.name + ": samplePatch " + name + " not found");
        }
        // nearestPatchFace: the nearest face of the sample patch on this
        // rank (boundary-face index) and its squared distance.
        auto nearestFace = [&](const Vec3& q, scalar& d2) {
            label best = -1;
            d2 = std::numeric_limits<scalar>::max();
            for (label i = 0; i < sp->size; ++i) {
                const scalar d = faceDistanceSqr(mesh, g, sp->start + i, q);
                if (d < d2) {
                    d2 = d;
                    best = sp->start + i - mesh.nInternalFaces();
                }
            }
            return best;
        };
        // nearestFace (meshSearch::findNearestFace): the face, among those
        // of the cell with the nearest centre, with the nearest centre; its
        // squared distance is to the face centre. A boundary face of a
        // patch with values gives its boundary-face index; an internal face
        // or an empty-patch face samples zero (kZeroSample).
        auto nearestAnyFace = [&](const Vec3& q, scalar& d2) {
            label cb = -1;
            scalar dc = std::numeric_limits<scalar>::max();
            for (label c = 0; c < mesh.nCells; ++c) {
                const scalar d = magSqr(g.cellCentres[c] - q);
                if (d < dc) {
                    dc = d;
                    cb = c;
                }
            }
            if (cb < 0) {
                d2 = std::numeric_limits<scalar>::max();
                return label(-1);
            }
            label best = -1;
            d2 = std::numeric_limits<scalar>::max();
            for (label f : cellFaces[static_cast<std::size_t>(cb)]) {
                const scalar d = magSqr(g.faceCentres[f] - q);
                if (d < d2) {
                    d2 = d;
                    best = f;
                }
            }
            if (best < mesh.nInternalFaces()) return kZeroSample;
            for (const Patch& q2 : mesh.patches) {
                if (best < q2.start || best >= q2.start + q2.size) continue;
                // A processor face is an internal face of the whole mesh.
                if (q2.type == "empty" || q2.type == "processor" || q2.type == "processorCyclic") return kZeroSample;
                if (isCoupledPatchType(q2.type))
                    io::refuse("mappedSampleMode", "patch " + p.name +
                                                       ": sampleMode nearestFace samples a face of the "
                                                       "coupled patch " +
                                                       q2.name + ", which is not supported yet");
            }
            return best - mesh.nInternalFaces();
        };
        auto findFace = [&](const Vec3& q, scalar& d2) { return anyFace ? nearestAnyFace(q, d2) : nearestFace(q, d2); };
        if (m.autoTransform && sp) {
            // OpenFOAM Foundation's computed transform: the translation
            // between the area-weighted centroids (none when they agree to
            // 1e-4 of the patch size).
            const auto centroid = [&](const Patch& q, scalar& area) {
                Vec3 c{};
                area = 0;
                for (label i = 0; i < q.size; ++i) {
                    const scalar a = mag(g.faceAreas[q.start + i]);
                    c += g.faceCentres[q.start + i] * a;
                    area += a;
                }
                // (Over every rank: the patches may sit on different ranks.)
                if (distributed) {
                    scalar v[4] = {c.x, c.y, c.z, area};
                    parallel::sum(v, 4);
                    c = Vec3{v[0], v[1], v[2]};
                    area = v[3];
                }
                return area > 0 ? c / area : c;
            };
            scalar a0 = 0, a1 = 0;
            const Vec3 d = centroid(*sp, a1) - centroid(p, a0);
            m.offset = mag(d) > scalar(1e-4) * std::sqrt(std::max(a0, a1)) ? d : Vec3{};
            m.autoTransform = false;
        }
        const std::vector<Vec3> x = mappedSamplePoints(p, g);
        std::vector<scalar> dist(x.size(), std::numeric_limits<scalar>::max());
        m.sampleCells.assign(x.size(), -1);
        for (std::size_t i = 0; i < x.size(); ++i) {
            m.sampleCells[i] =
                m.samplesFaces ? findFace(x[i], dist[i]) : findContainingCell(mesh, g, cellFaces, x[i], m.lowestCell);
        }
        m.sendProcs.clear();
        m.sendOffsets.clear();
        m.sendCells.clear();
        m.recvProcs.clear();
        m.recvOffsets.clear();
        m.recvFaces.clear();
        if (!distributed) {
            for (label c : m.sampleCells) {
                if (c == -1 && missing.empty()) missing = p.name;
            }
            continue;
        }
        // Every rank's sample points, in rank order.
        std::vector<scalar> mine;
        mine.reserve(3 * x.size());
        for (const Vec3& q : x) {
            mine.push_back(q.x);
            mine.push_back(q.y);
            mine.push_back(q.z);
        }
        std::vector<int> counts;
        const std::vector<scalar> all = parallel::allGatherv(mine, &counts);
        const std::size_t nAll = all.size() / 3;
        std::vector<int> sampler(nAll);  // the rank owning each point's face
        std::vector<label> faceOf(nAll);
        {
            std::size_t k = 0;
            for (std::size_t r = 0; r < counts.size(); ++r) {
                for (int i = 0; i < counts[r] / 3; ++i, ++k) {
                    sampler[k] = static_cast<int>(r);
                    faceOf[k] = i;
                }
            }
        }
        // Claims, reduced by max: the sampling rank itself (+1), else the
        // lowest rank holding the point (-rank), else none. nearestPatchFace:
        // only the ranks whose nearest face is the nearest of all claim.
        constexpr scalar none = -1e9;
        std::vector<scalar> claim(nAll, none);
        std::vector<label> cellOf(nAll, -1);
        std::vector<scalar> d2(nAll, std::numeric_limits<scalar>::max());
        for (std::size_t k = 0; k < nAll; ++k) {
            label c = -1;
            if (sampler[k] == me) {
                c = m.sampleCells[static_cast<std::size_t>(faceOf[k])];
                d2[k] = dist[static_cast<std::size_t>(faceOf[k])];
            } else {
                const Vec3 q{all[3 * k], all[3 * k + 1], all[3 * k + 2]};
                if (m.samplesFaces) {
                    c = findFace(q, d2[k]);
                } else if (inBox(q)) {
                    c = findContainingCell(mesh, g, cellFaces, q, m.lowestCell);
                }
            }
            cellOf[k] = c;
        }
        if (m.samplesFaces) {
            std::vector<scalar> negD(nAll);
            for (std::size_t k = 0; k < nAll; ++k) negD[k] = -d2[k];
            parallel::max(negD.data(), static_cast<int>(nAll));
            for (std::size_t k = 0; k < nAll; ++k)
                if (cellOf[k] != -1 && -d2[k] < negD[k]) cellOf[k] = -1;
        }
        for (std::size_t k = 0; k < nAll; ++k)
            if (cellOf[k] != -1) claim[k] = sampler[k] == me ? scalar(1) : -scalar(me);
        parallel::max(claim.data(), static_cast<int>(nAll));
        if (m.samplesFaces) {
            // The sampling rank keeps its face only if it won.
            for (std::size_t k = 0; k < nAll; ++k)
                if (sampler[k] == me && claim[k] != scalar(1)) m.sampleCells[static_cast<std::size_t>(faceOf[k])] = -1;
        }
        // Send lists (points of other ranks this rank serves) and receive
        // lists (this rank's faces served by others), both in global point
        // order, so each pair of ranks agrees on the order.
        std::vector<std::vector<label>> sendTo(counts.size()), recvFrom(counts.size());
        for (std::size_t k = 0; k < nAll; ++k) {
            if (claim[k] == none) {
                if (missing.empty()) missing = p.name;
                continue;
            }
            if (claim[k] > 0) continue;  // sampled by its own rank
            const int owner = static_cast<int>(-claim[k]);
            if (owner == me && sampler[k] != me) sendTo[static_cast<std::size_t>(sampler[k])].push_back(cellOf[k]);
            if (sampler[k] == me && owner != me) recvFrom[static_cast<std::size_t>(owner)].push_back(faceOf[k]);
        }
        m.sendOffsets.push_back(0);
        m.recvOffsets.push_back(0);
        for (std::size_t r = 0; r < counts.size(); ++r) {
            if (!sendTo[r].empty()) {
                m.sendProcs.push_back(static_cast<int>(r));
                m.sendCells.insert(m.sendCells.end(), sendTo[r].begin(), sendTo[r].end());
                m.sendOffsets.push_back(static_cast<label>(m.sendCells.size()));
            }
            if (!recvFrom[r].empty()) {
                m.recvProcs.push_back(static_cast<int>(r));
                m.recvFaces.insert(m.recvFaces.end(), recvFrom[r].begin(), recvFrom[r].end());
                m.recvOffsets.push_back(static_cast<label>(m.recvFaces.size()));
            }
        }
    }
    return missing;
}

}  // namespace vela
