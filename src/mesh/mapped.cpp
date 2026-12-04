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
#include "vela/parallel/comm.hpp"

namespace vela {

bool isMappedPatchType(const std::string& type) { return type == "mappedPatch" || type == "mappedWall"; }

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
        // on a face counts as inside both cells (the nearer centre wins).
        if (dot(x - g.faceCentres[f], n) / m > 1e-12 * std::sqrt(m)) return false;
    }
    return true;
}

}  // namespace

label findContainingCell(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<std::vector<label>>& cellFaces,
                         const Vec3& x) {
    const label n = mesh.nCells;
    std::vector<std::pair<scalar, label>> d(static_cast<std::size_t>(n));
    for (label c = 0; c < n; ++c) d[static_cast<std::size_t>(c)] = {magSqr(g.cellCentres[c] - x), c};
    const std::size_t k = std::min<std::size_t>(64, d.size());
    std::partial_sort(d.begin(), d.begin() + static_cast<std::ptrdiff_t>(k), d.end());
    for (std::size_t i = 0; i < k; ++i) {
        const label c = d[i].second;
        if (insideCell(mesh, g, cellFaces[static_cast<std::size_t>(c)], c, x)) return c;
    }
    return -1;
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
        // Patches sampling another region (multi-region cases) are coupled
        // by the multi-region solver; they have no sample cells here.
        if (!m.sampleRegion.empty() && m.sampleRegion != thisRegion) {
            m.sampleCells.clear();
            continue;
        }
        if (m.sampleMode != "nearestCell") {
            io::refuse("mappedSampleMode",
                       "patch " + p.name + ": sampleMode " + m.sampleMode + " is not supported yet (nearestCell is)");
        }
        const std::vector<Vec3> x = mappedSamplePoints(p, g);
        m.sampleCells.assign(x.size(), -1);
        for (std::size_t i = 0; i < x.size(); ++i) m.sampleCells[i] = findContainingCell(mesh, g, cellFaces, x[i]);
        m.sendProcs.clear();
        m.sendOffsets.clear();
        m.sendCells.clear();
        m.recvProcs.clear();
        m.recvOffsets.clear();
        m.recvFaces.clear();
        if (!distributed) {
            for (label c : m.sampleCells) {
                if (c < 0 && missing.empty()) missing = p.name;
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
        // lowest rank holding the point (-rank), else none.
        constexpr scalar none = -1e9;
        std::vector<scalar> claim(nAll, none);
        std::vector<label> cellOf(nAll, -1);
        for (std::size_t k = 0; k < nAll; ++k) {
            label c = -1;
            if (sampler[k] == me) {
                c = m.sampleCells[static_cast<std::size_t>(faceOf[k])];
            } else {
                const Vec3 q{all[3 * k], all[3 * k + 1], all[3 * k + 2]};
                if (inBox(q)) c = findContainingCell(mesh, g, cellFaces, q);
            }
            cellOf[k] = c;
            if (c >= 0) claim[k] = sampler[k] == me ? scalar(1) : -scalar(me);
        }
        parallel::max(claim.data(), static_cast<int>(nAll));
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
