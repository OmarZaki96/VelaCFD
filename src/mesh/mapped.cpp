// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/mapped.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "vela/io/notices.hpp"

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

void resolveMappedPatches(PolyMesh& mesh, const std::string& region) {
    bool any = false;
    for (const Patch& p : mesh.patches) any = any || isMappedPatchType(p.type);
    if (!any) return;
    const MeshGeometry g = computeGeometry(mesh);
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        if (f < mesh.nInternalFaces()) cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
    }
    const std::string thisRegion = region.empty() ? "region0" : region;
    for (Patch& p : mesh.patches) {
        if (!isMappedPatchType(p.type)) continue;
        PatchMapping& m = p.mapping;
        if (m.sampleMode != "nearestCell") {
            io::refuse("mappedSampleMode",
                       "patch " + p.name + ": sampleMode " + m.sampleMode + " is not supported yet (nearestCell is)");
        }
        if (!m.sampleRegion.empty() && m.sampleRegion != thisRegion) {
            io::refuse("mappedSampleRegion",
                       "patch " + p.name + ": sampling another region (" + m.sampleRegion + ") is not supported");
        }
        const std::vector<Vec3> x = mappedSamplePoints(p, g);
        m.sampleCells.assign(x.size(), -1);
        for (std::size_t i = 0; i < x.size(); ++i) m.sampleCells[i] = findContainingCell(mesh, g, cellFaces, x[i]);
    }
}

}  // namespace vela
