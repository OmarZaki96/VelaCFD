// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Host-side set-up of the wall functions: near-wall distance (OpenFOAM
// nearWallDist) and the wall-cell addressing used by epsilonWallFunction.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "vela/models/ras.hpp"

namespace vela::models {

namespace {

// Closest point to p on triangle (a, b, c) (Ericson, Real-Time Collision
// Detection 5.1.5; the algorithm of OpenFOAM triangle::nearestPointClassify).
Vec3 closestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const scalar d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + (d1 / (d1 - d3)) * ab;
    const Vec3 cp = p - c;
    const scalar d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + (d2 / (d2 - d6)) * ac;
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
    const scalar denom = 1 / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

// OpenFOAM face::centre.
Vec3 faceCentre(const PolyMesh& mesh, label f) {
    const label n = mesh.faceSize(f);
    const label* fv = mesh.face(f);
    const auto& P = mesh.points;
    if (n == 3) return (P[fv[0]] + P[fv[1]] + P[fv[2]]) / scalar(3);
    Vec3 cp{0, 0, 0};
    for (label i = 0; i < n; ++i) cp += P[fv[i]];
    cp /= static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const Vec3& a = P[fv[i]];
        const Vec3& b = P[fv[(i + 1) % n]];
        const Vec3 c = a + b + cp;
        const scalar area = mag(cross(b - a, cp - a));
        sumA += area;
        sumAc += area * c;
    }
    return sumA > 1e-300 ? sumAc / (3 * sumA) : cp;
}

// Distance from p to face f (OpenFOAM face::nearestPoint: triangles
// (p_i, p_i+1, centre) for polygons).
scalar faceDistance(const PolyMesh& mesh, label f, const Vec3& ctr, const Vec3& p) {
    const label n = mesh.faceSize(f);
    const label* fv = mesh.face(f);
    const auto& P = mesh.points;
    if (n == 3) return mag(p - closestPointOnTriangle(p, P[fv[0]], P[fv[1]], P[fv[2]]));
    scalar best = 1e300;
    for (label i = 0; i < n; ++i) {
        const Vec3 q = closestPointOnTriangle(p, P[fv[i]], P[fv[(i + 1) % n]], ctr);
        best = std::min(best, mag(p - q));
    }
    return best;
}

}  // namespace

scalar WallFunctionCoeffs::yPlusLam() const {
    scalar ypl = 11;
    for (int i = 0; i < 10; ++i) ypl = std::log(std::max(E * ypl, scalar(1))) / kappa;
    return ypl;
}

std::vector<scalar> nearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres) {
    const label nIn = mesh.nInternalFaces();
    std::vector<scalar> y(static_cast<std::size_t>(mesh.nBoundaryFaces()), 0);
    for (const Patch& patch : mesh.patches) {
        if (patch.type != "wall" || patch.size == 0) continue;
        // Faces of the patch around each point (OpenFOAM
        // cellDistFuncs::getPointNeighbours: the face and every patch face
        // sharing a point with it).
        std::vector<std::vector<label>> pointFaces(static_cast<std::size_t>(mesh.nPoints()));
        std::vector<Vec3> ctr(static_cast<std::size_t>(patch.size));
        for (label i = 0; i < patch.size; ++i) {
            const label f = patch.start + i;
            ctr[i] = faceCentre(mesh, f);
            for (label k = 0; k < mesh.faceSize(f); ++k) pointFaces[mesh.face(f)[k]].push_back(i);
        }
        std::vector<label> nbrs;
        for (label i = 0; i < patch.size; ++i) {
            const label f = patch.start + i;
            nbrs.assign(1, i);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                for (label j : pointFaces[mesh.face(f)[k]]) nbrs.push_back(j);
            std::sort(nbrs.begin(), nbrs.end());
            nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
            const Vec3& c = cellCentres[mesh.owner[f]];
            scalar d = 1e300;
            for (label j : nbrs) d = std::min(d, faceDistance(mesh, patch.start + j, ctr[j], c));
            y[f - nIn] = d;
        }
    }
    return y;
}

WallData makeWallData(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                      const std::vector<bool>& wallFunctionPatch) {
    WallData w;
    w.y.assign(nearWallDistance(mesh, cellCentres));
    const label nIn = mesh.nInternalFaces();
    // Wall-function faces of each cell, in patch then face order (the
    // order in which OpenFOAM accumulates the contributions).
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        if (pi >= wallFunctionPatch.size() || !wallFunctionPatch[pi]) continue;
        const Patch& p = mesh.patches[pi];
        for (label i = 0; i < p.size; ++i) cellFaces[mesh.owner[p.start + i]].push_back(p.start + i - nIn);
    }
    std::vector<label> cells, offsets{0}, faces;
    std::vector<scalar> mask(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c = 0; c < mesh.nCells; ++c) {
        if (cellFaces[c].empty()) continue;
        cells.push_back(c);
        faces.insert(faces.end(), cellFaces[c].begin(), cellFaces[c].end());
        offsets.push_back(static_cast<label>(faces.size()));
        mask[c] = 1;
    }
    w.nWallCells = static_cast<label>(cells.size());
    w.wallCells.assign(cells);
    w.wallOffsets.assign(offsets);
    w.wallFaces.assign(faces);
    w.wallCellMask.assign(mask);
    return w;
}

}  // namespace vela::models
