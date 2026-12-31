// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/poly_mesh.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include <string>

namespace vela {

namespace {
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("PolyMesh::validate: " + msg); }
}  // namespace

void PolyMesh::checkSymmetryPlanes(bool areaWeighted) const {
    // A face's area vector as OpenFOAM's face::areaNormal sums it: the
    // triangles from each edge to the point average.
    const auto areaVector = [&](label f) {
        const label* v = face(f);
        const label n = faceSize(f);
        const auto tri = [](const Vec3& a, const Vec3& b, const Vec3& c) { return scalar(0.5) * cross(b - a, c - a); };
        if (n == 3) return tri(points[v[0]], points[v[1]], points[v[2]]);
        Vec3 c{};
        for (label k = 0; k < n; ++k) c += points[v[k]];
        c /= scalar(n);
        Vec3 a{};
        for (label k = 0; k < n; ++k) a += tri(points[v[k]], points[v[(k + 1) % n]], c);
        return a;
    };
    const auto fmt = [](const Vec3& v) {
        char b[96];
        std::snprintf(b, sizeof b, "(%g %g %g)", double(v.x), double(v.y), double(v.z));
        return std::string(b);
    };
    for (const Patch& p : patches) {
        if (p.type != "symmetryPlane" || p.size == 0) continue;
        std::vector<Vec3> unit(static_cast<std::size_t>(p.size));
        Vec3 sumUnit{}, sumArea{};
        for (label i = 0; i < p.size; ++i) {
            const Vec3 a = areaVector(p.start + i);
            const double m = std::sqrt(double(dot(a, a)));
            unit[static_cast<std::size_t>(i)] = m > 1e-150 ? a / scalar(m) : Vec3{};
            sumUnit += unit[static_cast<std::size_t>(i)];
            sumArea += a;
        }
        Vec3 n = sumUnit / scalar(p.size);
        if (areaWeighted) {
            const double m = std::sqrt(double(dot(sumArea, sumArea)));
            n = m > 1e-150 ? sumArea / scalar(m) : Vec3{};
        }
        for (label i = 0; i < p.size; ++i) {
            const Vec3& u = unit[static_cast<std::size_t>(i)];
            if (areaWeighted && u.x == 0 && u.y == 0 && u.z == 0) continue;
            const Vec3 d = n - u;
            if (double(dot(d, d)) <= 1e-15) continue;
            const label f = p.start + i;
            Vec3 c{};
            for (label k = 0; k < faceSize(f); ++k) c += points[face(f)[k]];
            c /= scalar(faceSize(f));
            throw std::runtime_error("Symmetry plane '" + p.name + "' is not planar: the face at " + fmt(c) +
                                     " has the normal " + fmt(u) + ", the patch's mean normal is " + fmt(n) +
                                     ". Split the patch into planar parts or use the symmetry patch type "
                                     "(OpenFOAM stops here too).");
        }
    }
}

void PolyMesh::validate() const {
    const label nF = nFaces();
    const label nIF = nInternalFaces();
    // An empty mesh (no cells, no faces) is a region's share of a
    // decomposed case on a processor that holds none of it (OpenFOAM
    // decomposes the whole mesh before splitMeshRegions).
    if (nCells < 0 || (nCells == 0 && nF > 0)) fail("mesh has no cells");
    if (static_cast<label>(faceOffsets.size()) != nF + 1) fail("faceOffsets size must be nFaces+1");
    if (faceOffsets.front() != 0 || faceOffsets.back() != static_cast<label>(faceVertices.size()))
        fail("faceOffsets does not span faceVertices");
    if (nIF > nF) fail("more neighbours than faces");

    for (label f = 0; f < nF; ++f) {
        if (faceSize(f) < 3) fail("face " + std::to_string(f) + " has fewer than 3 vertices");
        for (label k = 0; k < faceSize(f); ++k) {
            const label p = face(f)[k];
            if (p < 0 || p >= nPoints()) fail("face " + std::to_string(f) + " references invalid point");
        }
        if (owner[f] < 0 || owner[f] >= nCells) fail("face " + std::to_string(f) + " has invalid owner");
    }

    for (label f = 0; f < nIF; ++f) {
        const label o = owner[f], n = neighbour[f];
        if (n < 0 || n >= nCells) fail("face " + std::to_string(f) + " has invalid neighbour");
        if (o >= n) fail("internal face " + std::to_string(f) + " has owner >= neighbour");
        // Internal faces sorted by owner (OpenFOAM's lduAddressing owner
        // start addresses need it). Within one owner the neighbours may come
        // in any order: OpenFOAM accepts such meshes (checkMesh only reports
        // them; driftFluxFoam's tank3D tutorial has one) and nothing in
        // VelaCFD needs them sorted.
        if (f > 0 && o < owner[f - 1])
            fail("internal faces are not sorted by owner at face " + std::to_string(f));
    }

    label expectedStart = nIF;
    for (const Patch& p : patches) {
        if (p.start != expectedStart) fail("patch '" + p.name + "' does not start where the previous one ended");
        if (p.size < 0) fail("patch '" + p.name + "' has negative size");
        expectedStart += p.size;
    }
    if (expectedStart != nF) fail("patches do not cover all boundary faces");
}

label PolyMesh::whichPatch(label f) const {
    if (f < nInternalFaces()) return -1;
    for (label i = 0; i < static_cast<label>(patches.size()); ++i) {
        if (f >= patches[i].start && f < patches[i].start + patches[i].size) return i;
    }
    return -1;
}

}  // namespace vela
