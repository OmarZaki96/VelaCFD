// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela blockMesh`: OpenFOAM's blockMesh utility.
#pragma once

#include <array>
#include <functional>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/token.hpp"

namespace vela::utilities {

// Arguments after "blockMesh". Returns the process exit code.
int runBlockMesh(const std::vector<std::string>& args);

// The nearest point to `sample` on OpenFOAM v2412's searchableSphere with
// per-axis radii (a spheroid unless they are equal), as blockMesh projects.
Vec3 sphereNearest2412(const Vec3& origin, const std::array<double, 3>& radii, const Vec3& sample);

// searchableSphere::findNearest(sample, nearestDistSqr) of the same
// spheroid: true for a hit; `near` is the nearest point either way.
bool sphereNearest2412(const Vec3& origin, const std::array<double, 3>& radii, const Vec3& sample,
                       double nearestDistSqr, Vec3& near);

// One OpenFOAM v2412 block edge (line, arc, spline or polyLine) as the
// extrudeMesh polyline model uses it: its position at a parameter in [0, 1]
// and blockEdge::length().
struct EdgeSegment2412 {
    std::function<Vec3(double)> position;
    double length = 0;
};

// The edges of a v2412 `edges` list between `vertices`, in order.
std::vector<EdgeSegment2412> edgeSegments2412(const io::TokenList& edges, const std::vector<Vec3>& vertices,
                                              const std::string& where);

}  // namespace vela::utilities
