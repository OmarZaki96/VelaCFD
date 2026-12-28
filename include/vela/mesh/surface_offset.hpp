// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Offset surface for prism layers grown from a triangulation (the first
// step of "prism layers from the surface" in docs/meshing.md): every vertex
// of the layered triangles moves into the fluid along a smoothed normal by
// a thickness that is limited by the room in front of it and tapers to zero
// where the layers stop, so the triangles between the surface and the
// offset surface can be filled with prisms.
#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace vela::mesher {

struct OffsetSettings {
    // Layers stop (thickness 0) at edges whose triangles meet at more than
    // this angle (degrees), as well as at open edges and next to triangles
    // without layers.
    double featureAngle = 60;
    // The same for convex edges (the surface bends away from the fluid),
    // where the layers fan out round the corner instead of colliding;
    // below 0: featureAngle.
    double convexFeatureAngle = -1;
    // At most this fraction of the free distance along the normal to the
    // nearest other triangle (gaps and thin parts never get crossing
    // layers).
    double maxGapFraction = 0.4;
    // Laplacian smoothing passes of the vertex normals.
    int nSmoothNormals = 3;
    // Passes that taper the thickness towards vertices that stay.
    int nSmoothThickness = 5;
    // Largest change of thickness per unit length along the surface (0:
    // no limit): the layers end in ramps at most this steep.
    double maxSlope = 0.25;
    // Mitred corners: a vertex on a sharp edge or corner that the layers
    // go round (convexFeatureAngle) moves to the point at its thickness
    // from every face plane meeting there, instead of along one smoothed
    // normal, so the offset surface keeps the edge sharp; normals are not
    // smoothed across such vertices. Face planes: incident triangle
    // normals more than mitreAngle (degrees) apart.
    bool mitre = false;
    double mitreAngle = 30;
    // Mitre only where every face plane at the vertex is flat (triangles
    // within mitreFlatAngle degrees of the plane, edge-connected) out to
    // mitreFlatSpan times the vertex's thickness from it: the edges of
    // boxes and buildings, not the many small facets of a rounded body,
    // which keep the smoothed normal. 0: every sharp convex vertex.
    double mitreFlatSpan = 0;
    double mitreFlatAngle = 5;
    // The meshed domain: an open edge outside it (a surface running through
    // the domain's sides, as a 2-D wing through a slab) does not stop the
    // layers. Empty (lo > hi) by default: every open edge stops them.
    std::array<double, 3> domainLo{1, 1, 1}, domainHi{0, 0, 0};
};

struct OffsetStats {
    std::size_t layeredVertices = 0;  // vertices of layered triangles
    std::size_t stopped = 0;          // of those, left at thickness 0
    std::size_t gapLimited = 0;       // thinner than wanted for lack of room
    std::size_t flipPasses = 0;       // passes that shrank folded triangles
    std::size_t mitred = 0;           // vertices given a mitred direction
    std::vector<char> mitredVertex;   // per point: given a mitred direction
    // Without mitring: length of sharp (> 60 degrees) convex edges between
    // layered triangles, and of those between faces flat out to 2 layer
    // thicknesses.
    double sharpConvexLength = 0, flatSharpLength = 0;
};

// points/tris: the triangulation (tris index points; the normal of
// (p1-p0)x(p2-p0) points INTO the fluid). layered[t]: triangle t gets
// layers. thickness[v]: the wanted total thickness at vertex v. Returns the
// offset point of every vertex (the vertex itself where its thickness is 0)
// and the thickness used in `thickness`.
std::vector<std::array<double, 3>> offsetSurface(const std::vector<std::array<double, 3>>& points,
                                                 const std::vector<std::array<int, 3>>& tris,
                                                 const std::vector<char>& layered, std::vector<double>& thickness,
                                                 const OffsetSettings& settings, OffsetStats& stats);

}  // namespace vela::mesher
