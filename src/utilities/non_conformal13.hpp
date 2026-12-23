// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's non-conformal coupling geometry, reimplemented from its
// documented behaviour so that results agree to the last bit: the
// triangle-triangle projection (triIntersect), the polygon triangulation
// (polygonTriangulate), the intersection patch-to-patch engine with its
// face-edge and error parts, and the stationary stitcher that turns them
// into non-conformal face areas and centres. Used by
// createNonConformalCouples.
#pragma once

#include <array>
#include <cmath>
#include <iosfwd>
#include <limits>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::utilities::nc13 {

// OpenFOAM 13's scalar limits (double).
constexpr double kSmall = std::numeric_limits<double>::epsilon();
constexpr double kGreat = 1.0 / kSmall;
constexpr double kVSmall = std::numeric_limits<double>::min();
constexpr double kVGreat = std::numeric_limits<double>::max() / 10;
inline double rootSmall() { return std::sqrt(kSmall); }
inline double rootVGreat() { return std::sqrt(kVGreat); }

struct V3 {
    double x = 0, y = 0, z = 0;
    double& operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
    double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
};
inline V3 operator+(const V3& a, const V3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator-(const V3& a) { return {-a.x, -a.y, -a.z}; }
inline V3 operator*(double s, const V3& a) { return {s * a.x, s * a.y, s * a.z}; }
inline V3 operator*(const V3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline V3 operator/(const V3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
inline V3& operator+=(V3& a, const V3& b) { return a = a + b; }
inline V3& operator-=(V3& a, const V3& b) { return a = a - b; }
inline double dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(const V3& a, const V3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double magSqr(const V3& a) { return a.x * a.x + a.y * a.y + a.z * a.z; }
inline double mag(const V3& a) { return std::sqrt(magSqr(a)); }
inline V3 normalised(const V3& a) {
    const double m = mag(a);
    return m > 0 ? a / m : V3{};
}
inline bool operator==(const V3& a, const V3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

// face::area / face::areaAndCentre / face::areaAndCentreStabilised.
V3 faceArea(const std::vector<V3>& ps);
void faceAreaAndCentre(const std::vector<V3>& ps, V3& area, V3& centre);
void faceAreaAndCentreStabilised(const std::vector<V3>& ps, V3& area, V3& centre);

// intersection::part / couple.
struct Part {
    V3 area{};
    V3 centre{std::nan(""), std::nan(""), std::nan("")};
    Part() = default;
    Part(const V3& a, const V3& c) : area(a), centre(c) {}
    explicit Part(const std::vector<V3>& ps) { faceAreaAndCentreStabilised(ps, area, centre); }
    Part operator-() const { return Part(-area, centre); }
    void operator+=(const Part& p);
    void operator-=(const Part& p) { *this += -p; }
};
struct Couple : Part {
    Part nbr;
    Couple() = default;
    Couple(const Part& p, const Part& n) : Part(p), nbr(n) {}
};

// A patch with OpenFOAM's PrimitivePatch addressing and OpenFOAM 13's face
// geometry.
struct Patch {
    std::vector<label> meshPoints;
    std::vector<V3> localPoints;
    std::vector<std::vector<label>> localFaces;
    std::vector<std::array<label, 2>> edges;
    std::vector<std::vector<label>> faceEdges, edgeFaces, pointFaces;
    std::vector<V3> faceAreas, faceCentres;
    std::size_t size() const { return localFaces.size(); }
};
// `faces` in mesh point labels; `points` the mesh points.
Patch makePatch(const std::vector<std::vector<label>>& faces, const std::vector<V3>& points);

// OpenFOAM 13's transformer (rotation and/or translation, no scaling):
// position x -> T & x + t.
struct Transformer {
    bool rotates = false, translates = false;
    double T[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};  // row major
    V3 t{};
    V3 dotT(const V3& v) const {
        return {T[0] * v.x + T[1] * v.y + T[2] * v.z, T[3] * v.x + T[4] * v.y + T[5] * v.z,
                T[6] * v.x + T[7] * v.y + T[8] * v.z};
    }
    V3 dotInvT(const V3& v) const {  // T^T & v
        return {T[0] * v.x + T[3] * v.y + T[6] * v.z, T[1] * v.x + T[4] * v.y + T[7] * v.z,
                T[2] * v.x + T[5] * v.y + T[8] * v.z};
    }
    V3 transformPosition(const V3& p) const {
        if (translates && !rotates) return p + t;
        if (!translates && rotates) return dotT(p);
        if (translates && rotates) return dotT(p) + t;
        return p;
    }
    V3 invTransform(const V3& v) const { return rotates ? dotInvT(v) : v; }
    V3 invTransformPosition(const V3& p) const {
        if (translates && !rotates) return p - t;
        if (!translates && rotates) return dotInvT(p);
        if (translates && rotates) return dotInvT(p - t);
        return p;
    }
};
// cyclicTransform: a rotation by `angleRad` about the axis (normalised)
// through `centre`, or a translation by `separation`.
Transformer rotationTransformer(const V3& axis, const V3& centre, double angleRad);
Transformer translationTransformer(const V3& separation);

// The patch with every point moved by `tr` (its geometry recomputed).
Patch transformedPatch(const Patch& p, const Transformer& tr);

// intersection patchToPatch (single process).

class Intersection {
public:
    std::vector<std::vector<label>> srcLocalTgtFaces, tgtLocalSrcFaces;
    std::vector<std::vector<Couple>> srcCouples, tgtCouples;
    std::vector<Part> srcEdgeParts, srcErrorParts;
    std::vector<double> srcCoverage, tgtCoverage;

    // patchToPatch::update: prints OpenFOAM 13's log (indent: the current
    // indentation) and throws std::runtime_error for what is not handled
    // (self-intersecting faces).
    // `tgtToSrc` (may be null) moves the target onto the source; `tName`
    // is its log description (cyclicTransform::str).
    void update(const Patch& src, const std::vector<V3>& srcPointNormals, const Patch& tgt, const std::string& srcName,
                const std::string& tgtName, std::ostream& log, const std::string& indent,
                const Transformer* tgtToSrc = nullptr, const std::string& tName = "");

private:
    bool intersectFaces(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, label srcFacei,
                        label tgtFacei);
    bool findOrIntersectFaces(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, label srcFacei,
                              label tgtFacei);
    label intersectPatchQueue(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt, bool isSrc,
                              const std::vector<std::array<label, 2>>& queue, std::vector<label>& faceComplete,
                              std::vector<std::array<label, 2>>& otherQueue,
                              const std::vector<label>& otherFaceComplete, std::vector<char>& otherFaceQueued,
                              std::vector<char>& otherFaceVisited);
    void intersectPatches(const Patch& src, const std::vector<V3>& srcN, const Patch& tgt);

    std::vector<std::vector<std::array<label, 3>>> srcTriPoints_, tgtTriPoints_;
    std::vector<std::vector<std::array<label, 3>>> srcTriFaceEdges_, tgtTriFaceEdges_;
    std::vector<std::vector<Part>> srcFaceEdgeParts_;
};

// polygonTriangulate::triangulate(points) with simple = false, optimal =
// true: triangles in polygon point indices and their edges (polygon edge i
// runs from point i to i + 1; internal edges are numbered from n).
void triangulatePolygon(const std::vector<V3>& points, std::vector<std::array<label, 3>>& triPoints,
                        std::vector<std::array<label, 3>>& triEdges);

}  // namespace vela::utilities::nc13
