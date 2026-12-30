// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The intersection of two patches that OpenFOAM 13 stitches into
// non-conformal couples (its patchToPatches::intersection, serial path):
// each source face is projected along the source point normals onto the
// target faces it overlaps, triangle by triangle, giving per face pair a
// couple (the source-side and target-side parts of the overlap), and per
// source face and edge the parts that close the projected volume (edge
// parts, error parts). Faces are visited in OpenFOAM's order (advancing
// fronts from seeds found by a box search) so that sums come out the same.
#pragma once

#include <array>
#include <vector>

#include "ncc_part.hpp"
#include "polygon_triangulate.hpp"
#include "tri_intersect.hpp"

namespace vela::ncc {

// A patch with the addressing OpenFOAM's PrimitivePatch builds (local
// points in order of first use, edges internal first in upper-triangular
// order, then boundary edges).
struct NccPatch {
    std::vector<D3> points;               // local points
    std::vector<std::vector<int>> faces;  // local faces
    std::vector<int> meshPoints;          // local point -> original point
    std::vector<std::vector<int>> pointFaces, faceEdges, edgeFaces;
    std::vector<std::array<int, 2>> edges;
    std::vector<D3> faceAreas, faceCentres, faceNormals;
    int nInternalEdges = 0;

    int size() const { return static_cast<int>(faces.size()); }
    // From faces given by original point labels into allPoints.
    static NccPatch build(const std::vector<std::vector<int>>& meshFaces, const std::vector<D3>& allPoints);
};

struct Couple : Part {
    Part nbr;
    Couple() = default;
    Couple(const Part& p, const Part& n) : Part(p), nbr(n) {}
};

class PatchIntersection {
public:
    // rays: OpenFOAM 13's patchToPatches::rays instead (the particle
    // crossing): the face pairs are those whose boxes overlap, found in
    // the same advancing-front order, with no couples.
    explicit PatchIntersection(bool reverse = false, bool rays = false) : reverse_(reverse), rays_(rays) {}

    // srcPointNormals: unit normals at the source patch's local points.
    void update(const NccPatch& src, const std::vector<D3>& srcPointNormals, const NccPatch& tgt);

    const std::vector<std::vector<Couple>>& srcCouples() const { return srcCouples_; }
    const std::vector<std::vector<Couple>>& tgtCouples() const { return tgtCouples_; }
    std::vector<std::vector<Couple>>& tgtCouplesRef() { return tgtCouples_; }
    const std::vector<std::vector<int>>& srcLocalTgtFaces() const { return srcLocalTgtFaces_; }
    const std::vector<std::vector<int>>& tgtLocalSrcFaces() const { return tgtLocalSrcFaces_; }
    const std::vector<Part>& srcEdgeParts() const { return srcEdgeParts_; }
    const std::vector<Part>& srcErrorParts() const { return srcErrorParts_; }
    const std::vector<double>& srcCoverage() const { return srcCoverage_; }
    const std::vector<double>& tgtCoverage() const { return tgtCoverage_; }
    int nCouples() const { return nCouples_; }

private:
    struct Box {
        D3 min{}, max{};
    };
    static Box srcFaceBox(const std::vector<int>& f, const std::vector<D3>& ps, const std::vector<D3>& ns);
    void intersectPatches(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt);
    int intersectPatchQueue(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt, bool isSrc,
                            const std::vector<std::array<int, 2>>& queue, std::vector<int>& faceComplete,
                            std::vector<std::array<int, 2>>& otherQueue, const std::vector<int>& otherFaceComplete,
                            std::vector<char>& otherFaceQueued, std::vector<char>& otherFaceVisited);
    bool findOrIntersectFaces(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt, int srcFacei,
                              int tgtFacei);
    bool intersectFaces(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt, int srcFacei,
                        int tgtFacei);
    void finalise(const NccPatch& src, const NccPatch& tgt);

    bool reverse_;
    bool rays_;
    std::vector<std::vector<int>> srcLocalTgtFaces_, tgtLocalSrcFaces_;
    std::vector<std::vector<Couple>> srcCouples_, tgtCouples_;
    std::vector<Part> srcEdgeParts_, srcErrorParts_;
    std::vector<std::vector<Part>> srcFaceEdgeParts_;
    std::vector<std::vector<std::array<int, 3>>> srcTriPoints_, srcTriFaceEdges_, tgtTriPoints_, tgtTriFaceEdges_;
    std::vector<double> srcCoverage_, tgtCoverage_;
    int nCouples_ = 0;

    PolygonTriangulator triEngine_;
    std::vector<D3> ictSrcPoints_, ictSrcPointNormals_, ictTgtPoints_;
    std::vector<TriLocation> ictPointLocations_;
    std::vector<Part> srcFaceEdgePart_, tgtFaceEdgePart_;
    std::vector<Box> srcFaceBoxes_;  // srcFaceBox of every source face, per update
    std::vector<int> frontCurrent_, frontNext_, frontVisited_;  // intersectPatchQueue scratch
};

}  // namespace vela::ncc
