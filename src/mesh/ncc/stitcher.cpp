// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "stitcher.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <stdexcept>
#include <unordered_map>

#include "ncc_part.hpp"
#include "patch_intersection.hpp"

namespace vela::ncc {

namespace {

struct FaceView {
    const int* p;
    int n;
    int operator[](int i) const { return p[i]; }
};

FaceView meshFace(const StitchMesh& m, int f) {
    return {m.faceVertices.data() + m.faceOffsets[static_cast<std::size_t>(f)],
            m.faceOffsets[static_cast<std::size_t>(f) + 1] - m.faceOffsets[static_cast<std::size_t>(f)]};
}

// face::edgeDirection: 1 if the face runs from a to b, -1 if from b to a,
// 0 if they are not an edge of it.
template <class F>
int edgeDirection(const F& f, int n, int a, int b) {
    for (int i = 0; i < n; ++i) {
        const int prev = f[(i + n - 1) % n], next = f[(i + 1) % n];
        if (f[i] == a) {
            if (prev == b) return -1;
            if (next == b) return 1;
            return 0;
        }
        if (f[i] == b) {
            if (prev == a) return 1;
            if (next == a) return -1;
            return 0;
        }
    }
    return 0;
}

int edgeCompare(int a0, int a1, int b0, int b1) {
    if (a0 == b0 && a1 == b1) return 1;
    if (a0 == b1 && a1 == b0) return -1;
    return 0;
}

// Vector perpendicular: the cross product with the axis of the smallest
// component magnitude.
D3 perpendicular(const D3& v) {
    const D3 m = cmptMag(v);
    // findMin: the first index of the smallest value
    int k = 0;
    double best = m.x;
    if (m.y < best) {
        k = 1;
        best = m.y;
    }
    if (m.z < best) k = 2;
    const D3 u{k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0};
    return cross(u, v);
}

std::vector<std::vector<int>> patchFaces(const StitchMesh& m, int patchi) {
    const auto& r = m.patches[static_cast<std::size_t>(patchi)];
    std::vector<std::vector<int>> fs(static_cast<std::size_t>(r.size));
    for (int i = 0; i < r.size; ++i) {
        const FaceView f = meshFace(m, r.start + i);
        fs[static_cast<std::size_t>(i)].assign(f.p, f.p + f.n);
    }
    return fs;
}

long long edgeKey(int a, int b) {
    const long long lo = std::min(a, b), hi = std::max(a, b);
    return (hi << 32) | lo;
}

}  // namespace

void meshFaceAreaAndCentre(const StitchMesh& mesh, int f, D3& area, D3& centre) {
    const FaceView fv = meshFace(mesh, f);
    std::vector<D3> ps(static_cast<std::size_t>(fv.n));
    for (int i = 0; i < fv.n; ++i) ps[static_cast<std::size_t>(i)] = mesh.points[static_cast<std::size_t>(fv[i])];
    area = polygonArea(ps);
    centre = polygonCentre(ps);
}

StitchResult stitch(const StitchMesh& mesh, const std::vector<NccCoupleSpec>& couplesIn) {
    const int nPatches = static_cast<int>(mesh.patches.size());
    StitchResult res;
    res.polyFaces.assign(static_cast<std::size_t>(nPatches), {});
    res.Sf.assign(static_cast<std::size_t>(nPatches), {});
    res.Cf.assign(static_cast<std::size_t>(nPatches), {});
    if (couplesIn.empty()) return res;

    std::vector<NccCoupleSpec> specs = couplesIn;
    std::sort(specs.begin(), specs.end(), [](const auto& a, const auto& b) { return a.patch < b.patch; });
    std::map<int, const NccCoupleSpec*> specOf;
    for (const auto& s : specs) specOf[s.patch] = &s;
    auto isOwner = [](const NccCoupleSpec& s) { return s.patch < s.nbrPatch; };

    // Face geometry being stitched (all faces; changed marks the modified).
    const int nFaces = mesh.nFaces();
    std::vector<D3> Sf(static_cast<std::size_t>(nFaces)), Cf(static_cast<std::size_t>(nFaces));
    for (int f = 0; f < nFaces; ++f)
        meshFaceAreaAndCentre(mesh, f, Sf[static_cast<std::size_t>(f)], Cf[static_cast<std::size_t>(f)]);
    std::vector<char> changed(static_cast<std::size_t>(nFaces), 0);
    auto addTo = [&](int f, const Part& p) {
        Part q{Sf[static_cast<std::size_t>(f)], Cf[static_cast<std::size_t>(f)]};
        q += p;
        Sf[static_cast<std::size_t>(f)] = q.area;
        Cf[static_cast<std::size_t>(f)] = q.centre;
        changed[static_cast<std::size_t>(f)] = 1;
    };

    // nonConformalBoundary: the owner original patches, then all of them
    std::vector<int> ownerOrigPatches, allOrigPatches;
    for (const auto& s : specs) {
        if (isOwner(s) &&
            std::find(ownerOrigPatches.begin(), ownerOrigPatches.end(), s.origPatch) == ownerOrigPatches.end())
            ownerOrigPatches.push_back(s.origPatch);
        if (std::find(allOrigPatches.begin(), allOrigPatches.end(), s.origPatch) == allOrigPatches.end())
            allOrigPatches.push_back(s.origPatch);
    }
    std::vector<std::vector<int>> boundaryFaces;
    for (int p : ownerOrigPatches) {
        auto fs = patchFaces(mesh, p);
        boundaryFaces.insert(boundaryFaces.end(), fs.begin(), fs.end());
    }
    const NccPatch boundary = NccPatch::build(boundaryFaces, mesh.points);
    std::unordered_map<int, int> meshPointBoundaryPoint;
    for (std::size_t i = 0; i < boundary.meshPoints.size(); ++i)
        meshPointBoundaryPoint[boundary.meshPoints[i]] = static_cast<int>(i);
    std::vector<D3> boundaryPointNormals(boundary.points.size(), D3{});
    for (int f = 0; f < boundary.size(); ++f)
        for (int pi : boundary.faces[static_cast<std::size_t>(f)])
            boundaryPointNormals[static_cast<std::size_t>(pi)] += boundary.faceNormals[static_cast<std::size_t>(f)];
    for (D3& n : boundaryPointNormals) n = n / (mag(n) + kVSmall);
    std::vector<std::array<int, 2>> boundaryMeshEdges;
    std::unordered_map<long long, int> boundaryEdgeOfMeshEdge;
    for (std::size_t e = 0; e < boundary.edges.size(); ++e) {
        const int a = boundary.meshPoints[static_cast<std::size_t>(boundary.edges[e][0])];
        const int b = boundary.meshPoints[static_cast<std::size_t>(boundary.edges[e][1])];
        boundaryMeshEdges.push_back({a, b});
        boundaryEdgeOfMeshEdge[edgeKey(a, b)] = static_cast<int>(e);
    }

    // The intersections, one per owner couple
    std::map<int, std::unique_ptr<PatchIntersection>> intersections;
    std::map<int, NccPatch> origPatchOf;
    for (const auto& s : specs) {
        if (!origPatchOf.count(s.origPatch))
            origPatchOf[s.origPatch] = NccPatch::build(patchFaces(mesh, s.origPatch), mesh.points);
    }
    for (const auto& s : specs) {
        if (!isOwner(s)) continue;
        const NccCoupleSpec& nbr = *specOf.at(s.nbrPatch);
        const NccPatch& src = origPatchOf.at(s.origPatch);
        const NccPatch& tgt = origPatchOf.at(nbr.origPatch);
        std::vector<D3> normals;
        for (int mp : src.meshPoints)
            normals.push_back(boundaryPointNormals[static_cast<std::size_t>(meshPointBoundaryPoint.at(mp))]);
        auto ict = std::make_unique<PatchIntersection>(false);
        ict->update(src, normals, tgt);
        intersections[s.patch] = std::move(ict);
    }

    // intersectNonConformalCyclic, patch by patch
    std::map<int, std::vector<Part>> patchEdgeParts;
    for (int p : ownerOrigPatches) patchEdgeParts[p].assign(origPatchOf.at(p).edges.size(), Part{});
    for (const auto& s : specs) {
        const bool owner = isOwner(s);
        const PatchIntersection& ict = *intersections.at(owner ? s.patch : s.nbrPatch);
        std::vector<std::array<int, 3>> indices;
        if (owner) {
            const auto& stf = ict.srcLocalTgtFaces();
            for (std::size_t f = 0; f < stf.size(); ++f)
                for (std::size_t i = 0; i < stf[f].size(); ++i)
                    indices.push_back({static_cast<int>(f), stf[f][i], static_cast<int>(i) + 1});
        } else {
            const auto& tsf = ict.tgtLocalSrcFaces();
            for (std::size_t f = 0; f < tsf.size(); ++f)
                for (std::size_t i = 0; i < tsf[f].size(); ++i)
                    indices.push_back({tsf[f][i], static_cast<int>(f), static_cast<int>(i) + 1});
        }
        std::sort(indices.begin(), indices.end());
        const auto& couples = owner ? ict.srcCouples() : ict.tgtCouples();
        const int origStart = mesh.patches[static_cast<std::size_t>(s.origPatch)].start;
        auto& pf = res.polyFaces[static_cast<std::size_t>(s.patch)];
        auto& psf = res.Sf[static_cast<std::size_t>(s.patch)];
        auto& pcf = res.Cf[static_cast<std::size_t>(s.patch)];
        for (const auto& idx : indices) {
            const int origFacei = owner ? idx[0] : idx[1];
            const Couple& c = couples[static_cast<std::size_t>(origFacei)][static_cast<std::size_t>(idx[2] - 1)];
            const Part& pThis = c;
            const Part& pOther = owner ? c.nbr : static_cast<const Part&>(c);
            addTo(origStart + origFacei, -pThis);
            pf.push_back(origStart + origFacei);
            psf.push_back(pOther.area);
            pcf.push_back(pOther.centre);
        }
        if (owner) {
            for (std::size_t f = 0; f < ict.srcErrorParts().size(); ++f)
                addTo(origStart + static_cast<int>(f), ict.srcErrorParts()[f]);
            auto& ep = patchEdgeParts.at(s.origPatch);
            for (std::size_t e = 0; e < ict.srcEdgeParts().size(); ++e) ep[e] += ict.srcEdgeParts()[e];
        }
    }

    // Original patch edge -> owner original boundary edge
    auto patchEdgeBoundaryEdge = [&](int p, std::size_t e, int& sign) {
        const NccPatch& pp = origPatchOf.at(p);
        const int a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])];
        const int b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
        const int be = boundaryEdgeOfMeshEdge.at(edgeKey(a, b));
        sign = edgeCompare(a, b, boundaryMeshEdges[static_cast<std::size_t>(be)][0],
                           boundaryMeshEdges[static_cast<std::size_t>(be)][1]);
        return be;
    };

    // calculateOwnerOrigBoundaryEdgeParts
    const std::size_t nBEdges = boundary.edges.size();
    std::vector<int> bNParts(nBEdges, 0);
    std::vector<Part> bParts(nBEdges);
    for (const auto& [p, parts] : patchEdgeParts) {  // patch index order
        for (std::size_t e = 0; e < parts.size(); ++e) {
            int sign = 0;
            const int be = patchEdgeBoundaryEdge(p, e, sign);
            ++bNParts[static_cast<std::size_t>(be)];
            bParts[static_cast<std::size_t>(be)] += sign > 0 ? parts[e] : -parts[e];
        }
    }
    auto flip = [&]() {
        for (std::size_t e = 0; e < nBEdges; ++e)
            if (boundary.edges[e][0] > boundary.edges[e][1]) bParts[e] = -bParts[e];
    };
    flip();
    for (std::size_t e = 0; e < nBEdges; ++e)
        if (bNParts[e] != 0) bParts[e].area = bParts[e].area / double(bNParts[e]);
    flip();

    // The owner original patches' own edge errors
    for (int p : ownerOrigPatches) {
        const NccPatch& pp = origPatchOf.at(p);
        const int start = mesh.patches[static_cast<std::size_t>(p)].start;
        const auto& parts = patchEdgeParts.at(p);
        for (std::size_t e = 0; e < parts.size(); ++e) {
            int sign = 0;
            const int be = patchEdgeBoundaryEdge(p, e, sign);
            Part errorP = parts[e];
            errorP -= sign > 0 ? bParts[static_cast<std::size_t>(be)] : -bParts[static_cast<std::size_t>(be)];
            for (int f : pp.edgeFaces[e]) {
                const auto& lf = pp.faces[static_cast<std::size_t>(f)];
                const int s2 = edgeDirection(lf, static_cast<int>(lf.size()), pp.edges[e][0], pp.edges[e][1]);
                addTo(start + f, s2 > 0 ? errorP : -errorP);
            }
        }
    }

    // applyOwnerOrigBoundaryEdgeParts: faces around the boundary edges
    std::vector<int> patchOfFace(static_cast<std::size_t>(nFaces), -1);
    for (int p = 0; p < nPatches; ++p)
        for (int i = 0; i < mesh.patches[static_cast<std::size_t>(p)].size; ++i)
            patchOfFace[static_cast<std::size_t>(mesh.patches[static_cast<std::size_t>(p)].start + i)] = p;
    std::vector<char> isOwnerOrig(static_cast<std::size_t>(nPatches), 0);
    for (int p : ownerOrigPatches) isOwnerOrig[static_cast<std::size_t>(p)] = 1;
    std::unordered_map<int, std::vector<int>> boundaryPointFaces;
    for (int mp : boundary.meshPoints) boundaryPointFaces[mp];
    for (int f = 0; f < nFaces; ++f) {
        const FaceView fv = meshFace(mesh, f);
        for (int i = 0; i < fv.n; ++i) {
            auto it = boundaryPointFaces.find(fv[i]);
            if (it != boundaryPointFaces.end() && (it->second.empty() || it->second.back() != f))
                it->second.push_back(f);
        }
    }
    for (std::size_t be = 0; be < nBEdges; ++be) {
        const int a = boundaryMeshEdges[be][0], b = boundaryMeshEdges[be][1];
        std::vector<int> edgeFaces;
        for (int f : boundaryPointFaces.at(a)) {
            const FaceView fv = meshFace(mesh, f);
            if (edgeDirection(fv, fv.n, a, b) != 0) edgeFaces.push_back(f);
        }
        int nOrig = 0;
        for (int f : edgeFaces) {
            const int p = patchOfFace[static_cast<std::size_t>(f)];
            if (p >= 0 && isOwnerOrig[static_cast<std::size_t>(p)]) ++nOrig;
        }
        const Part& P = bParts[be];
        if (nOrig == 0) continue;
        if (nOrig == 1) {
            for (int f : edgeFaces) {
                const int p = patchOfFace[static_cast<std::size_t>(f)];
                if (p < 0 || !isOwnerOrig[static_cast<std::size_t>(p)]) continue;
                const FaceView fv = meshFace(mesh, f);
                addTo(f, edgeDirection(fv, fv.n, a, b) > 0 ? P : -P);
                break;
            }
        } else if (nOrig == 2) {
            for (int f : edgeFaces) {
                const int p = patchOfFace[static_cast<std::size_t>(f)];
                if (p >= 0 && isOwnerOrig[static_cast<std::size_t>(p)]) continue;
                const FaceView fv = meshFace(mesh, f);
                addTo(f, edgeDirection(fv, fv.n, a, b) < 0 ? P : -P);
            }
        } else {
            throw std::runtime_error("non-conformal stitch: the original boundary is not manifold");
        }
    }

    // stabiliseOrigPatchFaces
    for (int p : allOrigPatches) {
        const auto& r = mesh.patches[static_cast<std::size_t>(p)];
        for (int i = 0; i < r.size; ++i) {
            const int f = r.start + i;
            D3 a, c;
            meshFaceAreaAndCentre(mesh, f, a, c);
            const D3& S = Sf[static_cast<std::size_t>(f)];
            D3 dSfHat;
            if (dot(S, a) >= 0) {
                dSfHat = normalised(a);
            } else {
                dSfHat = dot(S, S) * a - dot(S, a) * S;
                if (dot(dSfHat, a) <= 0) dSfHat = perpendicular(a);
                dSfHat = normalised(normalised(dSfHat) + normalised(a));
            }
            addTo(f, Part{kSmall * mag(a) * dSfHat, c});
        }
    }

    for (int f = 0; f < nFaces; ++f)
        if (changed[static_cast<std::size_t>(f)]) {
            res.changedFaces.push_back(f);
            res.changedSf.push_back(Sf[static_cast<std::size_t>(f)]);
            res.changedCf.push_back(Cf[static_cast<std::size_t>(f)]);
        }
    return res;
}

}  // namespace vela::ncc
