// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Host-side wall geometry for the RAS models: near-wall distance (OpenFOAM
// nearWallDist), the wall-cell addressing used by the epsilon and omega wall
// functions, and the distance to the nearest wall (OpenFOAM wallDist with the
// meshWave method).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "../mesh/ncc/stitcher.hpp"
#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "wall_distance_device.hpp"
#include "wall_point.hpp"

#ifndef VELA_SINGLE_PRECISION
#include "../utilities/foam_octree.hpp"
#include "../utilities/foam_tri_geometry.hpp"
#include "../utilities/primitive_patch.hpp"
#endif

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
    if (n == 3) return (scalar(1) / scalar(3)) * (P[fv[0]] + P[fv[1]] + P[fv[2]]);
    Vec3 cp{0, 0, 0};
    for (label i = 0; i < n; ++i) cp += P[fv[i]];
    cp /= static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (label i = 0; i < n; ++i) {
        const Vec3& a = P[fv[i]];
        const Vec3& b = P[fv[(i + 1) % n]];
        const Vec3 c = a + b + cp;
        // 2 * triangle area as OpenFOAM rounds it: (a - centre) ^ (b - centre).
        const scalar area = mag(cross(a - cp, b - cp));
        sumA += area;
        sumAc += area * c;
    }
    return sumA > 1e-300 ? sumAc / (3 * sumA) : cp;
}

// The face centre nearWallDist's face::nearestPoint uses, rounded as
// v1912 sprayFoam's near-wall distances show (the wall functions' y).
Vec3 nearFaceCentre(const PolyMesh& mesh, label f) {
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

using detail::kGreat;
using detail::kSmall;
using detail::WallPoint;

}  // namespace

scalar WallFunctionCoeffs::yPlusLam() const {
    scalar ypl = 11;
    for (int i = 0; i < 10; ++i) ypl = std::log(std::max(E * ypl, scalar(1))) / kappa;
    return ypl;
}

std::vector<scalar> nearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres) {
    const label nIn = mesh.nInternalFaces();
    std::vector<scalar> y(static_cast<std::size_t>(mesh.nBoundaryFaces()), 0);
    // OpenFOAM v2412 (cellDistFuncs::useCombinedWallPatch, on unless the
    // controlDict's OptimisationSwitches turn it off)
    // takes all wall patches as one: a face's neighbours may lie on another
    // wall patch. v1912 looks within each patch.
    const bool combined = io::esiSince(2412) && io::useCombinedWallPatch();
    std::vector<std::vector<const Patch*>> groups;
    for (const Patch& patch : mesh.patches) {
        if (!isWallPatchType(patch.type) || patch.size == 0) continue;
        if (combined && !groups.empty())
            groups.front().push_back(&patch);
        else
            groups.push_back({&patch});
    }
    for (const std::vector<const Patch*>& group : groups) {
        // Wall faces of the group around each point (OpenFOAM
        // cellDistFuncs::getPointNeighbours: the face and every face of the
        // group sharing a point with it).
        std::vector<label> faces;
        for (const Patch* patch : group)
            for (label i = 0; i < patch->size; ++i) faces.push_back(patch->start + i);
        const label n = static_cast<label>(faces.size());
        std::vector<std::vector<label>> pointFaces(static_cast<std::size_t>(mesh.nPoints()));
        std::vector<Vec3> ctr(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            const label f = faces[static_cast<std::size_t>(i)];
            ctr[static_cast<std::size_t>(i)] = nearFaceCentre(mesh, f);
            for (label k = 0; k < mesh.faceSize(f); ++k) pointFaces[mesh.face(f)[k]].push_back(i);
        }
        std::vector<label> nbrs;
        for (label i = 0; i < n; ++i) {
            const label f = faces[static_cast<std::size_t>(i)];
            nbrs.assign(1, i);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                for (label j : pointFaces[mesh.face(f)[k]]) nbrs.push_back(j);
            std::sort(nbrs.begin(), nbrs.end());
            nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
            const Vec3& c = cellCentres[mesh.owner[f]];
            scalar d = 1e300;
            for (label j : nbrs)
                d = std::min(
                    d, faceDistance(mesh, faces[static_cast<std::size_t>(j)], ctr[static_cast<std::size_t>(j)], c));
            y[f - nIn] = d;
        }
    }
    return y;
}

namespace {

WallDistance meshWaveDistances(const PolyMesh& mesh, const MeshGeometry& geom, bool correctWalls,
                               const Couplings* couplings, bool withNormals, const std::vector<scalar>* wallData,
                               scalar yPlusCutOff, const std::vector<char>* skipWallFaces, const Vec3* direction,
                               const ExtraWallSeeds* extraSeeds);

}  // namespace

namespace {
struct MotionWallDist {
    const void* owner;
    std::vector<std::string> patches;
};
std::unordered_map<const FvMesh*, MotionWallDist>& motionWallDists() {
    static thread_local std::unordered_map<const FvMesh*, MotionWallDist> m;
    return m;
}
}  // namespace

void setMotionWallDistPatches(const FvMesh* mesh, const void* owner, const std::vector<std::string>* patches) {
    auto& m = motionWallDists();
    const auto it = m.find(mesh);
    if (!patches) {
        if (it != m.end() && it->second.owner == owner) m.erase(it);
        return;
    }
    // The first user makes the object (a second motion solver on the same
    // mesh finds it).
    if (it == m.end()) m.emplace(mesh, MotionWallDist{owner, *patches});
}

const std::vector<std::string>* motionWallDistPatches(const FvMesh* mesh) {
    if (io::foundationDialect() || io::foundationLegacy()) return nullptr;
    const auto& m = motionWallDists();
    const auto it = m.find(mesh);
    return it == m.end() ? nullptr : &it->second.patches;
}

bool wallDistUpdateDue(const io::Dictionary* dict, long long timeIndex) {
    if (io::foundationDialect() || io::foundationLegacy()) return true;
    const long long n = dict ? dict->getOrDefault<label>("updateInterval", 1) : 1;
    if (io::v2412Dialect() ? n <= 0 : n == 0) return false;
    return timeIndex % n == 0;
}

bool wallDistMoveDue(const ModelContext& mc) {
    const char* d = motionWallDistPatches(&mc.U.context().mesh()) ? "patchDist" : "wallDist";
    return wallDistUpdateDue(mc.schemes.dict().findDict(d), mc.services.timeIndex());
}

WallDistance meshWaveWallDistance(const PolyMesh& mesh, const MeshGeometry& geom, bool correctWalls,
                                  const Couplings* couplings, bool withNormals, const std::vector<scalar>* wallData,
                                  scalar yPlusCutOff, const std::vector<char>* skipWallFaces, const Vec3* direction,
                                  const ExtraWallSeeds* extraSeeds) {
    WallDistance d = meshWaveDistances(mesh, geom, correctWalls, couplings, withNormals, wallData, yPlusCutOff,
                                       skipWallFaces, direction, extraSeeds);
    // OpenFOAM v2412 ends meshWave::correct with y.correctBoundaryConditions()
    // (and n's): the patches that are not walls are zeroGradient (symmetry
    // and wedge give the same for y), so they take their cells' distance
    // and normal; coupled patches keep the wave's values. v1912 keeps the
    // wave's face values on every patch.
    if (io::v2412Dialect()) {
        const label nIn = mesh.nInternalFaces();
        for (const Patch& p : mesh.patches) {
            if (isWallPatchType(p.type) || p.type == "empty" || p.type.find("cyclic") != std::string::npos ||
                p.type.find("processor") != std::string::npos || p.type == "overset")
                continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = mesh.owner[f];
                d.boundary[static_cast<std::size_t>(f - nIn)] = d.cells[static_cast<std::size_t>(c)];
                if (!d.boundaryNormals.empty())
                    d.boundaryNormals[static_cast<std::size_t>(f - nIn)] = d.normals[static_cast<std::size_t>(c)];
            }
        }
    }
    return d;
}

namespace {

// The wall-face lists of meshWave's near-wall correction
// (cellDistFuncs::correctBoundaryFaceCells and correctBoundaryPointCells),
// which depend on the topology only.
struct WallCorrectionPlan {
    struct Group {
        // Face i's candidates (indices into the group): itself, then the
        // faces of each of its points in point order (repeats kept); none
        // for a face that is more cyclic than wall.
        std::vector<label> nbrOff, nbrs;
        // The group's points, first seen in face order: their wall-point
        // index and their faces (indices into the group).
        std::vector<label> pointWall, pointOff, pointFaces;
    };
    std::vector<Group> groups;
    // Cells of each wall point (primitiveMesh::pointCells order).
    std::vector<label> wallPointCellOff, wallPointCells;
    // What the lists were built for.
    std::vector<std::vector<label>> groupFaces;
    std::vector<label> faceOffsets, faceVertices, owner, neighbour;
    std::vector<char> skipped;
    bool combined = false;
    label nPoints = -1, nCells = -1;
};

template <class MoreCyclic>
const WallCorrectionPlan& wallCorrectionPlan(const PolyMesh& mesh, const std::vector<std::vector<label>>& groups,
                                             bool combined, const std::vector<label>& cOff,
                                             const std::vector<label>& cFaces, const MoreCyclic& moreCyclic,
                                             bool keep) {
    static thread_local WallCorrectionPlan kept;
    static thread_local WallCorrectionPlan fresh;
    std::vector<char> skipped;
    for (const auto& faces : groups)
        for (label f : faces) skipped.push_back(moreCyclic(f) ? 1 : 0);
    if (keep && kept.nCells == mesh.nCells && kept.nPoints == mesh.nPoints() && kept.combined == combined &&
        kept.groupFaces == groups && kept.skipped == skipped && kept.owner == mesh.owner &&
        kept.neighbour == mesh.neighbour && kept.faceOffsets == mesh.faceOffsets &&
        kept.faceVertices == mesh.faceVertices)
        return kept;
    WallCorrectionPlan& pl = keep ? kept : fresh;
    pl = WallCorrectionPlan{};
    const label nP = mesh.nPoints(), nC = mesh.nCells;
    std::vector<std::vector<label>> pointFaces(static_cast<std::size_t>(nP));
    std::vector<label> wallIndex(static_cast<std::size_t>(nP), -1);
    std::vector<char> wallPoint(static_cast<std::size_t>(nP), 0);
    for (const auto& faces : groups)
        for (label f : faces)
            for (label k = 0; k < mesh.faceSize(f); ++k) wallPoint[mesh.face(f)[k]] = 1;
    // The points of a face that is more cyclic than wall are no wall points.
    for (const auto& faces : groups)
        for (label f : faces)
            if (moreCyclic(f))
                for (label k = 0; k < mesh.faceSize(f); ++k) wallPoint[mesh.face(f)[k]] = 0;
    label nW = 0;
    for (label pt = 0; pt < nP; ++pt)
        if (wallPoint[pt]) wallIndex[pt] = nW++;
    {
        std::vector<std::vector<label>> pc(static_cast<std::size_t>(nW));
        for (label c = 0; c < nC; ++c) {
            for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                const label f = cFaces[k];
                for (label j = 0; j < mesh.faceSize(f); ++j) {
                    const label w = wallIndex[mesh.face(f)[j]];
                    if (w < 0) continue;
                    auto& v = pc[static_cast<std::size_t>(w)];
                    if (v.empty() || v.back() != c) v.push_back(c);
                }
            }
        }
        pl.wallPointCellOff.assign(static_cast<std::size_t>(nW) + 1, 0);
        for (label w = 0; w < nW; ++w)
            pl.wallPointCellOff[w + 1] = pl.wallPointCellOff[w] + static_cast<label>(pc[w].size());
        pl.wallPointCells.reserve(static_cast<std::size_t>(pl.wallPointCellOff[nW]));
        for (const auto& v : pc) pl.wallPointCells.insert(pl.wallPointCells.end(), v.begin(), v.end());
    }
    pl.groups.resize(groups.size());
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const auto& faces = groups[g];
        WallCorrectionPlan::Group& pg = pl.groups[g];
        const label n = static_cast<label>(faces.size());
        std::vector<label> points;
        for (label i = 0; i < n; ++i) {
            const label f = faces[i];
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                auto& pf = pointFaces[mesh.face(f)[k]];
                if (pf.empty()) points.push_back(mesh.face(f)[k]);
                if (pf.empty() || pf.back() != i) pf.push_back(i);
            }
        }
        pg.nbrOff.assign(static_cast<std::size_t>(n) + 1, 0);
        for (label i = 0; i < n; ++i) {
            const label f = faces[i];
            if (!moreCyclic(f)) {
                pg.nbrs.push_back(i);
                for (label k = 0; k < mesh.faceSize(f); ++k)
                    for (label j : pointFaces[mesh.face(f)[k]]) pg.nbrs.push_back(j);
            }
            pg.nbrOff[i + 1] = static_cast<label>(pg.nbrs.size());
        }
        pg.pointOff.assign(1, 0);
        for (label pt : points) {
            if (wallIndex[pt] < 0) continue;  // a point of a face more cyclic than wall only
            pg.pointWall.push_back(wallIndex[pt]);
            for (label j : pointFaces[pt]) pg.pointFaces.push_back(j);
            pg.pointOff.push_back(static_cast<label>(pg.pointFaces.size()));
        }
        for (label pt : points) pointFaces[pt].clear();
    }
    pl.groupFaces = groups;
    pl.skipped = std::move(skipped);
    pl.combined = combined;
    pl.nPoints = nP;
    pl.nCells = nC;
    if (keep) {
        pl.owner = mesh.owner;
        pl.neighbour = mesh.neighbour;
        pl.faceOffsets = mesh.faceOffsets;
        pl.faceVertices = mesh.faceVertices;
    }
    return pl;
}

WallDistance meshWaveDistances(const PolyMesh& mesh, const MeshGeometry& geom, bool correctWalls,
                               const Couplings* couplings, bool withNormals, const std::vector<scalar>* wallData,
                               scalar yPlusCutOff, const std::vector<char>* skipWallFaces, const Vec3* direction,
                               const ExtraWallSeeds* extraSeeds) {
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    const auto& C = geom.cellCentres;
    // Meshes without coupled patches, on the GPU: the ordered wave on the
    // device (wall_distance_device.hpp, the same result). The motion
    // solvers' call (no normals, no data) then keeps no per-face state here.
    const bool onDevice =
        (!couplings || couplings->nGhosts == 0) && parallel::nRanks() == 1 &&
        (!extraSeeds || extraSeeds->face.empty()) && detail::deviceWaveEnabled();
    const bool lean = onDevice && !withNormals && !wallData;
    std::vector<Vec3> CfOwn;
    if (!onDevice) CfOwn.assign(geom.faceCentres.begin(), geom.faceCentres.begin() + nF);
    const std::vector<Vec3>& Cf = onDevice ? geom.faceCentres : CfOwn;
    // OpenFOAM 13 non-conformal couples: the wave (FvFaceCellWave) also
    // crosses the stitched faces (fv faces of the nonConformalCyclic
    // patches), faces nF.. here, each a boundary face of its own side;
    // handleCyclicPatches hands a changed one's wall point to the matching
    // face on the other side (leaving relative to the one face centre and
    // entering relative to the other).
    std::vector<label> xOwner, xPartner, xPatch, xPoly;
    struct NccProc {
        label patch, first, size;  // patch, its first stitched face (after nF), count
    };
    std::vector<NccProc> nccProcs;
    // VELA_WALLDIST_NCC_ORDER=changed: the stitched faces last in each
    // cell's list and handed across in the order they changed (validation
    // only; OpenFOAM 13 orders both as its fv patches do).
    const bool fvOrder = [] {
        const char* e = std::getenv("VELA_WALLDIST_NCC_ORDER");
        return !(e && std::string(e) == "changed");
    }();
    if (couplings && !couplings->ghostOwnGeometry.empty()) {
        // The fv patch of each ghost (ghosts are grouped by patch).
        std::vector<std::pair<label, label>> starts;
        for (std::size_t pi = 0; pi < couplings->patchGhostStart.size(); ++pi)
            if (couplings->patchGhostStart[pi] >= 0) starts.push_back({couplings->patchGhostStart[pi], label(pi)});
        std::sort(starts.begin(), starts.end());
        const auto patchOfGhost = [&](label g) {
            label pi = -1;
            for (const auto& [g0, q] : starts)
                if (g0 <= g) pi = q;
            return pi;
        };
        std::map<std::pair<label, label>, label> sided;
        std::vector<std::pair<label, label>> keys;
        for (label g = 0; g < couplings->nGhosts; ++g) {
            const std::size_t gi = static_cast<std::size_t>(g);
            if (gi >= couplings->ghostOwnGeometry.size() || !couplings->ghostOwnGeometry[gi] ||
                (!couplings->ghostPlaceholder.empty() && couplings->ghostPlaceholder[gi]))
                continue;
            if (couplings->donorOffsets[gi + 1] - couplings->donorOffsets[gi] != 1) continue;
            const label df = couplings->donorFaces.empty()
                                 ? label(-1)
                                 : couplings->donorFaces[static_cast<std::size_t>(couplings->donorOffsets[gi])];
            sided[{couplings->ghostFace[gi], df}] = static_cast<label>(xOwner.size());
            keys.push_back({couplings->ghostFace[gi], df});
            xOwner.push_back(mesh.owner[couplings->ghostFace[gi]]);
            xPatch.push_back(patchOfGhost(g));
            xPoly.push_back(couplings->ghostFace[gi]);
            CfOwn.push_back(couplings->ghostCf[gi]);
        }
        xPartner.assign(xOwner.size(), -1);
        for (std::size_t k = 0; k < keys.size(); ++k) {
            const auto it = sided.find({keys[k].second, keys[k].first});
            if (keys[k].second >= 0 && it != sided.end()) xPartner[k] = nF + it->second;
        }
        // Decomposed runs: the stitched faces of the couples' processor
        // parts (nonConformalProcessorCyclic, processorCyclic patches) are
        // fv faces too, whose changes go to the neighbouring processor
        // (handleProcPatches below); face i there is face i here.
        if (!couplings->stitchedPatchSize.empty())
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const Patch& p = mesh.patches[pi];
                const label g0 = couplings->patchGhostStart[pi];
                if (p.type != "nonConformalProcessorCyclic" || g0 < 0) continue;
                const label n = couplings->stitchedPatchSize[pi];
                nccProcs.push_back({label(pi), static_cast<label>(xOwner.size()), n});
                for (label i = 0; i < n; ++i) {
                    const std::size_t gi = static_cast<std::size_t>(g0 + i);
                    xOwner.push_back(mesh.owner[couplings->ghostFace[gi]]);
                    xPatch.push_back(label(pi));
                    xPoly.push_back(couplings->ghostFace[gi]);
                    xPartner.push_back(-1);
                    CfOwn.push_back(couplings->ghostCf[gi]);
                }
            }
    }
    const label nX = static_cast<label>(xOwner.size());
    const label nT = nF + nX;
    // Extra wall seeds are faces nT.. (owned by their poly face's cell; only
    // ever changed faces of the first sweep, in no cell's face list).
    const label nE = extraSeeds ? static_cast<label>(extraSeeds->face.size()) : 0;
    const auto ownerOf = [&](label f) {
        return f < nF   ? mesh.owner[f]
               : f < nT ? xOwner[static_cast<std::size_t>(f - nF)]
                        : mesh.owner[extraSeeds->face[static_cast<std::size_t>(f - nT)]];
    };

    // Faces of each cell in OpenFOAM primitiveMesh::cells() order: the faces
    // it owns, then those it neighbours, each in face order (stitched faces
    // last).
    // Without stitched faces these depend on the topology only and are kept
    // between calls.
    std::vector<label> ownOff, ownFaces;
    if (nX > 0) {
        ownOff.assign(static_cast<std::size_t>(nC) + 1, 0);
        ownFaces.resize(static_cast<std::size_t>(nF + nIn + nX));
        for (label f = 0; f < nT; ++f) ++ownOff[ownerOf(f) + 1];
        for (label f = 0; f < nIn; ++f) ++ownOff[mesh.neighbour[f] + 1];
        for (label c = 0; c < nC; ++c) ownOff[c + 1] += ownOff[c];
        std::vector<label> fill(ownOff.begin(), ownOff.end() - 1);
        if (fvOrder) {
            // OpenFOAM 13 FvFaceCellWave::cellToFace: each poly face of the
            // cell in turn, a boundary one followed by the fv faces it
            // carries (polyBFacePatches: the stitched ones in patch, then
            // face, order).
            std::vector<label> xs(static_cast<std::size_t>(nX));
            for (label k = 0; k < nX; ++k) xs[static_cast<std::size_t>(k)] = k;
            std::stable_sort(xs.begin(), xs.end(), [&](label a, label b) {
                return xPatch[static_cast<std::size_t>(a)] < xPatch[static_cast<std::size_t>(b)];
            });
            std::vector<label> xOff(static_cast<std::size_t>(nF - nIn) + 1, 0), xList(static_cast<std::size_t>(nX));
            for (label k = 0; k < nX; ++k)
                ++xOff[static_cast<std::size_t>(xPoly[static_cast<std::size_t>(k)] - nIn) + 1];
            for (label b = 0; b < nF - nIn; ++b)
                xOff[static_cast<std::size_t>(b) + 1] += xOff[static_cast<std::size_t>(b)];
            {
                std::vector<label> xf(xOff.begin(), xOff.end() - 1);
                for (label k : xs)
                    xList[static_cast<std::size_t>(
                        xf[static_cast<std::size_t>(xPoly[static_cast<std::size_t>(k)] - nIn)]++)] = nF + k;
            }
            for (label f = 0; f < nF; ++f) {
                ownFaces[fill[mesh.owner[f]]++] = f;
                if (f >= nIn)
                    for (label j = xOff[static_cast<std::size_t>(f - nIn)];
                         j < xOff[static_cast<std::size_t>(f - nIn) + 1]; ++j)
                        ownFaces[fill[mesh.owner[f]]++] = xList[static_cast<std::size_t>(j)];
            }
            for (label f = 0; f < nIn; ++f) ownFaces[fill[mesh.neighbour[f]]++] = f;
        } else {
            for (label f = 0; f < nF; ++f) ownFaces[fill[mesh.owner[f]]++] = f;
            for (label f = 0; f < nIn; ++f) ownFaces[fill[mesh.neighbour[f]]++] = f;
            for (label f = nF; f < nT; ++f) ownFaces[fill[ownerOf(f)]++] = f;
        }
    }
    const detail::CellFaces* kept = nX > 0 ? nullptr : &detail::cellFacesOf(mesh);
    const std::vector<label>& cOff = kept ? kept->offsets : ownOff;
    const std::vector<label>& cFaces = kept ? kept->faces : ownFaces;

    // FaceCellWave of wallPoint from the centres of the wall faces.
    std::vector<WallPoint> faceInfo(static_cast<std::size_t>(lean ? 0 : nT + nE)),
        cellInfo(static_cast<std::size_t>(lean ? 0 : nC));
    std::vector<char> faceChanged(static_cast<std::size_t>(onDevice ? 0 : nT + nE), 0),
        cellChanged(static_cast<std::size_t>(onDevice ? 0 : nC), 0);
    std::vector<WallPoint> seedInfo;
    std::vector<label> changedFaces, changedCells;
    std::vector<label> wallPatches;
    // OpenFOAM v2412 cyclicACMI area fractions: a face with at most half of
    // its area as wall is "more cyclic than wall": it seeds no distance,
    // corrects no cell and takes no value across the AMI (patchWave,
    // cellDistFuncs, FaceCellWave::handleAMICyclicPatches). v1912 has no
    // such test.
    const std::vector<scalar> areaFraction = io::esiSince(2406) ? acmiAreaFractions(mesh) : std::vector<scalar>{};
    const auto moreCyclic = [&](label f) {
        if (areaFraction.empty() || f < nIn) return false;
        const scalar a = areaFraction[static_cast<std::size_t>(f - nIn)];
        return a >= 0 && a <= scalar(0.5);
    };
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (!isWallPatchType(p.type)) continue;
        wallPatches.push_back(static_cast<label>(pi));
        for (label f = p.start; f < p.start + p.size; ++f) {
            if (moreCyclic(f)) continue;
            if (skipWallFaces && (*skipWallFaces)[static_cast<std::size_t>(f)]) continue;
            WallPoint w;
            w.origin = Cf[f];
            w.distSqr = 0;
            w.normal = geom.faceAreas[f] / mag(geom.faceAreas[f]);
            if (wallData) w.data = (*wallData)[f - nIn];
            if (!lean) faceInfo[f] = w;
            if (onDevice) seedInfo.push_back(w);
            if (!onDevice) faceChanged[f] = 1;
            changedFaces.push_back(f);
        }
    }
    for (label x = 0; x < nE; ++x) {
        const std::size_t i = static_cast<std::size_t>(x), f = static_cast<std::size_t>(nT + x);
        const label pf = extraSeeds->face[i];
        faceInfo[f].origin = extraSeeds->centre[i];
        faceInfo[f].distSqr = 0;
        faceInfo[f].normal = extraSeeds->area[i] / mag(extraSeeds->area[i]);
        if (wallData) faceInfo[f].data = (*wallData)[pf - nIn];
        faceChanged[f] = 1;
        changedFaces.push_back(nT + x);
    }
    // Cyclic patches: partner patch and forward transform of each coupled
    // patch (FaceCellWave::handleCyclicPatches).
    struct CyclicPatch {
        label patch, nbr;
        const Tensor* R;  // neighbour -> this side, null for none
        label ghostStart;
        bool ami;
    };
    std::vector<CyclicPatch> cyclics;
    if (couplings) {
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            const label g0 = couplings->patchGhostStart[pi];
            const Patch& p = mesh.patches[pi];
            bool split = false;  // split cyclicAMI: kept without faces too (collective gather)
            for (const auto& s : couplings->splitAmi)
                split = split || s.patchA == static_cast<label>(pi) || s.patchB == static_cast<label>(pi);
            if (g0 < 0 || (p.size == 0 && !split)) continue;
            label nbr = -1;
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == p.coupling.neighbourPatch) nbr = static_cast<label>(q);
            if (nbr < 0) continue;
            const label t = p.size > 0 ? couplings->ghostTransform[g0] : -1;
            cyclics.push_back(
                {static_cast<label>(pi), nbr, t >= 0 ? &couplings->transforms[t] : nullptr, g0, p.type != "cyclic"});
        }
    }
    // Hands the changed faces of each cyclic's neighbour patch over to the
    // cyclic's own faces: the wall point leaves the domain relative to the
    // neighbour face centre, is rotated, and enters relative to this face.
    auto handleCyclics = [&]() {
        if (nX > 0 && fvOrder) {
            // handleCyclicPatches: each receiving patch in patch order takes
            // its neighbour patch's changed faces in that patch's face order.
            std::vector<label> recv;
            for (label k = 0; k < nX; ++k) {
                const label to = xPartner[static_cast<std::size_t>(k)];
                if (to >= 0) recv.push_back(xPatch[static_cast<std::size_t>(to - nF)]);
            }
            std::sort(recv.begin(), recv.end());
            recv.erase(std::unique(recv.begin(), recv.end()), recv.end());
            for (label rp : recv) {
                std::vector<std::pair<label, WallPoint>> sent;
                for (label k = 0; k < nX; ++k) {
                    const label f = nF + k, to = xPartner[static_cast<std::size_t>(k)];
                    if (to < 0 || !faceChanged[f] || xPatch[static_cast<std::size_t>(to - nF)] != rp) continue;
                    WallPoint w = faceInfo[f];
                    w.origin = Cf[to] + (w.origin - Cf[f]);
                    sent.emplace_back(to, w);
                }
                for (const auto& [f, w] : sent) {
                    if (faceInfo[f].sameOrigin(w)) continue;
                    if (faceInfo[f].update(Cf[f], w, yPlusCutOff) && !faceChanged[f]) {
                        faceChanged[f] = 1;
                        changedFaces.push_back(f);
                    }
                }
            }
        } else if (nX > 0) {
            std::vector<std::pair<label, WallPoint>> sent;
            for (label f : changedFaces) {
                if (f < nF || f >= nT) continue;
                const label to = xPartner[static_cast<std::size_t>(f - nF)];
                if (to < 0) continue;
                WallPoint w = faceInfo[f];
                w.origin = Cf[to] + (w.origin - Cf[f]);
                sent.emplace_back(to, w);
            }
            for (const auto& [f, w] : sent) {
                if (faceInfo[f].sameOrigin(w)) continue;
                if (faceInfo[f].update(Cf[f], w, yPlusCutOff) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
        for (const CyclicPatch& cy : cyclics) {
            if (cy.ami) continue;
            const Patch& p = mesh.patches[cy.patch];
            const Patch& nb = mesh.patches[cy.nbr];
            std::vector<std::pair<label, WallPoint>> sent;
            for (label i = 0; i < nb.size; ++i) {
                const label fn = nb.start + i;
                if (!faceChanged[fn]) continue;
                WallPoint w = faceInfo[fn];
                Vec3 rel = w.origin - Cf[fn];
                if (cy.R) rel = dot(*cy.R, rel);
                w.origin = Cf[p.start + i] + rel;
                sent.emplace_back(p.start + i, w);
            }
            for (const auto& [f, w] : sent) {
                if (faceInfo[f].sameOrigin(w)) continue;
                if (faceInfo[f].update(Cf[f], w, yPlusCutOff, direction) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
        // cyclicAMI: each face takes the nearest of the wall points of the
        // neighbour faces it overlaps, moved to this side as points (R x +
        // t, the periodic image). OpenFOAM v1912 (handleAMICyclicPatches)
        // moves them relative to the face centres instead, which is only
        // exact for one-to-one faces, and compares candidates against the
        // neighbour patch's face of the same index on one half; its wall
        // distance next to an AMI can be far from the true distance (see
        // docs/numerics.md), so it is not reproduced. Faces below
        // lowWeightCorrection take their own cell's point.
        // Split pairs (decomposed runs): the neighbour half's face points
        // are gathered from every process first (collective, in patch order
        // on every process).
        for (const CyclicPatch& cy : cyclics) {
            if (!cy.ami) continue;
            const Patch& p = mesh.patches[cy.patch];
            const Vec3 t = couplings->patchPointShift[static_cast<std::size_t>(cy.patch)];
            std::vector<std::pair<label, WallPoint>> received;
            auto take = [&](label f, WallPoint y, WallPoint& x, Vec3 image = Vec3{0, 0, 0}) {
                if (!y.valid()) return;
                y.origin = (cy.R ? dot(*cy.R, y.origin) : y.origin) + t + image;
                x.update(Cf[f], y, yPlusCutOff, direction);
            };
            const Couplings::SplitAmi* sp = nullptr;
            for (const auto& s : couplings->splitAmi)
                if (s.patchA == cy.patch || s.patchB == cy.patch) sp = &s;
            if (sp) {
                const bool isA = sp->patchA == cy.patch;
                const Patch& nb = mesh.patches[isA ? sp->patchB : sp->patchA];
                std::vector<WallPoint> local(static_cast<std::size_t>(nb.size));
                for (label i = 0; i < nb.size; ++i) local[static_cast<std::size_t>(i)] = faceInfo[nb.start + i];
                const std::vector<WallPoint> other = parallel::allGathervOf(local);
                label nA = 0;
                for (label n : sp->facesA) nA += n;
                const label me = parallel::myRank();
                const label first = isA ? 0 : sp->facesA[me];  // local position of p's first face
                for (label i = 0; i < p.size; ++i) {
                    const label f = p.start + i, q = first + i;
                    WallPoint x;
                    if (sp->ownCell[q]) {
                        x = cellInfo[mesh.owner[f]];
                    } else {
                        for (label k = sp->donorOffsets[q]; k < sp->donorOffsets[q + 1]; ++k)
                            take(f, other[static_cast<std::size_t>(sp->donorFaces[k] - (isA ? nA : 0))], x,
                                 sp->donorPointShift.empty() ? Vec3{0, 0, 0}
                                                             : sp->donorPointShift[static_cast<std::size_t>(k)]);
                    }
                    if (x.valid()) received.emplace_back(f, x);
                }
            }
            for (label i = 0; !sp && i < p.size; ++i) {
                const label g = cy.ghostStart + i;
                const label k0 = couplings->donorOffsets[g], k1 = couplings->donorOffsets[g + 1];
                const label f = p.start + i;
                WallPoint x;
                if (k1 - k0 == 1 && couplings->donorFaces[k0] < 0) {
                    x = cellInfo[mesh.owner[f]];
                } else {
                    const auto& ps = couplings->donorPointShift;
                    for (label k = k0; k < k1; ++k)
                        take(f, faceInfo[couplings->donorFaces[k]], x,
                             static_cast<std::size_t>(k) < ps.size() ? ps[static_cast<std::size_t>(k)] : Vec3{0, 0, 0});
                }
                if (x.valid()) received.emplace_back(f, x);
            }
            for (const auto& [f, w] : received) {
                if (moreCyclic(f) || faceInfo[f].sameOrigin(w)) continue;
                if (faceInfo[f].update(Cf[f], w, yPlusCutOff, direction) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
    };
    // Processor patches (decomposed runs): the changed faces go to the
    // neighbouring process, whose face i is the same face (FaceCellWave::
    // handleProcPatches; wall points are absolute, no transform).
    std::vector<parallel::ProcessorPatch> procs;
    if (couplings && !couplings->patchNeighbProc.empty()) {
        label slot = 0;
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            if (couplings->patchNeighbProc[pi] < 0) continue;
            parallel::ProcessorPatch pp;
            pp.patchi = static_cast<label>(pi);
            pp.neighbProcNo = couplings->patchNeighbProc[pi];
            pp.start = mesh.patches[pi].start;
            pp.size = mesh.patches[pi].size;
            pp.ghostStart = slot;
            if (!couplings->patchProcTag.empty()) pp.tag = couplings->patchProcTag[pi];
            slot += pp.size;
            procs.push_back(pp);
        }
    }
    // The couples' processor parts, after the processor patches: one message
    // per couple and processor pair (the couple's owner patch in the tag,
    // alike on both sides). The wall point leaves relative to the face
    // centre there and enters relative to the face centre here.
    for (const NccProc& x : nccProcs) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(x.patch)];
        label a = -1, b = -1;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
            if (mesh.patches[q].name == p.coupling.referPatch) a = static_cast<label>(q);
        if (a >= 0)
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == mesh.patches[static_cast<std::size_t>(a)].coupling.neighbourPatch)
                    b = static_cast<label>(q);
        if (a < 0 || b < 0)
            throw std::runtime_error("wall distance: patch " + p.name + ": no couple patch " + p.coupling.referPatch);
        parallel::ProcessorPatch pp;
        pp.patchi = x.patch;
        pp.neighbProcNo = p.coupling.neighbProcNo;
        pp.start = nF + x.first;
        pp.size = x.size;
        label slot = procs.empty() ? 0 : procs.back().ghostStart + procs.back().size;
        pp.ghostStart = slot;
        pp.tag = 5000 + std::min(a, b);
        procs.push_back(pp);
    }
    // Wall points from across a processorCyclic face move as for an
    // in-process cyclic: they leave relative to the neighbour's face centre,
    // are rotated, and enter relative to the own face centre (plain
    // processor faces: unchanged).
    std::vector<Vec3> rcf;
    std::vector<const Tensor*> procR(procs.size(), nullptr);
    if (!procs.empty()) {
        std::vector<Vec3> cf;
        for (const auto& p : procs)
            for (label i = 0; i < p.size; ++i) cf.push_back(Cf[p.start + i]);
        rcf = parallel::exchangeFaceVectors(procs, cf);
        for (std::size_t q = 0; q < procs.size(); ++q) {
            const auto& p = procs[q];
            if (p.size == 0) continue;
            const label t = couplings->ghostTransform[couplings->patchGhostStart[p.patchi]];
            if (t >= 0) procR[q] = &couplings->transforms[t];
        }
    }
    auto fromNeighbour = [&](std::size_t q, label i, const Vec3& origin) {
        const auto& p = procs[q];
        if (p.tag == 0) return origin;
        const std::size_t s = static_cast<std::size_t>(p.ghostStart + i);
        if (!procR[q]) return origin + (Cf[p.start + i] - rcf[s]);
        return Cf[p.start + i] + dot(*procR[q], origin - rcf[s]);
    };
    auto handleProcessors = [&]() {
        if (procs.empty()) return;
        std::vector<label> changed;
        std::vector<Vec3> origin, dist, normal;  // dist carries (distSqr, data, 0)
        for (const auto& p : procs) {
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                changed.push_back(faceChanged[f] ? 1 : 0);
                origin.push_back(faceInfo[f].origin);
                dist.push_back(Vec3{faceInfo[f].distSqr, faceInfo[f].data, 0});
                normal.push_back(faceInfo[f].normal);
            }
        }
        const std::vector<label> rChanged = parallel::exchangeFaceLabels(procs, changed);
        const std::vector<Vec3> rOrigin = parallel::exchangeFaceVectors(procs, origin);
        const std::vector<Vec3> rDist = parallel::exchangeFaceVectors(procs, dist);
        const std::vector<Vec3> rNormal =
            withNormals ? parallel::exchangeFaceVectors(procs, normal) : std::vector<Vec3>(rDist.size());
        for (std::size_t q = 0; q < procs.size(); ++q) {
            const auto& p = procs[q];
            for (label i = 0; i < p.size; ++i) {
                const std::size_t s = static_cast<std::size_t>(p.ghostStart + i);
                if (!rChanged[s]) continue;
                WallPoint w;
                w.origin = fromNeighbour(q, i, rOrigin[s]);
                w.distSqr = rDist[s].x;
                w.data = rDist[s].y;
                w.normal = rNormal[s];
                const label f = p.start + i;
                if (faceInfo[f].sameOrigin(w)) continue;
                if (faceInfo[f].update(Cf[f], w, yPlusCutOff, direction) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
    };
    // Decomposed runs stop when no process has changes left.
    const bool distributed = !procs.empty() || parallel::nRanks() > 1;
    auto anyLeft = [&](bool local) { return distributed ? parallel::any(local) : local; };
    const label maxIter = distributed ? static_cast<label>(parallel::sum(static_cast<long long>(nC))) : nC;
    detail::DeviceWaveResult r;
    if (onDevice) {
        detail::deviceMeshWave(mesh, *kept, C, Cf, geom.deviceCellCentres, geom.deviceFaceCentres, seedInfo,
                               changedFaces, yPlusCutOff, direction, maxIter, withNormals, wallData != nullptr, r);
        changedFaces.clear();
        if (!lean) {
            for (label c = 0; c < nC; ++c) {
                cellInfo[c].distSqr = r.cellDistSqr[c];
                if (withNormals) cellInfo[c].normal = r.cellNormal[c];
                if (wallData) cellInfo[c].data = r.cellData[c];
            }
            for (label f = 0; f < nF; ++f) {
                faceInfo[f].distSqr = r.faceDistSqr[f];
                if (withNormals) faceInfo[f].normal = r.faceNormal[f];
                if (wallData) faceInfo[f].data = r.faceData[f];
            }
        }
    }
    if (!onDevice) handleCyclics();
    if (!onDevice) handleProcessors();
    for (label iter = 0; iter <= maxIter && !onDevice; ++iter) {
        for (label f : changedFaces) {
            const WallPoint& info = faceInfo[f];
            const label cs[2] = {ownerOf(f), f < nIn ? mesh.neighbour[f] : label(-1)};
            for (label c : cs) {
                if (c < 0 || cellInfo[c].sameOrigin(info)) continue;
                if (cellInfo[c].update(C[c], info, yPlusCutOff, direction) && !cellChanged[c]) {
                    cellChanged[c] = 1;
                    changedCells.push_back(c);
                }
            }
            faceChanged[f] = 0;
        }
        changedFaces.clear();
        if (!anyLeft(!changedCells.empty())) break;
        for (label c : changedCells) {
            const WallPoint& info = cellInfo[c];
            for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                const label f = cFaces[k];
                if (faceInfo[f].sameOrigin(info)) continue;
                if (faceInfo[f].update(Cf[f], info, yPlusCutOff, direction) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
            cellChanged[c] = 0;
        }
        changedCells.clear();
        handleCyclics();
        handleProcessors();
        if (!anyLeft(!changedFaces.empty())) break;
    }

    WallDistance d;
    d.cells.resize(static_cast<std::size_t>(nC));
    d.boundary.resize(static_cast<std::size_t>(nF - nIn));
    // Unreached cells (no walls): OpenFOAM keeps the squared distance; use
    // GREAT instead.
    // (valid(): distSqr > -SMALL)
    const auto cellDistSqr = [&](label c) { return lean ? r.cellDistSqr[c] : cellInfo[c].distSqr; };
    const auto faceDistSqr = [&](label f) { return lean ? r.faceDistSqr[f] : faceInfo[f].distSqr; };
    for (label c = 0; c < nC; ++c) {
        const scalar q = cellDistSqr(c);
        d.cells[c] = q > -kSmall ? std::sqrt(q) : kGreat;
    }
    for (label f = nIn; f < nF; ++f) {
        const scalar q = faceDistSqr(f);
        d.boundary[f - nIn] = q > -kSmall ? std::sqrt(q) + kSmall : kGreat;
    }
    d.faces.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f) {
        const scalar q = faceDistSqr(f);
        d.faces[f] = q > -kSmall ? std::sqrt(q) : kGreat;
    }
    if (withNormals) {
        d.normals.resize(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c) d.normals[c] = cellInfo[c].normal;
        // Boundary faces: the wave's face data (OpenFOAM's patch values of
        // wallDist n; zero where the wave did not reach).
        d.boundaryNormals.resize(static_cast<std::size_t>(nF - nIn));
        for (label f = nIn; f < nF; ++f) d.boundaryNormals[f - nIn] = faceInfo[f].valid() ? faceInfo[f].normal : Vec3{};
    }
    if (wallData) {
        d.data.resize(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c) d.data[c] = cellInfo[c].data;
    }

    // correctWalls: exact distances for the cells with a face on a wall
    // (cellDistFuncs::correctBoundaryFaceCells; the last wall face of a
    // cell sets its value), then for the cells with a point on a wall
    // (correctBoundaryPointCells; the first wall point of a cell, in patch
    // point order, sets it).
    // OpenFOAM v2412's meshWave ends with y.correctBoundaryConditions(): the
    // zeroGradient non-wall, non-coupled patches hold their cells' distance
    // (seen in kOmegaSST's F2 on an inlet face beside a wall). v1912 keeps
    // the wave's face distance there. Coupled patches keep the wave's.
    const auto cellValuesOnPlainPatches = [&]() {
        if (!io::v2412Dialect() || wallData || direction) return;
        for (const Patch& p : mesh.patches) {
            if (isWallPatchType(p.type) || p.type == "empty" || p.type.find("cyclic") != std::string::npos ||
                p.type.find("processor") != std::string::npos || p.type.find("nonConformal") != std::string::npos ||
                p.type == "overset")
                continue;
            for (label f = p.start; f < p.start + p.size; ++f) d.boundary[f - nIn] = d.cells[mesh.owner[f]];
        }
    };
    if (!correctWalls) {
        cellValuesOnPlainPatches();
        return d;
    }
    // Wall face groups: one per wall patch (v1912), or all wall faces as
    // one combined patch in patch order (v2412 cellDistFuncs::
    // useCombinedWallPatch: neighbours and point faces across patches).
    std::vector<std::vector<label>> groups;
    const bool combinedWalls = io::esiSince(2412) && io::useCombinedWallPatch();
    if (combinedWalls) {
        groups.emplace_back();
        for (label pi : wallPatches) {
            const Patch& p = mesh.patches[pi];
            for (label f = p.start; f < p.start + p.size; ++f) groups.back().push_back(f);
        }
    } else {
        for (label pi : wallPatches) {
            const Patch& p = mesh.patches[pi];
            groups.emplace_back();
            for (label f = p.start; f < p.start + p.size; ++f) groups.back().push_back(f);
        }
    }
    // The face lists the correction walks depend on the topology only: kept
    // between calls on meshes without cyclicACMI (see wallCorrectionPlan).
    const WallCorrectionPlan& plan =
        wallCorrectionPlan(mesh, groups, combinedWalls, cOff, cFaces, moreCyclic, areaFraction.empty() && nX == 0);
    std::vector<char> found(static_cast<std::size_t>(nC), 0);
    std::vector<std::vector<Vec3>> ctrs(groups.size());
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const auto& faces = groups[g];
        const WallCorrectionPlan::Group& pg = plan.groups[g];
        auto& ctr = ctrs[g];
        const label n = static_cast<label>(faces.size());
        ctr.resize(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) ctr[i] = faceCentre(mesh, faces[i]);
        for (label i = 0; i < n; ++i) {
            if (pg.nbrOff[i] == pg.nbrOff[i + 1]) continue;  // more cyclic than wall
            const label f = faces[i];
            const label c = mesh.owner[f];
            scalar dist = kGreat;
            label nearest = -1;
            for (label e = pg.nbrOff[i]; e < pg.nbrOff[i + 1]; ++e) {
                const label j = pg.nbrs[e];
                const scalar dj = faceDistance(mesh, faces[j], ctr[j], C[c]);
                if (dj < dist) {
                    dist = dj;
                    // v2412 correctBoundaryCells (the combined wall patch)
                    // records the nearest face as (own index + nearest
                    // index) and reads the wave data of that MESH face: the
                    // normal and data of wall cells come from that face.
                    nearest = combinedWalls ? i + j : faces[j];
                }
            }
            d.cells[c] = dist;
            // The normal comes from the cell's first wall face (OpenFOAM
            // keeps the first nearest face it records for a cell).
            if (nearest >= nF) throw std::runtime_error("wall distance: nearest wall face index out of range");
            if (withNormals && !found[c]) d.normals[c] = faceInfo[nearest].normal;
            if (wallData && !found[c]) {
                d.data[c] = faceInfo[nearest].data;
            }
            found[c] = 1;
        }
    }
    if (!wallPatches.empty()) {
        // Cells with a wall point, in the order of the group's points (first
        // seen in face order) and of primitiveMesh::pointCells.
        for (std::size_t g = 0; g < groups.size(); ++g) {
            const auto& faces = groups[g];
            const auto& ctr = ctrs[g];
            const WallCorrectionPlan::Group& pg = plan.groups[g];
            for (std::size_t q = 0; q + 1 < pg.pointOff.size(); ++q) {
                const label w = pg.pointWall[q];
                for (label ce = plan.wallPointCellOff[w]; ce < plan.wallPointCellOff[w + 1]; ++ce) {
                    const label c = plan.wallPointCells[ce];
                    if (found[c]) continue;
                    scalar dist = kGreat;
                    label nearest = -1;
                    for (label e = pg.pointOff[q]; e < pg.pointOff[q + 1]; ++e) {
                        const label j = pg.pointFaces[e];
                        const scalar dj = faceDistance(mesh, faces[j], ctr[j], C[c]);
                        if (dj < dist) {
                            dist = dj;
                            nearest = faces[j];
                        }
                    }
                    d.cells[c] = dist;
                    if (withNormals) d.normals[c] = faceInfo[nearest].normal;
                    if (wallData) d.data[c] = faceInfo[nearest].data;
                    found[c] = 1;
                }
            }
        }
    }
    cellValuesOnPlainPatches();
    return d;
}

}  // namespace

void EddyViscosity::meshMoved() {
    // A new stitch of non-conformal couples: other cells behind the ghosts.
    if (U_.context().nGhosts() > 0) {
        nut_.updateGhosts();
        nuEff_.updateGhosts();
    }
    if (wall_.y.size() == 0) return;
    nearWallStale_ = true;
    if (!deferNearWall_) updateNearWallDistance();
    // cyclicACMI: the overlap of the moved patches, so the weights of the
    // nonOverlapPatch wall functions and the cells they constrain.
    if (wall_.faceWeight.size() > 0) updateAcmiWallWeights(wall_, polyMesh_);
}

namespace {
bool mappedWallFunctions(const WallData& w, const FvMesh& fvMesh);
}  // namespace

void EddyViscosity::updateNearWallDistance() {
    if (!nearWallStale_) return;
    nearWallStale_ = false;
    const FvMesh& fm = U_.context().mesh();
    const PolyMesh& moved = movedPolyMesh() ? *movedPolyMesh() : polyMesh_;
    // The distances depend on the centres of the wall faces' cells only
    // (both forms; OpenFOAM 13's wave correction reaches further cells but
    // keeps only the wall cells' values): unless the host geometry is
    // current anyway, only those centres come from the device.
    std::vector<Vec3> gathered;
    const std::vector<Vec3>* cc = nullptr;
    if (fm.hostGeometryCurrent()) {
        cc = &fm.hostGeometry().cellCentres;
    } else {
        if (wallOwnerNCells_ != polyMesh_.nCells || wallOwnerTopology_ != fm.topologyVersion()) {
            wallOwnerCells_.clear();
            for (const Patch& p : moved.patches) {
                if (!isWallPatchType(p.type)) continue;
                for (label f = p.start; f < p.start + p.size; ++f) wallOwnerCells_.push_back(moved.owner[f]);
            }
            std::sort(wallOwnerCells_.begin(), wallOwnerCells_.end());
            wallOwnerCells_.erase(std::unique(wallOwnerCells_.begin(), wallOwnerCells_.end()), wallOwnerCells_.end());
            wallOwnerCellsDev_.assign(wallOwnerCells_);
            wallOwnerNCells_ = polyMesh_.nCells;
            wallOwnerTopology_ = fm.topologyVersion();
        }
        const label n = static_cast<label>(wallOwnerCells_.size());
        const std::vector<Vec3> host = fm.cellCentresAt(wallOwnerCellsDev_);
        gathered.assign(static_cast<std::size_t>(polyMesh_.nCells), Vec3{});
        for (label i = 0; i < n; ++i)
            gathered[static_cast<std::size_t>(wallOwnerCells_[static_cast<std::size_t>(i)])] =
                host[static_cast<std::size_t>(i)];
        cc = &gathered;
    }
    wall_.y.assign(wall_.of13 ? foundationNearWallDistance(moved, *cc, &fm.couplings())
                              : nearWallDistance(polyMesh_, *cc));
    // cyclicACMI: the overlap of the moved patches, so the weights of the
    // nonOverlapPatch wall functions and the cells they constrain.
    if (wall_.faceWeight.size() > 0) updateAcmiWallWeights(wall_, polyMesh_);
    // OpenFOAM 13 non-conformal couples: the wall cells' stitched wall area
    // fractions of the new stitch.
    // (Also where no wall cell had stitched wall faces yet: a processor's
    // part of a couple between regions can gain its first faces with the
    // move; the distances then cover the new stitch's wall faces too.)
    if (wall_.of13 && (!wall_.cellFraction.empty() || mappedWallFunctions(wall_, fm)))
        setFoundationWallFractions(wall_, polyMesh_, U_.context().mesh(), false);
}

void EddyViscosity::acmiAreasChanged() {
    if (wall_.faceWeight.size() > 0) updateAcmiWallWeights(wall_, polyMesh_);
}

void EddyViscosity::validateMapped() {
    const std::size_t ni = nut_.internal().size(), nb = nut_.boundary().size();
    Array<scalar> cells(static_cast<label>(ni)), faces(static_cast<label>(nb));
    mem::copyBackendToBackend(cells.data(), nut_.internal().data(), sizeof(scalar) * ni);
    mem::copyBackendToBackend(faces.data(), nut_.boundary().data(), sizeof(scalar) * nb);
    validate();
    mem::copyBackendToBackend(nut_.internal().data(), cells.data(), sizeof(scalar) * ni);
    mem::copyBackendToBackend(nut_.boundary().data(), faces.data(), sizeof(scalar) * nb);
    fixNutPatchValues();
    updateNuEff();
    nutMapped_ = true;
}

std::vector<bool> fixedInternalValuePatches(const io::FieldData& data) {
    std::vector<bool> out(data.patches.size(), false);
    for (std::size_t i = 0; i < data.patches.size(); ++i) out[i] = data.patches[i].type == "fixedInternalValue";
    return out;
}

WallData makeWallData(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                      const std::vector<bool>& wallFunctionPatch, const std::vector<bool>& fixedInternalPatch,
                      bool of13) {
    WallData w;
    w.of13 = of13;
    w.wallFunctionPatches = wallFunctionPatch;
    w.y.assign(of13 ? foundationNearWallDistance(mesh, cellCentres) : nearWallDistance(mesh, cellCentres));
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
    for (std::size_t pi = 0; pi < mesh.patches.size() && pi < fixedInternalPatch.size(); ++pi) {
        if (!fixedInternalPatch[pi]) continue;
        const Patch& p = mesh.patches[pi];
        for (label i = 0; i < p.size; ++i) {
            mask[static_cast<std::size_t>(mesh.owner[p.start + i])] = 1;
            w.fixedInternalCells.push_back(mesh.owner[p.start + i]);
        }
    }
    for (scalar m : mask) w.nMaskedCells += m != 0 ? 1 : 0;
    w.nWallCells = static_cast<label>(cells.size());
    w.wallCells.assign(cells);
    w.wallOffsets.assign(offsets);
    w.wallFaces.assign(faces);
    w.wallCellMask.assign(mask);
    if (!acmiNonOverlapWeights(mesh).empty()) updateAcmiWallWeights(w, mesh);
    return w;
}

namespace {
bool mappedWallFunctions(const WallData& w, const FvMesh& fvMesh) {
    const auto& patches = fvMesh.patches();
    for (std::size_t pi = 0; pi < patches.size() && pi < w.wallFunctionPatches.size(); ++pi)
        if (w.wallFunctionPatches[pi] && patches[pi].type == "nonConformalMappedWall") return true;
    return false;
}

// OpenFOAM 13 couples between regions (nonConformalMappedWall): wall faces
// that only the FvMesh has (after its poly boundary faces). The wall cells
// and their faces again, in patch then face order, the mapped faces'
// distances those of their original faces' cells.
void addMappedWallFaces(WallData& w, const PolyMesh& mesh, const FvMesh& fvMesh) {
    const auto& patches = fvMesh.patches();
    const label nIF = fvMesh.nInternalFaces(), nB = fvMesh.nFaces() - nIF;
    const label nPolyIn = mesh.nInternalFaces();
    const std::vector<label>& polyFace = fvMesh.polyFaces();
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
    for (std::size_t pi = 0; pi < patches.size() && pi < w.wallFunctionPatches.size(); ++pi) {
        if (!w.wallFunctionPatches[pi]) continue;
        const Patch& p = patches[pi];
        const label n = p.type == "nonConformalMappedWall" ? fvMesh.writtenPatchSize(static_cast<label>(pi)) : p.size;
        for (label i = 0; i < n; ++i) {
            const label f = p.start + i;
            cellFaces[static_cast<std::size_t>(mesh.owner[polyFace[static_cast<std::size_t>(f)]])].push_back(f - nIF);
        }
    }
    std::vector<label> cells, offsets{0}, faces;
    std::vector<scalar> mask(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c = 0; c < mesh.nCells; ++c) {
        if (cellFaces[static_cast<std::size_t>(c)].empty()) continue;
        cells.push_back(c);
        faces.insert(faces.end(), cellFaces[static_cast<std::size_t>(c)].begin(),
                     cellFaces[static_cast<std::size_t>(c)].end());
        offsets.push_back(static_cast<label>(faces.size()));
        mask[static_cast<std::size_t>(c)] = 1;
    }
    for (label c : w.fixedInternalCells) mask[static_cast<std::size_t>(c)] = 1;
    w.nMaskedCells = 0;
    for (scalar m : mask) w.nMaskedCells += m != 0 ? 1 : 0;
    w.nWallCells = static_cast<label>(cells.size());
    w.wallCells.assign(cells);
    w.wallOffsets.assign(offsets);
    w.wallFaces.assign(faces);
    w.wallCellMask.assign(mask);
    // The per-face arrays over the FvMesh's boundary faces.
    const auto extend = [&](Array<scalar>& a, bool fromOriginal, scalar fill) {
        if (a.size() == 0 || a.size() == nB) return;
        std::vector<scalar> h = a.toHost();
        const std::size_t nPolyB = h.size();
        h.resize(static_cast<std::size_t>(nB), fill);
        if (fromOriginal)
            for (label b = static_cast<label>(nPolyB); b < nB; ++b) {
                const label pf = polyFace[static_cast<std::size_t>(nIF + b)] - nPolyIn;
                if (pf >= 0 && pf < static_cast<label>(nPolyB))
                    h[static_cast<std::size_t>(b)] = h[static_cast<std::size_t>(pf)];
            }
        a.assign(h);
    };
    extend(w.y, true, scalar(0));
    extend(w.lowRe, true, scalar(0));
    extend(w.faceWeight, false, scalar(1));
}
}  // namespace

void setFoundationWallFractions(WallData& w, const PolyMesh& mesh, const FvMesh& fvMesh, bool wallDistance) {
    // Only what is read (the stitch, the cell centres, the wall faces'
    // areas): a moved mesh's whole geometry stays on the device.
    const ncc::StitchResult* stitch = fvMesh.stitchResult();
    if (!stitch) return;
    if (wallDistance) w.y.assign(foundationNearWallDistance(mesh, fvMesh.cellCentresHost(), &fvMesh.couplings()));
    if (mappedWallFunctions(w, fvMesh)) addMappedWallFaces(w, mesh, fvMesh);
    if (w.nWallCells == 0) return;
    // OpenFOAM 13's wallCellWallFunctionFvPatchScalarField: the wall cells'
    // fv wall area (stitched faces) over their poly wall area.
    std::unordered_map<label, double> polyArea;
    for (std::size_t i = 0; i < stitch->changedFaces.size(); ++i)
        polyArea[stitch->changedFaces[i]] = stitch->changedPolyMagArea[i];
    const std::vector<label> cells = w.wallCells.toHost(), offsets = w.wallOffsets.toHost(),
                             faces = w.wallFaces.toHost();
    label bLo = 0, bHi = 0;  // the wall faces' boundary range
    if (!faces.empty()) {
        bLo = *std::min_element(faces.begin(), faces.end());
        bHi = *std::max_element(faces.begin(), faces.end()) + 1;
    }
    const std::vector<Vec3> wallSf = fvMesh.faceAreasAt(fvMesh.nInternalFaces() + bLo, bHi - bLo);
    constexpr double tol = 0.1;
    std::vector<scalar> frac(cells.size());
    std::vector<scalar> mask(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c : w.fixedInternalCells) mask[static_cast<std::size_t>(c)] = 1;
    const std::vector<label>& polyFace = fvMesh.polyFaces();
    std::vector<label> counted;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        double sw = 0, wa = 0;
        counted.clear();
        for (label k = offsets[i]; k < offsets[i + 1]; ++k) {
            const label b = faces[static_cast<std::size_t>(k)];
            const label f = fvMesh.nInternalFaces() + b;
            const double a = double(mag(wallSf[static_cast<std::size_t>(b - bLo)]));
            sw += a;
            // The poly wall area counts each poly face once (a face of a
            // couple between regions is part of its original face).
            const label pf = polyFace[static_cast<std::size_t>(f)];
            if (std::find(counted.begin(), counted.end(), pf) != counted.end()) continue;
            counted.push_back(pf);
            const auto it = polyArea.find(pf);
            wa += it == polyArea.end() ? a : it->second;
        }
        frac[i] = scalar(std::max((sw / wa - tol) / (1 - tol), 0.0));
        mask[static_cast<std::size_t>(cells[i])] = frac[i];
    }
    w.cellFraction.assign(frac);
    w.fractionMask.assign(mask);
    w.wallCellValue.assign(std::vector<scalar>(static_cast<std::size_t>(mesh.nCells), scalar(0)));
}

void updateAcmiWallWeights(WallData& w, const PolyMesh& mesh) {
    const std::vector<scalar> fw = acmiNonOverlapWeights(mesh);
    if (fw.empty()) return;
    // A wall cell is constrained only through a face that acts.
    const std::vector<label> cells = w.wallCells.toHost(), offsets = w.wallOffsets.toHost(),
                             faces = w.wallFaces.toHost();
    std::vector<scalar> mask(static_cast<std::size_t>(mesh.nCells), 0);
    for (std::size_t i = 0; i < cells.size(); ++i)
        for (label k = offsets[i]; k < offsets[i + 1]; ++k)
            if (wallFunctionWeightTolerance < fw[static_cast<std::size_t>(faces[static_cast<std::size_t>(k)])])
                mask[static_cast<std::size_t>(cells[i])] = 1;
    for (label c : w.fixedInternalCells) mask[static_cast<std::size_t>(c)] = 1;
    w.nMaskedCells = 0;
    for (scalar m : mask) w.nMaskedCells += m != 0 ? 1 : 0;
    w.faceWeight.assign(fw);
    w.wallCellMask.assign(mask);
}

void foundationCorrectWallDistance(const PolyMesh& mesh, const MeshGeometry& geom, label nCorrections, WallDistance& d,
                                   const Couplings* ncc, const std::vector<char>* skipWallFaces,
                                   const std::vector<scalar>* wallData, scalar yPlusCutOff,
                                   const ExtraWallSeeds* extraSeeds) {
    if (nCorrections <= 0) return;
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    const auto& C = geom.cellCentres;
    // OpenFOAM 13 non-conformal couples: the wave also crosses the stitched
    // faces (fv faces of the nonConformalCyclic patches), faces nF.. here,
    // from the patch cell to the cell across, at the stitched face centre.
    std::vector<Vec3> Cf(geom.faceCentres.begin(), geom.faceCentres.begin() + nF);
    // Each stitched face is a boundary face of its own side only (its
    // patch's fv face); FaceCellWave::handleCyclicPatches then hands the
    // info of the faces changed on one side to the matching face on the
    // other side, where it must again beat the face's own info.
    std::vector<label> xOwner, xPartner;
    std::vector<std::pair<label, label>> nccProcFirst;  // couple processor patch, its first stitched face (after nF)
    if (ncc && !ncc->ghostOwnGeometry.empty()) {
        std::map<std::pair<label, label>, label> sided;
        std::vector<std::pair<label, label>> keys;
        for (label g = 0; g < ncc->nGhosts; ++g) {
            const std::size_t gi = static_cast<std::size_t>(g);
            // (The ghosts after the stitched ones, such as other processors'
            // cells of a split couple, have no entry.)
            if (gi >= ncc->ghostOwnGeometry.size() || !ncc->ghostOwnGeometry[gi] ||
                (!ncc->ghostPlaceholder.empty() && ncc->ghostPlaceholder[gi]))
                continue;
            if (ncc->donorOffsets[gi + 1] - ncc->donorOffsets[gi] != 1) continue;
            const label df =
                ncc->donorFaces.empty() ? label(-1) : ncc->donorFaces[static_cast<std::size_t>(ncc->donorOffsets[gi])];
            sided[{ncc->ghostFace[gi], df}] = static_cast<label>(xOwner.size());
            keys.push_back({ncc->ghostFace[gi], df});
            xOwner.push_back(mesh.owner[ncc->ghostFace[gi]]);
            Cf.push_back(ncc->ghostCf[gi]);
        }
        xPartner.assign(xOwner.size(), -1);
        for (std::size_t k = 0; k < keys.size(); ++k) {
            const auto it = sided.find({keys[k].second, keys[k].first});
            if (keys[k].second >= 0 && it != sided.end()) xPartner[k] = nF + it->second;
        }
        // Decomposed runs: the stitched faces of the couples' processor parts
        // (nonConformalProcessorCyclic), handed to the neighbouring processor
        // below as processor faces (face i there is face i here).
        if (!ncc->stitchedPatchSize.empty())
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                const label g0 = ncc->patchGhostStart[pi];
                if (mesh.patches[pi].type != "nonConformalProcessorCyclic" || g0 < 0) continue;
                const label n = ncc->stitchedPatchSize[pi];
                nccProcFirst.push_back({label(pi), static_cast<label>(xOwner.size())});
                for (label i = 0; i < n; ++i) {
                    const std::size_t gi = static_cast<std::size_t>(g0 + i);
                    xOwner.push_back(mesh.owner[ncc->ghostFace[gi]]);
                    xPartner.push_back(-1);
                    Cf.push_back(ncc->ghostCf[gi]);
                }
            }
    }
    const label nX = static_cast<label>(xOwner.size());
    const label nT = nF + nX;
    const auto own = [&](label f) { return f < nF ? mesh.owner[f] : xOwner[static_cast<std::size_t>(f - nF)]; };
    const auto nbr = [&](label f) { return f < nIn ? mesh.neighbour[f] : label(-1); };
    std::vector<label> cOff(static_cast<std::size_t>(nC) + 1, 0), cFaces(static_cast<std::size_t>(nF + nIn + nX));
    for (label f = 0; f < nT; ++f) {
        ++cOff[own(f) + 1];
        if (nbr(f) >= 0) ++cOff[nbr(f) + 1];
    }
    for (label c = 0; c < nC; ++c) cOff[c + 1] += cOff[c];
    {
        std::vector<label> fill(cOff.begin(), cOff.end() - 1);
        for (label f = 0; f < nF; ++f) cFaces[fill[mesh.owner[f]]++] = f;
        for (label f = 0; f < nIn; ++f) cFaces[fill[mesh.neighbour[f]]++] = f;
        for (label f = nF; f < nT; ++f) cFaces[fill[own(f)]++] = f;
    }
    // wallFace: the nearest wall face found so far (-1: none) and the
    // squared distance to its polygon (face::nearestPoint, fan triangles
    // around the face centre).
    struct Info {
        label wall = -1;
        scalar distSqr = -kGreat;
        bool valid() const { return distSqr > -kSmall; }
    };
    std::vector<Info> faceInfo(static_cast<std::size_t>(nT)), cellInfo(static_cast<std::size_t>(nC));
    std::vector<char> faceChanged(static_cast<std::size_t>(nT), 0), cellChanged(static_cast<std::size_t>(nC), 0);
    std::vector<label> changedFaces, changedCells;
    // The wall polygons fan about their own (poly) centre.
    std::vector<Vec3> fanCf;
    if (extraSeeds && !extraSeeds->changedFace.empty()) {
        fanCf.assign(Cf.begin(), Cf.begin() + nF);
        for (std::size_t i = 0; i < extraSeeds->changedFace.size(); ++i)
            fanCf[static_cast<std::size_t>(extraSeeds->changedFace[i])] = extraSeeds->polyCentre[i];
    }
    const std::vector<Vec3>& fanC = fanCf.empty() ? Cf : fanCf;
    // Wall faces of other processors (decomposed runs: FaceCellWave's
    // handleProcPatches carries the wall polygon across, wallFace's points),
    // numbered nT.. here, one per (processor, face).
    struct RemoteWall {
        std::vector<Vec3> pts;
        Vec3 ctr, area;
        int rank;
        label face;
        scalar data = 0;  // the wall face's y* (WallLocationYPlus)
    };
    std::vector<RemoteWall> remote;
    std::map<std::pair<int, label>, label> remoteId;
    const auto wallDistanceTo = [&](label wall, const Vec3& pt) {
        if (wall < nT) return faceDistance(mesh, wall, fanC[wall], pt);
        const RemoteWall& r = remote[static_cast<std::size_t>(wall - nT)];
        const std::size_t n = r.pts.size();
        if (n == 3) return mag(pt - closestPointOnTriangle(pt, r.pts[0], r.pts[1], r.pts[2]));
        scalar best = 1e300;
        for (std::size_t i = 0; i < n; ++i)
            best = std::min(best, mag(pt - closestPointOnTriangle(pt, r.pts[i], r.pts[(i + 1) % n], r.ctr)));
        return best;
    };
    auto update = [&](Info& x, const Vec3& pt, const Info& w) {
        const scalar dd = wallDistanceTo(w.wall, pt);
        const scalar dist2 = dd * dd;
        if (x.valid()) {
            const scalar diff = x.distSqr - dist2;
            if (diff < 0) return false;
            if (diff < kSmall || (x.distSqr > kSmall && diff / x.distSqr < scalar(0.01))) return false;
        }
        // WallLocationYPlus::update: no change where y/y* reaches the cut-off.
        // (A wall face of another processor carries its own y*.)
        if (wallData && yPlusCutOff > 0 && (w.wall < nF || w.wall >= nT) &&
            dd / (w.wall < nF ? (*wallData)[static_cast<std::size_t>(w.wall - nIn)]
                              : remote[static_cast<std::size_t>(w.wall - nT)].data) >=
                yPlusCutOff)
            return false;
        x.distSqr = dist2;
        x.wall = w.wall;
        return true;
    };
    for (const Patch& p : mesh.patches) {
        if (!isWallPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            if (skipWallFaces && (*skipWallFaces)[static_cast<std::size_t>(f)]) continue;
            faceInfo[f] = {f, 0};
            faceChanged[f] = 1;
            changedFaces.push_back(f);
        }
    }
    // Extra seeds: a wall polygon seeded again changes nothing; a skipped
    // one enters at its first piece.
    if (extraSeeds)
        for (label f : extraSeeds->face) {
            if (faceChanged[static_cast<std::size_t>(f)]) continue;
            faceInfo[f] = {f, 0};
            faceChanged[f] = 1;
            changedFaces.push_back(f);
        }
    // Processor faces (decomposed runs): the processor patches' faces and
    // the couples' processor parts' stitched faces, face i of a patch being
    // face i of its partner on the neighbouring processor.
    struct ProcFaces {
        int nbrRank, tag;
        std::vector<label> faces;   // wave faces
        const Tensor* R = nullptr;  // processorCyclic rotation (neighbour -> here)
        bool shift = false;         // points move with the face centres
        std::vector<Vec3> nbrCf;
    };
    std::vector<ProcFaces> procs;
    if (ncc && !ncc->patchNeighbProc.empty())
        for (std::size_t pi = 0; pi < mesh.patches.size() && pi < ncc->patchNeighbProc.size(); ++pi) {
            if (ncc->patchNeighbProc[pi] < 0) continue;
            const Patch& p = mesh.patches[pi];
            ProcFaces q;
            q.nbrRank = ncc->patchNeighbProc[pi];
            q.tag = ncc->patchProcTag.empty() ? 0 : ncc->patchProcTag[pi];
            for (label i = 0; i < p.size; ++i) q.faces.push_back(p.start + i);
            if (q.tag != 0 && p.size > 0) {
                q.shift = true;
                const label t = ncc->ghostTransform[static_cast<std::size_t>(ncc->patchGhostStart[pi])];
                if (t >= 0) q.R = &ncc->transforms[static_cast<std::size_t>(t)];
            }
            procs.push_back(std::move(q));
        }
    for (const auto& [pi, first] : nccProcFirst) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        label a = -1, b = -1;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
            if (mesh.patches[q].name == p.coupling.referPatch) a = static_cast<label>(q);
        if (a >= 0)
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == mesh.patches[static_cast<std::size_t>(a)].coupling.neighbourPatch)
                    b = static_cast<label>(q);
        if (a < 0 || b < 0)
            throw std::runtime_error("wall distance: patch " + p.name + ": no couple patch " + p.coupling.referPatch);
        ProcFaces q;
        q.nbrRank = p.coupling.neighbProcNo;
        q.tag = 1000 + std::min(a, b);
        const label n = ncc->stitchedPatchSize[static_cast<std::size_t>(pi)];
        for (label i = 0; i < n; ++i) q.faces.push_back(nF + first + i);
        q.shift = true;
        if (n > 0) {
            const label t =
                ncc->ghostTransform[static_cast<std::size_t>(ncc->patchGhostStart[static_cast<std::size_t>(pi)])];
            if (t >= 0) q.R = &ncc->transforms[static_cast<std::size_t>(t)];
        }
        procs.push_back(std::move(q));
    }
    const bool distributed = !procs.empty() || parallel::nRanks() > 1;
    constexpr int kTagBase = 26000;
    if (!procs.empty()) {
        parallel::Exchange ex;
        std::vector<std::vector<Vec3>> mine(procs.size());
        for (std::size_t k = 0; k < procs.size(); ++k) {
            ProcFaces& q = procs[k];
            if (q.faces.empty()) continue;
            for (label f : q.faces) mine[k].push_back(Cf[static_cast<std::size_t>(f)]);
            q.nbrCf.resize(q.faces.size());
            ex.receive(q.nbrRank, kTagBase + 2 * q.tag, q.nbrCf.data(), sizeof(Vec3) * q.faces.size());
            ex.send(q.nbrRank, kTagBase + 2 * q.tag, mine[k].data(), sizeof(Vec3) * q.faces.size());
        }
        ex.waitAll();
    }
    const int me = parallel::myRank();
    // FaceCellWave::handleProcPatches: the changed faces' wall polygons go
    // to the neighbouring processor, where each face takes the nearer one.
    // VELA_WALLDIST_PROCESSOR_WALLS=0: no wall polygons from other processors
    // (validation only).
    const bool procWalls = [] {
        const char* e = std::getenv("VELA_WALLDIST_PROCESSOR_WALLS");
        return !(e && std::string(e) == "0");
    }();
    auto handleProcessors = [&]() {
        if (procs.empty() || !procWalls) return;
        struct Head {
            label changed, rank, face, nPts;
            scalar distSqr, data;
        };
        std::vector<std::vector<Head>> sendH(procs.size()), recvH(procs.size());
        std::vector<std::vector<Vec3>> sendP(procs.size()), recvP(procs.size());
        for (std::size_t k = 0; k < procs.size(); ++k) {
            const ProcFaces& q = procs[k];
            for (label f : q.faces) {
                const Info& x = faceInfo[static_cast<std::size_t>(f)];
                Head h{0, -1, -1, 0, x.distSqr, 0};
                if (faceChanged[static_cast<std::size_t>(f)] && x.valid()) {
                    h.changed = 1;
                    if (x.wall < nT) {
                        h.rank = me;
                        h.face = x.wall;
                        const label n = mesh.faceSize(x.wall);
                        const label* fv = mesh.face(x.wall);
                        h.nPts = n + 1;
                        if (wallData && x.wall < nF) h.data = (*wallData)[static_cast<std::size_t>(x.wall - nIn)];
                        sendP[k].push_back(fanC[static_cast<std::size_t>(x.wall)]);
                        for (label j = 0; j < n; ++j) sendP[k].push_back(mesh.points[fv[j]]);
                    } else {
                        const RemoteWall& r = remote[static_cast<std::size_t>(x.wall - nT)];
                        h.rank = r.rank;
                        h.face = r.face;
                        h.nPts = static_cast<label>(r.pts.size()) + 1;
                        h.data = r.data;
                        sendP[k].push_back(r.ctr);
                        for (const Vec3& v : r.pts) sendP[k].push_back(v);
                    }
                }
                sendH[k].push_back(h);
            }
        }
        {
            parallel::Exchange ex;
            for (std::size_t k = 0; k < procs.size(); ++k) {
                const ProcFaces& q = procs[k];
                if (q.faces.empty()) continue;
                recvH[k].resize(q.faces.size());
                ex.receive(q.nbrRank, kTagBase + 2 * q.tag, recvH[k].data(), sizeof(Head) * q.faces.size());
                ex.send(q.nbrRank, kTagBase + 2 * q.tag, sendH[k].data(), sizeof(Head) * q.faces.size());
            }
            ex.waitAll();
        }
        {
            parallel::Exchange ex;
            for (std::size_t k = 0; k < procs.size(); ++k) {
                const ProcFaces& q = procs[k];
                if (q.faces.empty()) continue;
                std::size_t n = 0;
                for (const Head& h : recvH[k]) n += h.changed ? static_cast<std::size_t>(h.nPts) : 0;
                recvP[k].resize(n);
                if (n > 0) ex.receive(q.nbrRank, kTagBase + 2 * q.tag + 1, recvP[k].data(), sizeof(Vec3) * n);
                if (!sendP[k].empty())
                    ex.send(q.nbrRank, kTagBase + 2 * q.tag + 1, sendP[k].data(), sizeof(Vec3) * sendP[k].size());
            }
            ex.waitAll();
        }
        for (std::size_t k = 0; k < procs.size(); ++k) {
            const ProcFaces& q = procs[k];
            std::size_t at = 0;
            for (std::size_t i = 0; i < q.faces.size(); ++i) {
                const Head& h = recvH[k][i];
                if (!h.changed) continue;
                const std::size_t n = static_cast<std::size_t>(h.nPts);
                const label f = q.faces[i];
                // leaveDomain/enterDomain: relative to the face centre there,
                // rotated, relative to the face centre here.
                const auto moved = [&](const Vec3& v) {
                    if (!q.shift) return v;
                    const Vec3 r = v - q.nbrCf[i];
                    return Cf[static_cast<std::size_t>(f)] + (q.R ? dot(*q.R, r) : r);
                };
                label id;
                if (h.rank == me && !q.shift) {
                    id = h.face;
                } else {
                    const auto it = remoteId.find({h.rank, h.face});
                    if (it != remoteId.end()) {
                        id = it->second;
                    } else {
                        RemoteWall r;
                        r.rank = h.rank;
                        r.face = h.face;
                        r.data = h.data;
                        r.ctr = moved(recvP[k][at]);
                        for (std::size_t j = 1; j < n; ++j) r.pts.push_back(moved(recvP[k][at + j]));
                        r.area = Vec3{0, 0, 0};
                        for (std::size_t j = 0; j < r.pts.size(); ++j)
                            r.area += scalar(0.5) * cross(r.pts[j] - r.ctr, r.pts[(j + 1) % r.pts.size()] - r.ctr);
                        id = nT + static_cast<label>(remote.size());
                        remoteId[{h.rank, h.face}] = id;
                        remote.push_back(std::move(r));
                    }
                }
                at += n;
                const Info w{id, h.distSqr};
                if (faceInfo[static_cast<std::size_t>(f)].wall == id) continue;
                if (update(faceInfo[static_cast<std::size_t>(f)], Cf[static_cast<std::size_t>(f)], w) &&
                    !faceChanged[static_cast<std::size_t>(f)]) {
                    faceChanged[static_cast<std::size_t>(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
    };
    auto faceToCell = [&]() {
        for (label f : changedFaces) {
            const Info info = faceInfo[f];
            const label cs[2] = {own(f), nbr(f)};
            for (label c : cs) {
                if (c < 0 || cellInfo[c].wall == info.wall) continue;
                if (update(cellInfo[c], C[c], info) && !cellChanged[c]) {
                    cellChanged[c] = 1;
                    changedCells.push_back(c);
                }
            }
            faceChanged[f] = 0;
        }
        changedFaces.clear();
        return distributed ? parallel::any(!changedCells.empty()) : !changedCells.empty();
    };
    auto cellToFace = [&]() {
        for (label c : changedCells) {
            const Info info = cellInfo[c];
            for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                const label f = cFaces[k];
                if (faceInfo[f].wall == info.wall) continue;
                if (update(faceInfo[f], Cf[f], info) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
            cellChanged[c] = 0;
        }
        changedCells.clear();
        if (nX > 0) {
            std::vector<std::pair<label, Info>> sent;
            for (label f : changedFaces)
                if (f >= nF && xPartner[static_cast<std::size_t>(f - nF)] >= 0)
                    sent.push_back({xPartner[static_cast<std::size_t>(f - nF)], faceInfo[f]});
            for (const auto& [f, info] : sent) {
                if (faceInfo[f].wall == info.wall) continue;
                if (update(faceInfo[f], Cf[f], info) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
        handleProcessors();
        return distributed ? parallel::any(!changedFaces.empty()) : !changedFaces.empty();
    };
    // iterate(nCorrections - 1), then faceToCell.
    for (label iter = 0; iter < nCorrections - 1;) {
        if (!faceToCell()) break;
        if (!cellToFace()) break;
        ++iter;
    }
    faceToCell();
    for (label c = 0; c < nC; ++c)
        if (cellInfo[c].valid()) d.cells[c] = std::sqrt(cellInfo[c].distSqr);
    // The wall normal travels with the nearest wall face (WallLocationData
    // of the face wave): the cells it reached take that face's unit normal.
    if (d.normals.size() == static_cast<std::size_t>(nC)) {
        for (label c = 0; c < nC; ++c) {
            if (cellInfo[c].valid() && cellInfo[c].wall < nF) {
                const Vec3& a = geom.faceAreas[static_cast<std::size_t>(cellInfo[c].wall)];
                d.normals[c] = a / mag(a);
            } else if (cellInfo[c].valid() && cellInfo[c].wall >= nT) {
                const Vec3& a = remote[static_cast<std::size_t>(cellInfo[c].wall - nT)].area;
                d.normals[c] = a / mag(a);
            }
        }
    }
    if (wallData && d.data.size() == static_cast<std::size_t>(nC))
        for (label c = 0; c < nC; ++c)
            if (cellInfo[c].valid() && cellInfo[c].wall < nF)
                d.data[c] = (*wallData)[static_cast<std::size_t>(cellInfo[c].wall - nIn)];
    // OpenFOAM 13/14 add small (DBL_EPSILON; v1912 SMALL) to the face
    // distances: the wall faces' y is small, which models such as
    // LienCubicKE's fMu see.
    const scalar faceSmall = sizeof(scalar) == 8 ? std::numeric_limits<scalar>::epsilon() : kSmall;
    for (label f = nIn; f < nF; ++f)
        if (faceInfo[f].valid()) d.boundary[f - nIn] = std::sqrt(faceInfo[f].distSqr) + faceSmall;
    // y.correctBoundaryConditions(): the non-wall patches are zeroGradient,
    // so they take their cells' distance (coupled patches keep the wave's).
    for (const Patch& p : mesh.patches) {
        if (isWallPatchType(p.type) || p.type.find("cyclic") != std::string::npos ||
            p.type.find("processor") != std::string::npos)
            continue;
        for (label f = p.start; f < p.start + p.size; ++f) d.boundary[f - nIn] = d.cells[mesh.owner[f]];
    }
}

std::vector<scalar> foundationNearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                                               const Couplings* ncc) {
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    MeshGeometry g;
    g.cellCentres = cellCentres;
    g.faceCentres.resize(static_cast<std::size_t>(nF));
    g.faceAreas.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f) faceCentreAndArea(mesh, f, g.faceCentres[f], g.faceAreas[f]);
    WallDistance d;
    d.cells.assign(static_cast<std::size_t>(nC), kGreat);
    d.boundary.assign(static_cast<std::size_t>(nF - nIn), kGreat);
    foundationCorrectWallDistance(mesh, g, 2, d, ncc);
    std::vector<scalar> y(static_cast<std::size_t>(nF - nIn), 0);
    for (const Patch& p : mesh.patches) {
        if (!isWallPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) y[f - nIn] = d.cells[mesh.owner[f]];
    }
    return y;
}

#ifndef VELA_SINGLE_PRECISION
WallDistance exactWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres, bool withNormals) {
    // patchDistMethods::exact (serial): the wall patches' faces triangulated
    // by face::triangles (patches in index order), the locally numbered
    // surface searched through triSurfaceSearch's octree for each cell
    // centre's nearest point; y = its distance. Wall faces keep SMALL
    // (fixedValue), other boundary faces their cell's value (zeroGradient).
    namespace ut = vela::utilities;
    const label nIn = mesh.nInternalFaces(), nF = mesh.nFaces();
    std::vector<ut::PPoint> pp(mesh.points.size());
    for (std::size_t i = 0; i < pp.size(); ++i) pp[i] = {mesh.points[i].x, mesh.points[i].y, mesh.points[i].z};
    std::vector<std::array<label, 3>> tris;
    std::vector<char> isWallFace(static_cast<std::size_t>(nF), 0);
    for (const Patch& p : mesh.patches) {
        if (!isWallPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            isWallFace[static_cast<std::size_t>(f)] = 1;
            const label* v = mesh.face(f);
            ut::faceTriangles(std::vector<label>(v, v + mesh.faceSize(f)), pp, tris);
        }
    }
    // Local point numbering (first use in triangle order).
    std::vector<label> local(mesh.points.size(), -1);
    std::vector<Vec3> lp;
    std::vector<std::array<label, 3>> lt(tris.size());
    for (std::size_t t = 0; t < tris.size(); ++t)
        for (int k = 0; k < 3; ++k) {
            label& l = local[static_cast<std::size_t>(tris[t][static_cast<std::size_t>(k)])];
            if (l < 0) {
                l = static_cast<label>(lp.size());
                lp.push_back(mesh.points[static_cast<std::size_t>(tris[t][static_cast<std::size_t>(k)])]);
            }
            lt[t][static_cast<std::size_t>(k)] = l;
        }
    WallDistance d;
    const std::size_t nC = cellCentres.size();
    d.cells.assign(nC, scalar(0));
    if (withNormals) d.normals.assign(nC, Vec3{0, 0, 0});
    if (!lt.empty()) {
        ut::octree::Tree tree;
        tree.build(
            ut::octree::searchDomain(lp), static_cast<label>(lt.size()),
            [&](label t, const ut::octree::Box& b) {
                const auto& f = lt[static_cast<std::size_t>(t)];
                return ut::trigeom::triOverlapsBox(lp[static_cast<std::size_t>(f[0])],
                                                   lp[static_cast<std::size_t>(f[1])],
                                                   lp[static_cast<std::size_t>(f[2])], b);
            },
            10);
        const double great = 1e15;
        for (std::size_t c = 0; c < nC; ++c) {
            Vec3 best{};
            const Vec3 cc = cellCentres[c];
            const label idx = tree.findNearest(
                cc, great * great, [&](const std::vector<label>& ids, const Vec3& smp, double& bestD, label& bi) {
                    for (label ti : ids) {
                        const auto& f = lt[static_cast<std::size_t>(ti)];
                        const Vec3 np = ut::trigeom::triNearest(lp[static_cast<std::size_t>(f[0])],
                                                                lp[static_cast<std::size_t>(f[1])],
                                                                lp[static_cast<std::size_t>(f[2])], smp);
                        const double dist = mag(np - smp);
                        const double d2 = dist * dist;
                        if (d2 < bestD) {
                            bestD = d2;
                            bi = ti;
                            best = np;
                        }
                    }
                });
            // (point::dist: mag(cc - nearest))
            if (idx >= 0) d.cells[c] = mag(best - cc);
            if (idx >= 0 && withNormals) {
                // triangle::unitNormal: 0.5 (b - a) ^ (c - a), normalised
                // (zero below VSMALL).
                const auto& f = lt[static_cast<std::size_t>(idx)];
                const Vec3& a = lp[static_cast<std::size_t>(f[0])];
                const Vec3 n =
                    scalar(0.5) * cross(lp[static_cast<std::size_t>(f[1])] - a, lp[static_cast<std::size_t>(f[2])] - a);
                const scalar mn = mag(n);
                d.normals[c] = mn > scalar(1e-300) ? n / mn : Vec3{0, 0, 0};
            }
        }
    }
    d.boundary.assign(static_cast<std::size_t>(nF - nIn), scalar(0));
    for (label f = nIn; f < nF; ++f)
        d.boundary[static_cast<std::size_t>(f - nIn)] =
            isWallFace[static_cast<std::size_t>(f)] ? scalar(1e-15) : d.cells[static_cast<std::size_t>(mesh.owner[f])];
    if (withNormals) {
        // wallDist n: the wall faces' unit normals (fixedValue), the cell
        // value elsewhere (zeroGradient).
        d.boundaryNormals.assign(static_cast<std::size_t>(nF - nIn), Vec3{});
        for (label f = nIn; f < nF; ++f) {
            Vec3 n;
            if (isWallFace[static_cast<std::size_t>(f)]) {
                Vec3 fc, fa;
                faceCentreAndArea(mesh, f, fc, fa);
                const scalar m = mag(fa);
                n = Vec3{fa.x / m, fa.y / m, fa.z / m};
            } else {
                n = d.normals[static_cast<std::size_t>(mesh.owner[f])];
            }
            d.boundaryNormals[static_cast<std::size_t>(f - nIn)] = n;
        }
    }
    return d;
}
#endif

}  // namespace vela::models
