// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/split_ncc.hpp"

#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "../mesh/ncc/stitcher.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry_kernels.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/reconstruct_par_mesh.hpp"

namespace vela::parallel {

namespace fs = std::filesystem;

namespace {

std::shared_ptr<DecomposedNcc>& activeContext() {
    static std::shared_ptr<DecomposedNcc> ctx;
    return ctx;
}

std::vector<std::shared_ptr<DecomposedNcc>>& regionContexts() {
    static std::vector<std::shared_ptr<DecomposedNcc>> all;
    return all;
}

// Whether ctx's addressing is that of processor mesh `mesh`.
bool fits(const DecomposedNcc& ctx, const PolyMesh& mesh) {
    if (static_cast<label>(ctx.cellAddr.size()) != mesh.nCells ||
        static_cast<label>(ctx.faceAddr.size()) != mesh.nFaces() || ctx.pointAddr.size() != mesh.points.size())
        return false;
    // (and the couple patches by name)
    for (const Patch& p : mesh.patches) {
        if (p.type != "nonConformalCyclic" && p.type != "nonConformalMappedWall") continue;
        bool found = false;
        for (const Patch& q : ctx.global.patches) found = found || q.name == p.name;
        if (!found) return false;
    }
    // (and the other way: a mesh read with its couples as cyclicAMI pairs,
    // such as a field function's look at the cells, is not stitched)
    for (const Patch& q : ctx.global.patches) {
        if (q.type != "nonConformalCyclic" && q.type != "nonConformalMappedWall") continue;
        bool found = false;
        for (const Patch& p : mesh.patches) found = found || (p.name == q.name && p.type == q.type);
        if (!found) return false;
    }
    return true;
}

label findPatch(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<label>(i);
    return -1;
}

Vec3 v3(const ncc::D3& a) { return Vec3(scalar(a.x), scalar(a.y), scalar(a.z)); }

// This processor's nonConformalProcessorCyclic patch of couple patch
// `refer` (a nonConformalCyclic patch name) towards processor `rank`.
label processorCouplePatch(const PolyMesh& local, const std::string& refer, int rank) {
    for (std::size_t i = 0; i < local.patches.size(); ++i) {
        const Patch& p = local.patches[i];
        if (p.type == "nonConformalProcessorCyclic" && p.coupling.referPatch == refer &&
            p.coupling.neighbProcNo == rank)
            return static_cast<label>(i);
    }
    return -1;
}

}  // namespace

// The couples' part of the whole mesh (see DecomposedNcc::CoupleRegion).
struct DecomposedNcc::CoupleRegion {
    // The region as a mesh: its faces in the whole mesh's order (faceGlobal,
    // ascending, so that each patch's faces stay together and in order), the
    // whole mesh's patches over them, its points (pointGlobal, ascending),
    // and its faces' cells (cellGlobal, ascending) with the processor and
    // local number of each. Owners and neighbours are region cells, -1
    // where no processor sent it: the other side of a face of a region cell
    // next to an original face, which only that cell needs.
    PolyMesh poly;
    std::vector<label> faceGlobal, pointGlobal, cellGlobal;
    std::vector<int> cellRank;
    std::vector<label> cellLocal;
    // Per region face, this processor's face (-1: none).
    std::vector<label> localFace;
    // The stitch's mesh: the faces at the original and cyclic patches'
    // points (whole-mesh numbers in stitchFace), on the region's points.
    ncc::StitchMesh mesh;
    std::vector<label> stitchFace;
    std::vector<ncc::NccCoupleSpec> specs;
    // This processor's own points of the region (local numbers), and the
    // region point of each point gathered from every processor.
    std::vector<label> sendLocal, gatheredPoint;
    // The cells next to the original faces (region cells): their faces as
    // the owner and as the neighbour (region faces, each in ascending
    // order), their centres, and the index of a region cell among them
    // (-1: none).
    std::vector<label> cells;
    std::vector<std::vector<label>> ownFaces, nbrFaces;
    std::vector<Vec3> centres;
    std::vector<label> cellIndex;
    // The stitch, in whole-mesh face numbers.
    std::shared_ptr<ncc::StitchResult> stitch;

    label regionFace(label gf) const {
        const auto it = std::lower_bound(faceGlobal.begin(), faceGlobal.end(), gf);
        return it != faceGlobal.end() && *it == gf ? static_cast<label>(it - faceGlobal.begin()) : -1;
    }
    label ownerCell(label gf) const {
        const label rf = regionFace(gf);
        const label c = rf < 0 ? -1 : poly.owner[static_cast<std::size_t>(rf)];
        if (c < 0) throw std::logic_error("non-conformal couples: a face outside the couples' region");
        return c;
    }
};

namespace {

// The couple specs and cyclic pairs of a whole mesh (as
// stitchNonConformalCouples builds them; from its patches only).
std::vector<ncc::NccCoupleSpec> coupleSpecs(const PolyMesh& mesh) {
    std::vector<ncc::NccCoupleSpec> specs;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "nonConformalCyclic") continue;
        ncc::NccCoupleSpec sp;
        sp.patch = static_cast<int>(i);
        sp.origPatch = static_cast<int>(findPatch(mesh, p.coupling.originalPatch));
        sp.nbrPatch = static_cast<int>(findPatch(mesh, p.coupling.neighbourPatch));
        if (sp.origPatch < 0 || sp.nbrPatch < 0 || mesh.patches[static_cast<std::size_t>(sp.nbrPatch)].type != p.type)
            throw std::runtime_error("nonConformalCyclic patch " + p.name + ": original patch '" +
                                     p.coupling.originalPatch + "' or neighbour patch '" + p.coupling.neighbourPatch +
                                     "' not found");
        sp.transform = nonConformalTransform(p);
        if (p.size != 0)
            throw std::runtime_error("nonConformalCyclic patch " + p.name +
                                     " has faces: only meshes as createNonConformalCouples writes them (before "
                                     "stitching) are supported");
        specs.push_back(sp);
    }
    return specs;
}

std::vector<ncc::StitchMesh::Cyclic> stitchCyclics(const PolyMesh& mesh) {
    std::vector<ncc::StitchMesh::Cyclic> out;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "cyclic") continue;
        const label ni = findPatch(mesh, p.coupling.neighbourPatch);
        if (ni <= static_cast<label>(i)) continue;
        ncc::StitchMesh::Cyclic cy;
        cy.patch = static_cast<int>(i);
        cy.nbrPatch = static_cast<int>(ni);
        if (p.coupling.transform == "rotational" && !p.coupling.hasRotationAngle)
            cy.valid = false;
        else
            cy.transform = nonConformalTransform(p);
        out.push_back(cy);
    }
    return out;
}

// The original patches of a mesh's couples to other regions
// (nonConformalMappedWall), in patch order, each once.
std::vector<label> mappedOriginalPatches(const PolyMesh& mesh) {
    std::vector<label> out;
    for (const Patch& p : mesh.patches) {
        if (p.type != "nonConformalMappedWall") continue;
        const label o = findPatch(mesh, p.coupling.originalPatch);
        if (o < 0)
            throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": original patch '" +
                                     p.coupling.originalPatch + "' not found");
        if (std::find(out.begin(), out.end(), o) == out.end()) out.push_back(o);
    }
    return out;
}

bool sortedHas(const std::vector<label>& v, label x) { return std::binary_search(v.begin(), v.end(), x); }

label sortedIndex(const std::vector<label>& v, label x) {
    const auto it = std::lower_bound(v.begin(), v.end(), x);
    return it != v.end() && *it == x ? static_cast<label>(it - v.begin()) : -1;
}

// Every processor's labels, sorted and without repeats (collective).
std::vector<label> gatheredSet(std::vector<label> mine) {
    std::sort(mine.begin(), mine.end());
    mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
    std::vector<label> all = allGathervOf(mine);
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end()), all.end());
    return all;
}

// The region's points at this processor's and the others' current points
// (each sends its own; collective).
void gatherRegionPoints(DecomposedNcc& ctx, const PolyMesh& local) {
    DecomposedNcc::CoupleRegion& R = *ctx.couples;
    std::vector<Vec3> mine;
    mine.reserve(R.sendLocal.size());
    for (label i : R.sendLocal) mine.push_back(local.points[static_cast<std::size_t>(i)]);
    const std::vector<Vec3> pts = allGathervOf(mine);
    R.poly.points.resize(R.pointGlobal.size());
    R.mesh.points.resize(R.pointGlobal.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
        const std::size_t q = static_cast<std::size_t>(R.gatheredPoint[i]);
        R.poly.points[q] = pts[i];
        R.mesh.points[q] = {double(pts[i].x), double(pts[i].y), double(pts[i].z)};
    }
    ctx.geometryValid = false;
}

// The region of ctx's whole mesh, gathered from every processor's part
// (collective). Each processor sends the faces of its own it has of the
// region with their whole-mesh numbers (faceProcAddressing); a face seen
// from the neighbour side (a processor face) is turned back as
// decomposePar turned it (face::reverseFace: the first point kept, the
// others reversed).
void buildRegion(DecomposedNcc& ctx, const PolyMesh& local) {
    const PolyMesh& G = ctx.global;
    auto R = std::make_shared<DecomposedNcc::CoupleRegion>();
    R->specs = coupleSpecs(G);
    const std::vector<label> mappedOrig = mappedOriginalPatches(G);
    if (R->specs.empty() && mappedOrig.empty())
        throw std::runtime_error("non-conformal couples in a decomposed run: the undecomposed mesh has none");
    const std::vector<ncc::StitchMesh::Cyclic> cyclics = stitchCyclics(G);
    const label gIn = ctx.globalInternalFaces;
    const std::size_t nF = static_cast<std::size_t>(local.nFaces());
    const label nIn = local.nInternalFaces();
    // The whole mesh's original and cyclic patches (face ranges), and the
    // original patches alone.
    std::vector<std::pair<label, label>> origRanges, patchRanges;
    {
        std::vector<char> orig(G.patches.size(), 0), any(G.patches.size(), 0);
        for (const ncc::NccCoupleSpec& sp : R->specs)
            orig[static_cast<std::size_t>(sp.origPatch)] = any[static_cast<std::size_t>(sp.origPatch)] = 1;
        for (const label o : mappedOrig) orig[static_cast<std::size_t>(o)] = any[static_cast<std::size_t>(o)] = 1;
        for (const auto& cy : cyclics)
            any[static_cast<std::size_t>(cy.patch)] = any[static_cast<std::size_t>(cy.nbrPatch)] = 1;
        for (std::size_t pi = 0; pi < G.patches.size(); ++pi) {
            const Patch& p = G.patches[pi];
            if (any[pi]) patchRanges.push_back({p.start, p.start + p.size});
            if (orig[pi]) origRanges.push_back({p.start, p.start + p.size});
        }
    }
    auto inRanges = [](const std::vector<std::pair<label, label>>& r, label gf) {
        for (const auto& [a, b] : r)
            if (gf >= a && gf < b) return true;
        return false;
    };
    auto gface = [&](std::size_t f) { return ctx.faceAddr[f]; };
    auto gpoint = [&](label v) { return ctx.pointAddr[static_cast<std::size_t>(v)]; };
    // The original and cyclic patches' points (every processor's).
    std::vector<label> patchPoints;
    {
        std::vector<label> mine;
        for (std::size_t f = 0; f < nF; ++f)
            if (inRanges(patchRanges, gface(f)))
                for (label k = 0; k < local.faceSize(static_cast<label>(f)); ++k)
                    mine.push_back(gpoint(local.face(static_cast<label>(f))[k]));
        patchPoints = gatheredSet(std::move(mine));
    }
    // The faces touching them (the stitch's faces), the cells next to the
    // original faces (every processor's) and their faces.
    std::vector<char> wanted(nF, 0), sent(nF, 0);
    std::vector<label> regionCells;
    {
        std::vector<label> mine;
        for (std::size_t f = 0; f < nF; ++f) {
            const label* v = local.face(static_cast<label>(f));
            for (label k = 0; k < local.faceSize(static_cast<label>(f)); ++k)
                if (sortedHas(patchPoints, gpoint(v[k]))) {
                    wanted[f] = sent[f] = 1;
                    break;
                }
            if (inRanges(origRanges, gface(f))) mine.push_back(ctx.cellAddr[static_cast<std::size_t>(local.owner[f])]);
        }
        regionCells = gatheredSet(std::move(mine));
    }
    for (std::size_t f = 0; f < nF; ++f) {
        if (sortedHas(regionCells, ctx.cellAddr[static_cast<std::size_t>(local.owner[f])])) sent[f] = 1;
        if (static_cast<label>(f) < nIn &&
            sortedHas(regionCells, ctx.cellAddr[static_cast<std::size_t>(local.neighbour[f])]))
            sent[f] = 1;
    }
    // Every processor's faces of the region: whole-mesh face, turned,
    // wanted, owner and neighbour (local and whole-mesh cells; -1: none),
    // points (whole-mesh numbers).
    std::vector<label> pack;
    for (std::size_t f = 0; f < nF; ++f) {
        if (!sent[f]) continue;
        const label o = local.owner[f], n = static_cast<label>(f) < nIn ? local.neighbour[f] : -1;
        pack.push_back(gface(f));
        pack.push_back(ctx.faceFlip[f] ? 1 : 0);
        pack.push_back(wanted[f] ? 1 : 0);
        pack.push_back(o);
        pack.push_back(ctx.cellAddr[static_cast<std::size_t>(o)]);
        pack.push_back(n);
        pack.push_back(n >= 0 ? ctx.cellAddr[static_cast<std::size_t>(n)] : -1);
        pack.push_back(static_cast<label>(f));
        pack.push_back(local.faceSize(static_cast<label>(f)));
        for (label k = 0; k < local.faceSize(static_cast<label>(f)); ++k)
            pack.push_back(gpoint(local.face(static_cast<label>(f))[k]));
    }
    std::vector<int> counts;
    const std::vector<label> all = allGathervOf(pack, &counts);
    struct Face {
        label gf = -1;
        bool wanted = false, haveVerts = false, turnedVerts = false;
        std::vector<label> verts;
        label ownerCell = -1, nbrCell = -1;
        int ownerRank = -1, nbrRank = -1;
        label ownerLocal = -1, nbrLocal = -1, local = -1;
    };
    std::vector<Face> faces;
    {
        std::map<label, std::size_t> at;
        const int me = myRank();
        std::size_t k = 0;
        for (int r = 0; r < static_cast<int>(counts.size()); ++r) {
            const std::size_t end = k + static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]);
            while (k < end) {
                const label gf = all[k], turned = all[k + 1], wnt = all[k + 2], lo = all[k + 3], co = all[k + 4],
                            ln = all[k + 5], cn = all[k + 6], lf = all[k + 7], nv = all[k + 8];
                std::vector<label> v(all.begin() + static_cast<std::ptrdiff_t>(k + 9),
                                     all.begin() + static_cast<std::ptrdiff_t>(k + 9 + static_cast<std::size_t>(nv)));
                k += 9 + static_cast<std::size_t>(nv);
                auto [it, added] = at.emplace(gf, faces.size());
                if (added) faces.emplace_back().gf = gf;
                Face& F = faces[it->second];
                F.wanted = F.wanted || wnt;
                if (r == me) F.local = lf;
                if (turned) {
                    // (the local owner is the whole mesh's neighbour)
                    std::reverse(v.begin() + 1, v.end());
                    F.nbrCell = co;
                    F.nbrRank = r;
                    F.nbrLocal = lo;
                    if (F.haveVerts) {
                        if (F.verts != v)
                            throw std::runtime_error(
                                "non-conformal couples in a decomposed run: processor faces do not match the "
                                "addressing (decompose the case again)");
                    } else {
                        F.verts = std::move(v);
                        F.haveVerts = F.turnedVerts = true;
                    }
                } else {
                    F.ownerCell = co;
                    F.ownerRank = r;
                    F.ownerLocal = lo;
                    if (ln >= 0) {
                        F.nbrCell = cn;
                        F.nbrRank = r;
                        F.nbrLocal = ln;
                    }
                    if (F.haveVerts && F.verts != v)
                        throw std::runtime_error(
                            "non-conformal couples in a decomposed run: processor faces do not match the "
                            "addressing (decompose the case again)");
                    F.verts = std::move(v);
                    F.haveVerts = true;
                    F.turnedVerts = false;
                }
            }
        }
    }
    std::sort(faces.begin(), faces.end(), [](const Face& a, const Face& b) { return a.gf < b.gf; });
    // The region's points and cells.
    {
        std::vector<label>& pg = R->pointGlobal;
        std::vector<std::pair<label, std::pair<int, label>>> cells;
        for (const Face& F : faces) {
            pg.insert(pg.end(), F.verts.begin(), F.verts.end());
            if (F.ownerCell >= 0) cells.push_back({F.ownerCell, {F.ownerRank, F.ownerLocal}});
            if (F.nbrCell >= 0) cells.push_back({F.nbrCell, {F.nbrRank, F.nbrLocal}});
        }
        std::sort(pg.begin(), pg.end());
        pg.erase(std::unique(pg.begin(), pg.end()), pg.end());
        std::sort(cells.begin(), cells.end());
        for (const auto& [c, rl] : cells) {
            if (!R->cellGlobal.empty() && R->cellGlobal.back() == c) continue;
            R->cellGlobal.push_back(c);
            R->cellRank.push_back(rl.first);
            R->cellLocal.push_back(rl.second);
        }
    }
    // The region mesh.
    PolyMesh& pm = R->poly;
    pm.faceOffsets.push_back(0);
    for (const Face& F : faces) {
        if (F.ownerCell < 0 && F.wanted)
            throw std::logic_error("non-conformal couples in a decomposed run: a stitched face without its owner");
        R->faceGlobal.push_back(F.gf);
        R->localFace.push_back(F.local);
        for (label v : F.verts) pm.faceVertices.push_back(sortedIndex(R->pointGlobal, v));
        pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
        pm.owner.push_back(F.ownerCell >= 0 ? sortedIndex(R->cellGlobal, F.ownerCell) : -1);
        if (F.gf < gIn) pm.neighbour.push_back(F.nbrCell >= 0 ? sortedIndex(R->cellGlobal, F.nbrCell) : -1);
    }
    pm.nCells = static_cast<label>(R->cellGlobal.size());
    for (const Patch& p : G.patches) {
        Patch q = p;
        const auto lo = std::lower_bound(R->faceGlobal.begin(), R->faceGlobal.end(), p.start);
        const auto hi = std::lower_bound(R->faceGlobal.begin(), R->faceGlobal.end(), p.start + p.size);
        q.start = static_cast<label>(lo - R->faceGlobal.begin());
        q.size = static_cast<label>(hi - lo);
        pm.patches.push_back(std::move(q));
    }
    // This processor's points of the region, every processor's gathered,
    // and their positions.
    std::vector<label> mine;
    for (std::size_t i = 0; i < ctx.pointAddr.size(); ++i)
        if (sortedHas(R->pointGlobal, ctx.pointAddr[i])) {
            R->sendLocal.push_back(static_cast<label>(i));
            mine.push_back(ctx.pointAddr[i]);
        }
    for (label q : allGathervOf(mine)) R->gatheredPoint.push_back(sortedIndex(R->pointGlobal, q));
    // The cells next to the original faces, and their faces.
    R->cellIndex.assign(static_cast<std::size_t>(pm.nCells), -1);
    std::vector<label> origPatches;
    for (const ncc::NccCoupleSpec& sp : R->specs) origPatches.push_back(sp.origPatch);
    origPatches.insert(origPatches.end(), mappedOrig.begin(), mappedOrig.end());
    for (const label op : origPatches) {
        const Patch& p = pm.patches[static_cast<std::size_t>(op)];
        if (p.size != G.patches[static_cast<std::size_t>(op)].size)
            throw std::logic_error("non-conformal couples in a decomposed run: original faces missing from the region");
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label c = pm.owner[static_cast<std::size_t>(f)];
            if (R->cellIndex[static_cast<std::size_t>(c)] >= 0) continue;
            R->cellIndex[static_cast<std::size_t>(c)] = static_cast<label>(R->cells.size());
            R->cells.push_back(c);
        }
    }
    R->ownFaces.resize(R->cells.size());
    R->nbrFaces.resize(R->cells.size());
    for (std::size_t f = 0; f < R->faceGlobal.size(); ++f) {
        const label o = pm.owner[f] >= 0 ? R->cellIndex[static_cast<std::size_t>(pm.owner[f])] : -1;
        if (o >= 0) R->ownFaces[static_cast<std::size_t>(o)].push_back(static_cast<label>(f));
        if (f < pm.neighbour.size() && pm.neighbour[f] >= 0) {
            const label n = R->cellIndex[static_cast<std::size_t>(pm.neighbour[f])];
            if (n >= 0) R->nbrFaces[static_cast<std::size_t>(n)].push_back(static_cast<label>(f));
        }
    }
    // The stitch's mesh.
    ncc::StitchMesh& sm = R->mesh;
    sm.faceOffsets.push_back(0);
    for (std::size_t f = 0; f < faces.size(); ++f) {
        if (!faces[f].wanted) continue;
        R->stitchFace.push_back(faces[f].gf);
        const label* v = pm.face(static_cast<label>(f));
        sm.faceVertices.insert(sm.faceVertices.end(), v, v + pm.faceSize(static_cast<label>(f)));
        sm.faceOffsets.push_back(static_cast<int>(sm.faceVertices.size()));
        sm.owner.push_back(static_cast<int>(pm.owner[f]));
        if (faces[f].gf < gIn) ++sm.nInternalFaces;
    }
    for (const Patch& p : G.patches) {
        const auto lo = std::lower_bound(R->stitchFace.begin(), R->stitchFace.end(), p.start);
        const auto hi = std::lower_bound(R->stitchFace.begin(), R->stitchFace.end(), p.start + p.size);
        sm.patches.push_back({static_cast<int>(lo - R->stitchFace.begin()), static_cast<int>(hi - lo)});
    }
    sm.cyclics = cyclics;
    ctx.couples = std::move(R);
    gatherRegionPoints(ctx, local);
}

// The region's cell centres and stitch at the current points: the cells as
// computePolyGeometry makes them (the same operations in the same order),
// the stitch as stitchNonConformalCouples (on the region's faces).
std::shared_ptr<DecomposedNcc> neighbourRegionNcc(const DecomposedNcc& ctx, const std::string& nbrRegion);
void stitchMappedRegions(DecomposedNcc& ctx);

// The region cells' centres, as computePolyGeometry makes them (the same
// operations in the same order).
void regionCentres(DecomposedNcc::CoupleRegion& R) {
    const PolyMesh& G = R.poly;
    R.centres.assign(R.cells.size(), Vec3{});
    for (std::size_t c = 0; c < R.cells.size(); ++c) {
        std::vector<Vec3> fc, fa;
        Vec3 cEst{};
        label n = 0;
        for (const auto* list : {&R.ownFaces[c], &R.nbrFaces[c]})
            for (label f : *list) {
                Vec3 centre, area;
                faceCentreAndArea(G, f, centre, area);
                fc.push_back(centre);
                fa.push_back(area);
                cEst += centre;
                ++n;
            }
        cEst /= scalar(std::max<label>(n, 1));
        Vec3 cc{};
        scalar vol = 0;
        const std::size_t nOwn = R.ownFaces[c].size();
        for (std::size_t k = 0; k < fc.size(); ++k) {
            const scalar pyr = k < nOwn ? dot(fa[k], fc[k] - cEst) : dot(fa[k], cEst - fc[k]);
            const Vec3 pc = scalar(0.75) * fc[k] + scalar(0.25) * cEst;
            cc += pyr * pc;
            vol += pyr;
        }
        R.centres[c] = std::abs(vol) > geom::vSmall ? cc / vol : cEst;
    }
}

void ensureGlobalGeometry(DecomposedNcc& ctx) {
    // (Couples between regions: made again at every call, since the stitch
    // depends on the other regions' points too.)
    if (ctx.geometryValid && !ctx.mapped) return;
    if (!ctx.couples) throw std::logic_error("non-conformal couples in a decomposed run: no couple region");
    DecomposedNcc::CoupleRegion& R = *ctx.couples;
    regionCentres(R);
    if (ctx.mapped) {
        stitchMappedRegions(ctx);
        ctx.geometryValid = true;
        return;
    }
    ncc::StitchResult S = ncc::stitch(R.mesh, R.specs);
    for (auto& faces : S.polyFaces)
        for (int& f : faces) f = static_cast<int>(R.stitchFace[static_cast<std::size_t>(f)]);
    for (int& f : S.changedFaces) f = static_cast<int>(R.stitchFace[static_cast<std::size_t>(f)]);
    R.stitch = std::make_shared<ncc::StitchResult>(std::move(S));
    ctx.geometryValid = true;
}

// The centre of the owner cell of whole-mesh face gf (one next to an
// original face).
const Vec3& ownerCentre(const DecomposedNcc& ctx, label gf) {
    const label i = ctx.couples->cellIndex[static_cast<std::size_t>(ctx.couples->ownerCell(gf))];
    if (i < 0) throw std::logic_error("non-conformal couples: a cell outside the couples' region");
    return ctx.couples->centres[static_cast<std::size_t>(i)];
}

// The stitch of the whole mesh (couples between regions) or of the
// couples' region.
const ncc::StitchResult& contextStitch(const DecomposedNcc& ctx) {
    return *ctx.couples->stitch;
}

}  // namespace

label DecomposedNcc::localFaceOf(label gf) const {
    const label rf = couples->regionFace(gf);
    return rf < 0 ? -1 : couples->localFace[static_cast<std::size_t>(rf)];
}

int DecomposedNcc::ownerRankOf(label gf) const {
    return couples->cellRank[static_cast<std::size_t>(couples->ownerCell(gf))];
}

label DecomposedNcc::ownerLocalOf(label gf) const {
    return couples->cellLocal[static_cast<std::size_t>(couples->ownerCell(gf))];
}

const PolyMesh& decomposedRegionMesh(const DecomposedNcc& ctx) {
    if (!ctx.couples) throw std::logic_error("decomposedRegionMesh: no couple region");
    return ctx.couples->poly;
}

label decomposedRegionFace(const DecomposedNcc& ctx, label gf) {
    return ctx.couples ? ctx.couples->regionFace(gf) : -1;
}

label decomposedGlobalFace(const DecomposedNcc& ctx, label rf) {
    return ctx.couples->faceGlobal[static_cast<std::size_t>(rf)];
}

bool hasNonConformalCouples(const PolyMesh& mesh) {
    for (const Patch& p : mesh.patches)
        if (p.type == "nonConformalCyclic" || p.type == "nonConformalProcessorCyclic" ||
            p.type == "nonConformalMappedWall")
            return true;
    return false;
}

void registerRegionDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx) {
    auto& all = regionContexts();
    for (auto& c : all)
        if (c->region == ctx->region) {
            c = std::move(ctx);
            return;
        }
    all.push_back(std::move(ctx));
}

std::shared_ptr<DecomposedNcc> regionDecomposedNcc(const std::string& region) {
    for (const auto& c : regionContexts())
        if (c->region == region) return c;
    return nullptr;
}

std::shared_ptr<DecomposedNcc> decomposedNccFor(const PolyMesh& mesh) {
    if (const auto& a = activeContext(); a && fits(*a, mesh)) return a;
    for (const auto& c : regionContexts())
        if (fits(*c, mesh)) return c;
    return nullptr;
}

bool isDecomposedNccGlobal(const PolyMesh& mesh) {
    if (const auto& a = activeContext(); a && &a->global == &mesh) return true;
    for (const auto& c : regionContexts())
        if (&c->global == &mesh) return true;
    return false;
}

namespace {
// The context of the region on the other side of a couple between regions:
// the registered one, else made from the polyMesh directories next to this
// region's (OpenFOAM 13 orders a processor's stitched faces by the
// processor of their neighbour faces' cells, so both regions' processors
// are needed at the first stitch, before every region is built). Every
// processor calls it at the same point (it has collectives).
std::shared_ptr<DecomposedNcc> neighbourRegionNcc(const DecomposedNcc& ctx, const std::string& nbrRegion) {
    if (auto n = regionDecomposedNcc(nbrRegion)) return n;
    const std::string tail = "/" + ctx.region + "/polyMesh";
    auto swapRegion = [&](const std::string& dir) {
        if (ctx.region.empty() || dir.size() < tail.size() || dir.compare(dir.size() - tail.size(), tail.size(), tail))
            throw std::runtime_error("nonConformalMappedWall couples of region " + ctx.region + ": no mesh of region " +
                                     nbrRegion + " beside " + dir);
        return dir.substr(0, dir.size() - tail.size()) + "/" + nbrRegion + "/polyMesh";
    };
    const std::string gdir = swapRegion(ctx.globalDir), ldir = swapRegion(ctx.localDir);
    auto n = makeDecomposedNcc(io::readPolyMesh(ldir), gdir, ldir);
    n->region = nbrRegion;
    registerRegionDecomposedNcc(n);
    return n;
}

// The stitch of a region with couples between regions: its couple region
// stitched together with the couple regions of every region the couples
// reach (in the order they are met, as stitchNonConformalCouples combines
// the regions' whole meshes), in whole-mesh face numbers. The stitch only
// takes the faces at the couples' points, so the regions' other faces do
// not change it.
void stitchMappedRegions(DecomposedNcc& ctx) {
    std::vector<DecomposedNcc*> ctxs{&ctx};
    std::vector<std::shared_ptr<DecomposedNcc>> held;
    std::vector<std::string> names{""};
    for (const Patch& p : ctx.global.patches)
        if (p.type == "nonConformalMappedWall") {
            const auto nbr = neighbourRegionNcc(ctx, p.coupling.neighbourRegion);
            const label np = findPatch(nbr->global, p.coupling.neighbourPatch);
            if (np < 0)
                throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": no patch " +
                                         p.coupling.neighbourPatch + " in region " + p.coupling.neighbourRegion);
            names[0] = nbr->global.patches[static_cast<std::size_t>(np)].coupling.neighbourRegion;
            break;
        }
    for (std::size_t k = 0; k < ctxs.size(); ++k)
        for (const Patch& p : ctxs[k]->global.patches) {
            if (p.type != "nonConformalMappedWall") continue;
            const std::string& r = p.coupling.neighbourRegion;
            if (std::find(names.begin(), names.end(), r) != names.end()) continue;
            held.push_back(neighbourRegionNcc(*ctxs[k], r));
            if (!held.back()->couples)
                throw std::logic_error("non-conformal couples between regions: region " + r + " has no couple region");
            ctxs.push_back(held.back().get());
            names.push_back(r);
        }

    ncc::StitchMesh sm;
    std::vector<int> faceStart, patchStart;
    for (const DecomposedNcc* c : ctxs) {
        const ncc::StitchMesh& m = c->couples->mesh;
        const int p0 = static_cast<int>(sm.points.size()), f0 = static_cast<int>(sm.owner.size());
        const int c0 = sm.owner.empty() ? 0 : 1 + *std::max_element(sm.owner.begin(), sm.owner.end());
        faceStart.push_back(f0);
        patchStart.push_back(static_cast<int>(sm.patches.size()));
        sm.points.insert(sm.points.end(), m.points.begin(), m.points.end());
        const int v0 = static_cast<int>(sm.faceVertices.size());
        if (sm.faceOffsets.empty()) sm.faceOffsets.push_back(0);
        for (std::size_t f = 1; f < m.faceOffsets.size(); ++f) sm.faceOffsets.push_back(v0 + m.faceOffsets[f]);
        for (int v : m.faceVertices) sm.faceVertices.push_back(p0 + v);
        for (int o : m.owner) sm.owner.push_back(c0 + o);
        for (const auto& pr : m.patches) sm.patches.push_back({f0 + pr.start, pr.size});
        for (ncc::StitchMesh::Cyclic cy : m.cyclics) {
            cy.patch += patchStart.back();
            cy.nbrPatch += patchStart.back();
            sm.cyclics.push_back(cy);
        }
    }
    sm.nInternalFaces = ctx.couples->mesh.nInternalFaces;

    std::vector<ncc::NccCoupleSpec> specs;
    std::map<int, int> pairOrigSize;               // mapped patch (combined numbering) -> orig faces of both sides
    std::map<int, std::pair<int, int>> mappedNbr;  // own mapped patch -> (combined nbr patch, region index)
    for (std::size_t k = 0; k < ctxs.size(); ++k) {
        const PolyMesh& m = ctxs[k]->global;
        const int pk = patchStart[k];
        for (std::size_t i = 0; i < m.patches.size(); ++i) {
            const Patch& p = m.patches[i];
            if (p.type == "nonConformalCyclic") {
                for (ncc::NccCoupleSpec sp : ctxs[k]->couples->specs)
                    if (sp.patch == static_cast<int>(i)) {
                        sp.patch += pk;
                        sp.origPatch += pk;
                        sp.nbrPatch += pk;
                        specs.push_back(sp);
                    }
            } else if (p.type == "nonConformalMappedWall") {
                ncc::NccCoupleSpec sp;
                sp.patch = pk + static_cast<int>(i);
                const label oi = findPatch(m, p.coupling.originalPatch);
                const auto r = std::find(names.begin(), names.end(), p.coupling.neighbourRegion);
                const std::size_t nk = static_cast<std::size_t>(r - names.begin());
                const label ni = r == names.end() ? -1 : findPatch(ctxs[nk]->global, p.coupling.neighbourPatch);
                if (oi < 0 || ni < 0 || ctxs[nk]->global.patches[static_cast<std::size_t>(ni)].type != p.type)
                    throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": original patch '" +
                                             p.coupling.originalPatch + "' or neighbour patch '" +
                                             p.coupling.neighbourPatch + "' of region " + p.coupling.neighbourRegion +
                                             " not found");
                sp.origPatch = pk + static_cast<int>(oi);
                sp.nbrPatch = patchStart[nk] + static_cast<int>(ni);
                sp.owner = p.coupling.nonConformalOwner ? 1 : 0;
                specs.push_back(sp);
                if (k == 0) mappedNbr[sp.patch] = {sp.nbrPatch, static_cast<int>(nk)};
                const PolyMesh& nm = ctxs[nk]->global;
                pairOrigSize[sp.patch] =
                    static_cast<int>(m.patches[static_cast<std::size_t>(oi)].size) +
                    static_cast<int>(
                        nm.patches[static_cast<std::size_t>(findPatch(
                                       nm, nm.patches[static_cast<std::size_t>(ni)].coupling.originalPatch))]
                            .size);
            }
        }
    }

    ncc::StitchResult S = ncc::stitch(sm, specs);
    const std::size_t npOwn = ctx.global.patches.size();
    const auto& own = ctx.couples->stitchFace;
    const int nfOwn = static_cast<int>(own.size());
    auto res = std::make_shared<ncc::StitchResult>();
    res->polyFaces.resize(npOwn);
    res->Sf.resize(npOwn);
    res->Cf.resize(npOwn);
    for (std::size_t P = 0; P < npOwn; ++P) {
        for (int f : S.polyFaces[P]) {
            if (f < 0 || f >= nfOwn) throw std::logic_error("stitchMappedRegions: a stitched face of another region");
            res->polyFaces[P].push_back(static_cast<int>(own[static_cast<std::size_t>(f)]));
        }
        res->Sf[P] = std::move(S.Sf[P]);
        res->Cf[P] = std::move(S.Cf[P]);
    }
    res->pairOrigSize.assign(npOwn, -1);
    res->nbrPolyFaces.assign(npOwn, {});
    for (const auto& [pi, nb] : mappedNbr) {
        const std::size_t nk = static_cast<std::size_t>(nb.second);
        const auto& nbrStitch = ctxs[nk]->couples->stitchFace;
        std::vector<int>& out = res->nbrPolyFaces[static_cast<std::size_t>(pi)];
        for (int f : S.polyFaces[static_cast<std::size_t>(nb.first)])
            out.push_back(static_cast<int>(nbrStitch[static_cast<std::size_t>(f - faceStart[nk])]));
    }
    for (const auto& [pi, n] : pairOrigSize)
        if (pi < static_cast<int>(npOwn)) res->pairOrigSize[static_cast<std::size_t>(pi)] = n;
    for (std::size_t i = 0; i < S.changedFaces.size(); ++i)
        if (S.changedFaces[i] < nfOwn) {
            res->changedFaces.push_back(static_cast<int>(own[static_cast<std::size_t>(S.changedFaces[i])]));
            res->changedSf.push_back(S.changedSf[i]);
            res->changedCf.push_back(S.changedCf[i]);
        }
    ctx.couples->stitch = std::move(res);
}

// The processor of the neighbour face's cell of each stitched face of a
// couple between regions (whole-mesh stitch order).
std::vector<int> mappedNeighbourRanks(const DecomposedNcc& ctx, const ncc::StitchResult& S, std::size_t P) {
    const Patch& gp = ctx.global.patches[P];
    const std::shared_ptr<DecomposedNcc> nbr = neighbourRegionNcc(ctx, gp.coupling.neighbourRegion);
    const auto& nbrFaces = S.nbrPolyFaces[P];
    std::vector<int> rn(nbrFaces.size());
    for (std::size_t k = 0; k < nbrFaces.size(); ++k)
        rn[k] = nbr->ownerRankOf(nbrFaces[k]);
    return rn;
}
}  // namespace

std::vector<label> nonConformalMappedPartners(const std::string& region, const std::string& patch,
                                              const std::vector<int>& nbrCounts) {
    const std::shared_ptr<DecomposedNcc> ctxp = regionDecomposedNcc(region);
    if (!ctxp) throw std::logic_error("nonConformalMappedPartners: no context for region " + region);
    DecomposedNcc& ctx = *ctxp;
    ensureGlobalGeometry(ctx);
    const PolyMesh& G = ctx.global;
    const label P = findPatch(G, patch);
    if (P < 0 || G.patches[static_cast<std::size_t>(P)].type != "nonConformalMappedWall")
        throw std::runtime_error("nonConformalMappedWall patch " + patch + " not in region " + region);
    const ncc::StitchResult& S = *ctx.couples->stitch;
    const auto& faces = S.polyFaces[static_cast<std::size_t>(P)];
    const auto& nbrFaces = S.nbrPolyFaces[static_cast<std::size_t>(P)];
    if (faces.size() != nbrFaces.size()) throw std::logic_error("nonConformalMappedPartners: face lists");
    const std::vector<int> rnOf = mappedNeighbourRanks(ctx, S, static_cast<std::size_t>(P));
    const std::size_t nr = nbrCounts.size();
    // Each processor lists its stitched faces in blocks by the processor of
    // the other side (stable): count the pairs of every (side, other side).
    std::vector<std::vector<label>> cnt(nr, std::vector<label>(nr, 0));
    std::vector<int> roOf(faces.size());
    for (std::size_t k = 0; k < faces.size(); ++k) {
        roOf[k] = ctx.ownerRankOf(faces[k]);
        ++cnt[static_cast<std::size_t>(rnOf[k])][static_cast<std::size_t>(roOf[k])];
    }
    std::vector<std::vector<label>> start(nr, std::vector<label>(nr, 0));
    label offset = 0;
    for (std::size_t rn = 0; rn < nr; ++rn) {
        label total = 0;
        for (std::size_t ro = 0; ro < nr; ++ro) {
            start[rn][ro] = offset + total;
            total += cnt[rn][ro];
        }
        // (a moving couple's list has placeholders after its faces)
        if (total > nbrCounts[rn])
            throw std::logic_error("nonConformalMappedPartners: processor " + std::to_string(rn) + " holds " +
                                   std::to_string(nbrCounts[rn]) + " faces, the stitch " + std::to_string(total));
        offset += nbrCounts[rn];
    }
    const int me = myRank();
    std::vector<std::pair<int, label>> mine;
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const auto rn = static_cast<std::size_t>(rnOf[k]), ro = static_cast<std::size_t>(roOf[k]);
        const label at = start[rn][ro]++;
        if (roOf[k] == me) mine.emplace_back(rnOf[k], at);
    }
    std::stable_sort(mine.begin(), mine.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<label> out;
    out.reserve(mine.size());
    for (const auto& m : mine) out.push_back(m.second);
    return out;
}

std::shared_ptr<DecomposedNcc> makeDecomposedNcc(const PolyMesh& local, const std::string& globalPolyMeshDir,
                                                 const std::string& localPolyMeshDir) {
    bool addressed = true;
    for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing"})
        addressed = addressed && io::fileExists(localPolyMeshDir + "/" + f);
    if (parallel::any(!addressed)) {
        // Meshed decomposed (snappyHexMesh, createNonConformalCouples
        // -parallel): no complete mesh and no addressing. Every processor
        // merges the processor meshes the way OpenFOAM 13's reconstructPar
        // does when the complete mesh is missing, and keeps the result in
        // memory.
        static const std::regex procDir("/processor[0-9]+/");
        std::smatch m;
        if (!std::regex_search(localPolyMeshDir, m, procDir))
            throw std::runtime_error("non-conformal couples in a decomposed run need " + localPolyMeshDir +
                                     "/cellProcAddressing (written by decomposePar)");
        std::vector<std::string> dirs;
        for (int p = 0; p < nRanks(); ++p)
            dirs.push_back(m.prefix().str() + "/processor" + std::to_string(p) + "/" + m.suffix().str());
        // The master alone merges them (the others would each hold the
        // whole mesh for it); each processor then gets its own addressing
        // and the merged mesh's boundary file.
        std::string boundaryText;
        std::vector<std::vector<label>> cellAddrs, faceAddrs, pointAddrs;
        if (master())
            runAlone([&] {
                std::ostringstream quiet;
                utilities::ReconstructedMesh R = utilities::reconstructProcessorMeshes13(dirs, quiet, "");
                // The merged patches take their couplings as a boundary
                // file gives them (originalPatch, neighbourPatch,
                // transforms, ...). Every processor holds every patch of
                // the complete mesh, with the same entries: take them as
                // the first processor has them.
                std::string b = io::fileHeader("polyBoundaryMesh", "constant/polyMesh", "boundary", io::WriteOptions{});
                b += std::to_string(R.mesh.patches.size()) + "\n(\n";
                std::map<std::string, io::Dictionary> first;
                for (io::PatchInfo& pi : io::readBoundary(dirs.front())) first[pi.name] = std::move(pi.dict);
                for (std::size_t i = 0; i < R.mesh.patches.size(); ++i) {
                    const auto it = first.find(R.mesh.patches[i].name);
                    io::Dictionary d = it != first.end() ? it->second : R.extras.patches[i].dict;
                    d.setText("type", R.mesh.patches[i].type);
                    d.setText("nFaces", std::to_string(R.mesh.patches[i].size));
                    d.setText("startFace", std::to_string(R.mesh.patches[i].start));
                    b += R.mesh.patches[i].name + "\n{\n" + d.toString() + "}\n";
                }
                b += ")\n";
                boundaryText = std::move(b);
                cellAddrs = std::move(R.cellAddr);
                faceAddrs = std::move(R.faceAddr);
                pointAddrs = std::move(R.pointAddr);
                return 0;
            });
        broadcast(boundaryText);
        std::vector<label> cellA, pointA, faceSigned;
        if (master()) {
            for (int p = 1; p < nRanks(); ++p) {
                const auto up = static_cast<std::size_t>(p);
                swap(p, 9101, cellAddrs[up], 0);
                swap(p, 9102, pointAddrs[up], 0);
                swap(p, 9103, faceAddrs[up], 0);
                std::vector<label>().swap(cellAddrs[up]);
                std::vector<label>().swap(pointAddrs[up]);
                std::vector<label>().swap(faceAddrs[up]);
            }
            cellA = std::move(cellAddrs.front());
            pointA = std::move(pointAddrs.front());
            faceSigned = std::move(faceAddrs.front());
        } else {
            cellA = swap(0, 9101, std::vector<label>{}, static_cast<std::size_t>(local.nCells));
            pointA = swap(0, 9102, std::vector<label>{}, local.points.size());
            faceSigned = swap(0, 9103, std::vector<label>{}, static_cast<std::size_t>(local.nFaces()));
        }
        PolyMesh merged;
        {
            const fs::path tmp =
                fs::temp_directory_path() / ("vela-ncc-" + std::to_string(::getpid()) + "-" + std::to_string(myRank()));
            fs::create_directories(tmp);
            io::writeFileContents((tmp / "boundary").string(), boundaryText, false);
            io::readBoundary(tmp.string(), &merged.patches);
            std::error_code ec;
            fs::remove_all(tmp, ec);
        }
        std::vector<label> faceAddr;
        std::vector<char> faceFlip;
        for (label v : faceSigned) {
            faceAddr.push_back((v < 0 ? -v : v) - 1);
            faceFlip.push_back(v < 0 ? 1 : 0);
        }
        auto ctx = makeDecomposedNcc(local, std::move(merged), std::move(cellA), std::move(pointA), std::move(faceAddr),
                                     std::move(faceFlip), localPolyMeshDir);
        ctx->globalDir = globalPolyMeshDir;
        ctx->localDir = localPolyMeshDir;
        return ctx;
    }
    if (!io::fileExists(globalPolyMeshDir + "/boundary"))
        throw std::runtime_error("non-conformal couples in a decomposed run need the undecomposed mesh " +
                                 globalPolyMeshDir);
    // Only the undecomposed mesh's patches (the couple region comes from the
    // processors' faces).
    PolyMesh global;
    io::readBoundary(globalPolyMeshDir, &global.patches);
    std::vector<label> faceAddr;
    std::vector<char> faceFlip;
    for (label v : io::readSetLabels(localPolyMeshDir + "/faceProcAddressing")) {
        // 1-based, negative where this processor sees the face from its
        // neighbour side.
        faceAddr.push_back((v < 0 ? -v : v) - 1);
        faceFlip.push_back(v < 0 ? 1 : 0);
    }
    auto ctx = makeDecomposedNcc(local, std::move(global), io::readSetLabels(localPolyMeshDir + "/cellProcAddressing"),
                                 io::readSetLabels(localPolyMeshDir + "/pointProcAddressing"), std::move(faceAddr),
                                 std::move(faceFlip), localPolyMeshDir);
    ctx->globalDir = globalPolyMeshDir;
    ctx->localDir = localPolyMeshDir;
    return ctx;
}

std::shared_ptr<DecomposedNcc> makeDecomposedNcc(const PolyMesh& local, PolyMesh global, std::vector<label> cellAddr,
                                                 std::vector<label> pointAddr, std::vector<label> faceAddr,
                                                 std::vector<char> faceFlip, const std::string& where) {
    auto ctx = std::make_shared<DecomposedNcc>();
    ctx->cellAddr = std::move(cellAddr);
    ctx->pointAddr = std::move(pointAddr);
    ctx->faceAddr = std::move(faceAddr);
    ctx->faceFlip = std::move(faceFlip);
    for (const Patch& p : global.patches) ctx->mapped = ctx->mapped || p.type == "nonConformalMappedWall";
    if (static_cast<label>(ctx->cellAddr.size()) != local.nCells ||
        static_cast<label>(ctx->faceAddr.size()) != local.nFaces() || ctx->pointAddr.size() != local.points.size())
        throw std::runtime_error("non-conformal couples in a decomposed run: " + where +
                                 " addressing does not match the processor mesh");
    label nFaces = 0;
    for (const Patch& p : global.patches) nFaces = std::max(nFaces, p.start + p.size);
    ctx->globalInternalFaces = global.patches.empty() ? 0 : global.patches.front().start;
    for (label f : ctx->faceAddr)
        if (f < 0 || f >= nFaces) throw std::runtime_error("faceProcAddressing out of range");
    // The couple region only (collective); the whole mesh's patches.
    // (Couples between regions too: the region holds their original faces,
    // stitched with the other regions' couple regions.)
    PolyMesh patches;
    patches.patches = std::move(global.patches);
    ctx->global = std::move(patches);
    buildRegion(*ctx, local);
    return ctx;
}

void setActiveDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx) { activeContext() = std::move(ctx); }
std::shared_ptr<DecomposedNcc> activeDecomposedNcc() { return activeContext(); }

void updateDecomposedNccPoints(DecomposedNcc& ctx, const PolyMesh& local) {
    // Only the region's points (each processor sends its own); couples
    // between regions keep the region's points before the move too (the
    // wall velocity of moving couples between regions).
    if (ctx.mapped) ctx.previousPoints = ctx.couples->poly.points;
    gatherRegionPoints(ctx, local);
}

void stitchDecomposed(DecomposedNcc& ctx, const PolyMesh& mesh, MeshGeometry& g) {
    g.stitch.reset();
    ensureGlobalGeometry(ctx);
    const PolyMesh& G = ctx.global;
    const ncc::StitchResult& S = contextStitch(ctx);
    const int me = myRank();
    const std::size_t np = mesh.patches.size();
    auto R = std::make_shared<ncc::StitchResult>();
    R->polyFaces.resize(np);
    R->Sf.resize(np);
    R->Cf.resize(np);
    auto rankOf = [&](label gf) { return ctx.ownerRankOf(gf); };
    for (std::size_t P = 0; P < G.patches.size(); ++P) {
        const Patch& gp = G.patches[P];
        if (gp.type != "nonConformalCyclic") continue;
        const label Q = findPatch(G, gp.coupling.neighbourPatch);
        const label lp = findPatch(mesh, gp.name);
        if (Q < 0 || lp < 0 || mesh.patches[static_cast<std::size_t>(lp)].type != "nonConformalCyclic")
            throw std::runtime_error("nonConformalCyclic patch " + gp.name +
                                     ": not on this processor's mesh (decompose with OpenFOAM 13's decomposePar)");
        const auto& faces = S.polyFaces[P];
        const auto& nbrFaces = S.polyFaces[static_cast<std::size_t>(Q)];
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const label f = faces[k];
            if (rankOf(f) != me) continue;
            const label lf = ctx.localFaceOf(f);
            if (lf < 0) throw std::logic_error("stitchDecomposed: original face not on its owner's processor");
            const int rn = rankOf(nbrFaces[k]);
            label target = lp;
            if (rn != me) {
                target = processorCouplePatch(mesh, gp.name, rn);
                if (target < 0)
                    throw std::runtime_error("nonConformalCyclic patch " + gp.name + ": processor " +
                                             std::to_string(me) + " has no nonConformalProcessorCyclic patch to " +
                                             std::to_string(rn) + " for it (decompose the stitched case again)");
            }
            R->polyFaces[static_cast<std::size_t>(target)].push_back(static_cast<int>(lf));
            R->Sf[static_cast<std::size_t>(target)].push_back(S.Sf[P][k]);
            R->Cf[static_cast<std::size_t>(target)].push_back(S.Cf[P][k]);
        }
    }
    // Couples between regions: the stitched faces whose original face is
    // this processor's, in the whole mesh's order (their partners on the
    // neighbour region's processors: nonConformalMappedPartners).
    R->pairOrigSize.assign(np, -1);
    R->nbrPolyFaces.assign(np, {});
    R->procOffsets.assign(np, {});
    for (std::size_t P = 0; P < G.patches.size(); ++P) {
        const Patch& gp = G.patches[P];
        if (gp.type != "nonConformalMappedWall") continue;
        const label lp = findPatch(mesh, gp.name);
        if (lp < 0 || mesh.patches[static_cast<std::size_t>(lp)].type != "nonConformalMappedWall")
            throw std::runtime_error("nonConformalMappedWall patch " + gp.name +
                                     ": not on this processor's mesh (decompose with OpenFOAM 13's decomposePar)");
        const auto& faces = S.polyFaces[P];
        // (OpenFOAM 13's order: in blocks by the processor of the other
        // side's cell, stable)
        const std::vector<int> rnOf = mappedNeighbourRanks(ctx, S, P);
        std::vector<std::size_t> order;
        for (std::size_t k = 0; k < faces.size(); ++k)
            if (rankOf(faces[k]) == me) order.push_back(k);
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return rnOf[a] < rnOf[b]; });
        {
            std::vector<int>& off = R->procOffsets[static_cast<std::size_t>(lp)];
            off.assign(static_cast<std::size_t>(nRanks()), 0);
            for (const std::size_t k : order)
                for (int r = rnOf[k] + 1; r < nRanks(); ++r) ++off[static_cast<std::size_t>(r)];
        }
        for (const std::size_t k : order) {
            const label f = faces[k];
            const label lf = ctx.localFaceOf(f);
            if (lf < 0) throw std::logic_error("stitchDecomposed: original face not on its owner's processor");
            R->polyFaces[static_cast<std::size_t>(lp)].push_back(static_cast<int>(lf));
            R->Sf[static_cast<std::size_t>(lp)].push_back(S.Sf[P][k]);
            R->Cf[static_cast<std::size_t>(lp)].push_back(S.Cf[P][k]);
            R->nbrPolyFaces[static_cast<std::size_t>(lp)].push_back(S.nbrPolyFaces[P][k]);
        }
        R->pairOrigSize[static_cast<std::size_t>(lp)] = S.pairOrigSize[P];
    }
    for (std::size_t i = 0; i < S.changedFaces.size(); ++i) {
        const label lf = ctx.localFaceOf(S.changedFaces[i]);
        if (lf < 0) continue;
        const double s = ctx.faceFlip[static_cast<std::size_t>(lf)] ? -1.0 : 1.0;
        R->changedFaces.push_back(static_cast<int>(lf));
        R->changedSf.push_back(S.changedSf[i] * s);
        R->changedCf.push_back(S.changedCf[i]);
    }
    const std::size_t nc = R->changedFaces.size();
    R->changedPolyMagArea.resize(nc);
    R->changedPolySf.resize(nc);
    R->changedPolyCf.resize(nc);
    for (std::size_t i = 0; i < nc; ++i) {
        const std::size_t f = static_cast<std::size_t>(R->changedFaces[i]);
        const Vec3 pa = g.faceAreas[f], pc = g.faceCentres[f];
        R->changedPolyMagArea[i] = double(mag(pa));
        R->changedPolySf[i] = {double(pa.x), double(pa.y), double(pa.z)};
        R->changedPolyCf[i] = {double(pc.x), double(pc.y), double(pc.z)};
        g.faceAreas[f] = v3(R->changedSf[i]);
        g.faceCentres[f] = v3(R->changedCf[i]);
    }
    g.stitch = std::move(R);
}

AmiHaloPlan addSplitNonConformalCouplings(Couplings& cp, const PolyMesh& local, const MeshGeometry& g) {
    AmiHaloPlan plan;
    const std::shared_ptr<DecomposedNcc> ctxp = decomposedNccFor(local);
    if (!ctxp) return plan;
    DecomposedNcc& ctx = *ctxp;
    ensureGlobalGeometry(ctx);
    (void)g;
    const PolyMesh& G = ctx.global;
    const ncc::StitchResult& S = contextStitch(ctx);
    const int me = myRank(), nr = nRanks();
    const std::size_t np = local.patches.size();
    if (cp.patchGhostStart.empty()) cp.patchGhostStart.assign(np, -1);
    if (cp.donorOffsets.empty()) cp.donorOffsets.push_back(0);
    if (cp.stitchedPatchSize.empty()) cp.stitchedPatchSize.assign(np, -1);
    auto rankOf = [&](label gf) { return ctx.ownerRankOf(gf); };

    // Receive and send lists in the whole mesh's couple order, which every
    // processor walks the same way.
    std::vector<std::vector<label>> sendTo(static_cast<std::size_t>(nr)), recvFrom(static_cast<std::size_t>(nr));
    std::vector<std::map<label, label>> sendSeen(static_cast<std::size_t>(nr)), recvSeen(static_cast<std::size_t>(nr));
    for (std::size_t P = 0; P < G.patches.size(); ++P) {
        const Patch& gp = G.patches[P];
        if (gp.type != "nonConformalCyclic") continue;
        const label Q = findPatch(G, gp.coupling.neighbourPatch);
        const auto& faces = S.polyFaces[P];
        const auto& nbrFaces = S.polyFaces[static_cast<std::size_t>(Q)];
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const int ro = rankOf(faces[k]), rn = rankOf(nbrFaces[k]);
            if (ro == rn || (ro != me && rn != me)) continue;
            const label cell = ctx.ownerLocalOf(nbrFaces[k]);
            if (ro == me) {
                auto [it, added] =
                    recvSeen[static_cast<std::size_t>(rn)].emplace(cell, static_cast<label>(recvFrom[rn].size()));
                if (added) recvFrom[static_cast<std::size_t>(rn)].push_back(cell);
            } else {
                auto [it, added] =
                    sendSeen[static_cast<std::size_t>(ro)].emplace(cell, static_cast<label>(sendTo[ro].size()));
                if (added) sendTo[static_cast<std::size_t>(ro)].push_back(cell);
            }
        }
    }

    // The ghosts, patch by patch.
    struct Slot {
        int rank;
        label cell;
    };
    std::vector<Slot> slotDonor;
    std::vector<std::pair<label, std::pair<Vec3, Vec3>>> ownGeometry;
    std::map<std::size_t, label> transformIndex;
    const scalar vs = scalar(ncc::kVSmall), rootVs = scalar(std::sqrt(ncc::kVSmall));
    // Every processor's share of each patch of the whole mesh (collective):
    // a moving nonConformalProcessorCyclic patch pairs this processor's
    // original faces with its neighbour processor's share of the other
    // original patch only, so its placeholders are counted from those.
    std::vector<label> mySizes(G.patches.size(), 0);
    for (std::size_t P = 0; P < G.patches.size(); ++P) {
        const label lp = findPatch(local, G.patches[P].name);
        if (lp >= 0) mySizes[P] = local.patches[static_cast<std::size_t>(lp)].size;
    }
    const std::vector<label> allSizes = allGathervOf(mySizes);
    auto shareOf = [&](int rank, label P) {
        return allSizes[static_cast<std::size_t>(rank) * G.patches.size() + static_cast<std::size_t>(P)];
    };
    for (std::size_t lp = 0; lp < np; ++lp) {
        const Patch& p = local.patches[lp];
        if (p.type != "nonConformalProcessorCyclic") continue;
        const label P = findPatch(G, p.coupling.referPatch);
        if (P < 0 || G.patches[static_cast<std::size_t>(P)].type != "nonConformalCyclic")
            throw std::runtime_error("patch " + p.name + ": referPatch '" + p.coupling.referPatch +
                                     "' is not a nonConformalCyclic patch of the undecomposed mesh");
        const Patch& gp = G.patches[static_cast<std::size_t>(P)];
        const label Q = findPatch(G, gp.coupling.neighbourPatch);
        const int rn = p.coupling.neighbProcNo;
        const ncc::NccTransform tr = nonConformalTransform(gp);
        label tIndex = -1;
        if (tr.rotates) {
            auto it = transformIndex.find(static_cast<std::size_t>(P));
            if (it == transformIndex.end()) {
                it =
                    transformIndex.emplace(static_cast<std::size_t>(P), static_cast<label>(cp.transforms.size())).first;
                cp.transforms.push_back(Tensor(scalar(tr.T.x.x), scalar(tr.T.x.y), scalar(tr.T.x.z), scalar(tr.T.y.x),
                                               scalar(tr.T.y.y), scalar(tr.T.y.z), scalar(tr.T.z.x), scalar(tr.T.z.y),
                                               scalar(tr.T.z.z)));
            }
            tIndex = it->second;
        }
        cp.patchGhostStart[lp] = cp.nGhosts;
        label count = 0;
        const auto& faces = S.polyFaces[static_cast<std::size_t>(P)];
        const auto& nbrFaces = S.polyFaces[static_cast<std::size_t>(Q)];
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const label f = faces[k], fn = nbrFaces[k];
            if (rankOf(f) != me || rankOf(fn) != rn) continue;
            const Vec3 Sf = v3(S.Sf[static_cast<std::size_t>(P)][k]), Cf = v3(S.Cf[static_cast<std::size_t>(P)][k]);
            const Vec3 nSf = v3(S.Sf[static_cast<std::size_t>(Q)][k]), nCf = v3(S.Cf[static_cast<std::size_t>(Q)][k]);
            // As addNonConformalGhosts (OpenFOAM 13's cyclicFvPatch::delta and
            // nonConformalCoupledFvPatch::makeWeights), from the whole mesh.
            const Vec3 d = Cf - ownerCentre(ctx, f);
            const Vec3 dn = nCf - ownerCentre(ctx, fn);
            const scalar magSf = std::max(mag(Sf), rootVs);
            const scalar ndo = dot(Sf / magSf, d);
            const scalar ndn = dot(nSf / (mag(nSf) + vs), dn);
            scalar w;
            if (ndo > vs && ndn > vs) {
                w = ndn / (ndo + ndn);
            } else {
                const scalar mo = mag(d), mn = mag(dn);
                w = mn / (mo + mn);
            }
            ownGeometry.push_back({cp.nGhosts, {Sf, Cf}});
            cp.weight.push_back(w);
            if (tr.rotates) {
                const ncc::D3 rdn = tr.transform({double(dn.x), double(dn.y), double(dn.z)});
                cp.delta.push_back(d - v3(rdn));
            } else {
                cp.delta.push_back(d - dn);
            }
            cp.ghostFace.push_back(ctx.localFaceOf(f));
            cp.ghostTransform.push_back(tIndex);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            plan.slots.push_back(cp.nGhosts);
            slotDonor.push_back({rn, ctx.ownerLocalOf(fn)});
            ++cp.nGhosts;
            ++count;
        }
        cp.stitchedPatchSize[lp] = count;
        // A moving mesh: placeholders up to a fixed capacity, so that the
        // face fields keep their size as the stitch changes (as
        // addMovingNonConformalGhosts), on this side's own cell.
        if (p.coupling.stitchMoving) {
            const label oi = findPatch(local, p.coupling.originalPatch);
            const label gq = findPatch(G, G.patches[static_cast<std::size_t>(Q)].coupling.originalPatch);
            if (oi < 0 || gq < 0) throw std::runtime_error("patch " + p.name + ": original patches not found");
            const Patch& op = local.patches[static_cast<std::size_t>(oi)];
            const label capacity = nonConformalGhostCapacity(op.size, shareOf(rn, gq));
            if (count > capacity)
                throw std::runtime_error("nonConformalProcessorCyclic patch " + p.name + ": " + std::to_string(count) +
                                         " stitched faces, more than the " + std::to_string(capacity) +
                                         " kept for a moving mesh; raise VELA_NCC_GHOST_FACTOR");
            if (op.size > 0) {
                cp.ghostPlaceholder.resize(static_cast<std::size_t>(cp.nGhosts), 0);
                const label f = op.start;
                const label o = local.owner[static_cast<std::size_t>(f)];
                const Vec3 Cf = g.faceCentres[static_cast<std::size_t>(f)];
                const Vec3 d = Cf - g.cellCentres[static_cast<std::size_t>(o)];
                const Vec3 Sf = d * (rootVs / std::max(mag(d), rootVs));
                for (label k = count; k < capacity; ++k) {
                    ownGeometry.push_back({cp.nGhosts, {Sf, Cf}});
                    cp.weight.push_back(scalar(0.5));
                    cp.delta.push_back(scalar(2) * d);
                    cp.ghostFace.push_back(f);
                    cp.ghostTransform.push_back(-1);
                    cp.donorCells.push_back(o);
                    cp.donorWeights.push_back(1);
                    cp.donorFaces.push_back(f);
                    cp.ghostPlaceholder.push_back(1);
                    cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
                    ++cp.nGhosts;
                }
            }
        }
    }
    if (!cp.ghostPlaceholder.empty()) cp.ghostPlaceholder.resize(static_cast<std::size_t>(cp.nGhosts), 0);
    if (!ownGeometry.empty()) {
        cp.ghostOwnGeometry.resize(static_cast<std::size_t>(cp.nGhosts), 0);
        cp.ghostSf.resize(static_cast<std::size_t>(cp.nGhosts), Vec3{});
        cp.ghostCf.resize(static_cast<std::size_t>(cp.nGhosts), Vec3{});
        for (const auto& [gi, sc] : ownGeometry) {
            cp.ghostOwnGeometry[static_cast<std::size_t>(gi)] = 1;
            cp.ghostSf[static_cast<std::size_t>(gi)] = sc.first;
            cp.ghostCf[static_cast<std::size_t>(gi)] = sc.second;
        }
    }

    for (int r = 0; r < nr; ++r) {
        if (sendTo[static_cast<std::size_t>(r)].empty()) continue;
        plan.sendProcs.push_back(r);
        for (label c : sendTo[static_cast<std::size_t>(r)]) plan.sendCells.push_back(c);
        plan.sendOffsets.push_back(static_cast<label>(plan.sendCells.size()));
    }
    std::vector<label> recvBase(static_cast<std::size_t>(nr), 0);
    label nRecv = 0;
    for (int r = 0; r < nr; ++r) {
        if (recvFrom[static_cast<std::size_t>(r)].empty()) continue;
        plan.recvProcs.push_back(r);
        recvBase[static_cast<std::size_t>(r)] = nRecv;
        nRecv += static_cast<label>(recvFrom[static_cast<std::size_t>(r)].size());
        plan.recvOffsets.push_back(nRecv);
    }
    for (const Slot& s : slotDonor) {
        plan.donors.push_back(recvBase[static_cast<std::size_t>(s.rank)] +
                              recvSeen[static_cast<std::size_t>(s.rank)].at(s.cell));
        plan.weights.push_back(scalar(1));
        plan.slotOffsets.push_back(static_cast<label>(plan.donors.size()));
    }
    return plan;
}

}  // namespace vela::parallel
