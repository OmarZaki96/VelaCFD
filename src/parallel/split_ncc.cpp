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

// The couples' part of the whole mesh (see DecomposedNcc::region).
struct DecomposedNcc::CoupleRegion {
    // The stitch's mesh: the faces (whole-mesh numbers in stitchFace, in
    // ascending order, so that each patch's faces stay together and in
    // order) with the whole mesh's point numbers (only the points of
    // `points` are kept current).
    ncc::StitchMesh mesh;
    std::vector<label> stitchFace;
    std::vector<ncc::NccCoupleSpec> specs;
    // The points the region uses (whole-mesh numbers), and this processor's
    // own ones among them (local numbers) with their whole-mesh numbers
    // gathered from every processor.
    std::vector<label> points;
    std::vector<label> sendLocal, gatheredPoint;
    // The cells next to the original faces: their faces as the owner and as
    // the neighbour (each in ascending order), their centres, and the
    // region index of a whole-mesh cell (-1: none).
    std::vector<label> cells;
    std::vector<std::vector<label>> ownFaces, nbrFaces;
    std::vector<Vec3> centres;
    std::vector<label> cellIndex;
    // The stitch, in whole-mesh face numbers.
    std::shared_ptr<ncc::StitchResult> stitch;
};

namespace {

// The couple specs and cyclic pairs of a whole mesh (as
// stitchNonConformalCouples builds them).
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

// The region of ctx's whole mesh (collective: the gathered point numbers).
void buildRegion(DecomposedNcc& ctx) {
    const PolyMesh& G = ctx.global;
    auto R = std::make_shared<DecomposedNcc::CoupleRegion>();
    R->specs = coupleSpecs(G);
    if (R->specs.empty())
        throw std::runtime_error("non-conformal couples in a decomposed run: the undecomposed mesh has none");
    const std::size_t nP = G.points.size(), nF = static_cast<std::size_t>(G.nFaces());
    // The original and cyclic patches' points; the faces touching them.
    std::vector<char> patchPoint(nP, 0), wanted(nF, 0), pointUsed(nP, 0);
    std::vector<char> orig(G.patches.size(), 0);
    for (const ncc::NccCoupleSpec& sp : R->specs) orig[static_cast<std::size_t>(sp.origPatch)] = 1;
    const std::vector<ncc::StitchMesh::Cyclic> cyclics = stitchCyclics(G);
    for (const auto& cy : cyclics)
        orig[static_cast<std::size_t>(cy.patch)] = orig[static_cast<std::size_t>(cy.nbrPatch)] = 1;
    for (std::size_t pi = 0; pi < G.patches.size(); ++pi) {
        if (!orig[pi]) continue;
        const Patch& p = G.patches[pi];
        for (label f = p.start; f < p.start + p.size; ++f)
            for (label k = 0; k < G.faceSize(f); ++k) patchPoint[static_cast<std::size_t>(G.face(f)[k])] = 1;
    }
    for (std::size_t f = 0; f < nF; ++f) {
        const label* v = G.face(static_cast<label>(f));
        for (label k = 0; k < G.faceSize(static_cast<label>(f)); ++k)
            if (patchPoint[static_cast<std::size_t>(v[k])]) {
                wanted[f] = 1;
                break;
            }
    }
    // The cells next to the original faces, and their faces.
    R->cellIndex.assign(static_cast<std::size_t>(G.nCells), -1);
    for (const ncc::NccCoupleSpec& sp : R->specs) {
        const Patch& p = G.patches[static_cast<std::size_t>(sp.origPatch)];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label c = G.owner[static_cast<std::size_t>(f)];
            if (R->cellIndex[static_cast<std::size_t>(c)] >= 0) continue;
            R->cellIndex[static_cast<std::size_t>(c)] = static_cast<label>(R->cells.size());
            R->cells.push_back(c);
        }
    }
    R->ownFaces.resize(R->cells.size());
    R->nbrFaces.resize(R->cells.size());
    for (std::size_t f = 0; f < nF; ++f) {
        const label o = R->cellIndex[static_cast<std::size_t>(G.owner[f])];
        if (o >= 0) R->ownFaces[static_cast<std::size_t>(o)].push_back(static_cast<label>(f));
        if (static_cast<label>(f) < G.nInternalFaces()) {
            const label n = R->cellIndex[static_cast<std::size_t>(G.neighbour[f])];
            if (n >= 0) R->nbrFaces[static_cast<std::size_t>(n)].push_back(static_cast<label>(f));
        }
    }
    auto usePoints = [&](label f) {
        for (label k = 0; k < G.faceSize(f); ++k) pointUsed[static_cast<std::size_t>(G.face(f)[k])] = 1;
    };
    for (std::size_t c = 0; c < R->cells.size(); ++c) {
        for (label f : R->ownFaces[c]) usePoints(f);
        for (label f : R->nbrFaces[c]) usePoints(f);
    }
    // The stitch's mesh.
    ncc::StitchMesh& sm = R->mesh;
    sm.points.assign(nP, ncc::D3{});
    sm.faceOffsets.push_back(0);
    for (std::size_t f = 0; f < nF; ++f) {
        if (!wanted[f]) continue;
        usePoints(static_cast<label>(f));
        R->stitchFace.push_back(static_cast<label>(f));
        const label* v = G.face(static_cast<label>(f));
        sm.faceVertices.insert(sm.faceVertices.end(), v, v + G.faceSize(static_cast<label>(f)));
        sm.faceOffsets.push_back(static_cast<int>(sm.faceVertices.size()));
        sm.owner.push_back(static_cast<int>(G.owner[f]));
        if (static_cast<label>(f) < G.nInternalFaces()) ++sm.nInternalFaces;
    }
    for (const Patch& p : G.patches) {
        const auto lo = std::lower_bound(R->stitchFace.begin(), R->stitchFace.end(), p.start);
        const auto hi = std::lower_bound(R->stitchFace.begin(), R->stitchFace.end(), p.start + p.size);
        sm.patches.push_back({static_cast<int>(lo - R->stitchFace.begin()), static_cast<int>(hi - lo)});
    }
    sm.cyclics = cyclics;
    for (std::size_t q = 0; q < nP; ++q)
        if (pointUsed[q]) R->points.push_back(static_cast<label>(q));
    // This processor's points of the region, every processor's gathered.
    for (std::size_t i = 0; i < ctx.pointAddr.size(); ++i)
        if (pointUsed[static_cast<std::size_t>(ctx.pointAddr[i])]) R->sendLocal.push_back(static_cast<label>(i));
    std::vector<label> mine;
    mine.reserve(R->sendLocal.size());
    for (label i : R->sendLocal) mine.push_back(ctx.pointAddr[static_cast<std::size_t>(i)]);
    R->gatheredPoint = allGathervOf(mine);
    for (label q : R->points) {
        const Vec3& x = G.points[static_cast<std::size_t>(q)];
        sm.points[static_cast<std::size_t>(q)] = {double(x.x), double(x.y), double(x.z)};
    }
    ctx.couples = std::move(R);
    ctx.geometryValid = false;
}

// The region's cell centres and stitch at the current points: the cells as
// computePolyGeometry makes them (the same operations in the same order),
// the stitch as stitchNonConformalCouples (on the region's faces).
void ensureGlobalGeometry(DecomposedNcc& ctx) {
    if (ctx.geometryValid && !ctx.mapped) return;
    if (ctx.mapped) {
        // Couples between regions: the whole mesh, stitched with the
        // other regions' (made again at every computeGeometry).
        ctx.globalGeometry = computeGeometry(ctx.global);
        if (!ctx.globalGeometry.stitch)
            throw std::runtime_error("non-conformal couples in a decomposed run: the undecomposed mesh has none");
        ctx.geometryValid = true;
        return;
    }
    if (!ctx.couples) buildRegion(ctx);
    DecomposedNcc::CoupleRegion& R = *ctx.couples;
    const PolyMesh& G = ctx.global;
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
    ncc::StitchResult S = ncc::stitch(R.mesh, R.specs);
    for (auto& faces : S.polyFaces)
        for (int& f : faces) f = static_cast<int>(R.stitchFace[static_cast<std::size_t>(f)]);
    for (int& f : S.changedFaces) f = static_cast<int>(R.stitchFace[static_cast<std::size_t>(f)]);
    R.stitch = std::make_shared<ncc::StitchResult>(std::move(S));
    ctx.geometryValid = true;
}

// The centre of whole-mesh cell c (one next to an original face).
const Vec3& regionCentre(const DecomposedNcc& ctx, label c) {
    if (ctx.mapped) return ctx.globalGeometry.cellCentres[static_cast<std::size_t>(c)];
    const label i = ctx.couples->cellIndex[static_cast<std::size_t>(c)];
    if (i < 0) throw std::logic_error("non-conformal couples: a cell outside the couples' region");
    return ctx.couples->centres[static_cast<std::size_t>(i)];
}

// The stitch of the whole mesh (couples between regions) or of the
// couples' region.
const ncc::StitchResult& contextStitch(const DecomposedNcc& ctx) {
    return ctx.mapped ? *ctx.globalGeometry.stitch : *ctx.couples->stitch;
}

}  // namespace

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

// The processor of the neighbour face's cell of each stitched face of a
// couple between regions (whole-mesh stitch order).
std::vector<int> mappedNeighbourRanks(const DecomposedNcc& ctx, const ncc::StitchResult& S, std::size_t P) {
    const Patch& gp = ctx.global.patches[P];
    const std::shared_ptr<DecomposedNcc> nbr = neighbourRegionNcc(ctx, gp.coupling.neighbourRegion);
    const auto& nbrFaces = S.nbrPolyFaces[P];
    std::vector<int> rn(nbrFaces.size());
    for (std::size_t k = 0; k < nbrFaces.size(); ++k)
        rn[k] = nbr->cellRank[static_cast<std::size_t>(nbr->global.owner[static_cast<std::size_t>(nbrFaces[k])])];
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
    const ncc::StitchResult& S = *ctx.globalGeometry.stitch;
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
        roOf[k] = ctx.cellRank[static_cast<std::size_t>(G.owner[static_cast<std::size_t>(faces[k])])];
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
        std::ostringstream quiet;
        utilities::ReconstructedMesh R = utilities::reconstructProcessorMeshes13(dirs, quiet, "");
        // The merged patches take their couplings as a boundary file gives
        // them (originalPatch, neighbourPatch, transforms, ...).
        {
            std::string b = io::fileHeader("polyBoundaryMesh", "constant/polyMesh", "boundary", io::WriteOptions{});
            b += std::to_string(R.mesh.patches.size()) + "\n(\n";
            // (every processor holds every patch of the complete mesh, with
            // the same entries: take them as the first processor has them)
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
            const fs::path tmp =
                fs::temp_directory_path() / ("vela-ncc-" + std::to_string(::getpid()) + "-" + std::to_string(myRank()));
            fs::create_directories(tmp);
            io::writeFileContents((tmp / "boundary").string(), b, false);
            R.mesh.patches.clear();
            io::readBoundary(tmp.string(), &R.mesh.patches);
            std::error_code ec;
            fs::remove_all(tmp, ec);
        }
        const auto me = static_cast<std::size_t>(myRank());
        std::vector<label> faceAddr;
        std::vector<char> faceFlip;
        for (label v : R.faceAddr[me]) {
            faceAddr.push_back((v < 0 ? -v : v) - 1);
            faceFlip.push_back(v < 0 ? 1 : 0);
        }
        auto ctx = makeDecomposedNcc(local, std::move(R.mesh), std::move(R.cellAddr[me]), std::move(R.pointAddr[me]),
                                     std::move(faceAddr), std::move(faceFlip), localPolyMeshDir);
        ctx->globalDir = globalPolyMeshDir;
        ctx->localDir = localPolyMeshDir;
        return ctx;
    }
    if (!io::fileExists(globalPolyMeshDir + "/faces"))
        throw std::runtime_error("non-conformal couples in a decomposed run need the undecomposed mesh " +
                                 globalPolyMeshDir);
    std::vector<label> faceAddr;
    std::vector<char> faceFlip;
    for (label v : io::readSetLabels(localPolyMeshDir + "/faceProcAddressing")) {
        // 1-based, negative where this processor sees the face from its
        // neighbour side.
        faceAddr.push_back((v < 0 ? -v : v) - 1);
        faceFlip.push_back(v < 0 ? 1 : 0);
    }
    auto ctx = makeDecomposedNcc(local, io::readPolyMesh(globalPolyMeshDir),
                                 io::readSetLabels(localPolyMeshDir + "/cellProcAddressing"),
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
    ctx->global = std::move(global);
    ctx->cellAddr = std::move(cellAddr);
    ctx->pointAddr = std::move(pointAddr);
    ctx->faceAddr = std::move(faceAddr);
    ctx->faceFlip = std::move(faceFlip);
    for (const Patch& p : ctx->global.patches) ctx->mapped = ctx->mapped || p.type == "nonConformalMappedWall";
    const PolyMesh& G = ctx->global;
    if (static_cast<label>(ctx->cellAddr.size()) != local.nCells ||
        static_cast<label>(ctx->faceAddr.size()) != local.nFaces() || ctx->pointAddr.size() != local.points.size())
        throw std::runtime_error("non-conformal couples in a decomposed run: " + where +
                                 " addressing does not match the processor mesh");
    for (label c : ctx->cellAddr)
        if (c < 0 || c >= G.nCells) throw std::runtime_error("cellProcAddressing out of range");
    for (label f : ctx->faceAddr)
        if (f < 0 || f >= G.nFaces()) throw std::runtime_error("faceProcAddressing out of range");
    ctx->localFace.assign(static_cast<std::size_t>(G.nFaces()), -1);
    for (std::size_t f = 0; f < ctx->faceAddr.size(); ++f)
        ctx->localFace[static_cast<std::size_t>(ctx->faceAddr[f])] = static_cast<label>(f);
    // Every processor's cells.
    std::vector<int> counts;
    const std::vector<label> all = allGathervOf(ctx->cellAddr, &counts);
    ctx->cellRank.assign(static_cast<std::size_t>(G.nCells), -1);
    ctx->cellLocal.assign(static_cast<std::size_t>(G.nCells), -1);
    std::size_t k = 0;
    for (int r = 0; r < static_cast<int>(counts.size()); ++r)
        for (int i = 0; i < counts[static_cast<std::size_t>(r)]; ++i, ++k) {
            const label c = all[k];
            ctx->cellRank[static_cast<std::size_t>(c)] = r;
            ctx->cellLocal[static_cast<std::size_t>(c)] = i;
        }
    for (int r : ctx->cellRank)
        if (r < 0) throw std::runtime_error("non-conformal couples in a decomposed run: a cell on no processor");
    if (!ctx->mapped) buildRegion(*ctx);  // (collective)
    return ctx;
}

void setActiveDecomposedNcc(std::shared_ptr<DecomposedNcc> ctx) { activeContext() = std::move(ctx); }
std::shared_ptr<DecomposedNcc> activeDecomposedNcc() { return activeContext(); }

void updateDecomposedNccPoints(DecomposedNcc& ctx, const PolyMesh& local) {
    if (ctx.mapped) {
        // Couples between regions: every point (the whole-mesh stitch and
        // the previous points of the wall velocity).
        std::vector<int> counts;
        const std::vector<label> addr = allGathervOf(ctx.pointAddr, &counts);
        const std::vector<Vec3> pts = allGathervOf(local.points);
        ctx.previousPoints = ctx.global.points;
        for (std::size_t i = 0; i < addr.size(); ++i) ctx.global.points[static_cast<std::size_t>(addr[i])] = pts[i];
    } else {
        if (!ctx.couples) buildRegion(ctx);
        DecomposedNcc::CoupleRegion& R = *ctx.couples;
        // Only the region's points (each processor sends its own).
        std::vector<Vec3> mine;
        mine.reserve(R.sendLocal.size());
        for (label i : R.sendLocal) mine.push_back(local.points[static_cast<std::size_t>(i)]);
        const std::vector<Vec3> pts = allGathervOf(mine);
        for (std::size_t i = 0; i < pts.size(); ++i) {
            const std::size_t q = static_cast<std::size_t>(R.gatheredPoint[i]);
            ctx.global.points[q] = pts[i];
            R.mesh.points[q] = {double(pts[i].x), double(pts[i].y), double(pts[i].z)};
        }
    }
    ctx.geometryValid = false;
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
    auto rankOf = [&](label gf) {
        return ctx.cellRank[static_cast<std::size_t>(G.owner[static_cast<std::size_t>(gf)])];
    };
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
            const label lf = ctx.localFace[static_cast<std::size_t>(f)];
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
            const label lf = ctx.localFace[static_cast<std::size_t>(f)];
            if (lf < 0) throw std::logic_error("stitchDecomposed: original face not on its owner's processor");
            R->polyFaces[static_cast<std::size_t>(lp)].push_back(static_cast<int>(lf));
            R->Sf[static_cast<std::size_t>(lp)].push_back(S.Sf[P][k]);
            R->Cf[static_cast<std::size_t>(lp)].push_back(S.Cf[P][k]);
            R->nbrPolyFaces[static_cast<std::size_t>(lp)].push_back(S.nbrPolyFaces[P][k]);
        }
        R->pairOrigSize[static_cast<std::size_t>(lp)] = S.pairOrigSize[P];
    }
    for (std::size_t i = 0; i < S.changedFaces.size(); ++i) {
        const label lf = ctx.localFace[static_cast<std::size_t>(S.changedFaces[i])];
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
    auto ownerOf = [&](label gf) { return G.owner[static_cast<std::size_t>(gf)]; };
    auto rankOf = [&](label gf) { return ctx.cellRank[static_cast<std::size_t>(ownerOf(gf))]; };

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
            const label cell = ctx.cellLocal[static_cast<std::size_t>(ownerOf(nbrFaces[k]))];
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
            const label o = ownerOf(f), on = ownerOf(fn);
            const Vec3 Sf = v3(S.Sf[static_cast<std::size_t>(P)][k]), Cf = v3(S.Cf[static_cast<std::size_t>(P)][k]);
            const Vec3 nSf = v3(S.Sf[static_cast<std::size_t>(Q)][k]), nCf = v3(S.Cf[static_cast<std::size_t>(Q)][k]);
            // As addNonConformalGhosts (OpenFOAM 13's cyclicFvPatch::delta and
            // nonConformalCoupledFvPatch::makeWeights), from the whole mesh.
            const Vec3 d = Cf - regionCentre(ctx, o);
            const Vec3 dn = nCf - regionCentre(ctx, on);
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
            cp.ghostFace.push_back(ctx.localFace[static_cast<std::size_t>(f)]);
            cp.ghostTransform.push_back(tIndex);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            plan.slots.push_back(cp.nGhosts);
            slotDonor.push_back({rn, ctx.cellLocal[static_cast<std::size_t>(on)]});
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
