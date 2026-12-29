// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// polyHexcoreMesh from a snappyHexMeshDict: the translation that lets an
// OpenFOAM case (v1912, v2412 or OpenFOAM 13) be meshed by Vela's own
// mesher without writing a polyHexcoreMeshDict by hand. Settings with no
// counterpart are reported as notices; the translated dictionary can be
// written out (-writeDict) to edit.

#include "poly_hexcore_from_snappy.hpp"

#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/token.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

const char* kFile = "system/snappyHexMeshDict";

std::string num(double v) {
    std::ostringstream os;
    os.precision(12);
    os << v;
    return os.str();
}

std::string vec(const std::array<double, 3>& v) { return "(" + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + ")"; }

double cmpt(const Vec3& p, int k) { return k == 0 ? p.x : k == 1 ? p.y : p.z; }

std::string quoteKey(const io::Entry& e) { return e.quoted() ? "\"" + e.keyword() + "\"" : e.keyword(); }

std::string streamText(const io::Dictionary& d, const std::string& key) { return io::toString(d.lookupStream(key)); }

bool truthy(const io::Dictionary& d, const std::string& key, bool deflt) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) return deflt;
    return d.get<bool>(key);
}

std::array<double, 3> point(const io::Dictionary& d, const std::string& key) {
    const std::vector<double> v = d.get<std::vector<double>>(key);
    if (v.size() != 3) throw std::runtime_error(std::string(kFile) + ": " + key + " is not a point");
    return {v[0], v[1], v[2]};
}

// patchInfo { type t; inGroups (...); } as written.
std::string patchInfo(const io::Dictionary& d) {
    const io::Dictionary* pi = d.findDict("patchInfo");
    if (!pi || !pi->found("type")) return "";
    std::string s = " patchInfo { type " + pi->get<std::string>("type") + ";";
    if (pi->found("inGroups")) s += " inGroups " + streamText(*pi, "inGroups") + ";";
    return s + " }";
}

std::string level2(const io::Dictionary& d, const std::string& what) {
    const std::vector<double> l = d.get<std::vector<double>>("level");
    if (l.size() != 2) throw std::runtime_error(std::string(kFile) + ": " + what + " level is not (min max)");
    return "(" + num(l[0]) + " " + num(l[1]) + ")";
}

// The domain: the box of a uniform blockMesh background (its sides named
// after the patches covering them), else the background mesh itself.
// minEdge: the background's shortest edge (snappyHexMesh's level-0 edge
// length); cubeSpan: the longest side of polyHexcoreMesh's cubes.
std::string domainEntry(const std::string& caseDir, double& cubeEdge, double& minEdge, double& cubeSpan) {
    const fs::path pm = fs::path(caseDir) / "constant" / "polyMesh";
    if (!fs::exists(pm / "points") && !fs::exists(pm / "points.gz"))
        throw std::runtime_error("no background mesh in constant/polyMesh (run blockMesh first)");
    const PolyMesh bg = io::readPolyMesh(pm.string(), nullptr, false);
    minEdge = 1e300;
    for (label f = 0; f < static_cast<label>(bg.nFaces()); ++f) {
        const label* fv = bg.face(f);
        const label nv = bg.faceSize(f);
        for (label i = 0; i < nv; ++i) {
            const auto& a = bg.points[static_cast<std::size_t>(fv[i])];
            const auto& b = bg.points[static_cast<std::size_t>(fv[(i + 1) % nv])];
            double d2 = 0;
            for (int k = 0; k < 3; ++k) d2 += (cmpt(a, k) - cmpt(b, k)) * (cmpt(a, k) - cmpt(b, k));
            if (d2 > 0) minEdge = std::min(minEdge, std::sqrt(d2));
        }
    }
    std::array<double, 3> lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const auto& p : bg.points)
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], cmpt(p, k));
            hi[k] = std::max(hi[k], cmpt(p, k));
        }
    // A uniform box of hexes has its points on a lattice: (nx+1)(ny+1)(nz+1)
    // distinct positions, each coordinate one of n+1 evenly spaced values.
    std::array<std::size_t, 3> n{0, 0, 0};
    std::array<double, 3> h{0, 0, 0};
    bool uniform = bg.nCells > 0;
    for (int k = 0; k < 3; ++k) {
        const double ext = hi[k] - lo[k];
        if (!(ext > 0)) {
            uniform = false;
            n[k] = 1;
            h[k] = 1;
            continue;
        }
        std::set<long long> vals;
        for (const auto& p : bg.points) vals.insert(std::llround((cmpt(p, k) - lo[k]) / ext * 1e7));
        n[k] = std::max<std::size_t>(vals.size(), 2) - 1;
        h[k] = ext / static_cast<double>(n[k]);
        const double step = 1e7 / static_cast<double>(n[k]);
        std::size_t i = 0;
        for (long long v : vals) {
            if (std::fabs(static_cast<double>(v) - static_cast<double>(i) * step) > 1e-3 * step) uniform = false;
            ++i;
        }
    }
    if (uniform && (n[0] + 1) * (n[1] + 1) * (n[2] + 1) != bg.points.size()) uniform = false;
    if (uniform && n[0] * n[1] * n[2] != static_cast<std::size_t>(bg.nCells)) uniform = false;
    // Box-shaped (every boundary face on a side of the bounding box), as a
    // graded blockMesh block is: meshed as the box, with per axis the mean
    // spacing of the background's point planes.
    bool boxShaped = bg.nCells > 0;
    for (const Patch& p : bg.patches)
        for (label f = p.start; f < p.start + p.size && boxShaped; ++f) {
            const label* fv = bg.face(f);
            const label nv = bg.faceSize(f);
            bool onSide = false;
            for (int k = 0; k < 3 && !onSide; ++k) {
                const double tol = 1e-6 * std::max(hi[k] - lo[k], 1e-300);
                for (int sd = 0; sd < 2 && !onSide; ++sd) {
                    const double plane = sd ? hi[k] : lo[k];
                    bool all = true;
                    for (label i = 0; i < nv && all; ++i)
                        all = std::fabs(cmpt(bg.points[static_cast<std::size_t>(fv[i])], k) - plane) < tol;
                    onSide = all;
                }
            }
            boxShaped = onSide;
        }
    if (!uniform && boxShaped) {
        io::notices().approximated(kFile, "castellatedMeshControls",
                                   "the background mesh is a graded box: polyHexcoreMesh meshes the box with cubes of "
                                   "its mean spacing per axis " +
                                       vec(h));
        uniform = true;
    }
    bool plainPatches = true;
    for (const Patch& p : bg.patches)
        if (p.size > 0 && p.type != "patch" && p.type != "wall" && p.type != "symmetryPlane" && p.type != "symmetry")
            plainPatches = false;
    if (!uniform && plainPatches) {
        // Cells of any shape: mesh inside the background's boundary.
        double vol = 1;
        for (int k = 0; k < 3; ++k) vol *= std::max(hi[k] - lo[k], 1e-300);
        cubeEdge = std::cbrt(vol / std::max<double>(static_cast<double>(bg.nCells), 1.0));
        cubeSpan = cubeEdge;
        io::notices().approximated(kFile, "castellatedMeshControls",
                                   "the background mesh is not a uniform box of hexes: polyHexcoreMesh meshes inside "
                                   "its boundary with cubes of " +
                                       num(cubeEdge) + " (the mean cell size)");
        return "domain { background true; cellSize " + num(cubeEdge) + "; }";
    }
    if (!uniform) {
        for (int k = 0; k < 3; ++k) h[k] = (hi[k] - lo[k]) / std::max<double>(std::cbrt(bg.nCells), 1.0);
        io::notices().approximated(kFile, "castellatedMeshControls",
                                   "the background mesh is not a uniform box of hexes and has coupled or special "
                                   "patches: polyHexcoreMesh meshes its bounding box");
    }
    cubeEdge = std::min({h[0], h[1], h[2]});
    cubeSpan = std::max({h[0], h[1], h[2]});
    // Box sides named after the background patches whose faces lie on them.
    static const char* sideNames[6] = {"xMin", "xMax", "yMin", "yMax", "zMin", "zMax"};
    std::array<std::pair<std::string, std::string>, 6> side;
    for (const Patch& p : bg.patches) {
        for (label f = p.start; f < p.start + p.size; ++f) {
            std::array<double, 3> c{0, 0, 0};
            const label* fv = bg.face(f);
            const label nv = bg.faceSize(f);
            for (label i = 0; i < nv; ++i)
                for (int k = 0; k < 3; ++k) c[k] += cmpt(bg.points[static_cast<std::size_t>(fv[i])], k);
            for (int k = 0; k < 3; ++k) c[k] /= static_cast<double>(nv);
            for (int k = 0; k < 3; ++k) {
                const double tol = 1e-6 * (hi[k] - lo[k]);
                for (int s = 0; s < 2; ++s) {
                    const double plane = s ? hi[k] : lo[k];
                    auto& slot = side[static_cast<std::size_t>(2 * k + s)];
                    if (std::fabs(c[k] - plane) < tol && slot.first.empty())
                        slot = {p.name, p.type == "wall"            ? "wall"
                                        : p.type == "symmetryPlane" ? "symmetryPlane"
                                        : p.type == "symmetry"      ? "symmetry"
                                        : p.type == "empty"         ? "empty"
                                                                    : "patch"};
                }
            }
        }
    }
    std::string patches;
    for (int s = 0; s < 6; ++s)
        if (!side[static_cast<std::size_t>(s)].first.empty())
            patches += std::string(" ") + sideNames[s] + " { name " + side[static_cast<std::size_t>(s)].first +
                       "; type " + side[static_cast<std::size_t>(s)].second + "; }";
    return "domain { min " + vec(lo) + "; max " + vec(hi) + "; cellSize " + vec(h) + ";" +
           (patches.empty() ? "" : " patches {" + patches + " }") + " }";
}

}  // namespace

std::string polyHexcoreDictFromSnappy(const std::string& caseDir) {
    io::ParseOptions po;
    po.caseDir = caseDir;
    po.foundation = io::isFoundationCase(caseDir);
    io::Notices& nt = io::notices();
    // Without an OpenFOAM installation the #includeEtc defaults (mesh
    // quality limits, which polyHexcoreMesh does not use) are missing: read
    // them as empty files.
    io::Dictionary shm;
    fs::path stubEtc;
    for (int attempt = 0;; ++attempt) {
        try {
            shm = io::readDictionary((fs::path(caseDir) / kFile).string(), po);
            break;
        } catch (const std::exception& e) {
            const std::string m = e.what();
            const std::string tag = "cannot find etc file '";
            const std::size_t a = m.find(tag);
            if (a == std::string::npos || attempt > 20) throw;
            const std::size_t b = m.find('\'', a + tag.size());
            const std::string name = m.substr(a + tag.size(), b - a - tag.size());
            if (stubEtc.empty()) {
                stubEtc = fs::temp_directory_path() / ("vela-etc-" + std::to_string(::getpid()));
                po.etcDirs.push_back(stubEtc.string());
                if (const char* fe = std::getenv("FOAM_ETC")) po.etcDirs.emplace_back(fe);
                if (const char* w = std::getenv("WM_PROJECT_DIR")) po.etcDirs.push_back(std::string(w) + "/etc");
            }
            fs::create_directories((stubEtc / name).parent_path());
            std::ofstream((stubEtc / name).string()) << "\n";
            nt.approximated(kFile, "#includeEtc " + name, "not found (no OpenFOAM installation): read as empty");
        }
    }
    if (!stubEtc.empty()) {
        std::error_code ec;
        fs::remove_all(stubEtc, ec);
    }
    if (!truthy(shm, "castellatedMesh", true))
        io::refuse("polyHexcoreMesh",
                   "snappyHexMeshDict with castellatedMesh false (polyHexcoreMesh always "
                   "builds the mesh from a background)");
    const io::Dictionary& cmc = shm.subDict("castellatedMeshControls");
    // snap false: snappyHexMesh writes the castellated (staircase) mesh,
    // and so does polyHexcoreMesh with cutCells false.
    const bool snapOn = truthy(shm, "snap", true);
    if (!snapOn)
        nt.approximated(kFile, "snap",
                        "snap false: polyHexcoreMesh writes its staircase core (cutCells false), as "
                        "snappyHexMesh's castellated mesh");

    std::ostringstream out;
    out << "FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }\n"
        << "// Translated by vela polyHexcoreMesh from system/snappyHexMeshDict\n";

    // Geometry. Surface files keep their entries; analytic shapes are
    // copied as they are (the mesher reads snappyHexMesh's keys).
    std::set<std::string> boxes, surfaces;
    out << "geometry\n{\n";
    if (const io::Dictionary* geom = shm.findDict("geometry"))
        for (const io::Entry* e : geom->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            std::string type = g.getOrDefault<std::string>("type", "triSurfaceMesh");
            if (type == "triSurface" || type == "closedTriSurfaceMesh" || type == "closedTriSurface" ||
                type == "distributedTriSurfaceMesh")
                type = "triSurfaceMesh";
            if (type == "collection") type = "searchableSurfaceCollection";
            const std::string name = g.getOrDefault<std::string>("name", e->keyword());
            if (type == "triSurfaceMesh") {
                std::string s = "    " + quoteKey(*e) + " { type triSurfaceMesh; name " + name + ";";
                if (g.found("file")) s += " file \"" + g.get<std::string>("file") + "\";";
                if (const io::Dictionary* rg = g.findDict("regions")) {
                    std::string r;
                    for (const io::Entry* re : rg->entries())
                        if (re->isDict() && re->dict().found("name"))
                            r += " " + quoteKey(*re) + " { name " + re->dict().get<std::string>("name") + "; }";
                    if (!r.empty()) s += " regions {" + r + " }";
                }
                out << s << " }\n";
                surfaces.insert(name);
                surfaces.insert(e->keyword());
            } else if (type == "searchableBox" || type == "box" || type == "searchableSphere" || type == "sphere" ||
                       type == "searchableCylinder" || type == "cylinder" || type == "searchableSurfaceCollection") {
                io::Dictionary copy = g;
                copy.setText("type", type);
                out << "    " << quoteKey(*e) << "\n    {\n";
                copy.write(out, 8);
                out << "    }\n";
                if (type == "searchableBox" || type == "box") {
                    boxes.insert(e->keyword());
                    boxes.insert(name);
                }
                surfaces.insert(name);
                surfaces.insert(e->keyword());
            } else {
                nt.ignored(kFile, "geometry/" + e->keyword(),
                           "geometry type " + type + " is not supported by polyHexcoreMesh; left out");
            }
        }
    out << "}\n";

    bool multiRegion = false;
    std::string sheets;
    double cubeEdge = 0, minEdge = 0, cubeSpan = 0;
    out << domainEntry(caseDir, cubeEdge, minEdge, cubeSpan) << "\n";

    // The point in the fluid.
    if (cmc.found("locationsInMesh")) {
        const io::TokenList& tl = cmc.lookupStream("locationsInMesh");
        std::vector<double> v;
        for (const io::Token& t : tl)
            if (t.isNumber()) v.push_back(t.number());
        // Several locations: a multi-region mesh (one cellZone per
        // location, for splitMeshRegions -cellZones). Every refinement
        // surface without a zone of its own is meshed as an internal zone
        // sheet (regionSheets), so that both of its sides are kept.
        if (v.size() > 3) {
            multiRegion = true;
            std::vector<std::string> names;
            for (const io::Token& t : tl)
                if (t.isStringOrWord()) names.push_back(t.text);
            if (names.size() * 3 != v.size())
                throw std::runtime_error("castellatedMeshControls/locationsInMesh: expected ((x y z) name) entries");
            out << "locationInMesh (" << num(v[0]) << " " << num(v[1]) << " " << num(v[2])
                << ");\nlocationsInMesh\n(\n";
            for (std::size_t i = 0; i < names.size(); ++i)
                out << "    ((" << num(v[3 * i]) << " " << num(v[3 * i + 1]) << " " << num(v[3 * i + 2]) << ") "
                    << names[i] << ")\n";
            out << ");\n";
        }
        if (v.size() == 3) out << "locationInMesh (" << num(v[0]) << " " << num(v[1]) << " " << num(v[2]) << ");\n";
    } else {
        const std::string key = cmc.found("locationInMesh") ? "locationInMesh" : "insidePoint";
        out << "locationInMesh " << vec(point(cmc, key)) << ";\n";
    }

    // Refinement.
    std::string surfs, regs;
    if (const io::Dictionary* rs = cmc.findDict("refinementSurfaces"))
        for (const io::Entry* e : rs->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& s = e->dict();
            std::string t = " " + quoteKey(*e) + " { level " + level2(s, "refinementSurfaces/" + e->keyword()) + ";";
            if (const io::Dictionary* rg = s.findDict("regions")) {
                std::string r;
                for (const io::Entry* re : rg->entries()) {
                    if (!re->isDict()) continue;
                    const io::Dictionary& rd = re->dict();
                    const std::string pi = patchInfo(rd);
                    if (!rd.found("level") && pi.empty()) continue;
                    r += " " + quoteKey(*re) + " {";
                    if (rd.found("level")) r += " level " + level2(rd, "regions/" + re->keyword()) + ";";
                    r += pi + " }";
                }
                if (!r.empty()) t += " regions {" + r + " }";
            }
            for (const char* zk : {"faceZone", "cellZone", "faceType"})
                if (s.found(zk)) t += std::string(" ") + zk + " " + s.get<std::string>(zk) + ";";
            if (multiRegion && !s.found("faceZone") && !s.found("cellZone")) {
                t += " faceZone " + quoteKey(*e) + "; faceType internal;";
                sheets += " " + quoteKey(*e);
            }
            // OpenFOAM 13 writes cellZoneInside as `mode`.
            const std::string side = s.found("cellZoneInside") ? s.get<std::string>("cellZoneInside")
                                     : s.found("mode")         ? s.get<std::string>("mode")
                                                               : "";
            if (!side.empty() && s.found("cellZone")) t += " cellZoneInside " + side + ";";
            if (s.found("insidePoint")) {
                t += " insidePoint " + vec(point(s, "insidePoint")) + ";";
            } else if (s.found("insidePoints")) {
                // v2412: several points (one per disconnected part); the
                // first is used.
                std::vector<double> v;
                for (const io::Token& tk : s.lookupStream("insidePoints"))
                    if (tk.isNumber()) v.push_back(tk.number());
                if (v.size() >= 3) t += " insidePoint (" + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + ");";
                if (v.size() > 3)
                    nt.approximated(kFile,
                                    "castellatedMeshControls/refinementSurfaces/" + e->keyword() + "/insidePoints",
                                    "only the first point is used");
            }
            t += patchInfo(s);
            if (s.found("gapLevel"))
                nt.ignored(kFile, "castellatedMeshControls/refinementSurfaces/" + e->keyword() + "/gapLevel",
                           "gap refinement on surfaces is not supported (only on refinement boxes)");
            if (s.found("curvatureLevel")) t += " curvatureLevel " + streamText(s, "curvatureLevel") + ";";
            surfs += t + " }";
        }
    if (const io::Dictionary* rr = cmc.findDict("refinementRegions"))
        for (const io::Entry* e : rr->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& r = e->dict();
            const std::string mode = r.getOrDefault<std::string>("mode", "inside");
            const std::string where = "castellatedMeshControls/refinementRegions/" + e->keyword();
            if (mode != "inside" && mode != "outside" && mode != "distance") {
                nt.ignored(kFile, where, "refinement region mode " + mode + " is not supported: left out");
                continue;
            }
            if (!surfaces.count(e->keyword())) {
                nt.ignored(kFile, where, "no geometry of that name: left out");
                continue;
            }
            std::string t = " " + quoteKey(*e) + " { mode " + mode + ";";
            if (r.found("levels")) {
                t += " levels " + streamText(r, "levels") + ";";
            } else {
                t += " level " + num(r.get<double>("level")) + ";";
            }
            if (r.found("gapLevel")) {
                if (mode == "inside" && boxes.count(e->keyword())) {
                    t += " gapLevel " + streamText(r, "gapLevel") + ";";
                    if (r.found("gapMode")) t += " gapMode " + r.get<std::string>("gapMode") + ";";
                } else {
                    nt.ignored(kFile, where + "/gapLevel", "gap refinement only on boxes in mode inside");
                }
            }
            for (const char* k : {"levelIncrement", "refinementTolerance"})
                if (r.found(k)) nt.ignored(kFile, where + "/" + k, "not supported by polyHexcoreMesh; left out");
            regs += t + " }";
        }
    // limitRegions: boxes cap the surface refinement inside (or outside).
    std::string lims;
    if (const io::Dictionary* lr = cmc.findDict("limitRegions"))
        for (const io::Entry* e : lr->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& r = e->dict();
            const std::string mode = r.getOrDefault<std::string>("mode", "inside");
            const io::Dictionary* g = shm.subDict("geometry").findDict(e->keyword());
            const std::string where = "castellatedMeshControls/limitRegions/" + e->keyword();
            if (!g || g->getOrDefault<std::string>("type", "") != "box" || (mode != "inside" && mode != "outside")) {
                nt.ignored(kFile, where, "only boxes in mode inside or outside limit refinement; left out");
                continue;
            }
            std::vector<double> v;
            for (const io::Token& tk : r.lookupStream("levels"))
                if (tk.isNumber()) v.push_back(tk.number());
            if (v.size() < 2) {
                nt.ignored(kFile, where, "no levels; left out");
                continue;
            }
            if (v.size() > 2)
                nt.approximated(kFile, where + "/levels", "the first level is used, whatever the distance");
            lims += " " + quoteKey(*e) + " { mode " + mode + "; level " + num(v[1]) + "; }";
            nt.approximated(kFile, where, "limits the refinement of surfaces only, not of refinement regions");
        }
    // snappyHexMesh keeps each level n of the background's shortest edges
    // (scaled to the level) deep around finer cells: nCellsBetweenLevels is
    // a distance, not a count of cubes. polyHexcoreMesh's buffer of b cubes
    // at the level being split gives about 2(b + 1) cells of the new level
    // next to a surface and b + 1 of each coarser level: b about n_eff / 2
    // (rounded so that n = 2 keeps a buffer, as its coarser levels need).
    const double nSnappy = cmc.getOrDefault<double>("nCellsBetweenLevels", 1.0);
    const double nEff = nSnappy * (cubeSpan > 0 && minEdge < 1e299 ? minEdge / cubeSpan : 1.0);
    const int nBetween = 1 + static_cast<int>(std::floor(std::max(0.0, nEff) / 2 + 0.25));
    if (std::fabs(nBetween - nSnappy) > 1e-9)
        nt.approximated(kFile, "castellatedMeshControls/nCellsBetweenLevels",
                        "snappyHexMesh keeps " + num(nSnappy) + " level-0 edges of " + num(minEdge) +
                            " (scaled to each level) between levels; polyHexcoreMesh uses nCellsBetweenLevels " +
                            std::to_string(nBetween) + " for about the same depth");
    out << "refinement\n{\n    surfaces {" << surfs << " }\n    regions {" << regs << " }\n"
        << (lims.empty() ? std::string() : "    limits {" + lims + " }\n") << "    resolveFeatureAngle "
        << num(cmc.getOrDefault<double>("resolveFeatureAngle", 30.0)) << ";\n"
        << "    nCellsBetweenLevels " << nBetween
        << ";\n"
        // snappyHexMesh refines both cells of every face whose centre-to-
        // centre line crosses a surface.
        << "    surfaceMarking centreLines;\n"
        // and its curvature test between neighbouring cells.
        << "    curvatureNeighbours true;\n}\n"
        << "cutCells " << (snapOn ? "true" : "false") << ";\n";
    if (!sheets.empty()) out << "regionSheets (" << sheets << " );\n";
    nt.ignored(cmc, "features",
               "feature-edge refinement and snapping are not needed: sharp edges come from the surface "
               "(sharpEdgeAngle)");
    for (const char* k : {"gapLevelIncrement", "faceZoneControls", "blockLevel"})
        nt.ignored(cmc, k, "not supported by polyHexcoreMesh; left out");
    if (snapOn) nt.ignored(shm, "snapControls", "polyHexcoreMesh cuts cells at the surface instead of snapping");
    nt.ignored(shm, "meshQualityControls", "polyHexcoreMesh applies its own quality limits");

    // Layers: one count everywhere (the largest asked for).
    if (truthy(shm, "addLayers", false)) {
        const io::Dictionary* alc = shm.findDict("addLayersControls");
        const io::Dictionary* lay = alc ? alc->findDict("layers") : nullptr;
        std::set<long> counts;
        std::string L;
        if (lay)
            for (const io::Entry* e : lay->entries())
                if (e->isDict() && e->dict().found("nSurfaceLayers")) {
                    const long n = std::lround(e->dict().get<double>("nSurfaceLayers"));
                    if (n > 0) counts.insert(n);
                }
        const long nMax = counts.empty() ? 0 : *counts.rbegin();
        if (counts.size() > 1)
            nt.approximated(kFile, "addLayersControls/layers",
                            "different nSurfaceLayers per patch: " + std::to_string(nMax) + " layers on all of them");
        if (lay)
            for (const io::Entry* e : lay->entries())
                if (e->isDict() && e->dict().found("nSurfaceLayers"))
                    L += " " + quoteKey(*e) + " { nSurfaceLayers " +
                         std::to_string(std::lround(e->dict().get<double>("nSurfaceLayers")) > 0 ? nMax : 0) + "; }";
        if (!L.empty() && nMax > 0) {
            out << "addLayers true;\nlayers {" << L << " }\n";
            std::string lc = " unmatchedLayers ignore;";
            if (alc && alc->getOrDefault<bool>("relativeSizes", true)) {
                if (alc->found("expansionRatio"))
                    lc += " expansionRatio " + num(alc->get<double>("expansionRatio")) + ";";
                if (alc->found("finalLayerThickness"))
                    lc += " finalLayerThickness " + num(alc->get<double>("finalLayerThickness")) + ";";
            } else if (alc) {
                nt.approximated(kFile, "addLayersControls/relativeSizes",
                                "absolute layer sizes are not supported: the default relative sizes are used");
            }
            out << "layerControls {" << lc << " }\n";
        }
    }
    return out.str();
}

}  // namespace vela::utilities
