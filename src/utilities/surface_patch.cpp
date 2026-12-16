// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfacePatch`: OpenFOAM v1912's surfacePatch with the autoPatch
// modifier. system/surfacePatchDict lists triSurfaceMesh geometry and, per
// surface, a modifier for all regions (`type`) and/or per region
// (`regions { <name or "regex"> { type autoPatch; featureAngle a; } }`).
// autoPatch (searchableSurfaceModifiers::autoPatch):
//  - surfaceFeatures of the whole surface with included angle
//    180 - featureAngle: edges without exactly two triangles and edges
//    between regions are region edges; edges whose triangle normals' dot
//    product is below cos(featureAngle) are internal (the second centre on
//    the first normal's side) or external; feature points are points with
//    more than two feature edges, or two at an angle; the counts are logged;
//  - each listed region is flood-filled from its lowest triangle across
//    non-feature edges; the seed itself is only marked when a neighbour
//    reaches it, so one-triangle zones keep their region; with more than one
//    zone, the zones become new regions <name><i> appended to the patches;
//  - region names (and regex matches) are those the surface was read with;
//  - a changed surface is written beside it as <stem>_patched.<ext>.
// The cut modifier, geometry other than triSurfaceMesh and renamed or
// scaled surfaces are refused.
#include "vela/utilities/surface_patch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfacePatch";
constexpr double kPi = 3.14159265358979323846;

using P3 = std::array<double, 3>;
P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

struct Surf {
    std::string name;  // geometry keyword (file in constant/triSurface)
    TriSurfaceData data;
    std::vector<std::string> patches;
};

// searchableSurfaceModifiers::autoPatch::modify on `regions`.
bool autoPatch(Surf& s, const std::vector<int>& regions, double featureAngle, std::ostream& os) {
    TriSurfaceData& d = s.data;
    std::vector<std::vector<label>> faces(d.faces.size());
    for (std::size_t f = 0; f < d.faces.size(); ++f) faces[f] = {d.faces[f][0], d.faces[f][1], d.faces[f][2]};
    const PrimitivePatch pp(faces);
    std::vector<PPoint> lp(pp.nPoints());
    for (std::size_t i = 0; i < lp.size(); ++i) lp[i] = d.points[static_cast<std::size_t>(pp.meshPoints[i])];
    const std::size_t nF = faces.size(), nE = pp.edges.size();
    std::vector<P3> normals(nF), centres(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        normals[f] = faceUnitNormal(pp.localFaces[f], lp);
        const P3& a = d.points[static_cast<std::size_t>(d.faces[f][0])];
        const P3& b = d.points[static_cast<std::size_t>(d.faces[f][1])];
        const P3& c = d.points[static_cast<std::size_t>(d.faces[f][2])];
        // triangle::centre: (1/3)*(a + b + c)
        for (int k = 0; k < 3; ++k) centres[f][k] = (1.0 / 3.0) * (a[k] + b[k] + c[k]);
    }
    // surfaceFeatures(surf, 180 - featureAngle)
    const double includedAngle = 180.0 - featureAngle;
    const double minCos = std::cos((180.0 - includedAngle) * kPi / 180.0);
    const bool selectAll = std::abs(minCos - 1.0) < 1e-15;
    enum { NONE, REGION, EXTERNAL, INTERNAL };
    std::vector<int> stat(nE, NONE);
    for (std::size_t e = 0; e < nE; ++e) {
        const auto& ef = pp.edgeFaces[e];
        if (ef.size() != 2) {
            stat[e] = REGION;
            continue;
        }
        const auto f0 = static_cast<std::size_t>(ef[0]), f1 = static_cast<std::size_t>(ef[1]);
        if (d.region[f0] != d.region[f1]) {
            stat[e] = REGION;
        } else if (selectAll || dot(normals[f0], normals[f1]) < minCos) {
            stat[e] = dot(sub(centres[f1], centres[f0]), normals[f0]) >= 0.0 ? INTERNAL : EXTERNAL;
        }
    }
    long nRegion = 0, nExternal = 0, nInternal = 0;
    for (int st : stat) {
        if (st == REGION) ++nRegion;
        if (st == EXTERNAL) ++nExternal;
        if (st == INTERNAL) ++nInternal;
    }
    long nFeatPoints = 0;
    for (std::size_t p = 0; p < pp.nPoints(); ++p) {
        int nFeat = 0;
        for (label e : pp.pointEdges[p])
            if (stat[static_cast<std::size_t>(e)] != NONE) ++nFeat;
        if (nFeat > 2) {
            ++nFeatPoints;
        } else if (nFeat == 2) {
            std::vector<P3> vecs;
            for (label e : pp.pointEdges[p]) {
                if (stat[static_cast<std::size_t>(e)] == NONE) continue;
                const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                const P3 v = sub(lp[static_cast<std::size_t>(ed[1])], lp[static_cast<std::size_t>(ed[0])]);
                const double m = std::sqrt(dot(v, v));
                if (m > 1e-15) vecs.push_back({v[0] / m, v[1] / m, v[2] / m});
            }
            if (vecs.size() == 2 && std::abs(dot(vecs[0], vecs[1])) < minCos) ++nFeatPoints;
        }
    }
    os << "\nFeature set:\n    feature points : " << nFeatPoints
       << "\n    feature edges  : " << (nRegion + nExternal + nInternal)
       << "\n    of which\n        region edges   : " << nRegion << "\n        external edges : " << nExternal
       << "\n        internal edges : " << nInternal << "\n\n";

    bool changed = false;
    for (int regionI : regions) {
        std::vector<label> zone(nF, -1);
        label nSub = 0;
        for (std::size_t f0 = 0; f0 < nF; ++f0) {
            if (d.region[f0] != regionI || zone[f0] != -1) continue;
            // v1912 PatchTools::markZone never marks the seed face itself: it is
            // only marked when a neighbour reaches back to it, so a sub region of
            // one face keeps its original region.
            std::vector<label> front{static_cast<label>(f0)};
            while (!front.empty()) {
                std::vector<label> next;
                for (label f : front)
                    for (label e : pp.faceEdges[static_cast<std::size_t>(f)]) {
                        if (stat[static_cast<std::size_t>(e)] != NONE) continue;
                        for (label g : pp.edgeFaces[static_cast<std::size_t>(e)]) {
                            if (zone[static_cast<std::size_t>(g)] == -1) {
                                zone[static_cast<std::size_t>(g)] = nSub;
                                next.push_back(g);
                            } else if (zone[static_cast<std::size_t>(g)] != nSub) {
                                io::refuse(kTool, "a zone crossing into another (OpenFOAM aborts)");
                            }
                        }
                    }
                front.swap(next);
            }
            ++nSub;
        }
        const std::string rname = s.patches[static_cast<std::size_t>(regionI)];
        os << "For region " << rname << " detected sub regions " << nSub << "\n";
        if (nSub > 1) {
            const int nOld = static_cast<int>(s.patches.size());
            for (label k = 0; k < nSub; ++k) {
                s.patches.push_back(rname + std::to_string(k));
                os << "For region " << rname << " creating region " << s.patches.back() << "\n";
            }
            for (std::size_t f = 0; f < nF; ++f)
                if (zone[f] != -1) d.region[f] = nOld + static_cast<int>(zone[f]);
            changed = true;
        }
    }
    return changed;
}

}  // namespace

int runSurfacePatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    std::string dictPath;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfacePatch [-case <dir>] [-dict <file>]\n"
                             "Split surface regions into patches at feature edges (system/surfacePatchDict),\n"
                             "as OpenFOAM's surfacePatch does with the autoPatch modifier.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        (void)control;
        const fs::path dictFile = dictPath.empty()
                                      ? root / "system" / "surfacePatchDict"
                                      : (fs::path(dictPath).is_absolute() ? fs::path(dictPath) : root / dictPath);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictFile.string(), po);
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\n";

        // searchableSurfaces: triSurfaceMesh entries of `geometry`.
        const io::Dictionary& geom = dict.subDict("geometry");
        std::vector<Surf> surfs;
        for (const io::Entry* e : geom.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            const std::string type = g.get<std::string>("type");
            if (type != "triSurfaceMesh") io::refuse(kTool, "geometry type " + type + " (only triSurfaceMesh)");
            for (const io::Entry* ge : g.entries())
                if (ge->keyword() != "type")
                    io::refuse(kTool, "geometry entry " + ge->keyword() + " of " + e->keyword());
            Surf s;
            s.name = e->keyword();
            const fs::path file = root / "constant" / "triSurface" / s.name;
            s.data = readTriSurface(file.string(), kTool);
            s.patches = patchNames(s.data);
            surfs.push_back(std::move(s));
        }
        for (const io::Entry* e : dict.entries())
            if (e->keyword() == "singleRegionName") e->markUsed();

        const io::Dictionary& surfaces = dict.subDict("surfaces");
        auto makeModifier = [&](const io::Dictionary& md) {
            const std::string type = md.get<std::string>("type");
            if (type != "autoPatch") io::refuse(kTool, "modifier type " + type + " (only autoPatch)");
            return md.get<double>("featureAngle");
        };
        for (const io::Entry* e : surfaces.entries()) {
            if (!e->isDict()) continue;
            Surf* s = nullptr;
            for (Surf& c : surfs)
                if (c.name == e->keyword()) s = &c;
            if (!s) throw std::runtime_error("surfaces/" + e->keyword() + ": no geometry of that name");
            const io::Dictionary& sd = e->dict();
            bool changed = false;
            // triSurfaceMesh::regions() caches the names on first use, so every
            // modifier selects among the regions the surface was read with.
            const std::vector<std::string> readRegions = s->patches;
            if (sd.found("type")) {
                const double fa = makeModifier(sd);
                std::vector<int> all(readRegions.size());
                for (std::size_t r = 0; r < all.size(); ++r) all[r] = static_cast<int>(r);
                if (autoPatch(*s, all, fa, os)) changed = true;
            }
            if (sd.found("regions")) {
                const io::Dictionary& rd = sd.subDict("regions");
                for (const io::Entry* re : rd.entries()) {
                    const double fa = makeModifier(re->dict());
                    std::vector<int> ids;
                    for (std::size_t r = 0; r < readRegions.size(); ++r)
                        if (re->isPattern() ? re->matches(readRegions[r]) : re->keyword() == readRegions[r])
                            ids.push_back(static_cast<int>(r));
                    if (autoPatch(*s, ids, fa, os)) changed = true;
                }
            }
            if (changed) {
                const fs::path n(s->name);
                const std::string ext = n.has_extension() ? n.extension().string().substr(1) : "";
                const std::string out = n.stem().string() + "_patched." + ext;
                if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
                    io::refuse(kTool, "writing surface format ." + ext + " is not supported yet");
                os << "Writing repatched surface \"" << s->name << "\" to " << out << "\n\n";
                TriSurfaceData w = s->data;
                w.regionNames = s->patches;
                writeTriSurface(w, (root / "constant" / "triSurface" / out).string(), false, 6);
            } else {
                os << "Surface " << s->name << " unchanged\n\n";
            }
        }
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfacePatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
