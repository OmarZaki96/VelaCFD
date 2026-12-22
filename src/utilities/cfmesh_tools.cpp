// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cfMesh-compatible tools of OpenFOAM v2412; see
// vela/utilities/cfmesh_tools.hpp.
#include "vela/utilities/cfmesh_tools.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "fms_io.hpp"
#include "poly_hexcore_core.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

int runSurfaceToFMS(const std::vector<std::string>& args) {
    constexpr const char* kTool = "surfaceToFMS";
    std::vector<std::string> pos;
    for (const std::string& a : args) {
        if (a == "-help" || a == "-h" || a == "--help") {
            std::cout << "Usage: vela surfaceToFMS <surface>\n"
                         "Converts an STL surface to cfMesh's FMS format (<surface without extension>.fms), "
                         "as OpenFOAM v2412's surfaceToFMS.\n";
            return 0;
        }
        if (!a.empty() && a[0] == '-') {
            std::cerr << "vela surfaceToFMS: unknown option " << a << " (see -help)\n";
            return 1;
        }
        pos.push_back(a);
    }
    if (pos.size() != 1) {
        std::cerr << "vela surfaceToFMS: expected one surface file (see -help)\n";
        return 1;
    }
    try {
        const std::string in = pos[0];
        const std::string ext = surfaceExt(in);
        if (ext != "stl" && ext != "stlb") io::refuse(kTool, "reading surface format ." + ext + " (STL only)");
        FmsSurface f;
        f.surface = readSurfaceV2412(in, kTool);
        // Patch names: as triSurface names them; geometric type "empty".
        f.surface.regionNames = patchNames(f.surface);
        f.patchTypes.assign(f.surface.regionNames.size(), "empty");
        fs::path out(in);
        out.replace_extension(".fms");
        std::ofstream os(out, std::ios::binary);
        if (!os) throw std::runtime_error("Cannot write " + out.string());
        os << fmsText(f);
        std::cout << "Wrote " << out.string() << ": " << f.surface.points.size() << " points, "
                  << f.surface.faces.size() << " triangles, " << f.surface.regionNames.size() << " patches\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceToFMS):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runFMSToSurface(const std::vector<std::string>& args) {
    constexpr const char* kTool = "FMSToSurface";
    std::vector<std::string> pos;
    for (const std::string& a : args) {
        if (a == "-help" || a == "-h" || a == "--help") {
            std::cout << "Usage: vela FMSToSurface <input.fms> <output surface>\n"
                         "Converts a cfMesh FMS surface to OBJ, STL or VTK, as OpenFOAM v2412's FMSToSurface.\n";
            return 0;
        }
        if (a == "-exportSubsets" || a == "-exportFeatureEdges") {
            io::refuse(kTool, "option " + a);
        }
        if (!a.empty() && a[0] == '-') {
            std::cerr << "vela FMSToSurface: unknown option " << a << " (see -help)\n";
            return 1;
        }
        pos.push_back(a);
    }
    if (pos.size() != 2) {
        std::cerr << "vela FMSToSurface: expected an input and an output file (see -help)\n";
        return 1;
    }
    try {
        const FmsSurface f = readFms(pos[0], kTool);
        const std::string ext = surfaceExt(pos[1]);
        if (ext != "stl" && ext != "obj" && ext != "vtk") io::refuse(kTool, "writing surface format ." + ext);
        writeTriSurface(f.surface, pos[1], false, 6, 9);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela FMSToSurface):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {

std::string num(double x) {
    std::ostringstream os;
    os.precision(17);
    os << x;
    return os.str();
}

// Even-odd test of p against 2-D segments.
bool inside2D(const std::vector<std::array<double, 4>>& segs, double x, double y) {
    bool in = false;
    for (const auto& s : segs) {
        const double y0 = s[1], y1 = s[3];
        if ((y0 > y) == (y1 > y)) continue;
        const double xc = s[0] + (y - y0) / (y1 - y0) * (s[2] - s[0]);
        if (xc > x) in = !in;
    }
    return in;
}

double distance2D(const std::vector<std::array<double, 4>>& segs, double x, double y) {
    double best = 1e300;
    for (const auto& s : segs) {
        const double dx = s[2] - s[0], dy = s[3] - s[1];
        const double l2 = dx * dx + dy * dy;
        double t = l2 > 0 ? ((x - s[0]) * dx + (y - s[1]) * dy) / l2 : 0;
        t = std::clamp(t, 0.0, 1.0);
        const double ex = s[0] + t * dx - x, ey = s[1] + t * dy - y;
        best = std::min(best, ex * ex + ey * ey);
    }
    return std::sqrt(best);
}

}  // namespace

int runCartesian2DMesh(const std::vector<std::string>& args) {
    constexpr const char* kTool = "cartesian2DMesh";
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (a == "-help" || a == "-h" || a == "--help") {
            std::cout << "Usage: vela cartesian2DMesh [-case <dir>]\n"
                         "2-D mesh of the region inside a surface extruded in z, from cfMesh's system/meshDict "
                         "(surfaceFile, maxCellSize, boundaryCellSize, boundaryCellSizeRefinementThickness, "
                         "boundaryLayers). Built by VelaCFD's poly-hexcore mesher, not cfMesh's algorithm.\n";
            return 0;
        } else {
            std::cerr << "vela cartesian2DMesh: unknown option " << a << " (see -help)\n";
            return 1;
        }
    }
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const fs::path root(caseDir);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary md = io::readDictionary((root / "system" / "meshDict").string(), po);
        for (const io::Entry* e : md.entries()) {
            const std::string& k = e->keyword();
            if (k != "FoamFile" && k != "surfaceFile" && k != "maxCellSize" && k != "boundaryCellSize" &&
                k != "boundaryCellSizeRefinementThickness" && k != "boundaryLayers")
                io::refuse(kTool, "meshDict entry " + k);
        }
        const double h0 = md.get<double>("maxCellSize");
        if (!(h0 > 0)) throw std::runtime_error("meshDict: maxCellSize must be positive");
        const double bcs = md.getOrDefault<double>("boundaryCellSize", h0);
        const double thick = md.getOrDefault<double>("boundaryCellSizeRefinementThickness", 0.0);

        // The surface: an FMS file, or another surface format.
        const std::string sf = md.get<std::string>("surfaceFile");
        const fs::path sp = fs::path(sf).is_absolute() ? fs::path(sf) : root / sf;
        FmsSurface fms;
        if (surfaceExt(sp.string()) == "fms") {
            fms = readFms(sp.string(), kTool);
        } else {
            fms.surface = readSurfaceV2412(sp.string(), kTool);
            fms.surface.regionNames = patchNames(fms.surface);
            fms.patchTypes.assign(fms.surface.regionNames.size(), "wall");
        }
        TriSurfaceData& surf = fms.surface;
        if (surf.faces.empty()) throw std::runtime_error(sp.string() + ": no triangles");
        double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
        for (const auto& p : surf.points)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        const double z0 = lo[2], z1 = hi[2];
        if (!(z1 > z0)) throw std::runtime_error("cartesian2DMesh: the surface has no extent in z");
        // A 2-D surface: every point on z0 or z1.
        const double ztol = 1e-6 * (z1 - z0);
        for (const auto& p : surf.points)
            if (std::abs(p[2] - z0) > ztol && std::abs(p[2] - z1) > ztol)
                io::refuse(kTool, "a surface with points between its lowest and highest z (not a 2-D extrusion)");

        // Refinement level at the boundary: cubes of maxCellSize halved
        // until no larger than boundaryCellSize.
        int level = 0;
        while (level < 12 && h0 / std::pow(2.0, level) > bcs * (1 + 1e-9)) ++level;
        const double hFine = h0 / std::pow(2.0, level);
        const int nBetween = std::max(1, static_cast<int>(std::ceil(thick / hFine - 1e-9)));

        // Boundary layers per patch (regex keys).
        struct LayerSpec {
            std::string key;
            bool pattern;
            int n;
            double ratio;
        };
        std::vector<LayerSpec> layers;
        int nLayers = 0;
        double ratio = 1;
        if (const io::Dictionary* bl = md.findDict("boundaryLayers")) {
            for (const io::Entry* e : bl->entries())
                if (e->keyword() != "patchBoundaryLayers") io::refuse(kTool, "boundaryLayers entry " + e->keyword());
            if (const io::Dictionary* pb = bl->findDict("patchBoundaryLayers"))
                for (const io::Entry* e : pb->entries()) {
                    if (!e->isDict()) continue;
                    const io::Dictionary& d = e->dict();
                    for (const io::Entry* x : d.entries())
                        if (x->keyword() != "nLayers" && x->keyword() != "thicknessRatio")
                            io::refuse(kTool, "patchBoundaryLayers entry " + x->keyword());
                    const int n = static_cast<int>(d.getOrDefault<double>("nLayers", 1));
                    const double r = d.getOrDefault<double>("thicknessRatio", 1.0);
                    if (n <= 0) continue;
                    if (nLayers > 0 && (n != nLayers || r != ratio))
                        io::refuse(kTool, "different nLayers or thicknessRatio per patch");
                    nLayers = n;
                    ratio = r;
                    layers.push_back({e->keyword(), e->isPattern(), n, r});
                }
        }

        // The surface stretched in z through a slab one maxCellSize thick on
        // z0: the slab's bottom faces are the 2-D cells.
        SurfaceOverride ov;
        ov.surface = surf;
        const double zb = z0 - h0, zt = z0 + 2 * h0;
        for (auto& p : ov.surface.points) p[2] = std::abs(p[2] - z0) <= ztol ? zb : zt;
        ov.types = fms.patchTypes;
        // The slab's surface rebuilt from the outline (the triangles' edges
        // on z0, in their winding order): each edge cut into pieces no
        // longer than half the boundary cell size (layers grow from the
        // corners), each piece a quad from zb to zt.
        {
            TriSurfaceData t;
            t.regionNames = surf.regionNames;
            std::map<std::pair<double, double>, int> pointOf;
            auto pointAt = [&](double x, double y) {
                const auto it = pointOf.find({x, y});
                if (it != pointOf.end()) return it->second;
                const int id = static_cast<int>(t.points.size());
                t.points.push_back({x, y, zb});
                t.points.push_back({x, y, zt});
                pointOf.emplace(std::make_pair(x, y), id);
                return id;
            };
            for (std::size_t f = 0; f < surf.faces.size(); ++f)
                for (int k = 0; k < 3; ++k) {
                    const auto& p = surf.points[static_cast<std::size_t>(surf.faces[f][static_cast<std::size_t>(k)])];
                    const auto& q =
                        surf.points[static_cast<std::size_t>(surf.faces[f][static_cast<std::size_t>((k + 1) % 3)])];
                    if (std::abs(p[2] - z0) > ztol || std::abs(q[2] - z0) > ztol) continue;
                    const double len = std::hypot(q[0] - p[0], q[1] - p[1]);
                    const int n = std::max(1, static_cast<int>(std::ceil(len / (0.5 * hFine))));
                    int prev = pointAt(p[0], p[1]);
                    for (int i = 1; i <= n; ++i) {
                        const double w = static_cast<double>(i) / n;
                        const int cur =
                            i == n ? pointAt(q[0], q[1]) : pointAt(p[0] + w * (q[0] - p[0]), p[1] + w * (q[1] - p[1]));
                        t.faces.push_back({prev, cur, cur + 1});
                        t.faces.push_back({prev, cur + 1, prev + 1});
                        t.region.push_back(surf.region[f]);
                        t.region.push_back(surf.region[f]);
                        prev = cur;
                    }
                }
            ov.surface = std::move(t);
        }
        // A point inside: the farthest from the boundary on a grid, in the
        // section of the surface.
        std::vector<std::array<double, 4>> segs;
        for (std::size_t f = 0; f < surf.faces.size(); ++f) {
            std::vector<std::array<double, 2>> bot;
            for (int k = 0; k < 3; ++k) {
                const auto& p = surf.points[static_cast<std::size_t>(surf.faces[f][static_cast<std::size_t>(k)])];
                if (std::abs(p[2] - z0) <= ztol) bot.push_back({p[0], p[1]});
            }
            if (bot.size() == 2) segs.push_back({bot[0][0], bot[0][1], bot[1][0], bot[1][1]});
        }
        double best = -1, lx = 0, ly = 0;
        const int nS = 64;
        for (int i = 0; i < nS; ++i)
            for (int j = 0; j < nS; ++j) {
                const double x = lo[0] + (hi[0] - lo[0]) * (i + 0.5137) / nS;
                const double y = lo[1] + (hi[1] - lo[1]) * (j + 0.4729) / nS;
                if (!inside2D(segs, x, y)) continue;
                const double d = distance2D(segs, x, y);
                if (d > best) {
                    best = d;
                    lx = x;
                    ly = y;
                }
            }
        if (best < 0) throw std::runtime_error("cartesian2DMesh: found no point inside the surface");

        // The poly-hexcore dictionary.
        std::ostringstream d;
        d << "geometry { surf { type triSurfaceMesh; regions {";
        for (const std::string& rn : surf.regionNames) d << " \"" << rn << "\" { name \"" << rn << "\"; }";
        d << " } } }\n";
        d << "domain { min (" << num(lo[0] - 0.5 * h0) << ' ' << num(lo[1] - 0.5 * h0) << ' ' << num(z0) << "); max ("
          << num(hi[0] + 0.5 * h0) << ' ' << num(hi[1] + 0.5 * h0) << ' ' << num(z0 + h0) << "); cellSize " << num(h0)
          << "; }\n";
        d << "locationInMesh (" << num(lx) << ' ' << num(ly) << ' ' << num(z0 + 0.4321 * h0) << ");\n";
        d << "refinement { surfaces { surf { level (" << level << ' ' << level << "); } } nCellsBetweenLevels "
          << nBetween << "; }\n";
        if (nLayers > 0) {
            double geo = 0;
            for (int k = 0; k < nLayers; ++k) geo += std::pow(ratio, k);
            d << "addLayers true;\nlayers {";
            for (const LayerSpec& l : layers) d << " \"" << l.key << "\" { nSurfaceLayers " << l.n << "; }";
            d << " }\nlayerControls { expansionRatio " << num(ratio) << "; finalLayerThickness "
              << num(std::pow(ratio, nLayers - 1) / geo) << "; slidePatches (zMin zMax); }\n";
        }
        const io::Dictionary pd = io::parseDictionary(d.str(), "cartesian2DMesh (polyHexcoreMeshDict)", po);
        std::map<std::string, SurfaceOverride> ovs;
        ovs.emplace("surf", std::move(ov));
        std::cout << "Meshing with poly-hexcore: cells " << h0 << ", " << hFine << " at the boundary (level " << level
                  << "), " << nLayers << " boundary layers\n";
        const PolyMesh m3 = buildPolyHexcoreMesh(caseDir, pd, &ovs);

        // The bottom faces (patch zMin) are the 2-D cells.
        label zMin = -1;
        for (std::size_t p = 0; p < m3.patches.size(); ++p)
            if (m3.patches[p].name == "zMin") zMin = static_cast<label>(p);
        if (zMin < 0) throw std::runtime_error("cartesian2DMesh: no bottom faces");
        const Patch& bp = m3.patches[static_cast<std::size_t>(zMin)];
        std::vector<label> point2(static_cast<std::size_t>(m3.nPoints()), -1);
        std::vector<std::array<double, 2>> xy;
        std::vector<std::vector<label>> cells2;  // bottom polygons (normal -z), 2-D point ids
        std::vector<label> cell3;
        for (label i = 0; i < bp.size; ++i) {
            const label f = bp.start + i;
            std::vector<label> v;
            for (label k = 0; k < m3.faceSize(f); ++k) {
                const label q = m3.face(f)[k];
                label& r = point2[static_cast<std::size_t>(q)];
                if (r < 0) {
                    r = static_cast<label>(xy.size());
                    xy.push_back({static_cast<double>(m3.points[static_cast<std::size_t>(q)].x),
                                  static_cast<double>(m3.points[static_cast<std::size_t>(q)].y)});
                }
                v.push_back(r);
            }
            cells2.push_back(std::move(v));
            cell3.push_back(m3.owner[static_cast<std::size_t>(f)]);
        }
        // Patch of each boundary edge: the 3-D boundary face of the cell
        // with both points.
        std::vector<std::vector<label>> facesOfCell(static_cast<std::size_t>(m3.nCells));
        for (label f = static_cast<label>(m3.neighbour.size()); f < m3.nFaces(); ++f)
            facesOfCell[static_cast<std::size_t>(m3.owner[static_cast<std::size_t>(f)])].push_back(f);
        std::map<std::pair<label, label>, std::vector<std::pair<label, int>>> edges;  // sorted edge -> (cell, k)
        for (std::size_t c = 0; c < cells2.size(); ++c) {
            const auto& v = cells2[c];
            for (std::size_t k = 0; k < v.size(); ++k) {
                const label a = v[k], b = v[(k + 1) % v.size()];
                edges[{std::min(a, b), std::max(a, b)}].push_back({static_cast<label>(c), static_cast<int>(k)});
            }
        }
        const std::size_t nPatchSurf = surf.regionNames.size();
        PolyMesh m;
        const auto n2 = static_cast<label>(xy.size());
        for (int side = 0; side < 2; ++side)
            for (const auto& p : xy)
                m.points.push_back(
                    Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(side ? z1 : z0)});
        m.nCells = static_cast<label>(cells2.size());
        struct F {
            std::vector<label> v;
            label own, nei;
            int patch;
        };
        std::vector<F> faces;
        auto centre2 = [&](label c) {
            double x = 0, y = 0;
            for (label q : cells2[static_cast<std::size_t>(c)]) {
                x += xy[static_cast<std::size_t>(q)][0];
                y += xy[static_cast<std::size_t>(q)][1];
            }
            const double n = static_cast<double>(cells2[static_cast<std::size_t>(c)].size());
            return std::array<double, 2>{x / n, y / n};
        };
        // A side face [a, b, b', a'] facing away from cell c.
        auto sideFace = [&](label a, label b, label c) {
            const double ex = xy[static_cast<std::size_t>(b)][0] - xy[static_cast<std::size_t>(a)][0];
            const double ey = xy[static_cast<std::size_t>(b)][1] - xy[static_cast<std::size_t>(a)][1];
            // [a, b, b', a'] has the normal (ey, -ex) (z up).
            const auto cc = centre2(c);
            const double mx = 0.5 * (xy[static_cast<std::size_t>(a)][0] + xy[static_cast<std::size_t>(b)][0]) - cc[0];
            const double my = 0.5 * (xy[static_cast<std::size_t>(a)][1] + xy[static_cast<std::size_t>(b)][1]) - cc[1];
            if (ey * mx - ex * my >= 0) return std::vector<label>{a, b, b + n2, a + n2};
            return std::vector<label>{b, a, a + n2, b + n2};
        };
        std::size_t unmatched = 0;
        for (const auto& [e, uses] : edges) {
            if (uses.size() > 2) throw std::runtime_error("cartesian2DMesh: an edge shared by more than two cells");
            if (uses.size() == 2) {
                const label c0 = std::min(uses[0].first, uses[1].first), c1 = std::max(uses[0].first, uses[1].first);
                if (c0 == c1) continue;
                faces.push_back({sideFace(e.first, e.second, c0), c0, c1, -1});
                continue;
            }
            const label c = uses[0].first;
            // The 3-D boundary face holding both points (wall or open patch).
            int patch = -1;
            const label c3 = cell3[static_cast<std::size_t>(c)];
            for (label f : facesOfCell[static_cast<std::size_t>(c3)]) {
                const label pi = m3.whichPatch(f);
                const std::string& pn = m3.patches[static_cast<std::size_t>(pi)].name;
                if (pn == "zMin" || pn == "zMax") continue;
                bool hasA = false, hasB = false;
                for (label k = 0; k < m3.faceSize(f); ++k) {
                    const label q = point2[static_cast<std::size_t>(m3.face(f)[k])];
                    hasA = hasA || q == e.first;
                    hasB = hasB || q == e.second;
                }
                if (hasA && hasB) {
                    for (std::size_t r = 0; r < nPatchSurf; ++r)
                        if (surf.regionNames[r] == pn) patch = static_cast<int>(r);
                    if (patch < 0)
                        throw std::runtime_error("cartesian2DMesh: the mesh reaches the domain box (" + pn + ")");
                    break;
                }
            }
            if (patch < 0) {
                ++unmatched;
                patch = 0;
            }
            faces.push_back({sideFace(e.first, e.second, c), c, -1, patch});
        }
        if (unmatched)
            std::cout << "Warning: " << unmatched << " boundary edges without a wall face, put in patch "
                      << surf.regionNames[0] << "\n";
        for (std::size_t c = 0; c < cells2.size(); ++c) {
            std::vector<label> top(cells2[c].rbegin(), cells2[c].rend());
            for (label& q : top) q += n2;
            faces.push_back({cells2[c], static_cast<label>(c), -1, static_cast<int>(nPatchSurf)});
            faces.push_back({std::move(top), static_cast<label>(c), -1, static_cast<int>(nPatchSurf) + 1});
        }
        std::stable_sort(faces.begin(), faces.end(), [](const F& a, const F& b) {
            const bool ai = a.nei >= 0, bi = b.nei >= 0;
            if (ai != bi) return ai;
            if (ai) return std::tie(a.own, a.nei) < std::tie(b.own, b.nei);
            return std::tie(a.patch, a.own) < std::tie(b.patch, b.own);
        });
        m.faceOffsets.push_back(0);
        for (const F& f : faces) {
            m.faceVertices.insert(m.faceVertices.end(), f.v.begin(), f.v.end());
            m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
            m.owner.push_back(f.own);
            if (f.nei >= 0) m.neighbour.push_back(f.nei);
        }
        label start = static_cast<label>(m.neighbour.size());
        for (std::size_t p = 0; p < nPatchSurf + 2; ++p) {
            Patch pp;
            pp.name = p < nPatchSurf ? surf.regionNames[p] : (p == nPatchSurf ? "bottomEmptyFaces" : "topEmptyFaces");
            pp.type = p < nPatchSurf ? fms.patchTypes[p] : "empty";
            pp.start = start;
            for (const F& f : faces)
                if (f.nei < 0 && f.patch == static_cast<int>(p)) ++pp.size;
            start += pp.size;
            m.patches.push_back(pp);
        }
        m.validate();
        const io::ControlDict control = io::readControlDict(caseDir);
        const fs::path out = root / "constant" / "polyMesh";
        fs::create_directories(out);
        io::writePolyMesh(m, out.string(), control.writeOptions(), nullptr, "constant/polyMesh");
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "Mesh: " << m.nCells << " cells, " << m.nFaces() << " faces, " << m.nPoints() << " points ("
                  << secs << " s)\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela cartesian2DMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
