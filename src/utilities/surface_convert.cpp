// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceConvert <input> <output>`: OpenFOAM v1912's surfaceConvert
// (triSurface read and write), matched black-box:
//  - the surface is read as triSurface reads it (OBJ, ASCII/binary STL,
//    gzipped too) and scaled by -scale when that is above 1e-15 and not 1;
//  - the statistics give the faces, the regions they use, the points they
//    use and those points' bounding box;
//  - the output is written as triSurface::write does; -group only changes
//    ASCII STL (one solid per region instead of one per run of faces);
//  - -precision sets the significant digits of the output and the log.
#include "vela/utilities/surface_convert.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values_impl.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "surfaceConvert";

// UnsortedMeshedSurface<face> of an OBJ file as OBJsurfaceFormat reads it:
// '\\' continues a line, '#' starts a comment, lines with fewer than two
// tokens are skipped; each new "g" name is a zone (faces before any group
// in zone0) and faces (polygons too) are stably sorted by zone.
struct PolySurface {
    std::vector<std::array<double, 3>> points;
    std::vector<std::vector<int>> faces;
    std::vector<int> zone;
};

PolySurface readObjPolygons(const std::string& text, const std::string& file) {
    PolySurface s;
    std::istringstream is(text);
    std::string line, more;
    std::map<std::string, int> groups;
    int zone = -1;
    auto strip = [](std::string l) {
        const auto h = l.find('#');
        if (h != std::string::npos) l.resize(h);
        return l;
    };
    while (std::getline(is, line)) {
        line = strip(line);
        while (!line.empty() && line.back() == '\\' && std::getline(is, more)) {
            line.pop_back();
            line += strip(more);
        }
        std::istringstream ls(line);
        std::vector<std::string> t;
        for (std::string w; ls >> w;) t.push_back(w);
        if (t.size() < 2) continue;
        if (t[0] == "v") {
            if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            std::array<double, 3> c{};
            for (std::size_t k = 0; k < 3; ++k) {
                const char* b = t[k + 1].c_str();
                char* end = nullptr;
                c[k] = std::strtod(b, &end);
                if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
            }
            s.points.push_back(c);
        } else if (t[0] == "g") {
            zone = groups.emplace(t[1], static_cast<int>(groups.size())).first->second;
        } else if (t[0] == "f") {
            if (zone < 0) zone = groups.emplace("zone0", 0).first->second;
            std::vector<int> f;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0' || v < 1 || v > static_cast<long>(s.points.size()))
                    io::refuse(kTool, file + ": face vertex " + t[k] + " (only indices of earlier vertices)");
                f.push_back(static_cast<int>(v - 1));
            }
            if (f.size() >= 3) {
                s.faces.push_back(std::move(f));
                s.zone.push_back(zone);
            }
        }
    }
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return s.zone[a] < s.zone[b]; });
    std::vector<std::vector<int>> sorted;
    std::vector<int> zones;
    for (std::size_t i : order) {
        sorted.push_back(std::move(s.faces[i]));
        zones.push_back(s.zone[i]);
    }
    s.faces = std::move(sorted);
    s.zone = std::move(zones);
    return s;
}

// face::mag: a triangle directly, other polygons as triangles about the
// mean point (that point last).
double faceArea(const PolySurface& s, const std::vector<int>& f) {
    using P = std::array<double, 3>;
    auto tri = [](const P& a, const P& b, const P& c) {
        const P u{b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        return P{0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]),
                 0.5 * (u[0] * v[1] - u[1] * v[0])};
    };
    auto pt = [&](int i) -> const P& { return s.points[static_cast<std::size_t>(i)]; };
    P n{0, 0, 0};
    const std::size_t m = f.size();
    if (m == 3) {
        n = tri(pt(f[0]), pt(f[1]), pt(f[2]));
    } else {
        P c{0, 0, 0};
        for (int i : f)
            for (std::size_t k = 0; k < 3; ++k) c[k] += pt(i)[k];
        for (double& x : c) x /= static_cast<double>(m);
        for (std::size_t i = 0; i < m; ++i) {
            const P t = tri(pt(f[i]), i + 1 < m ? pt(f[i + 1]) : pt(f[0]), c);
            for (std::size_t k = 0; k < 3; ++k) n[k] += t[k];
        }
    }
    return std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
}

// triSurfaceTools::mergePoints: Foam::mergePoints (about the origin, in
// double precision, numbered by distance) on the points the faces use, in
// order of first use; faces that lose a vertex go. False (and nothing
// changed) when no points merge.
bool mergeSurfacePoints(TriSurfaceData& s, double tol) {
    std::vector<int> local(s.points.size(), -1);
    std::vector<std::array<double, 3>> lp;
    for (const auto& f : s.faces)
        for (int v : f)
            if (local[static_cast<std::size_t>(v)] < 0) {
                local[static_cast<std::size_t>(v)] = static_cast<int>(lp.size());
                lp.push_back(s.points[static_cast<std::size_t>(v)]);
            }
    const std::size_t n = lp.size();
    if (n == 0) return false;
    std::vector<double> mag2(n);
    for (std::size_t i = 0; i < n; ++i) mag2[i] = lp[i][0] * lp[i][0] + lp[i][1] * lp[i][1] + lp[i][2] * lp[i][2];
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
    const double tolSqr = tol * tol;
    std::vector<int> map(n, -1);
    int next = 0;
    map[order[0]] = next++;
    for (std::size_t si = 1; si < n; ++si) {
        const std::size_t pi = order[si];
        const auto& p = lp[pi];
        const double sortedTol = 2 * tol * (std::abs(p[0]) + std::abs(p[1]) + std::abs(p[2]));
        int eq = -1;
        for (std::size_t sj = si; sj-- > 0 && std::abs(mag2[order[sj]] - mag2[pi]) <= sortedTol;) {
            const auto& q = lp[order[sj]];
            const double dx = p[0] - q[0], dy = p[1] - q[1], dz = p[2] - q[2];
            if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                eq = map[order[sj]];
                break;
            }
        }
        map[pi] = eq >= 0 ? eq : next++;
    }
    if (static_cast<std::size_t>(next) == n) return false;
    std::vector<std::array<double, 3>> np(static_cast<std::size_t>(next));
    for (std::size_t i = 0; i < n; ++i) np[static_cast<std::size_t>(map[i])] = lp[i];
    std::vector<std::array<int, 3>> nf;
    std::vector<int> nr;
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        std::array<int, 3> t{};
        for (std::size_t k = 0; k < 3; ++k)
            t[k] = map[static_cast<std::size_t>(local[static_cast<std::size_t>(s.faces[f][k])])];
        if (t[0] != t[1] && t[0] != t[2] && t[1] != t[2]) {
            nf.push_back(t);
            nr.push_back(s.region[f]);
        }
    }
    s.points = std::move(np);
    s.faces = std::move(nf);
    s.region = std::move(nr);
    return true;
}

std::size_t usedPoints(const TriSurfaceData& s) {
    std::vector<char> used(s.points.size(), 0);
    std::size_t n = 0;
    for (const auto& f : s.faces)
        for (int v : f)
            if (!used[static_cast<std::size_t>(v)]) {
                used[static_cast<std::size_t>(v)] = 1;
                ++n;
            }
    return n;
}

}  // namespace

int runSurfacePointMerge(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfacePointMerge";
    std::vector<std::string> args;
    double scale = -1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfacePointMerge [-scale <factor>] <input> <distance> <output>\n"
                             "Merge the points of a surface closer than <distance> as OpenFOAM's\n"
                             "surfacePointMerge does (OBJ or STL in; OBJ, STL, STLB or VTK out).\n";
                return 0;
            } else if (a.size() > 1 && a[0] == '-' && !std::isdigit(static_cast<unsigned char>(a[1])) && a[1] != '.') {
                io::refuse(tool, a + " is not supported yet");
            } else {
                args.push_back(a);
            }
        }
        if (args.size() != 3)
            throw std::runtime_error("expected <input> <distance> <output> (vela surfacePointMerge -help)");
        const std::string in = args[0], out = args[2];
        std::size_t used = 0;
        const double tol = std::stod(args[1], &used);
        if (used != args[1].size()) throw std::runtime_error("cannot read the distance " + args[1]);
        const std::string outExt = surfaceExt(out);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(tool, "writing surface format ." + outExt + " is not supported yet");
        std::cout.precision(6);
        std::cout << "Reading surface from \"" << in << "\" ...\nMerging points within " << tol << " metre.\n";
        if (scale > 0) std::cout << "input scaling " << scale << "\n";
        TriSurfaceData s = readTriSurface(in, tool);
        if (scale > 1e-15 && scale != 1.0)
            for (auto& p : s.points)
                for (double& c : p) c *= scale;
        std::cout << "Original surface:\n";
        writeTriSurfaceStats(s, std::cout);
        while (true) {
            const std::size_t nOld = usedPoints(s);
            mergeSurfacePoints(s, tol);
            std::cout << "After merging points:\n";
            writeTriSurfaceStats(s, std::cout);
            if (nOld == usedPoints(s)) break;
        }
        writeTriSurface(s, out, false, 6);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfacePointMerge):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runSurfaceSplitByPatch(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceSplitByPatch";
    std::vector<std::string> args;
    try {
        for (const std::string& a : argv) {
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceSplitByPatch <input>\n"
                             "Write each region of a surface to <input>_<region>.<ext>, as OpenFOAM's\n"
                             "surfaceSplitByPatch does (OBJ or STL).\n";
                return 0;
            }
            if (!a.empty() && a[0] == '-') io::refuse(tool, a + " is not supported yet");
            args.push_back(a);
        }
        if (args.size() != 1) throw std::runtime_error("expected <input> (vela surfaceSplitByPatch -help)");
        const std::string in = args[0];
        const std::string ext = surfaceExt(in);
        if (ext != "obj" && ext != "stl" && ext != "stlb")
            io::refuse(tool, "surface format ." + ext + " is not supported yet");
        const std::string base = in.substr(0, in.size() - ext.size() - 1);
        std::cout << "Reading surf from \"" << in << "\" ...\n\n";
        const TriSurfaceData s = readTriSurface(in, tool);
        std::cout << "Writing regions to separate files ...\n\n";
        int nRegions = static_cast<int>(s.regionNames.size());
        for (int r : s.region) nRegions = std::max(nRegions, r + 1);
        for (int r = 0; r < nRegions; ++r) {
            const std::string name = static_cast<std::size_t>(r) < s.regionNames.size() &&
                                             !s.regionNames[static_cast<std::size_t>(r)].empty()
                                         ? s.regionNames[static_cast<std::size_t>(r)]
                                         : "patch" + std::to_string(r);
            const std::string outFile = base + "_" + name + "." + ext;
            std::cout << "   Writing patch " << name << " to file \"" << outFile << "\"\n";
            // triSurface::subsetMesh: the region's faces in order, points in
            // order of first use, every region kept.
            TriSurfaceData sub;
            sub.regionNames = s.regionNames;
            std::vector<int> map(s.points.size(), -1);
            for (std::size_t f = 0; f < s.faces.size(); ++f) {
                if (s.region[f] != r) continue;
                std::array<int, 3> t{};
                for (std::size_t k = 0; k < 3; ++k) {
                    const std::size_t v = static_cast<std::size_t>(s.faces[f][k]);
                    if (map[v] < 0) {
                        map[v] = static_cast<int>(sub.points.size());
                        sub.points.push_back(s.points[v]);
                    }
                    t[k] = map[v];
                }
                sub.faces.push_back(t);
                sub.region.push_back(r);
            }
            writeTriSurface(sub, outFile, false, 6);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceSplitByPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runSurfaceFind(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceFind";
    std::vector<std::string> args;
    std::array<double, 3> x{0, 0, 0};
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if ((a == "-x" || a == "-y" || a == "-z") && i + 1 < argv.size()) {
                x[static_cast<std::size_t>(a[1] - 'x')] = std::stod(argv[++i]);
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceFind [-x X] [-y Y] [-z Z] <surface>\n"
                             "Find the surface vertex and the face centre nearest to a point, as OpenFOAM's\n"
                             "surfaceFind does (OBJ or STL).\n";
                return 0;
            } else if (!a.empty() && a[0] == '-') {
                io::refuse(tool, a + " is not supported yet");
            } else {
                args.push_back(a);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <surface> (vela surfaceFind -help)");
        const std::string in = args[0];
        std::string ext = surfaceExt(in);
        if (ext == "gz") ext = surfaceExt(in.substr(0, in.size() - 3));
        if (ext != "obj" && ext != "stl" && ext != "stlb")
            io::refuse(tool, "reading surface format ." + ext + " is not supported yet");
        std::cout.precision(6);
        auto pt = [](const std::array<double, 3>& p) {
            std::ostringstream o;
            o.precision(6);
            o << '(' << p[0] << ' ' << p[1] << ' ' << p[2] << ')';
            return o.str();
        };
        std::cout << "Looking for nearest face/vertex to " << pt(x) << "\nReading surf ...\n";
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        const std::string raw = io::readFileContents(in);
        // MeshedSurface<face>: polygons kept, faces stably sorted by zone.
        PolySurface s;
        if (ext == "obj") {
            s = readObjPolygons(raw, in);
        } else {
            TriSurfaceData t = readStlSurface(raw, in, tool, true);
            s.points = std::move(t.points);
            std::vector<std::size_t> order(t.faces.size());
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return t.region[a] < t.region[b]; });
            for (std::size_t i : order) {
                s.faces.push_back({t.faces[i][0], t.faces[i][1], t.faces[i][2]});
                s.zone.push_back(t.region[i]);
            }
        }
        if (s.faces.empty()) throw std::runtime_error("a surface without faces");
        // Local points: order of first use.
        std::vector<int> mesh;
        {
            std::vector<char> seen(s.points.size(), 0);
            for (const auto& f : s.faces)
                for (int v : f)
                    if (!seen[static_cast<std::size_t>(v)]) {
                        seen[static_cast<std::size_t>(v)] = 1;
                        mesh.push_back(v);
                    }
        }
        auto dist = [&](const std::array<double, 3>& p) {
            const double dx = p[0] - x[0], dy = p[1] - x[1], dz = p[2] - x[2];
            return std::sqrt(dx * dx + dy * dy + dz * dz);
        };
        std::size_t best = 0;
        double minDist = 1e300;
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            const double d = dist(s.points[static_cast<std::size_t>(mesh[i])]);
            if (d < minDist) {
                minDist = d;
                best = i;
            }
        }
        std::cout << "Nearest vertex:\n    index      : " << best
                  << " (in localPoints)\n    index      : " << mesh[best]
                  << " (in points)\n    coordinates: " << pt(s.points[static_cast<std::size_t>(mesh[best])]) << "\n\n";
        auto centre = [&](const std::vector<int>& f) {
            using P = std::array<double, 3>;
            auto P_ = [&](int i) -> const P& { return s.points[static_cast<std::size_t>(i)]; };
            const std::size_t m = f.size();
            if (m == 3) {
                P c{};
                for (std::size_t k = 0; k < 3; ++k) c[k] = (1.0 / 3.0) * (P_(f[0])[k] + P_(f[1])[k] + P_(f[2])[k]);
                return c;
            }
            P cp{0, 0, 0};
            for (int i : f)
                for (std::size_t k = 0; k < 3; ++k) cp[k] += P_(i)[k];
            for (double& v : cp) v /= static_cast<double>(m);
            double sumA = 0;
            P sumAc{0, 0, 0};
            for (std::size_t i = 0; i < m; ++i) {
                const P& a = P_(f[i]);
                const P& b = P_(f[(i + 1) % m]);
                P ttc{}, u{}, v{};
                for (std::size_t k = 0; k < 3; ++k) {
                    ttc[k] = a[k] + b[k] + cp[k];
                    u[k] = a[k] - cp[k];
                    v[k] = b[k] - cp[k];
                }
                const P c{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
                const double ta = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
                sumA += ta;
                for (std::size_t k = 0; k < 3; ++k) sumAc[k] += ta * ttc[k];
            }
            if (sumA > 1e-300) {
                for (std::size_t k = 0; k < 3; ++k) sumAc[k] /= (3.0 * sumA);
                return sumAc;
            }
            return cp;
        };
        std::size_t bf = 0;
        minDist = 1e300;
        for (std::size_t f = 0; f < s.faces.size(); ++f) {
            const double d = dist(centre(s.faces[f]));
            if (d < minDist) {
                minDist = d;
                bf = f;
            }
        }
        const auto& f = s.faces[bf];
        std::cout << "Face with nearest centre:\n    index        : " << bf << "\n    centre       : " << pt(centre(f))
                  << "\n    face         : " << f.size() << '(';
        for (std::size_t k = 0; k < f.size(); ++k) std::cout << (k ? " " : "") << f[k];
        std::cout << ")\n    vertex coords:\n";
        for (int v : f) std::cout << "        " << pt(s.points[static_cast<std::size_t>(v)]) << "\n";
        // Zones: one per zone index from 0 to the highest used (or named).
        int zone = -1, maxZone = 0;
        for (int z : s.zone) maxZone = std::max(maxZone, z);
        std::vector<std::size_t> start(static_cast<std::size_t>(maxZone) + 1, 0);
        {
            std::vector<std::size_t> count(start.size(), 0);
            for (int z : s.zone) ++count[static_cast<std::size_t>(z)];
            for (std::size_t z = 1; z < start.size(); ++z) start[z] = start[z - 1] + count[z - 1];
        }
        for (std::size_t z = 0; z < start.size(); ++z)
            if (bf >= start[z]) zone = static_cast<int>(z);
        std::cout << "    zone/region  : " << zone << "\n\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceFind):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runSurfaceMeshInfo(const std::vector<std::string>& argv) {
    std::vector<std::string> files;
    bool areas = false, xml = false;
    double scale = -1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-areas") {
                areas = true;
            } else if (a == "-xml") {
                xml = true;
            } else if (a == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceMeshInfo [-areas] [-xml] [-scale <factor>] <surface>\n"
                             "Print the points, faces and area of a surface as OpenFOAM's surfaceMeshInfo does\n"
                             "(OBJ or STL).\n";
                return 0;
            } else if (!a.empty() && a[0] == '-') {
                io::refuse("surfaceMeshInfo", a + " is not supported yet");
            } else {
                files.push_back(a);
            }
        }
        if (files.size() != 1) throw std::runtime_error("expected <surface> (vela surfaceMeshInfo -help)");
        const std::string in = files[0];
        std::string ext = surfaceExt(in);
        if (ext == "gz") ext = surfaceExt(in.substr(0, in.size() - 3));
        if (ext != "obj" && ext != "stl" && ext != "stlb")
            io::refuse("surfaceMeshInfo", "reading surface format ." + ext + " is not supported yet");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        const std::string raw = io::readFileContents(in);
        PolySurface s;
        if (ext == "obj") {
            s = readObjPolygons(raw, in);
        } else {
            TriSurfaceData t = readStlSurface(raw, in, "surfaceMeshInfo", true);
            s.points = std::move(t.points);
            for (const auto& f : t.faces) s.faces.push_back({f[0], f[1], f[2]});
        }
        if (scale > 1e-15 && scale != 1.0)
            for (auto& p : s.points)
                for (double& c : p) c *= scale;
        std::vector<char> used(s.points.size(), 0);
        std::size_t nPoints = 0;
        for (const auto& f : s.faces)
            for (int v : f)
                if (!used[static_cast<std::size_t>(v)]) {
                    used[static_cast<std::size_t>(v)] = 1;
                    ++nPoints;
                }
        std::cout.precision(6);
        if (xml) {
            std::cout << "<?xml version='1.0' encoding='utf-8'?>\n<surfaceMeshInfo>\n<npoints>" << nPoints
                      << "</npoints>\n<nfaces>" << s.faces.size() << "</nfaces>\n";
            if (areas) std::cout << "<areas size='" << s.faces.size() << "'>\n";
        } else {
            std::cout << "nPoints   : " << nPoints << "\nnFaces    : " << s.faces.size() << "\n";
            if (areas) std::cout << "areas     : \n";
        }
        double total = 0;
        for (const auto& f : s.faces) {
            const double a = faceArea(s, f);
            total += a;
            if (areas) std::cout << a << "\n";
        }
        if (xml) {
            if (areas) std::cout << "</areas>\n";
            std::cout << "<area>" << total << "</area>\n</surfaceMeshInfo>\n";
        } else {
            std::cout << "area      : " << total << "\n";
        }
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceMeshInfo):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runSurfaceConvert(const std::vector<std::string>& argv) {
    std::vector<std::string> files;
    bool group = false;
    double scale = -1;
    int precision = 0;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-group") {
                group = true;
            } else if (s == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if ((s == "-precision" || s == "-writePrecision") && i + 1 < argv.size()) {
                precision = std::stoi(argv[++i]);
                if (precision < 0) throw std::runtime_error("-precision: expected a non-negative integer");
            } else if (s == "-clean") {
                io::refuse(kTool, "-clean (triSurface::cleanup) is not supported yet");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela surfaceConvert [-group] [-scale <factor>] [-precision <int>] <input> <output>\n"
                       "Convert a triangulated surface between formats as OpenFOAM's surfaceConvert does\n"
                       "(OBJ or STL in; OBJ, STL, STLB or VTK out).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                files.push_back(s);
            }
        }
        if (files.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceConvert -help)");
        const std::string in = files[0], out = files[1];
        const int prec = precision > 0 ? precision : 6;
        std::cout.precision(prec);
        if (precision > 0) std::cout << "Output write precision set to " << precision << "\n";
        if (in == out) throw std::runtime_error("Output file " + out + " would overwrite input file.");
        const std::string outExt = surfaceExt(out);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(kTool, "writing surface format ." + outExt + " is not supported yet");
        std::cout << "Reading : \"" << in << "\"\n";
        TriSurfaceData s = readTriSurface(in, kTool);
        if (scale > 1e-15 && scale != 1.0)
            for (auto& p : s.points)
                for (double& c : p) c *= scale;
        std::cout << "Read surface:\n";
        writeTriSurfaceStats(s, std::cout);
        std::cout << "\n";
        std::cout << (group ? "Reordering faces into groups; one per region.\n" : "Maintaining face ordering\n");
        std::cout << "writing \"" << out << "\"\n";
        writeTriSurface(s, out, group, prec);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceConvert):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// `vela surfaceSubset <dict> <input> <output>`: OpenFOAM v1912's
// surfaceSubset. Faces are marked by localPoints (labels in order of first
// use), edges (PrimitivePatch numbering), face centres inside zone (min max,
// inclusive), the plane entry (|signed distance| < distance and
// |normal & face normal| > cosAngle), faces (+ addFaceNeighbours), then
// inverted with invertSelection; the subset keeps every region and its
// points in order of first use. The `surface` entry (inside/outside test)
// is refused.
int runSurfaceSubset(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceSubset";
    std::vector<std::string> args;
    try {
        for (const std::string& a : argv) {
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceSubset <dict> <input> <output>\n"
                             "Write the faces of a surface selected by a surfaceSubsetDict, as OpenFOAM's\n"
                             "surfaceSubset does (OBJ or STL).\n";
                return 0;
            }
            if (a.size() > 1 && a[0] == '-') io::refuse(tool, a + " is not supported yet");
            args.push_back(a);
        }
        if (args.size() != 3) throw std::runtime_error("expected <dict> <input> <output> (vela surfaceSubset -help)");
        const std::string outExt = surfaceExt(args[2]);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(tool, "writing surface format ." + outExt + " is not supported yet");
        std::cout.precision(6);
        std::cout << "Reading dictionary \"" << args[0] << "\" ...\n";
        if (!io::fileExists(args[0])) throw std::runtime_error("cannot open " + args[0]);
        const io::Dictionary dict = io::readDictionary(args[0]);
        std::cout << "Reading surface \"" << args[1] << "\" ...\n";
        TriSurfaceData s = readTriSurface(args[1], tool);
        std::cout << "Original:\n";
        writeTriSurfaceStats(s, std::cout);
        std::cout << "\n";
        const auto markedPoints = dict.get<std::vector<label>>("localPoints");
        const auto markedEdges = dict.get<std::vector<label>>("edges");
        const auto markedFaces = dict.get<std::vector<label>>("faces");
        const auto zone = dict.get<std::vector<Vec3>>("zone");
        if (!zone.empty() && zone.size() != 2)
            throw std::runtime_error("zone specification should be two points, min and max of the boundingbox");
        const bool addNeighbours = dict.get<bool>("addFaceNeighbours");
        const bool invert = dict.getOrDefault<bool>("invertSelection", false);
        if (dict.found("surface"))
            io::refuse(tool, "the surface entry (inside/outside selection) is not supported yet");

        const std::size_t nF = s.faces.size();
        std::vector<std::vector<label>> faces(nF);
        for (std::size_t f = 0; f < nF; ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
        const PrimitivePatch pp(faces);
        std::vector<char> mark(nF, 0);
        if (!markedPoints.empty()) {
            std::cout << "Found " << markedPoints.size() << " marked point(s).\n";
            std::vector<std::vector<label>> pointFaces(pp.nPoints());
            for (std::size_t f = 0; f < nF; ++f)
                for (label v : pp.localFaces[f])
                    pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
            for (label p : markedPoints) {
                if (p < 0 || static_cast<std::size_t>(p) >= pp.nPoints())
                    throw std::runtime_error("localPoint label " + std::to_string(p) +
                                             "out of range. The mesh has got " + std::to_string(pp.nPoints()) +
                                             " localPoints.");
                for (label f : pointFaces[static_cast<std::size_t>(p)]) mark[static_cast<std::size_t>(f)] = 1;
            }
        }
        if (!markedEdges.empty()) {
            std::cout << "Found " << markedEdges.size() << " marked edge(s).\n";
            for (label e : markedEdges) {
                if (e < 0 || static_cast<std::size_t>(e) >= pp.edges.size())
                    throw std::runtime_error("edge label " + std::to_string(e) + "out of range. The mesh has got " +
                                             std::to_string(pp.edges.size()) + " edges.");
                for (label f : pp.edgeFaces[static_cast<std::size_t>(e)]) mark[static_cast<std::size_t>(f)] = 1;
            }
        }
        auto centre = [&](std::size_t f) {
            const auto &a = s.points[static_cast<std::size_t>(s.faces[f][0])],
                       &b = s.points[static_cast<std::size_t>(s.faces[f][1])],
                       &c = s.points[static_cast<std::size_t>(s.faces[f][2])];
            const double t = 1.0 / 3.0;
            return std::array<double, 3>{t * (a[0] + b[0] + c[0]), t * (a[1] + b[1] + c[1]), t * (a[2] + b[2] + c[2])};
        };
        if (zone.size() == 2) {
            const Vec3 &lo = zone[0], &hi = zone[1];
            std::cout << "Using zone min:(" << lo.x << ' ' << lo.y << ' ' << lo.z << ") max:(" << hi.x << ' ' << hi.y
                      << ' ' << hi.z << ")\n";
            for (std::size_t f = 0; f < nF; ++f) {
                const auto c = centre(f);
                if (c[0] >= lo.x && c[1] >= lo.y && c[2] >= lo.z && c[0] <= hi.x && c[1] <= hi.y && c[2] <= hi.z)
                    mark[f] = 1;
            }
        }
        if (dict.found("plane")) {
            const io::Dictionary& pd = dict.subDict("plane");
            const std::string type = pd.get<std::string>("planeType");
            Vec3 origin{0, 0, 0}, normal{0, 0, 0};
            if (type == "embeddedPoints") {
                const io::Dictionary& e = pd.subDict("embeddedPointsDict");
                const Vec3 p1 = e.get<Vec3>("point1"), p2 = e.get<Vec3>("point2"), p3 = e.get<Vec3>("point3");
                origin = {(p1.x + p2.x + p3.x) / 3, (p1.y + p2.y + p3.y) / 3, (p1.z + p2.z + p3.z) / 3};
                const Vec3 l12{p1.x - p2.x, p1.y - p2.y, p1.z - p2.z}, l23{p2.x - p3.x, p2.y - p3.y, p2.z - p3.z};
                normal = {l12.y * l23.z - l12.z * l23.y, l12.z * l23.x - l12.x * l23.z, l12.x * l23.y - l12.y * l23.x};
            } else if (type == "pointAndNormal") {
                const io::Dictionary& e = pd.subDict("pointAndNormalDict");
                origin = e.found("point") ? e.get<Vec3>("point") : e.get<Vec3>("basePoint");
                normal = e.found("normal") ? e.get<Vec3>("normal") : e.get<Vec3>("normalVector");
            } else if (type == "planeEquation") {
                const io::Dictionary& e = pd.subDict("planeEquationDict");
                const double a = e.get<double>("a"), b = e.get<double>("b"), c = e.get<double>("c"),
                             d = e.get<double>("d");
                if (std::abs(a) > 1e-300)
                    origin = {static_cast<scalar>(-d / a), 0, 0};
                else if (std::abs(b) > 1e-300)
                    origin = {0, static_cast<scalar>(-d / b), 0};
                else if (std::abs(c) > 1e-300)
                    origin = {0, 0, static_cast<scalar>(-d / c)};
                else
                    throw std::runtime_error("At least one plane coefficient must have a value");
                normal = {static_cast<scalar>(a), static_cast<scalar>(b), static_cast<scalar>(c)};
            } else {
                throw std::runtime_error("Invalid plane type: " + type);
            }
            const double mn = std::sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
            if (mn < 1e-300) throw std::runtime_error("Plane normal has zero length.");
            normal = {static_cast<scalar>(normal.x / mn), static_cast<scalar>(normal.y / mn),
                      static_cast<scalar>(normal.z / mn)};
            const double distance = pd.get<double>("distance"), cosAngle = pd.get<double>("cosAngle");
            for (std::size_t f = 0; f < nF; ++f) {
                const auto c = centre(f);
                const auto &a = s.points[static_cast<std::size_t>(s.faces[f][0])],
                           &b = s.points[static_cast<std::size_t>(s.faces[f][1])],
                           &q = s.points[static_cast<std::size_t>(s.faces[f][2])];
                const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]},
                             v[3] = {q[0] - a[0], q[1] - a[1], q[2] - a[2]};
                const double n[3] = {0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]),
                                     0.5 * (u[0] * v[1] - u[1] * v[0])};
                const double m = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                const double nf[3] = {m < 1e-150 ? 0 : n[0] / m, m < 1e-150 ? 0 : n[1] / m, m < 1e-150 ? 0 : n[2] / m};
                const double sd =
                    (c[0] - origin.x) * normal.x + (c[1] - origin.y) * normal.y + (c[2] - origin.z) * normal.z;
                if (std::abs(sd) < distance &&
                    std::abs(normal.x * nf[0] + normal.y * nf[1] + normal.z * nf[2]) > cosAngle)
                    mark[f] = 1;
            }
        }
        label nNeighbours = 0;
        if (!markedFaces.empty()) {
            std::cout << "Found " << markedFaces.size() << " marked face(s).\n";
            for (label f : markedFaces) {
                if (f < 0 || static_cast<std::size_t>(f) >= nF)
                    throw std::runtime_error("Face label " + std::to_string(f) + "out of range. The mesh has got " +
                                             std::to_string(nF) + " faces.");
                mark[static_cast<std::size_t>(f)] = 1;
                if (addNeighbours)
                    for (label g : pp.faceFaces[static_cast<std::size_t>(f)])
                        if (!mark[static_cast<std::size_t>(g)]) {
                            mark[static_cast<std::size_t>(g)] = 1;
                            ++nNeighbours;
                        }
            }
        }
        if (addNeighbours) std::cout << "Added " << nNeighbours << " faces because of addFaceNeighbours\n";
        if (invert) {
            std::cout << "Inverting selection.\n";
            for (char& m : mark) m = !m;
        }
        TriSurfaceData sub;
        sub.regionNames = s.regionNames;
        std::vector<int> map(s.points.size(), -1);
        for (std::size_t f = 0; f < nF; ++f) {
            if (!mark[f]) continue;
            std::array<int, 3> t{};
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t v = static_cast<std::size_t>(s.faces[f][k]);
                if (map[v] < 0) {
                    map[v] = static_cast<int>(sub.points.size());
                    sub.points.push_back(s.points[v]);
                }
                t[k] = map[v];
            }
            sub.faces.push_back(t);
            sub.region.push_back(s.region[f]);
        }
        std::cout << "Subset:\n";
        writeTriSurfaceStats(sub, std::cout);
        std::cout << "\nWriting surface to \"" << args[2] << "\"\n";
        writeTriSurface(sub, args[2], false, 6);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceSubset):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {

std::string pointText(const std::array<double, 3>& p) {
    std::ostringstream o;
    o.precision(6);
    o << '(' << p[0] << ' ' << p[1] << ' ' << p[2] << ')';
    return o.str();
}

// triSurface::cleanup(true) with its messages: stitchTriangles (mergePoints
// on every point within SMALL, about the origin, merged points numbered by
// distance; triangles that lose a vertex removed and, if any, unused points
// compacted), then checkTriangles (degenerate triangles and triangles with
// the vertices of a higher edge neighbour removed; the warning is repeated
// for every edge that finds the neighbour) and checkEdges (edges with more
// than two triangles reported).
void cleanupSurface(TriSurfaceData& s, std::ostream& os) {
    const double tol = 1e-15;  // SMALL
    const std::size_t n = s.points.size();
    if (n > 0) {
        std::vector<double> mag2(n);
        for (std::size_t i = 0; i < n; ++i) {
            const auto& p = s.points[i];
            mag2[i] = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        }
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
        std::vector<int> map(n, -1);
        int next = 0;
        map[order[0]] = next++;
        for (std::size_t si = 1; si < n; ++si) {
            const std::size_t pi = order[si];
            const auto& p = s.points[pi];
            const double sortedTol = 2 * tol * (std::abs(p[0]) + std::abs(p[1]) + std::abs(p[2]));
            long eq = -1;
            for (std::size_t sj = si; sj-- > 0 && std::abs(mag2[order[sj]] - mag2[pi]) <= sortedTol;) {
                const auto& q = s.points[order[sj]];
                const double dx = p[0] - q[0], dy = p[1] - q[1], dz = p[2] - q[2];
                if (dx * dx + dy * dy + dz * dz <= tol * tol) {
                    eq = static_cast<long>(order[sj]);
                    break;
                }
            }
            if (eq >= 0) {
                map[pi] = map[static_cast<std::size_t>(eq)];
                os << "Foam::mergePoints : Merging points " << pi << " and " << eq
                   << " with coordinates:" << pointText(p) << " and "
                   << pointText(s.points[static_cast<std::size_t>(eq)]) << "\n";
            } else {
                map[pi] = next++;
            }
        }
        if (static_cast<std::size_t>(next) != n) {
            os << "stitchTriangles : Merged from " << n << " points down to " << next << "\n";
            std::vector<std::array<double, 3>> np(static_cast<std::size_t>(next));
            for (std::size_t i = 0; i < n; ++i) np[static_cast<std::size_t>(map[i])] = s.points[i];
            s.points = std::move(np);
            std::vector<std::array<int, 3>> nf;
            std::vector<int> nr;
            for (std::size_t f = 0; f < s.faces.size(); ++f) {
                std::array<int, 3> t{};
                for (std::size_t k = 0; k < 3; ++k) t[k] = map[static_cast<std::size_t>(s.faces[f][k])];
                if (t[0] != t[1] && t[0] != t[2] && t[1] != t[2]) {
                    nf.push_back(t);
                    nr.push_back(s.region[f]);
                } else {
                    os << "stitchTriangles : Removing triangle " << f
                       << " with non-unique vertices.\n    vertices   :((" << t[0] << ' ' << t[1] << ' ' << t[2] << ") "
                       << s.region[f] << ")\n    coordinates:3(" << pointText(s.points[static_cast<std::size_t>(t[0])])
                       << ' ' << pointText(s.points[static_cast<std::size_t>(t[1])]) << ' '
                       << pointText(s.points[static_cast<std::size_t>(t[2])]) << ")\n";
                }
            }
            const std::size_t nRemoved = s.faces.size() - nf.size();
            s.faces = std::move(nf);
            s.region = std::move(nr);
            if (nRemoved > 0) {
                os << "stitchTriangles : Removed " << nRemoved << " triangles\n";
                std::vector<int> used(s.points.size(), -1);
                std::size_t nUsed = 0;
                for (const auto& f : s.faces)
                    for (int v : f)
                        if (used[static_cast<std::size_t>(v)] < 0) {
                            used[static_cast<std::size_t>(v)] = 0;
                            ++nUsed;
                        }
                if (nUsed != s.points.size()) {
                    std::vector<std::array<double, 3>> cp;
                    for (std::size_t i = 0; i < s.points.size(); ++i)
                        if (used[i] == 0) {
                            used[i] = static_cast<int>(cp.size());
                            cp.push_back(s.points[i]);
                        }
                    s.points = std::move(cp);
                    for (auto& f : s.faces)
                        for (int& v : f) v = used[static_cast<std::size_t>(v)];
                }
            }
        }
    }
    const char* hdr = "--> FOAM Warning : \n    From function void Foam::triSurface::";
    auto tri = [&](std::size_t f) {
        const auto& t = s.faces[f];
        os << "--> FOAM Warning :     vertex numbers:" << t[0] << ' ' << t[1] << ' ' << t[2]
           << "\n    vertex coords :" << pointText(s.points[static_cast<std::size_t>(t[0])]) << ' '
           << pointText(s.points[static_cast<std::size_t>(t[1])]) << ' '
           << pointText(s.points[static_cast<std::size_t>(t[2])]) << "    region        :" << s.region[f] << "\n\n";
    };
    {
        std::vector<std::vector<label>> faces(s.faces.size());
        for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
        const PrimitivePatch pp(faces);
        std::vector<char> valid(s.faces.size(), 1);
        for (std::size_t fi = 0; fi < s.faces.size(); ++fi) {
            const auto& f = s.faces[fi];
            if (f[0] == f[1] || f[0] == f[2] || f[1] == f[2]) {
                valid[fi] = 0;
                os << hdr << "checkTriangles(bool)\n    in file triSurface/triSurface.C at line 194\n    triangle "
                   << fi << " does not have three unique vertices:\n";
                tri(fi);
                continue;
            }
            for (label e : pp.faceEdges[fi])
                for (label nb : pp.edgeFaces[static_cast<std::size_t>(e)]) {
                    if (nb <= static_cast<label>(fi)) continue;
                    const auto& g = s.faces[static_cast<std::size_t>(nb)];
                    auto in = [&](int v) { return v == g[0] || v == g[1] || v == g[2]; };
                    if (in(f[0]) && in(f[1]) && in(f[2])) {
                        valid[fi] = 0;
                        os << hdr << "checkTriangles(bool)\n    in file triSurface/triSurface.C at line 230\n"
                           << "    triangles share the same vertices:\n    face 1 :" << fi << "\n";
                        tri(fi);
                        os << "--> FOAM Warning : \n    face 2 :" << nb << "\n";
                        tri(static_cast<std::size_t>(nb));
                        break;
                    }
                }
        }
        std::size_t nValid = 0;
        for (char v : valid) nValid += v ? 1 : 0;
        if (nValid != s.faces.size()) {
            std::vector<std::array<int, 3>> nf;
            std::vector<int> nr;
            for (std::size_t f = 0; f < s.faces.size(); ++f)
                if (valid[f]) {
                    nf.push_back(s.faces[f]);
                    nr.push_back(s.region[f]);
                }
            os << hdr << "checkTriangles(bool)\n    in file triSurface/triSurface.C at line 261\n    Removing "
               << s.faces.size() - nf.size() << " illegal faces.\n";
            s.faces = std::move(nf);
            s.region = std::move(nr);
        }
    }
    std::vector<std::vector<label>> faces(s.faces.size());
    for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
    const PrimitivePatch pp(faces);
    for (std::size_t e = 0; e < pp.edges.size(); ++e) {
        const auto& ef = pp.edgeFaces[e];
        if (ef.size() <= 2) continue;
        std::string list;
        appendInnerList(list, ef);
        while (!list.empty() && list.back() == '\n') list.pop_back();
        os << hdr << "checkEdges(bool)\n    in file triSurface/triSurface.C at line 291\n    Edge " << e
           << " with vertices (" << pp.edges[e][0] << ' ' << pp.edges[e][1]
           << ") has more than 2 faces connected to it : " << list << "\n";
    }
}

}  // namespace

// `vela surfaceAdd <surface1> <surface2> <output>`: OpenFOAM v1912's
// surfaceAdd. The points of surface 2 follow those of surface 1 (with
// -points, the listed points follow instead and surface 2 is not read);
// regions of surface 2 are offset by the number of surface 1's, or with
// -mergeRegions matched by name (new names appended in order). Then
// triSurface::cleanup(true) merges points, removes illegal triangles and
// reports edges with more than two triangles; the output is sorted by
// region with -mergeRegions (ASCII STL only).
int runSurfaceAdd(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceAdd";
    std::vector<std::string> args;
    std::string pointsFile;
    bool mergeRegions = false;
    double scale = -1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if (a == "-points" && i + 1 < argv.size()) {
                pointsFile = argv[++i];
            } else if (a == "-mergeRegions") {
                mergeRegions = true;
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceAdd [-mergeRegions] [-points <file>] [-scale <factor>] <surface1> "
                             "<surface2> <output>\n"
                             "Add two surfaces, merging their common points, as OpenFOAM's surfaceAdd does.\n";
                return 0;
            } else if (a.size() > 1 && a[0] == '-' && !std::isdigit(static_cast<unsigned char>(a[1])) && a[1] != '.') {
                io::refuse(tool, a + " is not supported yet");
            } else {
                args.push_back(a);
            }
        }
        if (args.size() != 3)
            throw std::runtime_error("expected <surface1> <surface2> <output> (vela surfaceAdd -help)");
        const std::string in1 = args[0], in2 = args[1], out = args[2];
        const std::string outExt = surfaceExt(out);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(tool, "writing surface format ." + outExt + " is not supported yet");
        const bool addPoints = !pointsFile.empty();
        std::ostream& os = std::cout;
        os.precision(6);
        auto q = [](const std::string& f) { return "\"" + f + "\""; };
        if (addPoints) {
            os << "Reading a surface and adding points from a file; merging the points and writing the surface to "
                  "another file\n\nSurface  : "
               << q(in1) << "\nPoints   : " << q(pointsFile) << "\nWriting  : " << q(out) << "\n\n";
        } else {
            os << "Reading two surfaces; merging points and writing the surface to another file\n\n";
            if (mergeRegions)
                os << "Regions from the two files will get merged\nDo not use this option if you want to keep the "
                      "regions separate\n\n";
            else
                os << "Regions from the two files will not get merged\nRegions from " << q(in2)
                   << " will get offset so as not to overlap with the regions in " << q(in1) << "\n\n";
            os << "Surface1 : " << q(in1) << "\nSurface2 : " << q(in2) << "\nWriting  : " << q(out) << "\n\n";
        }
        if (scale > 0) os << "Scaling  : " << scale << "\n";
        auto readScaled = [&](const std::string& f) {
            TriSurfaceData s = readTriSurface(f, tool);
            if (scale > 1e-15 && scale != 1.0)
                for (auto& p : s.points)
                    for (double& c : p) c *= scale;
            return s;
        };
        const TriSurfaceData s1 = readScaled(in1);
        os << "Surface1:\n";
        writeTriSurfaceStats(s1, os);
        os << "\n";
        TriSurfaceData all;
        if (addPoints) {
            if (!io::fileExists(pointsFile)) throw std::runtime_error("cannot open " + pointsFile);
            const io::TokenList toks = io::tokenize(io::readFileContents(pointsFile), pointsFile);
            io::TokenStream ts(toks, pointsFile);
            std::vector<Vec3> extra;
            io::readValue(ts, extra);
            os << "Additional Points:" << extra.size() << "\n";
            all = s1;
            all.regionNames = patchNames(s1);
            for (const Vec3& p : extra) all.points.push_back({p.x, p.y, p.z});
        } else {
            const TriSurfaceData s2 = readScaled(in2);
            os << "Surface2:\n";
            writeTriSurfaceStats(s2, os);
            os << "\n";
            const std::vector<std::string> n1 = patchNames(s1), n2 = patchNames(s2);
            std::vector<int> map1(n1.size()), map2(n2.size());
            std::vector<std::string> names;
            if (mergeRegions) {
                auto lookup = [&](const std::string& nm) {
                    for (std::size_t i = 0; i < names.size(); ++i)
                        if (names[i] == nm) return static_cast<int>(i);
                    names.push_back(nm);
                    return static_cast<int>(names.size() - 1);
                };
                for (std::size_t i = 0; i < n1.size(); ++i) map1[i] = lookup(n1[i]);
                for (std::size_t i = 0; i < n2.size(); ++i) map2[i] = lookup(n2[i]);
            } else {
                os << "Surface " << q(in1) << " has " << n1.size() << " regions\nAll region numbers in " << q(in2)
                   << " will be offset by this amount\n\n";
                names = n1;
                names.insert(names.end(), n2.begin(), n2.end());
                for (std::size_t i = 0; i < n1.size(); ++i) map1[i] = static_cast<int>(i);
                for (std::size_t i = 0; i < n2.size(); ++i) map2[i] = static_cast<int>(n1.size() + i);
            }
            all.points = s1.points;
            all.points.insert(all.points.end(), s2.points.begin(), s2.points.end());
            for (std::size_t f = 0; f < s1.faces.size(); ++f) {
                all.faces.push_back(s1.faces[f]);
                all.region.push_back(map1[static_cast<std::size_t>(s1.region[f])]);
            }
            const int off = static_cast<int>(s1.points.size());
            for (std::size_t f = 0; f < s2.faces.size(); ++f) {
                all.faces.push_back({s2.faces[f][0] + off, s2.faces[f][1] + off, s2.faces[f][2] + off});
                all.region.push_back(map2[static_cast<std::size_t>(s2.region[f])]);
            }
            all.regionNames = names;
            os << "New patches:\n";
            for (std::size_t i = 0; i < names.size(); ++i) os << "    " << i << '\t' << names[i] << "\n";
            os << "\n";
        }
        cleanupSurface(all, os);
        os << "Merged surface:\n";
        writeTriSurfaceStats(all, os);
        os << "\nWriting : " << q(out) << "\n";
        writeTriSurface(all, out, mergeRegions, 6);
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceAdd):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {

// triSurface::subsetMesh: the included faces in order, their points in
// order of first use, every region kept.
TriSurfaceData subsetSurface(const TriSurfaceData& s, const std::vector<char>& include) {
    TriSurfaceData sub;
    sub.regionNames = s.regionNames;
    std::vector<int> map(s.points.size(), -1);
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        if (!include[f]) continue;
        std::array<int, 3> t{};
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t v = static_cast<std::size_t>(s.faces[f][k]);
            if (map[v] < 0) {
                map[v] = static_cast<int>(sub.points.size());
                sub.points.push_back(s.points[v]);
            }
            t[k] = map[v];
        }
        sub.faces.push_back(t);
        sub.region.push_back(s.region[f]);
    }
    return sub;
}

// triSurface::markZones with edges used by more than two faces as borders:
// zones flood-filled from the lowest unzoned face. Also the addressing.
int markMultiplyConnectedZones(const TriSurfaceData& s, std::vector<int>& faceZone, PrimitivePatch& pp) {
    std::vector<std::vector<label>> faces(s.faces.size());
    for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
    pp = PrimitivePatch(faces);
    faceZone.assign(s.faces.size(), -1);
    int zone = 0;
    for (std::size_t start = 0;; ++zone) {
        while (start < s.faces.size() && faceZone[start] != -1) ++start;
        if (start >= s.faces.size()) break;
        faceZone[start] = zone;
        std::vector<label> changed{static_cast<label>(start)};
        while (!changed.empty()) {
            std::vector<label> next;
            for (label f : changed)
                for (label e : pp.faceEdges[static_cast<std::size_t>(f)]) {
                    const auto& ef = pp.edgeFaces[static_cast<std::size_t>(e)];
                    if (ef.size() > 2) continue;
                    for (label g : ef)
                        if (faceZone[static_cast<std::size_t>(g)] == -1) {
                            faceZone[static_cast<std::size_t>(g)] = zone;
                            next.push_back(g);
                        }
                }
            changed.swap(next);
        }
    }
    return zone;
}

}  // namespace

// `vela surfaceSplitByTopology <input> <output>`: OpenFOAM v1912's
// surfaceSplitByTopology. Zones are bounded by edges with more than two
// faces; a zone with an open edge is a baffle part. Up to 10 times, the
// baffle parts are written to <output base>_bafflePart_<i>.<ext> and
// removed; the rest is written to <output>, then each of its zones to
// <output base>_multiplePart_<z>.<ext>.
int runSurfaceSplitByTopology(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceSplitByTopology";
    std::vector<std::string> args;
    try {
        for (const std::string& a : argv) {
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceSplitByTopology <input> <output>\n"
                             "Split the baffle parts and the multiply connected parts off a surface, as\n"
                             "OpenFOAM's surfaceSplitByTopology does.\n";
                return 0;
            }
            if (a.size() > 1 && a[0] == '-') io::refuse(tool, a + " is not supported yet");
            args.push_back(a);
        }
        if (args.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceSplitByTopology -help)");
        const std::string in = args[0], out = args[1];
        const std::string ext = surfaceExt(out);
        if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
            io::refuse(tool, "writing surface format ." + ext + " is not supported yet");
        const std::string base = out.substr(0, out.size() - ext.size() - 1);
        std::cout.precision(6);
        std::cout << "Reading surface from \"" << in << "\"\n";
        TriSurfaceData s = readTriSurface(in, tool);
        std::cout << "Splitting off baffle parts \n";
        bool anyRemoved = false;
        int iter = 0;
        do {
            anyRemoved = false;
            std::vector<int> zone;
            PrimitivePatch pp({});
            const int nZones = markMultiplyConnectedZones(s, zone, pp);
            if (nZones < 2) break;
            std::vector<char> keep(s.faces.size(), 1), baffle(s.faces.size(), 1);
            for (int z = 0; z < nZones; ++z) {
                bool keepZone = true;
                for (std::size_t f = 0; f < s.faces.size() && keepZone; ++f) {
                    if (zone[f] != z) continue;
                    for (label e : pp.faceEdges[f])
                        if (pp.edgeFaces[static_cast<std::size_t>(e)].size() < 2) {
                            keepZone = false;
                            anyRemoved = true;
                            break;
                        }
                }
                for (std::size_t f = 0; f < s.faces.size(); ++f)
                    if (zone[f] == z) {
                        keep[f] = keepZone;
                        baffle[f] = !keepZone;
                    }
            }
            std::cout << "    Iteration " << iter << "\n";
            const TriSurfaceData bs = subsetSurface(s, baffle);
            if (!bs.faces.empty()) {
                const std::string name = base + "_bafflePart_" + std::to_string(iter) + "." + ext;
                std::cout << "    Writing baffle part to \"" << name << "\"\n";
                writeTriSurface(bs, name, false, 6);
            }
            s = subsetSurface(s, keep);
            if (iter == 10)
                std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file "
                             "surfaceSplitByTopology.C at line 167\n    Iteration limit of 10reached\n";
            ++iter;
        } while (anyRemoved && iter < 10);
        std::cout << "Writing new surface to \"" << out << "\"\n";
        writeTriSurface(s, out, false, 6);
        std::vector<int> zone;
        PrimitivePatch pp({});
        const int nZones = markMultiplyConnectedZones(s, zone, pp);
        std::cout << "Splitting remaining multiply connected parts\n";
        for (int z = 0; z < nZones; ++z) {
            std::vector<char> inc(s.faces.size(), 0);
            for (std::size_t f = 0; f < s.faces.size(); ++f) inc[f] = zone[f] == z;
            const std::string name = base + "_multiplePart_" + std::to_string(z) + "." + ext;
            std::cout << "    Writing mulitple part " << z << " to \"" << name << "\"\n";
            writeTriSurface(subsetSurface(s, inc), name, false, 6);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceSplitByTopology):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {

using P3 = std::array<double, 3>;

P3 sub3(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot3(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag3(const P3& a) { return std::sqrt(dot3(a, a)); }

// The addressing of a triSurface (PrimitivePatch numbering) with its local
// points and pointFaces (faces ascending).
struct SurfAddr {
    PrimitivePatch pp;
    std::vector<P3> lp;
    std::vector<std::vector<label>> pointFaces;
    explicit SurfAddr(const TriSurfaceData& s) : pp(faceLists(s)) {
        lp.resize(pp.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) lp[i] = s.points[static_cast<std::size_t>(pp.meshPoints[i])];
        pointFaces.resize(pp.nPoints());
        for (std::size_t f = 0; f < pp.localFaces.size(); ++f)
            for (label v : pp.localFaces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
    }
    static std::vector<std::vector<label>> faceLists(const TriSurfaceData& s) {
        std::vector<std::vector<label>> faces(s.faces.size());
        for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
        return faces;
    }
};

// triSurface(localFaces, patches, localPoints): the surface in local point
// labels with every local point.
TriSurfaceData localSurface(const TriSurfaceData& s, const SurfAddr& a) {
    TriSurfaceData r;
    r.regionNames = s.regionNames;
    r.points = a.lp;
    r.region = s.region;
    r.faces.resize(s.faces.size());
    for (std::size_t f = 0; f < s.faces.size(); ++f)
        for (std::size_t k = 0; k < 3; ++k) r.faces[f][k] = static_cast<int>(a.pp.localFaces[f][k]);
    return r;
}

// line::nearestDist: hit only strictly inside the segment a-b.
bool lineNearest(const P3& a, const P3& b, const P3& p, P3& hit, double& dist) {
    const P3 v = sub3(b, a), w = sub3(p, a);
    const double c1 = dot3(v, w);
    if (c1 <= 0) {
        hit = a;
        dist = mag3(sub3(p, a));
        return false;
    }
    const double c2 = dot3(v, v);
    if (c2 <= c1) {
        hit = b;
        dist = mag3(sub3(p, b));
        return false;
    }
    const double bw = c1 / c2;
    hit = {a[0] + bw * v[0], a[1] + bw * v[1], a[2] + bw * v[2]};
    dist = mag3(sub3(p, hit));
    return true;
}

// triangle::quality: area over that of the equilateral triangle with the
// same circumradius.
double triQuality(const P3& a, const P3& b, const P3& c) {
    const double d1 = dot3(sub3(c, a), sub3(b, a));
    const P3 cb = sub3(c, b);
    const double d2 = dot3({-cb[0], -cb[1], -cb[2]}, sub3(b, a));
    const double d3 = dot3(sub3(c, a), cb);
    const double denom = d2 * d3 + d3 * d1 + d1 * d2;
    double r;
    if (std::abs(denom) < 1e-300) {
        r = 1e15;
    } else {
        const double q = (d1 + d2) * (d2 + d3) * (d3 + d1) / denom;
        r = 0.5 * std::sqrt(std::min(1e15, std::max(0.0, q)));
    }
    if (r < 1e-150) return 1e-15;
    const P3 u = sub3(b, a), w = sub3(c, a);
    const P3 n = {0.5 * (u[1] * w[2] - u[2] * w[1]), 0.5 * (u[2] * w[0] - u[0] * w[2]),
                  0.5 * (u[0] * w[1] - u[1] * w[0])};
    return mag3(n) / (r * r * 3.0 * std::sqrt(3.0) / 4.0);
}

constexpr const char* kCleanTool = "surfaceClean";
constexpr int kCleanMaxIter = 10000;

// collapseEdge: per pass, each triangle (not next to one already
// collapsed) with an edge shorter than minLen loses it, the edge's end
// merging into its start at their midpoint.
long collapseEdges(TriSurfaceData& s, double minLen, std::ostream& os) {
    long total = 0;
    for (int iter = 0;; ++iter) {
        if (iter > kCleanMaxIter) io::refuse(kCleanTool, "edge collapsing that does not converge");
        const SurfAddr a(s);
        const std::size_t np = a.lp.size(), nf = s.faces.size();
        std::vector<label> pointMap(np);
        for (std::size_t i = 0; i < np; ++i) pointMap[i] = static_cast<label>(i);
        std::vector<P3> newPoints = a.lp;
        std::vector<char> ok(nf, 1);
        long n = 0;
        for (std::size_t f = 0; f < nf; ++f) {
            if (!ok[f]) continue;
            const auto& lf = a.pp.localFaces[f];
            for (std::size_t fp = 0; fp < 3; ++fp) {
                const auto v = static_cast<std::size_t>(lf[fp]), v1 = static_cast<std::size_t>(lf[(fp + 1) % 3]);
                if (mag3(sub3(a.lp[v1], a.lp[v])) < minLen) {
                    pointMap[v1] = static_cast<label>(v);
                    newPoints[v] = {0.5 * (a.lp[v1][0] + a.lp[v][0]), 0.5 * (a.lp[v1][1] + a.lp[v][1]),
                                    0.5 * (a.lp[v1][2] + a.lp[v][2])};
                    ++n;
                    ok[f] = 0;
                    for (label q : lf)
                        for (label g : a.pointFaces[static_cast<std::size_t>(q)]) ok[static_cast<std::size_t>(g)] = 0;
                    break;
                }
            }
        }
        os << "collapseEdge : collapsing " << n << " triangles to a single edge.\n";
        total += n;
        if (n == 0) break;
        TriSurfaceData r;
        r.regionNames = s.regionNames;
        r.points = newPoints;
        for (std::size_t f = 0; f < nf; ++f) {
            const auto& lf = a.pp.localFaces[f];
            const label A = pointMap[static_cast<std::size_t>(lf[0])], B = pointMap[static_cast<std::size_t>(lf[1])],
                        C = pointMap[static_cast<std::size_t>(lf[2])];
            if (A != B && A != C && B != C) {
                r.faces.push_back({static_cast<int>(A), static_cast<int>(B), static_cast<int>(C)});
                r.region.push_back(s.region[f]);
            }
        }
        s = std::move(r);
    }
    s = localSurface(s, SurfAddr(s));
    return total;
}

// collapseBase: triangles whose opposite vertex lies within minLen of an
// edge (projecting inside it), or of quality below minQuality, are removed;
// connected groups of them are replaced by splitting the triangles round
// them at the group's outside vertices, ordered along its longest span.
long collapseBases(TriSurfaceData& s, double minLen, double minQuality, std::ostream& os) {
    long total = 0;
    for (int iter = 0;; ++iter) {
        if (iter > kCleanMaxIter) io::refuse(kCleanTool, "base collapsing that does not converge");
        const SurfAddr a(s);
        const PrimitivePatch& pp = a.pp;
        const std::size_t nf = s.faces.size(), ne = pp.edges.size();
        // markCollapsedFaces
        std::vector<label> faceToEdge(nf, -1);
        for (std::size_t e = 0; e < ne; ++e) {
            const auto& ed = pp.edges[e];
            for (label f : pp.edgeFaces[e]) {
                const auto& lf = pp.localFaces[static_cast<std::size_t>(f)];
                label opp = -1;
                for (label v : lf)
                    if (v != ed[0] && v != ed[1]) opp = v;
                P3 hit;
                double dist = 0;
                const bool h = lineNearest(a.lp[static_cast<std::size_t>(ed[0])], a.lp[static_cast<std::size_t>(ed[1])],
                                           a.lp[static_cast<std::size_t>(opp)], hit, dist);
                if (!h) continue;
                const auto& gf = s.faces[static_cast<std::size_t>(f)];
                if (dist < minLen ||
                    triQuality(s.points[static_cast<std::size_t>(gf[0])], s.points[static_cast<std::size_t>(gf[1])],
                               s.points[static_cast<std::size_t>(gf[2])]) < minQuality) {
                    if (faceToEdge[static_cast<std::size_t>(f)] != -1)
                        io::refuse(kCleanTool, "a triangle marked for collapse onto two edges (OpenFOAM aborts)");
                    faceToEdge[static_cast<std::size_t>(f)] = static_cast<label>(e);
                }
            }
        }
        // markRegions: connected collapsed triangles.
        std::vector<label> collapseRegion(nf, -1);
        label nRegions = 0;
        for (std::size_t f0 = 0; f0 < nf; ++f0) {
            if (collapseRegion[f0] != -1 || faceToEdge[f0] == -1) continue;
            const label r = nRegions++;
            std::vector<label> stack{static_cast<label>(f0)};
            collapseRegion[f0] = r;
            while (!stack.empty()) {
                const label f = stack.back();
                stack.pop_back();
                for (label e : pp.faceEdges[static_cast<std::size_t>(f)])
                    for (label g : pp.edgeFaces[static_cast<std::size_t>(e)])
                        if (faceToEdge[static_cast<std::size_t>(g)] != -1 &&
                            collapseRegion[static_cast<std::size_t>(g)] == -1) {
                            collapseRegion[static_cast<std::size_t>(g)] = r;
                            stack.push_back(g);
                        }
            }
        }
        auto edgeType = [&](std::size_t e) -> label {
            bool uncollapsed = false;
            label region = -1;
            for (label f : pp.edgeFaces[e]) {
                const label r = collapseRegion[static_cast<std::size_t>(f)];
                if (r == -1)
                    uncollapsed = true;
                else if (region == -1)
                    region = r;
                else if (region != r)
                    io::refuse(kCleanTool, "an edge between two collapse regions (OpenFOAM aborts)");
            }
            if (uncollapsed) return region == -1 ? -1 : region;
            return -2;
        };
        // getOutsideVerts
        std::vector<std::vector<label>> outside(static_cast<std::size_t>(nRegions));
        std::vector<label> eType(ne);
        for (std::size_t e = 0; e < ne; ++e) {
            eType[e] = edgeType(e);
            if (eType[e] < 0) continue;
            auto& rv = outside[static_cast<std::size_t>(eType[e])];
            for (label v : pp.edges[e])
                if (std::find(rv.begin(), rv.end(), v) == rv.end()) rv.push_back(v);
        }
        std::vector<std::array<label, 2>> span(static_cast<std::size_t>(nRegions));
        std::vector<std::vector<label>> ordered(static_cast<std::size_t>(nRegions));
        for (std::size_t r = 0; r < static_cast<std::size_t>(nRegions); ++r) {
            const auto& ov = outside[r];
            if (ov.size() < 2) io::refuse(kCleanTool, "a collapse region with fewer than two outside vertices");
            double maxDist = -1e15;
            for (std::size_t i = 0; i < ov.size(); ++i)
                for (std::size_t j = i + 1; j < ov.size(); ++j) {
                    const double d =
                        mag3(sub3(a.lp[static_cast<std::size_t>(ov[i])], a.lp[static_cast<std::size_t>(ov[j])]));
                    if (d > maxDist) {
                        maxDist = d;
                        span[r] = {ov[i], ov[j]};
                    }
                }
            const P3& p0 = a.lp[static_cast<std::size_t>(span[r][0])];
            const P3& p1 = a.lp[static_cast<std::size_t>(span[r][1])];
            std::vector<double> weights;
            for (label v : ov) {
                if (v == span[r][0] || v == span[r][1]) continue;
                P3 hit;
                double dist = 0;
                if (!lineNearest(p0, p1, a.lp[static_cast<std::size_t>(v)], hit, dist))
                    io::refuse(kCleanTool, "an outside vertex that does not project onto its region's span");
                const double w = mag3(sub3(hit, p0)) / mag3(sub3(p1, p0));
                if (w <= 0 || w >= 1) io::refuse(kCleanTool, "an outside vertex with an illegal weight");
                std::size_t at = weights.size();
                for (std::size_t k = 0; k < weights.size(); ++k) {
                    if (std::abs(weights[k] - w) < 1e-15)
                        io::refuse(kCleanTool, "two outside vertices at the same place along a span (OpenFOAM warns)");
                    if (weights[k] > w) {
                        at = k;
                        break;
                    }
                }
                weights.insert(weights.begin() + static_cast<std::ptrdiff_t>(at), w);
                ordered[r].insert(ordered[r].begin() + static_cast<std::ptrdiff_t>(at), v);
            }
        }
        auto findIn = [](const std::vector<label>& l, label v) -> long {
            for (std::size_t i = 0; i < l.size(); ++i)
                if (l[i] == v) return static_cast<long>(i);
            return -1;
        };
        auto range = [](const std::vector<label>& l, long size, long start, bool rev) {
            std::vector<label> r(l.begin() + start, l.begin() + start + size);
            if (rev) std::reverse(r.begin(), r.end());
            return r;
        };
        std::vector<std::array<int, 3>> newTris;
        std::vector<int> newRegion;
        std::vector<char> handled(nf, 0);
        long nSplit = 0;
        for (std::size_t e = 0; e < ne; ++e) {
            const label r = eType[e];
            if (r < 0) continue;
            const auto& ed = pp.edges[e];
            const auto& sp = span[static_cast<std::size_t>(r)];
            const auto& ov = ordered[static_cast<std::size_t>(r)];
            const long sz = static_cast<long>(ov.size());
            auto need = [&](long i) {
                if (i < 0) io::refuse(kCleanTool, "a region edge whose vertex is not among the ordered vertices");
                return i;
            };
            std::vector<label> split;
            if (ed[0] == sp[0]) {
                split = ed[1] == sp[1] ? ov : range(ov, need(findIn(ov, ed[1])), 0, false);
            } else if (ed[0] == sp[1]) {
                if (ed[1] == sp[0]) {
                    split = range(ov, sz, 0, true);
                } else {
                    const long i1 = need(findIn(ov, ed[1]));
                    split = range(ov, sz - (i1 + 1), i1 + 1, true);
                }
            } else if (ed[1] == sp[0]) {
                split = range(ov, need(findIn(ov, ed[0])), 0, true);
            } else if (ed[1] == sp[1]) {
                const long i0 = need(findIn(ov, ed[0]));
                split = range(ov, sz - (i0 + 1), i0 + 1, false);
            } else {
                const long i0 = need(findIn(ov, ed[0])), i1 = need(findIn(ov, ed[1]));
                split = i0 < i1 ? range(ov, i1 - i0 - 1, i0 + 1, false) : range(ov, i0 - i1 - 1, i1 + 1, true);
            }
            if (split.empty()) continue;
            for (label f : pp.edgeFaces[e]) {
                const auto fi = static_cast<std::size_t>(f);
                if (handled[fi] || faceToEdge[fi] != -1) continue;
                const auto& lf = pp.localFaces[fi];
                const int reg = s.region[fi];
                std::size_t fp = 0;
                while (lf[fp] != ed[0]) ++fp;
                const label a0 = lf[fp], a1 = lf[(fp + 1) % 3], a2 = lf[(fp + 2) % 3];
                auto add = [&](label x, label y, label z) {
                    newTris.push_back({static_cast<int>(x), static_cast<int>(y), static_cast<int>(z)});
                    newRegion.push_back(reg);
                };
                if (a1 == ed[1]) {
                    add(a2, a0, split[0]);
                    for (std::size_t i = 1; i < split.size(); ++i) add(a2, split[i - 1], split[i]);
                    add(a2, split.back(), a1);
                } else if (a2 == ed[1]) {
                    add(a1, a2, split.back());
                    for (std::size_t i = split.size() - 1; i > 0; --i) add(a1, split[i], split[i - 1]);
                    add(a1, split[0], a0);
                } else {
                    throw std::runtime_error("surfaceClean: edge not on its triangle");
                }
                handled[fi] = 1;
                ++nSplit;
            }
        }
        for (std::size_t f = 0; f < nf; ++f)
            if (!handled[f] && faceToEdge[f] == -1) {
                const auto& lf = pp.localFaces[f];
                newTris.push_back({static_cast<int>(lf[0]), static_cast<int>(lf[1]), static_cast<int>(lf[2])});
                newRegion.push_back(s.region[f]);
            }
        os << "collapseBase : collapsing " << nSplit << " triangles by splitting their base edge.\n";
        total += nSplit;
        if (nSplit == 0) break;
        TriSurfaceData r;
        r.regionNames = s.regionNames;
        r.points = a.lp;
        r.faces = std::move(newTris);
        r.region = std::move(newRegion);
        s = std::move(r);
    }
    s = localSurface(s, SurfAddr(s));
    return total;
}

}  // namespace

// `vela surfaceClean <input> <length> <quality> <output>`: OpenFOAM v1912's
// surfaceClean: cleanup, then short edges collapsed and sliver triangles
// removed by splitting the triangles next to them.
int runSurfaceClean(const std::vector<std::string>& argv) {
    std::vector<std::string> args;
    bool noClean = false;
    double scale = -1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if (a == "-noClean") {
                noClean = true;
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceClean [-noClean] [-scale <factor>] <input> <length> <quality> "
                             "<output>\n"
                             "Clean a surface by collapsing small edges and sliver triangles, as OpenFOAM's "
                             "surfaceClean does.\n";
                return 0;
            } else if (a.size() > 1 && a[0] == '-' && !std::isdigit(static_cast<unsigned char>(a[1])) && a[1] != '.') {
                io::refuse(kCleanTool, a + " is not supported yet");
            } else {
                args.push_back(a);
            }
        }
        if (args.size() != 4)
            throw std::runtime_error("expected <input> <length> <quality> <output> (vela surfaceClean -help)");
        const std::string in = args[0], out = args[3];
        const double minLen = std::stod(args[1]), minQuality = std::stod(args[2]);
        const std::string outExt = surfaceExt(out);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(kCleanTool, "writing surface format ." + outExt + " is not supported yet");
        std::ostream& os = std::cout;
        os.precision(6);
        auto q = [](const std::string& f) { return "\"" + f + "\""; };
        os << "Reading surface " << q(in) << "\nCollapsing all triangles with\n    edges or heights < " << minLen
           << "\n    quality          < " << minQuality << "\nWriting result to " << q(out) << "\n\n";
        os << "Reading surface from " << q(in) << " ...\n\n";
        TriSurfaceData s = readTriSurface(in, kCleanTool);
        if (scale > 1e-15 && scale != 1.0)
            for (auto& p : s.points)
                for (double& c : p) c *= scale;
        s.regionNames = patchNames(s);
        writeTriSurfaceStats(s, os);
        if (!noClean) {
            os << "Removing duplicate and illegal triangles ...\n\n";
            cleanupSurface(s, os);
        }
        os << "Collapsing triangles to edges ...\n\n";
        while (collapseEdges(s, minLen, os) != 0) {
        }
        while (collapseBases(s, minLen, minQuality, os) != 0) {
        }
        os << "\nResulting surface:\n";
        writeTriSurfaceStats(s, os);
        os << "\nWriting refined surface to " << q(out) << " ...\n";
        writeTriSurface(s, out, false, 6);
        os << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceClean):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
