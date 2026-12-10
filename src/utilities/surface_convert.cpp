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

#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "surfaceConvert";

void writeStats(const TriSurfaceData& s, std::ostream& os) {
    std::vector<char> used(s.points.size(), 0);
    std::set<int> regions;
    std::size_t n = 0;
    std::array<double, 3> lo{1e150, 1e150, 1e150}, hi{-1e150, -1e150, -1e150};  // boundBox::invertedBox
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        regions.insert(s.region[f]);
        for (int v : s.faces[f]) {
            if (used[static_cast<std::size_t>(v)]) continue;
            used[static_cast<std::size_t>(v)] = 1;
            ++n;
            for (int k = 0; k < 3; ++k) {
                lo[static_cast<std::size_t>(k)] =
                    std::min(lo[static_cast<std::size_t>(k)],
                             s.points[static_cast<std::size_t>(v)][static_cast<std::size_t>(k)]);
                hi[static_cast<std::size_t>(k)] =
                    std::max(hi[static_cast<std::size_t>(k)],
                             s.points[static_cast<std::size_t>(v)][static_cast<std::size_t>(k)]);
            }
        }
    }
    os << "Triangles    : " << s.faces.size() << " in " << regions.size() << " region(s)\n"
       << "Vertices     : " << n << "\n"
       << "Bounding Box : (" << lo[0] << ' ' << lo[1] << ' ' << lo[2] << ") (" << hi[0] << ' ' << hi[1] << ' ' << hi[2]
       << ")\n";
}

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
        writeStats(s, std::cout);
        while (true) {
            const std::size_t nOld = usedPoints(s);
            mergeSurfacePoints(s, tol);
            std::cout << "After merging points:\n";
            writeStats(s, std::cout);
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
        writeStats(s, std::cout);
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

}  // namespace vela::utilities
