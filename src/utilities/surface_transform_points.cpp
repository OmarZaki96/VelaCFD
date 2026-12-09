// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceTransformPoints`: OpenFOAM v1912's surfaceTransformPoints,
// matched black-box on its MeshedSurface (polygon) reading and OBJ writing:
//  - operations run in a fixed order: -translate, minus -origin, one
//    rotation (-rotate, else -rotate-angle, else -rollPitchYaw, else
//    -yawPitchRoll), -scale (1 or 3 values), plus -origin. The origin is
//    taken off and put back even when nothing rotates or scales;
//  - OBJ input: "v" read with strtod, "g" starts a zone (faces before any
//    group go to zone0), "f" keeps polygons of 3 or more vertices (the
//    index before '/', minus one), other records are skipped; zones that
//    reappear out of order are gathered by a stable sort; empty zones stay;
//  - STL input (also .gz): vertex occurrences merged, solids are zones
//    ("solid" when unnamed; binary files: one zone per facet attribute,
//    zone<i>), faces stably sorted by zone;
//  - OBJ output: a commented header (points, faces, zones), "v" lines at 6
//    significant digits, then per zone "g <name>" and its "f" lines.
#include "vela/utilities/surface_transform_points.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "rotations.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfaceTransformPoints";

using rotations::T33;
using rotations::V3;

struct Surface {
    std::vector<V3> points;
    std::vector<std::vector<int>> faces;
    std::vector<int> zone;
    std::vector<std::string> zoneNames;
};

std::vector<double> numbers(const std::string& opt, const std::string& text,
                            std::initializer_list<std::size_t> counts) {
    std::vector<double> v;
    for (const io::Token& t : io::tokenize(text, opt)) {
        if (t.isNumber())
            v.push_back(t.number());
        else if (!t.isPunct('(') && !t.isPunct(')'))
            throw std::runtime_error(opt + ": cannot read '" + text + "'");
    }
    for (std::size_t c : counts)
        if (v.size() == c) return v;
    throw std::runtime_error(opt + ": cannot read '" + text + "'");
}

// Extension of a surface file name, a trailing .gz ignored.
std::string extOf(std::string name) {
    name = fs::path(name).filename().string();
    if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
    const auto dot = name.rfind('.');
    return dot == std::string::npos ? "" : name.substr(dot + 1);
}

// Name without directory and extension (OpenFOAM's fileName::nameLessExt).
std::string stemOf(const std::string& path) {
    const std::string name = fs::path(path).filename().string();
    const auto dot = name.rfind('.');
    return dot == std::string::npos ? name : name.substr(0, dot);
}

void sortByZone(Surface& s) {
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return s.zone[a] < s.zone[b]; });
    std::vector<std::vector<int>> f;
    std::vector<int> z;
    for (std::size_t i : order) {
        f.push_back(std::move(s.faces[i]));
        z.push_back(s.zone[i]);
    }
    s.faces = std::move(f);
    s.zone = std::move(z);
}

// OpenFOAM's word::validate: drop whitespace, quotes and the characters a
// word may not hold.
std::string validWord(const std::string& s) {
    std::string w;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c)) || c == '"' || c == '\'' || c == '/' || c == ';' || c == '{' ||
            c == '}')
            continue;
        w.push_back(c);
    }
    return w;
}

Surface readObj(const std::string& text, const std::string& file) {
    Surface s;
    std::map<std::string, int> lookup;
    int zoneId = -1;
    std::istringstream is(text);
    std::string raw;
    auto nextLine = [&](std::string& line) {
        // Skips empty and comment lines.
        while (std::getline(is, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] != '#') return true;
        }
        line.clear();
        return false;
    };
    while (nextLine(raw)) {
        std::string line = raw;
        while (!line.empty() && line.back() == '\\') {
            line.pop_back();
            std::string more;
            nextLine(more);
            line += more;
        }
        std::vector<std::string> t;
        {
            std::istringstream ls(line);
            std::string w;
            while (ls >> w) t.push_back(w);
        }
        if (t.size() < 2) continue;
        const std::string cmd = validWord(t[0]);
        if (cmd == "v") {
            if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            V3 p{};
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                p[static_cast<std::size_t>(k)] = std::strtod(b, &end);
                if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
            }
            s.points.push_back(p);
        } else if (cmd == "g") {
            const std::string nm = validWord(t[1]);
            auto it = lookup.find(nm);
            if (it == lookup.end()) {
                it = lookup.emplace(nm, static_cast<int>(s.zoneNames.size())).first;
                s.zoneNames.push_back(nm);
            }
            zoneId = it->second;
        } else if (cmd == "f") {
            if (zoneId < 0) {
                zoneId = 0;
                lookup.emplace("zone0", 0);
                s.zoneNames.push_back("zone0");
            }
            std::vector<int> f;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0') io::refuse(kTool, file + ": cannot read face vertex " + t[k]);
                if (v < 1) io::refuse(kTool, file + ": relative or zero face vertex " + t[k] + " is not supported");
                f.push_back(static_cast<int>(v - 1));
            }
            if (f.size() >= 3) {
                s.faces.push_back(std::move(f));
                s.zone.push_back(zoneId);
            }
        }
    }
    for (const auto& f : s.faces)
        for (int v : f)
            if (static_cast<std::size_t>(v) >= s.points.size())
                io::refuse(kTool, file + ": face vertex " + std::to_string(v + 1) + " out of range");
    sortByZone(s);
    return s;
}

// STL as MeshedSurface reads it: the vertex occurrences merged as
// OpenFOAM's mergePoints does (squared distance from the origin, the
// squares in single and their sum in double precision, tolerance 1e-13 ASCII / 1e-14 binary), points numbered in
// order of that distance (stable), a merged point keeping its last occurrence.
Surface readStl(const std::string& raw, const std::string& file) {
    StlTriangles st = readStlTriangles(raw, file, kTool, true);
    const std::size_t n = st.tris.size() * 3;
    std::vector<std::array<float, 3>> pts(n);
    for (std::size_t f = 0; f < st.tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m)
            pts[3 * f + m] = {st.tris[f][3 * m], st.tris[f][3 * m + 1], st.tris[f][3 * m + 2]};
    Surface s;
    std::vector<int> pointMap(n, -1);
    if (n > 0) {
        const std::array<float, 3> o{0, 0, 0};  // mergePoints compares about the origin
        std::vector<double> mag2(n);
        for (std::size_t i = 0; i < n; ++i) {
            const float dx = pts[i][0] - o[0], dy = pts[i][1] - o[1], dz = pts[i][2] - o[2];
            const float a = dx * dx, b = dy * dy, c = dz * dz;  // squares in float, summed in double
            mag2[i] = static_cast<double>(a) + static_cast<double>(b) + static_cast<double>(c);
        }
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
        const double tol = st.ascii ? 1e-13 : 1e-14;
        const double tolSqr = tol * tol;
        int next = 0;
        pointMap[order[0]] = next++;
        for (std::size_t si = 1; si < n; ++si) {
            const std::size_t pi = order[si];
            const auto& p = pts[pi];
            const double sortedTol =
                2 * tol *
                (std::abs(static_cast<double>(p[0] - o[0])) + std::abs(static_cast<double>(p[1] - o[1])) +
                 std::abs(static_cast<double>(p[2] - o[2])));
            int eq = -1;
            for (std::size_t sj = si; sj-- > 0 && std::abs(mag2[order[sj]] - mag2[pi]) <= sortedTol;) {
                const auto& q = pts[order[sj]];
                const double dx = static_cast<double>(p[0]) - q[0], dy = static_cast<double>(p[1]) - q[1],
                             dz = static_cast<double>(p[2]) - q[2];
                if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                    eq = pointMap[order[sj]];
                    break;
                }
            }
            pointMap[pi] = eq >= 0 ? eq : next++;
        }
        s.points.resize(static_cast<std::size_t>(next));
        for (std::size_t i = 0; i < n; ++i)
            s.points[static_cast<std::size_t>(pointMap[i])] = {pts[i][0], pts[i][1], pts[i][2]};
    }
    for (std::size_t f = 0; f < st.tris.size(); ++f) {
        s.faces.push_back({pointMap[3 * f], pointMap[3 * f + 1], pointMap[3 * f + 2]});
        s.zone.push_back(st.region[f]);
    }
    s.zoneNames = st.names;
    for (std::size_t i = 0; i < s.zoneNames.size(); ++i)
        if (s.zoneNames[i].empty()) s.zoneNames[i] = st.ascii ? "solid" : "zone" + std::to_string(i);
    sortByZone(s);
    return s;
}

std::string dateTime() {
    const std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

void writeObj(const std::string& path, const Surface& s) {
    std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
    for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
    std::ostringstream os;
    os << std::setprecision(6);
    os << "# Wavefront OBJ file written " << dateTime() << "\no " << stemOf(path)
       << "\n\n# points : " << s.points.size() << "\n# faces  : " << s.faces.size()
       << "\n# zones  : " << s.zoneNames.size() << "\n";
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z)
        os << "#   " << z << "  " << s.zoneNames[z] << "  (nFaces: " << sizes[z] << ")\n";
    os << "\n# <points count=\"" << s.points.size() << "\">\n";
    for (const V3& p : s.points) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
    os << "# </points>\n\n# <faces count=\"" << s.faces.size() << "\">\n";
    std::size_t fi = 0;
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z) {
        if (!s.zoneNames[z].empty()) os << "g " << s.zoneNames[z] << '\n';
        for (std::size_t k = 0; k < sizes[z]; ++k, ++fi) {
            os << 'f';
            for (int v : s.faces[fi]) os << ' ' << v + 1;
            os << '\n';
        }
    }
    os << "# </faces>\n";
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

std::string vec(const V3& v) {
    std::ostringstream os;
    os << std::setprecision(6) << '(' << v[0] << ' ' << v[1] << ' ' << v[2] << ')';
    return os.str();
}

std::string tensor(const T33& r) {
    std::ostringstream os;
    os << std::setprecision(6) << '(';
    for (int i = 0; i < 9; ++i) os << (i ? " " : "") << r[static_cast<std::size_t>(i)];
    os << ')';
    return os.str();
}

}  // namespace

int runSurfaceTransformPoints(const std::vector<std::string>& argv) {
    try {
        std::optional<std::string> translate, rotate, rotateAngle, rpy, ypr, scale, origin;
        std::vector<std::string> files;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceTransformPoints [-translate <vector>] [-origin <point>]\n"
                             "       [-rotate '((a)(b))'] [-rotate-angle '((axis) degrees)'] [-rollPitchYaw <vector>]\n"
                             "       [-yawPitchRoll <vector>] [-scale <scalar|vector>] <input> <output>\n"
                             "Translate, rotate and scale the points of a surface (OBJ or STL in, OBJ out), as\n"
                             "OpenFOAM's surfaceTransformPoints does.\n";
                return 0;
            } else if (s == "-translate" && more) {
                translate = argv[++i];
            } else if (s == "-origin" && more) {
                origin = argv[++i];
            } else if (s == "-rotate" && more) {
                rotate = argv[++i];
            } else if (s == "-rotate-angle" && more) {
                rotateAngle = argv[++i];
            } else if (s == "-rollPitchYaw" && more) {
                rpy = argv[++i];
            } else if (s == "-yawPitchRoll" && more) {
                ypr = argv[++i];
            } else if (s == "-scale" && more) {
                scale = argv[++i];
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                files.push_back(s);
            }
        }
        if (files.size() != 2)
            throw std::runtime_error("expected <input> <output> (vela surfaceTransformPoints -help)");
        if (!translate && !rotate && !rotateAngle && !rpy && !ypr && !scale)
            throw std::runtime_error(
                "No operation supplied, use at least one of the following:\n"
                "    -translate -rotate -rotate-angle -rollPitchYaw -yawPitchRoll -scale");
        const std::string in = files[0], outPath = files[1];
        const std::string inExt = extOf(in);
        if (inExt != "obj" && inExt != "stl")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if (fs::path(outPath).extension() != ".obj")
            io::refuse(kTool, "writing surface format " + fs::path(outPath).extension().string() +
                                  " is not supported yet (only .obj)");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        std::cout << "Reading surf from \"" << in << "\" ...\nWriting surf to \"" << outPath << "\" ...\n";
        const std::string raw = io::readFileContents(in);
        Surface surf = inExt == "obj" ? readObj(raw, in) : readStl(raw, in);

        std::vector<V3>& pts = surf.points;
        if (translate) {
            const auto v = numbers("-translate", *translate, {3});
            const V3 t{v[0], v[1], v[2]};
            std::cout << "Translating points by " << vec(t) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] += t[static_cast<std::size_t>(k)];
        }
        V3 org{};
        if (origin) {
            const auto v = numbers("-origin", *origin, {3});
            org = {v[0], v[1], v[2]};
            std::cout << "Set origin for rotations to " << vec(org) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] -= org[static_cast<std::size_t>(k)];
        }
        std::optional<T33> rot;
        if (rotate) {
            const auto v = numbers("-rotate", *rotate, {6});
            rot = rotations::rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
        } else if (rotateAngle) {
            const auto v = numbers("-rotate-angle", *rotateAngle, {4});
            std::cout << "Rotating points \n    about " << vec({v[0], v[1], v[2]}) << "\n    angle " << v[3] << "\n";
            const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            if (std::abs(v[3]) < 1e-300 || m < 1e-15)
                rot = T33{1, 0, 0, 0, 1, 0, 0, 0, 1};
            else
                rot = rotations::axisAngle({v[0], v[1], v[2]}, v[3]);
        } else if (rpy) {
            const auto v = numbers("-rollPitchYaw", *rpy, {3});
            rot = rotations::mul(rotations::mul(rotations::rotX(v[0]), rotations::rotY(v[1])), rotations::rotZ(v[2]));
        } else if (ypr) {
            const auto v = numbers("-yawPitchRoll", *ypr, {3});
            rot = rotations::mul(rotations::mul(rotations::rotZ(v[0]), rotations::rotY(v[1])), rotations::rotX(v[2]));
        }
        if (rot) {
            std::cout << "Rotating points by " << tensor(*rot) << "\n";
            for (V3& p : pts) p = rotations::apply(*rot, p);
        }
        if (scale) {
            const auto v = numbers("-scale", *scale, {1, 3});
            const V3 sc = v.size() == 1 ? V3{v[0], v[0], v[0]} : V3{v[0], v[1], v[2]};
            std::cout << "Scaling points by " << vec(sc) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] *= sc[static_cast<std::size_t>(k)];
        }
        if (origin) {
            std::cout << "Unset origin for rotations from " << vec(org) << "\n";
            for (V3& p : pts)
                for (int k = 0; k < 3; ++k) p[static_cast<std::size_t>(k)] += org[static_cast<std::size_t>(k)];
        }
        writeObj(outPath, surf);
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceTransformPoints):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
