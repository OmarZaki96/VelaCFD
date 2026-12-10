// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "meshed_surface_io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>

#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities::msurf {

namespace fs = std::filesystem;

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

namespace {

void sortByZone(MeshedSurface& s) {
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

}  // namespace

MeshedSurface readMeshedObj(const std::string& text, const std::string& file, const char* tool) {
    MeshedSurface s;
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
            if (t.size() < 4) io::refuse(tool, file + ": vertex line with fewer than 3 coordinates");
            std::array<double, 3> p{};
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                p[static_cast<std::size_t>(k)] = std::strtod(b, &end);
                if (end == b || *end != '\0') io::refuse(tool, file + ": cannot read vertex coordinate " + b);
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
                if (idx.empty() || *end != '\0') io::refuse(tool, file + ": cannot read face vertex " + t[k]);
                if (v < 1) io::refuse(tool, file + ": relative or zero face vertex " + t[k] + " is not supported");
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
                io::refuse(tool, file + ": face vertex " + std::to_string(v + 1) + " out of range");
    sortByZone(s);
    return s;
}

// STL as MeshedSurface reads it: the vertex occurrences merged as
// OpenFOAM's mergePoints does (squared distance from the origin, the
// squares in single and their sum in double precision, tolerance 1e-13 ASCII / 1e-14 binary), points numbered in
// order of that distance (stable), a merged point keeping its last occurrence.
MeshedSurface readMeshedStl(const std::string& raw, const std::string& file, const char* tool) {
    StlTriangles st = readStlTriangles(raw, file, tool, true);
    const std::size_t n = st.tris.size() * 3;
    std::vector<std::array<float, 3>> pts(n);
    for (std::size_t f = 0; f < st.tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m)
            pts[3 * f + m] = {st.tris[f][3 * m], st.tris[f][3 * m + 1], st.tris[f][3 * m + 2]};
    MeshedSurface s;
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

namespace {

std::string dateTime() {
    const std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

}  // namespace

void writeMeshedObj(const std::string& path, const MeshedSurface& s, int precision) {
    std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
    for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
    std::ostringstream os;
    os << std::setprecision(precision);
    os << "# Wavefront OBJ file written " << dateTime() << "\no " << stemOf(path)
       << "\n\n# points : " << s.points.size() << "\n# faces  : " << s.faces.size()
       << "\n# zones  : " << s.zoneNames.size() << "\n";
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z)
        os << "#   " << z << "  " << s.zoneNames[z] << "  (nFaces: " << sizes[z] << ")\n";
    os << "\n# <points count=\"" << s.points.size() << "\">\n";
    for (const std::array<double, 3>& p : s.points) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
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

void writeMeshedStlAscii(const std::string& path, const MeshedSurface& s, int precision) {
    using P = std::array<double, 3>;
    std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
    for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
    std::ostringstream os;
    os << std::setprecision(precision);
    std::size_t fi = 0;
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z) {
        os << "solid " << s.zoneNames[z] << '\n';
        for (std::size_t k = 0; k < sizes[z]; ++k, ++fi) {
            const std::vector<int>& f = s.faces[fi];
            const P& a = s.points[static_cast<std::size_t>(f[0])];
            const P& b = s.points[static_cast<std::size_t>(f[1])];
            const P& c = s.points[static_cast<std::size_t>(f[2])];
            // triangle::unitNormal: 0.5*((b - a) ^ (c - a)), zero below ROOTVSMALL.
            const P u{b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
            P n{0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]),
                0.5 * (u[0] * v[1] - u[1] * v[0])};
            const double m = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            if (m < 1e-150)
                n = {0, 0, 0};
            else
                n = {n[0] / m, n[1] / m, n[2] / m};
            for (std::size_t fp = 1; fp + 1 < f.size(); ++fp) {
                os << " facet normal " << n[0] << ' ' << n[1] << ' ' << n[2] << "\n  outer loop\n";
                for (int vi : {f[0], f[fp], f[fp + 1]}) {
                    const P& p = s.points[static_cast<std::size_t>(vi)];
                    os << "   vertex " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
                }
                os << "  endloop\n endfacet\n";
            }
        }
        os << "endsolid " << s.zoneNames[z] << '\n';
    }
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

}  // namespace vela::utilities::msurf
