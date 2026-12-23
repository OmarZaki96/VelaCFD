// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reading triangulated surfaces (OBJ, STL) as OpenFOAM v1912's triSurface
// does; see tri_surface_io.hpp.
#include "tri_surface_io.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }

std::vector<std::string> splitWs(const std::string& line) {
    std::vector<std::string> t;
    std::istringstream is(line);
    std::string w;
    while (is >> w) t.push_back(w);
    return t;
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// Merges STL vertex occurrences (3 per triangle) into points.
TriSurfaceData mergeStl(const std::vector<std::array<D3, 3>>& tris, std::vector<int> region,
                        std::vector<std::string> names) {
    const std::size_t n = tris.size() * 3;
    std::vector<D3> all(n);
    for (std::size_t f = 0; f < tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m) all[3 * f + m] = tris[f][m];
    std::vector<double> key(n);
    for (std::size_t i = 0; i < n; ++i) key[i] = all[i].x * all[i].x + all[i].y * all[i].y + all[i].z * all[i].z;
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return key[a] < key[b] || (key[a] == key[b] && a < b); });
    constexpr double tol = 1e-13;
    const double tsq = tol * tol;
    std::vector<std::size_t> rep(n);
    for (std::size_t s = 0; s < n; ++s) {
        const std::size_t i = order[s];
        std::size_t eq = n;
        for (std::size_t j = s; j-- > 0;) {
            const std::size_t pj = order[j];
            if (!(std::abs(key[pj] - key[i]) <= tsq)) break;
            const D3 d = all[i] - all[pj];
            if (d.x * d.x + d.y * d.y + d.z * d.z <= tsq) {
                eq = pj;
                break;
            }
        }
        rep[i] = eq == n ? i : rep[eq];
    }
    TriSurfaceData out;
    std::vector<int> lab(n, -1);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t r = rep[i];
        if (lab[r] < 0) {
            lab[r] = static_cast<int>(out.points.size());
            out.points.push_back({all[i].x, all[i].y, all[i].z});
        }
        out.points[static_cast<std::size_t>(lab[r])] = {all[i].x, all[i].y, all[i].z};
    }
    for (std::size_t f = 0; f < tris.size(); ++f)
        out.faces.push_back({lab[rep[3 * f]], lab[rep[3 * f + 1]], lab[rep[3 * f + 2]]});
    out.region = std::move(region);
    out.regionNames = std::move(names);
    return out;
}

}  // namespace

TriSurfaceData readObjSurface(const std::string& text, const std::string& file, const char* kTool, bool longDouble,
                              bool sortByRegion) {
    TriSurfaceData s;
    std::map<std::string, int> names;
    int cur = -1;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        const std::vector<std::string> t = splitWs(line);
        if (t.empty() || t[0][0] == '#') continue;
        if (t[0] == "v") {
            if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            double c[3];
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                c[k] = longDouble ? static_cast<double>(std::strtold(b, &end)) : std::strtod(b, &end);
                if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
            }
            s.points.push_back({c[0], c[1], c[2]});
        } else if (t[0] == "g") {
            const std::string nm = t.size() > 1 ? t[1] : "";
            auto it = names.find(nm);
            if (it == names.end()) {
                it = names.emplace(nm, static_cast<int>(s.regionNames.size())).first;
                s.regionNames.push_back(nm);
            }
            cur = it->second;
        } else if (t[0] == "f") {
            std::vector<int> vs;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0' || v == 0)
                    io::refuse(kTool, file + ": cannot read face vertex " + t[k]);
                const long n = static_cast<long>(s.points.size());
                const long i = v > 0 ? v - 1 : n + v;
                if (i < 0 || i >= n) io::refuse(kTool, file + ": face vertex " + t[k] + " out of range");
                vs.push_back(static_cast<int>(i));
            }
            if (vs.size() < 3) continue;
            if (cur < 0) {
                // Faces before any group go to "zone0" (a later "g zone0"
                // continues it).
                names.emplace("zone0", 0);
                s.regionNames.push_back("zone0");
                cur = 0;
            }
            // Polygons: a fan about the first vertex (OBJsurfaceFormat).
            for (std::size_t k = 1; k + 1 < vs.size(); ++k) {
                s.faces.push_back({vs[0], vs[k], vs[k + 1]});
                s.region.push_back(cur);
            }
        }
        // (Other records - vn, vt, l, s, usemtl, ... - are skipped, as by
        // every OpenFOAM OBJ reader.)
    }
    if (!sortByRegion) return s;
    // Faces stably sorted by region.
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return s.region[a] < s.region[b]; });
    std::vector<std::array<int, 3>> f;
    std::vector<int> r;
    for (std::size_t i : order) {
        f.push_back(s.faces[i]);
        r.push_back(s.region[i]);
    }
    s.faces = std::move(f);
    s.region = std::move(r);
    return s;
}

StlTriangles readStlTriangles(const std::string& raw, const std::string& file, const char* kTool, bool attributeZones) {
    StlTriangles out;
    std::vector<int>& region = out.region;
    std::vector<std::string>& names = out.names;
    const bool ascii = raw.size() >= 5 && lower(raw.substr(0, 5)) == "solid" &&
                       raw.substr(0, std::min<std::size_t>(raw.size(), 1000)).find("facet") != std::string::npos;
    out.ascii = ascii;
    if (ascii) {
        std::map<std::string, int> idx;
        int cur = -1;
        std::vector<std::array<float, 3>> vs;
        std::istringstream is(raw);
        std::string line;
        while (std::getline(is, line)) {
            const std::vector<std::string> t = splitWs(line);
            if (t.empty()) continue;
            const std::string k = lower(t[0]);
            if (k == "solid") {
                const std::string nm = t.size() > 1 ? t[1] : "";
                auto it = idx.find(nm);
                if (it == idx.end()) {
                    it = idx.emplace(nm, static_cast<int>(names.size())).first;
                    names.push_back(nm);
                }
                cur = it->second;
            } else if (k == "vertex") {
                if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
                std::array<float, 3> c{};
                for (std::size_t m = 0; m < 3; ++m) {
                    const char* b = t[m + 1].c_str();
                    char* end = nullptr;
                    const double v = std::strtod(b, &end);
                    if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
                    c[m] = static_cast<float>(v);
                }
                vs.push_back(c);
            } else if (k == "endloop") {
                if (vs.size() != 3)
                    io::refuse(kTool, file + ": a facet with " + std::to_string(vs.size()) + " vertices");
                if (cur < 0) io::refuse(kTool, file + ": facet outside a solid");
                out.tris.push_back(
                    {vs[0][0], vs[0][1], vs[0][2], vs[1][0], vs[1][1], vs[1][2], vs[2][0], vs[2][1], vs[2][2]});
                region.push_back(cur);
                vs.clear();
            }
        }
    } else {
        if (raw.size() < 84) io::refuse(kTool, file + ": not an STL file");
        std::uint32_t n = 0;
        std::memcpy(&n, raw.data() + 80, 4);
        if (raw.size() < 84 + 50 * static_cast<std::size_t>(n)) io::refuse(kTool, file + ": truncated binary STL");
        std::map<std::uint16_t, int> zoneOf;
        if (!attributeZones) names.push_back("");
        for (std::uint32_t i = 0; i < n; ++i) {
            const char* p = raw.data() + 84 + 50 * static_cast<std::size_t>(i);
            float v[12];
            std::memcpy(v, p, 48);
            std::uint16_t attr = 0;
            std::memcpy(&attr, p + 48, 2);
            out.tris.push_back({v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11]});
            if (attributeZones) {
                auto it = zoneOf.find(attr);
                if (it == zoneOf.end()) {
                    it = zoneOf.emplace(attr, static_cast<int>(names.size())).first;
                    names.push_back("");
                }
                region.push_back(it->second);
            } else {
                if (attr != 0) io::refuse(kTool, file + ": binary STL with facet attributes");
                region.push_back(0);
            }
        }
    }
    return out;
}

TriSurfaceData readStlSurface(const std::string& raw, const std::string& file, const char* kTool, bool foamNumbering) {
    // As triSurface reads it, each binary attribute value is a region.
    StlTriangles st = readStlTriangles(raw, file, kTool, foamNumbering);
    if (foamNumbering) {
        // Foam::mergePoints about the origin: squared distances (squares in
        // single precision, summed in double), stable sort, points numbered
        // in that order; tolerance 1e-13 ASCII / 1e-14 binary.
        const std::size_t n = st.tris.size() * 3;
        std::vector<std::array<float, 3>> pts(n);
        for (std::size_t f = 0; f < st.tris.size(); ++f)
            for (std::size_t m = 0; m < 3; ++m)
                pts[3 * f + m] = {st.tris[f][3 * m], st.tris[f][3 * m + 1], st.tris[f][3 * m + 2]};
        TriSurfaceData out;
        std::vector<int> pointMap(n, -1);
        if (n > 0) {
            std::vector<double> mag2(n);
            for (std::size_t i = 0; i < n; ++i) {
                const float a = pts[i][0] * pts[i][0], b = pts[i][1] * pts[i][1], c = pts[i][2] * pts[i][2];
                mag2[i] = static_cast<double>(a) + static_cast<double>(b) + static_cast<double>(c);
            }
            std::vector<std::size_t> order(n);
            for (std::size_t i = 0; i < n; ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
            const double tol = st.ascii ? 1e-13 : 1e-14;
            const double tolSqr = tol * tol;
            int next = 0;
            pointMap[order[0]] = next++;
            for (std::size_t si = 1; si < n; ++si) {
                const std::size_t pi = order[si];
                const auto& p = pts[pi];
                const double sortedTol = 2 * tol *
                                         (std::abs(static_cast<double>(p[0])) + std::abs(static_cast<double>(p[1])) +
                                          std::abs(static_cast<double>(p[2])));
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
            out.points.resize(static_cast<std::size_t>(next));
            for (std::size_t i = 0; i < n; ++i)
                out.points[static_cast<std::size_t>(pointMap[i])] = {pts[i][0], pts[i][1], pts[i][2]};
        }
        for (std::size_t f = 0; f < st.tris.size(); ++f)
            out.faces.push_back({pointMap[3 * f], pointMap[3 * f + 1], pointMap[3 * f + 2]});
        out.region = std::move(st.region);
        out.regionNames = std::move(st.names);
        return out;
    }
    std::vector<std::array<D3, 3>> tris;
    for (const auto& t : st.tris) tris.push_back({D3{t[0], t[1], t[2]}, D3{t[3], t[4], t[5]}, D3{t[6], t[7], t[8]}});
    return mergeStl(tris, std::move(st.region), std::move(st.names));
}

namespace {

using P3 = std::array<double, 3>;
namespace fs = std::filesystem;

std::string extOfPath(const std::string& path) {
    const std::string name = fs::path(path).filename().string();
    const auto dot = name.rfind('.');
    return dot == std::string::npos ? "" : name.substr(dot + 1);
}

std::string dateTime() {
    const std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

P3 unitNormal(const P3& a, const P3& b, const P3& c) {
    const P3 u{b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    const P3 n{0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]), 0.5 * (u[0] * v[1] - u[1] * v[0])};
    const double s = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (s < 1e-150) return {0, 0, 0};  // ROOTVSMALL
    return {n[0] / s, n[1] / s, n[2] / s};
}

struct Zone {
    std::string name;
    std::vector<std::size_t> faces;  // in region-sorted order
};

// triSurface::calcPatches: regions 0..max(nNames-1, highest used), faces
// stably sorted by region, unnamed regions patch<i>.
std::vector<Zone> zonesOf(const TriSurfaceData& s) {
    int maxRegion = static_cast<int>(s.regionNames.size()) - 1;
    for (int r : s.region) maxRegion = std::max(maxRegion, r);
    std::vector<Zone> z(static_cast<std::size_t>(maxRegion + 1));
    for (std::size_t i = 0; i < z.size(); ++i)
        z[i].name =
            i < s.regionNames.size() && !s.regionNames[i].empty() ? s.regionNames[i] : "patch" + std::to_string(i);
    for (std::size_t f = 0; f < s.faces.size(); ++f) z[static_cast<std::size_t>(s.region[f])].faces.push_back(f);
    return z;
}

void writeFile(const std::string& path, const std::string& text) {
    std::ofstream os(path, std::ios::binary);
    if (!os) throw std::runtime_error("Cannot open file for writing " + path);
    os << text;
}

void writeObj(const TriSurfaceData& s, const std::string& path, int prec) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
    os.precision(prec);
    os << "# Wavefront OBJ file written " << dateTime() << "\n";
    os << "o " << fs::path(path).stem().string() << "\n\n";
    os << "# points : " << s.points.size() << "\n# faces  : " << s.faces.size() << "\n# zones  : " << zones.size()
       << "\n";
    for (std::size_t z = 0; z < zones.size(); ++z)
        os << "#   " << z << "  " << zones[z].name << "  (nFaces: " << zones[z].faces.size() << ")\n";
    os << "\n# <points count=\"" << s.points.size() << "\">\n";
    for (const P3& p : s.points) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << "\n";
    os << "# </points>\n\n# <faces count=\"" << s.faces.size() << "\">\n";
    for (const Zone& z : zones) {
        os << "g " << z.name << "\n";
        for (std::size_t f : z.faces) {
            const auto& t = s.faces[f];
            os << "f " << t[0] + 1 << ' ' << t[1] + 1 << ' ' << t[2] + 1 << "\n";
        }
    }
    os << "# </faces>\n";
    writeFile(path, os.str());
}

void writeStlAscii(const TriSurfaceData& s, const std::string& path, bool sorted, int prec) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
    os.precision(prec);
    auto facet = [&](std::size_t f) {
        const auto& t = s.faces[f];
        const P3 &a = s.points[static_cast<std::size_t>(t[0])], &b = s.points[static_cast<std::size_t>(t[1])],
                 &c = s.points[static_cast<std::size_t>(t[2])];
        const P3 n = unitNormal(a, b, c);
        os << " facet normal " << n[0] << ' ' << n[1] << ' ' << n[2] << "\n  outer loop\n";
        for (const P3* p : {&a, &b, &c}) os << "   vertex " << (*p)[0] << ' ' << (*p)[1] << ' ' << (*p)[2] << "\n";
        os << "  endloop\n endfacet\n";
    };
    if (sorted) {
        // One solid per region, empty regions included.
        for (const Zone& z : zones) {
            os << "solid " << z.name << "\n";
            for (std::size_t f : z.faces) facet(f);
            os << "endsolid " << z.name << "\n";
        }
        writeFile(path, os.str());
        return;
    }
    int cur = -1;
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        const int r = s.region[f];
        if (r != cur) {
            if (cur != -1) os << "endsolid " << zones[static_cast<std::size_t>(cur)].name << "\n";
            cur = r;
            os << "solid " << zones[static_cast<std::size_t>(cur)].name << "\n";
        }
        facet(f);
    }
    if (cur != -1) os << "endsolid " << zones[static_cast<std::size_t>(cur)].name << "\n";
    writeFile(path, os.str());
}

void writeStlBinary(const TriSurfaceData& s, const std::string& path) {
    std::string out(80, '\0');
    const std::uint32_t n = static_cast<std::uint32_t>(s.faces.size());
    std::snprintf(out.data(), 80, "STL binary file %u facets", n);
    out.append(reinterpret_cast<const char*>(&n), 4);
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        const auto& t = s.faces[f];
        const P3 &a = s.points[static_cast<std::size_t>(t[0])], &b = s.points[static_cast<std::size_t>(t[1])],
                 &c = s.points[static_cast<std::size_t>(t[2])];
        const P3 nn = unitNormal(a, b, c);
        float v[12];
        for (int k = 0; k < 3; ++k) {
            v[k] = static_cast<float>(nn[static_cast<std::size_t>(k)]);
            v[3 + k] = static_cast<float>(a[static_cast<std::size_t>(k)]);
            v[6 + k] = static_cast<float>(b[static_cast<std::size_t>(k)]);
            v[9 + k] = static_cast<float>(c[static_cast<std::size_t>(k)]);
        }
        out.append(reinterpret_cast<const char*>(v), 48);
        const std::uint16_t attr = static_cast<std::uint16_t>(s.region[f]);
        out.append(reinterpret_cast<const char*>(&attr), 2);
    }
    writeFile(path, out);
}

// Legacy ASCII VTK as OpenFOAM's VTKsurfaceFormat writes it: six items per
// line.
struct ItemWriter {
    std::ostringstream& os;
    int perLine = 6;
    int n = 0;
    template <class T>
    void put(T v) {
        if (n) os << ' ';
        os << v;
        if (++n == perLine) {
            os << '\n';
            n = 0;
        }
    }
    void flush() {
        if (n != 0) os << '\n';
        n = 0;
    }
};

void writeVtk(const TriSurfaceData& s, const std::string& path, int prec, int perLine) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
    os.precision(prec);
    os << "# vtk DataFile Version 2.0\nsurface written " << dateTime() << "\nASCII\nDATASET POLYDATA\n\n";
    os << "POINTS " << s.points.size() << " float\n";
    ItemWriter w{os, perLine};
    for (const P3& p : s.points)
        for (double c : p) w.put(static_cast<float>(c));
    w.flush();
    os << "\nPOLYGONS " << s.faces.size() << ' ' << 4 * s.faces.size() << "\n";
    for (const Zone& z : zones)
        for (std::size_t f : z.faces) {
            w.put(3);
            for (int v : s.faces[f]) w.put(v);
        }
    w.flush();
    if (zones.size() > 1) {
        os << "\nCELL_DATA " << s.faces.size() << "\nFIELD FieldData 1\nregion 1 " << s.faces.size() << " int\n";
        for (std::size_t z = 0; z < zones.size(); ++z)
            for (std::size_t k = 0; k < zones[z].faces.size(); ++k) w.put(static_cast<int>(z));
        w.flush();
    }
    writeFile(path, os.str());
}

}  // namespace

TriSurfaceData readTriSurface(const std::string& in, const char* tool) {
    // "x.obj.gz" is read as x.obj, decompressed.
    std::string inExt = extOfPath(in);
    if (inExt == "gz") inExt = extOfPath(in.substr(0, in.size() - 3));
    if (inExt != "obj" && inExt != "stl" && inExt != "stlb")
        io::refuse(tool, "reading surface format ." + inExt + " is not supported yet");
    if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
    const std::string raw = io::readFileContents(in);
    TriSurfaceData s = inExt == "obj" ? readObjSurface(raw, in, tool) : readStlSurface(raw, in, tool, true);
    // Unnamed regions: zone<i> for OBJ faces without a group, "solid" for
    // an ASCII STL solid without a name (binary STL: patch<i>).
    std::string head = raw.substr(0, std::min<std::size_t>(raw.size(), 1000));
    for (char& ch : head) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    const bool asciiStl = inExt != "obj" && head.rfind("solid", 0) == 0 && head.find("facet") != std::string::npos;
    for (std::size_t i = 0; i < s.regionNames.size(); ++i)
        if (s.regionNames[i].empty()) {
            if (inExt == "obj")
                s.regionNames[i] = "zone" + std::to_string(i);
            else if (asciiStl)
                s.regionNames[i] = "solid";
        }
    return s;
}

std::string surfaceExt(const std::string& path) { return extOfPath(path); }

void writeTriSurface(const TriSurfaceData& s, const std::string& path, bool sortStl, int precision, int vtkPerLine) {
    const std::string ext = extOfPath(path);
    if (ext == "obj")
        writeObj(s, path, precision);
    else if (ext == "stl")
        writeStlAscii(s, path, sortStl, precision);
    else if (ext == "stlb")
        writeStlBinary(s, path);
    else if (ext == "vtk")
        writeVtk(s, path, precision, vtkPerLine);
    else
        throw std::runtime_error("cannot write surface format ." + ext);
}

// triSurface::writeStats.
void writeTriSurfaceStats(const TriSurfaceData& s, std::ostream& os) {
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

// The patch names of a surface as triSurface sets them (patch<i> when
// unnamed), one per region up to the highest used.
std::vector<std::string> patchNames(const TriSurfaceData& s) {
    std::size_t n = s.regionNames.size();
    for (int r : s.region) n = std::max(n, static_cast<std::size_t>(r) + 1);
    std::vector<std::string> names(n);
    for (std::size_t i = 0; i < n; ++i)
        names[i] =
            i < s.regionNames.size() && !s.regionNames[i].empty() ? s.regionNames[i] : "patch" + std::to_string(i);
    return names;
}

}  // namespace vela::utilities
