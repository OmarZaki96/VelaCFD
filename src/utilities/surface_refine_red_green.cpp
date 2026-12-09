// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceRefineRedGreen <input> <output>`: OpenFOAM v1912's
// surfaceRefineRedGreen. Every triangle is split into four through its edge
// midpoints ("red" refinement of all faces, so no "green" faces):
//  - points: the input's used points in order of first use by the faces,
//    then the edge midpoints 0.5 (a + b) in order of first use (face by
//    face, edges (f0 f1), (f1 f2), (f2 f0));
//  - each face (f0 f1 f2) with midpoints m0 m1 m2 of those edges becomes
//    (m0 f1 m1) (m1 f2 m2) (m2 f0 m0) (m0 m1 m2), keeping its region.
// Regions without a name: zone<i> from OBJ, "solid" from ASCII STL,
// patch<i> from binary STL.
// The surface is read as triSurface reads it (tri_surface_io.hpp) and
// written as triSurface writes it: OBJ and VTK with faces grouped by region
// (regions without a name are patch<i>), ASCII STL in face order with a
// solid per run of one region, binary STL with the region as attribute;
// numbers at 6 significant digits (VTK points as floats).
#include "vela/utilities/surface_refine_red_green.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfaceRefineRedGreen";

using P3 = std::array<double, 3>;

std::string extOf(const std::string& path) {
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

void writeObj(const TriSurfaceData& s, const std::string& path) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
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

void writeStlAscii(const TriSurfaceData& s, const std::string& path) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
    int cur = -1;
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        const int r = s.region[f];
        if (r != cur) {
            if (cur != -1) os << "endsolid " << zones[static_cast<std::size_t>(cur)].name << "\n";
            cur = r;
            os << "solid " << zones[static_cast<std::size_t>(cur)].name << "\n";
        }
        const auto& t = s.faces[f];
        const P3 &a = s.points[static_cast<std::size_t>(t[0])], &b = s.points[static_cast<std::size_t>(t[1])],
                 &c = s.points[static_cast<std::size_t>(t[2])];
        const P3 n = unitNormal(a, b, c);
        os << " facet normal " << n[0] << ' ' << n[1] << ' ' << n[2] << "\n  outer loop\n";
        for (const P3* p : {&a, &b, &c}) os << "   vertex " << (*p)[0] << ' ' << (*p)[1] << ' ' << (*p)[2] << "\n";
        os << "  endloop\n endfacet\n";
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
    int n = 0;
    template <class T>
    void put(T v) {
        os << v;
        if (++n == 6) {
            os << '\n';
            n = 0;
        } else {
            os << ' ';
        }
    }
    void flush() {
        if (n != 0) os << '\n';
        n = 0;
    }
};

void writeVtk(const TriSurfaceData& s, const std::string& path) {
    const std::vector<Zone> zones = zonesOf(s);
    std::ostringstream os;
    os << "# vtk DataFile Version 2.0\nsurface written " << dateTime() << "\nASCII\nDATASET POLYDATA\n\n";
    os << "POINTS " << s.points.size() << " float\n";
    ItemWriter w{os};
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

int runSurfaceRefineRedGreen(const std::vector<std::string>& argv) {
    std::vector<std::string> files;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceRefineRedGreen <input> <output>\n"
                             "Refine a triangulated surface by splitting all three edges of every triangle, as\n"
                             "OpenFOAM's surfaceRefineRedGreen does (OBJ or STL in; OBJ, STL, STLB or VTK out).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                files.push_back(s);
            }
        }
        if (files.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceRefineRedGreen -help)");
        const std::string in = files[0], outPath = files[1];
        const std::string inExt = extOf(in), outExt = extOf(outPath);
        if (inExt != "obj" && inExt != "stl" && inExt != "stlb")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(kTool, "writing surface format ." + outExt + " is not supported yet");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        std::cout << "Reading surface from \"" << in << "\" ...\n";
        std::string raw;
        {
            std::ifstream is(in, std::ios::binary);
            std::ostringstream ss;
            ss << is.rdbuf();
            raw = ss.str();
        }
        TriSurfaceData s = inExt == "obj" ? readObjSurface(raw, in, kTool) : readStlSurface(raw, in, kTool);
        // Unnamed regions: zone<i> for OBJ faces without a group, "solid"
        // for an ASCII STL solid without a name (binary STL: patch<i>).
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

        // Local points (first use) and red refinement of every face.
        TriSurfaceData r;
        r.regionNames = s.regionNames;
        std::vector<int> local(s.points.size(), -1);
        std::vector<std::array<int, 3>> lf;
        for (const auto& f : s.faces) {
            std::array<int, 3> q{};
            for (int k = 0; k < 3; ++k) {
                const std::size_t v = static_cast<std::size_t>(f[static_cast<std::size_t>(k)]);
                if (local[v] < 0) {
                    local[v] = static_cast<int>(r.points.size());
                    r.points.push_back(s.points[v]);
                }
                q[static_cast<std::size_t>(k)] = local[v];
            }
            lf.push_back(q);
        }
        const std::size_t nUsed = r.points.size();
        std::map<std::pair<int, int>, int> mid;
        auto midpoint = [&](int a, int b) {
            const std::pair<int, int> key{std::min(a, b), std::max(a, b)};
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            const P3 &pa = r.points[static_cast<std::size_t>(a)], &pb = r.points[static_cast<std::size_t>(b)];
            const int id = static_cast<int>(r.points.size());
            r.points.push_back({0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])});
            mid.emplace(key, id);
            return id;
        };
        for (std::size_t f = 0; f < lf.size(); ++f) {
            const auto& t = lf[f];
            const int m0 = midpoint(t[0], t[1]), m1 = midpoint(t[1], t[2]), m2 = midpoint(t[2], t[0]);
            const int reg = s.region[f];
            for (const std::array<int, 3>& q : {std::array<int, 3>{m0, t[1], m1}, std::array<int, 3>{m1, t[2], m2},
                                                std::array<int, 3>{m2, t[0], m0}, std::array<int, 3>{m0, m1, m2}}) {
                r.faces.push_back(q);
                r.region.push_back(reg);
            }
        }
        std::cout << "Original surface:\n    triangles     :" << s.faces.size() << "\n    vertices(used):" << nUsed
                  << "\nRefined surface:\n    triangles     :" << r.faces.size()
                  << "\n    vertices(used):" << r.points.size() << "\n\n";
        std::cout << "Writing refined surface to \"" << outPath << "\" ...\n";
        if (outExt == "obj")
            writeObj(r, outPath);
        else if (outExt == "stl")
            writeStlAscii(r, outPath);
        else if (outExt == "stlb")
            writeStlBinary(r, outPath);
        else
            writeVtk(r, outPath);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceRefineRedGreen):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
