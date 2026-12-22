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
        const std::string inExt = surfaceExt(in), outExt = surfaceExt(outPath);
        if (inExt != "obj" && inExt != "stl" && inExt != "stlb")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(kTool, "writing surface format ." + outExt + " is not supported yet");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        std::cout << "Reading surface from \"" << in << "\" ...\n";
        TriSurfaceData s = readTriSurface(in, kTool);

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
        writeTriSurface(r, outPath, false, 6);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceRefineRedGreen):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
