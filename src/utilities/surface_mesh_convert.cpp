// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshConvert [-scaleIn f] [-scaleOut f] [-tri] <input> <output>`:
// OpenFOAM v1912's surfaceMeshConvert on its MeshedSurface (polygon)
// reading and writing, matched black-box:
//  - -scaleIn, then -scaleOut, multiply the points (only factors > 0 and
//    != 1 change them);
//  - -tri splits every polygon as face::triangles does (at its most concave
//    corner, recursively), the triangles keeping the polygon's zone;
//  - OBJ or STL in, OBJ or ASCII STL out.
// -clean and the coordinate-system options (-from, -to, -dict) are refused.
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "meshed_surface_io.hpp"
#include "primitive_patch.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/surface_convert.hpp"

namespace vela::utilities {

namespace {
constexpr const char* kTool = "surfaceMeshConvert";

double factor(const std::string& opt, const std::string& text) {
    const io::TokenList t = io::tokenize(text, opt);
    if (t.size() != 1 || !t[0].isNumber()) throw std::runtime_error(opt + ": cannot read '" + text + "'");
    return t[0].number();
}

void scalePoints(msurf::MeshedSurface& s, double f) {
    if (!(f > 0 && f != 1.0)) return;
    for (auto& p : s.points)
        for (double& x : p) x = f * x;
}
}  // namespace

int runSurfaceMeshConvert(const std::vector<std::string>& argv) {
    try {
        std::vector<std::string> files;
        std::string scaleIn, scaleOut;
        bool tri = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            const bool more = i + 1 < argv.size();
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceMeshConvert [-scaleIn <factor>] [-scaleOut <factor>] [-tri] "
                             "<input> <output>\n"
                             "Convert between surface formats (MeshedSurface), as OpenFOAM's surfaceMeshConvert "
                             "does.\n";
                return 0;
            }
            if (a == "-scaleIn" && more) {
                scaleIn = argv[++i];
            } else if (a == "-scaleOut" && more) {
                scaleOut = argv[++i];
            } else if (a == "-tri") {
                tri = true;
            } else if (a == "-case" && more) {
                ++i;  // the case only provides controlDict in OpenFOAM
            } else if (a.size() > 1 && a[0] == '-') {
                io::refuse(kTool, a + " is not supported yet");
            } else {
                files.push_back(a);
            }
        }
        if (files.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceMeshConvert -help)");
        const std::string in = files[0], out = files[1];
        if (in == out) throw std::runtime_error("Output file \"" + out + "\" would overwrite input file.");
        const std::string inExt = msurf::extOf(in);
        const std::string outExt = std::filesystem::path(out).extension().string();
        if (inExt != "obj" && inExt != "stl")
            io::refuse(kTool, "reading surface format ." + inExt + " is not supported yet");
        if (outExt != ".obj" && outExt != ".stl")
            io::refuse(kTool, "writing surface format " + outExt + " is not supported yet (only .obj and .stl)");
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        const std::string raw = io::readFileContents(in);
        msurf::MeshedSurface s =
            inExt == "obj" ? msurf::readMeshedObj(raw, in, kTool) : msurf::readMeshedStl(raw, in, kTool);
        std::cout.precision(6);
        if (!scaleIn.empty()) {
            const double f = factor("-scaleIn", scaleIn);
            if (f > 0) {
                std::cout << "scale input " << f << "\n";
                scalePoints(s, f);
            }
        }
        if (!scaleOut.empty()) {
            const double f = factor("-scaleOut", scaleOut);
            if (f > 0) {
                std::cout << "scale output " << f << "\n";
                scalePoints(s, f);
            }
        }
        if (tri) {
            std::cout << "triangulate\n";
            std::size_t nTri = 0;
            for (const auto& f : s.faces) nTri += f.size() - 2;
            if (nTri > s.faces.size()) {
                std::vector<std::vector<int>> faces;
                std::vector<int> zone;
                std::vector<std::array<label, 3>> tris;
                for (std::size_t f = 0; f < s.faces.size(); ++f) {
                    const std::vector<label> lf(s.faces[f].begin(), s.faces[f].end());
                    tris.clear();
                    faceTriangles(lf, s.points, tris);
                    for (const auto& t : tris) {
                        faces.push_back({t[0], t[1], t[2]});
                        zone.push_back(s.zone[f]);
                    }
                }
                s.faces = std::move(faces);
                s.zone = std::move(zone);
            }
        }
        std::cout << "writing \"" << out << "\"";
        if (outExt == ".obj")
            msurf::writeMeshedObj(out, s);
        else
            msurf::writeMeshedStlAscii(out, s);
        std::cout << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceMeshConvert):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
