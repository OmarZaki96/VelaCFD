// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshImport` / `vela surfaceMeshExport`: OpenFOAM v1912's
// surfMesh import and export utilities.
//  - Import reads an OBJ or STL surface (MeshedSurface rules, see
//    meshed_surface_io.hpp), scales it (-scaleIn, then -scaleOut) and writes
//    <time>/surfaces/<name>/surfMesh/{points,faces,surfZones}, <time> being
//    the latest time directory (constant when there is none), at the
//    controlDict's writePrecision and format.
//  - Export reads 0/surfaces/<name>/surfMesh (its Time reads no controlDict:
//    each file is searched from time 0 down to constant, as
//    Time::findInstance does),
//    scales it and writes OBJ or ASCII STL at 6 digits. As in v1912 the
//    zones are not read back: the surface is written as one zone (unnamed
//    in OBJ, "zone0" in STL).
// -clean and the coordinate-system options are refused.

#include "vela/utilities/surface_mesh_import.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "meshed_surface_io.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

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

struct Args {
    std::string caseDir = ".", name = "default", scaleIn, scaleOut;
    std::vector<std::string> files;
};

Args parse(const std::vector<std::string>& argv, const char* tool, const char* usage, bool* help) {
    Args a;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
            return argv[++i];
        };
        if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << usage;
            *help = true;
            return a;
        }
        if (s == "-case") {
            a.caseDir = value();
        } else if (s == "-name") {
            a.name = value();
        } else if (s == "-scaleIn") {
            a.scaleIn = value();
        } else if (s == "-scaleOut") {
            a.scaleOut = value();
        } else if (s.size() > 1 && s[0] == '-') {
            io::refuse(tool, "option " + s);
        } else {
            a.files.push_back(s);
        }
    }
    if (a.files.size() != 1)
        throw std::runtime_error(std::string("expected one surface file (vela ") + tool + " -help)");
    return a;
}

std::string absCase(const std::string& caseDir) {
    fs::path p = fs::absolute(fs::path(caseDir)).lexically_normal();
    std::string s = p.string();
    while (s.size() > 1 && s.back() == '/') s.pop_back();
    return s;
}

void scaleLog(msurf::MeshedSurface& s, const Args& a) {
    if (!a.scaleIn.empty()) {
        const double f = factor("-scaleIn", a.scaleIn);
        if (f > 0) {
            std::cout << "scale input " << f << "\n";
            scalePoints(s, f);
        }
    }
    if (!a.scaleOut.empty()) {
        const double f = factor("-scaleOut", a.scaleOut);
        if (f > 0) {
            std::cout << "scale output " << f << "\n";
            scalePoints(s, f);
        }
    }
}

}  // namespace

int runSurfaceMeshImport(const std::vector<std::string>& argv) {
    constexpr const char* kTool = "surfaceMeshImport";
    try {
        bool help = false;
        const Args a = parse(argv, kTool,
                             "Usage: vela surfaceMeshImport [-case <dir>] [-name <name>] [-scaleIn <f>] "
                             "[-scaleOut <f>] <surface>\n"
                             "Import an OBJ or STL surface into <time>/surfaces/<name>/surfMesh, as OpenFOAM's\n"
                             "surfaceMeshImport does.\n",
                             &help);
        if (help) return 0;
        const std::string in = a.files[0];
        const std::string ext = msurf::extOf(in);
        if (ext != "obj" && ext != "stl") io::refuse(kTool, "reading surface format ." + ext + " is not supported yet");
        if (a.name.empty() || a.name.find_first_of("/\\\"' \t") != std::string::npos)
            throw std::runtime_error("bad -name " + a.name);
        const io::ControlDict control = io::readControlDict(a.caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const bool binCompress = control.writeCompression && control.writeFormat == "binary";
        if (binCompress) wo.compress = false;
        const std::vector<io::TimeDir> times = io::listTimes(a.caseDir);
        const std::string tname = times.empty() ? std::string("constant") : times.back().name;

        std::cout << "Create time\n\n";
        if (binCompress) warnBinaryCompression(a.caseDir, std::cout);
        if (!io::fileExists(in)) throw std::runtime_error("Cannot read " + in);
        const std::string raw = io::readFileContents(in);
        msurf::MeshedSurface s =
            ext == "obj" ? msurf::readMeshedObj(raw, in, kTool) : msurf::readMeshedStl(raw, in, kTool);
        std::cout.precision(6);
        scaleLog(s, a);

        const std::string rel = tname + "/surfaces/" + a.name;
        const fs::path dir = fs::path(a.caseDir) / rel / "surfMesh";
        const std::string loc = rel + "/surfMesh";
        std::cout << "writing surfMesh:\n  \"" << absCase(a.caseDir) << "/" << rel << "\"\n";
        std::vector<Vec3> pts;
        for (const auto& p : s.points)
            pts.push_back({static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
        io::writePoints(pts, dir.string(), loc, wo);
        {
            std::string t;
            if (wo.binary) {
                std::vector<std::int32_t> off{0}, verts;
                for (const auto& f : s.faces) {
                    verts.insert(verts.end(), f.begin(), f.end());
                    off.push_back(static_cast<std::int32_t>(verts.size()));
                }
                t = io::fileHeader("faceCompactList", loc, "faces", wo);
                io::appendLabelList(t, off.data(), off.size(), wo);
                t += "\n";
                io::appendLabelList(t, verts.data(), verts.size(), wo);
            } else {
                t = io::fileHeader("faceList", loc, "faces", wo);
                t += "\n" + std::to_string(s.faces.size()) + "\n(\n";
                for (const auto& f : s.faces) {
                    if (f.size() > 10) {
                        // (past the short length: one point per line)
                        t += "\n" + std::to_string(f.size()) + "\n(\n";
                        for (const auto v : f) t += std::to_string(v) + "\n";
                        t += ")\n\n";
                        continue;
                    }
                    t += std::to_string(f.size()) + "(";
                    for (std::size_t k = 0; k < f.size(); ++k) {
                        if (k) t += " ";
                        t += std::to_string(f[k]);
                    }
                    t += ")\n";
                }
                t += ")\n";
            }
            t += io::fileFooter();
            io::writeFileContents((dir / "faces").string(), t, wo.compress);
        }
        {
            std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
            for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
            std::string t = io::fileHeader("surfZoneList", loc, "surfZones", wo);
            t += std::to_string(s.zoneNames.size()) + "\n(\n";
            std::size_t start = 0;
            for (std::size_t z = 0; z < s.zoneNames.size(); ++z) {
                t += "    " + s.zoneNames[z] + "\n    {\n        nFaces          " + std::to_string(sizes[z]) +
                     ";\n        startFace       " + std::to_string(start) + ";\n    }\n";
                start += sizes[z];
            }
            t += ")\n";
            t += io::fileFooter();
            io::writeFileContents((dir / "surfZones").string(), t, wo.compress);
        }
        std::cout << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

int runSurfaceMeshExport(const std::vector<std::string>& argv) {
    constexpr const char* kTool = "surfaceMeshExport";
    try {
        bool help = false;
        const Args a = parse(argv, kTool,
                             "Usage: vela surfaceMeshExport [-case <dir>] [-name <name>] [-scaleIn <f>] "
                             "[-scaleOut <f>] <output>\n"
                             "Export <time>/surfaces/<name>/surfMesh to an OBJ or STL file, as OpenFOAM's\n"
                             "surfaceMeshExport does.\n",
                             &help);
        if (help) return 0;
        const std::string out = a.files[0];
        const std::string ext = fs::path(out).extension().string();
        if (ext != ".obj" && ext != ".stl")
            io::refuse(kTool, "writing surface format " + ext + " is not supported yet (only .obj and .stl)");
        // Time(rootPath, caseName) reads no controlDict: the time is 0 (no
        // binary-compression warning, output at 6 digits).
        const std::vector<io::TimeDir> times = io::listTimes(a.caseDir);
        const double tval = 0;
        const std::string tname = "0";
        const std::string meshDir = "surfaces/" + a.name + "/surfMesh";
        // Time::findInstance: the times at or before the start time, newest
        // first, then constant.
        auto findInstance = [&](const char* file) {
            std::vector<std::string> cands;
            for (auto it = times.rbegin(); it != times.rend(); ++it)
                if (it->value <= tval || it->name == tname) cands.push_back(it->name);
            cands.push_back("constant");
            for (const std::string& c : cands) {
                const fs::path p = fs::path(a.caseDir) / c / meshDir / file;
                if (io::fileExists(p.string()) || io::fileExists(p.string() + ".gz")) return p.string();
            }
            throw std::runtime_error(std::string("Cannot find file \"") + file + "\" in directory \"" + meshDir +
                                     "\" in times \"" + tname + "\" down to constant");
        };
        // (OpenFOAM reports a missing faces file first.)
        const std::string facesPath = findInstance("faces");
        const std::string ptsPath = findInstance("points");
        std::cout << "read surfMesh:\n  \"" << absCase(a.caseDir) << "/" << tname << "/surfaces/" << a.name << "\"\n";
        msurf::MeshedSurface s;
        for (const Vec3& p : io::readPoints(ptsPath)) s.points.push_back({p.x, p.y, p.z});
        std::vector<label> off, verts;
        io::readFaces(facesPath, off, verts);
        for (std::size_t f = 0; f + 1 < off.size(); ++f) {
            std::vector<int> fv(verts.begin() + off[f], verts.begin() + off[f + 1]);
            for (int v : fv)
                if (v < 0 || static_cast<std::size_t>(v) >= s.points.size())
                    throw std::runtime_error(facesPath + ": point label " + std::to_string(v) + " out of range");
            s.faces.push_back(std::move(fv));
            s.zone.push_back(0);
        }
        s.zoneNames = {ext == ".obj" ? "" : "zone0"};
        std::cout.precision(6);
        scaleLog(s, a);
        std::size_t nTri = 0, nQuad = 0;
        for (const auto& f : s.faces) {
            if (f.size() == 3) ++nTri;
            if (f.size() == 4) ++nQuad;
        }
        std::cout << "points      : " << s.points.size() << "\n";
        std::cout << "faces       : " << s.faces.size() << "  (tri:" << nTri << " quad:" << nQuad
                  << " poly:" << s.faces.size() - nTri - nQuad << ")\n";
        {
            // boundBox: GREAT-inverted when empty.
            std::array<double, 3> lo{1e15, 1e15, 1e15}, hi{-1e15, -1e15, -1e15};
            if (s.points.empty()) io::refuse(kTool, "a surface without points");
            for (const auto& p : s.points)
                for (int k = 0; k < 3; ++k) {
                    lo[static_cast<std::size_t>(k)] =
                        std::min(lo[static_cast<std::size_t>(k)], p[static_cast<std::size_t>(k)]);
                    hi[static_cast<std::size_t>(k)] =
                        std::max(hi[static_cast<std::size_t>(k)], p[static_cast<std::size_t>(k)]);
                }
            std::cout << "boundingBox : (" << lo[0] << " " << lo[1] << " " << lo[2] << ") (" << hi[0] << " " << hi[1]
                      << " " << hi[2] << ")\n\n";
        }
        std::cout << "writing \"" << out << "\"\n";
        if (ext == ".obj")
            msurf::writeMeshedObj(out, s);
        else
            msurf::writeMeshedStlAscii(out, s);
        std::cout << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
