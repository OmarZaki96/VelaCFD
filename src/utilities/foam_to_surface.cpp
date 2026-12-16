// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToSurface [-scale f] [-tri] <output>`: OpenFOAM v1912's
// foamToSurface, matched black-box:
//  - the surface is every boundary face in face order, a zone per patch
//    that has faces (named after it, in patch order), points in order of
//    first use (PrimitivePatch local points);
//  - -scale multiplies the points when the factor is > 0 and not 1; -tri
//    splits the polygons as face::triangles does (only when that adds
//    faces), after the scaling;
//  - the time loop (timeSelector::select0) prints "Time [<index>] = <t>"
//    per selected time, the index from <t>/uniform/time (the time name
//    without that file, 0 for 0/); a static mesh is written once, at the
//    first time, to the given name, relative to the working directory;
//  - points are written at the controlDict writePrecision.
// OBJ and ASCII STL are written; other formats, moving meshes and an empty
// time selection (OpenFOAM's 'constant' fallback) are refused.
#include "vela/utilities/foam_to_surface.hpp"

#include <array>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "meshed_surface_io.hpp"
#include "primitive_patch.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamToSurface";

}  // namespace

int runFoamToSurface(const std::vector<std::string>& argv) {
    std::string caseDir = ".", scaleArg;
    bool tri = false;
    TimeOptions topt;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-scale") {
                scaleArg = value();
            } else if (s == "-tri") {
                tri = true;
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToSurface [-case <dir>] [-scale <factor>] [-tri] [-time <ranges>]\n"
                             "                      [-latestTime] [-noZero] <output.obj|output.stl>\n"
                             "Write the boundary of a mesh as a surface file, as OpenFOAM's foamToSurface does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <output> (vela foamToSurface -help)");
        const std::string exportName = args[0];
        // fileName::ext / lessExt: the extension after the last '.' of the
        // last path component.
        const std::size_t slash = exportName.rfind('/');
        const std::size_t dot = exportName.rfind('.');
        if (dot == std::string::npos || (slash != std::string::npos && dot < slash))
            io::refuse(kTool, "an output name without an extension (OpenFOAM lists the writable formats and stops)");
        const std::string ext = exportName.substr(dot + 1);
        if (ext != "obj" && ext != "stl")
            io::refuse(kTool, "output format ." + ext + " (only .obj and ASCII .stl are written)");
        double scale = 0;
        if (!scaleArg.empty()) {
            const io::TokenList t = io::tokenize(scaleArg, "-scale");
            if (t.size() != 1 || !t[0].isNumber()) throw std::runtime_error("-scale: cannot read '" + scaleArg + "'");
            scale = t[0].number();
        }

        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const io::ControlDict control = io::readControlDict(caseDir);
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        topt.withZero = true;  // timeSelector::select0
        const std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");

        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, ""));
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");

        std::ostream& out = std::cout;
        out.precision(control.writePrecision);
        out << "Create time\n\n";
        if (control.writeCompression && control.writeFormat == "binary") warnBinaryCompression(caseDir, out);
        out << tlog.str();
        out << "Create polyMesh for time = " << times[0].name << "\n\n";

        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            // getTimeIndex.H
            std::string index = "0";
            if (times[ti].name != "0") {
                const fs::path tf = root / times[ti].name / "uniform" / "time";
                if (fs::exists(tf, ec)) {
                    if (fieldClass(tf.string()) != "dictionary")
                        io::refuse(kTool, tf.string() + ": class is not dictionary");
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    const io::Dictionary d = io::readDictionary(tf.string(), po);
                    std::int64_t idx = 0;
                    if (!d.readIfPresent("index", idx))
                        io::refuse(kTool, tf.string() + " has no index entry (OpenFOAM stops)");
                    index = std::to_string(idx);
                } else {
                    if (fs::exists(tf.string() + ".gz", ec)) io::refuse(kTool, tf.string() + ".gz (compressed)");
                    index = times[ti].name;
                }
            }
            out << "\nTime [" << index << "] = " << times[ti].name << "\n";
            if (ti == 0) {
                // MeshedSurface(polyBoundaryMesh): all boundary faces, local
                // points, a zone per patch with faces.
                msurf::MeshedSurface surf;
                std::vector<int> local(mesh.points.size(), -1);
                for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                    const Patch& p = mesh.patches[q];
                    if (p.size == 0) continue;
                    const int z = static_cast<int>(surf.zoneNames.size());
                    surf.zoneNames.push_back(p.name);
                    for (label f = p.start; f < p.start + p.size; ++f) {
                        std::vector<int> lf;
                        for (label i = 0; i < mesh.faceSize(f); ++i) {
                            const std::size_t g = static_cast<std::size_t>(mesh.face(f)[i]);
                            if (local[g] < 0) {
                                local[g] = static_cast<int>(surf.points.size());
                                const Vec3& x = mesh.points[g];
                                surf.points.push_back(
                                    {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                            }
                            lf.push_back(local[g]);
                        }
                        surf.faces.push_back(std::move(lf));
                        surf.zone.push_back(z);
                    }
                }
                if (scale > 0 && scale != 1.0)
                    for (auto& x : surf.points)
                        for (double& c : x) c = scale * c;
                out << "writing \"" << exportName << "\"";
                if (tri) {
                    out << " triangulated";
                    std::size_t nTri = 0;
                    for (const auto& f : surf.faces) nTri += f.size() - 2;
                    if (nTri > surf.faces.size()) {
                        std::vector<std::vector<int>> faces;
                        std::vector<int> zone;
                        std::vector<std::array<label, 3>> tris;
                        for (std::size_t f = 0; f < surf.faces.size(); ++f) {
                            const std::vector<label> lf(surf.faces[f].begin(), surf.faces[f].end());
                            tris.clear();
                            faceTriangles(lf, surf.points, tris);
                            for (const auto& t : tris) {
                                faces.push_back({t[0], t[1], t[2]});
                                zone.push_back(surf.zone[f]);
                            }
                        }
                        surf.faces = std::move(faces);
                        surf.zone = std::move(zone);
                    }
                }
                if (scale <= 0)
                    out << " without scaling\n";
                else
                    out << " with scaling " << scale << "\n";
                if (ext == "obj")
                    msurf::writeMeshedObj(exportName, surf, control.writePrecision);
                else
                    msurf::writeMeshedStlAscii(exportName, surf, control.writePrecision);
            }
            out << "\n\n";
        }
        out << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
