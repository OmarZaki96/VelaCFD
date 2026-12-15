// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToGMV`: OpenFOAM v1912's foamToGMV, matched black-box:
//  - constant/conversionProperties: startTime, vector (the
//    volVectorField written as "velocity"), format (ascii or ieeei4r8: only
//    the header word; the file is text either way), cells (hex);
//  - the time list (constant first, value 0) is printed; every time after
//    startTime goes to <case>/plotGMV.<3-digit index in that list>;
//  - nodes (x, y then z rows), cells as OpenFOAM's cell shapes (hex, prism,
//    tet; other cells are left out but counted), the volScalarFields
//    (sorted) between "variable" and "endvars", then the velocity, all at
//    the controlDict writePrecision, each value followed by a space.
#include "vela/utilities/foam_to_gmv.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/cell_shapes.hpp"
#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
namespace shapes = functionObjects::shapes;
constexpr const char* kTool = "foamToGMV";

std::string num(double v, int precision) {
    char b[64];
    std::snprintf(b, sizeof b, "%.*g", precision, v);
    return b;
}

bool isConstraint(const std::string& t) { return t == "symmetryPlane" || t == "symmetry" || t == "wedge"; }

}  // namespace

int runFoamToGMV(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToGMV [-case <dir>]\n"
                             "Write GMV input files plotGMV.<index> for the times after the startTime of\n"
                             "constant/conversionProperties, as OpenFOAM's foamToGMV does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela foamToGMV -help)");
            }
        }
        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const int prec = control.writePrecision;
        const bool libs = controlDictLibs(root, caseDir);
        std::error_code ec;
        const std::vector<io::TimeDir> times = io::listTimes(caseDir);
        for (const io::TimeDir& t : times) {
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
            if (fs::exists(root / t.name / regionPath / "lagrangian", ec))
                io::refuse(kTool, "lagrangian data in " + t.name);
        }
        std::string startName = "constant";
        if (!times.empty()) startName = io::startTimeDir(caseDir, control).name;

        // conversionProperties.
        const fs::path cpPath = root / "constant" / regionPath / "conversionProperties";
        if (!fs::exists(cpPath, ec)) throw std::runtime_error("cannot find " + cpPath.string());
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary cp = io::readDictionary(cpPath.string(), po);
        const double startTime = cp.get<double>("startTime");
        const std::string vComp = cp.get<std::string>("vector");
        const std::string format = cp.get<std::string>("format");
        if (format != "ascii" && format != "ieeei4r8")
            throw std::runtime_error("format type: " + format + " unknown. Valid options are: ascii ieeei4r8");
        const std::string cellsWord = cp.get<std::string>("cells");
        if (cellsWord != "hex") throw std::runtime_error("cells type: " + cellsWord + " unknown.");
        if (times.size() + 1 >= 1000) io::refuse(kTool, "1000 or more times (file numbers have 3 digits)");

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        const auto timeDir = [&](const io::TimeDir& t) { return root / t.name / regionPath; };

        // Read and check every field before writing anything.
        struct Data {
            std::vector<std::pair<std::string, std::vector<double>>> scalars;
            bool haveVelocity = false;
            std::vector<double> velocity;
        };
        std::vector<Data> data(times.size());
        const auto readCells = [&](const fs::path& path, int nc) {
            io::FieldData f;
            try {
                f = io::readField(path.string(), &extras.patches, &sizes, -1, po);
            } catch (const io::UnsupportedError&) {
                throw;
            } catch (const std::exception& e) {
                io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
            }
            if (f.nComponents != nc) throw std::runtime_error(path.string() + ": unexpected field class");
            std::vector<double> cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
            for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                const Patch& mp = mesh.patches[q];
                const std::string& t = f.patches[q].type;
                const std::string where = path.string() + ": patch " + mp.name;
                if (f.patches[q].dict.findEntry("patchType", false, false))
                    io::refuse(kTool, where + ": patchType entry");
                if (mp.type == "empty") continue;
                if (isConstraint(mp.type) || isConstraint(t)) {
                    if (t != mp.type) io::refuse(kTool, where + ": field type " + t + " on a " + mp.type + " patch");
                    continue;
                }
                (void)patchValueOnRead(f, q, mp, mesh.owner, cells, libs, wo, where, kTool, true);
            }
            return cells;
        };
        for (std::size_t n = 0; n < times.size(); ++n) {
            if (!(times[n].value > startTime)) continue;
            std::vector<std::string> scalarNames;
            for (const std::string& name : foamReadDirFiles(timeDir(times[n]).string())) {
                const std::string cls = fieldClass((timeDir(times[n]) / name).string());
                if (cls == "volScalarField") scalarNames.push_back(name);
                if (cls == "volVectorField" && name == vComp) {
                    data[n].haveVelocity = true;
                    data[n].velocity = readCells(timeDir(times[n]) / name, 3);
                }
            }
            std::sort(scalarNames.begin(), scalarNames.end());
            for (const std::string& name : scalarNames)
                data[n].scalars.emplace_back(name, readCells(timeDir(times[n]) / name, 1));
        }

        // Cell shapes.
        const std::vector<std::vector<label>> cellFaces = shapes::cellFaces(mesh);
        std::ostringstream cellText;
        std::vector<label> pts;
        for (label c = 0; c < mesh.nCells; ++c) {
            const shapes::Kind k = shapes::shape(mesh, c, cellFaces[static_cast<std::size_t>(c)], pts);
            if (k == shapes::Kind::poly || std::find(pts.begin(), pts.end(), label(-1)) != pts.end() ||
                k == shapes::Kind::pyramid)
                continue;
            if (k == shapes::Kind::prism) {  // OpenFOAM's prism point order
                std::swap(pts[1], pts[2]);
                std::swap(pts[4], pts[5]);
            }
            cellText << (k == shapes::Kind::hex     ? "hex     8 "
                         : k == shapes::Kind::prism ? "prism   6 "
                                                    : "tet     4 ");
            for (label p : pts) cellText << p + 1 << ' ';
            cellText << '\n';
        }

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
            << "\n\n";
        // instantList: constant (value 0) and the time directories.
        const std::size_t len = times.size() + 1;
        if (len <= 1) {
            out << len << "(0\tconstant)\n";
        } else {
            out << "\n" << len << "\n(\n0\tconstant\n";
            for (const io::TimeDir& t : times) out << num(t.value, 6) << '\t' << t.name << '\n';
            out << ")\n\n";
        }
        for (std::size_t n = 0; n < times.size(); ++n) {
            if (!(times[n].value > startTime)) continue;
            out << "Time = " << num(times[n].value, 6) << "\n";
            char fname[32];
            std::snprintf(fname, sizeof fname, "plotGMV.%03zu", n + 1);
            std::ostringstream os;
            os << "gmvinput " << format << "\nnodes   " << mesh.points.size() << "\n";
            for (int d = 0; d < 3; ++d) {
                for (const Vec3& x : mesh.points)
                    os << num(static_cast<double>(d == 0 ? x.x : d == 1 ? x.y : x.z), prec) << ' ';
                os << '\n';
            }
            os << "cells   " << mesh.nCells << "\n" << cellText.str();
            os << "variable\n";
            for (const auto& [name, vals] : data[n].scalars) {
                os << name << " 0\n";
                for (double v : vals) os << num(v, prec) << ' ';
                os << '\n';
            }
            os << "endvars\n";
            if (data[n].haveVelocity) {
                os << "velocity 0\n";
                for (int d = 0; d < 3; ++d)
                    for (label c = 0; c < mesh.nCells; ++c)
                        os << num(data[n].velocity[static_cast<std::size_t>(c) * 3 + d], prec) << ' ';
                os << '\n';
            }
            os << "probtime  " << times[n].name << "\nendgmv\n";
            std::ofstream f(root / fname, std::ios::binary);
            if (!f) throw std::runtime_error("cannot write " + (root / fname).string());
            f << os.str();
        }
        out << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
