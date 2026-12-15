// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela deformedGeom <factor>`: OpenFOAM v1912's deformedGeom, matched
// black-box:
//  - the mesh is read once, at the controlDict start time (points from the
//    latest polyMesh/points at or before it, else constant/).
//  - for every time directory (0 included, in time order) holding a
//    volVectorField U: points = start points + factor * (U interpolated to
//    the points), written to <time>/polyMesh/points at writePrecision. The
//    interpolation weights stay those of the start mesh (OpenFOAM moves the
//    points with polyMesh::movePoints, which leaves volPointInterpolation
//    as it is).
//  - U's patch values are the ones OpenFOAM holds after reading it
//    (finiteVolume patch types only).
#include "vela/utilities/deformed_geom.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/point_interpolation.hpp"
#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;

constexpr const char* kTool = "deformedGeom";

bool hasFile(const fs::path& p) {
    std::error_code ec;
    return fs::exists(p, ec) || fs::exists(p.string() + ".gz", ec);
}

}  // namespace

int runDeformedGeom(const std::vector<std::string>& argv) {
    std::string caseDir = ".", factorArg;
    const std::string region;  // deformedGeom has no -region option
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-region") {
                io::refuse(kTool, "-region (OpenFOAM's deformedGeom has no -region option)");
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela deformedGeom [-case <dir>] <factor>\n"
                             "Move the mesh points by factor times the point-interpolated U of each time and\n"
                             "write <time>/polyMesh/points.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(
                    kTool,
                    s + " is not supported (OpenFOAM reads a leading - as an option, also for a negative factor)");
            } else if (factorArg.empty()) {
                factorArg = s;
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela deformedGeom -help)");
            }
        }
        if (factorArg.empty()) throw std::runtime_error("missing the factor argument (vela deformedGeom -help)");
        char* end = nullptr;
        const double factor = std::strtod(factorArg.c_str(), &end);
        if (*end != '\0') throw std::runtime_error("cannot read '" + factorArg + "' as a scale factor");

        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const bool libs = controlDictLibs(root, caseDir);
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            start = io::startTimeDir(caseDir, control);
        const std::vector<io::TimeDir> times = io::listTimes(caseDir);
        for (const char* d : {"fvSchemes", "fvSolution"})
            if (!hasFile(root / "system" / regionPath / d))
                io::refuse(kTool, "system/" + (region.empty() ? std::string() : region + "/") + d +
                                      " is missing (OpenFOAM needs it to create the mesh)");
        for (const io::TimeDir& t : times)
            for (const char* f : {"faces", "owner", "neighbour", "boundary"})
                if (hasFile(root / t.name / regionPath / "polyMesh" / f))
                    io::refuse(kTool,
                               "polyMesh/" + std::string(f) + " in time directory " + t.name + " (topology changes)");

        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        // The start points: the latest instance at or before the start time.
        fs::path instance = "constant";
        for (const io::TimeDir& td : times)
            if (td.value <= start.value + 1e-12 * std::max(1.0, std::abs(start.value)) &&
                hasFile(root / td.name / regionPath / "polyMesh" / "points"))
                instance = td.name;
        if (instance != "constant") {
            mesh.points = io::readPoints((root / instance / regionPath / "polyMesh" / "points").string());
            if (static_cast<label>(mesh.points.size()) != mesh.nPoints())
                io::refuse(kTool, instance.string() + "/polyMesh/points does not match the mesh");
        }
        const std::vector<Vec3> zeroPoints = mesh.points;
        for (const Patch& p : mesh.patches) {
            if (p.type == "symmetry" || p.type == "symmetryPlane" || p.type == "wedge")
                io::refuse(kTool, "patch " + p.name + " of type " + p.type +
                                      " (point constraints on the interpolated values)");
            if (functionObjects::isCoupledPatchType(p.type) || p.type == "nonuniformTransformCyclic")
                io::refuse(kTool, "coupled patch " + p.name + " of type " + p.type);
        }
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << start.name
            << "\n\n";

        // Read and check every U before writing anything.
        struct Step {
            std::string name;
            bool hasU = false;
            std::vector<Vec3> cells, boundary;
        };
        std::vector<Step> steps;
        const label nInt = mesh.nInternalFaces();
        for (const io::TimeDir& t : times) {
            Step st;
            st.name = t.name;
            const fs::path path = root / t.name / regionPath / "U";
            st.hasU = hasFile(path) && fieldClass(path.string()) == "volVectorField";
            if (st.hasU) {
                io::ParseOptions po;
                po.caseDir = caseDir;
                io::FieldData f;
                try {
                    f = io::readField(path.string(), &extras.patches, &sizes, -1, po);
                } catch (const io::UnsupportedError&) {
                    throw;
                } catch (const std::exception& e) {
                    io::refuse(kTool, std::string("cannot read U as OpenFOAM does: ") + e.what());
                }
                const std::vector<double> cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                st.cells.resize(static_cast<std::size_t>(mesh.nCells));
                for (std::size_t c = 0; c < st.cells.size(); ++c)
                    st.cells[c] = {static_cast<scalar>(cells[3 * c]), static_cast<scalar>(cells[3 * c + 1]),
                                   static_cast<scalar>(cells[3 * c + 2])};
                st.boundary.assign(static_cast<std::size_t>(mesh.nBoundaryFaces()), Vec3{0, 0, 0});
                for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                    const Patch& mp = mesh.patches[q];
                    const std::string where = path.string() + ": patch " + mp.name;
                    if (f.patches[q].dict.findEntry("patchType", false, false))
                        io::refuse(kTool, where + ": patchType entry");
                    if (mp.type == "empty") {
                        if (f.patches[q].type != "empty")
                            io::refuse(kTool, where + ": patch field type " + f.patches[q].type + " on an empty patch");
                        continue;
                    }
                    if (f.patches[q].type == "empty")
                        io::refuse(kTool, where + ": empty field on a " + mp.type + " patch");
                    const std::vector<double> v = patchValueOnRead(f, q, mp, mesh.owner, cells, libs, wo, where, kTool);
                    for (label i = 0; i < mp.size; ++i)
                        st.boundary[static_cast<std::size_t>(mp.start + i - nInt)] = {
                            static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]),
                            static_cast<scalar>(v[3 * i + 2])};
                }
            }
            steps.push_back(std::move(st));
        }

        // volPointInterpolation's weights: polyMesh::movePoints does not
        // update them, so they stay those of the start mesh.
        const functionObjects::CellPointInterpolation interp(mesh);
        for (const Step& st : steps) {
            out << "Time = " << st.name << "\n";
            if (st.hasU) {
                out << "    Reading U\n";
                const std::vector<Vec3> pv = interp.pointValues(st.cells, st.boundary);
                std::vector<Vec3> newPoints(zeroPoints.size());
                for (std::size_t p = 0; p < newPoints.size(); ++p) {
                    const Vec3 d{static_cast<scalar>(factor * pv[p].x), static_cast<scalar>(factor * pv[p].y),
                                 static_cast<scalar>(factor * pv[p].z)};
                    newPoints[p] = {zeroPoints[p].x + d.x, zeroPoints[p].y + d.y, zeroPoints[p].z + d.z};
                }
                const std::string loc = st.name + "/" + (region.empty() ? std::string() : region + "/") + "polyMesh";
                const fs::path dir = root / st.name / regionPath / "polyMesh";
                fs::create_directories(dir);
                std::vector<double> xyz(newPoints.size() * 3);
                for (std::size_t i = 0; i < newPoints.size(); ++i) {
                    xyz[3 * i] = newPoints[i].x;
                    xyz[3 * i + 1] = newPoints[i].y;
                    xyz[3 * i + 2] = newPoints[i].z;
                }
                std::string text = foamFileHeader("vectorField", loc, "points", wo) + "\n";
                io::appendScalarList(text, xyz.data(), newPoints.size(), 3, wo);
                // Binary lists end at ')' (ascii: on its own line).
                if (wo.binary && !text.empty() && text.back() == '\n') text.pop_back();
                text += io::fileFooter();
                io::writeFileContents((dir / "points").string(), text, wo.compress);
            } else {
                out << "    No U\n";
            }
            out << "\n";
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
