// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela insideCells <surfaceFile> <cellSet>`: OpenFOAM v1912's insideCells,
// matched black-box: the surface is read as triSurface reads it (path
// relative to the working directory), every cell centre is classified with
// triSurfaceSearch::calcInside, and the cells inside go to
// constant/polyMesh/sets/<cellSet> in labelHashSet order (128 buckets,
// filled in cell order).
#include "vela/utilities/inside_cells.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "insideCells";

}  // namespace

int runInsideCells(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela insideCells [-case <dir>] <surfaceFile> <cellSet>\n"
                             "Create a cellSet of the cells with their centres inside a closed surface, as\n"
                             "OpenFOAM's insideCells does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 2) throw std::runtime_error("expected <surfaceFile> <cellSet> (vela insideCells -help)");
        const std::string& surfName = args[0];
        const std::string& setName = args[1];

        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh", ec)) io::refuse(kTool, "a mesh in time directory " + t.name);
        std::string timeName = "constant";
        if (!io::listTimes(caseDir).empty()) timeName = io::startTimeDir(caseDir, control).name;

        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir));
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << timeName << "\n\n";
        std::cout << "Reading surface from \"" << surfName << "\"\n";
        const TriSurfaceData surf = readTriSurface(surfName, kTool);

        const MeshGeometry geo = computeGeometry(mesh);
        const std::vector<char> inside = triSurfaceCalcInside(surf, geo.cellCentres, kTool);
        std::vector<label> cells;
        for (label c = 0; c < mesh.nCells; ++c)
            if (inside[static_cast<std::size_t>(c)]) cells.push_back(c);

        std::cout << "Selected " << cells.size() << " of " << mesh.nCells << " cells\n\n"
                  << "Writing selected cells to cellSet " << setName << "\n\n"
                  << "Use this cellSet e.g. with subsetMesh : \n\n    subsetMesh " << setName << "\n\n";
        writeCellSet(root / "constant" / "polyMesh" / "sets", setName, labelHashSetOrder(cells, 128), wo);
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
