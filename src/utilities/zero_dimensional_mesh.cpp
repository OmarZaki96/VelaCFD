// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela zeroDimensionalMesh`: OpenFOAM 13's zeroDimensionalMesh, the mesh of
// zero-dimensional cases: one unit cube cell centred at the origin whose six
// faces form the empty patch "boundary", written to constant/polyMesh in
// the controlDict's writeFormat.
#include "vela/utilities/zero_dimensional_mesh.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <utility>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

int runZeroDimensionalMesh(const std::vector<std::string>& argv) {
    constexpr const char* kTool = "zeroDimensionalMesh";
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela zeroDimensionalMesh [-case <dir>]\n"
                             "Write the one-cell mesh of a zero-dimensional case, as OpenFOAM 13's\n"
                             "zeroDimensionalMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela zeroDimensionalMesh -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        std::cout << "Create time\n\n";
        PolyMesh m;
        for (int k = 0; k < 8; ++k)
            m.points.push_back(Vec3{static_cast<scalar>((k == 1 || k == 2 || k == 5 || k == 6) ? 0.5 : -0.5),
                                    static_cast<scalar>((k == 2 || k == 3 || k == 6 || k == 7) ? 0.5 : -0.5),
                                    static_cast<scalar>(k >= 4 ? 0.5 : -0.5)});
        const label faces[6][4] = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};
        m.faceOffsets.push_back(0);
        for (const auto& f : faces) {
            m.faceVertices.insert(m.faceVertices.end(), f, f + 4);
            m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
            m.owner.push_back(0);
        }
        m.nCells = 1;
        Patch p;
        p.name = "boundary";
        p.type = "empty";
        p.start = 0;
        p.size = 6;
        m.patches.push_back(p);
        const std::string dir = io::polyMeshDir(caseDir);
        io::writePolyMesh(m, dir, wo, nullptr, "constant/polyMesh");
        if (!wo.binary) {
            // OpenFOAM's ASCII forms of these two lists: uniform owner
            // "6{0}", empty neighbour "0()".
            const std::string note = "nPoints:8  nCells:1  nFaces:6  nInternalFaces:0";
            for (const auto& [name, body] : {std::pair<const char*, const char*>{"owner", "6{0}\n"},
                                             std::pair<const char*, const char*>{"neighbour", "0()\n"}}) {
                std::string text = io::fileHeader("labelList", "constant/polyMesh", name, wo, note);
                text += body;
                text += io::fileFooter();
                io::writeFileContents((fs::path(dir) / name).string(), text, wo.compress);
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela zeroDimensionalMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
