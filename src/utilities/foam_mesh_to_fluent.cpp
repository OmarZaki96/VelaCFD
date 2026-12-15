// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamMeshToFluent`: writes the case's polyMesh as the ASCII Fluent
// mesh file fluentInterface/<caseName>.msh, laid out as OpenFOAM v1912's
// foamMeshToFluent writes it:
//  - header sections (points, cells, faces counts), then the points in
//    scientific notation with 10 digits;
//  - one mixed interior face section (zone 2), then one section per patch
//    (zone patch + 10) with the face points reversed (Fluent boundary faces
//    point into the domain) and the cell on the other side 0;
//  - the cell types (tet 2, hex 4, pyramid 5, prism 6, anything else 7);
//  - zone names: fluid, interior, then wall / symmetry / pressure-outlet
//    per patch.
// Like OpenFOAM, every number from the count header up to the end of the
// cell section is hexadecimal, including the patch zone ids of the face
// section headers; the zone ids of the name sections are decimal.
#include "vela/utilities/foam_mesh_to_fluent.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

#include "../functionObjects/cell_shapes.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

void printUsage() {
    std::cout << "Usage: vela foamMeshToFluent [-case <dir>]\n"
                 "Write the mesh as an ASCII Fluent mesh, fluentInterface/<caseName>.msh, as\n"
                 "OpenFOAM's foamMeshToFluent does.\n";
}

// Fluent boundary type code and name of a patch (OpenFOAM tests the fvPatch
// class: wall and its derived classes, symmetry and symmetryPlane; all
// others are written as pressure outlets).
bool isWall(const std::string& t) { return t == "wall" || t == "mappedWall"; }
bool isSymmetry(const std::string& t) { return t == "symmetry" || t == "symmetryPlane"; }

}  // namespace

int runFoamMeshToFluent(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
        } else if (a == "-help" || a == "--help" || a == "-h") {
            printUsage();
            return 0;
        } else {
            std::cerr << "--> VelaCFD FATAL ERROR (vela foamMeshToFluent):\nunknown option " << a << "\n";
            printUsage();
            return 1;
        }
    }
    try {
        io::Case c(caseDir);
        std::cout << "Create time\n\nCreate mesh\n\n";
        const PolyMesh& mesh = c.readMesh();
        for (const Patch& p : mesh.patches) {
            // Other wall-derived patch classes would be written as walls by
            // OpenFOAM; refuse them rather than guess.
            if (p.type.rfind("regionCoupled", 0) == 0)
                io::refuse("foamMeshToFluent", "patch " + p.name + " of type " + p.type);
        }

        namespace fs = std::filesystem;
        const fs::path root = fs::canonical(fs::path(c.dir()));
        const std::string caseName = root.filename().string();
        fs::create_directories(root / "fluentInterface");
        const fs::path file = root / "fluentInterface" / (caseName + ".msh");
        std::ofstream os(file);
        if (!os) throw std::runtime_error("cannot write " + file.string());

        std::cout << "Writing Header\n";
        const label nPoints = static_cast<label>(mesh.points.size());
        const label nCells = mesh.nCells;
        const label nInternal = mesh.nInternalFaces();
        os << "(0 \"FOAM to Fluent Mesh File\")\n\n"
           << "(0 \"Dimension:\")\n"
           << "(2 3)\n\n"
           << "(0 \"Grid dimensions:\")\n";
        os << "(10 (0 1 " << std::hex << nPoints << " 0 3))\n";
        os << "(12 (0 1 " << nCells << " 0 0))\n";
        os << "(13 (0 1 " << mesh.nFaces() << " 0 0))\n\n";
        os << std::dec << "(10 (1 1 " << std::hex << nPoints << " 1 3)\n(\n";
        os.precision(10);
        os.setf(std::ios::scientific, std::ios::floatfield);
        for (const Vec3& p : mesh.points) os << "    " << p.x << " " << p.y << " " << p.z << "\n";
        os << "))\n\n";

        os << "(13 (2 1 " << nInternal << " 2 0)\n(\n";
        for (label f = 0; f < nInternal; ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            os << "    " << n << " ";
            for (label k = 0; k < n; ++k) os << v[k] + 1 << " ";
            os << mesh.neighbour[f] + 1 << " " << mesh.owner[f] + 1 << "\n";
        }
        os << "))\n";

        label written = nInternal;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& patch = mesh.patches[p];
            os << "(13 (" << label(p) + 10 << " " << written + 1 << " " << written + patch.size << " ";
            written += patch.size;
            os << (isWall(patch.type) ? 3 : isSymmetry(patch.type) ? 7 : 4) << " 0)\n(\n";
            for (label i = 0; i < patch.size; ++i) {
                const label f = patch.start + i;
                const label* v = mesh.face(f);
                const label n = mesh.faceSize(f);
                os << "    " << n << " ";
                for (label k = n - 1; k >= 0; --k) os << v[k] + 1 << " ";
                os << mesh.owner[f] + 1 << " 0\n";
            }
            os << "))\n";
        }

        os << "(12 (1 1 " << nCells << " 1 0)(\n";
        const std::vector<std::vector<label>> cellFaces = functionObjects::shapes::cellFaces(mesh);
        std::vector<label> pts;
        bool warned = false;
        for (label cI = 0; cI < nCells; ++cI) {
            int code = 7;
            switch (functionObjects::shapes::shape(mesh, cI, cellFaces[cI], pts)) {
                case functionObjects::shapes::Kind::tet:
                    code = 2;
                    break;
                case functionObjects::shapes::Kind::hex:
                    code = 4;
                    break;
                case functionObjects::shapes::Kind::pyramid:
                    code = 5;
                    break;
                case functionObjects::shapes::Kind::prism:
                    code = 6;
                    break;
                default:
                    break;
            }
            if (code == 7 && !warned) {
                warned = true;
                std::cerr << "--> VelaCFD Warning: foamMeshToFluent: cell shape for cell " << cI
                          << " only supported by Fluent polyhedral meshes.\n"
                             "    Suppressing any further messages for polyhedral cells.\n";
            }
            os << " " << code;
        }
        os << ")())\n" << std::dec;

        os << "(39 (1 fluid fluid-1)())\n";
        os << "(39 (2 interior interior-1)())\n";
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& patch = mesh.patches[p];
            os << "(39 (" << p + 10 << " "
               << (isWall(patch.type)       ? "wall "
                   : isSymmetry(patch.type) ? "symmetry "
                                            : "pressure-outlet ")
               << patch.name << ")())\n";
        }
        if (!os) throw std::runtime_error("cannot write " + file.string());
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamMeshToFluent):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
