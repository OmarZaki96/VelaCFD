// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Helpers for the solver tests: case file headers and box meshes.

#include <string>
#include <utility>
#include <vector>

#include "io/io_test_util.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/box_mesh.hpp"

namespace vela::test {

inline std::string header(const std::string& cls, const std::string& loc, const std::string& obj) {
    return "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    location \"" + loc +
           "\";\n    object " + obj + ";\n}\n";
}

// Box mesh with renamed / retyped patches written to <case>/constant/polyMesh.
inline void writeMesh(const std::string& caseDir, label nx, label ny, Vec3 size,
                      const std::vector<std::pair<std::string, std::string>>& patches) {
    PolyMesh m = makeBoxMesh(nx, ny, 1, size);
    // Box patches: xMin xMax yMin yMax zMin zMax.
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        m.patches[i].name = patches[i].first;
        m.patches[i].type = patches[i].second;
    }
    // Merge consecutive patches with the same name (contiguous faces).
    std::vector<Patch> merged;
    for (const Patch& p : m.patches) {
        if (!merged.empty() && merged.back().name == p.name) {
            merged.back().size += p.size;
        } else {
            merged.push_back(p);
        }
    }
    m.patches = merged;
    io::writePolyMesh(m, io::polyMeshDir(caseDir));
}

}  // namespace vela::test
