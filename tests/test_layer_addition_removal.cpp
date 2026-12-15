// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Layer addition/removal engine (layerAdditionRemoval): a column of hexes
// with its bottom wall as the faceZone. Stretching the wall layer past
// maxLayerThickness splits it at 30% of its thickness; squeezing the new
// layer below minLayerThickness merges it back. Each change keeps the
// volume and gives a valid mesh; the first check never changes anything.
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <sstream>
#include <vector>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/layer_addition_removal.hpp"

using namespace vela;
using vela::test::tol;

namespace {

scalar totalVolume(const PolyMesh& m) {
    const MeshGeometry g = computeGeometry(m);
    return std::accumulate(g.cellVolumes.begin(), g.cellVolumes.end(), scalar(0));
}

io::MeshExtras extrasFor(const PolyMesh& m) {
    io::MeshExtras ex;
    for (const Patch& p : m.patches) ex.patches.push_back({p.name, "patch", {}, {}});
    io::Zone z{"bottom", "faceZone", {}, {}};
    for (const Patch& p : m.patches) {
        if (p.name != "zMin") continue;
        for (label i = 0; i < p.size; ++i) {
            z.labels.push_back(p.start + i);
            z.flipMap.push_back(true);  // the layer is the faces' owner side
        }
    }
    ex.faceZones.push_back(z);
    return ex;
}

// Moves the points at height z0 (the top of the wall layer) to z1.
void moveLayerTop(PolyMesh& m, scalar z0, scalar z1) {
    for (Vec3& p : m.points)
        if (std::abs(p.z - z0) < tol(1e-12, 1e-5)) p.z = z1;
}

void run() {
    const Vec3 L{1.0, 1.0, 6.0};
    PolyMesh mesh = makeBoxMesh(2, 1, 6, L);  // layers 1 thick
    io::MeshExtras ex = extrasFor(mesh);
    const scalar V = L.x * L.y * L.z;

    const std::string file =
        (std::filesystem::temp_directory_path() / ("vela-test-meshModifiers-" + std::to_string(::getpid()))).string();
    {
        std::ofstream f(file);
        f << "FoamFile { version 2.0; format ascii; class polyTopoChanger; object meshModifiers; }\n"
             "1\n(\nbottom\n{\n    type layerAdditionRemoval;\n    faceZoneName bottom;\n"
             "    minLayerThickness 0.5;\n    maxLayerThickness 1.5;\n    thicknessFromVolume false;\n"
             "    active true;\n}\n)\n";
    }
    auto engine = LayerAdditionRemoval::read(file);
    std::filesystem::remove(file);
    std::ostringstream log;

    // The first check records the thickness and changes nothing, even when
    // it is above the maximum.
    moveLayerTop(mesh, 1.0, 1.6);
    moveLayerTop(mesh, 2.0, 2.2);
    CHECK(engine->update(mesh, ex, log).empty());

    // Growing past maxLayerThickness: one new layer of 2 cells at 30%.
    moveLayerTop(mesh, 1.6, 1.8);
    std::vector<LayerAdditionRemoval::Change> ch = engine->update(mesh, ex, log);
    CHECK(ch.size() == 1);
    if (ch.size() != 1) return;
    PolyMesh added = ch[0].mesh;
    added.validate();
    CHECK(added.nCells == mesh.nCells + 2);
    CHECK(added.points.size() == mesh.points.size() + 6);
    CHECK_NEAR(totalVolume(added), totalVolume(mesh), tol(1e-12, 1e-4));
    label newPoints = 0;
    for (std::size_t i = mesh.points.size(); i < added.points.size(); ++i)
        newPoints += std::abs(added.points[i].z - scalar(0.3 * 1.8)) < tol(1e-12, 1e-5) ? 1 : 0;
    CHECK(newPoints == 6);
    // The new cells take their values from the cells they split.
    for (label c = mesh.nCells; c < added.nCells; ++c) {
        const label src = ch[0].map.cellMap[static_cast<std::size_t>(c)];
        CHECK(src >= 0 && src < 2);
    }
    CHECK(engine->update(added, ch[0].extras, log).empty());  // not growing any more

    // Squeezing the new wall layer below minLayerThickness merges it.
    PolyMesh squeezed = added;
    moveLayerTop(squeezed, 0.3 * 1.8, 0.4);
    ch = engine->update(squeezed, ch[0].extras, log);
    CHECK(ch.size() == 1);
    if (ch.size() != 1) return;
    ch[0].mesh.validate();
    CHECK(ch[0].mesh.nCells == mesh.nCells);
    CHECK(ch[0].mesh.points.size() == mesh.points.size());
    CHECK_NEAR(totalVolume(ch[0].mesh), V, tol(1e-12, 1e-4));
}

}  // namespace

VELA_TEST_MAIN(run)
