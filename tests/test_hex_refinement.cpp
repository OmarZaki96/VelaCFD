// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Hexahedral refinement engine (dynamicRefineFvMesh): refining keeps the
// volume and gives valid meshes, 2:1 balancing adds the cells it needs, and
// unrefining returns to the starting cells.
#include <numeric>
#include <vector>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/hex_refinement.hpp"

using namespace vela;
using vela::test::tol;

namespace {

scalar totalVolume(const PolyMesh& m) {
    const MeshGeometry g = computeGeometry(m);
    return std::accumulate(g.cellVolumes.begin(), g.cellVolumes.end(), scalar(0));
}

HexRefinementMap refineCells(HexRefinement& h, std::vector<char> flags) {
    h.consistentRefinement(flags);
    std::vector<label> cells;
    for (label c = 0; c < static_cast<label>(flags.size()); ++c)
        if (flags[c]) cells.push_back(c);
    const MeshGeometry g = computeGeometry(h.mesh());
    return h.refine(cells, g.cellCentres, g.faceCentres);
}

void run() {
    const Vec3 L{1.0, 2.0, 0.5};
    const PolyMesh box = makeBoxMesh(4, 4, 4, L);
    const scalar V = L.x * L.y * L.z;
    HexRefinement h(box);
    CHECK(h.mesh().nCells == 64);

    // Refine one corner cell: 8 children, the parent's index kept for one.
    std::vector<char> one(64, 0);
    one[0] = 1;
    HexRefinementMap map = refineCells(h, one);
    h.mesh().validate();
    CHECK(h.mesh().nCells == 64 + 7);
    CHECK(map.cellMap.size() == static_cast<std::size_t>(h.mesh().nCells));
    CHECK(map.reverseCellMap[0] == 0);
    label added = 0;
    for (char a : map.addedCell) added += a;
    CHECK(added == 7);
    CHECK_NEAR(totalVolume(h.mesh()), V, tol(1e-13, 1e-5));
    for (label c = 0; c < h.mesh().nCells; ++c) CHECK(h.cellLevel()[c] == (map.cellMap[c] == 0 ? 1 : 0));

    // Refining a level-1 child at the corner again needs no extra cells
    // (its face neighbours are level 1 or the boundary); refining a level-1
    // child next to level-0 cells forces those to level 1 (2:1 balance).
    std::vector<char> deep(static_cast<std::size_t>(h.mesh().nCells), 0);
    const MeshGeometry g1 = computeGeometry(h.mesh());
    label far = -1;  // the child farthest from the origin: it touches level-0 cells
    for (label c = 0; c < h.mesh().nCells; ++c) {
        if (h.cellLevel()[c] != 1) continue;
        if (far < 0 || g1.cellCentres[c].x + g1.cellCentres[c].y + g1.cellCentres[c].z >
                           g1.cellCentres[far].x + g1.cellCentres[far].y + g1.cellCentres[far].z)
            far = c;
    }
    deep[far] = 1;
    std::vector<char> balanced = deep;
    h.consistentRefinement(balanced);
    label nBalanced = 0;
    for (char b : balanced) nBalanced += b;
    CHECK(nBalanced == 1 + 3);  // the child and its 3 level-0 face neighbours
    refineCells(h, deep);
    h.mesh().validate();
    CHECK_NEAR(totalVolume(h.mesh()), V, tol(1e-13, 1e-5));

    // 2:1 holds across every internal face.
    const PolyMesh& m = h.mesh();
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label d = h.cellLevel()[m.owner[f]] - h.cellLevel()[m.neighbour[f]];
        CHECK(d <= 1 && d >= -1);
    }

    // Unrefine until nothing is left to merge: back to the 64 cells.
    for (int pass = 0; pass < 4; ++pass) {
        const std::vector<label> sp = h.splitPoints();
        if (sp.empty()) break;
        std::vector<char> flags(static_cast<std::size_t>(h.mesh().nPoints()), 0);
        for (label p : sp) flags[p] = 1;
        h.consistentUnrefinement(flags);
        std::vector<label> merge;
        for (label p : sp)
            if (flags[p]) merge.push_back(p);
        CHECK(!merge.empty());
        h.unrefine(merge);
        h.mesh().validate();
        CHECK_NEAR(totalVolume(h.mesh()), V, tol(1e-13, 1e-5));
    }
    CHECK(h.mesh().nCells == 64);
    CHECK(h.mesh().nPoints() == box.nPoints());
    for (label c = 0; c < 64; ++c) CHECK(h.cellLevel()[c] == 0);
}

}  // namespace

VELA_TEST_MAIN(run)
