// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"

using namespace vela;
using vela::test::tol;

static void run() {
    const label nx = 4, ny = 3, nz = 2;
    const Vec3 L{2.0, 1.5, 0.5};
    PolyMesh m = makeBoxMesh(nx, ny, nz, L, {1, -1, 0});
    m.validate();

    CHECK(m.nCells == nx * ny * nz);
    CHECK(m.nPoints() == (nx + 1) * (ny + 1) * (nz + 1));
    CHECK(m.nInternalFaces() == (nx - 1) * ny * nz + nx * (ny - 1) * nz + nx * ny * (nz - 1));
    CHECK(m.nBoundaryFaces() == 2 * (ny * nz + nx * nz + nx * ny));
    CHECK(m.patches.size() == 6);
    CHECK(m.patches[0].name == "xMin" && m.patches[0].size == ny * nz);
    CHECK(m.whichPatch(0) == -1);
    CHECK(m.whichPatch(m.nFaces() - 1) == 5);

    const MeshGeometry g = computeGeometry(m);
    const scalar dx = L.x / nx, dy = L.y / ny, dz = L.z / nz;
    for (label c = 0; c < m.nCells; ++c) CHECK_NEAR(g.cellVolumes[c], dx * dy * dz, tol(1e-14, 1e-6));

    // Cell (1,2,1) centre.
    const label c = 1 + nx * (2 + ny * 1);
    CHECK_NEAR(g.cellCentres[c].x, 1 + 1.5 * dx, tol(1e-13, 1e-5));
    CHECK_NEAR(g.cellCentres[c].y, -1 + 2.5 * dy, tol(1e-13, 1e-5));
    CHECK_NEAR(g.cellCentres[c].z, 1.5 * dz, tol(1e-13, 1e-5));

    // Internal face normals point from owner to neighbour.
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const Vec3 d = g.cellCentres[m.neighbour[f]] - g.cellCentres[m.owner[f]];
        CHECK(dot(d, g.faceAreas[f]) > 0);
    }
    // Boundary normals point outwards: xMin faces have -x normals, etc.
    CHECK(g.faceAreas[m.patches[0].start].x < 0);
    CHECK(g.faceAreas[m.patches[1].start].x > 0);
    CHECK(g.faceAreas[m.patches[2].start].y < 0);
    CHECK(g.faceAreas[m.patches[3].start].y > 0);
    CHECK(g.faceAreas[m.patches[4].start].z < 0);
    CHECK(g.faceAreas[m.patches[5].start].z > 0);

    const MeshQuality q = checkMesh(m, g);
    CHECK_NEAR(q.totalVolume, L.x * L.y * L.z, tol(1e-13, 1e-5));
    CHECK_NEAR(q.maxNonOrthogonality, 0, tol(1e-6, 0.1));
    CHECK_NEAR(q.maxSkewness, 0, tol(1e-12, 1e-5));
    CHECK(q.maxCellOpenness < tol(1e-14, 1e-6));

    // Neighbours out of order within one owner are accepted (as OpenFOAM).
    PolyMesh unsorted = m;
    CHECK(unsorted.owner[0] == unsorted.owner[1]);
    std::swap(unsorted.neighbour[0], unsorted.neighbour[1]);
    bool unsortedOk = true;
    try {
        unsorted.validate();
    } catch (const std::exception&) {
        unsortedOk = false;
    }
    CHECK(unsortedOk);

    // Validation catches internal faces not sorted by owner.
    PolyMesh bad = m;
    const label last = bad.nInternalFaces() - 1;
    CHECK(bad.owner[0] < bad.owner[last]);
    std::swap(bad.owner[0], bad.owner[last]);
    std::swap(bad.neighbour[0], bad.neighbour[last]);
    bool threw = false;
    try {
        bad.validate();
    } catch (const std::exception&) {
        threw = true;
    }
    CHECK(threw);
}

VELA_TEST_MAIN(run)
