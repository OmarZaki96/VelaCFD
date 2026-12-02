// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Randomly moves interior points of a box mesh (producing warped, non-planar
// hex faces) and checks that the geometry stays conservative: cells remain
// closed and the total volume is unchanged.
#include <random>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"

using namespace vela;
using vela::test::tol;

static void run() {
    const label n = 6;
    PolyMesh m = makeBoxMesh(n, n, n);
    std::mt19937 rng(12345);
    std::uniform_real_distribution<scalar> jitter(scalar(-0.2) / n, scalar(0.2) / n);
    auto onBoundary = [](scalar v) { return v < 1e-12 || v > 1 - 1e-12; };
    for (Vec3& p : m.points) {
        if (onBoundary(p.x) || onBoundary(p.y) || onBoundary(p.z)) continue;
        p += Vec3{jitter(rng), jitter(rng), jitter(rng)};
    }

    const MeshGeometry g = computeGeometry(m);
    const MeshQuality q = checkMesh(m, g);
    CHECK_NEAR(q.totalVolume, 1.0, tol(1e-12, 1e-5));
    CHECK(q.minVolume > 0);
    CHECK(q.maxCellOpenness < tol(1e-13, 1e-5));
    CHECK(q.maxNonOrthogonality > 1);  // really distorted
    CHECK(q.maxNonOrthogonality < 60);
}

VELA_TEST_MAIN(run)
