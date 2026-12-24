// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The volume swept by a warped pentagon: triangles from a decomposition
// centre to the edges. v1912 takes the centre of the triangles weighted by
// their areas; OpenFOAM 13 (face::centre = areaAndCentre) weights them by
// their areas projected on the face normal. On a warped face the two
// centres, and so the swept volumes, differ. The expected values follow the
// two forms in double precision.
#include <cmath>

#include "test_util.hpp"
#include "vela/mesh/geometry_kernels.hpp"

using namespace vela;
using vela::test::tol;

static void run() {
    const Vec3 p0[5] = {{0, 0, 0}, {1, 0, 0.15}, {1.2, 0.9, -0.1}, {0.4, 1.3, 0.2}, {-0.2, 0.7, 0.05}};
    const Vec3 d[5] = {{0.01, -0.02, 0.03}, {0, 0.01, 0.05}, {0.02, 0, -0.01}, {-0.01, 0.03, 0.02}, {0, 0, 0.04}};
    Vec3 p1[5];
    for (int i = 0; i < 5; ++i) p1[i] = p0[i] + d[i];
    const label v[5] = {0, 1, 2, 3, 4};
    const scalar sv1912 = geom::faceSweptVolume(v, 5, p0, p1, false);
    const scalar sv13 = geom::faceSweptVolume(v, 5, p0, p1, true);
    CHECK_NEAR(sv1912, 0.03434947143247281, tol(1e-15, 1e-6));
    CHECK_NEAR(sv13, 0.034345841322502936, tol(1e-15, 1e-6));
    CHECK(std::abs(sv13 - sv1912) > scalar(3e-6));
}

VELA_TEST_MAIN(run)
