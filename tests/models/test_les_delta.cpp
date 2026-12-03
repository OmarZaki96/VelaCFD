// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// LES filter widths on box meshes: cubeRootVol (3-D: cube root of the cell
// volume; 2-D: square root of the volume over the thickness) and maxDeltaxyz
// (deltaCoeff times the largest centre-to-face distance). Agreement of the
// LES and DES models with OpenFOAM is checked by
// tests/solvers/openfoam_validation.sh.
#include <algorithm>
#include <cmath>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/les.hpp"

using namespace vela;

namespace {

void testDeltas(bool twoD) {
    const label nx = 4, ny = 3, nz = twoD ? 1 : 5;
    const Vec3 size{2.0, 0.6, 0.5};
    PolyMesh m = makeBoxMesh(nx, ny, nz, size);
    if (twoD) {
        // zMin and zMax become empty patches.
        for (Patch& p : m.patches)
            if (p.name == "zMin" || p.name == "zMax") p.type = "empty";
    }
    const MeshGeometry g = computeGeometry(m);
    const scalar dx = size.x / nx, dy = size.y / ny, dz = size.z / nz;
    const scalar tol = vela::test::tol(1e-13, 1e-5);

    const std::vector<scalar> cr = models::cubeRootVolDelta(m, g, 1);
    const scalar expected = twoD ? std::sqrt(dx * dy) : std::cbrt(dx * dy * dz);
    for (scalar d : cr) CHECK_NEAR(d, expected, tol);

    const std::vector<scalar> mx = models::maxDeltaxyzDelta(m, g, 2);
    const scalar hmax = std::max({dx, dy, dz});
    for (scalar d : mx) CHECK_NEAR(d, hmax, tol);
}

}  // namespace

int main() {
    testDeltas(false);
    testDeltas(true);
    return vela::test::failures() == 0 ? 0 : 1;
}
