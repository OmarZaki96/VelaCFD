// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include <algorithm>
#include <cmath>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/cell_volume_weights.hpp"

using namespace vela;

static double overlap1d(double a0, double a1, double b0, double b1) {
    return std::max(0.0, std::min(a1, b1) - std::max(a0, b0));
}

static void tets() {
    const double a[4][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CHECK_NEAR(tetTetOverlapVolume(a, a), 1.0 / 6.0, 1e-14);
    // Reversed orientation.
    const double r[4][3] = {{0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {0, 0, 1}};
    CHECK_NEAR(tetTetOverlapVolume(a, r), 1.0 / 6.0, 1e-14);
    // Scaled by 1/2: contained.
    const double h[4][3] = {{0, 0, 0}, {0.5, 0, 0}, {0, 0.5, 0}, {0, 0, 0.5}};
    CHECK_NEAR(tetTetOverlapVolume(a, h), 1.0 / 48.0, 1e-14);
    CHECK_NEAR(tetTetOverlapVolume(h, a), 1.0 / 48.0, 1e-14);
    // Disjoint.
    const double d[4][3] = {{2, 0, 0}, {3, 0, 0}, {2, 1, 0}, {2, 0, 1}};
    CHECK_NEAR(tetTetOverlapVolume(a, d), 0.0, 1e-15);
    // Mirror image through x = 0.5 overlaps in the slab x in [0,1]... intersection is
    // {x+y+z<=1, (1-x)+y+z<=1, x,y,z>=0, x<=1}: a pyramid-like body of volume 1/12.
    const double m[4][3] = {{1, 0, 0}, {0, 0, 0}, {1, 1, 0}, {1, 0, 1}};
    // y+z <= min(1-x, x): integral over x of (min)^2/2 = 2 * int_0^0.5 x^2/2 = 1/24.
    CHECK_NEAR(tetTetOverlapVolume(a, m), 1.0 / 24.0, 1e-14);
}

static void boxes() {
    const PolyMesh t = makeBoxMesh(4, 3, 2, {1, 1, 1});
    const PolyMesh s = makeBoxMesh(3, 5, 1, {0.6, 0.7, 0.5}, {0.25, 0.15, 0.3});
    const CellVolumeWeights w = cellVolumeWeights(t, s);
    CHECK(static_cast<label>(w.offsets.size()) == t.nCells + 1);
    for (label i = 0; i < 4; ++i)
        for (label j = 0; j < 3; ++j)
            for (label k = 0; k < 2; ++k) {
                const label c = i + 4 * (j + 3 * k);
                double sum = 0, wsum = 0;
                label n = 0;
                for (label ii = 0; ii < 3; ++ii)
                    for (label jj = 0; jj < 5; ++jj) {
                        const double v = overlap1d(i * 0.25, (i + 1) * 0.25, 0.25 + ii * 0.2, 0.25 + (ii + 1) * 0.2) *
                                         overlap1d(j / 3.0, (j + 1) / 3.0, 0.15 + jj * 0.14, 0.15 + (jj + 1) * 0.14) *
                                         overlap1d(k * 0.5, (k + 1) * 0.5, 0.3, 0.8);
                        if (v < 1e-12) continue;
                        ++n;
                        sum += v;
                        const label sc = ii + 3 * jj;
                        bool found = false;
                        for (label e = w.offsets[c]; e < w.offsets[c + 1]; ++e)
                            if (w.cells[e] == sc) {
                                found = true;
                                CHECK_NEAR(w.volumes[e], v, 1e-6 * v + 1e-14);
                            }
                        CHECK(found);
                    }
                for (label e = w.offsets[c]; e < w.offsets[c + 1]; ++e) wsum += w.weights[e];
                if (n > 0) CHECK_NEAR(wsum, 1.0, 1e-12);
                // Any extra entry is a touching neighbour with a round-off volume.
                for (label e = w.offsets[c]; e < w.offsets[c + 1]; ++e) wsum -= w.volumes[e];
                CHECK_NEAR(-wsum, sum - (n > 0 ? 1.0 : 0.0), vela::test::tol(1e-10, 1e-7));
            }
}

static void run() {
    tets();
    boxes();
}

VELA_TEST_MAIN(run)
