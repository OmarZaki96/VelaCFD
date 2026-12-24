// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cell overlap volumes between two meshes of the same box (mapFields): each
// cell's overlaps add up to its volume, from either side, also with warped
// cells (the tetrahedron path), and the overlaps are symmetric.
#include <algorithm>
#include <cmath>
#include <map>
#include <random>

#include "test_util.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"

using namespace vela;
using vela::test::tol;

static void checkSums(const MeshOverlaps& o, const MeshGeometry& rows, const MeshGeometry& cols) {
    std::vector<double> colSum(cols.cellVolumes.size(), 0.0);
    for (std::size_t c = 0; c + 1 < o.offsets.size(); ++c) {
        double s = 0;
        for (label k = o.offsets[c]; k < o.offsets[c + 1]; ++k) {
            s += o.amounts[k];
            colSum[static_cast<std::size_t>(o.items[k])] += o.amounts[k];
        }
        // Overlaps below 1e-6 of the row cell's volume are dropped, as in
        // OpenFOAM's meshToMesh (a handful per cell at most).
        CHECK_NEAR(s, double(rows.cellVolumes[c]), std::max(tol(1e-14, 1e-6), 1e-5 * double(rows.cellVolumes[c])));
    }
    for (std::size_t d = 0; d < colSum.size(); ++d)
        CHECK_NEAR(colSum[d], double(cols.cellVolumes[d]),
                   std::max(tol(1e-14, 1e-6), 1e-5 * double(cols.cellVolumes[d])));
}

static void run() {
    const PolyMesh a = makeBoxMesh(4, 5, 3), b = makeBoxMesh(7, 3, 2);
    const MeshGeometry ga = computeGeometry(a), gb = computeGeometry(b);
    const MeshOverlaps ab = cellOverlapVolumes(a, ga, b, gb);
    checkSums(ab, ga, gb);

    // Warped interior points: non-planar faces, so the tetrahedron path.
    PolyMesh w = makeBoxMesh(5, 4, 4);
    std::mt19937 rng(7);
    std::uniform_real_distribution<scalar> jitter(scalar(-0.04), scalar(0.04));
    auto onBoundary = [](scalar v) { return v < 1e-12 || v > 1 - 1e-12; };
    for (Vec3& p : w.points) {
        if (onBoundary(p.x) || onBoundary(p.y) || onBoundary(p.z)) continue;
        p += Vec3{jitter(rng), jitter(rng), jitter(rng)};
    }
    const MeshGeometry gw = computeGeometry(w);
    const MeshOverlaps wb = cellOverlapVolumes(w, gw, b, gb), bw = cellOverlapVolumes(b, gb, w, gw);
    checkSums(wb, gw, gb);
    checkSums(bw, gb, gw);
    std::map<std::pair<label, label>, double> m;
    for (std::size_t c = 0; c + 1 < wb.offsets.size(); ++c)
        for (label k = wb.offsets[c]; k < wb.offsets[c + 1]; ++k) m[{label(c), wb.items[k]}] = wb.amounts[k];
    for (std::size_t c = 0; c + 1 < bw.offsets.size(); ++c)
        for (label k = bw.offsets[c]; k < bw.offsets[c + 1]; ++k)
            CHECK_NEAR((m[{bw.items[k], label(c)}]), bw.amounts[k], tol(1e-15, 1e-7));

    // Patch faces: the x = 0 faces of a and b cover each other.
    const Patch* pa = nullptr;
    const Patch* pb = nullptr;
    for (const Patch& p : a.patches)
        if (p.size > 0 && std::abs(double(ga.faceCentres[p.start].x)) < 1e-12) pa = &p;
    for (const Patch& p : b.patches)
        if (p.size > 0 && std::abs(double(gb.faceCentres[p.start].x)) < 1e-12) pb = &p;
    CHECK(pa != nullptr && pb != nullptr);
    const MeshOverlaps fo = patchOverlapAreas(a, ga, *pa, b, gb, *pb);
    for (label i = 0; i < pa->size; ++i) {
        double s = 0;
        for (label k = fo.offsets[i]; k < fo.offsets[i + 1]; ++k) s += fo.amounts[k];
        CHECK_NEAR(s, double(mag(ga.faceAreas[pa->start + i])), tol(1e-14, 1e-6));
    }
}

VELA_TEST_MAIN(run)
