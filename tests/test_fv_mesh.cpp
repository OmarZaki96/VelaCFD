// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Uploads a mesh to the backend and runs a Gauss-linear gradient kernel using
// the cell-gather addressing. For a linear field on a uniform mesh the result
// must be exact, which exercises owner/neighbour, Sf, weights, V and the
// cellFaces CSR end to end on the active backend.
#include <cmath>
#include <vector>

#include "test_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/fv_mesh.hpp"

using namespace vela;
using vela::test::tol;

static void run() {
    const PolyMesh poly = makeBoxMesh(8, 5, 4, {1.0, 0.7, 0.3});
    const FvMesh mesh(poly);
    const FvMeshView mv = mesh.view();

    CHECK(mv.nCells == 160);
    CHECK(mesh.patches().size() == 6);

    // phi = a . x + b
    const Vec3 a{1.5, -2.0, 0.25};
    const scalar b = 3.0;
    std::vector<scalar> phiH(mv.nCells);
    std::vector<scalar> phiB(mv.nFaces, 0);
    const MeshGeometry& g = mesh.hostGeometry();
    for (label c = 0; c < mv.nCells; ++c) phiH[c] = dot(a, g.cellCentres[c]) + b;
    for (label f = mv.nInternalFaces; f < mv.nFaces; ++f) phiB[f] = dot(a, g.faceCentres[f]) + b;

    Array<scalar> phi(phiH), phiBoundary(phiB);
    Array<Vec3> grad(mv.nCells);
    Span<const scalar> p = phi.span(), pb = phiBoundary.span();
    Span<Vec3> gr = grad.span();

    parallel_for(mv.nCells, VELA_LAMBDA(label c) {
        Vec3 sum{};
        for (label k = mv.cellFaceOffsets[c]; k < mv.cellFaceOffsets[c + 1]; ++k) {
            const label f = mv.cellFaces[k];
            scalar phiF;
            if (f < mv.nInternalFaces) {
                const scalar w = mv.weights[f];
                phiF = w * p[mv.owner[f]] + (1 - w) * p[mv.neighbour[f]];
            } else {
                phiF = pb[f];
            }
            sum += mv.faceSign(c, f) * phiF * mv.Sf[f];
        }
        gr[c] = sum / mv.V[c];
    });

    const std::vector<Vec3> gh = grad.toHost();
    double maxErr = 0;
    for (const Vec3& v : gh) maxErr = std::max<double>(maxErr, mag(v - a));
    CHECK(maxErr < tol(1e-10, 1e-3));

    // Uniform mesh: interpolation weights are exactly 0.5 internally, 1 on boundaries.
    const Span<const scalar> wv{mv.weights, mv.nFaces};
    const label nIF = mv.nInternalFaces;
    const scalar wErr = parallel_max<scalar>(
        mv.nFaces, VELA_LAMBDA(label f) {
            const scalar expected = f < nIF ? scalar(0.5) : scalar(1);
            const scalar e = wv[f] - expected;
            return e < 0 ? -e : e;
        },
        scalar(0));
    CHECK(wErr < tol(1e-14, 1e-6));

    // Total volume via a device reduction.
    const scalar vol = parallel_sum<scalar>(mv.nCells, VELA_LAMBDA(label c) { return mv.V[c]; });
    CHECK_NEAR(vol, 1.0 * 0.7 * 0.3, tol(1e-13, 1e-5));
}

// FvMesh::movePoints: swept volumes and the space conservation law (the
// swept volumes of each cell's faces add up to its change of volume).
static void moving() {
    const PolyMesh poly = makeBoxMesh(4, 3, 2, {1.0, 0.6, 0.4});
    FvMesh mesh(poly);
    CHECK(!mesh.moving());
    const std::vector<scalar> V0 = mesh.hostGeometry().cellVolumes;
    auto cellSums = [&](const FvMesh& m) {
        const std::vector<scalar> sv = m.sweptVolumes().toHost();
        std::vector<scalar> s(static_cast<std::size_t>(poly.nCells), 0);
        for (label f = 0; f < poly.nFaces(); ++f) {
            s[poly.owner[f]] += sv[f];
            if (f < poly.nInternalFaces()) s[poly.neighbour[f]] -= sv[f];
        }
        return s;
    };

    // Translation by (0.1, 0.05, 0): every cell keeps its volume; a face
    // normal to x sweeps its area times 0.1.
    PolyMesh moved = poly;
    for (Vec3& x : moved.points) x += Vec3{0.1, 0.05, 0};
    mesh.movePoints(moved, poly.points);
    CHECK(mesh.moving());
    {
        const std::vector<scalar> s = cellSums(mesh);
        for (label c = 0; c < poly.nCells; ++c) CHECK(std::abs(s[c]) < tol(1e-16, 1e-7));
        const std::vector<scalar> sv = mesh.sweptVolumes().toHost();
        const MeshGeometry& g = mesh.hostGeometry();
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const Vec3 S = g.faceAreas[f];
            CHECK_NEAR(sv[f], dot(S, Vec3{0.1, 0.05, 0}), tol(1e-16, 1e-7));
        }
        // V0 holds the volumes before the move.
        const FvMeshView v = mesh.view();
        std::vector<scalar> v0(static_cast<std::size_t>(v.nCells));
        mem::copyBackendToHost(v0.data(), v.V0, sizeof(scalar) * v0.size());
        for (label c = 0; c < v.nCells; ++c) CHECK(v0[c] == V0[c]);
    }

    // Stretch in x by 1.25 from the moved mesh: each cell's swept volumes
    // add up to its new volume minus its old one.
    PolyMesh stretched = moved;
    for (Vec3& x : stretched.points) x.x *= 1.25;
    const std::vector<scalar> before = mesh.hostGeometry().cellVolumes;
    mesh.movePoints(stretched, moved.points);
    {
        const std::vector<scalar> s = cellSums(mesh);
        const std::vector<scalar>& after = mesh.hostGeometry().cellVolumes;
        for (label c = 0; c < poly.nCells; ++c) CHECK_NEAR(s[c], after[c] - before[c], tol(1e-16, 1e-7));
    }

    // A rotation about an oblique axis: volumes kept, closed cells sweep
    // nothing in total.
    PolyMesh turned = poly;
    const Tensor R = rotationAbout(Vec3{0.3, 0.4, 1.0}, scalar(0.2));
    for (Vec3& x : turned.points) x = dot(R, x - Vec3{0.5, 0.3, 0.2}) + Vec3{0.5, 0.3, 0.2};
    FvMesh m2(poly);
    m2.movePoints(turned, poly.points);
    {
        const std::vector<scalar> s = cellSums(m2);
        const std::vector<scalar>& after = m2.hostGeometry().cellVolumes;
        for (label c = 0; c < poly.nCells; ++c) {
            CHECK(std::abs(s[c]) < tol(1e-15, 1e-7));
            CHECK_NEAR(after[c], V0[c], tol(1e-15, 1e-7));
        }
    }
}

static void all() {
    run();
    moving();
}

VELA_TEST_MAIN(all)
