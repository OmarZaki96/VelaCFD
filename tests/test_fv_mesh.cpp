// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Uploads a mesh to the backend and runs a Gauss-linear gradient kernel using
// the cell-gather addressing. For a linear field on a uniform mesh the result
// must be exact, which exercises owner/neighbour, Sf, weights, V and the
// cellFaces CSR end to end on the active backend.
#include <vector>

#include "test_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/mesh/box_mesh.hpp"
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

VELA_TEST_MAIN(run)
