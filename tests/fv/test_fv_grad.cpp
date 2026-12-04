// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/fv/fvc.hpp"

using namespace vela;
using namespace vela::fv;
using vela::test::tol;

namespace {

const Vec3 a{1.5, -2.0, 0.75};
scalar linearPhi(const Vec3& x) { return dot(a, x) + 3; }
Vec3 linearU(const Vec3& x) { return {2 * x.x + x.y, -x.z + 1, 3 * x.y + scalar(0.5) * x.x}; }
// grad(U)_ij = dU_j/dx_i
const Tensor gradU{2, 0, 0.5, 1, 0, 3, 0, -1, 0};

// interiorOnly: leaves out the cells with boundary faces.
void checkScalarGrad(const test::Case& c, GradScheme s, double tolerance, bool interiorOnly = false) {
    volScalarField phi(*c.ctx, "phi", test::cellValues<scalar>(c, linearPhi),
                       test::fixedValueSpecs<scalar>(c, linearPhi));
    const auto g = fvc::grad(phi, s).internalToHost();
    std::vector<char> skip(g.size(), 0);
    if (interiorOnly) {
        for (std::size_t f = c.poly.neighbour.size(); f < c.poly.owner.size(); ++f) skip[c.poly.owner[f]] = 1;
    }
    double err = 0;
    for (std::size_t i = 0; i < g.size(); ++i)
        if (!skip[i]) err = std::max(err, double(mag(g[i] - a)));
    if (!(err < tolerance)) std::printf("  grad err %.3e (tol %.1e)\n", err, tolerance);
    CHECK(err < tolerance);
}

void testLinearExactness() {
    test::Case box(makeBoxMesh(6, 5, 4));
    test::Case dist(test::distortedBox(6, 6, 6, 0.08));
    GradScheme gauss, ls;
    ls.kind = GradScheme::Kind::leastSquares;
    // Gauss linear is exact for linear fields on uniform orthogonal meshes.
    checkScalarGrad(box, gauss, tol(1e-11, 1e-4));
    // Least squares is exact for linear fields on any mesh away from the
    // boundary. On a boundary face it uses OpenFOAM's patch-normal delta
    // n (n.(Cf - C)) with the face-centre value, so boundary cells of a
    // skewed mesh are only close.
    checkScalarGrad(box, ls, tol(1e-11, 1e-4));
    checkScalarGrad(dist, ls, tol(1e-10, 1e-3), true);
    checkScalarGrad(dist, ls, 0.5);
    // Gauss on a skewed mesh is not exact, but close.
    checkScalarGrad(dist, gauss, 0.5);

    // Vector field: grad is a tensor with OpenFOAM index order.
    volVectorField U(*box.ctx, "U", test::cellValues<Vec3>(box, linearU), test::fixedValueSpecs<Vec3>(box, linearU));
    for (GradScheme s : {gauss, ls}) {
        const auto g = fvc::grad(U, s).internalToHost();
        double err = 0;
        for (const Tensor& t : g) err = std::max(err, double(std::sqrt(magSqr(t - gradU))));
        CHECK(err < tol(1e-10, 1e-4));
    }
}

void testBoundaryGradient() {
    // zeroGradient patches: boundary-normal component of grad becomes 0.
    test::Case box(makeBoxMesh(4, 4, 4));
    volScalarField phi(*box.ctx, "phi", test::cellValues<scalar>(box, linearPhi), {});
    const auto g = fvc::grad(phi);
    const auto gb = g.boundaryToHost();
    const auto& geo = box.geo();
    const label nif = box.mesh->nInternalFaces();
    for (std::size_t bf = 0; bf < gb.size(); ++bf) {
        const Vec3 n = geo.faceAreas[nif + bf] / mag(geo.faceAreas[nif + bf]);
        CHECK(std::abs(dot(n, gb[bf])) < tol(1e-10, 1e-4));
    }
}

void testCellLimited() {
    // Step field: limited gradient must not create new extrema when
    // extrapolated to faces.
    test::Case box(makeBoxMesh(10, 1, 1));
    auto step = [](const Vec3& x) -> scalar { return x.x < 0.5 ? 0 : 1; };
    volScalarField phi(*box.ctx, "phi", test::cellValues<scalar>(box, step), test::fixedValueSpecs<scalar>(box, step));
    GradScheme lim;
    lim.cellLimited = true;
    lim.limitCoeff = 1;
    const auto g = fvc::grad(phi, lim).internalToHost();
    const auto v = phi.internalToHost();
    for (label c = 0; c < box.mesh->nCells(); ++c) {
        for (int side = -1; side <= 1; side += 2) {
            const scalar ext = v[c] + g[c].x * scalar(side) * scalar(0.05);
            CHECK(ext >= -1e-12 && ext <= 1 + 1e-12);
        }
    }
    // Linear field: no limiting.
    volScalarField lin(*box.ctx, "lin", test::cellValues<scalar>(box, linearPhi),
                       test::fixedValueSpecs<scalar>(box, linearPhi));
    const auto gl = fvc::grad(lin, lim).internalToHost();
    for (const Vec3& x : gl) CHECK(mag(x - a) < tol(1e-9, 1e-4));
}

void testGradConvergence() {
    // Smooth field on smoothly distorted meshes: Gauss grad error should
    // converge (at least first order in max norm).
    auto f = [](const Vec3& x) -> scalar { return std::sin(2 * x.x) * std::cos(x.y) + x.z * x.z; };
    auto gf = [](const Vec3& x) {
        return Vec3{2 * std::cos(2 * x.x) * std::cos(x.y), -std::sin(2 * x.x) * std::sin(x.y), 2 * x.z};
    };
    double prev = 0;
    for (label n : {8, 16}) {
        test::Case c(test::distortedBox(n, n, n, 0.08));
        volScalarField phi(*c.ctx, "phi", test::cellValues<scalar>(c, f), test::fixedValueSpecs<scalar>(c, f));
        GradScheme ls;
        ls.kind = GradScheme::Kind::leastSquares;
        const auto g = fvc::grad(phi, ls).internalToHost();
        double e = 0, vol = 0;
        for (label i = 0; i < c.mesh->nCells(); ++i) {
            const double V = c.geo().cellVolumes[i];
            e += V * magSqr(g[i] - gf(c.geo().cellCentres[i]));
            vol += V;
        }
        e = std::sqrt(e / vol);
        std::printf("  leastSquares grad n=%d L2 error %.3e\n", n, e);
        if (prev > 0) CHECK(prev / e > 1.8);
        prev = e;
    }
}

void run() {
    testLinearExactness();
    testBoundaryGradient();
    testCellLimited();
    if (test::tol(1, 0) == 1) testGradConvergence();
}

}  // namespace

VELA_TEST_MAIN(run)
