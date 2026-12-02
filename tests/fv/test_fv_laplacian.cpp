// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Laplacian: consistency of fvm/fvc, manufactured-solution convergence on
// orthogonal and non-orthogonal meshes, Neumann/Robin boundaries, flux
// conservation.
#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"

using namespace vela;
using namespace vela::fv;
using vela::test::tol;

namespace {

scalar exact(const Vec3& x) {
    return std::sin(test::pi * x.x) * std::sin(test::pi * x.y) * std::cos(0.5 * test::pi * x.z) + x.x;
}
scalar source(const Vec3& x) {
    const double p2 = test::pi * test::pi;
    return scalar(-(2 * p2 + 0.25 * p2) * std::sin(test::pi * x.x) * std::sin(test::pi * x.y) *
                  std::cos(0.5 * test::pi * x.z));
}

linalg::SolverControls tightPCG() {
    linalg::SolverControls c;
    c.solver = "PCG";
    c.preconditioner = "GAMG";
    c.tolerance = tol(1e-12, 1e-6);
    c.maxIter = 2000;
    return c;
}

// Solves laplacian(phi) = f with fixedValue boundaries; returns L2 error.
double solvePoisson(const test::Case& c, const LaplacianScheme& s, label nNonOrthCorr, const GradScheme& gs = {}) {
    volScalarField phi(*c.ctx, "phi", std::vector<scalar>(c.mesh->nCells(), 0),
                       test::fixedValueSpecs<scalar>(c, exact));
    Array<scalar> f(test::cellValues<scalar>(c, source));
    for (label k = 0; k <= nNonOrthCorr; ++k) {
        auto eqn = fvm::laplacian(scalar(1), phi, s, gs) == f;
        auto perf = eqn.solve(tightPCG());
        CHECK(perf.at(0).converged);
    }
    return test::l2Error(c, phi.internalToHost(), test::cellValues<scalar>(c, exact));
}

void testConvergence() {
    LaplacianScheme corrected = parseLaplacianScheme("Gauss linear corrected");
    LaplacianScheme uncorrected = parseLaplacianScheme("Gauss linear uncorrected");
    std::printf("Poisson convergence (L2 error):\n");
    // Orthogonal: second order.
    double e1 = solvePoisson(test::Case(makeBoxMesh(8, 8, 8)), corrected, 0);
    double e2 = solvePoisson(test::Case(makeBoxMesh(16, 16, 16)), corrected, 0);
    std::printf("  box       n=8 %.3e  n=16 %.3e  ratio %.2f\n", e1, e2, e1 / e2);
    CHECK(e1 / e2 > 3.5);
    // Non-orthogonal, corrected with a few correctors: ~second order and
    // much better than uncorrected.
    double d1 = solvePoisson(test::Case(test::distortedBox(8, 8, 8, 0.1)), corrected, 3);
    double d2 = solvePoisson(test::Case(test::distortedBox(16, 16, 16, 0.1)), corrected, 3);
    double u2 = solvePoisson(test::Case(test::distortedBox(16, 16, 16, 0.1)), uncorrected, 0);
    std::printf("  distorted n=8 %.3e  n=16 %.3e  ratio %.2f  (uncorrected n=16 %.3e)\n", d1, d2, d1 / d2, u2);
    CHECK(d1 / d2 > 3.0);
    CHECK(d2 < 0.5 * u2);
}

void testOperatorConsistency() {
    // fvm::laplacian applied to a field equals fvc::laplacian of that field
    // (same scheme, same boundary treatment, incl. non-orthogonal correction).
    test::Case c(test::distortedBox(6, 7, 5, 0.12));
    for (const char* sch : {"Gauss linear corrected", "Gauss linear uncorrected", "Gauss linear limited corrected 0.5",
                            "Gauss linear orthogonal"}) {
        LaplacianScheme s = parseLaplacianScheme(sch);
        volScalarField phi(*c.ctx, "phi", test::cellValues<scalar>(c, exact), test::fixedValueSpecs<scalar>(c, exact));
        auto M = fvm::laplacian(scalar(2.5), phi, s);
        const auto lhs = test::applyOperator(M);
        const auto rhs = fvc::laplacian(scalar(2.5), phi, s).internalToHost();
        CHECK(test::maxAbs(lhs, rhs) < tol(1e-9, 1e-2) * (1 + test::maxAbs(rhs, std::vector<scalar>(rhs.size(), 0))));
    }
    // Vector field, face gamma.
    volVectorField U(*c.ctx, "U", test::cellValues<Vec3>(c, [](const Vec3& x) { return Vec3{x.y * x.y, x.x, x.z}; }),
                     test::fixedValueSpecs<Vec3>(c, [](const Vec3& x) { return Vec3{x.y * x.y, x.x, x.z}; }));
    surfaceScalarField nu(*c.ctx, "nu", scalar(0.3));
    auto M = fvm::laplacian(nu, U);
    const auto lhs = test::applyOperator(M);
    const auto rhs = fvc::laplacian(nu, U).internalToHost();
    double err = 0;
    for (std::size_t i = 0; i < lhs.size(); ++i) err = std::max(err, double(mag(lhs[i] - rhs[i])));
    CHECK(err < tol(1e-9, 1e-2));
}

void testNeumannAndConservation() {
    // laplacian(phi) = 1 in a unit box with fixedGradient g on xMax,
    // fixedValue 0 on xMin, zeroGradient elsewhere: total boundary flux
    // equals the volume integral of the source.
    test::Case c(test::distortedBox(10, 6, 6, 0.08));
    std::vector<PatchFieldSpec<scalar>> specs(c.poly.patches.size());
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const std::string& n = c.poly.patches[i].name;
        if (n == "xMin") {
            specs[i].type = "fixedValue";
            specs[i].value = {0};
        } else if (n == "xMax") {
            specs[i].type = "fixedGradient";
            specs[i].gradient = {-0.25};
        } else
            specs[i].type = "zeroGradient";
    }
    volScalarField phi(*c.ctx, "phi", std::vector<scalar>(c.mesh->nCells(), 0), specs);
    Array<scalar> one(std::vector<scalar>(c.mesh->nCells(), 1));
    LaplacianScheme s = parseLaplacianScheme("Gauss linear corrected");
    for (int k = 0; k < 4; ++k) {
        auto eqn = fvm::laplacian(scalar(1), phi, s) == one;
        eqn.solve(tightPCG());
    }
    auto eqn = fvm::laplacian(scalar(1), phi, s) == one;
    const auto flux = eqn.flux().toHost();
    double total = 0;
    for (label f = c.mesh->nInternalFaces(); f < c.mesh->nFaces(); ++f) total += flux[f];
    // Integral of the source over the unit box = 1 (outward flux of grad phi).
    CHECK_NEAR(total, 1.0, tol(1e-6, 1e-3));
    // Flux through xMax equals the prescribed gradient times its area.
    double xmax = 0;
    for (const Patch& p : c.poly.patches)
        if (p.name == "xMax")
            for (label i = 0; i < p.size; ++i) xmax += flux[p.start + i];
    CHECK_NEAR(xmax, -0.25, tol(1e-9, 1e-4));
}

void testPureNeumannReference() {
    // All-zeroGradient pressure-like problem with a compatible source,
    // pinned by setReference.
    test::Case c(makeBoxMesh(8, 8, 8));
    volScalarField p(*c.ctx, "p", scalar(0));
    CHECK(p.needReference());
    std::vector<scalar> src(c.mesh->nCells());
    double mean = 0;
    for (label i = 0; i < c.mesh->nCells(); ++i) {
        const Vec3& x = c.geo().cellCentres[i];
        src[i] = std::cos(test::pi * x.x);
        mean += src[i];
    }
    mean /= src.size();
    for (auto& v : src) v -= scalar(mean);
    Array<scalar> f(src);
    auto eqn = fvm::laplacian(scalar(1), p) == f;
    eqn.setReference(0, 0);
    auto perf = eqn.solve(tightPCG());
    CHECK(perf.at(0).converged);
    CHECK(std::abs(p.internalToHost()[0]) < 1e-2);
}

void run() {
    testOperatorConsistency();
    testNeumannAndConservation();
    testPureNeumannReference();
    if (test::tol(1, 0) == 1) testConvergence();  // double precision only
}

}  // namespace

VELA_TEST_MAIN(run)
