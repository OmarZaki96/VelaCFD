// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Scheme parsing, boundary conditions, ddt, relaxation, A/H
// decomposition and 2D (empty) handling.
#include <stdexcept>

#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"

using namespace vela;
using namespace vela::fv;
using vela::test::tol;

namespace {

void testSchemeParsing() {
    auto d = parseDivScheme("bounded Gauss linearUpwind grad(U)");
    CHECK(d.bounded && d.interp.kind == Interp::linearUpwind && d.interp.gradName == "grad(U)");
    d = parseDivScheme("Gauss limitedLinearV 1");
    CHECK(d.interp.kind == Interp::limitedLinear && d.interp.vectorLimiter && d.interp.coeff == 1);
    d = parseDivScheme("Gauss limitedLinear01 1;");
    CHECK(d.interp.kind == Interp::limitedLinear && !d.interp.vectorLimiter);
    CHECK(parseDivScheme("Gauss LUST grad(U)").interp.kind == Interp::LUST);
    auto g = parseGradScheme("cellLimited Gauss linear 0.5");
    CHECK(g.cellLimited && g.kind == GradScheme::Kind::gaussLinear && g.limitCoeff == scalar(0.5));
    CHECK(parseGradScheme("leastSquares").kind == GradScheme::Kind::leastSquares);
    auto l = parseLaplacianScheme("Gauss linear limited corrected 0.33");
    CHECK(l.snGrad.kind == SnGradScheme::Kind::limited && std::abs(l.snGrad.limitCoeff - 0.33) < 1e-6);
    CHECK(parseLaplacianScheme("Gauss linear limited 1").snGrad.kind == SnGradScheme::Kind::corrected);
    CHECK(parseDdtScheme("backward").kind == DdtScheme::Kind::backward);
    CHECK(parseDdtScheme("steadyState").kind == DdtScheme::Kind::steadyState);
    bool threw = false;
    try {
        parseDivScheme("Gauss QUICKish");
    } catch (const std::runtime_error&) {
        threw = true;
    }
    CHECK(threw);
}

void testBoundaryConditions() {
    test::Case c(makeBoxMesh(4, 3, 2));
    const label nif = c.mesh->nInternalFaces();
    auto patch = [&](const std::string& n) -> const Patch& {
        for (const Patch& p : c.poly.patches)
            if (p.name == n) return p;
        throw std::runtime_error("no patch");
    };
    std::vector<PatchFieldSpec<scalar>> specs(c.poly.patches.size());
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const std::string& n = c.poly.patches[i].name;
        if (n == "xMin") {
            specs[i].type = "fixedValue";
            specs[i].value = {2};
        } else if (n == "xMax") {
            specs[i].type = "fixedGradient";
            specs[i].gradient = {4};
        } else if (n == "yMin") {
            specs[i].type = "inletOutlet";
            specs[i].inletValue = {7};
        } else if (n == "yMax") {
            specs[i].type = "mixed";
            specs[i].refValue = {1};
            specs[i].refGradient = {0};
            specs[i].valueFraction = {0.5};
        }
    }
    volScalarField T(*c.ctx, "T", std::vector<scalar>(c.mesh->nCells(), 3), specs);
    auto b = T.boundaryToHost();
    const double dx = 0.25;  // cell size in x; boundary distance dx/2
    for (label i = 0; i < patch("xMin").size; ++i) CHECK_NEAR(b[patch("xMin").start - nif + i], 2, 1e-12);
    for (label i = 0; i < patch("xMax").size; ++i)
        CHECK_NEAR(b[patch("xMax").start - nif + i], 3 + 4 * dx / 2, tol(1e-12, 1e-5));
    for (label i = 0; i < patch("yMax").size; ++i)
        CHECK_NEAR(b[patch("yMax").start - nif + i], 0.5 * 1 + 0.5 * 3, tol(1e-12, 1e-5));
    // inletOutlet: before any flux it is fixed at inletValue.
    for (label i = 0; i < patch("yMin").size; ++i) CHECK_NEAR(b[patch("yMin").start - nif + i], 7, 1e-12);
    // Outflow through yMin (flux > 0 out of the domain) -> zeroGradient.
    volVectorField U(*c.ctx, "U", Vec3{0, -1, 0}, "fixedValue");
    const auto phi = fvc::flux(U);
    PatchUpdateArgs args;
    args.phiBoundary = phi.boundaryData();
    T.updateCoeffs(args);
    T.correctBoundaryConditions();
    b = T.boundaryToHost();
    for (label i = 0; i < patch("yMin").size; ++i) CHECK_NEAR(b[patch("yMin").start - nif + i], 3, 1e-12);

    // Symmetry plane for vectors removes the normal component.
    PolyMesh m = makeBoxMesh(3, 3, 3);
    test::setPatchType(m, "zMax", "symmetryPlane");
    test::Case cs(std::move(m));
    volVectorField V(*cs.ctx, "V", Vec3{1, 2, 3}, "fixedValue");
    const auto vb = V.boundaryToHost();
    for (const Patch& p : cs.poly.patches) {
        if (p.name != "zMax") continue;
        CHECK(V.patchField(cs.ctx->patchIndex("zMax")).type() == "symmetryPlane");
        for (label i = 0; i < p.size; ++i) {
            const Vec3 v = vb[p.start - cs.mesh->nInternalFaces() + i];
            CHECK_NEAR(v.x, 1, 1e-12);
            CHECK_NEAR(v.y, 2, 1e-12);
            CHECK_NEAR(v.z, 0, 1e-12);
        }
    }
    bool threw = false;
    try {
        PatchFieldSpec<scalar> s;
        s.type = "noSuchBC";
        makePatchField<scalar>(*c.ctx, 0, s);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    CHECK(threw);
}

void testDdt() {
    // dT/dt = -k T, T(0) = 1, integrated to t = 1.
    test::Case c(makeBoxMesh(2, 2, 2));
    const scalar k = 2;
    linalg::SolverControls ctl;
    ctl.solver = "PBiCGStab";
    ctl.preconditioner = "diagonal";
    ctl.tolerance = tol(1e-14, 1e-7);
    auto run = [&](const char* scheme, label nSteps) {
        volScalarField T(*c.ctx, "T", scalar(1));
        const scalar dt = scalar(1) / nSteps;
        const DdtScheme s = parseDdtScheme(scheme);
        for (label n = 0; n < nSteps; ++n) {
            T.storeOldTime();
            auto eqn = fvm::ddt(T, dt, s, dt) + fvm::Sp(k, T);
            eqn.solve(ctl);
        }
        return std::abs(double(T.internalToHost()[0]) - std::exp(-double(k)));
    };
    const double e1 = run("Euler", 20), e2 = run("Euler", 40);
    const double b1 = run("backward", 20), b2 = run("backward", 40);
    std::printf("ddt: Euler %.3e -> %.3e (%.2f), backward %.3e -> %.3e (%.2f)\n", e1, e2, e1 / e2, b1, b2, b1 / b2);
    CHECK(e1 / e2 > 1.8 && e1 / e2 < 2.2);
    CHECK(b1 / b2 > 3.2);
    CHECK(b2 < e2);
}

void testRelaxAndAH() {
    // A momentum-like equation: div(phi,U) - laplacian(nu,U) == s, on an
    // orthogonal mesh (no deferred non-orthogonal correction, so the
    // assembled system does not depend on the current U).
    test::Case c(makeBoxMesh(6, 5, 4));
    auto f = [](const Vec3& x) { return Vec3{x.y * (1 - x.y), scalar(0.1) * x.x, 0}; };
    volVectorField Uc(*c.ctx, "Uc", test::cellValues<Vec3>(c, f), test::fixedValueSpecs<Vec3>(c, f));
    const auto phi = fvc::flux(Uc);
    volVectorField U(*c.ctx, "U", test::cellValues<Vec3>(c, f), test::fixedValueSpecs<Vec3>(c, f));
    Array<Vec3> s(std::vector<Vec3>(c.mesh->nCells(), Vec3{1, 0.5, 0.25}));
    const DivScheme ds = parseDivScheme("Gauss upwind");
    linalg::SolverControls ctl;
    ctl.solver = "PBiCGStab";
    ctl.preconditioner = "DILU";
    ctl.tolerance = tol(1e-13, 1e-7);
    {
        auto eqn = (fvm::div(phi, U, ds) - fvm::laplacian(scalar(0.1), U)) == s;
        for (auto& p : eqn.solve(ctl)) CHECK(p.converged);
    }
    const auto Usol = U.internalToHost();
    // At the solution, relaxing and re-solving changes nothing.
    {
        auto eqn = (fvm::div(phi, U, ds) - fvm::laplacian(scalar(0.1), U)) == s;
        eqn.relax(0.5);
        eqn.solve(ctl);
        const auto U2 = U.internalToHost();
        double e = 0;
        for (std::size_t i = 0; i < U2.size(); ++i) e = std::max(e, double(mag(U2[i] - Usol[i])));
        CHECK(e < tol(1e-9, 1e-3));
    }
    // psi = H/A at the solution.
    {
        auto eqn = (fvm::div(phi, U, ds) - fvm::laplacian(scalar(0.1), U)) == s;
        const auto A = eqn.A().toHost();
        const auto H = eqn.H().toHost();
        double e = 0;
        for (std::size_t i = 0; i < H.size(); ++i) e = std::max(e, double(mag(H[i] / A[i] - Usol[i])));
        CHECK(e < tol(1e-9, 1e-3));
        for (scalar a : A) CHECK(a > 0);
    }
}

void testTwoD() {
    // 2D Poisson on an nz=1 mesh with empty front/back: matches the 3D
    // result on a mesh that is uniform in z with zeroGradient front/back,
    // and vector equations skip the z component.
    PolyMesh m = makeBoxMesh(12, 10, 1);
    test::setPatchType(m, "zMin", "empty");
    test::setPatchType(m, "zMax", "empty");
    test::Case c(std::move(m));
    CHECK(c.ctx->solveDirection(0) && c.ctx->solveDirection(1) && !c.ctx->solveDirection(2));
    auto ex = [](const Vec3& x) -> scalar { return 2 * x.x - 3 * x.y + 1; };  // harmonic
    volScalarField T(*c.ctx, "T", std::vector<scalar>(c.mesh->nCells(), 0), test::fixedValueSpecs<scalar>(c, ex));
    linalg::SolverControls ctl;
    ctl.solver = "PCG";
    ctl.preconditioner = "DIC";
    ctl.tolerance = tol(1e-13, 1e-7);
    auto eqn = fvm::laplacian(scalar(1), T);
    eqn.solve(ctl);
    // Linear fields are reproduced exactly (incl. fixedValue boundaries).
    CHECK(test::maxAbs(T.internalToHost(), test::cellValues<scalar>(c, ex)) < tol(1e-9, 1e-4));

    volVectorField U(*c.ctx, "U", Vec3{0, 0, 5}, "fixedValue");
    auto ue = fvm::laplacian(scalar(1), U);
    const auto perfs = ue.solve(ctl);
    CHECK(perfs.size() == 2);
    for (const Vec3& u : U.internalToHost()) CHECK_NEAR(u.z, 5, 1e-12);
}

void run() {
    testSchemeParsing();
    testBoundaryConditions();
    testDdt();
    testRelaxAndAH();
    testTwoD();
}

}  // namespace

VELA_TEST_MAIN(run)
