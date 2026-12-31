// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Convection: fvm/fvc consistency for every scheme, 1D convection-
// diffusion against the exact solution, boundedness of TVD schemes.
#include <cstdlib>

#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"

using namespace vela;
using namespace vela::fv;
using vela::test::tol;

namespace {

Vec3 velocity(const Vec3& x) {
    return {1 + scalar(0.5) * x.y, scalar(-0.3) + x.x * x.z, scalar(0.2) * std::sin(3 * x.x)};
}
scalar scalarField(const Vec3& x) { return std::sin(2 * x.x) + x.y * x.z + 0.5; }
Vec3 vectorField(const Vec3& x) { return {x.y, std::cos(x.z), x.x * x.x}; }

const char* schemes[] = {"Gauss upwind",
                         "Gauss linear",
                         "Gauss linearUpwind grad(T)",
                         "Gauss LUST grad(T)",
                         "Gauss limitedLinear 1",
                         "Gauss vanLeer",
                         "Gauss MUSCL",
                         "Gauss Minmod",
                         "bounded Gauss upwind",
                         "bounded Gauss limitedLinear 0.5",
                         "Gauss limitedLinearV 1",
                         "Gauss linearUpwindV grad(U)"};

void testConsistency() {
    test::Case c(test::distortedBox(7, 6, 5, 0.1));
    volVectorField U(*c.ctx, "U", test::cellValues<Vec3>(c, velocity), test::fixedValueSpecs<Vec3>(c, velocity));
    const auto phi = fvc::flux(U);
    for (const char* sch : schemes) {
        const DivScheme s = parseDivScheme(sch);
        if (!s.interp.vectorLimiter) {
            volScalarField T(*c.ctx, "T", test::cellValues<scalar>(c, scalarField),
                             test::fixedValueSpecs<scalar>(c, scalarField));
            auto M = fvm::div(phi, T, s);
            const auto lhs = test::applyOperator(M);
            const auto rhs = fvc::div(phi, T, s).internalToHost();
            const double e = test::maxAbs(lhs, rhs);
            if (!(e < tol(1e-9, 1e-2))) std::printf("  scalar %s: %.3e\n", sch, e);
            CHECK(e < tol(1e-9, 1e-2));
        }
        volVectorField V(*c.ctx, "V", test::cellValues<Vec3>(c, vectorField),
                         test::fixedValueSpecs<Vec3>(c, vectorField));
        auto M = fvm::div(phi, V, s);
        const auto lhs = test::applyOperator(M);
        const auto rhs = fvc::div(phi, V, s).internalToHost();
        double e = 0;
        for (std::size_t i = 0; i < lhs.size(); ++i) e = std::max(e, double(mag(lhs[i] - rhs[i])));
        if (!(e < tol(1e-9, 1e-2))) std::printf("  vector %s: %.3e\n", sch, e);
        CHECK(e < tol(1e-9, 1e-2));
    }
    // Discrete divergence of the flux of a linear velocity field is exact
    // on a uniform mesh.
    test::Case box(makeBoxMesh(5, 5, 5));
    auto lin = [](const Vec3& x) { return Vec3{2 * x.x, -x.y, 3 * x.z + x.x}; };
    volVectorField Ul(*box.ctx, "U", test::cellValues<Vec3>(box, lin), test::fixedValueSpecs<Vec3>(box, lin));
    const auto d = fvc::div(fvc::flux(Ul)).internalToHost();
    for (scalar v : d) CHECK_NEAR(v, 4.0, tol(1e-10, 1e-4));
}

// 1D steady convection-diffusion u dT/dx = G d2T/dx2, T(0)=0, T(1)=1.
struct OneD {
    test::Case c;
    std::unique_ptr<volVectorField> U;
    std::unique_ptr<surfaceScalarField> phi;
    explicit OneD(label n)
        : c([n] {
              PolyMesh m = makeBoxMesh(n, 1, 1);
              for (const char* p : {"yMin", "yMax", "zMin", "zMax"}) test::setPatchType(m, p, "empty");
              return m;
          }()) {
        U = std::make_unique<volVectorField>(*c.ctx, "U", Vec3{1, 0, 0}, "fixedValue");
        phi = std::make_unique<surfaceScalarField>(fvc::flux(*U));
    }
};

double solve1D(label n, const char* scheme, double Pe, std::vector<scalar>* out = nullptr) {
    OneD d(n);
    std::vector<PatchFieldSpec<scalar>> specs(d.c.poly.patches.size());
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const std::string& name = d.c.poly.patches[i].name;
        if (name == "xMin") {
            specs[i].type = "fixedValue";
            specs[i].value = {0};
        } else if (name == "xMax") {
            specs[i].type = "fixedValue";
            specs[i].value = {1};
        }
    }
    volScalarField T(*d.c.ctx, "T", std::vector<scalar>(n, 0), specs);
    const DivScheme s = parseDivScheme(scheme);
    linalg::SolverControls ctl;
    ctl.solver = "PBiCGStab";
    ctl.preconditioner = "DILU";
    ctl.tolerance = tol(1e-13, 1e-7);
    for (int it = 0; it < 200; ++it) {  // outer iterations for deferred corrections / limiters
        auto eqn = fvm::div(*d.phi, T, s) - fvm::laplacian(scalar(1 / Pe), T);
        auto perf = eqn.solve(ctl);
        if (std::getenv("VELA_DEBUG")) std::printf("    it %d %s\n", it, perf[0].str().c_str());
        if (perf[0].initialResidual < tol(1e-11, 1e-6)) break;
    }
    const auto v = T.internalToHost();
    if (out) *out = v;
    double e = 0;
    for (label i = 0; i < n; ++i) {
        const double x = d.c.geo().cellCentres[i].x;
        const double ex = (std::exp(Pe * x) - 1) / (std::exp(Pe) - 1);
        e = std::max(e, std::abs(v[i] - ex));
    }
    return e;
}

void testConvectionDiffusion() {
    const double Pe = 5;
    std::printf("1D convection-diffusion, Pe=%g (max error):\n", Pe);
    struct Expect {
        const char* s;
        double minRatio;
    };
    for (Expect e :
         {Expect{"Gauss upwind", 1.5}, Expect{"Gauss linear", 3.5}, Expect{"Gauss linearUpwind grad(T)", 3.0},
          Expect{"Gauss limitedLinear 1", 2.5}, Expect{"Gauss vanLeer", 2.5}}) {
        const double e1 = solve1D(20, e.s, Pe), e2 = solve1D(40, e.s, Pe);
        std::printf("  %-28s n=20 %.3e  n=40 %.3e  ratio %.2f\n", e.s, e1, e2, e1 / e2);
        CHECK(e1 / e2 > e.minRatio);
    }
}

// Convection of a step across a 2D mesh at 45 degrees (classic
// oblique-step test): upwind and TVD schemes stay within [0,1]; outflow
// boundaries use inletOutlet.
void obliqueStep(const char* scheme, double& mn, double& mx) {
    PolyMesh m = makeBoxMesh(24, 24, 1);
    test::setPatchType(m, "zMin", "empty");
    test::setPatchType(m, "zMax", "empty");
    test::Case c(std::move(m));
    volVectorField U(*c.ctx, "U", Vec3{1, 1, 0}, "fixedValue");
    const auto phi = fvc::flux(U);
    std::vector<PatchFieldSpec<scalar>> specs(c.poly.patches.size());
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const Patch& p = c.poly.patches[i];
        if (p.name == "xMin") {
            specs[i].type = "fixedValue";
            for (label k = 0; k < p.size; ++k)
                specs[i].value.push_back(c.geo().faceCentres[p.start + k].y > 0.3 ? 1 : 0);
        } else if (p.name == "yMin") {
            specs[i].type = "fixedValue";
            specs[i].value = {0};
        } else if (p.name == "xMax" || p.name == "yMax") {
            specs[i].type = "inletOutlet";
            specs[i].inletValue = {0};
        }
    }
    volScalarField T(*c.ctx, "T", std::vector<scalar>(c.mesh->nCells(), 0), specs);
    const DivScheme s = parseDivScheme(scheme);
    linalg::SolverControls ctl;
    ctl.solver = "PBiCGStab";
    ctl.preconditioner = "DILU";
    // Each outer iteration only needs a partial solve (as relTol in an
    // OpenFOAM run); the outer loop converges the deferred correction.
    ctl.tolerance = tol(1e-12, 1e-7);
    ctl.relTol = 0.01;
    const int maxIter = std::getenv("VELA_OBLIQUE_ITERS") ? std::atoi(std::getenv("VELA_OBLIQUE_ITERS")) : 100;
    int it = 0;
    double res = 1;
    for (; it < maxIter; ++it) {
        // Small diffusion (cell Peclet ~40) and under-relaxation, as in a
        // steady OpenFOAM run: pure central/TVD convection alone can give a
        // zero diagonal.
        auto eqn = fvm::div(phi, T, s) - fvm::laplacian(scalar(1e-3), T);
        eqn.relax(0.9);
        auto perf = eqn.solve(ctl);
        res = perf[0].initialResidual;
        if (res < tol(1e-9, 1e-5)) break;
    }
    mn = 1e30;
    mx = -1e30;
    for (scalar x : T.internalToHost()) {
        mn = std::min(mn, double(x));
        mx = std::max(mx, double(x));
    }
    if (std::getenv("VELA_DEBUG"))
        std::printf("    %s: %d outer iterations, residual %.2e, range [%g, %g]\n", scheme, it, res, mn, mx);
}

void testBoundedness() {
    for (const char* s : {"Gauss upwind", "Gauss limitedLinear 1", "Gauss vanLeer", "Gauss MUSCL", "Gauss Minmod"}) {
        double mn, mx;
        obliqueStep(s, mn, mx);
        // TVD iterations stall at small residuals (limiter switching, as in
        // OpenFOAM), so allow tiny excursions; linear overshoots by ~10%.
        if (!(mn > -5e-3 && mx < 1 + 5e-3)) std::printf("  %s: range [%g, %g]\n", s, mn, mx);
        CHECK(mn > -5e-3);
        CHECK(mx < 1 + 5e-3);
    }
    // Linear (central) differencing oscillates on the same problem.
    double mn, mx;
    obliqueStep("Gauss linear", mn, mx);
    CHECK(mn < -2e-2 || mx > 1 + 2e-2);
}

// OpenFOAM refuses PCG (a solver for symmetric matrices) for an equation
// with a convection term; a symmetric (laplacian) one still solves.
void testSymmetricSolverRefused() {
    OneD d(10);
    std::vector<PatchFieldSpec<scalar>> specs(d.c.poly.patches.size());
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const std::string& name = d.c.poly.patches[i].name;
        if (name == "xMin" || name == "xMax") {
            specs[i].type = "fixedValue";
            specs[i].value = {name == "xMax" ? scalar(1) : scalar(0)};
        }
    }
    volScalarField T(*d.c.ctx, "T", std::vector<scalar>(10, 0), specs);
    linalg::SolverControls ctl;
    ctl.solver = "PCG";
    ctl.preconditioner = "DIC";
    ctl.tolerance = tol(1e-13, 1e-7);
    bool refused = false;
    try {
        auto eqn = fvm::div(*d.phi, T, parseDivScheme("Gauss upwind")) - fvm::laplacian(scalar(1), T);
        eqn.solve(ctl);
    } catch (const io::UnsupportedError&) {
        refused = true;
    }
    CHECK(refused);
    auto lap = fvm::laplacian(scalar(1), T);
    const auto perf = lap.solve(ctl);
    CHECK(perf[0].finalResidual < tol(1e-12, 1e-6));
}

// From the v2412 overset rotatingSquare tutorial: both cells of a face have
// magSqr(U) = 1, and the upwind cell's gradient projected on d cancels to
// round-off, whose sign then picks limitedLinear's limiter (0 or 1). With each
// product rounded on its own the device gets the host's (and OpenFOAM's)
// value; a fused multiply-add gives -2.5e-17 and the other limiter.
void testRoundedProjection() {
    if (sizeof(scalar) != sizeof(double)) return;
    const Vec3 d{-9.7354585577162298e-05, 0.0002302652485007212, 1.7347234759768071e-18};
    const Vec3 g{-3682.6331105852269, -1556.9923062560522, 1.3234889800848457e-15};
    Array<scalar> out(1);
    Span<scalar> o = out.span();
    parallel_for(1, VELA_LAMBDA(label) { o[0] = dotRounded(d, g); });
    CHECK(out.toHost()[0] == scalar(2.2958874039497827e-33));
    CHECK(dotRounded(d, g) == scalar(2.2958874039497827e-33));
}

void run() {
    testRoundedProjection();
    testSymmetricSolverRefused();
    testConsistency();
    testBoundedness();
    if (test::tol(1, 0) == 1) testConvectionDiffusion();
}

}  // namespace

VELA_TEST_MAIN(run)
