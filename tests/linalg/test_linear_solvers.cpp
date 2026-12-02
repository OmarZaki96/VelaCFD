// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include <cstdio>
#include <random>

#include "linalg/linalg_test_util.hpp"
#include "test_util.hpp"
#include "vela/linalg/gamg.hpp"
#include "vela/linalg/krylov.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/linalg/vector_ops.hpp"

using namespace vela;
using namespace vela::linalg;

namespace {

struct Problem {
    PolyMesh mesh;
    LduAddressing addr;
    LduMatrix A;
    test::HostLdu h;
    std::vector<scalar> xExact, b;
};

std::unique_ptr<Problem> makeProblem(label n, bool dirichlet, scalar conv, scalar aniso = 1) {
    auto p = std::make_unique<Problem>();
    p->mesh = makeBoxMesh(n, n, n);
    p->addr = LduAddressing::fromMesh(p->mesh);
    p->A = LduMatrix(p->addr);
    p->h = test::modelMatrix(p->mesh, dirichlet, conv, aniso);
    p->h.upload(p->A);
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> U(-1, 1);
    p->xExact.resize(p->h.n);
    for (auto& v : p->xExact) v = U(rng);
    if (!dirichlet) {  // make the exact solution zero-mean (null space)
        double m = 0;
        for (auto v : p->xExact) m += v;
        m /= p->h.n;
        for (auto& v : p->xExact) v -= m;
    }
    auto bd = p->h.mul(std::vector<double>(p->xExact.begin(), p->xExact.end()));
    p->b.assign(bd.begin(), bd.end());
    return p;
}

// Solves and returns the max error against the exact solution (after
// removing the mean for singular problems).
double solveAndCheck(Problem& p, SolverControls c, bool singular, SolverPerformance& perf) {
    auto solver = makeSolver(c);
    Array<scalar> x(std::vector<scalar>(p.h.n, 0)), b(p.b);
    perf = solver->solve(p.A, x.span(), b.cspan());
    auto xh = x.toHost();
    double mean = 0, meanEx = 0;
    if (singular) {
        for (label i = 0; i < p.h.n; ++i) {
            mean += xh[i];
            meanEx += p.xExact[i];
        }
        mean /= p.h.n;
        meanEx /= p.h.n;
    }
    double err = 0;
    for (label i = 0; i < p.h.n; ++i) err = std::max(err, std::abs((xh[i] - mean) - (p.xExact[i] - meanEx)));
    std::printf("  %-12s %-9s n=%d  init=%.3e final=%.3e iters=%d err=%.3e\n", c.solver.c_str(),
                c.solver == "GAMG" || c.solver == "smoothSolver" ? c.smoother.c_str() : c.preconditioner.c_str(), p.h.n,
                double(perf.initialResidual), double(perf.finalResidual), perf.nIterations, err);
    return err;
}

void testSymmetric() {
    std::printf("SPD Poisson-like, Dirichlet, z-anisotropy 10:\n");
    auto p = makeProblem(20, true, 0, 10);
    const double errTol = test::tol(1e-6, 2e-2);
    const scalar tol = test::tol(1e-10, 1e-5);
    label itNone = 0, itDIC = 0, itGAMG = 0;
    for (const char* pc : {"none", "diagonal", "DIC", "GAMG"}) {
        SolverControls c;
        c.solver = "PCG";
        c.preconditioner = pc;
        c.tolerance = tol;
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < errTol);
        CHECK(perf.converged);
        if (std::string(pc) == "none") itNone = perf.nIterations;
        if (std::string(pc) == "DIC") itDIC = perf.nIterations;
        if (std::string(pc) == "GAMG") itGAMG = perf.nIterations;
    }
    CHECK(itDIC < itNone);
    CHECK(itGAMG < itDIC);
    {
        SolverControls c;
        c.solver = "GAMG";
        c.tolerance = tol;
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < errTol);
        CHECK(perf.converged);
        CHECK(perf.nIterations < 40);
    }
    {
        SolverControls c;
        c.solver = "smoothSolver";
        c.smoother = "symGaussSeidel";
        c.tolerance = test::tol(1e-6, 1e-4);
        c.maxIter = 5000;
        SolverPerformance perf;
        solveAndCheck(*p, c, false, perf);
        CHECK(perf.converged);
    }
}

void testRelTolAndMaxIter() {
    auto p = makeProblem(12, true, 0);
    SolverControls c;
    c.solver = "PCG";
    c.preconditioner = "DIC";
    c.tolerance = 0;
    c.relTol = 0.01;
    SolverPerformance perf;
    solveAndCheck(*p, c, false, perf);
    CHECK(perf.converged);
    CHECK(perf.finalResidual < 0.01 * perf.initialResidual);
    c.relTol = 0;
    c.maxIter = 3;
    solveAndCheck(*p, c, false, perf);
    CHECK(perf.nIterations == 3);
    CHECK(!perf.converged);
    // Already converged: no iterations.
    c.tolerance = 1e30;
    solveAndCheck(*p, c, false, perf);
    CHECK(perf.nIterations == 0);
}

void testSingularNeumann() {
    std::printf("Singular pure-Neumann (consistent RHS):\n");
    auto p = makeProblem(16, false, 0);
    for (const char* s : {"PCG", "GAMG"}) {
        SolverControls c;
        c.solver = s;
        c.preconditioner = std::string(s) == "PCG" ? "GAMG" : "none";
        c.tolerance = test::tol(1e-9, 1e-5);
        SolverPerformance perf;
        const double err = solveAndCheck(*p, c, true, perf);
        CHECK(perf.converged);
        CHECK(err < test::tol(1e-5, 5e-2));
    }
}

void testAsymmetric() {
    std::printf("Asymmetric convection-diffusion:\n");
    auto p = makeProblem(16, true, 0.6);
    for (const char* pc : {"none", "diagonal", "DILU", "GAMG"}) {
        SolverControls c;
        c.solver = "PBiCGStab";
        c.preconditioner = pc;
        c.tolerance = test::tol(1e-10, 1e-5);
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
    }
    {
        SolverControls c;
        c.solver = "GAMG";
        c.tolerance = test::tol(1e-10, 1e-5);
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
    }
    {
        SolverControls c;
        c.solver = "smoothSolver";
        c.smoother = "GaussSeidel";
        c.tolerance = test::tol(1e-8, 1e-4);
        c.maxIter = 5000;
        SolverPerformance perf;
        solveAndCheck(*p, c, false, perf);
        CHECK(perf.converged);
    }
}

void testGamgHierarchy() {
    auto p = makeProblem(24, true, 0);
    SolverControls c;
    GAMGHierarchy amg(c);
    amg.update(p->A);
    CHECK(amg.nLevels() >= 3);
    // One pairing pass per level: about 2x coarsening.
    for (label l = 1; l < amg.nLevels(); ++l) CHECK(amg.nCells(l) * 3 < amg.nCells(l - 1) * 2);
    CHECK(amg.nCells(amg.nLevels() - 1) <= 1024);
    std::printf("GAMG levels:");
    for (label l = 0; l < amg.nLevels(); ++l) std::printf(" %d", amg.nCells(l));
    std::printf("\n");
}

void run() {
    testSymmetric();
    testRelTolAndMaxIter();
    testSingularNeumann();
    testAsymmetric();
    testGamgHierarchy();
}

}  // namespace

VELA_TEST_MAIN(run)
