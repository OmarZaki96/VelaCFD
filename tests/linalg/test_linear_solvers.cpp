// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "linalg/linalg_test_util.hpp"
#include "test_util.hpp"
#include "vela/linalg/gamg.hpp"
#include "vela/linalg/krylov.hpp"
#include "vela/linalg/preconditioners.hpp"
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

// Rows pinned by a 1e15 boundary coefficient (a motion diffusivity of
// 1/SMALL at a patch) next to ordinary ones: the coarsest GAMG level then
// has diagonals 15 orders of magnitude apart, which must not be taken for a
// singular (pure Neumann) matrix and shifted (the shift wrecks the
// correction of a negative definite matrix).
void testGamgBadlyScaled() {
    std::printf("GAMG on a badly scaled SPD matrix:\n");
    auto p = makeProblem(16, true, 0);
    for (label c = 0; c < p->h.n / 4; ++c) p->h.diag[c] += scalar(1e15);
    // Negative definite, as fvm::laplacian assembles it.
    for (auto* v : {&p->h.diag, &p->h.upper, &p->h.lower})
        for (auto& a : *v) a = -a;
    // A smooth solution, which only the coarse levels can correct.
    std::fill(p->xExact.begin(), p->xExact.end(), scalar(1));
    p->h.upload(p->A);
    auto bd = p->h.mul(std::vector<double>(p->xExact.begin(), p->xExact.end()));
    p->b.assign(bd.begin(), bd.end());
    for (int sweeps : {1, 30}) {
        SolverControls c;
        c.solver = "GAMG";
        c.smoother = "GaussSeidel";
        c.tolerance = 0;
        c.maxIter = sweeps;
        SolverPerformance perf;
        const double err = solveAndCheck(*p, c, false, perf);
        // (The shifted coarsest level left 2.6e-3 after one cycle.)
        CHECK(err < (sweeps == 1 ? test::tol(1e-8, 1e-3) : test::tol(1e-12, 1e-4)));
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

// The fused single-block tail of the V-cycle computes what the per-level
// kernels compute.
void testGamgFused() {
    for (bool symmetric : {false, true}) {
        auto p = makeProblem(24, false, symmetric ? 0 : 0.3);
        SolverControls c;
        // By default the level-dependent sweeps apply to fused levels only;
        // set explicitly, both paths run the same sweeps.
        c.postSweepsLevelMultiplier = 1;
        GAMGHierarchy fused(c), plain(c);
        fused.update(p->A);
        plain.update(p->A);
        CHECK(fused.fusedStart() < fused.nLevels() - 1);
        CHECK(fused.nCells(fused.fusedStart()) <= 4096);
        plain.disableFusion();
        Array<scalar> b(p->b), x1(p->h.n), x2(p->h.n);
        fused.vcycle(x1.span(), b.cspan(), symmetric);
        plain.vcycle(x2.span(), b.cspan(), symmetric);
        auto h1 = x1.toHost(), h2 = x2.toHost();
        double diff = 0, mag = 0;
        for (label i = 0; i < p->h.n; ++i) {
            diff = std::max(diff, std::abs(double(h1[i] - h2[i])));
            mag = std::max(mag, std::abs(double(h2[i])));
        }
        std::printf("fused vs per-level V-cycle (%s): max diff %.3g of %.3g\n", symmetric ? "symmetric" : "scaled",
                    diff, mag);
        CHECK(mag > 0);
        CHECK(diff <= test::tol(1e-9, 1e-3) * mag);
    }
    // Coarsest inverse on the device (<= 256 cells) and on the host.
    for (label coarsest : {200, 600}) {
        auto p = makeProblem(16, false, 0);
        SolverControls c;
        c.solver = "GAMG";
        c.nCellsInCoarsestLevel = coarsest;
        c.tolerance = test::tol(1e-10, 1e-5);
        c.maxIter = 200;
        SolverPerformance perf;
        const double err = solveAndCheck(*p, c, true, perf);
        std::printf("GAMG, coarsest level <= %d cells: %d cycles, error %.3g\n", coarsest, perf.nIterations, err);
        CHECK(perf.converged);
        CHECK(err < test::tol(1e-6, 1e-2));
    }
}

// mixedPrecision: single-precision V-cycles inside the double-precision
// GAMG iteration and PCG still reach tight tolerances, with about the same
// number of cycles.
void testGamgMixedPrecision() {
    for (bool asym : {false, true}) {
        for (const char* solver : {"GAMG", "PCG"}) {
            if (asym && std::string(solver) == "PCG") continue;
            // Pure Neumann (singular) Poisson, or Dirichlet convection-diffusion.
            auto p = asym ? makeProblem(16, true, 0.6) : makeProblem(24, false, 0);
            SolverControls c;
            c.solver = solver;
            if (std::string(solver) == "PCG") c.preconditioner = "GAMG";
            c.tolerance = test::tol(1e-10, 1e-5);
            c.maxIter = 200;
            SolverPerformance dbl, mixed;
            const double e1 = solveAndCheck(*p, c, !asym, dbl);
            c.mixedPrecision = true;
            const double e2 = solveAndCheck(*p, c, !asym, mixed);
            std::printf("%s%s: %d cycles (double) vs %d (mixed), error %.3g vs %.3g\n", solver,
                        asym ? " asymmetric" : "", dbl.nIterations, mixed.nIterations, e1, e2);
            CHECK(mixed.converged);
            CHECK(e2 < test::tol(1e-6, 1e-2));
            CHECK(mixed.nIterations <= dbl.nIterations + 2);
        }
    }
}

// Face-area agglomeration weights (faceAreaPair) and coefficient weights
// (algebraicPair) both converge; uniform face areas on a box mesh.
void testGamgAgglomerator() {
    auto p = makeProblem(16, true, 0);
    p->addr.setFaceAreas(std::vector<scalar>(p->addr.nFaces(), scalar(1)));
    for (const char* agg : {"faceAreaPair", "algebraicPair"}) {
        SolverControls c;
        c.solver = "GAMG";
        c.agglomerator = agg;
        c.tolerance = test::tol(1e-10, 1e-5);
        c.maxIter = 200;
        SolverPerformance perf;
        const double e = solveAndCheck(*p, c, false, perf);
        std::printf("%s: %d cycles\n", agg, perf.nIterations);
        CHECK(perf.converged);
        CHECK(e < test::tol(1e-6, 1e-2));
    }
}

// solveComponents gives exactly the results of separate solves.
// GAMG also when its first component needs no iterations (zero system) and
// with mixed-precision cycles.
void testSolveComponents() {
    struct Case {
        const char* solver;
        const char* smoother;
        bool mixed, zeroFirst;
    };
    for (const Case& cs :
         {Case{"smoothSolver", "GaussSeidel", false, false}, Case{"smoothSolver", "symGaussSeidel", false, false},
          Case{"smoothSolver", "Jacobi", false, false}, Case{"GAMG", "GaussSeidel", false, false},
          Case{"GAMG", "GaussSeidel", false, true}, Case{"GAMG", "GaussSeidel", true, false}}) {
        const char* smoother = cs.smoother;
        auto p = makeProblem(12, true, 0.4);
        SolverControls c;
        c.solver = cs.solver;
        c.smoother = smoother;
        c.mixedPrecision = cs.mixed;
        c.tolerance = test::tol(1e-7, 1e-4);
        c.relTol = 0.01;
        c.maxIter = 60;
        const label n = p->h.n;
        std::vector<std::vector<scalar>> diags, bs, x0;
        const std::vector<scalar> d0(p->h.diag.begin(), p->h.diag.end());
        for (int k = 0; k < 3; ++k) {
            std::vector<scalar> d(d0), b(p->b), x(n);
            for (label i = 0; i < n; ++i) {
                d[i] *= 1 + 0.1 * k + 0.01 * (i % 7);
                b[i] *= 1 - 0.3 * k;
                x[i] = 0.01 * k * (i % 5);
                if (cs.zeroFirst && k == 0) b[i] = 0;
            }
            diags.push_back(d);
            bs.push_back(b);
            x0.push_back(x);
        }
        // Separate solves
        std::vector<std::vector<scalar>> xSep;
        std::vector<SolverPerformance> pSep;
        {
            auto solver = makeSolver(c);
            for (int k = 0; k < 3; ++k) {
                Array<scalar> d(diags[k]), b(bs[k]), x(x0[k]);
                copy(p->A.diag(), d.cspan());
                pSep.push_back(solver->solve(p->A, x.span(), b.cspan()));
                xSep.push_back(x.toHost());
            }
        }
        auto solver = makeSolver(c);
        std::vector<Array<scalar>> D, B, X;
        std::vector<Span<const scalar>> dsp, bsp;
        std::vector<Span<scalar>> xsp;
        for (int k = 0; k < 3; ++k) {
            D.emplace_back(diags[k]);
            B.emplace_back(bs[k]);
            X.emplace_back(x0[k]);
        }
        for (int k = 0; k < 3; ++k) {
            dsp.push_back(D[k].cspan());
            bsp.push_back(B[k].cspan());
            xsp.push_back(X[k].span());
        }
        auto pJoint = solver->solveComponents(p->A, dsp, xsp, bsp);
        CHECK(pJoint.size() == 3);
        for (int k = 0; k < 3; ++k) {
            CHECK(pJoint[k].nIterations == pSep[k].nIterations);
            CHECK(std::abs(double(pJoint[k].initialResidual - pSep[k].initialResidual)) <=
                  test::tol(1e-12, 1e-5) * std::abs(double(pSep[k].initialResidual)));
            CHECK(std::abs(double(pJoint[k].finalResidual - pSep[k].finalResidual)) <=
                  test::tol(1e-12, 1e-5) * std::abs(double(pSep[k].initialResidual)));
            auto xh = X[k].toHost();
            double diff = 0;
            for (label i = 0; i < n; ++i) diff = std::max(diff, std::abs(double(xh[i] - xSep[k][i])));
            CHECK(diff <= test::tol(1e-13, 1e-5));
        }
        std::printf("solveComponents (%s %s%s%s): iterations %d %d %d\n", cs.solver, smoother, cs.mixed ? " mixed" : "",
                    cs.zeroFirst ? " zero first" : "", pJoint[0].nIterations, pJoint[1].nIterations,
                    pJoint[2].nIterations);
    }
}

// krylovAcceleration: PCG preconditioned by GAMG on symmetric matrices
// (fewer iterations than GAMG alone), GAMG on asymmetric ones.
void testKrylovAcceleration() {
    std::printf("GAMG with krylovAcceleration:\n");
    auto p = makeProblem(20, true, 0, 10);
    label itGamg = 0;
    for (label nV : {0, 1, 2}) {
        SolverControls c;
        c.solver = "GAMG";
        c.smoother = "GaussSeidel";
        c.tolerance = test::tol(1e-10, 1e-5);
        c.krylovAcceleration = nV > 0;
        c.nVcycles = std::max<label>(nV, 1);
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
        CHECK(perf.solverName == (nV > 0 ? "GAMGPCG" : "GAMG"));
        if (nV == 0) itGamg = perf.nIterations;
        if (nV == 1) CHECK(perf.nIterations < itGamg);
    }
    auto q = makeProblem(16, true, 0.6);
    SolverControls c;
    c.solver = "GAMG";
    c.tolerance = test::tol(1e-10, 1e-5);
    c.krylovAcceleration = true;
    SolverPerformance perf;
    CHECK(solveAndCheck(*q, c, false, perf) < test::tol(1e-6, 2e-2));
    CHECK(perf.converged && perf.solverName == "GAMG");
}

// solverSelection auto: krylovAcceleration and magnitude face weights from
// their cell thresholds on, symmetric GAMG systems only.
void testAutoSelection() {
    std::printf("solverSelection auto:\n");
    SolverControls c;
    c.solver = "GAMG";
    c.autoKrylovMinCells = 100;
    c.autoWeightsMinCells = 1000;
    c.autoKrylovOneVcycle = true;
    c.autoKrylovSingleSweeps = true;
    std::string changed;
    SolverControls f = autoSelectedControls(c, 99, true, &changed);
    CHECK(!f.krylovAcceleration && f.faceAreaWeights == "directional" && changed.empty());
    f = autoSelectedControls(c, 100, true, &changed);
    CHECK(f.krylovAcceleration && f.nVcycles == 1 && f.krylovSingleSweeps && f.faceAreaWeights == "directional");
    CHECK(changed == "krylovAcceleration");
    f = autoSelectedControls(c, 1000, true, &changed);
    CHECK(f.krylovAcceleration && f.faceAreaWeights == "magnitude");
    CHECK(f.autoKrylovMinCells == 0 && f.autoWeightsMinCells == 0);
    f = autoSelectedControls(c, 1000, false, &changed);
    CHECK(!f.krylovAcceleration && f.faceAreaWeights == "directional");
    // Loose solves (SIMPLE's relTol 0.1) keep GAMG alone.
    c.relTol = 0.1;
    f = autoSelectedControls(c, 1000, true, &changed);
    CHECK(!f.krylovAcceleration && f.faceAreaWeights == "magnitude" && changed == "faceAreaWeights magnitude");
    c.relTol = 0;
    // Through makeSolver: the 400-cell problem switches at 100 cells, not at 1000.
    auto p = makeProblem(20, true, 0, 10);
    c.tolerance = test::tol(1e-10, 1e-5);
    for (label minCells : {label(100), label(100000)}) {
        c.autoKrylovMinCells = minCells;
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged && perf.solverName == (minCells == 100 ? "GAMGPCG" : "GAMG"));
    }
    auto q = makeProblem(16, true, 0.6);
    c.autoKrylovMinCells = 1;
    SolverPerformance perf;
    CHECK(solveAndCheck(*q, c, false, perf) < test::tol(1e-6, 2e-2));
    CHECK(perf.converged && perf.solverName == "GAMG");
}

// GAMG DIC smoothers (block DIC, see dicSweep): the block schedule orders
// every cell after its in-block lower neighbours; DICGaussSeidel needs
// fewer V-cycles than GaussSeidel, and DIC alone, the symmetric cycle of a
// GAMG preconditioner and mixed precision converge.
void testGamgDic() {
    std::printf("GAMG DIC smoothers:\n");
    auto p = makeProblem(20, true, 0, 10);
    for (label B : {1, 7, 1024, 100000}) {
        const BlockSchedule& bs = p->addr.blockSchedule(B);
        const auto cells = bs.cells.toHost();
        const auto waveStart = bs.waveStart.toHost();
        const auto blockWaves = bs.blockWaves.toHost();
        CHECK(static_cast<label>(blockWaves.size()) == bs.nBlocks + 1);
        std::vector<label> waveOf(p->h.n, -1);
        for (label j = 0; j < bs.nBlocks; ++j) {
            for (label w = blockWaves[j]; w < blockWaves[j + 1]; ++w) {
                for (label q = waveStart[w]; q < waveStart[w + 1]; ++q) {
                    CHECK(cells[q] / B == j && waveOf[cells[q]] == -1);
                    waveOf[cells[q]] = w;
                }
            }
        }
        const auto& ro = p->addr.hostRowOffsets();
        const auto& rc = p->addr.hostRowCols();
        bool ordered = true;
        for (label c = 0; c < p->h.n; ++c) {
            if (waveOf[c] < 0) ordered = false;
            for (label k = ro[c]; k < ro[c + 1]; ++k) {
                if (rc[k] < c && rc[k] / B == c / B && waveOf[rc[k]] >= waveOf[c]) ordered = false;
            }
        }
        CHECK(ordered);
    }
    label itGS = 0, itDGS = 0;
    for (const char* sm : {"GaussSeidel", "DICGaussSeidel", "DIC"}) {
        for (bool mixed : {false, true}) {
            SolverControls c;
            c.solver = "GAMG";
            c.smoother = sm;
            c.mixedPrecision = mixed;
            c.tolerance = test::tol(1e-10, 1e-5);
            c.maxIter = 200;
            SolverPerformance perf;
            CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
            CHECK(perf.converged);
            if (!mixed && std::string(sm) == "GaussSeidel") itGS = perf.nIterations;
            if (!mixed && std::string(sm) == "DICGaussSeidel") itDGS = perf.nIterations;
        }
        SolverControls c;
        c.solver = "PCG";
        c.preconditioner = "GAMG";
        c.smoother = sm;
        c.tolerance = test::tol(1e-10, 1e-5);
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
    }
    CHECK(itDGS < itGS);
}

// GAMG locality order (VELA_GAMG_LOCAL_ORDER) on a matrix whose cell
// numbering is shuffled: the numbering counts as scattered there and not
// on the box mesh's own numbering, the ordered block schedule is valid,
// and the solve needs fewer cycles than with blocks of cell numbers.
void testGamgLocalOrder() {
    std::printf("GAMG locality order:\n");
    auto p = makeProblem(20, true, 0, 10);
    const label n = p->h.n;
    std::vector<label> perm(n);
    for (label c = 0; c < n; ++c) perm[c] = c;
    std::shuffle(perm.begin(), perm.end(), std::mt19937(11));
    Problem q;
    q.h.n = n;
    q.h.diag.resize(n);
    for (label c = 0; c < n; ++c) q.h.diag[perm[c]] = p->h.diag[c];
    for (std::size_t f = 0; f < p->h.l.size(); ++f) {
        const label a = perm[p->h.l[f]], b = perm[p->h.u[f]];
        q.h.l.push_back(std::min(a, b));
        q.h.u.push_back(std::max(a, b));
        q.h.upper.push_back(a < b ? p->h.upper[f] : p->h.lower[f]);
        q.h.lower.push_back(a < b ? p->h.lower[f] : p->h.upper[f]);
    }
    q.addr = LduAddressing(n, q.h.l, q.h.u);
    q.A = LduMatrix(q.addr);
    q.h.upload(q.A);
    q.xExact.resize(n);
    for (label c = 0; c < n; ++c) q.xExact[perm[c]] = p->xExact[c];
    auto bd = q.h.mul(std::vector<double>(q.xExact.begin(), q.xExact.end()));
    q.b.assign(bd.begin(), bd.end());

    CHECK(!p->addr.numberingScattered());
    CHECK(q.addr.numberingScattered());
    const auto& cm = q.addr.cuthillMcKeeOrder();
    std::vector<label> rank(n, -1);
    for (label k = 0; k < n; ++k) rank[cm[k]] = k;
    CHECK(std::find(rank.begin(), rank.end(), -1) == rank.end());
    const label B = 256;
    const BlockSchedule& bs = q.addr.blockSchedule(B, true);
    CHECK(bs.localOrder && bs.nBlocks == (n + B - 1) / B);
    const auto cells = bs.cells.toHost();
    const auto waveStart = bs.waveStart.toHost();
    const auto blockWaves = bs.blockWaves.toHost();
    std::vector<label> waveOf(n, -1);
    for (label j = 0; j < bs.nBlocks; ++j) {
        for (label w = blockWaves[j]; w < blockWaves[j + 1]; ++w) {
            for (label k = waveStart[w]; k < waveStart[w + 1]; ++k) {
                CHECK(rank[cells[k]] / B == j && waveOf[cells[k]] == -1);
                waveOf[cells[k]] = w;
            }
        }
    }
    const auto& ro = q.addr.hostRowOffsets();
    const auto& rc = q.addr.hostRowCols();
    bool ordered = true;
    for (label c = 0; c < n; ++c) {
        for (label k = ro[c]; k < ro[c + 1]; ++k) {
            const label d = rc[k];
            if (rank[d] < rank[c] && rank[d] / B == rank[c] / B && waveOf[d] >= waveOf[c]) ordered = false;
        }
    }
    CHECK(ordered);

    label its[3] = {0, 0, 0};
    for (int mode = 0; mode < 3; ++mode) {
        setenv("VELA_GAMG_LOCAL_ORDER", mode == 0 ? "0" : (mode == 1 ? "1" : "2"), 1);
        SolverControls c;
        c.solver = "GAMG";
        c.smoother = "DIC";
        c.tolerance = test::tol(1e-10, 1e-5);
        c.maxIter = 500;
        SolverPerformance perf;
        CHECK(solveAndCheck(q, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
        its[mode] = perf.nIterations;
        // The guard leaves a well-numbered matrix alone.
        if (mode == 1) {
            SolverPerformance a, b;
            solveAndCheck(*p, c, false, a);
            setenv("VELA_GAMG_LOCAL_ORDER", "0", 1);
            solveAndCheck(*p, c, false, b);
            CHECK(a.nIterations == b.nIterations && a.finalResidual == b.finalResidual);
        }
    }
    unsetenv("VELA_GAMG_LOCAL_ORDER");
    CHECK(its[2] <= its[1]);
#if !defined(VELA_ENABLE_CUDA)
    CHECK(its[1] < its[0]);  // CPU builds: DIC blocks of 1024 cells
#endif
}

// GAMG solvers with the same hierarchy settings share one hierarchy on
// one addressing (GAMGHierarchy::shared): a second solver on another matrix
// of the same structure in between changes nothing in the first one's
// results.
void testGamgSharedHierarchy() {
    std::printf("GAMG shared hierarchy:\n");
    auto p = makeProblem(16, true, 0, 10);
    test::HostLdu h2 = p->h;
    for (auto& v : h2.diag) v *= 3;
    for (auto& v : h2.upper) v *= 2;
    for (auto& v : h2.lower) v *= 2;
    LduMatrix A2(p->addr);
    h2.upload(A2);
    SolverControls c;
    c.solver = "GAMG";
    c.smoother = "DIC";
    c.tolerance = test::tol(1e-10, 1e-5);
    c.sequentialFallback = false;  // the bare GAMGSolver, not the divergence fallback wrapper
    auto run = [&](LinearSolver& s, const LduMatrix& A) {
        Array<scalar> x(std::vector<scalar>(p->h.n, 0)), b(p->b);
        const SolverPerformance perf = s.solve(A, x.span(), b.cspan());
        CHECK(perf.converged);
        return x.toHost();
    };
    auto fresh = makeSolver(c);
    const auto ref = run(*fresh, p->A);
    auto s1 = makeSolver(c);
    SolverControls c2 = c;
    c2.relTol = 0.01;  // another tolerance: still the same hierarchy
    auto s2 = makeSolver(c2);
    run(*s1, p->A);
    run(*s2, A2);
    const auto again = run(*s1, p->A);
    CHECK(again == ref);
    auto* g1 = dynamic_cast<GAMGSolver*>(s1.get());
    auto* g2 = dynamic_cast<GAMGSolver*>(s2.get());
    CHECK(g1 && g2 && &g1->hierarchy() == &g2->hierarchy());
    SolverControls c3 = c;
    c3.smoother = "GaussSeidel";  // other settings: its own hierarchy
    auto s3 = makeSolver(c3);
    run(*s3, p->A);
    auto* g3 = dynamic_cast<GAMGSolver*>(s3.get());
    CHECK(g3 && &g3->hierarchy() != &g1->hierarchy());
}

// OpenFOAM's natural-order DIC/DILU (sequentialDIC/DILU) and the fallback
// to them when a multicolour DIC/DILU solve stops at maxIter.
void testSequentialFallback() {
    std::printf("sequential DIC/DILU and the stalled-solve fallback:\n");
    auto p = makeProblem(16, true, 0, 10);
    const scalar tol = test::tol(1e-10, 1e-5);
    auto run = [&](const char* solver, const char* pc, label maxIter, SolverPerformance& perf) {
        SolverControls c;
        c.solver = solver;
        c.preconditioner = pc;
        c.tolerance = tol;
        c.maxIter = maxIter;
        return solveAndCheck(*p, c, false, perf);
    };
    SolverPerformance mc, seq, out;
    CHECK(run("PCG", "DIC", 1000, mc) < test::tol(1e-6, 2e-2));
    CHECK(run("PCG", "sequentialDIC", 1000, seq) < test::tol(1e-6, 2e-2));
    CHECK(mc.converged && seq.converged);
    std::printf("  PCG iterations: multicolour DIC %d, sequential DIC %d\n", int(mc.nIterations), int(seq.nIterations));
    CHECK(seq.nIterations < mc.nIterations);
    // A multicolour solve capped below its need is repeated sequentially and
    // converges; the reported name stays the requested solver's.
    CHECK(run("PCG", "DIC", seq.nIterations, out) < test::tol(1e-6, 2e-2));
    CHECK(out.converged);
    CHECK(out.nIterations == seq.nIterations);
    CHECK(out.solverName == mc.solverName);
    setenv("VELA_DIC_SEQUENTIAL_FALLBACK", "0", 1);
    run("PCG", "DIC", seq.nIterations, out);
    CHECK(!out.converged);
    unsetenv("VELA_DIC_SEQUENTIAL_FALLBACK");
    // GAMG (multicolour Gauss-Seidel smoothing) that diverges is repeated by
    // PCG (symmetric) or PBiCGStab (asymmetric) with the sequential
    // factorisation, under the same controls. A weakened diagonal makes the
    // Gauss-Seidel cycle diverge. A capped GAMG solve that still reduces the
    // residual stays GAMG (fixed cycle counts are deliberate).
    auto weakDiag = [](label n, scalar conv) {
        auto q = makeProblem(n, true, conv);
        for (auto& d : q->h.diag) d *= scalar(0.55);
        q->h.upload(q->A);
        auto bd = q->h.mul(std::vector<double>(q->xExact.begin(), q->xExact.end()));
        q->b.assign(bd.begin(), bd.end());
        return q;
    };
    auto gamgRun = [&](Problem& prob, const char* solver, const char* pc, label maxIter, SolverPerformance& perf) {
        SolverControls c;
        c.solver = solver;
        if (std::string(solver) == "GAMG") {
            c.smoother = "GaussSeidel";
        } else {
            c.preconditioner = pc;
        }
        c.tolerance = tol;
        c.maxIter = maxIter;
        return solveAndCheck(prob, c, false, perf);
    };
    SolverPerformance g, k;
    for (scalar conv : {scalar(0), scalar(0.5)}) {
        auto w = weakDiag(10, conv);
        const char* kry = conv > 0 ? "PBiCGStab" : "PCG";
        const char* seqPc = conv > 0 ? "sequentialDILU" : "sequentialDIC";
        setenv("VELA_DIC_SEQUENTIAL_FALLBACK", "0", 1);
        gamgRun(*w, "GAMG", "", 40, g);
        unsetenv("VELA_DIC_SEQUENTIAL_FALLBACK");
        std::printf("  weakened diagonal (conv %g): GAMG alone final %.3e from %.3e\n", double(conv),
                    double(g.finalResidual), double(g.initialResidual));
        CHECK(!(g.finalResidual <= g.initialResidual));
        const double eg = gamgRun(*w, "GAMG", "", 40, g);
        const double ek = gamgRun(*w, kry, seqPc, 40, k);
        CHECK(eg == ek);
        CHECK(g.nIterations == k.nIterations && g.solverName == "GAMG");
    }
    const double e2 = gamgRun(*p, "GAMG", "", 2, g);
    CHECK(g.nIterations == 2 && e2 > tol);
    // Asymmetric: PBiCGStab with sequential DILU.
    auto a = makeProblem(12, true, 0.5);
    SolverControls c;
    c.solver = "PBiCGStab";
    c.preconditioner = "sequentialDILU";
    c.tolerance = tol;
    SolverPerformance perf;
    CHECK(solveAndCheck(*a, c, false, perf) < test::tol(1e-6, 2e-2));
    CHECK(perf.converged);
}

// VELA_NATURAL_DIC (CPU builds): OpenFOAM's natural-order DIC/DILU. On a
// structured box the multicolour order is red-black, which needs more PCG
// iterations; on a chain the natural factorisation is exact.
void testNaturalDIC() {
#if !defined(VELA_ENABLE_CUDA)
    std::printf("Natural-order DIC/DILU:\n");
    {
        // 1-D chain: no fill-in, so M = A and one application solves A w = r.
        const label n = 12;
        std::vector<label> l, u;
        for (label c = 0; c + 1 < n; ++c) {
            l.push_back(c);
            u.push_back(c + 1);
        }
        LduAddressing addr(n, l, u);
        LduMatrix A(addr);
        test::HostLdu h;
        h.n = n;
        h.l = l;
        h.u = u;
        h.upper.assign(n - 1, -1.0);
        h.lower.assign(n - 1, -1.5);
        h.diag.assign(n, 3.0);
        h.upload(A);
        NaturalDILUPreconditioner P;
        P.update(A);
        std::vector<double> r(n);
        for (label c = 0; c < n; ++c) r[c] = 1.0 + 0.1 * c;
        Array<scalar> w(n), rr(std::vector<scalar>(r.begin(), r.end()));
        P.precondition(w.span(), rr.cspan());
        const std::vector<scalar> wh = w.toHost();
        const std::vector<double> Aw = h.mul(std::vector<double>(wh.begin(), wh.end()));
        CHECK(test::maxAbsDiff(Aw, std::vector<scalar>(r.begin(), r.end())) < test::tol(1e-12, 1e-5));
    }
    auto p = makeProblem(16, true, 0, 10);
    label it[2] = {0, 0};
    for (int natural = 0; natural < 2; ++natural) {
        if (natural) setenv("VELA_NATURAL_DIC", "1", 1);
        SolverControls c;
        c.solver = "PCG";
        c.preconditioner = "DIC";
        c.tolerance = 1e-10;
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < 1e-6);
        CHECK(perf.converged);
        it[natural] = perf.nIterations;
        setenv("VELA_NATURAL_DIC", "0", 1);
    }
    std::printf("  PCG DIC iterations: multicolour %ld, natural %ld\n", long(it[0]), long(it[1]));
    CHECK(it[1] < it[0]);
    auto q = makeProblem(16, true, 0.6);
    setenv("VELA_NATURAL_DIC", "1", 1);
    SolverControls c;
    c.solver = "PBiCGStab";
    c.preconditioner = "DILU";
    c.tolerance = 1e-10;
    SolverPerformance perf;
    CHECK(solveAndCheck(*q, c, false, perf) < 1e-6);
    CHECK(perf.converged);
    setenv("VELA_NATURAL_DIC", "0", 1);
    // smoothSolver Gauss-Seidel sweeps in natural order (same switch).
    for (const char* sm : {"symGaussSeidel", "GaussSeidel"}) {
        label gs[2] = {0, 0};
        for (int natural = 0; natural < 2; ++natural) {
            if (natural) setenv("VELA_NATURAL_DIC", "1", 1);
            SolverControls g;
            g.solver = "smoothSolver";
            g.smoother = sm;
            g.tolerance = test::tol(1e-8, 1e-5);
            g.maxIter = 5000;
            SolverPerformance gp;
            CHECK(solveAndCheck(*q, g, false, gp) < test::tol(1e-4, 0.1));
            CHECK(gp.converged);
            gs[natural] = gp.nIterations;
            setenv("VELA_NATURAL_DIC", "0", 1);
        }
        std::printf("  smoothSolver %s sweeps: multicolour %ld, natural %ld\n", sm, long(gs[0]), long(gs[1]));
        CHECK(gs[1] < gs[0]);
    }
#endif
}

// VELA_NATURAL_DIC_BLOCKS (CPU): natural order inside contiguous index
// ranges (LduAddressing::blockColoring BlockMode::ranges). One range is the
// serial natural order; more ranges drop the faces between them and still
// beat the cell colouring on a structured box.
void testRangeBlockDIC() {
#if !defined(VELA_ENABLE_CUDA)
    std::printf("Index-range block DIC:\n");
    auto p = makeProblem(16, true, 0, 10);
    const char* modes[] = {nullptr, "n1", "n4", "threads"};
    label it[4] = {0, 0, 0, 0};
    for (int m = 0; m < 4; ++m) {
        setenv("VELA_NATURAL_DIC", "1", 1);
        if (modes[m]) setenv("VELA_NATURAL_DIC_BLOCKS", modes[m], 1);
        SolverControls c;
        c.solver = "PCG";
        c.preconditioner = "DIC";
        c.tolerance = 1e-10;
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < 1e-6);
        CHECK(perf.converged);
        it[m] = perf.nIterations;
        unsetenv("VELA_NATURAL_DIC_BLOCKS");
        unsetenv("VELA_NATURAL_DIC");
    }
    std::printf("  PCG DIC iterations: natural %ld, 1 range %ld, 4 ranges %ld, per thread %ld\n", long(it[0]),
                long(it[1]), long(it[2]), long(it[3]));
    CHECK(it[1] == it[0]);
    // Every face lies in exactly one range, or between two (left out).
    const BlockColoring& bc = p->addr.blockColoring(4, BlockMode::ranges);
    CHECK(bc.mode == BlockMode::ranges && bc.nBlocks == 4 && bc.nColors == 1);
    const std::vector<label> start = bc.blockStart.toHost();
    CHECK(start.front() == 0 && start.back() == p->h.n);
    std::size_t inside = 0;
    for (std::size_t f = 0; f < p->h.l.size(); ++f) {
        label b = 0;
        while (p->h.l[f] >= start[b + 1]) ++b;
        if (p->h.u[f] < start[b + 1]) ++inside;
    }
    CHECK(bc.hostBlockFaces.size() == inside);
    for (label b = 0; b < 4; ++b)
        for (label k = bc.hostBlockFaceStart[b]; k + 1 < bc.hostBlockFaceStart[b + 1]; ++k)
            CHECK(bc.hostBlockFaces[k] < bc.hostBlockFaces[k + 1]);
    // Its own cache: asking for compact blocks keeps the ranges.
    (void)p->addr.blockColoring(64);
    CHECK(&p->addr.blockColoring(4, BlockMode::ranges) == &bc);
#endif
}

// VELA_BLOCK_DIC=<n> (every backend): block multicolour DIC/DILU. On a
// structured box it needs fewer PCG iterations than the cell colouring.
void testBlockDIC() {
    std::printf("Block multicolour DIC/DILU:\n");
    auto p = makeProblem(16, true, 0, 10);
    label it[2] = {0, 0};
    // Compared with the cell colouring, not the CPU's natural-order default.
    setenv("VELA_NATURAL_DIC", "0", 1);
    for (int block = 0; block < 2; ++block) {
        if (block) setenv("VELA_BLOCK_DIC", "64", 1);
        SolverControls c;
        c.solver = "PCG";
        c.preconditioner = "DIC";
        c.tolerance = test::tol(1e-10, 1e-5);
        SolverPerformance perf;
        CHECK(solveAndCheck(*p, c, false, perf) < test::tol(1e-6, 2e-2));
        CHECK(perf.converged);
        it[block] = perf.nIterations;
        unsetenv("VELA_BLOCK_DIC");
    }
    unsetenv("VELA_NATURAL_DIC");
    std::printf("  PCG DIC iterations: multicolour %ld, block %ld\n", long(it[0]), long(it[1]));
    CHECK(it[1] < it[0]);
    const BlockColoring& bc = p->addr.blockColoring(64);
    CHECK(bc.blockStart.toHost().back() == p->h.n);
    auto q = makeProblem(16, true, 0.6);
    setenv("VELA_BLOCK_DIC", "64", 1);
    SolverControls c;
    c.solver = "PBiCGStab";
    c.preconditioner = "DILU";
    c.tolerance = test::tol(1e-10, 1e-5);
    SolverPerformance perf;
    CHECK(solveAndCheck(*q, c, false, perf) < test::tol(1e-6, 2e-2));
    CHECK(perf.converged);
    unsetenv("VELA_BLOCK_DIC");
}

void run() {
    // CPU builds smooth in OpenFOAM's natural order by default; the tests
    // below run the multicolour order unless they ask for natural order.
    unsetenv("VELA_NATURAL_DIC");
    unsetenv("VELA_NATURAL_DIC_CELLS");
#if defined(VELA_ENABLE_CUDA)
    CHECK(!naturalDICRequested(1000));
#else
    // Natural order below 25k cells only, unless VELA_NATURAL_DIC forces one.
    CHECK(naturalDICRequested(1000));
    CHECK(naturalDICRequested(24999));
    CHECK(!naturalDICRequested(25000));
    setenv("VELA_NATURAL_DIC", "1", 1);
    CHECK(naturalDICRequested(1000000));
    CHECK(naturalDICForced());
#endif
    setenv("VELA_NATURAL_DIC", "0", 1);
    CHECK(!naturalDICRequested(1000));
    CHECK(!naturalDICForced());
    // DIC smoothers are off by default on GPUs; test them on every backend.
    setenv("VELA_GAMG_DIC", "1", 0);
    testGamgDic();
    testGamgLocalOrder();
    testGamgSharedHierarchy();
    testSymmetric();
    testKrylovAcceleration();
    testAutoSelection();
    testRelTolAndMaxIter();
    testSequentialFallback();
    testSingularNeumann();
    testGamgBadlyScaled();
    testAsymmetric();
    testGamgHierarchy();
    testGamgFused();
    testGamgMixedPrecision();
    testGamgAgglomerator();
    testSolveComponents();
    testNaturalDIC();
    testRangeBlockDIC();
    testBlockDIC();
}

}  // namespace

VELA_TEST_MAIN(run)
