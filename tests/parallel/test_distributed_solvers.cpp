// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Linear solvers with reductions over processes (mpirun -np 2). Each rank
// holds an uncoupled block of a block-diagonal system, so the solve is
// global only through the residual norms and dot products:
//  - with the same block on every rank, the global norms are exact
//    multiples of the serial ones, so the distributed solve must reproduce
//    the serial solve bit for bit;
//  - with different blocks, every rank must report the same residuals and
//    iteration counts, and each block must be solved to the tolerance.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "linalg/linalg_test_util.hpp"
#include "test_util.hpp"
#include "vela/core/distributed.hpp"
#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/parallel/comm.hpp"

using namespace vela;
using namespace vela::linalg;

namespace {

struct Problem {
    PolyMesh mesh;
    LduAddressing addr;
    LduMatrix A;
    test::HostLdu h;
    std::vector<scalar> b;
};

std::unique_ptr<Problem> makeProblem(label nx, scalar conv) {
    auto p = std::make_unique<Problem>();
    p->mesh = makeBoxMesh(nx, 5, 4);
    p->addr = LduAddressing::fromMesh(p->mesh);
    p->A = LduMatrix(p->addr);
    p->h = test::modelMatrix(p->mesh, true, conv, 3);
    p->h.upload(p->A);
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<double> xe(static_cast<std::size_t>(p->h.n));
    for (auto& v : xe) v = U(rng);
    const auto bd = p->h.mul(xe);
    p->b.assign(bd.begin(), bd.end());
    return p;
}

SolverControls controls(const std::string& solver, const std::string& pre) {
    SolverControls c;
    c.solver = solver;
    c.preconditioner = pre;
    c.smoother = pre;
    c.tolerance = 1e-10;
    c.relTol = 0;
    c.maxIter = 2000;
    return c;
}

struct Result {
    SolverPerformance perf;
    std::vector<scalar> x;
};

Result solve(Problem& p, const SolverControls& c) {
    auto s = makeSolver(c);
    Array<scalar> x(std::vector<scalar>(static_cast<std::size_t>(p.h.n), 0)), b(p.b);
    Result r;
    r.perf = s->solve(p.A, x.span(), b.cspan());
    r.x = x.toHost();
    return r;
}

// Residual of the own block, relative to |b|.
double ownResidual(const Problem& p, const std::vector<scalar>& x) {
    const auto ax = p.h.mul(std::vector<double>(x.begin(), x.end()));
    double r = 0, nb = 0;
    for (std::size_t i = 0; i < ax.size(); ++i) {
        r += std::abs(ax[i] - p.b[i]);
        nb += std::abs(p.b[i]);
    }
    return r / nb;
}

void sameBlocks(const SolverControls& c, scalar conv) {
    auto p = makeProblem(8, conv);
    // Serial reference: switch the global sums off for this solve.
    const dist::SumHook hook = dist::sumHook();
    dist::sumHook() = nullptr;
    const Result serial0 = solve(*p, c);
    const Result serial = solve(*p, c);
    CHECK(serial0.x == serial.x);  // repeated solves are bit-identical
    dist::sumHook() = hook;
    const Result d = solve(*p, c);
    CHECK(d.perf.nIterations == serial.perf.nIterations);
    CHECK(d.perf.initialResidual == serial.perf.initialResidual);
    CHECK(d.perf.finalResidual == serial.perf.finalResidual);
    CHECK(d.x == serial.x);
    if (parallel::master())
        std::printf("  same blocks %-12s %-15s iters %d (serial %d) final %.3e\n", c.solver.c_str(),
                    c.preconditioner.c_str(), d.perf.nIterations, serial.perf.nIterations,
                    double(d.perf.finalResidual));
}

void differentBlocks(const SolverControls& c, scalar conv) {
    auto p = makeProblem(6 + 3 * parallel::myRank(), conv);
    const Result d = solve(*p, c);
    // Same decisions on every rank.
    scalar v[3] = {d.perf.initialResidual, d.perf.finalResidual, scalar(d.perf.nIterations)};
    scalar mx[3] = {v[0], v[1], v[2]};
    parallel::max(mx, 3);
    for (int k = 0; k < 3; ++k) CHECK(mx[k] == v[k]);
    CHECK(d.perf.converged);
    CHECK(ownResidual(*p, d.x) < test::tol(1e-7, 1e-3));
    if (parallel::master())
        std::printf("  different blocks %-12s %-15s iters %d final %.3e\n", c.solver.c_str(), c.preconditioner.c_str(),
                    d.perf.nIterations, double(d.perf.finalResidual));
}

}  // namespace

int main(int argc, char** argv) {
    // GAMG fuses its small levels only in serial runs; switch fusing off so
    // the serial reference takes the same path as the distributed solve.
    setenv("VELA_GAMG_FUSE_CELLS", "0", 1);
    parallel::init(argc, argv, true);
    mem::selectDevice(parallel::localRank());  // one GPU per rank
    const bool sp = test::tol(1, 0) == 0;      // single precision: looser tolerances
    std::vector<std::pair<SolverControls, scalar>> cases = {
        {controls("PCG", "DIC"), 0},
        {controls("PCG", "none"), 0},
        {controls("PBiCGStab", "DILU"), scalar(0.3)},
        {controls("smoothSolver", "symGaussSeidel"), scalar(0.3)},
        {controls("smoothSolver", "GaussSeidel"), 0},
        {controls("GAMG", "GaussSeidel"), 0},
        {controls("PCG", "GAMG"), 0},
    };
    for (auto& [c, conv] : cases) {
        if (sp) c.tolerance = 1e-5;
        sameBlocks(c, conv);
        differentBlocks(c, conv);
    }
    const long long fails = parallel::sum(static_cast<long long>(vela::test::failures()));
    if (parallel::master()) std::printf("%s\n", fails ? "FAILED" : "passed");
    parallel::finalize();
    return fails ? 1 : 0;
}
