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
// GAMG is the exception to bit-for-bit: decomposed runs solve the coarsest
// level iteratively over all processes instead of inverting it.
// A coupled problem (a grid split between the processes, joined by halo
// columns through a ProcessorHalo) checks the solvers across processor
// boundaries, including GAMG's coarsened halo.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <utility>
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
#include "vela/parallel/processor_patches.hpp"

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
    CHECK(d.perf.initialResidual == serial.perf.initialResidual);
    if (c.solver == "GAMG" || c.preconditioner == "GAMG") {
        CHECK(d.perf.converged);
        CHECK(std::abs(d.perf.nIterations - serial.perf.nIterations) <= 2);
        CHECK(ownResidual(*p, d.x) < test::tol(1e-7, 1e-3));
    } else {
        CHECK(d.perf.nIterations == serial.perf.nIterations);
        CHECK(d.perf.finalResidual == serial.perf.finalResidual);
        CHECK(d.x == serial.x);
    }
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

// Grid of (2 m) x ny cells with a 5-point Laplacian plus a diagonal shift,
// split into column blocks of m per process (2 processes) and coupled by
// one processor face per row. The exact solution is known.
void coupledGrid(const SolverControls& c) {
    const int me = parallel::myRank(), other = 1 - me;
    const label m = 40, ny = 30, n = m * ny;
    auto cell = [&](label i, label j) { return j * m + i; };
    std::vector<label> lo, up;
    for (label j = 0; j < ny; ++j) {
        for (label i = 0; i < m; ++i) {
            if (i + 1 < m) lo.push_back(cell(i, j)), up.push_back(cell(i + 1, j));
            if (j + 1 < ny) lo.push_back(cell(i, j)), up.push_back(cell(i, j + 1));
        }
    }
    const label nf = static_cast<label>(lo.size());
    // Processor faces: the column next to the other process.
    const label edge = me == 0 ? m - 1 : 0;
    InterfaceAddressing ifc;
    ifc.nCoeffs = ny;
    std::vector<label> faceCells;
    for (label j = 0; j < ny; ++j) {
        ifc.coeff.push_back(j);
        ifc.row.push_back(cell(edge, j));
        ifc.col.push_back(n + j);
        faceCells.push_back(cell(edge, j));
    }
    LduAddressing addr(n, lo, up, ifc);
    parallel::ProcessorPatch pp;
    pp.patchi = 0;
    pp.neighbProcNo = other;
    pp.start = 0;
    pp.size = ny;
    pp.ghostStart = 0;
    auto halo =
        std::make_shared<const parallel::ProcessorHalo>(std::vector<parallel::ProcessorPatch>{pp}, faceCells, n);
    addr.setHaloExchange(parallel::makeLduHalo(halo, 0));
    LduMatrix A(addr);
    std::vector<scalar> diag(n, scalar(0.05)), upper(nf + ny, scalar(-1));
    for (label f = 0; f < nf; ++f) {
        diag[lo[f]] += 1;
        diag[up[f]] += 1;
    }
    for (label j = 0; j < ny; ++j) diag[cell(edge, j)] += 1;
    mem::copyHostToBackend(A.diag().data(), diag.data(), sizeof(scalar) * n);
    mem::copyHostToBackend(A.upper().data(), upper.data(), sizeof(scalar) * upper.size());

    // Exact solution: a smooth global field; b = A xe on the global grid.
    auto xe = [&](label gi, label j) { return std::sin(0.3 * gi) + std::cos(0.5 * j) + 0.01 * gi * j; };
    std::vector<scalar> b(n), xEx(n);
    for (label j = 0; j < ny; ++j) {
        for (label i = 0; i < m; ++i) {
            const label gi = me * m + i;
            const label Nx = 2 * m;
            double s = 0.05 * xe(gi, j);
            const label nb[4][2] = {{gi - 1, j}, {gi + 1, j}, {gi, j - 1}, {gi, j + 1}};
            for (const auto& q : nb) {
                if (q[0] < 0 || q[0] >= Nx || q[1] < 0 || q[1] >= ny) continue;
                s += xe(gi, j) - xe(q[0], q[1]);
            }
            b[cell(i, j)] = static_cast<scalar>(s);
            xEx[cell(i, j)] = static_cast<scalar>(xe(gi, j));
        }
    }
    auto solver = makeSolver(c);
    Array<scalar> x(std::vector<scalar>(n, 0)), bd(b);
    const SolverPerformance perf = solver->solve(A, x.span(), bd.cspan());
    const std::vector<scalar> xs = x.toHost();
    double err = 0;
    for (label k = 0; k < n; ++k) err = std::max(err, std::abs(double(xs[k] - xEx[k])));
    err = parallel::max(static_cast<scalar>(err));
    CHECK(perf.converged);
    CHECK(err < test::tol(1e-6, 1e-2));
    scalar it = scalar(perf.nIterations), itMax = parallel::max(it);
    CHECK(it == itMax);
    if (parallel::master())
        std::printf("  coupled grid %-12s %-15s iters %d max error %.2e\n", c.solver.c_str(), c.preconditioner.c_str(),
                    perf.nIterations, err);
}

}  // namespace

int main(int argc, char** argv) {
    // GAMG fuses its small levels only in serial runs; switch fusing off so
    // the serial reference takes the same path as the distributed solve.
    setenv("VELA_GAMG_FUSE_CELLS", "0", 1);
    // The distributed solvers themselves; the gathered solve of small
    // systems is tested on the coupled grid below.
    setenv("VELA_GATHER_SOLVE_CELLS", "0", 1);
    parallel::init(argc, argv, true);
    mem::selectDevice(parallel::localRank());  // one GPU per rank
    const std::string ex = parallel::initDeviceComm();
    if (parallel::master() && !ex.empty()) std::printf("%s\n", ex.c_str());
    const bool sp = test::tol(1, 0) == 0;  // single precision: looser tolerances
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
    if (parallel::nRanks() == 2) {
        const std::vector<std::pair<std::string, std::string>> coupled = {{"PCG", "DIC"},
                                                                          {"PBiCGStab", "DILU"},
                                                                          {"smoothSolver", "symGaussSeidel"},
                                                                          {"GAMG", "GaussSeidel"},
                                                                          {"PCG", "GAMG"}};
        for (const char* gather : {"0", "100000"}) {
            // "100000": the system is gathered and solved on every process.
            setenv("VELA_GATHER_SOLVE_CELLS", gather, 1);
            if (parallel::master()) std::printf(" VELA_GATHER_SOLVE_CELLS=%s\n", gather);
            for (const auto& sp2 : coupled) {
                SolverControls c = controls(sp2.first, sp2.second);
                c.tolerance = test::tol(1e-12, 1e-5);
                c.nCellsInCoarsestLevel = 4;
                coupledGrid(c);
            }
        }
    }
    const long long fails = parallel::sum(static_cast<long long>(vela::test::failures()));
    if (parallel::master()) std::printf("%s\n", fails ? "FAILED" : "passed");
    parallel::finalize();
    return fails ? 1 : 0;
}
