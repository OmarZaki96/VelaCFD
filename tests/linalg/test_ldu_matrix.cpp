// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include <random>

#include "linalg/linalg_test_util.hpp"
#include "test_util.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/linalg/vector_ops.hpp"

using namespace vela;
using namespace vela::linalg;

static void testAddressingAndProducts() {
    const PolyMesh mesh = makeBoxMesh(5, 4, 3);
    const LduAddressing addr = LduAddressing::fromMesh(mesh);
    CHECK(addr.nCells() == 60);
    CHECK(addr.nFaces() == mesh.nInternalFaces());

    // Rows are sorted by column and each face appears once per side.
    const auto& ro = addr.hostRowOffsets();
    const auto& rc = addr.hostRowCols();
    const auto& re = addr.hostRowEntries();
    for (label c = 0; c < addr.nCells(); ++c) {
        for (label k = ro[c]; k < ro[c + 1]; ++k) {
            if (k > ro[c]) CHECK(rc[k - 1] < rc[k]);
            const label f = entryFace(re[k]);
            CHECK((isUpperEntry(re[k]) ? addr.hostLower()[f] : addr.hostUpper()[f]) == c);
        }
    }

    std::mt19937 rng(42);
    std::uniform_real_distribution<double> U(-1, 1);
    test::HostLdu h = test::modelMatrix(mesh, true, 0.3);
    for (auto& v : h.upper) v += U(rng);  // fully asymmetric, random
    for (auto& v : h.lower) v += U(rng);
    LduMatrix A(addr);
    h.upload(A);
    CHECK(A.asymmetric());

    std::vector<scalar> xh(addr.nCells());
    for (auto& v : xh) v = U(rng);
    std::vector<double> xd(xh.begin(), xh.end());
    Array<scalar> x(xh), y(addr.nCells()), b(addr.nCells());

    // Amul
    A.Amul(y.span(), x.cspan());
    CHECK(test::maxAbsDiff(h.mul(xd), y.toHost()) < test::tol(1e-12, 1e-4));

    // Tmul against dense transpose
    A.Tmul(y.span(), x.cspan());
    {
        const auto a = h.dense();
        std::vector<double> ref(h.n, 0);
        for (label i = 0; i < h.n; ++i)
            for (label j = 0; j < h.n; ++j) ref[i] += a[j * h.n + i] * xd[j];
        CHECK(test::maxAbsDiff(ref, y.toHost()) < test::tol(1e-12, 1e-4));
    }

    // residual = b - A x
    std::vector<scalar> bh(addr.nCells(), 1);
    b.assign(bh);
    A.residual(y.span(), x.cspan(), b.cspan());
    {
        auto ax = h.mul(xd);
        for (auto& v : ax) v = 1 - v;
        CHECK(test::maxAbsDiff(ax, y.toHost()) < test::tol(1e-12, 1e-4));
    }

    // H operator and sumA
    A.H(y.span(), x.cspan());
    {
        auto ax = h.mul(xd);
        for (label c = 0; c < h.n; ++c) ax[c] = -(ax[c] - h.diag[c] * xd[c]);
        CHECK(test::maxAbsDiff(ax, y.toHost()) < test::tol(1e-12, 1e-4));
    }
    A.sumA(y.span());
    {
        auto ones = std::vector<double>(h.n, 1.0);
        CHECK(test::maxAbsDiff(h.mul(ones), y.toHost()) < test::tol(1e-12, 1e-4));
    }

    // negSumDiag: columns sum to zero afterwards
    fill(A.diag(), 0);
    A.negSumDiag();
    {
        A.Tmul(y.span(), Array<scalar>(std::vector<scalar>(h.n, 1)).cspan());
        const auto yh = y.toHost();
        double m = 0;
        for (auto v : yh) m = std::max(m, std::abs(double(v)));
        CHECK(m < test::tol(1e-12, 1e-4));
    }
}

static void testColoring() {
    const PolyMesh mesh = makeBoxMesh(7, 6, 5);
    const LduAddressing addr = LduAddressing::fromMesh(mesh);
    const Coloring& col = addr.coloring();
    CHECK(col.nColors == 2);  // hex box graph is bipartite
    const auto color = col.color.toHost();
    for (label f = 0; f < addr.nFaces(); ++f) {
        CHECK(color[addr.hostLower()[f]] != color[addr.hostUpper()[f]]);
    }
    const auto cells = col.cells.toHost();
    std::vector<int> seen(addr.nCells(), 0);
    for (label k = 0; k < col.nColors; ++k)
        for (label i = col.hostOffsets[k]; i < col.hostOffsets[k + 1]; ++i) {
            CHECK(color[cells[i]] == k);
            ++seen[cells[i]];
        }
    for (int s : seen) CHECK(s == 1);
}

static void run() {
    testAddressingAndProducts();
    testColoring();
}

VELA_TEST_MAIN(run)
