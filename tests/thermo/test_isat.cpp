// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// ISAT table (src/thermo/chemistry_isat): the dense helpers, retrieve
// inside an ellipsoid of accuracy, growth, a new leaf when the linear
// approximation fails, and the tree checks.
#include <cmath>
#include <vector>

#include "../../src/thermo/chemistry_isat.hpp"
#include "../test_util.hpp"

using namespace vela::thermo;

namespace {
// R(phi) = phi + c phi^2 componentwise, A = diag(1 + 2 c phi)
const double kC = 0.5;
void mapping(const std::vector<double>& phi, std::vector<double>& R, std::vector<double>& A) {
    const int n = static_cast<int>(phi.size());
    R.resize(phi.size());
    A.assign(phi.size() * phi.size(), 0);
    for (int i = 0; i < n; ++i) {
        R[i] = phi[i] + kC * phi[i] * phi[i];
        A[i * n + i] = 1 + 2 * kC * phi[i];
    }
}
}  // namespace

static void run() {
    // dense helpers
    {
        std::vector<double> a = {4, 1, 0, 1, 3, 1, 0, 1, 2}, w, V;
        const std::vector<double> a0 = a;
        isat::symmetricEigen(3, a, w, V);
        for (int k = 0; k < 3; ++k)  // a0 v = w v
            for (int i = 0; i < 3; ++i) {
                double s = 0;
                for (int j = 0; j < 3; ++j) s += a0[i * 3 + j] * V[j * 3 + k];
                CHECK_NEAR(s, w[k] * V[i * 3 + k], 1e-12);
            }
        std::vector<double> L;
        CHECK(isat::cholesky(3, a0, L));
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double s = 0;
                for (int k = 0; k < 3; ++k) s += L[i * 3 + k] * L[j * 3 + k];
                CHECK_NEAR(s, a0[i * 3 + j], 1e-12);
            }
        std::vector<double> inv = a0;
        CHECK(isat::invert(3, inv));
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double s = 0;
                for (int k = 0; k < 3; ++k) s += a0[i * 3 + k] * inv[k * 3 + j];
                CHECK_NEAR(s, i == j ? 1.0 : 0.0, 1e-12);
            }
        std::vector<double> notPd = {1, 2, 2, 1};
        CHECK(!isat::cholesky(2, notPd, L));
    }
    isat::Settings s;
    s.tolerance = 1e-3;
    s.scale = {1, 1};
    s.maxGrowth = 3;
    isat::Table t(2, s);
    std::vector<double> phi = {0.1, 0.2}, R, A, out(2);
    CHECK(!t.retrieve(phi.data(), out.data()));  // empty table
    mapping(phi, R, A);
    CHECK(t.add(phi.data(), R.data(), A.data(), nullptr) == 0);
    CHECK(t.nLeafs() == 1);
    // inside the initial EOA (radius about the tolerance): the linear map
    std::vector<double> q = {0.1 + 4e-4, 0.2 - 3e-4};
    CHECK(t.retrieve(q.data(), out.data()));
    CHECK_NEAR(out[0], R[0] + A[0] * 4e-4, 1e-15);
    CHECK_NEAR(out[1], R[1] - A[3] * 3e-4, 1e-15);
    // just outside, still accurate (error 0.5 dphi^2 = 4.5e-6 << 1e-3): grown
    q = {0.1 + 3e-3, 0.2};
    CHECK(!t.retrieve(q.data(), out.data()));
    std::vector<double> Rq, Aq;
    mapping(q, Rq, Aq);
    CHECK(t.add(q.data(), Rq.data(), Aq.data(), nullptr) == 1);
    CHECK(t.retrieve(q.data(), out.data()));
    // the grown EOA still excludes the other direction
    q = {0.1, 0.2 + 3e-3};
    CHECK(!t.retrieve(q.data(), out.data()));
    // far away: the linear error is above the tolerance, so a new leaf
    q = {0.3, 0.2};
    CHECK(!t.retrieve(q.data(), out.data()));
    mapping(q, Rq, Aq);
    CHECK(t.add(q.data(), Rq.data(), Aq.data(), nullptr) == 0);
    CHECK(t.nLeafs() == 2 && t.depth() == 1);
    CHECK(t.retrieve(q.data(), out.data()));
    CHECK_NEAR(out[0], Rq[0], 1e-15);
    phi = {0.1, 0.2};
    CHECK(t.retrieve(phi.data(), out.data()));  // the first leaf, through the cutting plane
    CHECK_NEAR(out[1], R[1], 1e-15);
    // leaves unused for longer than maxLifeTime are dropped
    isat::Settings s2 = s;
    s2.maxLifeTime = 2;
    isat::Table t2(2, s2);
    t2.add(phi.data(), R.data(), A.data(), nullptr);
    for (int k = 0; k < 4; ++k) t2.update();
    CHECK(t2.nLeafs() == 0);
    CHECK(!t2.retrieve(phi.data(), out.data()));
}

VELA_TEST_MAIN(run)
