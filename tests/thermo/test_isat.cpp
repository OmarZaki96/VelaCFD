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

// The record keeping, and the dense helpers.
static void records() {
    // A = U diag(w) V^T, and L L^T = B^T B
    const std::vector<double> a0 = {3, 1e-9, 2, 0, 5e-7, 1, 4, 0, -2};
    std::vector<double> U = a0, w, V, B = a0, L;
    isat::svd(3, U, w, V);
    isat::gramFactor(3, B, L);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double usv = 0, uu = 0, ll = 0, bb = 0;
            for (int k = 0; k < 3; ++k) {
                usv += U[i * 3 + k] * w[k] * V[j * 3 + k];
                uu += V[k * 3 + i] * V[k * 3 + j];
                ll += L[i * 3 + k] * L[j * 3 + k];
                bb += a0[k * 3 + i] * a0[k * 3 + j];
            }
            CHECK_NEAR(usv, a0[i * 3 + j], 1e-14);
            CHECK_NEAR(uu, i == j ? 1.0 : 0.0, 1e-14);
            CHECK_NEAR(ll, bb, 1e-13);
            if (j > i) CHECK(L[i * 3 + j] == 0);
        }
    // rows of very different size: the pivots follow the row scale
    std::vector<double> m = {1, 1e6, 0, 2, 3, 1, 0, 1, 1e-3}, inv = m;
    CHECK(isat::invert(3, inv));
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double s = 0;
            for (int k = 0; k < 3; ++k) s += inv[i * 3 + k] * m[k * 3 + j];
            CHECK_NEAR(s, i == j ? 1.0 : 0.0, 1e-9);
        }
    std::vector<double> singular = {1, 2, 2, 4};
    CHECK(!isat::invert(2, singular));

    // Two mass fractions and the time step; the identity mapping, so that
    // every linear approximation is exact and the EOA a sphere of radius 1e-3.
    isat::Settings s;
    s.tolerance = 1e-3;
    s.scale = {1, 1, 1};
    s.errorDims = 2;
    s.maxGrowth = 2;
    s.maxLifeTime = 2;
    s.maxNumNewDim = 1;
    const std::vector<double> I = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::vector<double> out(3);
    const auto query = [&](isat::Table& t, std::vector<double> phi, const char* active = nullptr) {
        if (t.retrieve(phi.data(), out.data())) return 2;
        return t.add(phi.data(), phi.data(), I.data(), active);
    };
    {
        isat::Table t(3, s);
        CHECK(query(t, {0, 0.5, 0}) == 0);
        CHECK(query(t, {-0.9e-3, 0.5, 0}) == 2);
        CHECK(out[0] == 0);                         // no negative mass fractions
        CHECK(query(t, {1.0005e-3, 0.5, 0}) == 2);  // (within 1 + tolerance)
        CHECK(query(t, {3e-3, 0.5, 0}) == 1);
        CHECK(query(t, {2.9e-3, 0.5, 0}) == 2);
        CHECK(query(t, {0, 0.503, 0}) == 1);
        CHECK(query(t, {0, 0.5, 3e-3}) == 0);  // worn out: a new record
        CHECK(t.nLeafs() == 2);
        t.update();
        CHECK(t.nLeafs() == 1);  // the worn-out record is gone
        for (int k = 0; k < 2; ++k) t.update();
        CHECK(t.nLeafs() == 1);  // (two steps old)
        CHECK(query(t, {0, 0.5, 3e-3}) == 2);
        t.update();
        CHECK(t.nLeafs() == 0);  // expired, though just used
    }
    {
        // growing towards deltaT with a mass fraction tilts the EOA; taking
        // up a new specie undoes the tilt
        const char first[] = {1, 0, 1}, both[] = {1, 1, 1};
        isat::Table t(3, s);
        CHECK(query(t, {0.5, 0, 0}, first) == 0);
        CHECK(query(t, {0.503, 0, 3e-3}, first) == 1);
        CHECK(query(t, {0.5025, 0, 2.5e-3}, first) == 2);
        CHECK(query(t, {0.5, 2e-3, 0}, both) == 1);
        CHECK(query(t, {0.5025, 0, 2.5e-3}, both) == 0);
        isat::Settings none = s;
        none.maxNumNewDim = 0;
        isat::Table t0(3, none);
        CHECK(query(t0, {0.5, 0, 0}, first) == 0);
        CHECK(query(t0, {0.5, 2e-3, 0}, both) == 0);  // no new species allowed
    }
    {
        // a full table without expired records starts again
        isat::Settings two = s;
        two.maxLeafs = 2;
        two.growPoints = false;
        isat::Table t(3, two);
        for (int k = 0; k < 3; ++k) CHECK(query(t, {0.1 * k, 0.5, 0}) == 0);
        CHECK(t.nLeafs() == 1);
    }
    {
        // balancing keeps every record in reach
        isat::Settings deep = s;
        deep.growPoints = false;
        deep.minBalanceThreshold = 4;
        deep.maxDepthFactor = 1;
        isat::Table t(3, deep);
        for (int k = 0; k < 32; ++k) CHECK(query(t, {0.01 * k, 0.5, 0}) == 0);
        const int before = t.depth();
        t.update();
        CHECK(t.nLeafs() == 32 && t.depth() <= before);
        for (int k = 0; k < 32; ++k) CHECK(query(t, {0.01 * k, 0.5, 0}) == 2);
    }
}

static void run() {
    isat::Settings s;
    s.tolerance = 1e-3;
    s.scale = {1, 1};
    s.errorDims = 2;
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
    // leaves older than maxLifeTime are dropped
    isat::Settings s2 = s;
    s2.maxLifeTime = 2;
    isat::Table t2(2, s2);
    t2.add(phi.data(), R.data(), A.data(), nullptr);
    for (int k = 0; k < 4; ++k) t2.update();
    CHECK(t2.nLeafs() == 0);
    CHECK(!t2.retrieve(phi.data(), out.data()));
    // a full table drops its worn-out record and then balances the chain that
    // records added in order make
    isat::Settings s3 = s;
    s3.maxGrowth = 1;
    s3.maxLeafs = 12;
    s3.maxDepthFactor = 1.5;
    s3.minBalanceThreshold = 4;
    isat::Table t3(2, s3);
    const auto put = [&](double x) {
        const std::vector<double> p = {x, 0.2};
        std::vector<double> Rp, Ap;
        CHECK(!t3.retrieve(p.data(), out.data()));
        mapping(p, Rp, Ap);
        return t3.add(p.data(), Rp.data(), Ap.data(), nullptr);
    };
    CHECK(put(0.1) == 0);
    CHECK(put(0.103) == 1);  // its only growth
    for (int k = 1; k < 12; ++k) CHECK(put(0.1 + 0.2 * k) == 0);
    CHECK(t3.nLeafs() == 12 && t3.depth() == 11);
    CHECK(put(5.0) == 0);
    CHECK(t3.nLeafs() == 12 && t3.depth() <= 6);
    records();
}

VELA_TEST_MAIN(run)
