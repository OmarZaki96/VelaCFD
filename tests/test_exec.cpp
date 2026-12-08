// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include <cstdlib>
#include <string>
#include <vector>

#include "test_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/core/memory.hpp"

using namespace vela;

// hostParallelFor splits [0, n) into thread chunks: on a large range with
// many threads, n * thread must not overflow a 32-bit label (it did with
// 19.6M faces on a 128-thread host). Every index is visited exactly once.
static void hostParallelForLargeRange() {
    const char* old = std::getenv("OMP_NUM_THREADS");
    const std::string saved = old ? old : "";
    setenv("OMP_NUM_THREADS", "256", 1);
    const label n = 20000000;
    std::vector<unsigned char> seen(static_cast<std::size_t>(n), 0);
    hostParallelFor(n, [&](label i) { ++seen[static_cast<std::size_t>(i)]; });
    bool once = true;
    for (unsigned char v : seen) once = once && v == 1;
    CHECK(once);
    if (old)
        setenv("OMP_NUM_THREADS", saved.c_str(), 1);
    else
        unsetenv("OMP_NUM_THREADS");
}

static void run() {
    hostParallelForLargeRange();
    const label n = 100003;  // not a multiple of the block size
    std::vector<scalar> h(n);
    for (label i = 0; i < n; ++i) h[i] = scalar(i % 97);

    Array<scalar> a(h);
    Array<scalar> b(n);
    Span<const scalar> av = a.span();
    Span<scalar> bv = b.span();
    parallel_for(n, VELA_LAMBDA(label i) { bv[i] = 2 * av[i] + 1; });

    const std::vector<scalar> out = b.toHost();
    bool allOk = true;
    for (label i = 0; i < n; ++i) allOk = allOk && (out[i] == 2 * h[i] + 1);
    CHECK(allOk);

    double expected = 0;
    for (label i = 0; i < n; ++i) expected += h[i];
    const scalar s = parallel_sum<scalar>(n, VELA_LAMBDA(label i) { return av[i]; });
    CHECK_NEAR(s, expected, vela::test::tol(1e-9, 1e-4) * expected);

    const scalar m = parallel_max<scalar>(n, VELA_LAMBDA(label i) { return av[i]; }, scalar(-1));
    CHECK_NEAR(m, 96, 0);

    // Empty ranges are no-ops.
    parallel_for(0, VELA_LAMBDA(label){});
    CHECK(parallel_sum<scalar>(0, VELA_LAMBDA(label) { return scalar(1); }) == 0);

    // clone() is a deep copy.
    Array<scalar> c = a.clone();
    CHECK(c.size() == n);
    CHECK(c.toHost()[n - 1] == h[n - 1]);
}

VELA_TEST_MAIN(run)
