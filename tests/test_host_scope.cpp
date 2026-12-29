// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// mem::HostScope with lazy host copies (VELA_HOST_SCOPE_LAZY=1): blocks are
// fetched on first touch and only written blocks go back. The host must see
// exactly the device's values, and the device must end up exactly as with
// full copies.
#include <cstdlib>
#include <vector>

#include "test_util.hpp"
#include "vela/core/memory.hpp"

using namespace vela;

static void run() {
#if defined(__linux__)
    setenv("VELA_HOST_SCOPE", "1", 1);  // read once, at the first scope
    setenv("VELA_HOST_SCOPE_LAZY", "1", 1);
    const label n = 3 * (1 << 18) + 12345;  // ~6.3 MB of doubles, not whole blocks
    std::vector<double> h(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) h[static_cast<std::size_t>(i)] = 0.5 * double(i) + 1.0 / 3.0;
    Array<double> a(h), b(h);
    std::vector<label> small(1000, 7);
    Array<label> s(small);  // below the lazy size: a full copy
    {
        mem::HostScope scope(true);
        CHECK(scope.active());
        const double* ra = static_cast<const Array<double>&>(a).data();
        // A few scattered reads: the values are the device's.
        CHECK(ra[0] == h[0]);
        CHECK(ra[n - 1] == h[static_cast<std::size_t>(n - 1)]);
        CHECK(ra[n / 2] == h[static_cast<std::size_t>(n / 2)]);
        // Writes to two places in b; the rest of b stays as it was.
        double* wb = b.data();
        wb[5] += 1.0;
        wb[n - 3] = -2.0;
        label* ws = s.data();
        ws[3] = 9;
        // Reading all of a fetches the rest in one copy (same values).
        double sum = 0, ref = 0;
        for (label i = 0; i < n; ++i) {
            sum += ra[i];
            ref += h[static_cast<std::size_t>(i)];
        }
        CHECK(sum == ref);
    }
    const std::vector<double> ah = a.toHost(), bh = b.toHost();
    CHECK(ah == h);
    std::vector<double> want = h;
    want[5] += 1.0;
    want[static_cast<std::size_t>(n - 3)] = -2.0;
    CHECK(bh == want);
    small[3] = 9;
    CHECK(s.toHost() == small);
    // A second scope reuses the mapped regions: they start unfetched again.
    {
        mem::HostScope scope(true);
        double* wa = a.data();
        wa[17] = 4.0;
    }
    std::vector<double> want2 = h;
    want2[17] = 4.0;
    CHECK(a.toHost() == want2);
#endif
}

VELA_TEST_MAIN(run)
