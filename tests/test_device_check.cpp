// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// VELA_DEVICE_CHECK=1 finds host code that uses a device pointer and, with
// tests/tools/heap_guard.cpp preloaded, kernels that use a host pointer.
//   test_device_check [<heap guard library>]   runs itself once per case
//   test_device_check clean|host|kernel        one case
#include <sys/wait.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"

using namespace vela;

namespace {
int one(const char* what) {
    const std::vector<scalar> h(1000, 2);
    Array<scalar> a(h), b(1000);
    const scalar* pa = a.data();
    scalar* pb = b.data();
    parallel_for(1000, VELA_LAMBDA(label i) { pb[i] = 2 * pa[i]; });
    scalar s = parallel_sum<scalar>(1000, VELA_LAMBDA(label i) { return pb[i]; });
    if (std::strcmp(what, "host") == 0)
        for (label i = 0; i < 1000; ++i) s += pb[i] - 4;
    if (std::strcmp(what, "kernel") == 0) {
        const scalar* ph = h.data();
        parallel_for(1000, VELA_LAMBDA(label i) { pb[i] = 2 * ph[i]; });
        s = parallel_sum<scalar>(1000, VELA_LAMBDA(label i) { return pb[i]; });
    }
    // The run goes on after a finding, with the right values.
    return s == 4000 && b.toHost()[999] == 4 ? 0 : 1;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc > 1 &&
        (!std::strcmp(argv[1], "clean") || !std::strcmp(argv[1], "host") || !std::strcmp(argv[1], "kernel")))
        return one(argv[1]);
    const std::string guard = argc > 1 ? argv[1] : "";
    int failures = 0;
    const auto expect = [&](const char* what, bool preload, int status) {
        const std::string cmd = std::string("VELA_DEVICE_CHECK=1 ") + (preload ? "LD_PRELOAD='" + guard + "' " : "") +
                                "'" + argv[0] + "' " + what + " 2>/dev/null";
        const int r = std::system(cmd.c_str());
        const int got = WIFEXITED(r) ? WEXITSTATUS(r) : -1;
        std::printf("%s%s: exit status %d, expected %d\n", what, preload ? " (heap guard)" : "", got, status);
        failures += got != status;
    };
    expect("clean", false, 0);
    expect("host", false, 86);
    if (!guard.empty()) {
        expect("clean", true, 0);
        expect("host", true, 86);
        expect("kernel", true, 86);
    }
    return failures;
}
