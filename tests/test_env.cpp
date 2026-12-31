// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// VELA_* environment variables: valid values are read, unset or empty ones
// take the default, and any other value is refused (never read as 0 or on).
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "test_util.hpp"
#include "vela/core/env.hpp"

using namespace vela;

static bool refused(void (*f)()) {
    try {
        f();
    } catch (const std::runtime_error& e) {
        return std::string(e.what()).find("VELA_TEST_X=") == 0;
    }
    return false;
}

static void run() {
#if defined(__linux__)
    const char* n = "VELA_TEST_X";
    unsetenv(n);
    CHECK(!env::flag(n).has_value());
    CHECK(env::flag(n, true));
    CHECK(env::integer(n, 7, 0) == 7);
    setenv(n, "", 1);
    CHECK(!env::flag(n).has_value());  // empty = unset
    for (const char* on : {"1", "on", "Yes", "TRUE"}) {
        setenv(n, on, 1);
        CHECK(env::flag(n, false));
    }
    for (const char* off : {"0", "off", "no", "False"}) {
        setenv(n, off, 1);
        CHECK(!env::flag(n, true));
    }
    setenv(n, "2", 1);
    CHECK(refused([] { (void)env::flag("VELA_TEST_X", false); }));
    setenv(n, "20000", 1);
    CHECK(env::integer(n, 1, 0) == 20000);
    setenv(n, "20k", 1);
    CHECK(refused([] { (void)env::integer("VELA_TEST_X", 1, 0); }));
    setenv(n, "-3", 1);
    CHECK(refused([] { (void)env::integer("VELA_TEST_X", 1, 0); }));
    setenv(n, "2.5", 1);
    CHECK(env::real(n, 1.0, 0.0) == 2.5);
    setenv(n, "abc", 1);
    CHECK(refused([] { (void)env::real("VELA_TEST_X", 1.0, 0.0); }));
    setenv(n, "magnitude", 1);
    CHECK(env::choice(n, {"directional", "magnitude"}, "directional") == "magnitude");
    setenv(n, "magnitud", 1);
    CHECK(refused([] { (void)env::choice("VELA_TEST_X", {"directional", "magnitude"}, "directional"); }));
    unsetenv(n);
#endif
}

VELA_TEST_MAIN(run)
