// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The cloud random stream draws OpenFOAM v1912's numbers (Foam::Random with
// the GNU C++ library's uniform_real_distribution): reference values of the
// first draws for seeds 0 and 7, and the 1000th for seed 0.
#include "../test_util.hpp"
#include "vela/lagrangian/random.hpp"

static void run() {
    vela::lagrangian::CloudRandom r(0);
    CHECK(r.sample01() == 0.7499019802412149);
    CHECK(r.sample01() == 0.87046522698196194);
    CHECK(r.sample01() == 0.78579925865740674);
    for (int i = 3; i < 999; ++i) {
        const double v = r.sample01();
        CHECK(v >= 0 && v < 1);
    }
    CHECK(r.sample01() == 0.87194754786750606);
    vela::lagrangian::CloudRandom s(7);
    CHECK(s.sample01() == 0.68203523022422763);
}

VELA_TEST_MAIN(run)
