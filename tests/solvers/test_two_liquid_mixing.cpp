// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Miscible two-liquid solver (twoLiquidMixingFoam): a lock exchange in a
// closed box (the heavier liquid on the left half). The fraction stays in
// [0, 1], its volume is kept, the heavy liquid slumps along the floor, and
// the run is repeatable bit for bit while a one-ULP change of the heavy
// density changes the bits (determinism gate). Field accuracy against
// OpenFOAM is checked by tests/multiphase/two_liquid_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/two_liquid_mixing.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

const label nx = 24, ny = 6;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

// 0.8 x 0.2 m box: the heavy liquid fills the left half.
void writeBox(const std::string& c, const std::string& heavyRho) {
    writeMesh(c, nx, ny, {0.8, 0.2, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application twoLiquidMixingFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 0.05;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\nadjustTimeStep no;\n"
                                             "maxCo 0.5;\nmaxAlphaCo 0.5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { div(rhoPhi,U) Gauss linear; div(phi,alpha) Gauss vanLeer; "
                  "div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(
        c + "/system/fvSolution",
        header("dictionary", "system", "fvSolution") +
            "solvers\n{\n"
            "    \"alpha.*\" { nAlphaSubCycles 2; "
            "solver smoothSolver; smoother symGaussSeidel; tolerance " +
            tol +
            "; relTol 0; }\n"
            "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
            tol +
            "; relTol 0; }\n"
            "    \"U.*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
            tol +
            "; relTol 0; }\n}\n"
            "PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") +
                  "Dab 1e-06;\nalphatab 1;\nphases (sludge water);\n"
                  "sludge\n{\n    transportModel Newtonian;\n    nu 1e-06;\n    rho " +
                  heavyRho +
                  ";\n}\n"
                  "water\n{\n    transportModel Newtonian;\n    nu 1e-06;\n    rho 990;\n}\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                  "    walls { type fixedFluxPressure; value uniform 0; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    std::string a;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) a += i < nx / 2 ? "1\n" : "0\n";
    writeText(c + "/0/alpha.sludge", header("volScalarField", "0", "alpha.sludge") +
                                         "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                         std::to_string(nx * ny) + "\n(\n" + a +
                                         ")\n;\nboundaryField\n{\n    walls { type zeroGradient; }\n"
                                         "    frontAndBack { type empty; }\n}\n");
}

struct Result {
    std::vector<scalar> alpha, p;
    std::vector<Vec3> U;
    double volume0 = 0, volume1 = 0, x0 = 0, x1 = 0;
};

// Heavy-liquid volume (in cells) and its mean x position (in cells).
void moments(const std::vector<scalar>& a, double& volume, double& x) {
    volume = 0;
    double s = 0;
    for (std::size_t c = 0; c < a.size(); ++c) {
        volume += a[c];
        s += a[c] * static_cast<double>(c % static_cast<std::size_t>(nx));
    }
    x = s / volume;
}

Result runBox(const std::string& dir, const std::string& heavyRho) {
    writeBox(dir, heavyRho);
    std::ostringstream log;
    solvers::TwoLiquidMixingSolver s(dir, log);
    Result r;
    moments(s.alpha1().internalToHost(), r.volume0, r.x0);
    CHECK(s.run() == 0);
    r.alpha = s.alpha1().internalToHost();
    moments(r.alpha, r.volume1, r.x1);
    r.p = s.pStatic().internalToHost();
    r.U = s.U().internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameResult(const Result& a, const Result& b) {
    return sameBits(a.alpha, b.alpha) && sameBits(a.p, b.p) && sameBits(a.U, b.U);
}

void testLockExchange() {
    TempDir d1("twoLiquid1"), d2("twoLiquid2"), d3("twoLiquid3");
    const Result a = runBox(d1.str(), "1000");
    // Bounded to round-off (single precision: a few ulps from the limiter).
    const double tol = vela::test::tol(1e-12, 1e-5);
    const auto [mn, mx] = std::minmax_element(a.alpha.begin(), a.alpha.end());
    CHECK(*mn > -tol);
    CHECK(*mx < 1 + tol);
    // Closed box: the heavy liquid's volume is kept, and it spreads right.
    CHECK(std::abs(a.volume1 - a.volume0) < vela::test::tol(1e-12, 1e-5) * a.volume0);
    CHECK(a.x1 > a.x0 + 0.001);
    // It slumps: more of it in the bottom row's right half than in the top's.
    double bottom = 0, top = 0;
    for (label i = nx / 2; i < nx; ++i) {
        bottom += a.alpha[static_cast<std::size_t>(i)];
        top += a.alpha[static_cast<std::size_t>((ny - 1) * nx + i)];
    }
    CHECK(bottom > top);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runBox(d2.str(), "1000");
    CHECK(sameResult(a, b));
    const Result c = runBox(d3.str(), num(std::nextafter(1000.0, 2000.0)));
    CHECK(!sameResult(a, c));
}

}  // namespace

static void run() { testLockExchange(); }

VELA_TEST_MAIN(run)
