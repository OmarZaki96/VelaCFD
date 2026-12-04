// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Density-based solver (rhoCentralFoam): Sod's shock tube between two closed
// ends, on whatever device the build targets. Checks that mass is conserved
// to round-off, that the shock is where the exact Riemann solution puts it,
// that a viscosity changes the solution, and a determinism gate (the run
// repeated gives bit-identical fields, Cp moved by one ULP different bits).
// Field accuracy against OpenFOAM is checked by
// tests/compressible/rho_central_validation.sh.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/rho_central.hpp"
#include "vela/thermo/fluid_thermo.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

constexpr label nx = 200;

struct Result {
    std::vector<Vec3> U;
    std::vector<scalar> p, T, rho;
};

std::string nonuniform(scalar left, scalar right) {
    std::string s = "nonuniform List<scalar> " + std::to_string(nx) + "(";
    char buf[64];
    for (label i = 0; i < nx; ++i) {
        std::snprintf(buf, sizeof(buf), "%.17g ", static_cast<double>(i < nx / 2 ? left : right));
        s += buf;
    }
    return s + ")";
}

// Sod: p 1 | 0.1, rho 1 | 0.125, gamma 1.4 (R = 1/1.4, Cp 2.5), to t = 0.2.
Result runSod(const std::string& c, double Cp, double mu) {
    writeMesh(c, nx, 1, {1, 0.01, 0.01},
              {{"ends", "wall"},
               {"ends", "wall"},
               {"sides", "empty"},
               {"sides", "empty"},
               {"sides", "empty"},
               {"sides", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application rhoCentralFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 0.2;\ndeltaT 1e-4;\nwriteControl timeStep;\n"
                                             "writeInterval 100000;\nadjustTimeStep yes;\nmaxCo 0.2;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "fluxScheme Kurganov;\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(tauMC) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; "
                  "reconstruct(T) vanLeer; }\nsnGradSchemes { default corrected; }\n");
    writeText(c + "/system/fvSolution", header("dictionary", "system", "fvSolution") +
                                            "solvers\n{\n    \"(rho|rhoU|rhoE)\" { solver diagonal; }\n"
                                            "    \"(U|e)\" { solver PCG; preconditioner DIC; tolerance 1e-12; "
                                            "relTol 0; maxIter 1000; }\n}\n");
    char cpText[64], muText[64];
    std::snprintf(cpText, sizeof(cpText), "%.17g", Cp);
    std::snprintf(muText, sizeof(muText), "%.17g", mu);
    // molWeight from R = 1/1.4 (universal gas constant 8314.47).
    writeText(c + "/constant/thermophysicalProperties",
              header("dictionary", "constant", "thermophysicalProperties") +
                  "thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo hConst; "
                  "equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }\n"
                  "mixture { specie { molWeight 11640.258; } thermodynamics { Cp " +
                  cpText + "; Hf 0; } transport { mu " + muText + "; Pr 1; } }\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    const std::string bc = "boundaryField\n{\n    ends { type zeroGradient; }\n    sides { type empty; }\n}\n";
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    ends { type fixedValue; value uniform (0 0 0); }\n    sides { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") + "dimensions [1 -1 -2 0 0 0 0];\ninternalField " +
                              nonuniform(1, 0.1) + ";\n" + bc);
    // T = p/(rho R) with R = 1/1.4.
    writeText(c + "/0/T", header("volScalarField", "0", "T") + "dimensions [0 0 0 1 0 0 0];\ninternalField " +
                              nonuniform(1.4, 1.12) + ";\n" + bc);
    std::ostringstream log;
    solvers::RhoCentralSolver s(c, log);
    CHECK(s.run() == 0);
    return {s.U().internalToHost(), s.p().internalToHost(), s.T().internalToHost(), s.rho().internalToHost()};
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameBits(const Result& a, const Result& b) {
    return sameBits(a.U, b.U) && sameBits(a.p, b.p) && sameBits(a.T, b.T) && sameBits(a.rho, b.rho);
}

double mass(const Result& r) {
    double m = 0;
    for (scalar x : r.rho) m += static_cast<double>(x);
    return m / nx;
}

// Position of the first cell from the right whose pressure exceeds the mean
// of the post-shock (0.30313) and the undisturbed (0.1) pressures.
double shockPosition(const Result& r) {
    for (label i = nx - 1; i >= 0; --i)
        if (r.p[static_cast<std::size_t>(i)] > scalar(0.2016)) return (i + 0.5) / nx;
    return -1;
}

// Initial mass per unit cross-section, with VelaCFD's gas constant.
double initialMass() {
    const double R = static_cast<double>(thermo::universalGasConstant()) / 11640.258;
    return 0.5 * (1 / (R * 1.4) + 0.1 / (R * 1.12));
}

void testSod() {
    const double Cp = 2.5, m0 = initialMass();
    TempDir d1("rhoCentral1"), d2("rhoCentral2"), d3("rhoCentral3"), d4("rhoCentral4");
    const Result a = runSod(d1.str(), Cp, 0);
    CHECK(a.rho.size() == static_cast<std::size_t>(nx));
    // Closed tube: mass (about 0.5 + 0.0625) is conserved to round-off.
    CHECK(std::abs(mass(a) - m0) < 1e-12);
    // Exact solution: shock speed 1.7522, so x = 0.5 + 0.2*1.7522 = 0.8504.
    const double xs = shockPosition(a);
    std::printf("  shock at %.4f (exact 0.8504), mass %.15g\n", xs, mass(a));
    CHECK(std::abs(xs - 0.8504) < 3.0 / nx);
    // A viscosity spreads the waves and still conserves mass.
    const Result v = runSod(d4.str(), Cp, 1e-3);
    CHECK(std::abs(mass(v) - m0) < 1e-12);
    CHECK(!sameBits(a, v));
    // Determinism.
    const Result b = runSod(d2.str(), Cp, 0);
    CHECK(sameBits(a, b));
    const Result c = runSod(d3.str(), std::nextafter(Cp, 3.0), 0);
    CHECK(!sameBits(a, c));
}

}  // namespace

static void run() {
    // Single precision cannot hold the conservation check to 1e-12.
    if (sizeof(scalar) == sizeof(double)) testSod();
}

VELA_TEST_MAIN(run)
