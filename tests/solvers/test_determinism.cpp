// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Determinism gate: VelaCFD has no atomics, so a run repeated on the same
// device must give bit-identical fields. The case exercises the transient
// PIMPLE loop with outer correctors, backward time stepping, linearUpwind,
// SIMPLEC, relaxation and GAMG (CUDA-graph V-cycles on the GPU).
//
// Control: the same case with nu moved by one unit in the last place must
// give different bits, which shows the comparison can see a 1-ULP change.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/incompressible.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

struct Result {
    std::vector<Vec3> U;
    std::vector<scalar> p, phi;
};

Result runCavity(const std::string& c, double nu) {
    writeMesh(c, 24, 24, {0.1, 0.1, 0.01},
              {{"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"movingWall", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application pimpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 0.05;\ndeltaT 0.005;\nwriteControl timeStep;\n"
                                             "writeInterval 1000;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default backward; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); "
                  "div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-9" : "1e-6";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    \"p|pFinal\" { solver GAMG; smoother GaussSeidel; tolerance " + tol +
                  "; relTol 0.01; }\n"
                  "    \"U|UFinal\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0.1; }\n}\n"
                  "PIMPLE { nOuterCorrectors 2; nCorrectors 2; consistent yes; pRefCell 0; pRefValue 0; }\n"
                  "relaxationFactors { equations { U 0.9; } fields { p 0.9; } }\n");
    char nuText[64];
    std::snprintf(nuText, sizeof(nuText), "%.17g", nu);
    writeText(c + "/constant/transportProperties", header("dictionary", "constant", "transportProperties") +
                                                       "transportModel Newtonian;\nnu " + nuText + ";\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    movingWall { type fixedValue; value uniform (1 0 0); }\n"
                              "    fixedWalls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    movingWall { type zeroGradient; }\n    fixedWalls { type zeroGradient; }\n"
                              "    frontAndBack { type empty; }\n}\n");
    std::ostringstream log;
    solvers::PimpleSolver s(c, log);
    CHECK(s.run() == 0);
    // Faces of the empty patch (last here) are never set, so not compared.
    std::vector<scalar> phi = s.phi().toHost();
    phi.resize(static_cast<std::size_t>(s.phi().context().view().nActiveFaces));
    return {s.U().internalToHost(), s.p().internalToHost(), phi};
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameBits(const Result& a, const Result& b) {
    return sameBits(a.U, b.U) && sameBits(a.p, b.p) && sameBits(a.phi, b.phi);
}

void testRepeatable() {
    // In single-precision builds the ULP is a float ULP.
    const scalar nu = scalar(0.01);
    TempDir d1("determinism1"), d2("determinism2"), d3("determinism3");
    const Result a = runCavity(d1.str(), static_cast<double>(nu));
    const Result b = runCavity(d2.str(), static_cast<double>(nu));
    CHECK(sameBits(a, b));
    // Control: one ULP in nu must show up in the bits.
    const Result c = runCavity(d3.str(), static_cast<double>(std::nextafter(nu, scalar(1))));
    CHECK(!sameBits(a, c));
}

}  // namespace

static void run() { testRepeatable(); }

VELA_TEST_MAIN(run)
