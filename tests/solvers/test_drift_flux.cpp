// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Drift-flux solver (driftFluxFoam): sludge settling in a closed box of
// water. The sludge fraction stays in [0, 1], its volume is kept, it moves
// down, Udm points along gravity, and the run is repeatable bit for bit
// while a one-ULP change of the water density changes the bits
// (determinism gate). The water density sets the mixture density
// everywhere; the sludge's enters with weight alpha (0.002), so a one-ULP
// change of it falls below round-off and whether any bit changes depends
// on the order of the arithmetic (it did not on the GPU). Field accuracy against OpenFOAM is checked by
// tests/multiphase/drift_flux_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/drift_flux.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

const label nx = 6, ny = 20;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

// 0.2 x 0.4 m box of water with sludge (alpha 0.002) in its upper half.
void writeBox(const std::string& c, const std::string& waterRho) {
    writeMesh(c, nx, ny, {0.2, 0.4, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application driftFluxFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 0.1;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\nadjustTimeStep no;\n"
                                             "maxCo 5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { div(rhoPhi,U) Gauss linearUpwind grad(U); div(tauDm) Gauss linear; "
                  "div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; "
                  "div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(
        c + "/system/fvSolution",
        header("dictionary", "system", "fvSolution") +
            "solvers\n{\n"
            "    \"alpha.*\" { nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; nLimiterIter 3; "
            "solver smoothSolver; smoother symGaussSeidel; tolerance " +
            tol +
            "; relTol 0; }\n"
            "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
            tol +
            "; relTol 0; }\n"
            "    \"U.*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
            tol +
            "; relTol 0; }\n}\n"
            "PIMPLE { momentumPredictor no; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }\n"
            "relaxationFactors { equations { \".*\" 1; } }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") +
                  "phases (sludge water);\n"
                  "sludge\n{\n    transportModel plastic;\n"
                  "    plasticCoeffs { coeff 0.00023143; exponent 179.26; muMax 10; }\n"
                  "    rho 1996;\n}\n"
                  "water\n{\n    transportModel Newtonian;\n    nu 1.7871e-06;\n    rho " +
                  waterRho +
                  ";\n}\n"
                  "relativeVelocityModel simple;\n"
                  "simpleCoeffs { V0 (0 -0.002198 0); a 285.84; residualAlpha 0; }\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                  "    walls { type fixedFluxPressure; value uniform 0; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    std::string a;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) a += j >= ny / 2 ? "0.002\n" : "0\n";
    writeText(c + "/0/alpha.sludge", header("volScalarField", "0", "alpha.sludge") +
                                         "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                         std::to_string(nx * ny) + "\n(\n" + a +
                                         ")\n;\nboundaryField\n{\n    walls { type zeroGradient; }\n"
                                         "    frontAndBack { type empty; }\n}\n");
}

struct Result {
    std::vector<scalar> alpha, p;
    std::vector<Vec3> U, Udm;
    double volume0 = 0, volume1 = 0, height0 = 0, height1 = 0;
};

// Sludge volume (in cells) and the mean height of the sludge (in cells).
void moments(const std::vector<scalar>& a, double& volume, double& height) {
    volume = 0;
    double h = 0;
    for (std::size_t c = 0; c < a.size(); ++c) {
        volume += a[c];
        h += a[c] * static_cast<double>(c / static_cast<std::size_t>(nx));
    }
    height = h / volume;
}

Result runBox(const std::string& dir, const std::string& waterRho) {
    writeBox(dir, waterRho);
    std::ostringstream log;
    solvers::DriftFluxSolver s(dir, log);
    Result r;
    moments(s.alpha1().internalToHost(), r.volume0, r.height0);
    CHECK(s.run() == 0);
    r.alpha = s.alpha1().internalToHost();
    moments(r.alpha, r.volume1, r.height1);
    r.p = s.pStatic().internalToHost();
    r.U = s.U().internalToHost();
    r.Udm = s.Udm().internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameResult(const Result& a, const Result& b) {
    return sameBits(a.alpha, b.alpha) && sameBits(a.p, b.p) && sameBits(a.U, b.U) && sameBits(a.Udm, b.Udm);
}

void testSettling() {
    TempDir d1("drift1"), d2("drift2"), d3("drift3");
    const Result a = runBox(d1.str(), "996");
    const double tol = vela::test::tol(1e-12, 1e-6);
    const auto [mn, mx] = std::minmax_element(a.alpha.begin(), a.alpha.end());
    CHECK(*mn > -tol);
    CHECK(*mx < 1 + tol);
    // Closed box: the sludge volume is kept, and the sludge settles.
    CHECK(std::abs(a.volume1 - a.volume0) < vela::test::tol(1e-12, 1e-5) * a.volume0);
    CHECK(a.height1 < a.height0 - 0.01);
    // Udm points down (V0 along gravity) wherever there is sludge.
    for (std::size_t c = 0; c < a.alpha.size(); ++c) {
        if (a.alpha[c] > 1e-4) {
            CHECK(a.Udm[c].y < 0);
        }
    }
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runBox(d2.str(), "996");
    CHECK(sameResult(a, b));
    const Result c = runBox(d3.str(), num(std::nextafter(996.0, 1000.0)));
    CHECK(!sameResult(a, c));
}

}  // namespace

static void run() { testSettling(); }

VELA_TEST_MAIN(run)
