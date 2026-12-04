// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Cavitating two-phase VOF solver (interPhaseChangeFoam):
//  * the condensation / vaporisation rates of the Kunz, Merkle and
//    SchnerrSauer models (vDotAlphal, vDotP) against the formulas written
//    out here, on a non-uniform alpha field and a pressure that crosses
//    pSat;
//  * a water tank whose open top is held below pSat: water boils at the
//    top and stays liquid at the bottom, alpha stays in [0, 1], and the run
//    is repeatable bit for bit while a one-ULP change of pSat changes the
//    bits (determinism gate).
// Field accuracy against OpenFOAM is checked by
// tests/multiphase/phase_change_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/inter_phase_change.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

constexpr double kPi = 3.14159265358979323846;
const label nx = 8, ny = 16;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

// alpha in [0, 1] varying from cell to cell (the rates depend on it).
double alphaAt(label i, label j) { return (j < ny / 2) ? 1.0 : 0.25 * static_cast<double>((i + j) % 5); }

// A 0.1 x 0.2 m tank, open top held at p_rgh = 1500 Pa with hRef at the top,
// so p runs from 1500 Pa at the top to ~3460 Pa at the bottom (pSat 2300).
void writeTank(const std::string& c, const std::string& model, const std::string& pSat, bool mixedAlpha,
               double endTime) {
    writeMesh(c, nx, ny, {0.1, 0.2, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"bottom", "wall"},
               {"atmosphere", "patch"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application interPhaseChangeFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime " +
                                             num(endTime) +
                                             ";\ndeltaT 1e-5;\nwriteControl timeStep;\nwriteInterval 100000;\n"
                                             "adjustTimeStep no;\nmaxCo 0.5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(rhoPhi,U) Gauss linearUpwind grad(U); "
                  "div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; "
                  "div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n"
                  "    \"alpha.water.*\" { cAlpha 1; nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; "
                  "nLimiterIter 5; solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"U.*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n}\n"
                  "PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; "
                  "nNonOrthogonalCorrectors 0; }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/hRef", header("uniformDimensionedScalarField", "constant", "hRef") +
                                        "dimensions [0 1 0 0 0 0 0];\nvalue 0.2;\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") +
                  "phases (water vapour);\nphaseChangeTwoPhaseMixture " + model + ";\npSat " + pSat +
                  ";\nsigma 0.07;\n"
                  "water { transportModel Newtonian; nu 9e-07; rho 1000; }\n"
                  "vapour { transportModel Newtonian; nu 4.273e-04; rho 0.02308; }\n"
                  "KunzCoeffs { UInf 20.0; tInf 0.005; Cc 1000; Cv 1000; }\n"
                  "MerkleCoeffs { UInf 20.0; tInf 0.005; Cc 80; Cv 1e-03; }\n"
                  "SchnerrSauerCoeffs { n 1.6e+13; dNuc 2.0e-06; Cc 1; Cv 1; }\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    walls { type noSlip; }\n    bottom { type noSlip; }\n"
                              "    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
                              "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1500;\nboundaryField\n{\n"
                                  "    walls { type fixedFluxPressure; value uniform 1500; }\n"
                                  "    bottom { type fixedFluxPressure; value uniform 1500; }\n"
                                  "    atmosphere { type fixedValue; value uniform 1500; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    std::string alpha;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) alpha += num(mixedAlpha ? alphaAt(i, j) : 1.0) + "\n";
    writeText(c + "/0/alpha.water", header("volScalarField", "0", "alpha.water") +
                                        "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                        std::to_string(nx * ny) + "\n(\n" + alpha +
                                        ")\n;\nboundaryField\n{\n    walls { type zeroGradient; }\n"
                                        "    bottom { type zeroGradient; }\n"
                                        "    atmosphere { type inletOutlet; inletValue uniform 1; value uniform 1; }\n"
                                        "    frontAndBack { type empty; }\n}\n");
}

// Reference mDotAlphal (condensation, vaporisation) and mDotP.
struct Ref {
    double mc, mv, pc, pv;
};

Ref reference(const std::string& model, double a, double p) {
    const double rho1 = 1000, rho2 = 0.02308, pSat = 2300, UInf = 20, tInf = 0.005;
    const double la = std::min(std::max(a, 0.0), 1.0), dp = p - pSat;
    Ref r{};
    if (model == "Kunz") {
        const double mc = 1000 * rho2 / tInf, mv = 1000 * rho2 / (0.5 * rho1 * UInf * UInf * tInf);
        r.mc = mc * la * la * std::max(dp, 0.0) / std::max(dp, 0.01 * pSat);
        r.mv = mv * std::min(dp, 0.0);
        r.pc = mc * la * la * (1 - la) * (dp >= 0 ? 1.0 : 0.0) / std::max(dp, 0.01 * pSat);
        r.pv = -mv * la * (dp < 0 ? 1.0 : 0.0);
    } else if (model == "Merkle") {
        const double mc = 80 / (0.5 * UInf * UInf * tInf), mv = 1e-3 * rho1 / (0.5 * UInf * UInf * tInf * rho2);
        r.mc = mc * std::max(dp, 0.0);
        r.mv = mv * std::min(dp, 0.0);
        r.pc = mc * (1 - la) * (dp >= 0 ? 1.0 : 0.0);
        r.pv = -mv * la * (dp < 0 ? 1.0 : 0.0);
    } else {
        const double n = 1.6e13, dNuc = 2e-6;
        const double Vnuc = n * kPi * dNuc * dNuc * dNuc / 6, aNuc = Vnuc / (1 + Vnuc);
        const double rRb = std::cbrt((4 * kPi * n / 3) * la / (1 + aNuc - la));
        const double rho = la * rho1 + (1 - la) * rho2;
        const double pCoeff =
            3 * rho1 * rho2 * std::sqrt(2 / (3 * rho1)) * rRb / (rho * std::sqrt(std::abs(dp) + 0.01 * pSat));
        r.mc = la * pCoeff * std::max(dp, 0.0);
        r.mv = (1 + aNuc - la) * pCoeff * std::min(dp, 0.0);
        const double apCoeff = la * pCoeff;
        r.pc = (1 - la) * (dp >= 0 ? 1.0 : 0.0) * apCoeff;
        r.pv = -(1 + aNuc - la) * (dp < 0 ? 1.0 : 0.0) * apCoeff;
    }
    return r;
}

void testRates(const std::string& model) {
    TempDir d("ipcRates" + model);
    writeTank(d.str(), model, "2300", true, 1e-5);
    std::ostringstream log;
    solvers::InterPhaseChangeSolver s(d.str(), log);
    Array<scalar> ac, av, pc, pv;
    s.vDotAlphal(ac, av);
    s.vDotP(pc, pv);
    const auto hac = ac.toHost(), hav = av.toHost(), hpc = pc.toHost(), hpv = pv.toHost();
    const auto alpha = s.alpha1().internalToHost(), p = s.pStatic().internalToHost();
    // Single precision: SchnerrSauer's vaporisation at alpha 1 scales with
    // (1 + alphaNuc) - alpha, alphaNuc ~7e-5, which keeps ~3 digits.
    const double rho1 = 1000, rho2 = 0.02308, tol = vela::test::tol(1e-11, 3e-3);
    bool below = false, above = false;
    for (std::size_t c = 0; c < alpha.size(); ++c) {
        const Ref r = reference(model, alpha[c], p[c]);
        below = below || p[c] < 2300;
        above = above || p[c] > 2300;
        const double ka = 1 / rho1 - alpha[c] * (1 / rho1 - 1 / rho2), kp = 1 / rho1 - 1 / rho2;
        const auto near = [&](double got, double want) {
            return std::abs(got - want) <= tol * std::max(std::abs(want), 1e-30) + 1e-300;
        };
        CHECK(near(hac[c], ka * r.mc));
        CHECK(near(hav[c], ka * r.mv));
        CHECK(near(hpc[c], kp * r.pc));
        CHECK(near(hpv[c], kp * r.pv));
    }
    // The pressure crosses pSat, so both branches were checked.
    CHECK(below && above);
}

struct Result {
    std::vector<scalar> alpha, p;
    std::vector<Vec3> U;
};

Result runTank(const std::string& dir, const std::string& pSat) {
    writeTank(dir, "SchnerrSauer", pSat, false, 3e-4);
    std::ostringstream log;
    solvers::InterPhaseChangeSolver s(dir, log);
    CHECK(s.run() == 0);
    return {s.alpha1().internalToHost(), s.pStatic().internalToHost(), s.U().internalToHost()};
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

void testBoilingTank() {
    TempDir d1("ipcTank1"), d2("ipcTank2"), d3("ipcTank3");
    const Result a = runTank(d1.str(), "2300");
    // Vapour forms in the top row (p < pSat) and none in the bottom row.
    double top = 0, bottom = 0;
    for (label i = 0; i < nx; ++i) {
        top += a.alpha[(ny - 1) * nx + i] / nx;
        bottom += a.alpha[i] / nx;
    }
    CHECK(top < 1 - 1e-6);
    CHECK(std::abs(bottom - 1) < vela::test::tol(1e-9, 1e-5));
    CHECK(*std::min_element(a.alpha.begin(), a.alpha.end()) > -vela::test::tol(1e-9, 1e-4));
    CHECK(*std::max_element(a.alpha.begin(), a.alpha.end()) < 1 + vela::test::tol(1e-9, 1e-4));
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runTank(d2.str(), "2300");
    CHECK(sameBits(a.alpha, b.alpha) && sameBits(a.p, b.p) && sameBits(a.U, b.U));
    const Result c = runTank(d3.str(), num(std::nextafter(2300.0, 3000.0)));
    CHECK(!(sameBits(a.alpha, c.alpha) && sameBits(a.p, c.p) && sameBits(a.U, c.U)));
}

}  // namespace

static void run() {
    for (const char* m : {"Kunz", "Merkle", "SchnerrSauer"}) testRates(m);
    testBoilingTank();
}

VELA_TEST_MAIN(run)
