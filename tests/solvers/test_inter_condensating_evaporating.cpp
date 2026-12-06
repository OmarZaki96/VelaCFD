// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Condensation/evaporation VOF solver (interCondensatingEvaporatingFoam):
//  * the rates of the "constant" phase-change model (mDot, mDotAlphal)
//    against the formulas written out here, on a non-uniform alpha and a
//    temperature that crosses TSat;
//  * a vessel of vapour slightly below TSat with a cold wall: the vapour
//    condenses (the liquid volume grows), alpha stays in [0, 1], T stays
//    between the wall and the initial temperature, and the run is
//    repeatable bit for bit while a one-ULP change of TSat changes the bits.
// Field accuracy against OpenFOAM is checked by
// tests/multiphase/condensating_evaporating_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/inter_condensating_evaporating.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

const label nx = 8, ny = 16;
const double rhoL = 1583.4, rhoV = 14.9, coeffC = 150, coeffE = 120;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

double alphaAt(label i, label j) { return 0.25 * static_cast<double>((i + 2 * j) % 5) - 0.05; }
double TAt(label i, label j) { return 365.5 + 0.1 * static_cast<double>((3 * i + j) % 11); }

// A 2 x 10 mm vessel of FC-72 (the v1912 tutorial's properties), open top,
// left wall at 360 K. `mixed`: non-uniform alpha (slightly outside [0, 1]
// in places) and T crossing TSat; otherwise vapour at 365.5 K.
void writeVessel(const std::string& c, const std::string& TSat, bool mixed, double endTime) {
    writeMesh(c, nx, ny, {0.002, 0.01, 0.01},
              {{"left", "wall"},
               {"right", "wall"},
               {"bottom", "wall"},
               {"top", "patch"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application interCondensatingEvaporatingFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime " +
                                             num(endTime) +
                                             ";\ndeltaT 1e-5;\nwriteControl timeStep;\nwriteInterval 100000;\n"
                                             "adjustTimeStep no;\nmaxCo 0.5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; "
                  "div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; "
                  "div((interpolate(cp)*rhoPhi),T) Gauss upwind; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-13" : "1e-7";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n"
                  "    \".*(rho|rhoFinal)\" { solver diagonal; }\n"
                  "    \"alpha.liquid.*\" { cAlpha 1; nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; "
                  "nLimiterIter 3; solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"(U|T).*\" { solver PBiCGStab; preconditioner DILU; tolerance " +
                  tol +
                  "; relTol 0; }\n}\n"
                  "PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; "
                  "nNonOrthogonalCorrectors 0; }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties", header("dictionary", "constant", "transportProperties") +
                                                       "phases (liquid vapour);\nsigma 0;\n"
                                                       "liquid { transportModel Newtonian; nu 2.64e-7; rho " +
                                                       num(rhoL) +
                                                       "; Cp 1.1072e3; Cv 1.1072e3; kappa 0.057; hf 0; }\n"
                                                       "vapour { transportModel Newtonian; nu 5e-7; rho " +
                                                       num(rhoV) +
                                                       "; Cp 895.2; Cv 870.4; kappa 0.01; hf 93.0e3; }\nPrt 0.7;\n");
    writeText(c + "/constant/thermophysicalProperties",
              header("dictionary", "constant", "thermophysicalProperties") + "TSat TSat [0 0 0 1 0] " + TSat + ";\n");
    writeText(c + "/constant/phaseChangeProperties",
              header("dictionary", "constant", "phaseChangeProperties") +
                  "phaseChangeTwoPhaseModel constant;\nconstantCoeffs { coeffC " + num(coeffC) + "; coeffE " +
                  num(coeffE) + "; }\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    left { type noSlip; }\n    right { type noSlip; }\n    bottom { type noSlip; }\n"
                              "    top { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
                              "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\nboundaryField\n{\n"
                                  "    left { type fixedFluxPressure; value uniform 1e5; }\n"
                                  "    right { type fixedFluxPressure; value uniform 1e5; }\n"
                                  "    bottom { type fixedFluxPressure; value uniform 1e5; }\n"
                                  "    top { type totalPressure; p0 uniform 1e5; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\nboundaryField\n{\n"
                              "    \"(left|right|bottom|top)\" { type calculated; value uniform 1e5; }\n"
                              "    frontAndBack { type empty; }\n}\n");
    std::string alpha, T;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) {
            alpha += num(mixed ? alphaAt(i, j) : 0.0) + "\n";
            T += num(mixed ? TAt(i, j) : 365.5) + "\n";
        }
    const std::string n = std::to_string(nx * ny);
    writeText(c + "/0/alpha.liquid", header("volScalarField", "0", "alpha.liquid") +
                                         "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " + n +
                                         "\n(\n" + alpha +
                                         ")\n;\nboundaryField\n{\n    \"(left|right|bottom)\" { type zeroGradient; }\n"
                                         "    top { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
                                         "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/T", header("volScalarField", "0", "T") +
                              "dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> " + n + "\n(\n" + T +
                              ")\n;\nboundaryField\n{\n    left { type fixedValue; value uniform 360; }\n"
                              "    \"(right|bottom)\" { type zeroGradient; }\n"
                              "    top { type inletOutlet; inletValue uniform 365.5; value uniform 365.5; }\n"
                              "    frontAndBack { type empty; }\n}\n");
}

void testRates() {
    TempDir d("iceRates");
    writeVessel(d.str(), "366", true, 1e-5);
    std::ostringstream log;
    solvers::InterCondensatingEvaporatingSolver s(d.str(), log);
    Array<scalar> c, v, ac, av;
    s.mDot(c, v);
    s.mDotAlphal(ac, av);
    const auto hc = c.toHost(), hv = v.toHost(), hac = ac.toHost(), hav = av.toHost();
    // Single precision stores T and alpha as float: build the reference from the
    // stored (rounded) inputs and allow float-level round-off.
    const double tol = vela::test::tol(1e-14, 1e-4);
    const auto near = [&](double got, double want) {
        return std::abs(got - want) <= tol * std::max(std::abs(want), 1.0);
    };
    bool below = false, above = false;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) {
            const label k = j * nx + i;
            const double a1 = static_cast<scalar>(alphaAt(i, j)), T = static_cast<scalar>(TAt(i, j)),
                         TSat = static_cast<scalar>(366);
            const double la1 = std::min(std::max(a1, 0.0), 1.0), la2 = std::min(std::max(1 - a1, 0.0), 1.0);
            below = below || T < TSat;
            above = above || T > TSat;
            CHECK(near(hc[k], coeffC * rhoV * la2 * std::max(TSat - T, 0.0)));
            CHECK(near(hv[k], coeffE * rhoL * la1 * std::max(T - TSat, 0.0)));
            CHECK(near(hac[k], coeffC * rhoV * std::max(TSat - T, 0.0)));
            CHECK(near(hav[k], -coeffE * rhoL * std::max(T - TSat, 0.0)));
        }
    CHECK(below && above);
}

struct Result {
    std::vector<scalar> alpha, T, p;
    std::vector<Vec3> U;
};

Result runVessel(const std::string& dir, const std::string& TSat) {
    writeVessel(dir, TSat, false, 3e-4);
    std::ostringstream log;
    solvers::InterCondensatingEvaporatingSolver s(dir, log);
    CHECK(s.run() == 0);
    return {s.alpha1().internalToHost(), s.T().internalToHost(), s.pStatic().internalToHost(), s.U().internalToHost()};
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

void testCondensingVessel() {
    TempDir d1("iceVessel1"), d2("iceVessel2"), d3("iceVessel3");
    const Result a = runVessel(d1.str(), "366");
    double liquid = 0;
    for (scalar x : a.alpha) liquid += x;
    CHECK(liquid > 1e-6);
    const double eps = vela::test::tol(1e-9, 1e-4);
    CHECK(*std::min_element(a.alpha.begin(), a.alpha.end()) > -eps);
    CHECK(*std::max_element(a.alpha.begin(), a.alpha.end()) < 1 + eps);
    CHECK(*std::min_element(a.T.begin(), a.T.end()) > 360 - 1e-6);
    CHECK(*std::max_element(a.T.begin(), a.T.end()) < 366 + 1e-3);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runVessel(d2.str(), "366");
    CHECK(sameBits(a.alpha, b.alpha) && sameBits(a.T, b.T) && sameBits(a.p, b.p) && sameBits(a.U, b.U));
    const Result c = runVessel(d3.str(), num(std::nextafter(366.0, 400.0)));
    CHECK(!(sameBits(a.alpha, c.alpha) && sameBits(a.T, c.T) && sameBits(a.p, c.p) && sameBits(a.U, c.U)));
}

}  // namespace

static void run() {
    testRates();
    testCondensingVessel();
}

VELA_TEST_MAIN(run)
