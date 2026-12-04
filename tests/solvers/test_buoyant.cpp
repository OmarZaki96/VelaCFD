// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Buoyant Boussinesq solvers (buoyantBoussinesqSimpleFoam and
// buoyantBoussinesqPimpleFoam) on a 2D closed square cavity:
//  * at the reference temperature everywhere the fluid stays still and p
//    is the hydrostatic pressure of rhok = 1, shifted to pRefValue;
//  * with a hot left and a cold right wall, the transient solver drives a
//    convection cell: the fluid rises at the hot wall, T stays
//    within the wall temperatures, and the run is repeatable bit for bit
//    while a one-ULP change of nu changes the bits (determinism gate);
//  * the steady solver converges towards the same kind of cell.
// The compressible solvers (buoyantSimpleFoam and buoyantPimpleFoam) run
// air (perfect gas at 1e5 Pa): air at a uniform temperature, started at a
// uniform pressure, settles to the hydrostatic pressure; the heated cavity
// turns the same way (T overshoots the wall temperatures in the start-up
// transient, as in OpenFOAM) and repeats bit for bit; the steady solver
// keeps the mass of the closed cavity.
// Field accuracy against OpenFOAM is checked by
// tests/heatTransfer/openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/boussinesq.hpp"
#include "vela/solvers/buoyant.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

std::string num(double x) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.17g", x);
    return b;
}

const label kN = 20;

// 1 m x 1 m cavity, walls at Thot (left) and Tcold (right), adiabatic top
// and bottom.
void writeCavity(const std::string& c, bool steady, double Thot, double Tcold, double nu, int nSteps) {
    writeMesh(c, kN, kN, {1, 1, 0.05},
              {{"hot", "wall"},
               {"cold", "wall"},
               {"adiabatic", "wall"},
               {"adiabatic", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    const std::string app = steady ? "buoyantBoussinesqSimpleFoam" : "buoyantBoussinesqPimpleFoam";
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") + "application " + app +
                                             ";\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime " +
                                             std::to_string(nSteps) +
                                             ";\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 100000;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") + "ddtSchemes { default " +
                  (steady ? "steadyState" : "Euler") +
                  "; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) bounded Gauss upwind; div(phi,T) bounded Gauss upwind; "
                  "div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    std::string sol = header("dictionary", "system", "fvSolution") +
                      "solvers\n{\n    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " + tol +
                      "; relTol 0; }\n    \"(U|T).*\" { solver PBiCGStab; preconditioner DILU; tolerance " + tol +
                      "; relTol 0; }\n}\n";
    if (steady) {
        sol += "SIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }\n"
               "relaxationFactors { fields { p_rgh 0.7; } equations { U 0.3; T 0.5; } }\n";
    } else {
        sol += "PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; "
               "pRefCell 0; pRefValue 0; }\n";
    }
    writeText(c + "/system/fvSolution", sol);
    writeText(c + "/constant/transportProperties", header("dictionary", "constant", "transportProperties") +
                                                       "transportModel Newtonian;\nnu " + num(nu) +
                                                       ";\nbeta 3e-3;\nTRef 300;\nPr 0.7;\nPrt 0.85;\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    \"(hot|cold|adiabatic)\" { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                  "    \"(hot|cold|adiabatic)\" { type fixedFluxPressure; value uniform 0; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/T", header("volScalarField", "0", "T") +
                              "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\nboundaryField\n{\n"
                              "    hot { type fixedValue; value uniform " +
                              num(Thot) + "; }\n    cold { type fixedValue; value uniform " + num(Tcold) +
                              "; }\n    adiabatic { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/alphat", header("volScalarField", "0", "alphat") +
                                   "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                   "    \"(hot|cold|adiabatic)\" { type calculated; value uniform 0; }\n"
                                   "    frontAndBack { type empty; }\n}\n");
}

void testStillFluid() {
    TempDir d("boussinesqStill");
    writeCavity(d.str(), false, 300, 300, 1e-5, 5);
    std::ostringstream log;
    solvers::BoussinesqPimpleSolver s(d.str(), log);
    CHECK(s.run() == 0);
    scalar umax = 0;
    for (const Vec3& u : s.U().internalToHost()) umax = std::max(umax, std::sqrt(dot(u, u)));
    CHECK(umax < vela::test::tol(1e-10, 1e-4));
    // p = p_rgh + rhok g.h with rhok = 1, shifted to 0 in cell 0: the
    // hydrostatic difference between rows is g times the row spacing.
    const std::vector<scalar> p = s.pStatic().internalToHost();
    CHECK(std::abs(p[0]) < vela::test::tol(1e-10, 1e-4));
    const double dy = 1.0 / kN;
    CHECK(std::abs((p[0] - p[kN]) - 9.81 * dy) < vela::test::tol(1e-9, 1e-4));
}

struct Result {
    std::vector<scalar> T, p;
    std::vector<Vec3> U;
};

Result runHeated(const std::string& dir, bool steady, double nu, int nSteps) {
    writeCavity(dir, steady, 310, 290, nu, nSteps);
    std::ostringstream log;
    Result r;
    if (steady) {
        solvers::BoussinesqSimpleSolver s(dir, log);
        CHECK(s.run() == 0);
        r = {s.T().internalToHost(), s.p().internalToHost(), s.U().internalToHost()};
    } else {
        solvers::BoussinesqPimpleSolver s(dir, log);
        CHECK(s.run() == 0);
        r = {s.T().internalToHost(), s.p().internalToHost(), s.U().internalToHost()};
    }
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

// slack: how far T may leave the wall temperatures.
void checkConvectionCell(const Result& r, double slack = vela::test::tol(1e-9, 1e-3)) {
    // Rising next to the hot (left) wall, sinking next to the cold one, at
    // mid-height; T within the wall temperatures.
    const label mid = (kN / 2) * kN;
    CHECK(r.U[mid].y > 0);
    CHECK(r.U[mid + kN - 1].y < 0);
    const auto [tmin, tmax] = std::minmax_element(r.T.begin(), r.T.end());
    CHECK(*tmin > 290 - slack);
    CHECK(*tmax < 310 + slack);
}

void testHeatedCavity() {
    TempDir d1("boussinesqHot1"), d2("boussinesqHot2"), d3("boussinesqHot3");
    const Result a = runHeated(d1.str(), false, 1e-3, 20);
    checkConvectionCell(a);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runHeated(d2.str(), false, 1e-3, 20);
    CHECK(sameBits(a.T, b.T) && sameBits(a.p, b.p) && sameBits(a.U, b.U));
    const Result c = runHeated(d3.str(), false, std::nextafter(1e-3, 1.0), 20);
    CHECK(!(sameBits(a.T, c.T) && sameBits(a.p, c.p) && sameBits(a.U, c.U)));
}

void testSteadyCavity() {
    TempDir d("boussinesqSteady");
    checkConvectionCell(runHeated(d.str(), true, 1e-3, 100));
}

// ------------------------------------------------- compressible (air)

void writeAirCavity(const std::string& c, bool steady, double Thot, double Tcold, double mu, int nSteps) {
    writeMesh(c, kN, kN, {1, 1, 0.05},
              {{"hot", "wall"},
               {"cold", "wall"},
               {"adiabatic", "wall"},
               {"adiabatic", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    const std::string app = steady ? "buoyantSimpleFoam" : "buoyantPimpleFoam";
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") + "application " + app +
                                             ";\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime " +
                                             std::to_string(steady ? nSteps : nSteps / 20.0) + ";\ndeltaT " +
                                             (steady ? "1" : "0.05") +
                                             ";\nwriteControl timeStep;\nwriteInterval 100000;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") + "ddtSchemes { default " +
                  (steady ? "steadyState" : "Euler") +
                  "; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) bounded Gauss upwind; div(phi,h) bounded Gauss upwind; "
                  "div(phi,K) bounded Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-6";
    std::string sol = header("dictionary", "system", "fvSolution") +
                      "solvers\n{\n    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " + tol +
                      "; relTol 0; }\n    \"rho.*\" { solver diagonal; }\n"
                      "    \"(U|h).*\" { solver PBiCGStab; preconditioner DILU; tolerance " + tol +
                      "; relTol 0; }\n}\n";
    if (steady) {
        sol += "SIMPLE { momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 1e5; }\n"
               "relaxationFactors { fields { rho 1; p_rgh 0.7; } equations { U 0.3; h 0.3; } }\n";
    } else {
        sol += "PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; "
               "pRefCell 0; pRefValue 1e5; }\n";
    }
    writeText(c + "/system/fvSolution", sol);
    writeText(c + "/constant/thermophysicalProperties",
              header("dictionary", "constant", "thermophysicalProperties") +
                  "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; "
                  "equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }\n"
                  "mixture { specie { molWeight 28.9; } thermodynamics { Cp 1000; Hf 0; } "
                  "transport { mu " +
                  num(mu) + "; Pr 0.7; } }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    \"(hot|cold|adiabatic)\" { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    for (const char* pn : {"p", "p_rgh"}) {
        const std::string bc = std::string(pn) == "p" ? "calculated" : "fixedFluxPressure";
        writeText(c + "/0/" + pn, header("volScalarField", "0", pn) +
                                      "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\nboundaryField\n{\n"
                                      "    \"(hot|cold|adiabatic)\" { type " +
                                      bc + "; value uniform 1e5; }\n    frontAndBack { type empty; }\n}\n");
    }
    writeText(c + "/0/T", header("volScalarField", "0", "T") +
                              "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\nboundaryField\n{\n"
                              "    hot { type fixedValue; value uniform " +
                              num(Thot) + "; }\n    cold { type fixedValue; value uniform " + num(Tcold) +
                              "; }\n    adiabatic { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
}

void testStillAir() {
    TempDir d("buoyantStill");
    writeAirCavity(d.str(), false, 300, 300, 1e-3, 40);
    std::ostringstream log;
    solvers::BuoyantPimpleSolver s(d.str(), log);
    CHECK(s.run() == 0);
    scalar umax = 0;
    for (const Vec3& u : s.U().internalToHost()) umax = std::max(umax, std::sqrt(dot(u, u)));
    // Started at a uniform pressure: the start-up pressure waves leave
    // ~2.6 mm/s after 2 s.
    CHECK(umax < 1e-2);
    // p falls by rho g dy per row (rho ~ 1.16 kg/m^3).
    const std::vector<scalar> p = s.thermoPressure().internalToHost();
    const std::vector<scalar> rho = s.rho().internalToHost();
    const double dy = 1.0 / kN;
    const double rhoMid = 0.5 * (rho[0] + rho[kN]);
    CHECK(rho[0] > 1.1 && rho[0] < 1.2);
    CHECK(std::abs((p[0] - p[kN]) - rhoMid * 9.81 * dy) < 1e-3 * rhoMid * 9.81 * dy);
}

Result runAir(const std::string& dir, bool steady, double mu, int nSteps, double* mass = nullptr) {
    writeAirCavity(dir, steady, 310, 290, mu, nSteps);
    std::ostringstream log;
    Result r;
    const auto collect = [&](const solvers::BuoyantSolver& s) {
        r = {s.T().internalToHost(), s.p().internalToHost(), s.U().internalToHost()};
        if (mass) {
            const std::vector<scalar> rho = s.rho().internalToHost();
            *mass = 0;
            for (scalar x : rho) *mass += x;
        }
    };
    if (steady) {
        solvers::BuoyantSimpleSolver s(dir, log);
        CHECK(s.run() == 0);
        collect(s);
    } else {
        solvers::BuoyantPimpleSolver s(dir, log);
        CHECK(s.run() == 0);
        collect(s);
    }
    return r;
}

void testHeatedAir() {
    TempDir d1("buoyantHot1"), d2("buoyantHot2"), d3("buoyantHot3");
    const Result a = runAir(d1.str(), false, 1e-3, 20);
    checkConvectionCell(a, 10);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runAir(d2.str(), false, 1e-3, 20);
    CHECK(sameBits(a.T, b.T) && sameBits(a.p, b.p) && sameBits(a.U, b.U));
    const Result c = runAir(d3.str(), false, std::nextafter(1e-3, 1.0), 20);
    CHECK(!(sameBits(a.T, c.T) && sameBits(a.p, c.p) && sameBits(a.U, c.U)));
}

void testSteadyAir() {
    TempDir d("buoyantSteady");
    double mass = 0;
    checkConvectionCell(runAir(d.str(), true, 1e-3, 100, &mass), 1);
    // The closed cavity keeps its initial mass (uniform 1e5 Pa at 300 K; rho
    // lags the last pressure level by one thermo update, as in OpenFOAM).
    const double rho0 = 1e5 / (8314.47006650545 / 28.9 * 300);
    CHECK(std::abs(mass / (kN * kN) - rho0) < 1e-4 * rho0);
}

}  // namespace

static void run() {
    testStillFluid();
    testHeatedCavity();
    testSteadyCavity();
    // The compressible solvers need double precision: single precision
    // cannot resolve pressure corrections against an absolute pressure of
    // 1e5 Pa (as in test_compressible).
    if (sizeof(scalar) == sizeof(double)) {
        testStillAir();
        testHeatedAir();
        testSteadyAir();
    }
}

VELA_TEST_MAIN(run)
