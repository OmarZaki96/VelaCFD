// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Compressible solvers: thermophysical relations (perfect gas, hConst /
// eConst, const / Sutherland, the Newton inversion of the energy), and a
// determinism gate for rhoPimpleFoam (backward, heRhoThermo, Sutherland,
// two outer correctors, SIMPLEC, GAMG): the run repeated on the same device
// gives bit-identical fields, and As moved by one ULP gives different bits.
// Field accuracy against OpenFOAM is checked by
// tests/compressible/openfoam_validation.sh.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/compressible.hpp"
#include "vela/thermo/fluid_thermo.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

thermo::ThermoProperties air(int capacity, int energy, int transport) {
    thermo::ThermoProperties t;
    t.capacity = capacity;
    t.energy = energy;
    t.transport = transport;
    t.R = static_cast<scalar>(thermo::universalGasConstant() / 28.9);
    t.c = capacity == thermo::ThermoProperties::hConst ? scalar(1007) : scalar(720);
    t.mu0 = scalar(1.8e-5);
    t.rPr = scalar(1 / 0.7);
    t.As = scalar(1.4792e-6);
    t.Ts = scalar(116);
    return t;
}

void testThermoRelations() {
    using TP = thermo::ThermoProperties;
    // OpenFOAM's RR from its controlDict constants.
    CHECK(std::abs(thermo::universalGasConstant() - 8314.47006650545) < 1e-8);
    const scalar p = scalar(1e5), T = scalar(300);
    for (int cap : {int(TP::hConst), int(TP::eConst)})
        for (int en : {int(TP::sensibleEnthalpy), int(TP::sensibleInternalEnergy)})
            for (int tr : {int(TP::constTransport), int(TP::sutherland)}) {
                const TP t = air(cap, en, tr);
                // Perfect gas.
                CHECK(std::abs(t.rho(p, T) * t.R * T - p) < 1e-9 * p);
                CHECK(std::abs(t.Cp(p, T) - t.Cv(p, T) - t.R) < 1e-9);
                CHECK(std::abs(t.Hs(p, T) - t.Es(p, T) - p / t.rho(p, T)) < vela::test::tol(1e-12, 1e-5) * t.Hs(p, T));
                // The Newton inversion recovers the temperature.
                const scalar he = t.HE(p, scalar(450));
                const scalar Tn = t.THE(he, p, T);
                CHECK(std::abs(Tn - scalar(450)) < scalar(1e-6));
                CHECK(t.mu(p, T) > 0 && t.alphah(p, T) > 0);
                CHECK(std::abs(t.CpByCpv(p, T) * t.Cpv(p, T) - t.Cp(p, T)) < 1e-9);
            }
    // Sutherland at Ts: mu = As sqrt(Ts) / 2.
    const TP s = air(TP::hConst, TP::sensibleEnthalpy, TP::sutherland);
    CHECK(std::abs(s.mu(p, s.Ts) - s.As * std::sqrt(s.Ts) / 2) < 1e-15);
    // An unreachable energy reports failure.
    CHECK(s.THE(scalar(1e3), p, scalar(-1)) < 0);
}

struct Result {
    std::vector<Vec3> U;
    std::vector<scalar> p, T, rho, phi;
};

Result runCavity(const std::string& c, double As) {
    writeMesh(c, 16, 16, {0.1, 0.1, 0.01},
              {{"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"movingWall", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application rhoPimpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 0.005;\ndeltaT 0.0005;\nwriteControl timeStep;\n"
                                             "writeInterval 1000;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default backward; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div(phi,K) Gauss linear; "
                  "div(phi,h) Gauss limitedLinear 1; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-9" : "1e-6";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    \"p|pFinal\" { solver GAMG; smoother GaussSeidel; tolerance " + tol +
                  "; relTol 0.01; }\n"
                  "    \"rho.*\" { solver diagonal; }\n"
                  "    \"(U|h)(|Final)\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0.1; }\n}\n"
                  "PIMPLE { nOuterCorrectors 2; nCorrectors 2; consistent yes; pMin 5e4; pMax 2e5; }\n"
                  "relaxationFactors { equations { \".*\" 1; } }\n");
    char asText[64];
    std::snprintf(asText, sizeof(asText), "%.17g", As);
    writeText(c + "/constant/thermophysicalProperties",
              header("dictionary", "constant", "thermophysicalProperties") +
                  "thermoType { type heRhoThermo; mixture pureMixture; transport sutherland; thermo hConst; "
                  "equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }\n"
                  "mixture { specie { molWeight 28.9; } thermodynamics { Cp 1007; Hf 0; } "
                  "transport { As " +
                  asText + "; Ts 116; } }\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    movingWall { type fixedValue; value uniform (10 0 0); }\n"
                              "    fixedWalls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\nboundaryField\n{\n"
                              "    movingWall { type zeroGradient; }\n    fixedWalls { type zeroGradient; }\n"
                              "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/T", header("volScalarField", "0", "T") +
                              "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\nboundaryField\n{\n"
                              "    movingWall { type fixedValue; value uniform 350; }\n"
                              "    fixedWalls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
    std::ostringstream log;
    solvers::RhoPimpleSolver s(c, log);
    CHECK(s.run() == 0);
    std::vector<scalar> phi = s.phi().toHost();
    phi.resize(static_cast<std::size_t>(s.phi().context().view().nActiveFaces));
    return {s.U().internalToHost(), s.p().internalToHost(), s.T().internalToHost(), s.rho().internalToHost(), phi};
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameBits(const Result& a, const Result& b) {
    return sameBits(a.U, b.U) && sameBits(a.p, b.p) && sameBits(a.T, b.T) && sameBits(a.rho, b.rho) &&
           sameBits(a.phi, b.phi);
}

void testRepeatable() {
    const scalar As = scalar(1.4792e-6);
    TempDir d1("compressible1"), d2("compressible2"), d3("compressible3");
    const Result a = runCavity(d1.str(), static_cast<double>(As));
    // The wall heats the gas and the lid drives it.
    scalar Tmax = 0;
    for (scalar t : a.T) Tmax = std::max(Tmax, t);
    CHECK(Tmax > scalar(300) && Tmax < scalar(350));
    const Result b = runCavity(d2.str(), static_cast<double>(As));
    CHECK(sameBits(a, b));
    const Result c = runCavity(d3.str(), static_cast<double>(std::nextafter(As, scalar(1))));
    CHECK(!sameBits(a, c));
}

}  // namespace

static void run() {
    testThermoRelations();
    // Single precision cannot resolve pressure corrections against an
    // absolute pressure of 1e5 Pa (the linear solvers stall), so the solver
    // run is checked in double-precision builds only.
    if (sizeof(scalar) == sizeof(double)) testRepeatable();
}

VELA_TEST_MAIN(run)
