// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Compressible two-phase VOF solver (compressibleInterFoam):
//  * the liquid equations of state: perfectFluid (rho = rho0 + p/(R T)) and
//    rPolynomial (1/rho = C0 + C1 T + C2 T^2 - C3 p - C4 p T), with psi the
//    pressure derivative of rho at fixed T and Cp - Cv from OpenFOAM;
//  * a hot, high-pressure gas bubble in a closed water tank (a small
//    depthCharge2D): the bubble expands, alpha stays in [0, 1], the total
//    mass is kept to 5e-4, T stays physical, and the run is repeatable bit
//    for bit while a one-ULP change of the water's R changes the bits
//    (determinism gate).
// Field accuracy against OpenFOAM is checked by
// tests/multiphase/compressible_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/thermo/fluid_thermo.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

void testLiquidEquationsOfState() {
    using TP = thermo::ThermoProperties;
    const double p = 2e5, T = 320;
    TP pf;
    pf.eos = TP::perfectFluid;
    pf.capacity = TP::hConst;
    pf.energy = TP::sensibleInternalEnergy;
    pf.R = 3000;
    pf.rho0 = 1027;
    pf.c = 4195;
    CHECK(std::abs(pf.rho(p, T) - (1027 + p / (3000 * T))) < vela::test::tol(1e-12, 1e-6) * 1027);
    CHECK(std::abs(pf.psi(p, T) - 1 / (3000 * T)) < vela::test::tol(1e-12, 1e-6) / (3000 * T));
    // Cp - Cv = R (p/(rho R T))^2.
    const double x = p / (pf.rho(p, T) * 3000 * T);
    CHECK(std::abs(pf.Cp(p, T) - pf.Cv(p, T) - 3000 * x * x) < vela::test::tol(1e-10, 1e-3));

    TP rp;
    rp.eos = TP::rPolynomial;
    rp.capacity = TP::hConst;
    rp.energy = TP::sensibleInternalEnergy;
    const double C[5] = {0.001278, -2.1055e-06, 3.9689e-09, 4.3772e-13, -2.0225e-16};
    for (int i = 0; i < 5; ++i) rp.C[i] = static_cast<scalar>(C[i]);
    rp.c = 4195;
    const double r = 1 / (C[0] + C[1] * T + C[2] * T * T - C[3] * p - C[4] * p * T);
    CHECK(std::abs(rp.rho(p, T) - r) < vela::test::tol(1e-12, 1e-5) * r);
    if (sizeof(scalar) == sizeof(double)) {
        // psi = d rho / d p at fixed T.
        const double dp = 1e3;
        const double drdp = (rp.rho(p + dp, T) - rp.rho(p - dp, T)) / (2 * dp);
        CHECK(std::abs(rp.psi(p, T) - drdp) < 1e-6 * std::abs(drdp));
    }
    CHECK(rp.Cp(p, T) == rp.Cv(p, T));
}

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

std::string thermoDict(const std::string& eos, const std::string& specie, const std::string& eosDict,
                       const std::string& cp, const std::string& transport) {
    return "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; "
           "equationOfState " +
           eos + "; specie specie; energy sensibleInternalEnergy; }\nmixture { specie { molWeight " + specie + "; } " +
           eosDict + " thermodynamics { Cp " + cp + "; Hf 0; } transport { " + transport + " } }\n";
}

// A 0.5 x 1 m closed tank, water up to 0.75 m, a bubble of hot gas at
// 10 bar around (0.25, 0.25).
void writeDepthCharge(const std::string& c, const std::string& waterR) {
    const label nx = 12, ny = 24;
    writeMesh(c, nx, ny, {0.5, 1.0, 0.1},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application compressibleInterFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 0.002;\ndeltaT 0.0001;\n"
                                             "writeControl timeStep;\nwriteInterval 1000;\nadjustTimeStep no;\n"
                                             "maxCo 0.5;\nmaxAlphaCo 0.5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; "
                  "div(rhoPhi,U) Gauss upwind; div(rhoPhi,T) Gauss upwind; div(rhoPhi,K) Gauss upwind; "
                  "div(phi,p) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear uncorrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default uncorrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n"
                  "    \"alpha.water.*\" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr no; "
                  "nLimiterIter 5; }\n"
                  "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"(U|T).*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n}\n"
                  "PIMPLE { momentumPredictor no; transonic no; nOuterCorrectors 1; nCorrectors 2; "
                  "nNonOrthogonalCorrectors 0; }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/thermophysicalProperties",
              header("dictionary", "constant", "thermophysicalProperties") +
                  "phases (water air);\npMin 10000;\nsigma { type constant; sigma 0.07; }\n");
    writeText(c + "/constant/thermophysicalProperties.water",
              header("dictionary", "constant", "thermophysicalProperties.water") +
                  thermoDict("perfectFluid", "18.0", "equationOfState { R " + waterR + "; rho0 1027; }", "4195",
                             "mu 3.645e-4; Pr 2.289;"));
    writeText(c + "/constant/thermophysicalProperties.air",
              header("dictionary", "constant", "thermophysicalProperties.air") +
                  thermoDict("perfectGas", "28.9", "", "1007", "mu 1.84e-05; Pr 0.7;"));
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    std::string alpha, p, T;
    const double h = 0.5 / nx;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) {
            const double x = (i + 0.5) * h, y = (j + 0.5) * h;
            const bool bubble = (x - 0.25) * (x - 0.25) + (y - 0.25) * (y - 0.25) < 0.1 * 0.1;
            alpha += (bubble || y > 0.75) ? "0\n" : "1\n";
            p += bubble ? "1e6\n" : "1e5\n";
            T += bubble ? "578\n" : "300\n";
        }
    const auto field = [&](const std::string& name, const std::string& dims, const std::string& vals,
                           const std::string& wall) {
        writeText(c + "/0/" + name, header("volScalarField", "0", name) + "dimensions " + dims +
                                        ";\ninternalField nonuniform List<scalar> " + std::to_string(nx * ny) +
                                        "\n(\n" + vals + ")\n;\nboundaryField\n{\n    walls { " + wall +
                                        " }\n    frontAndBack { type empty; }\n}\n");
    };
    field("alpha.water", "[0 0 0 0 0 0 0]", alpha, "type zeroGradient;");
    field("p", "[1 -1 -2 0 0 0 0]", p, "type calculated; value uniform 1e5;");
    field("p_rgh", "[1 -1 -2 0 0 0 0]", p, "type fixedFluxPressure; value uniform 1e5;");
    field("T", "[0 0 0 1 0 0 0]", T, "type zeroGradient;");
}

struct Result {
    std::vector<scalar> alpha, p, T;
    std::vector<Vec3> U;
    double mass0 = 0, mass1 = 0, bubble0 = 0, bubble1 = 0;
};

double totalMass(const solvers::CompressibleInterSolver& s) {
    const std::vector<scalar> rho = s.rho().internalToHost();
    double m = 0;
    for (scalar r : rho) m += r;
    return m;
}

double gasVolume(const solvers::CompressibleInterSolver& s) {
    double v = 0;
    for (scalar a : s.alpha1().internalToHost()) v += 1 - a;
    return v;
}

Result runDepthCharge(const std::string& dir, const std::string& waterR) {
    writeDepthCharge(dir, waterR);
    std::ostringstream log;
    solvers::CompressibleInterSolver s(dir, log);
    Result r;
    r.mass0 = totalMass(s);
    r.bubble0 = gasVolume(s);
    CHECK(s.run() == 0);
    r.mass1 = totalMass(s);
    r.bubble1 = gasVolume(s);
    r.alpha = s.alpha1().internalToHost();
    r.p = s.p().internalToHost();
    r.T = s.T().internalToHost();
    r.U = s.U().internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

void testDepthCharge() {
    TempDir d1("cInter1"), d2("cInter2"), d3("cInter3");
    const Result a = runDepthCharge(d1.str(), "3000");
    // Mass: OpenFOAM's algorithm removes the mixture continuity error from
    // the momentum and temperature equations but does not enforce it; on
    // this coarse mesh it stays at 1e-4 of the total.
    CHECK(std::abs(a.mass1 - a.mass0) < 5e-4 * a.mass0);
    // The bubble expands and alpha stays bounded.
    CHECK(a.bubble1 > a.bubble0);
    CHECK(*std::min_element(a.alpha.begin(), a.alpha.end()) > -vela::test::tol(1e-9, 1e-4));
    CHECK(*std::max_element(a.alpha.begin(), a.alpha.end()) < 1 + vela::test::tol(1e-9, 1e-4));
    // The temperature stays physical (OpenFOAM, like this, overshoots the
    // initial 578 K at the bubble edge in the first milliseconds).
    CHECK(*std::min_element(a.T.begin(), a.T.end()) > 250);
    CHECK(*std::max_element(a.T.begin(), a.T.end()) < 800);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runDepthCharge(d2.str(), "3000");
    CHECK(sameBits(a.alpha, b.alpha) && sameBits(a.p, b.p) && sameBits(a.T, b.T) && sameBits(a.U, b.U));
    const Result c = runDepthCharge(d3.str(), num(std::nextafter(3000.0, 4000.0)));
    CHECK(!(sameBits(a.alpha, c.alpha) && sameBits(a.p, c.p) && sameBits(a.T, c.T) && sameBits(a.U, c.U)));
}

}  // namespace

static void run() {
    testLiquidEquationsOfState();
    testDepthCharge();
}

VELA_TEST_MAIN(run)
