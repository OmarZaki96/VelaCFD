// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N-phase Euler-Euler solver (multiphaseEulerFoam): a water column on the
// left of a closed box collapses over a layer of oil, under air (three
// velocity fields; blended and plain drag, virtual mass,
// surface tension and interface compression). Each phase fraction stays in
// [0, 1] and they sum to one, the water and oil volumes are kept, the water
// spreads to the right and falls at the top of the column, and the run is
// repeatable bit for bit while a one-ULP change of the water density
// changes the bits (determinism gate). Field accuracy against OpenFOAM is
// checked by tests/multiphase/multiphase_euler_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/multiphase_euler.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

const label nx = 16, ny = 8;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

std::string phase(const std::string& name, const std::string& rho, const std::string& nu, const std::string& d) {
    return "    " + name + "\n    {\n        rho " + rho + ";\n        nu " + nu +
           ";\n        kappa 0;\n        Cp 0;\n        diameterModel constant;\n"
           "        constantCoeffs { d " +
           d + "; }\n    }\n";
}

std::string blended(const std::string& a, const std::string& b) {
    return "    (" + a + " " + b + ")\n    {\n        type blended;\n        " + a +
           " { type SchillerNaumann; residualPhaseFraction 0; residualSlip 0; }\n        " + b +
           " { type SchillerNaumann; residualPhaseFraction 0; residualSlip 0; }\n"
           "        residualPhaseFraction 1e-3;\n        residualSlip 1e-3;\n    }\n";
}

// 0.4 x 0.2 m closed box: water fills the left quarter, oil the bottom
// quarter of the right half, air the rest.
void writeBox(const std::string& c, const std::string& waterRho, const std::string& oilAirDrag) {
    writeMesh(c, nx, ny, {0.4, 0.2, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application multiphaseEulerFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 0.05;\ndeltaT 0.0025;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\nadjustTimeStep no;\n"
                                             "maxCo 0.5;\nmaxDeltaT 1;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes\n{\n    \"div\\(phi,alpha.*\\)\" Gauss vanLeer;\n"
                  "    \"div\\(phir,alpha.*,alpha.*\\)\" Gauss vanLeer;\n"
                  "    \"div\\(alphaPhi.*,U.*\\)\" Gauss limitedLinearV 1;\n    div(Rc) Gauss linear;\n"
                  "    \"div\\(phi.*,U.*\\)\" Gauss limitedLinearV 1;\n}\n"
                  "laplacianSchemes { default Gauss linear uncorrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default uncorrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n"
                  "    \"alpha.*\" { nAlphaSubCycles 2; }\n"
                  "    \"(p_rgh|pcorr).*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n}\n"
                  "PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }\n"
                  "relaxationFactors { equations { \"U.*\" 1; } }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "phases\n(\n" +
                  phase("water", waterRho, "1e-06", "1e-3") + phase("oil", "500", "1e-06", "1e-3") +
                  phase("air", "1", "1.48e-05", "3e-3") +
                  ");\n"
                  "sigmas\n(\n    (air water) 0.07\n    (air oil) 0.07\n    (water oil) 0\n);\n"
                  "interfaceCompression\n(\n    (air water) 1\n    (air oil) 1\n    (water oil) 0\n);\n"
                  "virtualMass\n(\n    (air water) 0.5\n);\n"
                  "drag\n(\n" +
                  blended("air", "water") + "    (air oil)\n    {\n        type " + oilAirDrag +
                  ";\n        residualPhaseFraction 1e-3;\n        residualSlip 1e-3;\n    }\n" +
                  blended("water", "oil") +
                  ");\n"
                  "transportModel Newtonian;\nnu 0;\n");
    const std::string walls = "boundaryField\n{\n    walls { type %; }\n    frontAndBack { type empty; }\n}\n";
    const auto bf = [&](const std::string& type) {
        std::string s = walls;
        s.replace(s.find('%'), 1, type);
        return s;
    };
    std::string aw, ao, aa;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) {
            const bool water = i < nx / 4, oil = !water && i >= nx / 2 && j < ny / 4;
            aw += water ? "1\n" : "0\n";
            ao += oil ? "1\n" : "0\n";
            aa += water || oil ? "0\n" : "1\n";
        }
    const std::pair<const char*, const std::string*> alphas[] = {{"water", &aw}, {"oil", &ao}, {"air", &aa}};
    for (const auto& [ph, a] : alphas) {
        writeText(c + "/0/U." + ph, header("volVectorField", "0", std::string("U.") + ph) +
                                        "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n" +
                                        bf("fixedValue; value uniform (0 0 0)"));
        writeText(c + "/0/alpha." + ph, header("volScalarField", "0", std::string("alpha.") + ph) +
                                            "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                            std::to_string(nx * ny) + "\n(\n" + *a + ")\n;\n" + bf("zeroGradient"));
    }
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\n" +
                                  bf("fixedFluxPressure; value uniform 0"));
}

struct Result {
    std::vector<std::vector<scalar>> alpha;
    std::vector<Vec3> Uw;
    double water0 = 0, water1 = 0, oil0 = 0, oil1 = 0, x0 = 0, x1 = 0;
};

// Volume (in cells) of a phase and its mean x position (in cells).
void moments(const std::vector<scalar>& alpha, double& volume, double& x) {
    volume = 0;
    double s = 0;
    for (std::size_t c = 0; c < alpha.size(); ++c) {
        const double w = static_cast<double>(alpha[c]);
        volume += w;
        s += w * static_cast<double>(c % static_cast<std::size_t>(nx));
    }
    x = s / volume;
}

Result runBox(const std::string& dir, const std::string& waterRho) {
    writeBox(dir, waterRho, "SchillerNaumann");
    std::ostringstream log;
    solvers::MultiphaseEulerSolver s(dir, log);
    CHECK(s.nPhases() == 3);
    CHECK(s.phase(0).name == "water");
    Result r;
    double x = 0;
    moments(s.phase(0).alpha->internalToHost(), r.water0, r.x0);
    moments(s.phase(1).alpha->internalToHost(), r.oil0, x);
    CHECK(s.run() == 0);
    for (int i = 0; i < s.nPhases(); ++i) r.alpha.push_back(s.phase(i).alpha->internalToHost());
    moments(r.alpha[0], r.water1, r.x1);
    moments(r.alpha[1], r.oil1, x);
    r.Uw = s.phase(0).U->internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameResult(const Result& a, const Result& b) {
    if (!sameBits(a.Uw, b.Uw) || a.alpha.size() != b.alpha.size()) return false;
    for (std::size_t i = 0; i < a.alpha.size(); ++i)
        if (!sameBits(a.alpha[i], b.alpha[i])) return false;
    return true;
}

void testDamBreak() {
    TempDir d1("meuler1"), d2("meuler2"), d3("meuler3");
    const Result a = runBox(d1.str(), "1000");
    const double tol = vela::test::tol(1e-10, 1e-4);
    for (std::size_t c = 0; c < a.alpha[0].size(); ++c) {
        double sum = 0;
        for (const auto& al : a.alpha) {
            CHECK(al[c] > -tol);
            CHECK(al[c] < 1 + tol);
            sum += static_cast<double>(al[c]);
        }
        CHECK(std::abs(sum - 1) < tol);
    }
    // Closed box, incompressible phases: the volumes are kept.
    CHECK(std::abs(a.water1 - a.water0) < vela::test::tol(1e-6, 1e-3) * a.water0);
    CHECK(std::abs(a.oil1 - a.oil0) < vela::test::tol(1e-6, 1e-3) * a.oil0);
    // The column collapses: the water moves right, and it falls at the top
    // of the column.
    CHECK(a.x1 > a.x0 + 0.02);
    const std::size_t top = static_cast<std::size_t>((ny - 1) * nx + 1);
    CHECK(a.Uw[top].y < 0);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runBox(d2.str(), "1000");
    CHECK(sameResult(a, b));
    const Result c = runBox(d3.str(), num(std::nextafter(1000.0, 2000.0)));
    CHECK(!sameResult(a, c));
}

void testRefusesUnknownDrag() {
    TempDir d("meuler4");
    writeBox(d.str(), "1000", "Lain");
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::MultiphaseEulerSolver s(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("Lain") != std::string::npos;
    }
    CHECK(refused);
}

}  // namespace

static void run() {
    testDamBreak();
    testRefusesUnknownDrag();
}

VELA_TEST_MAIN(run)
