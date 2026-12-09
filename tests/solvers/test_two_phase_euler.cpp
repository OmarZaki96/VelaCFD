// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Euler-Euler two-phase solver (twoPhaseEulerFoam): a water column on the
// left of a closed air-filled box collapses (a dam break with two velocity
// fields, air bubbles and water droplets, every interfacial model of the
// bubbleColumn tutorial). The air fraction stays in [0, 1], the water
// volume is kept up to the compressibility of the water, the water spreads
// to the right and its velocity points down at the column top, and the run
// is repeatable bit for bit while a one-ULP change of the water density
// changes the bits (determinism gate). The same box runs as a
// reactingTwoPhaseEulerFoam case (basicTwoPhaseSystem). Field accuracy
// against OpenFOAM is checked by
// tests/multiphase/two_phase_euler_openfoam_validation.sh and
// tests/multiphase/reacting_two_phase_euler_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iterator>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/two_phase_euler.hpp"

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

std::string thermo(const std::string& thermoType, const std::string& eos, const std::string& mixture) {
    return "thermoType\n{\n    type heRhoThermo;\n    mixture pureMixture;\n    transport const;\n    thermo " +
           thermoType + ";\n    equationOfState " + eos +
           ";\n    specie specie;\n    energy sensibleInternalEnergy;\n}\n"
           "mixture\n{\n" +
           mixture + "}\n";
}

// 0.4 x 0.2 m closed box: water fills the left quarter, air the rest.
void writeBox(const std::string& c, const std::string& waterRho, const std::string& dragModel) {
    writeMesh(c, nx, ny, {0.4, 0.2, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application twoPhaseEulerFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 0.05;\ndeltaT 0.0025;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\nadjustTimeStep no;\n"
                                             "maxCo 0.5;\nmaxDeltaT 1;\n");
    writeText(
        c + "/system/fvSchemes",
        header("dictionary", "system", "fvSchemes") +
            "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
            "divSchemes\n{\n    default none;\n    div(phi,alpha.air) Gauss vanLeer;\n"
            "    div(phir,alpha.air) Gauss vanLeer;\n"
            "    \"div\\(alphaRhoPhi.*,U.*\\)\" Gauss limitedLinearV 1;\n"
            "    \"div\\(phi.*,U.*\\)\" Gauss limitedLinearV 1;\n"
            "    \"div\\(alphaRhoPhi.*,(h|e).*\\)\" Gauss linear;\n"
            "    \"div\\(alphaRhoPhi.*,K.*\\)\" Gauss linear;\n"
            "    \"div\\(alphaPhi.*,p\\)\" Gauss linear;\n"
            "    \"div\\(\\(\\(\\(alpha.*\\*thermo:rho.*\\)\\*nuEff.*\\)\\*dev2\\(T\\(grad\\(U.*\\)\\)\\)\\)\\)\" "
            "Gauss linear;\n}\n"
            "laplacianSchemes { default Gauss linear uncorrected; }\n"
            "interpolationSchemes { default linear; }\nsnGradSchemes { default uncorrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(
        c + "/system/fvSolution",
        header("dictionary", "system", "fvSolution") +
            "solvers\n{\n"
            "    alpha.air { nAlphaCorr 1; nAlphaSubCycles 2; }\n"
            "    \"p_rgh.*\" { solver PCG; preconditioner DIC; tolerance " +
            tol +
            "; relTol 0; }\n"
            "    \"(U|e).*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
            tol +
            "; relTol 0; minIter 1; }\n}\n"
            "PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 1e5; }\n"
            "relaxationFactors { equations { \".*\" 1; } }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    for (const char* ph : {"air", "water"}) {
        writeText(
            c + "/constant/turbulenceProperties." + ph,
            header("dictionary", "constant", std::string("turbulenceProperties.") + ph) + "simulationType laminar;\n");
    }
    writeText(c + "/constant/thermophysicalProperties.air",
              header("dictionary", "constant", "thermophysicalProperties.air") +
                  thermo("hConst", "perfectGas",
                         "    specie { molWeight 28.9; }\n    thermodynamics { Cp 1007; Hf 0; }\n"
                         "    transport { mu 1.84e-05; Pr 0.7; }\n"));
    writeText(c + "/constant/thermophysicalProperties.water",
              header("dictionary", "constant", "thermophysicalProperties.water") +
                  thermo("eConst", "perfectFluid",
                         "    specie { molWeight 18; }\n    equationOfState { R 3000; rho0 " + waterRho +
                             "; }\n    thermodynamics { Cv 4195; Hf 0; }\n"
                             "    transport { mu 3.645e-4; Pr 2.289; }\n"));
    const std::string pair =
        "    (air in water)\n    {\n        type %;\n        residualRe 1e-3;\n"
        "        swarmCorrection { type none; }\n    }\n";
    const auto dragEntry = [&](const std::string& p) {
        std::string s = pair;
        s.replace(s.find("air in water"), 12, p);
        s.replace(s.find('%'), 1, dragModel);
        return s;
    };
    writeText(c + "/constant/phaseProperties",
              header("dictionary", "constant", "phaseProperties") +
                  "phases (air water);\n"
                  "air\n{\n    diameterModel isothermal;\n    isothermalCoeffs { d0 3e-3; p0 1e5; }\n"
                  "    residualAlpha 1e-6;\n}\n"
                  "water\n{\n    diameterModel constant;\n    constantCoeffs { d 1e-4; }\n"
                  "    residualAlpha 1e-6;\n}\n"
                  "blending\n{\n    default\n    {\n        type linear;\n"
                  "        maxFullyDispersedAlpha.air 0.3;\n        maxPartlyDispersedAlpha.air 0.5;\n"
                  "        maxFullyDispersedAlpha.water 0.3;\n        maxPartlyDispersedAlpha.water 0.5;\n"
                  "    }\n}\n"
                  "sigma ( (air and water) 0.07 );\n"
                  "aspectRatio\n(\n    (air in water) { type constant; E0 1.0; }\n"
                  "    (water in air) { type constant; E0 1.0; }\n);\n"
                  "drag\n(\n" +
                  dragEntry("air in water") + dragEntry("water in air") +
                  "    (air and water)\n    {\n        type segregated;\n        residualAlpha 1e-6;\n"
                  "        m 0.5;\n        n 8;\n        swarmCorrection { type none; }\n    }\n);\n"
                  "virtualMass\n(\n    (air in water) { type constantCoefficient; Cvm 0.5; }\n"
                  "    (water in air) { type constantCoefficient; Cvm 0.5; }\n);\n"
                  "heatTransfer\n(\n    (air in water) { type RanzMarshall; residualAlpha 1e-4; }\n"
                  "    (water in air) { type RanzMarshall; residualAlpha 1e-4; }\n);\n"
                  "lift ( );\nwallLubrication ( );\nturbulentDispersion ( );\npMin 10000;\n");
    const std::string walls = "boundaryField\n{\n    walls { type %; }\n    frontAndBack { type empty; }\n}\n";
    const auto bf = [&](const std::string& type) {
        std::string s = walls;
        s.replace(s.find('%'), 1, type);
        return s;
    };
    for (const char* ph : {"air", "water"}) {
        writeText(c + "/0/U." + ph, header("volVectorField", "0", std::string("U.") + ph) +
                                        "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n" +
                                        bf("fixedValue; value uniform (0 0 0)"));
        writeText(c + "/0/T." + ph, header("volScalarField", "0", std::string("T.") + ph) +
                                        "dimensions [0 0 0 1 0 0 0];\ninternalField uniform " +
                                        (std::string(ph) == "air" ? "300" : "350") + ";\n" + bf("zeroGradient"));
    }
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\n" +
                              bf("calculated; value uniform 1e5"));
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\n" +
                                  bf("fixedFluxPressure; value uniform 1e5"));
    std::string a;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) a += i < nx / 4 ? "0\n" : "1\n";
    writeText(c + "/0/alpha.air", header("volScalarField", "0", "alpha.air") +
                                      "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                      std::to_string(nx * ny) + "\n(\n" + a + ")\n;\n" + bf("zeroGradient"));
}

struct Result {
    std::vector<scalar> alpha, T;
    std::vector<Vec3> Uw, Ua;
    double water0 = 0, water1 = 0, x0 = 0, x1 = 0;
};

// Water volume (in cells) and its mean x position (in cells).
void moments(const std::vector<scalar>& airFraction, double& volume, double& x) {
    volume = 0;
    double s = 0;
    for (std::size_t c = 0; c < airFraction.size(); ++c) {
        const double w = 1 - static_cast<double>(airFraction[c]);
        volume += w;
        s += w * static_cast<double>(c % static_cast<std::size_t>(nx));
    }
    x = s / volume;
}

std::string readText(const std::string& f) {
    std::ifstream in(f);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

void replaceOnce(std::string& s, const std::string& a, const std::string& b) {
    const std::size_t k = s.find(a);
    CHECK(k != std::string::npos);
    if (k != std::string::npos) s.replace(k, a.size(), b);
}

// The box as a reactingTwoPhaseEulerFoam case: a basicTwoPhaseSystem of
// pure phases, blending by the continuous fractions, surfaceTension.
void makeReacting(const std::string& c) {
    const std::string cd = c + "/system/controlDict";
    std::string s = readText(cd);
    replaceOnce(s, "application twoPhaseEulerFoam;", "application reactingTwoPhaseEulerFoam;");
    writeText(cd, s);
    const std::string f = c + "/constant/phaseProperties";
    s = readText(f);
    replaceOnce(s, "phases (air water);", "type basicTwoPhaseSystem;\nphases (air water);");
    replaceOnce(s, "air\n{\n", "air\n{\n    type purePhaseModel;\n");
    replaceOnce(s, "water\n{\n", "water\n{\n    type purePhaseModel;\n");
    for (const char* ph : {"air", "water"}) {
        replaceOnce(s, std::string("maxFullyDispersedAlpha.") + ph + " 0.3;",
                    std::string("minFullyContinuousAlpha.") + ph + " 0.7;");
        replaceOnce(s, std::string("maxPartlyDispersedAlpha.") + ph + " 0.5;",
                    std::string("minPartlyContinuousAlpha.") + ph + " 0.5;");
    }
    replaceOnce(s, "sigma ( (air and water) 0.07 );",
                "surfaceTension ( (air and water) { type constant; sigma 0.07; } );\nphaseTransfer ( );");
    writeText(f, s);
}

Result runBox(const std::string& dir, const std::string& waterRho, bool reacting = false) {
    writeBox(dir, waterRho, "SchillerNaumann");
    if (reacting) makeReacting(dir);
    std::ostringstream log;
    solvers::TwoPhaseEulerSolver s(dir, log);
    CHECK(s.reacting() == reacting);
    Result r;
    moments(s.phase(0).alpha->internalToHost(), r.water0, r.x0);
    CHECK(s.run() == 0);
    r.alpha = s.phase(0).alpha->internalToHost();
    moments(r.alpha, r.water1, r.x1);
    r.T = s.phase(1).thermo->T().internalToHost();
    r.Uw = s.phase(1).U->internalToHost();
    r.Ua = s.phase(0).U->internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameResult(const Result& a, const Result& b) {
    return sameBits(a.alpha, b.alpha) && sameBits(a.T, b.T) && sameBits(a.Uw, b.Uw) && sameBits(a.Ua, b.Ua);
}

void testDamBreak(bool reacting) {
    TempDir d1("euler1"), d2("euler2"), d3("euler3");
    const Result a = runBox(d1.str(), "1027", reacting);
    const double tol = vela::test::tol(1e-12, 1e-5);
    const auto [mn, mx] = std::minmax_element(a.alpha.begin(), a.alpha.end());
    CHECK(*mn > -tol);
    CHECK(*mx < 1 + tol);
    // Closed box: the water volume changes only with its density.
    CHECK(std::abs(a.water1 - a.water0) < 1e-4 * a.water0);
    // The column collapses: the water moves right, and it falls at the top
    // of the column.
    CHECK(a.x1 > a.x0 + 0.05);
    const std::size_t top = static_cast<std::size_t>((ny - 1) * nx + 1);
    CHECK(a.Uw[top].y < 0);
    for (scalar t : a.T) CHECK(t > 299 && t < 351);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runBox(d2.str(), "1027", reacting);
    CHECK(sameResult(a, b));
    const Result c = runBox(d3.str(), num(std::nextafter(1027.0, 2000.0)), reacting);
    CHECK(!sameResult(a, c));
}

void testRefusesUnknownDrag() {
    TempDir d("euler4");
    writeBox(d.str(), "1027", "SyamlalOBrien");
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::TwoPhaseEulerSolver s(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("SyamlalOBrien") != std::string::npos;
    }
    CHECK(refused);
}

// An interfacial force model Vela does not have is refused by name.
void testRefusesUnknownLift() {
    TempDir d("euler5");
    writeBox(d.str(), "1027", "SchillerNaumann");
    const std::string f = d.str() + "/constant/phaseProperties";
    std::ifstream in(f);
    std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string empty = "lift ( );";
    s.replace(s.find(empty), empty.size(), "lift ( (air in water) { type Moraga; } );");
    writeText(f, s);
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::TwoPhaseEulerSolver s2(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("Moraga") != std::string::npos;
    }
    CHECK(refused);
}

// reactingTwoPhaseEulerFoam: turbulent dispersion is not implemented in
// this mode yet and is refused.
void testReactingRefusesPhaseTransfer() {
    TempDir d("euler6");
    writeBox(d.str(), "1027", "SchillerNaumann");
    makeReacting(d.str());
    const std::string f = d.str() + "/constant/phaseProperties";
    std::string s = readText(f);
    replaceOnce(s, "phaseTransfer ( );", "phaseTransfer ( (air in water) { type spherical; } );");
    writeText(f, s);
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::TwoPhaseEulerSolver s2(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("reactingTwoPhaseEulerFoam") != std::string::npos;
    }
    CHECK(refused);
}

void testThermalPhaseChangeRefusesSaturationModel() {
    TempDir d("euler7");
    writeBox(d.str(), "1027", "SchillerNaumann");
    makeReacting(d.str());
    const std::string f = d.str() + "/constant/phaseProperties";
    std::string s = readText(f);
    replaceOnce(s, "type basicTwoPhaseSystem;",
                "type thermalPhaseChangeTwoPhaseSystem;\nphaseChange on;\n"
                "saturationModel { type polynomial; C<8> (0 0 0 0 0 0 0 0); }");
    writeText(f, s);
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::TwoPhaseEulerSolver s2(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("saturation model polynomial") != std::string::npos;
    }
    CHECK(refused);
}

void testInterfaceCompositionRefusesHenry() {
    // Henry needs a multi-component liquid (const/eConst species), which is
    // not implemented: the case is refused by name.
    TempDir d("euler8");
    writeBox(d.str(), "1027", "SchillerNaumann");
    makeReacting(d.str());
    const std::string f = d.str() + "/constant/phaseProperties";
    std::string s = readText(f);
    replaceOnce(s, "type basicTwoPhaseSystem;",
                "type interfaceCompositionPhaseChangeTwoPhaseSystem;\n"
                "heatTransfer.air ((air in water) { type spherical; residualAlpha 1e-4; });\n"
                "heatTransfer.water ((air in water) { type RanzMarshall; residualAlpha 1e-4; });\n"
                "massTransfer.water ((air in water) { type Frossling; Le 1; });\n"
                "interfaceComposition ((water in air) { type Henry; species (air); k (1.5e-2); Le 1; });");
    writeText(f, s);
    std::ostringstream log;
    bool refused = false;
    try {
        solvers::TwoPhaseEulerSolver s2(d.str(), log);
    } catch (const io::UnsupportedError& e) {
        refused = std::string(e.what()).find("model Henry") != std::string::npos;
    }
    CHECK(refused);
}

void testFaceMomentumRefusals() {
    // faceMomentum yes is implemented for reactingTwoPhaseEulerFoam cases
    // only: a twoPhaseEulerFoam case with it is refused by name, a reacting
    // one constructs.
    for (const bool reacting : {false, true}) {
        TempDir d(reacting ? "euler9r" : "euler9");
        writeBox(d.str(), "1027", "SchillerNaumann");
        if (reacting) makeReacting(d.str());
        const std::string f = d.str() + "/system/fvSolution";
        std::string s = readText(f);
        replaceOnce(s, "PIMPLE { nOuterCorrectors 2;", "PIMPLE { faceMomentum yes; nOuterCorrectors 2;");
        writeText(f, s);
        std::ostringstream log;
        bool refused = false;
        try {
            solvers::TwoPhaseEulerSolver s2(d.str(), log);
        } catch (const io::UnsupportedError& e) {
            refused = std::string(e.what()).find("faceMomentum") != std::string::npos;
        }
        CHECK(refused == !reacting);
    }
}

}  // namespace

static void run() {
    testDamBreak(false);
    testDamBreak(true);
    testReactingRefusesPhaseTransfer();
    testThermalPhaseChangeRefusesSaturationModel();
    testInterfaceCompositionRefusesHenry();
    testFaceMomentumRefusals();
    testRefusesUnknownDrag();
    testRefusesUnknownLift();
}

VELA_TEST_MAIN(run)
