// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Field files, system/ and constant/ dictionaries, and time directories.

#include <filesystem>

#include "io_test_util.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/box_mesh.hpp"

using namespace vela;
using namespace vela::io;
using vela::test::TempDir;
using vela::test::throwsParseError;
using vela::test::writeText;

namespace {

const char* kControlDict = R"X(
FoamFile { version 2.0; format ascii; class dictionary; location "system"; object controlDict; }
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.5;
deltaT          0.005;
writeControl    timeStep;
writeInterval   20;
purgeWrite      2;
writeFormat     binary;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
functions { #includeFunc residuals }
)X";

const char* kFvSchemes = R"X(
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    "div\(phi,(k|epsilon)\)" bounded Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
)X";

const char* kFvSolution = R"X(
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver GAMG; tolerance 1e-06; relTol 0.1; smoother GaussSeidel; }
    "(U|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0.1; }
    "(U|k|epsilon)Final" { $U; relTol 0; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors
{
    fields { p 0.3; }
    equations { U 0.7; ".*" 0.5; }
}
)X";

// 0/U using most of the features real cases rely on.
const char* kU = R"X(
FoamFile { version 2.0; format ascii; class volVectorField; location "0"; object U; }
Uinlet          (1 0 0);
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    xMin
    {
        type            fixedValue;
        value           uniform $Uinlet;
    }
    xMax
    {
        type            inletOutlet;
        inletValue      uniform (0 0 0);
        value           nonuniform List<vector> 3((1 0 0) (2 0 0) (3 0 0));
    }
    wall                // patch group
    {
        type            noSlip;
    }
    ".*"
    {
        type            slip;
    }
}
)X";

const char* kP = R"X(
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions      [m^2/s^2];
internalField   uniform 0;
boundaryField
{
    xMax { type fixedValue; value uniform 0; }
    ".*" { type zeroGradient; }
    zMin { type empty; }
    zMax { type empty; }
}
)X";

}  // namespace

static void testCase() {
    TempDir tmp("case_io");
    const std::string caseDir = tmp / "box";

    // Mesh: 4x3x1 box; y patches are walls, z patches empty (2D case).
    PolyMesh m = makeBoxMesh(4, 3, 1, {1, 0.75, 0.1});
    m.patches[2].type = "wall";
    m.patches[3].type = "wall";
    m.patches[4].type = "empty";
    m.patches[5].type = "empty";
    writePolyMesh(m, polyMeshDir(caseDir));

    writeText(caseDir + "/system/controlDict", kControlDict);
    writeText(caseDir + "/system/fvSchemes", kFvSchemes);
    writeText(caseDir + "/system/fvSolution", kFvSolution);
    writeText(caseDir + "/0/U", kU);
    writeText(caseDir + "/0/p", kP);
    writeText(caseDir + "/constant/transportProperties",
              "FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }\n"
              "transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 1.5e-05;\n");
    writeText(caseDir + "/constant/turbulenceProperties",
              "FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\n"
              "simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; "
              "kEpsilonCoeffs { Cmu 0.09; } }\n");

    Case c(caseDir);
    const ControlDict& cd = c.control();
    CHECK(cd.application == "simpleFoam");
    CHECK(cd.endTime == 0.5 && cd.deltaT == 0.005 && cd.writeInterval == 20);
    CHECK(cd.writeFormat == "binary" && cd.writePrecision == 8 && !cd.writeCompression);
    CHECK(cd.writeOptions().binary && cd.writeOptions().precision == 8);
    CHECK(cd.purgeWrite == 2);

    // fvSchemes / fvSolution helpers
    CHECK(toString(schemeFor(c.fvSchemes(), "divSchemes", "div(phi,U)")) == "bounded Gauss linearUpwind grad(U)");
    CHECK(toString(schemeFor(c.fvSchemes(), "divSchemes", "div(phi,k)")) == "bounded Gauss upwind");
    CHECK(toString(schemeFor(c.fvSchemes(), "gradSchemes", "grad(p)")) == "Gauss linear");
    CHECK(toString(schemeFor(c.fvSchemes(), "ddtSchemes", "ddt(U)")) == "steadyState");
    CHECK(throwsParseError([&] { schemeFor(c.fvSchemes(), "divSchemes", "div(phi,nuTilda)"); }, "no default"));
    CHECK(solverDict(c.fvSolution(), "p").get<std::string>("solver") == "GAMG");
    CHECK(solverDict(c.fvSolution(), "k").get<std::string>("solver") == "smoothSolver");
    CHECK(solverDict(c.fvSolution(), "UFinal").get<double>("relTol") == 0);
    CHECK(solverDict(c.fvSolution(), "UFinal").get<std::string>("smoother") == "symGaussSeidel");
    CHECK(relaxationFactor(c.fvSolution(), "fields", "p") == 0.3);
    CHECK(relaxationFactor(c.fvSolution(), "fields", "k", 1.0) == 1.0);
    CHECK(relaxationFactor(c.fvSolution(), "equations", "U") == 0.7);
    CHECK(relaxationFactor(c.fvSolution(), "equations", "epsilon") == 0.5);

    // constant/
    const TransportProperties tp = readTransportProperties(caseDir);
    CHECK(tp.model == "Newtonian" && tp.nu == 1.5e-05);
    const TurbulenceProperties tu = readTurbulenceProperties(caseDir);
    CHECK(tu.simulationType == "RAS" && tu.model == "kEpsilon" && tu.turbulence && tu.printCoeffs);
    CHECK(tu.coeffs.get<double>("Cmu") == 0.09);

    // Foundation spellings (a case with both is read by its dialect, so
    // drop the ESI files first).
    std::filesystem::remove(caseDir + "/constant/transportProperties");
    std::filesystem::remove(caseDir + "/constant/turbulenceProperties");
    writeText(caseDir + "/constant/physicalProperties", "viscosityModel constant;\nnu 2e-05;\n");
    writeText(caseDir + "/constant/momentumTransport",
              "simulationType RAS;\nRAS { model kOmegaSST; turbulence on; }\n");
    CHECK(readTransportProperties(caseDir).nu == 2e-05);
    CHECK(readTransportProperties(caseDir).model == "Newtonian");
    CHECK(readTurbulenceProperties(caseDir).model == "kOmegaSST");
    writeText(caseDir + "/constant/momentumTransport", "simulationType laminar;\n");
    CHECK(readTurbulenceProperties(caseDir).simulationType == "laminar");

    // Fields
    const PolyMesh& mesh = c.readMesh();
    CHECK(mesh.nCells == 12);
    CHECK(c.hasField("U", "0") && !c.hasField("k", "0"));
    const FieldData U = c.readField("U", "0");
    CHECK(U.className == "volVectorField" && U.nComponents == 3);
    CHECK(U.dimensions.exponents[1] == 1 && U.dimensions.exponents[2] == -1);
    CHECK(U.internalUniform && U.internalValues(12).size() == 36);
    CHECK(!U.extra.empty() && U.extra.found("Uinlet"));
    CHECK(U.patches.size() == 6);
    CHECK(U.patches[0].name == "xMin" && U.patches[0].type == "fixedValue" && U.patches[0].hasValue);
    CHECK(U.patchValues(0, 3) == (std::vector<double>{1, 0, 0, 1, 0, 0, 1, 0, 0}));
    CHECK(U.patches[1].type == "inletOutlet");
    CHECK(U.patches[2].type == "noSlip" && U.patches[3].type == "noSlip");  // via the wall group
    CHECK(U.patches[4].type == "empty" && U.patches[5].type == "empty");    // constraint type beats ".*"
    const FieldData p = c.readField("p", "0");
    CHECK(p.dimensions.exponents[1] == 2 && p.dimensions.exponents[2] == -2);
    CHECK(p.findPatch("xMin")->type == "zeroGradient");
    CHECK(p.findPatch("zMin")->type == "empty");

    // OpenFOAM never reads the header's location: hotBoxes' Allrun.pre
    // leaves several tokens there, which must not stop the read.
    {
        std::string garbled = kP;
        garbled.replace(garbled.find("object p;"), 9,
                        "location \"0/region0_to_\"(region0_to.*)\"Region_masterRegion\"; object p;");
        writeText(caseDir + "/0.05/p", garbled);
        CHECK(c.readField("p", "0.05").findPatch("xMax")->type == "fixedValue");
    }

    // A nonuniform value of the wrong size is an error naming the patch.
    {
        std::string bad = kU;
        const std::string good = "3((1 0 0) (2 0 0) (3 0 0))";
        bad.replace(bad.find(good), good.size(), "6((1 0 0) (2 0 0) (3 0 0) (4 0 0) (5 0 0) (6 0 0))");
        writeText(caseDir + "/1/U", bad);
    }
    // xMax has 3 faces but the file gives 6 values.
    CHECK(throwsParseError([&] { c.readField("U", "1"); }, "xMax/value has 6 values but the patch has 3"));
    std::filesystem::remove_all(caseDir + "/1");

    // Writing time directories
    FieldData Uout = U;
    Uout.internalUniform = false;
    Uout.internal.clear();
    for (label i = 0; i < mesh.nCells; ++i) {
        Uout.internal.push_back(0.1 * i);
        Uout.internal.push_back(-0.2 * i);
        Uout.internal.push_back(1.0 / 3.0);
    }
    Uout.patches[1].valueUniform = false;
    Uout.patches[1].value = {1, 0, 0, 2, 0, 0, 3, 0, 0};
    Uout.patches[1].dict.setText("inletValue", "nonuniform List<vector> 3((0 0 0) (0 0 1) (0 0 2))");

    const double times[] = {0.1, 0.2, 0.3};
    for (double t : times) c.writeTime(t, {&Uout, &p}, static_cast<long long>(t / 0.005 + 0.5));
    c.purgeOldTimes();
    const auto listed = listTimes(caseDir);
    CHECK(listed.size() == 3);  // 0, 0.2, 0.3 (purgeWrite 2)
    CHECK(listed.size() == 3 && listed[0].name == "0" && listed[1].name == "0.2" && listed[2].name == "0.3");
    CHECK(std::filesystem::exists(caseDir + "/0.3/uniform/time"));

    const FieldData Uback = c.readField("U", "0.3");  // binary, precision 8
    CHECK(!Uback.internalUniform);
    CHECK(Uback.internal == Uout.internal);  // binary is exact
    CHECK(Uback.patches[1].value == Uout.patches[1].value);
    CHECK(readPatchEntry(Uback.patches[1].dict, "inletValue", 3, 3) ==
          (std::vector<double>{0, 0, 0, 0, 0, 1, 0, 0, 2}));
    CHECK(Uback.patches[0].valueUniform && Uback.patches[0].value == (std::vector<double>{1, 0, 0}));
    CHECK(Uback.patches[2].type == "noSlip" && !Uback.patches[2].hasValue);

    // ASCII with limited precision, and compressed output.
    WriteOptions ascii;
    ascii.precision = 6;
    c.writeTime(0.4, {&Uout}, ascii);
    const FieldData Ua = c.readField("U", "0.4");
    CHECK_NEAR(Ua.internal[2], 1.0 / 3.0, 1e-6);
    WriteOptions gz;
    gz.compress = compressionSupported();
    c.writeTime(0.45, {&Uout}, gz);
    if (gz.compress)
        CHECK(std::filesystem::exists(caseDir + "/0.45/U.gz"));
    else
        std::printf("  compressed output: built without zlib, skipped\n");
    CHECK(c.readField("U", "0.45").internal == Uout.internal);

    c.writeParaViewStub();
    CHECK(std::filesystem::exists(caseDir + "/box.foam"));

    // startFrom
    CHECK(startTimeDir(caseDir, cd).name == "0");
    ControlDict latest = cd;
    latest.startFrom = "latestTime";
    CHECK(startTimeDir(caseDir, latest).name == "0.45");
}

static void testTimeNames() {
    CHECK(timeName(0) == "0");
    CHECK(timeName(0.1) == "0.1");
    CHECK(timeName(0.005 * 20) == "0.1");
    CHECK(timeName(1e-05) == "1e-05");
    CHECK(timeName(100) == "100");
    CHECK(timeName(1234567) == "1.23457e+06");
    CHECK(timeName(0.1, "fixed", 3) == "0.100");
    CHECK(timeName(2000, "general", 6) == "2000");
}

// OpenFOAM 13 reads Prt from thermophysicalTransport only (default 1 when
// the file is absent): a Prt left in the model coefficients is not used.
static void testFoundationPrt() {
    TempDir tmp("case_io_prt");
    const std::string mt = tmp / "constant/momentumTransport";
    writeText(mt, "simulationType RAS;\nRAS { model kEpsilon; kEpsilonCoeffs { Prt 0.85; } turbulence on; }\n");
    setFoundationDialect(true);
    CHECK(readTurbulencePropertiesFile(mt, tmp.str()).coeffs.get<double>("Prt") == 1.0);
    writeText(tmp / "constant/thermophysicalTransport", "RAS { model eddyDiffusivity; Prt 0.9; }\n");
    CHECK(readTurbulencePropertiesFile(mt, tmp.str()).coeffs.get<double>("Prt") == 0.9);
    setFoundationDialect(false);
}

// OpenFOAM 14 reads constant/reactionProperties only; 13 combustionProperties.
static void testCombustionFile() {
    const std::string before = notices().caseDir();
    setFoundationDialect(true);
    for (const std::string v : {"13", "14"}) {
        TempDir tmp("case_io_combustion" + v);
        writeText(tmp / "system/controlDict",
                  "/* Website:  https://openfoam.org\n   Version:  " + v + " */\nFoamFile { class dictionary; }\n");
        const std::string dir = tmp / "constant", old = dir + "/combustionProperties",
                          renamed = dir + "/reactionProperties";
        notices().setCaseDir(tmp.str());
        writeText(old, "combustionModel PaSR;\n");
        CHECK(combustionPropertiesFile(dir) == (v == "13" ? old : std::string()));
        writeText(renamed, "reactionModel PaSR;\n");
        CHECK(combustionPropertiesFile(dir) == (v == "13" ? old : renamed));
    }
    notices().clear();
    notices().setCaseDir(before);
    setFoundationDialect(false);
}

static void run() {
    testTimeNames();
    testCase();
    testCombustionFile();
    testFoundationPrt();
}

VELA_TEST_MAIN(run)
