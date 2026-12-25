// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Notices: read tracking in dictionaries, unread/defaulted reports,
// suggestions for misspelt keywords, and the case-level refusals.

#include <cstdlib>
#include <sstream>

#include "io_test_util.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

using namespace vela;
using namespace vela::io;
using vela::test::TempDir;
using vela::test::writeText;

namespace {

const Notice* findNotice(NoticeKind k, const std::string& key) {
    for (const auto& n : notices().list())
        if (n.kind == k && n.key == key) return &n;
    return nullptr;
}

template <class F>
std::string refusalCode(F&& f) {
    try {
        f();
    } catch (const UnsupportedError& e) {
        return e.code();
    }
    return "";
}

}  // namespace

static void testGlob() {
    CHECK(globMatch("solvers/*", "solvers/p"));
    CHECK(!globMatch("solvers/*", "solvers/p/tolerance"));
    CHECK(globMatch("*Schemes/*", "divSchemes/div(phi,U)"));
    CHECK(globMatch("relaxationFactors/**", "relaxationFactors/fields/p"));
    CHECK(globMatch("**/value", "boundaryField/inlet/value"));
    CHECK(!globMatch("*Coeffs", "RAS"));
}

static void testReadTracking() {
    notices().clear();
    Dictionary d = parseDictionary(
        "a 1; b 2; sub { x 1; y 2; } unusedSub { z 1; } \"(U|k)Final\" { tol 1; }\n"
        "U { solver PCG; } UFinal { $U; relTol 0; }\n",
        "/case/system/fvSolution");
    CHECK(d.get<int>("a") == 1);
    // A copy shares the read flags with the original.
    const Dictionary copy = d;
    CHECK(copy.subDict("sub").get<int>("x") == 1);
    CHECK(d.findEntry("sub")->used());
    CHECK(d.subDict("sub").findEntry("x", false, false)->used());
    // Pattern entries are marked when they match.
    CHECK(d.findDict("kFinal") != nullptr);
    // Reading UFinal/solver (copied from U by $U) marks U/solver too.
    CHECK(d.subDict("UFinal").get<std::string>("solver") == "PCG");
    CHECK(d.subDict("U").entries()[0]->used());

    notices().setCaseDir("/case");
    notices().watch(d, "/case/system/fvSolution", {{"unusedSub", UnreadLevel::quiet}});
    CHECK(d.getOrDefault<int>("nCorrectors", 2) == 2);
    CHECK(d.getOrDefault<int>("bb", 3) == 3);
    notices().scanUnread();
    CHECK(findNotice(NoticeKind::unread, "b") != nullptr);
    CHECK(findNotice(NoticeKind::unread, "a") == nullptr);
    CHECK(findNotice(NoticeKind::unread, "sub/y") != nullptr);
    CHECK(findNotice(NoticeKind::unread, "sub/x") == nullptr);
    const Notice* q = findNotice(NoticeKind::unread, "unusedSub");
    CHECK(q && q->quiet);
    CHECK(findNotice(NoticeKind::unread, "unusedSub/z") == nullptr);  // reported once, as the sub-dictionary
    CHECK(findNotice(NoticeKind::defaulted, "nCorrectors") != nullptr);
    CHECK(findNotice(NoticeKind::defaulted, "nCorrectors")->file == "system/fvSolution");
    // "b" is unread and "bb" defaulted: a likely typo.
    const Notice* b = findNotice(NoticeKind::unread, "b");
    CHECK(b && b->message.find("did you mean bb?") != std::string::npos);

    std::ostringstream os;
    notices().print(os, false);
    CHECK(os.str().find("[unread] system/fvSolution: sub/y") != std::string::npos);
    CHECK(os.str().find("unusedSub") == std::string::npos);  // quiet
    CHECK(os.str().find("list them with -notices all") != std::string::npos);
    CHECK(notices().strictCount() == 4);  // b, sub/y, (U|k)Final/tol, UFinal/relTol

    // Duplicates are dropped; dictionary forms record only present keys.
    const std::size_t n = notices().list().size();
    notices().ignored(d, "a", "x");
    notices().ignored(d, "a", "x");
    notices().ignored(d, "missing", "x");
    CHECK(notices().list().size() == n + 1);
    notices().clear();
}

// A dictionary merged into others by "$name;" is a template: it is not
// reported itself, but its entries that no copy reads still are.
static void testTemplateDict() {
    notices().clear();
    Dictionary d = parseDictionary("tmpl { a 1; b 2; } use1 { $tmpl; c 3; }\n", "/case/system/fvSolution");
    CHECK(d.subDict("use1").get<int>("a") == 1);
    CHECK(d.subDict("use1").get<int>("c") == 3);
    notices().setCaseDir("/case");
    notices().watch(d, "/case/system/fvSolution", {});
    notices().scanUnread();
    CHECK(findNotice(NoticeKind::unread, "tmpl") == nullptr);
    CHECK(findNotice(NoticeKind::unread, "tmpl/b") != nullptr);
    CHECK(findNotice(NoticeKind::unread, "tmpl/a") == nullptr);
    notices().clear();
}

static void testCaseSupport() {
    TempDir dir("notices");
    const std::string c = dir.str();
    const std::string hdr = "FoamFile { version 2.0; format ascii; class dictionary; object x; }\n";
    writeText(dir / "system/controlDict", hdr +
                                              "application simpleFoam; libs (\"libfoo.so\");\n"
                                              "functions { forces1 { type forces; patches (wall); } }\n");
    const Dictionary control = readDictionary(dir / "system/controlDict");
    notices().clear();
    checkCaseSupport(c, control);
    // Function objects are handled by the solvers' function object list.
    CHECK(findNotice(NoticeKind::ignored, "functions/forces1") == nullptr);
    CHECK(findNotice(NoticeKind::ignored, "libs") != nullptr);

    // fvOptions and MRFProperties are read by the solvers; OpenFOAM.org
    // fvModels files stop the run when they have active entries.
    writeText(dir / "constant/fvOptions", hdr + "src { type meanVelocityForce; }\n");
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }).empty());
    std::filesystem::remove(dir / "constant/fvOptions");
    writeText(dir / "constant/fvModels", hdr + "src { type actuationDisk; active false; }\n");
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }).empty());
    writeText(dir / "constant/fvModels", hdr + "src { type actuationDisk; }\n");
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }) == "fvModels");
    std::filesystem::remove(dir / "constant/fvModels");

    writeText(dir / "constant/dynamicMeshDict", hdr + "dynamicFvMesh staticFvMesh;\n");
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }).empty());
    writeText(dir / "constant/dynamicMeshDict", hdr + "dynamicFvMesh dynamicMotionSolverFvMesh;\n");
    // simpleFoam never reads dynamicMeshDict (lumpedPointMotion/building/steady).
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }).empty());
    writeText(dir / "system/controlDict.pimple", hdr + "application pimpleFoam;\n");
    const Dictionary pimple = readDictionary(dir / "system/controlDict.pimple");
    CHECK(refusalCode([&] { checkCaseSupport(c, pimple); }) == "dynamicMesh");
    std::filesystem::remove(dir / "constant/dynamicMeshDict");

    std::filesystem::create_directories(dir / "processor0");
    CHECK(refusalCode([&] { checkCaseSupport(c, control); }) == "decomposedCase");
    notices().clear();
}

// GAMG settings in an OpenFOAM-style preconditioner sub-dictionary, the
// nVcycles defaults and the opt-in krylovAcceleration notice.
static void testSolverControls() {
    notices().clear();
    Dictionary d = parseDictionary(
        "a { solver PCG; preconditioner { preconditioner GAMG; smoother DIC; nCellsInCoarsestLevel 7; "
        "nPostSweeps 3; } tolerance 1e-8; }\n"
        "b { solver GAMG; smoother GaussSeidel; krylovAcceleration yes; }\n"
        "c { solver GAMG; smoother GaussSeidel; krylovAcceleration yes; nVcycles 3; }\n"
        "d { solver GAMG; smoother GaussSeidel; }\n",
        "/case/system/fvSolution");
    const linalg::SolverControls a = fv::solverControls(d.subDict("a"));
    CHECK(a.solver == "PCG" && a.preconditioner == "GAMG");
    CHECK(a.smoother == "DIC" && a.nCellsInCoarsestLevel == 7 && a.nPostSweeps == 3);
    CHECK(a.nVcycles == 2 && !a.krylovAcceleration);
    const linalg::SolverControls b = fv::solverControls(d.subDict("b"));
    CHECK(b.krylovAcceleration && b.nVcycles == 1);
    CHECK(findNotice(NoticeKind::approximated, "b/solver") != nullptr);
    CHECK(fv::solverControls(d.subDict("c")).nVcycles == 3);
    const linalg::SolverControls dd = fv::solverControls(d.subDict("d"));
    CHECK(!dd.krylovAcceleration);
    // VELA_PCG_GAMG swaps a PCG preconditioner for GAMG (one V-cycle).
    Dictionary e = parseDictionary("p { solver PCG; preconditioner DIC; tolerance 1e-7; solverSelection exact; }\n",
                                   "/case/system/fvSolution");
    CHECK(fv::solverControls(e.subDict("p")).preconditioner == "DIC");
    setenv("VELA_PCG_GAMG", "1", 1);
    const linalg::SolverControls pe = fv::solverControls(e.subDict("p"));
    unsetenv("VELA_PCG_GAMG");
    CHECK(pe.preconditioner == "GAMG" && pe.nVcycles == 1);
    CHECK(findNotice(NoticeKind::approximated, "p/preconditioner") != nullptr);
    notices().clear();
}

// A re-read file (a rebuilt solver) keeps a "$name;"-only entry as a
// template: watching the new copy must not mark it read (simpleRotor:
// pcorrFinal { $pcorr; } with correctPhi off).
static void testTemplateDictReread() {
    notices().clear();
    const char* text = "solvers { tmpl { a 1; } use1 { $tmpl; c 3; } }\n";
    Dictionary d1 = parseDictionary(text, "/case/system/fvSolution");
    CHECK(d1.subDict("solvers").subDict("use1").get<int>("c") == 3);
    notices().setCaseDir("/case");
    notices().watch(d1, "/case/system/fvSolution", {{"solvers/*", UnreadLevel::quiet}});
    Dictionary d2 = parseDictionary(text, "/case/system/fvSolution");
    notices().watch(d2, "/case/system/fvSolution", {{"solvers/*", UnreadLevel::quiet}});
    CHECK(d2.subDict("solvers").findEntry("tmpl", false, false, false)->referencedOnly());
    notices().scanUnread();
    const Notice* a = findNotice(NoticeKind::unread, "solvers/tmpl/a");
    CHECK(a && a->quiet);
    notices().clear();
}

static void run() {
    testGlob();
    testReadTracking();
    testTemplateDict();
    testTemplateDictReread();
    testCaseSupport();
    testSolverControls();
}

VELA_TEST_MAIN(run)
