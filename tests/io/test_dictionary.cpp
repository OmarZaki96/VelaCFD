// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lexer, dictionary parser and typed value access.

#include <cfloat>
#include <cmath>

#include "io_test_util.hpp"
#include "vela/io/case.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"

using namespace vela;
using namespace vela::io;
using vela::test::TempDir;
using vela::test::throwsParseError;
using vela::test::writeText;

static void testLexer() {
    const TokenList t = tokenize(
        "div(phi,U) Gauss linearUpwind grad(U); // comment\n"
        "/* block\n comment */ -1 2.5e-3 .5 \"quo\\\"ted\" $var ${a.b} #include 0.orig 2D (1 2)");
    CHECK(t.size() == 18);
    CHECK(t[0].isWord("div(phi,U)"));
    CHECK(t[1].isWord("Gauss"));
    CHECK(t[2].isWord("linearUpwind"));
    CHECK(t[3].isWord("grad(U)"));
    CHECK(t[4].isPunct(';'));
    CHECK(t[5].isLabel() && t[5].labelValue == -1);
    CHECK(t[6].isScalar() && t[6].scalarValue == 2.5e-3);
    CHECK(t[6].line == 3);
    CHECK(t[7].isScalar() && t[7].scalarValue == 0.5);
    CHECK(t[8].isString() && t[8].text == "quo\"ted");
    CHECK(t[9].isVariable() && t[9].text == "var");
    CHECK(t[10].isVariable() && t[10].text == "a.b");
    CHECK(t[11].isDirective() && t[11].text == "include");
    CHECK(t[12].isWord("0.orig"));
    CHECK(t[13].isWord("2D"));
    CHECK(t[14].isPunct('('));

    // Compound lists are read in one go.
    const TokenList c = tokenize("nonuniform List<vector> 2((1 2 3) (4 5 6)) List<scalar> 3{7} List<word> 1(wall)");
    CHECK(c.size() == 8);
    CHECK(c[1].isCompound() && c[1].compound->size() == 2 && c[1].compound->nComponents == 3);
    CHECK(c[1].compound->data[5] == 6);
    CHECK(c[2].isCompound() && c[2].compound->size() == 3 && c[2].compound->data[2] == 7);
    CHECK(c[3].isWord("List<word>"));  // non-numeric lists stay as tokens
    CHECK(toString(c) == "nonuniform List<vector> 2((1 2 3) (4 5 6)) List<scalar> 3(7 7 7) List<word> 1(wall)");

    // '[' and ']' inside a word belong to it (OpenFOAM's thermoData names);
    // at the start of a token they are dimension-set brackets.
    const TokenList b = tokenize("H3PO3__[P(OH)3] { } [0 1 -1 0 0 0 0]");
    CHECK(b.size() >= 4 && b[0].isWord("H3PO3__[P(OH)3]") && b[1].isPunct('{'));
    CHECK(!b[3].isWord());

    CHECK(throwsParseError([] { tokenize("\"unterminated"); }, "unterminated string"));
    CHECK(throwsParseError([] { tokenize("/* never closed"); }, "unterminated"));
}

static void testBasicDictionary() {
    const std::string text = std::string(test::kHeader("dictionary", "testDict")) + R"X(
application     simpleFoam;
endTime         2000;
deltaT          1e-3;
flag            on;
vec             (1 2 3);
dims            [0 2 -1 0 0 0 0];
nuUnits         [m^2/s];
list            3(1 2 3);
words           (a b "c d");
SIMPLE
{
    nNonOrthogonalCorrectors 0;
    residualControl
    {
        p 1e-2;
        "(U|k|epsilon)" 1e-3;
    }
}
)X";
    FileHeader h;
    const Dictionary d = parseDictionary(text, "testDict", {}, &h);
    CHECK(h.present && h.className == "dictionary" && h.object == "testDict" && !h.stream.binary);
    CHECK(!d.found("FoamFile"));
    CHECK(d.get<std::string>("application") == "simpleFoam");
    CHECK(d.get<int>("endTime") == 2000);
    CHECK(d.get<double>("deltaT") == 1e-3);
    CHECK(d.get<bool>("flag"));
    const Vec3 v = d.get<Vec3>("vec");
    CHECK(v.x == 1 && v.y == 2 && v.z == 3);
    const DimensionSet dims = d.get<DimensionSet>("dims");
    CHECK(dims.exponents[1] == 2 && dims.exponents[2] == -1);
    CHECK(d.get<DimensionSet>("nuUnits") == dims);
    CHECK(d.get<std::vector<int>>("list") == (std::vector<int>{1, 2, 3}));
    CHECK(d.get<std::vector<std::string>>("words") == (std::vector<std::string>{"a", "b", "c d"}));
    CHECK(d.getOrDefault<double>("missing", 4.5) == 4.5);

    const Dictionary& rc = d.subDict("SIMPLE").subDict("residualControl");
    CHECK(rc.get<double>("p") == 1e-2);
    CHECK(rc.get<double>("U") == 1e-3);  // regex keyword
    CHECK(rc.get<double>("epsilon") == 1e-3);
    CHECK(!rc.found("Ux"));  // full match only

    CHECK(throwsParseError([&] { d.get<double>("application"); }, "application"));
    CHECK(throwsParseError([&] { d.subDict("nothere"); }, "nothere"));
    CHECK(throwsParseError([&] { d.get<Vec3>("list"); }));

    // Errors carry file and line.
    CHECK(throwsParseError([] { parseDictionary("a 1;\nb (1 2;\n}", "bad.dict"); }, "bad.dict:3"));
    CHECK(throwsParseError([] { parseDictionary("a 1", "nosemi"); }, "missing ';'"));
}

static void testVariables() {
    const Dictionary d = parseDictionary(R"X(
U0          (10 0 0);
nu          1e-5;
internalField uniform $U0;
sub
{
    a       1;
    inner
    {
        fromParent  $a;          // found by searching upwards
        fromTop     $:nu;        // ESI top-level scope
        fromTop2    $!nu;        // Foundation top-level scope
        dotted      $..a;        // parent scope (ESI)
        slashed     $../a;       // parent scope (Foundation)
        deep { a 2; deeper { a 3; up3 $....a; up1 $..a; up2 $...fromParent; slashed3 $../../../a; } }
    }
    braces      ${..nu};
}
scopedDot   $sub.a;
scopedSlash $sub/inner/fromTop;
defaults
{
    type        fixedValue;
    value       uniform 0;
}
copied      $defaults;
listOfDicts ( p { ${defaults} b 2; } );
merged
{
    $defaults;
    value       uniform 1;
}
)X",
                                         "vars");
    CHECK(toString(d.lookupStream("internalField")) == "uniform (10 0 0)");
    const Dictionary& inner = d.subDict("sub").subDict("inner");
    CHECK(inner.get<int>("fromParent") == 1);
    CHECK(inner.get<double>("fromTop") == 1e-5);
    CHECK(inner.get<double>("fromTop2") == 1e-5);
    CHECK(inner.get<int>("dotted") == 1);
    CHECK(inner.get<int>("slashed") == 1);
    const Dictionary& deeper = inner.subDict("deep").subDict("deeper");
    CHECK(deeper.get<int>("up3") == 1);  // deeper -> deep -> inner -> sub
    CHECK(deeper.get<int>("up1") == 2);
    CHECK(deeper.get<int>("up2") == 1);
    CHECK(deeper.get<int>("slashed3") == 1);
    CHECK(d.subDict("sub").get<double>("braces") == 1e-5);
    CHECK(d.get<int>("scopedDot") == 1);
    CHECK(d.get<double>("scopedSlash") == 1e-5);
    CHECK(toString(d.lookupStream("listOfDicts")).find("type fixedValue ;") != std::string::npos);
    CHECK(d.isDict("copied"));
    CHECK(d.subDict("copied").get<std::string>("type") == "fixedValue");
    CHECK(d.subDict("merged").get<std::string>("type") == "fixedValue");
    CHECK(toString(d.subDict("merged").lookupStream("value")) == "uniform 1");
    CHECK(d.subDict("sub").subDict("inner").path() == "sub/inner");

    CHECK(throwsParseError([] { parseDictionary("a $nothing;", "x"); }, "undefined variable $nothing"));

    // Recursive substitution at keyword position ("${_${which}};") and an
    // undefined "$name;" there, which OpenFOAM ignores.
    const Dictionary r = parseDictionary(
        "which solverA;\n_solverA { endTime 500; }\n_solverB { endTime 7; }\nendTime 1;\n${_${which}};\n"
        "$_unknown;\nnested ${_${which}};\n",
        "recursive");
    CHECK(r.get<int>("endTime") == 500);
    CHECK(r.isDict("nested") && r.subDict("nested").get<int>("endTime") == 500);
    CHECK(throwsParseError([] { parseDictionary("_x { a 1; }\n${_${notSet_VELA_TEST}};", "x"); },
                           "undefined variable $notSet_VELA_TEST"));
    // An undefined dictionary-merge entry is skipped, as OpenFOAM v1912 does.
    const Dictionary m = parseDictionary("s { $nothing; b 1; }", "x");
    CHECK(m.subDict("s").get<label>("b") == 1);
    CHECK(m.subDict("s").size() == 1);
}

static void testDirectives() {
    TempDir tmp("dict_directives");
    writeText(tmp / "case/system/common", R"X(
FoamFile { version 2.0; format ascii; class dictionary; object common; }
commonValue 42;
nested { x 1; }
)X");
    writeText(tmp / "case/system/main", R"X(
#include "common"
#includeIfPresent "doesNotExist"
#sinclude "$FOAM_CASE/system/alsoMissing"
fromInclude $commonValue;
nested { y 2; }              // merged with the included 'nested'
toRemove 1;
alsoRemove 2;
#remove (toRemove alsoRemove)
#inputMode protect
commonValue 7;               // protected: keeps 42
#inputMode overwrite
nested { z 3; }              // replaces the whole dictionary
#includeFunc streamlines(nLines=10, U=U)
internalField uniform 5;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type fixedValue; value uniform 1; }
}
)X");
    std::vector<std::string> warnings;
    ParseOptions po;
    po.caseDir = tmp / "case";
    po.warnings = &warnings;
    po.etcDirs = {tmp / "no-etc"};  // no OpenFOAM templates: Vela's built-in streamlines
    const Dictionary d = readDictionary(tmp / "case/system/main", po);
    CHECK(!d.found("FoamFile"));
    CHECK(d.get<int>("commonValue") == 42);
    CHECK(d.get<int>("fromInclude") == 42);
    CHECK(!d.found("toRemove") && !d.found("alsoRemove"));
    CHECK(d.subDict("nested").found("z") && !d.subDict("nested").found("x"));
    CHECK(warnings.empty());
    CHECK(d.subDict("streamlines(nLines=10,U=U)").get<int>("nLines") == 10);
    CHECK(d.subDict("streamlines(nLines=10,U=U)").get<std::string>("type") == "streamLine");
    // A template that exists nowhere stops the read (OpenFOAM: "Cannot find
    // functionObject file", then a fatal error).
    writeText(tmp / "case/system/missingFunc", "functions\n{\n    #includeFunc notAnywhere\n}\n");
    // (An OpenFOAM.com case: here the run's ESI release; a case whose
    // dialect is not known yet skips the template.)
    CHECK(readDictionary(tmp / "case/system/missingFunc", po).subDict("functions").empty());
    setEsiVersion(2412);
    bool threw = false;
    try {
        (void)readDictionary(tmp / "case/system/missingFunc", po);
    } catch (const std::exception&) {
        threw = true;
    }
    setEsiVersion(0);
    CHECK(threw);

    // OpenFOAM.com #includeFunc: a <case>/system template (entries in a
    // sub-dictionary of its name), positional arguments set field/fields,
    // named ones are added; a built-in template when there is no etc.
    writeText(tmp / "case/system/myProbe", "myProbe { type probes; fields (p); interval 2; }\n");
    writeText(tmp / "case/system/funcs",
              "functions\n{\n    #includeFunc myProbe(U, interval=5)\n    #includeFunc \"Q\"\n}\n");
    const Dictionary fn = readDictionary(tmp / "case/system/funcs", po).subDict("functions");
    const Dictionary& probe = fn.subDict("myProbe(U,interval=5)");
    CHECK(probe.get<std::string>("type") == "probes" && probe.get<std::string>("field") == "U");
    CHECK(probe.get<int>("interval") == 5 && probe.lookupStream("fields").size() == 4);
    CHECK(fn.subDict("Q").get<std::string>("type") == "Q" && fn.subDict("Q").get<std::string>("field") == "U");
    // A relative "$<file>!<keyword>" in the template is from the template's
    // directory (OpenFOAM 13 cylinder: forceCoeffsIncompressible's
    // magUInf $../0/U!Uinlet).
    std::filesystem::create_directories(tmp / "case/0");
    writeText(tmp / "case/0/Uref", "Uinlet 3;\n");
    writeText(tmp / "case/system/myForce", "myForce { type probes; magUInf $../0/Uref!Uinlet; }\n");
    writeText(tmp / "case/system/funcs2", "functions\n{\n    #includeFunc myForce\n}\n");
    CHECK(readDictionary(tmp / "case/system/funcs2", po).subDict("functions").subDict("myForce").get<int>("magUInf") ==
          3);
    const Dictionary& bf = d.subDict("boundaryField");
    CHECK(bf.subDict("empty").get<std::string>("type") == "empty");
    CHECK(bf.subDict("cyclic").get<std::string>("type") == "cyclic");
    CHECK(bf.found("inlet"));

    // Merge mode (default) merges sub-dictionaries recursively.
    writeText(tmp / "case/system/merge", "a { x 1; y 2; }\na { y 3; z 4; }\n");
    const Dictionary m = readDictionary(tmp / "case/system/merge", po);
    CHECK(m.subDict("a").get<int>("x") == 1 && m.subDict("a").get<int>("y") == 3 && m.subDict("a").get<int>("z") == 4);

    // OpenFOAM 13 #includeModel of a configuration file in constant/ (with
    // a named argument), and of one under <etc>/caseDicts/fvModels; an
    // unknown one is an error, not a silently dropped model.
    std::filesystem::create_directories(tmp / "case/constant");
    std::filesystem::create_directories(tmp / "etc/caseDicts/fvModels/porosity");
    writeText(tmp / "case/constant/gradP", "type semiImplicitSource;\nvolumeMode specific;\n");
    writeText(tmp / "etc/caseDicts/fvModels/porosity/porousZone", "type porosityForce;\ncellZone <cellZoneName>;\n");
    writeText(tmp / "case/constant/fvModels",
              "#includeModel gradP(volumeMode=absolute)\n#includeModel porousZone(cellZone=porous)\n");
    {
        ParseOptions pm = po;
        pm.etcDirs = {tmp / "etc"};
        const Dictionary fm = readDictionary(tmp / "case/constant/fvModels", pm);
        CHECK(fm.subDict("gradP(volumeMode=absolute)").get<std::string>("type") == "semiImplicitSource");
        CHECK(fm.subDict("gradP(volumeMode=absolute)").get<std::string>("volumeMode") == "absolute");
        CHECK(fm.subDict("porousZone(cellZone=porous)").get<std::string>("cellZone") == "porous");
        writeText(tmp / "case/constant/badModels", "#includeModel nothingHere\n");
        CHECK(throwsParseError([&] { readDictionary(tmp / "case/constant/badModels", pm); }, "includeModel"));
    }

    writeText(tmp / "case/system/calc", "a 1;\nb #calc \"$a*2\";\n");
    CHECK(readDictionary(tmp / "case/system/calc", po).get<int>("b") == 2);
    writeText(tmp / "case/system/recursive", "#include \"recursive\"\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/recursive", po); }, "too deep"));
    // Inside a value: the file's tokens go in place (OpenFOAM 13
    // engine2Valve2D: "times ( #include "$FOAM_CASE/constant/meshTimes" );").
    writeText(tmp / "case/system/times", "FoamFile { class dictionary; object times; }\n0\n100 // c\n$last\n");
    writeText(tmp / "case/system/inList",
              "last 720;\ntimes ( #include \"$FOAM_CASE/system/times\" #includeIfPresent \"nope\" 800 );\n");
    const auto times = readDictionary(tmp / "case/system/inList", po).get<std::vector<double>>("times");
    CHECK(times.size() == 4 && times[1] == 100 && times[2] == 720 && times[3] == 800);
    writeText(tmp / "case/system/inListMissing", "times ( #include \"nope\" );\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/inListMissing", po); }, "nope"));
    writeText(tmp / "case/system/missingInclude", "#include \"nope\"\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/missingInclude", po); }, "nope"));

    // OpenFOAM 13 #ifeq/#else/#endif (variables, scoped and file-scoped
    // lookups, numbers compared as numbers, nesting) and $<file>!<keyword>
    // relative to the top-level file.
    writeText(tmp / "case/system/schemes", "ddtSchemes { default steadyState; }\n");
    writeText(tmp / "case/system/ifeq", R"X(
ddtSchemes { default Euler; }
timeScheme $schemes!ddtSchemes/default;
n 2;
divSchemes
{
#ifeq $!ddtSchemes/default steadyState
    a wrong;
#else
    a right;
#ifeq $n 2.0
    b yes;
#ifeq x y
    c wrong;
#endif
#else
    b no;
#endif
#endif
}
#ifeq $timeScheme steadyState
steady yes;
#endif
)X");
    const Dictionary ie = readDictionary(tmp / "case/system/ifeq", po);
    CHECK(ie.get<std::string>("timeScheme") == "steadyState");
    CHECK(ie.subDict("divSchemes").get<std::string>("a") == "right");
    CHECK(ie.subDict("divSchemes").get<std::string>("b") == "yes");
    CHECK(!ie.subDict("divSchemes").found("c"));
    CHECK(ie.get<std::string>("steady") == "yes");
    // OpenFOAM 14: the operands in parentheses, "#ifeq (<a> <b>)" and
    // "#if (<switch>)".
    writeText(tmp / "case/system/ifeq14", R"X(
timeScheme $schemes!ddtSchemes/default;
on yes;
PIMPLE
{
#ifeq ($timeScheme steadyState)
    nOuterCorrectors 1;
#else
    nOuterCorrectors 2;
#endif
#ifeq ($timeScheme Euler)
    a wrong;
#else
    a right;
#endif
#if ($on)
    b yes;
#endif
}
)X");
    const Dictionary i14 = readDictionary(tmp / "case/system/ifeq14", po);
    CHECK(i14.subDict("PIMPLE").get<int>("nOuterCorrectors") == 1);
    CHECK(i14.subDict("PIMPLE").get<std::string>("a") == "right");
    CHECK(i14.subDict("PIMPLE").get<std::string>("b") == "yes");
    writeText(tmp / "case/system/ifeq14Open", "#ifeq (a b\nx 1;\n#endif\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/ifeq14Open", po); }, "')'"));
    // #calc with $<file>!<keyword> inside an included file: relative to the
    // top-level file's directory (OpenFOAM 14 moodyChart's includeFunc Uprofile).
    std::filesystem::create_directories(tmp / "case/system/inc");
    writeText(tmp / "case/system/geom", "diameter 0.1;\n");
    writeText(tmp / "case/system/inc/part", "r #calc \"$geom!diameter / 2.0\";\n");
    writeText(tmp / "case/system/top", "#include \"inc/part\"\n");
    const Dictionary top = readDictionary(tmp / "case/system/top", po);
    CHECK(std::abs(top.get<double>("r") - 0.05) < 1e-15);
    writeText(tmp / "case/system/ifeqOpen", "#ifeq a b\nx 1;\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/ifeqOpen", po); }, "#endif"));
}

// #eval: scalar expressions with $variables (at the eval precision), the
// brace, quoted and #{ #} forms, functions, and errors.
static void testEval() {
    const Dictionary d = parseDictionary(
        "r 0.5;\nh 45;\n"
        "y #eval{ $r*sin(degToRad($h)) };\n"
        "m #eval{ -1*$y };\n"
        "p #eval \"2^3 + max(1, 2) - pi()/pi()\";\n"
        "v #eval #{ (1 + 2) * ${r} #};\n"
        "vec ( 0 #eval{ 2*$r } 3 );\n"
        "w constant ${{ 2.1 * (2*pi()) }};  // inline form (v2012+)\n"
        "n ( ${{ -$r }} ${{sqrt(1.0/3.0) * $h}} );\n",
        "evalDict");
    const double y = 0.5 * std::sin(45 * (3.14159265358979323846 / 180.0));
    CHECK(std::abs(d.get<double>("y") - y) < 1e-15);
    CHECK(std::abs(d.get<double>("m") + 0.353553) < 1e-15);  // $y at 6 digits
    CHECK(d.get<double>("p") == 9.0);
    CHECK(d.get<double>("v") == 1.5);
    CHECK(d.get<Vec3>("vec").y == 1.0);
    const TokenList& w = d.lookupStream("w");
    CHECK(w.size() == 2 && w[1].isScalar() && std::abs(w[1].scalarValue - 4.2 * 3.14159265358979323846) < 1e-14);
    CHECK(d.get<std::vector<double>>("n").size() == 2 && d.get<std::vector<double>>("n")[0] == -0.5);
    CHECK(std::abs(d.get<std::vector<double>>("n")[1] - std::sqrt(1.0 / 3.0) * 45) < 1e-13);
    ParseOptions po;
    po.evalPrecision = 12;
    CHECK(std::abs(parseDictionary("y 0.123456789123456;\nz #eval{ $y };\n", "p", po).get<double>("z") -
                   0.123456789123) < 1e-15);
    CHECK(throwsParseError([] { parseDictionary("a #eval{ foo(1) };", "e"); }, "unknown function foo()"));
    CHECK(throwsParseError([] { parseDictionary("a #eval{ 1 + };", "e"); }, "#eval"));
    CHECK(throwsParseError([] { parseDictionary("a #eval{ $nope };", "e"); }, "$nope"));
    CHECK(throwsParseError([] { parseDictionary("a ${{ 1 + 2 ;", "e"); }, "unterminated ${{"));
}

// #calc (OpenFOAM Foundation): C++ expressions of scalars, vectors and
// tensors with typed $variables, written at the stream precision (values
// checked against OpenFOAM 13's foamDictionary -expand); #calcInclude is
// skipped. #includeFunc fieldAverage and #includeConstraint limit templates
// expand to entries.
static void testCalcAndTemplates() {
    const Dictionary d = parseDictionary(
        "angleOfAttack 5;\nspeed 250;\nh 3;\nL (0.3 0.2 0.5);\n"
        "angle #calc \"-degToRad($angleOfAttack)\";\n"
        "#calcInclude \"transform.H\"\n"
        "dragDir #calc \"transform(Ry($angle), vector(1, 0, 0))\";\n"
        "U #calc \"$speed*$<vector>dragDir\";\n"
        "mass #calc \"500*cmptProduct($<vector>L)\";\n"
        "half #calc \"$<scalar>{h}/2\";\nihalf #calc \"$h/2\";\n"
        "Lx #calc \"$<vector>{L}.x() - 3\";\n"
        "lst ( (#calc \"$h-1\" 0.05) );\n"
        "#includeFunc fieldAverage(cylindrical(U), p)\n"
        "#includeConstraint limitTemperature(min=101, max=1000)\n"
        "#includeConstraint limitPressure(minFactor=0.2)\n",
        "calcDict");
    CHECK(d.get<double>("angle") == -0.0872665);
    const Vec3 U = d.get<Vec3>("U");
    // Vec3 holds floats in single-precision builds.
    CHECK(std::abs(U.x - 249.049) < 1e-4 && U.y == 0 && std::abs(U.z - 21.7889) < 1e-5);
    CHECK(d.get<double>("mass") == 15);
    CHECK(d.get<double>("half") == 1.5);
    CHECK(d.get<int>("ihalf") == 1);
    CHECK(d.get<double>("Lx") == -2.7);
    CHECK(d.lookupStream("lst")[2].isLabel() && d.lookupStream("lst")[2].labelValue == 2);
    const Dictionary& fa = d.subDict("fieldAverage(cylindrical(U),p)");
    CHECK(fa.get<std::string>("type") == "fieldAverage");
    CHECK(fa.lookupStream("fields").size() > 2);
    const Dictionary& lt = d.subDict("limitTemperature");
    CHECK(lt.get<double>("min") == 101 && lt.get<double>("max") == 1000);
    const Dictionary& lp = d.subDict("limitPressure");
    CHECK(lp.get<double>("minFactor") == 0.2 && lp.get<double>("maxFactor") == 1.5);
    CHECK(throwsParseError([] { parseDictionary("a #calc \"foo(1)\";", "e"); }, "unknown function foo"));
    CHECK(throwsParseError([] { parseDictionary("a #includeConstraint other(x=1)\n", "e"); }, "#includeConstraint"));
}

// OpenFOAM 13 #includeFunc of a configuration file: found in the case's
// system directory or under <etc>/caseDicts/functions, the arguments set
// field/fields/objects and their keywords, "name" names the entry, the
// #includeEtc runs after the arguments are set, unset fields become empty
// and any other unset placeholder is an error (checked against OpenFOAM 13's
// foamDictionary -expand on the tutorials).
static void testIncludeFuncConfigFiles() {
    TempDir tmp("dict_include_func");
    writeText(tmp / "etc/caseDicts/functions/surfaceFieldValue/patchAverage",
              "patch <patchName>;\nfields (<fieldNames>);\noperation areaAverage;\n"
              "#includeEtc \"caseDicts/functions/surfaceFieldValue/patchValue.cfg\"\n");
    writeText(tmp / "etc/caseDicts/functions/surfaceFieldValue/patchValue.cfg",
              "type surfaceFieldValue;\nregionType patch;\nname $patch;\nwriteControl timeStep;\n");
    writeText(tmp / "etc/caseDicts/functions/fields/mag", "type mag;\nfield <fieldName>;\nexecuteControl writeTime;\n");
    writeText(tmp / "etc/caseDicts/functions/surface/cut", "type surfaces;\npoint <point>;\nfields (<fieldNames>);\n");
    writeText(tmp / "case/system/myProbe", "type probes;\nfields (<fieldNames>);\ncode #{ <vector> x; #};\n");
    writeText(tmp / "case/system/functions",
              "#includeFunc patchAverage(patch=inlet, fields=(p U))\n"
              "#includeFunc patchAverage(name=outletMean, patch=outlet, T)\n"
              "#includeFunc mag(U, executeControl=timeStep)\n"
              "#includeFunc myProbe\n"
              "#includeFuncIfPresent notAnywhere\n");
    ParseOptions po;
    po.caseDir = tmp / "case";
    po.etcDirs = {tmp / "etc"};
    po.foundation = true;  // OpenFOAM 13 expansion (v2412 has its own)
    const Dictionary d = readDictionary(tmp / "case/system/functions", po);
    const Dictionary& a = d.subDict("patchAverage(patch=inlet,fields=(pU))");
    CHECK(a.get<std::string>("type") == "surfaceFieldValue" && a.get<std::string>("patch") == "inlet");
    CHECK(a.get<std::string>("name") == "inlet" && !a.found("field"));
    // The configuration names only fields, so only fields is set (OpenFOAM sets
    // all three; Vela would report an unused objects entry as unread).
    CHECK(a.lookupStream("fields").size() == 4 && !a.found("objects"));
    const Dictionary& o = d.subDict("outletMean");
    CHECK(o.get<std::string>("field") == "T" && o.get<std::string>("patch") == "outlet");
    const Dictionary& m = d.subDict("mag(U,executeControl=timeStep)");
    CHECK(m.get<std::string>("field") == "U" && m.get<std::string>("executeControl") == "timeStep");
    // A case-local file: unset fields become (); verbatim code is kept.
    const Dictionary& p = d.subDict("myProbe");
    CHECK(p.get<std::string>("type") == "probes" && p.lookupStream("fields").size() == 2);
    CHECK(d.size() == 4);
    writeText(tmp / "case/system/bad", "#includeFunc cut(fields=(p))\n");
    CHECK(throwsParseError([&] { readDictionary(tmp / "case/system/bad", po); }, "needs point"));
}

// Without an OpenFOAM 13 etc directory, VelaCFD's built-in configurations
// stand in for #includeFunc, #includeConstraint, #includeModel and
// #includeEtc files.
static void testBuiltinFoundationConfigs() {
    TempDir tmp("dict_builtin_of13");
    std::filesystem::create_directories(tmp / "etc");  // an etc directory without caseDicts
    writeText(tmp / "case/system/functions",
              "#includeFunc forcesIncompressible(patches=(wall), rhoInf=1, CofR=(0 0 0), pitchAxis=(0 1 0))\n"
              "#includeFunc writeObjects(kEpsilon:G)\n"
              "#includeFunc graphUniform(start=(0 0 0), end=(1 0 0), nPoints=5, fields=(U))\n"
              "#includeFunc cellMax(p)\n"
              "#includeFunc Qdot\n");
    writeText(tmp / "case/system/fvConstraints", "#includeConstraint limitTemperature(min=101, max=1000)\n");
    writeText(tmp / "case/system/myGraph",
              "start (0 0 0); end (1 0 0); fields (p); axis distance;\n"
              "#includeEtc \"caseDicts/postProcessing/graphs/graphCell.cfg\"\n");
    ParseOptions po;
    po.caseDir = tmp / "case";
    po.etcDirs = {tmp / "etc"};
    po.foundation = true;
    const Dictionary d = readDictionary(tmp / "case/system/functions", po);
    CHECK(d.size() == 5);
    const Dictionary& f = d.subDict("forcesIncompressible(patches=(wall),rhoInf=1,CofR=(000),pitchAxis=(010))");
    CHECK(f.get<std::string>("type") == "forces" && f.get<std::string>("rho") == "rhoInf");
    CHECK(f.get<double>("rhoInf") == 1 && f.get<std::string>("writeControl") == "timeStep");
    const Dictionary& w = d.subDict("writeObjects(kEpsilon:G)");
    CHECK(w.get<std::string>("type") == "writeObjects" &&
          w.get<std::vector<std::string>>("objects") == std::vector<std::string>{"kEpsilon:G"});
    const Dictionary& g = d.subDict("graphUniform(start=(000),end=(100),nPoints=5,fields=(U))");
    CHECK(g.get<std::string>("type") == "sets" && g.subDict("sets").subDict("line").get<int>("nPoints") == 5);
    CHECK(g.subDict("sets").subDict("line").get<std::string>("type") == "lineUniform");
    const Dictionary& c = d.subDict("cellMax(p)");
    CHECK(c.get<std::string>("type") == "volFieldValue" && c.get<std::string>("operation") == "max");
    CHECK(d.subDict("Qdot").get<std::string>("executeControl") == "writeTime");
    const Dictionary t = readDictionary(tmp / "case/system/fvConstraints", po);
    const Dictionary& l = t.subDict("limitTemperature");
    CHECK(l.get<double>("min") == 101 && l.get<double>("max") == 1000 && l.get<std::string>("cellZone") == "all");
    const Dictionary e = readDictionary(tmp / "case/system/myGraph", po);
    CHECK(e.get<std::string>("type") == "sets" &&
          e.subDict("sets").subDict("line").get<std::string>("type") == "lineCell");
}

// keepVariables leaves $variables in values as written.
static void testKeepVariables() {
    ParseOptions po;
    po.keepVariables = true;
    const Dictionary d = parseDictionary("a 1;\nb $a;\nsub { c { x 2; } d $c; }\n", "keep", po);
    const TokenList& b = d.lookupStream("b");
    CHECK(b.size() == 1 && b[0].isVariable() && b[0].text == "a");
    CHECK(!d.subDict("sub").isDict("d"));
    CHECK(parseDictionary("a 1;\nb $a;\n", "expand").get<double>("b") == 1.0);
}

// Empty nonuniform lists: "0()" in ASCII files, the bare size in binary ones
// (decomposePar writes "value nonuniform 0;" for a patch with no faces on a
// processor).
static void testEmptyNonuniformLists() {
    for (const char* text : {"nonuniform 0()", "nonuniform List<scalar> 0()", "nonuniform 0"}) {
        const TokenList toks = tokenize(text);
        TokenStream ts(toks, text);
        bool uniform = true;
        std::vector<double> v{1.0};
        readFieldValue(ts, 1, uniform, v);
        CHECK(!uniform && v.empty() && ts.eof());
    }
}

static void testWriteRoundTrip() {
    const Dictionary d = parseDictionary(R"X(
solvers
{
    p { solver GAMG; tolerance 1e-06; relTol 0.1; smoother GaussSeidel; }
    "(U|k|epsilon)" { solver smoothSolver; tolerance 1e-05; nSweeps 2; }
}
SIMPLE { consistent yes; residualControl { p 0.01; } }
value nonuniform List<scalar> 3(0.1 0.2 0.3);
)X",
                                         "fvSolution");
    const std::string out = d.toString();
    const Dictionary back = parseDictionary(out, "roundtrip");
    CHECK(back.toString() == out);
    CHECK(back.subDict("solvers").subDict("k").get<std::string>("solver") == "smoothSolver");
    CHECK(back.subDict("solvers").findEntry("U")->isPattern());
    CHECK(toString(back.lookupStream("value")) == "nonuniform List<scalar> 3(0.1 0.2 0.3)");

    // Programmatic construction.
    Dictionary built;
    built.setText("nu", "[0 2 -1 0 0 0 0] 1e-05");
    built.subDictOrAdd("RAS").setText("model", "kOmegaSST");
    built.subDictOrAdd("RAS").setText("turbulence", "on");
    const Dictionary reread = parseDictionary(built.toString(), "built");
    CHECK(reread.subDict("RAS").get<std::string>("model") == "kOmegaSST");
    CHECK(reread.subDict("RAS").get<bool>("turbulence"));
    // Copies keep working parent links for scoped lookups.
    Dictionary copy = reread;
    CHECK(&copy.subDict("RAS").topDict() == &copy);
    CHECK(copy.subDict("RAS").findScoped(":nu") != nullptr);
}

// ASCII numbers are read as OpenFOAM reads them: in long double, then
// rounded to double. With x87 80-bit long double (x86-64 Linux, where
// OpenFOAM's values were measured) that double rounding differs from the
// correctly rounded value for about one number in 15000: these are
// pitzDaily mesh points and decimals checked against OpenFOAM v1912.
static void testOpenFoamNumberReading() {
    const TokenList t = tokenize("-0.01175137839 -0.3558292266440439 861561e-9 0.25");
    CHECK(t.size() == 4);
#if LDBL_MANT_DIG == 64
    CHECK(t[0].isScalar() && t[0].scalarValue == -0x1.8111b4ef19adap-7);  // correctly rounded: ...ad9p-7
    CHECK(t[1].isScalar() && t[1].scalarValue == -0x1.6c5e7f2d96ac0p-2);  // correctly rounded: ...abfp-2
    CHECK(t[2].isScalar() && t[2].scalarValue == 0x1.c3b4c28c4e79ep-11);  // correctly rounded: ...79dp-11
#endif
    CHECK(t[3].isScalar() && t[3].scalarValue == 0.25);
}

// OpenFOAM Foundation "value [unit]" conversions (Foundation dialect only).
static void testFoundationUnits() {
    const char* text =
        "nu 1e-05 [m^2/s]; d 2 [mm]; w 60 [rpm]; p 1.5 [bar]; c (1 2 3) [cm]; h 5 [W/m^2/K];"
        " r 10 [%]; dims [0 2 -1 0 0 0 0]; k 3 [kJ/kg/K]; n 4;"
        " A 6.7e12 [(mol/cm^3)^-0.5/s]; Ea 48.4 [kcal/mol]; W 16 [kg/kmol]; t 2 [hr];"
        " su 0.3 [ m / s]; sc 4 [ cm / s ];";
    const Dictionary ese = parseDictionary(text, "units");
    CHECK(ese.lookupStream("d").size() == 4);  // ESI: the bracket stays as written
    setFoundationDialect(true);
    const Dictionary d = parseDictionary(text, "units");
    setFoundationDialect(false);
    CHECK(d.get<double>("nu") == 1e-05);
    CHECK(std::abs(d.get<double>("d") - 2e-3) < 1e-18);
    CHECK(std::abs(d.get<double>("w") - 2 * 3.14159265358979323846) < 1e-12);
    CHECK(d.get<double>("p") == 1.5e5);
    const std::vector<double> c = d.get<std::vector<double>>("c");
    CHECK(c.size() == 3 && std::abs(c[2] - 0.03) < 1e-15);
    CHECK(d.get<double>("h") == 5);
    CHECK(std::abs(d.get<double>("r") - 0.1) < 1e-15);
    CHECK(d.lookupStream("dims").size() == 9);
    CHECK(d.get<double>("k") == 3000);
    CHECK(d.get<int>("n") == 4);
    // The mole dimension is in kmol: mol = 1e-3.
    CHECK(std::abs(d.get<double>("A") / (6.7e12 / std::sqrt(1e3)) - 1) < 1e-14);
    CHECK(std::abs(d.get<double>("Ea") / (48.4 * 4.184e6) - 1) < 1e-14);
    CHECK(d.get<double>("W") == 16);
    CHECK(d.get<double>("t") == 7200);
    // foamDictionary writes [m/s] spaced out: '/' is then a token of its own.
    CHECK(d.get<double>("su") == 0.3);
    CHECK(std::abs(d.get<double>("sc") - 0.04) < 1e-17);
    // OpenFOAM 13 writes a unit conversion as [dimensions : exponents : multiplier].
    double f = 0;
    CHECK(unitFactor("0 0 1 0 0 0 0 : : 0.0027777777777777779", f) && f == 0.0027777777777777779);
    CHECK(unitFactor("1 -1 -2 0 0 0 0 : 0 1 : 100000", f) && f == 100000);
    CHECK(unitFactor("0 0 1 0 0 0 0", f) && f == 1);
    CHECK(!unitFactor("0 0 1 0 0 0 0 : 2", f));
    CHECK(!unitFactor("0 0 1 : : 2", f));
}

static void run() {
    testLexer();
    testBasicDictionary();
    testVariables();
    testDirectives();
    testWriteRoundTrip();
    testEval();
    testCalcAndTemplates();
    testIncludeFuncConfigFiles();
    testBuiltinFoundationConfigs();
    testKeepVariables();
    testEmptyNonuniformLists();
    testOpenFoamNumberReading();
    testFoundationUnits();
}

VELA_TEST_MAIN(run)
