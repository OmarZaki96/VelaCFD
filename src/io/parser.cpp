// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/parser.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <regex>
#include <sstream>

#include "vela/core/case_local.hpp"
#include "vela/io/calc_expression.hpp"
#include "vela/io/case.hpp"
#include "vela/io/code_stream.hpp"
#include "vela/io/expression.hpp"
#include "vela/io/foundation_configs.hpp"
#include "vela/io/notices.hpp"

#if defined(VELA_HAVE_ZLIB)
#include <zlib.h>
#endif

namespace fs = std::filesystem;

namespace vela::io {

// ---- files ------------------------------------------------------------------------

namespace {

// Digits of a scalar variable expanded into #eval / #calc text: v1912 the
// stream precision; from v2306 16 (ITstream::toString).
int expansionPrecision(int streamPrecision) { return esiSince(2306) ? 16 : streamPrecision; }

// A scalar variable expanded into #eval text. OpenFOAM up to v2212 writes it
// in fixed notation with the stream precision as decimal places
// (stringOps entryToString); from v2306 with 16 significant digits.
std::string evalExpandedScalar(double v, int streamPrecision) {
    char buf[384];
    if (!foundationDialect() && !esiSince(2306))
        std::snprintf(buf, sizeof(buf), "%.*f", streamPrecision, v);
    else
        std::snprintf(buf, sizeof(buf), "%.*g", expansionPrecision(streamPrecision), v);
    return buf;
}

// "${{ ... }}": the lexer keeps the inner braces in the variable's text.
bool isExpressionVariable(const std::string& text) {
    return text.size() >= 2 && text.front() == '{' && text.back() == '}';
}

bool endsWith(const std::string& s, const std::string& suffix) {
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

std::string readPlain(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw ParseError("cannot open file " + path);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::string readGzip(const std::string& path) {
#if defined(VELA_HAVE_ZLIB)
    gzFile f = gzopen(path.c_str(), "rb");
    if (!f) throw ParseError("cannot open file " + path);
    gzbuffer(f, 1 << 20);
    std::string out;
    std::vector<char> chunk(1 << 20);
    for (;;) {
        const int n = gzread(f, chunk.data(), static_cast<unsigned>(chunk.size()));
        if (n < 0) {
            int err = 0;
            const std::string msg = gzerror(f, &err);
            gzclose(f);
            throw ParseError("error decompressing " + path + ": " + msg);
        }
        if (n == 0) break;
        out.append(chunk.data(), static_cast<std::size_t>(n));
    }
    gzclose(f);
    return out;
#else
    throw ParseError("cannot read compressed file " + path + ": VelaCFD was built without zlib");
#endif
}

}  // namespace

namespace {
// OpenFOAM 13 (IFstream, fileStat variants) also reads <file>.orig. A
// controlDict is read before the dialect is known; only OpenFOAM 13 runs a
// case whose controlDict exists only as controlDict.orig, so it always may.
bool origAllowed(const std::string& path) { return foundationDialect() || fs::path(path).filename() == "controlDict"; }
}  // namespace

bool fileExists(const std::string& path) {
    std::error_code ec;
    return fs::is_regular_file(path, ec) || fs::is_regular_file(path + ".gz", ec) ||
           (origAllowed(path) && fs::is_regular_file(path + ".orig", ec));
}

std::string readFileContents(const std::string& path, std::string* resolved) {
    std::error_code ec;
    std::string actual = path;
    if (!fs::is_regular_file(path, ec)) {
        if (fs::is_regular_file(path + ".gz", ec))
            actual = path + ".gz";
        else if (origAllowed(path) && fs::is_regular_file(path + ".orig", ec))
            actual = path + ".orig";
        else
            throw ParseError("cannot find file " + path);
    }
    if (resolved) *resolved = actual;
    return endsWith(actual, ".gz") ? readGzip(actual) : readPlain(actual);
}

// ---- built-in etc files -------------------------------------------------------------

const char* builtinEtcFile(std::string_view name, bool foundation) {
    // OpenFOAM 13 mesh-generation defaults (etc/caseDicts/mesh/generation).
    if (foundation && name == "caseDicts/mesh/generation/meshQualityDict") {
        return R"(
maxNonOrtho 65;
maxBoundarySkewness 20;
maxInternalSkewness 4;
maxConcave 80;
minVol -1e30;
minTetQuality 1e-15;
minTwist 0.02;
minDeterminant 0.001;
minFaceWeight 0.05;
minVolRatio 0.01;
nSmoothScale 4;
errorReduction 0.75;
)";
    }
    if (foundation && name == "caseDicts/mesh/generation/meshQualityDict.cfg") {
        return R"(
maxNonOrtho 65;
maxBoundarySkewness 20;
maxInternalSkewness 4;
maxConcave 80;
minVol -1e30;
minTetQuality -1e30;
minTwist 0.02;
minDeterminant 0.001;
minFaceWeight 0.05;
minVolRatio 0.01;
nSmoothScale 4;
errorReduction 0.75;
relaxed { maxNonOrtho 75; }
)";
    }
    if (foundation && name == "caseDicts/mesh/generation/snappyHexMeshDict.cfg") {
        return R"(
castellatedMesh true;
snap true;
addLayers true;
castellatedMeshControls
{
    maxLocalCells 100000;
    maxGlobalCells 100000000;
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 3;
    resolveFeatureAngle 30;
    allowFreeStandingZoneFaces true;
    extendedRefinementSpan true;
    features ();
}
snapControls
{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 100;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
    implicitFeatureSnap true;
}
addLayersControls
{
    featureAngle 100;
    slipFeatureAngle 30;
    nLayerIter 50;
    nRelaxedIter 20;
    nRelaxIter 5;
    nGrow 0;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.6;
    minMedialAxisAngle 90;
    nMedialAxisIter 10;
    nBufferCellsNoExtrude 0;
    additionalReporting false;
}
meshQualityControls
{
    #include "${FOAM_CASE}/system/meshQualityDict"
}
debug 0;
mergeTolerance 1e-6;
)";
    }
    if (name == "caseDicts/setConstraintTypes" && !foundation && v2412Dialect()) {
        // OpenFOAM v2412's copy: cyclicAMI evaluates from its value (else
        // the AMI interpolation), processor patches carry no value.
        return R"(
cyclic { type cyclic; }
cyclicAMI { type cyclicAMI; value $internalField; }
cyclicACMI { type cyclicACMI; value $internalField; }
cyclicSlip { type cyclicSlip; }
empty { type empty; }
nonuniformTransformCyclic { type nonuniformTransformCyclic; }
processor { type processor; }
processorCyclic { type processorCyclic; }
symmetryPlane { type symmetryPlane; }
symmetry { type symmetry; }
wedge { type wedge; }
overset { type overset; }
)";
    }
    if (name == "caseDicts/setConstraintTypes") {
        // OpenFOAM 14 gives the coupled constraint types no value (the
        // internal field may be a field function).
        if ((foundation || foundationDialect()) && foundationVersion() >= 14)
            return R"(
cyclic { type cyclic; }
cyclicSlip { type cyclicSlip; }
nonConformalCyclic { type nonConformalCyclic; }
nonConformalError { type nonConformalError; }
empty { type empty; }
processor { type processor; }
processorCyclic { type processorCyclic; }
nonConformalProcessorCyclic { type nonConformalProcessorCyclic; }
symmetryPlane { type symmetryPlane; }
symmetry { type symmetry; }
wedge { type wedge; }
internal { type internal; }
)";
        return R"(
cyclic { type cyclic; }
cyclicAMI { type cyclicAMI; }
cyclicACMI { type cyclicACMI; value $internalField; }
cyclicSlip { type cyclicSlip; }
empty { type empty; }
nonConformalCyclic { type nonConformalCyclic; value $internalField; }
nonConformalError { type nonConformalError; }
nonConformalProcessorCyclic { type nonConformalProcessorCyclic; value $internalField; }
nonuniformTransformCyclic { type nonuniformTransformCyclic; }
processor { type processor; value $internalField; }
processorCyclic { type processorCyclic; value $internalField; }
nonConformalProcessorCyclic { type nonConformalProcessorCyclic; value $internalField; }
symmetryPlane { type symmetryPlane; }
symmetry { type symmetry; }
wedge { type wedge; }
overset { type overset; }
internal { type internal; }
)";
    }
    if (name == "caseDicts/functions/fields/fieldAverage.cfg") {
        // OpenFOAM 13: a fieldAverage function object written at write times.
        return R"(
type fieldAverage;
libs ("libfieldFunctionObjects.so");
writeControl writeTime;
)";
    }
    // OpenFOAM.com (v2412) etc/caseDicts defaults, for cases run without an
    // OpenFOAM installation (an installed etc directory is read first).
    if (!foundation && name == "caseDicts/meshQualityDict") {
        return R"(
maxNonOrtho 65;
maxBoundarySkewness 20;
maxInternalSkewness 4;
maxConcave 80;
minVol 1e-13;
minTetQuality 1e-15;
minArea -1;
minTwist 0.02;
minDeterminant 0.001;
minFaceWeight 0.05;
minVolRatio 0.01;
minTriangleTwist -1;
minEdgeLength -1;
)";
    }
    if (!foundation && name == "caseDicts/mesh/generation/meshQualityDict.cfg") {
        return R"(
maxNonOrtho 65;
maxBoundarySkewness 20;
maxInternalSkewness 4;
maxConcave 80;
minVol 1e-13;
minTetQuality 1e-15;
minArea -1;
minTwist 0.02;
minDeterminant 0.001;
minFaceWeight 0.05;
minVolRatio 0.01;
minTriangleTwist -1;
nSmoothScale 4;
errorReduction 0.75;
relaxed { maxNonOrtho 75; }
)";
    }
    if (!foundation && name == "caseDicts/mesh/generation/snappyHexMeshDict.cfg") {
        return R"(
castellatedMesh true;
snap true;
addLayers true;
castellatedMeshControls
{
    maxLocalCells 100000;
    maxGlobalCells 100000000;
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 3;
    resolveFeatureAngle 30;
    allowFreeStandingZoneFaces true;
    features ();
}
snapControls
{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 100;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
    implicitFeatureSnap true;
}
addLayersControls
{
    featureAngle 100;
    slipFeatureAngle 30;
    nLayerIter 50;
    nRelaxedIter 20;
    nRelaxIter 5;
    nGrow 0;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle 90;
    nMedialAxisIter 10;
    nBufferCellsNoExtrude 0;
    additionalReporting false;
}
meshQualityControls
{
    #include "<system>/meshQualityDict"
}
debug 0;
mergeTolerance 1e-6;
)";
    }
    if (!foundation && name == "caseDicts/foamyHexMeshDict") {
        return R"(
surfaceConformation
{
    pointPairDistanceCoeff 0.1;
    mixedFeaturePointPPDistanceCoeff 5.0;
    featurePointExclusionDistanceCoeff 0.65;
    featureEdgeExclusionDistanceCoeff 0.65;
    surfaceSearchDistanceCoeff 5;
    maxSurfaceProtrusionCoeff 0.1;
    maxQuadAngle 125;
    surfaceConformationRebuildFrequency 10;
    featurePointControls
    {
        specialiseFeaturePoints on;
        edgeAiming on;
        guardFeaturePoints off;
        snapFeaturePoints off;
        circulateEdges off;
    }
    conformationControls
    {
        edgeSearchDistCoeff 5;
        surfacePtReplaceDistCoeff 0.5;
        surfacePtExclusionDistanceCoeff 0.5;
        maxIterations 15;
        iterationToInitialHitRatioLimit 0.001;
    }
    additionalFeatures {}
}
initialPoints
{
    minimumSurfaceDistanceCoeff 0.55;
    fixInitialPoints false;
    initialPointsMethod autoDensity;
    autoDensityCoeffs
    {
        minLevels 4;
        maxSizeRatio 5.0;
        sampleResolution 5;
        surfaceSampleResolution 5;
    }
}
motionControl
{
    maxSmoothingIterations 100;
    maxRefinementIterations 0;
    cellAspectRatioControl
    {
        aspectRatio 1.0;
        aspectRatioDirection (1 0 0);
    }
    relaxationModel adaptiveLinear;
    adaptiveLinearCoeffs
    {
        relaxationStart 1.0;
        relaxationEnd 0.0;
    }
    objOutput no;
    timeChecks no;
    printVertexInfo off;
    maxLoadUnbalance 0.2;
    alignmentAcceptanceAngle 48;
    pointInsertionCriteria
    {
        cellCentreDistCoeff 1.75;
        faceAreaRatioCoeff 0.0025;
        acceptanceAngle 21.5;
    }
    pointRemovalCriteria
    {
        cellCentreDistCoeff 0.65;
    }
    faceAreaWeightModel piecewiseLinearRamp;
    piecewiseLinearRampCoeffs
    {
        lowerAreaFraction 0.5;
        upperAreaFraction 1.0;
    }
}
polyMeshFiltering
{
    filterEdges on;
    filterFaces off;
    writeTetDualMesh false;
    writeCellShapeControlMesh false;
    writeBackgroundMeshDecomposition false;
}
backgroundMeshDecomposition
{
    minLevels 1;
    sampleResolution 4;
    spanScale 20;
    maxCellWeightCoeff 20;
}
meshQualityControls
{
    #includeEtc "caseDicts/meshQualityDict"
}
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/numerical/solverInfo.cfg") {
        return R"(
type solverInfo;
libs (utilityFunctionObjects);
writeControl timeStep;
writeInterval 1;
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/probes/probes.cfg") {
        return R"(
type probes;
libs ("libsampling.so");
writeControl timeStep;
writeInterval 1;
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/graphs/sampleDict.cfg") {
        return R"(
interpolationScheme cellPoint;
setFormat raw;
setConfig { type uniform; axis distance; nPoints 100; }
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/graphs/graph.cfg") {
        return R"(
type sets;
libs ("libsampling.so");
writeControl writeTime;
sets ( line { $setConfig; start $start; end $end; } );
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/visualization/streamlines.cfg") {
        return R"(
type streamLine;
libs ("libfieldFunctionObjects.so");
executeControl writeTime;
writeControl writeTime;
setFormat vtk;
direction forward;
lifeTime 10000;
nSubCycle 5;
cloud particleTracks;
seedSampleSet { type uniform; axis x; start $start; end $end; nPoints $nLines; }
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/solvers/scalarTransport/scalarTransport.cfg") {
        return R"(
type scalarTransport;
libs ("libsolverFunctionObjects.so");
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/numerical/residuals.cfg") {
        // (OpenFOAM v1912's file: the residuals template is solverInfo.)
        return R"(
type solverInfo;
libs ("libutilityFunctionObjects.so");
writeControl timeStep;
writeInterval 1;
)";
    }
    if (!foundation && name == "caseDicts/profiling/parallel.cfg") {
        return R"(
type parProfiling;
libs (utilityFunctionObjects);
detail 0;
executeControl onEnd;
writeControl none;
)";
    }
    if (!foundation && name == "caseDicts/postProcessing/visualization/runTimePostPro.cfg") {
        // (Vela does not render images: the object is reported as ignored.)
        return R"(
type runTimePostProcessing;
libs ("librunTimePostProcessing.so");
writeControl writeTime;
output
{
    name image;
    width 1400;
    height 1050;
}
colourScheme
{
    black
    {
        background (0 0 0);
        text (0.75 0.75 0.75);
        edge (1 0 0);
        surface (0.5 0.5 0.5);
        line (1 0 0);
        point (0.5 0.5 0.5);
    }
    blueGradient
    {
        background (1 1 1);
        background2 (0 0 1);
        text (0 0 0);
        edge (1 0 0);
        surface (0.5 0.5 0.5);
        line (1 0 0);
        point (0.5 0.5 0.5);
    }
    greyGradient
    {
        background (0.5 0.5 0.5);
        background2 (0.7 0.7 0.7);
        text (1 1 1);
        edge (1 0 0);
        surface (0.5 0.5 0.5);
        line (1 0 0);
        point (0.5 0.5 0.5);
    }
    paraview
    {
        background (0.317647 0.341176 0.431373);
        text (0.75 0.75 0.75);
        edge (1 0 0);
        surface (0.5 0.5 0.5);
        line (1 0 0);
        point (0.5 0.5 0.5);
    }
}
scalarBar
{
    right
    {
        visible true;
        vertical true;
        position (0.8 0.1);
        size (0.1 0.75);
        fontSize 0;
        labelFormat "%f";
        numberOfLabels 5;
        bold yes;
        italic yes;
        shadow yes;
    }
    bottom
    {
        visible true;
        vertical false;
        position (0.2 0.1);
        size (0.6 0.1);
        fontSize 0;
        labelFormat "%f";
        numberOfLabels 5;
        bold yes;
        italic yes;
        shadow yes;
    }
}
)";
    }
    if (name == "caseDicts/surface/surfaceFeatureExtractDict.cfg") {
        // Defaults of surfaceFeatureExtract entries.
        return R"(
extractionMethod extractFromSurface;
includedAngle 150;
geometricTestOnly no;
subsetFeatures { nonManifoldEdges yes; openEdges yes; }
trimFeatures { minElem 0; minLen 0; }
writeObj yes;
)";
    }
    return nullptr;
}

// ---- header --------------------------------------------------------------------------

bool readHeader(Lexer& lexer, FileHeader& header) {
    Token t;
    if (!lexer.next(t)) return false;
    if (!t.isWord("FoamFile")) {
        lexer.putBack(std::move(t));
        return false;
    }
    Token open;
    if (!lexer.next(open) || !open.isPunct('{')) lexer.error("expected '{' after FoamFile");

    // The header itself is always ASCII; parse with compounds disabled.
    lexer.setReadCompounds(false);
    Dictionary d("FoamFile");
    parseDictionaryBody(lexer, d, ParseOptions{}, "", '}');
    lexer.setReadCompounds(true);

    header.present = true;
    header.dict = d;
    header.format = d.getOrDefault<std::string>("format", "ascii");
    header.className = d.getOrDefault<std::string>("class", "");
    header.object = d.getOrDefault<std::string>("object", "");
    // OpenFOAM never reads the location entry, so any tokens are accepted
    // there (hotBoxes' Allrun.pre rewrites "wallFilm" inside it, leaving
    // "0/region0_to_"(region0_to.*)"Region_masterRegion").
    try {
        header.location = d.getOrDefault<std::string>("location", "");
    } catch (const ParseError&) {
        header.location.clear();
    }
    header.arch = d.getOrDefault<std::string>("arch", "");
    header.note = d.getOrDefault<std::string>("note", "");

    StreamFormat f;
    if (header.format == "binary")
        f.binary = true;
    else if (header.format != "ascii")
        lexer.error("unknown format '" + header.format + "'");
    if (!header.arch.empty()) {
        try {
            f.applyArch(header.arch);
        } catch (const ParseError& e) {
            lexer.error(e.what());
        }
    }
    header.stream = f;
    lexer.setFormat(f);
    return true;
}

// ---- parser ----------------------------------------------------------------------------

namespace {

constexpr int kMaxIncludeDepth = 64;

class Parser {
public:
    Parser(const ParseOptions& opts, int depth, std::string topDir = "")
        : opts_(opts), depth_(depth), topDir_(std::move(topDir)) {}

    void parseEntries(Lexer& lx, Dictionary& dict, const std::string& fileDir, char closing);

private:
    void parseKeywordEntry(Lexer& lx, Dictionary& dict, std::string key, bool pattern, bool quoted, int line,
                           const std::string& fileDir);
    void readPrimitive(Lexer& lx, const Dictionary& ctx, TokenList& out);
    void expandVariable(Lexer& lx, const Token& var, const Dictionary& ctx, TokenList& out);
    // A variable name with variables inside ("_${FOAM_EXECUTABLE}" of
    // "${_${FOAM_EXECUTABLE}}"): those are replaced by their dictionary
    // value or environment variable (empty is an error), as OpenFOAM's
    // recursive substitution does.
    std::string resolveName(Lexer& lx, const std::string& name, const Dictionary& ctx);
    // The entries of d as tokens ("key value;" and "key { ... }").
    void appendDictTokens(const Dictionary& d, int line, TokenList& out);
    std::vector<Token> evalDirective(Lexer& lx, const Token& at, const Dictionary& ctx);
    // #calc "<C++ expression>": the tokens OpenFOAM writes for its value.
    TokenList calcDirective(Lexer& lx, const Token& at, const Dictionary& ctx);
    // #codeStream { code ...; }: parses the dictionary (inside `parent`, so
    // $variables resolve outwards), runs the code and returns its output.
    std::string codeStream(Lexer& lx, Dictionary& parent, const Token& at, const std::string& fileDir,
                           bool dictOutput = false);
    std::string expandCodeVariables(Lexer& lx, const std::string& raw, const Dictionary& ctx,
                                    const std::string& fileDir);
    std::vector<Token> evalText(Lexer& lx, const std::string& raw, const Token& at, const Dictionary& ctx);
    void directive(Lexer& lx, Dictionary& dict, const Token& tok, const std::string& fileDir);
    bool includeFunction(Lexer& lx, Dictionary& dict, std::string call, const std::string& fileDir);
    void includeFile(Lexer& lx, Dictionary& dict, const std::string& path, bool optional);
    std::string expandPath(Lexer& lx, const std::string& raw, const std::string& fileDir) const;
    // OpenFOAM 13 "$<file>!<keys>": an entry of another dictionary file
    // (relative to this file's directory), keys separated by '/'.
    const Entry* findInFile(Lexer& lx, const std::string& name, const std::string& fileDir);
    void warn(const std::string& msg) const {
        if (opts_.warnings) opts_.warnings->push_back(msg);
    }

    const ParseOptions& opts_;
    int depth_;
    // The directory of the top-level file, which file-scoped variables
    // ($<file>!<keyword>) are relative to inside included files (OpenFOAM
    // 13: the top dictionary's path); empty when not known.
    std::string topDir_;
    std::string topDirFor(const Lexer& lx) const {
        return depth_ == 0 ? std::filesystem::path(lx.sourceName()).parent_path().string() : topDir_;
    }
    Dictionary::MergeMode mode_ = Dictionary::MergeMode::Merge;
    // OpenFOAM v2412 conditionals: the #if/#ifeq branches being read.
    int conditions_ = 0;
    // #if <rest of line> (variables expanded; Switch of the first token).
    bool ifCondition(Lexer& lx, const Dictionary& dict);
    // #ifeq <token> <token>.
    bool ifeqCondition(Lexer& lx, const Dictionary& dict);
    // Skip to the branch to read (true: #else or a true #elif, when
    // `branches`) or past the matching #endif (false).
    bool skipBranch(Lexer& lx, const Dictionary& dict, bool branches);
};

void Parser::parseEntries(Lexer& lx, Dictionary& dict, const std::string& fileDir, char closing) {
    Token tok;
    for (;;) {
        if (!lx.next(tok)) {
            if (closing) lx.error(std::string("unexpected end of input, expected '") + closing + "'");
            return;
        }
        if (closing && tok.isPunct(closing)) return;
        if (tok.isPunct(';')) continue;  // stray semicolons are harmless

        switch (tok.type) {
            case Token::Type::Word:
                parseKeywordEntry(lx, dict, tok.text, false, false, tok.line, fileDir);
                break;
            case Token::Type::String:
                parseKeywordEntry(lx, dict, tok.text, looksLikePattern(tok.text), true, tok.line, fileDir);
                break;
            case Token::Type::Label:
            case Token::Type::Scalar:
                parseKeywordEntry(lx, dict, tok.toString(), false, false, tok.line, fileDir);
                break;
            case Token::Type::Variable: {
                if (opts_.keepVariableEntries) {
                    Token semi;
                    if (lx.next(semi) && !semi.isPunct(';')) lx.putBack(std::move(semi));
                    auto entry = std::make_unique<Entry>("$" + tok.text, false, TokenList{});
                    entry->setLine(tok.line);
                    dict.add(std::move(entry), mode_);
                    break;
                }
                // "$name;" at keyword position merges a dictionary's entries.
                // "${...$other...}": the inner variables are expanded first
                // (OpenFOAM's recursive substitution, e.g. "${/$LESModel}",
                // "${_${FOAM_EXECUTABLE}}").
                const std::string name = resolveName(lx, tok.text, dict);
                const Entry* e = name.find('!') != std::string::npos && name[0] != '!'
                                     ? findInFile(lx, name, fileDir)
                                     : dict.findScoped(name, true, false);
                if (!e) {
                    // As OpenFOAM: an unknown "$name;" entry is skipped.
                    warn(lx.sourceName() + ":" + std::to_string(tok.line) + ": ignoring undefined $" + tok.text);
                    Token semi;
                    if (lx.next(semi) && !semi.isPunct(';')) lx.putBack(std::move(semi));
                    break;
                }
                if (!e->isDict()) lx.error("$" + tok.text + " used as an entry must be a dictionary");
                // The template is referenced, not read: its entries share
                // their used flags with the merged copies, and what those do
                // not read is reported at the template's own level (a
                // "(cellDisplacement)" solver that only cellDisplacementFinal
                // merges, in a case whose solver never moves the mesh).
                e->markReferenced();
                const Dictionary copy = e->dict();  // copy: `e` may live inside `dict`
                dict.merge(copy, Dictionary::MergeMode::Merge);
                Token semi;
                if (lx.next(semi) && !semi.isPunct(';')) lx.putBack(std::move(semi));
                break;
            }
            case Token::Type::Directive:
                directive(lx, dict, tok, fileDir);
                break;
            default:
                lx.error("unexpected '" + tok.toString() + "' where a keyword was expected");
        }
    }
}

void Parser::parseKeywordEntry(Lexer& lx, Dictionary& dict, std::string key, bool pattern, bool quoted, int line,
                               const std::string& fileDir) {
    Token t;
    if (!lx.next(t)) lx.error("unexpected end of input after keyword '" + key + "'");

    if (t.isPunct('{')) {
        // Attach a temporary parent so $variables inside resolve outwards.
        Dictionary& subRef = dict.set("\x01parsing", Dictionary()).dict();
        subRef.setName(key);
        parseEntries(lx, subRef, fileDir, '}');
        Dictionary done = std::move(subRef);
        dict.remove("\x01parsing");
        auto entry = std::make_unique<Entry>(std::move(key), pattern, std::make_unique<Dictionary>(std::move(done)));
        entry->setLine(line);
        entry->setQuoted(quoted);
        dict.add(std::move(entry), mode_);
        return;
    }

    // "key $dictVar;" copies a dictionary (not "${{ expression }}").
    if (t.isVariable() && !opts_.keepVariables && !isExpressionVariable(t.text)) {
        Token after;
        const bool haveAfter = lx.next(after);
        if (haveAfter && after.isPunct(';')) {
            t.text = resolveName(lx, t.text, dict);
            const Entry* e = dict.findScoped(t.text, false);
            if (e && e->isDict()) {
                Dictionary copy = e->dict();
                auto entry =
                    std::make_unique<Entry>(std::move(key), pattern, std::make_unique<Dictionary>(std::move(copy)));
                entry->setLine(line);
                entry->setQuoted(quoted);
                dict.add(std::move(entry), mode_);
                return;
            }
        }
        if (haveAfter) lx.putBack(std::move(after));
    }
    lx.putBack(std::move(t));

    TokenList value;
    readPrimitive(lx, dict, value);
    auto entry = std::make_unique<Entry>(std::move(key), pattern, std::move(value));
    entry->setLine(line);
    entry->setQuoted(quoted);
    dict.add(std::move(entry), mode_);
}

namespace {

// The entry text of an OpenFOAM Foundation #includeFunc / #includeConstraint
// template call "name(arg, key=value, ...)", for the templates whose result
// changes a run: fieldAverage (its <field>Mean fields may be read by other
// function objects), adjustTimeStepToChemistry (the time step) and the
// limitPressure / limitLowPressure /
// limitTemperature constraints. The defaults are those of OpenFOAM 13's
// etc/caseDicts templates. Returns "" for other templates.
std::string expandIncludeTemplate(const std::string& directive, const std::string& rest) {
    std::string call = rest;
    const auto b = call.find_first_not_of(" \t");
    const auto e = call.find_last_not_of(" \t;");
    call = b == std::string::npos ? "" : call.substr(b, e - b + 1);
    const auto open = call.find('(');
    std::string name = open == std::string::npos ? call : call.substr(0, open);
    while (!name.empty() && std::isspace(static_cast<unsigned char>(name.back()))) name.pop_back();
    std::vector<std::string> positional;
    std::vector<std::pair<std::string, std::string>> named;
    if (open != std::string::npos) {
        if (call.back() != ')') return "";
        const std::string inner = call.substr(open + 1, call.size() - open - 2);
        int depth = 0;
        std::string cur;
        const auto flush = [&] {
            if (cur.empty()) return;
            int dd = 0;
            std::size_t eq = std::string::npos;
            for (std::size_t i = 0; i < cur.size(); ++i) {
                if (cur[i] == '(') ++dd;
                if (cur[i] == ')') --dd;
                if (cur[i] == '=' && dd == 0) {
                    eq = i;
                    break;
                }
            }
            if (eq == std::string::npos)
                positional.push_back(cur);
            else
                named.emplace_back(cur.substr(0, eq), cur.substr(eq + 1));
            cur.clear();
        };
        for (char c : inner) {
            if (c == '(') ++depth;
            if (c == ')') --depth;
            if (c == ',' && depth == 0) {
                flush();
                continue;
            }
            if (!std::isspace(static_cast<unsigned char>(c))) cur += c;
        }
        flush();
    }
    // The call (without blanks) names the function, a plain keyword.
    std::string word;
    for (char c : call)
        if (!std::isspace(static_cast<unsigned char>(c))) word += c;
    const std::string key = word + "\n{\n";
    if (directive == "includeFunc" && name == "fieldAverage" && named.empty() && !positional.empty()) {
        std::string text = key + "type fieldAverage;\nwriteControl writeTime;\nfields (";
        for (const auto& f : positional) text += " \"" + f + "\" { mean yes; prime2Mean no; }";
        return text + " );\n}\n";
    }
    if (directive == "includeFunc" && name == "adjustTimeStepToChemistry" && positional.empty()) {
        // Changes the run's time steps (the chemistry's deltaTChem).
        std::string text = key + "type adjustTimeStepToChemistry;\n";
        for (const auto& [k, v] : named) text += k + " " + v + ";\n";
        return text + "}\n";
    }
    if (directive == "includeFunc" && name == "scalarTransport" && positional.size() <= 1) {
        // etc/caseDicts/functions/solvers/scalarTransport: the field is the
        // positional argument (or field=...), viscosity diffusivity.
        std::vector<std::pair<std::string, std::string>> entries = {{"type", "scalarTransport"},
                                                                    {"field", "<fieldName>"},
                                                                    {"diffusivity", "viscosity"},
                                                                    {"alphal", "1"},
                                                                    {"alphat", "1"},
                                                                    {"writeControl", "writeTime"}};
        if (!positional.empty()) entries[1].second = positional[0];
        for (const auto& [k, v] : named) {
            bool found = false;
            for (auto& [ek, ev] : entries)
                if (ek == k) {
                    ev = v;
                    found = true;
                }
            if (!found) entries.emplace_back(k, v);
        }
        if (entries[1].second == "<fieldName>") return "";
        std::string text = key + "schemesField " + entries[1].second + ";\n";
        for (const auto& [k, v] : entries) text += k + " " + v + ";\n";
        return text + "}\n";
    }
    if (directive == "includeModel" && name == "clouds" && positional.empty()) {
        // etc/caseDicts/fvModels/clouds, entry named by name= (else clouds).
        std::string entryName = "clouds", text;
        for (const auto& [k, v] : named)
            if (k == "name")
                entryName = v;
            else
                text += k + " " + v + ";\n";
        return entryName + "\n{\ntype clouds;\nlibs (\"liblagrangianParcel.so\");\n" + text + "}\n";
    }
    if (directive == "includeModel" && positional.empty() &&
        (name == "parcelCloud" || name == "dynamicParcelCloud" || name == "kinematicParcelCloud" ||
         name == "particleCloud" || name == "kinematicParticleCloud")) {
        // OpenFOAM 13 etc/caseDicts/fvModels/Lagrangian/<name>: the cloud
        // fvModel, named by the `name` argument (else the file's name).
        std::string entry = name;
        for (const auto& [k, v] : named) {
            if (k != "name") return "";
            entry = v;
        }
        return entry + "\n{\ntype " + name +
               ";\nlibs (\"libLagrangianCloud.so\");\nexecuteControl timeStep;\nwriteControl writeTime;\n}\n";
    }
    if (directive != "includeConstraint" || !positional.empty()) return "";
    std::vector<std::pair<std::string, std::string>> entries;
    std::string type;
    if (name == "limitPressure") {
        type = "limitPressure";
        entries = {{"minFactor", "0.1"}, {"maxFactor", "1.5"}};
    } else if (name == "limitLowPressure") {
        type = "limitPressure";
        entries = {{"min", "1e4"}};
    } else if (name == "limitTemperature") {
        type = "limitTemperature";
        entries = {{"min", "200"}, {"max", "6000"}};
    } else {
        return "";
    }
    for (const auto& [k, v] : named) {
        bool found = false;
        for (auto& [ek, ev] : entries)
            if (ek == k) {
                ev = v;
                found = true;
            }
        if (!found) entries.emplace_back(k, v);
    }
    // Named after the template (and phase): fvConstraints translations
    // write the name back as a plain keyword.
    std::string entryName = name;
    for (const auto& [k, v] : named)
        if (k == "phase") entryName += "." + v;
    std::string text = entryName + "\n{\ntype " + type + ";\ncellZone all;\n";
    for (const auto& [k, v] : entries) text += k + " " + v + ";\n";
    return text + "}\n";
}

// OpenFOAM.com #includeFunc: the file of a function-object template, first
// <case>/system/<name>, then the first file named <name> anywhere below
// <etc>/caseDicts/postProcessing (files of a directory before its
// sub-directories, as OpenFOAM's search()).
std::string findInTree(const fs::path& dir, const std::string& name) {
    std::error_code ec;
    if (!fs::is_directory(dir, ec)) return "";
    std::vector<fs::path> subdirs;
    std::vector<fs::path> entries;
    for (const auto& e : fs::directory_iterator(dir, ec)) entries.push_back(e.path());
    std::sort(entries.begin(), entries.end());
    for (const auto& e : entries) {
        if (fs::is_directory(e, ec))
            subdirs.push_back(e);
        else if (e.filename().string() == name)
            return e.string();
    }
    for (const auto& d : subdirs)
        if (std::string f = findInTree(d, name); !f.empty()) return f;
    return "";
}

// Built-in copies of the simplest etc/caseDicts/postProcessing/fields
// templates (the same in v1912 and v2412), used when no OpenFOAM etc
// directory is available.
std::string builtinFunctionTemplate(const std::string& name) {
    std::string field;
    // Templates that are only #includeEtc lines and defaults (OpenFOAM.com
    // etc/caseDicts/postProcessing), resolved through builtinEtcFile.
    if (name == "residuals") return "#includeEtc \"caseDicts/postProcessing/numerical/residuals.cfg\"\nfields (p U);\n";
    if (name == "solverInfo")
        return "#includeEtc \"caseDicts/postProcessing/numerical/solverInfo.cfg\"\nfields (p U);\n";
    if (name == "probes")
        return "#includeEtc \"caseDicts/postProcessing/probes/probes.cfg\"\nfields (p U);\n"
               "probeLocations ((0 0 0));\n";
    if (name == "singleGraph")
        return "start (0 1e-06 0);\nend (1 1e-06 0);\nfields (U p);\n"
               "#includeEtc \"caseDicts/postProcessing/graphs/sampleDict.cfg\"\n"
               "#includeEtc \"caseDicts/postProcessing/graphs/graph.cfg\"\n";
    if (name == "streamlines")
        return "nLines 20;\nstart (0 -4 1e-06);\nend (0 4 1e-06);\nfields (U p);\n"
               "#includeEtc \"caseDicts/postProcessing/visualization/streamlines.cfg\"\n";
    if (name == "scalarTransport")
        return "type scalarTransport;\nlibs (\"libsolverFunctionObjects.so\");\nwriteControl writeTime;\n"
               "field s;\nschemesField s;\nD 1e-09;\n";
    if (name == "Q" || name == "MachNo")
        field = "U";
    else if (name == "mag" || name == "components")
        field = "<fieldName>";
    else if (name != "writeCellCentres" && name != "wallShearStress")
        return "";
    std::string text = "type " + name + ";\nlibs " +
                       (v2412Dialect() ? "(fieldFunctionObjects)" : "(\"libfieldFunctionObjects.so\")") + ";\n";
    if (!field.empty()) text += "field " + field + ";\n";
    if (name == "wallShearStress") text += "writeFields yes;\n";
    return text + "executeControl writeTime;\nwriteControl writeTime;\n";
}

// "name(a, b, key=value)" of an OpenFOAM.com #includeFunc: the name, the
// positional arguments and the named ones (stringOps::splitFunctionArgs:
// split at top-level commas, blanks trimmed).
bool splitFunctionCall(const std::string& call, std::string& name, std::vector<std::string>& positional,
                       std::vector<std::pair<std::string, std::string>>& named) {
    const auto trim = [](std::string s) {
        const auto b = s.find_first_not_of(" \t\n");
        if (b == std::string::npos) return std::string();
        const auto e = s.find_last_not_of(" \t\n");
        return s.substr(b, e - b + 1);
    };
    const auto open = call.find('(');
    name = trim(open == std::string::npos ? call : call.substr(0, open));
    if (open == std::string::npos) return true;
    const auto close = call.rfind(')');
    if (close == std::string::npos || close < open) return false;
    const std::string inner = call.substr(open + 1, close - open - 1);
    int depth = 0;
    std::string cur;
    const auto flush = [&] {
        const std::string a = trim(cur);
        cur.clear();
        if (a.empty()) return;
        const auto eq = a.find('=');
        if (eq == std::string::npos)
            positional.push_back(a);
        else
            named.emplace_back(trim(a.substr(0, eq)), trim(a.substr(eq + 1)));
    };
    for (char c : inner) {
        if (c == '(') ++depth;
        if (c == ')') --depth;
        if (c == ',' && depth == 0) {
            flush();
            continue;
        }
        cur += c;
    }
    flush();
    return true;
}

// OpenFOAM Foundation #includeFunc of any other configuration file
// (dictionaryIO.C readConfigFile): the file named by the call is found in
// the case's system directory, else anywhere under
// <etc>/caseDicts/functions. Its top-level entries are kept in order; the
// arguments then set "field" (one field argument), "fields" and "objects"
// (any), and the other named arguments their keyword (replaced in place, else
// appended); "name"/"funcName" names the entry, otherwise it is the call
// without blanks. Placeholders "<...>" left in "fields"/"objects" become empty
// lists; any other is an error, as in OpenFOAM. Returns "" when no file is
// found (or a scoped "a/b=" argument is given, which is not supported).
// The OpenFOAM 13 function configuration files that VelaCFD carries for
// runs without an OpenFOAM etc directory: the same entries and defaults,
// written out in full (no #includeEtc).
const char* builtinFoundationFunctionInline(const std::string& name) {
    if (name == "graphCutLayerAverage")
        return "type cutLayerAverage;\nlibs (\"libfieldFunctionObjects.so\");\nwriteControl writeTime;\n"
               "writeInterval 1;\nsetFormat raw;\ncellZone all;\ndirection <direction>;\nnPoints <nPoints>;\n"
               "interpolate no;\naxis default;\nfields (<fieldNames>);\n";
    if (name == "cutPlaneSurface")
        return "type surfaces;\nlibs (\"libsampling.so\");\nwriteControl writeTime;\nsurfaceFormat vtk;\n"
               "interpolationScheme cellPoint;\npoint <point>;\nnormal <normal>;\nfields (<fieldNames>);\n"
               "interpolate true;\nsurfaces\n{\n    cutPlane\n    {\n        type cutPlane;\n"
               "        interpolate $interpolate;\n        planeType pointAndNormal;\n        point $point;\n"
               "        normal $normal;\n    }\n}\n";
    if (name == "patchSurface")
        return "type surfaces;\nlibs (\"libsampling.so\");\nwriteControl writeTime;\nsurfaceFormat vtk;\n"
               "interpolationScheme cellPoint;\npatch <patchName>;\nfields (<fieldNames>);\n"
               "interpolate true;\nsurfaces\n{\n    patch\n    {\n        type patch;\n"
               "        interpolate $interpolate;\n        patches ($patch);\n    }\n}\n";
    if (name == "isoSurface")
        return "type surfaces;\nlibs (\"libsampling.so\");\nwriteControl writeTime;\nsurfaceFormat vtk;\n"
               "interpolationScheme cellPoint;\nisoField <isoFieldName>;\nisoValue <isoValue>;\n"
               "fields (<fieldNames>);\ninterpolate true;\nsurfaces\n{\n    isoSurface\n    {\n"
               "        type isoSurface;\n        interpolate $interpolate;\n        isoField $isoField;\n"
               "        isoValue $isoValue;\n    }\n}\n";
    if (name == "reconstruct")
        return "type reconstruct;\nlibs (\"libfieldFunctionObjects.so\");\nfield <fieldName>;\n"
               "executeControl writeTime;\nwriteControl writeTime;\n";
    static const std::string streamlines =
        "type streamlines;\nlibs (\"libfieldFunctionObjects.so\");\nexecuteControl writeTime;\n"
        "writeControl writeTime;\nsetFormat vtk;\nlifeTime 10000;\nnSubCycle 5;\ncloudName particleTracks;\n";
    static const std::string line =
        "start <point>;\nend <point>;\nnPoints <nPoints>;\nfields (<fieldNames>);\n"
        "direction both;\n" +
        streamlines +
        "seedSampleSet\n{\n    type lineUniform;\n    start $start;\n"
        "    end $end;\n    nPoints $nPoints;\n}\n";
    static const std::string patch = "patch <patch>;\nnPoints <nPoints>;\nfields (<fieldNames>);\ndirection both;\n" +
                                     streamlines +
                                     "seedSampleSet\n{\n    type boundaryRandom;\n    patches ($patch);\n"
                                     "    nPoints $nPoints;\n}\n";
    static const std::string surfaceValue =
        "type surfaceFieldValue;\nlibs (\"libfieldFunctionObjects.so\");\nwriteControl timeStep;\n"
        "writeInterval 1;\nwriteFields false;\n";
    static const std::string patchAverage =
        "patch <patchName>;\nfields (<fieldNames>);\noperation areaAverage;\n" + surfaceValue;
    static const std::string patchIntegrate =
        "patch <patchName>;\nfields (<fieldNames>);\noperation areaIntegrate;\n" + surfaceValue;
    static const std::string patchFlowRate = "patch <patchName>;\nfields (phi);\noperation sum;\n" + surfaceValue;
    // OpenFOAM 14's flux functions and their patch sums.
    static const std::string patchFlux = "patch <patchName>;\nfields (<fieldNames>);\noperation sum;\n" + surfaceValue;
    if (name == "heatFlux")
        return "type heatFlux;\nlibs (\"libfieldFunctionObjects.so\");\nexecuteControl writeTime;\n"
               "writeControl writeTime;\n";
    if (name == "specieFlux")
        return "type specieFlux;\nlibs (\"libfieldFunctionObjects.so\");\nfield <specieName>;\n"
               "executeControl writeTime;\nwriteControl writeTime;\n";
    if (name == "patchFlux") return patchFlux.c_str();
    if (name == "patchAverage") return patchAverage.c_str();
    if (name == "patchIntegrate") return patchIntegrate.c_str();
    if (name == "patchFlowRate") return patchFlowRate.c_str();
    if (name == "streamlinesLine") return line.c_str();
    if (name == "streamlinesPatch") return patch.c_str();
    return nullptr;
}
const char* builtinFoundationFunction(const std::string& name) {
    if (const char* c = foundationFunctionConfig(name)) return c;
    return builtinFoundationFunctionInline(name);
}

std::string expandConfigFile(const std::string& rest, const std::string& fileDir,
                             const std::vector<std::string>& etcDirs, bool& found, std::string& error,
                             const char* etcSub = "functions") {
    found = false;
    std::string call = rest;
    {
        const auto b = call.find_first_not_of(" \t\n");
        const auto e = call.find_last_not_of(" \t\n;");
        call = b == std::string::npos ? "" : call.substr(b, e - b + 1);
    }
    const auto trim = [](std::string v) {
        const auto b = v.find_first_not_of(" \t\n");
        const auto e = v.find_last_not_of(" \t\n");
        return b == std::string::npos ? std::string() : v.substr(b, e - b + 1);
    };
    const auto open = call.find('(');
    const std::string name = trim(open == std::string::npos ? call : call.substr(0, open));
    if (name.empty() || name.find('/') != std::string::npos) return "";
    std::vector<std::string> positional;
    std::vector<std::pair<std::string, std::string>> named;
    if (open != std::string::npos) {
        if (call.back() != ')') return "";
        const std::string inner = call.substr(open + 1, call.size() - open - 2);
        int depth = 0;
        std::string cur;
        const auto flush = [&] {
            const std::string a = trim(cur);
            cur.clear();
            if (a.empty()) return;
            int dd = 0;
            for (std::size_t i = 0; i < a.size(); ++i) {
                if (a[i] == '(' || a[i] == '{') ++dd;
                if (a[i] == ')' || a[i] == '}') --dd;
                if (a[i] == '=' && dd == 0) {
                    named.emplace_back(trim(a.substr(0, i)), trim(a.substr(i + 1)));
                    return;
                }
            }
            positional.push_back(a);
        };
        for (char c : inner) {
            if (c == '(' || c == '{') ++depth;
            if (c == ')' || c == '}') --depth;
            if (c == ',' && depth == 0) {
                flush();
                continue;
            }
            cur += c;
        }
        flush();
    }
    for (const auto& [k, v] : named)
        if (k.find('/') != std::string::npos) return "";

    namespace fs = std::filesystem;
    std::string path;
    if (name != "controlDict" && name != "functions" && name != "fvModels" && name != "fvConstraints" &&
        fileExists(fileDir + "/" + name))
        path = fileDir + "/" + name;
    for (std::size_t i = 0; path.empty() && i < etcDirs.size(); ++i) {
        const fs::path root = fs::path(etcDirs[i]) / "caseDicts" / etcSub;
        std::error_code ec;
        if (!fs::is_directory(root, ec)) continue;
        // OpenFOAM's search(): the directory itself first, then its
        // subdirectories in turn.
        std::vector<fs::path> queue{root};
        for (std::size_t q = 0; q < queue.size() && path.empty(); ++q) {
            if (fs::is_regular_file(queue[q] / name, ec)) {
                path = (queue[q] / name).string();
                break;
            }
            std::vector<fs::path> subs;
            for (const auto& de : fs::directory_iterator(queue[q], ec))
                if (de.is_directory(ec)) subs.push_back(de.path());
            std::sort(subs.begin(), subs.end());
            for (auto& sd : subs) queue.push_back(std::move(sd));
        }
    }
    const char* builtin = nullptr;
    if (path.empty()) {
        const std::string sub = etcSub;
        if (sub == "functions") {
            builtin = builtinFoundationFunction(name);
        } else if (sub == "fvModels") {
            builtin = foundationModelConfig(name);
        } else if (sub == "fvConstraints") {
            builtin = foundationConstraintConfig(name);
        }
    }
    if (path.empty() && !builtin) return "";
    found = true;
    const std::string directiveName = std::string(etcSub) == "fvModels"        ? "#includeModel "
                                      : std::string(etcSub) == "fvConstraints" ? "#includeConstraint "
                                                                               : "#includeFunc ";
    std::string raw;
    if (builtin) {
        raw = builtin;
    } else {
        std::ifstream in(path);
        std::stringstream ss;
        ss << in.rdbuf();
        raw = ss.str();
    }

    // Top-level statements: "key value;", "key { ... }" and "#directive ..."
    // lines, comments removed.
    struct Statement {
        std::string key, text;
    };
    std::vector<Statement> st;
    std::string cur;
    int depth = 0;
    bool inString = false;
    const auto finish = [&] {
        const std::string t = trim(cur);
        cur.clear();
        if (t.empty()) return;
        std::size_t k = 0;
        while (k < t.size() && !std::isspace(static_cast<unsigned char>(t[k])) && t[k] != '{' && t[k] != ';') ++k;
        st.push_back({t[0] == '#' ? std::string() : t.substr(0, k), t});
    };
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const char c = raw[i];
        if (!inString && c == '/' && i + 1 < raw.size() && raw[i + 1] == '/') {
            while (i < raw.size() && raw[i] != '\n') ++i;
            --i;
            continue;
        }
        if (!inString && c == '/' && i + 1 < raw.size() && raw[i + 1] == '*') {
            const auto e = raw.find("*/", i + 2);
            i = e == std::string::npos ? raw.size() : e + 1;
            cur += ' ';
            continue;
        }
        if (!inString && c == '#' && i + 1 < raw.size() && raw[i + 1] == '{') {
            // Verbatim code "#{ ... #}" is kept as it is.
            const auto e = raw.find("#}", i + 2);
            const std::size_t end = e == std::string::npos ? raw.size() : e + 2;
            cur += raw.substr(i, end - i);
            i = end - 1;
            continue;
        }
        if (c == '"') inString = !inString;
        cur += c;
        if (inString) continue;
        if (c == '{' || c == '(') ++depth;
        if (c == '}' || c == ')') {
            --depth;
            if (depth == 0 && c == '}') finish();
        }
        if (depth == 0 && c == ';') finish();
        if (depth == 0 && c == '\n' && trim(cur).rfind('#', 0) == 0) finish();
    }
    finish();
    // FoamFile header is not part of the function.
    st.erase(std::remove_if(st.begin(), st.end(), [](const Statement& x) { return x.key == "FoamFile"; }), st.end());

    const auto set = [&](const std::string& key, const std::string& value) {
        const std::string text = key + " " + value + ";";
        for (auto& x : st)
            if (x.key == key) {
                x.text = text;
                return;
            }
        st.push_back({key, text});
    };
    std::vector<std::string> fieldArgs = positional;
    for (const auto& [k, v] : named) {
        if (k == "field") fieldArgs.push_back(v);
        if (k == "fields" || k == "objects") {
            std::string inner = trim(v);
            if (!inner.empty() && inner.front() == '(' && inner.back() == ')')
                inner = trim(inner.substr(1, inner.size() - 2));
            // List<wordAndDictionary>: words, each optionally followed by
            // a dictionary; parentheses keep "mag(U)" one word.
            std::string item;
            int dd = 0;
            for (char c : inner) {
                if (c == '(' || c == '{') ++dd;
                if (c == ')' || c == '}') --dd;
                if (dd == 0 && std::isspace(static_cast<unsigned char>(c))) {
                    if (!item.empty()) fieldArgs.push_back(item);
                    item.clear();
                    continue;
                }
                if (c == '{' && dd == 1 && item.empty() && !fieldArgs.empty()) {
                    item = fieldArgs.back();
                    fieldArgs.pop_back();
                }
                item += c;
            }
            if (!item.empty()) fieldArgs.push_back(item);
        }
    }
    const auto has = [&](const std::string& key) {
        return std::any_of(st.begin(), st.end(), [&](const Statement& x) { return x.key == key; }) ||
               raw.find("$" + key) != std::string::npos;
    };
    if (fieldArgs.size() == 1) set("field", fieldArgs[0]);
    if (!fieldArgs.empty()) {
        std::string list = "(";
        for (const auto& f : fieldArgs) list += " " + f;
        // OpenFOAM sets all three and each function reads the one it needs; where the function's
        // text names some of them, only those are set (Vela reports the others as unread).
        const bool named = has("field") || has("fields") || has("objects");
        if (!named || has("fields")) set("fields", list + " )");
        if (!named || has("objects")) set("objects", list + " )");
    }
    std::string entryName;
    for (const auto& [k, v] : named) {
        if (k == "name" || k == "funcName") {
            entryName = v;
            continue;
        }
        if (k == "field" || k == "fields" || k == "objects") continue;
        set(k, v);
    }
    if (entryName.empty()) {
        entryName = name;
        if (!positional.empty() || !named.empty()) {
            std::string a;
            for (const auto& p : positional) a += (a.empty() ? "" : ",") + p;
            for (const auto& [k, v] : named) a += std::string(a.empty() ? "" : ",") + k + "=" + v;
            entryName += "(" + a + ")";
        }
    }
    // string::stripInvalid<word>
    std::string word;
    for (char c : entryName)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' &&
            c != '}')
            word += c;

    static const std::regex placeholder("<[A-Za-z][A-Za-z0-9_]*>");
    std::vector<std::string> unset;
    for (const auto& x : st)
        if (!x.key.empty() && std::regex_search(x.text.substr(0, x.text.find("#{")), placeholder))
            unset.push_back(x.key);
    for (const auto& k : unset)
        if (k != "fields" && k != "objects") {
            error = directiveName + call + ": " + (path.empty() ? "built-in " + name : path) + " needs " + k +
                    " (not set by the arguments)";
            return "";
        }
    // Unset "fields"/"objects" become empty lists.
    for (auto& x : st)
        if ((x.key == "fields" || x.key == "objects") && std::regex_search(x.text, placeholder))
            x.text = x.key + " ();";
    std::string text = word + "\n{\n";
    for (const auto& x : st) text += x.text + "\n";
    return text + "}\n";
}

// OpenFOAM Foundation unit conversions: "value [unit]" scales the value to
// SI ("1 [mm]" is 0.001, "1500 [rpm]" is 157.08 rad/s). Returns false when
// the text is not a unit expression (a dimension set "[0 2 -1 0 0]" is
// accepted with factor 1, as it only states the dimensions).
// The user-time unit (setUserTimeUnit): name and seconds.
CaseLocal<std::pair<std::string, double>> userTimeUnitValue;  // per case (vela ensemble)
std::pair<std::string, double>& userTimeUnit() { return userTimeUnitValue.get(); }

class UnitParser {
public:
    explicit UnitParser(std::string s) : s_(std::move(s)) {}
    bool parse(double& f) {
        try {
            skip();
            if (pos_ < s_.size() && (std::isdigit(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '-')) {
                // a dimension set: numbers only. OpenFOAM 13 writes a unit
                // conversion as [dimensions : dimensionless exponents :
                // multiplier] (the middle part empty when they are 0).
                const std::size_t c1 = s_.find(':');
                const std::size_t c2 = c1 == std::string::npos ? c1 : s_.find(':', c1 + 1);
                if (c1 != std::string::npos && c2 == std::string::npos) return false;
                const auto count = [](const std::string& t, double* last) {
                    std::istringstream is(t);
                    double x;
                    int n = 0;
                    while (is >> x) {
                        ++n;
                        if (last) *last = x;
                    }
                    return is.eof() ? n : -1;
                };
                const int n = count(s_.substr(0, c1), nullptr);
                if (n != 5 && n != 7) return false;
                f = 1;
                if (c1 == std::string::npos) return true;
                const int m = count(s_.substr(c1 + 1, c2 - c1 - 1), nullptr);
                return (m == 0 || m == 2) && count(s_.substr(c2 + 1), &f) == 1;
            }
            f = product();
            skip();
            return pos_ == s_.size();
        } catch (const std::exception&) {
            return false;
        }
    }

private:
    void skip() {
        while (pos_ < s_.size() && s_[pos_] == ' ') ++pos_;
    }
    double product() {
        double v = power();
        for (;;) {
            skip();
            if (pos_ >= s_.size()) return v;
            const char c = s_[pos_];
            if (c == '*' || c == '/') {
                ++pos_;
                const double r = power();
                v = c == '*' ? v * r : v / r;
            } else if (std::isalpha(static_cast<unsigned char>(c)) || c == '(' || c == '%') {
                v *= power();  // juxtaposition
            } else {
                return v;
            }
        }
    }
    double power() {
        double b = atom();
        skip();
        if (pos_ < s_.size() && s_[pos_] == '^') {
            ++pos_;
            skip();
            std::size_t used = 0;
            const double e = std::stod(s_.substr(pos_), &used);
            pos_ += used;
            b = std::pow(b, e);
        }
        return b;
    }
    double atom() {
        skip();
        if (pos_ < s_.size() && s_[pos_] == '(') {
            ++pos_;
            const double v = product();
            skip();
            if (pos_ >= s_.size() || s_[pos_] != ')') throw std::runtime_error("unit");
            ++pos_;
            return v;
        }
        std::size_t b = pos_;
        while (pos_ < s_.size() && (std::isalpha(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '%')) ++pos_;
        if (b == pos_) throw std::runtime_error("unit");
        return unit(s_.substr(b, pos_ - b));
    }
    // OpenFOAM's (Foundation) etc/controlDict UnitConversions, SI: the mole
    // dimension is in kmol, so mol is 1e-3.
    static double unit(const std::string& u) {
        static const double pi = 3.14159265358979323846;
        static const std::pair<const char*, double> named[] = {
            {"m", 1},          {"s", 1},          {"kg", 1},
            {"K", 1},          {"mol", 1e-3},     {"A", 1},
            {"cd", 1},         {"rad", 1},        {"sr", 1},
            {"dimless", 1},    {"N", 1},          {"Pa", 1},
            {"J", 1},          {"W", 1},          {"Hz", 1},
            {"C", 1},          {"V", 1},          {"g", 1e-3},
            {"l", 1e-3},       {"L", 1e-3},       {"bar", 1e5},
            {"atm", 101325.0}, {"min", 60},       {"h", 3600},
            {"day", 86400},    {"cal", 4.184},    {"rpm", 2 * pi / 60},
            {"rps", 2 * pi},   {"deg", pi / 180}, {"%", 0.01},
            {"hr", 3600},      {"cSt", 1e-6},     {"cP", 1e-3}};
        for (const auto& [n, f] : named)
            if (u == n) return f;
        if (!userTimeUnit().first.empty() && u == userTimeUnit().first) return userTimeUnit().second;
        static const std::pair<const char*, double> prefixes[] = {{"k", 1e3},  {"M", 1e6},  {"G", 1e9}, {"c", 1e-2},
                                                                  {"m", 1e-3}, {"u", 1e-6}, {"n", 1e-9}};
        for (const auto& [p, f] : prefixes)
            if (u.size() > 1 && u[0] == p[0])
                for (const auto& [n, g] : named)
                    if (u.substr(1) == n && std::string(n) != "kg" && std::string(n) != "%") return f * g;
        throw std::runtime_error("unit");
    }
    std::string s_;
    std::size_t pos_ = 0;
};

// Folds "number [unit]" and "( numbers ) [unit]" at the end of `out` (the
// ']' just appended): the numbers are scaled and the bracket removed.
void foldUnits(TokenList& out) {
    if (out.empty() || !out.back().isPunct(']')) return;
    std::size_t open = out.size() - 1;
    while (open > 0 && !out[open - 1].isPunct('[')) --open;
    if (open == 0) return;
    const std::size_t lb = open - 1;  // index of '['
    if (lb == 0) return;
    std::string text;
    bool word = false;
    for (std::size_t i = lb + 1; i + 1 < out.size(); ++i) {
        const Token& t = out[i];
        if (t.isWord()) {
            text += t.text;
            word = true;
        } else if (t.isLabel()) {
            text += std::to_string(t.labelValue);
        } else if (t.isScalar()) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.17g", t.scalarValue);
            text += buf;
        } else if (t.isPunct('(') || t.isPunct(')') || t.isPunct('/')) {
            // '/' on its own is punctuation: "[ m / s]", as foamDictionary
            // writes "[m/s]", is the same unit.
            text += t.punct;
        } else {
            return;
        }
        text += ' ';
    }
    if (!word) return;  // a dimension set after a value is left as written
    double f = 1;
    if (!UnitParser(text).parse(f)) return;
    std::vector<std::size_t> nums;
    const Token& prev = out[lb - 1];
    if (prev.isScalar() || prev.isLabel()) {
        nums.push_back(lb - 1);
    } else if (prev.isPunct(')')) {
        std::size_t i = lb - 1;
        while (i > 0 && !out[i - 1].isPunct('(')) {
            if (!(out[i - 1].isScalar() || out[i - 1].isLabel())) return;
            nums.push_back(--i);
        }
        if (i == 0 || nums.empty()) return;
    } else {
        return;
    }
    for (std::size_t i : nums) {
        Token& t = out[i];
        const double v = t.isScalar() ? t.scalarValue : static_cast<double>(t.labelValue);
        if (f != 1 || t.isScalar()) t = Token::makeScalar(v * f, t.line);
    }
    out.erase(out.begin() + static_cast<std::ptrdiff_t>(lb), out.end());
}

}  // namespace

void Parser::readPrimitive(Lexer& lx, const Dictionary& ctx, TokenList& out) {
    std::string open;  // the open brackets, innermost last
    Token t;
    for (;;) {
        if (!lx.next(t)) lx.error("unexpected end of input, missing ';'");
        if (t.isPunct()) {
            const char c = t.punct;
            if (c == ';' && open.empty()) return;
            if (c == '(' || c == '[' || c == '{')
                open.push_back(c);
            else if (c == ')' || c == ']' || c == '}') {
                if (open.empty()) lx.error(std::string("unbalanced '") + c + "' (missing ';'?)");
                open.pop_back();
            }
            out.push_back(std::move(t));
            if (c == ']' && foundationDialect() && !opts_.keepUnits) foldUnits(out);
            continue;
        }
        if (t.isVariable()) {
            if (opts_.keepVariables) {
                out.push_back(std::move(t));
                continue;
            }
            // "${{ <expression> }}" (OpenFOAM v2412): the expression's value,
            // as #eval gives it.
            if (isExpressionVariable(t.text)) {
                for (Token& v : evalText(lx, t.text.substr(1, t.text.size() - 2), t, ctx)) out.push_back(std::move(v));
                continue;
            }
            // A dictionary inside a value's braces (a list of dictionaries,
            // "( { a 1; $defaults; } )"): its entries are merged there, as
            // OpenFOAM does when that dictionary is read.
            t.text = resolveName(lx, t.text, ctx);
            const Entry* e = ctx.findScoped(t.text, false);
            if (e && e->isDict() && !open.empty() && open.back() == '{') {
                e->markUsed();
                appendDictTokens(e->dict(), t.line, out);
                continue;
            }
            const std::size_t at = out.size();
            expandVariable(lx, t, ctx, out);
            // "-$var": OpenFOAM v2412 reads a separate '-' before a number
            // as its sign.
            if (at > 0 && at < out.size() && (out[at - 1].isPunct('-') || out[at - 1].isWord("-")) &&
                out[at].isNumber()) {
                Token n = out[at].type == Token::Type::Label ? Token::makeLabel(-out[at].labelValue, t.line)
                                                             : Token::makeScalar(-out[at].scalarValue, t.line);
                out.erase(out.begin() + static_cast<std::ptrdiff_t>(at) - 1,
                          out.begin() + static_cast<std::ptrdiff_t>(at) + 1);
                out.insert(out.begin() + static_cast<std::ptrdiff_t>(at) - 1, std::move(n));
            }
            continue;
        }
        if (t.isDirective() && t.text == "eval") {
            for (Token& v : evalDirective(lx, t, ctx)) out.push_back(std::move(v));
            continue;
        }
        if (t.isDirective() && t.text.rfind(kInlineEvalPrefix, 0) == 0) {
            for (Token& v : evalText(lx, t.text.substr(std::char_traits<char>::length(kInlineEvalPrefix)), t, ctx))
                out.push_back(std::move(v));
            continue;
        }
        if (t.isDirective() && t.text == "codeStream") {
            // The output replaces the directive, read up to its first ';'
            // (OpenFOAM reads the entry from the code's stream).
            const std::string text = codeStream(lx, const_cast<Dictionary&>(ctx), t, "");
            Lexer olx(text, lx.sourceName() + " (#codeStream output)");
            int depth = 0;
            for (Token o; olx.next(o);) {
                if (o.isPunct(';') && depth == 0) break;
                if (o.isPunct('(') || o.isPunct('[') || o.isPunct('{')) ++depth;
                if (o.isPunct(')') || o.isPunct(']') || o.isPunct('}')) --depth;
                o.line = t.line;
                out.push_back(std::move(o));
            }
            continue;
        }
        if (t.isDirective() && opts_.keepFunctionEntries && (t.text == "calc" || t.text == "neg")) {
            Token n;
            if (!lx.next(n)) lx.error("#" + t.text + ": a value expected");
            out.push_back(std::move(t));
            out.push_back(std::move(n));
            continue;
        }
        if (t.isDirective() && t.text == "neg") {
            // OpenFOAM Foundation: "#neg $var" / "#neg 1.5" is minus that
            // number.
            Token n;
            if (!lx.next(n)) lx.error("#neg: a value expected");
            TokenList v;
            if (n.isVariable())
                expandVariable(lx, n, ctx, v);
            else
                v.push_back(n);
            if (v.size() != 1 || !v[0].isNumber()) lx.error("#neg: a number expected");
            if (v[0].type == Token::Type::Label)
                out.push_back(Token::makeLabel(-v[0].labelValue, t.line));
            else {
                // (OpenFOAM writes the value as text at the stream precision
                // and negates the text.)
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.*g", opts_.evalPrecision, v[0].scalarValue);
                out.push_back(Token::makeScalar(-std::strtod(buf, nullptr), t.line));
            }
            continue;
        }
        if (t.isDirective() && t.text == "calc") {
            for (Token& o : calcDirective(lx, t, ctx)) out.push_back(std::move(o));
            continue;
        }
        if (t.isDirective() && (t.text == "include" || t.text == "includeIfPresent" || t.text == "sinclude")) {
            // Inside a value (a list read from a file, "times ( #include
            // "$FOAM_CASE/constant/meshTimes" );"): OpenFOAM inserts the
            // file's tokens there.
            Token n;
            if (!lx.next(n) || !(n.isStringOrWord() || n.isVariable())) lx.error("#" + t.text + " expects a file name");
            const std::string raw = n.isVariable() ? "$" + n.text : n.text;
            const std::string path = expandPath(lx, raw, fs::path(lx.sourceName()).parent_path().string());
            if (!fileExists(path)) {
                if (opts_.keepFunctionEntries) {
                    out.push_back(t);
                    out.push_back(n);
                    continue;
                }
                if (t.text != "include") continue;
                lx.error("cannot find included file " + path);
            }
            std::string resolved;
            Lexer sub(readFileContents(path, &resolved), resolved);
            FileHeader h;
            readHeader(sub, h);
            for (Token o; sub.next(o);) {
                if (o.isDirective())
                    sub.error("unexpected directive #" + o.text + " in a file included inside an entry");
                if (o.isVariable()) {
                    if (opts_.keepVariables) {
                        out.push_back(std::move(o));
                        continue;
                    }
                    o.text = resolveName(sub, o.text, ctx);
                    expandVariable(sub, o, ctx, out);
                    continue;
                }
                out.push_back(std::move(o));
            }
            continue;
        }
        if (t.isDirective()) {
            lx.error("unexpected directive #" + t.text + " inside an entry");
        }
        out.push_back(std::move(t));
    }
}

void Parser::appendDictTokens(const Dictionary& d, int line, TokenList& out) {
    for (const Entry* e : d.entries()) {
        e->markUsed();
        out.push_back(e->isPattern() ? Token::makeString(e->keyword(), line) : Token::makeWord(e->keyword(), line));
        if (e->isDict()) {
            out.push_back(Token::makePunct('{', line));
            appendDictTokens(e->dict(), line, out);
            out.push_back(Token::makePunct('}', line));
        } else {
            for (Token t : e->stream()) {
                t.line = line;
                out.push_back(std::move(t));
            }
            out.push_back(Token::makePunct(';', line));
        }
    }
}

TokenList Parser::calcDirective(Lexer& lx, const Token& at, const Dictionary& ctx) {
    Token t;
    if (!lx.next(t) || !(t.isString() || t.type == Token::Type::Verbatim))
        lx.error("#calc: expected a quoted expression");
    // $name, ${name}, $<type>name and $<type>{name} become the entry's value
    // as text (scalars at the stream precision), as OpenFOAM substitutes
    // them into the code it compiles.
    const std::string& raw = t.text;
    // OpenFOAM 13 logs each expansion, and substitutes the variables twice
    // (a $<file>!<keyword> reads, and logs, that file each time).
    const bool foundation = foundationDialect();
    if (foundation)
        std::cout << "Expanding #calc at line " << at.line << " in file \""
                  << (lx.sourceName().empty() ? std::string()
                                              : std::filesystem::absolute(lx.sourceName()).lexically_normal().string())
                  << "\"\n";
    std::string expr;
    const int passes = foundation && raw.find('!') != std::string::npos ? 2 : 1;
    for (int pass = 0; pass < passes; ++pass) {
        expr.clear();
        for (std::size_t i = 0; i < raw.size();) {
            if (raw[i] != '$') {
                expr += raw[i++];
                continue;
            }
            ++i;
            std::string type;  // $<scalar>h is the value converted to that type
            if (i < raw.size() && raw[i] == '<') {
                const std::size_t e = raw.find('>', i);
                if (e == std::string::npos) lx.error("#calc: unterminated $<type>");
                type = raw.substr(i + 1, e - i - 1);
                i = e + 1;
            }
            std::string name;
            const bool braced = i < raw.size() && raw[i] == '{';
            if (braced) {
                const std::size_t e = raw.find('}', i);
                if (e == std::string::npos) lx.error("#calc: unterminated ${");
                name = raw.substr(i + 1, e - i - 1);
                i = e + 1;
            } else {
                while (i < raw.size() && (std::isalnum(static_cast<unsigned char>(raw[i])) || raw[i] == '_' ||
                                          raw[i] == '.' || raw[i] == ':' || raw[i] == '/' || raw[i] == '!'))
                    name += raw[i++];
            }
            const Entry* e = nullptr;
            // $<file>!<keyword>: an entry of another dictionary file (OpenFOAM
            // 13), relative to the directory of the dictionary being read.
            std::optional<Dictionary> other;
            if (const std::size_t mark = name.find('!'); mark != std::string::npos && mark > 0 && !braced) {
                if (depth_ != 0 && topDir_.empty())
                    lx.error("#calc: $" + name + ": a file-scoped variable inside an included file");
                std::filesystem::path file(name.substr(0, mark));
                if (file.is_relative()) file = std::filesystem::path(topDirFor(lx)) / file;
                if (std::filesystem::path(lx.sourceName()).lexically_normal() == file.lexically_normal())
                    lx.error("Attempt to re-read current dictionary " + file.string() + " for keyword " + name);
                ParseOptions sub = opts_;
                other = readDictionary(file.string(), sub);
                // (the whole name after '!' is the keyword: "$f!x/2" looks up "x/2")
                const std::string local = name.substr(mark + 1);
                e = other->findScoped(local, false);
                if (!e) lx.error("keyword " + local + " is undefined in dictionary " + file.string());
            } else {
                e = name.empty() ? nullptr : ctx.findScoped(name, false);
            }
            // "$h/2": the longest name that is an entry (scope separators may be
            // operators of the expression).
            while (!e && !braced && !other) {
                const std::size_t cut = name.find_last_of("./:!");
                if (cut == std::string::npos || cut == 0) break;
                i -= name.size() - cut;
                name.resize(cut);
                e = ctx.findScoped(name, false);
            }
            if (!e || e->isDict()) lx.error("#calc: $" + name + " is not a value entry");
            e->markUsed();
            // A component of a vector, "$<vector>{c}.x()" (OpenFOAM 14): that
            // number alone.
            {
                const TokenList& vs = e->stream();
                const bool vec = vs.size() == 5 && vs.front().isPunct('(') && vs.back().isPunct(')');
                if (vec && i + 4 <= raw.size() && raw[i] == '.' && raw.compare(i + 2, 2, "()") == 0 &&
                    (raw[i + 1] == 'x' || raw[i + 1] == 'y' || raw[i + 1] == 'z')) {
                    const Token& v = vs[static_cast<std::size_t>(1 + raw[i + 1] - 'x')];
                    if (v.isScalar() || v.isLabel()) {
                        char buf[64];
                        std::snprintf(buf, sizeof(buf), "%.17g",
                                      v.isScalar() ? v.scalarValue : static_cast<double>(v.labelValue));
                        expr += std::string(" (") + buf + ")";
                        i += 4;
                        continue;
                    }
                }
            }
            expr += (type == "scalar" || type == "label") ? " " + type + "(" : " (";
            for (const Token& v : e->stream()) {
                if (v.isScalar()) {
                    // (OpenFOAM 13 and 14 hand the variable's value to the
                    // code with all of its digits.)
                    char buf[64];
                    std::snprintf(buf, sizeof(buf), "%.*g",
                                  foundationDialect() ? 17 : expansionPrecision(opts_.evalPrecision), v.scalarValue);
                    expr += buf;
                } else if (v.isLabel()) {
                    expr += std::to_string(v.labelValue);
                } else if (v.isPunct()) {
                    expr += v.punct;
                } else {
                    expr += v.text;
                }
                expr += ' ';
            }
            expr += ") ";
        }
    }
    std::string value;
    try {
        // OpenFOAM 14 hands the value on as a token, not as text: all digits.
        value = evaluateCalc(expr, foundationDialect() && foundationVersion() >= 14 ? 17 : opts_.evalPrecision);
    } catch (const std::exception& ex) {
        lx.error(ex.what());
    }
    TokenList out;
    Lexer vl(value, lx.sourceName() + " (#calc)");
    for (Token o; vl.next(o);) {
        o.line = at.line;
        out.push_back(std::move(o));
    }
    return out;
}

std::vector<Token> Parser::evalDirective(Lexer& lx, const Token& at, const Dictionary& ctx) {
    if (lx.peekChar() == '{') return evalText(lx, lx.readRawBraced(), at, ctx);
    Token t;
    if (!lx.next(t) || !(t.isString() || t.type == Token::Type::Verbatim))
        lx.error("#eval: expected '{', #{ or a quoted expression");
    return evalText(lx, t.text, at, ctx);
}

std::vector<Token> Parser::evalText(Lexer& lx, const std::string& raw, const Token& at, const Dictionary& ctx) {
    // Substitute $name / ${name} with the entry's tokens, as text.
    std::string expr;
    for (std::size_t i = 0; i < raw.size();) {
        if (raw[i] != '$') {
            expr += raw[i++];
            continue;
        }
        ++i;
        std::string name, cast;
        if (i < raw.size() && raw[i] == '{') {
            const std::size_t e = raw.find('}', i);
            if (e == std::string::npos) lx.error("#eval: unterminated ${");
            name = raw.substr(i + 1, e - i - 1);
            i = e + 1;
        } else if (i < raw.size() && raw[i] == '[') {
            // $[(type) scoped/name]: the entry's value (the cast only names
            // its type).
            const std::size_t e = raw.find(']', i);
            if (e == std::string::npos) lx.error("#eval: unterminated $[");
            std::string in = raw.substr(i + 1, e - i - 1);
            i = e + 1;
            std::size_t b = in.find_first_not_of(" \t");
            if (b != std::string::npos && in[b] == '(') {
                const std::size_t c = in.find(')', b);
                if (c == std::string::npos) lx.error("#eval: unterminated cast in $[");
                cast = in.substr(b + 1, c - b - 1);
                cast.erase(0, cast.find_first_not_of(" \t"));
                cast.erase(cast.find_last_not_of(" \t") + 1);
                b = c + 1;
            }
            in = b == std::string::npos ? std::string() : in.substr(b);
            const std::size_t f = in.find_first_not_of(" \t"), l = in.find_last_not_of(" \t");
            name = f == std::string::npos ? std::string() : in.substr(f, l - f + 1);
        } else {
            // (stringOps validVariableChar: alphanumerics, '.', ':', '_';
            // "$r/sqrt(3)" is $r divided.)
            while (i < raw.size() && (std::isalnum(static_cast<unsigned char>(raw[i])) || raw[i] == '_' ||
                                      raw[i] == '.' || raw[i] == ':'))
                ++i, name += raw[i - 1];
        }
        const Entry* e = ctx.findScoped(name, false);
        if (!e || e->isDict()) lx.error("#eval: $" + name + " is not a value entry");
        e->markUsed();
        if (cast == "vector") {
            // (vector) cast of a "(x y z)" value: the expression's vector(x,y,z).
            std::vector<std::string> nums;
            for (const Token& v : e->stream()) {
                if (v.isPunct('(') || v.isPunct(')')) continue;
                if (!v.isNumber()) lx.error("#eval: $[(vector) " + name + "] is not a vector");
                if (v.isScalar()) {
                    nums.push_back(evalExpandedScalar(v.scalarValue, opts_.evalPrecision));
                } else {
                    char buf[64];
                    std::snprintf(buf, sizeof(buf), "%lld", static_cast<long long>(v.labelValue));
                    nums.push_back(buf);
                }
            }
            if (nums.size() != 3) lx.error("#eval: $[(vector) " + name + "] is not a vector");
            expr += " vector(" + nums[0] + "," + nums[1] + "," + nums[2] + ") ";
            continue;
        }
        if (!cast.empty() && cast != "scalar" && cast != "label")
            lx.error("#eval: $[(" + cast + ") ...] casts are not supported yet");
        expr += " (";
        for (const Token& v : e->stream()) {
            if (v.isScalar()) {
                expr += evalExpandedScalar(v.scalarValue, opts_.evalPrecision);
            } else if (v.isLabel())
                expr += std::to_string(v.labelValue);
            else if (v.isPunct())
                expr += v.punct;
            else
                expr += v.text;
            expr += ' ';
        }
        expr += ") ";
    }
    std::vector<double> v;
    try {
        v = evaluateExpressionValue(expr);
    } catch (const std::exception& ex) {
        lx.error(ex.what());
    }
    if (v.size() == 1) return {Token::makeScalar(v[0], at.line)};
    std::vector<Token> r{Token::makePunct('(', at.line)};
    for (double x : v) r.push_back(Token::makeScalar(x, at.line));
    r.push_back(Token::makePunct(')', at.line));
    return r;
}

std::string Parser::expandCodeVariables(Lexer& lx, const std::string& raw, const Dictionary& ctx,
                                        const std::string& fileDir) {
    // $name / ${name} become the entry's tokens as text (scalars at the
    // stream precision), as OpenFOAM's dynamicCodeContext expands them.
    // OpenFOAM 13's typed form $<type>name reads the value when the code
    // runs: it is written here at full precision. A name with '!' is an
    // entry of another file (file!keyword, the file relative to this one's
    // directory).
    std::string out;
    for (std::size_t i = 0; i < raw.size();) {
        if (raw[i] != '$') {
            out += raw[i++];
            continue;
        }
        std::size_t j = i + 1;
        std::string name;
        bool typed = false;
        std::string typeName;
        if (j < raw.size() && raw[j] == '<') {
            const std::size_t e = raw.find('>', j);
            if (e != std::string::npos && e - j < 64) {
                typed = true;
                typeName = raw.substr(j + 1, e - j - 1);
                j = e + 1;
            }
        }
        if (j < raw.size() && raw[j] == '{') {
            const std::size_t e = raw.find('}', j);
            if (e == std::string::npos) lx.error("#codeStream: unterminated ${");
            name = raw.substr(j + 1, e - j - 1);
            j = e + 1;
        } else {
            while (j < raw.size() && (std::isalnum(static_cast<unsigned char>(raw[j])) || raw[j] == '_' ||
                                      raw[j] == '.' || raw[j] == ':' || raw[j] == '/' || (typed && raw[j] == '!')))
                name += raw[j++];
        }
        const Entry* e = name.empty()                          ? nullptr
                         : name.find('!') != std::string::npos ? findInFile(lx, name, fileDir)
                                                               : ctx.findScoped(name, false);
        if (!e) {
            out += raw[i++];  // not a known variable: kept as written
            continue;
        }
        if (e->isDict()) lx.error("#codeStream: $" + name + " is a dictionary");
        e->markUsed();
        // A typed list of numbers, $<vector>c = ( 5 2 0 ), is a value of
        // that type in the code: vector(5, 2, 0).
        const TokenList& vs = e->stream();
        const bool numberList =
            typed && vs.size() >= 3 && vs.front().isPunct('(') && vs.back().isPunct(')') &&
            std::all_of(vs.begin() + 1, vs.end() - 1, [](const Token& t) { return t.isScalar() || t.isLabel(); });
        if (numberList) {
            out += typeName + "(";
            for (std::size_t k = 1; k + 1 < vs.size(); ++k) {
                if (k > 1) out += ", ";
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.17g",
                              vs[k].isScalar() ? vs[k].scalarValue : static_cast<double>(vs[k].labelValue));
                out += buf;
            }
            out += ")";
            i = j;
            continue;
        }
        bool first = true;
        for (const Token& v : e->stream()) {
            if (!first) out += ' ';
            first = false;
            if (v.isScalar()) {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.*g", typed ? 17 : opts_.evalPrecision, v.scalarValue);
                out += buf;
            } else if (v.isLabel()) {
                out += std::to_string(v.labelValue);
            } else if (v.isPunct()) {
                out += v.punct;
            } else {
                out += v.text;
            }
        }
        i = j;
    }
    return out;
}

std::string Parser::codeStream(Lexer& lx, Dictionary& parent, const Token& at, const std::string& fileDir,
                               bool dictOutput) {
    Token open;
    if (!lx.next(open) || !open.isPunct('{')) lx.error("#codeStream: expected '{'");
    Dictionary& sub = parent.set("\x01codeStream", Dictionary()).dict();
    sub.setName("#codeStream");
    std::string text;
    try {
        parseEntries(lx, sub, fileDir, '}');
        auto code = [&](const char* key) {
            const Entry* e = sub.findEntry(key);
            if (!e) return std::string();
            e->markUsed();
            if (e->isDict()) lx.error(std::string("#codeStream: ") + key + " must be code, not a dictionary");
            std::string t;
            for (const Token& v : e->stream()) {
                if (!t.empty()) t += ' ';
                t += (v.type == Token::Type::Verbatim || v.type == Token::Type::String) ? v.text : v.toString();
            }
            return expandCodeVariables(lx, t, sub, fileDir);
        };
        CodeStreamRequest r;
        r.code = code("code");
        r.codeInclude = code("codeInclude");
        r.localCode = code("localCode");
        for (const char* k : {"codeOptions", "codeLibs"})
            if (const Entry* e = sub.findEntry(k)) e->markUsed();
        if (r.code.empty()) lx.error("#codeStream: no code entry");
        std::string src = lx.sourceName();
        // The case of a file under <case>/system or <case>/constant, else
        // the case being read.
        std::string caseDir;
        {
            for (const char* sub : {"/system/", "/constant/"}) {
                const std::size_t k = src.rfind(sub);
                if (k != std::string::npos) {
                    caseDir = src.substr(0, k);
                    break;
                }
                if (src.rfind(sub + 1, 0) == 0) caseDir = ".";
            }
            if (caseDir.empty()) caseDir = opts_.caseDir;
        }
        if (!caseDir.empty()) {
            const std::string pre = caseDir + "/";
            if (src.rfind(pre, 0) == 0) src.erase(0, pre.size());
            if (src.rfind("./", 0) == 0) src.erase(0, 2);
        }
        r.where = src + ":" + std::to_string(at.line);
        r.caseDir = caseDir.empty() ? std::string(".") : caseDir;
        r.precision = opts_.evalPrecision;
        r.dictOutput = dictOutput;
        text = runCodeStream(r);
    } catch (const ParseError&) {
        parent.remove("\x01codeStream");
        throw;
    } catch (const std::exception& ex) {
        parent.remove("\x01codeStream");
        lx.error(ex.what());
    }
    parent.remove("\x01codeStream");
    return text;
}

std::string Parser::resolveName(Lexer& lx, const std::string& name, const Dictionary& ctx) {
    if (name.find('$') == std::string::npos) return name;
    std::string out;
    for (std::size_t i = 0; i < name.size();) {
        if (name[i] != '$') {
            out += name[i++];
            continue;
        }
        std::string var;
        if (i + 1 < name.size() && name[i + 1] == '{') {
            std::size_t close = i + 2;
            for (int depth = 1; close < name.size(); ++close) {
                if (name[close] == '{') ++depth;
                if (name[close] == '}' && --depth == 0) break;
            }
            if (close >= name.size()) lx.error("unterminated ${...} in $" + name);
            var = resolveName(lx, name.substr(i + 2, close - i - 2), ctx);
            i = close + 1;
        } else {
            std::size_t j = i + 1;
            while (j < name.size() && (std::isalnum(static_cast<unsigned char>(name[j])) || name[j] == '_' ||
                                       name[j] == '.' || name[j] == ':'))
                ++j;
            var = name.substr(i + 1, j - i - 1);
            i = j;
        }
        std::string value;
        if (const Entry* e = ctx.findScoped(var, false); e && !e->isDict()) {
            e->markUsed();
            for (const Token& t : e->stream()) value += (value.empty() ? "" : " ") + t.toString();
        } else if (var == "FOAM_CASE" && !opts_.caseDir.empty()) {
            value = opts_.caseDir;
        } else if (const char* env = std::getenv(var.c_str())) {
            value = env;
        }
        if (value.empty()) lx.error("undefined variable $" + var + " in $" + name);
        out += value;
    }
    return out;
}

void Parser::expandVariable(Lexer& lx, const Token& var, const Dictionary& ctx, TokenList& out) {
    // "${name:-default}" / "${name:+alternative}" (OpenFOAM v2412): the
    // default when name is undefined or empty, the alternative when it is
    // set; name looked up as an entry, then in the environment.
    if (const std::size_t alt = var.text.find(':'); alt != std::string::npos && alt > 0 && alt + 1 < var.text.size() &&
                                                    (var.text[alt + 1] == '-' || var.text[alt + 1] == '+')) {
        const std::string key = var.text.substr(0, alt), text = var.text.substr(alt + 2);
        TokenList value;
        if (const Entry* e = ctx.findScoped(key, false); e && !e->isDict()) {
            e->markUsed();
            value = e->stream();
        } else if (const char* env = std::getenv(key.c_str()); env && *env) {
            value.push_back(Token::makeWord(env, var.line));
        }
        const bool set = !value.empty();
        if (var.text[alt + 1] == '-' ? set : !set) {
            for (Token t : value) {
                t.line = var.line;
                out.push_back(std::move(t));
            }
            return;
        }
        Lexer sub(text, lx.sourceName());
        for (Token t; sub.next(t);) {
            t.line = var.line;
            if (t.isVariable())
                expandVariable(lx, t, ctx, out);
            else
                out.push_back(std::move(t));
        }
        return;
    }
    const std::string& name = var.text;
    // OpenFOAM 13: "$<file>!<keyword>" (e.g. ${${FOAM_CASE}/0/T!TWind},
    // $fvSchemes!ddtSchemes/default) takes the keyword from another file.
    // A relative path is from the directory of the top-level file, as in
    // OpenFOAM 13 (then from the case).
    if (const std::size_t bang = name.find('!');
        (opts_.foundation || foundationDialect()) && bang != std::string::npos && bang > 0) {
        std::string file = name.substr(0, bang);
        const std::string key = name.substr(bang + 1);
        if (!fs::path(file).is_absolute()) {
            const std::string& top = ctx.topDict().sourceName().empty() ? lx.sourceName() : ctx.topDict().sourceName();
            const std::string fromTop = (fs::path(top).parent_path() / file).string();
            file =
                fileExists(fromTop) ? fromTop : (fs::path(opts_.caseDir.empty() ? "." : opts_.caseDir) / file).string();
        }
        if (!fileExists(file)) lx.error("undefined variable $" + name + ": cannot find file " + file);
        if (depth_ >= kMaxIncludeDepth) lx.error("$" + name + ": nesting too deep");
        std::string resolved;
        std::string content = readFileContents(file, &resolved);  // (before resolved is copied)
        Lexer sub(std::move(content), resolved);
        FileHeader h;
        readHeader(sub, h);
        Dictionary other;
        Parser p(opts_, depth_ + 1);
        p.parseEntries(sub, other, fs::path(resolved).parent_path().string(), 0);
        const Entry* e = other.findScoped(key, false);
        if (!e || e->isDict()) lx.error("undefined variable $" + name + ": no entry " + key + " in " + file);
        for (Token t : e->stream()) {
            t.line = var.line;
            out.push_back(std::move(t));
        }
        return;
    }
    // OpenFOAM.com's "$<file>!<keyword>": an entry of another dictionary file
    // (a relative path from the directory of the dictionary being read;
    // else, if there is no such file, from the case directory).
    if (const std::size_t bang = name.find('!'); bang != std::string::npos && bang > 0) {
        std::string file = name.substr(0, bang);
        if (!file.empty() && file[0] != '/') {
            const std::filesystem::path here = std::filesystem::path(lx.sourceName()).parent_path() / file;
            if (std::filesystem::exists(here) || opts_.caseDir.empty())
                file = here.string();
            else
                file = opts_.caseDir + "/" + file;
        }
        ParseOptions o = opts_;
        const Dictionary other = readDictionary(file, o);
        const Entry* e = other.findScoped(name.substr(bang + 1), false);
        if (!e) lx.error("undefined variable $" + name + " (no " + name.substr(bang + 1) + " in " + file + ")");
        if (e->isDict()) {
            Lexer sub(e->dict().toString(), lx.sourceName());
            for (Token t; sub.next(t);) {
                t.line = var.line;
                out.push_back(std::move(t));
            }
        } else {
            for (Token t : e->stream()) {
                t.line = var.line;
                out.push_back(std::move(t));
            }
        }
        return;
    }
    if (const Entry* e = ctx.findScoped(name, false)) {
        if (e->isDict()) {
            // As in OpenFOAM, a dictionary inside a value (e.g. a list of
            // dictionaries) expands to its entries, without the braces.
            Lexer sub(e->dict().toString(), lx.sourceName());
            for (Token t; sub.next(t);) {
                t.line = var.line;
                out.push_back(std::move(t));
            }
            return;
        }
        for (Token t : e->stream()) {
            t.line = var.line;
            out.push_back(std::move(t));
        }
        return;
    }
    if (name == "FOAM_CASE" && !opts_.caseDir.empty()) {
        out.push_back(Token::makeString(opts_.caseDir, var.line));
        return;
    }
    // $<file>!<scoped keyword>: an entry of another dictionary file, relative
    // to the directory of the dictionary being read (OpenFOAM 13).
    if (const std::size_t mark = name.find('!'); mark != std::string::npos && mark > 0) {
        if (depth_ != 0 && topDir_.empty())
            lx.error("$" + name + ": a file-scoped variable inside an included file is not supported");
        std::filesystem::path file(name.substr(0, mark));
        if (file.is_relative()) file = std::filesystem::path(topDirFor(lx)) / file;
        if (std::filesystem::path(lx.sourceName()).lexically_normal() == file.lexically_normal())
            lx.error("Attempt to re-read current dictionary " + file.string() + " for keyword " + name);
        ParseOptions sub = opts_;
        const Dictionary other = readDictionary(file.string(), sub);
        const std::string local = name.substr(mark + 1);
        const Entry* e = other.findScoped(local, false);
        if (!e) lx.error("keyword " + local + " is undefined in dictionary " + file.string());
        if (e->isDict()) lx.error("$" + name + ": a dictionary from another file is not supported");
        for (Token t : e->stream()) {
            t.line = var.line;
            out.push_back(std::move(t));
        }
        return;
    }
    if (const char* env = std::getenv(name.c_str())) {
        out.push_back(Token::makeWord(env, var.line));
        return;
    }
    lx.error("undefined variable $" + name);
}

const Entry* Parser::findInFile(Lexer& lx, const std::string& name, const std::string& fileDir) {
    const std::size_t bang = name.find('!');
    const std::string file = expandPath(lx, name.substr(0, bang), fileDir);
    // (the files stay parsed: the entries found are used after this call)
    static thread_local std::map<std::string, Dictionary> files;
    auto it = files.find(file);
    if (it == files.end()) {
        if (!fs::exists(file)) lx.error("$" + name + ": cannot find file " + file);
        it = files.emplace(file, readDictionary(file, opts_)).first;
    }
    return it->second.findScoped(name.substr(bang + 1), false, false);
}

std::string Parser::expandPath(Lexer& lx, const std::string& raw, const std::string& fileDir) const {
    std::string p;
    std::size_t i = 0;
    bool fromCase = false;  // starts with the case directory (taken as given)
    auto caseDir = [&]() -> std::string {
        if (opts_.caseDir.empty()) lx.error("include path '" + raw + "' needs the case directory");
        if (p.empty()) fromCase = true;
        return opts_.caseDir;
    };
    // Tags used by OpenFOAM.com.
    if (raw.rfind("<case>", 0) == 0) {
        p = caseDir();
        i = 6;
    } else if (raw.rfind("<system>", 0) == 0) {
        p = caseDir() + "/system";
        i = 8;
    } else if (raw.rfind("<constant>", 0) == 0) {
        p = caseDir() + "/constant";
        i = 10;
    } else if (raw.rfind("~/", 0) == 0) {
        const char* home = std::getenv("HOME");
        p = home ? home : "";
        i = 1;
    }
    // An environment variable (its leading name characters; the rest of
    // `name` follows its value, as OpenFOAM's stringOps getVariable does).
    auto variable = [&](const std::string& name) {
        std::size_t e = 0;
        while (e < name.size() && (std::isalnum(static_cast<unsigned char>(name[e])) || name[e] == '_')) ++e;
        const std::string var = name.substr(0, e);
        std::string value;
        if (var == "FOAM_CASE")
            value = caseDir();
        else if (var == "FOAM_CASESYSTEM")
            value = caseDir() + "/system";
        else if (const char* env = std::getenv(var.c_str()))
            value = env;
        else if (const char* w = var == "FOAM_TUTORIALS" ? std::getenv("WM_PROJECT_DIR") : nullptr)
            value = std::string(w) + "/tutorials";  // as OpenFOAM's bashrc sets it
        else
            lx.error("undefined variable $" + var + " in path '" + raw + "'");
        return value + name.substr(e);
    };
    // "${...}" as OpenFOAM's stringOps expand reads it: nested "${" expand
    // first, a '}' closes the name, and an unclosed "${" yields its
    // (expanded) text as it stands.
    std::function<std::string(std::size_t&)> braced = [&](std::size_t& k) -> std::string {
        std::string text;
        while (k < raw.size()) {
            if (raw[k] == '$' && k + 1 < raw.size() && raw[k + 1] == '{') {
                k += 2;
                text += braced(k);
            } else if (raw[k] == '}') {
                return variable(text);
            } else {
                text += raw[k];
            }
            ++k;
        }
        return text;
    };
    while (i < raw.size()) {
        // "${${FOAM_CASE}/system/x" (OpenFOAM 13 tutorials): OpenFOAM reads
        // the unclosed outer "${" as nothing.
        if (raw.compare(i, 3, "${$") == 0 && raw.find('}', i) != std::string::npos &&
            std::count(raw.begin() + static_cast<std::ptrdiff_t>(i), raw.end(), '{') >
                std::count(raw.begin() + static_cast<std::ptrdiff_t>(i), raw.end(), '}')) {
            i += 2;
            continue;
        }
        if (raw[i] == '$') {
            std::size_t j = i + 1;
            if (j < raw.size() && raw[j] == '{') {
                j += 1;
                p += braced(j);
                i = j + 1;
            } else {
                while (j < raw.size() && (std::isalnum(static_cast<unsigned char>(raw[j])) || raw[j] == '_')) ++j;
                p += variable(raw.substr(i + 1, j - i - 1));
                i = j;
            }
        } else {
            p += raw[i++];
        }
    }
    fs::path fp(p);
    // A relative path is taken from the including file's directory, except
    // "./..." which OpenFOAM takes from the working directory.
    // A path that starts with a relative case directory (<case>, $FOAM_CASE)
    // is taken from the working directory too.
    if (fp.is_relative() && !fileDir.empty() && p.rfind("./", 0) != 0 && !fromCase) fp = fs::path(fileDir) / fp;
    return fp.lexically_normal().string();
}

void Parser::includeFile(Lexer& lx, Dictionary& dict, const std::string& path, bool optional) {
    if (depth_ >= kMaxIncludeDepth) lx.error("#include nesting too deep (recursive include?)");
    if (!fileExists(path)) {
        if (optional) return;
        lx.error("cannot find included file " + path);
    }
    std::string resolved;
    std::string text = readFileContents(path, &resolved);
    Lexer sub(std::move(text), resolved);
    FileHeader h;
    readHeader(sub, h);  // included files may carry their own header
    const std::vector<std::string> before = dict.keys();
    Parser p(opts_, depth_ + 1, topDirFor(lx));
    p.mode_ = mode_;
    p.parseEntries(sub, dict, fs::path(resolved).parent_path().string(), 0);
    // Sub-dictionaries added by the include record the file they came from
    // (messages; unread top-level ones are variable sets, see Notices::scan).
    for (const Entry* e : dict.entries()) {
        if (std::find(before.begin(), before.end(), e->keyword()) != before.end()) continue;
        auto* m = const_cast<Entry*>(e);  // no lookup, so not marked used
        m->setIncluded(true);
        if (m->isDict()) m->dict().setSourceName(resolved);
    }
}

bool Parser::ifCondition(Lexer& lx, const Dictionary& dict) {
    Lexer line(lx.readLine() + ";", lx.sourceName());
    TokenList toks;
    readPrimitive(line, dict, toks);
    if (toks.empty()) lx.error("#if: a condition expected");
    // OpenFOAM Foundation: "#if (<switch>)".
    if (toks.size() >= 3 && toks.front().isPunct('(') && toks.back().isPunct(')')) {
        toks.erase(toks.begin());
        toks.pop_back();
    }
    const Token& t = toks.front();
    // Switch: a scalar is true above 0.5 in magnitude, a label when not 0.
    if (t.type == Token::Type::Scalar) return std::abs(t.scalarValue) > 0.5;
    if (t.isLabel()) return t.labelValue != 0;
    bool b = false;
    if (!t.isStringOrWord() || !parseSwitch(t.text, b)) lx.error("#if: '" + t.toString() + "' is not a switch");
    return b;
}

bool Parser::ifeqCondition(Lexer& lx, const Dictionary& dict) {
    auto operand = [&] {
        Token t;
        if (!lx.next(t)) lx.error("#ifeq: two values expected");
        if (!t.isVariable()) return t;
        TokenList v;
        expandVariable(lx, t, dict, v);
        if (v.empty()) lx.error("#ifeq: $" + t.text + " is empty");
        return v.front();
    };
    // OpenFOAM Foundation: "#ifeq (<a> <b>)" (readArgList: the pair in
    // parentheses); OpenFOAM.com: "#ifeq <a> <b>".
    bool parenthesised = false;
    {
        Token t;
        if (!lx.next(t)) lx.error("#ifeq: two values expected");
        if (t.isPunct('('))
            parenthesised = true;
        else
            lx.putBack(std::move(t));
    }
    const Token a = operand(), b = operand();
    if (parenthesised) {
        Token t;
        if (!lx.next(t) || !t.isPunct(')')) lx.error("#ifeq: ')' expected after the two values");
    }
    if (a.isNumber() && b.isNumber()) return a.number() == b.number();
    if (a.isStringOrWord() && b.isStringOrWord()) {
        if (a.isWord() && b.isWord()) return a.text == b.text;
        // A quoted string matches as a regular expression when it looks
        // like one (wordRe::DETECT), else literally.
        auto matches = [](const Token& re, const std::string& w) {
            if (re.text.find_first_of(".*+?[](){}|^$\\") == std::string::npos) return re.text == w;
            return std::regex_match(w, std::regex(re.text));
        };
        if (a.isString() && b.isString()) return matches(a, b.text) || matches(b, a.text);
        return a.isString() ? matches(a, b.text) : matches(b, a.text);
    }
    return a.isPunct() && b.isPunct() && a.punct == b.punct;
}

bool Parser::skipBranch(Lexer& lx, const Dictionary& dict, bool branches) {
    int depth = 0;
    for (Token t; lx.next(t);) {
        if (!t.isDirective()) continue;
        if (t.text == "if" || t.text == "ifeq") {
            ++depth;
        } else if (t.text == "endif") {
            if (depth == 0) return false;
            --depth;
        } else if (depth == 0 && branches && t.text == "else") {
            return true;
        } else if (depth == 0 && branches && t.text == "elif") {
            if (ifCondition(lx, dict)) return true;
        }
    }
    lx.error("did not find the matching #endif");
    return false;
}

// OpenFOAM.com #includeFunc (functionObjectList::readFunctionObject): reads
// the template file, sets `field`/`fields` from the positional arguments and
// the named arguments as entries, and merges it into the functions
// dictionary under the call (blanks and quotes removed) as its name.
bool Parser::includeFunction(Lexer& lx, Dictionary& dict, std::string call, const std::string& fileDir) {
    if (const auto c = call.find("//"); c != std::string::npos) call.erase(c);
    std::string key;
    for (char c : call)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != ';') key += c;
    std::string name;
    std::vector<std::string> positional;
    std::vector<std::pair<std::string, std::string>> named;
    if (key.empty() || !splitFunctionCall(key, name, positional, named)) return false;

    std::string path;
    const std::string systemDir = opts_.caseDir.empty() ? fileDir : opts_.caseDir + "/system";
    if (fileExists(systemDir + "/" + name) && !fs::is_directory(systemDir + "/" + name)) path = systemDir + "/" + name;
    if (path.empty()) {
        std::vector<std::string> dirs = opts_.etcDirs;
        if (dirs.empty()) {
            if (const char* e = std::getenv("FOAM_ETC")) dirs.emplace_back(e);
            if (const char* w = std::getenv("WM_PROJECT_DIR")) dirs.push_back(std::string(w) + "/etc");
        }
        for (const auto& d : dirs)
            if (path = findInTree(fs::path(d) / "caseDicts" / "postProcessing", name); !path.empty()) break;
    }
    Dictionary file;
    {
        Parser p(opts_, depth_ + 1, topDirFor(lx));
        if (!path.empty()) {
            std::string resolved;
            std::string content = readFileContents(path, &resolved);  // (before resolved is copied)
            Lexer sub(std::move(content), resolved);
            FileHeader h;
            readHeader(sub, h);
            p.parseEntries(sub, file, fs::path(resolved).parent_path().string(), 0);
        } else if (const std::string text = builtinFunctionTemplate(name); !text.empty()) {
            Lexer sub(text, "<builtin #includeFunc " + name + ">");
            p.parseEntries(sub, file, fileDir, 0);
        } else {
            return false;
        }
    }
    Dictionary* inner = file.findDict(name);
    Dictionary func = inner ? *inner : file;
    if (positional.size() == 1) func.setText("field", positional[0]);
    if (!positional.empty()) {
        // A wordRes list, written with its size as OpenFOAM does.
        std::string list = std::to_string(positional.size()) + "(";
        for (const auto& a : positional) list += " " + a;
        func.setText("fields", list + " )");
    }
    for (const auto& [k, v] : named) {
        Lexer sub(k + " " + v + ";", "<#includeFunc " + key + ">");
        Parser p(opts_, depth_ + 1, topDirFor(lx));
        p.mode_ = Dictionary::MergeMode::Overwrite;
        p.parseEntries(sub, func, fileDir, 0);
    }
    (void)lx;
    Dictionary wrapped;
    wrapped.set(key, std::move(func));
    dict.merge(wrapped);
    return true;
}

void Parser::directive(Lexer& lx, Dictionary& dict, const Token& tok, const std::string& fileDir) {
    const std::string& d = tok.text;
    auto nextWord = [&](const char* what) {
        Token t;
        if (!lx.next(t) || !(t.isStringOrWord() || t.isVariable())) lx.error(std::string("#") + d + " expects " + what);
        if (t.isVariable()) return "$" + t.text;
        return t.text;
    };

    if (d == "include" || d == "includeIfPresent" || d == "sinclude") {
        const std::string raw = nextWord("a file name");
        // OpenFOAM 14: #include "file"(a=1, b=2) sets a and b as entries of
        // the dictionary while the file is read, then removes them
        // (includeEntry::insertNamedArgs).
        std::vector<std::string> added;
        if ((opts_.foundation || foundationDialect()) && lx.peekChar() == '(') {
            std::string args = lx.readRestOfLine();
            const std::size_t open = args.find('('), close = args.rfind(')');
            if (open == std::string::npos || close == std::string::npos || close < open)
                lx.error("#" + d + " " + raw + ": unbalanced argument list " + args);
            const std::string inner = args.substr(open + 1, close - open - 1);
            std::vector<std::string> parts;
            int level = 0;
            std::string cur;
            for (char c : inner) {
                if (c == '(' || c == '{' || c == '[') ++level;
                if (c == ')' || c == '}' || c == ']') --level;
                if (c == ',' && level == 0) {
                    parts.push_back(cur);
                    cur.clear();
                } else {
                    cur += c;
                }
            }
            parts.push_back(cur);
            std::string text;
            for (const std::string& part : parts) {
                const std::size_t eq = part.find('=');
                if (eq == std::string::npos) {
                    if (part.find_first_not_of(" \t\n") == std::string::npos) continue;
                    lx.error("#" + d + " " + raw + ": argument '" + part + "' is not name=value");
                }
                std::string key = part.substr(0, eq);
                key.erase(0, key.find_first_not_of(" \t\n"));
                key.erase(key.find_last_not_of(" \t\n") + 1);
                if (key.empty() || key.find('/') != std::string::npos || dict.found(key))
                    lx.error("#" + d + " " + raw + ": argument '" + key +
                             "' (scoped, or replacing an existing entry) is not supported");
                text += key + " " + part.substr(eq + 1) + ";\n";
                added.push_back(key);
            }
            Lexer sub(text, lx.sourceName());
            Parser p(opts_, depth_ + 1, topDirFor(lx));
            p.mode_ = mode_;
            p.parseEntries(sub, dict, fileDir, 0);
        }
        includeFile(lx, dict, expandPath(lx, raw, fileDir), d != "include");
        for (const std::string& key : added) dict.remove(key);
        return;
    }
    if (d == "includeEtc" || d == "includeEtcIfPresent") {
        const std::string name = nextWord("a file name");
        if ((opts_.foundation || foundationDialect()) && opts_.etcDirs.empty()) {
            // The mesh defaults and the constraint types are OpenFOAM 13's own, whatever
            // install WM_PROJECT_DIR names (a v1912 setConstraintTypes lacks the
            // non-conformal types).
            if (const char* builtin = builtinEtcFile(name, true);
                builtin && (name.rfind("caseDicts/mesh/", 0) == 0 || name == "caseDicts/setConstraintTypes")) {
                Lexer sub(builtin, "<builtin etc/" + name + ">");
                Parser p(opts_, depth_ + 1, topDirFor(lx));
                p.mode_ = mode_;
                p.parseEntries(sub, dict, fileDir, 0);
                return;
            }
        }
        std::vector<std::string> dirs = opts_.etcDirs;
        if (dirs.empty()) {
            if (const char* e = std::getenv("FOAM_ETC")) dirs.emplace_back(e);
            if (const char* w = std::getenv("WM_PROJECT_DIR")) dirs.push_back(std::string(w) + "/etc");
        }
        for (const auto& dir : dirs) {
            const std::string candidate = dir + "/" + name;
            if (fileExists(candidate)) {
                includeFile(lx, dict, candidate, false);
                return;
            }
        }
        const char* builtin = builtinEtcFile(name);
        // caseDicts/functions/ exists only in OpenFOAM 13, so its files are
        // looked up before the dialect is known (controlDict functions). A
        // utility that does not set the dialect (foamDictionary) goes by the
        // case's controlDict.
        const bool of13 = !builtin && (opts_.foundation || foundationDialect() ||
                                       (!opts_.caseDir.empty() && isFoundationCase(opts_.caseDir)));
        if (!builtin && of13) builtin = builtinEtcFile(name, true);
        if (!builtin && (of13 || name.rfind("caseDicts/functions/", 0) == 0)) builtin = foundationEtcConfig(name);
        if (builtin) {
            Lexer sub(builtin, "<builtin etc/" + name + ">");
            Parser p(opts_, depth_ + 1, topDirFor(lx));
            p.mode_ = mode_;
            p.parseEntries(sub, dict, fileDir, 0);
            return;
        }
        if (d == "includeEtcIfPresent") return;
        lx.error("cannot find etc file '" + name + "' (set FOAM_ETC or WM_PROJECT_DIR)");
    }
    if (d == "includeFunc" || d == "includeModel" || d == "includeFuncIfPresent" || d == "includeConstraint") {
        std::string rest = lx.readRestOfLine();
        // The arguments may start on the next line, in parentheses
        // (OpenFOAM Foundation: "#includeFunc name\n(\n  a=1,\n  b=2\n)").
        if (rest.find('(') == std::string::npos && lx.peekChar() == '(') rest += " " + lx.readRestOfLine();
        bool missing13 = false;
        if ((opts_.foundation || foundationDialect()) && (d == "includeFunc" || d == "includeFuncIfPresent")) {
            std::vector<std::string> dirs = opts_.etcDirs;
            if (dirs.empty()) {
                if (const char* e = std::getenv("FOAM_ETC")) dirs.emplace_back(e);
                if (const char* w = std::getenv("WM_PROJECT_DIR")) dirs.push_back(std::string(w) + "/etc");
            }
            bool found = false;
            std::string error;
            const std::string text = expandConfigFile(rest, fileDir, dirs, found, error);
            if (!error.empty()) lx.error(error);
            if (!text.empty()) {
                Lexer sub(text, "<#" + d + rest + ">");
                Parser p(opts_, depth_ + 1, topDirFor(lx));
                p.mode_ = mode_;
                p.parseEntries(sub, dict, fileDir, 0);
                return;
            }
            if (!found && d == "includeFuncIfPresent") return;
            missing13 = !found;
        }
        // OpenFOAM.com: its own template files (system/, etc/caseDicts, or
        // Vela's built-in copies) come before the Foundation-form templates
        // below (scalarTransport differs between the two).
        if (!(opts_.foundation || foundationDialect()) && (d == "includeFunc" || d == "includeFuncIfPresent") &&
            includeFunction(lx, dict, rest, fileDir))
            return;
        if (const std::string text = expandIncludeTemplate(d, rest); !text.empty()) {
            Lexer sub(text, "<#" + d + rest + ">");
            Parser p(opts_, depth_ + 1, topDirFor(lx));
            p.mode_ = mode_;
            p.parseEntries(sub, dict, fileDir, 0);
            return;
        }
        if (missing13) {
            // OpenFOAM 13 stops on a function it has no file for.
            std::string call = rest;
            const auto b = call.find_first_not_of(" \t");
            call = b == std::string::npos ? "" : call.substr(b);
            notices().ignored(lx.sourceName(), "#includeFunc " + call,
                              "no OpenFOAM 13 configuration file for this function (OpenFOAM 13 stops; VelaCFD "
                              "searches system/ and $FOAM_ETC or $WM_PROJECT_DIR/etc/caseDicts/functions)");
            return;
        }
        // OpenFOAM 13 #includeModel / #includeConstraint of any other
        // configuration file: constant/ (system/) of the case, then
        // <etc>/caseDicts/fvModels (fvConstraints), as for #includeFunc.
        if (d == "includeModel" || d == "includeConstraint") {
            std::vector<std::string> dirs = opts_.etcDirs;
            if (dirs.empty()) {
                if (const char* e = std::getenv("FOAM_ETC")) dirs.emplace_back(e);
                if (const char* w = std::getenv("WM_PROJECT_DIR")) dirs.push_back(std::string(w) + "/etc");
            }
            bool found = false;
            std::string error;
            const std::string text =
                expandConfigFile(rest, fileDir, dirs, found, error, d == "includeModel" ? "fvModels" : "fvConstraints");
            if (!error.empty()) lx.error(error);
            if (!text.empty()) {
                Lexer sub(text, "<#" + d + rest + ">");
                Parser p(opts_, depth_ + 1, topDirFor(lx));
                p.mode_ = mode_;
                p.parseEntries(sub, dict, fileDir, 0);
                return;
            }
            // Dropping a model or constraint changes the answer.
            lx.error("unsupported #" + d + rest + " (no configuration file found)");
        }
        if (!(opts_.foundation || foundationDialect()) && (d == "includeFunc" || d == "includeFuncIfPresent") &&
            includeFunction(lx, dict, rest, fileDir))
            return;
        // (An OpenFOAM.com case: an ESI release set for the run, or the
        // case's controlDict banner names one. A case whose dialect is not
        // known yet, such as an OpenFOAM 13 case on its first read, skips.)
        const auto esiCase = [&] {
            if (esiVersion() > 0) return true;
            const std::string dir = !opts_.caseDir.empty() ? opts_.caseDir : fs::path(fileDir).parent_path().string();
            return esiBannerVersion(dir) > 0;
        };
        if (!(opts_.foundation || foundationDialect()) && d == "includeFunc" && esiCase()) {
            // OpenFOAM.com warns "Cannot find functionObject file" and then
            // stops reading the dictionary with a fatal error.
            std::string what = rest;
            what.erase(0, what.find_first_not_of(" \t"));
            lx.error("#includeFunc " + what +
                     ": cannot find the function-object file (searched system/, $FOAM_ETC or "
                     "$WM_PROJECT_DIR/etc/caseDicts/postProcessing, and Vela's built-in templates)");
        }
        if (!(opts_.foundation || foundationDialect()) && d == "includeFuncIfPresent") return;
        warn(lx.sourceName() + ":" + std::to_string(tok.line) + ": ignoring #" + d + rest);
        return;
    }
    if (d == "remove") {
        Token t;
        if (!lx.next(t)) lx.error("#remove expects a keyword or a list of keywords");
        std::vector<std::string> names;
        if (t.isPunct('(')) {
            for (;;) {
                if (!lx.next(t)) lx.error("unterminated #remove list");
                if (t.isPunct(')')) break;
                names.push_back(t.isStringOrWord() ? t.text : t.toString());
            }
        } else {
            names.push_back(t.isStringOrWord() ? t.text : t.toString());
        }
        for (const auto& n : names) {
            if (looksLikePattern(n)) {
                const std::regex re(n);
                for (const auto& k : dict.keys())
                    if (std::regex_match(k, re)) dict.remove(k);
            } else {
                dict.remove(n);
            }
        }
        return;
    }
    if (d == "inputMode") {
        const std::string m = nextWord("a mode");
        if (m == "merge" || m == "default")
            mode_ = Dictionary::MergeMode::Merge;
        else if (m == "overwrite")
            mode_ = Dictionary::MergeMode::Overwrite;
        else if (m == "protect")
            mode_ = Dictionary::MergeMode::Protect;
        else if (m == "error")
            mode_ = Dictionary::MergeMode::Error;
        else if (m == "warn")
            mode_ = Dictionary::MergeMode::Merge;
        else
            lx.error("unknown #inputMode " + m);
        return;
    }
    if (d == "codeDict") {
        // OpenFOAM 14: the code sets entries of `dict`, which become entries
        // of this dictionary.
        const std::string text = codeStream(lx, dict, tok, fileDir, true);
        Lexer olx(text, lx.sourceName() + " (#codeDict output)");
        parseEntries(olx, dict, fileDir, 0);
        return;
    }
    if (d == "codeBlock" || d == "endCodeBlock") {
        // OpenFOAM 14 compiles the #codeDict/#codeStream entries between
        // these into one library; here each is compiled on its own.
        return;
    }
    if (d == "codeStream") {
        // At keyword level the output is read as entries of this dictionary.
        const std::string text = codeStream(lx, dict, tok, fileDir);
        Lexer olx(text, lx.sourceName() + " (#codeStream output)");
        parseEntries(olx, dict, fileDir, 0);
        return;
    }
    if (d == "if" || d == "ifeq") {
        const bool c = d == "if" ? ifCondition(lx, dict) : ifeqCondition(lx, dict);
        if (c || skipBranch(lx, dict, true)) ++conditions_;
        return;
    }
    if (d == "else" || d == "elif") {
        if (conditions_ <= 0) lx.error("#" + d + " without #if");
        if (d == "elif") lx.readLine();
        skipBranch(lx, dict, false);
        --conditions_;
        return;
    }
    if (d == "endif") {
        if (conditions_ <= 0) lx.error("#endif without #if");
        --conditions_;
        return;
    }
    // OpenFOAM 14: #print (print the dictionary once read), #dump (print
    // it now) and #codeBlock ... #endCodeBlock (compile the #calc entries
    // between them as one library) change no entry. #codeInclude in a code
    // block names a header of that code: Vela's evaluator has its functions.
    if (d == "print" || d == "dump" || d == "codeBlock" || d == "endCodeBlock") return;
    if (d == "codeInclude") {
        nextWord("a header name");
        return;
    }
    if (d == "calcInclude") {
        nextWord("a header name");  // headers of the compiled #calc code: the evaluator has its functions
        return;
    }
    if (d == "calc" || d == "eval") {
        lx.error("#" + d +
                 " is not supported (it requires run-time code compilation or expression "
                 "evaluation); replace it with a literal value");
    }
    if (d == "message" && !foundationDialect() && esiSince(2112)) {
        // messageDirective (v2112+, unchanged to v2412): the string (or bare word) expanded with
        // the dictionary's entries and the environment, trimmed, written to
        // stderr with the file and line.
        Token t;
        if (!lx.next(t) || !t.isStringOrWord()) lx.error("#message: only a string or word is supported");
        if (dict.parent() || depth_ > 0) lx.error("#message in a sub-dictionary or included file is not supported");
        const std::string& raw = t.text;
        std::string out;
        auto value = [&](const std::string& name, bool& found) {
            found = false;
            if (const Entry* e = dict.findScoped(name, false)) {
                if (e->isDict()) lx.error("#message: $" + name + " is a dictionary");
                std::string v;
                for (const Token& x : e->stream()) {
                    if (x.isScalar() || x.isPunct()) lx.error("#message: $" + name + " is not a word");
                    v += (v.empty() ? "" : " ") + (x.isLabel() ? std::to_string(x.labelValue) : x.text);
                }
                found = true;
                return v;
            }
            if (const char* env = std::getenv(name.c_str())) {
                found = true;
                return std::string(env);
            }
            return std::string();
        };
        for (std::size_t i = 0; i < raw.size();) {
            if (raw[i] != '$') {
                out += raw[i++];
                continue;
            }
            std::size_t j = i + 1;
            std::string name, alt;
            char mode = 0;
            if (j < raw.size() && raw[j] == '{') {
                const std::size_t e = raw.find('}', j);
                if (e == std::string::npos) lx.error("#message: unterminated ${");
                name = raw.substr(j + 1, e - j - 1);
                if (name.find('$') != std::string::npos) lx.error("#message: nested ${...} is not supported");
                const std::size_t c = name.find(":-") != std::string::npos ? name.find(":-") : name.find(":+");
                if (c != std::string::npos) {
                    mode = name[c + 1];
                    alt = name.substr(c + 2);
                    name = name.substr(0, c);
                }
                j = e + 1;
            } else {
                while (j < raw.size() && (std::isalnum(static_cast<unsigned char>(raw[j])) || raw[j] == '_')) ++j;
                name = raw.substr(i + 1, j - i - 1);
            }
            bool found = false;
            const std::string v = value(name, found);
            if (mode == '-')
                out += found && !v.empty() ? v : alt;
            else if (mode == '+')
                out += found && !v.empty() ? alt : "";
            else if (found)
                out += v;
            else
                lx.error("#message: unknown variable $" + name);
            i = j;
        }
        const std::size_t b = out.find_first_not_of(" \t\n\r"), e = out.find_last_not_of(" \t\n\r");
        out = b == std::string::npos ? "" : out.substr(b, e - b + 1);
        if (!out.empty()) {
            std::string src = lx.sourceName();
            for (const char* sub : {"/system/", "/constant/"})
                if (const std::size_t k = src.rfind(sub); k != std::string::npos) {
                    src = src.substr(k + 1);
                    break;
                }
            if (src.rfind("./", 0) == 0) src = src.substr(2);
            std::cout << std::flush;
            std::cerr << out << " (file: \"" << src << "\" line: " << t.line << ")\n" << std::flush;
        }
        return;
    }
    lx.error("unsupported directive #" + d);
}

}  // namespace

namespace {
int& streamPrecisionValue() {
    static int p = 6;
    return p;
}
}  // namespace
int streamPrecision() { return streamPrecisionValue(); }
void setStreamPrecision(int precision) { streamPrecisionValue() = precision > 0 ? precision : 6; }

bool unitFactor(const std::string& text, double& factor) { return UnitParser(text).parse(factor); }

void setUserTimeUnit(const std::string& name, double seconds) { userTimeUnit() = {name, seconds}; }
double userTimeUnitSeconds() { return userTimeUnit().first.empty() ? 1.0 : userTimeUnit().second; }

void parseDictionaryBody(Lexer& lexer, Dictionary& dict, const ParseOptions& opts, const std::string& fileDir,
                         char closing) {
    Parser p(opts, 0);
    p.parseEntries(lexer, dict, fileDir, closing);
}

Dictionary parseDictionary(std::string text, const std::string& sourceName, const ParseOptions& opts,
                           FileHeader* header) {
    Lexer lx(std::move(text), sourceName);
    FileHeader h;
    readHeader(lx, h);
    Dictionary d;
    d.setSourceName(sourceName);
    const std::string dir = fs::path(sourceName).parent_path().string();
    parseDictionaryBody(lx, d, opts, dir, 0);
    if (header) *header = std::move(h);
    return d;
}

namespace {

// OpenFOAM Foundation radiationProperties name the absorption/emission and
// scatter models without their v1912 suffix ("constant" for
// constantAbsorptionEmission, coefficients in constantCoeffs); the v1912
// names and coefficient dictionaries are added.
void foundationRadiationNames(Dictionary& d, bool of14 = false) {
    // OpenFOAM 14 (optionalTypeDict) reads a model's coefficients from a
    // sub-dictionary named after the model ("fvDOM", "constant") before
    // <model>Coeffs: given as <model>Coeffs here.
    if (of14) {
        for (const char* key : {"radiationModel", "absorptionEmissionModel", "scatterModel", "sootModel",
                                "transmissivityModel", "sunDirectionModel", "sunLoadModel"}) {
            const Entry* e = d.findEntry(key);
            if (!e || !e->isStream() || e->stream().size() != 1) continue;
            const std::string name = e->stream()[0].text;
            if (const Dictionary* c = d.findDict(name); c && !d.findDict(name + "Coeffs")) {
                Dictionary copy(*c);
                d.findEntry(name)->markUsed();
                d.set(name + "Coeffs", std::move(copy));
            }
        }
    }
    const auto rename = [&](const char* key, const std::string& suffix, std::initializer_list<const char*> shortNames) {
        const Entry* e = d.findEntry(key);
        if (!e || !e->isStream() || e->stream().size() != 1) return;
        const std::string name = e->stream()[0].text;
        if (std::find(shortNames.begin(), shortNames.end(), name) == shortNames.end()) return;
        const std::string full = name + suffix;
        if (const Dictionary* c = d.findDict(name + "Coeffs"); c && !d.findDict(full + "Coeffs"))
            d.set(full + "Coeffs", Dictionary(*c));
        d.setText(key, full);
    };
    // Foundation greyMean has no reaction heat term (greyMeanCombustion and
    // greyMeanReaction do); v1912's model reads EhrrCoeff.
    if (const Entry* e = d.findEntry("absorptionEmissionModel");
        e && e->isStream() && e->stream().size() == 1 && e->stream()[0].text == "greyMean") {
        if (const Dictionary* c = d.findDict("greyMeanCoeffs")) {
            Dictionary copy(*c);
            copy.setText("EhrrCoeff", "0");
            d.set("greyMeanCoeffs", std::move(copy));
        } else {
            d.setText("EhrrCoeff", "0");
        }
    }
    rename("absorptionEmissionModel", "AbsorptionEmission",
           {"constant", "greyMean", "greyMeanSolid", "wideBand", "multiBand", "binary", "cloud"});
    rename("scatterModel", "Scatter", {"constant", "cloud"});
    // The two models of a binary absorption/emission model.
    if (const Dictionary* b = d.findDict("binaryAbsorptionEmissionCoeffs")) {
        Dictionary bc(*b);
        bool changed = false;
        for (const char* m : {"model1", "model2"}) {
            if (const Dictionary* md = bc.findDict(m)) {
                Dictionary sub(*md);
                foundationRadiationNames(sub, of14);
                bc.set(m, std::move(sub));
                changed = true;
            }
        }
        if (changed) d.set("binaryAbsorptionEmissionCoeffs", std::move(bc));
    }
}

}  // namespace

Dictionary readDictionary(const std::string& path, const ParseOptions& opts, FileHeader* header) {
    std::string resolved;
    std::string text = readFileContents(path, &resolved);
    // A case file read without a case directory (system/..., constant/...):
    // its case is the directory above, for <case>/<system>/<constant> tags.
    ParseOptions o = opts;
    if (o.caseDir.empty()) {
        std::filesystem::path p = std::filesystem::path(path).parent_path();
        for (int up = 0; up < 3 && !p.empty(); ++up, p = p.parent_path()) {
            const std::string n = p.filename().string();
            if (n == "system" || n == "constant") {
                std::error_code ec;
                const std::filesystem::path c = p.parent_path().empty() ? std::filesystem::path(".") : p.parent_path();
                if (std::filesystem::is_directory(c / "system", ec)) o.caseDir = c.string();
                break;
            }
        }
    }
    Dictionary d = parseDictionary(std::move(text), resolved, o, header);
    if (foundationDialect() && std::filesystem::path(path).filename() == "radiationProperties")
        foundationRadiationNames(d, !o.caseDir.empty() && foundationBannerVersion(o.caseDir) >= 14);
    return d;
}

TokenList tokenize(std::string_view text, const std::string& sourceName) {
    Lexer lx(std::string(text), sourceName);
    TokenList out;
    Token t;
    while (lx.next(t)) out.push_back(std::move(t));
    return out;
}

}  // namespace vela::io
