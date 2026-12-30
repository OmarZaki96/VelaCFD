// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Parsing of OpenFOAM-format dictionary files.
//
// Supported: FoamFile headers (ascii/binary, arch), // and /* */ comments,
// sub-dictionaries, regex keywords, $variable expansion with OpenFOAM's
// scoping rules (both ESI "a.b"/":a" and Foundation "a/b"/"!a" spellings,
// ${...} braces), #include / #includeIfPresent / #sinclude, #includeEtc
// (with a built-in caseDicts/setConstraintTypes), #remove, #inputMode,
// gzip-compressed files (*.gz), and List<T> compound values read in bulk.
//
// Ignored with a warning: #includeFunc / #includeModel (function objects and
// run-time models are not part of the core solver yet).
// #codeStream compiles its code against VelaCFD's OpenFOAM-style interface
// and reads what it writes (vela/io/code_stream.hpp); #eval evaluates
// expressions inside entries.
// Rejected with a clear error: #calc and other directives that need code
// compilation or expression evaluation.
#pragma once

#include <string>
#include <string_view>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/lexer.hpp"

namespace vela::io {

// The precision OpenFOAM's streams have when a file is read (its
// IOstream::precision): 6 until the case's Time exists, then controlDict's
// writePrecision. #calc and #eval write their results, and the scalar
// $variables in their expressions, at this precision. Vela sets it for
// OpenFOAM Foundation cases once their controlDict is read (setStreamPrecision);
// ParseOptions take it as their default evalPrecision.
int streamPrecision();
void setStreamPrecision(int precision);

struct ParseOptions {
    // Case directory, used for $FOAM_CASE, <case>, <system>, <constant>.
    std::string caseDir;
    // Directories searched by #includeEtc before the built-in fallbacks.
    // If empty, $FOAM_ETC and $WM_PROJECT_DIR/etc are used when set.
    std::vector<std::string> etcDirs;
    // Collects non-fatal warnings (ignored directives). May be null.
    std::vector<std::string>* warnings = nullptr;
    // Significant digits a scalar $variable has inside an #eval expression:
    // OpenFOAM writes it into the expression at the stream precision, which
    // is controlDict's writePrecision once the case's Time exists.
    int evalPrecision = streamPrecision();
    // Keep $variables inside entry values as written, unexpanded (OpenFOAM
    // tools that read with function entries disabled, e.g. changeDictionary).
    bool keepVariables = false;
    // Also keep a "$name;" entry at keyword position as an entry named
    // "$name" with no value, instead of merging the dictionary it names
    // (OpenFOAM 13/14 foamDictionary without -expand writes it back as is).
    bool keepVariableEntries = false;
    // OpenFOAM's foamDictionary reads with function entries disabled unless
    // -expand: #calc, #neg and an #include whose file does not exist yet are
    // kept inside entry values as written ("pRes3 #calc "2*$pRes";",
    // "times ( #include "$FOAM_CASE/x" );"), for printing and writing back.
    bool keepFunctionEntries = false;
    // OpenFOAM Foundation (13) case: #includeEtc takes the built-in
    // Foundation defaults (caseDicts/mesh/generation/...) first.
    bool foundation = false;
    // Keep OpenFOAM Foundation "value [unit]" entries as written (by
    // default the value is scaled to SI and the unit dropped).
    bool keepUnits = false;
};

// Contents of a FoamFile { ... } header.
struct FileHeader {
    bool present = false;
    std::string format = "ascii";
    std::string className;  // "class" entry
    std::string object;
    std::string location;
    std::string arch;
    std::string note;
    StreamFormat stream;
    Dictionary dict;  // the full header
};

// Read a file into memory. If `path` does not exist but `path.gz` does, the
// compressed file is read. Files ending in .gz are decompressed. On success
// `resolved` (if non-null) receives the path actually read.
std::string readFileContents(const std::string& path, std::string* resolved = nullptr);
// True if `path` or `path.gz` exists.
bool fileExists(const std::string& path);

// Reads "FoamFile { ... }" if it is the next item, fills `header` and applies
// its format to the lexer. Returns false (consuming nothing) otherwise.
bool readHeader(Lexer& lexer, FileHeader& header);

// Parse dictionary entries from `lexer` into `dict` until `closing`
// ('}' or 0 for end of input). `fileDir` resolves relative #include paths.
void parseDictionaryBody(Lexer& lexer, Dictionary& dict, const ParseOptions& opts, const std::string& fileDir,
                         char closing);

// Parse a complete dictionary file held in memory.
Dictionary parseDictionary(std::string text, const std::string& sourceName, const ParseOptions& opts = {},
                           FileHeader* header = nullptr);

// Read and parse a dictionary file from disk (handles .gz).
Dictionary readDictionary(const std::string& path, const ParseOptions& opts = {}, FileHeader* header = nullptr);

// OpenFOAM Foundation unit expression ("rpm", "mm", "s"): the factor to SI.
// False when the text is not a unit expression.
bool unitFactor(const std::string& text, double& factor);
// OpenFOAM 13's user-time unit (the engine user time adds [CAD], one crank
// degree in seconds): known to unitFactor from then on. An empty name
// removes it.
void setUserTimeUnit(const std::string& name, double seconds);
// The user-time unit in seconds (1 without one).
double userTimeUnitSeconds();

// Tokenize a snippet without dictionary structure (e.g. "uniform (1 0 0)").
TokenList tokenize(std::string_view text, const std::string& sourceName = "<string>");

// Built-in replacement for $WM_PROJECT_DIR/etc/<name> (currently
// "caseDicts/setConstraintTypes"). Returns nullptr if unknown.
const char* builtinEtcFile(std::string_view name, bool foundation = false);

}  // namespace vela::io
