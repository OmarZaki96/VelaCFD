// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Compiles and loads the code of a coded boundary condition (codedFixedValue,
// codedMixed) or fvOption (scalar/vectorCodedSource), internal to the
// library. The code is wrapped in a class deriving from the matching base of
// vela_coded_api.H, written to
// <case>/dynamicCode/<name>/ and compiled with the system C++ compiler into a
// shared library named by a hash of the source, so an unchanged condition is
// compiled once and reused by later runs and by every process of a
// decomposed run.

#include <iosfwd>
#include <string>

#include "vela_coded_abi.h"

namespace vela::io {
class Dictionary;
}

namespace vela::fv::coded {

extern const std::string apiHeaderText;
extern const std::string abiHeaderText;

using EntryFunction = int (*)(VelaCodedContext*);

struct Source {
    enum class Kind {
        fixedValue,
        mixed,
        source,
        functionObject,
        codeStream,
        codeDict,
        function1,
        patchFunction1,
        fieldFunction,
        motionSolver
    };
    Kind kind = Kind::fixedValue;
    std::string name;                                                 // "name" (library and directory name)
    std::string fieldType;                                            // "scalar" or "vector"
    std::string code;                                                 // body of updateCoeffs() (conditions)
    std::string codeAddSup, codeSetValue, codeCorrect;                // sources
    std::string codeData, codeRead, codeExecute, codeWrite, codeEnd;  // function objects
    std::string codeInclude;                                          // file-scope includes
    std::string localCode;                                            // file-scope helper code
    std::string where;                                                // "0/U, patch inlet" (messages, #line)
    std::string caseDir;
};

// Returns the entry point of the compiled code; compiles it first unless a
// library for the same source exists. Throws with the compiler's messages
// when compilation fails.
EntryFunction load(const Source& src, std::ostream& log);

// The C++ source generated for `src` (exposed for tests).
std::string generateSource(const Source& src);

// Text of a code entry (`#{ ... #}` or a string) of `dict`; empty if absent.
std::string codeEntry(const io::Dictionary& dict, const std::string& key);

// Sets the time, logging and reduction members of a context, and runs
// `entry` on it; throws with the code's error message on failure.
void run(EntryFunction entry, VelaCodedContext& c, const std::string& what, double time, double deltaT, double deltaT0,
         long long timeIndex, const std::string& timeName);

}  // namespace vela::fv::coded
