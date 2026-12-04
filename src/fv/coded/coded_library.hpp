// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Compiles and loads the code of a codedFixedValue boundary condition
// (internal to the library). The code is wrapped in a class deriving from
// Foam::codedFixedValueBase<T> (vela_coded_api.H), written to
// <case>/dynamicCode/<name>/ and compiled with the system C++ compiler into a
// shared library named by a hash of the source, so an unchanged condition is
// compiled once and reused by later runs and by every process of a
// decomposed run.

#include <iosfwd>
#include <string>

#include "vela_coded_abi.h"

namespace vela::fv::coded {

extern const char* const apiHeaderText;
extern const char* const abiHeaderText;

using EntryFunction = int (*)(VelaCodedContext*);

struct Source {
    std::string name;         // "name" (library and directory name)
    std::string fieldType;    // "scalar" or "vector"
    std::string code;         // body of updateCoeffs()
    std::string codeInclude;  // file-scope includes
    std::string localCode;    // file-scope helper code
    std::string where;        // "0/U, patch inlet" (messages, #line)
    std::string caseDir;
};

// Returns the entry point of the compiled code; compiles it first unless a
// library for the same source exists. Throws with the compiler's messages
// when compilation fails.
EntryFunction load(const Source& src, std::ostream& log);

// The C++ source generated for `src` (exposed for tests).
std::string generateSource(const Source& src);

}  // namespace vela::fv::coded
