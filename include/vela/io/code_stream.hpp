// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// #codeStream in dictionaries: the code (with its $variables already
// expanded) is compiled against VelaCFD's OpenFOAM-style interface
// (docs/coded.md), run, and what it writes to `os` replaces the directive.
#pragma once

#include <string>

namespace vela::io {

struct CodeStreamRequest {
    std::string code, codeInclude, localCode;
    std::string where;    // "system/blockMeshDict:19" (messages, #line)
    std::string caseDir;  // the library goes to <caseDir>/dynamicCode
    int precision = 6;    // digits of the scalars written to os
    // OpenFOAM 14's #codeDict: the code sets the entries of `dict`, which
    // are written out as dictionary entries.
    bool dictOutput = false;
};

// The text the code wrote. Throws with the compiler's or the code's message.
std::string runCodeStream(const CodeStreamRequest& request);

}  // namespace vela::io
