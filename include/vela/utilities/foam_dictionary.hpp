// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamDictionary`: OpenFOAM's foamDictionary utility.
#pragma once

#include <string>
#include <vector>

namespace vela::io {
class Dictionary;
class Entry;
}  // namespace vela::io

namespace vela::utilities {

// Arguments after "foamDictionary". Returns the process exit code.
int runFoamDictionary(const std::vector<std::string>& args);
// `vela foamMergeCase <source> [variants...]` and `vela foamUnMergeCase`:
// the OpenFOAM Foundation tutorial scripts that build a case from another
// and the differences in its <name>.orig files (see docs/openfoam-env.md).
int runFoamMergeCase(const std::vector<std::string>& args);
int runFoamUnMergeCase(const std::vector<std::string>& args);

// The entries of `d` as OpenFOAM's dictionary::write puts them in a file
// (keywords padded to column 16, single-space tokens, numbers at `precision`,
// a blank line between top-level entries).
std::string openfoamDictionaryText(const io::Dictionary& d, int precision = 6);
// One entry as OpenFOAM writes it at the top level ("key<pad>value;\n").
std::string openfoamEntryText(const io::Entry& e);
// openfoamDictionaryText at a given precision; with `binary`, numeric lists
// are written as OpenFOAM writes them to a binary stream.
std::string openfoamDictionaryText(const io::Dictionary& d, int precision, bool binary);
// "    name\n    {\n" + entries at two levels + "    }\n": one dictionary
// of a boundary or zone list.
std::string openfoamNamedDictText(const std::string& name, const io::Dictionary& d, int precision);

}  // namespace vela::utilities
