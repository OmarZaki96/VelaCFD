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

// The entries of `d` as OpenFOAM's dictionary::write puts them in a file
// (keywords padded to column 16, single-space tokens, numbers at 6 digits,
// a blank line between top-level entries).
std::string openfoamDictionaryText(const io::Dictionary& d);
// One entry as OpenFOAM writes it at the top level ("key<pad>value;\n").
std::string openfoamEntryText(const io::Entry& e);

}  // namespace vela::utilities
