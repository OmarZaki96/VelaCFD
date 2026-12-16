// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's timeSelector (-time, -latestTime, -noZero, -withZero,
// -constant), as its utilities select time directories.
#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "vela/io/case.hpp"

namespace vela::utilities {

struct TimeOptions {
    std::string ranges;           // -time: "a", "a:b", ":b", "a:" separated by ' ', ',' or ';'
    bool time = false;            // -time given
    bool latest = false;          // -latestTime
    bool noZero = false;          // -noZero
    bool withZero = false;        // -withZero given
    bool withZeroOption = false;  // the utility has -withZero (0/ then needs it)
};

// The selected numeric time directories of `caseDir` (constant/ is never
// selected here), in time order. A single -time value selects the nearest
// time; ranges are inclusive. Unparsable ranges are reported on `info`
// ("Bad scalar-range while parsing: ...") and skipped.
std::vector<io::TimeDir> selectTimeDirs(const std::string& caseDir, const TimeOptions& o, std::ostream* info = nullptr);

// Foam::readDir(dir, FILE) in readdir order: hidden files, backups (~, .bak,
// .BAK, .old, .save) and names with quotes or white space left out, ".gz"
// dropped from names.
std::vector<std::string> foamReadDirFiles(const std::string& dir);
// Foam::readDir(dir, DIRECTORY) in readdir order.
std::vector<std::string> foamReadDirDirs(const std::string& dir);

// Time::readDict's warning when the controlDict asks for compressed binary
// files (OpenFOAM then writes them uncompressed).
void warnBinaryCompression(const std::string& caseDir, std::ostream& os);

}  // namespace vela::utilities
