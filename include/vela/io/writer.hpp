// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Low-level helpers for writing OpenFOAM-format files (ASCII or binary).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "vela/io/token.hpp"

namespace vela::io {

struct WriteOptions {
    bool binary = false;
    // Significant digits for ASCII scalars. 0 = shortest representation
    // that reads back bit-exactly. OpenFOAM's default writePrecision is 6.
    int precision = 0;
    // Write gzip-compressed files (name.gz), like writeCompression on.
    bool compress = false;
    // Least precision of a polyMesh points file: OpenFOAM writes points
    // with at least 10 digits from most utilities (blockMesh, createPatch,
    // decomposePar) but at writePrecision from subsetMesh.
    int pointsMinPrecision = 10;
    // OpenFOAM 14 writes mesh points at full precision (15 digits), except
    // where it writes them at the stream's precision (processor meshes).
    bool pointsFullPrecision14 = true;
    // Significant digits of scalars in polyMesh boundary entries (offsets,
    // transforms); 0 = an OpenFOAM stream's default 6.
    int boundaryPrecision = 0;
};

// "FoamFile { ... }" header with a short banner. `location` may be empty.
// The comment box that opens every file VelaCFD writes (seven lines in
// OpenFOAM 13/14 cases, as theirs).
std::string fileBanner();
std::string fileHeader(const std::string& className, const std::string& location, const std::string& object,
                       const WriteOptions& opts, const std::string& note = "");

// Closing comment line OpenFOAM tools write at the end of each file.
std::string fileFooter();

// True when VelaCFD was built with zlib, so compressed (*.gz) case files can
// be read and written.
bool compressionSupported();

// Write `content` to `path` (or `path.gz` when compress is set), removing a
// stale file of the other variant so readers never see two versions.
void writeFileContents(const std::string& path, const std::string& content, bool compress);

// Append a scalar in ASCII with the given precision (see WriteOptions).
// A sub-dictionary keyword starting with this character is written as
// OpenFOAM v1912's `os.writeKeyword(k) << dict << nl` (keyword padded to
// 16 columns, a blank line after the closing brace); the character itself
// is not written.
inline constexpr char kOldStyleDictMark = '\x01';

void appendScalar(std::string& out, double v, int precision);

// Lists in OpenFOAM layout "N\n(\n...\n)\n" (ASCII) or "N\n(<bytes>)" (binary).
// Scalars are written as 64-bit, labels as 32-bit (arch "label=32;scalar=64").
void appendLabelList(std::string& out, const std::int32_t* v, std::size_t n, const WriteOptions& opts);

// OpenFOAM 13 (foundationDialect) form of a list written alone in a file
// from `at` on: one more blank line before its long form "N\n(...)", and a
// binary list ends at its ")". No change in the v1912 dialect.
void foundationListGap(std::string& s, std::size_t at, bool binary);
// A labelIOList's whole body as OpenFOAM's UList::writeList lays it out in
// every dialect: "N{v}" for two or more equal values, short lists inline
// and ending at their bracket, a blank line before the long form.
void appendLabelIOList(std::string& out, const std::int32_t* v, std::size_t n, const WriteOptions& opts);
void appendScalarList(std::string& out, const double* v, std::size_t n, int nComponents, const WriteOptions& opts);

// Render a primitive entry's tokens. List<T> compounds are written in the
// requested format (binary blocks in binary files).
std::string renderTokens(const TokenList& tokens, const WriteOptions& opts);

class Dictionary;
// Write dictionary entries like Dictionary::write, but rendering compounds
// with renderTokens.
void writeDictionary(std::string& out, const Dictionary& dict, int indent, const WriteOptions& opts);

}  // namespace vela::io
