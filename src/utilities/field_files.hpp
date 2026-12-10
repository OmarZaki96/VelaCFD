// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Field files of a time directory and the per-face list entries of their
// patches, shared by the utilities that split or subset a case's fields.
#pragma once

#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/token.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

enum class FieldKind { vol, surface, point, other };

// Class of a field file from its header ("" if it has none).
std::string fieldClass(const std::string& path);
FieldKind kindOf(const std::string& cls);
// Field files of a time directory: name -> class (gzipped names without .gz).
// `withOrig` also lists *.orig files (subsetMesh reads them as fields).
std::map<std::string, std::string> fieldsIn(const std::filesystem::path& dir, bool withOrig = false);
// Components of a "List<T>" token, 0 if not a scalar/vector/tensor list.
int listComponents(const io::Token& t);
const char* listType(int nc, const io::Token& t);
// "nonuniform List<T> N(...)" for v (nc components per entry).
std::string listText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts);

// Whether all nc-component tuples of v are equal.
bool allSame(const std::vector<double>& v, int nc);
// "uniform X" when all tuples are equal, else listText (as OpenFOAM writes).
std::string entryText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts);

// Patch entries other than `value` that are per-face lists.
struct ListEntry {
    std::string key;
    int nc;
    const char* type;
};
std::vector<ListEntry> listEntries(const io::Dictionary& d, const char* tool);

// Patch types OpenFOAM writes without a value entry.
const std::set<std::string>& noValuePatchTypes();

// Times of -time <ranges> / -latestTime / -noZero (all times but 0), else
// the controlDict start time if it exists.
std::vector<std::string> selectTimes(const std::string& caseDir, const io::ControlDict& control, bool latest,
                                     bool noZero, const std::string& ranges);

// OpenFOAM's timeSelector -time ranges: a single value picks the nearest
// time, ranges a:b are inclusive.
std::vector<io::TimeDir> selectTimeRanges(const std::vector<io::TimeDir>& times, const std::string& ranges);

// The constant of a "constant X" / "uniform X" / "X" entry (nc components),
// empty if it is anything else.
std::vector<double> constantOf(const io::TokenList& t, int nc);

// A patch field as OpenFOAM writes it back when a utility reads and
// rewrites the field (probed type by type): defaulted entries filled in,
// entries reordered, `value` constructed where the file has none. `pi`: the
// cell values next to the patch faces; `size` faces; `tool` names the
// utility in refusals. `deltaCoeffs`: the patch's 1/|delta|; when given (the
// field as read on its own mesh), mixed patches are re-evaluated as
// OpenFOAM does on reading, else a mixed value in the file is kept.
void writtenForm(io::PatchFieldData& pd, const std::vector<double>& pi, int nc, label size, bool cyclicOwner,
                 const io::WriteOptions& wo, const std::string& where, const char* tool,
                 const std::string& fieldName = "", const std::vector<double>* deltaCoeffs = nullptr);


// Refuses a non-empty top-level controlDict `libs` list: patch types from
// libraries are written in their own form.
void refuseControlDictLibs(const std::string& caseDir, const char* tool, const io::ParseOptions& opts);

// Every patch of a vol field read from `path` and modified in its cells, in
// the form OpenFOAM writes it: patch values as constructing the field left
// them (from `original`, the cell values as read), empty patches as
// zero-length lists. Coupled patches are the caller's to refuse.
void rewritePatchesAsRead(io::FieldData& f, const std::vector<double>& original, int nc, const PolyMesh& mesh,
                          const io::WriteOptions& wo, const std::string& path, const char* tool,
                          const std::string& fieldName);

}  // namespace vela::utilities
