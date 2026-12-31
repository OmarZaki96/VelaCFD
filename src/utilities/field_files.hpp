// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Field files of a time directory and the per-face list entries of their
// patches, shared by the utilities that split or subset a case's fields.
#pragma once

#include <array>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/token.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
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
// Set `key` to a nonuniform list: listText's text, or in a binary stream
// the list itself (binary data cannot pass through the text tokenizer).
void setListEntry(io::Dictionary& d, const std::string& key, const std::vector<double>& v, int nc, const char* type,
                  const io::WriteOptions& opts);

// Whether all nc-component tuples of v are equal.
bool allSame(const std::vector<double>& v, int nc);
// "uniform X" when all tuples are equal, else listText (as OpenFOAM writes).
std::string entryText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts);
// Sets a patch field entry from values: "uniform x" when every value is the
// same (and uniformOk), else a nonuniform list, as a binary compound when the
// case writes binary (list text in binary form can't be read back as text).
void setFieldEntry(io::Dictionary& d, const std::string& key, const std::vector<double>& v, int nc, const char* type,
                   const io::WriteOptions& opts, bool uniformOk = true);
// A Field entry as text a Dictionary can hold (setText): entryText, empty
// lists without their type ("nonuniform 0()", binary "nonuniform 0"), and
// in binary mode lists as ASCII at 17 digits (the writer renders the
// List<T> compound in binary, with the values unchanged).
// An empty field list entry ("nonuniform 0()"; OpenFOAM 13 keeps the type).
std::string emptyListText(const char* type, bool binary);
// OpenFOAM 13's object names of a time directory (Foam::readDir order;
// ".gz"/".orig" taken off) and, of those, a class's fields in the order
// IOobjectList::lookupClass lists them.
std::vector<std::string> foamHeadedFiles(const std::filesystem::path& dir);
std::vector<std::string> foamClassFieldOrder(const std::vector<std::string>& objects,
                                             const std::map<std::string, std::string>& files, const std::string& cls);
std::string dictFieldText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts);
// OpenFOAM 13's polyBoundaryMesh::groupPatchIndices warning for each patch
// whose name is also a patch group (a patch "wall" of type wall), printed
// at the mesh's first patch-group lookup (its first field read).
void patchGroupWarnings(const std::vector<io::PatchInfo>& patches);
// OpenFOAM 13's field objects of a time directory (IOobjectList): name ->
// (file, class); <name>.orig stands for a missing <name>.
std::map<std::string, std::pair<std::string, std::string>> foundationFields(const std::filesystem::path& dir);
// OpenFOAM 13's ReadFields lines: "Reading <class> <name>", volume, surface
// then point fields, each class in IOobjectList order; the first read warns
// of patch-group clashes.
void printFoundationFieldReads(const std::filesystem::path& dir, const std::vector<io::PatchInfo>& patches);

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

// Function1 entries of patch fields: the time they are evaluated at (the
// field's time; unset: evaluation refused), their v1912 writeData form
// (appended to `out`: the entry, then `<key>Coeffs` or a table's
// outOfBounds/interpolationScheme) and their value.
void setFunction1Time(double t);
// The tokens with every number as a scalar (written at the stream precision).
io::TokenList scalarTokensOf(const io::TokenList& t);
// `wo` (numbers at its precision) is needed for OpenFOAM v2412's forms.
void writeFunction1(const io::Dictionary& d, const std::string& key, int nc, io::Dictionary& out, const char* tool,
                    const std::string& where, const io::WriteOptions* wo = nullptr);
// OpenFOAM 13's form of a Function1 entry (writeEntry: a dictionary with
// its type, then the function's own entries) for constant, table,
// polynomial, zero and one, read inline or as a dictionary.
void writeFunction1Of13(const io::Dictionary& d, const std::string& key, int nc, io::Dictionary& out,
                        const io::WriteOptions& wo, const char* tool, const std::string& where);
std::vector<double> evaluateFunction1(const io::Dictionary& d, const std::string& key, int nc, const char* tool,
                                      const std::string& where);

// A patch field as OpenFOAM writes it back when a utility reads and
// rewrites the field (probed type by type): defaulted entries filled in,
// entries reordered, `value` constructed where the file has none. `pi`: the
// cell values next to the patch faces; `size` faces; `tool` names the
// utility in refusals. `deltaCoeffs`: the patch's 1/|delta|; when given (the
// field as read on its own mesh), mixed patches are re-evaluated as
// OpenFOAM does on reading, else a mixed value in the file is kept.

void writtenForm(io::PatchFieldData& pd, const std::vector<double>& pi, int nc, label size, bool cyclicOwner,
                 const io::WriteOptions& wo, const std::string& where, const char* tool,
                 const std::string& fieldName = "", const std::vector<double>* deltaCoeffs = nullptr,
                 bool dictionaryOnly = false, bool reevaluate = true);
// (dictionaryOnly: the patch field is constructed from its dictionary and
// not mapped (setFields, createBaffles' patchFields): uniformFixedValue
// keeps a value it reads. reevaluate false: the values were already
// mapped (a second pass after a topology change): mixed is not evaluated
// again.)

// A patch field on a patch without faces as OpenFOAM writes it: every
// uniform/nonuniform entry (value too) an empty list.
void emptyPatchEntries(io::PatchFieldData& pd, int nc, const io::WriteOptions& wo);

// Refuses a non-empty top-level controlDict `libs` list: patch types from
// libraries are written in their own form.
// True if system/controlDict lists libraries (libs, not empty).
bool hasControlDictLibs(const std::string& caseDir, const io::ParseOptions& opts);
void refuseControlDictLibs(const std::string& caseDir, const char* tool, const io::ParseOptions& opts);

// Every patch of a vol field read from `path` and modified in its cells, in
// the form OpenFOAM writes it: patch values as constructing the field left
// them (from `original`, the cell values as read), empty patches as
// zero-length lists. Coupled patches are the caller's to refuse.
// The values patch field constructors compute when the file has none
// (flowRateInletVelocity, cyclicAMI on a zero stencil), set as value.
// `fvFaces`: patches whose finite volume faces are other poly faces
// (OpenFOAM 13 nonConformalMappedWall: their fvMesh/polyFaces, by patch;
// null for the others). Those patches are left to rewritePatchesAsRead.
void evaluateUnsetPatchValues(io::FieldData& f, const std::vector<double>& original, int nc, const PolyMesh& mesh,
                              const io::WriteOptions& wo, const std::string& path, const char* tool,
                              const char* onlyType = nullptr,
                              const std::vector<const std::vector<label>*>* fvFaces = nullptr);
// The controlDict `libs` names (read as text when the dictionary cannot be
// expanded).
std::vector<std::string> controlDictLibNames(const std::filesystem::path& root, const std::string& caseDir);
void rewritePatchesAsRead(io::FieldData& f, const std::vector<double>& original, int nc, const PolyMesh& mesh,
                          const io::WriteOptions& wo, const std::string& path, const char* tool,
                          const std::string& fieldName,
                          const std::vector<const std::vector<label>*>* fvFaces = nullptr);

// Patch field types of OpenFOAM's finiteVolume and meshTools libraries
// (the ones a utility knows without the case's `libs`).
const std::set<std::string>& finiteVolumeTypes();
// True when the controlDict loads libraries (`libs`): other patch types are
// then real classes instead of generic ones.
bool controlDictLibs(const std::filesystem::path& root, const std::string& caseDir);
// How OpenFOAM reads patch field type `type` of field class `cls` (e.g.
// volScalarField) in a utility linking finiteVolume, meshTools and
// genericPatchFields with the controlDict `libs` loaded: built in, defined
// by one of those libraries, generic, or unknown (an unlisted library).
// primitiveEntry::write (v2412): tokens separated by single spaces, as one word.
io::TokenList primitiveEntryText(const io::TokenList& t, const io::WriteOptions& wo);
// primitiveEntry::write of a generic patch field's entries (v2412): every
// entry but type, value and nonuniform lists as one space-separated word,
// sub-dictionaries likewise.
void spaceDictEntries(io::Dictionary& d, const io::WriteOptions& opts, bool top);
void spaceGenericEntries(io::PatchFieldData& pd, const io::WriteOptions& opts);
// genericPatchField (v1912 and ESI): its entries token-spaced, when the
// type is generic for the case's controlDict libraries.
void spaceIfGeneric(io::PatchFieldData& pd, const std::string& cls, const std::vector<std::string>& libNames,
                    const io::WriteOptions& opts);

enum class LibraryPatchType { builtIn, library, generic, unknown };
LibraryPatchType libraryPatchType(const std::string& cls, const std::string& type,
                                  const std::vector<std::string>& libs);
// True if the field class's patch field type is built in or defined by
// one of the libraries patch_field_types.inc knows (false: a type only a
// solver or another library defines, read as generic).
bool anyLibraryPatchType(const std::string& cls, const std::string& type);
// OpenFOAM v2412's libthermoTools patch field types (generic in utilities
// that do not load it).
bool thermoToolsPatchType(const std::string& type);

// A GeometricField value entry as OpenFOAM writes it at run time: "uniform
// X;" or "nonuniform List<T> " with the list on its own lines and ';' on the
// next ("nonuniform 0();" when empty). Ends with a new line.
std::string geometricValueText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& wo);
// File header as OpenFOAM writes it (arch line in binary headers only, after
// the class), ending with the divider and one blank line.
std::string foamFileHeader(const char* cls, const std::string& location, const std::string& name,
                           const io::WriteOptions& wo);
// File header of a GeometricField as OpenFOAM writes it at run time (arch
// in binary headers only), the dimensions entry and two blank lines.
std::string geometricFieldHeader(const char* cls, const std::string& time, const std::string& name, const char* dims,
                                 const io::WriteOptions& wo);

// The values of non-constraint patch q of a vol field as OpenFOAM holds
// them after reading it in a utility linking finiteVolume only (no generic
// patch fields): the file's value, owner cell values for zeroGradient, zero
// for noSlip, ... Refuses types it cannot decode. `cells`: internal values.
// `generic`: the utility links genericPatchFields (other types keep the
// value of their file, unless controlDict libs make them real).
// The values a symmetry, slip, symmetryPlane or wedge condition evaluates
// on construction (basicSymmetry (iF + transform(I - 2 nn, iF))/2 with
// nf = Sf/magSf, symmetryPlane with the patch's average face::unitNormal,
// wedge transform(faceT, iF)), op for op. cells holds nc values per cell;
// pts are the mesh points as read. False when t is none of those types.
bool transformConstraintValues(const std::string& t, int nc, const PolyMesh& mesh,
                               const std::vector<std::array<double, 3>>& pts, const Patch& mp,
                               const std::vector<double>& cells, std::vector<double>& out);

// A parallel cyclic patch's values as coupledFvPatchField::evaluate gives
// them on construction: w iF + (1 - w) nbr with cyclicFvPatch's weights
// (w = dni/(di + dni), d = nf & (Cf - Cn)). False for other patches, for
// rotational cyclics and when the neighbour patch cannot be found.
bool cyclicPatchValues(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<io::PatchInfo>& infos,
                       std::size_t q, int nc, const std::vector<double>& cells, std::vector<double>& out);

// fixedGradient's constructed values: iF + gradient/deltaCoeffs with
// deltaCoeffs = 1/mag(nf (nf & (Cf - Cn))) (gradient: nc values per face).
std::vector<double> fixedGradientValues(const PolyMesh& mesh, const MeshGeometry& g, const Patch& mp,
                                        const std::vector<double>& gradient, int nc, const std::vector<double>& cells);

std::vector<double> patchValueOnRead(const io::FieldData& f, std::size_t q, const Patch& mp,
                                     const std::vector<label>& owner, const std::vector<double>& cells, bool libs,
                                     const io::WriteOptions& wo, const std::string& where, const char* tool,
                                     bool generic = false);

// A volScalarField or volVectorField file as OpenFOAM v2412's readFields
// handler (setExprFields, setExprBoundaryFields) reads it: the cells'
// values and every patch's values as its condition constructs them
// (patchValueOnRead; slip and symmetry types transformed; with controlDict
// libs, atmBoundaryLayerInlet* with initABL false keep their value). False
// for files of other classes (not loaded); refuses what it cannot decode.
struct VolFieldValues {
    std::string cls;
    int nc = 1;
    std::array<double, 7> dims{};
    std::vector<double> cells;
    std::vector<std::vector<double>> patches;  // per patch (empty patches: none)
};
bool readVolFieldValues(const std::string& path, const PolyMesh& mesh, const std::vector<io::PatchInfo>& infos,
                        const std::vector<std::array<double, 3>>& pts, bool libs, const io::WriteOptions& wo,
                        const io::ParseOptions& po, const char* tool, VolFieldValues& out);

// Puts a file written by VelaCFD's writer in OpenFOAM's header layout: the
// arch line only in binary files, after the class.
void openfoamArchLine(const std::string& path, const io::WriteOptions& wo);

// A wordRes item of an option such as -fields or -patches: a word, or a
// quoted (POSIX extended) regular expression.
struct WordRe {
    std::string text;
    bool regex = false;
};
// "name", "(a \"b.*\")": the items of a wordRes option.
std::vector<WordRe> parseWordRes(const std::string& arg, const std::string& option, const char* tool);
// Whether a name matches an item (literal or whole-name regex).
bool matchesWordRes(const std::vector<WordRe>& pats, const std::string& name, const char* tool);

// The name of the mesh whose fields are being written (OpenFOAM's
// polyMesh name: "region0" for the default region), for written forms
// that default to their own mesh (v2412 mappedField sampleRegion). Empty
// when the tool does not say; such forms are then refused.
void setWrittenFormMeshName(const std::string& name);
const std::string& writtenFormMeshName();

// Iteration order of an OpenFOAM labelHashSet constructed with `requested`
// buckets and filled in `inserted` order (repeats ignored).
std::vector<label> labelHashSetOrder(const std::vector<label>& inserted, label requested);
// A cellSet file in <setsDir>/<name> (location constant/polyMesh/sets),
// labels as text in the given order; header and compression as `wo` says.
void writeCellSet(const std::filesystem::path& setsDir, const std::string& name, const std::vector<label>& keys,
                  const io::WriteOptions& wo, const std::string& location = "constant/polyMesh/sets");

// OpenFOAM's graph output (makeGraph: title and y name `name`, x name "x")
// in a controlDict graphFormat: raw (.xy), gnuplot (.gplt), xmgr (.agr) or
// jplot (.dat); rows setw(10) x, ' ', setw(10) y at `precision`.
struct GraphFormat {
    std::string format, ext;
    int precision = 6;
};
// The format named by the controlDict's graphFormat (default raw); refuses
// others for `tool`.
GraphFormat graphFormat(const std::string& format, int precision, const char* tool);
void writeGraph(const std::filesystem::path& dir, const std::string& name, const std::vector<double>& x,
                const std::vector<double>& y, const GraphFormat& g);

// "Overriding OptimisationSwitches according to controlDict" and its
// entries, as OpenFOAM's Time prints them after "Create time".
void printOptimisationSwitches(const io::ControlDict& control, const char* tool);

// OpenFOAM 13 with InfoSwitches/writeOptionalEntries: the "Default:" lines
// Time prints for the controlDict entries it defaults (after "Create time").
void printTimeDefaults(const std::string& caseDir);

// IOobject::readHeader on a file of a time directory: true if it starts
// with a FoamFile header, else prints OpenFOAM's warning (location: the
// time name) and returns false.
bool checkHeader(const char* tool, const std::filesystem::path& file, const std::string& location,
                 const std::string& name);

// fileName::isBackup and a name OpenFOAM's readDir accepts.
bool isBackup(const std::string& s);
bool validFileName(const std::string& s);
// The header warnings of OpenFOAM's IOobjectList for a time directory.
void warnFilesWithoutHeader(const char* tool, const std::filesystem::path& dir, const std::string& location);

// The time OpenFOAM's Time starts at: startFrom firstTime/latestTime ->
// that time directory (0 when there is none, whatever startTime says);
// startTime -> the startTime value, whether or not its directory exists.
struct StartTime {
    std::string name;
    double value = 0;
};
StartTime startTimeOf(const io::ControlDict& control, const std::string& caseDir);

// The absolute path OpenFOAM names a file by (from $PWD, like its cwd()).
std::string absolutePath(const std::filesystem::path& p);

// Point patch fields as pointPatchField::New builds them on `mesh` (the
// mesh the field was read on): constraint patches take their own type,
// each type in its written form (value lists per patch point, in order of
// first use over the patch faces), uniformFixedValue (fvMotionSolvers)
// evaluated where OpenFOAM does (also on the internal points).
void pointPatchWrittenForms(io::FieldData& f, const std::string& cls, const PolyMesh& mesh,
                            const std::vector<std::string>& libNames, double t, const io::WriteOptions& wo,
                            const std::string& path, const char* tool);

// lumpedPointDisplacementPointPatchVectorField::write on the patch's entries
// as read (its value entry kept where it is written): v1912 type and value;
// v2412 also controllers (when given) and, on the owner patch (the first
// one written, which makes the movement object), dataWritten.
void lumpedPointWrittenForm(io::PatchFieldData& pd, bool owner, const std::string& where, const io::WriteOptions& wo,
                            const char* tool);

// v2412: true when the point field has a lumpedPointDisplacement patch
// (writing it makes the mesh's lumpedPointMovement object).
bool makesLumpedPointMovement(const io::FieldData& f);

// v2412 lumpedPointMovement construction log on the master (once per
// mesh): externalFileCoupler::readDict's "initialize" lines, from the case's
// system/lumpedPointMovement (a processor directory reads its parent's).
void printLumpedPointMovement(const std::filesystem::path& caseDir, const char* tool);

// The entries of OpenFOAM v2412's pointMesh/boundary for the mesh's patches
// (each "    name\n    {...}\n"): facePointPatch's type for the polyPatch
// type, physicalType and inGroups. Other patch types are refused.
std::string pointBoundaryPatchEntries(const PolyMesh& out, const io::MeshExtras& extras,
                                      const std::vector<std::string>& libs, const char* tool);

}  // namespace vela::utilities
