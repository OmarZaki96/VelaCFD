// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reading and writing OpenFOAM field files (0/U, 0.5/p, ...).
//
// This is a host-side, solver-agnostic representation: values are doubles,
// component-interleaved (vector i, component c at [i*nComponents + c]). The
// solver builds its device fields and boundary conditions from it.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::io {

// Boundary condition entry resolved for one mesh patch.
struct PatchFieldData {
    std::string name;  // mesh patch name
    std::string type;  // "fixedValue", "zeroGradient", ...
    Dictionary dict;   // the full entry (type, value, inletValue, ...)
    bool hasValue = false;
    bool valueUniform = true;
    std::vector<double> value;  // from the "value" entry; 1 tuple if uniform
    // Write the dict's "value" entry where it stands instead of `value` at
    // the end (patch types that write entries after their value).
    bool valueInPlace = false;
    // Written right after `type` (OpenFOAM 13 codedFixedValue: the
    // fixedValue part first, then the code entries).
    bool valueAfterType = false;
    // Write `type` where dict holds it (epsilonWallFunction writes
    // lowReCorrection first), not as the first entry.
    bool typeInPlace = false;
    // Entries written after the value (OpenFOAM 13 Prgh* conditions write
    // their rho again there).
    Dictionary trailing;
    // Field-valued entries written after the dict's entries and before the
    // value (a mixed condition's refValue, refGradient, valueFraction set by
    // the solver), each as "uniform x" or "nonuniform List<T> N(...)".
    std::vector<std::pair<std::string, std::vector<double>>> fieldEntries;
};

struct FieldData {
    std::string name;       // object name, e.g. "U"
    std::string className;  // "volScalarField", "volVectorField", "surfaceScalarField", ...
    int nComponents = 1;
    DimensionSet dimensions;
    bool internalUniform = true;
    std::vector<double> internal;  // 1 tuple if uniform, else one per cell (or face)
    // Raw boundaryField dictionary as written in the file.
    Dictionary boundaryField;
    // One entry per mesh patch (filled when the mesh patches are known).
    std::vector<PatchFieldData> patches;
    // Other top-level entries, preserved on write ("referenceLevel" is
    // applied to the values when read, as OpenFOAM does, and dropped).
    Dictionary extra;
    // Entries computed when the field is read, by patch name, that are not
    // written back (OpenFOAM 14's atmospheric boundary layer conditions:
    // the profile they relax to, the layer's wall-function coefficients).
    Dictionary computed;

    // Internal values expanded to n tuples (uniform values replicated).
    std::vector<double> internalValues(std::size_t n) const;
    // Patch "value" expanded to the patch size (empty if there is none).
    std::vector<double> patchValues(std::size_t patchIndex, std::size_t size) const;
    const PatchFieldData* findPatch(const std::string& name) const;
};

// Whether two fields hold the same values: the internal field over n cells
// and the `value` of each patch both give (patch types are not compared).
bool sameValues(const FieldData& a, const FieldData& b, std::size_t n);

// Number of components for a field class ("volVectorField" -> 3), or 0 if
// the class is not a recognised geometric field.
int fieldComponents(const std::string& className);

// OpenFOAM 14's internalField given as a dictionary (a field function:
// `type zonal`, ...): fills `values` (nComp per cell, or per face of
// `patch` when it is not empty: a functionalFixedValue patch's value) for
// the field file `path` from the specification `spec`. Registered by the
// code that can build zones on the case mesh; without one readField
// refuses such fields.
using InternalFieldFunction = std::function<void(const std::string& path, const Dictionary& spec, int nComp,
                                                 const std::string& patch, std::vector<double>& values)>;
void setInternalFieldFunction(InternalFieldFunction f);

// Solvers (not utilities, which OpenFOAM lets copy any field) stop on a
// field whose dimensions are not those that every OpenFOAM solver gives it:
// U, p, p_rgh, k, epsilon, omega, nut, nuTilda.
void setSolverDimensionChecks(bool on);
void checkWellKnownDimensions(const FieldData& f, const std::string& where);

// Read a field file. If `patches` is given, boundary entries are resolved
// for every mesh patch in the same order (exact name, then patch groups /
// constraint type, then regex keys) and checked against `patchSizes`
// (when non-empty). `nValues` (cells or faces), if non-negative, is checked
// against a nonuniform internalField.
FieldData readField(const std::string& path, const std::vector<PatchInfo>* patches = nullptr,
                    const std::vector<label>* patchSizes = nullptr, long long nValues = -1,
                    const ParseOptions& opts = {});

// Resolve the boundaryField entry for a patch; nullptr if none matches.
const Dictionary* findPatchEntry(const Dictionary& boundaryField, const PatchInfo& patch);

// Read a "uniform X" / "nonuniform List<T> ..." entry of a patch (e.g.
// "inletValue", "gradient", "refValue") expanded to `size` tuples. Throws if
// the entry is missing or has the wrong size.
std::vector<double> readPatchEntry(const Dictionary& patchDict, const std::string& key, int nComponents,
                                   std::size_t size);

// Same for a PatchFunction1 that does not change in time (OpenFOAM's
// ConstantField): "uniform X", "nonuniform List<T> ...", "constant X" or a
// bare value. Other PatchFunction1 types are refused.
std::vector<double> readPatchFunction1Constant(const Dictionary& patchDict, const std::string& key, int nComponents,
                                               std::size_t size);

// Write a field file. `location` is the time directory name, e.g. "0.5".
// When `patches` is non-empty it is written as the boundaryField (with each
// patch's dict, replacing "value" with the stored values); otherwise the raw
// boundaryField dictionary is written.
void writeField(const std::string& path, const FieldData& field, const std::string& location,
                const WriteOptions& opts = {});

}  // namespace vela::io
