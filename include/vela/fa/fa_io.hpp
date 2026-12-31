// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reading and writing finite-area fields (areaScalarField, areaVectorField,
// edgeScalarField) and v1912's volSurfaceMapping (area values copied onto
// the volume mesh's boundary faces), plus faSchemes/faSolution lookups.
#pragma once

#include <string>
#include <vector>

#include "vela/fa/fa_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fa {

// Path of an area field file: <time>/<name>, or v2412's
// <time>/finite-area/<name> when only that one exists.
std::string areaFieldPath(const std::string& dataDir, const std::string& time, const std::string& name);
// An area field file as read, with the area mesh's patches (any class).
io::FieldData readAreaFieldData(const std::string& path, const FaMesh& mesh);
// True when <time>/finite-area/ exists (v2412's layout of area fields).
bool areaFieldsInSubdir(const std::string& dataDir, const std::string& time);

// Reads <time>/<name> (or <time>/finite-area/<name>) as an area field on `mesh`.
template <class T>
AreaField<T> readAreaField(const std::string& dataDir, const std::string& time, const std::string& name,
                           const FaMesh& mesh, EdgeLookup lookup = {});

// The field as written by OpenFOAM (class area*Field).
template <class T>
io::FieldData areaFieldData(const AreaField<T>& f);

// An edge field as written by OpenFOAM (class edgeScalarField; every
// patch "calculated").
io::FieldData edgeFieldData(const FaMesh& mesh, const std::string& name, const io::DimensionSet& dims,
                            const std::vector<double>& values);

// Reads <time>/<name> as an edgeScalarField (nEdges values) when the file
// exists (READ_IF_PRESENT); false when it does not.
bool readEdgeScalarField(const std::string& dataDir, const std::string& time, const std::string& name,
                         const FaMesh& mesh, std::vector<double>& values);
// A volume field created as `mesh, dimensioned(Zero)` (calculated patches,
// constraint patches by type), its boundary values on the area faces set
// from `area` (volSurfaceMapping::mapToVolume).
template <class T>
io::FieldData volFieldFromArea(const PolyMesh& mesh, const FaMesh& fa, const std::string& name,
                               const io::DimensionSet& dims, const std::vector<T>& area);

// faSchemes entry text (section default when the term is missing).
std::string faScheme(const io::Dictionary& faSchemes, const std::string& section, const std::string& term);

// v2606's suffix hint of a finite-area region model's field names
// (`suffixing` in <coeffsName>, then in dict): "" without the entry or when
// false, "_<region>" when true or "default", else the word itself.
std::string suffixHint(const io::Dictionary& dict, const std::string& coeffsName, const std::string& region);
// faSolution solver controls for a field.
linalg::SolverControls faSolverControls(const io::Dictionary& faSolution, const std::string& field);
// A dimensionedScalar entry ("name [dims] value", "[dims] value" or "value").
double readDimensionedDouble(const io::Dictionary& dict, const std::string& key);

}  // namespace vela::fa
