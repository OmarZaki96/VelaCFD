// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Conversion between the host-side io::FieldData read from (or written to)
// an OpenFOAM time directory and the device-resident fv fields.

#include <string>

#include "vela/fv/vol_field.hpp"
#include "vela/io/field_io.hpp"

namespace vela::solvers {

// Builds a VolField with the boundary conditions of `data`. `data.patches`
// must be resolved for the mesh patches (io::Case::readField does this).
template <class T>
fv::VolField<T> makeVolField(const fv::FvContext& ctx, const io::FieldData& data);

// Decomposed restarts: the processor patches of `f` start with the values
// written, which differ from the cells across where the field's cells were
// changed after its last evaluation (bound(), fvConstraints). Not in v2412,
// which evaluates them when it reads the field.
template <class T>
void holdReadProcessorValues(fv::VolField<T>& f, const io::FieldData& data);

// OpenFOAM 13/14's MRFnoSlip walls start with the velocity written (the
// zone's Omega x r on a restart), which the turbulence model's first nut sees.
void keepReadRotatingWallValues(fv::volVectorField& U, const io::FieldData& data);

// FieldData for writing `field`, keeping the boundary entries of `original`
// (types, inletValue, ...) and replacing values with the current ones.
template <class T>
io::FieldData toFieldData(const fv::VolField<T>& field, const io::FieldData& original);

// Same for a field created by the solver (e.g. nut): every non-constraint
// patch is written with the given type and its values.
template <class T>
io::FieldData toFieldData(const fv::VolField<T>& field, const io::DimensionSet& dims,
                          const std::string& patchType = "calculated");

// Restart old-time levels (OpenFOAM's <name>_0 files, which v1912 reads
// whenever present and writes for fields that keep two old levels, as the
// backward scheme does). seedOldTime makes data0 the old level of `field`;
// toOldTimeFieldData is `written` (the field's own written data) with the
// old level's values, named <name>_0.
template <class T>
void seedOldTime(fv::VolField<T>& field, const io::FieldData& data0);
// The <name>_0 file as a field (written patch values kept as they are).
template <class T>
fv::VolField<T> makeOldTimeField(const fv::FvContext& ctx, const io::FieldData& data0);
template <class T>
io::FieldData toOldTimeFieldData(const fv::VolField<T>& field, const io::FieldData& written);
// ... with the given old level (cells, then boundary faces).
template <class T>
io::FieldData toOldTimeFieldData(const fv::VolField<T>& field, const io::FieldData& written,
                                 const Array<T>& oldInternal, const Array<T>& oldBoundary, bool ghostsHeld = false);

// Crank-Nicolson restart state (OpenFOAM's DDt0Field "ddt0(...)" files): a
// volume field with "calculated" patches from cell and boundary values (one
// per FvMesh boundary face; empty: the patch values are written as zero),
// and the cell and boundary values of such a file.
template <class T>
io::FieldData cellFieldData(const fv::FvContext& ctx, const std::string& name, const io::DimensionSet& dims,
                            const std::vector<T>& cells, const std::vector<T>& boundary);
template <class T>
void readCellFieldValues(const fv::FvContext& ctx, const io::FieldData& data, std::vector<T>& cells,
                         std::vector<T>& boundary);

// Face flux field (phi): read values from a surfaceScalarField file, and
// write them back with "calculated" patches.
fv::surfaceScalarField makeSurfaceField(const fv::FvContext& ctx, const io::FieldData& data);
io::FieldData toFieldData(const fv::surfaceScalarField& phi, const io::DimensionSet& dims);
// The face values (one per FvMesh face) of a surfaceVectorField file (e.g. a
// moving mesh's Uf); coupled faces take their patches' values.
std::vector<Vec3> readSurfaceVectorValues(const fv::FvContext& ctx, const io::FieldData& data);
// A face vector field (one value per face, e.g. Uf), written as a
// surfaceVectorField with "calculated" patches.
io::FieldData toFieldData(const fv::FvContext& ctx, const std::string& name, const Array<Vec3>& faceValues,
                          const io::DimensionSet& dims);

// After constrainPressure, which in OpenFOAM only sets the fixedFluxPressure
// gradients: updates the conditions that set their own values and the coupled
// patches. The others keep theirs until the pressure solve evaluates them,
// and those stale values enter grad(p) in the laplacian's non-orthogonal
// correction. Called on every processor (it exchanges the processor halo).
void correctBoundaryKeepingFixedFluxValues(fv::volScalarField& p);

// OpenFOAM's transform patches (symmetry, slip, wedge) evaluate themselves
// when a field is assigned to them (operator=, not ==): called after the
// cells and the other patches of p were assigned.
void evaluateTransformPatches(fv::volScalarField& p);

// OpenFOAM dimension sets used by the incompressible solvers.
io::DimensionSet dimensions(double mass, double length, double time);

}  // namespace vela::solvers
