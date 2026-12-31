// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Pieces shared by the overset solvers (src/solvers/overset_pimple.cpp,
// src/solvers/over_buoyant.cpp, src/solvers/over_rho_pimple.cpp).
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/models/momentum_transport.hpp"

namespace vela::solvers::detail {

// cellMask (0 in hole cells) and interpolatedCells (0 in interpolated cells).
void oversetCellMask(label n, const label* types, scalar* mask, scalar* interp);
// localMin(cellMask) on the faces.
void oversetFaceMask(const fv::FvView v, const scalar* cellMask, scalar* faceMask);
// The overset object of a case: zoneID, the oversetInterpolation settings
// and the names never interpolated.
std::shared_ptr<fv::Overset> createCaseOverset(const io::Case& c, fv::FvContext& ctx, const std::string& startTime);
// The momentum transport model's fields and their old-time values.
void interpolateModelFields(const fv::Overset& ov, const models::IncompressibleMomentumTransport& turb, label n);
void refuseOversetTurbulence(const std::string& solver, const std::string& turbulenceType);
// cellTypes and zoneID, written as dynamicOversetFvMesh::writeObject does.
void writeOversetFields(const fv::FvContext& ctx, const fv::Overset& ov, std::vector<io::FieldData>& data);
// Whether interpolateFields reaches name_0 before name is overwritten
// (v1912 visits the registry in hash order: lookup3 bucket of 64).
bool oversetOldLevelInterpolated(const std::string& name);
// v2412 builds HbyA as a copy of U and assigns the (constrained) rAU*H to
// it, so U's own conditions take the assignment: inletOutlet keeps its
// inlet value where the flux enters, and a transform condition (symmetry,
// wedge, partialSlip, ...) evaluates itself from the new internal values,
// which removes the normal component. Non-assignable, empty and coupled
// patches are left as they are.
void assignHbyAThroughU(const fv::volVectorField& U, fv::volVectorField& HbyA);
// The start-up turbulence->validate() of a transient v2412 overset solver.
// v2412's oversetFvMeshBase loads the stencil without computing it (the
// cell types read, no donors) and createDynamicFvMesh does not update the
// mesh, so validate()'s nut.correctBoundaryConditions() interpolates
// nothing: the interpolated cells keep the model's own nut (Cmu k^2/epsilon)
// until the first mesh update, not the interpolated nut a restart reads.
// Steady overset solvers (createUpdatedDynamicFvMesh) and v1912 interpolate.
// Control: VELA_V2412_VALIDATE_INTERPOLATES=1.
template <class Validate>
void validateOnUnbuiltStencil(fv::FvContext& ctx, const std::shared_ptr<fv::Overset>& ov, Validate&& validate) {
    const bool skip = io::v2412Dialect() && ov && std::getenv("VELA_V2412_VALIDATE_INTERPOLATES") == nullptr;
    if (skip) ctx.setOverset(nullptr);
    validate();
    if (skip) ctx.setOverset(ov);
}

}  // namespace vela::solvers::detail
