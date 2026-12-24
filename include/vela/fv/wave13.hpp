// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// The case's OpenFOAM 13 wave superposition (constant/waveProperties), shared
// by the wave boundary conditions and fvModels, and its level-set values on
// patches.

#include <cstdint>
#include <vector>

#include "vela/fv/foundation_waves.hpp"
#include "vela/fv/fv_context.hpp"

namespace vela::fv::waves13 {

const WaveSuperposition& superposition(const FvContext& ctx);
// Liquid (liquid true) or gas fraction of each face of poly patch patchi.
std::vector<double> patchFraction(const FvContext& ctx, label patchi, double t, bool liquid);
// Level-set average of the gas and liquid velocities on each face.
std::vector<P3> patchVelocity(const FvContext& ctx, label patchi, double t);
// The liquid fraction of each cell and the level-set average of the gas and
// liquid velocities (OpenFOAM 13 waveForcing's alphaWaves and Uwaves).
std::vector<double> cellFraction(const FvContext& ctx, double t);
// The same for the given cells only (alpha[i], U[i] of cells[i]).
struct CellWaves {
    std::vector<double> alpha;
    std::vector<P3> U;
};
CellWaves cellWaves(const FvContext& ctx, double t, const std::vector<label>& cells);
// Changes whenever the wave geometry followed new mesh points.
std::uint64_t pointsGeneration(const FvContext& ctx);
std::vector<P3> cellVelocity(const FvContext& ctx, double t);

}  // namespace vela::fv::waves13
