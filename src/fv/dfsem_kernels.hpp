// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The face loop of turbulentDFSEMInlet (vela/fv/derived_patch_fields.hpp):
// each inlet face sums the velocity fluctuations of every eddy, in double
// precision. It runs on the device, compiled without fused multiply-adds,
// so the sums are bit for bit those of the host loop it replaces.

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

namespace vela::fv::dfsem {

// One eddy as the face loop reads it (eddy::uDash in OpenFOAM): its centre
// is position0 + x n, Rpg is stored by rows.
struct EddyData {
    double position0[3];
    double x;
    double sigma[3];
    double alpha[3];
    double Rpg[9];
    double c1;
};

// sum[3 i + k] = component k of the sum over the eddies, in their order,
// of uDash at face centre i (Cf: 3 doubles per face; n: the patch normal).
// v2412 (uPrime) also drops a point at |r| == 1.
void eddySums(label nFaces, const Array<double>& Cf, const double n[3], const Array<EddyData>& eddies,
              Array<double>& sum, bool v2412 = false);

}  // namespace vela::fv::dfsem
