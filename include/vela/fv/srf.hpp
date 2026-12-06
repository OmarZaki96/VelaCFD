// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The single rotating reference frame of SRFSimpleFoam and SRFPimpleFoam
// (OpenFOAM's SRFModel, constant/SRFProperties). The solver sets it before
// reading its fields, so that the SRFVelocity and SRFFreestreamVelocity
// boundary conditions can use it.
#pragma once

#include <string>

#include "vela/core/vector.hpp"

namespace vela::fv {

struct SrfFrame {
    Vec3 origin;
    Vec3 axis;   // unit
    Vec3 omega;  // axis * angular speed [rad/s]
    // Transient solver (SRFFreestreamVelocity rotates its free stream).
    bool transient = false;
};

// The frame of the running solver; null outside the SRF solvers.
const SrfFrame* srfFrame();
void setSrfFrame(const SrfFrame& frame);

// Reads <caseDir>/constant/SRFProperties (SRFModel rpm).
SrfFrame readSrfFrame(const std::string& caseDir);

// Velocity of the frame at x: omega ^ ((x - origin) - axis (axis.(x - origin)))
// (OpenFOAM SRFModel::velocity).
VELA_HD inline Vec3 srfVelocity(const Vec3& omega, const Vec3& origin, const Vec3& axis, const Vec3& x) {
    const Vec3 r = x - origin;
    return cross(omega, r - axis * dot(axis, r));
}

}  // namespace vela::fv
