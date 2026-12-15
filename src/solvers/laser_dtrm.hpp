// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The laserDTRM radiation model (laser_dtrm.cpp), built by Radiation::New.

#include <memory>
#include <ostream>

#include "vela/solvers/radiation.hpp"

namespace vela::solvers {

std::unique_ptr<Radiation> makeLaserDTRM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                                         thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict,
                                         long long solverFreq);

}  // namespace vela::solvers
