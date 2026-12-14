// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Cold flow in an internal combustion engine (OpenFOAM v1912
// coldEngineFoam): psiThermo gas in a cylinder whose mesh follows the
// piston (constant/engineGeometry, vela/solvers/engine_motion.hpp). Per
// time step: the engine mesh moves (the flux is not made relative to the
// new mesh motion, as in v1912),
// the continuity equation, then PIMPLE outer iterations of momentum and,
// in each pressure corrector, the energy equation and XiEngineFoam's
// pressure equation (fvm::ddt(psi, p), flux(rho*HbyA), rhoUf). A summary of
// the mean pressure, temperature and turbulence intensity is written to
// logSummary.<start time>.dat each step.

#include <string>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class ColdEngineSolver : public CompressibleSolver {
public:
    ColdEngineSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void step();
};

}  // namespace vela::solvers
