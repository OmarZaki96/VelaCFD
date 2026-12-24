// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// An advisory notice for steady (SIMPLE) runs that reach their end time
// without meeting `residualControl`. OpenFOAM accepts such runs silently;
// the fields written are then the state of an unfinished iteration, which
// can be far from the converged solution (v2412 comfortHotRoom with
// multicolour DILU: still on its way after 3000 iterations). The notice is
// printed once, at the end of the run, only when the case sets
// residualControl; it never counts as an error (-strict) and does not
// change the exit code.
#pragma once

#include <map>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::solvers {

class SteadyResidualHistory {
public:
    // After each iteration's convergence check: the initial residuals of
    // the fields that `rc` (the residualControl dictionary, may be null)
    // lists.
    void record(const io::Dictionary* rc, const std::map<std::string, scalar>& residuals);
    // At the end of a run that neither met residualControl nor was stopped
    // by a function object: the notice, if any field is above its target.
    // `where` names the dictionary, such as "system/fvSolution SIMPLE".
    void report(std::ostream& log, const std::string& where) const;

private:
    std::map<std::string, std::vector<double>> history_;
    std::map<std::string, double> target_;
};

}  // namespace vela::solvers
