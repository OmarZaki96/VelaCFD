// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// solverInfo and residuals: linear-solver statistics per time step.
#include <algorithm>
#include <ostream>

#include "types.hpp"
#include "vela/io/notices.hpp"

namespace vela::functionObjects {

SolverInfo::SolverInfo(Host& host, std::string name, const io::Dictionary& dict, bool residualsOnly)
    : FunctionObject(host, std::move(name), dict), residualsOnly_(residualsOnly) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    if (dict.getOrDefault<bool>("writeResidualFields", false)) {
        io::notices().ignored(dict, "writeResidualFields", "residual fields are not written");
    }
    // OpenFOAM keeps the selection in a hash set; VelaCFD writes the fields
    // in sorted (ASCII) order, which is what v1912 gives for (p U).
    std::sort(fields_.begin(), fields_.end());
    fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
}

void SolverInfo::execute() {}

void SolverInfo::write() {
    const auto& perf = host_.solverPerformance();
    DatFile& f = file(residualsOnly_ ? "residuals" : "solverInfo");
    if (!headerWritten_) {
        // Columns from the fields solved in this (first) time step.
        std::vector<std::string> cols;
        for (const auto& name : fields_) {
            auto it = perf.find(name);
            if (it == perf.end() || it->second.empty()) continue;
            columnFields_.push_back(name);
            const auto& first = it->second.front();
            const bool vector = first.size() > 1 || first.front().fieldName != name;
            if (!residualsOnly_) cols.push_back(name + "_solver");
            for (const auto& c : first) {
                if (residualsOnly_) {
                    cols.push_back(c.fieldName);
                } else {
                    cols.push_back(c.fieldName + "_initial");
                    cols.push_back(c.fieldName + "_final");
                    cols.push_back(c.fieldName + "_iters");
                }
            }
            if (!residualsOnly_) cols.push_back(name + "_converged");
            (void)vector;
        }
        f.header(residualsOnly_ ? "Residuals" : "Solver information");
        f.columns(cols);
        headerWritten_ = true;
    }
    f.time(host_.timeName());
    for (const auto& name : columnFields_) {
        auto it = perf.find(name);
        if (it == perf.end() || it->second.empty()) {
            f.word("N/A");
            continue;
        }
        const auto& first = it->second.front();
        const bool vector = first.size() > 1 || first.front().fieldName != name;
        if (!residualsOnly_) f.word(first.front().solverName);
        for (const auto& c : first) {
            f << c.initialResidual;
            if (!residualsOnly_) {
                f << c.finalResidual;
                f.os() << "\t" << c.nIterations;
            }
        }
        // OpenFOAM v1912 reports vector fields as not converged (the
        // segregated solve does not carry the flag over).
        if (!residualsOnly_) f.word(!vector && first.front().converged ? "true" : "false");
    }
    f.endRow();
}

}  // namespace vela::functionObjects
