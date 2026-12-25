// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// solverInfo and residuals: linear-solver statistics per time step.
#include <algorithm>
#include <ostream>

#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

SolverInfo::SolverInfo(Host& host, std::string name, const io::Dictionary& dict, bool residualsOnly)
    : FunctionObject(host, std::move(name), dict), residualsOnly_(residualsOnly) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    writeResidualFields_ = dict.getOrDefault<bool>("writeResidualFields", false);
    // OpenFOAM keeps the selection in a hash set; VelaCFD writes the fields
    // in sorted (ASCII) order, which is what v1912 gives for (p U).
    std::sort(fields_.begin(), fields_.end());
    fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
}

// v1912 makes the residual fields at its first execute (after the first
// iteration), zero, for the selected scalar fields; the linear solves fill
// them from then on (vela/fv/fv_context.hpp, residualField).
void SolverInfo::execute() {
    if (!writeResidualFields_ || residualsInitialised_) return;
    residualsInitialised_ = true;
    fv::FieldRegistry& reg = host_.context().registry();
    if (!reg.firstIterationTracked()) {
        io::notices().ignored(dict_, "writeResidualFields",
                              "residual fields are made only by the incompressible SIMPLE solvers (and the "
                              "PIMPLE/PISO ones in v2412 cases); not written");
        return;
    }
    for (const std::string& f : fields_) {
        std::vector<std::string> names;
        if (vectorField(f)) {
            // v2412 makes one per solved component (solverInfo
            // initialiseResidualField: validComponents).
            if (io::esiVersion() < 2412 || io::foundationDialect())
                io::refuse("functionObjects", "functions/" + name_ + ": writeResidualFields for the vector field " + f);
            static const char* cmpt[] = {"x", "y", "z"};
            for (int d = 0; d < 3; ++d)
                if (host_.context().solveDirection(d)) names.push_back(f + cmpt[d]);
        } else if (scalarField(f)) {
            names.push_back(f);
        }
        for (const std::string& c : names) {
            const std::string r = "initialResidual:" + c;
            if (!reg.residualField(r)) {
                reg.addResidualField(r, static_cast<std::size_t>(host_.polyMesh().nCells));
                residualFields_.push_back(r);
            }
        }
    }
}

std::vector<io::FieldData> SolverInfo::writeData() const {
    std::vector<io::FieldData> out;
    fv::FieldRegistry& reg = host_.context().registry();
    std::vector<std::string> names = residualFields_;
    if (writeResidualFields_ && !residualsInitialised_ && reg.firstIterationTracked()) {
        // A write before this object's first execute (VelaCFD writes the
        // function-object fields first): v1912 has made them by then, zero.
        for (const std::string& f : fields_)
            if (scalarField(f)) names.push_back("initialResidual:" + f);
    }
    for (const std::string& r : names) {
        const std::vector<scalar>* v = reg.residualField(r);
        fv::volScalarField f(host_.context(), r, scalar(0), "zeroGradient");
        if (v) f.setInternal(*v);
        f.correctBoundaryConditions();
        out.push_back(solvers::toFieldData(f, io::DimensionSet{}, "zeroGradient"));
    }
    return out;
}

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
            // v2412 publishes the numbers as results (graphFunctionObject).
            namedResults_[c.fieldName + "_initial"] = {static_cast<double>(c.initialResidual)};
            namedResults_[c.fieldName + "_final"] = {static_cast<double>(c.finalResidual)};
            namedResults_[c.fieldName + "_iters"] = {static_cast<double>(c.nIterations)};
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
