// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// solverInfo and residuals: linear-solver statistics per time step.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <ostream>
#include <regex>

#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::functionObjects {

SolverInfo::SolverInfo(Host& host, std::string name, const io::Dictionary& dict, bool residualsOnly)
    : FunctionObject(host, std::move(name), dict), residualsOnly_(residualsOnly) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    userFields_ = fields_;
    writeResidualFields_ = dict.getOrDefault<bool>("writeResidualFields", false);
    // The Foundation's residuals keeps the list as given. OpenFOAM v1912
    // keeps the selection in a hash set; VelaCFD writes the fields in sorted
    // (ASCII) order, which is what v1912 gives for (p U).
    foundation_ = residualsOnly_ && io::foundationDialect();
    if (!foundation_) {
        std::sort(fields_.begin(), fields_.end());
        fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
    }
}

// v1912 makes the residual fields at its first execute (after the first
// iteration), zero, for the selected scalar fields; the linear solves fill
// them from then on (vela/fv/fv_context.hpp, residualField).
void SolverInfo::execute() {
    if (rowsAtExecute()) writeRow();
    initialiseResiduals();
}

void SolverInfo::initialiseResiduals() {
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
            // v2006 onwards make one per solved component (solverInfo
            // initialiseResidualField: validComponents).
            if (!io::esiSince(2006))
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

double SolverInfo::storedDigits(double x) const {
    if (foundation_) return x;
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*g", std::max(1, host_.caseRef().control().writePrecision), x);
    return std::strtod(buf, nullptr);
}

// OpenFOAM v1912 and every ESI release write the table row at every
// execution; OpenFOAM 13 at the write times.
bool SolverInfo::rowsAtExecute() const { return !io::foundationDialect(); }

void SolverInfo::write() {
    if (!rowsAtExecute()) writeRow();
}

void SolverInfo::writeRow() {
    const auto& perf = host_.solverPerformance();
    DatFile& f = file(residualsOnly_ ? "residuals" : "solverInfo");
    if (foundation_) {
        // A column per solved component of every listed field that exists
        // (vectors: the directions the mesh solves), N/A where the field
        // was not solved in this step (and in the start-time row).
        if (!headerWritten_) {
            std::vector<std::string> cols;
            for (const std::string& name : fields_) {
                std::vector<std::string> c;
                if (scalarField(name)) {
                    c.push_back(name);
                } else if (vectorField(name)) {
                    for (int d = 0; d < 3; ++d)
                        if (host_.context().solveDirection(d)) c.push_back(name + "xyz"[d]);
                } else if (const fv::FieldRegistry& reg = host_.context().registry();
                           reg.symmTensorField(name) || reg.tensorField(name)) {
                    // fvMesh::validComponents: the outer product of the
                    // solution directions (+1 solved, -1 not): a tensor
                    // component is valid where both or neither of its
                    // directions are solved (2-D: zz stays, xz/yz go).
                    static const char* xyz = "xyz";
                    const bool symm = reg.symmTensorField(name) != nullptr;
                    for (int i = 0; i < 3; ++i)
                        for (int j = symm ? i : 0; j < 3; ++j)
                            if (host_.context().solveDirection(i) == host_.context().solveDirection(j))
                                c.push_back(name + xyz[i] + xyz[j]);
                } else if (auto it = perf.find(name); it != perf.end() && !it->second.empty()) {
                    for (const auto& r : it->second.front()) c.push_back(r.fieldName);
                }
                cols.insert(cols.end(), c.begin(), c.end());
                columnNames_.push_back(std::move(c));
            }
            f.header("Residuals");
            f.columns(cols);
            headerWritten_ = true;
        }
        f.time(host_.timeName());
        for (std::size_t i = 0; i < fields_.size(); ++i) {
            const std::vector<std::string>& c = columnNames_[i];
            auto it = perf.find(fields_[i]);
            for (const std::string& col : c) {
                const linalg::SolverPerformance* r = nullptr;
                if (it != perf.end() && !it->second.empty())
                    for (const auto& x : it->second.front())
                        if (x.fieldName == col || (c.size() == 1 && x.fieldName == fields_[i])) r = &x;
                if (!r) {
                    f.tabbed("N/A");
                    continue;
                }
                namedResults_[col + "_initial"] = {static_cast<double>(r->initialResidual)};
                f << r->initialResidual;
            }
        }
        f.endRow();
        return;
    }
    if (!headerWritten_) {
        // Columns from the fields solved in this (first) time step. A
        // pattern selects every solved field it matches, in sorted order
        // (OpenFOAM's solverFieldSelection against the solver performance
        // dictionary).
        // v1912 iterates the selection as a hash set (128 buckets, filled in
        // the listed order, each entry's matches in sorted order); ESI sorts
        // it from v2312 (fieldSelection::selectionNames).
        std::vector<std::string> selected;
        for (const auto& name : userFields_) {
            if (!isPattern(name)) {
                if (perf.count(name)) selected.push_back(name);
                continue;
            }
            const std::regex re(name);
            for (const auto& kv : perf)
                if (std::regex_match(kv.first, re)) selected.push_back(kv.first);
        }
        if (io::esiSince(2312)) {
            std::sort(selected.begin(), selected.end());
            selected.erase(std::unique(selected.begin(), selected.end()), selected.end());
        } else {
            utilities::FoamHashOrder order(128);
            for (const auto& n : selected) order.insert(n);
            selected = order.keys();
        }
        std::vector<std::string> cols;
        for (const auto& name : selected) {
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
            // OpenFOAM keeps the performance in the mesh's solver
            // performance dictionary, set through a text stream at the
            // controlDict writePrecision, so the numbers read back from it
            // carry that many significant digits.
            const double ri = storedDigits(static_cast<double>(c.initialResidual));
            const double rf = storedDigits(static_cast<double>(c.finalResidual));
            // v2412 publishes the numbers as results (graphFunctionObject).
            namedResults_[c.fieldName + "_initial"] = {ri};
            namedResults_[c.fieldName + "_final"] = {rf};
            namedResults_[c.fieldName + "_iters"] = {static_cast<double>(c.nIterations)};
            f << ri;
            if (!residualsOnly_) {
                f << rf;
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
