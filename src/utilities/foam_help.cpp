// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamHelp`: OpenFOAM v1912's foamHelp, listing what VelaCFD
// supports instead of OpenFOAM's run-time tables, in the same layout:
//   foamHelp boundary -field <name>   "Available boundary conditions for
//                                     <type> field: <name>" and the boundary
//                                     condition types, sorted;
//   foamHelp boundary -constraint     the constraint patch types VelaCFD
//                                     supports, in v1912's order;
//   foamHelp functionObject           "Valid types include:" and the
//                                     function object types;
//   foamHelp solver                   the same for the applications.
// (OpenFOAM's functionObject and solver help reads Doxygen pages, which
// Ubuntu's package does not ship; -browse is not supported.) The field
// must be a vol field of the start time, as in v1912; -fixedValue is
// refused, because VelaCFD does not tabulate which conditions fix values.
#include "vela/utilities/foam_help.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;

void fatal(const std::string& msg, const std::string& where = "") {
    std::cout.flush();
    std::cerr << "\n\n--> FOAM FATAL ERROR: \n" << msg << "\n\n";
    std::cerr << where << "\n";
    std::cerr << "FOAM exiting\n\n";
}

void printSortableList(const std::vector<std::string>& names) {
    std::vector<std::string> s = names;
    std::sort(s.begin(), s.end());
    std::cout << "Valid types include:\n";
    if (s.size() <= 10 && !s.empty()) {
        // OpenFOAM writes short word lists on one line.
        std::cout << s.size() << "(";
        for (std::size_t i = 0; i < s.size(); ++i) std::cout << (i ? " " : "") << s[i];
        std::cout << ")\n";
        return;
    }
    std::cout << "\n" << s.size() << "\n(\n";
    for (const auto& n : s) std::cout << n << "\n";
    std::cout << ")\n";
}

// The type names of fv::supportedPatchFieldTypes(), whose entries may
// group names ("a, b (note)", "wall functions (x, y) as their base types").
std::vector<std::string> patchTypeNames() {
    std::vector<std::string> out;
    auto split = [&](const std::string& s) {
        std::size_t pos = 0;
        while (pos <= s.size()) {
            std::size_t e = s.find(", ", pos);
            if (e == std::string::npos) e = s.size();
            if (e > pos) out.push_back(s.substr(pos, e - pos));
            pos = e + 2;
        }
    };
    for (const std::string& item : fv::supportedPatchFieldTypes()) {
        const std::size_t open = item.find(" (");
        if (open == std::string::npos) {
            split(item);
        } else if (item.rfind("wall functions (", 0) == 0) {
            const std::size_t close = item.find(')', open);
            split(item.substr(open + 2, close - open - 2));
        } else {
            split(item.substr(0, open));
        }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

}  // namespace

int runFoamHelp(const std::vector<std::string>& argv, const std::vector<std::string>& applications) {
    try {
        if (argv.empty()) {
            fatal("No help utility has been supplied");
            return 1;
        }
        if (argv[0] == "-help" || argv[0] == "-h" || argv[0] == "--help") {
            std::cout << "Usage: vela foamHelp <boundary|functionObject|solver> [-case <dir>]\n"
                         "       boundary [-field <name>] [-constraint]\n"
                         "List what VelaCFD supports, in the layout of OpenFOAM's foamHelp: the boundary\n"
                         "conditions for a field, the constraint patch types, the function objects or the\n"
                         "applications.\n";
            return 0;
        }
        const std::string tool = argv[0];
        if (tool != "boundary" && tool != "functionObject" && tool != "solver") {
            fatal("Unknown helpType type " + tool +
                  "\n\nValid helpType types :\n\n3\n(\nboundary\nfunctionObject\nsolver\n)\n");
            return 1;
        }
        std::string caseDir = ".";
        std::optional<std::string> field;
        bool constraint = false, fixedValue = false;
        for (std::size_t i = 1; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-case" && more)
                caseDir = argv[++i];
            else if (tool == "boundary" && s == "-field" && more)
                field = argv[++i];
            else if (tool == "boundary" && s == "-constraint")
                constraint = true;
            else if (tool == "boundary" && s == "-fixedValue")
                fixedValue = true;
            else
                throw std::runtime_error("unknown option " + s + " (see vela foamHelp -help)");
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::ParseOptions casePo;
        casePo.caseDir = caseDir;
        const io::Dictionary controlDict =
            io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string(), casePo);
        std::cout << "Create time\n\n";
        if (const io::Dictionary* p = controlDict.findDict("profiling"); p && p->getOrDefault<bool>("active", true))
            std::cout << "profiling initialized\n";
        const io::TimeDir start = io::startTimeDir(caseDir, control);
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        if (tool == "boundary") {
            if (constraint) {
                // v1912's fvPatch::constraintTypes() in wordHashSet order;
                // VelaCFD lacks processorCyclic and nonuniformTransformCyclic.
                static const char* const order[] = {"cyclicAMI",
                                                    "cyclicSlip",
                                                    "wedge",
                                                    "processorCyclic",
                                                    "symmetry",
                                                    "processor",
                                                    "cyclicACMI",
                                                    "symmetryPlane",
                                                    "cyclic",
                                                    "empty",
                                                    "nonuniformTransformCyclic"};
                std::vector<std::string> supported = patchTypeNames();
                supported.push_back("processor");  // decomposed runs (vela -parallel)
                std::cout << "Constraint types:\n";
                for (const char* t : order)
                    if (std::find(supported.begin(), supported.end(), t) != supported.end())
                        std::cout << "    " << t << "\n";
                std::cout << "\n";
            } else if (field) {
                const fs::path file = fs::path(caseDir) / start.name / *field;
                std::string cls;
                std::error_code ec;
                if (fs::is_regular_file(file, ec) || fs::is_regular_file(file.string() + ".gz", ec)) {
                    try {
                        cls = fieldClass(file.string());
                    } catch (const std::exception&) {
                        cls.clear();
                    }
                }
                static const std::map<std::string, std::string> types{{"volScalarField", "scalar"},
                                                                      {"volVectorField", "vector"},
                                                                      {"volSphericalTensorField", "sphericalTensor"},
                                                                      {"volSymmTensorField", "symmTensor"},
                                                                      {"volTensorField", "tensor"}};
                const auto it = types.find(cls);
                if (it == types.end()) {
                    fatal(
                        "Unable to read field " + *field,
                        "    From function virtual void Foam::helpTypes::helpBoundary::execute(const "
                        "Foam::argList&, const Foam::fvMesh&)\n    in file helpBoundary/helpBoundary.C at line 147.\n");
                    return 1;
                }
                if (fixedValue)
                    throw std::runtime_error(
                        "-fixedValue is not supported: VelaCFD does not list which boundary "
                        "conditions fix the value");
                const std::vector<std::string> names = patchTypeNames();
                std::cout << "Available boundary conditions for " << it->second << " field: " << *field << "\n";
                for (const auto& n : names) std::cout << "    " << n << "\n";
                std::cout << "\n";
            } else if (fixedValue) {
                fatal("-field option must be specified when using the -fixedValue option");
                return 1;
            } else {
                printSortableList(patchTypeNames());
            }
        } else if (tool == "functionObject") {
            printSortableList(functionObjects::availableTypes());
        } else {
            printSortableList(applications);
        }
        std::cout << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "vela foamHelp: " << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::utilities
