// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamSetupCHT`: OpenFOAM 13's foamSetupCHT. constant/materialProperties
// names each region mesh with a solver and a material; for each region (in
// the file's order) the template files are copied:
//   templates/0/<solver>         -> 0/<region>
//   templates/constant/<solver>  -> constant/<region>
//   templates/materials/<mat>    -> constant/<region>
//   templates/system/<solver>    -> system/<region>
// then system/regionSolvers is written (no header), and with
// -nonConformalCouples a template system/createNonConformalCouplesDict
// coupling each solid region to the regions before it (stopping at the
// first pair of two non-solid regions, as OpenFOAM 13 does).
#include "vela/utilities/foam_setup_cht.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "foamSetupCHT";

// The solver modules with a thermo model (OpenFOAM 13's list).
const std::set<std::string> kSolvers = {
    "compressibleMultiphaseVoF", "compressibleVoF", "film",       "fluid", "isothermalFilm",    "isothermalFluid",
    "multicomponentFluid",       "multiphaseEuler", "shockFluid", "solid", "solidDisplacement", "XiFluid"};

// OpenFOAM's cpFiles: every regular file of src (none if src is missing)
// copied into dst, which is created.
void copyFiles(const fs::path& src, const fs::path& dst) {
    fs::create_directories(dst);
    std::error_code ec;
    if (!fs::is_directory(src, ec)) return;
    for (const auto& e : fs::directory_iterator(src)) {
        if (!e.is_regular_file()) continue;
        const std::string n = e.path().filename().string();
        // (OpenFOAM lists names without .gz and then copies the plain name)
        if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0)
            io::refuse(kTool, "compressed template file " + e.path().string());
        fs::copy_file(e.path(), dst / n, fs::copy_options::overwrite_existing);
    }
}

std::string padded(const std::string& k) { return k + std::string(k.size() < 15 ? 16 - k.size() : 1, ' '); }

}  // namespace

int runFoamSetupCHT(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool couples = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-nonConformalCouples") {
                couples = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamSetupCHT [-case <dir>] [-nonConformalCouples]\n"
                             "Set up a multi-region case from template files, as OpenFOAM 13's\n"
                             "foamSetupCHT does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela foamSetupCHT -help)");
            }
        }
        io::setFoundationDialect(true);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const fs::path root(caseDir);
        std::cout << "Create time\n\n";
        std::cout << "Reading material properties\n\n";
        const io::Dictionary props = io::readDictionary((root / "constant" / "materialProperties").string());
        const fs::path templates = root / "templates";

        struct Region {
            std::string name, solver, material;
        };
        std::vector<Region> regions;
        for (const io::Entry* e : props.entries()) {
            if (e->keyword() == "FoamFile") continue;
            if (!e->isDict()) io::refuse(kTool, "materialProperties entry " + e->keyword() + " is not a dictionary");
            Region r{e->keyword(), e->dict().get<std::string>("solver"), e->dict().get<std::string>("material")};
            std::error_code ec;
            if (!fs::is_directory(root / "constant" / r.name / "polyMesh", ec))
                io::refuse(kTool, "region " + r.name + " without constant/" + r.name + "/polyMesh");
            if (!kSolvers.count(r.solver)) io::refuse(kTool, "region " + r.name + ": unknown solver " + r.solver);
            if (!fs::is_directory(templates / "materials" / r.material, ec))
                io::refuse(kTool, "region " + r.name + ": no templates/materials/" + r.material);
            regions.push_back(std::move(r));
        }

        for (const Region& r : regions) {
            std::cout << "\nRegion " << r.name << ":\n\tCreating 0/" << r.name << " directory\n";
            copyFiles(templates / "0" / r.solver, root / "0" / r.name);
            std::cout << "\tCreating constant/" << r.name << " directory with " << r.material << " material\n";
            copyFiles(templates / "constant" / r.solver, root / "constant" / r.name);
            copyFiles(templates / "materials" / r.material, root / "constant" / r.name);
            std::cout << "\tCreating system/" << r.name << " directory\n";
            copyFiles(templates / "system" / r.solver, root / "system" / r.name);
        }

        std::cout << "\nWriting regionSolvers\n\n";
        {
            std::string text = "regionSolvers\n{\n";
            for (const Region& r : regions) text += "    " + padded(r.name) + r.solver + ";\n";
            text += "}\n";
            io::writeFileContents((root / "system" / "regionSolvers").string(), text, false);
        }

        if (couples) {
            std::string body = padded("fields") + "no;\n\nnonConformalCouples\n{\n";
            int n = 1;
            auto pair = [](const std::string& a, const std::string& b) { return "( " + a + " " + b + " )"; };
            for (std::size_t i = 0; i < regions.size(); ++i)
                for (std::size_t j = 0; j < regions.size(); ++j) {
                    const bool si = regions[i].solver == "solid", sj = regions[j].solver == "solid";
                    if (i <= j || (!si && !sj)) break;
                    std::string reg, pat;
                    if (si && sj) {
                        reg = pat = pair(regions[i].name, regions[j].name);
                    } else {
                        const std::string& solid = si ? regions[i].name : regions[j].name;
                        const std::string& fluid = si ? regions[j].name : regions[i].name;
                        reg = pair(solid, fluid);
                        pat = pair(solid, solid);
                    }
                    body += "    NCC" + std::to_string(n++) + "\n    {\n        " + padded("regions") + reg +
                            ";\n        " + padded("patches") + pat + ";\n    }\n";
                }
            body += "}\n";
            std::string text = io::fileHeader("dictionary", "system", "createNonConformalCouplesDict", wo);
            text += body + io::fileFooter();
            io::writeFileContents((root / "system" / "createNonConformalCouplesDict").string(), text, wo.compress);
            std::cout << "Writing createNonConformalCouplesDict\n\n";
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamSetupCHT):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
