// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela smapToFoam <file>`: OpenFOAM v1912's smapToFoam. Reads a STAR-CD
// SMAP data file into the fields of the start time. The file holds blocks
// of
//   CELL <name> ... <name>
//   <cell> <value> ... <value>      one row per cell, in cell order
//   0 <value> ... <value>           a dummy row
// (at most 10 names). Columns named SU (with the two after it: U's three
// components), P, T, DENS, TE, ED and VIS go into U, p, T, rho, k, epsilon
// and nuEff when that field file exists at the start time; other columns
// are skipped. The cell numbers of the rows are not checked (only the dummy
// row's must be 0). After each block the fields it set are written back,
// their patches evaluated from the new cell values as
// correctBoundaryConditions leaves them.
//
// Refused: coupled patches, more than 10 columns, controlDict libs.
#include "vela/utilities/smap_to_foam.hpp"

#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "smapToFoam";

// Whitespace-separated tokens of the file, classified as OpenFOAM's
// tokenizer would see them: numbers or words.
class SmapReader {
public:
    explicit SmapReader(std::istream& in) : in_(in) {}
    // False at the end of the file.
    bool next(std::string& tok) {
        if (!(in_ >> tok)) return false;
        return true;
    }
    static bool isNumber(const std::string& s, double* v = nullptr) {
        if (s.empty()) return false;
        const char c = s[0];
        if (!(std::isdigit(static_cast<unsigned char>(c)) || c == '-' || c == '+' || c == '.')) return false;
        char* end = nullptr;
        errno = 0;
        const double d = std::strtod(s.c_str(), &end);
        if (end != s.c_str() + s.size()) return false;
        if (v) *v = d;
        return true;
    }
    static bool isLabel(const std::string& s, long long* v) {
        char* end = nullptr;
        const long long l = std::strtoll(s.c_str(), &end, 10);
        if (s.empty() || end != s.c_str() + s.size()) return false;
        *v = l;
        return true;
    }
    double scalar() {
        std::string t;
        double v = 0;
        if (!next(t) || !isNumber(t, &v)) throw std::runtime_error("smapToFoam: expected a number, found '" + t + "'");
        return v;
    }
    long long label() {
        std::string t;
        long long v = 0;
        if (!next(t) || !isLabel(t, &v))
            throw std::runtime_error("smapToFoam: expected a cell number, found '" + t + "'");
        return v;
    }

private:
    std::istream& in_;
};

void fatal(const std::string& msg, int line) {
    std::cout.flush();
    std::cerr << "\n\n--> FOAM FATAL ERROR: \n"
              << msg << "\n\n    From function int main(int, char**)\n"
              << "    in file smapToFoam.C at line " << line << ".\n\nFOAM exiting\n\n";
}

}  // namespace

int runSmapToFoam(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::string smapName;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela smapToFoam [-case <dir>] <SMAP file>\n"
                             "Translate a STARCD SMAP data file into OpenFOAM field format.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("smapToFoam: unknown option " + s);
            } else if (smapName.empty()) {
                smapName = s;
            } else {
                throw std::runtime_error("smapToFoam: expected one SMAP file name");
            }
        }
        if (smapName.empty()) throw std::runtime_error("smapToFoam: missing the SMAP file name");

        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        refuseControlDictLibs(caseDir, kTool, c.parseOptions());
        std::cout << "Create time\n\n";

        // Fields present at the start time ("x.gz" counts as x).
        const fs::path timeDir = fs::path(caseDir) / start.name;
        std::map<std::string, bool> present;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(timeDir, ec)) {
            if (!e.is_regular_file(ec)) continue;
            std::string n = e.path().filename().string();
            if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0) n.erase(n.size() - 3);
            present[n] = true;
        }
        static const std::pair<const char*, const char*> mapping[] = {
            {"SU", "U"}, {"P", "p"}, {"T", "T"}, {"DENS", "rho"}, {"TE", "k"}, {"ED", "epsilon"}, {"VIS", "nuEff"}};
        std::map<std::string, std::string> nameMap;
        for (const auto& [star, foam] : mapping)
            if (present.count(foam)) nameMap[star] = foam;

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        std::ifstream file(fs::path(smapName).is_absolute() ? smapName : (fs::current_path() / smapName).string());
        if (!file) {
            fatal("Cannot open SMAP file \"" + fs::absolute(smapName).lexically_normal().string() + "\"", 83);
            return 1;
        }
        SmapReader r(file);
        const io::WriteOptions wo = c.control().writeOptions();
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        const std::size_t nC = static_cast<std::size_t>(mesh.nCells);

        std::string tok;
        while (r.next(tok)) {
            if (tok != "CELL" || SmapReader::isNumber(tok)) {
                fatal("Expected first CELL, found " + tok, 101);
                return 1;
            }
            std::vector<std::string> cols;
            std::string t;
            if (!r.next(t)) break;
            while (!SmapReader::isNumber(t)) {
                cols.push_back(t);
                if (!r.next(t)) throw std::runtime_error("smapToFoam: the file ends in a CELL line");
            }
            // t is cell 0's number (not checked).
            if (cols.size() > 10) io::refuse(kTool, "more than 10 columns in a CELL block (v1912 overruns its list)");
            const std::size_t nCols = cols.size();

            struct Target {
                std::string name, path;
                int nc;
                io::FieldData data;
                std::vector<double> values;
            };
            std::vector<std::unique_ptr<Target>> targets(nCols);
            for (std::size_t i = 0; i < nCols;) {
                const auto it = nameMap.find(cols[i]);
                if (it == nameMap.end()) {
                    ++i;
                    continue;
                }
                auto tg = std::make_unique<Target>();
                tg->name = it->second;
                tg->path = (timeDir / tg->name).string();
                tg->nc = cols[i] == "SU" ? 3 : 1;
                tg->data = io::readField(tg->path, &extras.patches, &sizes, mesh.nCells, c.parseOptions());
                const char* want = tg->nc == 3 ? "volVectorField" : "volScalarField";
                if (tg->data.className != want)
                    throw std::runtime_error("smapToFoam: " + tg->path + " is not a " + want);
                tg->values = tg->data.internalValues(nC);
                const std::size_t step = static_cast<std::size_t>(tg->nc);
                targets[i] = std::move(tg);
                i += step;
            }
            for (std::size_t cell = 0; cell < nC; ++cell) {
                if (cell > 0) (void)r.label();
                for (std::size_t i = 0; i < nCols;) {
                    if (Target* tg = targets[i].get()) {
                        for (int k = 0; k < tg->nc; ++k)
                            tg->values[cell * static_cast<std::size_t>(tg->nc) + static_cast<std::size_t>(k)] =
                                r.scalar();
                        i += static_cast<std::size_t>(tg->nc);
                    } else {
                        (void)r.scalar();
                        ++i;
                    }
                }
            }
            for (auto& tg : targets) {
                if (!tg) continue;
                tg->data.internal = tg->values;
                tg->data.internalUniform = false;
                rewritePatchesAsRead(tg->data, tg->values, tg->nc, mesh, wo, tg->path, kTool, tg->name);
                io::writeField(tg->path, tg->data, start.name, wo);
            }
            const long long dummy = r.label();
            if (dummy != 0) {
                fatal("Expected first SMAP dummy entry to be cell 0, found " + std::to_string(dummy), 214);
                return 1;
            }
            for (std::size_t i = 0; i < nCols; ++i) (void)r.scalar();
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela smapToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
