// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setsToZones`: OpenFOAM v1912's setsToZones utility, matched
// black-box. Every pointSet, faceSet and cellSet in <mesh>/polyMesh/sets
// becomes (or overwrites) the zone of the same name:
//  - the sets are visited in OpenFOAM's hash-table order (the directory
//    listing inserted into a 128-bucket table, then each kind filtered into
//    a table sized for all the sets), point sets first, then face sets,
//    then cell sets; zone labels are sorted;
//  - a face set takes its flip map from the cell set <set>SlaveCells
//    (flip when the slave cell is not the owner side), unless -noFlipMap;
//    those cell sets do not become cell zones;
//  - only the zone files of the kinds that had sets are written.
#include "vela/utilities/sets_to_zones.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "setsToZones";

bool isBackupName(const std::string& s) {
    if (s.empty()) return false;
    if (s.back() == '~') return true;
    const auto dot = s.rfind('.');
    if (dot == std::string::npos || dot == 0) return false;
    const std::string ext = s.substr(dot + 1);
    return ext == "bak" || ext == "BAK" || ext == "old" || ext == "save";
}

// OpenFOAM writes a word list on one line up to 10 entries, else one per line.
std::string foamWordList(const std::vector<std::string>& w) {
    std::string s;
    if (w.size() <= 10) {
        s = std::to_string(w.size()) + "(";
        for (std::size_t i = 0; i < w.size(); ++i) s += (i ? " " : "") + w[i];
        return s + ")";
    }
    s = "\n" + std::to_string(w.size()) + "\n(\n";
    for (const auto& x : w) s += x + "\n";
    return s + ")\n";
}

}  // namespace

int runSetsToZones(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    bool noFlipMap = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-noFlipMap") {
                noFlipMap = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setsToZones [-case <dir>] [-region <name>] [-noFlipMap]\n"
                             "Add point/face/cell zones from the point/face/cell sets of the same name\n"
                             "(constant/polyMesh/sets), as OpenFOAM's setsToZones does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela setsToZones -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        std::error_code ec;
        for (const auto& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(fs::path(caseDir) / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in a time directory (" + t.name + "/polyMesh)");
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const fs::path setsDir = fs::path(pmDir) / "sets";
        const std::string location = (fs::path("constant") / regionPath / "polyMesh").string();

        // IOobjectList: directory listing (readdir order) into a 128-bucket
        // table; files without a readable FoamFile header are left out.
        FoamHashOrder all(128);
        std::map<std::string, std::string> cls;
        if (fs::is_directory(setsDir, ec)) {
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file(ec)) continue;
                std::string name = e.path().filename().string();
                if (isBackupName(name)) continue;
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                std::string c;
                try {
                    c = fieldClass((setsDir / name).string());
                } catch (const std::exception&) {
                    continue;
                }
                if (c.empty()) continue;
                all.insert(name);
                cls[name] = c;
            }
        }
        const std::vector<std::string> names = all.keys();
        std::cout << "Searched : \"" << (fs::path("constant") / regionPath / "polyMesh" / "sets").string()
                  << "\"\nFound    : " << foamWordList(names) << "\n\n";
        auto ofClass = [&](const std::string& c) {
            FoamHashOrder h(names.size());
            for (const auto& n : names)
                if (cls[n] == c) h.insert(n);
            std::vector<std::string> k = h.keys();
            // (v2412 walks IOobjectList::csorted: by name.)
            if (!io::foundationDialect() && io::esiVersion() >= 2412) std::sort(k.begin(), k.end());
            return k;
        };
        auto sortedLabels = [&](const std::string& name) {
            std::vector<label> l = io::readSetLabels((setsDir / name).string());
            std::sort(l.begin(), l.end());
            l.erase(std::unique(l.begin(), l.end()), l.end());
            return l;
        };
        auto zoneFor = [](std::vector<io::Zone>& zones, const std::string& name, const char* type,
                          const char* kind) -> io::Zone& {
            auto it = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });
            if (it != zones.end()) {
                std::cout << "Overwriting contents of existing " << kind << " " << (it - zones.begin())
                          << " with that of set " << name << ".\n";
                return *it;
            }
            std::cout << "Adding set " << name << " as a " << kind << ".\n";
            io::Zone z;
            z.name = name;
            z.type = type;
            zones.push_back(std::move(z));
            return zones.back();
        };

        const std::vector<std::string> pointSets = ofClass("pointSet");
        for (const auto& n : pointSets) {
            std::vector<label> l = sortedLabels(n);
            io::Zone& z = zoneFor(extras.pointZones, n, "pointZone", "pointZone");
            z.labels = std::move(l);
        }

        const std::vector<std::string> faceSets = ofClass("faceSet");
        std::set<std::string> slaveCellSets;
        for (const auto& n : faceSets) {
            std::vector<label> l = sortedLabels(n);
            std::vector<bool> flip(l.size(), false);
            if (!noFlipMap) {
                const std::string setName = n + "SlaveCells";
                std::cout << "Trying to load cellSet " << setName << " to find out the slave side of the zone.\n"
                          << "If you do not care about the flipMap (i.e. do not use the sideness)\n"
                          << "use the -noFlipMap command line option.\n";
                if (!io::fileExists((setsDir / setName).string()))
                    throw std::runtime_error((setsDir / setName).string() + ": cellSet " + setName +
                                             " not found (needed for the flip map of faceSet " + n + ")");
                std::vector<char> in(static_cast<std::size_t>(mesh.nCells), 0);
                for (label c : io::readSetLabels((setsDir / setName).string()))
                    if (c >= 0 && c < mesh.nCells) in[static_cast<std::size_t>(c)] = 1;
                slaveCellSets.insert(setName);
                for (std::size_t k = 0; k < l.size(); ++k) {
                    const label f = l[k];
                    const bool own = in[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    if (f < mesh.nInternalFaces()) {
                        const bool nei = in[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                        if (own && !nei)
                            flip[k] = false;
                        else if (!own && nei)
                            flip[k] = true;
                        else
                            throw std::runtime_error("One of owner or neighbour of internal face " + std::to_string(f) +
                                                     " should be in cellSet " + setName +
                                                     " to be able to determine orientation.");
                    } else {
                        flip[k] = !own;
                    }
                }
            }
            io::Zone& z = zoneFor(extras.faceZones, n, "faceZone", "faceZone");
            z.labels = std::move(l);
            z.flipMap = std::move(flip);
        }

        bool anyCellZone = false;
        for (const auto& n : ofClass("cellSet")) {
            if (slaveCellSets.count(n)) continue;
            anyCellZone = true;
            std::vector<label> l = sortedLabels(n);
            io::Zone& z = zoneFor(extras.cellZones, n, "cellZone", "cellZone");
            z.labels = std::move(l);
        }

        std::cout << "Writing mesh.\n";
        if (!pointSets.empty())
            io::writeZones(extras.pointZones, (fs::path(pmDir) / "pointZones").string(), "regIOobject", "pointLabels",
                           wo, location);
        if (!faceSets.empty())
            io::writeZones(extras.faceZones, (fs::path(pmDir) / "faceZones").string(), "regIOobject", "faceLabels", wo,
                           location);
        if (anyCellZone)
            io::writeZones(extras.cellZones, (fs::path(pmDir) / "cellZones").string(), "regIOobject", "cellLabels", wo,
                           location);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setsToZones):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
