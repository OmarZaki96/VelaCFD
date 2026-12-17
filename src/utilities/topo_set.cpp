// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela topoSet`: OpenFOAM v1912's topoSet utility (system/topoSetDict
// actions on cell, face and point sets and on cell, face and point zones),
// matched black-box:
//  - each action reads its set from constant/polyMesh/sets (or its zone
//    from the mesh) unless it is `new`, changes it and writes it back, so
//    later actions see earlier results;
//  - actions: new, add, subtract (delete), subset, invert, clear, remove,
//    list;
//  - zone sets (cellZoneSet, faceZoneSet, pointZoneSet) are written both as
//    a set file and as the zone in constant/polyMesh/<kind>Zones; their
//    sources are setToCellZone, setToFaceZone, setsToFaceZone (flip map from
//    a cell set), faceZoneToFaceZone and setToPointZone.
#include "vela/utilities/topo_set.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct SetType {
    SetKind kind;
    bool zone;
    const char* setClass;   // class of the set file
    const char* zoneType;   // cellZone / faceZone / pointZone
    const char* labelsKey;  // in the zones file
    const char* zonesFile;
};

SetType setType(const std::string& type, const std::string& where) {
    if (type == "cellSet") return {SetKind::cell, false, "cellSet", "cellZone", "cellLabels", "cellZones"};
    if (type == "faceSet") return {SetKind::face, false, "faceSet", "faceZone", "faceLabels", "faceZones"};
    if (type == "pointSet") return {SetKind::point, false, "pointSet", "pointZone", "pointLabels", "pointZones"};
    if (type == "cellZoneSet") return {SetKind::cell, true, "cellSet", "cellZone", "cellLabels", "cellZones"};
    if (type == "faceZoneSet") return {SetKind::face, true, "faceSet", "faceZone", "faceLabels", "faceZones"};
    if (type == "pointZoneSet") return {SetKind::point, true, "pointSet", "pointZone", "pointLabels", "pointZones"};
    throw std::runtime_error(where + ": unknown set type " + type +
                             " (cellSet, faceSet, pointSet, cellZoneSet, faceZoneSet or pointZoneSet)");
}

void writeSetFile(const fs::path& dir, const std::string& location, const char* cls, const std::string& name,
                  const std::vector<label>& labels, io::WriteOptions o) {
    o.binary = false;  // OpenFOAM writes set labels as text in binary cases too
    std::error_code ec;
    fs::create_directories(dir, ec);
    std::string s = io::fileHeader(cls, location, name, o);
    const std::size_t at = s.size();
    io::appendLabelList(s, labels.data(), labels.size(), o);
    // UList::writeList: a long list after a blank line, a short one ended
    // at its bracket.
    io::foundationListGap(s, at, false);
    if (labels.size() <= 10 && s.back() == '\n') s.pop_back();
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, false);
}

}  // namespace

int runTopoSet(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-constant" || s == "-noZero") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela topoSet [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "Apply the actions of system/topoSetDict to cell, face and point sets and zones,\n"
                             "as OpenFOAM's topoSet does.\n";
                return 0;
            } else if (s == "-time" || s == "-latestTime" || s == "-parallel" || s == "-noSync") {
                io::refuse("topoSet", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela topoSet -help)");
            }
        }
        if (dictPath.empty())
            dictPath = (fs::path(caseDir) / "system" / region / "topoSetDict").string();
        else if (fs::path(dictPath).is_relative()) {
            // OpenFOAM reads -dict <dir>/<name> of a region from
            // <dir>/<region>/<name> (the IOobject's instance, the region's
            // directory, the name).
            fs::path d = fs::path(caseDir) / dictPath;
            if (fs::is_directory(d)) d /= "topoSetDict";
            dictPath = (d.parent_path() / region / d.filename()).string();
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        std::string timeName = "constant";
        if (!io::listTimes(caseDir).empty()) timeName = io::startTimeDir(caseDir, control).name;
        const io::WriteOptions wo = control.writeOptions();
        const io::Dictionary dict = io::readDictionary(dictPath);

        // -region: constant/<region>/polyMesh, fields in <time>/<region>.
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        const std::string pmLocation = (fs::path("constant") / region / "polyMesh").generic_string();
        const std::string setsLocation = pmLocation + "/sets";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const MeshGeometry geo = computeGeometry(mesh);
        TopoContext ctx;
        ctx.mesh = &mesh;
        ctx.extras = &extras;
        ctx.geometry = &geo;
        ctx.polyMeshDir = pmDir;
        ctx.timeDir = (fs::path(caseDir) / timeName / region).string();
        const fs::path setsDir = fs::path(pmDir) / "sets";

        std::cout << "Time = " << timeName << "\n    mesh not changed.\n";
        const io::TokenList& toks = dict.lookupStream("actions");
        // The actions: a list of dictionaries.
        std::vector<io::Dictionary> actions;
        {
            std::size_t i = 0;
            if (i < toks.size() && toks[i].isLabel()) ++i;
            if (i >= toks.size() || !toks[i].isPunct('('))
                throw std::runtime_error(dictPath + ": actions must be a list of dictionaries");
            for (++i; i < toks.size() && !toks[i].isPunct(')');) {
                // (v2412 also reads a named dictionary, "heater { ... }".)
                if (toks[i].isWord() && i + 1 < toks.size() && toks[i + 1].isPunct('{')) ++i;
                if (!toks[i].isPunct('{')) throw std::runtime_error(dictPath + ": actions: expected '{'");
                std::string body;
                int depth = 0;
                for (; i < toks.size(); ++i) {
                    if (toks[i].isPunct('{') && depth++ == 0) continue;
                    if (toks[i].isPunct('}') && --depth == 0) break;
                    body += toks[i].toString() + " ";
                }
                ++i;
                actions.push_back(io::parseDictionary(body, dictPath + "/actions"));
            }
        }

        for (std::size_t a = 0; a < actions.size(); ++a) {
            const io::Dictionary& ad = actions[a];
            const std::string where = dictPath + "/actions[" + std::to_string(a) + "]";
            const std::string name = ad.get<std::string>("name");
            const std::string type = ad.get<std::string>("type");
            std::string action = ad.get<std::string>("action");
            if (action == "delete") action = "subtract";
            const SetType st = setType(type, where);
            const std::size_t n = static_cast<std::size_t>(st.kind == SetKind::cell   ? mesh.nCells
                                                           : st.kind == SetKind::face ? mesh.nFaces()
                                                                                      : mesh.nPoints());
            auto& zones = st.kind == SetKind::cell   ? extras.cellZones
                          : st.kind == SetKind::face ? extras.faceZones
                                                     : extras.pointZones;
            auto zoneIt = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });

            if (action == "remove") {
                std::cout << "    Removing set\n";
                std::error_code ec;
                if (fs::remove(setsDir / name, ec))
                    std::cout << "Removing file \"" << fs::absolute(setsDir / name).lexically_normal().string()
                              << "\"\n";
                if (st.zone && zoneIt != zones.end()) {
                    if (io::esiVersion() >= 2412)
                        std::cout << "Removing zone " << name << " at index " << (zoneIt - zones.begin()) << "\n";
                    zones.erase(zoneIt);
                    io::writeZones(zones, (fs::path(pmDir) / st.zonesFile).string(), "regIOobject", st.labelsKey, wo,
                                   pmLocation);
                }
                continue;
            }

            // Current contents (flip map for face zones).
            std::vector<char> in(n, 0), flip(n, 0);
            if (action != "new" && action != "clear") {
                if (st.zone && zoneIt != zones.end()) {
                    for (std::size_t k = 0; k < zoneIt->labels.size(); ++k) {
                        in[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
                        if (k < zoneIt->flipMap.size() && zoneIt->flipMap[k])
                            flip[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
                    }
                } else if (!st.zone && (io::fileExists((setsDir / name).string()) ||
                                        io::fileExists((setsDir / name).string() + ".gz"))) {
                    for (label l : io::readSetLabels((setsDir / name).string())) in[static_cast<std::size_t>(l)] = 1;
                } else {
                    throw std::runtime_error(where + ": " + type + " " + name + " does not exist (action " + action +
                                             ")");
                }
                std::cout << "Read set " << type << " " << name << (io::esiVersion() >= 2412 ? " size:" : " with size ")
                          << std::count(in.begin(), in.end(), 1) << "\n";
            } else {
                std::cout << "Created " << type << " " << name << "\n";
                if (action == "clear") std::cout << "    Clearing " << type << "\n";
            }

            if (action == "new" || action == "add" || action == "subtract" || action == "subset") {
                const std::string source = ad.get<std::string>("source");
                const io::Dictionary* srcDict = ad.findDict("sourceInfo");
                const io::Dictionary& sd = srcDict ? *srcDict : ad;
                std::cout << "    Applying source " << source << "\n";
                std::vector<char> sel(n, 0), selFlip(n, 0);
                if (st.zone) {
                    std::vector<std::string> warnings;
                    const std::vector<char> current = action == "new" ? std::vector<char>(n, 0) : in;
                    std::string line = applyZoneSource(source, sd, ctx, st.kind, action == "subtract", current, sel,
                                                       selFlip, &warnings);
                    if (io::esiVersion() >= 2412) line = esi2412Message(line);
                    std::cout << "    " << line << "\n";
                    for (const auto& w : warnings) std::cout << "--> VelaCFD Warning:\n    " << w << "\n";
                } else {
                    const SetKind sk = topoSourceKind(source);
                    if (sk != st.kind)
                        throw std::runtime_error(where + ": source " + source + " does not make a " + type);
                    std::string line = applyTopoSource(source, sd, ctx, sel);
                    if (action == "subtract") line = removingMessage(source, line);
                    if (io::esiVersion() >= 2412) line = esi2412Message(line);
                    for (std::size_t pos = 0; (pos = line.find('\n', pos)) != std::string::npos; pos += 5)
                        line.replace(pos, 1, "\n    ");
                    std::cout << "    " << line << "\n";
                }
                if (action == "new") std::fill(in.begin(), in.end(), 0);
                for (std::size_t i = 0; i < n; ++i) {
                    if (action == "subset") {
                        in[i] = in[i] && sel[i];
                    } else if (action == "subtract") {
                        if (sel[i]) in[i] = 0;
                        if (source == "planeToFaceZone") flip[i] = selFlip[i];  // re-oriented
                    } else if (sel[i]) {
                        if (!in[i]) flip[i] = selFlip[i];  // zone faces keep their orientation
                        in[i] = 1;
                    }
                }
            } else if (action == "invert") {
                std::cout << "    Inverting " << type << "\n";
                for (std::size_t i = 0; i < n; ++i) in[i] = !in[i];
            } else if (action == "clear") {
                std::fill(in.begin(), in.end(), 0);
            } else if (action == "list") {
            } else {
                throw std::runtime_error(where + ": unknown action " + action +
                                         " (new, add, subtract, subset, invert, clear, remove, list)");
            }

            std::vector<label> labels;
            std::vector<bool> flipMap;
            for (std::size_t i = 0; i < n; ++i) {
                if (!in[i]) continue;
                labels.push_back(static_cast<label>(i));
                flipMap.push_back(flip[i] != 0);
            }
            std::cout << "    " << type << " " << name << " now size " << labels.size() << "\n";
            writeSetFile(setsDir, setsLocation, st.setClass, name, labels, wo);
            if (st.zone) {
                io::Zone z;
                z.name = name;
                z.type = st.zoneType;
                z.labels = labels;
                if (st.kind == SetKind::face) z.flipMap = flipMap;
                if (zoneIt != zones.end())
                    *zoneIt = std::move(z);
                else
                    zones.push_back(std::move(z));
                io::writeZones(zones, (fs::path(pmDir) / st.zonesFile).string(), "regIOobject", st.labelsKey, wo,
                               pmLocation);
            }
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela topoSet):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
