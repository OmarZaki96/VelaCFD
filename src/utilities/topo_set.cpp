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

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/per_processor.hpp"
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

// The iteration order of a v2412 labelHashSet (topoSet::writeData writes
// the set as it iterates): identity hash, power-of-two capacity (at least
// 8), new keys at the head of their bucket, capacity doubled once the size
// passes 0.8 of it, rehashed bucket by bucket.
class LabelHashModel {
public:
    explicit LabelHashModel(label capacity = 0) { setCapacity(capacity); }
    // HashTable::reserve: room for n entries at load 0.5.
    void reserve(label n) {
        if (n > size_ && 2 * n > static_cast<label>(table_.size())) setCapacity(2 * n);
    }
    bool contains(label k) const {
        if (table_.empty()) return false;
        const auto& b = table_[bucket(k)];
        return std::find(b.begin(), b.end(), k) != b.end();
    }
    void insert(label k) {
        if (contains(k)) return;
        if (table_.empty()) setCapacity(128);  // v2412: an unsized table's first insert
        auto& b = table_[bucket(k)];
        b.insert(b.begin(), k);
        ++size_;
        if (static_cast<double>(size_) > 0.8 * static_cast<double>(table_.size()))
            setCapacity(2 * static_cast<label>(table_.size()));
    }
    void erase(label k) {
        if (table_.empty()) return;
        auto& b = table_[bucket(k)];
        auto it = std::find(b.begin(), b.end(), k);
        if (it == b.end()) return;
        b.erase(it);
        --size_;
    }
    void clear() {
        for (auto& b : table_) b.clear();
        size_ = 0;
    }
    std::vector<label> keys() const {
        std::vector<label> out;
        for (const auto& b : table_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    static std::size_t canonical(label n) {
        if (n < 1) return 0;
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    }
    void setCapacity(label n) {
        const std::size_t c = canonical(n);
        if (c == table_.size() || c == 0) return;
        std::vector<std::vector<label>> nt(c);
        for (const auto& b : table_)
            for (label k : b) {
                auto& to = nt[static_cast<std::size_t>(k) & (c - 1)];
                to.insert(to.begin(), k);
            }
        table_.swap(nt);
    }
    std::size_t bucket(label k) const { return static_cast<std::size_t>(k) & (table_.size() - 1); }
    std::vector<std::vector<label>> table_;
    label size_ = 0;
};

void writeSetFile(const fs::path& dir, const std::string& location, const char* cls, const std::string& name,
                  const std::vector<label>& labels, io::WriteOptions o) {
    // OpenFOAM writes set labels as text in binary cases too (v2412's
    // header says binary from v2006).
    const io::WriteOptions headerOpts = io::esiSince(2006) ? o : [&] {
        io::WriteOptions a = o;
        a.binary = false;
        return a;
    }();
    o.binary = false;
    std::error_code ec;
    fs::create_directories(dir, ec);
    std::string s = io::fileHeader(cls, location, name, headerOpts);
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 write the labelHashSet itself: one key and a space
        // per line, in table order.
        s += "\n" + std::to_string(labels.size()) + "\n(\n";
        for (label k : labels) s += std::to_string(k) + " \n";
        s += ")";
        s += io::fileFooter();
        io::writeFileContents((dir / name).string(), s, o.compress);
        return;
    }
    const std::size_t at = s.size();
    io::appendLabelList(s, labels.data(), labels.size(), o);
    // UList::writeList: a long list after a blank line, a short one ended
    // at its bracket.
    io::foundationListGap(s, at, false);
    if (labels.size() <= 10 && s.back() == '\n') s.pop_back();
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, o.compress);  // gzipped with writeCompression on
}

}  // namespace

// OR-synchronises a face or point set across the faces of cyclic patches
// (face i of a cyclic with face i of its neighbour). Point sets are only
// checked: a cyclic point whose partner is not in the set is refused.
static void syncCyclic(const PolyMesh& mesh, SetKind kind, std::vector<char>& in) {
    for (const Patch& a : mesh.patches) {
        if (a.size == 0 || (a.type != "cyclic" && a.type != "cyclicSlip")) continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& p) { return p.name == a.coupling.neighbourPatch; });
        if (it == mesh.patches.end() || it->size != a.size) continue;
        for (label i = 0; i < a.size; ++i) {
            const label fa = a.start + i, fb = it->start + i;
            if (kind == SetKind::face) {
                const char v = in[static_cast<std::size_t>(fa)] || in[static_cast<std::size_t>(fb)];
                in[static_cast<std::size_t>(fa)] = in[static_cast<std::size_t>(fb)] = v;
                continue;
            }
            const label na = mesh.faceSize(fa), nb = mesh.faceSize(fb);
            if (na != nb) io::refuse("topoSet", "point set across cyclic faces of different sizes");
            for (label j = 0; j < na; ++j) {
                const label pa = mesh.face(fa)[j], pb = mesh.face(fb)[(na - j) % na];
                if (in[static_cast<std::size_t>(pa)] != in[static_cast<std::size_t>(pb)])
                    io::refuse("topoSet", "point set with a point on cyclic patch " + a.name +
                                              " whose coupled point is not in the set (OpenFOAM synchronises it)");
            }
        }
    }
}

// haloToCell: grow (add) or shrink (subtract) the set by the cells on
// either side of its perimeter faces, `steps` times; new clears the set.
static void haloToCell(const PolyMesh& mesh, const io::Dictionary& dict, const std::string& action,
                       std::vector<char>& in) {
    const bool esi = io::esiVersion() >= 2412;
    label steps = dict.getOrDefault<label>("steps", 1);
    if (!esi) steps = std::max<label>(steps, 1);
    if (action == "new") {
        std::cout << "    action=new option is not available for haloToCell\n"
                     "    Cannot create new of halo (needs a starting set)\n";
        std::fill(in.begin(), in.end(), 0);
        return;
    }
    const bool add = action == "add";
    std::cout << (add ? "    Adding halo cells to the current set, using "
                      : "    Removing cells on the perimeter of current set, using ")
              << steps << " step ...\n";
    const label nInt = mesh.nInternalFaces();
    const label nFaces = mesh.nFaces();
    // Coupled partner of each boundary face (cyclic face i <-> face i of
    // the neighbour patch); other coupled patches are refused.
    std::vector<label> partner(static_cast<std::size_t>(nFaces - nInt), -1);
    for (const Patch& a : mesh.patches) {
        if (a.size == 0) continue;
        if (a.type == "cyclic" || a.type == "cyclicSlip") {
            const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                         [&](const Patch& q) { return q.name == a.coupling.neighbourPatch; });
            if (it == mesh.patches.end() || it->size != a.size)
                io::refuse("topoSet", "haloToCell across cyclic patch " + a.name);
            for (label i = 0; i < a.size; ++i) partner[static_cast<std::size_t>(a.start + i - nInt)] = it->start + i;
        } else if (a.type == "cyclicAMI" || a.type == "cyclicACMI" || a.type == "processor" ||
                   a.type == "processorCyclic" || a.type == "nonConformalCyclic") {
            io::refuse("topoSet", "haloToCell across " + a.type + " patch " + a.name);
        }
    }
    const std::size_t nCells = in.size();
    std::vector<char> current(in.begin(), in.end());
    std::vector<char> outside(static_cast<std::size_t>(nFaces)), updates(nCells);
    for (label step = 0; step < steps; ++step) {
        // Faces attached once to the set (both sides of a coupled face count).
        for (label f = 0; f < nFaces; ++f) {
            const bool o = current[static_cast<std::size_t>(mesh.owner[f])] != 0;
            bool other = false;
            if (f < nInt) {
                other = current[static_cast<std::size_t>(mesh.neighbour[f])] != 0;
            } else {
                const label q = partner[static_cast<std::size_t>(f - nInt)];
                if (q >= 0) other = current[static_cast<std::size_t>(mesh.owner[q])] != 0;
            }
            outside[static_cast<std::size_t>(f)] = o != other;
        }
        std::fill(updates.begin(), updates.end(), 0);
        for (label f = 0; f < nFaces; ++f) {
            if (!outside[static_cast<std::size_t>(f)]) continue;
            updates[static_cast<std::size_t>(mesh.owner[f])] = 1;
            if (f < nInt) updates[static_cast<std::size_t>(mesh.neighbour[f])] = 1;
        }
        std::size_t nCur = 0, nUp = 0;
        for (std::size_t c = 0; c < nCells; ++c) {
            if (add ? current[c] : !current[c]) updates[c] = 0;
            nCur += current[c] != 0;
            nUp += updates[c] != 0;
        }
        std::cout << (add ? "    Grow " : "    Shrink ") << nCur << " by " << nUp << "\n";
        for (std::size_t c = 0; c < nCells; ++c)
            if (updates[c]) current[c] = add ? 1 : 0;
        if (!esi && nUp == 0) break;
        for (std::size_t c = 0; c < nCells; ++c)
            if (updates[c]) in[c] = add ? 1 : 0;
    }
}

int runTopoSet(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    bool constantTime = false, latestTime = false;
    std::string timeArg;
    std::string dictArg;  // -dict as given (OpenFOAM 13 logs it)
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
                dictArg = dictPath;
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-constant") {
                constantTime = true;
            } else if (s == "-noZero") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela topoSet [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "Apply the actions of system/topoSetDict to cell, face and point sets and zones,\n"
                             "as OpenFOAM's topoSet does.\n";
                return 0;
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeArg = argv[++i];
            } else if (s == "-latestTime") {
                latestTime = true;
            } else if (s == "-time" || s == "-parallel" || s == "-noSync") {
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
        const bool esiLog = !io::foundationDialect();
        std::string timeName = "constant";
        if (esiLog) {
            // timeSelector::selectIfPresent: the run time (the start time,
            // with or without its directory); -constant selects constant
            // and every time, the actions repeated per time.
            if (constantTime && !io::listTimes(caseDir).empty())
                io::refuse("topoSet", "-constant on a case with time directories (the actions repeat per time)");
            if (!constantTime) timeName = startTimeOf(control, caseDir).name;
        } else if (!io::listTimes(caseDir).empty()) {
            timeName = io::startTimeDir(caseDir, control).name;
        }
        // -time <one time> / -latestTime: that time (a range would repeat
        // the actions per time).
        if (!timeArg.empty() || latestTime) {
            const std::vector<io::TimeDir> times = io::listTimes(caseDir);
            std::vector<io::TimeDir> sel;
            if (latestTime && !times.empty()) sel.push_back(times.back());
            if (!timeArg.empty()) {
                if (timeArg.find_first_of(",:() ") != std::string::npos)
                    io::refuse("topoSet", "-time with a range or list of times (the actions repeat per time)");
                sel = selectTimeRanges(times, timeArg);
            }
            if (sel.size() == 1) timeName = sel.front().name;
        }
        const io::WriteOptions wo = control.writeOptions();
        // Info numbers print at the controlDict writePrecision.
        setFormatNumberPrecision(wo.precision > 0 ? wo.precision : 6);
        const io::Dictionary dict = io::readDictionary(dictPath);

        // -region: constant/<region>/polyMesh, fields in <time>/<region>.
        // The mesh instance: the latest time up to this one holding
        // polyMesh/faces, else constant.
        const std::string pmDir = io::meshInstanceDir(caseDir, region, timeName == "constant" ? "" : timeName);
        const std::string pmLocation =
            (fs::path(io::meshInstanceName(caseDir, pmDir)) / region / "polyMesh").generic_string();
        const std::string setsLocation = pmLocation + "/sets";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const MeshGeometry geo = computeGeometry(mesh);
        TopoContext ctx;
        ctx.mesh = &mesh;
        ctx.extras = &extras;
        ctx.geometry = &geo;
        ctx.polyMeshDir = pmDir;
        ctx.caseName = perProcessorCaseName(caseDir);
        ctx.timeDir = (fs::path(caseDir) / timeName / region).string();
        const fs::path setsDir = fs::path(pmDir) / "sets";

        if (esiLog && io::esiVersion() >= 2412)
            for (const Patch& p : mesh.patches)
                if (p.type == "cyclicACMI" && p.size > 0)
                    io::refuse("topoSet",
                               "cyclicACMI patch " + p.name + " (v2412 logs the ACMI coverage when it reads the mesh)");
        if (esiLog) {
            std::cout << "Create time\n\n";
            printOptimisationSwitches(control, "topoSet");
            std::cout << "Create polyMesh " << (region.empty() ? std::string() : region + " ")
                      << "for time = " << timeName << "\n\n";
            // v1912 names the dictionary topoSetDict whatever -dict says.
            std::cout << "Reading "
                      << (io::esiVersion() >= 2412 ? fs::path(dictPath).filename().string()
                                                   : std::string("topoSetDict"))
                      << "\n\n";
        }
        if (!esiLog) {
            // OpenFOAM 13/14: the run time is the start time, directory or
            // not, printed with its unit.
            if (timeName == "constant") timeName = startTimeOf(control, caseDir).name;
            // OpenFOAM 13 and 14 warn first that topoSet is deprecated, and log
            // systemDictIO's path: the -dict text (plus topoSetDict when it
            // names a directory), else topoSetDict.
            std::string logged = "topoSetDict";
            if (!dictArg.empty()) {
                const fs::path given(dictArg);
                logged = fs::is_directory(given.is_absolute() ? given : fs::path(caseDir) / given)
                             ? (given / "topoSetDict").string()
                             : dictArg;
            }
            std::cout << io::foamWarningHead()
                      << "\ntopoSet has been superseded by createZones and is now deprecated.\n\n";
            std::cout << "Create time\n\nCreate mesh " << (region.empty() ? std::string() : region + " ")
                      << "for time = " << timeName << "\n\nReading \"" << logged
                      << "\"\n\nTime = " << timeName << "s\n    mesh not changed.\n";
        } else {
            std::cout << "Time = " << timeName << "\n    mesh not changed.\n";
        }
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
            // OpenFOAM 13/14 name it "delete" only: "subtract" fails there.
            if (action == "subtract" && io::foundationDialect())
                throw std::runtime_error(where + ": subtract not found in table.  Valid entries: clear invert remove "
                                                 "list subset new delete add (OpenFOAM 13/14 name it delete)");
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
            // v2412 writes a set in hash order: model the table (created
            // with 16384 buckets by new and clear).
            // (OpenFOAM 13/14: topoSet::New(..., 10000), also 16384 buckets.)
            const bool hashOrder = !st.zone && (io::foundationDialect() || io::esiSince(2006));
            LabelHashModel hash(16384);
            // The order a source inserts its labels in (ascending unless set).
            std::vector<label> sourceOrder;
            std::vector<label> zoneSetOrder;  // a zone set's file order (empty: sorted)
            if (action != "new" && action != "clear") {
                if (st.zone && zoneIt != zones.end()) {
                    for (std::size_t k = 0; k < zoneIt->labels.size(); ++k) {
                        in[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
                        if (k < zoneIt->flipMap.size() && zoneIt->flipMap[k])
                            flip[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
                    }
                } else if (!st.zone && (io::fileExists((setsDir / name).string()) ||
                                        io::fileExists((setsDir / name).string() + ".gz"))) {
                    const std::vector<label> read = io::readSetLabels((setsDir / name).string());
                    // HashTable::readTable: reserve(size), then insert in file order.
                    // (ESI v2006 to v2312 read into the default table of 128 and
                    // grow it only past 64 labels; from v2406 the table is new.)
                    const bool table128 = !io::foundationDialect() && !io::esiSince(2406);
                    hash = table128 ? LabelHashModel(128) : LabelHashModel();
                    hash.reserve(static_cast<label>(read.size()));
                    for (label l : read) {
                        in[static_cast<std::size_t>(l)] = 1;
                        hash.insert(l);
                    }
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

            if (action != "subset" && !st.zone && st.kind == SetKind::cell &&
                ad.getOrDefault<std::string>("source", "") == "haloToCell") {
                const io::Dictionary* srcDict = ad.findDict("sourceInfo");
                std::cout << "    Applying source haloToCell\n";
                haloToCell(mesh, srcDict ? *srcDict : ad, action, in);
            } else if (action == "new" || action == "add" || action == "subtract" || action == "subset") {
                const std::string source = ad.get<std::string>("source");
                const io::Dictionary* srcDict = ad.findDict("sourceInfo");
                const io::Dictionary& sd = srcDict ? *srcDict : ad;
                std::cout << "    Applying source " << source << "\n";
                std::vector<char> sel(n, 0), selFlip(n, 0);
                // Cell and point zone sets take the plain cell and point
                // sources too (cellZoneSet::sync takes the set's labels).
                if (st.zone && (isZoneSource(source) || st.kind == SetKind::face)) {
                    std::vector<std::string> warnings;
                    const std::vector<char> current = action == "new" ? std::vector<char>(n, 0) : in;
                    std::vector<label> walked;
                    std::string line = applyZoneSource(source, sd, ctx, st.kind, action == "subtract", current, sel,
                                                       selFlip, &warnings, &walked);
                    // v2412 faceZoneSet "new" setsToFaceZone: the set file
                    // lists the faces in the order the source added them
                    // (the faceSet's hash order); the zone stays sorted.
                    if (io::esiVersion() >= 2412 && !io::foundationDialect() && action == "new" &&
                        source == "setsToFaceZone")
                        zoneSetOrder = walked;
                    if (io::esiVersion() >= 2412) line = esi2412Message(line);
                    if (io::foundationDialect()) line = foundation13Message(line);
                    std::cout << "    " << line << "\n";
                    for (const auto& w : warnings) std::cout << "--> VelaCFD Warning:\n    " << w << "\n";
                } else {
                    const SetKind sk = topoSourceKind(source);
                    // OpenFOAM inserts a source's labels whatever their kind
                    // (a cell source on a faceSet adds cell labels).
                    std::string line;
                    if (sk != st.kind) {
                        if (st.zone) throw std::runtime_error(where + ": source " + source + " on a " + type);
                        const std::size_t ns = sk == SetKind::cell   ? static_cast<std::size_t>(mesh.nCells)
                                               : sk == SetKind::face ? static_cast<std::size_t>(mesh.nFaces())
                                                                     : static_cast<std::size_t>(mesh.nPoints());
                        std::vector<char> other(ns, 0);
                        line = applyTopoSource(source, sd, ctx, other);
                        for (std::size_t i = 0; i < ns; ++i) {
                            if (!other[i]) continue;
                            if (i >= n)
                                io::refuse("topoSet", where + ": source " + source + " label " + std::to_string(i) +
                                                          " beyond the " + type + " size");
                            sel[i] = 1;
                        }
                    } else {
                        line = applyTopoSource(source, sd, ctx, sel);
                    }
                    if (action == "subtract") line = removingMessage(source, line);
                    if (io::esiVersion() >= 2412) line = esi2412Message(line);
                    if (io::foundationDialect()) line = foundation13Message(line);
                    for (std::size_t pos = 0; (pos = line.find('\n', pos)) != std::string::npos; pos += 5)
                        line.replace(pos, 1, "\n    ");
                    std::cout << "    " << line << "\n";
                }
                std::cout << takeAfterMessage();
                // boundaryToCell adds the owner of each boundary face in turn.
                if (hashOrder && source == "boundaryToCell" && st.kind == SetKind::cell)
                    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
                        if (sel[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                            sourceOrder.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                if (hashOrder && action == "subset") {
                    // topoSet: clear, apply the source as new, retain the old.
                    hash.clear();
                    for (label l : sourceOrder) hash.insert(l);
                    for (std::size_t i = 0; i < n; ++i)
                        if (sel[i]) hash.insert(static_cast<label>(i));
                    sourceOrder.clear();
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
                // faceSet::sync / pointSet::sync: a face or point joins the
                // set when its cyclic partner is in it.
                if (!st.zone && st.kind != SetKind::cell) syncCyclic(mesh, st.kind, in);
            } else if (action == "invert") {
                std::cout << "    Inverting " << type << "\n";
                // topoSet::invert: the table is moved out, then reserve(max(64, n - size)).
                hash = LabelHashModel();
                hash.reserve(std::max<label>(
                    64, static_cast<label>(n - static_cast<std::size_t>(std::count(in.begin(), in.end(), 1)))));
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
            if (hashOrder) {
                // Bring the table to the set: erase what left, insert what
                // joined (in the source's order).
                for (label l : hash.keys())
                    if (!in[static_cast<std::size_t>(l)]) hash.erase(l);
                for (label l : sourceOrder)
                    if (in[static_cast<std::size_t>(l)]) hash.insert(l);
                for (label l : labels) hash.insert(l);
                // OpenFOAM 13/14 pointSet::sync (after new, add and delete)
                // moves the points into a new table sized to the set,
                // inserted in point order.
                if (io::foundationDialect() && st.kind == SetKind::point &&
                    (action == "new" || action == "add" || action == "subtract")) {
                    hash = LabelHashModel(static_cast<label>(labels.size()));
                    for (label l : labels) hash.insert(l);
                }
                writeSetFile(setsDir, setsLocation, st.setClass, name, hash.keys(), wo);
            } else if (!zoneSetOrder.empty()) {
                std::vector<label> ordered;
                for (label l : zoneSetOrder)
                    if (in[static_cast<std::size_t>(l)]) ordered.push_back(l);
                writeSetFile(setsDir, setsLocation, st.setClass, name, ordered, wo);
            } else if (st.zone && io::esiSince(2006) && !labels.empty()) {
                // A zone set's table is rebuilt from its sorted labels with
                // room for twice as many (ZoneSet::updateSet): the file
                // lists them in that table's order.
                writeSetFile(setsDir, setsLocation, st.setClass, name,
                             labelHashSetOrder(labels, static_cast<label>(2 * labels.size())), wo);
            } else {
                writeSetFile(setsDir, setsLocation, st.setClass, name, labels, wo);
            }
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
        std::cout << (esiLog ? "\nEnd\n\n" : "End\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela topoSet):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
