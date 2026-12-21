// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setSet -batch <file>`: OpenFOAM v1912's setSet utility, matched
// black-box in batch mode:
//  - each line of the batch file is echoed as Doing:"<line>" (OpenFOAM's
//    string quoting), cut at '#', and run: help, list, time <t>, quit, or
//    <setType> <name> <action> [<source> <arguments>];
//  - sources take their arguments positionally, as OpenFOAM's Istream
//    constructors read them (boxToCell (min) (max), cellToFace c0 all, ...);
//  - an unknown action is ignored, an unknown command reports an error and
//    goes on; a failing command stops the run (OpenFOAM prints "End" and
//    exits 0 there, Vela exits 1);
//  - sets are read from and written to the latest <time>/polyMesh/sets
//    directory at or before the current time, else constant/polyMesh/sets
//    (-loop writes to the current time); each written set also goes to
//    VTK/<set>/<set>_<timeIndex>.vtp (XML PolyData, base64): the points of
//    a pointSet, the faces of a faceSet, and the outside faces of a cellSet
//    with their cell as "faceID";
//  - the commands run for every selected time until a quit.
// Refused: interactive mode, `<set> list` (prints the set in OpenFOAM's hash
// order), regionToCell, sources OpenFOAM has that Vela lacks, meshes that
// change over time, and face/point sets on meshes with coupled patches
// unless -noSync.
#include "vela/utilities/set_set.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "../functionObjects/vtk_xml.hpp"
#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "setSet";

struct SetType {
    SetKind kind;
    bool zone;
    const char* setClass;
    const char* zoneType;
    const char* labelsKey;
    const char* zonesFile;
};

bool setTypeOf(const std::string& type, SetType& st) {
    if (type == "cellSet")
        st = {SetKind::cell, false, "cellSet", "cellZone", "cellLabels", "cellZones"};
    else if (type == "faceSet")
        st = {SetKind::face, false, "faceSet", "faceZone", "faceLabels", "faceZones"};
    else if (type == "pointSet")
        st = {SetKind::point, false, "pointSet", "pointZone", "pointLabels", "pointZones"};
    else if (type == "cellZoneSet")
        st = {SetKind::cell, true, "cellSet", "cellZone", "cellLabels", "cellZones"};
    else if (type == "faceZoneSet")
        st = {SetKind::face, true, "faceSet", "faceZone", "faceLabels", "faceZones"};
    else if (type == "pointZoneSet")
        st = {SetKind::point, true, "pointSet", "pointZone", "pointLabels", "pointZones"};
    else
        return false;
    return true;
}

// OpenFOAM's quoted string output: '"' and newlines escaped unless already
// escaped, other backslashes kept.
std::string foamQuoted(const std::string& s) {
    std::string out = "\"";
    int backslash = 0;
    for (char c : s) {
        if (c == '\\') {
            ++backslash;
            continue;
        }
        if (c == '\n' || (c == '"' && !backslash)) ++backslash;
        for (; backslash; --backslash) out += '\\';
        out += c;
    }
    for (; backslash; --backslash) out += '\\';
    return out + "\"";
}

// Positional source arguments, read from the tokens of one command line.
class ArgReader {
public:
    ArgReader(const io::TokenList& toks, std::size_t pos) : toks_(toks), pos_(pos) {}
    bool atEnd() const { return pos_ >= toks_.size(); }
    std::string word() {
        need("word");
        if (!toks_[pos_].isWord()) bad("word");
        return toks_[pos_++].text;
    }
    std::string wordRe() {
        need("word or string");
        if (!toks_[pos_].isStringOrWord()) bad("word or string");
        return toks_[pos_++].toString();
    }
    std::string number() {
        need("number");
        if (!toks_[pos_].isNumber()) bad("number");
        return toks_[pos_++].toString();
    }
    std::string label() {
        need("label");
        if (!toks_[pos_].isLabel()) bad("label");
        return toks_[pos_++].toString();
    }
    // A vector "(x y z)" or a list "N(...)" / "(...)": the tokens as text.
    std::string group(bool allowSize) {
        need("list");
        std::string s;
        if (allowSize && toks_[pos_].isLabel() && pos_ + 1 < toks_.size() && toks_[pos_ + 1].isPunct('('))
            s = toks_[pos_++].toString() + " ";
        if (!toks_[pos_].isPunct('(')) bad("'('");
        int depth = 0;
        for (; pos_ < toks_.size(); ++pos_) {
            const io::Token& t = toks_[pos_];
            if (t.isPunct('(')) ++depth;
            if (t.isPunct(')')) --depth;
            s += t.toString() + " ";
            if (depth == 0) {
                ++pos_;
                return s;
            }
        }
        throw std::runtime_error("unbalanced parentheses in the source arguments");
    }

private:
    void need(const char* what) const {
        if (pos_ >= toks_.size()) throw std::runtime_error(std::string("Bad token - could not get ") + what);
    }
    [[noreturn]] void bad(const char* what) const {
        throw std::runtime_error(std::string("expected a ") + what + ", found '" + toks_[pos_].toString() + "'");
    }
    const io::TokenList& toks_;
    std::size_t pos_;
};

// Sources OpenFOAM can build from a command line that Vela lacks.
bool istreamSourceVelaLacks(const std::string& t) {
    static const char* names[] = {
        "cylinderAnnulusToCell", "faceZoneToCell", "haloToCell",         "patchToCell",
        "shapeToCell",           "surfaceToCell",  "targetVolumeToCell", "cylinderAnnulusToFace",
        "cylinderToFace",        "regionToFace",   "sphereToFace",       "setAndNormalToFaceZone",
        "cylinderToPoint",       "sphereToPoint",  "surfaceToPoint",     "regionToCell"};
    for (const char* n : names)
        if (t == n) return true;
    return false;
}

// The topoSetDict form of a source's positional arguments; empty when the
// source has no command-line form in OpenFOAM v1912.
std::string sourceDictText(const std::string& t, ArgReader& in) {
    if (t == "boxToCell" || t == "boxToFace" || t == "boxToPoint") {
        const std::string a = in.group(false);
        return "box " + a + in.group(false) + ";";
    }
    if (t == "sphereToCell") {
        const std::string o = in.group(false);
        return "origin " + o + "; radius " + in.number() + ";";
    }
    if (t == "cylinderToCell") {
        const std::string p1 = in.group(false);
        const std::string p2 = in.group(false);
        return "p1 " + p1 + "; p2 " + p2 + "; radius " + in.number() + ";";
    }
    if (t == "rotatedBoxToCell") {
        const std::string o = in.group(false);
        const std::string i = in.group(false);
        const std::string j = in.group(false);
        return "origin " + o + "; i " + i + "; j " + j + "; k " + in.group(false) + ";";
    }
    if (t == "normalToFace") {
        const std::string nrm = in.group(false);
        return "normal " + nrm + "; cos " + in.number() + ";";
    }
    if (t == "labelToCell" || t == "labelToFace" || t == "labelToPoint") return "value " + in.group(true) + ";";
    if (t == "cellToCell" || t == "faceToFace" || t == "pointToPoint") return "set " + in.word() + ";";
    if (t == "zoneToCell" || t == "zoneToFace" || t == "zoneToPoint") return "zone " + in.wordRe() + ";";
    if (t == "patchToFace") return "patch " + in.wordRe() + ";";
    if (t == "nearestToCell" || t == "nearestToPoint") return "points " + in.group(true) + ";";
    if (t == "fieldToCell") {
        const std::string f = in.word();
        const std::string lo = in.number();
        return "field " + f + "; min " + lo + "; max " + in.number() + ";";
    }
    if (t == "nbrToCell") return "neighbours " + in.label() + ";";
    if (t == "faceToCell" || t == "pointToCell" || t == "cellToFace" || t == "pointToFace" || t == "cellToPoint" ||
        t == "faceToPoint") {
        const std::string s = in.word();
        return "set " + s + "; option " + in.word() + ";";
    }
    if (t == "setToCellZone" || t == "setToPointZone") return "set " + in.word() + ";";
    if (t == "setToFaceZone") return "faceSet " + in.word() + ";";
    if (t == "setsToFaceZone") {
        const std::string f = in.word();
        return "faceSet " + f + "; cellSet " + in.word() + ";";
    }
    if (t == "faceZoneToFaceZone") return "zone " + in.word() + ";";
    return {};
}

struct State {
    std::string caseDir;
    std::string pmDir;
    PolyMesh mesh;
    io::MeshExtras extras;
    MeshGeometry geo;
    TopoContext ctx;
    io::WriteOptions wo;
    std::vector<io::TimeDir> allTimes;  // numeric time directories
    std::string timeName;
    double timeValue = 0;
    label timeIndex = 0;
    bool vtk = true, loop = false, noSync = false, coupled = false;

    std::size_t size(SetKind k) const {
        return static_cast<std::size_t>(k == SetKind::cell   ? mesh.nCells
                                        : k == SetKind::face ? mesh.nFaces()
                                                             : mesh.nPoints());
    }
    fs::path instanceDir(const std::string& inst) const {
        return inst == "constant" ? fs::path(pmDir).parent_path() : fs::path(caseDir) / inst;
    }
    // Time::findInstance of polyMesh/sets: the current or latest earlier
    // time holding the directory, else constant.
    std::string setsInstance() const {
        std::error_code ec;
        for (auto it = allTimes.rbegin(); it != allTimes.rend(); ++it) {
            if (it->name != timeName && it->value > timeValue) continue;
            if (fs::is_directory(fs::path(caseDir) / it->name / "polyMesh" / "sets", ec)) return it->name;
        }
        return "constant";
    }
    fs::path setsDir(const std::string& inst) const { return instanceDir(inst) / "polyMesh" / "sets"; }
    std::vector<io::Zone>& zones(SetKind k) {
        return k == SetKind::cell ? extras.cellZones : k == SetKind::face ? extras.faceZones : extras.pointZones;
    }
};

std::vector<label> uniqueSorted(std::vector<label> v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    return v;
}

// IOobjectList of the sets directory: names by class, in OpenFOAM's
// HashTable order (readdir order into 128 buckets, then a table sized by
// the number of objects per class).
std::vector<std::string> setsOfClass(const fs::path& dir, const std::string& cls) {
    FoamHashOrder all(128);
    std::vector<std::pair<std::string, std::string>> found;
    for (const std::string& name : foamReadDirFiles(dir.string())) {
        std::string c;
        try {
            c = fieldClass((dir / name).string());
        } catch (const std::exception&) {
            continue;
        }
        if (c.empty()) continue;
        if (all.insert(name)) found.emplace_back(name, c);
    }
    const std::vector<std::string> names = all.keys();
    FoamHashOrder sel(names.size());
    for (const auto& n : names)
        for (const auto& f : found)
            if (f.first == n && f.second == cls) sel.insert(n);
    return sel.keys();
}

void printAllSets(State& S) {
    const fs::path dir = S.setsDir(S.setsInstance());
    for (const char* cls : {"cellSet", "faceSet", "pointSet"}) {
        const auto names = setsOfClass(dir, cls);
        if (names.empty()) continue;
        std::cout << cls << "s:\n";
        for (const auto& n : names)
            std::cout << '\t' << n << "\tsize:" << uniqueSorted(io::readSetLabels((dir / n).string())).size() << "\n";
    }
    for (SetKind k : {SetKind::cell, SetKind::face, SetKind::point}) {
        const auto& zs = S.zones(k);
        if (zs.empty()) continue;
        std::cout << (k == SetKind::cell ? "cellZones:" : k == SetKind::face ? "faceZones:" : "pointZones:") << "\n";
        for (const auto& z : zs) std::cout << '\t' << z.name << "\tsize:" << z.labels.size() << "\n";
    }
    std::cout << "\n";
}

// OpenFOAM's vtk::writeTopoSet (XML PolyData, inline base64).
void writeSetVtk(const State& S, const fs::path& file, const std::string& title, SetKind kind,
                 const std::vector<label>& sorted) {
    namespace vx = functionObjects::vtkxml;
    const PolyMesh& mesh = S.mesh;
    std::error_code ec;
    fs::create_directories(file.parent_path(), ec);
    std::ofstream os(file, std::ios::binary);
    if (!os) throw std::runtime_error("cannot write " + file.string());
    os << "<?xml version='1.0'?>\n<!-- " << title
       << " -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
          "  <PolyData>\n";
    // `sizeScale`: OpenFOAM v1912 declares the connectivity block
    // sizeof(label) times too large (the data itself is right).
    auto intArray = [&](const char* name, const std::vector<std::int32_t>& v, std::uint64_t sizeScale = 1) {
        os << "        <DataArray type='Int32' Name='" << name << "' format='binary'>\n";
        const std::uint64_t bytes = v.size() * sizeof(std::int32_t), declared = bytes * sizeScale;
        std::vector<unsigned char> raw(sizeof(declared) + bytes);
        std::memcpy(raw.data(), &declared, sizeof(declared));  // little-endian hosts
        if (bytes) std::memcpy(raw.data() + sizeof(declared), v.data(), bytes);
        os << vx::base64(raw) << "\n        </DataArray>\n";
    };
    if (kind == SetKind::point) {
        std::vector<Vec3> pts;
        for (label p : sorted) pts.push_back(mesh.points[p]);
        os << "    <Piece NumberOfPoints='" << pts.size() << "'>\n";
        vx::writePoints(os, pts, false, 6);
        os << "      <PointData>\n";
        intArray("pointID", std::vector<std::int32_t>(sorted.begin(), sorted.end()));
        os << "      </PointData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
        return;
    }
    // Faces of the patch and the value of each.
    std::vector<label> faces;
    std::vector<std::int32_t> values;
    if (kind == SetKind::face) {
        faces = sorted;
        values.assign(sorted.begin(), sorted.end());
    } else {
        std::vector<char> in(static_cast<std::size_t>(mesh.nCells), 0);
        for (label c : sorted) in[static_cast<std::size_t>(c)] = 1;
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const bool o = in[static_cast<std::size_t>(mesh.owner[f])] != 0;
            if (f < mesh.nInternalFaces()) {
                const bool n = in[static_cast<std::size_t>(mesh.neighbour[f])] != 0;
                if (o == n) continue;
                faces.push_back(f);
                values.push_back(o ? mesh.owner[f] : mesh.neighbour[f]);
            } else if (o) {
                faces.push_back(f);
                values.push_back(mesh.owner[f]);
            }
        }
    }
    // Patch points in order of first use.
    std::vector<label> local(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<Vec3> pts;
    std::vector<std::int32_t> conn, offs;
    for (label f : faces) {
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            label& l = local[static_cast<std::size_t>(v[k])];
            if (l < 0) {
                l = static_cast<label>(pts.size());
                pts.push_back(mesh.points[v[k]]);
            }
            conn.push_back(l);
        }
        offs.push_back(static_cast<std::int32_t>(conn.size()));
    }
    os << "    <Piece NumberOfPoints='" << pts.size() << "' NumberOfPolys='" << faces.size() << "'>\n";
    vx::writePoints(os, pts, false, 6);
    os << "      <Polys>\n";
    intArray("connectivity", conn, sizeof(std::int32_t));
    intArray("offsets", offs);
    os << "      </Polys>\n      <CellData>\n";
    intArray("faceID", values);
    os << "      </CellData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

void writeSetFile(const fs::path& dir, const std::string& location, const char* cls, const std::string& name,
                  const std::vector<label>& labels, io::WriteOptions o) {
    o.binary = false;  // OpenFOAM writes set labels as text in binary cases too
    std::error_code ec;
    fs::create_directories(dir, ec);
    std::string s = io::fileHeader(cls, location, name, o);
    io::appendLabelList(s, labels.data(), labels.size(), o);
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, false);
}

void writeZones(State& S, const SetType& st) {
    io::writeZones(S.zones(st.kind), (fs::path(S.pmDir) / st.zonesFile).string(), "regIOobject", st.labelsKey, S.wo);
}

// One set command; throws on the errors that stop OpenFOAM's batch run.
void doCommand(State& S, const std::string& setTypeName, const SetType& st, const std::string& name,
               const std::string& actionName, ArgReader& args) {
    const std::string action = actionName == "delete" ? "subtract" : actionName;
    const std::size_t n = S.size(st.kind);
    const std::string inst = S.setsInstance();
    const fs::path setsDir = S.setsDir(inst);
    auto& zones = S.zones(st.kind);
    auto zoneIt = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });

    if (action == "remove") {
        std::error_code ec;
        bool found = false;  // any set file of that name with a readable header
        for (const char* cls : {"cellSet", "faceSet", "pointSet"})
            for (const auto& f : setsOfClass(setsDir, cls)) found = found || f == name;
        if (found) {
            const fs::path p = fs::absolute(setsDir / name).lexically_normal();
            std::cout << "Removing file " << foamQuoted(p.string()) << "\n";
            fs::remove(setsDir / name, ec);
            fs::remove(setsDir / (name + ".gz"), ec);
        }
        if (st.zone && zoneIt != zones.end()) {
            std::cout << "Removing zone " << name << " at index " << (zoneIt - zones.begin()) << "\n";
            zones.erase(zoneIt);
            writeZones(S, st);
        }
        return;
    }
    if (action == "list") io::refuse(kTool, "action list (OpenFOAM prints the set in hash-table order)");
    if (!st.zone && st.kind != SetKind::cell && S.coupled && !S.noSync)
        io::refuse(kTool, "face and point sets on a mesh with coupled patches (synchronisation); use -noSync");

    std::vector<char> in(n, 0), flip(n, 0);
    if (action != "new" && action != "clear") {
        if (st.zone) {
            if (zoneIt == zones.end()) throw std::runtime_error("cannot find " + std::string(st.zoneType) + " " + name);
            for (std::size_t k = 0; k < zoneIt->labels.size(); ++k) {
                in[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
                if (k < zoneIt->flipMap.size() && zoneIt->flipMap[k])
                    flip[static_cast<std::size_t>(zoneIt->labels[k])] = 1;
            }
        } else {
            const fs::path p = setsDir / name;
            if (!io::fileExists(p.string()) && !io::fileExists(p.string() + ".gz"))
                throw std::runtime_error("cannot find file " + foamQuoted(fs::absolute(p).lexically_normal().string()));
            for (label l : io::readSetLabels(p.string())) {
                if (l < 0 || static_cast<std::size_t>(l) >= n)
                    throw std::runtime_error("label " + std::to_string(l) + " out of range in " + p.string());
                in[static_cast<std::size_t>(l)] = 1;
            }
        }
    }
    std::cout << "    Set:" << name << "  Size:" << std::count(in.begin(), in.end(), 1) << "  Action:" << actionName
              << "\n";

    if (action == "invert") {
        for (std::size_t i = 0; i < n; ++i) {
            in[i] = !in[i];
            flip[i] = 0;
        }
    } else if (action == "new" || action == "add" || action == "subtract" || action == "subset") {
        if (args.atEnd()) throw std::runtime_error("Bad token - could not get word");
        const std::string source = args.word();
        if (istreamSourceVelaLacks(source)) io::refuse(kTool, "source " + source + " is not supported yet");
        const std::string text = sourceDictText(source, args);
        if (text.empty()) throw std::runtime_error("Unknown topoSetSource type " + source);
        if (st.zone && action == "subset") io::refuse(kTool, "action subset on a " + setTypeName);
        const io::Dictionary sd = io::parseDictionary(text, "setSet/" + source);
        std::vector<char> sel, selFlip(n, 0);
        std::vector<std::string> warnings;
        std::string line;
        if (isZoneSource(source)) {
            if (!st.zone) io::refuse(kTool, "zone source " + source + " on a " + setTypeName);
            const std::vector<char> current = action == "new" ? std::vector<char>(n, 0) : in;
            line = applyZoneSource(source, sd, S.ctx, st.kind, action == "subtract", current, sel, selFlip, &warnings);
        } else {
            if (st.zone) io::refuse(kTool, "source " + source + " on a " + setTypeName);
            if (topoSourceKind(source) != st.kind)
                io::refuse(kTool, "source " + source + " on a " + setTypeName + " (OpenFOAM mixes the label kinds)");
            line = applyTopoSource(source, sd, S.ctx, sel);
            if (action == "subtract") line = removingMessage(source, line);
        }
        for (std::size_t pos = 0; (pos = line.find('\n', pos)) != std::string::npos; pos += 5)
            line.replace(pos, 1, "\n    ");
        std::cout << "    " << line << "\n";
        for (const auto& w : warnings) std::cout << "--> VelaCFD Warning:\n    " << w << "\n";
        std::cout << takeAfterMessage();
        if (action == "new") std::fill(in.begin(), in.end(), 0);
        for (std::size_t i = 0; i < n; ++i) {
            if (action == "subset") {
                in[i] = in[i] && sel[i];
            } else if (action == "subtract") {
                if (sel[i]) in[i] = 0;
                if (source == "planeToFaceZone") flip[i] = selFlip[i];  // re-oriented
            } else if (sel[i]) {
                if (!in[i]) flip[i] = selFlip[i];
                in[i] = 1;
            }
        }
    } else if (action == "clear") {
        std::fill(in.begin(), in.end(), 0);
    }

    std::vector<label> labels;
    std::vector<bool> flipMap;
    for (std::size_t i = 0; i < n; ++i) {
        if (!in[i]) continue;
        labels.push_back(static_cast<label>(i));
        flipMap.push_back(flip[i] != 0);
    }
    const std::string where = inst + "/polyMesh/sets/" + name;
    std::cout << "    Writing " << name << " (size " << labels.size() << ") to " << foamQuoted(where);
    if (S.vtk) {
        const std::string vtkName = "VTK/" + name + "/" + name + "_" + std::to_string(S.timeIndex);
        std::cout << " and to vtk file " << foamQuoted(vtkName) << "\n\n";
        writeSetVtk(S, fs::path(S.caseDir) / (vtkName + ".vtp"), name, st.kind, labels);
    } else {
        std::cout << "\n\n";
    }
    const std::string writeInst = S.loop ? S.timeName : inst;
    writeSetFile(S.setsDir(writeInst), writeInst + "/polyMesh/sets", st.setClass, name, labels, S.wo);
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
        writeZones(S, st);
    }
}

void printHelp() {
    std::cout << "Commands, one per line ('#' starts a comment):\n"
                 "    help                 this text\n"
                 "    list                 the sets and zones of the mesh with their sizes\n"
                 "    time <t>             go to the time nearest to t\n"
                 "    quit                 stop\n"
                 "    <type> <name> <action> [<source> <arguments>]\n"
                 "<type>: cellSet, faceSet, pointSet, cellZoneSet, faceZoneSet or pointZoneSet\n"
                 "<action>: new, add, subtract (delete), subset, invert, clear or remove\n"
                 "<source>: a topoSet source with its arguments in order, e.g.\n"
                 "    cellSet c0 new boxToCell (0 0 0) (1 1 1)\n"
                 "    faceSet f0 new cellToFace c0 all\n"
                 "    pointSet p0 new faceToPoint f0 all\n"
                 "    faceZoneSet z0 new setsToFaceZone f0 c0\n\n";
}

}  // namespace

int runSetSet(const std::vector<std::string>& args) {
    State S;
    S.caseDir = ".";
    std::string batch;
    bool batchGiven = false;
    TimeOptions timeOpts;
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= args.size()) throw std::runtime_error("option " + s + " needs a value");
                return args[++i];
            };
            if (s == "-case") {
                S.caseDir = value();
            } else if (s == "-batch") {
                batch = value();
                batchGiven = true;
            } else if (s == "-noVTK") {
                S.vtk = false;
            } else if (s == "-loop") {
                S.loop = true;
            } else if (s == "-noSync") {
                S.noSync = true;
            } else if (s == "-time") {
                timeOpts.ranges = value();
                timeOpts.time = true;
            } else if (s == "-latestTime") {
                timeOpts.latest = true;
            } else if (s == "-noZero") {
                timeOpts.noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setSet -batch <file> [-case <dir>] [-noVTK] [-loop] [-noSync]\n"
                             "                   [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Run the set commands of <file> on cell, face and point sets and zones, as\n"
                             "OpenFOAM's setSet does (`help` in the file lists the commands).\n";
                return 0;
            } else if (s == "-constant" || s == "-region" || s == "-parallel") {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela setSet -help)");
            }
        }
        if (S.loop && !batchGiven) throw std::runtime_error("Can only loop in batch mode.");
        if (!batchGiven) io::refuse(kTool, "interactive mode (give the commands with -batch <file>)");

        S.allTimes = io::listTimes(S.caseDir);
        std::error_code ec;
        for (const auto& t : S.allTimes)
            for (const char* f : {"points", "faces", "owner"})
                if (io::fileExists((fs::path(S.caseDir) / t.name / "polyMesh" / f).string()) ||
                    io::fileExists((fs::path(S.caseDir) / t.name / "polyMesh" / f).string() + ".gz"))
                    io::refuse(kTool, "a mesh in time directory " + t.name + " (meshes that change over time)");
        std::vector<io::TimeDir> selected = selectTimeDirs(S.caseDir, timeOpts, &std::cout);
        // timeSelector::select0 falls back to constant (before every time).
        const bool constantOnly = selected.empty();
        if (constantOnly) selected.push_back(io::TimeDir{-std::numeric_limits<double>::max(), "constant"});

        const io::ControlDict control = io::readControlDict(S.caseDir);
        S.wo = control.writeOptions();
        setFormatNumberPrecision(S.wo.precision > 0 ? S.wo.precision : 6);
        S.pmDir = io::polyMeshDir(S.caseDir);
        S.mesh = io::readPolyMesh(S.pmDir, &S.extras);
        S.geo = computeGeometry(S.mesh);
        S.ctx.mesh = &S.mesh;
        S.ctx.extras = &S.extras;
        S.ctx.geometry = &S.geo;
        for (const auto& p : S.extras.patches)
            if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicSlip" ||
                p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclicPeriodicAMI")
                S.coupled = true;
        auto setTime = [&](const io::TimeDir& t, label index) {
            S.timeName = t.name;
            S.timeValue = t.value;
            S.timeIndex = index;
            S.ctx.timeDir = (fs::path(S.caseDir) / t.name).string();
            S.ctx.polyMeshDir = S.setsDir(S.setsInstance()).parent_path().string();
        };
        setTime(selected.front(), 0);

        Vec3 lo{0, 0, 0}, hi{0, 0, 0};
        if (!S.mesh.points.empty()) {
            lo = hi = S.mesh.points[0];
            for (const Vec3& p : S.mesh.points) {
                lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        if (constantOnly)
            std::cout << "--> VelaCFD Warning:\n    No time specified or available, selecting 'constant'\n";
        std::cout << "Create polyMesh for time = " << S.timeName << "\n\n";
        std::cout << "Time:" << S.timeName << "  cells:" << S.mesh.nCells << "  faces:" << S.mesh.nFaces()
                  << "  points:" << S.mesh.nPoints() << "  patches:" << S.mesh.patches.size()
                  << "  bb:" << formatVector(lo) << " " << formatVector(hi) << "\n";
        printAllSets(S);

        bool quit = false;
        for (std::size_t ti = 0; ti < selected.size() && !quit; ++ti) {
            setTime(selected[ti], static_cast<label>(ti));
            std::cout << "Time = " << S.timeName << "\n    mesh not changed.\n";
            std::cout << "Reading commands from file " << foamQuoted(batch) << "\n";
            std::ifstream file(batch);
            if (!fs::is_regular_file(batch, ec) || !file) throw std::runtime_error("Cannot open file " + batch);
            std::cout << "Please type 'help', 'quit' or a set command after prompt.\n";
            while (true) {
                if (!file.good()) {
                    std::cout << "End of batch file\n";
                    break;
                }
                std::string raw;
                std::getline(file, raw);
                if (!raw.empty()) std::cout << "Doing:" << foamQuoted(raw) << "\n";
                const auto hash = raw.find('#');
                if (hash != std::string::npos) raw.resize(hash);
                if (raw.empty()) continue;
                const io::TokenList toks = io::tokenize(raw, batch);
                if (toks.empty() || !toks[0].isWord())
                    throw std::runtime_error("Bad token - could not get word (line \"" + raw + "\")");
                const std::string cmd = toks[0].text;
                if (cmd == "help") {
                    printHelp();
                    continue;
                }
                if (cmd == "list") {
                    S.ctx.polyMeshDir = S.setsDir(S.setsInstance()).parent_path().string();
                    printAllSets(S);
                    continue;
                }
                if (cmd == "quit") {
                    std::cout << "Quitting ...\n";
                    quit = true;
                    break;
                }
                if (cmd == "time") {
                    if (toks.size() < 2 || !toks[1].isNumber())
                        throw std::runtime_error("time: expected a number (line \"" + raw + "\")");
                    const double t = toks[1].isLabel() ? static_cast<double>(toks[1].labelValue) : toks[1].scalarValue;
                    // Time::times(): constant first, then the time directories.
                    label best = -1;
                    double bestD = std::numeric_limits<double>::max();
                    for (std::size_t k = 0; k < S.allTimes.size(); ++k) {
                        const double d = std::abs(S.allTimes[k].value - t);
                        if (d < bestD) {
                            bestD = d;
                            best = static_cast<label>(k);
                        }
                    }
                    if (best < 0) throw std::runtime_error("time: no time directories");
                    std::cout << "Changing time from " << S.timeName << " to " << S.allTimes[best].name
                              << "\n    mesh not changed.\n";
                    setTime(S.allTimes[best], best + 1);
                    continue;
                }
                SetType st{};
                if (!setTypeOf(cmd, st)) {
                    std::cout << "--> VelaCFD Serious Error:\n    Illegal command " << cmd
                              << "\nShould be one of 'help', 'list', 'time' or a set type : 'cellSet', 'faceSet', "
                                 "'pointSet', 'faceZoneSet'\n";
                    continue;
                }
                std::string setName, actionName;
                std::size_t pos = 1;
                if (pos < toks.size() && toks[pos].isWord()) setName = toks[pos++].text;
                if (!setName.empty() && pos < toks.size() && toks[pos].isWord()) actionName = toks[pos++].text;
                if (setName.empty() || actionName.empty())
                    throw std::runtime_error("set command without a set name and action (line \"" + raw + "\")");
                static const char* actions[] = {"add", "subtract", "subset", "invert", "clear",
                                                "new", "remove",   "list",   "delete"};
                if (std::none_of(std::begin(actions), std::end(actions),
                                 [&](const char* a) { return actionName == a; }))
                    continue;  // OpenFOAM ignores lines with an unknown action
                S.ctx.polyMeshDir = S.setsDir(S.setsInstance()).parent_path().string();
                ArgReader reader(toks, pos);
                doCommand(S, cmd, st, setName, actionName, reader);
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela setSet):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
