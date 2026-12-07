// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela decomposePar` and `vela reconstructPar`: OpenFOAM's utilities for
// splitting a case into processor<N>/ directories and joining the fields
// back. Layout and values follow OpenFOAM v1912 (see decomposition.cpp for
// the mesh): processor patches of volume fields hold the cell value across
// the face, surface fields change sign on the neighbour side, patch entries
// that are lists (value, refValue, inletValue, gradient, ...) are split
// face by face, sets and zones keep the members on each processor, and
// <time>/uniform/ is copied.
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>

#include "decomposition.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/decompose_par.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

enum class FieldKind { vol, surface, point, other };

// Class of a field file from its header ("" if it has none).
std::string fieldClass(const std::string& path) {
    std::string text;
    try {
        text = io::readFileContents(path);
    } catch (const std::exception&) {
        return "";
    }
    static const std::regex re(R"(FoamFile\s*\{[^}]*\bclass\s+([A-Za-z0-9_:<>]+)\s*;)");
    std::smatch m;
    const std::string head = text.substr(0, std::min<std::size_t>(text.size(), 4096));
    return std::regex_search(head, m, re) ? m[1].str() : "";
}

FieldKind kindOf(const std::string& cls) {
    if (io::fieldComponents(cls) == 0) return FieldKind::other;
    if (cls.rfind("vol", 0) == 0) return FieldKind::vol;
    if (cls.rfind("surface", 0) == 0) return FieldKind::surface;
    if (cls.rfind("point", 0) == 0) return FieldKind::point;
    return FieldKind::other;
}

// Field files of a time directory: name -> class (gzipped names without .gz).
std::map<std::string, std::string> fieldsIn(const fs::path& dir) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
        const std::string cls = fieldClass((dir / name).string());
        if (kindOf(cls) != FieldKind::other) out[name] = cls;
    }
    return out;
}

int listComponents(const io::Token& t) {
    if (t.isCompound()) return t.compound->nComponents;
    if (!t.isWord()) return 0;
    static const std::map<std::string, int> n = {{"List<scalar>", 1},
                                                 {"List<vector>", 3},
                                                 {"List<symmTensor>", 6},
                                                 {"List<tensor>", 9},
                                                 {"List<sphericalTensor>", 1}};
    auto it = n.find(t.text);
    return it == n.end() ? 0 : it->second;
}

const char* listType(int nc, const io::Token& t) {
    if (t.isCompound() && t.compound->elementType == "sphericalTensor") return "sphericalTensor";
    if (t.isWord() && t.text == "List<sphericalTensor>") return "sphericalTensor";
    switch (nc) {
        case 1:
            return "scalar";
        case 3:
            return "vector";
        case 6:
            return "symmTensor";
        default:
            return "tensor";
    }
}

std::string listText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (v.empty()) return "nonuniform List<" + std::string(type) + "> 0()";
    std::string s = "nonuniform List<" + std::string(type) + "> ";
    std::string list;
    io::appendScalarList(list, v.data(), v.size() / nc, nc, opts);
    if (!list.empty() && list.back() == '\n') list.pop_back();
    return s + list;
}

// Patch entries other than `value` that are per-face lists.
struct ListEntry {
    std::string key;
    int nc;
    const char* type;
};
std::vector<ListEntry> listEntries(const io::Dictionary& d) {
    std::vector<ListEntry> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict() || e->keyword() == "value") continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2 || !t[0].isWord("nonuniform")) continue;
        const int nc = listComponents(t[1]);
        if (nc == 0) {
            io::refuse("decomposePar",
                       d.path() + "/" + e->keyword() + ": list entries other than scalar/vector/tensor lists");
        }
        out.push_back({e->keyword(), nc, listType(nc, t[1])});
    }
    return out;
}

io::WriteOptions asciiOpts(const io::ControlDict& c) {
    io::WriteOptions o = c.writeOptions();
    return o;
}

void writeLabelList(const fs::path& path, const char* cls, const std::string& object, const std::string& location,
                    const std::vector<label>& v, const io::WriteOptions& opts) {
    std::string s = io::fileHeader(cls, location, object, opts);
    io::appendLabelList(s, v.data(), v.size(), opts);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, opts.compress);
}

std::vector<std::string> selectTimes(const std::string& caseDir, const io::ControlDict& control, bool latest,
                                     bool noZero, const std::string& ranges) {
    const auto times = io::listTimes(caseDir);
    std::vector<std::string> out;
    if (latest) {
        if (!times.empty()) out.push_back(times.back().name);
        return out;
    }
    if (!ranges.empty()) {
        // "a", "a:b", ":b", "a:" separated by commas or spaces.
        std::string r = ranges;
        std::replace(r.begin(), r.end(), ',', ' ');
        std::vector<std::pair<double, double>> sel;
        std::size_t pos = 0;
        while (pos < r.size()) {
            while (pos < r.size() && r[pos] == ' ') ++pos;
            std::size_t end = r.find(' ', pos);
            if (end == std::string::npos) end = r.size();
            if (end > pos) {
                const std::string item = r.substr(pos, end - pos);
                const auto colon = item.find(':');
                if (colon == std::string::npos) {
                    const double v = std::stod(item);
                    sel.push_back({v, v});
                } else {
                    const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                    sel.push_back({a.empty() ? -1e300 : std::stod(a), b.empty() ? 1e300 : std::stod(b)});
                }
            }
            pos = end;
        }
        for (const auto& t : times)
            for (const auto& [a, b] : sel)
                if (t.value >= a - 1e-12 * std::max(1.0, std::abs(a)) &&
                    t.value <= b + 1e-12 * std::max(1.0, std::abs(b))) {
                    out.push_back(t.name);
                    break;
                }
        return out;
    }
    if (noZero) {
        for (const auto& t : times)
            if (t.value != 0) out.push_back(t.name);
        return out;
    }
    // Default (as decomposePar): the controlDict start time, if it exists.
    for (const auto& t : times)
        if (std::abs(t.value - control.startTime) <= 1e-12 * std::max(1.0, std::abs(control.startTime)))
            out.push_back(t.name);
    return out;
}

void copyDir(const fs::path& from, const fs::path& to) {
    std::error_code ec;
    fs::create_directories(to, ec);
    fs::copy(from, to, fs::copy_options::recursive | fs::copy_options::overwrite_existing, ec);
    if (ec) throw std::runtime_error("cannot copy " + from.string() + " to " + to.string() + ": " + ec.message());
}

struct Args {
    std::string caseDir = ".";
    std::string dict;
    std::string time;
    bool latest = false, noZero = false, withZero = false, force = false, noSets = false, newTimes = false,
         cellDist = false;
    std::vector<std::string> fields;
};

bool parseArgs(const std::vector<std::string>& args, Args& a, const char* tool, bool decompose) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= args.size()) throw std::runtime_error(s + " needs a value");
            return args[++i];
        };
        if (s == "-case")
            a.caseDir = value();
        else if (s == "-decomposeParDict" && decompose)
            a.dict = value();
        else if (s == "-time")
            a.time = value();
        else if (s == "-latestTime")
            a.latest = true;
        else if (s == "-noZero")
            a.noZero = true;
        else if (s == "-force" && decompose)
            a.force = true;
        else if (s == "-withZero" && !decompose)
            a.withZero = true;
        else if (s == "-cellDist" && decompose)
            a.cellDist = true;
        else if (s == "-noSets" && decompose)
            a.noSets = true;
        else if (s == "-newTimes" && !decompose)
            a.newTimes = true;
        else if (s == "-fields" && !decompose) {
            std::string v = value();
            for (char& ch : v)
                if (ch == '(' || ch == ')') ch = ' ';
            std::size_t p = 0;
            while (p < v.size()) {
                while (p < v.size() && v[p] == ' ') ++p;
                const std::size_t e = std::min(v.find(' ', p), v.size());
                if (e > p) a.fields.push_back(v.substr(p, e - p));
                p = e;
            }
        } else if (s == "-help" || s == "-h" || s == "--help") {
            if (decompose)
                std::cout << "Usage: vela decomposePar [-case <dir>] [-decomposeParDict <file>] [-force]\n"
                             "                         [-time <ranges>] [-latestTime] [-noZero] [-noSets] [-cellDist]\n"
                             "Split the mesh and fields into processor<N>/ (system/decomposeParDict: method\n"
                             "simple, hierarchical or manual).\n";
            else
                std::cout << "Usage: vela reconstructPar [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "                           [-withZero] [-newTimes] [-fields '(U p)']\n"
                             "Join the processor<N>/ fields of every time except 0 (or the selected ones) into\n"
                             "the case.\n";
            return false;
        } else {
            throw std::runtime_error(std::string("unknown option ") + s + " (vela " + tool + " -help)");
        }
    }
    return true;
}

}  // namespace

// ------------------------------------------------------------- decomposePar

int runDecomposePar(const std::vector<std::string>& argv) {
    Args a;
    try {
        if (!parseArgs(argv, a, "decomposePar", true)) return 0;
        const fs::path root(a.caseDir);
        const io::ControlDict control = io::readControlDict(a.caseDir);
        const std::string dictPath = a.dict.empty() ? (root / "system/decomposeParDict").string() : a.dict;
        const io::Dictionary dict = io::readDictionary(dictPath);
        const int nProcs = dict.get<int>("numberOfSubdomains");
        if (nProcs < 1) throw std::runtime_error(dictPath + ": numberOfSubdomains must be at least 1");
        for (const char* k :
             {"constraints", "preservePatches", "preserveFaceZones", "preserveBaffles", "singleProcessorFaceSets"}) {
            if (dict.found(k)) io::refuse("decomposePar", std::string(k) + " in decomposeParDict");
        }
        std::error_code ec;
        if (fs::exists(root / "processor0", ec)) {
            if (!a.force) {
                throw std::runtime_error(
                    "Case is already decomposed with processor directories; use -force to "
                    "remove them first");
            }
            for (const auto& e : fs::directory_iterator(root, ec)) {
                const std::string n = e.path().filename().string();
                if (n.rfind("processor", 0) == 0 && e.is_directory()) fs::remove_all(e.path(), ec);
            }
        }

        std::cout << "Create mesh\n\nCalculating distribution of cells\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(a.caseDir), &extras);
        const MeshGeometry geo = computeGeometry(mesh);
        std::string method;
        const std::vector<label> cellProc = decomposeCells(dict, a.caseDir, mesh, geo, nProcs, method);
        std::cout << "Selecting decompositionMethod " << method << " [" << nProcs << "]\n\n";
        if (method == "scotch") {
            std::cout << "Note: approximated [method scotch]: the split is balanced and valid but not the cells "
                         "OpenFOAM's scotch would choose\n\n";
        }
        std::cout << "Finished decomposition\n\nDistributing cells to processors\n\nConstructing processor meshes\n";
        const std::vector<ProcMesh> procs = splitMesh(mesh, extras, cellProc, nProcs);
        if (a.cellDist) {
            const io::WriteOptions o = asciiOpts(control);
            const std::string t = io::startTimeDir(a.caseDir, control).name;
            io::FieldData f;
            f.name = "cellDist";
            f.className = "volScalarField";
            f.nComponents = 1;
            f.internalUniform = false;
            for (label c : cellProc) f.internal.push_back(static_cast<double>(c));
            for (const Patch& pp : mesh.patches) {
                io::PatchFieldData pd;
                pd.name = pp.name;
                pd.type = io::isConstraintPatchType(pp.type) ? pp.type : "zeroGradient";
                pd.dict.setText("type", pd.type);
                f.patches.push_back(std::move(pd));
            }
            std::error_code e2;
            fs::create_directories(root / t, e2);
            io::writeField((root / t / "cellDist").string(), f, t, o);
            std::cout << "\nWrote decomposition as volScalarField to cellDist for visualization.\n";
            writeLabelList(root / "constant/cellDecomposition", "labelList", "cellDecomposition", "constant", cellProc,
                           o);
            std::cout << "Wrote decomposition to \"" << (root / "constant/cellDecomposition").string()
                      << "\" for use in manual decomposition.\n";
        }

        const io::WriteOptions opts = asciiOpts(control);
        const std::string loc = "constant/polyMesh";
        std::size_t totalProcFaces = 0, maxCells = 0;
        for (int p = 0; p < nProcs; ++p) {
            const ProcMesh& pm = procs[p];
            const fs::path dir = root / ("processor" + std::to_string(p));
            const fs::path pmDir = dir / "constant/polyMesh";
            io::writePolyMesh(pm.mesh, pmDir.string(), opts, &pm.extras);
            writeLabelList(pmDir / "cellProcAddressing", "labelList", "cellProcAddressing", loc, pm.cellAddr, opts);
            writeLabelList(pmDir / "pointProcAddressing", "labelList", "pointProcAddressing", loc, pm.pointAddr, opts);
            std::vector<label> fpa;
            for (const auto& f : pm.faces) fpa.push_back(f.flip ? -(f.orig + 1) : f.orig + 1);
            writeLabelList(pmDir / "faceProcAddressing", "labelList", "faceProcAddressing", loc, fpa, opts);
            writeLabelList(pmDir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing", loc, pm.patchAddr,
                           opts);
            std::cout << "\nProcessor " << p << "\n    Number of cells = " << pm.mesh.nCells << "\n";
            std::size_t nProcFaces = 0, nProcPatches = 0;
            for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                if (pm.patchAddr[q] >= 0) continue;
                const Patch& pp = pm.mesh.patches[q];
                std::cout << "    Number of faces shared with processor "
                          << pm.extras.patches[q].dict.get<std::string>("neighbProcNo") << " = " << pp.size << "\n";
                nProcFaces += static_cast<std::size_t>(pp.size);
                ++nProcPatches;
            }
            std::cout << "    Number of processor patches = " << nProcPatches
                      << "\n    Number of processor faces = " << nProcFaces
                      << "\n    Number of boundary faces = " << pm.mesh.nBoundaryFaces() - nProcFaces << "\n";
            totalProcFaces += nProcFaces;
            maxCells = std::max(maxCells, pm.cellAddr.size());
        }
        std::cout << "\nNumber of processor faces = " << totalProcFaces / 2 << "\nMax number of cells = " << maxCells
                  << "\n";

        // Sets.
        const fs::path setsDir = fs::path(io::polyMeshDir(a.caseDir)) / "sets";
        if (!a.noSets && fs::is_directory(setsDir, ec)) {
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls != "cellSet" && cls != "faceSet" && cls != "pointSet") continue;
                const auto labels = io::readSetLabels((setsDir / name).string());
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    std::map<label, label> back;
                    if (cls == "cellSet")
                        for (std::size_t i = 0; i < pm.cellAddr.size(); ++i)
                            back[pm.cellAddr[i]] = static_cast<label>(i);
                    else if (cls == "pointSet")
                        for (std::size_t i = 0; i < pm.pointAddr.size(); ++i)
                            back[pm.pointAddr[i]] = static_cast<label>(i);
                    else
                        for (std::size_t i = 0; i < pm.faces.size(); ++i)
                            back.emplace(pm.faces[i].orig, static_cast<label>(i));
                    std::vector<label> out;
                    for (label l : labels) {
                        auto it = back.find(l);
                        if (it != back.end()) out.push_back(it->second);
                    }
                    std::sort(out.begin(), out.end());
                    const fs::path d = root / ("processor" + std::to_string(p)) / "constant/polyMesh/sets";
                    fs::create_directories(d, ec);
                    writeLabelList(d / name, cls.c_str(), name, "constant/polyMesh/sets", out, opts);
                }
            }
        }

        // Fields.
        for (const std::string& t : selectTimes(a.caseDir, control, a.latest, a.noZero, a.time)) {
            std::cout << "\nTime = " << t << "\n\n";
            const fs::path tdir = root / t;
            for (const auto& [name, cls] : fieldsIn(tdir)) {
                if (a.cellDist && name == "cellDist") continue;  // written by this run
                const FieldKind kind = kindOf(cls);
                const std::string path = (tdir / name).string();
                std::vector<label> sizes;
                for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                const long long nValues = kind == FieldKind::vol       ? mesh.nCells
                                          : kind == FieldKind::surface ? mesh.nInternalFaces()
                                                                       : mesh.nPoints();
                io::FieldData f =
                    io::readField(path, &extras.patches, kind == FieldKind::point ? nullptr : &sizes, nValues);
                const int nc = f.nComponents;
                const auto internal = f.internalValues(static_cast<std::size_t>(nValues));
                // Full per-face values of the original patches, and their list entries.
                std::vector<std::vector<double>> pv(mesh.patches.size());
                std::vector<std::vector<ListEntry>> le(mesh.patches.size());
                std::vector<std::vector<std::vector<double>>> lv(mesh.patches.size());
                if (kind != FieldKind::point) {
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                        const auto n = static_cast<std::size_t>(mesh.patches[q].size);
                        if (f.patches[q].hasValue && f.patches[q].type != "empty") pv[q] = f.patchValues(q, n);
                        le[q] = listEntries(f.patches[q].dict);
                        for (const auto& e : le[q])
                            lv[q].push_back(io::readPatchEntry(f.patches[q].dict, e.key, e.nc, n));
                    }
                } else {
                    for (std::size_t q = 0; q < f.patches.size(); ++q)
                        if (!listEntries(f.patches[q].dict).empty() ||
                            (f.patches[q].hasValue && !f.patches[q].valueUniform))
                            io::refuse("decomposePar", path + ": point field with per-point patch values");
                }
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    io::FieldData out = f;
                    out.patches.clear();
                    out.internalUniform = false;
                    out.internal.clear();
                    if (kind == FieldKind::vol) {
                        for (label c : pm.cellAddr)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[c * nc + k]);
                    } else if (kind == FieldKind::point) {
                        for (label q : pm.pointAddr)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[q * nc + k]);
                    } else {
                        for (label fi = 0; fi < pm.mesh.nInternalFaces(); ++fi)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[pm.faces[fi].orig * nc + k]);
                    }
                    for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                        const Patch& pp = pm.mesh.patches[q];
                        io::PatchFieldData pd;
                        pd.name = pp.name;
                        pd.valueUniform = false;
                        const label orig = pm.patchAddr[q];
                        if (orig >= 0) {
                            const io::PatchFieldData& src = f.patches[orig];
                            pd.type = src.type;
                            pd.dict = src.dict;
                            if (kind == FieldKind::point) {
                                pd.hasValue = src.hasValue;
                                pd.value = src.value;
                                pd.valueUniform = src.valueUniform;
                            } else if (src.type == "empty") {
                                // Empty patches hold no values (surface fields write `nonuniform 0()`).
                                pd.hasValue = src.hasValue;
                            } else {
                                const label o0 = mesh.patches[orig].start;
                                std::vector<label> local;
                                for (label i = 0; i < pp.size; ++i) local.push_back(pm.faces[pp.start + i].orig - o0);
                                if (src.hasValue) {
                                    pd.hasValue = true;
                                    for (label i : local)
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(pv[orig][i * nc + k]);
                                }
                                for (std::size_t e = 0; e < le[orig].size(); ++e) {
                                    const int enc = le[orig][e].nc;
                                    std::vector<double> v;
                                    for (label i : local)
                                        for (int k = 0; k < enc; ++k) v.push_back(lv[orig][e][i * enc + k]);
                                    pd.dict.setText(le[orig][e].key, listText(v, enc, le[orig][e].type, opts));
                                }
                            }
                        } else {
                            pd.type = pp.type;
                            pd.dict.setText("type", pp.type);
                            if (kind != FieldKind::point) {
                                pd.hasValue = true;
                                for (label i = 0; i < pp.size; ++i) {
                                    const ProcFace& pf = pm.faces[pp.start + i];
                                    if (kind == FieldKind::vol) {
                                        // processor: the cell across; processorCyclic: this side's
                                        // own cell, as v1912 decomposePar writes.
                                        const label c = pp.type == "processor" ? pf.otherCell : mesh.owner[pf.orig];
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(internal[c * nc + k]);
                                    } else if (pp.type == "processor") {
                                        const double s = pf.flip ? -1.0 : 1.0;
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(s * internal[pf.orig * nc + k]);
                                    } else {
                                        // processorCyclic: the cyclic face's own value.
                                        const label rp = pm.referPatch[q];
                                        const label i0 = pf.orig - mesh.patches[rp].start;
                                        if (pv[rp].empty())
                                            throw std::runtime_error(path + ": cyclic patch without values");
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(pv[rp][i0 * nc + k]);
                                    }
                                }
                            }
                        }
                        out.patches.push_back(std::move(pd));
                    }
                    const fs::path pdir = root / ("processor" + std::to_string(p)) / t;
                    fs::create_directories(pdir, ec);
                    io::writeField((pdir / name).string(), out, t, opts);
                }
            }
            if (fs::is_directory(tdir / "uniform", ec))
                for (int p = 0; p < nProcs; ++p)
                    copyDir(tdir / "uniform", root / ("processor" + std::to_string(p)) / t / "uniform");
            for (int p = 0; p < nProcs; ++p) std::cout << "Processor " << p << ": field transfer\n";
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela decomposePar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// ------------------------------------------------------------ reconstructPar

int runReconstructPar(const std::vector<std::string>& argv) {
    Args a;
    try {
        if (!parseArgs(argv, a, "reconstructPar", false)) return 0;
        const fs::path root(a.caseDir);
        std::error_code ec;
        int nProcs = 0;
        while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
        if (nProcs == 0) throw std::runtime_error("No processor* directories found in " + a.caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(a.caseDir), &extras);
        struct Proc {
            PolyMesh mesh;
            io::MeshExtras extras;
            std::vector<label> cellAddr, pointAddr, faceAddr, patchAddr;
        };
        std::vector<Proc> procs(static_cast<std::size_t>(nProcs));
        for (int p = 0; p < nProcs; ++p) {
            const std::string d = (root / ("processor" + std::to_string(p)) / "constant/polyMesh").string();
            procs[p].mesh = io::readPolyMesh(d, &procs[p].extras, false);
            procs[p].cellAddr = io::readSetLabels(d + "/cellProcAddressing");
            procs[p].faceAddr = io::readSetLabels(d + "/faceProcAddressing");
            procs[p].pointAddr = io::readSetLabels(d + "/pointProcAddressing");
            procs[p].patchAddr = io::readSetLabels(d + "/boundaryProcAddressing");
        }
        std::cout << "Reconstructing fields for mesh region0\n";
        const io::ControlDict control = io::readControlDict(a.caseDir);
        const io::WriteOptions opts = control.writeOptions();
        // Times: those of processor0.
        const fs::path p0 = root / "processor0";
        std::vector<std::string> times;
        {
            const auto all = io::listTimes(p0.string());
            if (a.latest) {
                if (!all.empty()) times.push_back(all.back().name);
            } else if (!a.time.empty()) {
                io::ControlDict c0 = control;
                times = selectTimes(p0.string(), c0, false, false, a.time);
            } else {
                // v1912 leaves 0/ out unless -withZero (-noZero wins).
                for (const auto& t : all)
                    if (t.value != 0 || (a.withZero && !a.noZero)) times.push_back(t.name);
            }
        }
        if (times.empty()) std::cout << "No times selected\n";
        for (const std::string& t : times) {
            if (a.newTimes && fs::is_directory(root / t, ec)) continue;
            std::cout << "\nTime = " << t << "\n\n";
            const fs::path tdir = root / t;
            fs::create_directories(tdir, ec);
            for (const auto& [name, cls] : fieldsIn(p0 / t)) {
                if (!a.fields.empty() && std::find(a.fields.begin(), a.fields.end(), name) == a.fields.end()) continue;
                const FieldKind kind = kindOf(cls);
                const int nc = io::fieldComponents(cls);
                const std::size_t nValues =
                    static_cast<std::size_t>(kind == FieldKind::vol       ? mesh.nCells
                                             : kind == FieldKind::surface ? mesh.nInternalFaces()
                                                                          : mesh.nPoints());
                io::FieldData out;
                out.internal.assign(nValues * nc, 0.0);
                out.internalUniform = false;
                const std::size_t nPatches = mesh.patches.size();
                std::vector<io::PatchFieldData> pds(nPatches);
                std::vector<bool> haveDict(nPatches, false);
                std::vector<std::vector<ListEntry>> le(nPatches);
                std::vector<std::vector<std::vector<double>>> lv(nPatches);
                for (std::size_t q = 0; q < nPatches; ++q) {
                    pds[q].name = mesh.patches[q].name;
                    pds[q].valueUniform = false;
                }
                for (int p = 0; p < nProcs; ++p) {
                    const Proc& pr = procs[p];
                    std::vector<label> sizes;
                    for (const auto& patch : pr.mesh.patches) sizes.push_back(patch.size);
                    const std::string path = (root / ("processor" + std::to_string(p)) / t / name).string();
                    if (!io::fileExists(path)) throw std::runtime_error("missing " + path);
                    const long long nv = kind == FieldKind::vol       ? pr.mesh.nCells
                                         : kind == FieldKind::surface ? pr.mesh.nInternalFaces()
                                                                      : pr.mesh.nPoints();
                    const io::FieldData f =
                        io::readField(path, &pr.extras.patches, kind == FieldKind::point ? nullptr : &sizes, nv);
                    if (p == 0) {
                        out.name = f.name;
                        out.className = f.className;
                        out.nComponents = f.nComponents;
                        out.dimensions = f.dimensions;
                        out.extra = f.extra;
                    }
                    const auto in = f.internalValues(static_cast<std::size_t>(nv));
                    if (kind == FieldKind::vol) {
                        for (std::size_t i = 0; i < pr.cellAddr.size(); ++i)
                            for (int k = 0; k < nc; ++k) out.internal[pr.cellAddr[i] * nc + k] = in[i * nc + k];
                    } else if (kind == FieldKind::point) {
                        for (std::size_t i = 0; i < pr.pointAddr.size(); ++i)
                            for (int k = 0; k < nc; ++k) out.internal[pr.pointAddr[i] * nc + k] = in[i * nc + k];
                    } else {
                        for (label i = 0; i < pr.mesh.nInternalFaces(); ++i) {
                            const label g = pr.faceAddr[i] - 1;
                            for (int k = 0; k < nc; ++k) out.internal[g * nc + k] = in[i * nc + k];
                        }
                    }
                    for (std::size_t q = 0; q < pr.mesh.patches.size(); ++q) {
                        const Patch& pp = pr.mesh.patches[q];
                        const label orig = q < pr.patchAddr.size() ? pr.patchAddr[q] : -1;
                        const io::PatchFieldData& src = f.patches[q];
                        if (orig < 0) {
                            // Surface fields: the owner side holds the internal face value.
                            if (kind == FieldKind::surface && pp.type == "processor") {
                                const auto v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                                for (label i = 0; i < pp.size; ++i) {
                                    const label g = pr.faceAddr[pp.start + i];
                                    if (g > 0)
                                        for (int k = 0; k < nc; ++k) out.internal[(g - 1) * nc + k] = v[i * nc + k];
                                }
                            } else if (kind == FieldKind::surface && pp.type == "processorCyclic") {
                                const auto v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                                std::string refer;
                                pr.extras.patches[q].dict.readIfPresent("referPatch", refer);
                                for (std::size_t r = 0; r < nPatches; ++r) {
                                    if (mesh.patches[r].name != refer) continue;
                                    auto& dst = pds[r];
                                    if (dst.value.empty())
                                        dst.value.assign(static_cast<std::size_t>(mesh.patches[r].size) * nc, 0.0);
                                    for (label i = 0; i < pp.size; ++i) {
                                        const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - mesh.patches[r].start;
                                        for (int k = 0; k < nc; ++k) dst.value[g * nc + k] = v[i * nc + k];
                                    }
                                }
                            }
                            continue;
                        }
                        auto& dst = pds[orig];
                        const auto n = static_cast<std::size_t>(mesh.patches[orig].size);
                        if (!haveDict[orig] && (pp.size > 0 || p == nProcs - 1)) {
                            haveDict[orig] = true;
                            const bool hadValue = !dst.value.empty();
                            std::vector<double> keep = dst.value;
                            dst.type = src.type;
                            dst.dict = src.dict;
                            dst.hasValue = src.hasValue || hadValue;
                            if (kind == FieldKind::point) {
                                dst.value = src.value;
                                dst.valueUniform = src.valueUniform;
                            } else if (src.type == "empty") {
                                dst.value.clear();  // surface fields keep `value nonuniform 0()`
                            } else {
                                dst.value = hadValue ? keep : std::vector<double>(dst.hasValue ? n * nc : 0, 0.0);
                                le[orig] = listEntries(src.dict);
                                for (const auto& e : le[orig]) lv[orig].push_back(std::vector<double>(n * e.nc, 0.0));
                            }
                        }
                        if (kind == FieldKind::point || pp.size == 0 || dst.type == "empty") continue;
                        const label o0 = mesh.patches[orig].start;
                        const auto v =
                            src.hasValue ? f.patchValues(q, static_cast<std::size_t>(pp.size)) : std::vector<double>();
                        if (dst.value.size() < n * nc && src.hasValue)
                            dst.value.assign(n * nc, 0.0), dst.hasValue = true;
                        for (label i = 0; i < pp.size; ++i) {
                            const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - o0;
                            if (src.hasValue)
                                for (int k = 0; k < nc; ++k) dst.value[g * nc + k] = v[i * nc + k];
                        }
                        for (std::size_t e = 0; e < le[orig].size(); ++e) {
                            const int enc = le[orig][e].nc;
                            const auto ev =
                                io::readPatchEntry(src.dict, le[orig][e].key, enc, static_cast<std::size_t>(pp.size));
                            for (label i = 0; i < pp.size; ++i) {
                                const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - o0;
                                for (int k = 0; k < enc; ++k) lv[orig][e][g * enc + k] = ev[i * enc + k];
                            }
                        }
                    }
                }
                for (std::size_t q = 0; q < nPatches; ++q) {
                    for (std::size_t e = 0; e < le[q].size(); ++e)
                        pds[q].dict.setText(le[q][e].key, listText(lv[q][e], le[q][e].nc, le[q][e].type, opts));
                    if (pds[q].type.empty()) {
                        pds[q].type = mesh.patches[q].type == "empty" ? "empty" : "calculated";
                        pds[q].dict.setText("type", pds[q].type);
                    }
                    if (pds[q].type != "empty") pds[q].hasValue = pds[q].hasValue && !pds[q].value.empty();
                }
                out.patches = std::move(pds);
                std::cout << "    Reconstructing " << cls << " " << name << "\n";
                io::writeField((tdir / name).string(), out, t, opts);
            }
            if (fs::is_directory(p0 / t / "uniform", ec)) copyDir(p0 / t / "uniform", tdir / "uniform");
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela reconstructPar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
