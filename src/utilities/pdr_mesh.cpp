// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRMesh`: OpenFOAM v1912's PDRMesh (system/PDRMeshDict), the mesh
// preparation of PDRFoam cases:
//  1. the cells of the cellSet `blockedCells` are removed (fvMeshSubset):
//     the faces they expose go, pointing out of the kept cell, to the end
//     of `defaultPatch`; every volume field is subset (exposed faces take
//     the kept cell's value, then their `value` is set to zero), and so is
//     every cell/face/point set. Without -overwrite these fields and sets
//     are written to start + deltaT (the subset mesh itself is not
//     written);
//  2. the faces of each `blockedFaces` faceSet become baffles of its
//     patch (the face for its owner, the reversed face for its
//     neighbour); the faces of each `coupledFaces` set become four
//     boundary faces: the face and its reverse in `wallPatch`, the reverse
//     in `cyclicMasterPatch` and the face in its neighbour patch (faces
//     added in that order, set by set);
//  3. polyTopoChange renumbers the faces (internal faces upper-triangular,
//     boundary faces patch by patch, old faces then added ones); fields on
//     patches that had no faces are set to zero; the mesh, the fields and
//     the sets are written to start + 2 deltaT (start with -overwrite).
// A warning follows when the mesh falls apart into several regions.
//
// Zones, surface fields, sphericalTensor fields, coupled patches other than
// the baffle cyclics, faces that are in more than one set, boundary faces
// in a coupled set, baffle patches that already have faces, and patch
// types whose mapping VelaCFD has not decoded on exposed faces are refused.

#include "vela/utilities/pdr_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_subset.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "PDRMesh";

// io::writeField, with empty patch values in binary files as OpenFOAM
// writes them ("nonuniform 0", no list type).
void writeFieldFile(const std::string& path, const io::FieldData& f, const std::string& time,
                    const io::WriteOptions& wo) {
    if (!wo.binary) {
        io::writeField(path, f, time, wo);
        return;
    }
    io::FieldData g = f;
    for (io::PatchFieldData& pd : g.patches)
        if (pd.hasValue && !pd.valueUniform && pd.value.empty() && !pd.valueInPlace) {
            pd.dict.setText("value", "nonuniform 0");
            pd.valueInPlace = true;
        }
    io::writeField(path, g, time, wo);
}

const char* listTypeOf(int nc) { return nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor"; }

std::string num(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

// Wall-function patch fields as v1912 writes them (PDRMesh links the
// turbulence libraries). Returns false for other types.
bool wallFunctionForm(io::PatchFieldData& pd, const std::vector<double>& pi, int nc, label size,
                      const io::WriteOptions& wo, const std::string& where) {
    const std::string& t = pd.type;
    const io::Dictionary& d = pd.dict;
    auto scalarOr = [&](const char* k, double def) {
        if (const io::Entry* e = d.findEntry(k, false, false)) {
            if (!e->isStream() || e->stream().size() != 1 || !e->stream()[0].isNumber())
                io::refuse(kTool, where + ": " + k + " is not a number");
            return e->stream()[0].number();
        }
        return def;
    };
    io::Dictionary out;
    if (t == "epsilonWallFunction") {
        bool low = false;
        if (const io::Entry* e = d.findEntry("lowReCorrection", false, false)) {
            const std::string& v = e->stream().empty() ? std::string() : e->stream()[0].text;
            low = v == "true" || v == "on" || v == "yes" || v == "1" ||
                  (!e->stream().empty() && e->stream()[0].isNumber() && e->stream()[0].number() != 0);
        }
        out.setText("lowReCorrection", low ? "1" : "0");
        out.setText("type", t);
        pd.typeInPlace = true;
    } else if (t == "nutkWallFunction") {
        out.setText("type", t);
        out.setText("Cmu", num(scalarOr("Cmu", 0.09), wo.precision));
        out.setText("kappa", num(scalarOr("kappa", 0.41), wo.precision));
        out.setText("E", num(scalarOr("E", 9.8), wo.precision));
    } else if (t == "kqRWallFunction") {
        out.setText("type", t);
    } else if (t == "compressible::alphatWallFunction") {
        out.setText("type", t);
        out.setText("Prt", num(scalarOr("Prt", 0.85), wo.precision));
    } else {
        return false;
    }
    if (const io::Entry* v = d.findEntry("value", false, false)) {
        out.set("value", v->stream());
    } else if (t == "kqRWallFunction") {
        // zeroGradient: the cell values.
        out.setText("value", dictFieldText(pi, nc, listTypeOf(nc), wo));
    } else {
        io::refuse(kTool, where + ": " + t + " without a value");
    }
    pd.dict = std::move(out);
    pd.hasValue = true;
    pd.valueUniform = false;
    pd.value = io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(size));
    return true;
}

// Per-face entries of a patch (value included): "uniform X" or
// "nonuniform List<T> ...".
struct FaceList {
    std::string key;
    int nc;
};
std::vector<FaceList> faceLists(const io::Dictionary& d, const std::string& where) {
    std::vector<FaceList> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2) continue;
        if (t[0].isWord("nonuniform")) {
            const int nc = listComponents(t[1]);
            if (nc == 0 && !(t[1].isLabel() && t[1].number() == 0))
                io::refuse(kTool, where + "/" + e->keyword() + ": a list other than scalar/vector/tensor");
            out.push_back({e->keyword(), nc});
        } else if (t[0].isWord("uniform")) {
            int nc = 1;
            if (t[1].isPunct('(')) {
                nc = 0;
                for (std::size_t i = 2; i < t.size() && !t[i].isPunct(')'); ++i) ++nc;
            }
            out.push_back({e->keyword(), nc});
        }
    }
    return out;
}

struct SetFile {
    std::string name, cls;
    std::vector<label> labels;  // sorted
};

void writeSet(const fs::path& dir, const std::string& location, const SetFile& s, const io::WriteOptions& wo) {
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::WriteOptions so = wo;
    so.binary = false;  // OpenFOAM writes set labels as text
    std::string text = io::fileHeader(s.cls.c_str(), location, s.name, wo);
    io::appendLabelList(text, s.labels.data(), s.labels.size(), so);
    text += io::fileFooter();
    io::writeFileContents((dir / s.name).string(), text, wo.compress);
}

const char* typeArg(int nc) {
    return nc == 1   ? "double"
           : nc == 3 ? "Foam::Vector<double>"
           : nc == 6 ? "Foam::SymmTensor<double>"
                     : "Foam::Tensor<double>";
}

}  // namespace

int runPDRMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela PDRMesh [-case <dir>] [-overwrite]\n"
                             "Mesh and field preparation utility for PDR type simulations, as OpenFOAM's PDRMesh.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela PDRMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // points at writePrecision
        const StartTime s0 = startTimeOf(control, caseDir);
        const io::TimeDir start{s0.value, s0.name};
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / "polyMesh" / "faces", ec) ||
                fs::exists(root / t.name / "polyMesh" / "points", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << start.name << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const auto* zl : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            if (!zl->empty()) io::refuse(kTool, "a mesh with zones");
        const label nCells = mesh.nCells, nInternal = mesh.nInternalFaces(), nFaces = mesh.nFaces();
        const std::size_t nPatches = mesh.patches.size();

        io::ParseOptions po;
        po.caseDir = caseDir;
        const std::string dictPath = (root / "system" / "PDRMeshDict").string();
        if (!io::fileExists(dictPath)) throw std::runtime_error("cannot find file " + dictPath);
        const io::Dictionary dict = io::readDictionary(dictPath, po);
        const auto setsAndPatches = dict.get<std::vector<std::array<std::string, 2>>>("blockedFaces");
        struct Coupled {
            std::string set, wall, cyclic;
        };
        std::vector<Coupled> coupled;
        for (const io::Entry* e : dict.subDict("coupledFaces").entries()) {
            if (!e->isDict()) continue;
            coupled.push_back({e->keyword(), e->dict().get<std::string>("wallPatch"),
                               e->dict().get<std::string>("cyclicMasterPatch")});
        }
        for (const auto& sp : setsAndPatches)
            std::cout << "Faces in faceSet " << sp[0] << " become baffles in patch " << sp[1] << "\n";
        for (const Coupled& c : coupled)
            std::cout << "Faces in faceSet " << c.set << " become coupled baffles in patch " << c.wall << "\n";
        const std::string defaultPatch = dict.get<std::string>("defaultPatch");
        std::cout << "Faces that get exposed become boundary faces in patch " << defaultPatch << "\n";
        const std::string blockedSetName = dict.get<std::string>("blockedCells");
        std::cout << "Reading blocked cells from cellSet " << blockedSetName << "\n";

        auto findPatch = [&](const std::string& name) {
            for (std::size_t q = 0; q < nPatches; ++q)
                if (mesh.patches[q].name == name) return static_cast<label>(q);
            std::string names;
            for (const Patch& p : mesh.patches) names += (names.empty() ? "" : " ") + p.name;
            throw std::runtime_error("Illegal patch " + name + "\nValid patches are " + std::to_string(nPatches) + "(" +
                                     names + ")");
        };
        const fs::path setsDir = fs::path(pmDir) / "sets";
        auto readSet = [&](const std::string& name, label limit) {
            const fs::path p = setsDir / name;
            if (!fs::exists(p, ec) && !fs::exists(p.string() + ".gz", ec))
                throw std::runtime_error("cannot find set " + p.string());
            std::vector<label> l = io::readSetLabels(p.string());
            for (label x : l)
                if (x < 0 || x >= limit)
                    throw std::runtime_error(p.string() + ": label " + std::to_string(x) + " out of range");
            return l;
        };
        // Per face the patch of its baffles.
        std::vector<label> wantedPatch(static_cast<std::size_t>(nFaces), -1);
        for (const auto& sp : setsAndPatches) {
            const std::vector<label> fset = readSet(sp[0], nFaces);
            const label patchi = findPatch(sp[1]);
            for (label f : fset) {
                if (wantedPatch[static_cast<std::size_t>(f)] != -1)
                    throw std::runtime_error("Face " + std::to_string(f) + " is in faceSet " + sp[0] +
                                             " destined for patch " + sp[1] + " but also in patch " +
                                             std::to_string(wantedPatch[static_cast<std::size_t>(f)]));
                wantedPatch[static_cast<std::size_t>(f)] = patchi;
            }
        }
        std::vector<label> coupledWanted(static_cast<std::size_t>(nFaces), -1),
            half0(static_cast<std::size_t>(nFaces), -1), half1(static_cast<std::size_t>(nFaces), -1);
        std::vector<char> cyclicBaffle(nPatches, 0);
        for (const Coupled& c : coupled) {
            const label cyc = findPatch(c.cyclic);
            if (mesh.patches[static_cast<std::size_t>(cyc)].type != "cyclic")
                throw std::runtime_error("patch " + c.cyclic + " is not a cyclic patch");
            std::string nb;
            if (const io::Entry* e =
                    extras.patches[static_cast<std::size_t>(cyc)].dict.findEntry("neighbourPatch", false, false))
                if (e->isStream() && !e->stream().empty()) nb = e->stream()[0].text;
            const label cycSlave = findPatch(nb);
            cyclicBaffle[static_cast<std::size_t>(cyc)] = cyclicBaffle[static_cast<std::size_t>(cycSlave)] = 1;
            const std::vector<label> fset = readSet(c.set, nFaces);
            const label patchi = findPatch(c.wall);
            for (label f : fset) {
                if (coupledWanted[static_cast<std::size_t>(f)] != -1)
                    throw std::runtime_error("Face " + std::to_string(f) + " is in faceSet " + c.set +
                                             " destined for patch " + c.wall + " but also in patch " +
                                             std::to_string(coupledWanted[static_cast<std::size_t>(f)]));
                coupledWanted[static_cast<std::size_t>(f)] = patchi;
                half0[static_cast<std::size_t>(f)] = cyc;
                half1[static_cast<std::size_t>(f)] = cycSlave;
            }
        }
        for (std::size_t q = 0; q < nPatches; ++q) {
            const std::string& ty = mesh.patches[q].type;
            // Coupled patches without faces are left as they are.
            if (((ty == "cyclic" && !cyclicBaffle[q]) || ty == "processor" || ty == "processorCyclic" ||
                 ty == "cyclicAMI" || ty == "cyclicACMI" || ty == "cyclicSlip" || ty == "cyclicPeriodicAMI" ||
                 ty == "nonConformalCyclic") &&
                mesh.patches[q].size > 0)
                io::refuse(kTool, ty + " patch " + mesh.patches[q].name);
            if (cyclicBaffle[q] && mesh.patches[q].size > 0)
                io::refuse(kTool, "cyclic baffle patch " + mesh.patches[q].name + " that already has faces");
        }
        const label defaultPatchi = findPatch(defaultPatch);
        {
            const std::string& ty = mesh.patches[static_cast<std::size_t>(defaultPatchi)].type;
            if (ty != "patch" && ty != "wall" && ty != "symmetry" && ty != "symmetryPlane")
                io::refuse(kTool, "defaultPatch " + defaultPatch + " of type " + ty);
        }

        // 1. Subset.
        std::vector<char> keep(static_cast<std::size_t>(nCells), 1);
        for (label c : readSet(blockedSetName, nCells)) keep[static_cast<std::size_t>(c)] = 0;
        MeshSubset sub;
        subsetCells(mesh, keep, sub);
        std::vector<SubsetFace> exposed;
        for (label f = 0; f < nInternal; ++f) {
            const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            if (o != n) exposed.push_back({f, n});
        }
        for (std::size_t q = 0; q < nPatches; ++q) {
            SubsetPatch sp;
            sp.patch = mesh.patches[q];
            sp.info = extras.patches[q];
            sp.orig = static_cast<int>(q);
            sp.patch.start = static_cast<label>(sub.faces.size());
            for (label i = 0; i < mesh.patches[q].size; ++i) {
                const label f = mesh.patches[q].start + i;
                if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                    sub.faces.push_back({f, false});
            }
            if (static_cast<label>(q) == defaultPatchi && !exposed.empty()) {
                sp.firstExposed = static_cast<label>(sub.faces.size());
                sub.faces.insert(sub.faces.end(), exposed.begin(), exposed.end());
            }
            sp.patch.size = static_cast<label>(sub.faces.size()) - sp.patch.start;
            sub.patches.push_back(sp);
        }
        finishSubset(mesh, extras, sub);
        const PolyMesh& sm = sub.mesh;
        const label sNFaces = sm.nFaces(), sNInternal = sm.nInternalFaces();
        const SubsetPatch& dp = sub.patches[static_cast<std::size_t>(defaultPatchi)];
        const label nExposed = dp.firstExposed >= 0 ? dp.patch.start + dp.patch.size - dp.firstExposed : 0;
        // Subset face -> original face.
        std::vector<label> faceMap(static_cast<std::size_t>(sNFaces));
        for (label f = 0; f < sNFaces; ++f)
            faceMap[static_cast<std::size_t>(f)] = sub.faces[static_cast<std::size_t>(f)].orig;

        // Fields of the start time.
        const fs::path tdir = root / start.name;
        std::map<std::string, std::string> found;
        if (fs::is_directory(tdir, ec)) found = fieldsIn(tdir, true);
        auto isBackup = [](const std::string& n) {
            if (!n.empty() && n.back() == '~') return true;
            const auto dot = n.rfind('.');
            if (dot == std::string::npos) return false;
            const std::string ext = n.substr(dot + 1);
            return ext == "bak" || ext == "BAK" || ext == "old" || ext == "save";
        };
        static const std::vector<std::string> classOrder = {
            "volScalarField", "volVectorField", "volSphericalTensorField", "volSymmTensorField", "volTensorField"};
        std::vector<std::pair<std::string, std::string>> fieldList;  // name, class in OpenFOAM's order
        for (const auto& [name, cls] : found) {
            if (isBackup(name)) continue;
            if (kindOf(cls) == FieldKind::surface) io::refuse(kTool, (tdir / name).string() + ": surface fields");
            if (cls == "volSphericalTensorField") io::refuse(kTool, (tdir / name).string() + ": " + cls);
        }
        for (const std::string& cls : classOrder)
            for (const auto& [name, c] : found)
                if (c == cls && !isBackup(name)) fieldList.emplace_back(name, cls);

        // Patch types allowed to receive exposed faces, and those whose
        // mapping (through mixedFvPatchField's) warns about them.
        static const std::set<std::string> exposedOk = {
            "fixedValue",    "zeroGradient", "calculated",  "uniformInletOutlet", "noSlip",    "slip",
            "fixedGradient", "mixed",        "inletOutlet", "outletInlet",        "advective", "waveTransmissive"};
        static const std::set<std::string> mixedWarn = {"mixed", "inletOutlet", "outletInlet", "advective",
                                                        "waveTransmissive"};
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        struct Field {
            std::string name, cls;
            io::FieldData data;  // on the subset mesh
        };
        std::vector<Field> fields;
        std::string lastCls;
        for (const auto& [name, cls] : fieldList) {
            const std::string path = (tdir / name).string();
            io::FieldData f = io::readField(path, &extras.patches, &sizes, nCells);
            const int nc = f.nComponents;
            const std::vector<double> internal = f.internalValues(static_cast<std::size_t>(nCells));
            if (cls != lastCls) std::cout << "Subsetting " << cls << "\n";
            lastCls = cls;
            std::cout << "    " << name << "\n";
            // As OpenFOAM holds and writes the patch fields.
            for (std::size_t q = 0; q < nPatches; ++q) {
                const Patch& mp = mesh.patches[q];
                std::vector<double> pi;
                for (label i = 0; i < mp.size; ++i) {
                    const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
                    for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                }
                const std::string where = path + ": patch " + mp.name;
                if (!wallFunctionForm(f.patches[q], pi, nc, mp.size, wo, where))
                    writtenForm(f.patches[q], pi, nc, mp.size, true, wo, where, kTool, name);
            }
            const std::string& dtype = f.patches[static_cast<std::size_t>(defaultPatchi)].type;
            if (nExposed > 0) {
                if (!exposedOk.count(dtype))
                    io::refuse(kTool, path + ": exposed faces in patch " + defaultPatch + " of type " + dtype);
                if (mixedWarn.count(dtype))
                    std::cout
                        << "--> FOAM Warning : \n    From function Foam::mixedFvPatchField<Type>::mixedFvPatchField("
                           "const Foam::mixedFvPatchField<Type>&, const Foam::fvPatch&, const "
                           "Foam::DimensionedField<Type, Foam::volMesh>&, const Foam::fvPatchFieldMapper&) [with Type "
                           "= "
                        << typeArg(nc)
                        << "]\n    in file fields/fvPatchFields/basic/mixed/mixedFvPatchField.C at line 80\n    On "
                           "field subset"
                        << name << " patch " << defaultPatch
                        << " patchField mixed : mapper does not map all values.\n    To avoid this warning fully "
                           "specify the mapping in derived patch fields.\n";
            }
            io::FieldData o = subsetField(f, mesh, sub, path, wo, kTool, false);
            o.name = name;
            // Exposed faces: value zero.
            io::PatchFieldData& pd = o.patches[static_cast<std::size_t>(defaultPatchi)];
            if (nExposed > 0 && pd.hasValue) {
                std::vector<double> v =
                    io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(dp.patch.size));
                for (label i = dp.firstExposed - dp.patch.start; i < dp.patch.size; ++i)
                    for (int k = 0; k < nc; ++k) v[static_cast<std::size_t>(i * nc + k)] = 0;
                pd.value = v;
                pd.valueUniform = false;
                pd.dict.setText("value", dictFieldText(v, nc, listTypeOf(nc), wo));
            }
            fields.push_back({name, cls, std::move(o)});
        }

        // Sets: subset.
        std::vector<SetFile> sets;
        std::map<std::string, std::vector<std::string>> setNames;  // class -> names (sorted)
        if (fs::is_directory(setsDir, ec)) {
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                if (isBackup(name)) continue;
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls == "cellSet" || cls == "faceSet" || cls == "pointSet") setNames[cls].push_back(name);
            }
        }
        for (const char* cls : {"cellSet", "faceSet", "pointSet"}) {
            auto it = setNames.find(cls);
            if (it == setNames.end()) continue;
            std::sort(it->second.begin(), it->second.end());
            std::cout << "Reading " << cls << ":";
            for (const std::string& n : it->second) std::cout << " " << n;
            std::cout << "\n";
            for (const std::string& n : it->second) {
                std::cout << "Subsetting " << cls << " " << n << "\n";
                const std::string c = cls;
                const label limit = c == "cellSet" ? nCells : c == "faceSet" ? nFaces : mesh.nPoints();
                std::vector<char> in(static_cast<std::size_t>(limit), 0);
                for (label x : readSet(n, limit)) in[static_cast<std::size_t>(x)] = 1;
                const std::vector<label>& map = c == "cellSet" ? sub.cellMap : c == "faceSet" ? faceMap : sub.pointMap;
                SetFile s{n, c, {}};
                for (std::size_t i = 0; i < map.size(); ++i)
                    if (in[static_cast<std::size_t>(map[i])]) s.labels.push_back(static_cast<label>(i));
                sets.push_back(std::move(s));
            }
        }

        const std::string time1 = overwrite ? start.name : io::timeName(start.value + control.deltaT, control);
        const double time1Value = overwrite ? start.value : start.value + control.deltaT;
        std::cout << "Writing mesh without blockedCells to time " << num(time1Value, 6) << "\n";
        if (!overwrite) {
            fs::create_directories(root / time1, ec);
            for (const Field& f : fields) writeFieldFile((root / time1 / f.name).string(), f.data, time1, wo);
            for (const SetFile& s : sets) writeSet(root / time1 / "polyMesh" / "sets", time1 + "/polyMesh/sets", s, wo);
        }

        // 2. Baffles.
        std::vector<label> sWanted(static_cast<std::size_t>(sNFaces)), sCoupled(static_cast<std::size_t>(sNFaces)),
            sHalf0(static_cast<std::size_t>(sNFaces)), sHalf1(static_cast<std::size_t>(sNFaces));
        for (label f = 0; f < sNFaces; ++f) {
            const std::size_t o = static_cast<std::size_t>(faceMap[static_cast<std::size_t>(f)]);
            sWanted[static_cast<std::size_t>(f)] = wantedPatch[o];
            sCoupled[static_cast<std::size_t>(f)] = coupledWanted[o];
            sHalf0[static_cast<std::size_t>(f)] = half0[o];
            sHalf1[static_cast<std::size_t>(f)] = half1[o];
            if (wantedPatch[o] >= 0 && coupledWanted[o] >= 0)
                io::refuse(kTool, "face " + std::to_string(o) + " in both a blocked and a coupled faceSet");
            if (coupledWanted[o] >= 0 && f >= sNInternal)
                io::refuse(kTool, "boundary face " + std::to_string(o) +
                                      " in a coupled faceSet (OpenFOAM reads past its "
                                      "neighbour list)");
        }
        std::vector<TopoFace> tf(static_cast<std::size_t>(sNFaces));
        std::vector<label> oldPatchOf(static_cast<std::size_t>(sNFaces), -1);
        for (std::size_t q = 0; q < sm.patches.size(); ++q)
            for (label i = 0; i < sm.patches[q].size; ++i)
                oldPatchOf[static_cast<std::size_t>(sm.patches[q].start + i)] = static_cast<label>(q);
        for (label f = 0; f < sNFaces; ++f) {
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            t.v.assign(sm.face(f), sm.face(f) + sm.faceSize(f));
            t.own = sm.owner[static_cast<std::size_t>(f)];
            t.nei = f < sNInternal ? sm.neighbour[static_cast<std::size_t>(f)] : -1;
            t.patch = oldPatchOf[static_cast<std::size_t>(f)];
            t.master = f;
        }
        std::vector<char> modified(static_cast<std::size_t>(sNFaces), 0);
        auto reversed = [](std::vector<label> v) {
            std::reverse(v.begin() + 1, v.end());
            return v;
        };
        auto modifyOrAdd = [&](const std::vector<label>& v, label f, label own, label patch) {
            if (!modified[static_cast<std::size_t>(f)]) {
                modified[static_cast<std::size_t>(f)] = 1;
                TopoFace& t = tf[static_cast<std::size_t>(f)];
                t.v = v;
                t.own = own;
                t.nei = -1;
                t.patch = patch;
            } else {
                TopoFace t;
                t.v = v;
                t.own = own;
                t.patch = patch;
                t.master = f;
                tf.push_back(std::move(t));
            }
        };
        std::vector<std::vector<label>> origVerts(static_cast<std::size_t>(sNFaces));
        for (label f = 0; f < sNFaces; ++f)
            origVerts[static_cast<std::size_t>(f)].assign(sm.face(f), sm.face(f) + sm.faceSize(f));
        auto nei = [&](label f) { return sm.neighbour[static_cast<std::size_t>(f)]; };
        auto own = [&](label f) { return sm.owner[static_cast<std::size_t>(f)]; };
        for (label f = 0; f < sNFaces; ++f) {
            const label p = sCoupled[static_cast<std::size_t>(f)];
            if (p < 0) continue;
            modifyOrAdd(origVerts[static_cast<std::size_t>(f)], f, own(f), p);
            if (f < sNInternal) modifyOrAdd(reversed(origVerts[static_cast<std::size_t>(f)]), f, nei(f), p);
        }
        for (label f = 0; f < sNFaces; ++f) {
            const label p = sHalf0[static_cast<std::size_t>(f)];
            if (p < 0) continue;
            modifyOrAdd(reversed(origVerts[static_cast<std::size_t>(f)]), f, nei(f), p);
        }
        for (label f = 0; f < sNFaces; ++f) {
            const label p = sHalf1[static_cast<std::size_t>(f)];
            if (p < 0 || f >= sNInternal) continue;
            modifyOrAdd(origVerts[static_cast<std::size_t>(f)], f, own(f), p);
        }
        std::cout << "faceZone:createBaffle 0()\n";
        for (label f = 0; f < sNFaces; ++f) {
            const label p = sWanted[static_cast<std::size_t>(f)];
            if (p < 0) continue;
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            t.v = origVerts[static_cast<std::size_t>(f)];
            t.own = own(f);
            t.nei = -1;
            t.patch = p;
            if (f < sNInternal) {
                TopoFace a;
                a.v = reversed(origVerts[static_cast<std::size_t>(f)]);
                a.own = nei(f);
                a.patch = p;
                a.master = f;
                tf.push_back(std::move(a));
            }
        }
        // Patches receiving baffle faces must have had none (their fields
        // are then reset to zero; other patches only lose faces).
        std::vector<label> oldSize(sm.patches.size());
        for (std::size_t q = 0; q < sm.patches.size(); ++q) oldSize[q] = sm.patches[q].size;
        for (label i = 0; i < static_cast<label>(tf.size()); ++i) {
            const TopoFace& t = tf[static_cast<std::size_t>(i)];
            if (t.patch < 0) continue;
            const bool moved = i >= sNFaces || oldPatchOf[static_cast<std::size_t>(i)] != t.patch;
            if (moved && oldSize[static_cast<std::size_t>(t.patch)] > 0)
                io::refuse(kTool, "baffle faces into patch " + sm.patches[static_cast<std::size_t>(t.patch)].name +
                                      " that already has faces");
        }
        const TopoResult r = changeMesh(sm, tf, std::vector<char>(static_cast<std::size_t>(sm.nCells), 0),
                                        std::vector<char>(sm.points.size(), 0));
        const PolyMesh& out = r.mesh;
        if (r.cellMap.size() != static_cast<std::size_t>(sm.nCells) || r.pointMap.size() != sm.points.size())
            throw std::runtime_error("internal error: cells or points changed");
        std::vector<label> newFrom(static_cast<std::size_t>(out.nFaces()), -1);  // new face -> topo face index
        for (std::size_t fi = 0; fi < r.reverseFaceMap.size(); ++fi)
            if (r.reverseFaceMap[fi] >= 0)
                newFrom[static_cast<std::size_t>(r.reverseFaceMap[fi])] = static_cast<label>(fi);

        // 3. Fields on the new mesh.
        for (Field& fd : fields) {
            io::FieldData& f = fd.data;
            const int nc = f.nComponents;
            for (std::size_t q = 0; q < out.patches.size(); ++q) {
                const Patch& np = out.patches[q];
                io::PatchFieldData& pd = f.patches[q];
                const std::string where = (tdir / fd.name).string() + ": patch " + np.name;
                if (pd.type == "empty" || io::isConstraintPatchType(pd.type)) continue;
                if (oldSize[q] == 0) {
                    // initCreatedPatches: zero.
                    for (const FaceList& e : faceLists(pd.dict, where))
                        if (e.key != "value" && np.size > 0)
                            io::refuse(kTool, where + ": per-face entry " + e.key + " on a patch that gets baffles");
                    if (!pd.dict.findEntry("value", false, false)) continue;
                    std::vector<double> v(static_cast<std::size_t>(np.size * nc), 0.0);
                    pd.value = v;
                    pd.valueUniform = false;
                    pd.dict.setText("value", dictFieldText(v, nc, listTypeOf(nc), wo));
                    continue;
                }
                if (np.size == oldSize[q]) continue;  // nothing moved (faces keep their order)
                const Patch& op = sm.patches[q];
                for (const FaceList& e : faceLists(pd.dict, where)) {
                    const int enc = e.nc == 0 ? nc : e.nc;
                    const std::vector<double> full =
                        io::readPatchEntry(pd.dict, e.key, enc, static_cast<std::size_t>(op.size));
                    std::vector<double> v;
                    for (label i = 0; i < np.size; ++i) {
                        const label fi = newFrom[static_cast<std::size_t>(np.start + i)];
                        const label li = fi - op.start;
                        if (fi < 0 || fi >= sNFaces || li < 0 || li >= op.size)
                            throw std::runtime_error("internal error: face mapping of patch " + np.name);
                        for (int k = 0; k < enc; ++k) v.push_back(full[static_cast<std::size_t>(li * enc + k)]);
                    }
                    pd.dict.setText(e.key, dictFieldText(v, enc, listTypeOf(enc), wo));
                    if (e.key == "value") {
                        pd.value = v;
                        pd.valueUniform = false;
                    }
                }
            }
        }
        // Sets: renumbered.
        for (SetFile& s : sets) {
            std::vector<label> l;
            if (s.cls == "faceSet") {
                for (label x : s.labels) {
                    const label n = r.reverseFaceMap[static_cast<std::size_t>(x)];
                    if (n >= 0) l.push_back(n);
                }
            } else {
                l = s.labels;  // cells and points keep their numbers
            }
            std::sort(l.begin(), l.end());
            s.labels = std::move(l);
        }

        const std::string time2 = overwrite ? start.name : io::timeName(start.value + 2 * control.deltaT, control);
        const double time2Value = overwrite ? start.value : start.value + control.deltaT + control.deltaT;
        std::cout << "Writing mesh with split blockedFaces to time " << num(time2Value, 6) << "\n";
        const fs::path outDir = root / time2 / "polyMesh";
        const std::string location = time2 + "/polyMesh";
        io::MeshExtras ox = sub.extras;
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        for (const SetFile& s : sets) writeSet(outDir / "sets", location + "/sets", s, wo);
        for (const Field& f : fields) writeFieldFile((root / time2 / f.name).string(), f.data, time2, wo);

        // regionSplit: cells connected through internal faces and cyclics.
        {
            std::vector<label> parent(static_cast<std::size_t>(out.nCells));
            std::iota(parent.begin(), parent.end(), 0);
            std::function<label(label)> findRoot = [&](label x) {
                while (parent[static_cast<std::size_t>(x)] != x) {
                    parent[static_cast<std::size_t>(x)] =
                        parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                    x = parent[static_cast<std::size_t>(x)];
                }
                return x;
            };
            auto unite = [&](label a, label b) {
                a = findRoot(a);
                b = findRoot(b);
                if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
            };
            for (label fi = 0; fi < out.nInternalFaces(); ++fi)
                unite(out.owner[static_cast<std::size_t>(fi)], out.neighbour[static_cast<std::size_t>(fi)]);
            for (std::size_t q = 0; q < out.patches.size(); ++q) {
                if (out.patches[q].type != "cyclic") continue;
                std::string nb;
                if (const io::Entry* e = ox.patches[q].dict.findEntry("neighbourPatch", false, false))
                    if (e->isStream() && !e->stream().empty()) nb = e->stream()[0].text;
                for (std::size_t q2 = 0; q2 < out.patches.size(); ++q2) {
                    if (out.patches[q2].name != nb) continue;
                    if (out.patches[q2].size != out.patches[q].size)
                        throw std::runtime_error("cyclic patches " + out.patches[q].name + " and " + nb +
                                                 " have different sizes");
                    for (label i = 0; i < out.patches[q].size; ++i)
                        unite(out.owner[static_cast<std::size_t>(out.patches[q].start + i)],
                              out.owner[static_cast<std::size_t>(out.patches[q2].start + i)]);
                }
            }
            std::set<label> roots;
            for (label c = 0; c < out.nCells; ++c) roots.insert(findRoot(c));
            if (roots.size() > 1) {
                std::cout
                    << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file PDRMesh.C at "
                       "line 1258\n    Removing blocked faces and cells created "
                    << roots.size()
                    << " regions that are not connected via a face.\n    This is not supported in solvers.\n    "
                       "Use\n\n    splitMeshRegions <root> <case> -largestOnly\n\n    to extract a single region of "
                       "the mesh.\n    This mesh will be written to a new timedirectory so might have to be moved "
                       "back to constant/\n\n";
                if (control.startFrom != "latestTime")
                    std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file PDRMesh.C "
                                 "at line 1274\n    To run splitMeshRegions please set your startFrom entry to "
                                 "latestTime\n";
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela PDRMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
