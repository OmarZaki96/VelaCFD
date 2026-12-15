// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela renumberMesh`: renumbers the cells to reduce the bandwidth, as
// OpenFOAM's renumberMesh does with its default CuthillMcKee method:
//  - cells: breadth-first from the first cell of fewest neighbours (among
//    the cells not yet numbered), each cell's neighbours in index order;
//  - internal faces in upper-triangular order of the new cells, turned
//    round where the new owner would be the higher cell; boundary faces and
//    points keep their order;
//  - zones and sets renumbered (zones sorted, face zone flips follow turned
//    faces; sets in the order of their old labels);
//  - the start time's volume, surface and point fields mapped (surface
//    values are not negated on turned faces) and written back as OpenFOAM
//    writes them; the mesh at writePrecision, snappyHexMesh's cellLevel
//    renumbered with the cells.

#include "vela/utilities/renumber_mesh.hpp"

#include <algorithm>
#include <cstring>
#include <deque>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "renumberMesh";

bool backupName(const std::string& name) {
    if (!name.empty() && name.back() == '~') return true;
    for (const char* ext : {".bak", ".BAK", ".old", ".save"})
        if (name.size() > std::strlen(ext) && name.compare(name.size() - std::strlen(ext), std::string::npos, ext) == 0)
            return true;
    return false;
}


// True when the Function1 entry `key` is constant in time.
bool isConstantFunction1(const io::Dictionary& d, const std::string& key, int nc) {
    if (nc == 1) return fv::Function1<scalar>::New(key, d)->isConstant();
    if (nc == 3) return fv::Function1<Vec3>::New(key, d)->isConstant();
    io::refuse(kTool, d.sourceName() + ": uniformValue of a " + std::to_string(nc) + "-component point field");
}

// Point patch fields of a renumbered mesh (points keep their numbers): the
// written form of each type as pointPatchField::New builds it, with
// uniformFixedValue (fvMotionSolvers) evaluated where OpenFOAM does.
void renumberPointPatches(io::FieldData& f, const std::string& cls, const PolyMesh& mesh,
                          const std::vector<std::string>& libNames, double t, const io::WriteOptions& wo,
                          const std::string& path) {
    const int nc = f.nComponents;
    const char* lt = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
    static const std::set<std::string> constraint = {"empty",     "symmetryPlane", "symmetry",
                                                     "wedge",     "cyclic",        "cyclicSlip",
                                                     "cyclicAMI", "cyclicACMI",    "nonuniformTransformCyclic",
                                                     "processor", "processorCyclic"};
    static const std::set<std::string> plain = {"zeroGradient", "empty", "symmetryPlane", "symmetry", "wedge",
                                                "slip",         "cyclic"};
    setFunction1Time(t);
    std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nPoints()));
    bool internalChanged = false;
    for (std::size_t q = 0; q < f.patches.size(); ++q) {
        io::PatchFieldData& pd = f.patches[q];
        const Patch& mp = mesh.patches[q];
        const std::string where = path + ": patch " + mp.name;
        // The patch's points (first use over its faces).
        std::vector<label> pts;
        {
            std::set<label> seen;
            for (label fi = mp.start; fi < mp.start + mp.size; ++fi)
                for (label k = 0; k < mesh.faceSize(fi); ++k)
                    if (seen.insert(mesh.face(fi)[k]).second) pts.push_back(mesh.face(fi)[k]);
        }
        const label nP = mp.type == "empty" ? 0 : static_cast<label>(pts.size());
        const io::Entry* pte = pd.dict.findEntry("patchType", false, false);
        const bool samePatchType =
            pte && pte->isStream() && pte->stream().size() == 1 && pte->stream()[0].text == mp.type;
        io::Dictionary od;
        if (constraint.count(mp.type) && pd.type != mp.type && !samePatchType) {
            // pointPatchField::New: a constraint patch takes its own type.
            pd.type = mp.type;
            od.setText("type", mp.type);
        } else if (plain.count(pd.type) || pd.type == "fixedValue" || pd.type == "calculated") {
            od.setText("type", pd.type);
            if (pte) od.set("patchType", pte->stream());
            if (pd.type == "fixedValue" || pd.type == "calculated") {
                if (!pd.dict.findEntry("value", false, false))
                    io::refuse(kTool, where + ": point patch " + pd.type + " without a value");
                od.setText("value", dictFieldText(io::readPatchEntry(pd.dict, "value", nc, nP), nc, lt, wo));
            }
        } else {
            const LibraryPatchType how = libraryPatchType(cls, pd.type, libNames);
            if (how == LibraryPatchType::unknown)
                io::refuse(kTool, where + ": point patch type " + pd.type +
                                      " with controlDict libs whose patch field types are not known");
            if (how == LibraryPatchType::generic) {
                // genericPointPatchField: type first, the rest as read
                // (nonuniform lists written as Field entries).
                od.setText("type", pd.type);
                for (const io::Entry* e : pd.dict.entries()) {
                    if (e->keyword() == "type") continue;
                    if (e->isStream() && !e->stream().empty() && e->stream()[0].isWord("nonuniform")) {
                        const io::TokenList& tl = e->stream();
                        int enc = 0;
                        if (tl.size() > 1 && tl[1].isCompound()) enc = listComponents(tl[1]);
                        if (enc == 0) io::refuse(kTool, where + ": generic entry " + e->keyword());
                        od.setText(e->keyword(),
                                   dictFieldText(io::readPatchEntry(pd.dict, e->keyword(), enc, nP), enc,
                                                 enc == 1 ? "scalar" : enc == 3 ? "vector" : enc == 6 ? "symmTensor" : "tensor",
                                                 wo));
                    } else {
                        if (e->isDict()) od.set(e->keyword(), e->dict()); else od.set(e->keyword(), e->stream());
                    }
                }
            } else if (pd.type == "uniformFixedValue") {
                // Constructed from `value` if given, else evaluated (its points
                // of the internal field take f(t)); the mapping on the mesh
                // change evaluates again when uniformValue is constant.
                const std::vector<double> v = evaluateFunction1(pd.dict, "uniformValue", nc, kTool, where);
                std::vector<double> val;
                const bool hasValue = pd.dict.findEntry("value", false, false) != nullptr;
                if (hasValue) val = io::readPatchEntry(pd.dict, "value", nc, nP);
                const bool constant = isConstantFunction1(pd.dict, "uniformValue", nc);
                if (!hasValue || constant) {
                    val.clear();
                    for (label i = 0; i < nP; ++i) val.insert(val.end(), v.begin(), v.end());
                    for (label i = 0; i < nP; ++i)
                        for (int k = 0; k < nc; ++k)
                            internal[static_cast<std::size_t>(pts[static_cast<std::size_t>(i)]) * nc + k] = v[k];
                    if (nP > 0) internalChanged = true;
                }
                od.setText("type", pd.type);
                if (pte) od.set("patchType", pte->stream());
                od.setText("value", dictFieldText(val, nc, lt, wo));
                writeFunction1(pd.dict, "uniformValue", nc, od, kTool, where);
            } else {
                io::refuse(kTool, where + ": point patch field type " + pd.type +
                                      " (a controlDict library defines it; its written form is not decoded)");
            }
        }
        pd.dict = std::move(od);
        pd.hasValue = pd.dict.findEntry("value", false, false) != nullptr;
        pd.value.clear();
        pd.valueInPlace = pd.hasValue;
        pd.typeInPlace = true;
    }
    if (internalChanged) {
        f.internal = std::move(internal);
        f.internalUniform = false;
    }
}

}  // namespace

int runRenumberMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela renumberMesh [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Renumber the cells to reduce the bandwidth (CuthillMcKee), as OpenFOAM's\n"
                             "renumberMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela renumberMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        // The method: only the default (CuthillMcKee, not reversed).
        {
            fs::path dp = dictPath.empty() ? root / "system" / regionPath / "renumberMeshDict" : fs::path(dictPath);
            if (!dictPath.empty() && dp.is_relative()) dp = root / dp;
            std::error_code ec;
            if (!dictPath.empty() || fs::exists(dp, ec)) {
                io::ParseOptions po;
                po.caseDir = caseDir;
                const io::Dictionary d = io::readDictionary(dp.string(), po);
                const std::string method = d.getOrDefault<std::string>("method", "CuthillMcKee");
                if (method != "CuthillMcKee") io::refuse(kTool, "method " + method);
                for (const char* k : {"sortCoupledFaceCells", "writeMaps", "orderPoints", "renumberPerZone"})
                    if (d.getOrDefault<bool>(k, false)) io::refuse(kTool, std::string(k) + " true");
                if (const io::Dictionary* c = d.findDict("CuthillMcKeeCoeffs"))
                    if (c->getOrDefault<bool>("reverse", false)) io::refuse(kTool, "CuthillMcKee reverse true");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        // startFrom firstTime/latestTime: the first/latest time directory.
        double startValue = control.startTime;
        std::string startName = io::timeName(control.startTime, control);
        if (control.startFrom == "firstTime" || control.startFrom == "latestTime") {
            const auto times = io::listTimes(caseDir);
            if (!times.empty()) {
                const io::TimeDir& t = control.startFrom == "firstTime" ? times.front() : times.back();
                startValue = t.value;
                startName = t.name;
            }
        }
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / regionPath / "polyMesh" / "points", ec) ||
                fs::exists(e.path() / regionPath / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }

        std::cout << "Create time\n\nCreate mesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name);
        const label nCells = mesh.nCells;
        const label nI = mesh.nInternalFaces();
        std::cout << "Mesh size: " << nCells << "\n";

        // Cuthill-McKee (bandCompression) over the cell-cell graph of
        // decompositionMethod::calcCellCells: internal faces in face order,
        // then cyclic faces, duplicates and self-connections dropped. Each
        // visited cell queues its unvisited neighbours in that order.
        std::vector<std::vector<label>> nbr(static_cast<std::size_t>(nCells));
        for (label f = 0; f < nI; ++f) {
            nbr[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
            nbr[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(mesh.owner[static_cast<std::size_t>(f)]);
        }
        for (const Patch& p : mesh.patches) {
            if (p.type != "cyclic" && p.type != "cyclicSlip") continue;
            const Patch* q = nullptr;
            for (const Patch& r : mesh.patches)
                if (r.name == p.coupling.neighbourPatch) q = &r;
            if (!q || q->size != p.size) io::refuse(kTool, "cyclic patch " + p.name + " without a matching neighbour patch");
            for (label i = 0; i < p.size; ++i)
                nbr[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(p.start + i)])].push_back(
                    mesh.owner[static_cast<std::size_t>(q->start + i)]);
        }
        for (label c = 0; c < nCells; ++c) {
            auto& v = nbr[static_cast<std::size_t>(c)];
            std::vector<label> kept;
            for (label n : v)
                if (n != c && std::find(kept.begin(), kept.end(), n) == kept.end()) kept.push_back(n);
            v.swap(kept);
        }
        std::vector<label> order;  // new -> old
        order.reserve(static_cast<std::size_t>(nCells));
        std::vector<char> visited(static_cast<std::size_t>(nCells), 0);
        std::deque<label> queue;
        while (static_cast<label>(order.size()) < nCells) {
            label start = -1;
            for (label c = 0; c < nCells; ++c)
                if (!visited[static_cast<std::size_t>(c)] &&
                    (start < 0 || nbr[static_cast<std::size_t>(c)].size() < nbr[static_cast<std::size_t>(start)].size()))
                    start = c;
            queue.push_back(start);
            while (!queue.empty()) {
                const label c = queue.front();
                queue.pop_front();
                if (visited[static_cast<std::size_t>(c)]) continue;
                visited[static_cast<std::size_t>(c)] = 1;
                order.push_back(c);
                for (label n : nbr[static_cast<std::size_t>(c)])
                    if (!visited[static_cast<std::size_t>(n)]) queue.push_back(n);
            }
        }
        std::vector<label> newCell(static_cast<std::size_t>(nCells));
        for (label i = 0; i < nCells; ++i) newCell[static_cast<std::size_t>(order[static_cast<std::size_t>(i)])] = i;
        std::cout << "Selecting renumberMethod CuthillMcKee\n";

        // Faces.
        struct IF {
            label owner, neighbour, old;
            bool flipped;
        };
        std::vector<IF> internal;
        internal.reserve(static_cast<std::size_t>(nI));
        for (label f = 0; f < nI; ++f) {
            label o = newCell[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            label n = newCell[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            const bool flip = o > n;
            if (flip) std::swap(o, n);
            internal.push_back({o, n, f, flip});
        }
        std::sort(internal.begin(), internal.end(), [](const IF& a, const IF& b) {
            return std::tie(a.owner, a.neighbour) < std::tie(b.owner, b.neighbour);
        });
        std::vector<label> newFace(static_cast<std::size_t>(mesh.nFaces()));
        std::vector<char> faceFlipped(static_cast<std::size_t>(mesh.nFaces()), 0);
        PolyMesh out;
        out.nCells = nCells;
        out.points = mesh.points;
        out.patches = mesh.patches;
        out.faceOffsets.push_back(0);
        for (const IF& x : internal) {
            const label* v = mesh.face(x.old);
            const label n = mesh.faceSize(x.old);
            out.faceVertices.push_back(v[0]);
            if (x.flipped)
                for (label k = n - 1; k > 0; --k) out.faceVertices.push_back(v[k]);
            else
                for (label k = 1; k < n; ++k) out.faceVertices.push_back(v[k]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            newFace[static_cast<std::size_t>(x.old)] = out.nFaces();
            faceFlipped[static_cast<std::size_t>(x.old)] = x.flipped ? 1 : 0;
            out.owner.push_back(x.owner);
            out.neighbour.push_back(x.neighbour);
        }
        for (label f = nI; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            out.faceVertices.insert(out.faceVertices.end(), v, v + mesh.faceSize(f));
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            newFace[static_cast<std::size_t>(f)] = out.nFaces();
            out.owner.push_back(newCell[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])]);
        }

        // Zones.
        io::MeshExtras ox = extras;
        for (io::Zone& z : ox.cellZones) {
            for (label& c : z.labels) c = newCell[static_cast<std::size_t>(c)];
            std::sort(z.labels.begin(), z.labels.end());
        }
        for (io::Zone& z : ox.faceZones) {
            std::vector<std::pair<label, bool>> m;
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const auto f = static_cast<std::size_t>(z.labels[i]);
                const bool fl = i < z.flipMap.size() && z.flipMap[i];
                m.emplace_back(newFace[f], fl != (faceFlipped[f] != 0));
            }
            std::sort(m.begin(), m.end());
            z.labels.clear();
            z.flipMap.clear();
            for (const auto& [f, fl] : m) {
                z.labels.push_back(f);
                z.flipMap.push_back(fl);
            }
        }

        // Fields of the start time: all read before anything is written.
        const std::string outTime = overwrite ? startName : io::timeName(startValue + control.deltaT, control);
        const fs::path tdir = root / startName / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        if (fs::is_directory(tdir, ec)) {
            std::vector<label> sizes;
            for (const Patch& p : mesh.patches) sizes.push_back(p.size);
            io::ParseOptions po;
            po.caseDir = caseDir;
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                if (backupName(name)) continue;
                const FieldKind kind = kindOf(cls);
                if (kind == FieldKind::other) continue;
                const std::string path = (tdir / name).string();
                if (cls.find("SphericalTensor") != std::string::npos)
                    io::refuse(kTool, path + ": " + cls + " fields are not supported yet");
                std::cout << "Reading " << cls << ": " << name << "\n";
                io::FieldData f;
                try {
                    f = kind == FieldKind::point ? io::readField(path, &extras.patches, nullptr, mesh.nPoints(), po)
                                                 : io::readField(path, &extras.patches, &sizes, -1, po);
                } catch (const io::UnsupportedError&) {
                    throw;
                } catch (const std::exception& e) {
                    io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                }
                const int nc = f.nComponents;
                if (kind == FieldKind::point) {
                    renumberPointPatches(f, cls, mesh, libNames, startValue, wo, path);
                } else {
                    std::vector<double> cells;
                    std::vector<char> libForm(f.patches.size(), 0);
                    if (kind == FieldKind::vol) {
                        cells = f.internalValues(static_cast<std::size_t>(nCells));
                        // Constructor-time values (flowRateInletVelocity without
                        // a value), then the controlDict libraries' patch types
                        // in their own written form.
                        evaluateUnsetPatchValues(f, cells, nc, mesh, wo, path, kTool);
                        if (!libNames.empty()) {
                            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                                const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
                                if (how == LibraryPatchType::unknown)
                                    io::refuse(kTool, path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                                          " with controlDict libs whose patch field types are not known");
                                libForm[p] = how == LibraryPatchType::library;
                            }
                            decomposeLibraryForms(f, path, mesh, wo, libNames, kTool);
                        }
                    }
                    for (std::size_t p = 0; p < f.patches.size(); ++p) {
                        io::PatchFieldData& pd = f.patches[p];
                        const Patch& mp = mesh.patches[p];
                        if (kind == FieldKind::surface) {
                            io::Dictionary od;
                            od.setText("type", pd.type);
                            if (const io::Entry* v = pd.dict.findEntry("value", false, false)) od.set("value", v->stream());
                            pd.dict = std::move(od);
                            if (!pd.hasValue && mp.size > 0)
                                io::refuse(kTool, path + ": patch " + mp.name + ": surface field patch without a value");
                            pd.hasValue = true;
                        } else {
                            std::vector<double> pi;
                            for (label i = 0; i < mp.size; ++i) {
                                const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
                                for (int k = 0; k < nc; ++k) pi.push_back(cells[static_cast<std::size_t>(c * nc + k)]);
                            }
                            bool owner = true;
                            if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
                                if (e->isStream() && !e->stream().empty())
                                    for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                                        if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
                            try {
                                if (!libForm[p])
                                    writtenForm(pd, pi, nc, mp.size, owner, wo, path + ": patch " + mp.name, kTool, f.name);
                            } catch (const io::UnsupportedError&) {
                                throw;
                            } catch (const std::exception& e) {
                                io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                            }
                            if (pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
                        }
                        if (mp.size == 0) {
                            const char* empty = wo.binary ? "nonuniform 0" : "nonuniform 0()";
                            std::vector<std::string> keys;
                            for (const io::Entry* e : pd.dict.entries())
                                if (e->isStream() && !e->stream().empty() &&
                                    (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform")))
                                    keys.push_back(e->keyword());
                            for (const std::string& k : keys) pd.dict.setText(k, empty);
                            if (pd.hasValue) {
                                pd.valueInPlace = true;
                                pd.value.clear();
                                pd.dict.setText("value", empty);
                            }
                        }
                    }
                    // The internal values in the new order.
                    if (!f.internalUniform) {
                        const std::vector<double> old = f.internal;
                        if (kind == FieldKind::vol) {
                            for (label c = 0; c < nCells; ++c)
                                for (int k = 0; k < nc; ++k)
                                    f.internal[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)] * nc + k)] =
                                        old[static_cast<std::size_t>(c * nc + k)];
                        } else {
                            if (old.size() != static_cast<std::size_t>(nI * nc))
                                throw std::runtime_error(path + ": internalField size is not the number of internal faces");
                            for (label fo = 0; fo < nI; ++fo)
                                for (int k = 0; k < nc; ++k)
                                    f.internal[static_cast<std::size_t>(newFace[static_cast<std::size_t>(fo)] * nc + k)] =
                                        old[static_cast<std::size_t>(fo * nc + k)];
                        }
                    }
                }
                f.extra = io::Dictionary();
                f.name = name;
                fields.emplace_back(name, std::move(f));
            }
        }

        // Write.
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            outDir = root / outTime / regionPath / "polyMesh";
            location = (fs::path(outTime) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to \"" << (overwrite ? std::string("constant") : outTime) << "\"\n";
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        io::writePolyMesh(out, outDir.string(), mo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        // snappyHexMesh's refinement levels per cell follow their cells.
        if (fs::exists(fs::path(pmDir) / "cellLevel", ec)) {
            const std::vector<label> old = io::readSetLabels((fs::path(pmDir) / "cellLevel").string());
            if (static_cast<label>(old.size()) != nCells)
                io::refuse(kTool, "cellLevel does not have one entry per cell");
            std::vector<label> lv(old.size());
            for (label c = 0; c < nCells; ++c)
                lv[static_cast<std::size_t>(newCell[static_cast<std::size_t>(c)])] = old[static_cast<std::size_t>(c)];
            std::string text = io::fileHeader("labelList", location, "cellLevel", mo);
            io::appendLabelList(text, lv.data(), lv.size(), mo);
            text += io::fileFooter();
            io::writeFileContents((outDir / "cellLevel").string(), text, mo.compress);
        }
        const std::string fieldLocation = (fs::path(outTime) / regionPath).string();
        for (const auto& [name, f] : fields)
            io::writeField((root / outTime / regionPath / name).string(), f, fieldLocation, wo);

        // Sets, renumbered in the order of their old labels.
        const fs::path setsDir = fs::path(pmDir) / "sets";
        if (fs::is_directory(setsDir, ec)) {
            std::vector<std::pair<std::string, std::string>> sets;
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls == "cellSet" || cls == "faceSet" || cls == "pointSet") sets.emplace_back(name, cls);
            }
            std::sort(sets.begin(), sets.end());
            for (const auto& [name, cls] : sets) {
                std::cout << "Reading " << cls << ": " << name << "\n";
                std::vector<label> labels = io::readSetLabels((setsDir / name).string());
                std::sort(labels.begin(), labels.end());
                labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
                for (label& l : labels) {
                    if (cls == "cellSet") l = newCell[static_cast<std::size_t>(l)];
                    else if (cls == "faceSet") l = newFace[static_cast<std::size_t>(l)];
                }
                const fs::path d = outDir / "sets";
                fs::create_directories(d, ec);
                io::WriteOptions so = wo;
                so.binary = false;
                std::string text = io::fileHeader(cls.c_str(), location + "/sets", name, wo);
                io::appendLabelList(text, labels.data(), labels.size(), so);
                text += io::fileFooter();
                io::writeFileContents((d / name).string(), text, wo.compress);
            }
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela renumberMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
