// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela subsetMesh <cellSet>`: OpenFOAM's subsetMesh. Keeps the cells of a
// cellSet and the fields on them, as OpenFOAM v1912 writes them:
//  - cells, points (the used ones) and internal faces keep their original
//    order; boundary faces patch by patch, the kept faces of each patch in
//    their original order;
//  - internal faces with one kept cell ("exposed") go, in original order and
//    pointing out of the kept cell (reversed keeping the first vertex), to
//    the end of the -patch patch, or to a new last patch oldInternalFaces
//    (type empty) without -patch;
//  - every patch value list of a field (value, inletValue, refValue,
//    gradient, ...) takes the kept cell's value on exposed faces; patches
//    without values stay as they are, oldInternalFaces is empty;
//  - zones keep their kept members; all three zone files are written; sets
//    are not;
//  - -overwrite writes the mesh to constant/polyMesh and the fields to the
//    start time; otherwise both go to start time + deltaT (or -resultTime).
#include "vela/utilities/subset_mesh.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

bool allSame(const std::vector<double>& v, int nc) {
    for (std::size_t i = static_cast<std::size_t>(nc); i < v.size(); ++i)
        if (v[i] != v[i % static_cast<std::size_t>(nc)]) return false;
    return true;
}

std::string entryText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (!v.empty() && allSame(v, nc)) {
        std::string s = "uniform ";
        if (nc == 1) {
            io::appendScalar(s, v[0], opts.precision);
        } else {
            s += "(";
            for (int k = 0; k < nc; ++k) {
                if (k) s += " ";
                io::appendScalar(s, v[static_cast<std::size_t>(k)], opts.precision);
            }
            s += ")";
        }
        return s;
    }
    return listText(v, nc, type, opts);
}

// Per-face entries of a patch: "uniform X" or "nonuniform List<T> ...",
// value included.
struct FaceEntry {
    std::string key;
    int nc;
    const char* type;
};

std::vector<FaceEntry> faceEntries(const io::Dictionary& d, int fieldNc) {
    std::vector<FaceEntry> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2) continue;
        if (t[0].isWord("nonuniform")) {
            const int nc = listComponents(t[1]);
            if (nc == 0)
                io::refuse("subsetMesh",
                           d.path() + "/" + e->keyword() + ": list entries other than scalar/vector/tensor lists");
            out.push_back({e->keyword(), nc, listType(nc, t[1])});
        } else if (t[0].isWord("uniform")) {
            int nc = 1;
            if (t[1].isPunct('(')) {
                nc = 0;
                for (std::size_t i = 2; i < t.size() && !t[i].isPunct(')'); ++i) ++nc;
            }
            const char* type = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            (void)fieldNc;
            out.push_back({e->keyword(), nc, type});
        }
    }
    return out;
}

}  // namespace

int runSubsetMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", setName, exposedPatch, resultTime;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-patch" && i + 1 < argv.size()) {
                exposedPatch = argv[++i];
            } else if (s == "-resultTime" && i + 1 < argv.size()) {
                resultTime = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela subsetMesh <cellSet> [-case <dir>] [-patch <name>] [-overwrite]\n"
                             "                         [-resultTime <time>]\n"
                             "Keep the cells of a cellSet (constant/polyMesh/sets) and the fields on them,\n"
                             "as OpenFOAM's subsetMesh does.\n";
                return 0;
            } else if (s == "-region" || s == "-patches" || s == "-zone" || s == "-parallel" || s == "-time") {
                io::refuse("subsetMesh", s + " is not supported yet");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela subsetMesh -help)");
            } else if (setName.empty()) {
                setName = s;
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela subsetMesh -help)");
            }
        }
        if (setName.empty()) throw std::runtime_error("missing the cellSet name (vela subsetMesh -help)");
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // subsetMesh writes points at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nCells = mesh.nCells, nInternal = mesh.nInternalFaces();

        label exposedIndex = -1;
        if (!exposedPatch.empty()) {
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == exposedPatch) exposedIndex = static_cast<label>(q);
            if (exposedIndex < 0) throw std::runtime_error("cannot find patch " + exposedPatch + " (-patch)");
            std::cout << "Adding exposed internal faces to existing patch \"" << exposedPatch << "\"\n\n";
        } else {
            std::cout << "Adding exposed internal faces to a patch called \"oldInternalFaces\" (created if "
                         "necessary)\n\n";
        }

        const fs::path setPath = fs::path(pmDir) / "sets" / setName;
        if (!fs::exists(setPath) && !fs::exists(setPath.string() + ".gz"))
            throw std::runtime_error("cannot find cellSet " + setPath.string());
        std::cout << "Using cellSet " << setName << "\n\n";
        std::vector<char> keep(static_cast<std::size_t>(nCells), 0);
        for (label c : io::readSetLabels(setPath.string())) {
            if (c < 0 || c >= nCells)
                throw std::runtime_error(setPath.string() + ": cell " + std::to_string(c) + " out of range");
            keep[static_cast<std::size_t>(c)] = 1;
        }

        // Cells.
        std::vector<label> cellMap, newCell(static_cast<std::size_t>(nCells), -1);
        for (label c = 0; c < nCells; ++c)
            if (keep[static_cast<std::size_t>(c)]) {
                newCell[static_cast<std::size_t>(c)] = static_cast<label>(cellMap.size());
                cellMap.push_back(c);
            }
        std::cout << "Subset " << cellMap.size() << " of " << nCells << " cells\n\n";

        // Faces: internal, then the patches (exposed faces at the end of
        // their patch). faceMap holds the original face; flip marks exposed
        // faces whose kept cell was the neighbour.
        struct NewFace {
            label orig;
            bool flip;
        };
        std::vector<NewFace> faces;
        for (label f = 0; f < nInternal; ++f)
            if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] &&
                keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])])
                faces.push_back({f, false});
        const label newInternal = static_cast<label>(faces.size());
        std::vector<NewFace> exposed;
        for (label f = 0; f < nInternal; ++f) {
            const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            if (o != n) exposed.push_back({f, n});
        }
        const bool addPatch = exposedIndex < 0;
        std::vector<Patch> patches;
        std::vector<io::PatchInfo> infos;
        std::vector<label> patchFirstExposed;  // index into faces of each patch's first exposed face, or -1
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            Patch p = mesh.patches[q];
            p.start = static_cast<label>(faces.size());
            for (label i = 0; i < mesh.patches[q].size; ++i) {
                const label f = mesh.patches[q].start + i;
                if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                    faces.push_back({f, false});
            }
            patchFirstExposed.push_back(-1);
            if (static_cast<label>(q) == exposedIndex) {
                patchFirstExposed.back() = static_cast<label>(faces.size());
                faces.insert(faces.end(), exposed.begin(), exposed.end());
            }
            p.size = static_cast<label>(faces.size()) - p.start;
            patches.push_back(p);
            infos.push_back(extras.patches[q]);
        }
        if (addPatch) {
            Patch p;
            p.name = "oldInternalFaces";
            p.type = "empty";
            p.start = static_cast<label>(faces.size());
            patchFirstExposed.push_back(p.start);
            faces.insert(faces.end(), exposed.begin(), exposed.end());
            p.size = static_cast<label>(faces.size()) - p.start;
            patches.push_back(p);
            io::PatchInfo info;
            info.name = p.name;
            info.type = p.type;
            info.groups = {"empty"};
            info.dict.setText("type", "empty");
            info.dict.setText("inGroups", "1(empty)");
            infos.push_back(info);
        }

        // Points: the used ones, in original order.
        std::vector<label> newPoint(static_cast<std::size_t>(mesh.nPoints()), -1), pointMap;
        for (const NewFace& nf : faces) {
            const label* v = mesh.face(nf.orig);
            for (label k = 0; k < mesh.faceSize(nf.orig); ++k) newPoint[static_cast<std::size_t>(v[k])] = 0;
        }
        for (label p = 0; p < mesh.nPoints(); ++p)
            if (newPoint[static_cast<std::size_t>(p)] == 0) {
                newPoint[static_cast<std::size_t>(p)] = static_cast<label>(pointMap.size());
                pointMap.push_back(p);
            }

        PolyMesh out;
        out.nCells = static_cast<label>(cellMap.size());
        for (label p : pointMap) out.points.push_back(mesh.points[static_cast<std::size_t>(p)]);
        out.faceOffsets.push_back(0);
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const NewFace& nf = faces[i];
            const label* v = mesh.face(nf.orig);
            const label n = mesh.faceSize(nf.orig);
            out.faceVertices.push_back(newPoint[static_cast<std::size_t>(v[0])]);
            for (label k = 1; k < n; ++k)
                out.faceVertices.push_back(newPoint[static_cast<std::size_t>(v[nf.flip ? n - k : k])]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            const label o = mesh.owner[static_cast<std::size_t>(nf.orig)];
            if (static_cast<label>(i) < newInternal) {
                out.owner.push_back(newCell[static_cast<std::size_t>(o)]);
                out.neighbour.push_back(
                    newCell[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(nf.orig)])]);
            } else {
                const label c = nf.flip ? mesh.neighbour[static_cast<std::size_t>(nf.orig)] : o;
                out.owner.push_back(newCell[static_cast<std::size_t>(c)]);
            }
        }
        out.patches = patches;

        // Zones.
        io::MeshExtras outExtras;
        outExtras.patches = infos;
        outExtras.binary = extras.binary;
        std::map<label, std::pair<label, bool>> faceBack;  // original face -> new face, flipped
        for (std::size_t i = 0; i < faces.size(); ++i) faceBack[faces[i].orig] = {static_cast<label>(i), faces[i].flip};
        for (const io::Zone& z : extras.cellZones) {
            io::Zone nz{z.name, z.type, {}, {}};
            for (label c : z.labels)
                if (newCell[static_cast<std::size_t>(c)] >= 0)
                    nz.labels.push_back(newCell[static_cast<std::size_t>(c)]);
            outExtras.cellZones.push_back(nz);
        }
        for (const io::Zone& z : extras.faceZones) {
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                auto it = faceBack.find(z.labels[i]);
                if (it == faceBack.end()) continue;
                nz.labels.push_back(it->second.first);
                const bool fl = i < z.flipMap.size() && z.flipMap[i];
                nz.flipMap.push_back(it->second.second ? !fl : fl);
            }
            outExtras.faceZones.push_back(nz);
        }
        for (const io::Zone& z : extras.pointZones) {
            io::Zone nz{z.name, z.type, {}, {}};
            for (label p : z.labels)
                if (newPoint[static_cast<std::size_t>(p)] >= 0)
                    nz.labels.push_back(newPoint[static_cast<std::size_t>(p)]);
            outExtras.pointZones.push_back(nz);
        }

        // Output time and mesh.
        std::string outTime;
        fs::path outMeshDir;
        std::string location;
        if (overwrite) {
            outTime = start.name;
            outMeshDir = pmDir;
            location = "constant/polyMesh";
        } else {
            outTime = resultTime.empty() ? io::timeName(start.value + control.deltaT, control) : resultTime;
            outMeshDir = root / outTime / "polyMesh";
            location = outTime + "/polyMesh";
        }

        // Fields of the start time.
        std::vector<std::pair<std::string, io::FieldData>> fields;
        const fs::path tdir = root / start.name;
        std::error_code ec;
        if (fs::is_directory(tdir, ec)) {
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                const FieldKind kind = kindOf(cls);
                if (kind != FieldKind::vol)
                    io::refuse("subsetMesh",
                               (tdir / name).string() + ": " + cls + " (only volume fields are subset yet)");
                std::vector<label> sizes;
                for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                const std::string path = (tdir / name).string();
                io::FieldData f = io::readField(path, &extras.patches, &sizes, nCells);
                const int nc = f.nComponents;
                std::cout << "Subsetting " << cls << " (" << name << ")\n";
                const auto internal = f.internalValues(static_cast<std::size_t>(nCells));
                io::FieldData o = f;
                o.internalUniform = false;
                o.internal.clear();
                for (label c : cellMap)
                    for (int k = 0; k < nc; ++k) o.internal.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                if (!o.internal.empty() && allSame(o.internal, nc)) {
                    o.internalUniform = true;
                    o.internal.resize(static_cast<std::size_t>(nc));
                }
                o.name = name;  // the file name, also for *.orig files
                o.patches.clear();
                for (std::size_t q = 0; q < patches.size(); ++q) {
                    const Patch& pp = patches[q];
                    io::PatchFieldData pd;
                    pd.name = pp.name;
                    if (q >= mesh.patches.size()) {
                        pd.type = "empty";
                        pd.dict.setText("type", "empty");
                        o.patches.push_back(std::move(pd));
                        continue;
                    }
                    const io::PatchFieldData& src = f.patches[q];
                    pd.type = src.type;
                    pd.dict = src.dict;
                    if (src.type == "empty") {
                        pd.hasValue = src.hasValue;
                        o.patches.push_back(std::move(pd));
                        continue;
                    }
                    const label o0 = mesh.patches[q].start;
                    const label nOrig = mesh.patches[q].size;
                    const label firstExposed = patchFirstExposed[q];
                    const bool gotExposed = firstExposed >= 0 && !exposed.empty();
                    std::map<std::string, std::vector<double>> mapped;
                    for (const FaceEntry& e : faceEntries(src.dict, nc)) {
                        const std::vector<double> full =
                            io::readPatchEntry(src.dict, e.key, e.nc, static_cast<std::size_t>(nOrig));
                        if (gotExposed && e.nc != nc)
                            io::refuse("subsetMesh", path + ": patch " + pp.name + " entry " + e.key +
                                                         " has a different type than the field");
                        std::vector<double> v;
                        for (label i = 0; i < pp.size; ++i) {
                            const NewFace& nf = faces[static_cast<std::size_t>(pp.start + i)];
                            if (gotExposed && pp.start + i >= firstExposed) {
                                const label c = nf.flip ? mesh.neighbour[static_cast<std::size_t>(nf.orig)]
                                                        : mesh.owner[static_cast<std::size_t>(nf.orig)];
                                for (int k = 0; k < nc; ++k)
                                    v.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                            } else {
                                const label li = nf.orig - o0;
                                for (int k = 0; k < e.nc; ++k)
                                    v.push_back(full[static_cast<std::size_t>(li * e.nc + k)]);
                            }
                        }
                        mapped[e.key] = v;
                        if (e.key == "value") {
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value = v;
                            pd.dict.setText("value",
                                            v.empty() ? listText(v, e.nc, e.type, wo) : entryText(v, e.nc, e.type, wo));
                        } else {
                            pd.dict.setText(e.key,
                                            v.empty() ? listText(v, e.nc, e.type, wo) : entryText(v, e.nc, e.type, wo));
                        }
                    }
                    // The value entry OpenFOAM writes for the type.
                    if (noValuePatchTypes().count(pd.type)) {
                        pd.hasValue = false;
                        pd.value.clear();
                    } else if (pd.type == "uniformFixedValue") {
                        // Re-evaluated from uniformValue (a constant).
                        const io::TokenList& t = src.dict.lookupStream("uniformValue");
                        std::size_t i = t.size() > 0 && t[0].isWord("constant") ? 1 : 0;
                        std::vector<double> c;
                        if (i < t.size() && t[i].isPunct('(')) {
                            for (++i; i < t.size() && !t[i].isPunct(')'); ++i) c.push_back(t[i].number());
                        } else if (i < t.size()) {
                            c.push_back(t[i].number());
                        }
                        if (static_cast<int>(c.size()) != nc)
                            io::refuse("subsetMesh",
                                       path + ": patch " + pp.name + ": uniformValue other than a constant");
                        pd.hasValue = true;
                        pd.valueUniform = false;
                        pd.value.clear();
                        for (label i2 = 0; i2 < pp.size; ++i2) pd.value.insert(pd.value.end(), c.begin(), c.end());
                    } else if (!pd.hasValue) {
                        const char* key = pd.type == "totalPressure" ? "p0"
                                          : pd.type == "inletOutlet" ? "inletValue"
                                          : pd.type == "outletInlet" ? "outletValue"
                                                                     : nullptr;
                        if (key && mapped.count(key)) {
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value = mapped[key];
                        } else if (pd.type == "fixedFluxPressure") {
                            io::refuse("subsetMesh",
                                       path + ": patch " + pp.name + ": fixedFluxPressure without a value");
                        }
                    }
                    o.patches.push_back(std::move(pd));
                }
                fields.emplace_back(name, std::move(o));
            }
        }

        std::cout << "Writing subsetted mesh and fields to time " << outTime << "\n";
        io::writePolyMesh(out, outMeshDir.string(), wo, &outExtras, location);
        if (outExtras.cellZones.empty())
            io::writeZones({}, (outMeshDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (outExtras.faceZones.empty())
            io::writeZones({}, (outMeshDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (outExtras.pointZones.empty())
            io::writeZones({}, (outMeshDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        // Sets other than the subsetting one, subset.
        const fs::path setsDir = fs::path(pmDir) / "sets";
        if (fs::is_directory(setsDir, ec)) {
            std::vector<std::pair<std::string, std::string>> sets;
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                if (name == setName) continue;
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls == "cellSet" || cls == "faceSet" || cls == "pointSet") sets.emplace_back(name, cls);
            }
            std::sort(sets.begin(), sets.end());
            for (const auto& [name, cls] : sets) {
                std::vector<label> labels = io::readSetLabels((setsDir / name).string());
                std::vector<label> outLabels;
                for (label l : labels) {
                    if (cls == "cellSet") {
                        if (l >= 0 && l < nCells && newCell[static_cast<std::size_t>(l)] >= 0)
                            outLabels.push_back(newCell[static_cast<std::size_t>(l)]);
                    } else if (cls == "pointSet") {
                        if (l >= 0 && l < mesh.nPoints() && newPoint[static_cast<std::size_t>(l)] >= 0)
                            outLabels.push_back(newPoint[static_cast<std::size_t>(l)]);
                    } else if (auto it = faceBack.find(l); it != faceBack.end()) {
                        outLabels.push_back(it->second.first);
                    }
                }
                std::sort(outLabels.begin(), outLabels.end());
                const fs::path d = outMeshDir / "sets";
                fs::create_directories(d, ec);
                io::WriteOptions so = wo;
                so.binary = false;  // OpenFOAM writes set labels as text
                std::string text = io::fileHeader(cls.c_str(), location + "/sets", name, wo);
                io::appendLabelList(text, outLabels.data(), outLabels.size(), so);
                text += io::fileFooter();
                io::writeFileContents((d / name).string(), text, wo.compress);
            }
        }
        fs::create_directories(root / outTime, ec);
        for (const auto& [name, f] : fields) io::writeField((root / outTime / name).string(), f, outTime, wo);
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela subsetMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
