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
#include <cctype>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_subset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/create_zones.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// Patch points in order of first use over the patch's faces.
std::vector<label> patchPoints(const PolyMesh& m, const Patch& p) {
    std::vector<label> pts;
    std::set<label> seen;
    if (p.type == "empty") return pts;
    for (label fi = p.start; fi < p.start + p.size; ++fi)
        for (label k = 0; k < m.faceSize(fi); ++k)
            if (seen.insert(m.face(fi)[k]).second) pts.push_back(m.face(fi)[k]);
    return pts;
}

// A point field on the subset (fvMeshSubset::interpolate): internal values
// at the kept points; each kept patch's field mapped point by point from the
// original patch (a point new to the patch would be left uninitialised by
// OpenFOAM: refused); the new exposed-face patch is empty.
io::FieldData subsetPointField(io::FieldData f, const std::string& cls, const PolyMesh& mesh, const MeshSubset& sub,
                               const std::vector<std::string>& libNames, double t, const io::WriteOptions& wo,
                               const std::string& path) {
    const char* tool = "subsetMesh";
    const std::vector<io::PatchFieldData> read = f.patches;  // (as read)
    pointPatchWrittenForms(f, cls, mesh, libNames, t, wo, path, tool);
    const int nc = f.nComponents;
    const auto internal = f.internalValues(static_cast<std::size_t>(mesh.nPoints()));
    io::FieldData o = f;
    o.extra = io::Dictionary{};
    o.internal.clear();
    o.internalUniform = false;
    for (label q : sub.pointMap)
        for (int k = 0; k < nc; ++k) o.internal.push_back(internal[static_cast<std::size_t>(q * nc + k)]);
    o.patches.clear();
    for (std::size_t sp = 0; sp < sub.patches.size(); ++sp) {
        const SubsetPatch& p = sub.patches[sp];
        io::PatchFieldData pd;
        pd.name = p.patch.name;
        if (p.orig < 0) {
            pd.type = "empty";
            pd.dict.setText("type", "empty");
            o.patches.push_back(std::move(pd));
            continue;
        }
        const io::PatchFieldData& src = f.patches[static_cast<std::size_t>(p.orig)];
        pd = src;
        pd.name = p.patch.name;
        const std::vector<label> oldPts = patchPoints(mesh, mesh.patches[static_cast<std::size_t>(p.orig)]);
        const std::vector<label> newPts = patchPoints(sub.mesh, sub.mesh.patches[sp]);
        std::map<label, std::size_t> oldIndex;
        for (std::size_t i = 0; i < oldPts.size(); ++i) oldIndex[oldPts[i]] = i;
        std::vector<std::size_t> addr;
        bool unmapped = false;
        for (label np : newPts) {
            auto it = oldIndex.find(sub.pointMap[static_cast<std::size_t>(np)]);
            if (it == oldIndex.end())
                unmapped = true;
            else
                addr.push_back(it->second);
        }
        std::vector<std::string> keys;
        for (const io::Entry* e : pd.dict.entries())
            if (e->isStream() && !e->stream().empty() &&
                (e->stream()[0].isWord("nonuniform") || (e->stream()[0].isWord("uniform") && newPts.empty())))
                keys.push_back(e->keyword());
        if (newPts.empty()) {
            // No points left: field entries are empty lists (a generic
            // field keeps its uniform entries as read: not decoded here).
            for (const std::string& k : keys) {
                if (pd.dict.lookupStream(k)[0].isWord("uniform") &&
                    libraryPatchType(cls, pd.type, libNames) == LibraryPatchType::generic)
                    io::refuse(tool, path + ": patch " + pd.name + ": generic point patch without points");
                pd.dict.setText(k, emptyListText(nc == 1   ? "scalar"
                                                 : nc == 3 ? "vector"
                                                 : nc == 6 ? "symmTensor"
                                                           : "tensor",
                                                 wo.binary));
            }
            o.patches.push_back(std::move(pd));
            continue;
        }
        if (unmapped && pd.type == "uniformFixedValue" &&
            libraryPatchType(cls, pd.type, libNames) != LibraryPatchType::generic) {
            // Points new to the patch: the field is not mapped but evaluated
            // in the mapping constructor (value = f(t), also set on its
            // points of the internal field).
            const std::vector<double> v = evaluateFunction1(read[static_cast<std::size_t>(p.orig)].dict, "uniformValue",
                                                            nc, tool, path + ": patch " + pd.name);
            std::vector<double> full;
            for (label np : newPts) {
                for (int c = 0; c < nc; ++c) {
                    full.push_back(v[static_cast<std::size_t>(c)]);
                    o.internal[static_cast<std::size_t>(np * nc + c)] = v[static_cast<std::size_t>(c)];
                }
            }
            pd.dict.setText("value", dictFieldText(full, nc,
                                                   nc == 1   ? "scalar"
                                                   : nc == 3 ? "vector"
                                                   : nc == 6 ? "symmTensor"
                                                             : "tensor",
                                                   wo));
            keys.erase(std::remove(keys.begin(), keys.end(), std::string("value")), keys.end());
        }
        for (const std::string& k : keys) {
            if (unmapped)
                io::refuse(tool, path + ": patch " + pd.name + ": point patch entry " + k +
                                     " on points new to the patch (OpenFOAM leaves them uninitialised)");
            const io::TokenList& tl = pd.dict.lookupStream(k);
            int enc = nc;
            if (tl.size() > 1 && tl[1].isCompound()) enc = listComponents(tl[1]);
            if (enc == 0) io::refuse(tool, path + ": patch " + pd.name + ": point patch entry " + k);
            const std::vector<double> full = io::readPatchEntry(pd.dict, k, enc, oldPts.size());
            std::vector<double> v;
            for (std::size_t a : addr)
                for (int c = 0; c < enc; ++c) v.push_back(full[a * enc + c]);
            pd.dict.setText(k, dictFieldText(v, enc,
                                             enc == 1   ? "scalar"
                                             : enc == 3 ? "vector"
                                             : enc == 6 ? "symmTensor"
                                                        : "tensor",
                                             wo));
        }
        o.patches.push_back(std::move(pd));
    }
    if (!o.internal.empty() && allSame(o.internal, nc)) {
        o.internalUniform = true;
        o.internal.resize(static_cast<std::size_t>(nc));
    }
    return o;
}

// OpenFOAM v2412's subsetMesh constructs the pointMesh, and fvMeshSubset
// gives the subset mesh one, which it writes: polyMesh/pointMesh/boundary,
// a pointBoundaryMesh with each patch's point patch type (facePointPatch's
// table, keyed by the polyPatch type), physicalType and inGroups.
void writePointBoundary(const PolyMesh& out, const io::MeshExtras& extras, const fs::path& meshDir,
                        const std::string& location, const io::WriteOptions& wo, const std::vector<std::string>& libs) {
    static const std::set<std::string> same = {"patch",
                                               "wall",
                                               "empty",
                                               "symmetryPlane",
                                               "symmetry",
                                               "wedge",
                                               "cyclic",
                                               "cyclicSlip",
                                               "nonuniformTransformCyclic",
                                               "processor",
                                               "processorCyclic",
                                               "cyclicAMI",
                                               "cyclicACMI",
                                               "mapped",
                                               "mappedWall"};
    bool overset = false;
    for (std::string l : libs) {
        if (l.rfind("lib", 0) == 0) l.erase(0, 3);
        if (l.size() > 3 && l.compare(l.size() - 3, 3, ".so") == 0) l.resize(l.size() - 3);
        overset = overset || l == "overset";
    }
    std::string text = io::fileHeader("pointBoundaryMesh", location + "/pointMesh", "boundary", wo);
    text += std::to_string(out.patches.size()) + "\n(\n";
    for (std::size_t p = 0; p < out.patches.size(); ++p) {
        const Patch& pp = out.patches[p];
        std::string type = pp.type;
        if (type == "overset")
            // (The overset library registers it as a facePointPatch; without
            // it the patch is read as a genericPatch.)
            type = overset ? "patch" : "genericPatch";
        else if (!same.count(type))
            io::refuse("subsetMesh", "patch " + pp.name + " of type " + pp.type +
                                         ": its point patch in OpenFOAM v2412's pointMesh/boundary is not known");
        text += "    " + pp.name + "\n    {\n        type            " + type + ";\n";
        const io::PatchInfo& info = extras.patches[p];
        if (const io::Entry* e = info.dict.findEntry("physicalType", false, false))
            if (e->isStream() && !e->stream().empty()) text += "        physicalType    " + e->stream()[0].text + ";\n";
        // (A genericPatch holds the groups its entry gives, without the
        // constraint type.)
        std::vector<std::string> groups = info.groups;
        if (type == "genericPatch") {
            groups.clear();
            if (const io::Entry* e = info.dict.findEntry("inGroups", false, false))
                if (e->isStream())
                    for (const io::Token& t : e->stream())
                        if (t.isStringOrWord()) groups.push_back(t.text);
        }
        if (!groups.empty()) {
            text += "        inGroups        " + std::to_string(groups.size()) + "(";
            for (std::size_t g = 0; g < groups.size(); ++g) text += (g ? " " : "") + groups[g];
            text += ");\n";
        }
        text += "    }\n";
    }
    text += ")" + io::fileFooter();
    io::writeFileContents((meshDir / "pointMesh" / "boundary").string(), text, wo.compress);
}

}  // namespace

int runSubsetMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", setName, exposedPatch, resultTime;
    bool overwrite = false;
    // OpenFOAM 13: no positional cellSet; -cellSet/-cellZone or
    // system/subsetMeshDict (a zone generator), overwrite by default.
    const bool of13 = io::foundationDialect();
    const bool esi2412 = !of13 && io::esiVersion() >= 2412;
    bool noFields = false, deprecatedOverwrite = false;
    std::string dictArg, zoneArg;
    if (of13) overwrite = true;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (of13 && s == "-noFields") {
                noFields = true;
            } else if (of13 && s == "-noOverwrite") {
                overwrite = false;
            } else if (of13 && s == "-overwrite") {
                deprecatedOverwrite = true;
            } else if (of13 && s == "-dict" && i + 1 < argv.size()) {
                dictArg = argv[++i];
            } else if (of13 && s == "-cellZone" && i + 1 < argv.size()) {
                zoneArg = argv[++i];
            } else if (of13 && s == "-cellSet" && i + 1 < argv.size()) {
                setName = argv[++i];
            } else if (of13 && !s.empty() && s[0] != '-') {
                throw std::runtime_error("unexpected argument " + s + " (vela subsetMesh -help)");
            } else if (s == "-case" && i + 1 < argv.size()) {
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
        if (setName.empty() && !of13) throw std::runtime_error("missing the cellSet name (vela subsetMesh -help)");
        if (of13 && !noFields) io::refuse("subsetMesh", "subsetting fields on an OpenFOAM 13 case (use -noFields)");
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // subsetMesh writes points at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        // startFrom startTime: that time, whether or not its directory exists.
        if (!io::listTimes(caseDir).empty() && control.startFrom != "startTime")
            start = io::startTimeDir(caseDir, control);
        std::cout << "Create time\n\n";
        if (of13)
            printTimeDefaults(caseDir);
        else
            printOptimisationSwitches(control, "subsetMesh");
        std::cout << "Create mesh for time = " << start.name << "\n\n";
        if (deprecatedOverwrite)
            std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nCells = mesh.nCells, nInternal = mesh.nInternalFaces();

        label exposedIndex = -1;
        std::string newPatchName = "oldInternalFaces";
        if (esi2412 && (fs::exists(fs::path(pmDir) / "pointMesh" / "boundary") ||
                        fs::exists(fs::path(pmDir) / "pointMesh" / "boundary.gz")))
            io::refuse("subsetMesh", "a pointMesh/boundary in the mesh (its extra point patches)");
        if (!exposedPatch.empty()) {
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == exposedPatch) exposedIndex = static_cast<label>(q);
            if (exposedIndex < 0 && esi2412) {
                // (v2412: a new patch of that name, made as oldInternalFaces is.)
                std::cout << "Adding exposed internal faces to new patch: " << exposedPatch << "\n\n";
                newPatchName = exposedPatch;
            } else if (exposedIndex < 0)
                throw std::runtime_error("cannot find patch " + exposedPatch + " (-patch)");
            else if (of13)
                std::cout << "Adding exposed internal faces to patch " << exposedPatch << "\n\n";
            else if (esi2412)
                std::cout << "Adding exposed internal faces to existing patch: " << exposedPatch << "\n\n";
            else
                std::cout << "Adding exposed internal faces to existing patch \"" << exposedPatch << "\"\n\n";
        } else if (of13) {
            std::cout
                << "Adding exposed internal faces to a patch called \"oldInternalFaces\" (created if necessary)\n\n";
        } else {
            std::cout << "Adding exposed internal faces to patch \"oldInternalFaces\" (created if necessary)\n\n";
        }
        for (const char* f : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"})
            if (of13 && (fs::exists(fs::path(pmDir) / f) || fs::exists(fs::path(pmDir) / (std::string(f) + ".gz"))))
                io::refuse("subsetMesh", std::string("refinement data (") + f + ") on an OpenFOAM 13 case");

        std::vector<char> keep(static_cast<std::size_t>(nCells), 0);
        auto zoneCells = [&](const std::string& z) {
            for (const io::Zone& cz : extras.cellZones)
                if (cz.name == z) {
                    for (label c : cz.labels) keep[static_cast<std::size_t>(c)] = 1;
                    return;
                }
            throw std::runtime_error("cannot find cellZone " + z);
        };
        if (of13 && !zoneArg.empty()) {
            std::cout << "Selecting cellZone " << zoneArg << "\n\n";
            zoneCells(zoneArg);
        } else if (of13 && setName.empty()) {
            // systemDict("subsetMeshDict"): -dict names a file in system/
            // when it is a plain name, else a path from the case.
            std::string shown = "subsetMeshDict";
            fs::path dictPath = root / "system" / "subsetMeshDict";
            if (!dictArg.empty()) {
                const fs::path given(dictArg);
                const fs::path probe = given.is_absolute() ? given : root / given;
                shown = dictArg;
                if (fs::is_directory(probe)) {
                    shown = (given / "subsetMeshDict").string();
                    dictPath = probe / "subsetMeshDict";
                } else {
                    dictPath = given.has_parent_path() || given.is_absolute() ? probe : root / "system" / given;
                }
            }
            std::cout << "Reading \"" << shown << "\"\n\n";
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary dict = io::readDictionary(dictPath.string(), po);
            if (exposedIndex < 0 && dict.found("patch")) {
                const std::string pn = dict.get<std::string>("patch");
                for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                    if (mesh.patches[q].name == pn) exposedIndex = static_cast<label>(q);
                if (exposedIndex < 0) throw std::runtime_error("cannot find patch " + pn + " (subsetMeshDict)");
                exposedPatch = pn;
            }
            if (const io::Dictionary* zd = dict.findDict("zone")) {
                io::MeshExtras scratch = extras;
                const GeneratedZone gz =
                    generateZone(mesh, scratch, "zone", *zd, caseDir, "cell",
                                 writeOptionalEntries(caseDir) ? "system/subsetMeshDict/zone" : "");
                std::cout << "Selecting cellZone zone of type " << gz.type << "\n";
                for (label c : gz.cells) keep[static_cast<std::size_t>(c)] = 1;
            } else {
                const std::string z = dict.get<std::string>("zone");
                std::cout << "Selecting cellZone " << z << "\n";
                zoneCells(z);
            }
        } else {
            const fs::path setPath = fs::path(pmDir) / "sets" / setName;
            if (!fs::exists(setPath) && !fs::exists(setPath.string() + ".gz"))
                throw std::runtime_error("cannot find cellSet " + setPath.string());
            std::cout << (of13 ? "Selecting cellSet " : "Using cellSet ") << setName << "\n\n";
            for (label c : io::readSetLabels(setPath.string())) {
                if (c < 0 || c >= nCells)
                    throw std::runtime_error(setPath.string() + ": cell " + std::to_string(c) + " out of range");
                keep[static_cast<std::size_t>(c)] = 1;
            }
        }

        MeshSubset sub;
        subsetCells(mesh, keep, sub);
        // Faces of cyclic patches (cyclicPolyPatch and derived) whose kept
        // cell's partner face lost its cell become ordinary faces of the
        // exposed-face patch, after the exposed internal faces.
        auto cyclicFamily = [](const std::string& t) {
            return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic";
        };
        std::vector<char> uncoupled(static_cast<std::size_t>(mesh.nFaces()), 0);
        label nUncoupled = 0;
        for (const Patch& pp : mesh.patches) {
            if (!cyclicFamily(pp.type)) continue;
            const Patch* nb = nullptr;
            for (const Patch& q : mesh.patches)
                if (q.name == pp.coupling.neighbourPatch) nb = &q;
            if (!nb || nb->size != pp.size)
                io::refuse("subsetMesh", "cyclic patch " + pp.name + " without a matching neighbour patch");
            for (label i = 0; i < pp.size; ++i) {
                const label f = pp.start + i, g = nb->start + i;
                if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] &&
                    !keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(g)])]) {
                    uncoupled[static_cast<std::size_t>(f)] = 1;
                    ++nUncoupled;
                }
            }
        }
        if (nUncoupled > 0 && of13) io::refuse("subsetMesh", "uncoupling cyclic faces on an OpenFOAM 13 case");
        if (!of13 && nUncoupled > 0)
            std::cout << "Uncoupled " << nUncoupled
                      << " faces on coupled patches. (processorPolyPatch, cyclicPolyPatch)\n";
        if (!of13) std::cout << "Subset " << sub.cellMap.size() << " of " << nCells << " cells\n\n";

        // Boundary faces patch by patch; internal faces with one kept cell
        // ("exposed") go, pointing out of it, to the end of the -patch patch
        // or of a new patch oldInternalFaces.
        std::vector<SubsetFace> exposed;
        for (label f = 0; f < nInternal; ++f) {
            const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            if (o != n) exposed.push_back({f, n});
        }
        for (label f = nInternal; f < mesh.nFaces(); ++f)
            if (uncoupled[static_cast<std::size_t>(f)]) exposed.push_back({f, false});
        auto& faces = sub.faces;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            SubsetPatch sp;
            sp.patch = mesh.patches[q];
            sp.info = extras.patches[q];
            sp.orig = static_cast<int>(q);
            sp.patch.start = static_cast<label>(faces.size());
            for (label i = 0; i < mesh.patches[q].size; ++i) {
                const label f = mesh.patches[q].start + i;
                if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] &&
                    !uncoupled[static_cast<std::size_t>(f)])
                    faces.push_back({f, false});
            }
            if (static_cast<label>(q) == exposedIndex && !exposed.empty()) {
                sp.firstExposed = static_cast<label>(faces.size());
                faces.insert(faces.end(), exposed.begin(), exposed.end());
            }
            sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
            sub.patches.push_back(sp);
        }
        if (exposedIndex < 0) {
            SubsetPatch sp;
            // (OpenFOAM 13: an `internal` patch.)
            const std::string ptype = of13 ? "internal" : "empty";
            sp.patch.name = newPatchName;
            sp.patch.type = ptype;
            sp.patch.start = static_cast<label>(faces.size());
            faces.insert(faces.end(), exposed.begin(), exposed.end());
            sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
            sp.info.name = sp.patch.name;
            sp.info.type = sp.patch.type;
            sp.info.groups = {ptype};
            sp.info.dict.setText("type", ptype);
            sp.info.dict.setText("inGroups", (of13 ? "List<word> 1(" : "1(") + ptype + ")");
            sub.patches.push_back(sp);
        }
        finishSubset(mesh, extras, sub);
        const PolyMesh& out = sub.mesh;
        const io::MeshExtras& outExtras = sub.extras;
        const auto& newCell = sub.newCell;
        const auto& newPoint = sub.newPoint;
        const auto& faceBack = sub.faceBack;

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

        if (of13) {
            // -noFields: the mesh alone (zones with it, no empty zone files,
            // sets left as they are).
            io::MeshExtras ox = outExtras;
            std::cout << "Writing mesh to \"" << location << "\"\n";
            io::writePolyMesh(out, outMeshDir.string(), wo, &ox, location);
            std::cout << "End\n\n";
            return 0;
        }
        // Fields of the start time.
        std::vector<std::pair<std::string, io::FieldData>> fields;
        const fs::path tdir = root / start.name;
        std::error_code ec;
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        if (fs::is_directory(tdir, ec)) {
            warnFilesWithoutHeader("subsetMesh", tdir, start.name);
            // Per class (OpenFOAM's order), names sorted:
            // "Subsetting <class> (a b c)".
            std::map<std::string, std::vector<std::string>> byClass;
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                const FieldKind kind = kindOf(cls);
                if (kind != FieldKind::vol && kind != FieldKind::point)
                    io::refuse("subsetMesh",
                               (tdir / name).string() + ": " + cls + " (only volume and point fields are subset yet)");
                byClass[cls].push_back(name);
            }
            // Each field is read and subset as its name is printed, so
            // OpenFOAM's mapping warnings come in between.
            for (const char* cls : {"volScalarField", "volVectorField", "volSphericalTensorField", "volSymmTensorField",
                                    "volTensorField", "pointScalarField", "pointVectorField",
                                    "pointSphericalTensorField", "pointSymmTensorField", "pointTensorField"}) {
                const bool point = std::string(cls).rfind("point", 0) == 0;
                auto it = byClass.find(cls);
                if (it == byClass.end()) continue;
                std::sort(it->second.begin(), it->second.end());
                std::cout << "Subsetting " << cls << " (";
                for (std::size_t i = 0; i < it->second.size(); ++i) {
                    const std::string& name = it->second[i];
                    std::cout << (i ? " " : "") << name;
                    std::vector<label> sizes;
                    for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                    const std::string path = (tdir / name).string();
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    if (point) {
                        io::FieldData f = io::readField(path, &extras.patches, nullptr, mesh.nPoints(), po);
                        io::FieldData o = subsetPointField(f, cls, mesh, sub, libNames, start.value, wo, path);
                        o.name = name;
                        fields.emplace_back(name, std::move(o));
                        continue;
                    }
                    io::FieldData f = io::readField(path, &extras.patches, &sizes, nCells, po);
                    f.name = name;  // the file name, also for *.orig files
                    io::FieldData o = subsetField(f, mesh, sub, path, wo, "subsetMesh", false, libNames, true);
                    o.name = name;
                    fields.emplace_back(name, std::move(o));
                }
                std::cout << ")\n";
            }
            if (fields.size() != fieldsIn(tdir, true).size())
                io::refuse("subsetMesh", tdir.string() + ": field classes other than vol and point fields");
        }

        io::writePolyMesh(out, outMeshDir.string(), wo, &outExtras, location);
        if (esi2412) writePointBoundary(out, outExtras, outMeshDir, location, wo, libNames);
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
            // cellSets, faceSets, then pointSets, each by name.
            auto rank = [](const std::string& c) { return c == "cellSet" ? 0 : c == "faceSet" ? 1 : 2; };
            std::sort(sets.begin(), sets.end(), [&](const auto& a, const auto& b) {
                return rank(a.second) != rank(b.second) ? rank(a.second) < rank(b.second) : a.first < b.first;
            });
            std::string lastCls;
            for (const auto& [name, cls] : sets) {
                if (cls != lastCls) {
                    // ReadFields: "Reading <class>: a b" for all sets of the class.
                    std::cout << "Reading " << cls << ":";
                    for (const auto& [n2, c2] : sets)
                        if (c2 == cls) std::cout << " " << n2;
                    std::cout << "\n";
                    lastCls = cls;
                }
                std::cout << "Subsetting " << cls << " " << name << "\n";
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
                // labelHashSet(2*min(set size, map size)) filled in new
                // label order, written in table order.
                std::sort(outLabels.begin(), outLabels.end());
                const label mapSize = cls == "cellSet"    ? static_cast<label>(sub.cellMap.size())
                                      : cls == "pointSet" ? out.nPoints()
                                                          : static_cast<label>(sub.faces.size());
                outLabels = labelHashSetOrder(outLabels, 2 * std::min(static_cast<label>(labels.size()), mapSize));
                const fs::path d = outMeshDir / "sets";
                fs::create_directories(d, ec);
                io::WriteOptions so = wo;
                so.binary = false;  // OpenFOAM writes set labels as text
                std::string text = io::fileHeader(cls.c_str(), location + "/sets", name, wo);
                const std::size_t at = text.size();
                io::appendLabelList(text, outLabels.data(), outLabels.size(), so);
                if (esi2412) {
                    // (v2412: a long list after a blank line, a short one
                    // ending at its bracket.)
                    io::foundationListGap(text, at, false);
                    std::size_t i = at;
                    while (i < text.size() && std::isdigit(static_cast<unsigned char>(text[i]))) ++i;
                    if (i > at && i < text.size() && text[i] == '(' && text.back() == '\n') text.pop_back();
                }
                text += io::fileFooter();
                io::writeFileContents((d / name).string(), text, wo.compress);
            }
        }
        std::cout << "Writing subsetted mesh and fields to time " << outTime << "\n";
        fs::create_directories(root / outTime, ec);
        for (const auto& [name, f] : fields) io::writeField((root / outTime / name).string(), f, outTime, wo);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela subsetMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
