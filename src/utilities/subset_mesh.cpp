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
#include "mesh_subset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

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

        MeshSubset sub;
        subsetCells(mesh, keep, sub);
        std::cout << "Subset " << sub.cellMap.size() << " of " << nCells << " cells\n\n";

        // Boundary faces patch by patch; internal faces with one kept cell
        // ("exposed") go, pointing out of it, to the end of the -patch patch
        // or of a new patch oldInternalFaces.
        std::vector<SubsetFace> exposed;
        for (label f = 0; f < nInternal; ++f) {
            const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            if (o != n) exposed.push_back({f, n});
        }
        auto& faces = sub.faces;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            SubsetPatch sp;
            sp.patch = mesh.patches[q];
            sp.info = extras.patches[q];
            sp.orig = static_cast<int>(q);
            sp.patch.start = static_cast<label>(faces.size());
            for (label i = 0; i < mesh.patches[q].size; ++i) {
                const label f = mesh.patches[q].start + i;
                if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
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
            sp.patch.name = "oldInternalFaces";
            sp.patch.type = "empty";
            sp.patch.start = static_cast<label>(faces.size());
            faces.insert(faces.end(), exposed.begin(), exposed.end());
            sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
            sp.info.name = sp.patch.name;
            sp.info.type = sp.patch.type;
            sp.info.groups = {"empty"};
            sp.info.dict.setText("type", "empty");
            sp.info.dict.setText("inGroups", "1(empty)");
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
                std::cout << "Subsetting " << cls << " (" << name << ")\n";
                io::FieldData o = subsetField(f, mesh, sub, path, wo, "subsetMesh", false);
                o.name = name;  // the file name, also for *.orig files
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
