// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineWallLayer`: OpenFOAM v1912's refineWallLayer.
//
//  - Patches: every patch whose name matches an entry, else (per entry) the
//    patches of every matching group; they are visited in patch order.
//  - Cells to cut: the cells of every point of the selected patches, in a
//    label hash set of 4x the patch faces, filled point by point (patch
//    points in first-use order, each point's cells ascending); -useSet keeps
//    only the cells in the cellSet.
//  - Cut edges: for each patch point, its edges (ascending, OpenFOAM's edge
//    numbering) to points off the selected patches, at `edgeFraction` from
//    the patch point.
//  - cellCuts walks each cell's loop through the cuts of its faces and
//    meshCutter splits it; polyTopoChange renumbers the mesh. The mesh (only
//    the mesh) is written to the next time, or over constant/polyMesh with
//    -overwrite (which then removes polyMesh/sets and *ProcAddressing).
//
// Cuts OpenFOAM's cellCuts would warn about or drop, zones, coupled patches
// and meshes outside constant are refused.

#include "vela/utilities/refine_wall_layer.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_cutter.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "refineWallLayer";

double parseScalar(const std::string& s) {
    std::size_t pos = 0;
    double v = 0;
    try {
        v = std::stod(s, &pos);
    } catch (const std::exception&) {
        pos = 0;
    }
    if (pos == 0 || pos != s.size()) throw std::runtime_error("edgeFraction: cannot read \"" + s + "\" as a number");
    return v;
}

}  // namespace

int runRefineWallLayer(const std::vector<std::string>& argv) {
    std::string caseDir = ".", setName;
    bool noOverwrite = false;
    bool overwrite = false, haveSet = false;
    std::vector<std::string> positional;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-useSet" && i + 1 < argv.size()) {
                setName = argv[++i];
                haveSet = true;
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela refineWallLayer [-case <dir>] [-overwrite] [-noOverwrite] [-useSet <name>] "
                             "<patches> "
                             "<edgeFraction>\n"
                             "Refine cells next to specified patches, as OpenFOAM's refineWallLayer does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-' &&
                       !(std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.')) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                positional.push_back(s);
            }
        }
        if (positional.size() != 2)
            throw std::runtime_error("expected 2 arguments (patches edgeFraction), found " +
                                     std::to_string(positional.size()));
        const std::vector<WordRe> pats = parseWordRes(positional[0], "patches", kTool);
        const double weight = parseScalar(positional[1]);

        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const StartTime startT = startTimeOf(control, caseDir);
        const std::string startName = startT.name;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh" / "points", ec) || fs::exists(e.path() / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "cyclicPeriodicAMI" ||
                p.type == "nonConformalCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);
        for (const auto* zl : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            for (const io::Zone& z : *zl)
                if (!z.labels.empty()) io::refuse(kTool, "a mesh with non-empty zones (zone " + z.name + ")");

        // polyBoundaryMesh::patchSet with groups.
        const std::size_t nPatches = mesh.patches.size();
        std::vector<char> selected(nPatches, 0);
        for (const WordRe& w : pats) {
            const std::vector<WordRe> one{w};
            bool any = false;
            for (std::size_t p = 0; p < nPatches; ++p)
                if (matchesWordRes(one, mesh.patches[p].name, kTool)) selected[p] = any = true;
            if (any) continue;
            for (std::size_t p = 0; p < nPatches; ++p)
                for (const std::string& g : extras.patches[p].groups)
                    if (matchesWordRes(one, g, kTool)) selected[p] = any = true;
            if (!any) io::refuse(kTool, "no patch or group matches " + w.text + " (OpenFOAM warns and ignores it)");
        }
        label nPatchFaces = 0;
        bool anySelected = false;
        for (std::size_t p = 0; p < nPatches; ++p)
            if (selected[p]) {
                anySelected = true;
                nPatchFaces += mesh.patches[p].size;
            }
        if (!anySelected) {
            std::string names;
            for (const Patch& p : mesh.patches) names += (names.empty() ? "" : " ") + p.name;
            throw std::runtime_error("Cannot find any patches in set " + positional[0] + "\nValid patches are (" +
                                     names + ")");
        }

        // Each selected patch's points in first-use order.
        std::vector<std::vector<label>> patchPoints(nPatches);
        std::vector<char> onPatch(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (std::size_t p = 0; p < nPatches; ++p) {
            if (!selected[p]) continue;
            std::vector<char> seen(static_cast<std::size_t>(mesh.nPoints()), 0);
            const Patch& pp = mesh.patches[p];
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const label v = mesh.face(f)[k];
                    if (!seen[static_cast<std::size_t>(v)]) {
                        seen[static_cast<std::size_t>(v)] = 1;
                        patchPoints[p].push_back(v);
                    }
                    onPatch[static_cast<std::size_t>(v)] = 1;
                }
        }

        // pointCells (ascending cells).
        std::vector<std::vector<label>> pointCells(static_cast<std::size_t>(mesh.nPoints()));
        {
            std::vector<label> lastCell(static_cast<std::size_t>(mesh.nPoints()), -1);
            std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
            for (label f = 0; f < mesh.nFaces(); ++f) {
                cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
                if (f < mesh.nInternalFaces())
                    cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
            }
            for (label c = 0; c < mesh.nCells; ++c)
                for (label f : cellFaces[static_cast<std::size_t>(c)])
                    for (label k = 0; k < mesh.faceSize(f); ++k) {
                        const label v = mesh.face(f)[k];
                        if (lastCell[static_cast<std::size_t>(v)] == c) continue;
                        lastCell[static_cast<std::size_t>(v)] = c;
                        pointCells[static_cast<std::size_t>(v)].push_back(c);
                    }
        }
        std::vector<label> inserted;
        for (std::size_t p = 0; p < nPatches; ++p)
            for (label v : patchPoints[p])
                for (label c : pointCells[static_cast<std::size_t>(v)]) inserted.push_back(c);
        std::vector<label> cells = labelHashSetOrder(inserted, 4 * nPatchFaces);

        if (haveSet) {
            std::cout << "Subsetting cells to cut based on cellSet" << setName << "\n\n";
            const fs::path setPath = fs::path(pmDir) / "sets" / setName;
            if (!fs::exists(setPath, ec) && !fs::exists(setPath.string() + ".gz", ec))
                throw std::runtime_error("cannot find cellSet " + setPath.string());
            const std::vector<label> setLabels = io::readSetLabels(setPath.string());
            std::vector<char> inSet(static_cast<std::size_t>(mesh.nCells), 0);
            std::size_t nSet = 0;
            for (label c : setLabels) {
                if (c < 0 || c >= mesh.nCells) throw std::runtime_error("cellSet " + setName + ": cell out of range");
                if (!inSet[static_cast<std::size_t>(c)]) ++nSet;
                inSet[static_cast<std::size_t>(c)] = 1;
            }
            std::cout << "Read " << nSet << " cells from cellSet \"constant/polyMesh/sets/" << setName << "\"\n\n";
            cells.erase(std::remove_if(cells.begin(), cells.end(),
                                       [&](label c) { return !inSet[static_cast<std::size_t>(c)]; }),
                        cells.end());
            std::cout << "Removed from cells to cut all the ones not in set " << setName << "\n\n";
        }

        // The cut edges.
        const auto edgeIndex = cutter::foamEdgeNumbers(mesh);
        std::vector<std::pair<label, label>> edges(edgeIndex.size());
        for (const auto& [k, e] : edgeIndex)
            edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu)};
        std::vector<std::vector<label>> pointEdges(static_cast<std::size_t>(mesh.nPoints()));
        for (std::size_t e = 0; e < edges.size(); ++e) {
            pointEdges[static_cast<std::size_t>(edges[e].first)].push_back(static_cast<label>(e));
            pointEdges[static_cast<std::size_t>(edges[e].second)].push_back(static_cast<label>(e));
        }
        std::vector<label> cutEdges;
        std::vector<double> weights;
        for (std::size_t p = 0; p < nPatches; ++p)
            for (label v : patchPoints[p])
                for (label e : pointEdges[static_cast<std::size_t>(v)]) {
                    const auto& ed = edges[static_cast<std::size_t>(e)];
                    const label other = ed.first == v ? ed.second : ed.first;
                    if (onPatch[static_cast<std::size_t>(other)]) continue;
                    cutEdges.push_back(e);
                    weights.push_back(ed.first == v ? weight : 1 - weight);
                }
        std::cout << "Refining:\n    cells:" << cells.size() << "\n    edges:" << cutEdges.size() << "\n";

        cutter::CutResult cut;
        try {
            cut = cutter::cutCellsByEdges(mesh, cells, cutEdges, weights);
        } catch (const std::runtime_error& e) {
            io::refuse(kTool, std::string("these cuts (") + e.what() + ")");
        }
        const label nC = mesh.nCells;
        PolyMesh ext = mesh;
        for (const Vec3& q : cut.newPoints) ext.points.push_back(q);
        ext.nCells = nC + static_cast<label>(cut.addedCellMaster.size());
        std::vector<TopoFace> tf(cut.faces.size());
        for (std::size_t i = 0; i < cut.faces.size(); ++i) {
            const auto& cf = cut.faces[i];
            tf[i].v = cf.v;
            tf[i].own = cf.own;
            tf[i].nei = cf.nei;
            tf[i].patch = cf.patch;
            tf[i].master = cf.master;
        }
        const TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                        std::vector<char>(ext.points.size(), 0));
        std::cout << "Finished refining\n";

        const std::string outTime = overwrite ? startName : io::timeName(startT.value + control.deltaT, control);
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = "constant/polyMesh";
        } else {
            outDir = root / outTime / "polyMesh";
            location = outTime + "/polyMesh";
        }
        std::cout << "Writing refined mesh to time " << outTime << "\n";
        io::MeshExtras ox = extras;
        io::WriteOptions mo = wo;
        mo.pointsMinPrecision = 0;
        io::writePolyMesh(r.mesh, outDir.string(), mo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        // topoSet::removeFiles and processorMeshes::removeFiles on the
        // faces instance.
        fs::remove_all(outDir / "sets", ec);
        for (const char* n : {"pointProcAddressing", "faceProcAddressing", "cellProcAddressing",
                              "boundaryProcAddressing", "procAddressing"}) {
            fs::remove(outDir / n, ec);
            fs::remove(outDir / (std::string(n) + ".gz"), ec);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela refineWallLayer):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
