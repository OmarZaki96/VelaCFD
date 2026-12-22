// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refineHexMesh`: OpenFOAM v1912's refineHexMesh (2x2x2 hexRef8
// refinement of the cells of a cellSet), using the engine behind
// dynamicRefineFvMesh (HexRefinement, which numbers the result as
// OpenFOAM's polyTopoChange does):
//  - the set is extended to keep 2:1 refinement across faces (OpenFOAM's
//    consistentRefinement; -minSet is refused);
//  - writes the mesh with cellLevel, pointLevel, level0Edge and
//    refinementHistory to constant (-overwrite) or the next time, and
//    removes polyMesh/sets;
//  - cells that are not hexahedra may be present but not refined;
//  - refused: meshes already refined (cellLevel present), face/point zones, and
//    fields in the start time (OpenFOAM maps and rewrites them).
#include "vela/utilities/refine_hex_mesh.hpp"

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "hex_refinement_faces.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/hex_refinement.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "refineHexMesh";

void writeLabelListFile(const fs::path& path, const std::string& location, const std::string& object,
                        const std::vector<label>& values, const io::WriteOptions& opts) {
    io::WriteOptions o = opts;
    std::string s = io::fileHeader("labelList", location, object, o);
    if (!io::foundationDialect() && io::esiVersion() >= 2412) {
        io::appendLabelIOList(s, values.data(), values.size(), o);  // (a blank line before the size)
    } else {
        s += "\n";
        io::appendLabelList(s, values.data(), values.size(), o);
        s += "\n";
    }
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, false);
}

}  // namespace

int runRefineHexMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, setName;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-region")
                region = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela refineHexMesh [-case <dir>] [-region <name>] [-overwrite] <cellSet>\n"
                             "Refine the cells of a cellSet 2x2x2 (hexRef8), as OpenFOAM's refineHexMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else if (setName.empty()) {
                setName = s;
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela refineHexMesh -help)");
            }
        }
        if (setName.empty()) throw std::runtime_error("missing cellSet argument");
        const fs::path root(caseDir);
        const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const fs::path meshDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
        if (fs::exists(meshDir / "cellLevel") || fs::exists(meshDir / "pointLevel"))
            io::refuse(kTool, "a mesh that is already refined (cellLevel/pointLevel)");
        auto nonEmpty = [](const std::vector<io::Zone>& zs) {
            for (const auto& z : zs)
                if (!z.labels.empty()) return true;
            return false;
        };
        if (nonEmpty(extras.faceZones) || nonEmpty(extras.pointZones))
            io::refuse(kTool, "meshes with face or point zones");
        io::TimeDir td{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) td = io::startTimeDir(caseDir, control);
        if (fs::is_directory(root / td.name / regionDir))
            for (const auto& e : fs::directory_iterator(root / td.name / regionDir))
                if (e.is_regular_file()) io::refuse(kTool, "fields in the start time (" + e.path().string() + ")");

        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << td.name << "\n\n";
        std::cout << "Reading cells to refine from cellSet " << setName << "\n\n";
        const std::vector<label> set = io::readSetLabels((meshDir / "sets" / setName).string());
        std::cout << "Read " << set.size() << " cells to refine from cellSet " << setName << "\n\n";

        HexRefinement hex(mesh);
        // (pointBoundaryMesh debug: hexRef8 constructs the pointMesh.)
        if (const io::Dictionary* ds = control.dict.findDict("DebugSwitches"))
            if (ds->found("pointBoundaryMesh") && ds->get<label>("pointBoundaryMesh") != 0) {
                std::cout << "pointBoundaryMesh::pointBoundaryMesh(const pointMesh&, const polyBoundaryMesh&): "
                             "constructed pointBoundaryMesh:\n";
                for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                    const std::string& t = mesh.patches[q].type;
                    if (t != "patch" && t != "wall" && t != "empty" && t != "symmetry" && t != "symmetryPlane" &&
                        t != "wedge")
                        io::refuse(kTool, "pointBoundaryMesh debug output with a " + t + " patch");
                    std::cout << "    index:" << q << " patch:" << mesh.patches[q].name << " type:" << t << "\n";
                }
            }
        std::cout << "Read mesh:\n    cells:" << mesh.nCells << "\n    faces:" << mesh.nFaces()
                  << "\n    points:" << mesh.nPoints() << "\n    cellLevel : min:0 max:0\n"
                  << "    pointLevel : min:0 max:0\n\n";
        std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
        for (label c : set) {
            if (c < 0 || c >= mesh.nCells) throw std::runtime_error("cellSet " + setName + ": cell out of range");
            if (hex.isProtected(c)) io::refuse(kTool, "refining cells that are not hexahedra");
            flags[static_cast<std::size_t>(c)] = 1;
        }
        hex.consistentRefinement(flags);
        // The engine keeps non-hexahedra unrefined by dropping the cells
        // that would need them refined; OpenFOAM would refine them.
        for (label c : set)
            if (!flags[static_cast<std::size_t>(c)])
                io::refuse(kTool, "2:1 refinement that reaches cells that are not hexahedra");
        std::vector<label> cells;
        for (label c = 0; c < mesh.nCells; ++c)
            if (flags[static_cast<std::size_t>(c)]) cells.push_back(c);
        PolyMesh refined = hex.mesh();
        std::vector<label> cellMids;
        if (!cells.empty()) {
            const MeshGeometry g = computeGeometry(hex.mesh());
            const HexRefinementMap map = hex.refine(cells, g.cellCentres, g.faceCentres);
            refined = hex.mesh();
            // Cell zones: a cell follows its parent, in new cell order.
            std::vector<label> oldZone(static_cast<std::size_t>(mesh.nCells), -1);
            for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
                for (label c : extras.cellZones[z].labels) oldZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
            for (io::Zone& z : extras.cellZones) z.labels.clear();
            for (label c = 0; c < refined.nCells; ++c) {
                const label z = oldZone[static_cast<std::size_t>(map.cellMap[static_cast<std::size_t>(c)])];
                if (z >= 0) extras.cellZones[static_cast<std::size_t>(z)].labels.push_back(c);
            }
            cellMids =
                orderHexRefinementFaces(mesh, std::vector<label>(static_cast<std::size_t>(mesh.nPoints()), 0),
                                        std::vector<label>(static_cast<std::size_t>(mesh.nCells), 0), cells, refined);
        }
        std::cout << "Refined from " << mesh.nCells << " to " << hex.mesh().nCells << " cells.\n\n";

        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // points at writePrecision
        std::string tname = td.name;
        fs::path outDir = meshDir;
        std::string location = (fs::path("constant") / regionDir / "polyMesh").string();
        if (!overwrite) {
            tname = io::timeName(td.value + control.deltaT, control);
            outDir = root / tname / regionDir / "polyMesh";
            location = (fs::path(tname) / regionDir / "polyMesh").string();
        }
        std::cout << "Writing mesh to " << tname << "\n";
        fs::create_directories(outDir);
        io::writePolyMesh(refined, outDir.string(), wo, &extras, location);
        writeLabelListFile(outDir / "cellLevel", location, "cellLevel", hex.cellLevel(), wo);
        writeLabelListFile(outDir / "pointLevel", location, "pointLevel", hex.pointLevel(), wo);
        {
            // OpenFOAM's compacted history: walking the cells, a child gets
            // the next index, then its parent, then the parent's other
            // children (ascending anchor label).
            std::vector<std::pair<label, std::vector<label>>> splitCells;
            std::vector<label> visible(static_cast<std::size_t>(refined.nCells), -1);
            {
                std::vector<std::vector<label>> cellPts(static_cast<std::size_t>(refined.nCells));
                for (label f = 0; f < refined.nFaces(); ++f) {
                    const label* v = refined.face(f);
                    for (label i = 0; i < refined.faceSize(f); ++i) {
                        cellPts[static_cast<std::size_t>(refined.owner[f])].push_back(v[i]);
                        if (f < refined.nInternalFaces())
                            cellPts[static_cast<std::size_t>(refined.neighbour[f])].push_back(v[i]);
                    }
                }
                const label nOldPoints = mesh.nPoints();
                std::vector<std::vector<label>> pointCells(static_cast<std::size_t>(refined.nPoints()));
                for (label c = 0; c < refined.nCells; ++c) {
                    auto& pts = cellPts[static_cast<std::size_t>(c)];
                    std::sort(pts.begin(), pts.end());
                    pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
                    for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
                }
                // Per refined cell its 8 children (the cells around its mid
                // point), by ascending anchor (their one old point).
                std::vector<label> groupOf(static_cast<std::size_t>(refined.nCells), -1);
                std::vector<std::vector<label>> kids(cellMids.size());
                for (std::size_t r = 0; r < cellMids.size(); ++r) {
                    std::vector<std::pair<label, label>> ak;
                    for (label c : pointCells[static_cast<std::size_t>(cellMids[r])]) {
                        label anchor = -1;
                        for (label p : cellPts[static_cast<std::size_t>(c)])
                            if (p < nOldPoints) anchor = p;
                        ak.push_back({anchor, c});
                        groupOf[static_cast<std::size_t>(c)] = static_cast<label>(r);
                    }
                    if (ak.size() != 8) throw std::runtime_error("refineHexMesh: a refined cell without 8 children");
                    std::sort(ak.begin(), ak.end());
                    for (const auto& x : ak) kids[r].push_back(x.second);
                }
                std::map<label, label> childIndex;  // cell -> history index
                label next = 0;
                for (label c = 0; c < refined.nCells; ++c) {
                    const label r = groupOf[static_cast<std::size_t>(c)];
                    if (r < 0 || childIndex.count(c)) continue;
                    childIndex[c] = next++;
                    splitCells.push_back({-1, {}});
                    const label par = next++;
                    splitCells.push_back({-1, {}});
                    std::vector<label> ch;
                    for (label k : kids[static_cast<std::size_t>(r)]) {
                        if (!childIndex.count(k)) {
                            childIndex[k] = next++;
                            splitCells.push_back({-1, {}});
                        }
                        ch.push_back(childIndex[k]);
                        splitCells[static_cast<std::size_t>(childIndex[k])].first = par;
                    }
                    splitCells[static_cast<std::size_t>(par)] = {-1, ch};
                }
                for (const auto& [c, idx] : childIndex) visible[static_cast<std::size_t>(c)] = idx;
            }
            io::WriteOptions ascii = wo;
            ascii.binary = false;
            // (v2412 writes the history and level0Edge in the binary
            // format when asked: the split entries as text, their child
            // lists and the visible cells as binary label lists.)
            const bool bin = wo.binary && !io::foundationDialect() && io::esiVersion() >= 2412;
            const io::WriteOptions& ho = bin ? wo : ascii;
            const auto binaryList = [](std::ostringstream& o, const std::vector<label>& v) {
                o << "\n" << v.size() << "\n";
                if (v.empty()) return;
                o << "(";
                for (label x : v) {
                    const std::int32_t y = static_cast<std::int32_t>(x);
                    o.write(reinterpret_cast<const char*>(&y), sizeof y);
                }
                o << ")";
            };
            std::ostringstream os;
            os << io::fileHeader("refinementHistory", location, "refinementHistory", ho);
            if (bin && splitCells.size() > 1) {
                os << "// splitCells\n\n" << splitCells.size() << "\n(";
                for (const auto& [parent, children] : splitCells) {
                    os << "\n" << parent << " ";
                    binaryList(os, children);
                }
                os << "\n)\n\n// visibleCells\n";
                binaryList(os, visible);
                os << io::fileFooter();
            } else {
                if (bin) io::refuse(kTool, "a binary refinementHistory of fewer than two entries");
                os << "// splitCells\n\n" << splitCells.size() << "\n(\n";
                for (const auto& [parent, children] : splitCells) {
                    os << parent << " " << children.size() << "(";
                    for (std::size_t k = 0; k < children.size(); ++k) os << (k ? " " : "") << children[k];
                    os << ")\n";
                }
                os << ")\n\n// visibleCells\n\n" << visible.size() << "\n(\n";
                for (label v : visible) os << v << "\n";
                os << ")\n" << io::fileFooter();
            }
            std::ofstream((outDir / "refinementHistory").string()) << os.str();
            std::ostringstream ls;
            ls << io::fileHeader("uniformDimensionedScalarField", location, "level0Edge", ho);
            ls.precision(control.writePrecision);
            ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n"
               << (!io::foundationDialect() && io::esiVersion() >= 2412 ? "\n" : "") << io::fileFooter();
            std::ofstream((outDir / "level0Edge").string()) << ls.str();
        }
        for (const char* z : {"cellZones", "faceZones", "pointZones"})
            if (!fs::exists(outDir / z)) {
                const std::string key = std::string(z) == "cellZones"   ? "cellLabels"
                                        : std::string(z) == "faceZones" ? "faceLabels"
                                                                        : "pointLabels";
                io::writeZones({}, (outDir / z).string(), "regIOobject", key.c_str(), wo, location);
            }
        fs::remove_all(outDir / "sets");
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela refineHexMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
