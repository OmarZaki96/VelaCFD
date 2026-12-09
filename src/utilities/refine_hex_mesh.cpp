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
//  - refused: meshes already refined (cellLevel present), zones, and
//    fields in the start time (OpenFOAM maps and rewrites them).
#include "vela/utilities/refine_hex_mesh.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>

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
    s += "\n";
    io::appendLabelList(s, values.data(), values.size(), o);
    s += "\n" + io::fileFooter();
    io::writeFileContents(path.string(), s, false);
}

// OpenFOAM's vertex order for the 12 new internal faces of each refined
// cell (hexRef8::createInternalFaces / storeMidPointInfo): the cell's faces
// in cells() order (owned, then neighbour faces, each ascending), each
// anchor's next and previous edges; a face is made when its edge mid has
// both anchors and both face mids: (faceMid, edgeMid, otherFaceMid,
// cellMid), or from otherFaceMid when the order does not match the face's
// owner, flipped (first vertex kept) when the second anchor's child is the
// lower cell. Only level-0 cells (one refinement).
std::vector<label> orderInternalFaces(const PolyMesh& oldMesh, const std::vector<label>& refined, PolyMesh& m) {
    std::vector<label> cellMids;
    const label nOldPoints = oldMesh.nPoints();
    // Point neighbours in the new mesh.
    std::vector<std::vector<label>> nbrs(static_cast<std::size_t>(m.nPoints()));
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        for (label i = 0; i < n; ++i) {
            const label a = v[i], b = v[(i + 1) % n];
            nbrs[static_cast<std::size_t>(a)].push_back(b);
            nbrs[static_cast<std::size_t>(b)].push_back(a);
        }
    }
    for (auto& l : nbrs) {
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
    }
    auto common = [&](label a, label b, auto pred) {
        std::vector<label> out;
        const auto& la = nbrs[static_cast<std::size_t>(a)];
        const auto& lb = nbrs[static_cast<std::size_t>(b)];
        std::set_intersection(la.begin(), la.end(), lb.begin(), lb.end(), std::back_inserter(out));
        out.erase(std::remove_if(out.begin(), out.end(), [&](label p) { return !pred(p); }), out.end());
        if (out.size() != 1) throw std::runtime_error("refineHexMesh: cannot identify a mid point");
        return out[0];
    };
    auto isNew = [&](label p) { return p >= nOldPoints; };
    auto edgeMid = [&](label a, label b) { return common(a, b, isNew); };
    auto hasOldNbr = [&](label p) {
        for (label q : nbrs[static_cast<std::size_t>(p)])
            if (q < nOldPoints) return true;
        return false;
    };
    // Old cells() order.
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(oldMesh.nCells));
    for (label f = 0; f < oldMesh.nFaces(); ++f) cellFaces[static_cast<std::size_t>(oldMesh.owner[f])].push_back(f);
    for (label f = 0; f < oldMesh.nInternalFaces(); ++f)
        cellFaces[static_cast<std::size_t>(oldMesh.neighbour[f])].push_back(f);
    // New internal faces by sorted vertices.
    std::map<std::vector<label>, label> byPoints;
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        std::vector<label> k(m.face(f), m.face(f) + m.faceSize(f));
        std::sort(k.begin(), k.end());
        byPoints[k] = f;
    }
    for (label c : refined) {
        const auto& cf = cellFaces[static_cast<std::size_t>(c)];
        auto faceVerts = [&](label f) {
            return std::vector<label>(oldMesh.face(f), oldMesh.face(f) + oldMesh.faceSize(f));
        };
        auto faceMidOf = [&](const std::vector<label>& fv) {
            return common(edgeMid(fv[0], fv[1]), edgeMid(fv[1], fv[2]), [&](label p) { return isNew(p); });
        };
        const label fm0 = faceMidOf(faceVerts(cf[0]));
        label cellMid = -1;
        for (std::size_t i = 1; i < cf.size() && cellMid < 0; ++i) {
            const label fm1 = faceMidOf(faceVerts(cf[i]));
            std::vector<label> out;
            const auto& la = nbrs[static_cast<std::size_t>(fm0)];
            const auto& lb = nbrs[static_cast<std::size_t>(fm1)];
            std::set_intersection(la.begin(), la.end(), lb.begin(), lb.end(), std::back_inserter(out));
            for (label p : out)
                if (isNew(p) && !hasOldNbr(p)) cellMid = p;
        }
        if (cellMid < 0) throw std::runtime_error("refineHexMesh: cannot find a cell mid point");
        cellMids.push_back(cellMid);
        std::map<label, std::pair<label, label>> toAnchors, toFaceMids;
        for (label f : cf) {
            const std::vector<label> fv = faceVerts(f);
            const label n = static_cast<label>(fv.size());
            const label fmid = faceMidOf(fv);
            const bool owned = oldMesh.owner[f] == c;
            for (label fp0 = 0; fp0 < n; ++fp0) {
                const label p0 = fv[static_cast<std::size_t>(fp0)];
                for (int pass = 0; pass < 2; ++pass) {
                    const bool faceOrder = pass == 0;
                    const label other = faceOrder ? fv[static_cast<std::size_t>((fp0 + 1) % n)]
                                                  : fv[static_cast<std::size_t>((fp0 + n - 1) % n)];
                    const label em = edgeMid(p0, other);
                    bool changed = false, twoAnchors = false, twoFaces = false;
                    auto ia = toAnchors.find(em);
                    if (ia == toAnchors.end()) {
                        toAnchors[em] = {p0, -1};
                    } else {
                        auto& e = ia->second;
                        if (p0 != e.first && e.second == -1) {
                            e.second = p0;
                            changed = true;
                        }
                        twoAnchors = e.first != -1 && e.second != -1;
                    }
                    auto iff = toFaceMids.find(em);
                    if (iff == toFaceMids.end()) {
                        toFaceMids[em] = {fmid, -1};
                    } else {
                        auto& e = iff->second;
                        if (fmid != e.first && e.second == -1) {
                            e.second = fmid;
                            changed = true;
                        }
                        twoFaces = e.first != -1 && e.second != -1;
                    }
                    if (!(changed && twoAnchors && twoFaces)) continue;
                    const auto& an = toAnchors[em];
                    const auto& fms = toFaceMids[em];
                    const label otherFm = fms.first == fmid ? fms.second : fms.first;
                    std::vector<label> nf;
                    if (faceOrder == owned)
                        nf = {fmid, em, otherFm, cellMid};
                    else
                        nf = {otherFm, em, fmid, cellMid};
                    const label otherAnchor = an.first == p0 ? an.second : an.first;
                    // Children are numbered by ascending anchor label.
                    if (!(p0 < otherAnchor)) std::reverse(nf.begin() + 1, nf.end());
                    std::vector<label> k = nf;
                    std::sort(k.begin(), k.end());
                    const auto it = byPoints.find(k);
                    if (it == byPoints.end()) throw std::runtime_error("refineHexMesh: new internal face not found");
                    const label g = it->second;
                    label* v = m.faceVertices.data() + m.faceOffsets[static_cast<std::size_t>(g)];
                    std::vector<label> cur(v, v + 4);
                    bool rot = false;
                    for (int r = 0; r < 4 && !rot; ++r) {
                        std::rotate(cur.begin(), cur.begin() + 1, cur.end());
                        rot = cur == nf;
                    }
                    if (!rot) throw std::runtime_error("refineHexMesh: new internal face orientation differs");
                    std::copy(nf.begin(), nf.end(), v);
                }
            }
        }
    }
    return cellMids;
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
        if (nonEmpty(extras.cellZones) || nonEmpty(extras.faceZones) || nonEmpty(extras.pointZones))
            io::refuse(kTool, "meshes with zones");
        io::TimeDir td{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) td = io::startTimeDir(caseDir, control);
        if (fs::is_directory(root / td.name / regionDir))
            for (const auto& e : fs::directory_iterator(root / td.name / regionDir))
                if (e.is_regular_file()) io::refuse(kTool, "fields in the start time (" + e.path().string() + ")");

        std::cout << "Reading cells to refine from cellSet " << setName << "\n\n";
        const std::vector<label> set = io::readSetLabels((meshDir / "sets" / setName).string());
        std::cout << "Read " << set.size() << " cells to refine from cellSet " << setName << "\n\n";

        HexRefinement hex(mesh);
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
            hex.refine(cells, g.cellCentres, g.faceCentres);
            refined = hex.mesh();
            cellMids = orderInternalFaces(mesh, cells, refined);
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
            std::ostringstream os;
            os << io::fileHeader("refinementHistory", location, "refinementHistory", ascii);
            os << "// splitCells\n\n" << splitCells.size() << "\n(\n";
            for (const auto& [parent, children] : splitCells) {
                os << parent << " " << children.size() << "(";
                for (std::size_t k = 0; k < children.size(); ++k) os << (k ? " " : "") << children[k];
                os << ")\n";
            }
            os << ")\n\n// visibleCells\n\n" << visible.size() << "\n(\n";
            for (label v : visible) os << v << "\n";
            os << ")\n" << io::fileFooter();
            std::ofstream((outDir / "refinementHistory").string()) << os.str();
            std::ostringstream ls;
            ls << io::fileHeader("uniformDimensionedScalarField", location, "level0Edge", ascii);
            ls.precision(control.writePrecision);
            ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n" << io::fileFooter();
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
