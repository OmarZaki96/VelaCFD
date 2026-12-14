// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToStarMesh`: writes the case's polyMesh as PROSTAR v4 files
// (meshExport.vrt, .cel and .bnd in the current directory;
// meshExport-<case name> with -case), byte for byte as OpenFOAM v1912's
// foamToStarMesh (STARCDMeshWriter) does.
//
//  - .vrt: "id x y z", 1-based ids, the points times -scale (default 1000,
//    m to mm) with 10 significant digits and a forced decimal point.
//  - .cel: per cell "id shape nLabels tableId material" and the labels,
//    each run of 8 on its own line led by "  id". Hexahedra, prisms,
//    tetrahedra and pyramids (as OpenFOAM's shape matcher numbers them)
//    are shapes 11/12/13/14 with their 1-based points; every other cell is
//    a polyhedron (255): an index table of face starts, then its faces
//    (owner faces, then neighbour faces, each turned to point out of it).
//    Material 2 when the cell table says MaterialType solid, else 1.
//  - cell tables: constant/polyMesh/cellTableId (when it has one entry per
//    cell) with constant/cellTable; otherwise from the cellZones: a
//    non-empty zone i gets id i+1, unzoned cells the next free id
//    (nZones+2, or 2 without zoned cells).
//  - .bnd (unless -noBnd): per boundary face "n cell face region 0 type":
//    the STAR face number of a primitive cell's model face, else the face's
//    position in the cell's face list; regions number the patches from 1
//    with Default_Boundary_Region skipped (later patches keep their index);
//    type = BoundaryType of the constant/boundaryRegion entry whose Label
//    is the patch name, else patch.
//
// Refused: time selection options and meshes in time directories,
// overlapping cell zones, a cellZone named "cells", constant/cellTable
// without a usable cellTableId, cells v1912's shape matcher aborts on and
// a boundaryRegion file with duplicate Labels.
#include "vela/utilities/foam_to_star_mesh.hpp"

#include <array>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../functionObjects/cell_shapes.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamToStarMesh";

// An IOMap<dictionary> file (cellTable, boundaryRegion): id -> key -> word.
std::map<label, std::map<std::string, std::string>> readIOMap(const fs::path& file) {
    std::ifstream in(file, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    const std::string t = ss.str();
    std::vector<std::string> tok;
    for (std::size_t i = 0; i < t.size();) {
        const char c = t[i];
        if (std::isspace(static_cast<unsigned char>(c))) {
            ++i;
        } else if (t.compare(i, 2, "//") == 0) {
            i = t.find('\n', i);
            if (i == std::string::npos) i = t.size();
        } else if (t.compare(i, 2, "/*") == 0) {
            const auto e = t.find("*/", i + 2);
            i = e == std::string::npos ? t.size() : e + 2;
        } else if (c == '{' || c == '}' || c == '(' || c == ')' || c == ';') {
            tok.emplace_back(1, c);
            ++i;
        } else {
            const std::size_t b = i;
            while (i < t.size() && !std::isspace(static_cast<unsigned char>(t[i])) &&
                   std::string("{}();").find(t[i]) == std::string::npos)
                ++i;
            tok.push_back(t.substr(b, i - b));
        }
    }
    std::size_t k = 0;
    if (k < tok.size() && tok[k] == "FoamFile") {
        k += 2;
        int depth = 1;
        while (k < tok.size() && depth > 0) {
            if (tok[k] == "{") ++depth;
            if (tok[k] == "}") --depth;
            ++k;
        }
    }
    auto bad = [&]() -> void { io::refuse(kTool, "an unreadable " + file.filename().string() + " file"); };
    if (k + 1 >= tok.size() || tok[k + 1] != "(") bad();
    k += 2;
    std::map<label, std::map<std::string, std::string>> out;
    while (k < tok.size() && tok[k] != ")") {
        char* end = nullptr;
        const long id = std::strtol(tok[k].c_str(), &end, 10);
        if (*end || k + 1 >= tok.size() || tok[k + 1] != "{") bad();
        k += 2;
        auto& d = out[static_cast<label>(id)];
        while (k < tok.size() && tok[k] != "}") {
            if (k + 2 >= tok.size() || tok[k + 2] != ";") bad();
            d[tok[k]] = tok[k + 1];
            k += 3;
        }
        ++k;
    }
    return out;
}

// primitiveMesh::cellShapes (degenerateMatcher with the mesh's owners): the
// hex, tet, prism and pyramid matchers in that order, vertex numbering
// exactly as theirs (including the pyramid matcher's apex, which walks its
// side face the wrong way round and can land on a base point). Returns the
// model and labels; -1 for any other cell (wedges, tet-wedges and unknown
// cells are all written as polyhedra).
class Matcher {
public:
    Matcher(const PolyMesh& mesh, label cell, const std::vector<label>& cf) : mesh_(mesh), cell_(cell), cf_(cf) {}

    int match(std::vector<label>& v) {
        if (hex(v)) return 0;
        if (tet(v)) return 1;
        if (prism(v)) return 2;
        if (pyr(v)) return 3;
        return -1;
    }

private:
    bool own(int lf) const { return mesh_.owner[static_cast<std::size_t>(cf_[static_cast<std::size_t>(lf)])] == cell_; }
    static int next(int v, int size, bool rightHand) {
        return rightHand ? (v + 1) % size : (v == 0 ? size - 1 : v - 1);
    }
    int size(int lf) const { return static_cast<int>(local_[static_cast<std::size_t>(lf)].size()); }
    int at(int lf, int fp) const { return local_[static_cast<std::size_t>(lf)][static_cast<std::size_t>(fp)]; }
    label global(int lv) const { return pointMap_[static_cast<std::size_t>(lv)]; }

    // calcLocalFaces + calcEdgeAddressing + calcPointFaceIndex; false when
    // the cell has another number of points.
    bool setup(int nVert) {
        local_.assign(cf_.size(), {});
        pointMap_.clear();
        std::map<label, int> lp;
        for (std::size_t i = 0; i < cf_.size(); ++i) {
            const label* f = mesh_.face(cf_[i]);
            for (label k = 0; k < mesh_.faceSize(cf_[i]); ++k) {
                auto it = lp.find(f[k]);
                if (it == lp.end()) {
                    if (static_cast<int>(pointMap_.size()) >= nVert) return false;
                    it = lp.emplace(f[k], static_cast<int>(pointMap_.size())).first;
                    pointMap_.push_back(f[k]);
                }
                local_[i].push_back(it->second);
            }
        }
        if (static_cast<int>(pointMap_.size()) != nVert) return false;
        edgeFaces_.clear();
        for (std::size_t i = 0; i < local_.size(); ++i) {
            const auto& f = local_[i];
            for (std::size_t k = 0; k < f.size(); ++k) {
                const int a = f[(k + f.size() - 1) % f.size()], b = f[k];
                auto& e1 = edgeFaces_.try_emplace({a, b}, std::array<int, 2>{-1, -1}).first->second;
                auto& e2 = edgeFaces_.try_emplace({b, a}, std::array<int, 2>{-1, -1}).first->second;
                if (e1[0] == -1) {
                    e1[0] = e2[0] = static_cast<int>(i);
                } else if (e1[1] == -1) {
                    e1[1] = e2[1] = static_cast<int>(i);
                } else {
                    io::refuse(kTool, "cells whose edges have more than two faces (v1912's matcher aborts)");
                }
            }
        }
        pointFace_.clear();
        for (std::size_t i = 0; i < local_.size(); ++i)
            for (std::size_t k = 0; k < local_[i].size(); ++k)
                pointFace_[{local_[i][k], static_cast<int>(i)}] = static_cast<int>(k);
        return true;
    }
    int other(int a, int b, int lf) const {
        const auto it = edgeFaces_.find({a, b});
        if (it != edgeFaces_.end()) {
            if (it->second[0] == lf) return it->second[1];
            if (it->second[1] == lf) return it->second[0];
        }
        io::refuse(kTool, "a cell the shape matcher cannot walk (v1912 aborts)");
    }
    int index(int lv, int lf) const {
        const auto it = pointFace_.find({lv, lf});
        return it == pointFace_.end() ? -1 : it->second;
    }
    bool sizes(std::size_t nFaces, int n3, int n4) const {
        if (cf_.size() != nFaces) return false;
        int t = 0, q = 0;
        for (label f : cf_) {
            const label n = mesh_.faceSize(f);
            if (n == 3)
                ++t;
            else if (n == 4)
                ++q;
            else
                return false;
        }
        return t == n3 && q == n4;
    }
    bool hex(std::vector<label>& v) {
        if (!sizes(6, 0, 6) || !setup(8)) return false;
        v.assign(8, -1);
        const int f4 = 0;
        const bool r4 = !own(f4);
        const int a0 = 0, a1 = next(a0, size(f4), r4), a2 = next(a1, size(f4), r4), a3 = next(a2, size(f4), r4);
        v[0] = global(at(f4, a0));
        v[1] = global(at(f4, a1));
        v[2] = global(at(f4, a2));
        v[3] = global(at(f4, a3));
        const int f0 = other(at(f4, a3), at(f4, a0), f4);
        const int b0 = index(at(f4, a0), f0), b4 = next(b0, size(f0), own(f0)), b7 = next(b4, size(f0), own(f0));
        v[4] = global(at(f0, b4));
        v[7] = global(at(f0, b7));
        const int f5 = other(at(f0, b4), at(f0, b7), f0);
        const int c4 = index(at(f0, b4), f5), c5 = next(c4, size(f5), own(f5)), c6 = next(c5, size(f5), own(f5));
        v[5] = global(at(f5, c5));
        v[6] = global(at(f5, c6));
        other(at(f4, a0), at(f4, a1), f4);
        other(at(f4, a1), at(f4, a2), f4);
        other(at(f4, a2), at(f4, a3), f4);
        return true;
    }
    bool tet(std::vector<label>& v) {
        if (!sizes(4, 4, 0) || !setup(4)) return false;
        v.assign(4, -1);
        const int f3 = 0;
        const bool r3 = !own(f3);
        const int a0 = 0, a1 = next(a0, size(f3), r3), a2 = next(a1, size(f3), r3);
        v[0] = global(at(f3, a0));
        v[1] = global(at(f3, a1));
        v[2] = global(at(f3, a2));
        other(at(f3, a0), at(f3, a1), f3);
        other(at(f3, a1), at(f3, a2), f3);
        const int f1 = other(at(f3, a2), at(f3, a0), f3);
        const int b0 = index(at(f3, a0), f1), b3 = next(b0, size(f1), own(f1));
        v[3] = global(at(f1, b3));
        return true;
    }
    bool prism(std::vector<label>& v) {
        if (!sizes(5, 2, 3) || !setup(6)) return false;
        v.assign(6, -1);
        int f0 = -1;
        for (int i = 0; i < static_cast<int>(local_.size()); ++i)
            if (size(i) == 3) {
                f0 = i;
                break;
            }
        const bool r0 = !own(f0);
        const int a0 = 0, a1 = next(a0, size(f0), r0);
        v[0] = global(at(f0, a0));
        v[1] = global(at(f0, a1));
        const int f4 = other(at(f0, a0), at(f0, a1), f0);
        if (size(f4) != 4) return false;
        const int b1 = index(at(f0, a1), f4), b4 = next(b1, size(f4), own(f4)), b3 = next(b4, size(f4), own(f4));
        v[4] = global(at(f4, b4));
        v[3] = global(at(f4, b3));
        const int f1 = other(at(f4, b3), at(f4, b4), f4);
        if (size(f1) != 3) return false;
        const int a2 = next(a1, size(f0), r0);
        v[2] = global(at(f0, a2));
        const int f3 = other(at(f0, a1), at(f0, a2), f0);
        const int c2 = index(at(f0, a2), f3), c5 = next(c2, size(f3), own(f3));
        v[5] = global(at(f3, c5));
        other(at(f0, a2), at(f0, a0), f0);
        return true;
    }
    bool pyr(std::vector<label>& v) {
        if (!sizes(5, 4, 1) || !setup(5)) return false;
        v.assign(5, -1);
        int f0 = -1;
        for (int i = 0; i < static_cast<int>(local_.size()); ++i)
            if (size(i) == 4) {
                f0 = i;
                break;
            }
        const bool r0 = !own(f0);
        const int a0 = 0, a1 = next(a0, size(f0), r0), a2 = next(a1, size(f0), r0), a3 = next(a2, size(f0), r0);
        v[0] = global(at(f0, a0));
        v[1] = global(at(f0, a1));
        v[2] = global(at(f0, a2));
        v[3] = global(at(f0, a3));
        other(at(f0, a3), at(f0, a0), f0);
        other(at(f0, a2), at(f0, a3), f0);
        other(at(f0, a1), at(f0, a2), f0);
        const int f4 = other(at(f0, a0), at(f0, a1), f0);
        const int b0 = index(at(f0, a0), f4), b4 = next(b0, size(f4), !own(f4));
        v[4] = global(at(f4, b4));
        return true;
    }

    const PolyMesh& mesh_;
    label cell_;
    const std::vector<label>& cf_;
    std::vector<std::vector<int>> local_;
    std::vector<label> pointMap_;
    std::map<std::pair<int, int>, std::array<int, 2>> edgeFaces_;
    std::map<std::pair<int, int>, int> pointFace_;
};

std::string num(double v) {
    char b[48];
    std::snprintf(b, sizeof b, "%#.10g", v);
    return b;
}

}  // namespace

int runFoamToStarMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool givenCase = false, writeBnd = true;
    double scale = 1000;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
                givenCase = true;
            } else if (s == "-noBnd") {
                writeBnd = false;
            } else if (s == "-scale" && i + 1 < argv.size()) {
                const std::string& v = argv[++i];
                char* end = nullptr;
                scale = std::strtod(v.c_str(), &end);
                if (v.empty() || *end) throw std::runtime_error("foamToStarMesh: bad -scale " + v);
            } else if (s == "-time" || s == "-latestTime" || s == "-constant" || s == "-noZero" || s == "-withZero" ||
                       s == "-noFunctionObjects") {
                io::refuse(kTool, "time selection option " + s);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToStarMesh [-case <dir>] [-noBnd] [-scale <f>]\n";
                return 0;
            } else {
                throw std::runtime_error("foamToStarMesh: unknown argument " + s);
            }
        }
        for (const auto& e : fs::directory_iterator(caseDir)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            char* end = nullptr;
            std::strtod(n.c_str(), &end);
            if (!n.empty() && *end == '\0' && fs::exists(e.path() / "polyMesh"))
                io::refuse(kTool, "a mesh in time directory " + n + " (v1912 writes one file set per changed mesh)");
        }
        io::MeshExtras ex;
        const std::string meshDir = io::polyMeshDir(caseDir);
        const PolyMesh mesh = io::readPolyMesh(meshDir, &ex, false);
        const fs::path constant = fs::path(caseDir) / "constant";
        const label nCells = mesh.nCells;

        // ---- cell tables
        std::map<label, std::map<std::string, std::string>> cellTable;
        const bool haveTable = fs::exists(constant / "cellTable");
        if (haveTable) cellTable = readIOMap(constant / "cellTable");
        std::vector<label> tableId;
        if (fs::exists(fs::path(meshDir) / "cellTableId")) {
            std::vector<label> ids = io::readSetLabels(meshDir + "/cellTableId");
            if (static_cast<label>(ids.size()) == nCells)
                tableId = std::move(ids);
            else
                std::cout << "cellTableId has incorrect number of cells  - use cellZone information\n";
        }
        if (tableId.empty()) {
            if (haveTable) io::refuse(kTool, "constant/cellTable without a matching polyMesh/cellTableId");
            tableId.assign(static_cast<std::size_t>(nCells), -1);
            label nZoneCells = 0;
            for (std::size_t z = 0; z < ex.cellZones.size(); ++z) {
                const io::Zone& zone = ex.cellZones[z];
                if (zone.name == "cells") io::refuse(kTool, "a cellZone named cells (v1912 confuses it)");
                nZoneCells += static_cast<label>(zone.labels.size());
                for (label c : zone.labels) {
                    if (c < 0 || c >= nCells) throw std::runtime_error("foamToStarMesh: bad cellZone label");
                    if (tableId[static_cast<std::size_t>(c)] != -1) io::refuse(kTool, "overlapping cell zones");
                    tableId[static_cast<std::size_t>(c)] = static_cast<label>(z) + 1;
                }
            }
            const label unzonedId = nZoneCells > 0 ? static_cast<label>(ex.cellZones.size()) + 2 : 2;
            for (label& t : tableId)
                if (t < 0) t = unzonedId;
        }

        std::string name = "meshExport";
        if (givenCase) {
            fs::path cp = fs::absolute(caseDir).lexically_normal();
            if (cp.filename().empty()) cp = cp.parent_path();
            name += "-" + cp.filename().string();
        }
        for (const char* ext : {".vrt", ".cel", ".bnd", ".inp"}) fs::remove(name + ext);
        auto writeFile = [](const std::string& path, const std::string& s) {
            std::ofstream f(path, std::ios::binary);
            if (!f) throw std::runtime_error("foamToStarMesh: cannot write " + path);
            f << s;
        };
        const std::string hdrTail = "\n4000 0 0 0 0 0 0 0\n";

        // ---- points
        {
            std::string s = "PROSTAR_VERTEX" + hdrTail;
            label id = 1;
            for (const Vec3& p : mesh.points)
                s += std::to_string(id++) + ' ' + num(scale * p.x) + ' ' + num(scale * p.y) + ' ' + num(scale * p.z) +
                     '\n';
            std::cout << "Writing " << name << ".vrt : " << mesh.points.size() << " points\n";
            writeFile(name + ".vrt", s);
        }

        // ---- cells
        const auto cellFaces = functionObjects::shapes::cellFaces(mesh);
        std::vector<CellShape> shapes(static_cast<std::size_t>(nCells));
        std::vector<int> starShape(static_cast<std::size_t>(nCells), 255);
        {
            std::string s = "PROSTAR_CELL" + hdrTail;
            for (label c = 0; c < nCells; ++c) {
                const auto& cf = cellFaces[static_cast<std::size_t>(c)];
                std::vector<label> pts;
                const std::size_t ci = static_cast<std::size_t>(c);
                static const CellModel models[4] = {CellModel::hex, CellModel::tet, CellModel::prism, CellModel::pyr};
                static const int starIds[4] = {11, 13, 12, 14};
                const int m = Matcher(mesh, c, cf).match(pts);
                if (m >= 0) {
                    shapes[ci] = {models[m], pts};
                    starShape[ci] = starIds[m];
                }
                const label tid = tableId[ci];
                int material = 1;
                const auto it = cellTable.find(tid);
                if (it != cellTable.end()) {
                    const auto m = it->second.find("MaterialType");
                    if (m != it->second.end() && m->second == "solid") material = 2;
                }
                std::vector<label> labs;
                label head = 0;
                if (starShape[ci] != 255) {
                    for (label p : shapes[ci].v) labs.push_back(p + 1);
                    head = static_cast<label>(labs.size());
                } else {
                    label count = static_cast<label>(cf.size()) + 1;
                    labs.push_back(count);
                    for (label f : cf) {
                        count += mesh.faceSize(f);
                        labs.push_back(count);
                    }
                    head = count;
                    for (label f : cf) {
                        const auto v = functionObjects::shapes::orientedFace(mesh, f, c, false);
                        for (label p : v) labs.push_back(p + 1);
                    }
                }
                s += std::to_string(c + 1) + ' ' + std::to_string(starShape[ci]) + ' ' + std::to_string(head) + ' ' +
                     std::to_string(tid) + ' ' + std::to_string(material);
                for (std::size_t k = 0; k < labs.size(); ++k) {
                    if (k % 8 == 0) s += "\n  " + std::to_string(c + 1);
                    s += ' ' + std::to_string(labs[k]);
                }
                s += '\n';
            }
            std::cout << "Writing " << name << ".cel : " << nCells << " cells\n";
            writeFile(name + ".cel", s);
        }

        // ---- boundary
        if (writeBnd) {
            std::map<label, std::map<std::string, std::string>> regions;
            if (fs::exists(constant / "boundaryRegion")) regions = readIOMap(constant / "boundaryRegion");
            std::map<std::string, std::string> bndTypeOf;
            for (const auto& [id, d] : regions) {
                const auto l = d.find("Label");
                if (l == d.end()) continue;
                if (bndTypeOf.count(l->second)) io::refuse(kTool, "a boundaryRegion file with duplicate Labels");
                const auto b = d.find("BoundaryType");
                bndTypeOf[l->second] = b == d.end() ? "patch" : b->second;
            }
            label defaultId = -1;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == "Default_Boundary_Region") {
                    defaultId = static_cast<label>(p);
                    break;
                }
            static const int hexT[6] = {4, 5, 2, 3, 0, 1};
            static const int prismT[6] = {0, 1, 4, 5, 2, -1};
            static const int tetT[6] = {5, 4, 2, 0, -1, -1};
            static const int pyrT[6] = {0, 4, 3, 5, 2, -1};
            std::string s = "PROSTAR_BOUNDARY" + hdrTail;
            label boundId = 0;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                label regionId = static_cast<label>(p);
                if (regionId == defaultId) continue;
                if (defaultId == -1 || regionId < defaultId) ++regionId;
                const Patch& pt = mesh.patches[p];
                const auto bt = bndTypeOf.find(pt.name);
                const std::string type = bt == bndTypeOf.end() ? "patch" : bt->second;
                for (label f = pt.start; f < pt.start + pt.size; ++f) {
                    const label c = mesh.owner[static_cast<std::size_t>(f)];
                    const std::size_t ci = static_cast<std::size_t>(c);
                    const auto& cf = cellFaces[ci];
                    label faceId = static_cast<label>(std::find(cf.begin(), cf.end(), f) - cf.begin());
                    if (starShape[ci] != 255) {
                        const label* fv = mesh.face(f);
                        const std::vector<label> fl(fv, fv + mesh.faceSize(f));
                        const auto sf = shapeFaces(shapes[ci]);
                        for (std::size_t k = 0; k < sf.size(); ++k)
                            if (sameFace(fl, sf[k])) {
                                faceId = static_cast<label>(k);
                                break;
                            }
                        const int* tab = starShape[ci] == 11   ? hexT
                                         : starShape[ci] == 12 ? prismT
                                         : starShape[ci] == 13 ? tetT
                                                               : pyrT;
                        faceId = tab[faceId];
                    }
                    ++boundId;
                    s += std::to_string(boundId) + ' ' + std::to_string(c + 1) + ' ' + std::to_string(faceId + 1) +
                         ' ' + std::to_string(regionId) + " 0 " + type + '\n';
                }
            }
            std::cout << "Writing " << name << ".bnd : " << boundId << " boundaries\n";
            writeFile(name + ".bnd", s);
        }
        std::cout << "\n\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamToStarMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
