// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela star4ToFoam`: converts a STAR-CD/PROSTAR v4 mesh (<prefix>.vrt,
// .cel, .bnd) as OpenFOAM v1912's star4ToFoam (STARCDMeshReader and the
// meshReader library) does.
//
// Reading:
//  - .vrt: after two header lines, "id x y z" until a non-label token;
//    points kept in file order. v1912 never applies -scale (meshReader
//    calls readGeometry() with its default factor 1), so neither does this.
//  - .cel: "id shape nLabels tableId type" and the labels, each run of 8
//    preceded by the cell id. Fluid cells (type 1), solid cells (2, only
//    with -solids) and baffles (3) are kept; shapes 11/12/13/14 are hex,
//    prism, tet and pyramid (model faces), 255 a polyhedron (an index table
//    of face starts, faces with consecutive repeated points collapsed and
//    faces under 3 points dropped). Each fluid/solid/shell table id seen
//    first gets a cellTable entry (Label cellTable_<id>, MaterialType).
//  - points no cell face uses are dropped (order kept).
//  - .bnd: "id cell face region config type"; each region (in order of
//    first appearance, its first type) becomes a patch named
//    <type>_<region> (type lower-cased; symp -> symplane, cycl -> cyclic,
//    baff -> baffle, moni -> monitoring), sorted by region, plus
//    Default_Boundary_Region (type none) last; the baffle patch goes just
//    before it. Faces are mapped through STAR's face numbering per shape.
//
// Mesh (meshReader): internal faces cell by cell (each cell's unmatched
// faces paired with the lowest higher cell sharing an equal face, in
// increasing neighbour order); baffles matched to the two cell faces they
// cover; then the patch faces in patch order (baffle patches: all first
// sides, then all second sides; monitoring patches become faceZones and
// add no faces); then the remaining baffle sides and every unmatched cell
// face in the last patch. Empty patches are removed (v1912 then keeps the
// physical types in their old positions, which this follows). Types:
// symplane -> symmetry, wall -> wall, baffle -> empty (physicalType
// baffle), others patch with the STAR type as physicalType. More than one
// used cell table -> cellZones.
//
// Writing: the polyMesh in binary (ASCII with -ascii), points with 10
// digits; constant/cellTable, constant/polyMesh/interfaces (baffle face
// pairs, a labelPair list), origCellId (binary) and cellTableId (ASCII).
//
// Refused: oldCyclic patches (STAR cyclics), more than one baffle patch
// (v1912 overlaps it with the default patch), existing constant/cellTable,
// constant/boundaryRegion or constant/polyMesh/boundary files (v1912 reads
// names and types from them), unknown vertices, cells of other shapes,
// repeated vertices in primitive cells, boundary faces on unknown faces,
// on internal faces or given twice, monitoring faces that are not mesh
// faces (v1912 leaves those entries uninitialised), region ids of 1000 and
// over, and more than 100 cell tables.
//
// `vela fireToFoam`: an AVL/FIRE polyhedral mesh (.fpma ASCII, .fpmb
// binary: int32 labels, double coordinates, int64-sized strings) as
// v1912's fireToFoam (FIREMeshReader) converts it: points (scaled when
// -scale differs from 1 by more than 1e-15), faces (flipped, first point
// kept: FIRE normals point inwards), cells as lists of faces (first lister
// = owner, second = neighbour, more are dropped with a warning), then
// selections: cell selections become cellTable entries 1.. (Label = the
// cleaned name, MaterialType fluid), face selections patches (a later
// selection wins), others are skipped. Internal faces keep their file
// order (owner the lower cell, the face itself not turned); boundary faces
// follow by selection, unselected ones in __MISSED_FACES__; empty patches
// are dropped; patches are type patch. Written like star4ToFoam (binary
// unless -ascii, 10-digit points, cellTable/interfaces/origCellId/
// cellTableId, cellZones when more than one table is used). Refused: -check,
// duplicate patch names, out-of-range labels, unused faces and cells
// without faces.
#include "vela/utilities/star4_to_foam.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using Face = std::vector<label>;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("star4ToFoam: " + msg); }
[[noreturn]] void refuse(const std::string& what) { io::refuse("star4ToFoam", what); }

// A token cursor over a whole file (whitespace-separated tokens).
class Cursor {
public:
    bool open(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) return false;
        std::ostringstream s;
        s << in.rdbuf();
        text_ = s.str();
        pos_ = 0;
        return true;
    }
    // Next token, or empty at the end.
    std::string token() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        const std::size_t b = pos_;
        while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        return text_.substr(b, pos_ - b);
    }
    void toNewline() {
        while (pos_ < text_.size() && text_[pos_] != '\n') ++pos_;
        if (pos_ < text_.size()) ++pos_;
    }
    // STARCDCore::readHeader: a word and a version, each up to its line end.
    void header(const char* magic, const std::string& file) {
        const std::string m = token();
        toNewline();
        token();
        toNewline();
        if (m != magic) std::cout << "Header mismatch " << magic << "  " << file << "\n";
    }

private:
    std::string text_;
    std::size_t pos_ = 0;
};

bool isLabel(const std::string& t) {
    if (t.empty()) return false;
    std::size_t i = t[0] == '-' || t[0] == '+' ? 1 : 0;
    if (i == t.size()) return false;
    for (; i < t.size(); ++i)
        if (!std::isdigit(static_cast<unsigned char>(t[i]))) return false;
    return true;
}
label toLabel(const std::string& t, const std::string& what) {
    if (!isLabel(t)) fail("expected a label in " + what + ", found '" + t + "'");
    return static_cast<label>(std::strtoll(t.c_str(), nullptr, 10));
}
double toScalar(const std::string& t, const std::string& what) {
    char* end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (t.empty() || *end) fail("expected a number in " + what + ", found '" + t + "'");
    return v;
}

// face::compare: 1 same cyclic order, -1 reversed, 0 different.
int compareFaces(const Face& a, const Face& b) {
    const std::size_t n = a.size();
    if (n != b.size() || n == 0) return 0;
    if (n == 1) return a[0] == b[0] ? 1 : 0;
    for (std::size_t s = 0; s < n; ++s) {
        if (b[s] != a[0]) continue;
        bool fwd = true, bwd = true;
        for (std::size_t k = 1; k < n && (fwd || bwd); ++k) {
            if (a[k] != b[(s + k) % n]) fwd = false;
            if (a[k] != b[(s + n - k) % n]) bwd = false;
        }
        if (fwd) return 1;
        if (bwd) return -1;
    }
    return 0;
}

// face::collapse: consecutive repeated points removed (also last vs first).
void collapse(Face& f) {
    if (f.size() < 2) return;
    std::size_t ci = 0;
    for (std::size_t i = 1; i < f.size(); ++i)
        if (f[i] != f[ci]) f[++ci] = f[i];
    if (f[ci] != f[0]) ++ci;
    f.resize(ci);
}

// STAR face number (0-based) -> OpenFOAM model face, per shape.
int starToFoamFace(CellModel m, label f) {
    static const int hexT[6] = {4, 5, 2, 3, 0, 1};
    static const int prismT[6] = {0, 1, 4, -1, 2, 3};
    static const int tetT[6] = {3, -1, 2, -1, 1, 0};
    static const int pyrT[6] = {0, -1, 4, 2, 1, 3};
    if (f < 0 || f > 5) return -1;
    switch (m) {
        case CellModel::hex:
            return hexT[f];
        case CellModel::prism:
            return prismT[f];
        case CellModel::tet:
            return tetT[f];
        case CellModel::pyr:
            return pyrT[f];
    }
    return -1;
}

// ASCII label list as UList::writeList does (uniform "N{v}", short lists
// on one line).
void appendLabels(std::string& out, const std::vector<label>& v, const io::WriteOptions& o) {
    if (o.binary) {
        out += "\n" + std::to_string(v.size()) + "\n";
        if (!v.empty()) {
            out += "(";
            for (label x : v) {
                const std::int32_t y = static_cast<std::int32_t>(x);
                out.append(reinterpret_cast<const char*>(&y), sizeof y);
            }
            out += ")";
        }
        return;
    }
    const bool uniform = v.size() > 1 && std::all_of(v.begin(), v.end(), [&](label x) { return x == v[0]; });
    if (uniform) {
        out += std::to_string(v.size()) + "{" + std::to_string(v[0]) + "}";
    } else if (v.size() <= 10) {
        out += std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
        out += ")";
    } else {
        out += "\n" + std::to_string(v.size()) + "\n(\n";
        for (label x : v) out += std::to_string(x) + "\n";
        out += ")\n";
    }
}

struct Cell {
    bool generic = false;  // polyhedron
    CellModel model = CellModel::hex;
    std::vector<Face> faces;
};

struct CellFaceId {
    label cell = -1, face = -1;
    bool used() const { return cell >= 0; }
};

// A cellTable entry (meshReader's cellTable: id -> Label, MaterialType).
struct TableEntry {
    label id = 0;
    std::string name, material;
};

// cellTable (a Map<dictionary>) iterates in hash order: bucket id mod 128,
// newest first within a bucket. Sorts the entries that way and adds
// cellTable::addCellZones's zones (one per used table, only when more
// than one is used) to ox. v1912 names the zones through a second map
// whose order reverses entries sharing a bucket, so those are refused.
void orderCellTable(std::vector<TableEntry>& entries, const std::vector<label>& cellTableId, label nCells,
                    io::MeshExtras& ox, const char* tool) {
    if (entries.size() > 100) io::refuse(tool, "more than 100 cell tables");
    std::vector<std::size_t> idx(entries.size());
    for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) {
        const label ba = entries[a].id & 127, bb = entries[b].id & 127;
        if (ba != bb) return ba < bb;
        return a > b;
    });
    std::vector<TableEntry> ordered;
    for (std::size_t i : idx) ordered.push_back(entries[i]);
    entries = std::move(ordered);
    std::vector<io::Zone> zones;
    for (const TableEntry& e : entries) {
        io::Zone z;
        z.name = e.name;
        z.type = "cellZone";
        for (label c = 0; c < nCells; ++c)
            if (cellTableId[static_cast<std::size_t>(c)] == e.id) z.labels.push_back(c);
        if (!z.labels.empty()) zones.push_back(std::move(z));
    }
    if (zones.size() > 1) {
        for (std::size_t k = 1; k < entries.size(); ++k)
            if ((entries[k].id & 127) == (entries[k - 1].id & 127))
                io::refuse(tool, "cell table ids that differ by a multiple of 128 (v1912 swaps their zone names)");
        ox.cellZones = std::move(zones);
    } else {
        std::cout << "cellZones not used\n";
    }
}

// meshReader::writeAux: constant/cellTable, polyMesh/interfaces (a
// labelPair list), origCellId (binary) and cellTableId (ASCII).
void writeReaderAux(const fs::path& constant, const std::string& outDir, const std::vector<TableEntry>& entries,
                    const std::vector<std::array<label, 2>>& interfaces, const std::vector<label>& origCellId,
                    const std::vector<label>& cellTableId) {
    io::WriteOptions asciiOpts;
    asciiOpts.precision = 10;
    {
        std::string s = io::fileHeader("IOMap<dictionary>", "constant", "cellTable", asciiOpts,
                                       "persistent data for thirdParty mesh <-> OpenFOAM translation");
        s += "\n" + std::to_string(entries.size()) + "\n(\n";
        for (const TableEntry& e : entries) {
            s += std::to_string(e.id) + " \n{\n";
            s += "    Label           " + e.name + ";\n";
            s += "    MaterialType    " + e.material + ";\n}\n\n";
        }
        s += ")";
        io::writeFileContents((constant / "cellTable").string(), s, false);
    }
    {
        std::string s = io::fileHeader("labelListList", "constant/polyMesh", "interfaces", asciiOpts,
                                       "as yet unsupported interfaces (baffles)");
        auto pair = [](const std::array<label, 2>& i) {
            return "(" + std::to_string(i[0]) + " " + std::to_string(i[1]) + ")";
        };
        if (interfaces.size() <= 10) {
            s += std::to_string(interfaces.size()) + "(";
            for (std::size_t k = 0; k < interfaces.size(); ++k) s += (k ? " " : "") + pair(interfaces[k]);
            s += ")";
        } else {
            s += "\n" + std::to_string(interfaces.size()) + "\n(\n";
            for (const auto& i : interfaces) s += pair(i) + "\n";
            s += ")\n";
        }
        s += io::fileFooter();
        io::writeFileContents(outDir + "/interfaces", s, false);
    }
    auto writeLabels = [&](const char* name, const std::vector<label>& v, bool binary) {
        io::WriteOptions o = asciiOpts;
        o.binary = binary;
        std::string s = io::fileHeader("labelList", "constant/polyMesh", name, o,
                                       "persistent data for star-cd <-> foam translation");
        appendLabels(s, v, o);
        s += io::fileFooter();
        io::writeFileContents(outDir + "/" + name, s, false);
    };
    writeLabels("origCellId", origCellId, true);
    writeLabels("cellTableId", cellTableId, false);
}
}  // namespace

int runStar4ToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", prefix;
    bool ascii = false, keepSolids = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-ascii") {
                ascii = true;
            } else if (s == "-solids") {
                keepSolids = true;
            } else if (s == "-scale" && i + 1 < argv.size()) {
                ++i;  // read but unused, as in v1912
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela star4ToFoam [-case <dir>] [-ascii] [-solids] [-scale <f>] <prefix>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!prefix.empty()) fail("more than one prefix given");
                prefix = s;
            }
        }
        if (prefix.empty()) fail("no PROSTAR file prefix given");
        // fileName::lessExt: drop an extension (or a trailing '.').
        {
            const auto slash = prefix.find_last_of('/');
            const auto dot = prefix.find_last_of('.');
            if (dot != std::string::npos && (slash == std::string::npos || dot > slash)) prefix.resize(dot);
        }
        const fs::path constant = fs::path(caseDir) / "constant";
        for (const char* f : {"cellTable", "boundaryRegion"})
            if (fs::exists(constant / f))
                refuse(std::string("an existing constant/") + f + " (v1912 takes names and types from it)");
        if (fs::exists(constant / "polyMesh" / "boundary"))
            refuse("an existing constant/polyMesh/boundary (v1912 keeps its patch types; remove the old mesh first)");

        // ---- points
        std::vector<Vec3> points;
        std::vector<label> mapPoint;
        {
            Cursor c;
            const std::string file = prefix + ".vrt";
            if (!c.open(file)) fail("cannot open " + file);
            c.header("PROSTAR_VERTEX", file);
            label maxId = 0;
            std::vector<label> ids;
            for (std::string t = c.token(); isLabel(t); t = c.token()) {
                const label id = toLabel(t, file);
                Vec3 p;
                p.x = toScalar(c.token(), file);
                p.y = toScalar(c.token(), file);
                p.z = toScalar(c.token(), file);
                if (id < 0) refuse("negative vertex id");
                maxId = std::max(maxId, id);
                ids.push_back(id);
                points.push_back(p);
            }
            if (points.empty()) fail("No points in file " + file);
            std::cout << "Number of points  = " << points.size() << "\n";
            mapPoint.assign(static_cast<std::size_t>(maxId) + 1, -1);
            for (std::size_t p = 0; p < ids.size(); ++p)
                mapPoint[static_cast<std::size_t>(ids[p])] = static_cast<label>(p);
        }

        // ---- cells
        std::vector<Cell> cells;
        std::vector<label> cellTableId, origCellId, baffleOrig;
        std::vector<Face> baffleFaces;
        std::map<label, label> mapCell;                  // star cell id -> cell (or nCells + baffle, fixed below)
        std::vector<std::pair<label, label>> baffleMap;  // star id, baffle index
        // cellTable: id -> (Label, MaterialType), in insertion order.
        std::vector<std::pair<label, std::string>> table;
        std::set<label> tableIds;
        label nFluids = 0, nSolids = 0, nBaffles = 0, nShells = 0;
        {
            Cursor c;
            const std::string file = prefix + ".cel";
            if (!c.open(file)) fail("cannot open " + file);
            c.header("PROSTAR_CELL", file);
            auto addTable = [&](label id, const char* mat) {
                if (tableIds.insert(id).second) table.emplace_back(id, mat);
            };
            auto mapPt = [&](label starId) -> label {
                if (starId < 0 || starId >= static_cast<label>(mapPoint.size()) ||
                    mapPoint[static_cast<std::size_t>(starId)] < 0)
                    refuse("cells with unknown vertices (vertex " + std::to_string(starId) + ")");
                return mapPoint[static_cast<std::size_t>(starId)];
            };
            for (std::string t = c.token(); isLabel(t); t = c.token()) {
                const label starId = toLabel(t, file);
                const label shapeId = toLabel(c.token(), file), nLabels = toLabel(c.token(), file),
                            tableId = toLabel(c.token(), file), typeId = toLabel(c.token(), file);
                std::vector<label> lab;
                for (label i = 0; i < nLabels; ++i) {
                    if (i % 8 == 0) toLabel(c.token(), file);  // the cell id of each line
                    lab.push_back(toLabel(c.token(), file));
                }
                if (typeId == 1) {
                    ++nFluids;
                    addTable(tableId, "fluid");
                } else if (typeId == 2) {
                    ++nSolids;
                    addTable(tableId, "solid");
                } else if (typeId == 3) {
                    ++nBaffles;
                } else if (typeId == 4) {
                    ++nShells;
                    addTable(tableId, "shell");
                }
                if (typeId == 2 && !keepSolids) continue;
                const bool isCell = typeId == 1 || typeId == 2;
                Cell cell;
                if (shapeId == 11 || shapeId == 12 || shapeId == 13 || shapeId == 14) {
                    if (!isCell) refuse("a " + std::string(typeId == 3 ? "baffle" : "shell") + " with a volume shape");
                    cell.model = shapeId == 11   ? CellModel::hex
                                 : shapeId == 12 ? CellModel::prism
                                 : shapeId == 13 ? CellModel::tet
                                                 : CellModel::pyr;
                    const std::size_t need = shapeId == 11 ? 8 : shapeId == 12 ? 6 : shapeId == 13 ? 4 : 5;
                    if (lab.size() < need) refuse("a cell with too few vertices");
                    CellShape sh;
                    sh.model = cell.model;
                    for (std::size_t k = 0; k < need; ++k) sh.v.push_back(mapPt(lab[k]));
                    if (std::set<label>(sh.v.begin(), sh.v.end()).size() != need)
                        refuse("cells with repeated vertices (v1912 keeps degenerate faces)");
                    cell.faces = shapeFaces(sh);
                } else if (shapeId == 255) {
                    if (!isCell) refuse("a baffle or shell with a polyhedral shape");
                    cell.generic = true;
                    if (lab.empty() || lab[0] < 1 || lab[0] > nLabels) refuse("a bad polyhedron index table");
                    const label nFaces = lab[0] - 1;
                    for (label i = lab[0]; i < nLabels; ++i)
                        lab[static_cast<std::size_t>(i)] = mapPt(lab[static_cast<std::size_t>(i)]);
                    for (label i = 0; i < nFaces; ++i) {
                        const label beg = lab[static_cast<std::size_t>(i)], end = lab[static_cast<std::size_t>(i) + 1];
                        if (beg < lab[0] || end > nLabels || end < beg) refuse("a bad polyhedron index table");
                        Face f(lab.begin() + beg, lab.begin() + end);
                        collapse(f);
                        if (f.size() >= 3) cell.faces.push_back(std::move(f));
                    }
                    if (cell.faces.size() < 4)
                        fail("star cell " + std::to_string(starId) + " has " + std::to_string(cell.faces.size()));
                } else if (typeId == 3) {
                    Face f;
                    for (label l : lab) f.push_back(mapPt(l));
                    collapse(f);
                    if (f.size() >= 3) {
                        baffleMap.emplace_back(starId, static_cast<label>(baffleFaces.size()));
                        baffleFaces.push_back(std::move(f));
                        baffleOrig.push_back(starId);
                    }
                    continue;
                } else if (isCell) {
                    refuse("a fluid or solid cell of shape " + std::to_string(shapeId));
                } else {
                    continue;  // shells, lines, points
                }
                mapCell[starId] = static_cast<label>(cells.size());
                origCellId.push_back(starId);
                cellTableId.push_back(tableId);
                cells.push_back(std::move(cell));
            }
        }
        const label nCells = static_cast<label>(cells.size());
        std::cout << "Number of fluids  = " << nFluids << "\nNumber of baffles = " << nBaffles
                  << "\nNumber of solids  = " << nSolids << (keepSolids ? " (treat as fluid)" : " (ignored)")
                  << "\nNumber of shells  = " << nShells << " (ignored)\n";
        if (nCells == 0) fail("No cells in file " + prefix + ".cel");
        for (const auto& [sid, b] : baffleMap) mapCell[sid] = nCells + b;
        origCellId.insert(origCellId.end(), baffleOrig.begin(), baffleOrig.end());

        // ---- cull unused points
        {
            std::vector<label> oldToNew(points.size(), -1);
            for (const Cell& c : cells)
                for (const Face& f : c.faces)
                    for (label p : f) oldToNew[static_cast<std::size_t>(p)] = 0;
            label n = 0;
            for (label& v : oldToNew)
                if (v >= 0) v = n++;
            if (n < static_cast<label>(points.size())) {
                std::cout << "Unused    points  = " << (points.size() - static_cast<std::size_t>(n)) << "\n";
                std::vector<Vec3> np(static_cast<std::size_t>(n));
                for (std::size_t p = 0; p < points.size(); ++p)
                    if (oldToNew[p] >= 0) np[static_cast<std::size_t>(oldToNew[p])] = points[p];
                points = std::move(np);
                for (Cell& c : cells)
                    for (Face& f : c.faces)
                        for (label& p : f) p = oldToNew[static_cast<std::size_t>(p)];
                for (Face& f : baffleFaces)
                    for (label& p : f) {
                        if (oldToNew[static_cast<std::size_t>(p)] < 0) refuse("a baffle on points no cell uses");
                        p = oldToNew[static_cast<std::size_t>(p)];
                    }
            }
        }

        // ---- boundary regions
        std::vector<label> origRegion;
        std::vector<std::string> patchTypes, patchNames, physTypes;
        std::vector<std::vector<CellFaceId>> boundaryIds;
        {
            Cursor c;
            const std::string file = prefix + ".bnd";
            struct BFace {
                label cell, face, region;
            };
            std::vector<BFace> bfaces;
            std::map<label, std::size_t> regionToPatch;
            if (c.open(file)) {
                c.header("PROSTAR_BOUNDARY", file);
                for (std::string t = c.token(); isLabel(t); t = c.token()) {
                    BFace b;
                    b.cell = toLabel(c.token(), file);
                    b.face = toLabel(c.token(), file);
                    b.region = toLabel(c.token(), file);
                    toLabel(c.token(), file);
                    const std::string type = c.token();
                    if (type.empty()) fail("unexpected end of " + file);
                    if (b.region < 0 || b.region >= 1000) refuse("boundary region ids outside 0..999");
                    if (!regionToPatch.count(b.region)) {
                        regionToPatch[b.region] = origRegion.size();
                        origRegion.push_back(b.region);
                        patchTypes.push_back(type);
                    }
                    bfaces.push_back(b);
                }
                if (origRegion.empty()) std::cout << "No boundary faces in file " << file << "\n";
            } else {
                std::cout << "Could not read boundary file " << file << "\n";
            }
            const std::size_t nPatches = origRegion.size() + 1;
            std::cout << "Number of patches = " << nPatches << " (including extra for missing)\n";
            origRegion.push_back(0);
            patchTypes.push_back("none");
            for (std::size_t p = 0; p < nPatches; ++p) {
                std::string& t = patchTypes[p];
                for (char& ch : t) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                if (t == "symp")
                    t = "symplane";
                else if (t == "cycl")
                    t = "cyclic";
                else if (t == "baff")
                    t = "baffle";
                else if (t == "moni")
                    t = "monitoring";
                patchNames.push_back(t + "_" + std::to_string(origRegion[p]));
            }
            patchNames.back() = "Default_Boundary_Region";
            // Sort the region patches by region id (stable), then the baffle
            // patch to just before the default one.
            std::vector<std::size_t> order(nPatches - 1);
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return origRegion[a] < origRegion[b]; });
            const auto nBafflePatches = std::count(patchTypes.begin(), patchTypes.end() - 1, std::string("baffle"));
            if (nBafflePatches > 1) refuse("more than one baffle region (v1912 overlaps them with the default patch)");
            std::vector<std::size_t> sorted;
            for (std::size_t i : order)
                if (patchTypes[i] != "baffle") sorted.push_back(i);
            for (std::size_t i : order)
                if (patchTypes[i] == "baffle") sorted.push_back(i);
            sorted.push_back(nPatches - 1);
            auto permute = [&](auto& v) {
                auto old = v;
                for (std::size_t k = 0; k < sorted.size(); ++k) v[k] = old[sorted[k]];
            };
            permute(origRegion);
            permute(patchTypes);
            permute(patchNames);
            std::map<label, std::size_t> regionPatch;
            for (std::size_t p = 0; p < nPatches; ++p) regionPatch[origRegion[p]] = p;

            boundaryIds.resize(nPatches);
            if (nPatches > 1) {
                for (const BFace& b : bfaces) {
                    const std::size_t pi = regionPatch[b.region];
                    const auto it = mapCell.find(b.cell);
                    if (it == mapCell.end()) {
                        std::cout << "Boundaries inconsistent with cell file. Star cell " << b.cell
                                  << " does not exist\n";
                        continue;
                    }
                    CellFaceId id;
                    id.cell = it->second;
                    if (id.cell < nCells) {
                        const Cell& cell = cells[static_cast<std::size_t>(id.cell)];
                        id.face = cell.generic ? b.face - 1 : starToFoamFace(cell.model, b.face - 1);
                        if (id.face < 0 || id.face >= static_cast<label>(cell.faces.size()))
                            refuse("a boundary face on a face its cell does not have (star cell " +
                                   std::to_string(b.cell) + ", face " + std::to_string(b.face) + ")");
                    }
                    boundaryIds[pi].push_back(id);
                }
            }
            for (std::size_t p = 0; p < nPatches; ++p) {
                const std::string orig = patchTypes[p];
                physTypes.push_back(orig);
                if (orig == "symplane") {
                    patchTypes[p] = physTypes[p] = "symmetry";
                } else if (orig == "wall") {
                    patchTypes[p] = physTypes[p] = "wall";
                } else if (orig == "cyclic") {
                    refuse("STAR-CD cyclic regions (v1912 makes oldCyclic patches)");
                } else if (orig == "baffle") {
                    patchTypes[p] = "empty";
                    physTypes[p] = "baffle";
                } else {
                    patchTypes[p] = "patch";
                }
                std::cout << "patch " << p << " (region " << origRegion[p] << ": " << orig << ") type: '"
                          << patchTypes[p] << "' name: " << patchNames[p] << "\n";
            }
        }

        // ---- point cells (cells in increasing order)
        std::vector<std::vector<label>> pointCells(points.size());
        for (label c = 0; c < nCells; ++c)
            for (const Face& f : cells[static_cast<std::size_t>(c)].faces)
                for (label p : f) {
                    auto& pc = pointCells[static_cast<std::size_t>(p)];
                    if (std::find(pc.begin(), pc.end(), c) == pc.end()) pc.push_back(c);
                }

        // ---- createPolyCells
        std::vector<std::vector<label>> cellPolys(cells.size());
        for (std::size_t c = 0; c < cells.size(); ++c) cellPolys[c].assign(cells[c].faces.size(), -1);
        std::vector<Face> meshFaces;
        std::vector<std::array<CellFaceId, 2>> baffleIds(baffleFaces.size());
        std::vector<bool> baffleLive(baffleFaces.size(), true);
        const label baffleOffset = nCells;
        for (std::size_t b = 0; b < baffleFaces.size(); ++b) {
            const Face& bf = baffleFaces[b];
            int nNei = 0;
            for (label nei : pointCells[static_cast<std::size_t>(bf[0])]) {
                const auto& sf = cells[static_cast<std::size_t>(nei)].faces;
                for (std::size_t k = 0; k < sf.size(); ++k) {
                    const int cmp = compareFaces(bf, sf[k]);
                    if (!cmp) continue;
                    const int side = cmp < 0 ? 1 : 0;
                    if (!baffleIds[b][static_cast<std::size_t>(side)].used()) {
                        baffleIds[b][static_cast<std::size_t>(side)] = {nei, static_cast<label>(k)};
                        ++nNei;
                    } else {
                        std::cout << "multiple matches for side " << side << " of baffle " << b << "\n";
                    }
                    break;
                }
                if (nNei >= 2) break;
            }
            if (nNei == 2) {
                for (const CellFaceId& id : baffleIds[b])
                    cellPolys[static_cast<std::size_t>(id.cell)][static_cast<std::size_t>(id.face)] =
                        -(baffleOffset + static_cast<label>(b));
            } else {
                std::cout << "drop baffle " << b << " (original cell " << baffleOrig[b] << ") with " << nNei
                          << " neighbours\n";
                baffleLive[b] = false;
            }
        }
        if (baffleOffset + static_cast<label>(baffleFaces.size()) > 0 && baffleOffset <= 1 && !baffleFaces.empty())
            refuse("baffles in a one-cell mesh (v1912's markers collide with -1)");
        for (label c = 0; c < nCells; ++c) {
            const auto& cf = cells[static_cast<std::size_t>(c)].faces;
            std::vector<label> neiCells(cf.size(), -1), neiFace(cf.size(), -1);
            int nNei = 0;
            for (std::size_t f = 0; f < cf.size(); ++f) {
                if (cellPolys[static_cast<std::size_t>(c)][f] != -1) continue;
                bool found = false;
                for (label p : cf[f]) {
                    for (label nei : pointCells[static_cast<std::size_t>(p)]) {
                        if (nei <= c) continue;
                        const auto& sf = cells[static_cast<std::size_t>(nei)].faces;
                        for (std::size_t k = 0; k < sf.size(); ++k)
                            if (compareFaces(sf[k], cf[f]) != 0) {
                                neiCells[f] = nei;
                                neiFace[f] = static_cast<label>(k);
                                ++nNei;
                                found = true;
                                break;
                            }
                        if (found) break;
                    }
                    if (found) break;
                }
            }
            for (int s = 0; s < nNei; ++s) {
                std::size_t next = 0;
                label minNei = nCells;
                bool any = false;
                for (std::size_t k = 0; k < neiCells.size(); ++k)
                    if (neiCells[k] > -1 && neiCells[k] < minNei) {
                        next = k;
                        minNei = neiCells[k];
                        any = true;
                    }
                if (!any) fail("Error in internal face insertion");
                const label fi = static_cast<label>(meshFaces.size());
                meshFaces.push_back(cf[next]);
                cellPolys[static_cast<std::size_t>(c)][next] = fi;
                auto& nb = cellPolys[static_cast<std::size_t>(neiCells[next])][static_cast<std::size_t>(neiFace[next])];
                if (nb != -1) refuse("a cell face matched twice (non-manifold cells)");
                nb = fi;
                neiCells[next] = -1;
            }
        }
        const label nInternal = static_cast<label>(meshFaces.size());
        std::cout << "Number of internal faces: " << nInternal << "\n";

        // ---- createPolyBoundary
        const std::size_t nPatches = boundaryIds.size();
        std::vector<label> patchStarts(nPatches), patchSizes(nPatches);
        std::vector<std::array<label, 2>> interfaces;
        std::vector<std::pair<std::string, std::vector<label>>> monitoring;
        auto addBoundary = [&](const CellFaceId& id) {
            label& slot = cellPolys[static_cast<std::size_t>(id.cell)][static_cast<std::size_t>(id.face)];
            if (slot >= nInternal) refuse("a boundary face given twice");
            if (slot >= 0) refuse("a boundary face on an internal face");
            const label fi = static_cast<label>(meshFaces.size());
            meshFaces.push_back(cells[static_cast<std::size_t>(id.cell)].faces[static_cast<std::size_t>(id.face)]);
            slot = fi;
            return fi;
        };
        std::vector<bool> baffleDone(baffleFaces.size(), false);
        for (std::size_t p = 0; p < nPatches; ++p) {
            patchStarts[p] = static_cast<label>(meshFaces.size());
            const auto& ids = boundaryIds[p];
            if (physTypes[p] == "baffle") {
                std::vector<label> sideFaces[2];
                for (int side = 0; side < 2; ++side)
                    for (const CellFaceId& id : ids) {
                        const label b = id.cell - baffleOffset;
                        if (b >= 0 && b < static_cast<label>(baffleFaces.size()) &&
                            baffleLive[static_cast<std::size_t>(b)] && !baffleDone[static_cast<std::size_t>(b)]) {
                            sideFaces[side].push_back(
                                addBoundary(baffleIds[static_cast<std::size_t>(b)][static_cast<std::size_t>(side)]));
                            if (side == 1) baffleDone[static_cast<std::size_t>(b)] = true;
                        }
                    }
                for (std::size_t k = 0; k < sideFaces[0].size() && k < sideFaces[1].size(); ++k)
                    interfaces.push_back({sideFaces[0][k], sideFaces[1][k]});
            } else if (physTypes[p] == "monitoring") {
                std::vector<label> faces;
                for (const CellFaceId& id : ids) {
                    const label fnr =
                        id.cell < baffleOffset
                            ? cellPolys[static_cast<std::size_t>(id.cell)][static_cast<std::size_t>(id.face)]
                            : -1;
                    if (fnr < 0)
                        refuse("monitoring faces that are not (yet) mesh faces (v1912 leaves them uninitialised)");
                    faces.push_back(fnr);
                }
                monitoring.emplace_back(patchNames[p], std::move(faces));
            } else {
                for (const CellFaceId& id : ids)
                    if (id.cell < baffleOffset) addBoundary(id);
            }
            patchSizes[p] = static_cast<label>(meshFaces.size()) - patchStarts[p];
        }
        label nMissing = 0;
        {
            std::vector<label> sideFaces[2];
            for (int side = 0; side < 2; ++side)
                for (std::size_t b = 0; b < baffleFaces.size(); ++b)
                    if (baffleLive[b] && !baffleDone[b]) {
                        sideFaces[side].push_back(addBoundary(baffleIds[b][static_cast<std::size_t>(side)]));
                        ++nMissing;
                    }
            for (std::size_t k = 0; k < sideFaces[0].size(); ++k)
                interfaces.push_back({sideFaces[0][k], sideFaces[1][k]});
        }
        for (label c = 0; c < nCells; ++c)
            for (std::size_t f = 0; f < cellPolys[static_cast<std::size_t>(c)].size(); ++f)
                if (cellPolys[static_cast<std::size_t>(c)][f] < 0) {
                    if (cellPolys[static_cast<std::size_t>(c)][f] != -1) fail("baffle face left unassigned");
                    addBoundary({c, static_cast<label>(f)});
                    ++nMissing;
                }
        std::cout << "Added " << nMissing << " unmatched faces\n";
        if (nMissing > 0) patchSizes.back() = nMissing;

        // ---- polyBoundaryPatches: drop empty patches (physical types stay
        // in their old positions, as v1912 forgets to reorder them).
        std::vector<std::size_t> used, empties;
        for (std::size_t p = 0; p < nPatches; ++p) (patchSizes[p] > 0 ? used : empties).push_back(p);
        if (!empties.empty()) std::cout << "Removing " << empties.size() << " empty patches\n";

        // ---- assemble the PolyMesh (owner = lower cell)
        PolyMesh mesh;
        mesh.points = points;
        mesh.nCells = nCells;
        const std::size_t nFaces = meshFaces.size();
        std::vector<label> owner(nFaces, -1), neighbour(static_cast<std::size_t>(nInternal), -1);
        for (label c = 0; c < nCells; ++c)
            for (label fi : cellPolys[static_cast<std::size_t>(c)]) {
                auto& o = owner[static_cast<std::size_t>(fi)];
                if (o == -1)
                    o = c;
                else if (fi < nInternal)
                    neighbour[static_cast<std::size_t>(fi)] = c;
                else
                    fail("boundary face with two cells");
            }
        mesh.faceOffsets.push_back(0);
        for (const Face& f : meshFaces) {
            mesh.faceVertices.insert(mesh.faceVertices.end(), f.begin(), f.end());
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
        }
        mesh.owner = std::move(owner);
        mesh.neighbour = std::move(neighbour);
        io::MeshExtras ox;
        for (std::size_t k = 0; k < used.size(); ++k) {
            const std::size_t p = used[k];
            Patch pt;
            pt.name = patchNames[p];
            pt.type = patchTypes[p];
            pt.start = patchStarts[p];
            pt.size = patchSizes[p];
            mesh.patches.push_back(pt);
            io::PatchInfo info;
            info.name = pt.name;
            info.type = pt.type;
            info.dict.setText("type", pt.type);
            const std::string& phys = physTypes[k];  // v1912: index of the new position
            if (!phys.empty() && phys != pt.type) info.dict.setText("physicalType", phys);
            if (pt.type == "wall" || io::isConstraintPatchType(pt.type))
                info.dict.setText("inGroups", "1(" + pt.type + ")");
            ox.patches.push_back(std::move(info));
        }

        std::vector<TableEntry> entries;
        for (const auto& [id, mat] : table) entries.push_back({id, "cellTable_" + std::to_string(id), mat});
        orderCellTable(entries, cellTableId, nCells, ox, "star4ToFoam");
        if (!monitoring.empty()) {
            FoamHashOrder order;
            for (const auto& m : monitoring) order.insert(m.first);
            for (const std::string& name : order.keys())
                for (const auto& m : monitoring)
                    if (m.first == name) {
                        io::Zone z;
                        z.name = name;
                        z.type = "faceZone";
                        z.labels = m.second;
                        z.flipMap.assign(z.labels.size(), false);
                        ox.faceZones.push_back(std::move(z));
                        break;
                    }
        }

        // ---- write
        const std::string outDir = io::polyMeshDir(caseDir);
        io::WriteOptions wo;
        wo.binary = !ascii;
        wo.precision = 10;
        removeMeshFiles(outDir);
        std::cout << "Writing polyMesh\n";
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");

        writeReaderAux(constant, outDir, entries, interfaces, origCellId, cellTableId);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela star4ToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

namespace {

// FIRECore input: ASCII tokens (readLabel/readScalar, getLine for names)
// or binary (int32 labels, double coordinates, int64-sized strings).
class FireInput {
public:
    FireInput(const std::string& path, bool binary) : binary_(binary) {
        std::ifstream in(path, std::ios::binary);
        if (!in) throw std::runtime_error("fireToFoam: cannot open " + path);
        std::ostringstream s;
        s << in.rdbuf();
        text_ = s.str();
    }
    label lab() {
        if (binary_) {
            std::int32_t v = 0;
            raw(&v, sizeof v);
            return static_cast<label>(v);
        }
        const std::string t = token();
        if (!isLabel(t)) throw std::runtime_error("fireToFoam: expected a label, found '" + t + "'");
        return static_cast<label>(std::strtoll(t.c_str(), nullptr, 10));
    }
    double num() {
        if (binary_) {
            double v = 0;
            raw(&v, sizeof v);
            return v;
        }
        const std::string t = token();
        char* end = nullptr;
        const double v = std::strtod(t.c_str(), &end);
        if (t.empty() || *end) throw std::runtime_error("fireToFoam: expected a number, found '" + t + "'");
        return v;
    }
    // getFireString: ASCII = the next non-blank rest-of-line, trimmed.
    std::string str() {
        if (binary_) {
            std::int64_t n = 0;
            raw(&n, sizeof n);
            if (n < 0 || static_cast<std::size_t>(n) > text_.size() - pos_)
                throw std::runtime_error("fireToFoam: bad string length");
            std::string r = text_.substr(pos_, static_cast<std::size_t>(n));
            pos_ += static_cast<std::size_t>(n);
            return r;
        }
        for (;;) {
            if (pos_ >= text_.size()) throw std::runtime_error("fireToFoam: unexpected end of file");
            const auto e = text_.find('\n', pos_);
            std::string l = text_.substr(pos_, e == std::string::npos ? std::string::npos : e - pos_);
            pos_ = e == std::string::npos ? text_.size() : e + 1;
            const char* ws = " \t\f\v\n\r";
            const auto b = l.find_first_not_of(ws);
            if (b == std::string::npos) continue;
            return l.substr(b, l.find_last_not_of(ws) - b + 1);
        }
    }

private:
    void raw(void* p, std::size_t n) {
        if (text_.size() - pos_ < n) throw std::runtime_error("fireToFoam: unexpected end of file");
        std::memcpy(p, text_.data() + pos_, n);
        pos_ += n;
    }
    std::string token() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        const std::size_t b = pos_;
        while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        if (b == pos_) throw std::runtime_error("fireToFoam: unexpected end of file");
        if (text_.compare(b, 2, "//") == 0 || text_.compare(b, 2, "/*") == 0)
            io::refuse("fireToFoam", "comments in an ASCII FIRE file");
        return text_.substr(b, pos_ - b);
    }
    bool binary_;
    std::string text_;
    std::size_t pos_ = 0;
};

// word::validate(name, true): invalid characters dropped, '_' before a
// leading digit.
std::string validWord(const std::string& in) {
    std::string out;
    for (char c : in) {
        if (std::isspace(static_cast<unsigned char>(c)) || c == '"' || c == '\'' || c == '/' || c == ';' || c == '{' ||
            c == '}')
            continue;
        if (out.empty() && std::isdigit(static_cast<unsigned char>(c))) out += '_';
        out += c;
    }
    return out;
}

}  // namespace

int runFireToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file;
    bool ascii = false;
    double scale = 1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-ascii") {
                ascii = true;
            } else if (s == "-check") {
                io::refuse("fireToFoam", "-check (FIRE edge checking)");
            } else if (s == "-scale" && i + 1 < argv.size()) {
                scale = toScalar(argv[++i], "-scale");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela fireToFoam [-case <dir>] [-ascii] [-scale <f>] <file.fpma|file.fpmb>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("fireToFoam: unknown option " + s);
            } else {
                if (!file.empty()) throw std::runtime_error("fireToFoam: more than one file given");
                file = s;
            }
        }
        if (file.empty()) throw std::runtime_error("fireToFoam: no FIRE mesh given");
        const auto slash = file.find_last_of('/');
        const auto dot = file.find_last_of('.');
        const std::string ext =
            dot != std::string::npos && (slash == std::string::npos || dot > slash) ? file.substr(dot + 1) : "";
        if (ext != "fpma" && ext != "fpmb")
            throw std::runtime_error("fireToFoam: File-type '" + ext +
                                     "' is not supported for reading as a FIRE mesh (gunzip compressed files first)");
        FireInput in(file, ext == "fpmb");

        // ---- points, faces (flipped: FIRE normals point inwards), cells
        const label nPoints = in.lab();
        if (nPoints <= 0) throw std::runtime_error("fireToFoam: no points in file " + file);
        std::vector<Vec3> points(static_cast<std::size_t>(nPoints));
        for (Vec3& p : points) {
            p.x = in.num();
            p.y = in.num();
            p.z = in.num();
        }
        std::cout << "Number of points = " << nPoints << "\n";
        if (scale > 1.0 + 1e-15 || scale < 1.0 - 1e-15)
            for (Vec3& p : points) p = Vec3(p.x * scale, p.y * scale, p.z * scale);
        const label nFacesIn = in.lab();
        std::cout << "Number of faces  = " << nFacesIn << "\n";
        if (nFacesIn <= 0) throw std::runtime_error("fireToFoam: no faces in file " + file);
        std::vector<Face> faces(static_cast<std::size_t>(nFacesIn));
        for (Face& f : faces) {
            const label n = in.lab();
            if (n < 0) throw std::runtime_error("fireToFoam: negative face size");
            f.resize(static_cast<std::size_t>(n));
            for (label& v : f) {
                v = in.lab();
                if (v < 0 || v >= nPoints) io::refuse("fireToFoam", "face points out of range");
            }
            for (std::size_t i = 1; i < (f.size() + 1) / 2 && f.size() > 2; ++i) std::swap(f[i], f[f.size() - i]);
        }
        const label nCells = in.lab();
        std::cout << "Number of cells  = " << nCells << "\n";
        if (nCells <= 0) throw std::runtime_error("fireToFoam: no cells in file " + file);
        std::vector<label> owner(faces.size(), -1), neigh(faces.size(), -1);
        for (label c = 0; c < nCells; ++c) {
            const label n = in.lab();
            for (label k = 0; k < n; ++k) {
                const label fi = in.lab();
                if (fi < 0 || fi >= nFacesIn) io::refuse("fireToFoam", "cell faces out of range");
                auto& o = owner[static_cast<std::size_t>(fi)];
                auto& nb = neigh[static_cast<std::size_t>(fi)];
                if (o == -1)
                    o = c;
                else if (nb == -1)
                    nb = c;
                else
                    std::cout << "bad cell connectivity for face " << fi << " on cell " << c << "\n";
            }
        }
        for (label o : owner)
            if (o == -1) io::refuse("fireToFoam", "faces no cell uses");

        // ---- selections
        const label nSelect = in.lab();
        std::cout << "Number of select = " << nSelect << "\n";
        std::vector<label> cellTableId(static_cast<std::size_t>(nCells), -1), faceZone(faces.size(), -1);
        std::vector<TableEntry> table;
        std::vector<std::string> faceNames;
        for (label s = 0; s < nSelect; ++s) {
            const std::string name = in.str();
            const label type = in.lab(), count = in.lab();
            if (type == 2) {
                const label id = static_cast<label>(table.size()) + 1;
                table.push_back({id, validWord(name), "fluid"});
                for (label i = 0; i < count; ++i) {
                    const label c = in.lab();
                    if (c < 0 || c >= nCells) io::refuse("fireToFoam", "cell selections out of range");
                    cellTableId[static_cast<std::size_t>(c)] = id;
                }
            } else if (type == 3) {
                const label id = static_cast<label>(faceNames.size());
                faceNames.push_back(validWord(name));
                for (label i = 0; i < count; ++i) {
                    const label f = in.lab();
                    if (f < 0 || f >= nFacesIn) io::refuse("fireToFoam", "face selections out of range");
                    faceZone[static_cast<std::size_t>(f)] = id;
                }
            } else {
                for (label i = 0; i < count; ++i) in.lab();
            }
        }
        std::cout << faceNames.size() << " face selections\n" << table.size() << " cell selections\n";
        faceNames.push_back("__MISSED_FACES__");

        // ---- reorganize: internal faces (owner < neighbour, faces kept as
        // they are) in file order, then boundary faces by selection.
        label nInternal = 0;
        for (std::size_t f = 0; f < faces.size(); ++f)
            if (neigh[f] != -1) {
                ++nInternal;
                if (owner[f] > neigh[f]) std::swap(owner[f], neigh[f]);
            }
        const std::size_t missed = faceNames.size() - 1;
        std::vector<label> patchOf(faces.size(), -1);
        std::vector<label> sizes(faceNames.size(), 0);
        for (std::size_t f = 0; f < faces.size(); ++f)
            if (neigh[f] == -1) {
                patchOf[f] = faceZone[f] == -1 ? static_cast<label>(missed) : faceZone[f];
                ++sizes[static_cast<std::size_t>(patchOf[f])];
            }
        if (sizes[missed]) std::cout << "collecting " << sizes[missed] << " missed boundary faces to final patch\n";
        PolyMesh mesh;
        mesh.points = std::move(points);
        mesh.faceOffsets.push_back(0);
        auto addFace = [&](std::size_t f) {
            mesh.faceVertices.insert(mesh.faceVertices.end(), faces[f].begin(), faces[f].end());
            mesh.faceOffsets.push_back(static_cast<label>(mesh.faceVertices.size()));
            mesh.owner.push_back(owner[f]);
        };
        for (std::size_t f = 0; f < faces.size(); ++f)
            if (neigh[f] != -1) {
                addFace(f);
                mesh.neighbour.push_back(neigh[f]);
            }
        io::MeshExtras ox;
        std::set<std::string> names;
        label start = nInternal;
        for (std::size_t p = 0; p < faceNames.size(); ++p) {
            if (sizes[p] == 0) continue;
            for (std::size_t f = 0; f < faces.size(); ++f)
                if (patchOf[f] == static_cast<label>(p)) addFace(f);
            if (!names.insert(faceNames[p]).second)
                io::refuse("fireToFoam", "two face selections named " + faceNames[p]);
            Patch pt;
            pt.name = faceNames[p];
            pt.type = "patch";
            pt.start = start;
            pt.size = sizes[p];
            start += sizes[p];
            std::cout << "patch " << mesh.patches.size() << " (start: " << pt.start << " size: " << pt.size
                      << ") name: " << pt.name << "\n";
            mesh.patches.push_back(pt);
            io::PatchInfo info;
            info.name = pt.name;
            info.type = pt.type;
            info.dict.setText("type", pt.type);
            ox.patches.push_back(std::move(info));
        }
        label maxCell = -1;
        for (label o : mesh.owner) maxCell = std::max(maxCell, o);
        for (label n : mesh.neighbour) maxCell = std::max(maxCell, n);
        if (maxCell + 1 != nCells) io::refuse("fireToFoam", "cells without faces");
        mesh.nCells = nCells;
        orderCellTable(table, cellTableId, nCells, ox, "fireToFoam");

        // ---- write (Time without a controlDict: points with 10 digits)
        const fs::path constant = fs::path(caseDir) / "constant";
        const std::string outDir = io::polyMeshDir(caseDir);
        io::WriteOptions wo;
        wo.binary = !ascii;
        wo.precision = 10;
        removeMeshFiles(outDir);
        std::cout << "Writing polyMesh\n";
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
        writeReaderAux(constant, outDir, table, {}, {}, cellTableId);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela fireToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
