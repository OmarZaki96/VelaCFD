// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela gambitToFoam`: converts a GAMBIT neutral file as OpenFOAM v1912's
// gambitToFoam (a flex scanner) does, for files laid out as GAMBIT writes
// them.
//
// Sections start with a line "CONTROL INFO", "APPLICATION DATA", "NODAL
// COORDINATES", "ELEMENTS/CELLS", "ELEMENT GROUP" or "BOUNDARY CONDITIONS"
// (each followed by a version number) and end at "ENDOFSECTION":
//  - CONTROL INFO: the line after "NUMNP NELEM NGRPS NBSETS NDFCD NDFVL"
//    gives the point, cell and boundary-set counts;
//  - NODAL COORDINATES: "label x y z" per point (points kept in file
//    order, labels looked up);
//  - ELEMENTS/CELLS: "label type n v1 .. v7" and continuation lines of 7
//    labels; types 4 (brick, 8 nodes, numbered (0 1 3 2 4 5 7 6) in
//    OpenFOAM's hex), 5 (wedge, 6, as OpenFOAM's prism), 6 (tetrahedron, 4,
//    numbered (0 2 3 1)) and 7 (pyramid, 5, numbered (0 1 3 2 4));
//  - ELEMENT GROUP: read and ignored (OpenFOAM keeps the group ids but
//    never uses them);
//  - BOUNDARY CONDITIONS: "name itype nEntry nValues ..." then nEntry lines
//    "cell type face [nValues numbers]": face f of the cell's GAMBIT
//    numbering, mapped to the OpenFOAM model face by v1912's table. Every
//    such set is a patch of type patch.
// Points are multiplied by -scale. Faces in no boundary set go to
// defaultFaces (type empty).
//
// Refused: vertex-based boundary conditions (OpenFOAM aborts), other
// element types or node counts (OpenFOAM leaves those cells empty), counts
// that do not match the header, lines OpenFOAM's scanner would skip or
// misread (2-D coordinates, unknown labels, names that are not words), and
// an existing constant/polyMesh/boundary (v1912 keeps its patch types).
#include "vela/utilities/gambit_to_foam.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("gambitToFoam: " + msg); }
[[noreturn]] void refuse(const std::string& what) { io::refuse("gambitToFoam", what); }

std::vector<std::string> split(const std::string& l) {
    std::istringstream s(l);
    std::vector<std::string> t;
    std::string w;
    while (s >> w) t.push_back(w);
    return t;
}

std::string trim(const std::string& l) {
    const auto b = l.find_first_not_of(" \t\f\r");
    if (b == std::string::npos) return "";
    const auto e = l.find_last_not_of(" \t\f\r");
    return l.substr(b, e - b + 1);
}

const std::regex& labelRe() {
    static const std::regex re("[0-9]+");
    return re;
}
// The scanner's floatNum.
const std::regex& floatRe() {
    static const std::regex re("[-+]?(([0-9]*\\.[0-9]+)|([0-9]+\\.?))([eE][-+]?[0-9]+)?");
    return re;
}
const std::regex& wordRe() {
    static const std::regex re("[_A-Za-z][_A-Za-z0-9.:-]*");
    return re;
}

label toLabel(const std::string& t, std::size_t line) {
    if (!std::regex_match(t, labelRe()))
        refuse("'" + t + "' where a label is expected (line " + std::to_string(line) + ")");
    return static_cast<label>(std::strtoll(t.c_str(), nullptr, 10));
}
double toScalar(const std::string& t, std::size_t line) {
    if (!std::regex_match(t, floatRe()))
        refuse("'" + t + "' where a number is expected (line " + std::to_string(line) + ")");
    return std::strtod(t.c_str(), nullptr);
}

bool startsSection(const std::string& t, const char* name) {
    const std::string n(name);
    if (t.compare(0, n.size(), n) != 0) return false;
    const std::string rest = trim(t.substr(n.size()));
    return rest.find_first_not_of("0123456789.") == std::string::npos;
}

}  // namespace

int runGambitToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file;
    double scale = 1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale" && i + 1 < argv.size()) {
                const std::string& v = argv[++i];
                char* end = nullptr;
                scale = std::strtod(v.c_str(), &end);
                if (v.empty() || *end) fail("option -scale: bad number " + v);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela gambitToFoam [-case <dir>] [-scale <f>] <GAMBIT file>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!file.empty()) fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) fail("no GAMBIT file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        std::ifstream in(file, std::ios::binary);
        if (!in) fail("file " + file + " not found");
        std::vector<std::string> lines;
        for (std::string l; std::getline(in, l);) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            lines.push_back(l);
        }

        label nPoints = -1, nCells = -1, nPatches = -1;
        std::vector<Vec3> points;
        std::vector<label> pointLabel;
        struct Element {
            label id, type;
            std::vector<label> v;
            std::size_t nVert;
        };
        std::vector<Element> elements;
        struct BSet {
            std::string name;
            std::vector<std::pair<label, label>> faces;  // cell label, GAMBIT face
        };
        std::vector<BSet> sets;

        std::size_t i = 0;
        auto atEnd = [&](std::size_t k) { return trim(lines[k]).rfind("ENDOFSECTION", 0) == 0; };
        while (i < lines.size()) {
            const std::string t = trim(lines[i]);
            if (startsSection(t, "CONTROL INFO")) {
                for (++i; i < lines.size() && !atEnd(i); ++i) {
                    if (split(lines[i]).size() == 6 && split(lines[i])[0] == "NUMNP") {
                        std::size_t k = i + 1;
                        while (k < lines.size() && trim(lines[k]).empty()) ++k;
                        if (k >= lines.size()) fail("missing mesh counts");
                        const auto c = split(lines[k]);
                        if (c.size() != 6) refuse("mesh count line with other than 6 numbers");
                        nPoints = toLabel(c[0], k + 1);
                        nCells = toLabel(c[1], k + 1);
                        nPatches = toLabel(c[3], k + 1);
                        std::cout << "    number of points:  " << nPoints << "\n    number of cells:   " << nCells
                                  << "\n    number of patches: " << nPatches << "\n";
                        i = k;
                    }
                }
            } else if (startsSection(t, "NODAL COORDINATES")) {
                if (nPoints < 0) refuse("NODAL COORDINATES before the mesh counts");
                for (++i; i < lines.size() && !atEnd(i); ++i) {
                    const auto c = split(lines[i]);
                    if (c.empty()) continue;
                    if (c.size() != 4) refuse("a nodal coordinate line without 3 coordinates (2-D files)");
                    pointLabel.push_back(toLabel(c[0], i + 1));
                    points.push_back(Vec3(toScalar(c[1], i + 1), toScalar(c[2], i + 1), toScalar(c[3], i + 1)));
                }
            } else if (startsSection(t, "ELEMENTS/CELLS")) {
                if (nCells < 0) refuse("ELEMENTS/CELLS before the mesh counts");
                for (++i; i < lines.size() && !atEnd(i); ++i) {
                    const auto c = split(lines[i]);
                    if (c.empty()) continue;
                    if (c.size() < 4) refuse("an element line without nodes");
                    Element e;
                    e.id = toLabel(c[0], i + 1);
                    e.type = toLabel(c[1], i + 1);
                    e.nVert = static_cast<std::size_t>(toLabel(c[2], i + 1));
                    // Element nodes: up to 8 on the first line (GAMBIT writes 7),
                    // the rest on continuation lines of 7. Only linear elements
                    // (at most 8 nodes) are converted, so at most one
                    // continuation line with the 8th node.
                    for (std::size_t k = 3; k < c.size(); ++k) e.v.push_back(toLabel(c[k], i + 1));
                    if (e.v.size() > e.nVert) refuse("an element line with more labels than nodes");
                    if (e.v.size() < e.nVert) {
                        if (e.nVert != 8 || e.v.size() != 7)
                            refuse("element " + std::to_string(e.id) + " with " + std::to_string(e.nVert) +
                                   " nodes over several lines (only 8-node bricks continue on a second line)");
                        ++i;
                        const auto d = i < lines.size() ? split(lines[i]) : std::vector<std::string>{};
                        if (d.size() != 1) refuse("a brick continuation line with other than 1 node");
                        e.v.push_back(toLabel(d[0], i + 1));
                    }
                    elements.push_back(std::move(e));
                }
            } else if (startsSection(t, "BOUNDARY CONDITIONS")) {
                ++i;
                while (i < lines.size() && trim(lines[i]).empty()) ++i;
                if (i >= lines.size() || atEnd(i)) fail("empty BOUNDARY CONDITIONS section");
                const auto h = split(lines[i]);
                if (h.size() < 4 || !std::regex_match(h[0], wordRe()))
                    refuse("a boundary set header OpenFOAM's scanner does not read (line " + std::to_string(i + 1) +
                           ")");
                BSet b;
                b.name = h[0];
                for (std::size_t k = 1; k < h.size(); ++k) toLabel(h[k], i + 1);
                const label nEntry = toLabel(h[2], i + 1), nValues = toLabel(h[3], i + 1);
                for (++i; i < lines.size() && !atEnd(i); ++i) {
                    const auto c = split(lines[i]);
                    if (c.empty()) continue;
                    if (c.size() < 3) refuse("vertex-based boundary conditions (OpenFOAM aborts on them)");
                    if (c.size() != 3 + static_cast<std::size_t>(nValues))
                        refuse("a boundary face line with other than " + std::to_string(nValues) + " values");
                    for (std::size_t k = 3; k < c.size(); ++k) toScalar(c[k], i + 1);
                    b.faces.emplace_back(toLabel(c[0], i + 1), toLabel(c[2], i + 1));
                    toLabel(c[1], i + 1);
                }
                if (static_cast<label>(b.faces.size()) != nEntry)
                    refuse("boundary set " + b.name + " with " + std::to_string(b.faces.size()) + " faces instead of " +
                           std::to_string(nEntry));
                std::cout << "patch " << sets.size() << ": name: " << b.name << "\n";
                sets.push_back(std::move(b));
            } else if (startsSection(t, "ELEMENT GROUP") || startsSection(t, "APPLICATION DATA")) {
                while (i < lines.size() && !atEnd(i)) ++i;
            } else if (!t.empty() && !atEnd(i)) {
                refuse("text outside a section (line " + std::to_string(i + 1) + ")");
            }
            ++i;
        }
        if (nPoints < 0) fail("no CONTROL INFO mesh counts");
        if (static_cast<label>(points.size()) != nPoints)
            refuse(std::to_string(points.size()) + " points instead of " + std::to_string(nPoints));
        if (static_cast<label>(elements.size()) != nCells)
            refuse(std::to_string(elements.size()) + " cells instead of " + std::to_string(nCells));
        if (static_cast<label>(sets.size()) != nPatches)
            refuse(std::to_string(sets.size()) + " boundary sets instead of " + std::to_string(nPatches));

        std::map<label, label> pointLookup, cellLookup;
        for (std::size_t p = 0; p < pointLabel.size(); ++p) pointLookup[pointLabel[p]] = static_cast<label>(p);
        for (std::size_t c = 0; c < elements.size(); ++c) cellLookup[elements[c].id] = static_cast<label>(c);
        auto pt = [&](label l) {
            auto it = pointLookup.find(l);
            if (it == pointLookup.end()) refuse("element node " + std::to_string(l) + " not in NODAL COORDINATES");
            return it->second;
        };
        std::vector<CellShape> cells;
        for (const Element& e : elements) {
            const auto& g = e.v;
            CellShape c;
            if (e.type == 4 && e.nVert == 8) {
                c.model = CellModel::hex;
                c.v = {pt(g[0]), pt(g[1]), pt(g[3]), pt(g[2]), pt(g[4]), pt(g[5]), pt(g[7]), pt(g[6])};
            } else if (e.type == 5 && e.nVert == 6) {
                c.model = CellModel::prism;
                c.v = {pt(g[0]), pt(g[1]), pt(g[2]), pt(g[3]), pt(g[4]), pt(g[5])};
            } else if (e.type == 6 && e.nVert == 4) {
                c.model = CellModel::tet;
                c.v = {pt(g[0]), pt(g[2]), pt(g[3]), pt(g[1])};
            } else if (e.type == 7 && e.nVert == 5) {
                c.model = CellModel::pyr;
                c.v = {pt(g[0]), pt(g[1]), pt(g[3]), pt(g[2]), pt(g[4])};
            } else {
                refuse("element type " + std::to_string(e.type) + " with " + std::to_string(e.nVert) +
                       " nodes (OpenFOAM reads bricks 4, wedges 5, tetrahedra 6 and pyramids 7 with linear nodes)");
            }
            cells.push_back(std::move(c));
        }

        // v1912's GAMBIT face -> OpenFOAM model face table, by model.
        auto modelFace = [](CellModel m, label f) -> int {
            static const int hexT[6] = {2, 1, 3, 0, 4, 5};
            static const int prismT[5] = {4, 3, 2, 0, 1};
            static const int pyrT[5] = {0, 4, 3, 2, 1};
            static const int tetT[4] = {2, 1, 0, 3};
            const int n = m == CellModel::hex ? 6 : m == CellModel::tet ? 4 : 5;
            if (f < 1 || f > n) return -1;
            const int* t = m == CellModel::hex     ? hexT
                           : m == CellModel::prism ? prismT
                           : m == CellModel::pyr   ? pyrT
                                                   : tetT;
            return t[f - 1];
        };
        std::vector<ShapePatch> patches;
        std::set<std::string> names;
        for (const BSet& b : sets) {
            if (!names.insert(b.name).second) refuse("two boundary sets named " + b.name);
            ShapePatch p;
            p.name = b.name;
            p.type = "patch";
            for (const auto& [cl, gf] : b.faces) {
                auto it = cellLookup.find(cl);
                if (it == cellLookup.end()) refuse("boundary face on unknown cell " + std::to_string(cl));
                const CellShape& c = cells[static_cast<std::size_t>(it->second)];
                const int mf = modelFace(c.model, gf);
                if (mf < 0) refuse("face number " + std::to_string(gf) + " out of range for its cell");
                p.faces.push_back(shapeFaces(c)[static_cast<std::size_t>(mf)]);
            }
            patches.push_back(std::move(p));
        }

        for (Vec3& p : points) p = Vec3(p.x * scale, p.y * scale, p.z * scale);
        const std::string outDir = io::polyMeshDir(caseDir);
        if (fs::exists(fs::path(outDir) / "boundary"))
            refuse("an existing constant/polyMesh/boundary (v1912 keeps its patch types; remove the old mesh first)");
        io::MeshExtras ox;
        PolyMesh mesh = shapeMesh(points, cells, patches, "defaultFaces", "empty", &ox);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela gambitToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
