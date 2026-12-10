// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela netgenNeutralToFoam`, `vela tetgenToFoam` and `vela mshToFoam`:
// tetrahedral (and Adventure hexahedral) meshes converted as OpenFOAM
// v1912 does.
//
// netgenNeutralToFoam: a whitespace-separated stream of the point count and
// points, the tetrahedron count and "domain a b c d" (1-based; the cell is
// the tet (b a c d); other domains only warn), the boundary face count and
// "region a b c". Region r goes to patch "patch<r>"; patches 0 .. max
// region are all written, empty ones included. Faces no listed triangle
// covers go to defaultFaces.
//
// tetgenToFoam: in each file, lines starting with '#' are skipped and the
// first other line is the header. .node: "n dims nAttr hasRegion", then
// "id x y z [attributes] [region]" (attributes and region read as integers
// and ignored, ids looked up through a map, first one kept); .ele:
// "n 4 nAttr", then "id a b c d [attributes]"; .face (unless -noFaceFile):
// "n 1" (exactly one boundary marker), then "id a b c marker". A listed
// face that is internal in the mesh is ignored; the markers of the
// boundary ones become patches patch0, patch1, ... in order of first
// appearance; unlisted boundary faces go to defaultFaces.
//
// mshToFoam (Adventure .msh): the cell count, cells of 4 (or 8 with
// -hex) 0-based point labels, the point count and the points; every
// boundary face in defaultFaces.
//
// All write points with at least 10 digits and patches with physicalType
// patch, as the shape-mesh constructor does (shape_mesh.hpp).
//
// Refused: boundary triangles listed twice or without a cell (OpenFOAM
// only warns about those, then fails or misnumbers in the mesh
// constructor). Errors (as OpenFOAM): counts that do not match the data,
// tetrahedra with other than 4 points, unknown node ids, non-integer
// labels.
#include "vela/utilities/tet_mesh_converters.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace {

using Tri = std::array<label, 3>;

struct Tool {
    std::string name;
    [[noreturn]] void fail(const std::string& msg) const { throw std::runtime_error(name + ": " + msg); }

    label toLabel(const std::string& t, const std::string& what) const {
        char* end = nullptr;
        const long long v = std::strtoll(t.c_str(), &end, 10);
        if (t.empty() || *end != '\0') fail("expected a label for " + what + ", found '" + t + "'");
        return static_cast<label>(v);
    }
    double toScalar(const std::string& t, const std::string& what) const {
        char* end = nullptr;
        const double v = std::strtod(t.c_str(), &end);
        if (t.empty() || *end != '\0') fail("expected a number for " + what + ", found '" + t + "'");
        return v;
    }
};

// Whitespace tokens of a line (or file).
struct Tokens {
    std::istringstream in;
    const Tool* tool;
    std::string what;
    Tokens(const std::string& s, const Tool& t, std::string w) : in(s), tool(&t), what(std::move(w)) {}
    std::string next() {
        std::string t;
        if (!(in >> t)) tool->fail("unexpected end of " + what);
        return t;
    }
    label lab() { return tool->toLabel(next(), what); }
    double num() { return tool->toScalar(next(), what); }
};

Tri sortedTri(Tri t) {
    std::sort(t.begin(), t.end());
    return t;
}

// Boundary triangles of the tets: sorted key -> number of cells having it.
std::map<Tri, int> cellFaceCounts(const std::vector<CellShape>& cells) {
    std::map<Tri, int> n;
    for (const CellShape& c : cells)
        for (const auto& f : shapeFaces(c)) ++n[sortedTri({f[0], f[1], f[2]})];
    return n;
}

void writeMesh(const Tool& tool, const std::string& caseDir, const io::ControlDict& control,
               const std::vector<Vec3>& points, const std::vector<CellShape>& cells,
               const std::vector<ShapePatch>& patches) {
    (void)tool;
    io::MeshExtras ox;
    PolyMesh mesh = shapeMesh(points, cells, patches, "defaultFaces", "patch", &ox);
    const std::string outDir = io::polyMeshDir(caseDir);
    io::WriteOptions wo = control.writeOptions();
    wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
    removeMeshFiles(outDir);
    io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
}

std::string readFile(const Tool& tool, const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) tool.fail("cannot open " + path);
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

}  // namespace

int runNetgenNeutralToFoam(const std::vector<std::string>& argv) {
    const Tool tool{"netgenNeutralToFoam"};
    std::string caseDir = ".", file;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela netgenNeutralToFoam [-case <dir>] <neutral file>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                tool.fail("unknown option " + s);
            } else {
                if (!file.empty()) tool.fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) tool.fail("no neutral file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        Tokens t(readFile(tool, file), tool, file);

        const label nNodes = t.lab();
        if (nNodes < 0) tool.fail("negative point count");
        std::cout << "nNodes:" << nNodes << "\n";
        std::vector<Vec3> points(static_cast<std::size_t>(nNodes));
        for (Vec3& p : points) {
            p.x = t.num();
            p.y = t.num();
            p.z = t.num();
        }
        auto point = [&](label v) {
            const label p = v - 1;
            if (p < 0 || p >= nNodes) tool.fail("point " + std::to_string(v) + " out of range");
            return p;
        };

        const label nTets = t.lab();
        if (nTets < 0) tool.fail("negative tetrahedron count");
        std::cout << "nTets:" << nTets << "\n";
        std::vector<CellShape> cells(static_cast<std::size_t>(nTets));
        for (CellShape& c : cells) {
            const label domain = t.lab();
            if (domain != 1)
                std::cerr << "--> VelaCFD Warning: Cannot handle multiple domains\nIgnoring domain " << domain << "\n";
            const label a = point(t.lab()), b = point(t.lab()), cc = point(t.lab()), d = point(t.lab());
            c.model = CellModel::tet;
            c.v = {b, a, cc, d};
        }

        const label nFaces = t.lab();
        if (nFaces < 0) tool.fail("negative face count");
        std::cout << "nFaces:" << nFaces << "\n";
        label maxPatch = 0;
        std::vector<std::pair<label, Tri>> faces;
        std::map<Tri, int> listed;
        for (label f = 0; f < nFaces; ++f) {
            const label patchi = t.lab();
            if (patchi < 0) tool.fail("Invalid boundary region number " + std::to_string(patchi));
            maxPatch = std::max(maxPatch, patchi);
            const Tri tri{point(t.lab()), point(t.lab()), point(t.lab())};
            if (++listed[sortedTri(tri)] > 1) io::refuse("netgenNeutralToFoam", "a boundary triangle listed twice");
            faces.emplace_back(patchi, tri);
        }
        const auto counts = cellFaceCounts(cells);
        for (const auto& [key, n] : listed) {
            (void)n;
            if (!counts.count(key))
                io::refuse("netgenNeutralToFoam",
                           "boundary faces without attached cells (OpenFOAM only warns, then fails)");
        }

        std::vector<ShapePatch> patches(static_cast<std::size_t>(maxPatch) + 1);
        for (std::size_t p = 0; p < patches.size(); ++p) {
            patches[p].name = "patch" + std::to_string(p);
            patches[p].type = "patch";
            patches[p].physicalType = "patch";
        }
        for (const auto& [p, tri] : faces)
            patches[static_cast<std::size_t>(p)].faces.push_back({tri[0], tri[1], tri[2]});
        writeMesh(tool, caseDir, control, points, cells, patches);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela netgenNeutralToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runTetgenToFoam(const std::vector<std::string>& argv) {
    const Tool tool{"tetgenToFoam"};
    std::string caseDir = ".", prefix;
    bool readFaceFile = true;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noFaceFile") {
                readFaceFile = false;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela tetgenToFoam [-case <dir>] [-noFaceFile] <prefix>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                tool.fail("unknown option " + s);
            } else {
                if (!prefix.empty()) tool.fail("more than one prefix given");
                prefix = s;
            }
        }
        if (prefix.empty()) tool.fail("no file prefix given");
        const io::ControlDict control = io::readControlDict(caseDir);

        // Lines of a file: the header (first line not starting with '#')
        // and the non-empty data lines not starting with '#' after it.
        auto readLines = [&](const std::string& path, std::string& header) {
            std::ifstream in(path, std::ios::binary);
            if (!in) tool.fail("Cannot read " + path);
            std::string line;
            bool haveHeader = false;
            std::vector<std::string> data;
            while (std::getline(in, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (!haveHeader) {
                    if (!line.empty() && line[0] == '#') continue;
                    header = line;
                    haveHeader = true;
                } else if (!line.empty() && line[0] != '#') {
                    data.push_back(line);
                }
            }
            if (!haveHeader) tool.fail("no header line in " + path);
            return data;
        };

        std::string header;
        const std::string nodeFile = prefix + ".node", eleFile = prefix + ".ele", faceFile = prefix + ".face";
        const auto nodeLines = readLines(nodeFile, header);
        Tokens nh(header, tool, nodeFile + " header");
        const label nNodes = nh.lab();
        nh.lab();  // dimensions (unused: x y z are always read)
        const label nNodeAttr = nh.lab();
        const bool hasRegion = nh.lab() != 0;
        if (static_cast<label>(nodeLines.size()) != nNodes)
            tool.fail(std::to_string(nodeLines.size()) + " nodes present instead of " + std::to_string(nNodes) +
                      " from header");
        std::vector<Vec3> points;
        std::map<label, label> nodeToPoint;
        for (const std::string& l : nodeLines) {
            Tokens t(l, tool, nodeFile);
            const label id = t.lab();
            Vec3 p;
            p.x = t.num();
            p.y = t.num();
            p.z = t.num();
            for (label a = 0; a < nNodeAttr; ++a) t.lab();
            if (hasRegion) t.lab();
            nodeToPoint.emplace(id, static_cast<label>(points.size()));
            points.push_back(p);
        }
        auto node = [&](label id) {
            auto it = nodeToPoint.find(id);
            if (it == nodeToPoint.end()) tool.fail("node " + std::to_string(id) + " not found");
            return it->second;
        };

        const auto eleLines = readLines(eleFile, header);
        Tokens eh(header, tool, eleFile + " header");
        const label nTets = eh.lab(), nPtsPerTet = eh.lab(), nElemAttr = eh.lab();
        if (nPtsPerTet != 4)
            tool.fail("Cannot handle tets with " + std::to_string(nPtsPerTet) + " points per tetrahedron");
        if (nElemAttr != 0)
            std::cerr << "--> VelaCFD Warning: Element attributes (third elemenent in .ele header) not used\n";
        if (static_cast<label>(eleLines.size()) != nTets)
            tool.fail(std::to_string(eleLines.size()) + " tetrahedra present instead of " + std::to_string(nTets) +
                      " from header");
        std::vector<CellShape> cells;
        for (const std::string& l : eleLines) {
            Tokens t(l, tool, eleFile);
            t.lab();
            CellShape c;
            c.model = CellModel::tet;
            for (int k = 0; k < 4; ++k) c.v.push_back(node(t.lab()));
            for (label a = 0; a < nElemAttr; ++a) t.lab();
            cells.push_back(std::move(c));
        }

        std::vector<ShapePatch> patches;
        if (readFaceFile) {
            const auto faceLines = readLines(faceFile, header);
            Tokens fh(header, tool, faceFile + " header");
            fh.lab();
            const label nFaceAttr = fh.lab();
            if (nFaceAttr != 1)
                tool.fail("Expect boundary markers to be present in .face file (second header number is " +
                          std::to_string(nFaceAttr) + ")");
            const auto counts = cellFaceCounts(cells);
            std::map<label, std::size_t> regionToPatch;
            std::map<Tri, int> listed;
            for (const std::string& l : faceLines) {
                Tokens t(l, tool, faceFile);
                t.lab();
                Tri f;
                for (int k = 0; k < 3; ++k) f[static_cast<std::size_t>(2 - k)] = node(t.lab());
                const auto it = counts.find(sortedTri(f));
                if (it == counts.end())
                    tool.fail("Cannot find face (" + std::to_string(f[0]) + " " + std::to_string(f[1]) + " " +
                              std::to_string(f[2]) + ") in mesh");
                if (it->second != 1) continue;  // internal face
                if (++listed[sortedTri(f)] > 1) io::refuse("tetgenToFoam", "a boundary face listed twice");
                const label region = t.lab();
                auto [rp, inserted] = regionToPatch.emplace(region, patches.size());
                if (inserted) {
                    std::cout << "Mapping tetgen region " << region << " to patch " << patches.size() << "\n";
                    ShapePatch p;
                    p.name = "patch" + std::to_string(patches.size());
                    p.type = "patch";
                    p.physicalType = "patch";
                    patches.push_back(std::move(p));
                }
                patches[rp->second].faces.push_back({f[0], f[1], f[2]});
            }
        }
        writeMesh(tool, caseDir, control, points, cells, patches);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela tetgenToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runMshToFoam(const std::vector<std::string>& argv) {
    const Tool tool{"mshToFoam"};
    std::string caseDir = ".", file;
    bool readHex = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-hex") {
                readHex = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mshToFoam [-case <dir>] [-hex] <file.msh>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                tool.fail("unknown option " + s);
            } else {
                if (!file.empty()) tool.fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) tool.fail("no .msh file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        Tokens t(readFile(tool, file), tool, file);
        const label nCells = t.lab();
        if (nCells < 0) tool.fail("negative cell count");
        std::cout << "Trying to read " << nCells << (readHex ? " hexes." : " tets.") << "\n\n";
        std::vector<CellShape> cells(static_cast<std::size_t>(nCells));
        for (CellShape& c : cells) {
            c.model = readHex ? CellModel::hex : CellModel::tet;
            for (int k = 0; k < (readHex ? 8 : 4); ++k) c.v.push_back(t.lab());
        }
        const label nPoints = t.lab();
        if (nPoints < 0) tool.fail("negative point count");
        std::cout << "Trying to read " << nPoints << " points.\n\n";
        std::vector<Vec3> points(static_cast<std::size_t>(nPoints));
        for (Vec3& p : points) {
            p.x = t.num();
            p.y = t.num();
            p.z = t.num();
        }
        for (const CellShape& c : cells)
            for (label v : c.v)
                if (v < 0 || v >= nPoints) tool.fail("point label " + std::to_string(v) + " out of range");
        writeMesh(tool, caseDir, control, points, cells, {});
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mshToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
