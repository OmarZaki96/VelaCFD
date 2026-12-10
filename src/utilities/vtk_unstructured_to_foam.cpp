// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela vtkUnstructuredToFoam`: a legacy ASCII VTK file to a polyMesh
// without boundary information, as OpenFOAM v1912's vtkUnstructuredToFoam
// (vtkUnstructuredReader) converts it.
//
// Reading: three header lines (the third "BINARY" is fatal), then tagged
// sections until the end of the file or a token that is not a word:
// DATASET (UNSTRUCTURED_GRID, POLYDATA, CELL_DATA, POINT_DATA or NOMODE),
// POINTS n float|double, CELLS n count, CELL_TYPES n (cells taken from
// the preceding CELLS block; several pairs append), LINES, POLYGONS,
// TRIANGLE_STRIPS, POINT_DATA n (must equal the point count), CELL_DATA n
// (must equal volume cells + faces + lines), SCALARS, VECTORS/NORMALS,
// FIELD, TEXTURE_COORDINATES and METADATA INFORMATION. Data arrays are
// read and dropped.
//
// Volume cells: VTK_TETRA, VTK_PYRAMID, VTK_WEDGE (points (0 2 1 3 5 4))
// and VTK_HEXAHEDRON, each re-matched by OpenFOAM's shape matcher
// (cellShape(model, labels, true)): a tetrahedron (a b c d) becomes
// (b d c a), a hexahedron (0..7) becomes (0 3 7 4 1 2 6 5), prisms and
// pyramids stay. Then a prism whose top centre lies behind its bottom
// triangle's normal has top and bottom swapped. Vertices, lines and
// faces are skipped; other types (voxels, polyhedra, ...) are skipped too.
// All points are kept; every face without a neighbour goes to
// defaultFaces (type patch).
//
// Refused: string data arrays, cells with repeated points (OpenFOAM
// collapses them to other shapes), point labels out of range and data
// arrays outside POINT_DATA/CELL_DATA.
#include "vela/utilities/vtk_unstructured_to_foam.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "vtkUnstructuredToFoam";
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(std::string(kTool) + ": " + msg); }
[[noreturn]] void refuse(const std::string& what) { io::refuse(kTool, what); }

// OpenFOAM's ISstream as far as legacy VTK needs it: whitespace-separated
// tokens, C++ comments skipped, and getLine for the rest of a line.
class Reader {
public:
    explicit Reader(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) fail("cannot open " + path);
        std::ostringstream s;
        s << in.rdbuf();
        text_ = s.str();
    }
    std::string getLine() {
        const auto e = text_.find('\n', pos_);
        std::string l = text_.substr(pos_, e == std::string::npos ? std::string::npos : e - pos_);
        pos_ = e == std::string::npos ? text_.size() : e + 1;
        if (!l.empty() && l.back() == '\r') l.pop_back();
        return l;
    }
    // Empty at the end of the file.
    std::string next() {
        for (;;) {
            while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
            if (text_.compare(pos_, 2, "//") == 0) {
                pos_ = text_.find('\n', pos_);
                if (pos_ == std::string::npos) pos_ = text_.size();
                continue;
            }
            if (text_.compare(pos_, 2, "/*") == 0) {
                const auto e = text_.find("*/", pos_ + 2);
                if (e == std::string::npos) fail("unterminated comment");
                pos_ = e + 2;
                continue;
            }
            break;
        }
        const std::size_t b = pos_;
        while (pos_ < text_.size() && !std::isspace(static_cast<unsigned char>(text_[pos_])) &&
               text_.compare(pos_, 2, "//") != 0 && text_.compare(pos_, 2, "/*") != 0)
            ++pos_;
        return text_.substr(b, pos_ - b);
    }
    static bool isWord(const std::string& t) {
        return !t.empty() && (std::isalpha(static_cast<unsigned char>(t[0])) || t[0] == '_');
    }
    std::string word() {
        const std::string t = next();
        if (!isWord(t)) fail("expected a word, found '" + t + "'");
        return t;
    }
    label lab() {
        const std::string t = next();
        char* end = nullptr;
        const long long v = std::strtoll(t.c_str(), &end, 10);
        if (t.empty() || *end != '\0') fail("expected a label, found '" + t + "'");
        return static_cast<label>(v);
    }
    double num() {
        const std::string t = next();
        char* end = nullptr;
        const double v = std::strtod(t.c_str(), &end);
        if (t.empty() || *end != '\0') fail("expected a number, found '" + t + "'");
        return v;
    }

private:
    std::string text_;
    std::size_t pos_ = 0;
};

bool isIntType(const std::string& t) {
    return t == "int" || t == "unsigned_int" || t == "long" || t == "unsigned_long" || t == "vtkIdType";
}

// readField: n values of the named type, dropped.
void skipField(Reader& r, const std::string& type, label n) {
    if (type == "string") refuse("string data arrays");
    for (label i = 0; i < n; ++i) {
        if (isIntType(type))
            r.lab();
        else
            r.num();
    }
}

}  // namespace

int runVtkUnstructuredToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela vtkUnstructuredToFoam [-case <dir>] <legacy ascii vtk file>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!file.empty()) fail("more than one file given");
                file = s;
            }
        }
        if (file.empty()) fail("no VTK file given");
        const io::ControlDict control = io::readControlDict(caseDir);

        Reader r(file);
        r.getLine();  // header
        r.getLine();  // title
        if (r.getLine() == "BINARY") fail("Binary reading not supported");

        std::vector<Vec3> points;
        std::vector<CellShape> cells;
        std::vector<label> cellVerts;
        label nFaces = 0, nLines = 0, wantedSize = -1;
        std::set<label> warned;

        auto checkLabel = [&](label p) {
            if (p < 0 || p >= static_cast<label>(points.size())) refuse("point labels out of range");
            return p;
        };
        auto extractCells = [&](const std::vector<label>& types) {
            std::size_t d = 0;
            auto take = [&]() {
                if (d >= cellVerts.size()) refuse("CELL_TYPES that run past the CELLS data");
                return cellVerts[d++];
            };
            auto expect = [&](label n, label want, const char* what) {
                if (n != want)
                    fail(std::string("Expected size ") + std::to_string(want) + " for " + what + " but found " +
                         std::to_string(n));
            };
            for (label t : types) {
                const label n = take();
                if (n < 0) fail("negative element size");
                std::vector<label> v;
                switch (t) {
                    case 1:
                        expect(n, 1, "VTK_VERTEX");
                        break;
                    case 3:
                        expect(n, 2, "VTK_LINE");
                        break;
                    case 5:
                        expect(n, 3, "VTK_TRIANGLE");
                        break;
                    case 9:
                        expect(n, 4, "VTK_QUAD");
                        break;
                    case 10:
                        expect(n, 4, "VTK_TETRA");
                        break;
                    case 14:
                        expect(n, 5, "VTK_PYRAMID");
                        break;
                    case 13:
                        expect(n, 6, "VTK_WEDGE");
                        break;
                    case 12:
                        expect(n, 8, "VTK_HEXAHEDRON");
                        break;
                    default:
                        break;
                }
                for (label i = 0; i < n; ++i) v.push_back(take());
                if (t == 1 || t == 2) {
                    if (warned.insert(t).second) std::cerr << "Skipping unknown cell type " << t << "\n";
                } else if (t == 3 || t == 4) {
                    ++nLines;
                } else if (t == 5 || t == 9 || t == 7) {
                    ++nFaces;
                } else if (t == 10 || t == 14 || t == 13 || t == 12) {
                    for (label& p : v) checkLabel(p);
                    if (std::set<label>(v.begin(), v.end()).size() != v.size())
                        refuse("cells with repeated points (OpenFOAM collapses them to other shapes)");
                    if (t == 10) {
                        cells.push_back(CellShape{CellModel::tet, {v[1], v[3], v[2], v[0]}});
                    } else if (t == 14) {
                        cells.push_back(CellShape{CellModel::pyr, v});
                    } else if (t == 13) {
                        cells.push_back(CellShape{CellModel::prism, {v[0], v[2], v[1], v[3], v[5], v[4]}});
                    } else {
                        cells.push_back(CellShape{CellModel::hex, {v[0], v[3], v[7], v[4], v[1], v[2], v[6], v[5]}});
                    }
                } else {
                    if (warned.insert(t).second) std::cerr << "Skipping unknown cell type " << t << "\n";
                }
            }
        };

        for (;;) {
            const std::string tag = r.next();
            if (!Reader::isWord(tag)) break;
            if (tag == "DATASET") {
                const std::string g = r.word();
                if (g != "NOMODE" && g != "UNSTRUCTURED_GRID" && g != "POLYDATA" && g != "CELL_DATA" &&
                    g != "POINT_DATA")
                    fail("unknown dataset type " + g);
                wantedSize = -1;
            } else if (tag == "POINTS") {
                const label n = r.lab();
                if (n < 0) fail("negative point count");
                const std::string prim = r.word();
                if (prim != "float" && prim != "double") fail("Expected 'float' entry but found " + prim);
                points.assign(static_cast<std::size_t>(n), Vec3{});
                for (Vec3& p : points) {
                    p.x = r.num();
                    p.y = r.num();
                    p.z = r.num();
                }
            } else if (tag == "CELLS") {
                r.lab();
                const label n = r.lab();
                cellVerts.resize(static_cast<std::size_t>(std::max<label>(n, 0)));
                for (label& v : cellVerts) v = r.lab();
            } else if (tag == "CELL_TYPES") {
                const label n = r.lab();
                std::vector<label> types(static_cast<std::size_t>(std::max<label>(n, 0)));
                for (label& t : types) t = r.lab();
                if (!types.empty() && cellVerts.empty())
                    fail("Found " + std::to_string(types.size()) + " cellTypes but no cells.");
                extractCells(types);
                cellVerts.clear();
            } else if (tag == "LINES" || tag == "POLYGONS" || tag == "TRIANGLE_STRIPS") {
                const label nElem = r.lab(), n = r.lab();
                std::vector<label> v(static_cast<std::size_t>(std::max<label>(n, 0)));
                for (label& x : v) x = r.lab();
                if (tag == "TRIANGLE_STRIPS") {
                    std::size_t e = 0;
                    for (label i = 0; i < nElem; ++i) {
                        if (e >= v.size()) refuse("TRIANGLE_STRIPS that run past their data");
                        const label nv = v[e];
                        nFaces += nv - 2;
                        e += static_cast<std::size_t>(nv) + 1;
                    }
                } else {
                    (tag == "LINES" ? nLines : nFaces) += nElem;
                }
            } else if (tag == "POINT_DATA") {
                wantedSize = static_cast<label>(points.size());
                const label n = r.lab();
                if (n != wantedSize)
                    fail("Reading POINT_DATA : expected " + std::to_string(wantedSize) + " but read " +
                         std::to_string(n));
            } else if (tag == "CELL_DATA") {
                wantedSize = static_cast<label>(cells.size()) + nFaces + nLines;
                const label n = r.lab();
                if (n != wantedSize)
                    fail("Reading CELL_DATA : expected " + std::to_string(wantedSize) + " but read " +
                         std::to_string(n));
            } else if (tag == "FIELD") {
                r.word();
                const label nArrays = r.lab();
                for (label a = 0; a < nArrays; ++a) {
                    r.word();
                    const label nComp = r.lab(), nTuples = r.lab();
                    const std::string type = r.word();
                    if (wantedSize != -1 && nTuples != wantedSize)
                        fail("Expected " + std::to_string(wantedSize) + " tuples but only have " +
                             std::to_string(nTuples));
                    skipField(r, type, nTuples * nComp);
                }
            } else if (tag == "SCALARS" || tag == "VECTORS" || tag == "NORMALS") {
                std::istringstream line(r.getLine());
                std::string name, type;
                line >> name >> type;
                if (tag == "SCALARS") {
                    if (r.word() != "LOOKUP_TABLE") fail("Expected tag LOOKUP_TABLE");
                    r.word();
                }
                if (wantedSize < 0) refuse(tag + " outside POINT_DATA/CELL_DATA");
                skipField(r, type, tag == "SCALARS" ? wantedSize : 3 * wantedSize);
            } else if (tag == "TEXTURE_COORDINATES") {
                std::istringstream line(r.getLine());
                std::string name, type;
                label dim = 0;
                if (!(line >> name >> dim >> type)) fail("bad TEXTURE_COORDINATES line");
                for (label i = 0; i < dim * static_cast<label>(points.size()); ++i) r.num();
            } else if (tag == "METADATA") {
                if (r.word() != "INFORMATION") fail("Unsupported tag after METADATA");
                const label n = r.lab();
                r.getLine();
                for (label i = 0; i < 2 * n; ++i) r.getLine();
            } else {
                fail("Unsupported tag " + tag);
            }
        }

        // Prisms upside down (top centre behind the bottom normal) are flipped.
        struct DVec {
            double x, y, z;
        };
        label nSwapped = 0;
        for (CellShape& c : cells) {
            if (c.model != CellModel::prism) continue;
            auto P = [&](int k) { return points[static_cast<std::size_t>(c.v[static_cast<std::size_t>(k)])]; };
            const Vec3 a = P(0), b = P(1), cc = P(2), d = P(3), e = P(4), f = P(5);
            const DVec bc{(1.0 / 3.0) * (a.x + b.x + cc.x), (1.0 / 3.0) * (a.y + b.y + cc.y),
                          (1.0 / 3.0) * (a.z + b.z + cc.z)};
            const DVec tc{(1.0 / 3.0) * (d.x + e.x + f.x), (1.0 / 3.0) * (d.y + e.y + f.y),
                          (1.0 / 3.0) * (d.z + e.z + f.z)};
            const DVec u{b.x - a.x, b.y - a.y, b.z - a.z}, w{cc.x - a.x, cc.y - a.y, cc.z - a.z};
            const DVec nrm{0.5 * (u.y * w.z - u.z * w.y), 0.5 * (u.z * w.x - u.x * w.z), 0.5 * (u.x * w.y - u.y * w.x)};
            const double dot = (tc.x - bc.x) * nrm.x + (tc.y - bc.y) * nrm.y + (tc.z - bc.z) * nrm.z;
            if (dot < 0) {
                std::swap(c.v[0], c.v[3]);
                std::swap(c.v[1], c.v[4]);
                std::swap(c.v[2], c.v[5]);
                ++nSwapped;
            }
        }
        if (nSwapped > 0) std::cout << "Swapped " << nSwapped << " prismatic cells\n";

        io::MeshExtras ox;
        PolyMesh mesh = shapeMesh(points, cells, {}, "defaultFaces", "patch", &ox);
        const std::string outDir = io::polyMeshDir(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        std::cout << "Writing mesh ...\n";
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &ox, "constant/polyMesh");
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela vtkUnstructuredToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
