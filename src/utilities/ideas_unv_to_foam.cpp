// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela ideasUnvToFoam`: converts an I-DEAS universal file as OpenFOAM
// v1912's ideasUnvToFoam does.
//
// Reading: datasets start after a "    -1" line with their tag in the first
// six columns and end at the next "    -1" line; a line shorter than six
// characters where a tag is expected ends the file. 164 = units (length,
// force, temperature scale in 25-column fields, D exponents allowed);
// 2411 = points (label in columns 1-10, coordinates in 25-column fields);
// 2412 = elements: 111/118 tetrahedra (118: the corner nodes of a
// quadratic one), 112 prisms, 115 hexahedra, 41/91 triangles and 44/94
// quadrilaterals (boundary faces), 11 (two more lines) and 171 (one) are
// skipped, any other element type skips one line; 2452/2467 = groups,
// kept when the last entity read is of type 8 (elements); others skipped.
//
// Conversion: boundary faces are matched (by their sorted points) to cell
// faces; a face seen from one cell the wrong way round is turned. A group
// all of whose elements are boundary faces of exactly one cell, not used
// by an earlier patch, is a patch (type patch); otherwise it is a cellZone
// if its first element is a cell, else a faceZone. Points are divided by
// the length scale. The mesh is built from the shapes (shape_mesh.hpp;
// remaining faces in defaultFaces), and the zones are written in
// OpenFOAM's hash-table order (none are flipped).
//
// Refused: DOF sets (757), cells with repeated points (OpenFOAM collapses
// them to other shapes), face zones holding boundary faces (OpenFOAM
// writes -1 for them) and group elements that are neither.
#include "vela/utilities/ideas_unv_to_foam.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using Face = std::vector<label>;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("ideasUnvToFoam: " + msg); }

struct Reader {
    std::ifstream in;
    long lineNo = 0;
    bool good() const { return in.good(); }
    bool getLine(std::string& l) {
        if (!std::getline(in, l)) {
            l.clear();
            return false;
        }
        if (!l.empty() && l.back() == '\r') l.pop_back();
        ++lineNo;
        return true;
    }
    [[noreturn]] void error(const std::string& msg) const { fail(msg + " (line " + std::to_string(lineNo) + ")"); }
};

bool isSeparator(const std::string& l) { return l.compare(0, 6, "    -1") == 0 && l.size() >= 6; }

std::string field(const std::string& l, std::size_t pos, std::size_t n, const Reader& r) {
    if (pos > l.size()) r.error("line too short for its fixed-width fields");
    return l.substr(pos, n);
}

label toLabel(const std::string& s, const Reader& r) {
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str()) r.error("expected an integer, found '" + s + "'");
    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (*end) r.error("expected an integer, found '" + s + "'");
    return static_cast<label>(v);
}

double unvScalar(std::string s, const Reader& r) {
    for (char& c : s)
        if (c == 'd' || c == 'D') c = 'E';
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) r.error("expected a number, found '" + s + "'");
    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (*end) r.error("expected a number, found '" + s + "'");
    return v;
}

std::vector<long> ints(const std::string& l, std::size_t n, const Reader& r) {
    std::istringstream is(l);
    std::vector<long> v(n);
    for (auto& x : v)
        if (!(is >> x)) r.error("expected " + std::to_string(n) + " integers in '" + l + "'");
    return v;
}

// word::validate: drop whitespace, quotes, '/', ';', '{' and '}'.
std::string validWord(const std::string& s) {
    std::string w;
    for (char c : s)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' &&
            c != '}')
            w += c;
    return w;
}

// face::compare: 1 same cyclic order, -1 reversed, 0 otherwise.
int compareFaces(const Face& a, const Face& b) {
    if (a.size() != b.size() || a.empty()) return 0;
    if (!sameFace(a, b)) return 0;
    const std::size_t n = a.size();
    const auto it = std::find(b.begin(), b.end(), a[0]);
    const std::size_t s = static_cast<std::size_t>(it - b.begin());
    if (n <= 2) return 1;
    return b[(s + 1) % n] == a[1] ? 1 : -1;
}

Face reverseFace(const Face& f) {
    Face r(f.size());
    if (f.empty()) return r;
    r[0] = f[0];
    for (std::size_t i = 1; i < f.size(); ++i) r[i] = f[f.size() - i];
    return r;
}

Face sortedKey(Face f) {
    std::sort(f.begin(), f.end());
    return f;
}

}  // namespace

int runIdeasUnvToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", unvFile;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dump") {
                io::refuse("ideasUnvToFoam", "-dump (debug OBJ output)");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela ideasUnvToFoam [-case <dir>] <file.unv>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!unvFile.empty()) fail("more than one .unv file given");
                unvFile = s;
            }
        }
        if (unvFile.empty()) fail("no .unv file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        Reader r;
        r.in.open(unvFile, std::ios::binary);
        if (!r.in) fail("Cannot open file " + unvFile);

        double lengthScale = 1;
        std::vector<Vec3> points;
        std::vector<label> unvPointID;
        std::vector<CellShape> cells;
        std::vector<label> cellCorrespondence;  // unv element label -> cell
        std::vector<label> boundaryFaceIndices;
        std::vector<Face> boundaryFaces;
        std::vector<std::string> groupNames;
        std::vector<std::vector<label>> groupIndices;

        auto readTag = [&]() -> label {
            std::string tag;
            do {
                if (!r.good()) return -1;
                std::string line;
                r.getLine(line);
                if (line.size() < 6) return -1;
                tag = line.substr(0, 6);
            } while (tag == "    -1");
            return toLabel(tag, r);
        };
        auto skipSection = [&] {
            std::string line;
            while (r.good()) {
                r.getLine(line);
                if (isSeparator(line)) break;
            }
        };
        std::set<long> skippedElements;
        while (r.good()) {
            const label tag = readTag();
            if (tag == -1) break;
            std::cout << "Processing tag:" << tag << "\n";
            std::string line;
            if (tag == 151) {
                while (r.good()) {
                    r.getLine(line);
                    if (isSeparator(line)) break;
                    std::cout << line << "\n";
                }
            } else if (tag == 164) {
                r.getLine(line);
                (void)toLabel(field(line, 0, 10, r), r);
                (void)toLabel(field(line, 30, 10, r), r);
                r.getLine(line);
                lengthScale = unvScalar(field(line, 0, 25, r), r);
                (void)unvScalar(field(line, 25, 25, r), r);
                (void)unvScalar(field(line, 50, 25, r), r);
                r.getLine(line);
                (void)unvScalar(field(line, 0, 25, r), r);
                std::cout << "Unit factors:\n    Length scale       : " << lengthScale << "\n";
            } else if (tag == 2411) {
                while (true) {
                    r.getLine(line);
                    const label id = toLabel(field(line, 0, 10, r), r);
                    if (id == -1) break;
                    r.getLine(line);
                    points.push_back(Vec3{unvScalar(field(line, 0, 25, r), r), unvScalar(field(line, 25, 25, r), r),
                                          unvScalar(field(line, 50, 25, r), r)});
                    unvPointID.push_back(id);
                }
                std::cout << "Read " << points.size() << " points.\n";
            } else if (tag == 2412) {
                while (true) {
                    r.getLine(line);
                    if (isSeparator(line)) break;
                    const auto h = ints(line, 6, r);
                    const label celli = static_cast<label>(h[0]);
                    const long feID = h[1];
                    auto addCell = [&](CellModel model, std::vector<label> v) {
                        std::set<label> u(v.begin(), v.end());
                        if (u.size() != v.size())
                            io::refuse("ideasUnvToFoam",
                                       "element " + std::to_string(celli) +
                                           " with repeated points (OpenFOAM collapses it to another shape)");
                        // cellShape(model, labels, true) re-matches the shape from its
                        // faces (degenerateMatcher): prisms come back as given, hexahedra
                        // (0..7) as (0 3 7 4 1 2 6 5), tetrahedra (a b c d) as (b d c a).
                        if (model == CellModel::tet) v = {v[1], v[3], v[2], v[0]};
                        if (model == CellModel::hex) v = {v[0], v[3], v[7], v[4], v[1], v[2], v[6], v[5]};
                        cells.push_back(CellShape{model, std::move(v)});
                        if (celli < 0) r.error("negative element label");
                        if (cellCorrespondence.size() < static_cast<std::size_t>(celli) + 1)
                            cellCorrespondence.resize(static_cast<std::size_t>(celli) + 1, -1);
                        cellCorrespondence[static_cast<std::size_t>(celli)] = static_cast<label>(cells.size()) - 1;
                    };
                    auto nodes = [&](std::size_t n) {
                        r.getLine(line);
                        const auto v = ints(line, n, r);
                        return std::vector<label>(v.begin(), v.end());
                    };
                    if (feID == 11) {
                        r.getLine(line);
                        r.getLine(line);
                    } else if (feID == 171) {
                        r.getLine(line);
                    } else if (feID == 41 || feID == 91 || feID == 44 || feID == 94) {
                        boundaryFaces.push_back(nodes(feID == 41 || feID == 91 ? 3 : 4));
                        boundaryFaceIndices.push_back(celli);
                    } else if (feID == 111) {
                        addCell(CellModel::tet, nodes(4));
                    } else if (feID == 112) {
                        addCell(CellModel::prism, nodes(6));
                    } else if (feID == 115) {
                        addCell(CellModel::hex, nodes(8));
                    } else if (feID == 118) {
                        r.getLine(line);
                        const auto a = ints(line, 5, r);
                        r.getLine(line);
                        const auto b = ints(line, 2, r);
                        addCell(CellModel::tet, {static_cast<label>(a[0]), static_cast<label>(a[2]),
                                                 static_cast<label>(a[4]), static_cast<label>(b[1])});
                    } else {
                        if (skippedElements.insert(feID).second)
                            std::cerr << "--> VelaCFD Warning: Cell type " << feID << " not supported (line "
                                      << r.lineNo << ")\n";
                        r.getLine(line);
                    }
                }
                std::cout << "Read " << cells.size() << " cells and " << boundaryFaces.size() << " boundary faces.\n";
            } else if (tag == 2452 || tag == 2467) {
                while (true) {
                    r.getLine(line);
                    if (isSeparator(line)) break;
                    const auto h = ints(line, 8, r);
                    long nFaces = h[7];
                    r.getLine(line);
                    const std::string name = validWord(line);
                    std::vector<label> idx(static_cast<std::size_t>(std::max(0L, nFaces)));
                    long groupType = -1;
                    std::size_t n = 0;
                    while (n < idx.size()) {
                        r.getLine(line);
                        std::istringstream is(line);
                        const int nRead = n == idx.size() - 1 ? 1 : 2;
                        for (int k = 0; k < nRead; ++k) {
                            long t, tagv, leaf, comp;
                            if (!(is >> t >> tagv >> leaf >> comp)) r.error("bad group entry '" + line + "'");
                            groupType = t;
                            idx[n++] = static_cast<label>(tagv);
                        }
                    }
                    if (groupType == 8) {
                        groupNames.push_back(name);
                        groupIndices.push_back(idx);
                    } else {
                        std::cerr << "--> VelaCFD Warning: When reading patches expect entity type code 8; skipping "
                                     "group code "
                                  << groupType << "\n";
                    }
                }
            } else if (tag == 757) {
                io::refuse("ideasUnvToFoam", "DOF sets (dataset 757)");
            } else {
                std::cout << "Skipping tag " << tag << "\n";
                skipSection();
            }
        }

        // unv point labels -> point indices.
        label maxId = 0;
        for (label id : unvPointID) maxId = std::max(maxId, id);
        std::vector<label> toFoam(static_cast<std::size_t>(maxId) + 1, -1);
        for (std::size_t i = 0; i < unvPointID.size(); ++i) {
            if (unvPointID[i] < 0) fail("negative point label");
            auto& t = toFoam[static_cast<std::size_t>(unvPointID[i])];
            if (t != -1) fail("point label " + std::to_string(unvPointID[i]) + " used twice");
            t = static_cast<label>(i);
        }
        auto renumber = [&](std::vector<label>& v, const std::string& what) {
            for (label& p : v) {
                if (p < 0 || p > maxId || toFoam[static_cast<std::size_t>(p)] < 0)
                    fail(what + " uses undefined vertex " + std::to_string(p));
                p = toFoam[static_cast<std::size_t>(p)];
            }
        };
        for (std::size_t c = 0; c < cells.size(); ++c) renumber(cells[c].v, "cell " + std::to_string(c));
        for (std::size_t f = 0; f < boundaryFaces.size(); ++f)
            renumber(boundaryFaces[f], "boundary face " + std::to_string(f));
        if (cells.empty()) fail("There are no cells in the mesh (2-D meshes are not supported)");

        // Boundary face orientation from the cells.
        const std::size_t nB = boundaryFaces.size();
        std::vector<label> own(nB, -1), nei(nB, -1);
        std::map<Face, label> faceToId;
        for (std::size_t f = 0; f < nB; ++f) faceToId.emplace(sortedKey(boundaryFaces[f]), static_cast<label>(f));
        for (std::size_t c = 0; c < cells.size(); ++c)
            for (const Face& cf : shapeFaces(cells[c])) {
                const auto it = faceToId.find(sortedKey(cf));
                if (it == faceToId.end()) continue;
                const int st = compareFaces(cf, boundaryFaces[static_cast<std::size_t>(it->second)]);
                if (st == 1)
                    own[static_cast<std::size_t>(it->second)] = static_cast<label>(c);
                else if (st == -1)
                    nei[static_cast<std::size_t>(it->second)] = static_cast<label>(c);
            }
        label nReverse = 0;
        for (std::size_t f = 0; f < nB; ++f)
            if (own[f] == -1 && nei[f] != -1) {
                boundaryFaces[f] = reverseFace(boundaryFaces[f]);
                std::swap(own[f], nei[f]);
                ++nReverse;
            }
        if (nReverse > 0) std::cout << "Found " << nReverse << " reversed boundary faces out of " << nB << "\n";

        std::map<label, label> boundaryFaceToIndex;
        for (std::size_t i = 0; i < boundaryFaceIndices.size(); ++i)
            boundaryFaceToIndex.emplace(boundaryFaceIndices[i], static_cast<label>(i));

        FoamHashOrder cellZoneOrder, faceZoneOrder;
        std::map<std::string, std::vector<label>> cellZoneCells, faceZoneFaces;
        std::vector<ShapePatch> patches;
        std::set<label> onBoundary;
        for (std::size_t g = 0; g < groupNames.size(); ++g) {
            const std::vector<label>& idx = groupIndices[g];
            std::cout << g << ": " << groupNames[g] << " is ";
            std::vector<Face> pf;
            bool duplicate = false;
            for (label e : idx) {
                const auto it = boundaryFaceToIndex.find(e);
                if (it == boundaryFaceToIndex.end()) continue;
                const auto b = static_cast<std::size_t>(it->second);
                if (own[b] != -1 && nei[b] == -1) {
                    pf.push_back(boundaryFaces[b]);
                    if (onBoundary.count(it->second)) duplicate = true;
                }
            }
            if (pf.size() != idx.size() || duplicate) {
                if (idx.empty()) fail("empty group " + groupNames[g]);
                const label first = idx[0];
                if (first < 0 || static_cast<std::size_t>(first) >= cellCorrespondence.size()) {
                    if (!boundaryFaceToIndex.count(first))
                        io::refuse("ideasUnvToFoam", "group " + groupNames[g] + ": element " + std::to_string(first) +
                                                         " is neither a cell nor a face");
                }
                const bool isCellZone = first >= 0 && static_cast<std::size_t>(first) < cellCorrespondence.size() &&
                                        cellCorrespondence[static_cast<std::size_t>(first)] >= 0;
                if (isCellZone) {
                    std::cout << "cellZone\n";
                    std::vector<label> cz;
                    for (label e : idx) {
                        if (e < 0 || static_cast<std::size_t>(e) >= cellCorrespondence.size())
                            io::refuse("ideasUnvToFoam", "cell zone " + groupNames[g] + " with a non-cell element");
                        cz.push_back(cellCorrespondence[static_cast<std::size_t>(e)]);
                    }
                    if (cellZoneOrder.insert(groupNames[g])) cellZoneCells[groupNames[g]] = cz;
                } else {
                    std::cout << "faceZone\n";
                    std::vector<label> fz;
                    for (label e : idx) {
                        const auto it = boundaryFaceToIndex.find(e);
                        if (it == boundaryFaceToIndex.end())
                            io::refuse("ideasUnvToFoam", "face zone " + groupNames[g] + " with a non-face element");
                        fz.push_back(it->second);
                    }
                    if (faceZoneOrder.insert(groupNames[g])) faceZoneFaces[groupNames[g]] = fz;
                }
            } else {
                std::cout << "patch\n";
                for (label e : idx) onBoundary.insert(boundaryFaceToIndex[e]);
                ShapePatch sp;
                sp.name = groupNames[g];
                sp.type = "patch";
                sp.faces = std::move(pf);
                patches.push_back(std::move(sp));
            }
        }

        for (Vec3& p : points) p = Vec3{p.x / lengthScale, p.y / lengthScale, p.z / lengthScale};

        std::cout << "\nConstructing mesh with non-default patches of size:\n";
        for (const auto& p : patches) std::cout << "    " << p.name << '\t' << p.faces.size() << "\n";
        io::MeshExtras ox;
        PolyMesh mesh = shapeMesh(points, cells, patches, "defaultFaces", "patch", &ox);

        const bool zones = !cellZoneCells.empty() || !faceZoneFaces.empty();
        if (zones) {
            for (const std::string& name : cellZoneOrder.keys()) {
                io::Zone z;
                z.name = name;
                z.type = "cellZone";
                z.labels = cellZoneCells[name];
                ox.cellZones.push_back(std::move(z));
            }
            for (const std::string& name : faceZoneOrder.keys()) {
                io::Zone z;
                z.name = name;
                z.type = "faceZone";
                for (label b : faceZoneFaces[name]) {
                    const auto bi = static_cast<std::size_t>(b);
                    if (own[bi] == -1 || nei[bi] == -1)
                        io::refuse("ideasUnvToFoam",
                                   "face zone " + name + " holding boundary faces (OpenFOAM writes -1 for them)");
                    label c1 = nei[bi], c2 = own[bi];
                    if (c1 < c2) std::swap(c1, c2);
                    label found = -1;
                    for (label j = 0; j < mesh.nInternalFaces(); ++j) {
                        const label o = mesh.owner[static_cast<std::size_t>(j)];
                        const label n = mesh.neighbour[static_cast<std::size_t>(j)];
                        if ((c1 == o && c2 == n) || (c2 == o && c1 == n)) {
                            found = j;
                            break;
                        }
                    }
                    if (found < 0)
                        fail("face zone " + name + ": no face between cells " + std::to_string(c1) + " and " +
                             std::to_string(c2));
                    z.labels.push_back(found);
                }
                z.flipMap.assign(z.labels.size(), false);
                ox.faceZones.push_back(std::move(z));
            }
        }

        const std::string outDir = io::polyMeshDir(caseDir);
        const std::string location = "constant/polyMesh";
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &ox, location);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela ideasUnvToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
