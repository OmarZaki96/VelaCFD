// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mapFields <source case> -consistent`: OpenFOAM v1912's mapFields
// utility (mesh-to-mesh mapping of the volume fields of one time), matched
// black-box:
//  - source time: -sourceTime, else the source case's start time; target
//    time: the target case's start time. Only volume fields are mapped.
//  - cells: each target cell centre is located in a source cell (the cell
//    that contains it; centres outside the source mesh keep the target's
//    value). mapNearest takes that cell's value; interpolate (the default)
//    the inverse-distance weighted mean (weights 1/|C - x|) of the cell and
//    its face neighbours; cellPointInterpolate the cellPoint
//    interpolation (cell value and inverse-distance point values on the
//    cell's tetrahedra).
//  - patches with the same name: each target face takes the value of the
//    source patch face nearest to its centre (distance to the face, not to
//    its centre). Every patch type that has a value is mapped (fixedValue
//    included); types without one stay as they are. A source patch without
//    a value (zeroGradient) supplies its owner cell values, noSlip zero.
//  - a field the target time lacks is created with the source's patch
//    types.
#include "vela/utilities/map_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "field_files.hpp"
#include "foam_tri_geometry.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

std::string fileClass(const fs::path& path) {
    std::string text;
    try {
        text = io::readFileContents(path.string());
    } catch (const std::exception&) {
        return "";
    }
    static const std::regex re(R"(FoamFile\s*\{[^}]*\bclass\s+([A-Za-z0-9_:<>]+)\s*;)");
    std::smatch m;
    const std::string head = text.substr(0, std::min<std::size_t>(text.size(), 4096));
    return std::regex_search(head, m, re) ? m[1].str() : "";
}

// Volume fields of a time directory: name -> class.
std::map<std::string, std::string> volFieldsIn(const fs::path& dir) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
        const std::string cls = fileClass(dir / name);
        if (cls.rfind("vol", 0) == 0 && io::fieldComponents(cls) > 0) out[name] = cls;
    }
    return out;
}

struct MeshData {
    PolyMesh mesh;
    io::MeshExtras extras;
    MeshGeometry geo;
    std::vector<label> sizes;
};

MeshData readMesh(const std::string& caseDir, const std::string& region = "") {
    MeshData m;
    m.mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &m.extras);
    m.geo = computeGeometry(m.mesh);
    for (const auto& p : m.mesh.patches) m.sizes.push_back(p.size);
    return m;
}

// Locates points in the cells of a mesh: a cell contains x when x is on the
// inner side of (or on) every face plane. Cells are binned by bounding box.
class CellLocator {
public:
    explicit CellLocator(const MeshData& m) : m_(m) {
        const PolyMesh& mesh = m.mesh;
        const label nCells = mesh.nCells;
        cellFaces_.assign(static_cast<std::size_t>(nCells), {});
        for (label f = 0; f < mesh.nFaces(); ++f) {
            cellFaces_[mesh.owner[f]].push_back(f);
            if (f < mesh.nInternalFaces()) cellFaces_[mesh.neighbour[f]].push_back(f);
        }
        const scalar big = std::numeric_limits<scalar>::max();
        lo_ = {big, big, big};
        hi_ = {-big, -big, -big};
        for (const Vec3& p : mesh.points) {
            lo_ = {std::min(lo_.x, p.x), std::min(lo_.y, p.y), std::min(lo_.z, p.z)};
            hi_ = {std::max(hi_.x, p.x), std::max(hi_.y, p.y), std::max(hi_.z, p.z)};
        }
        const double span = std::max({double(hi_.x - lo_.x), double(hi_.y - lo_.y), double(hi_.z - lo_.z), 1e-300});
        const Vec3 ext = hi_ - lo_;
        tol_ = 1e-12 * span;
        const double cellsPerBin = 8.0;
        const double binSize =
            std::cbrt(std::max<double>(ext.x, span * 1e-3) * std::max<double>(ext.y, span * 1e-3) *
                      std::max<double>(ext.z, span * 1e-3) * cellsPerBin / std::max<label>(nCells, 1));
        auto nb = [&](double e) { return std::max(1, std::min(256, static_cast<int>(std::ceil(e / binSize)))); };
        n_ = {nb(ext.x), nb(ext.y), nb(ext.z)};
        bins_.assign(static_cast<std::size_t>(n_[0]) * n_[1] * n_[2], {});
        for (label c = 0; c < nCells; ++c) {
            Vec3 clo{big, big, big}, chi{-big, -big, -big};
            for (label f : cellFaces_[c]) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const Vec3& p = mesh.points[v[k]];
                    clo = {std::min(clo.x, p.x), std::min(clo.y, p.y), std::min(clo.z, p.z)};
                    chi = {std::max(chi.x, p.x), std::max(chi.y, p.y), std::max(chi.z, p.z)};
                }
            }
            const auto a = bin(clo), b = bin(chi);
            for (int i = a[0]; i <= b[0]; ++i)
                for (int j = a[1]; j <= b[1]; ++j)
                    for (int k = a[2]; k <= b[2]; ++k) bins_[index(i, j, k)].push_back(c);
        }
    }

    // Lowest-numbered cell containing x, or -1.
    label find(const Vec3& x) const {
        const double tol = 1e-10 * static_cast<double>(std::max({hi_.x - lo_.x, hi_.y - lo_.y, hi_.z - lo_.z}));
        if (x.x < lo_.x - tol || x.y < lo_.y - tol || x.z < lo_.z - tol || x.x > hi_.x + tol || x.y > hi_.y + tol ||
            x.z > hi_.z + tol)
            return -1;
        // As OpenFOAM's findCell: the cell with the nearest centre if it
        // contains x, else the first cell that does. Where x lies on a face
        // and both centres are at the same distance (uniform meshes),
        // round-off decides, so the cell can differ from OpenFOAM's.
        const auto b = bin(x);
        const auto& cand = bins_[index(b[0], b[1], b[2])];
        label nearest = -1;
        double best = std::numeric_limits<double>::max();
        for (label c : cand) {
            const double d = magSqr(m_.geo.cellCentres[c] - x);
            if (d < best) {
                best = d;
                nearest = c;
            }
        }
        if (nearest >= 0 && inside(x, nearest)) return nearest;
        for (label c : cand)
            if (inside(x, c)) return c;
        return -1;
    }

    const std::vector<label>& faces(label c) const { return cellFaces_[c]; }
    // Whether cell c holds x (points on its faces included).
    bool contains(const Vec3& x, label c) const { return inside(x, c); }

private:
    bool inside(const Vec3& x, label c) const {
        const PolyMesh& mesh = m_.mesh;
        for (label f : cellFaces_[c]) {
            Vec3 s = m_.geo.faceAreas[f];
            if (mesh.owner[f] != c) s = -s;
            // Points on a face (up to round-off) are inside both cells.
            if (dot(x - m_.geo.faceCentres[f], s) > tol_ * mag(s)) return false;
        }
        return true;
    }
    std::array<int, 3> bin(const Vec3& x) const {
        auto one = [](double v, double lo, double hi, int n) {
            if (hi <= lo) return 0;
            const int i = static_cast<int>((v - lo) / (hi - lo) * n);
            return std::max(0, std::min(n - 1, i));
        };
        return {one(x.x, lo_.x, hi_.x, n_[0]), one(x.y, lo_.y, hi_.y, n_[1]), one(x.z, lo_.z, hi_.z, n_[2])};
    }
    std::size_t index(int i, int j, int k) const { return (static_cast<std::size_t>(k) * n_[1] + j) * n_[0] + i; }

    const MeshData& m_;
    std::vector<std::vector<label>> cellFaces_;
    Vec3 lo_, hi_;
    double tol_ = 0;
    std::array<int, 3> n_{1, 1, 1};
    std::vector<std::vector<label>> bins_;
};

// Squared distance from x to the triangle (a, b, c).
double triDistSqr(const Vec3& x, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = x - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return magSqr(x - a);
    const Vec3 bp = x - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return magSqr(x - b);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return magSqr(x - (a + ab * (d1 / (d1 - d3))));
    const Vec3 cp = x - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return magSqr(x - c);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return magSqr(x - (a + ac * (d2 / (d2 - d6))));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return magSqr(x - (b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))));
    const double den = 1.0 / (va + vb + vc);
    return magSqr(x - (a + ab * (vb * den) + ac * (vc * den)));
}

// Squared distance from x to face f (fan of triangles about its centre).
double faceDistSqr(const MeshData& m, label f, const Vec3& x) {
    const label* v = m.mesh.face(f);
    const label n = m.mesh.faceSize(f);
    const Vec3& c = m.geo.faceCentres[f];
    double best = std::numeric_limits<double>::max();
    for (label k = 0; k < n; ++k)
        best = std::min(best, triDistSqr(x, c, m.mesh.points[v[k]], m.mesh.points[v[(k + 1) % n]]));
    return best;
}

// Boundary values of a source field (one tuple per boundary face): the
// patch value, else the owner cell value (zeroGradient and the like),
// noSlip zero.
std::vector<double> boundaryValues(const MeshData& s, const io::FieldData& f, const std::vector<double>& cells) {
    const int nc = f.nComponents;
    const label nInt = s.mesh.nInternalFaces();
    std::vector<double> out(static_cast<std::size_t>(s.mesh.nBoundaryFaces()) * nc, 0.0);
    for (std::size_t q = 0; q < s.mesh.patches.size(); ++q) {
        const Patch& p = s.mesh.patches[q];
        const io::PatchFieldData& pd = f.patches[q];
        const auto n = static_cast<std::size_t>(p.size);
        std::vector<double> v;
        if (pd.hasValue && pd.type != "empty") v = f.patchValues(q, n);
        for (label i = 0; i < p.size; ++i) {
            const label face = p.start + i;
            for (int k = 0; k < nc; ++k) {
                double x;
                if (!v.empty())
                    x = v[i * nc + k];
                else if (pd.type == "noSlip")
                    x = 0;
                else
                    x = cells[static_cast<std::size_t>(s.mesh.owner[face]) * nc + k];
                out[static_cast<std::size_t>(face - nInt) * nc + k] = x;
            }
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// OpenFOAM v2412 mapFields without -consistent (system/mapFieldsDict):
// meshToMesh0 with its cell addressing walk, the volume fields the target
// has interpolated (patches untouched: patchMap and cuttingPatches must be
// empty), surface and point fields renamed .unmapped, and the Lagrangian
// clouds: each parcel tracked from the centres of the target cells whose
// centres lie in its source cell (ascending) to its position, the first
// track that ends off a face placing it, then its fields copied.

// primitiveMesh::cellCells: per cell its face neighbours, by face.
std::vector<std::vector<label>> cellCellsOf(const PolyMesh& m) {
    std::vector<std::vector<label>> cc(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        cc[static_cast<std::size_t>(m.owner[f])].push_back(m.neighbour[f]);
        cc[static_cast<std::size_t>(m.neighbour[f])].push_back(m.owner[f]);
    }
    return cc;
}

// meshToMesh0::cellAddresses: the walk to the nearest source centre from
// the previous point's cell, then the cell (or a neighbour, or one of
// theirs) whose tets contain the point; the octree search is the one cell
// that contains it (refused when several do).
std::vector<label> cellAddresses2412(const MeshData& S, const lagrangian::TrackMesh& tm,
                                     const std::vector<std::vector<label>>& cc, const std::vector<Vec3>& points) {
    const label nCells = S.mesh.nCells;
    std::vector<char> boundaryCell(static_cast<std::size_t>(nCells), 0);
    for (label f = S.mesh.nInternalFaces(); f < S.mesh.nFaces(); ++f)
        boundaryCell[static_cast<std::size_t>(S.mesh.owner[f])] = 1;
    auto findInside = [&](const Vec3& p) {
        label found = -1;
        for (label c = 0; c < nCells; ++c)
            if (tm.insideCellTets(c, p)) {
                if (found >= 0)
                    io::refuse("mapFields", "a target point inside several source cells (OpenFOAM's octree picks one)");
                found = c;
            }
        return found;
    };
    const auto& C = S.geo.cellCentres;
    auto distSqr = [](const Vec3& a, const Vec3& b) {
        const double x = double(a.x) - double(b.x), y = double(a.y) - double(b.y), z = double(a.z) - double(b.z);
        return x * x + y * y + z * z;
    };
    std::vector<label> out(points.size(), -1);
    label cur = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vec3& p = points[i];
        double d = distSqr(p, C[static_cast<std::size_t>(cur)]);
        bool closer;
        do {
            closer = false;
            for (label n : cc[static_cast<std::size_t>(cur)]) {
                const double dn = distSqr(p, C[static_cast<std::size_t>(n)]);
                if (dn < (1 - 1e-15) * d) {
                    cur = n;
                    d = dn;
                    closer = true;
                }
            }
        } while (closer);
        if (tm.insideCellTets(cur, p)) {
            out[i] = cur;
            continue;
        }
        if (boundaryCell[static_cast<std::size_t>(cur)]) {
            out[i] = findInside(p);
            if (out[i] >= 0) cur = out[i];
            continue;
        }
        bool found = false;
        for (label n : cc[static_cast<std::size_t>(cur)])
            if (tm.insideCellTets(n, p)) {
                out[i] = n;
                found = true;
                break;
            }
        if (!found)
            for (label n : cc[static_cast<std::size_t>(cur)]) {
                for (label nn : cc[static_cast<std::size_t>(n)])
                    if (tm.insideCellTets(nn, p)) {
                        out[i] = nn;
                        found = true;
                        break;
                    }
                if (found) break;
            }
        if (!found) {
            out[i] = findInside(p);
            if (out[i] >= 0) cur = out[i];
        }
    }
    return out;
}

// A parsed list item: numbers (a label, scalar or tensor) or, for a
// FieldField, a list of such items.
struct ListItem {
    std::vector<double> v;
    std::vector<ListItem> sub;
};

// Parses an OpenFOAM ASCII list (N(..), N{..}, "N\n(..)") of items of
// `width` numbers; nested: a list of such lists.
std::vector<ListItem> parseFoamList(const std::vector<std::string>& tok, std::size_t& i, int width, bool nested) {
    const std::size_t n = static_cast<std::size_t>(std::stoll(tok.at(i++)));
    std::vector<ListItem> out;
    auto item = [&]() {
        ListItem it;
        if (nested) {
            it.sub = parseFoamList(tok, i, width, false);
            return it;
        }
        if (width > 1 || tok.at(i) == "(") {
            if (tok.at(i++) != "(") throw std::runtime_error("bad list item");
            for (int k = 0; k < width; ++k) it.v.push_back(lagrangian::readOfScalar(tok.at(i++)));
            if (tok.at(i++) != ")") throw std::runtime_error("bad list item");
        } else {
            it.v.push_back(lagrangian::readOfScalar(tok.at(i++)));
        }
        return it;
    };
    if (tok.at(i) == "{") {
        ++i;
        const ListItem one = item();
        if (tok.at(i++) != "}") throw std::runtime_error("bad uniform list");
        out.assign(n, one);
        return out;
    }
    if (tok.at(i++) != "(") throw std::runtime_error("bad list");
    for (std::size_t k = 0; k < n; ++k) out.push_back(item());
    if (tok.at(i++) != ")") throw std::runtime_error("bad list end");
    return out;
}

std::string itemText(const ListItem& it, bool label, int prec) {
    auto num = [&](double x) {
        return label ? std::to_string(static_cast<long long>(x)) : lagrangian::cloudNumber(x, prec);
    };
    if (it.v.size() == 1) return num(it.v[0]);
    std::string s = "(";
    for (std::size_t k = 0; k < it.v.size(); ++k) s += (k ? " " : "") + num(it.v[k]);
    return s + ")";
}

// UList::writeList of contiguous items: "N{x}" when two or more are equal,
// up to 10 on one line, else one per line (the long form starts with a new
// line when nested in another list).
std::string innerListText(const std::vector<ListItem>& items, bool label, int prec) {
    std::vector<std::string> t;
    for (const ListItem& it : items) t.push_back(itemText(it, label, prec));
    bool uniform = t.size() > 1;
    for (const auto& x : t) uniform = uniform && x == t[0];
    if (uniform) return std::to_string(t.size()) + "{" + t[0] + "}";
    if (t.size() <= 10) {
        std::string s = std::to_string(t.size()) + "(";
        for (std::size_t k = 0; k < t.size(); ++k) s += (k ? " " : "") + t[k];
        return s + ")";
    }
    std::string s = "\n" + std::to_string(t.size()) + "\n(\n";
    for (const auto& x : t) s += x + "\n";
    return s + ")";
}

int componentsOfClass(const std::string& type) {
    if (type == "label" || type == "scalar") return 1;
    if (type == "vector") return 3;
    if (type == "sphericalTensor") return 1;
    if (type == "symmTensor") return 6;
    if (type == "tensor") return 9;
    return 0;
}

// Classes of the files of a directory (name -> class).
std::map<std::string, std::string> classesIn(const fs::path& dir) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        const std::string name = e.path().filename().string();
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) continue;
        const std::string cls = fileClass(e.path());
        if (!cls.empty()) out[name] = cls;
    }
    return out;
}

std::string quotedPath(const fs::path& p) {
    std::string s = p.lexically_normal().string();
    while (s.size() > 1 && s.back() == '/') s.pop_back();
    return "\"" + s + "\"";
}

// system/mapFieldsDict of the target: patchMap (target patch, source patch)
// pairs and the cuttingPatches list.
void readMapFieldsDict(const fs::path& tgt, std::vector<std::pair<std::string, std::string>>& patchMap,
                       std::vector<std::string>& cuttingPatches) {
    const io::Dictionary mfd = io::readDictionary((tgt / "system" / "mapFieldsDict").string());
    for (const char* key : {"patchMap", "cuttingPatches"}) {
        const io::Entry* e = mfd.findEntry(key, false, false);
        if (!e) throw std::runtime_error(std::string("system/mapFieldsDict: keyword ") + key + " is undefined");
        if (!e->isStream()) throw std::runtime_error(std::string("system/mapFieldsDict: ") + key + " is not a list");
        std::vector<std::string> words;
        for (const io::Token& t : e->stream())
            if (!t.isPunct('(') && !t.isPunct(')') && !(t.isLabel() && t.text == "0")) {
                if (!t.isStringOrWord())
                    throw std::runtime_error(std::string("system/mapFieldsDict: ") + key + ": expected words");
                words.push_back(t.text);
            }
        if (std::string(key) == "cuttingPatches") {
            for (const std::string& w : words)
                if (std::find(cuttingPatches.begin(), cuttingPatches.end(), w) == cuttingPatches.end())
                    cuttingPatches.push_back(w);
            continue;
        }
        if (words.size() % 2) throw std::runtime_error("system/mapFieldsDict: patchMap needs (target source) pairs");
        // A HashTable<word>: a repeated target patch keeps its last source.
        for (std::size_t i = 0; i < words.size(); i += 2) {
            bool replaced = false;
            for (auto& [t, s] : patchMap)
                if (t == words[i]) {
                    s = words[i + 1];
                    replaced = true;
                }
            if (!replaced) patchMap.emplace_back(words[i], words[i + 1]);
        }
    }
}

int mapSubMesh2412(const std::string& caseDir, const std::string& source, const std::string& sourceTime,
                   const std::string& method, bool methodGiven) {
    if (method != "interpolate" && method != "mapNearest")
        io::refuse("mapFields", "-mapMethod " + method + " without -consistent");
    const fs::path cwd = fs::current_path();
    const fs::path target = fs::absolute(fs::path(caseDir)).lexically_normal();
    fs::path tgt = target;
    if (tgt.filename().empty()) tgt = tgt.parent_path();
    // The source: relative to the working directory, as OpenFOAM's argList.
    fs::path srcAbs = fs::absolute(fs::path(source)).lexically_normal();
    if (srcAbs.filename().empty()) srcAbs = srcAbs.parent_path();
    std::cout << "Source: " << quotedPath(srcAbs.parent_path()) << " \"" << srcAbs.filename().string() << "\"\n";
    std::cout << "Target: " << quotedPath(tgt.parent_path()) << " \"" << tgt.filename().string() << "\"\n";
    if (methodGiven) std::cout << "Mapping method: " << method << "\n";
    const std::string src = srcAbs.string();
    const io::ControlDict srcControl = io::readControlDict(src);
    const io::ControlDict tgtControl = io::readControlDict(tgt.string());
    // Each Time prints its switch overrides.
    std::cout << "\nCreate databases as time\n";
    printOptimisationSwitches(srcControl, "mapFields");
    printOptimisationSwitches(tgtControl, "mapFields");
    std::cout << "\n";

    // system/mapFieldsDict: patchMap (target patch, source patch) pairs;
    // cuttingPatches must be empty.
    std::vector<std::pair<std::string, std::string>> patchMap;
    std::vector<std::string> cuttingPatches;
    readMapFieldsDict(tgt, patchMap, cuttingPatches);
    if (!cuttingPatches.empty()) io::refuse("mapFields", "mapFieldsDict cuttingPatches entries (not ported yet)");

    std::string sTime;
    if (sourceTime.empty()) {
        sTime = io::startTimeDir(src, srcControl).name;
    } else if (sourceTime == "latestTime") {
        const auto all = io::listTimes(src);
        if (all.empty()) throw std::runtime_error(src + ": no time directories");
        sTime = all.back().name;
    } else {
        const double v = std::stod(sourceTime);
        for (const auto& t : io::listTimes(src))
            if (std::abs(t.value - v) <= 1e-12 * std::max(1.0, std::abs(v))) sTime = t.name;
        if (sTime.empty()) throw std::runtime_error(src + ": no time " + sourceTime);
    }
    const std::string tTime = io::startTimeDir(tgt.string(), tgtControl).name;
    std::cout << "Source time: " << sTime << "\nTarget time: " << tTime << "\nCreate meshes\n\n";
    for (const fs::path& d : {fs::path(src), tgt})
        for (const auto& t : io::listTimes(d.string()))
            if (fs::exists(d / t.name / "polyMesh")) io::refuse("mapFields", "a mesh in a time directory");
    const MeshData S = readMesh(src);
    const MeshData T = readMesh(tgt.string());
    std::cout << "Source mesh size: " << S.mesh.nCells << "\tTarget mesh size: " << T.mesh.nCells << "\n\n";
    std::cout << "\nMapping fields for time " << sTime << "\n\n";

    const lagrangian::TrackMesh sTrack(S.mesh, S.geo);
    const lagrangian::TrackMesh tTrack(T.mesh, T.geo);
    const auto scc = cellCellsOf(S.mesh);
    const std::vector<Vec3> tCentres(T.geo.cellCentres.begin(), T.geo.cellCentres.end());
    const std::vector<label> cellAddr = cellAddresses2412(S, sTrack, scc, tCentres);

    // Inverse-distance weights (calculateInverseDistanceWeights).
    std::vector<std::vector<double>> weights(static_cast<std::size_t>(T.mesh.nCells));
    if (method == "interpolate")
        for (label c = 0; c < T.mesh.nCells; ++c) {
            const label s = cellAddr[static_cast<std::size_t>(c)];
            if (s < 0) continue;
            const Vec3& x = T.geo.cellCentres[c];
            const auto& nb = scc[static_cast<std::size_t>(s)];
            const double m = mag(x - S.geo.cellCentres[s]);
            if (m < 1e-5 || nb.empty()) {
                weights[static_cast<std::size_t>(c)] = {1.0};
                continue;
            }
            std::vector<double> w{1.0 / m};
            double sum = w[0];
            for (label n : nb) {
                const double nm = mag(x - S.geo.cellCentres[n]);
                if (nm < 1e-5)
                    io::refuse("mapFields",
                               "a target cell centre on a neighbouring source cell's centre (OpenFOAM "
                               "stores that weight under the wrong cell)");
                w.push_back(1.0 / nm);
                sum += w.back();
            }
            for (double& v : w) v /= sum;
            weights[static_cast<std::size_t>(c)] = std::move(w);
        }

    // patchMap: each face of the target patch takes the value of the
    // source patch face nearest its centre (meshToMesh0: treeDataFace
    // findNearest, the distance to the face's triangles about its centre).
    struct MappedPatch {
        std::size_t target, source;
        std::vector<label> face;  // source patch face of each target face
    };
    std::vector<MappedPatch> mapped;
    for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
        const Patch& tp = T.mesh.patches[q];
        std::string from;
        for (const auto& [t, s] : patchMap)
            if (t == tp.name) from = s;
        if (from.empty()) continue;
        std::size_t r = S.mesh.patches.size();
        for (std::size_t i = 0; i < S.mesh.patches.size(); ++i)
            if (S.mesh.patches[i].name == from) r = i;
        if (r == S.mesh.patches.size()) continue;  // (OpenFOAM leaves it too)
        const Patch& sp = S.mesh.patches[r];
        if (sp.size == 0) io::refuse("mapFields", "patchMap source patch " + from + " has no faces");
        MappedPatch mp{q, r, std::vector<label>(static_cast<std::size_t>(tp.size), -1)};
        auto faceDistSqr = [&](label f, const Vec3& x) {
            const label b = S.mesh.faceOffsets[f], e = S.mesh.faceOffsets[f + 1];
            const auto& P = S.mesh.points;
            const auto* fv = S.mesh.faceVertices.data();
            double best = std::numeric_limits<double>::max();
            auto consider = [&](const Vec3& a, const Vec3& bb, const Vec3& c) {
                const Vec3 n = trigeom::triNearest(a, bb, c, x);
                const double dx = double(n.x) - double(x.x), dy = double(n.y) - double(x.y),
                             dz = double(n.z) - double(x.z);
                best = std::min(best, dx * dx + dy * dy + dz * dz);
            };
            if (e - b == 3) {
                consider(P[fv[b]], P[fv[b + 1]], P[fv[b + 2]]);
            } else {
                const Vec3& ctr = S.geo.faceCentres[f];
                for (label i = b; i < e; ++i) consider(P[fv[i]], P[fv[i + 1 < e ? i + 1 : b]], ctr);
            }
            return best;
        };
        for (label i = 0; i < tp.size; ++i) {
            const Vec3& x = T.geo.faceCentres[tp.start + i];
            double best = std::numeric_limits<double>::max(), second = best;
            label at = -1;
            for (label j = 0; j < sp.size; ++j) {
                const double d = faceDistSqr(sp.start + j, x);
                if (d < best) {
                    second = best;
                    best = d;
                    at = j;
                } else if (d < second) {
                    second = d;
                }
            }
            // Two faces equally near: the octree's visiting order picks one.
            const double scale = std::max(1e-300, double(mag(S.geo.faceAreas[sp.start + at])));
            if (second - best <= 1e-12 * scale)
                io::refuse("mapFields", "a " + tp.name + " face centre equally near two " + from +
                                            " faces (OpenFOAM's octree picks one)");
            mp.face[static_cast<std::size_t>(i)] = at;
        }
        mapped.push_back(std::move(mp));
    }

    const io::WriteOptions opts = tgtControl.writeOptions();
    const fs::path sdir = fs::path(src) / sTime, tdir = tgt / tTime;
    const auto sClasses = classesIn(sdir);
    const auto tClasses = classesIn(tdir);
    for (const char* type : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
        const std::string cls = std::string("vol") + type + "Field";
        for (const auto& [name, c] : sClasses) {
            if (c != cls) continue;
            const auto it = tClasses.find(name);
            if (it == tClasses.end() || it->second != cls) continue;
            std::cout << "    interpolating " << name << "\n";
            const io::FieldData sf = io::readField((sdir / name).string(), &S.extras.patches, &S.sizes, S.mesh.nCells);
            io::FieldData tf = io::readField((tdir / name).string(), &T.extras.patches, &T.sizes, T.mesh.nCells);
            const int nc = sf.nComponents;
            const auto sc = sf.internalValues(static_cast<std::size_t>(S.mesh.nCells));
            std::vector<double> cells = tf.internalValues(static_cast<std::size_t>(T.mesh.nCells));
            // The patches as reading the target field left them.
            tf.internal = cells;
            rewritePatchesAsRead(tf, cells, nc, T.mesh, opts, (tdir / name).string(), "mapFields", name);
            for (label c = 0; c < T.mesh.nCells; ++c) {
                const label s = cellAddr[static_cast<std::size_t>(c)];
                if (s < 0) continue;
                for (int k = 0; k < nc; ++k) {
                    double v = sc[static_cast<std::size_t>(s) * nc + k];
                    if (method == "interpolate") {
                        const auto& w = weights[static_cast<std::size_t>(c)];
                        v = v * w[0];
                        for (std::size_t n = 1; n < w.size(); ++n)
                            v += sc[static_cast<std::size_t>(scc[static_cast<std::size_t>(s)][n - 1]) * nc + k] * w[n];
                    }
                    cells[static_cast<std::size_t>(c) * nc + k] = v;
                }
            }
            tf.internal = std::move(cells);
            tf.internalUniform = false;
            for (const MappedPatch& mp : mapped) {
                const Patch& sp = S.mesh.patches[mp.source];
                io::PatchFieldData& pd = tf.patches[mp.target];
                // The source patch field's values: its value entry, or the
                // face cells' for zeroGradient.
                const io::PatchFieldData& spd = sf.patches[mp.source];
                std::vector<double> sv = sf.patchValues(mp.source, static_cast<std::size_t>(sp.size));
                if (sv.empty()) {
                    if (spd.type != "zeroGradient")
                        io::refuse("mapFields", "patchMap from a " + spd.type + " patch with no value (" + name + ")");
                    for (label j = 0; j < sp.size; ++j)
                        for (int k = 0; k < nc; ++k)
                            sv.push_back(sc[static_cast<std::size_t>(S.mesh.owner[sp.start + j]) * nc + k]);
                }
                // A target patch that writes no value keeps what it writes.
                if (!pd.hasValue) continue;
                if (pd.valueInPlace) io::refuse("mapFields", "patchMap onto a " + pd.type + " patch (" + name + ")");
                std::vector<double> tv;
                for (label f : mp.face)
                    for (int k = 0; k < nc; ++k) tv.push_back(sv[static_cast<std::size_t>(f) * nc + k]);
                bool uniform = true;
                for (std::size_t j = nc; j < tv.size(); ++j)
                    if (tv[j] != tv[j % nc]) uniform = false;
                if (uniform && !tv.empty()) tv.resize(static_cast<std::size_t>(nc));
                pd.valueUniform = uniform && !tv.empty();
                pd.value = std::move(tv);
            }
            io::writeField((tdir / name).string(), tf, tTime, opts);
        }
    }
    // Surface and point fields of the target: renamed <name>.unmapped.
    for (const auto& [name, c] : tClasses)
        if ((c.rfind("surface", 0) == 0 || c.rfind("point", 0) == 0) && c.size() > 5 &&
            c.compare(c.size() - 5, 5, "Field") == 0) {
            if (fs::exists(tdir / (name + ".unmapped"))) io::refuse("mapFields", "an existing " + name + ".unmapped");
            fs::rename(tdir / name, tdir / (name + ".unmapped"));
        }

    // Lagrangian clouds.
    const fs::path lagDir = sdir / "lagrangian";
    std::vector<std::string> clouds;
    std::error_code ec;
    if (fs::is_directory(lagDir, ec))
        for (const auto& e : fs::directory_iterator(lagDir, ec))
            if (e.is_directory(ec)) clouds.push_back(e.path().filename().string());
    if (clouds.size() > 1) io::refuse("mapFields", "several clouds (OpenFOAM takes them in directory order)");
    if (!clouds.empty()) {
        // invertOneToMany: per source cell its target cells, ascending.
        std::vector<std::vector<label>> sourceToTargets(static_cast<std::size_t>(S.mesh.nCells));
        for (label c = 0; c < T.mesh.nCells; ++c)
            if (cellAddr[static_cast<std::size_t>(c)] >= 0)
                sourceToTargets[static_cast<std::size_t>(cellAddr[static_cast<std::size_t>(c)])].push_back(c);
        const lagrangian::TrackMeshView sv = sTrack.hostView();
        const lagrangian::TrackMeshView tv = tTrack.hostView();
        for (const std::string& cloud : clouds) {
            const fs::path cdir = lagDir / cloud;
            const auto objs = classesIn(cdir);
            if (!objs.count("coordinates")) {
                if (objs.count("positions")) io::refuse("mapFields", "a cloud with positions only (no coordinates)");
                continue;
            }
            std::cout << "\n    processing cloud \"" << cloud << "\"\n";
            if (srcControl.writeOptions().binary) io::refuse("mapFields", "a binary source cloud");
            const auto tok = lagrangian::cloudListTokens((cdir / "coordinates").string());
            std::size_t i = 0;
            const std::size_t n = static_cast<std::size_t>(std::stoll(tok.at(i++)));
            if (n > 0 && tok.at(i++) != "(") throw std::runtime_error("coordinates: bad list");
            std::vector<lagrangian::TrackState> parcels(n);
            for (std::size_t k = 0; k < n; ++k) {
                lagrangian::TrackState& st = parcels[k];
                if (tok.at(i++) != "(") throw std::runtime_error("coordinates: bad entry");
                const double a = lagrangian::readOfScalar(tok.at(i++)), b = lagrangian::readOfScalar(tok.at(i++));
                const double c = lagrangian::readOfScalar(tok.at(i++)), d = lagrangian::readOfScalar(tok.at(i++));
                st.y = lagrangian::Bary{static_cast<scalar>(a), static_cast<scalar>(b), static_cast<scalar>(c),
                                        static_cast<scalar>(d)};
                if (tok.at(i++) != ")") throw std::runtime_error("coordinates: bad entry");
                st.cell = static_cast<label>(std::stoll(tok.at(i++)));
                st.tetFace = static_cast<label>(std::stoll(tok.at(i++)));
                st.tetPt = static_cast<label>(std::stoll(tok.at(i++)));
            }
            std::cout << "    read " << n << " parcels from source mesh.\n";
            std::vector<label> add;
            std::vector<lagrangian::TrackState> placed;
            for (std::size_t k = 0; k < n; ++k) {
                const lagrangian::TrackState& sp = parcels[k];
                bool found = false;
                if (sp.cell >= 0) {
                    const Vec3 pos = lagrangian::position(sv, sp);
                    for (label t : sourceToTargets[static_cast<std::size_t>(sp.cell)]) {
                        lagrangian::TrackState s;
                        s.y = lagrangian::Bary{1, 0, 0, 0};
                        s.cell = t;
                        s.tetFace = tTrack.cellFaces()[static_cast<std::size_t>(
                            tTrack.cellOffsets()[static_cast<std::size_t>(t)])];
                        s.tetPt = 1;
                        s.face = -1;
                        bool ok = true;
                        lagrangian::track(tv, s, pos - lagrangian::position(tv, s), 0, ok);
                        if (!ok) io::refuse("mapFields", "a parcel track that fails in the target mesh");
                        if (!lagrangian::onFace(s)) {
                            found = true;
                            add.push_back(static_cast<label>(k));
                            placed.push_back(s);
                            break;
                        }
                    }
                }
                if (!found)
                    io::refuse("mapFields",
                               "a parcel not found from its source cell's target cells (OpenFOAM's "
                               "further mesh search is not ported)");
            }
            std::cout << "    after meshToMesh0 addressing found " << placed.size() << " parcels in target mesh.\n";
            std::cout << "    after additional mesh searching found " << placed.size() << " parcels in target mesh.\n";
            if (add.empty()) continue;
            const fs::path out = tdir / "lagrangian" / cloud;
            if (fs::exists(out)) io::refuse("mapFields", "an existing target cloud directory " + out.string());
            fs::create_directories(out);
            const std::string loc = tTime + "/lagrangian/" + cloud;
            const int prec = tgtControl.writePrecision;
            io::WriteOptions ascii = opts;
            ascii.binary = false;
            ascii.compress = false;
            if (opts.binary || opts.compress) io::refuse("mapFields", "a binary or compressed target cloud");
            // IOList layout: a long list after a blank line, a short or
            // uniform one on the line.
            auto ioList = [&](const std::string& body) {
                if (!body.empty() && body[0] == '\n') return body + "\n";
                return body;
            };
            {
                std::string text = io::fileHeader("Cloud<passiveParticle>", loc, "coordinates", ascii);
                // (IOPosition: no blank line before the size)
                std::string body = std::to_string(placed.size()) + "\n(\n";
                for (const auto& st : placed)
                    body += "(" + lagrangian::cloudNumber(st.y.a, prec) + " " + lagrangian::cloudNumber(st.y.b, prec) +
                            " " + lagrangian::cloudNumber(st.y.c, prec) + " " + lagrangian::cloudNumber(st.y.d, prec) +
                            ") " + std::to_string(st.cell) + " " + std::to_string(st.tetFace) + " " +
                            std::to_string(st.tetPt) + "\n";
                body += ")\n";
                text += body + io::fileFooter();
                io::writeFileContents((out / "coordinates").string(), text, false);
            }
            for (const char* type : {"label", "scalar", "vector", "sphericalTensor", "symmTensor", "tensor"}) {
                const int width = componentsOfClass(type);
                for (const char* kind : {"Field", "FieldField"}) {
                    const std::string cls = std::string(type) + (std::string(kind) == "Field" ? "Field" : "FieldField");
                    for (const auto& [name, c] : objs) {
                        if (c == std::string(type) + "FieldCompactIOField")
                            io::refuse("mapFields", "the compact cloud field " + name);
                        if (c != cls) continue;
                        std::cout << "    mapping lagrangian " << kind << " " << name << "\n";
                        const auto ft = lagrangian::cloudListTokens((cdir / name).string());
                        std::size_t j = 0;
                        const auto items = parseFoamList(ft, j, width, std::string(kind) == "FieldField");
                        std::vector<ListItem> sel;
                        if (!items.empty())
                            for (label k : add) sel.push_back(items.at(static_cast<std::size_t>(k)));
                        const bool isLabel = std::string(type) == "label";
                        std::string body;
                        if (std::string(kind) == "Field") {
                            body = innerListText(sel, isLabel, prec);
                        } else {
                            body = "\n" + std::to_string(sel.size()) + "\n(\n";
                            // A nested long list ends with its own new line.
                            for (const ListItem& it : sel) {
                                const std::string inner = innerListText(it.sub, isLabel, prec);
                                body += inner + (inner[0] == '\n' ? "\n\n" : "\n");
                            }
                            body += ")";
                        }
                        std::string text = io::fileHeader(cls, loc, name, ascii);
                        text += ioList(body) + io::fileFooter();
                        io::writeFileContents((out / name).string(), text, false);
                    }
                }
            }
        }
    }
    (void)cwd;
    std::cout << "\nEnd\n\n";
    return 0;
}

struct Args {
    std::string caseDir = ".", source, sourceTime, method = "interpolate";
    // -sourceRegion / -targetRegion ("" = the default region).
    std::string sourceRegion, targetRegion;
    bool consistent = false;
    // -subtract (v2412): target -= mapped source.
    bool subtract = false;
    bool methodGiven = false;
};

}  // namespace

int runMapFields(const std::vector<std::string>& argv) {
    Args a;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                a.caseDir = value();
            else if (s == "-consistent")
                a.consistent = true;
            else if (s == "-mapMethod") {
                a.method = value();
                a.methodGiven = true;
            } else if (s == "-sourceTime")
                a.sourceTime = value();
            else if (s == "-sourceRegion")
                a.sourceRegion = value();
            else if (s == "-targetRegion")
                a.targetRegion = value();
            else if (s == "-subtract" && !io::foundationDialect() && io::esiVersion() >= 2412)
                a.subtract = true;
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mapFields <source case> -consistent [-case <dir>]\n"
                             "                       [-sourceTime <time|latestTime>]\n"
                             "                       [-mapMethod interpolate|mapNearest|cellPointInterpolate]\n"
                             "Map the volume fields of the source case's time onto the target case's start\n"
                             "time (same geometry and patch names, any mesh).\n";
                return 0;
            } else if (s == "-subtract" || s == "-parallelSource" || s == "-parallelTarget" ||
                       s == "-sourceDecomposeParDict" || s == "-targetDecomposeParDict") {
                io::refuse("mapFields", s + " is not supported yet");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela mapFields -help)");
            } else if (a.source.empty()) {
                a.source = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (a.source.empty()) throw std::runtime_error("vela mapFields: no source case given (vela mapFields -help)");
        if (a.method != "interpolate" && a.method != "mapNearest" && a.method != "cellPointInterpolate")
            throw std::runtime_error("Unknown mapMethod " + a.method +
                                     ". Valid options are: mapNearest, interpolate and cellPointInterpolate");
        // A relative source case: relative to the target case in OpenFOAM
        // v1912; v2412 and OpenFOAM 13 make it absolute from the working
        // directory (argList: casePath.path().toAbsolute(); fileName::toAbsolute).
        fs::path src(a.source);
        if (src.is_relative() && !io::foundationDialect() && io::esiVersion() < 2412)
            src = fs::path(a.caseDir) / src;
        else
            src = fs::absolute(src).lexically_normal();
        const bool regions = !a.sourceRegion.empty() || !a.targetRegion.empty();
        if (regions && !a.consistent)
            io::refuse("mapFields", "-sourceRegion/-targetRegion without -consistent");
        if (a.subtract && !a.consistent) io::refuse("mapFields", "-subtract without -consistent");
        if (!a.consistent && !io::foundationDialect() && io::esiVersion() >= 2412)
            return mapSubMesh2412(a.caseDir, a.source, a.sourceTime, a.method, a.methodGiven);
        // v1912 without -consistent (meshToMesh0 with system/mapFieldsDict):
        // cells as with -consistent; only the patchMap patches take the
        // nearest source patch face values, cuttingPatches the source cell
        // value (mapNearest) or the cellPoint interpolation (interpolate,
        // cellPointInterpolate) at the face centre; other patches are
        // untouched and only fields the target already has are mapped.
        const bool subMesh = !a.consistent;
        if (subMesh && io::foundationDialect()) {
            io::refuse("mapFields",
                       "mapping without -consistent (system/mapFieldsDict patchMap and cuttingPatches) in "
                       "OpenFOAM Foundation cases is not supported yet; pass -consistent when the source and "
                       "target have the same patches");
        }
        const bool esiLog = !io::foundationDialect();
        std::vector<std::pair<std::string, std::string>> patchMap;
        std::vector<std::string> cuttingPatches;
        if (subMesh) readMapFieldsDict(fs::absolute(fs::path(a.caseDir)).lexically_normal(), patchMap, cuttingPatches);

        const io::ControlDict srcControl = io::readControlDict(src.string());
        const io::ControlDict tgtControl = io::readControlDict(a.caseDir);
        std::string sTime;
        if (a.sourceTime.empty()) {
            sTime = io::startTimeDir(src.string(), srcControl).name;
        } else if (a.sourceTime == "latestTime") {
            const auto all = io::listTimes(src.string());
            if (all.empty()) throw std::runtime_error(src.string() + ": no time directories");
            sTime = all.back().name;
        } else {
            const double v = std::stod(a.sourceTime);
            for (const auto& t : io::listTimes(src.string()))
                if (std::abs(t.value - v) <= 1e-12 * std::max(1.0, std::abs(v))) sTime = t.name;
            if (sTime.empty()) throw std::runtime_error(src.string() + ": no time " + a.sourceTime);
        }
        // OpenFOAM's target time is startTime itself (startFrom startTime),
        // whether or not its directory exists; target fields are looked
        // up there or in the latest earlier time that has them.
        const std::string tTime = tgtControl.startFrom == "startTime" ? io::timeName(tgtControl.startTime, tgtControl)
                                                                      : io::startTimeDir(a.caseDir, tgtControl).name;
        const double tValue = std::stod(tTime);
        // <time>/<region>/<name> with a region.
        const auto inRegion = [](const std::string& region, const std::string& name) {
            return region.empty() ? fs::path(name) : fs::path(region) / name;
        };
        auto targetField = [&](const std::string& name) -> fs::path {
            const fs::path here = fs::path(a.caseDir) / tTime / inRegion(a.targetRegion, name);
            if (io::fileExists(here.string()) || io::fileExists(here.string() + ".gz")) return here;
            const auto times = io::listTimes(a.caseDir);
            for (auto t = times.rbegin(); t != times.rend(); ++t) {
                if (t->value > tValue + 1e-12 * std::max(1.0, std::abs(tValue))) continue;
                const fs::path f = fs::path(a.caseDir) / t->name / inRegion(a.targetRegion, name);
                if (io::fileExists(f.string()) || io::fileExists(f.string() + ".gz")) return f;
            }
            return {};
        };
        if (esiLog) {
            // OpenFOAM.com: root and case of each, each Time's switch
            // overrides, the mapping method when given.
            fs::path tgt = fs::absolute(fs::path(a.caseDir)).lexically_normal();
            if (tgt.filename().empty()) tgt = tgt.parent_path();
            // (fileName::toAbsolute: the working directory prepended, cleaned.)
            fs::path s0 = fs::absolute(src).lexically_normal();
            if (s0.filename().empty()) s0 = s0.parent_path();
            // v2412 names the regions on the same line, v1912 on their own.
            const bool v24 = io::esiVersion() >= 2412;
            std::cout << "Source: " << quotedPath(s0.parent_path()) << " \"" << s0.filename().string() << "\""
                      << (a.sourceRegion.empty() || !v24 ? "" : " (region " + a.sourceRegion + ")") << "\n";
            if (!a.sourceRegion.empty() && !v24) std::cout << "Source region: " << a.sourceRegion << "\n";
            std::cout << "Target: " << quotedPath(tgt.parent_path()) << " \"" << tgt.filename().string() << "\""
                      << (a.targetRegion.empty() || !v24 ? "" : " (region " + a.targetRegion + ")") << "\n";
            if (!a.targetRegion.empty() && !v24) std::cout << "Target region: " << a.targetRegion << "\n";
            if (a.subtract) std::cout << "Subtracting mapped source field from target\n";
            if (a.methodGiven) std::cout << "Mapping method: " << a.method << "\n";
            std::cout << "\nCreate databases as time\n";
            printOptimisationSwitches(srcControl, "mapFields");
            printOptimisationSwitches(tgtControl, "mapFields");
            std::cout << "\nSource time: " << sTime << "\nTarget time: " << tTime << "\nCreate meshes\n\n";
        } else {
            // OpenFOAM 13: quoted roots and cases, times with their unit.
            fs::path tgt = fs::absolute(fs::path(a.caseDir)).lexically_normal();
            if (tgt.filename().empty()) tgt = tgt.parent_path();
            fs::path s0 = fs::absolute(src).lexically_normal();
            if (s0.filename().empty()) s0 = s0.parent_path();
            std::cout << "Source: " << quotedPath(s0.parent_path()) << " \"" << s0.filename().string() << "\"\n";
            if (!a.sourceRegion.empty()) std::cout << "Source region: " << a.sourceRegion << "\n";
            std::cout << "Target: " << quotedPath(tgt.parent_path()) << " \"" << tgt.filename().string() << "\"\n";
            if (!a.targetRegion.empty()) std::cout << "Target region: " << a.targetRegion << "\n";
            std::cout << "\nCreate databases as time\n\nSource time: " << sTime << "s\nTarget time: " << tTime
                      << "s\nCreate meshes\n\n";
        }
        const MeshData S = readMesh(src.string(), a.sourceRegion);
        const MeshData T = readMesh(a.caseDir, a.targetRegion);
        std::cout << "Source mesh size: " << S.mesh.nCells << "\tTarget mesh size: " << T.mesh.nCells << "\n\n";
        std::cout << "\n";
        std::cout << (subMesh ? "Mapping fields for time " : "Consistently creating and mapping fields for time ")
                  << sTime << "\n\n";
        // meshToMesh0: a cutting patch the target lacks is warned about.
        std::vector<bool> cutting(T.mesh.patches.size(), false);
        for (const std::string& c : cuttingPatches) {
            bool found = false;
            for (std::size_t q = 0; q < T.mesh.patches.size(); ++q)
                if (T.mesh.patches[q].name == c) cutting[q] = found = true;
            if (!found)
                std::cerr << "--> FOAM Warning : \n    From function Foam::meshToMesh0::meshToMesh0(...)\n"
                          << "    Cannot find cutting-patch " << c << " in destination mesh\n";
        }

        // Addressing: containing source cell of each target cell centre.
        const CellLocator locate(S);
        std::vector<label> cellOf(static_cast<std::size_t>(T.mesh.nCells));
        for (label c = 0; c < T.mesh.nCells; ++c) cellOf[c] = locate.find(T.geo.cellCentres[c]);
        std::unique_ptr<functionObjects::CellPointInterpolation> cellPoint;
        std::vector<functionObjects::CellPointInterpolation::Weights> cpw;
        const bool anyCutting = std::find(cutting.begin(), cutting.end(), true) != cutting.end();
        if (a.method == "cellPointInterpolate" || (anyCutting && a.method != "mapNearest")) {
            cellPoint = std::make_unique<functionObjects::CellPointInterpolation>(S.mesh);
        }
        if (a.method == "cellPointInterpolate") {
            for (label c = 0; c < T.mesh.nCells; ++c)
                cpw.push_back(cellOf[c] >= 0 ? cellPoint->weights(T.geo.cellCentres[c], cellOf[c])
                                             : functionObjects::CellPointInterpolation::Weights{});
        }
        // Patch addressing: nearest source face of the same-named patch
        // (-consistent) or of the patchMap source patch.
        std::vector<std::vector<label>> faceOf(T.mesh.patches.size());
        std::vector<label> srcPatch(T.mesh.patches.size(), -1);
        // Cutting patches: source cell of each face centre (and its
        // cellPoint weights).
        std::vector<std::vector<label>> cutCell(T.mesh.patches.size());
        std::vector<std::vector<functionObjects::CellPointInterpolation::Weights>> cutW(T.mesh.patches.size());
        for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
            const Patch& tp = T.mesh.patches[q];
            if (subMesh && cutting[q]) {
                // meshToMesh0::cellAddresses: from the previous face's cell
                // (cell 0 first), walk to the face neighbour whose centre is
                // nearer by more than SMALL (relative), until none is; that
                // cell if it holds the point (a point on a face is in both
                // cells: on a face between two equally near centres the
                // walk decides), else a face neighbour, a neighbour's
                // neighbour, then any cell.
                label cur = 0;
                const label nInt = S.mesh.nInternalFaces();
                auto nbrs = [&](label c) {
                    std::vector<label> n;
                    for (label f : locate.faces(c))
                        if (f < nInt) n.push_back(S.mesh.owner[f] == c ? S.mesh.neighbour[f] : S.mesh.owner[f]);
                    return n;
                };
                for (label i = 0; i < tp.size; ++i) {
                    const Vec3& x = T.geo.faceCentres[tp.start + i];
                    double d2 = magSqr(S.geo.cellCentres[cur] - x);
                    for (bool closer = true; closer;) {
                        closer = false;
                        for (label n : nbrs(cur)) {
                            const double dn = magSqr(S.geo.cellCentres[n] - x);
                            if (dn < (1 - 1e-15) * d2) {
                                cur = n;
                                d2 = dn;
                                closer = true;
                            }
                        }
                    }
                    label c = -1;
                    if (locate.contains(x, cur)) c = cur;
                    for (label n : nbrs(cur))
                        if (c < 0 && locate.contains(x, n)) c = n;
                    for (label n : nbrs(cur))
                        for (label m : nbrs(n))
                            if (c < 0 && locate.contains(x, m)) c = m;
                    if (c < 0) c = locate.find(x);
                    cutCell[q].push_back(c);
                    if (cellPoint)
                        cutW[q].push_back(c >= 0 ? cellPoint->weights(x, c)
                                                 : functionObjects::CellPointInterpolation::Weights{});
                }
                continue;
            }
            std::string from = tp.name;
            if (subMesh) {
                from.clear();
                for (const auto& [t, s2] : patchMap)
                    if (t == tp.name) from = s2;
            }
            for (std::size_t r = 0; r < S.mesh.patches.size() && !from.empty(); ++r)
                if (S.mesh.patches[r].name == from) srcPatch[q] = static_cast<label>(r);
            if (srcPatch[q] < 0 || tp.type == "empty") continue;
            if (subMesh && S.mesh.patches[srcPatch[q]].size == 0)
                std::cerr << "--> FOAM Warning : \n    From function void Foam::meshToMesh0::calcAddressing()\n"
                          << "    Source patch " << from << " has no faces. Not performing mapping for it.\n";
            const Patch& sp = S.mesh.patches[srcPatch[q]];
            if (sp.size == 0) continue;
            for (label i = 0; i < tp.size; ++i) {
                const Vec3& x = T.geo.faceCentres[tp.start + i];
                label best = sp.start;
                double bd = std::numeric_limits<double>::max();
                for (label j = 0; j < sp.size; ++j) {
                    const double d = faceDistSqr(S, sp.start + j, x);
                    if (d < bd) {
                        bd = d;
                        best = sp.start + j;
                    }
                }
                faceOf[q].push_back(best);
            }
        }

        const io::WriteOptions opts = tgtControl.writeOptions();
        const fs::path sdir = src / sTime / a.sourceRegion, tdir = fs::path(a.caseDir) / tTime / a.targetRegion;
        const std::string tLocation = a.targetRegion.empty() ? tTime : tTime + "/" + a.targetRegion;
        std::error_code ec;
        fs::create_directories(tdir, ec);
        const label sInt = S.mesh.nInternalFaces();
        const auto srcFields = volFieldsIn(sdir);
        std::vector<std::pair<std::string, std::string>> fieldOrder;
        {
            // MapVolFields per type (scalar, vector, sphericalTensor,
            // symmTensor, tensor), each in IOobjectList order.
            const std::vector<std::string> objects = foamHeadedFiles(sdir);
            for (const char* cls : {"volScalarField", "volVectorField", "volSphericalTensorField", "volSymmTensorField",
                                    "volTensorField"})
                for (const std::string& n : foamClassFieldOrder(objects, srcFields, cls))
                    fieldOrder.emplace_back(n, cls);
        }
        for (const auto& [name, cls] : fieldOrder) {
            if (subMesh && targetField(name).empty()) continue;
            const io::FieldData sf = io::readField((sdir / name).string(), &S.extras.patches, &S.sizes, S.mesh.nCells);
            const int nc = sf.nComponents;
            const auto sc = sf.internalValues(static_cast<std::size_t>(S.mesh.nCells));
            const auto sb = boundaryValues(S, sf, sc);
            const fs::path targetFile = targetField(name);
            const bool haveTarget = !targetFile.empty();
            if (a.subtract && !haveTarget)
                io::refuse("mapFields", "-subtract with no target field " + name);
            io::FieldData tf;
            if (haveTarget) {
                tf = io::readField(targetFile.string(), &T.extras.patches, &T.sizes, T.mesh.nCells);
                if (tf.className != sf.className)
                    throw std::runtime_error(targetFile.string() + ": class " + tf.className + ", source has " +
                                             sf.className);
            } else {
                // A new field with the source's patch types.
                tf.name = sf.name;
                tf.className = sf.className;
                tf.nComponents = nc;
                tf.dimensions = sf.dimensions;
                tf.extra = sf.extra;
                tf.internal.assign(static_cast<std::size_t>(nc), 0.0);
                for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
                    io::PatchFieldData pd;
                    pd.name = T.mesh.patches[q].name;
                    if (srcPatch[q] >= 0) {
                        const auto& sp = sf.patches[srcPatch[q]];
                        pd.type = sp.type;
                        pd.dict = sp.dict;
                        pd.hasValue = sp.hasValue;
                    } else {
                        pd.type = T.mesh.patches[q].type == "empty" ? "empty" : "calculated";
                        pd.dict.setText("type", pd.type);
                        pd.hasValue = pd.type != "empty";
                    }
                    pd.value.assign(static_cast<std::size_t>(nc), 0.0);
                    tf.patches.push_back(std::move(pd));
                }
            }
            std::vector<double> cells = tf.internalValues(static_cast<std::size_t>(T.mesh.nCells));
            // -subtract: the target's values before mapping.
            const std::vector<double> before = a.subtract ? cells : std::vector<double>{};
            std::vector<std::vector<double>> patchBefore;
            if (a.subtract)
                for (std::size_t q = 0; q < T.mesh.patches.size(); ++q)
                    patchBefore.push_back(tf.patches[q].hasValue
                                              ? tf.patchValues(q, static_cast<std::size_t>(T.mesh.patches[q].size))
                                              : std::vector<double>{});
            std::vector<double> pointVals;
            if (cellPoint && (a.method == "cellPointInterpolate" || anyCutting)) {
                // Component by component.
                pointVals.assign(static_cast<std::size_t>(S.mesh.nPoints()) * nc, 0.0);
                std::vector<scalar> cv(static_cast<std::size_t>(S.mesh.nCells)), bv(sb.size() / nc);
                for (int k = 0; k < nc; ++k) {
                    for (std::size_t i = 0; i < cv.size(); ++i) cv[i] = static_cast<scalar>(sc[i * nc + k]);
                    for (std::size_t i = 0; i < bv.size(); ++i) bv[i] = static_cast<scalar>(sb[i * nc + k]);
                    const auto pv = cellPoint->pointValues(cv, bv);
                    for (std::size_t i = 0; i < pv.size(); ++i) pointVals[i * nc + k] = pv[i];
                }
            }
            for (label c = 0; c < T.mesh.nCells; ++c) {
                const label s = cellOf[c];
                if (s < 0) continue;
                const Vec3& x = T.geo.cellCentres[c];
                for (int k = 0; k < nc; ++k) {
                    double v = sc[static_cast<std::size_t>(s) * nc + k];
                    if (a.method == "interpolate") {
                        double d = mag(S.geo.cellCentres[s] - x);
                        // A centre closer than 1e-5 (absolute, in metres) is a direct
                        // hit and takes that cell's value, as v1912.
                        if (d >= 1e-5) {
                            // Normalised weights first, then the weighted sum (OpenFOAM's
                            // order, so uniform fields stay uniform only where it does).
                            std::vector<label> nbrs{s};
                            std::vector<double> w{1 / d};
                            bool exact = false;
                            for (label f : locate.faces(s)) {
                                if (f >= sInt) continue;
                                const label n = S.mesh.owner[f] == s ? S.mesh.neighbour[f] : S.mesh.owner[f];
                                const double dn = mag(S.geo.cellCentres[n] - x);
                                if (dn < 1e-5) {
                                    v = sc[static_cast<std::size_t>(n) * nc + k];
                                    exact = true;
                                    break;
                                }
                                nbrs.push_back(n);
                                w.push_back(1 / dn);
                            }
                            if (!exact) {
                                double sw = 0;
                                for (double wi : w) sw += wi;
                                v = 0;
                                for (std::size_t i = 0; i < w.size(); ++i)
                                    v += (w[i] / sw) * sc[static_cast<std::size_t>(nbrs[i]) * nc + k];
                            }
                        }
                    } else if (a.method == "cellPointInterpolate") {
                        const auto& w = cpw[c];
                        v = w.w[0] * sc[static_cast<std::size_t>(s) * nc + k] +
                            w.w[1] * pointVals[static_cast<std::size_t>(w.p[0]) * nc + k] +
                            w.w[2] * pointVals[static_cast<std::size_t>(w.p[1]) * nc + k] +
                            w.w[3] * pointVals[static_cast<std::size_t>(w.p[2]) * nc + k];
                    }
                    const std::size_t at = static_cast<std::size_t>(c) * nc + k;
                    cells[at] = a.subtract ? before[at] - v : v;
                }
            }
            tf.internal = std::move(cells);
            tf.internalUniform = false;
            for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
                io::PatchFieldData& pd = tf.patches[q];
                if (!cutCell[q].empty() && pd.hasValue) {
                    if (pd.dict.findEntry("refValue", false, false))
                        io::refuse("mapFields", "a cutting patch of a mixed type (" + name + " " + pd.name + ")");
                    std::vector<double> v = tf.patchValues(q, static_cast<std::size_t>(T.mesh.patches[q].size));
                    for (std::size_t i = 0; i < cutCell[q].size(); ++i) {
                        const label c = cutCell[q][i];
                        if (c < 0) continue;
                        for (int k = 0; k < nc; ++k) {
                            double x = sc[static_cast<std::size_t>(c) * nc + k];
                            if (a.method != "mapNearest") {
                                const auto& w = cutW[q][i];
                                x = w.w[0] * x + w.w[1] * pointVals[static_cast<std::size_t>(w.p[0]) * nc + k] +
                                    w.w[2] * pointVals[static_cast<std::size_t>(w.p[1]) * nc + k] +
                                    w.w[3] * pointVals[static_cast<std::size_t>(w.p[2]) * nc + k];
                            }
                            v[i * nc + k] = x;
                        }
                    }
                    pd.value = std::move(v);
                    pd.valueUniform = false;
                    continue;
                }
                if (!pd.hasValue || faceOf[q].empty()) continue;
                pd.value.clear();
                for (label sfc : faceOf[q])
                    for (int k = 0; k < nc; ++k) pd.value.push_back(sb[static_cast<std::size_t>(sfc - sInt) * nc + k]);
                if (a.subtract)
                    for (std::size_t i = 0; i < pd.value.size(); ++i) pd.value[i] = patchBefore[q][i] - pd.value[i];
                pd.valueUniform = false;
            }
            std::cout << "    interpolating " << name << "\n";
            io::writeField((tdir / name).string(), tf, tLocation, opts);
        }
        std::cout << (esiLog ? "\nEnd\n\n" : "\nEnd\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mapFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
