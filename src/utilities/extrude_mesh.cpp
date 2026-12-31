// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrudeMesh`: OpenFOAM v1912's extrudeMesh (system/extrudeMeshDict)
// for `constructFrom patch`, matched black-box:
//  - the faces of the source patches are extruded into nLayers cells each
//    (cell = face * nLayers + layer); the points are the patch points in
//    order of first use, then for each of them its layers 1..nLayers;
//  - internal faces (layer tops and sides between neighbouring patch faces)
//    are in upper-triangular order;
//  - the patches are the source mesh's: the original faces (reversed) go
//    to exposedPatchName, the last layer's faces to the face's own patch,
//    and the side faces of an edge to the patch of the source mesh's other
//    boundary face on that edge.
#include "vela/utilities/extrude_mesh.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "field_files.hpp"
#include "meshed_surface_io.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/block_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// dictionary::startLineNumber / endLineNumber: the first token of the first
// entry, the last token of the last entry.
int extrudeDictStartLine(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) return extrudeDictStartLine(e->dict());
        const io::TokenList& t = e->stream();
        return t.empty() ? -1 : t.front().line;
    }
    return -1;
}
int extrudeDictEndLine(const io::Dictionary& d) {
    const io::Entry* last = nullptr;
    for (const io::Entry* e : d.entries()) last = e;
    if (!last) return -1;
    if (last->isDict()) return extrudeDictEndLine(last->dict());
    const io::TokenList& t = last->stream();
    return t.empty() ? -1 : t.back().line;
}

constexpr const char* kTool = "extrudeMesh";

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }
// Vector::normalise: each component divided by the magnitude.
D3 unit(D3 a) {
    const double m = mag(a);
    return m > 0 ? D3{a.x / m, a.y / m, a.z / m} : a;
}

// edgeMesh OBJ reader (OpenFOAM 13 OBJedgeFormat): the "v" points that an
// "l" line (or a two-vertex "f" line) uses, in file order. '#' lines are
// comments and a trailing backslash joins the next line.
std::vector<D3> readObjEdgePoints(const std::string& text) {
    std::vector<D3> points;
    std::vector<bool> used;
    std::istringstream in(text);
    std::string line;
    auto next = [&](std::string& out) {
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] == '#') continue;
            out = line;
            return true;
        }
        return false;
    };
    std::string l;
    while (next(l)) {
        if (!l.empty() && l.back() == '\\') {
            std::string more;
            if (next(more)) l += more;
        }
        std::istringstream ls(l);
        std::string cmd;
        ls >> cmd;
        if (cmd == "v") {
            std::string a, b, c;
            ls >> a >> b >> c;
            points.push_back(
                {std::strtod(a.c_str(), nullptr), std::strtod(b.c_str(), nullptr), std::strtod(c.c_str(), nullptr)});
            used.push_back(false);
        } else if (cmd == "l" || cmd == "f") {
            std::vector<long> verts;
            std::string tok;
            while (ls >> tok) {
                const long v = std::strtol(tok.c_str(), nullptr, 10);  // "a/b/c": the vertex
                if (v < 1 || v > static_cast<long>(points.size()))
                    io::refuse(kTool, "an OBJ path with relative or out-of-range vertex indices");
                verts.push_back(v - 1);
            }
            if (cmd == "f" && verts.size() != 2) continue;
            for (const long v : verts) used[static_cast<std::size_t>(v)] = true;
        }
    }
    std::vector<D3> kept;
    for (std::size_t i = 0; i < points.size(); ++i)
        if (used[i]) kept.push_back(points[i]);
    return kept;
}

// Area vector of a polygon, as OpenFOAM computes it (triangles about the
// average point; a triangle directly).
// face::areaNormal: a triangle directly, else the sum of the triangles
// (point, next point, centre), each 0.5*((b - a)^(c - a)), the centre the
// point sum divided by the count (OpenFOAM's operations, for its round-off).
D3 areaVector(const std::vector<D3>& p) {
    if (p.size() == 3) return 0.5 * cross(p[1] - p[0], p[2] - p[0]);
    D3 c;
    for (const D3& q : p) c = c + q;
    const double n = static_cast<double>(p.size());
    c = D3{c.x / n, c.y / n, c.z / n};
    D3 a;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const D3& x = p[i];
        a = a + 0.5 * cross(p[(i + 1) % p.size()] - x, c - x);
    }
    return a;
}

// ---- constructFrom surface -------------------------------------------------
// OpenFOAM v1912 builds an extrudedMesh straight from the surface:
//  - points: the surface's points in order of first use (PrimitivePatch),
//    layer by layer (layer k at offset k * nPoints), moved by the model
//    along the point normals (normalised sums of the unit face normals);
//  - faces: per layer the internal edges' side faces then (but for the last
//    layer) the faces between layers; then the open edges' side faces layer
//    by layer, the surface faces reversed (originalPatch) and the last
//    layer's (otherSide); patches sides (wall), originalPatch, otherSide;
//  - owner and neighbour from the cells (owner = lower cell), the faces kept
//    in that (not upper-triangular) order.

struct Vd {
    double x = 0, y = 0, z = 0;
};
Vd add(Vd a, Vd b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vd sub(Vd a, Vd b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Vd mul(double s, Vd a) { return {s * a.x, s * a.y, s * a.z}; }
Vd crossV(Vd a, Vd b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
// Vector::normalise / face::unitNormal: divide by the magnitude, zero below
// ROOTVSMALL.
Vd normalised(Vd a) {
    const double m = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
    if (m < 1e-150) return {};
    return {a.x / m, a.y / m, a.z / m};
}
// face::areaNormal: triangles directly, else the triangles about the
// average point (centre last).
Vd faceAreaNormal(const std::vector<int>& f, const std::vector<Vd>& p) {
    const std::size_t n = f.size();
    if (n == 3) {
        const Vd a = p[static_cast<std::size_t>(f[0])], b = p[static_cast<std::size_t>(f[1])],
                 c = p[static_cast<std::size_t>(f[2])];
        return mul(0.5, crossV(sub(b, a), sub(c, a)));
    }
    Vd centre;
    for (int v : f) centre = add(centre, p[static_cast<std::size_t>(v)]);
    centre = {centre.x / static_cast<double>(n), centre.y / static_cast<double>(n), centre.z / static_cast<double>(n)};
    Vd sum;
    for (std::size_t i = 0; i < n; ++i) {
        const Vd a = p[static_cast<std::size_t>(f[i])], b = p[static_cast<std::size_t>(f[(i + 1) % n])];
        sum = add(sum, mul(0.5, crossV(sub(b, a), sub(centre, a))));
    }
    return sum;
}

// OpenFOAM v2412's vtkUnstructuredReader debug log (its debug switch is on
// by default) for a legacy ASCII file: one "line:N tag:T" per tag, the
// tag's own lines, the counts and the fields read, by type and name.
// Tags or versions the emulation does not cover are refused.
std::string vtkReaderLog2412(const std::string& text) {
    std::size_t pos = 0;
    int line = 1;
    auto getLine = [&]() {
        std::string r;
        while (pos < text.size() && text[pos] != '\n') r += text[pos++];
        if (pos < text.size()) {
            ++pos;
            ++line;
        }
        if (!r.empty() && r.back() == '\r') r.pop_back();
        return r;
    };
    auto word = [&]() {
        while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) {
            if (text[pos] == '\n') ++line;
            ++pos;
        }
        std::string r;
        while (pos < text.size() && !std::isspace(static_cast<unsigned char>(text[pos]))) r += text[pos++];
        return r;
    };
    auto label = [&]() {
        const std::string w = word();
        try {
            return std::stol(w);
        } catch (const std::exception&) {
            io::refuse(kTool, "a VTK file this reader emulation does not follow (\"" + w + "\")");
        }
    };
    auto skip = [&](long n) {
        for (long i = 0; i < n; ++i) word();
    };
    auto quoted = [](const std::string& x) { return "\"" + x + "\""; };
    std::ostringstream os;
    const std::string header = getLine();
    os << "Header   : " << quoted(header) << "\n";
    double version = 2.0;
    {
        std::istringstream hs(header);
        std::vector<std::string> sp;
        for (std::string w; hs >> w;) sp.push_back(w);
        if (sp.size() >= 4 && sp[sp.size() - 2] == "Version") {
            try {
                version = std::stod(sp.back());
                os << "Version  : " << version << "\n";
            } catch (const std::exception&) {
            }
        }
    }
    os << "Title    : " << quoted(getLine()) << "\n";
    const std::string dataType = getLine();
    os << "dataType : " << quoted(dataType) << "\n";
    if (dataType != "ASCII") io::refuse(kTool, "a VTK file that is not ASCII");
    if (version >= 5.0) io::refuse(kTool, "a VTK file of version 5 or later");
    enum Mode { None, Points, Cells, Other };
    Mode mode = None;
    long wanted = -1, nPoints = 0, nFaces = 0, nLines = 0;
    // (registry, type) -> name -> size
    std::map<int, std::map<std::string, std::map<std::string, long>>> fields;
    auto reg = [&]() { return mode == Points ? 1 : mode == Cells ? 0 : 2; };
    auto fieldType = [&](const std::string& t) -> std::string {
        if (t == "float" || t == "double") return "scalarField";
        if (t == "int" || t == "vtkIdType" || t == "unsigned_int" || t == "long" || t == "unsigned_long" ||
            t == "int64")
            return "labelField";
        io::refuse(kTool, "VTK data of type " + t);
    };
    for (;;) {
        const std::string tag = word();
        if (tag.empty()) break;
        if (!std::isalpha(static_cast<unsigned char>(tag[0]))) break;
        os << "line:" << line << " tag:" << tag << "\n";
        if (tag == "DATASET") {
            const std::string g = word();
            os << "geomType : " << g << "\n";
            if (g != "POLYDATA") io::refuse(kTool, "a VTK DATASET " + g);
            mode = Other;
            wanted = -1;
        } else if (tag == "POINTS") {
            nPoints = label();
            os << "Reading " << nPoints << " coordinates\n";
            word();
            skip(3 * nPoints);
        } else if (tag == "POLYGONS" || tag == "LINES") {
            const long n = label(), nNumbers = label();
            os << "Reading " << n << (tag == "LINES" ? " lines" : " faces") << " (single block)\n";
            skip(nNumbers);
            (tag == "LINES" ? nLines : nFaces) += n;
        } else if (tag == "POINT_DATA" || tag == "CELL_DATA") {
            const bool pts = tag == "POINT_DATA";
            mode = pts ? Points : Cells;
            wanted = pts ? nPoints : nFaces + nLines;
            if (label() != wanted) io::refuse(kTool, "a VTK " + tag + " of the wrong size");
        } else if (tag == "SCALARS") {
            std::istringstream ls(getLine());
            std::string name, type;
            ls >> name >> type;
            os << "Reading scalar " << name << " of type " << type << " from lookup table\n";
            if (word() != "LOOKUP_TABLE") io::refuse(kTool, "a VTK SCALARS entry without LOOKUP_TABLE");
            word();
            skip(wanted);
            fields[reg()][fieldType(type)][name] = wanted;
        } else if (tag == "VECTORS" || tag == "NORMALS") {
            std::istringstream ls(getLine());
            std::string name, type;
            ls >> name >> type;
            os << "Reading vector " << name << " of type " << type << "\n";
            skip(3 * wanted);
            const std::string ft = fieldType(type);
            if (ft == "scalarField")
                fields[reg()]["vectorField"][name] = wanted;
            else
                fields[reg()][ft][name] = 3 * wanted;
        } else if (tag == "TEXTURE_COORDINATES") {
            std::istringstream ls(getLine());
            std::string name, type;
            long dim = 0;
            ls >> name >> dim >> type;
            os << "Reading texture coords " << name << " dimension " << dim << " of type " << type << "\n";
            skip(dim * nPoints);
        } else if (tag == "FIELD") {
            os << "dataName:" << word() << "\n";
            const long nArrays = label();
            os << "numArrays:" << nArrays << "\n";
            for (long i = 0; i < nArrays; ++i) {
                const std::string name = word();
                const long nComp = label(), nTuples = label();
                const std::string type = word();
                os << "Reading field " << name << " of " << nTuples << " tuples of rank " << nComp << "\n";
                if (wanted != -1 && nTuples != wanted) io::refuse(kTool, "a VTK FIELD array of the wrong size");
                skip(nTuples * nComp);
                fields[reg()][fieldType(type)][name] = nTuples * nComp;
            }
        } else {
            io::refuse(kTool, "VTK tag " + tag);
        }
    }
    os << "Read points:" << nPoints << " cells:0 faces:" << nFaces << " lines:" << nLines << "\n\n";
    const char* titles[3] = {"Cell fields:", "Point fields:", "Other fields:"};
    for (int r = 0; r < 3; ++r) {
        os << titles[r] << "\n";
        for (const char* t : {"vectorField", "scalarField", "labelField"}) {
            const auto it = fields[r].find(t);
            if (it == fields[r].end() || it->second.empty()) continue;
            os << "Read " << it->second.size() << ' ' << t << " fields:\nSize\tName\n----\t----\n";
            for (const auto& [name, size] : it->second) os << size << '\t' << name << "\n";
            os << "\n";
        }
        if (r < 2) os << "\n\n";
    }
    return os.str();
}

// OpenFOAM v2412's polyline extrudeModel: the surface carried along a chain
// of block edges (line, arc, spline, polyLine), each layer at the arc-length
// fraction sumThickness(layer), its offset from the chain's start rotated
// from the start direction to the local one. Returns point(surfacePoint,
// layer).
std::function<Vd(const Vd&, label)> polylineModel2412(const io::Dictionary& coeffs,
                                                      std::function<double(label)> sumThickness,
                                                      std::function<std::string(double)> num) {
    const std::vector<Vec3> vertices = coeffs.get<std::vector<Vec3>>("vertices");
    auto segs = std::make_shared<std::vector<EdgeSegment2412>>(
        edgeSegments2412(coeffs.lookupStream("edges"), vertices, "polylineCoeffs/edges"));
    if (segs->empty()) throw std::runtime_error("polyline: no edges");
    constexpr double kSmall = 1e-15, kDelta = 1e-6;
    const double relTol = coeffs.getOrDefault<double>("toleranceCheck", kSmall);
    auto toVd = [](const Vec3& v) { return Vd{double(v.x), double(v.y), double(v.z)}; };
    auto magV = [](const Vd& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); };
    auto dotV = [](const Vd& a, const Vd& b) { return a.x * b.x + a.y * b.y + a.z * b.z; };
    auto pos = [segs, toVd](std::size_t i, double s) { return toVd((*segs)[i].position(s)); };
    for (std::size_t i = 1; i < segs->size(); ++i) {
        if (magV(sub(pos(i, 0), pos(i - 1, 1))) > kSmall)
            throw std::runtime_error("Supplied polyline is not continuous.");
        const Vd v0 = normalised(sub(pos(i - 1, 1), pos(i - 1, 1 - kDelta)));
        const Vd v1 = normalised(sub(pos(i, kDelta), pos(i, 0)));
        if (dotV(v1, v0) < 1 - relTol) throw std::runtime_error("Supplied polyline is not smooth.");
    }
    // Cumulative length, normalised; y = segment index.
    auto x = std::make_shared<std::vector<double>>(segs->size() + 1, 0.0);
    double total = 0;
    for (std::size_t i = 0; i < segs->size(); ++i) {
        total += (*segs)[i].length;
        (*x)[i + 1] = total;
    }
    for (double& v : *x) v /= total;
    // interpolateXY(lambda, x, y) with y_i = i.
    auto interp = [x](double lambda) {
        const std::vector<double>& xo = *x;
        const std::size_t n = xo.size();
        std::size_t lo = 0;
        while (lo < n && xo[lo] > lambda) ++lo;
        if (lo < n)
            for (std::size_t i = lo; i < n; ++i)
                if (xo[i] > xo[lo] && xo[i] <= lambda) lo = i;
        std::size_t hi = 0;
        while (hi < n && xo[hi] < lambda) ++hi;
        if (hi < n)
            for (std::size_t i = hi; i < n; ++i)
                if (xo[i] < xo[hi] && xo[i] >= lambda) hi = i;
        if (lo < n && hi < n && lo != hi)
            return double(lo) + ((lambda - xo[lo]) / (xo[hi] - xo[lo])) * (double(hi) - double(lo));
        if (lo == hi) return double(lo);
        if (lo == n) return double(hi);
        return double(lo);
    };
    auto positionAndDirection = [segs, interp, pos](double lambda, Vd& p, Vd& n) {
        const double y = interp(lambda);
        long i = static_cast<long>(std::floor(y));
        double s = y - double(i);
        const long last = static_cast<long>(segs->size()) - 1;
        if (i > last) {
            i = last;
            s = 1.0;
        }
        const std::size_t si = static_cast<std::size_t>(i);
        p = pos(si, s);
        n = normalised(sub(pos(si, std::min(s + kDelta, 1.0)), pos(si, std::max(s - kDelta, 0.0))));
    };
    Vd p0, n0;
    positionAndDirection(0, p0, n0);
    return [=](const Vd& surfacePoint, label layer) {
        Vd dp = sub(surfacePoint, p0);
        if (layer == 0) {
            const double m = magV(dp);
            if (std::abs(dotV(mul(1.0 / m, dp), n0)) > relTol)
                std::cout << "--> FOAM Warning : \n    From virtual Foam::point "
                             "Foam::extrudeModels::polyline::operator()(const Foam::point&, const Foam::vector&, "
                             "Foam::label) const\n    in file polyline/polyline.C at line 147\n    The starting "
                             "point of the polyline does not appear to lie of the supplied surface. Apparent "
                             "absolute misalignment is "
                          << num(dotV(dp, n0)) << "\n";
        }
        Vd p, n;
        positionAndDirection(sumThickness(layer), p, n);
        const double cosTheta = dotV(n, n0);
        if (cosTheta < 1 - kSmall) {
            const Vd axis = normalised(crossV(n0, n));
            // quaternion(axis, cosTheta, true).transform(dp)
            const double h = 0.5 * (cosTheta + 1);
            const double w = std::sqrt(h);
            const Vd v = mul(std::sqrt(1 - h), axis);
            // a = mulq0v(dp) = (-(v & dp), w dp + v ^ dp); (a * conj(q)).v
            const double aw = -dotV(v, dp);
            const Vd av = add(mul(w, dp), crossV(v, dp));
            const Vd cv{-v.x, -v.y, -v.z};
            dp = add(add(mul(aw, cv), mul(w, av)), crossV(av, cv));
        }
        return add(p, dp);
    };
}

int extrudeSurface(const io::Dictionary& dict, const fs::path& root, const std::string& caseDir) {
    // (The v2412 rules hold from v2206: the v2212 and v2406 tutorials match.)
    const bool esi2412 = !io::foundationDialect() && io::esiSince(2206);
    const std::string model = dict.get<std::string>("extrudeModel");
    if (model != "linearNormal" && model != "linearDirection" && !(esi2412 && model == "polyline"))
        io::refuse(kTool, "constructFrom surface with extrudeModel " + model);
    const io::Dictionary* cp = dict.findDict(model + "Coeffs");
    const io::Dictionary& coeffs = cp ? *cp : dict;
    const label nLayers = dict.getOrDefault<label>("nLayers", 1);
    const double ratio = dict.getOrDefault<double>("expansionRatio", 1.0);
    if (nLayers < 1) io::refuse(kTool, "nLayers below 1");
    if (dict.get<bool>("mergeFaces")) io::refuse(kTool, "mergeFaces true");
    const double mergeTol = dict.getOrDefault<double>("mergeTol", 1e-4);
    const bool flip = dict.get<bool>("flipNormals");
    // extrudeModel::sumThickness
    auto sumThickness = [&](label k) {
        if (std::abs(1.0 - ratio) < 1e-15) return static_cast<double>(k) / static_cast<double>(nLayers);
        return (1.0 - std::pow(ratio, static_cast<double>(k))) / (1.0 - std::pow(ratio, static_cast<double>(nLayers)));
    };
    const bool polyline = model == "polyline";
    const double thickness = polyline ? 0.0 : coeffs.get<double>("thickness");
    if (!polyline && thickness <= 0)
        throw std::runtime_error("thickness should be positive : " + std::to_string(thickness));
    std::vector<double> layerPoints(static_cast<std::size_t>(nLayers));
    Vd direction;
    std::function<Vd(const Vd&, label)> polylinePoint;
    std::function<std::string(double)> numFn;  // (set with the log precision)
    if (polyline) {
        polylinePoint = polylineModel2412(coeffs, sumThickness, [&numFn](double v) { return numFn(v); });
    } else if (model == "linearNormal") {
        const double first = coeffs.getOrDefault<double>("firstCellThickness", 0.0);
        if (nLayers > 1 && first > 0) {
            if (thickness <= first) throw std::runtime_error("firstCellThickness leave no room for further layers");
            layerPoints[0] = first;
            for (label k = 1; k < nLayers; ++k)
                layerPoints[static_cast<std::size_t>(k)] =
                    (thickness - layerPoints[0]) * sumThickness(k) + layerPoints[0];
        } else {
            for (label k = 0; k < nLayers; ++k)
                layerPoints[static_cast<std::size_t>(k)] = thickness * sumThickness(k + 1);
        }
    } else {
        const Vec3 d = coeffs.get<Vec3>("direction");
        direction = normalised({static_cast<double>(d.x), static_cast<double>(d.y), static_cast<double>(d.z)});
    }

    std::string surfName = dict.get<std::string>("surface");
    const std::string caseAbs = [&] {
        std::string a = fs::absolute(root).lexically_normal().string();
        while (a.size() > 1 && a.back() == '/') a.pop_back();
        return a;
    }();
    std::string surfShown = surfName;
    if (esi2412) {
        static const char* const tags[3][2] = {{"<case>", ""}, {"<constant>", "/constant"}, {"<system>", "/system"}};
        for (const auto& t : tags) {
            const std::string tag = t[0];
            if (surfName.rfind(tag, 0) == 0) surfName = surfShown = caseAbs + t[1] + surfName.substr(tag.size());
        }
    }
    for (const std::string v : {"$FOAM_CASE", "${FOAM_CASE}"})
        if (surfName.rfind(v, 0) == 0) surfName = caseDir + surfName.substr(v.size());
    if (surfName.find('$') != std::string::npos) io::refuse(kTool, "surface name with variables: " + surfName);
    if (fs::path(surfName).is_relative()) surfName = (root / surfName).string();
    const std::string ext = msurf::extOf(surfName);
    if (ext != "vtk" && ext != "obj" && ext != "stl") io::refuse(kTool, "surface format ." + ext);
    std::cout << "Create time\n\n";
    printOptimisationSwitches(io::readControlDict(caseDir), kTool);
    const int infoPrec = [&] {
        const int p = io::readControlDict(caseDir).writeOptions().precision;
        return p > 0 ? p : 6;
    }();
    auto num = [&](double v) {
        std::ostringstream o;
        o.precision(infoPrec);
        o << v;
        return o.str();
    };
    numFn = num;
    auto vec = [&](const Vd& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };
    if (esi2412) {
        // (Kept alive: findDict points into it.)
        const io::Dictionary control2412 =
            io::readDictionary((root / "system" / "controlDict").string(), io::ParseOptions{});
        if (const io::Dictionary* ds = control2412.findDict("DebugSwitches"))
            if (ds->found("extrudeModel") || ds->found("vtkUnstructuredReader"))
                io::refuse(kTool, "DebugSwitches extrudeModel/vtkUnstructuredReader");
        io::Dictionary shown = coeffs;
        spaceDictEntries(shown, io::readControlDict(caseDir).writeOptions(), false);
        std::string t;
        io::writeDictionary(t, shown, 4, io::readControlDict(caseDir).writeOptions());
        std::cout << "Create mesh for time = 0\n\nSelecting extrudeModel " << model << "\nSelected extrudeModel for "
                  << model << " using coeffs \n{\n"
                  << t << "}\n\nExtruding from surface using model " << model << "\n";
        if (flip) std::cout << "Flipping normals before extruding\n";
        if (mergeTol > 0)
            std::cout << "Collapsing edges < " << num(mergeTol) << " of bounding box\n";
        else
            std::cout << "Not collapsing any edges after extrusion\n";
        std::cout << "\n";
    } else {
        std::cout << "Create mesh for time = 0\n\nSelecting extrudeModel " << model
                  << "\nExtruding from surface using model " << model << "\n";
    }
    const std::string raw = io::readFileContents(surfName);
    if (esi2412 && ext != "vtk") io::refuse(kTool, "constructFrom surface from a ." + ext + " file (OpenFOAM v2412)");
    msurf::MeshedSurface surf = ext == "vtk"   ? msurf::readMeshedVtk(raw, surfName, kTool)
                                : ext == "obj" ? msurf::readMeshedObj(raw, surfName, kTool)
                                               : msurf::readMeshedStl(raw, surfName, kTool);
    if (surf.faces.empty()) io::refuse(kTool, "an empty surface");
    std::cout << "Extruding surfaceMesh read from file \"" << (esi2412 ? surfShown : dict.get<std::string>("surface"))
              << "\"\n\n";
    if (esi2412) std::cout << vtkReaderLog2412(raw);
    if (flip) {
        std::cout << "Flipping faces.\n\n";
        for (auto& f : surf.faces) std::reverse(f.begin() + 1, f.end());
    }

    // PrimitivePatch: local points in order of first use, local faces.
    std::vector<int> localOf(surf.points.size(), -1);
    std::vector<Vd> lp;
    std::vector<std::vector<int>> lf(surf.faces.size());
    for (std::size_t f = 0; f < surf.faces.size(); ++f)
        for (int v : surf.faces[f]) {
            int& l = localOf[static_cast<std::size_t>(v)];
            if (l < 0) {
                l = static_cast<int>(lp.size());
                const auto& q = surf.points[static_cast<std::size_t>(v)];
                lp.push_back({q[0], q[1], q[2]});
            }
            lf[f].push_back(l);
        }
    const std::size_t nP = lp.size(), nF = lf.size();
    std::vector<std::vector<int>> pointFaces(nP);
    for (std::size_t f = 0; f < nF; ++f)
        for (int v : lf[f]) {
            auto& pf = pointFaces[static_cast<std::size_t>(v)];
            if (pf.empty() || pf.back() != static_cast<int>(f)) pf.push_back(static_cast<int>(f));
        }
    for (std::size_t f = 0; f < nF; ++f) {
        std::set<int> u(lf[f].begin(), lf[f].end());
        if (u.size() != lf[f].size()) io::refuse(kTool, "a surface face with a repeated point");
    }
    // PrimitivePatch::calcAddressing: per face, its edges shared with later
    // faces ordered by their lowest such face (internal edges), then all
    // open edges face by face.
    using E = std::pair<int, int>;
    auto faceEdge = [&](std::size_t f, std::size_t i) -> E { return {lf[f][i], lf[f][(i + 1) % lf[f].size()]}; };
    auto sameEdge = [](E a, E b) {
        return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
    };
    std::vector<E> edges;
    std::vector<std::vector<int>> edgeFaces;
    std::vector<std::vector<int>> faceEdges(nF);
    for (std::size_t f = 0; f < nF; ++f) faceEdges[f].assign(lf[f].size(), -1);
    for (std::size_t f = 0; f < nF; ++f) {
        const std::size_t ne = lf[f].size();
        std::vector<std::vector<int>> neiFaces(ne), edgeOfNei(ne);
        int nNeighbours = 0;
        for (std::size_t e = 0; e < ne; ++e) {
            if (faceEdges[f][e] >= 0) continue;
            const E ed = faceEdge(f, e);
            bool found = false;
            for (int nb : pointFaces[static_cast<std::size_t>(ed.first)]) {
                if (nb <= static_cast<int>(f)) continue;
                for (std::size_t k = 0; k < lf[static_cast<std::size_t>(nb)].size(); ++k)
                    if (sameEdge(faceEdge(static_cast<std::size_t>(nb), k), ed)) {
                        found = true;
                        neiFaces[e].push_back(nb);
                        edgeOfNei[e].push_back(static_cast<int>(k));
                    }
            }
            if (found) ++nNeighbours;
        }
        for (int s = 0; s < nNeighbours; ++s) {
            int next = -1;
            int minNei = static_cast<int>(nF);
            for (std::size_t e = 0; e < ne; ++e)
                if (!neiFaces[e].empty() && neiFaces[e][0] < minNei) {
                    next = static_cast<int>(e);
                    minNei = neiFaces[e][0];
                }
            const std::size_t ns = static_cast<std::size_t>(next);
            const int id = static_cast<int>(edges.size());
            edges.push_back(faceEdge(f, ns));
            faceEdges[f][ns] = id;
            std::vector<int> ef{static_cast<int>(f)};
            for (std::size_t k = 0; k < neiFaces[ns].size(); ++k) {
                faceEdges[static_cast<std::size_t>(neiFaces[ns][k])][static_cast<std::size_t>(edgeOfNei[ns][k])] = id;
                ef.push_back(neiFaces[ns][k]);
            }
            if (ef.size() > 2) io::refuse(kTool, "a surface edge shared by more than two faces");
            edgeFaces.push_back(ef);
            neiFaces[ns].clear();
            edgeOfNei[ns].clear();
        }
    }
    const std::size_t nInternal = edges.size();
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t e = 0; e < lf[f].size(); ++e)
            if (faceEdges[f][e] < 0) {
                faceEdges[f][e] = static_cast<int>(edges.size());
                edges.push_back(faceEdge(f, e));
                edgeFaces.push_back({static_cast<int>(f)});
            }

    // Normals.
    std::vector<Vd> faceN(nF);
    for (std::size_t f = 0; f < nF; ++f) faceN[f] = normalised(faceAreaNormal(lf[f], lp));
    std::vector<Vd> pointN(nP);
    for (std::size_t i = 0; i < nP; ++i) {
        Vd n;
        for (int f : pointFaces[i]) n = add(n, faceN[static_cast<std::size_t>(f)]);
        pointN[i] = normalised(n);
    }
    {
        std::ostringstream os;
        os.precision(6);
        os << "Extruding surface with :\n    points     : " << (esi2412 ? surf.points.size() : nP)
           << "\n    faces      : " << nF << "\n";
        if (esi2412) {
            const Vd n = faceN[0];
            os << "    normals[0] : (" << n.x << " " << n.y << " " << n.z << ")\n";
        }
        std::cout << os.str() << "\n";
    }

    // Points.
    std::vector<Vd> ePts;
    ePts.reserve((static_cast<std::size_t>(nLayers) + 1) * nP);
    for (label k = 0; k <= nLayers; ++k)
        for (std::size_t i = 0; i < nP; ++i) {
            if (polyline) {
                ePts.push_back(polylinePoint(lp[i], k));
            } else if (k == 0) {
                ePts.push_back(lp[i]);
            } else if (model == "linearNormal") {
                ePts.push_back(add(lp[i], mul(layerPoints[static_cast<std::size_t>(k - 1)], pointN[i])));
            } else {
                ePts.push_back(add(lp[i], mul(thickness * sumThickness(k), direction)));
            }
        }
    // Faces and their cells.
    const int nPi = static_cast<int>(nP);
    const label nFl = static_cast<label>(nF);
    auto sameOrder = [&](int f, E e) {
        const auto& fv = lf[static_cast<std::size_t>(f)];
        const std::size_t i = static_cast<std::size_t>(std::find(fv.begin(), fv.end(), e.first) - fv.begin());
        return fv[(i + 1) % fv.size()] == e.second;
    };
    PolyMesh out;
    out.nCells = nFl * nLayers;
    out.faceOffsets.push_back(0);
    auto addFace = [&](const std::vector<label>& v, label own, label nei) {
        out.faceVertices.insert(out.faceVertices.end(), v.begin(), v.end());
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(own);
        if (nei >= 0) out.neighbour.push_back(nei);
    };
    auto side = [&](std::size_t ei, label k) {
        const E e = edges[ei];
        const label c0 = static_cast<label>(k) * nPi, c1 = c0 + nPi;
        if (sameOrder(edgeFaces[ei][0], e))
            return std::vector<label>{e.first + c0, e.second + c0, e.second + c1, e.first + c1};
        return std::vector<label>{e.second + c0, e.first + c0, e.first + c1, e.second + c1};
    };
    for (label k = 0; k < nLayers; ++k) {
        for (std::size_t ei = 0; ei < nInternal; ++ei)
            addFace(side(ei, k), k * nFl + edgeFaces[ei][0], k * nFl + edgeFaces[ei][1]);
        if (k < nLayers - 1)
            for (std::size_t f = 0; f < nF; ++f) {
                std::vector<label> v;
                for (int q : lf[f]) v.push_back(q + static_cast<label>(k + 1) * nPi);
                addFace(v, k * nFl + static_cast<label>(f), (k + 1) * nFl + static_cast<label>(f));
            }
    }
    const label nInternalFaces = out.nFaces();
    for (label k = 0; k < nLayers; ++k)
        for (std::size_t ei = nInternal; ei < edges.size(); ++ei) addFace(side(ei, k), k * nFl + edgeFaces[ei][0], -1);
    for (std::size_t f = 0; f < nF; ++f) {
        std::vector<label> v{lf[f][0]};
        for (std::size_t i = lf[f].size() - 1; i > 0; --i) v.push_back(lf[f][i]);
        addFace(v, static_cast<label>(f), -1);
    }
    for (std::size_t f = 0; f < nF; ++f) {
        std::vector<label> v;
        for (int q : lf[f]) v.push_back(q + static_cast<label>(nLayers) * nPi);
        addFace(v, (nLayers - 1) * nFl + static_cast<label>(f), -1);
    }
    const label nSides = nLayers * static_cast<label>(edges.size() - nInternal);
    io::MeshExtras ox;
    {
        label start = nInternalFaces;
        const std::pair<const char*, label> pp[] = {{"sides", nSides}, {"originalPatch", nFl}, {"otherSide", nFl}};
        for (const auto& [name, size] : pp) {
            Patch np;
            np.name = name;
            np.type = std::string(name) == "sides" ? "wall" : "patch";
            np.start = start;
            np.size = size;
            start += size;
            io::PatchInfo info;
            info.name = np.name;
            info.type = np.type;
            info.dict.setText("type", np.type);
            if (np.type == "wall") info.dict.setText("inGroups", "1(wall)");
            out.patches.push_back(np);
            ox.patches.push_back(info);
        }
    }

    // Bounding box; OpenFOAM collapses edges shorter than mergeTol of its
    // smallest dimension (refused when there are any).
    Vd lo = ePts[0], hi = ePts[0];
    for (const Vd& q : ePts) {
        lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
        hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
    }
    const double mergeDim = mergeTol * std::min({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z});
    if (esi2412)
        std::cout << "Mesh bounding box : " << vec(lo) << " " << vec(hi) << "\n        with span : " << vec(sub(hi, lo))
                  << "\nMerge distance    : " << num(mergeDim) << "\n\n";
    if (esi2412 && mergeDim > 0) {
        std::set<std::pair<label, label>> edges;
        for (label f = 0; f < out.nFaces(); ++f) {
            const label b = out.faceOffsets[static_cast<std::size_t>(f)],
                        n = out.faceOffsets[static_cast<std::size_t>(f) + 1] - b;
            for (label i = 0; i < n; ++i) {
                const label a = out.faceVertices[static_cast<std::size_t>(b + i)],
                            c = out.faceVertices[static_cast<std::size_t>(b + (i + 1) % n)];
                edges.insert({std::min(a, c), std::max(a, c)});
            }
        }
        std::cout << "Collapsing edges < " << num(mergeDim) << " ...\n\n            Uncollapsed edges = 0 / "
                  << edges.size() << "\n    Number of points : " << ePts.size()
                  << "\n    Not visited      : 0\n    Not collapsed    : " << ePts.size()
                  << "\n    Collapsed        : 0\n\nCollapsing 0 cells\n";
    }
    if (mergeDim > 0)
        for (label f = 0; f < out.nFaces(); ++f) {
            const label b = out.faceOffsets[static_cast<std::size_t>(f)],
                        n = out.faceOffsets[static_cast<std::size_t>(f) + 1] - b;
            for (label i = 0; i < n; ++i) {
                const Vd a = ePts[static_cast<std::size_t>(out.faceVertices[static_cast<std::size_t>(b + i)])];
                const Vd c =
                    ePts[static_cast<std::size_t>(out.faceVertices[static_cast<std::size_t>(b + (i + 1) % n)])];
                const Vd d = sub(c, a);
                if (std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z) < mergeDim)
                    io::refuse(kTool, "an extruded mesh with edges shorter than mergeTol (OpenFOAM collapses them)");
            }
        }
    for (const Vd& p : ePts)
        out.points.emplace_back(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z));

    io::WriteOptions wo = io::readControlDict(caseDir).writeOptions();
    wo.pointsMinPrecision = 0;
    const fs::path outDir = root / "constant" / "polyMesh";
    std::cout << "Writing mesh to \"" << (esi2412 ? caseAbs + "/constant/region0" : outDir.string()) << "\"\n\nEnd\n\n";
    io::writePolyMesh(out, outDir.string(), wo, &ox, "constant/polyMesh");
    io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, "constant/polyMesh");
    io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, "constant/polyMesh");
    io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, "constant/polyMesh");
    return 0;
}

// Iteration order of an OpenFOAM 13 labelHashSet of the given initial
// capacity filled in `inserted` order: identity hash, power-of-two
// capacity (2 when it starts empty), new keys at the head of their bucket,
// doubled once size/capacity exceeds 0.8 (rehash walks the old buckets).
std::vector<label> labelHashSetOrder13(const std::vector<label>& inserted, std::size_t cap) {
    std::vector<std::vector<label>> table(cap);
    std::size_t size = 0;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label>> nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (cap == 0) rehash(2);
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        ++size;
        if (static_cast<double>(size) / static_cast<double>(cap) > 0.8) rehash(2 * cap);
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

// OpenFOAM 13 extrudeMesh's edgeCollapser pass: edges shorter than mergeDim
// collapse onto their lower point (a wedge's points on its axis), which
// then goes last (polyTopoChange's retired points, in hash order). Only
// lone boundary edges (no chains, no internal edges) are handled; faces
// keep their first occurrence of each point and go when left with fewer
// than three; unused points go, the rest keep their order. Prints
// OpenFOAM 13's log.
// (v2412 prints the same log; collapsing itself is refused there.)
template <class Num>
void collapseShortEdges13(PolyMesh& out, std::vector<D3>& pts, io::MeshExtras& ox, double mergeDim, const Num& num,
                          bool esi2412) {
    const label nInternal = out.nInternalFaces();
    std::map<std::pair<label, label>, bool> edges;  // (lo, hi) -> on a boundary face
    for (label f = 0; f < out.nFaces(); ++f) {
        const label b = out.faceOffsets[static_cast<std::size_t>(f)];
        const label n = out.faceOffsets[static_cast<std::size_t>(f) + 1] - b;
        for (label i = 0; i < n; ++i) {
            const label a = out.faceVertices[static_cast<std::size_t>(b + i)],
                        c = out.faceVertices[static_cast<std::size_t>(b + (i + 1) % n)];
            bool& bnd = edges[{std::min(a, c), std::max(a, c)}];
            bnd = bnd || f >= nInternal;
        }
    }
    std::cout << "Collapsing edges < " << num(mergeDim) << " ...\n\n";
    std::vector<std::pair<label, label>> collapse;
    std::vector<label> target(pts.size(), -1);
    for (const auto& [e, bnd] : edges) {
        const double d = mag(pts[static_cast<std::size_t>(e.second)] - pts[static_cast<std::size_t>(e.first)]);
        if (!(d < mergeDim)) continue;
        if (esi2412) io::refuse(kTool, "collapsing edges shorter than mergeTol (OpenFOAM v2412)");
        if (!bnd) io::refuse(kTool, "collapsing an internal edge shorter than mergeTol");
        if (target[static_cast<std::size_t>(e.first)] >= 0 || target[static_cast<std::size_t>(e.second)] >= 0)
            io::refuse(kTool, "collapsing a string of edges shorter than mergeTol");
        target[static_cast<std::size_t>(e.first)] = e.first;
        target[static_cast<std::size_t>(e.second)] = e.first;
        collapse.push_back(e);
        std::cout << "Merging edge (" << e.first << " " << e.second << ") since length " << num(d) << " << "
                  << num(mergeDim) << "\n";
    }
    const std::size_t nP = pts.size();
    std::cout << "            Uncollapsed edges = 0 / " << edges.size() << "\n    Number of points : " << nP
              << "\n    Not visited      : 0\n    Not collapsed    : " << nP - 2 * collapse.size()
              << "\n    Collapsed        : " << 2 * collapse.size() << "\n\nCollapsing 0 cells\n";
    if (collapse.empty()) return;
    // New faces.
    std::vector<std::vector<label>> faces(static_cast<std::size_t>(out.nFaces()));
    std::vector<bool> used(nP, false);
    for (label f = 0; f < out.nFaces(); ++f) {
        const label b = out.faceOffsets[static_cast<std::size_t>(f)];
        const label n = out.faceOffsets[static_cast<std::size_t>(f) + 1] - b;
        std::vector<label>& nf = faces[static_cast<std::size_t>(f)];
        for (label i = 0; i < n; ++i) {
            label q = out.faceVertices[static_cast<std::size_t>(b + i)];
            if (target[static_cast<std::size_t>(q)] >= 0) {
                q = target[static_cast<std::size_t>(q)];
                if (std::find(nf.begin(), nf.end(), q) != nf.end()) continue;
            } else if (std::find(nf.begin(), nf.end(), q) != nf.end()) {
                io::refuse(kTool, "a pinched face after collapsing edges");
            }
            nf.push_back(q);
        }
        if (nf.size() < 3) {
            if (f < nInternal) io::refuse(kTool, "collapsing an internal face");
            nf.clear();
        } else {
            for (label q : nf) used[static_cast<std::size_t>(q)] = true;
        }
    }
    // Cells keep at least four faces.
    std::vector<label> nCellFaces(static_cast<std::size_t>(out.nCells), 0);
    for (label f = 0; f < out.nFaces(); ++f)
        if (!faces[static_cast<std::size_t>(f)].empty()) {
            ++nCellFaces[static_cast<std::size_t>(out.owner[static_cast<std::size_t>(f)])];
            if (f < nInternal) ++nCellFaces[static_cast<std::size_t>(out.neighbour[static_cast<std::size_t>(f)])];
        }
    for (label c : nCellFaces)
        if (c < 4) io::refuse(kTool, "collapsing a cell");
    // Renumber points: the kept points in order, then the moved ones
    // (polyTopoChange's retired points) in labelHashSet order.
    std::vector<label> newPoint(nP, -1);
    std::vector<D3> np;
    std::vector<label> moved;
    for (const auto& e : collapse) moved.push_back(e.first);
    std::sort(moved.begin(), moved.end());
    for (std::size_t i = 0; i < nP; ++i)
        if (used[i] && target[i] < 0) {
            newPoint[i] = static_cast<label>(np.size());
            np.push_back(pts[i]);
        }
    for (label q : labelHashSetOrder13(moved, 0)) {
        newPoint[static_cast<std::size_t>(q)] = static_cast<label>(np.size());
        np.push_back(pts[static_cast<std::size_t>(q)]);
    }
    for (const io::Zone& z : ox.pointZones)
        for (label q : z.labels)
            if (!used[static_cast<std::size_t>(q)]) io::refuse(kTool, "a point zone with a collapsed point");
    std::vector<label> newFace(static_cast<std::size_t>(out.nFaces()), -1);
    PolyMesh m;
    m.nCells = out.nCells;
    m.faceOffsets.push_back(0);
    for (label f = 0; f < out.nFaces(); ++f) {
        const auto& nf = faces[static_cast<std::size_t>(f)];
        if (nf.empty()) continue;
        newFace[static_cast<std::size_t>(f)] = m.nFaces();
        for (label q : nf) m.faceVertices.push_back(newPoint[static_cast<std::size_t>(q)]);
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(out.owner[static_cast<std::size_t>(f)]);
        if (f < nInternal) m.neighbour.push_back(out.neighbour[static_cast<std::size_t>(f)]);
    }
    label next = m.nInternalFaces();
    for (Patch p : out.patches) {
        label size = 0;
        for (label i = 0; i < p.size; ++i)
            if (newFace[static_cast<std::size_t>(p.start + i)] >= 0) ++size;
        p.start = next;
        p.size = size;
        next += size;
        m.patches.push_back(p);
    }
    for (io::Zone& z : ox.faceZones)
        for (label& f : z.labels) {
            if (newFace[static_cast<std::size_t>(f)] < 0) io::refuse(kTool, "a face zone with a collapsed face");
            f = newFace[static_cast<std::size_t>(f)];
        }
    for (io::Zone& z : ox.pointZones)
        for (label& q : z.labels) q = newPoint[static_cast<std::size_t>(q)];
    for (const D3& p : np)
        m.points.emplace_back(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z));
    out = std::move(m);
    pts = std::move(np);
}

// ---- v2412 constructFrom mesh with sourceFaceZones -------------------------
// addPatchCellLayer::setRefinement with extrusion inside the mesh (extrude_
// true): the layers grow from the zone faces along the zone normals (face
// normals, minus for flipped faces) into the cells on that side, whose
// points move to the added layer points (findDuplicatedPoints); the cell on
// the other side keeps the old points. polyTopoChange actions, in order:
// points (per patch point, per layer), cells (per face, per layer; master =
// the cell behind the face), the layer faces (per face, per layer; the last
// one the top face), the zone faces modified (old cell to the first added
// cell, out of their zone), the side faces (per face, per string of edges
// with the same neighbour face), the faces behind the layers renumbered.
struct ZoneExtrusion {
    PolyMesh out;
    io::MeshExtras ox;
    std::vector<D3> outPts;
    std::vector<label> added;  // addedCells cellSet, in insertion order
};

ZoneExtrusion extrudeFaceZones2412(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<D3>& pts,
                                   const std::vector<label>& ppFaces, const std::vector<char>& ppFlip,
                                   const std::vector<label>& meshPoints, const std::vector<std::vector<label>>& lf,
                                   const std::vector<D3>& layerPts, label nLayers) {
    const std::size_t nF = ppFaces.size(), nP = meshPoints.size();
    const label nF0 = mesh.nFaces(), nIF0 = mesh.nInternalFaces();
    std::vector<label> facePatch(static_cast<std::size_t>(nF0), -1);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const Patch& pt = mesh.patches[p];
        if (pt.size > 0 && (pt.type.rfind("cyclic", 0) == 0 || pt.type == "processor" || pt.type == "processorCyclic"))
            io::refuse(kTool, "extrusion from sourceFaceZones on a mesh with coupled patches");
        for (label i = 0; i < pt.size; ++i) facePatch[static_cast<std::size_t>(pt.start + i)] = static_cast<label>(p);
    }
    std::vector<label> faceZone(static_cast<std::size_t>(nF0), -1);
    std::vector<char> faceFlip(static_cast<std::size_t>(nF0), 0);
    for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
        const io::Zone& fz = extras.faceZones[z];
        for (std::size_t i = 0; i < fz.labels.size(); ++i) {
            const std::size_t f = static_cast<std::size_t>(fz.labels[i]);
            if (faceZone[f] != -1) io::refuse(kTool, "extrusion from sourceFaceZones with a face in several faceZones");
            faceZone[f] = static_cast<label>(z);
            faceFlip[f] = i < fz.flipMap.size() && fz.flipMap[i];
        }
    }
    std::vector<label> cellZone(static_cast<std::size_t>(mesh.nCells), -1), pointZone(pts.size(), -1);
    for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
        for (label c : extras.cellZones[z].labels) cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
    for (std::size_t z = 0; z < extras.pointZones.size(); ++z)
        for (label p : extras.pointZones[z].labels) pointZone[static_cast<std::size_t>(p)] = static_cast<label>(z);
    std::vector<label> pointMap(pts.size(), -1);  // mesh point -> patch point
    for (std::size_t i = 0; i < nP; ++i) pointMap[static_cast<std::size_t>(meshPoints[i])] = static_cast<label>(i);
    std::vector<char> isPp(static_cast<std::size_t>(nF0), 0);
    for (std::size_t f = 0; f < nF; ++f) {
        const label mf = ppFaces[f];
        if (isPp[static_cast<std::size_t>(mf)]) io::refuse(kTool, "a face twice in the extruded faceZones");
        isPp[static_cast<std::size_t>(mf)] = 1;
        if (mf >= nIF0 && ppFlip[f])
            io::refuse(kTool, "a flipped boundary face in the extruded faceZones (nothing to extrude from)");
    }

    // Patch edges (in face order): faceEdges[f][fp] joins lf[f][fp] and the
    // next point; edgeFaces in face order.
    std::map<std::pair<label, label>, label> edgeIndex;
    std::vector<std::pair<label, label>> edges;
    std::vector<std::vector<label>> faceEdges(nF), edgeFaces;
    for (std::size_t f = 0; f < nF; ++f) {
        const auto& v = lf[f];
        for (std::size_t k = 0; k < v.size(); ++k) {
            const label a = v[k], b = v[(k + 1) % v.size()];
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            auto [it, isNew] = edgeIndex.emplace(key, static_cast<label>(edges.size()));
            if (isNew) {
                edges.push_back(key);
                edgeFaces.emplace_back();
            }
            faceEdges[f].push_back(it->second);
            edgeFaces[static_cast<std::size_t>(it->second)].push_back(static_cast<label>(f));
        }
    }
    const std::size_t nE = edges.size();
    for (std::size_t e = 0; e < nE; ++e)
        if (edgeFaces[e].size() > 2) io::refuse(kTool, "an edge shared by more than two extruded zone faces");

    // calcExtrudeInfo / globalEdgeInfo (zone info from any face): per patch
    // edge the last zoned internal face on it (not extruded), then the first
    // boundary face (non-coupled patches in order) for the face, patch and
    // (still unset) zone. Mesh edges run from the lower point label.
    std::vector<label> edgeToFace(nE, -1), edgeToPatch(nE, -1), edgeToZone(nE, -1);
    std::vector<char> edgeToFlip(nE, 0);
    auto faceEdgeVisit = [&](label f, auto&& fn) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        label prev = v[n - 1];
        for (label k = 0; k < n; ++k) {
            const label cur = v[k];
            const label lp = pointMap[static_cast<std::size_t>(prev)], lc = pointMap[static_cast<std::size_t>(cur)];
            if (lp >= 0 && lc >= 0) {
                const auto it = edgeIndex.find({std::min(lp, lc), std::max(lp, lc)});
                if (it != edgeIndex.end()) fn(static_cast<std::size_t>(it->second), prev < cur);
            }
            prev = cur;
        }
    };
    for (label f = 0; f < nIF0; ++f) {
        if (isPp[static_cast<std::size_t>(f)] || faceZone[static_cast<std::size_t>(f)] == -1) continue;
        faceEdgeVisit(f, [&](std::size_t e, bool same) {
            edgeToFace[e] = f;
            edgeToZone[e] = faceZone[static_cast<std::size_t>(f)];
            edgeToFlip[e] = same ? faceFlip[static_cast<std::size_t>(f)] : !faceFlip[static_cast<std::size_t>(f)];
        });
    }
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label i = 0; i < mesh.patches[p].size; ++i) {
            const label f = mesh.patches[p].start + i;
            if (isPp[static_cast<std::size_t>(f)]) continue;
            faceEdgeVisit(f, [&](std::size_t e, bool same) {
                if (edgeToFace[e] == -1) edgeToFace[e] = f;
                if (edgeToPatch[e] == -1) edgeToPatch[e] = static_cast<label>(p);
                if (edgeToZone[e] == -1) {
                    edgeToZone[e] = faceZone[static_cast<std::size_t>(f)];
                    edgeToFlip[e] =
                        same ? faceFlip[static_cast<std::size_t>(f)] : !faceFlip[static_cast<std::size_t>(f)];
                }
            });
        }
    std::vector<label> edgePatchID(nE, -1);
    for (std::size_t e = 0; e < nE; ++e)
        if (edgeFaces[e].size() == 1) {
            edgePatchID[e] = edgeToPatch[e];
            if (edgePatchID[e] == -1)
                io::refuse(kTool, "an extruded faceZone edge inside the mesh (no side patch for its face)");
        }

    // Points, cells.
    PolyMesh ext = mesh;
    std::vector<D3> outPts = pts;
    std::vector<label> pointMaster(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) pointMaster[i] = static_cast<label>(i);
    std::vector<std::vector<label>> addedPoints(nP);
    for (std::size_t i = 0; i < nP; ++i)
        for (label k = 0; k < nLayers; ++k) {
            addedPoints[i].push_back(static_cast<label>(outPts.size()));
            outPts.push_back(layerPts[i * static_cast<std::size_t>(nLayers) + static_cast<std::size_t>(k)]);
            pointMaster.push_back(meshPoints[i]);
            const D3& q = outPts.back();
            ext.points.emplace_back(static_cast<scalar>(q.x), static_cast<scalar>(q.y), static_cast<scalar>(q.z));
        }
    std::vector<label> cellMaster(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < mesh.nCells; ++c) cellMaster[static_cast<std::size_t>(c)] = c;
    std::vector<std::vector<label>> addedCells(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        const label mf = ppFaces[f];
        const label master =
            !ppFlip[f] ? mesh.owner[static_cast<std::size_t>(mf)] : mesh.neighbour[static_cast<std::size_t>(mf)];
        for (label k = 0; k < nLayers; ++k) {
            addedCells[f].push_back(ext.nCells++);
            cellMaster.push_back(master);
        }
    }

    // Faces as polyTopoChange holds them, with their zones.
    std::vector<TopoFace> faces;
    std::vector<label> tZone;
    std::vector<char> tFlip;
    for (label f = 0; f < nF0; ++f) {
        TopoFace t;
        const label* v = mesh.face(f);
        t.v.assign(v, v + mesh.faceSize(f));
        t.own = mesh.owner[static_cast<std::size_t>(f)];
        t.nei = f < nIF0 ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
        t.patch = facePatch[static_cast<std::size_t>(f)];
        t.master = f;
        faces.push_back(std::move(t));
        tZone.push_back(faceZone[static_cast<std::size_t>(f)]);
        tFlip.push_back(faceFlip[static_cast<std::size_t>(f)]);
    }
    auto reverseFace = [](std::vector<label> v) {
        std::reverse(v.begin() + 1, v.end());
        return v;
    };
    std::vector<std::vector<label>> layerFaces(nF);
    for (std::size_t f = 0; f < nF; ++f) {
        const label mf = ppFaces[f];
        layerFaces[f].push_back(mf);
        for (label i = 0; i < nLayers; ++i) {
            TopoFace t;
            for (label q : lf[f]) t.v.push_back(addedPoints[static_cast<std::size_t>(q)][static_cast<std::size_t>(i)]);
            label zone = -1;
            bool zoneFlip = false;
            if (i == nLayers - 1) {
                t.patch = facePatch[static_cast<std::size_t>(mf)];
                zone = faceZone[static_cast<std::size_t>(mf)];
                zoneFlip = faceFlip[static_cast<std::size_t>(mf)];
                if (t.patch == -1) {
                    t.own = !ppFlip[f] ? mesh.neighbour[static_cast<std::size_t>(mf)]
                                       : mesh.owner[static_cast<std::size_t>(mf)];
                    t.nei = addedCells[f][static_cast<std::size_t>(i)];
                    if (!ppFlip[f]) {
                        t.v = reverseFace(t.v);
                        zoneFlip = !zoneFlip;
                    }
                } else {
                    t.own = addedCells[f][static_cast<std::size_t>(i)];
                }
            } else {
                t.own = addedCells[f][static_cast<std::size_t>(i)];
                t.nei = addedCells[f][static_cast<std::size_t>(i) + 1];
                if (ppFlip[f]) t.v = reverseFace(t.v);
            }
            t.master = mf;
            layerFaces[f].push_back(static_cast<label>(faces.size()));
            faces.push_back(std::move(t));
            tZone.push_back(zone);
            tFlip.push_back(zoneFlip);
        }
    }
    for (std::size_t f = 0; f < nF; ++f) {
        const label mf = ppFaces[f];
        TopoFace& t = faces[static_cast<std::size_t>(mf)];
        if (ppFlip[f]) t.v = reverseFace(t.v);
        t.own = !ppFlip[f] ? mesh.owner[static_cast<std::size_t>(mf)] : mesh.neighbour[static_cast<std::size_t>(mf)];
        t.nei = addedCells[f][0];
        t.patch = -1;
        tZone[static_cast<std::size_t>(mf)] = -1;
        tFlip[static_cast<std::size_t>(mf)] = 0;
    }
    // Side faces: per string of patch edges with the same neighbour face
    // (one edge when it has none), layer by layer: the layer's lower points
    // forward and its upper points back (reversed for flipped faces).
    std::vector<char> doneEdge(nE, 0);
    auto nbrOf = [&](std::size_t e, label f) -> label {
        const auto& ef = edgeFaces[e];
        if (ef.size() != 2) return -1;
        return ef[0] != f ? ef[0] : ef[1];
    };
    for (std::size_t pf = 0; pf < nF; ++pf) {
        const auto& fEdges = faceEdges[pf];
        const label nfe = static_cast<label>(fEdges.size());
        for (label fpi = 0; fpi < nfe; ++fpi) {
            label startFp = -1;
            for (label k = 0; k < nfe; ++k)
                if (!doneEdge[static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)])]) {
                    startFp = k;
                    break;
                }
            if (startFp == -1) continue;
            const label me = static_cast<label>(pf);
            const label nbr0 = nbrOf(static_cast<std::size_t>(fEdges[static_cast<std::size_t>(startFp)]), me);
            auto sameNbr = [&](label k) {
                const std::size_t e = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)]);
                return !doneEdge[e] && nbrOf(e, me) == nbr0;
            };
            label endFp = startFp;
            if (nbr0 != -1) {
                const label initFp = startFp;
                while (true) {
                    const label prevFp = (startFp - 1 + nfe) % nfe;
                    if (prevFp == initFp)
                        throw std::runtime_error("addPatchCellLayer: problem walking the edge string");
                    if (!sameNbr(prevFp)) break;
                    startFp = prevFp;
                }
                endFp = startFp;
                while (true) {
                    const label nextFp = (endFp + 1) % nfe;
                    if (!sameNbr(nextFp)) break;
                    endFp = nextFp;
                }
            }
            const auto& fv = lf[pf];
            const label fs = static_cast<label>(fv.size());
            const label nStr = endFp >= startFp ? endFp - startFp + 2 : endFp + fs - startFp + 2;
            std::vector<label> sv(static_cast<std::size_t>(nStr));
            label k = startFp;
            for (label i = 0; i < nStr - 1; ++i) {
                sv[static_cast<std::size_t>(i)] = fv[static_cast<std::size_t>(k)];
                doneEdge[static_cast<std::size_t>(fEdges[static_cast<std::size_t>(k)])] = 1;
                k = (k + 1) % fs;
            }
            sv.back() = fv[static_cast<std::size_t>(k)];
            const std::size_t startEdge = static_cast<std::size_t>(fEdges[static_cast<std::size_t>(startFp)]);
            const label nbrF = nbrOf(startEdge, me);
            for (label i = 0; i < nLayers; ++i) {
                std::vector<label> nf;
                auto addVertex = [&](label p) {
                    if (nf.empty() || (nf.back() != p && nf.front() != p)) nf.push_back(p);
                };
                for (label v : sv)
                    addVertex(i == 0 ? meshPoints[static_cast<std::size_t>(v)]
                                     : addedPoints[static_cast<std::size_t>(v)][static_cast<std::size_t>(i) - 1]);
                for (auto it = sv.rbegin(); it != sv.rend(); ++it)
                    addVertex(addedPoints[static_cast<std::size_t>(*it)][static_cast<std::size_t>(i)]);
                if (nf.size() < 3) continue;
                if (!ppFlip[pf]) {
                    // (extrude_ == ppFlip: reversed; extrude_ is true.)
                } else {
                    nf = reverseFace(nf);
                }
                {
                    std::set<label> u(nf.begin(), nf.end());
                    if (u.size() != nf.size())
                        throw std::runtime_error("addPatchCellLayer: side face with duplicate vertices");
                }
                TopoFace t;
                t.v = std::move(nf);
                t.own = addedCells[pf][static_cast<std::size_t>(i)];
                if (nbrF == -1) {
                    t.patch = edgePatchID[startEdge];
                    t.master = edgeToFace[startEdge];
                } else {
                    t.nei = addedCells[static_cast<std::size_t>(nbrF)][static_cast<std::size_t>(i)];
                    if (t.own > t.nei) throw std::runtime_error("addPatchCellLayer: side face owner above neighbour");
                }
                faces.push_back(std::move(t));
                const label ez = edgeToZone[startEdge];
                tZone.push_back(ez);
                tFlip.push_back(ez != -1 && !edgeToFlip[startEdge] ? 1 : 0);
            }
        }
    }
    // findDuplicatedPoints: from the cells on the extruded side of the zone
    // faces, through the faces (not the zone faces) sharing their points,
    // every face using a patch point moves to its last layer point.
    {
        std::vector<std::vector<char>> mark(static_cast<std::size_t>(nF0));
        std::vector<char> affected(static_cast<std::size_t>(mesh.nCells), 0);
        for (std::size_t f = 0; f < nF; ++f) {
            const label mf = ppFaces[f];
            auto& m = mark[static_cast<std::size_t>(mf)];
            m.assign(lf[f].size(), 1);
            if (ppFlip[f])
                affected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mf)])] = 1;
            else if (mf < nIF0)
                affected[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(mf)])] = 1;
        }
        std::vector<std::vector<label>> cellsF(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < nF0; ++f) {
            cellsF[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
            if (f < nIF0) cellsF[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        }
        while (true) {
            std::vector<char> newAffected(static_cast<std::size_t>(mesh.nCells), 0);
            label nChanged = 0;
            for (label c = 0; c < mesh.nCells; ++c) {
                if (!affected[static_cast<std::size_t>(c)]) continue;
                std::set<label> minPV;
                for (label f : cellsF[static_cast<std::size_t>(c)]) {
                    const auto& m = mark[static_cast<std::size_t>(f)];
                    for (std::size_t k = 0; k < m.size(); ++k)
                        if (m[k]) minPV.insert(mesh.face(f)[k]);
                }
                for (label f : cellsF[static_cast<std::size_t>(c)]) {
                    const label oldN = nChanged;
                    const label n = mesh.faceSize(f);
                    for (label k = 0; k < n; ++k) {
                        if (!minPV.count(mesh.face(f)[k])) continue;
                        auto& m = mark[static_cast<std::size_t>(f)];
                        m.resize(static_cast<std::size_t>(n), 0);
                        if (!m[static_cast<std::size_t>(k)]) {
                            m[static_cast<std::size_t>(k)] = 1;
                            ++nChanged;
                        }
                    }
                    if (!isPp[static_cast<std::size_t>(f)] && nChanged > oldN) {
                        newAffected[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] = 1;
                        if (f < nIF0)
                            newAffected[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] = 1;
                    }
                }
            }
            if (nChanged == 0) break;
            affected = newAffected;
        }
        for (label f = 0; f < nF0; ++f) {
            const auto& m = mark[static_cast<std::size_t>(f)];
            if (isPp[static_cast<std::size_t>(f)] || m.empty()) continue;
            TopoFace& t = faces[static_cast<std::size_t>(f)];
            for (std::size_t k = 0; k < m.size(); ++k) {
                if (!m[k]) continue;
                const label lp = pointMap[static_cast<std::size_t>(t.v[k])];
                if (lp >= 0) t.v[k] = addedPoints[static_cast<std::size_t>(lp)].back();
            }
        }
    }

    ZoneExtrusion r;
    TopoResult tr = changeMesh(ext, faces, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                               std::vector<char>(ext.points.size(), 0));
    r.out = std::move(tr.mesh);
    r.outPts = std::move(outPts);
    r.ox.patches = extras.patches;
    for (std::size_t z = 0; z < extras.cellZones.size(); ++z) {
        io::Zone nz{extras.cellZones[z].name, extras.cellZones[z].type, {}, {}};
        for (label c = 0; c < ext.nCells; ++c)
            if (cellZone[static_cast<std::size_t>(cellMaster[static_cast<std::size_t>(c)])] == static_cast<label>(z))
                nz.labels.push_back(c);
        r.ox.cellZones.push_back(std::move(nz));
    }
    for (std::size_t z = 0; z < extras.pointZones.size(); ++z) {
        io::Zone nz{extras.pointZones[z].name, extras.pointZones[z].type, {}, {}};
        for (std::size_t p = 0; p < r.outPts.size(); ++p)
            if (pointZone[static_cast<std::size_t>(pointMaster[p])] == static_cast<label>(z))
                nz.labels.push_back(static_cast<label>(p));
        r.ox.pointZones.push_back(std::move(nz));
    }
    {
        std::vector<std::pair<label, char>> newZone(static_cast<std::size_t>(r.out.nFaces()), {-1, 0});
        for (std::size_t fi = 0; fi < faces.size(); ++fi) {
            const label nf = tr.reverseFaceMap[fi];
            if (nf >= 0) newZone[static_cast<std::size_t>(nf)] = {tZone[fi], tFlip[fi]};
        }
        for (const io::Zone& z : extras.faceZones) r.ox.faceZones.push_back({z.name, z.type, {}, {}});
        for (label f = 0; f < r.out.nFaces(); ++f) {
            const auto [z, fl] = newZone[static_cast<std::size_t>(f)];
            if (z < 0) continue;
            r.ox.faceZones[static_cast<std::size_t>(z)].labels.push_back(f);
            r.ox.faceZones[static_cast<std::size_t>(z)].flipMap.push_back(fl != 0);
        }
    }
    // addedCells: the owners of the layer faces above the first (v2412 also
    // for the top face, which an internal zone face's cell owns).
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t i = 1; i < layerFaces[f].size(); ++i)
            r.added.push_back(
                r.out.owner[static_cast<std::size_t>(tr.reverseFaceMap[static_cast<std::size_t>(layerFaces[f][i])])]);
    return r;
}

}  // namespace

int runExtrudeMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela extrudeMesh [-case <dir>] [-dict <file>]\n"
                             "Extrude the faces of patches of another case into layers of cells\n"
                             "(system/extrudeMeshDict), as OpenFOAM's extrudeMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela extrudeMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const bool of13 = io::foundationDialect();
        const bool esi2412 = !of13 && io::esiVersion() >= 2412;
        // OpenFOAM 13 (systemDict): -dict names a file in system/ when it is
        // a plain name, a directory holding extrudeMeshDict, or a path from
        // the case; the log names it as given.
        std::string shownDict = "extrudeMeshDict";
        if (of13 && !dictPath.empty()) {
            const fs::path given(dictPath);
            fs::path probe = given.is_absolute() ? given : root / given;
            shownDict = dictPath;
            if (fs::is_directory(probe)) {
                shownDict = (given / "extrudeMeshDict").string();
                dictPath = (probe / "extrudeMeshDict").string();
            } else if (given.has_parent_path() || given.is_absolute()) {
                dictPath = probe.string();
            } else {
                dictPath = (root / "system" / given).string();
            }
        } else if (dictPath.empty())
            dictPath = (root / "system" / "extrudeMeshDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (root / dictPath).string();
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, po);

        const std::string from = dict.get<std::string>("constructFrom");
        if (from == "surface" && of13) io::refuse(kTool, "constructFrom surface on an OpenFOAM 13 case");
        if (from == "surface") return extrudeSurface(dict, root, caseDir);
        if (from != "patch" && from != "mesh") io::refuse(kTool, "constructFrom " + from);
        // constructFrom mesh: the layers are added to the source mesh itself
        // (addPatchCellLayer on a copy of it): old points, cells and faces
        // keep their order, the extruded faces become internal, the new ones
        // follow (faces renumbered upper-triangular, patch by patch).
        const bool meshMode = from == "mesh";
        if (dict.get<bool>("mergeFaces")) io::refuse(kTool, "mergeFaces true");
        // Edges shorter than mergeTol of the bounding box's smallest
        // dimension get collapsed (refused below when there are any).
        const double mergeTol = dict.getOrDefault<double>("mergeTol", 1e-4);
        std::string src = dict.get<std::string>("sourceCase");
        std::string srcShown = src;
        if (src == "$FOAM_CASE" || src == "${FOAM_CASE}" || src == "." || (esi2412 && src == "<case>")) {
            srcShown = fs::absolute(root).lexically_normal().string();
            if (srcShown.size() > 1 && srcShown.back() == '/') srcShown.pop_back();
        }
        if (src == "$FOAM_CASE" || src == "${FOAM_CASE}" || src == "<case>") src = caseDir;
        if (fs::path(src).is_relative()) src = (root / src).string();
        // The mesh is written in the case's format but at the source case's
        // writePrecision (points too: no 10-digit minimum).
        io::WriteOptions wo = io::readControlDict(caseDir).writeOptions();
        wo.precision = io::readControlDict(src).writeOptions().precision;
        wo.pointsMinPrecision = 0;
        // v2412 constructFrom mesh: sourceFaceZones (when there are no
        // sourcePatches) extrude zone faces inside the mesh.
        const bool zoneMode = !dict.found("sourcePatches") && dict.found("sourceFaceZones");
        if (zoneMode && !(esi2412 && meshMode)) io::refuse(kTool, "extrusion from sourceFaceZones");
        auto sourcePatches = dict.get<std::vector<std::string>>(zoneMode ? "sourceFaceZones" : "sourcePatches");
        // v2412: the items are a wordRes (quoted ones regular expressions),
        // matched against patch names and groups (polyBoundaryMesh::indices,
        // sorted; nothing matched is no error).
        std::vector<std::pair<bool, std::string>> sourceMatchers;  // (regex, text)
        if (esi2412) {
            const io::TokenList& toks = dict.lookupStream(zoneMode ? "sourceFaceZones" : "sourcePatches");
            std::size_t i = 0;
            if (i < toks.size() && toks[i].isLabel()) ++i;
            if (i < toks.size() && toks[i].isPunct('(')) ++i;
            for (; i < toks.size() && !toks[i].isPunct(')'); ++i) {
                if (toks[i].type == io::Token::Type::String)
                    sourceMatchers.emplace_back(true, toks[i].text);
                else if (toks[i].isWord())
                    sourceMatchers.emplace_back(false, toks[i].text);
                else
                    throw std::runtime_error("sourcePatches: expected a name, found '" + toks[i].toString() + "'");
            }
        }
        const std::string exposed = meshMode ? std::string() : dict.get<std::string>("exposedPatchName");
        const bool flip = dict.get<bool>("flipNormals");
        if (flip && meshMode) throw std::runtime_error("Flipping normals not supported for extrusions from mesh.");
        // OpenFOAM 13: extrudeModel is a sub-dictionary (type and
        // coefficients, nLayers and expansionRatio included) or a name with
        // optional <model>Coeffs, nLayers and expansionRatio read from the
        // coefficients (wedge and plane: one layer).
        const io::Dictionary* modelDict = of13 ? dict.findDict("extrudeModel") : nullptr;
        const std::string model =
            modelDict ? modelDict->get<std::string>("type") : dict.get<std::string>("extrudeModel");
        // The model's coefficients: <model>Coeffs (sectorCoeffs for wedge in
        // v1912), else the dictionary itself.
        const std::string coeffsName = (model == "wedge" && !of13 ? std::string("sector") : model) + "Coeffs";
        const io::Dictionary* coeffsPtr = modelDict ? modelDict : dict.findDict(coeffsName);
        const io::Dictionary& coeffs = coeffsPtr ? *coeffsPtr : dict;
        if (of13 && model != "wedge" && model != "plane" && model != "linearNormal" && model != "linearDirection" &&
            model != "path")
            io::refuse(kTool, "extrudeModel " + model);
        const bool single = of13 && (model == "wedge" || model == "plane");
        // The wedge model always makes one layer.
        const label nLayers = model == "wedge" || single ? 1
                              : of13                     ? coeffs.get<label>("nLayers")
                                                         : dict.getOrDefault<label>("nLayers", 1);
        const double ratio = single ? 1.0
                             : of13 ? coeffs.get<double>("expansionRatio")
                                    : dict.getOrDefault<double>("expansionRatio", 1.0);
        if (nLayers < 1) io::refuse(kTool, "nLayers below 1");
        // Info follows the last Time read: the case's until the source
        // case's Time is made (after the "Extruding ... on mesh" line), then
        // the source case's (its writePrecision sets the stream precision).
        io::WriteOptions caseWo = io::readControlDict(caseDir).writeOptions();
        const int casePrec = caseWo.precision > 0 ? caseWo.precision : 6;
        int infoPrec = casePrec;
        auto num = [&](double v) {
            std::ostringstream o;
            o.precision(infoPrec);
            o << v;
            return o.str();
        };
        auto vec = [&](const D3& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };

        std::cout << "Create time\n\n";
        if (of13) {
            printTimeDefaults(caseDir);
            // (OpenFOAM 14: a blank line more before the selection)
            std::cout << "Reading \"" << shownDict << "\"\n\n"
                      << (io::foundationVersion() >= 14 ? "\n" : "") << "Selecting extrudeModel " << model
                      << "\nExtruding from " << (meshMode ? "mesh" : "patch") << " using model " << model << "\n";
            if (flip) std::cout << "Flipping normals before extruding\n";
            if (mergeTol > 0)
                std::cout << "Collapsing edges < " << num(mergeTol) << " of bounding box\n";
            else
                std::cout << "Not collapsing any edges after extrusion\n";
            std::cout << "\n";
        } else {
            printOptimisationSwitches(io::readControlDict(caseDir), kTool);
            std::cout << "Create mesh for time = 0\n\nSelecting extrudeModel " << model << "\n";
            if (esi2412) {
                // (extrudeModel's DebugInfo: on in v2412's etc/controlDict.)
                // (Kept alive: findDict points into it.)
                const io::Dictionary control2412 = io::readDictionary((root / "system" / "controlDict").string(), po);
                if (const io::Dictionary* ds = control2412.findDict("DebugSwitches"))
                    if (ds->found("extrudeModel")) io::refuse(kTool, "DebugSwitches extrudeModel");
                io::Dictionary shown = coeffs;
                spaceDictEntries(shown, caseWo, false);
                std::string t;
                io::writeDictionary(t, shown, 4, caseWo);
                std::cout << "Selected extrudeModel for " << (model == "wedge" ? std::string("sector") : model)
                          << " using coeffs \n{\n"
                          << t << "}\n\n";
                // (wedge: nLayers other than 1 is reset, with a warning)
                if (model == "wedge" && dict.found("nLayers") && dict.get<label>("nLayers") != 1) {
                    const int a = extrudeDictStartLine(dict), b = extrudeDictEndLine(dict);
                    std::cout << "--> FOAM Warning : \n    From Foam::extrudeModels::wedge::wedge(const "
                                 "Foam::dictionary&)\n    in file wedge/wedge.C at line 53\n    Reading \""
                              << (shownDict == "extrudeMeshDict" ? std::string("system/extrudeMeshDict") : shownDict)
                              << "\""
                              << (a < 0   ? std::string()
                                  : a < b ? " at line " + std::to_string(a) + " to " + std::to_string(b)
                                          : " at line " + std::to_string(a))
                              << "\n    Expected nLayers (if specified) to be 1\n";
                }
                std::cout << "Extruding from " << (meshMode ? "mesh" : "patch") << " using model " << model << "\n";
                if (flip) std::cout << "Flipping normals before extruding\n";
                if (mergeTol > 0)
                    std::cout << "Collapsing edges < " << num(mergeTol) << " of bounding box\n";
                else
                    std::cout << "Not collapsing any edges after extrusion\n";
                std::cout << "\n";
            }
        }
        io::MeshExtras extras;
        const std::string srcMeshDir = io::polyMeshDir(src);
        // (constructFrom mesh: OpenFOAM writes dummy fvSchemes/fvSolution
        // files when the case has none; OpenFOAM 13 does not.)
        if (meshMode && !of13)
            for (const char* f : {"fvSchemes", "fvSolution"})
                if (!fs::exists(root / "system" / f))
                    io::refuse(kTool, std::string("constructFrom mesh without system/") + f);
        if (meshMode)
            for (const char* f : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"})
                if (fs::exists(fs::path(srcMeshDir) / f) || fs::exists(fs::path(srcMeshDir) / (std::string(f) + ".gz")))
                    io::refuse(kTool, "constructFrom mesh with refinement data (" + std::string(f) + ")");
        const PolyMesh mesh = io::readPolyMesh(srcMeshDir, &extras);
        // Points in double precision (Vec3 may be single).
        std::vector<D3> pts;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((fs::path(srcMeshDir) / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            const std::vector<double> xyz = lx.readScalarList(3);
            for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) pts.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
        }
        auto patchIndex = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        const label exposedPatch = meshMode ? -1 : patchIndex(exposed);
        if (!meshMode && exposedPatch < 0)
            throw std::runtime_error("Cannot find patch " + exposed + " in the source mesh.");

        // The extruded faces, their source patches and local points.
        std::vector<label> faces, facePatch, sourceIds;
        std::vector<char> faceFlips;  // sourceFaceZones: the zone flips
        if (zoneMode) {
            // zoneFaces: the matching zones in zone order, their faces and
            // flips in zone order.
            for (const io::Zone& z : extras.faceZones) {
                bool hit = false;
                for (const auto& sm : sourceMatchers)
                    if (sm.first ? std::regex_match(z.name, std::regex(sm.second, std::regex::extended))
                                 : z.name == sm.second)
                        hit = true;
                if (!hit) continue;
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    faces.push_back(z.labels[i]);
                    facePatch.push_back(-1);
                    faceFlips.push_back(i < z.flipMap.size() && z.flipMap[i] ? 1 : 0);
                }
            }
            if (faces.empty()) io::refuse(kTool, "sourceFaceZones matching no faces");
        } else if (esi2412) {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                bool hit = false;
                for (const auto& sm : sourceMatchers) {
                    const bool isRe = sm.first;
                    const std::string& text = sm.second;
                    auto m = [&](const std::string& n) {
                        return isRe ? std::regex_match(n, std::regex(text, std::regex::extended)) : n == text;
                    };
                    if (m(mesh.patches[p].name)) hit = true;
                    for (const std::string& g : extras.patches[p].groups)
                        if (m(g)) hit = true;
                }
                if (hit) sourceIds.push_back(static_cast<label>(p));
            }
        } else {
            for (const std::string& sp : sourcePatches) {
                const label p = patchIndex(sp);
                if (p < 0) throw std::runtime_error("Cannot find patch " + sp + " in the source mesh.");
                sourceIds.push_back(p);
            }
        }
        for (const label p : sourceIds) {
            if (zoneMode) break;
            for (label i = 0; i < mesh.patches[static_cast<std::size_t>(p)].size; ++i) {
                faces.push_back(mesh.patches[static_cast<std::size_t>(p)].start + i);
                facePatch.push_back(p);
            }
        }
        const std::size_t nF = faces.size();
        std::map<label, label> localOf;
        std::vector<label> localPoints;
        std::vector<std::vector<label>> lf(nF);  // faces in local points
        for (std::size_t f = 0; f < nF; ++f) {
            const label* v = mesh.face(faces[f]);
            std::vector<label> gv(v, v + mesh.faceSize(faces[f]));
            if (flip) std::reverse(gv.begin() + 1, gv.end());
            for (label g : gv) {
                auto [it, added] = localOf.emplace(g, static_cast<label>(localPoints.size()));
                if (added) localPoints.push_back(g);
                lf[f].push_back(it->second);
            }
        }
        const std::size_t nP = localPoints.size();
        // Point normals: the normalised sum of the unit face normals.
        std::vector<D3> normals(nP);
        for (std::size_t f = 0; f < nF; ++f) {
            std::vector<D3> fp;
            for (label q : lf[f]) fp.push_back(pts[static_cast<std::size_t>(localPoints[static_cast<std::size_t>(q)])]);
            D3 n = unit(areaVector(fp));
            if (!faceFlips.empty() && faceFlips[f]) n = -1.0 * n;
            for (label q : lf[f]) normals[static_cast<std::size_t>(q)] = normals[static_cast<std::size_t>(q)] + n;
        }
        for (D3& n : normals) n = unit(n);

        // The layers' points.
        std::vector<D3> outPts(nP);
        for (std::size_t i = 0; i < nP; ++i) outPts[i] = pts[static_cast<std::size_t>(localPoints[i])];
        std::function<D3(const D3&, const D3&, label)> layerPoint;
        auto sumThickness = [&](label k) {
            if (ratio == 1) return static_cast<double>(k) / static_cast<double>(nLayers);
            return (1 - std::pow(ratio, static_cast<double>(k))) / (1 - std::pow(ratio, static_cast<double>(nLayers)));
        };
        if (model == "linearNormal" || (of13 && model == "plane")) {
            const double t = coeffs.get<double>("thickness");
            if (of13 && t <= 0) throw std::runtime_error("thickness should be positive : " + num(t));
            if (of13 && coeffs.getOrDefault<double>("firstCellThickness", 0.0) != 0.0)
                io::refuse(kTool, "linearNormal firstCellThickness on an OpenFOAM 13 case");
            layerPoint = [&, t](const D3& p, const D3& n, label k) { return p + (t * sumThickness(k)) * n; };
        } else if (model == "linearDirection") {
            const Vec3 d = coeffs.get<Vec3>("direction");
            const D3 dir = unit({d.x, d.y, d.z});
            const double t = coeffs.get<double>("thickness");
            layerPoint = [&, t, dir](const D3& p, const D3&, label k) { return p + (t * sumThickness(k)) * dir; };
        } else if (model == "path" && of13) {
            // OpenFOAM 13 path: points move along a polyline (edgeMesh OBJ)
            // with a frame carried by reflecting the first normal at each
            // vertex; the point's offset from the first path point, in the
            // first frame, keeps its two cross-path components.
            const std::string pathName = coeffs.get<std::string>("path");
            std::string ext = fs::path(pathName).extension().string();
            if (ext == ".gz") ext = fs::path(pathName).stem().extension().string();
            if (ext != ".obj") io::refuse(kTool, "a path extrudeModel file that is not OBJ");
            const fs::path pathFile =
                fs::path(pathName).is_absolute() ? fs::path(pathName) : fs::path(caseDir) / pathName;
            const std::vector<D3> pp = readObjEdgePoints(io::readFileContents(pathFile.string()));
            if (pp.size() < 2) io::refuse(kTool, "a path with fewer than two points");
            const std::size_t nPath = pp.size();
            std::vector<double> distances(nPath, 0.0);
            std::vector<D3> directions(nPath), pathNormals(nPath);
            directions[0] = unit(pp[1] - pp[0]);
            {
                // The Cartesian axis most orthogonal to the first direction.
                double best = -1;
                int bestDir = 0;
                for (int c = 0; c < 3; ++c) {
                    D3 e;
                    (c == 0 ? e.x : c == 1 ? e.y : e.z) = 1;
                    const D3 x = cross(e, directions[0]);
                    const double o = dot(x, x);
                    if (o > best) {
                        best = o;
                        bestDir = c;
                    }
                }
                D3 e;
                (bestDir == 0 ? e.x : bestDir == 1 ? e.y : e.z) = 1;
                pathNormals[0] = e;
            }
            for (std::size_t i = 0; i + 1 < nPath; ++i) {
                const D3 d = pp[i + 1] - pp[i];
                distances[i + 1] = distances[i] + mag(d);
                directions[i + 1] = unit(d);
                pathNormals[i + 1] = pathNormals[i] - (2 * dot(directions[i], pathNormals[i])) * directions[i];
            }
            // Columns of the frame: T, (T^N)^T normalised..., B = T^N normalised.
            struct Frame {
                D3 t, tnt, b;
            };
            auto basis = [](const D3& t, const D3& n) {
                const D3 b = unit(cross(t, n));
                return Frame{t, unit(cross(b, t)), b};
            };
            const Frame f0 = basis(directions[0], pathNormals[0]);
            const double total = distances.back();
            layerPoint = [&, pp, distances, directions, pathNormals, f0, total, basis](const D3& p, const D3&,
                                                                                       label k) {
                const double d = sumThickness(k) * total;
                std::size_t frame = distances.size() - 1;
                for (std::size_t i = 0; i + 1 < distances.size(); ++i)
                    if (distances[i] <= d && d < distances[i + 1]) {
                        frame = i;
                        break;
                    }
                const D3 v = p - pp[0];
                // R0^T & v with the x component dropped.
                const double ly = dot(f0.tnt, v), lz = dot(f0.b, v);
                const Frame r = basis(directions[frame], pathNormals[frame]);
                const D3 rl{r.t.x * 0.0 + r.tnt.x * ly + r.b.x * lz, r.t.y * 0.0 + r.tnt.y * ly + r.b.y * lz,
                            r.t.z * 0.0 + r.tnt.z * ly + r.b.z * lz};
                return (pp[frame] + (d - distances[frame]) * directions[frame]) + rl;
            };
        } else if (model == "wedge" && of13 && !meshMode) {
            // OpenFOAM 13 sector, one layer: the point's offset from the axis
            // turned by -angle/2 (layer 0) or angle/2 about the axis.
            const Vec3 o = coeffs.get<Vec3>("axisPt"), ax = coeffs.get<Vec3>("axis");
            const D3 axisPt{o.x, o.y, o.z}, axis{ax.x, ax.y, ax.z};
            const double angle = coeffs.get<double>("angle") * M_PI / 180.0;
            layerPoint = [axisPt, axis, angle](const D3& p, const D3&, label k) {
                const double slice = k == 0 ? -angle / 2.0 : angle / 2.0;
                D3 d = p - axisPt;
                d = d - (axis.x * d.x + axis.y * d.y + axis.z * d.z) * axis;
                const double dMag = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
                const D3 edgePt = p - d;
                D3 r = edgePt;
                if (dMag > std::numeric_limits<double>::min()) {
                    const D3 u{d.x / dMag, d.y / dMag, d.z / dMag};
                    const D3 n{u.y * axis.z - u.z * axis.y, u.z * axis.x - u.x * axis.z, u.x * axis.y - u.y * axis.x};
                    r = r + (std::cos(slice) * d - (std::sin(slice) * dMag) * n);
                }
                return r;
            };
        } else if (model == "wedge" && !meshMode) {
            // Points turn about the axis by -angle/2 (layer 0) and angle/2
            // (layer 1).
            const Vec3 o = coeffs.get<Vec3>("point"), ax = coeffs.get<Vec3>("axis");
            const D3 origin{o.x, o.y, o.z}, axis = unit({ax.x, ax.y, ax.z});
            const double angle = coeffs.get<double>("angle") * M_PI / 180.0;
            for (const D3& n : normals)
                if (std::abs(n.x * axis.x + n.y * axis.y + n.z * axis.z) > 1e-6)
                    io::refuse(kTool, "a wedge whose patch is not parallel to the axis");
            static const bool projectWedge = std::getenv("VELA_EXTRUDE_WEDGE_PROJECT") != nullptr;
            layerPoint = [&, origin, axis, angle](const D3& p, const D3& n, label k) {
                // (Before 0.13 the point first lost its normal component about
                // the global origin, which moved patches off that plane.)
                D3 d = projectWedge ? p - (p.x * n.x + p.y * n.y + p.z * n.z) * n - origin : p - origin;
                const double th = -0.5 * angle + angle * sumThickness(k);
                // Rodrigues rotation of d about axis by th.
                const double c = std::cos(th), sn = std::sin(th);
                const D3 kxd{axis.y * d.z - axis.z * d.y, axis.z * d.x - axis.x * d.z, axis.x * d.y - axis.y * d.x};
                const double kd = axis.x * d.x + axis.y * d.y + axis.z * d.z;
                return origin + c * d + sn * kxd + (kd * (1 - c)) * axis;
            };
        } else {
            io::refuse(kTool, "extrudeModel " + model);
        }
        if (zoneMode) {
            if (model != "linearNormal" && model != "linearDirection")
                io::refuse(kTool, "extrusion from sourceFaceZones with extrudeModel " + model);
            std::cout << "Extruding faceZones " << sourcePatches.size() << "(";
            for (std::size_t i = 0; i < sourcePatches.size(); ++i)
                std::cout << (i ? " " : "")
                          << (sourceMatchers[i].first ? "\"" + sourcePatches[i] + "\"" : sourcePatches[i]);
            std::cout << ") on mesh \"" << srcShown << "\"\n\n";
            printOptimisationSwitches(io::readControlDict(src), kTool);
            std::cout << "Create mesh for time = 0\n\nAdding overall 0 processor patches.\n";
        } else if (of13 || esi2412) {
            std::cout << "Extruding patches ";
            if (of13 && sourcePatches.size() > 1) {
                // (OpenFOAM 13/14 write a list of words longer than one in
                // the long form.)
                std::cout << "\n" << sourcePatches.size() << "\n(\n";
                for (const std::string& n : sourcePatches) std::cout << n << "\n";
                std::cout << ")\n";
            } else {
                std::cout << sourcePatches.size() << "(";
                for (std::size_t i = 0; i < sourcePatches.size(); ++i)
                    std::cout << (i ? " " : "")
                              << (esi2412 && sourceMatchers[i].first ? "\"" + sourcePatches[i] + "\""
                                                                     : sourcePatches[i]);
                std::cout << ")";
            }
            std::cout << " on mesh \"" << srcShown << "\"\n\n";
            // (v2412: the source case's Time reports its switches again.)
            if (esi2412) printOptimisationSwitches(io::readControlDict(src), kTool);
            std::cout << "Create mesh for time = 0\n\nAdding overall 0 processor patches.\n";
        } else {
            std::cout << "Extruding patches " << sourcePatches.size() << " on mesh \"" << src << "\"\n";
        }
        infoPrec = wo.precision > 0 ? wo.precision : 6;  // the source case's Time from here
        for (std::size_t i = 0; i < nP; ++i)
            for (label k = 1; k <= nLayers; ++k) outPts.push_back(layerPoint(outPts[i], normals[i], k));
        if (of13 || esi2412) {
            double moved = 0;
            for (std::size_t i = 0; i < nP; ++i)
                moved = std::max(moved, mag(layerPoint(outPts[i], normals[i], 0) - outPts[i]));
            if (moved > (esi2412 ? 1e-15 : std::numeric_limits<double>::epsilon())) {
                if (model != "wedge" && model != "path")
                    io::refuse(kTool, "an extrudeModel whose layer 0 moves the patch points");
                std::cout << "Moving mesh to layer0 points since differ from original points - this can happen "
                             "for wedge extrusions.\n\n";
                if (model == "path")
                    for (std::size_t i = 0; i < nP; ++i) {
                        outPts[i] = layerPoint(outPts[i], normals[i], 0);
                        if (meshMode) pts[static_cast<std::size_t>(localPoints[i])] = outPts[i];
                    }
            }
        }
        if (model == "wedge") {
            for (std::size_t i = 0; i < nP; ++i) outPts[i] = layerPoint(outPts[i], normals[i], 0);
            // OpenFOAM then collapses edges shorter than a fraction of the
            // bounding box (points on the axis): refuse such meshes.
            D3 lo = outPts[0], hi = outPts[0];
            for (const D3& q : outPts) {
                lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
            }
            const double tol = 1e-4 * mag(hi - lo);
            for (std::size_t i = 0; i < nP && !of13; ++i)
                for (label k = 0; k < nLayers; ++k)
                    if (mag(outPts[static_cast<std::size_t>(k == 0 ? static_cast<label>(i)
                                                                   : static_cast<label>(nP) +
                                                                         static_cast<label>(i) * nLayers + k - 1)] -
                            outPts[static_cast<std::size_t>(static_cast<label>(nP) + static_cast<label>(i) * nLayers +
                                                            k)]) < tol)
                        io::refuse(kTool, "a wedge with points on its axis (OpenFOAM collapses those edges)");
        }
        PolyMesh out;
        io::MeshExtras ox;
        std::vector<label> zoneAdded;
        if (zoneMode) {
            std::vector<D3> layerPts(outPts.begin() + static_cast<std::ptrdiff_t>(nP), outPts.end());
            ZoneExtrusion zx =
                extrudeFaceZones2412(mesh, extras, pts, faces, faceFlips, localPoints, lf, layerPts, nLayers);
            out = std::move(zx.out);
            ox = std::move(zx.ox);
            outPts = std::move(zx.outPts);
            zoneAdded = std::move(zx.added);
        } else {
            // Old points and cells (constructFrom mesh: the whole source mesh).
            const label nOldPoints = meshMode ? static_cast<label>(pts.size()) : static_cast<label>(nP);
            const label nOldCells = meshMode ? mesh.nCells : 0;
            auto P = [&](label local, label layer) -> label {
                if (layer == 0) return meshMode ? localPoints[static_cast<std::size_t>(local)] : local;
                return nOldPoints + local * nLayers + (layer - 1);
            };
            auto C = [&](std::size_t f, label layer) { return nOldCells + static_cast<label>(f) * nLayers + layer; };

            // Patch edges: (a, b) sorted -> faces using it (with a -> b in face order).
            std::map<std::pair<label, label>, std::vector<std::tuple<std::size_t, label, label>>> edges;
            for (std::size_t f = 0; f < nF; ++f)
                for (std::size_t k = 0; k < lf[f].size(); ++k) {
                    const label a = lf[f][k], b = lf[f][(k + 1) % lf[f].size()];
                    edges[{std::min(a, b), std::max(a, b)}].emplace_back(f, a, b);
                }
            // Other boundary faces of the source mesh by edge (global points).
            std::map<std::pair<label, label>, label> edgePatch;
            {
                std::vector<bool> extruded(static_cast<std::size_t>(mesh.nFaces()), false);
                for (label f : faces) extruded[static_cast<std::size_t>(f)] = true;
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    for (label i = 0; i < mesh.patches[p].size; ++i) {
                        const label f = mesh.patches[p].start + i;
                        if (extruded[static_cast<std::size_t>(f)]) continue;
                        const label* v = mesh.face(f);
                        const label n = mesh.faceSize(f);
                        for (label k = 0; k < n; ++k) {
                            const label a = v[k], b = v[(k + 1) % n];
                            edgePatch.emplace(std::make_pair(std::min(a, b), std::max(a, b)), static_cast<label>(p));
                        }
                    }
            }

            // Source faces (not extruded) by edge: side faces take their face zone.
            std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
            {
                std::vector<bool> extruded(static_cast<std::size_t>(mesh.nFaces()), false);
                for (label f : faces) extruded[static_cast<std::size_t>(f)] = true;
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    if (extruded[static_cast<std::size_t>(f)]) continue;
                    const label* v = mesh.face(f);
                    const label n = mesh.faceSize(f);
                    for (label k = 0; k < n; ++k) {
                        const label a = v[k], b = v[(k + 1) % n];
                        edgeFaces[{std::min(a, b), std::max(a, b)}].push_back(f);
                    }
                }
            }
            std::vector<bool> zoned(static_cast<std::size_t>(mesh.nFaces()), false);
            for (const io::Zone& z : extras.faceZones)
                for (label f : z.labels) zoned[static_cast<std::size_t>(f)] = true;
            // The source face a side face on local edge (a, b) takes its zone from:
            // the one non-extruded face on that edge (none when there are several).
            auto sideSource = [&](label a, label b) -> label {
                const label ga = localPoints[static_cast<std::size_t>(a)],
                            gb = localPoints[static_cast<std::size_t>(b)];
                const auto it = edgeFaces.find({std::min(ga, gb), std::max(ga, gb)});
                if (it == edgeFaces.end()) return -1;
                if (it->second.size() == 1) return it->second[0];
                for (label f : it->second)
                    if (zoned[static_cast<std::size_t>(f)])
                        io::refuse(kTool,
                                   "a face zone on an edge shared by several faces next to the extruded patches");
                return -1;
            };
            struct OutFace {
                label owner, neighbour;
                std::vector<label> v;
                label source = -1;    // source face whose face zone this face takes
                bool toggle = false;  // its zone flip is the source face's flip toggled
            };
            // Side faces: toggled when the source face's owner is not the cell
            // under the side face's owner, and again for flipNormals.
            auto sideToggle = [&](label sf, std::size_t f) {
                return sf >= 0 && ((mesh.owner[static_cast<std::size_t>(sf)] !=
                                    mesh.owner[static_cast<std::size_t>(faces[f])]) != flip);
            };
            std::vector<OutFace> internal;
            std::vector<std::vector<OutFace>> byPatch(mesh.patches.size());
            std::vector<bool> isExtruded(static_cast<std::size_t>(mesh.nFaces()), false);
            for (label f : faces) isExtruded[static_cast<std::size_t>(f)] = true;
            if (meshMode) {
                // The source mesh's faces keep their zones; the extruded ones
                // become internal (owner: the old cell, neighbour: the first
                // layer's cell) and leave theirs.
                auto verts = [&](label f) {
                    const label* v = mesh.face(f);
                    return std::vector<label>(v, v + mesh.faceSize(f));
                };
                for (label f = 0; f < mesh.nInternalFaces(); ++f)
                    internal.push_back({mesh.owner[static_cast<std::size_t>(f)],
                                        mesh.neighbour[static_cast<std::size_t>(f)], verts(f), f});
                for (std::size_t f = 0; f < nF; ++f)
                    internal.push_back({mesh.owner[static_cast<std::size_t>(faces[f])], C(f, 0), verts(faces[f])});
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    for (label i = 0; i < mesh.patches[p].size; ++i) {
                        const label f = mesh.patches[p].start + i;
                        if (!isExtruded[static_cast<std::size_t>(f)])
                            byPatch[p].push_back({mesh.owner[static_cast<std::size_t>(f)], -1, verts(f), f});
                    }
            }
            auto quad = [&](label a, label b, label k) {
                return std::vector<label>{P(a, k), P(b, k), P(b, k + 1), P(a, k + 1)};
            };
            for (std::size_t f = 0; f < nF; ++f) {
                for (label k = 0; k + 1 < nLayers; ++k) {
                    std::vector<label> v;
                    for (label q : lf[f]) v.push_back(P(q, k + 1));
                    internal.push_back({C(f, k), C(f, k + 1), v});
                }
            }
            for (const auto& [key, users] : edges) {
                if (users.size() > 2) io::refuse(kTool, "an edge shared by more than two extruded faces");
                if (users.size() == 2) {
                    auto u0 = users[0], u1 = users[1];
                    if (std::get<0>(u1) < std::get<0>(u0)) std::swap(u0, u1);
                    const auto [f1, a, b] = u0;
                    const std::size_t f2 = std::get<0>(u1);
                    const label sf = sideSource(a, b);
                    const bool t = sideToggle(sf, f1);
                    for (label k = 0; k < nLayers; ++k) internal.push_back({C(f1, k), C(f2, k), quad(a, b, k), sf, t});
                }
            }
            std::sort(internal.begin(), internal.end(), [](const OutFace& x, const OutFace& y) {
                return std::tie(x.owner, x.neighbour) < std::tie(y.owner, y.neighbour);
            });
            // Boundary faces.
            for (std::size_t f = 0; f < nF; ++f) {
                std::vector<label> top;
                for (label q : lf[f]) top.push_back(P(q, nLayers));
                byPatch[static_cast<std::size_t>(facePatch[f])].push_back({C(f, nLayers - 1), -1, top, faces[f]});
            }
            for (std::size_t f = 0; f < nF && !meshMode; ++f) {
                std::vector<label> bottom{lf[f][0]};
                for (std::size_t k = lf[f].size() - 1; k > 0; --k) bottom.push_back(lf[f][k]);
                byPatch[static_cast<std::size_t>(exposedPatch)].push_back({C(f, 0), -1, bottom, faces[f], true});
            }
            for (std::size_t f = 0; f < nF; ++f)
                for (std::size_t e = 0; e < lf[f].size(); ++e) {
                    const label a = lf[f][e], b = lf[f][(e + 1) % lf[f].size()];
                    if (edges.at({std::min(a, b), std::max(a, b)}).size() != 1) continue;
                    const label ga = localPoints[static_cast<std::size_t>(a)],
                                gb = localPoints[static_cast<std::size_t>(b)];
                    const auto it = edgePatch.find({std::min(ga, gb), std::max(ga, gb)});
                    if (it == edgePatch.end()) throw std::runtime_error("open edge of the extruded patches");
                    // (v2412 aborts in polyTopoChange when side faces would go
                    // to a coupled patch.)
                    if (esi2412) {
                        const std::string& st = mesh.patches[static_cast<std::size_t>(it->second)].type;
                        // (AMI patches take them: no face ordering.)
                        if ((st.rfind("cyclic", 0) == 0 && st != "cyclicAMI" && st != "cyclicACMI") ||
                            st == "processor")
                            io::refuse(kTool, "side faces on the coupled patch " +
                                                  mesh.patches[static_cast<std::size_t>(it->second)].name +
                                                  " (OpenFOAM v2412 aborts)");
                    }
                    const label sf = sideSource(a, b);
                    bool t = sideToggle(sf, f);
                    if (esi2412 && sf >= 0) {
                        // v2412 addPatchCellLayer::globalEdgeInfo: the zone flip
                        // of the source face against the mesh edge (low to high
                        // point label), then inverted for the side face.
                        const label* v = mesh.face(sf);
                        const label n = mesh.faceSize(sf);
                        bool lowToHigh = false;
                        for (label k = 0; k < n; ++k)
                            if (v[k] == std::min(ga, gb) && v[(k + 1) % n] == std::max(ga, gb)) lowToHigh = true;
                        t = lowToHigh;
                    }
                    for (label k = 0; k < nLayers; ++k)
                        byPatch[static_cast<std::size_t>(it->second)].push_back({C(f, k), -1, quad(a, b, k), sf, t});
                }

            out.nCells = nOldCells + static_cast<label>(nF) * nLayers;
            if (meshMode) outPts.erase(outPts.begin(), outPts.begin() + static_cast<std::ptrdiff_t>(nP));
            if (meshMode) outPts.insert(outPts.begin(), pts.begin(), pts.end());
            for (const D3& p : outPts)
                out.points.emplace_back(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z));
            out.faceOffsets.push_back(0);
            std::vector<std::pair<label, bool>> outSource;
            auto add = [&](const OutFace& of) {
                outSource.emplace_back(of.source, of.toggle);
                out.faceVertices.insert(out.faceVertices.end(), of.v.begin(), of.v.end());
                out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
                out.owner.push_back(of.owner);
                if (of.neighbour >= 0) out.neighbour.push_back(of.neighbour);
            };
            for (const OutFace& of : internal) add(of);
            ox.topoChangeNote = of13;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                Patch np = mesh.patches[p];
                np.start = out.nFaces();
                np.size = static_cast<label>(byPatch[p].size());
                for (const OutFace& of : byPatch[p]) add(of);
                io::PatchInfo info = extras.patches[p];
                const bool extrudedSide =
                    static_cast<label>(p) == exposedPatch ||
                    std::find(facePatch.begin(), facePatch.end(), static_cast<label>(p)) != facePatch.end();
                // OpenFOAM 13 changes the exposed patch and the source patch
                // (when it is the only one) only.
                const bool frontBack = of13 ? (static_cast<label>(p) == exposedPatch ||
                                               (sourcePatches.size() == 1 && np.name == sourcePatches[0]))
                                            : extrudedSide;
                const std::string sideType = model == "wedge" ? "wedge" : (of13 && model == "plane") ? "empty" : "";
                if (!sideType.empty() && frontBack) {
                    // The two sides become plain wedge (empty) patches.
                    np.type = sideType;
                    info = io::PatchInfo{};
                    info.name = np.name;
                    info.type = sideType;
                    info.dict.setText("type", sideType);
                    info.dict.setText("inGroups", (of13 ? "List<word> 1(" : "1(") + sideType + ")");
                    // (OpenFOAM 14 makes the new sides in no group.)
                    if (io::foundationVersion() >= 14) {
                        info.dict.remove("inGroups");
                        info.constructed = true;
                    }
                }
                out.patches.push_back(np);
                ox.patches.push_back(info);
            }
            // Zones. Cells take the zones of their source face's owner cell, the
            // layers of a point that of the point; faces that of their source face
            // (tops and bottoms: the extruded face; sides: the one other face on the
            // edge), with the flip rules above (bottoms toggle). Labels sorted.
            for (const io::Zone& z : extras.cellZones) {
                std::vector<bool> in(static_cast<std::size_t>(mesh.nCells), false);
                for (label c : z.labels) in[static_cast<std::size_t>(c)] = true;
                io::Zone nz{z.name, z.type, meshMode ? z.labels : std::vector<label>{}, {}};
                for (std::size_t f = 0; f < nF; ++f)
                    if (in[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(faces[f])])])
                        for (label k = 0; k < nLayers; ++k) nz.labels.push_back(C(f, k));
                std::sort(nz.labels.begin(), nz.labels.end());
                ox.cellZones.push_back(std::move(nz));
            }
            for (const io::Zone& z : extras.pointZones) {
                std::set<label> in(z.labels.begin(), z.labels.end());
                io::Zone nz{z.name, z.type, meshMode ? z.labels : std::vector<label>{}, {}};
                for (std::size_t i = 0; i < nP; ++i)
                    if (in.count(localPoints[i])) {
                        if (!meshMode) nz.labels.push_back(static_cast<label>(i));
                        for (label k = 1; k <= nLayers; ++k) nz.labels.push_back(P(static_cast<label>(i), k));
                    }
                std::sort(nz.labels.begin(), nz.labels.end());
                ox.pointZones.push_back(std::move(nz));
            }
            {
                std::vector<std::pair<label, bool>> zoneOf(static_cast<std::size_t>(mesh.nFaces()), {-1, false});
                for (std::size_t zi = 0; zi < extras.faceZones.size(); ++zi) {
                    const io::Zone& z = extras.faceZones[zi];
                    for (std::size_t i = 0; i < z.labels.size(); ++i)
                        zoneOf[static_cast<std::size_t>(z.labels[i])] = {static_cast<label>(zi),
                                                                         i < z.flipMap.size() && z.flipMap[i]};
                    ox.faceZones.push_back({z.name, z.type, {}, {}});
                }
                for (label f = 0; f < out.nFaces(); ++f) {
                    const auto [sf, toggle] = outSource[static_cast<std::size_t>(f)];
                    if (sf < 0) continue;
                    const auto [zi, fl] = zoneOf[static_cast<std::size_t>(sf)];
                    if (zi < 0) continue;
                    io::Zone& nz = ox.faceZones[static_cast<std::size_t>(zi)];
                    nz.labels.push_back(f);
                    nz.flipMap.push_back(fl != toggle);
                }
            }
        }
        {
            // OpenFOAM collapses edges shorter than mergeTol of the bounding
            // box's smallest dimension: refuse meshes that have any.
            D3 lo = outPts[0], hi = outPts[0];
            for (const D3& q : outPts) {
                lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
            }
            const D3 span = hi - lo;
            const double mergeDim = mergeTol * std::min({span.x, span.y, span.z});
            if (of13 || esi2412) {
                std::cout << "Mesh bounding box : " << vec(lo) << " " << vec(hi)
                          << "\n        with span : " << vec(span) << "\nMerge distance    : " << num(mergeDim)
                          << "\n\n";
                if (mergeDim > 0) collapseShortEdges13(out, outPts, ox, mergeDim, num, esi2412);
            }
            if (mergeDim > 0 && !of13)
                for (label f = 0; f < out.nFaces(); ++f) {
                    const label b = out.faceOffsets[static_cast<std::size_t>(f)];
                    const label n = out.faceOffsets[static_cast<std::size_t>(f) + 1] - b;
                    for (label i = 0; i < n; ++i)
                        if (mag(outPts[static_cast<std::size_t>(
                                    out.faceVertices[static_cast<std::size_t>(b + (i + 1) % n)])] -
                                outPts[static_cast<std::size_t>(out.faceVertices[static_cast<std::size_t>(b + i)])]) <
                            mergeDim)
                            io::refuse(kTool, "a mesh with edges shorter than mergeTol (OpenFOAM collapses them)");
                }
        }
        const fs::path outDir = root / "constant" / "polyMesh";
        std::string shownOut = of13 ? std::string("constant/region0") : outDir.string();
        if (esi2412) {
            // (mesh.objectPath(): the case's absolute path.)
            shownOut = fs::absolute(root).lexically_normal().string();
            while (shownOut.size() > 1 && shownOut.back() == '/') shownOut.pop_back();
            shownOut += "/constant/region0";
        }
        std::cout << "Writing mesh to \"" << shownOut << "\"\n\n";
        io::writePolyMesh(out, outDir.string(), wo, &ox, "constant/polyMesh");
        if (meshMode) {
            // The added cells, as cellSet addedCells.
            std::vector<label> added = zoneAdded;
            if (!zoneMode)
                for (label c = mesh.nCells; c < out.nCells; ++c) added.push_back(c);
            std::cout << "Writing added cells to cellSet addedCells\n\n";
            std::error_code ec;
            fs::create_directories(outDir / "sets", ec);
            std::string text = io::fileHeader("cellSet", "constant/polyMesh/sets", "addedCells", wo);
            if (of13) {
                // OpenFOAM 13: the labelHashSet (128 buckets, grown) copied
                // into the cellSet (same capacity), written in hash order
                // as "<label> " lines after a blank line.
                label cap = 128;
                for (std::size_t i = 1; i <= added.size(); ++i)
                    if (static_cast<double>(i) / static_cast<double>(cap) > 0.8) cap *= 2;
                const std::vector<label> order = labelHashSetOrder(labelHashSetOrder(added, 128), cap);
                text += "\n" + std::to_string(order.size()) + "\n(\n";
                for (label c : order) text += std::to_string(c) + " \n";
                text += ")";
            } else if (esi2412) {
                // v2412: the labelHashSet (128 buckets, grown) copied into
                // the cellSet (HashTable copy: sized 2*size), written in
                // hash order after a blank line (short lists inline).
                const std::vector<label> order =
                    labelHashSetOrder(labelHashSetOrder(added, 128), static_cast<label>(2 * added.size()));
                io::WriteOptions so = wo;
                so.binary = false;
                const std::size_t at = text.size();
                io::appendLabelList(text, order.data(), order.size(), so);
                io::foundationListGap(text, at, false);
                if (order.size() <= 10 && text.back() == '\n') text.pop_back();
            } else {
                // (A HashSet: written as text whatever the format.)
                io::WriteOptions so = wo;
                so.binary = false;
                io::appendLabelList(text, added.data(), added.size(), so);
            }
            text += io::fileFooter();
            io::writeFileContents((outDir / "sets" / "addedCells").string(), text, wo.compress);
        }
        std::cout << "End\n\n";
        // (OpenFOAM 13 writes no empty zone files.)
        if (ox.cellZones.empty() && !of13)
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, "constant/polyMesh");
        if (ox.faceZones.empty() && !of13)
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, "constant/polyMesh");
        if (ox.pointZones.empty() && !of13)
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, "constant/polyMesh");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela extrudeMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
