// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceFeatureExtract`: OpenFOAM v1912's surfaceFeatureExtract,
// reproduced from its observed output. For every surface named in
// system/surfaceFeatureExtractDict it writes the feature edges as
// constant/triSurface/<name>.eMesh and
// constant/extendedFeatureEdgeMesh/<name>.extendedFeatureEdgeMesh
// (plus the OBJ files of writeObj).
//
// Surfaces:
//  - OBJ: coordinates read as long double then rounded to double; each
//    "g" group is a region ("o" is ignored); faces are stably sorted by
//    region. Only triangles are accepted.
//  - STL (ASCII or binary): coordinates are single precision; solids with
//    the same name share a region; faces keep their file order. Points are
//    merged: all vertex occurrences sorted by (|p|^2, occurrence), each
//    compared with the earlier ones while the |p|^2 keys differ by at most
//    tol^2 (tol = 1e-13), merged when |p - q|^2 <= tol^2. A merged point
//    keeps the coordinates of its last occurrence.
//  - Local points are numbered by first use in the faces. Edges are
//    numbered face by face: a face's new edges sorted by their lowest
//    neighbouring face (edges with no neighbour last), oriented as in the
//    face; then edges with two or more faces come first, open edges last.
//
// Features (includedAngle a):
//  - Region edges: open edges, edges with more than two faces, and edges
//    between two regions (flat when the normals are within 0.1 degrees).
//    Other edges are features when n0.n1 < cos(180 - a); external
//    (convex) when (c1 - c0).n0 <= 0 for face centroids c.
//  - Initial order: region edges (open edges last), external, internal;
//    the final order regroups them as external, internal, flat, open,
//    multiply connected.
//  - Feature points: three or more feature edges, or two edges at an angle
//    sharper than the included angle; grouped convex, concave, mixed (each
//    by local label), then the other points by first use in the initial
//    edge order.
//  - The extended file's normals are numbered face by face over the
//    initial edges (faces of an edge with more than two faces in angular
//    order about the edge); featurePointEdges walk round the point from
//    its lowest surface edge, or are in surface edge order where the walk
//    fails.
//
// Refused: options whose output has not been matched (geometric-only
// tests, boxes, intersections, curvature/closeness/proximity, VTK output,
// extraction from feature files), nonManifoldEdges no with an edge of more
// than two faces, polygons, and trimFeatures cases whose result depends on
// an unmatched rule.
#include "vela/utilities/surface_feature_extract.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfaceFeatureExtract";
constexpr double kPi = 3.14159265358979323846;

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }
D3 unitv(D3 a) {
    const double m = mag(a);
    return m > 0 ? D3{a.x / m, a.y / m, a.z / m} : D3{};  // zero length: +0 components
}
bool operator==(D3 a, D3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

using Tri = std::array<int, 3>;

struct Surface {
    std::vector<D3> points;
    std::vector<Tri> faces;
    std::vector<int> region;
    std::vector<std::string> regionNames;  // empty name: not known
};

std::vector<std::string> splitWs(const std::string& line) {
    std::vector<std::string> t;
    std::istringstream is(line);
    std::string w;
    while (is >> w) t.push_back(w);
    return t;
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// ---- readers ---------------------------------------------------------------

Surface readObj(const std::string& text, const std::string& file) {
    Surface s;
    std::map<std::string, int> names;
    int cur = -1;
    bool facesBeforeGroup = false;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        const std::vector<std::string> t = splitWs(line);
        if (t.empty() || t[0][0] == '#') continue;
        if (t[0] == "v") {
            if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            double c[3];
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                const long double v = std::strtold(b, &end);
                if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
                c[k] = static_cast<double>(v);
            }
            s.points.push_back({c[0], c[1], c[2]});
        } else if (t[0] == "g") {
            const std::string nm = t.size() > 1 ? t[1] : "";
            if (facesBeforeGroup) io::refuse(kTool, file + ": faces before the first group");
            auto it = names.find(nm);
            if (it == names.end()) {
                it = names.emplace(nm, static_cast<int>(s.regionNames.size())).first;
                s.regionNames.push_back(nm);
            }
            cur = it->second;
        } else if (t[0] == "o") {
            continue;
        } else if (t[0] == "f") {
            std::vector<int> vs;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0' || v == 0) io::refuse(kTool, file + ": cannot read face vertex " + t[k]);
                const long n = static_cast<long>(s.points.size());
                const long i = v > 0 ? v - 1 : n + v;
                if (i < 0 || i >= n) io::refuse(kTool, file + ": face vertex " + t[k] + " out of range");
                vs.push_back(static_cast<int>(i));
            }
            if (vs.size() != 3) io::refuse(kTool, file + ": a face with " + std::to_string(vs.size()) + " vertices (only triangles are supported)");
            if (cur < 0) {
                facesBeforeGroup = true;
                if (s.regionNames.empty()) s.regionNames.push_back("");
                cur = 0;
            }
            s.faces.push_back({vs[0], vs[1], vs[2]});
            s.region.push_back(cur);
        } else {
            io::refuse(kTool, file + ": OBJ record '" + t[0] + "' is not supported");
        }
    }
    // Faces stably sorted by region.
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return s.region[a] < s.region[b]; });
    std::vector<Tri> f;
    std::vector<int> r;
    for (std::size_t i : order) {
        f.push_back(s.faces[i]);
        r.push_back(s.region[i]);
    }
    s.faces = std::move(f);
    s.region = std::move(r);
    return s;
}

// Merges STL vertex occurrences (3 per triangle) into points.
Surface mergeStl(const std::vector<std::array<D3, 3>>& tris, std::vector<int> region, std::vector<std::string> names) {
    const std::size_t n = tris.size() * 3;
    std::vector<D3> all(n);
    for (std::size_t f = 0; f < tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m) all[3 * f + m] = tris[f][m];
    std::vector<double> key(n);
    for (std::size_t i = 0; i < n; ++i) key[i] = all[i].x * all[i].x + all[i].y * all[i].y + all[i].z * all[i].z;
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return key[a] < key[b] || (key[a] == key[b] && a < b);
    });
    constexpr double tol = 1e-13;
    const double tsq = tol * tol;
    std::vector<std::size_t> rep(n);
    for (std::size_t s = 0; s < n; ++s) {
        const std::size_t i = order[s];
        std::size_t eq = n;
        for (std::size_t j = s; j-- > 0;) {
            const std::size_t pj = order[j];
            if (!(std::abs(key[pj] - key[i]) <= tsq)) break;
            const D3 d = all[i] - all[pj];
            if (d.x * d.x + d.y * d.y + d.z * d.z <= tsq) {
                eq = pj;
                break;
            }
        }
        rep[i] = eq == n ? i : rep[eq];
    }
    Surface out;
    std::vector<int> lab(n, -1);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t r = rep[i];
        if (lab[r] < 0) {
            lab[r] = static_cast<int>(out.points.size());
            out.points.push_back(all[i]);
        }
        out.points[static_cast<std::size_t>(lab[r])] = all[i];
    }
    for (std::size_t f = 0; f < tris.size(); ++f)
        out.faces.push_back({lab[rep[3 * f]], lab[rep[3 * f + 1]], lab[rep[3 * f + 2]]});
    out.region = std::move(region);
    out.regionNames = std::move(names);
    return out;
}

Surface readStl(const std::string& raw, const std::string& file) {
    std::vector<std::array<D3, 3>> tris;
    std::vector<int> region;
    std::vector<std::string> names;
    const bool ascii = raw.size() >= 5 && lower(raw.substr(0, 5)) == "solid" &&
                       raw.substr(0, std::min<std::size_t>(raw.size(), 1000)).find("facet") != std::string::npos;
    if (ascii) {
        std::map<std::string, int> idx;
        int cur = -1;
        std::vector<D3> vs;
        std::istringstream is(raw);
        std::string line;
        while (std::getline(is, line)) {
            const std::vector<std::string> t = splitWs(line);
            if (t.empty()) continue;
            const std::string k = lower(t[0]);
            if (k == "solid") {
                const std::string nm = t.size() > 1 ? t[1] : "";
                auto it = idx.find(nm);
                if (it == idx.end()) {
                    it = idx.emplace(nm, static_cast<int>(names.size())).first;
                    names.push_back(nm);
                }
                cur = it->second;
            } else if (k == "vertex") {
                if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
                float c[3];
                for (int m = 0; m < 3; ++m) {
                    const char* b = t[static_cast<std::size_t>(m) + 1].c_str();
                    char* end = nullptr;
                    const double v = std::strtod(b, &end);
                    if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
                    c[m] = static_cast<float>(v);
                }
                vs.push_back({c[0], c[1], c[2]});
            } else if (k == "endloop") {
                if (vs.size() != 3) io::refuse(kTool, file + ": a facet with " + std::to_string(vs.size()) + " vertices");
                if (cur < 0) io::refuse(kTool, file + ": facet outside a solid");
                tris.push_back({vs[0], vs[1], vs[2]});
                region.push_back(cur);
                vs.clear();
            }
        }
    } else {
        if (raw.size() < 84) io::refuse(kTool, file + ": not an STL file");
        std::uint32_t n = 0;
        std::memcpy(&n, raw.data() + 80, 4);
        if (raw.size() < 84 + 50 * static_cast<std::size_t>(n)) io::refuse(kTool, file + ": truncated binary STL");
        names.push_back("");
        for (std::uint32_t i = 0; i < n; ++i) {
            const char* p = raw.data() + 84 + 50 * static_cast<std::size_t>(i);
            float v[12];
            std::memcpy(v, p, 48);
            std::uint16_t attr = 0;
            std::memcpy(&attr, p + 48, 2);
            if (attr != 0) io::refuse(kTool, file + ": binary STL with facet attributes");
            tris.push_back({D3{v[3], v[4], v[5]}, D3{v[6], v[7], v[8]}, D3{v[9], v[10], v[11]}});
            region.push_back(0);
        }
    }
    return mergeStl(tris, std::move(region), std::move(names));
}

// ---- addressing ------------------------------------------------------------

struct Addressing {
    std::vector<D3> P;                      // local points
    std::vector<Tri> lf;                    // local faces
    std::vector<std::array<int, 2>> edges;  // local edges
    std::vector<std::vector<int>> ef;       // edge faces (face first, then neighbours ascending)
    std::vector<std::vector<int>> pe;       // point edges, ascending
    std::vector<std::array<int, 3>> fe;     // face edges
};

Addressing address(const Surface& s) {
    Addressing A;
    std::vector<int> lp(s.points.size(), -1);
    for (const Tri& f : s.faces) {
        Tri q{};
        for (int k = 0; k < 3; ++k) {
            const int v = f[static_cast<std::size_t>(k)];
            if (lp[static_cast<std::size_t>(v)] < 0) {
                lp[static_cast<std::size_t>(v)] = static_cast<int>(A.P.size());
                A.P.push_back(s.points[static_cast<std::size_t>(v)]);
            }
            q[static_cast<std::size_t>(k)] = lp[static_cast<std::size_t>(v)];
        }
        A.lf.push_back(q);
    }
    const std::size_t nf = A.lf.size();
    std::vector<std::vector<int>> pf(A.P.size());
    for (std::size_t fi = 0; fi < nf; ++fi)
        for (int v : A.lf[fi]) {
            auto& l = pf[static_cast<std::size_t>(v)];
            if (l.empty() || l.back() != static_cast<int>(fi)) l.push_back(static_cast<int>(fi));
        }
    auto hasEdge = [&](int g, int a, int b) {
        const Tri& q = A.lf[static_cast<std::size_t>(g)];
        return (q[0] == a || q[1] == a || q[2] == a) && (q[0] == b || q[1] == b || q[2] == b);
    };
    std::vector<std::array<int, 3>> fe(nf, {-1, -1, -1});
    std::vector<std::array<int, 2>> edges;
    std::vector<std::vector<int>> ef;
    for (std::size_t fi = 0; fi < nf; ++fi) {
        const Tri& f = A.lf[fi];
        struct Cand {
            int key, i, a, b;
            std::vector<int> nb;
        };
        std::vector<Cand> cand;
        for (int i = 0; i < 3; ++i) {
            if (fe[fi][static_cast<std::size_t>(i)] >= 0) continue;
            const int a = f[static_cast<std::size_t>(i)], b = f[static_cast<std::size_t>((i + 1) % 3)];
            std::vector<int> nb;
            for (int g : pf[static_cast<std::size_t>(a)])
                if (g != static_cast<int>(fi) && hasEdge(g, a, b)) nb.push_back(g);
            cand.push_back({nb.empty() ? std::numeric_limits<int>::max() : nb.front(), i, a, b, nb});
        }
        std::sort(cand.begin(), cand.end(), [](const Cand& x, const Cand& y) {
            return x.key < y.key || (x.key == y.key && x.i < y.i);
        });
        for (const Cand& c : cand) {
            const int e = static_cast<int>(edges.size());
            edges.push_back({c.a, c.b});
            std::vector<int> fs{static_cast<int>(fi)};
            fs.insert(fs.end(), c.nb.begin(), c.nb.end());
            ef.push_back(fs);
            fe[fi][static_cast<std::size_t>(c.i)] = e;
            for (int g : c.nb) {
                const Tri& q = A.lf[static_cast<std::size_t>(g)];
                for (int j = 0; j < 3; ++j) {
                    const int qa = q[static_cast<std::size_t>(j)], qb = q[static_cast<std::size_t>((j + 1) % 3)];
                    if ((qa == c.a && qb == c.b) || (qa == c.b && qb == c.a)) fe[static_cast<std::size_t>(g)][static_cast<std::size_t>(j)] = e;
                }
            }
        }
    }
    // Edges with two or more faces first, open edges last.
    std::vector<int> newOf(edges.size());
    int k = 0;
    for (std::size_t e = 0; e < edges.size(); ++e)
        if (ef[e].size() > 1) newOf[e] = k++;
    for (std::size_t e = 0; e < edges.size(); ++e)
        if (ef[e].size() == 1) newOf[e] = k++;
    A.edges.resize(edges.size());
    A.ef.resize(edges.size());
    for (std::size_t e = 0; e < edges.size(); ++e) {
        A.edges[static_cast<std::size_t>(newOf[e])] = edges[e];
        A.ef[static_cast<std::size_t>(newOf[e])] = ef[e];
    }
    for (auto& q : fe)
        for (int& e : q) e = e < 0 ? -1 : newOf[static_cast<std::size_t>(e)];
    A.fe = fe;
    A.pe.assign(A.P.size(), {});
    for (std::size_t e = 0; e < A.edges.size(); ++e)
        for (int v : A.edges[e]) A.pe[static_cast<std::size_t>(v)].push_back(static_cast<int>(e));
    return A;
}

// ---- options ---------------------------------------------------------------

struct Options {
    double includedAngle = 150;
    bool nonManifoldEdges = true;
    bool openEdges = true;
    bool hasPlane = false;
    D3 planeNormal, planeBase;
    int minElem = 0;
    double minLen = 0;
    std::vector<std::string> baffles;
    bool writeObj = false;
};

D3 readVec(io::TokenStream& ts) {
    std::array<double, 3> a{};
    io::readValue(ts, a);
    return {a[0], a[1], a[2]};
}

// ---- output helpers --------------------------------------------------------

struct Fmt {
    bool binary = false;
    int precision = 6;
};

std::string num(double v, int prec) {
    std::string s;
    io::appendScalar(s, v, prec);
    return s;
}

std::string vecText(D3 v, int prec) { return "(" + num(v.x, prec) + " " + num(v.y, prec) + " " + num(v.z, prec) + ")"; }

template <class T>
void appendBytes(std::string& out, const T* p, std::size_t n) {
    out.append(reinterpret_cast<const char*>(p), n * sizeof(T));
}

// A list of contiguous items (labels, vectors, edges), as OpenFOAM writes
// it: ASCII "N{x}" when uniform, on one line up to 10 items, else one item
// per line; binary "\nN\n(bytes)".
template <class T, class Text, class Bytes>
std::string contiguousList(const std::vector<T>& v, const Fmt& f, Text text, Bytes bytes) {
    std::string s;
    const std::size_t n = v.size();
    if (f.binary) {
        s += "\n" + std::to_string(n) + "\n";
        if (n == 0) return s;
        s += "(";
        bytes(s);
        s += ")";
        return s;
    }
    if (n == 0) return "0()";
    bool uniform = n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform) return std::to_string(n) + "{" + text(v[0]) + "}";
    if (n <= 10) {
        s = std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) s += (i ? " " : "") + text(v[i]);
        return s + ")";
    }
    s = "\n" + std::to_string(n) + "\n(\n";
    for (const T& x : v) s += text(x) + "\n";
    return s + ")\n";
}

std::string labelList(const std::vector<int>& v, const Fmt& f) {
    return contiguousList(v, f, [](int x) { return std::to_string(x); }, [&](std::string& s) { appendBytes(s, v.data(), v.size()); });
}

std::string pointList(const std::vector<D3>& v, const Fmt& f) {
    return contiguousList(
        v, f, [&](D3 x) { return vecText(x, f.precision); },
        [&](std::string& s) {
            for (const D3& x : v) {
                const double d[3] = {x.x, x.y, x.z};
                appendBytes(s, d, 3);
            }
        });
}

std::string edgeList(const std::vector<std::array<int, 2>>& v, const Fmt& f) {
    return contiguousList(
        v, f, [](const std::array<int, 2>& e) { return "(" + std::to_string(e[0]) + " " + std::to_string(e[1]) + ")"; },
        [&](std::string& s) {
            for (const auto& e : v) appendBytes(s, e.data(), 2);
        });
}

// A list of label lists (non-contiguous): always one item per line.
std::string labelListList(const std::vector<std::vector<int>>& v, const Fmt& f) {
    if (v.empty()) return "0()";
    std::string s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const auto& x : v) s += labelList(x, f) + "\n";
    return s + ")\n";
}

// A list of enumerations: written as ASCII words in either format.
std::string enumList(const std::vector<int>& v) {
    if (v.empty()) return "0()";
    std::string s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (int x : v) s += std::to_string(x) + "\n";
    return s + ")\n";
}

std::string header(const std::string& cls, const std::string& location, const std::string& object, const io::WriteOptions& wo) {
    std::string h = io::fileHeader(cls, location, object, wo);
    if (h.size() >= 2 && h.compare(h.size() - 2, 2, "\n\n") == 0) h.pop_back();
    return h;
}

std::string isoNow() {
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_r(&t, &tm);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}

void writeText(const fs::path& p, const std::string& s) {
    io::writeFileContents(p.string(), s, false);
}

// ---- feature extraction ----------------------------------------------------

enum EdgeType { kExternal = 0, kInternal = 1, kFlat = 2, kOpen = 3, kMultiple = 4 };

struct Result {
    std::vector<D3> points;
    std::vector<std::array<int, 2>> edges;
    int nConvex = 0, nConcave = 0, nMixed = 0;
    std::array<int, 5> nType{};
    std::vector<int> edgeType;
    std::vector<D3> normals;
    std::vector<int> normalVolumeType;
    std::vector<std::vector<int>> normalDirections, edgeNormals, featurePointNormals, featurePointEdges;
    std::vector<int> regionEdges;
    std::size_t nInitRegion = 0, nInitExternal = 0, nInitInternal = 0;
};

void processSurface(const Surface& surf, const Options& opt, const std::string& name, Result& R) {
    const Addressing A = address(surf);
    const auto& P = A.P;
    const auto& lf = A.lf;
    const auto& edges = A.edges;
    const auto& ef = A.ef;
    const std::size_t nFaces = lf.size();
    // Face region by local face.
    const std::vector<int>& reg = surf.region;

    std::vector<D3> n(nFaces), c(nFaces);
    for (std::size_t f = 0; f < nFaces; ++f) {
        const D3 a = P[static_cast<std::size_t>(lf[f][0])], b = P[static_cast<std::size_t>(lf[f][1])],
                 cc = P[static_cast<std::size_t>(lf[f][2])];
        n[f] = unitv(cross(b - a, cc - a));
        c[f] = (1.0 / 3.0) * (a + b + cc);
    }
    const double cosA = std::cos((180.0 - opt.includedAngle) * kPi / 180.0);
    const double cosFlat = std::cos(0.1 * kPi / 180.0);

    std::vector<int> region, open, ext, inte;
    std::vector<int> typ(edges.size(), -1);
    std::size_t droppedBySubset = 0;
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto& fs = ef[e];
        const int ie = static_cast<int>(e);
        if (fs.size() == 1) {
            if (opt.openEdges) {
                open.push_back(ie);
                typ[e] = kOpen;
            } else {
                ++droppedBySubset;
            }
            continue;
        }
        if (fs.size() > 2) {
            if (!opt.nonManifoldEdges)
                io::refuse(kTool, name + ": nonManifoldEdges no with edges of more than two faces is not supported yet");
            region.push_back(ie);
            typ[e] = kMultiple;
            continue;
        }
        const std::size_t f0 = static_cast<std::size_t>(fs[0]), f1 = static_cast<std::size_t>(fs[1]);
        const double d = dot(n[f0], n[f1]);
        const double dd = dot(c[f1] - c[f0], n[f0]);
        int t = dd <= 0 ? kExternal : kInternal;
        if (reg[f0] != reg[f1]) {
            if (d > cosFlat) t = kFlat;
            region.push_back(ie);
            typ[e] = t;
            continue;
        }
        if (d < cosA) {
            (dd < 0 ? ext : inte).push_back(ie);
            typ[e] = t;
        }
    }
    region.insert(region.end(), open.begin(), open.end());
    R.nInitRegion = region.size();
    R.nInitExternal = ext.size();
    R.nInitInternal = inte.size();

    // Points of the plane subset.
    std::vector<char> keepPlane(edges.size(), 1);
    if (opt.hasPlane) {
        auto sd = [&](int v) { return dot(P[static_cast<std::size_t>(v)] - opt.planeBase, opt.planeNormal); };
        for (std::size_t e = 0; e < edges.size(); ++e) {
            keepPlane[e] = sd(edges[e][0]) * sd(edges[e][1]) < 0;
            if (typ[e] >= 0 && !keepPlane[e]) ++droppedBySubset;
        }
    }

    // Trimming (before the subset).
    auto cornerTest = [&](int v, int e1, int e2) {
        auto away = [&](int e) {
            const auto& q = edges[static_cast<std::size_t>(e)];
            const int o = q[0] == v ? q[1] : q[0];
            return unitv(P[static_cast<std::size_t>(o)] - P[static_cast<std::size_t>(v)]);
        };
        return std::abs(dot(away(e1), away(e2))) < cosA;
    };
    const bool trim = opt.minElem > 0 || opt.minLen > 0;
    std::vector<char> trimmed(edges.size(), 0);
    if (trim) {
        if (droppedBySubset > 0)
            io::refuse(kTool, name + ": trimFeatures together with a subset that removes edges is not supported yet");
        std::vector<int> init;
        init.insert(init.end(), region.begin(), region.end());
        init.insert(init.end(), ext.begin(), ext.end());
        init.insert(init.end(), inte.begin(), inte.end());
        std::vector<std::vector<int>> pEdges(P.size());
        for (int e : init)
            for (int v : edges[static_cast<std::size_t>(e)]) pEdges[static_cast<std::size_t>(v)].push_back(e);
        auto deg = [&](int v) { return pEdges[static_cast<std::size_t>(v)].size(); };
        auto other = [&](int e, int v) {
            const auto& q = edges[static_cast<std::size_t>(e)];
            return q[0] == v ? q[1] : q[0];
        };
        auto nonFeature = [&](int v) {
            const auto& l = pEdges[static_cast<std::size_t>(v)];
            return l.size() == 2 && !cornerTest(v, l[0], l[1]);
        };
        auto length = [&](int e) {
            const auto& q = edges[static_cast<std::size_t>(e)];
            return mag(P[static_cast<std::size_t>(q[1])] - P[static_cast<std::size_t>(q[0])]);
        };
        auto removes = [&](std::size_t nElem, double len) {
            return static_cast<long>(nElem) < opt.minElem || len < opt.minLen;
        };
        // Walks along points with two feature edges, from v through e.
        auto walk = [&](int v, int e, std::vector<int>& chain, std::set<int>& seen) {
            int cur = v;
            for (;;) {
                if (!seen.insert(e).second) return;
                chain.push_back(e);
                const int w = other(e, cur);
                if (w == v || deg(w) != 2) return;
                const auto& l = pEdges[static_cast<std::size_t>(w)];
                e = l[0] == e ? l[1] : l[0];
                cur = w;
            }
        };
        std::vector<char> done(edges.size(), 0);
        // Chains through points that are not feature points: one element.
        for (std::size_t v = 0; v < P.size(); ++v) {
            const int iv = static_cast<int>(v);
            if (!nonFeature(iv) || done[static_cast<std::size_t>(pEdges[v][0])]) continue;
            std::vector<int> chain;
            std::set<int> seen;
            walk(iv, pEdges[v][0], chain, seen);
            walk(iv, pEdges[v][1], chain, seen);
            double len = 0;
            for (int e : chain) len += length(e);
            const bool rm = removes(chain.size(), len);
            for (int e : chain) {
                done[static_cast<std::size_t>(e)] = 1;
                trimmed[static_cast<std::size_t>(e)] = rm;
            }
        }
        // The other edges count one by one. Chains of more than one edge
        // between feature points only through corners: refused where counting
        // them as one element would change the result.
        for (int e0 : init) {
            if (done[static_cast<std::size_t>(e0)]) continue;
            std::vector<int> chain;
            std::set<int> seen;
            bool closed = false;
            const auto& q = edges[static_cast<std::size_t>(e0)];
            for (int side = 0; side < 2; ++side) {
                int cur = q[static_cast<std::size_t>(side)];
                int e = e0;
                for (;;) {
                    if (deg(cur) != 2) break;
                    const auto& l = pEdges[static_cast<std::size_t>(cur)];
                    e = l[0] == e ? l[1] : l[0];
                    if (e == e0) {
                        closed = true;
                        break;
                    }
                    if (!seen.insert(e).second) break;
                    chain.push_back(e);
                    cur = other(e, cur);
                }
                if (closed) break;
            }
            chain.push_back(e0);
            double len = 0;
            for (int e : chain) len += length(e);
            const bool whole = removes(chain.size(), len);
            for (int e : chain) {
                const bool each = removes(1, length(e));
                if (!closed && chain.size() > 1 && each != whole)
                    io::refuse(kTool, name + ": trimFeatures on a feature line made only of sharp corners is not supported yet");
                done[static_cast<std::size_t>(e)] = 1;
                trimmed[static_cast<std::size_t>(e)] = each;
            }
        }
    }

    auto keep = [&](int e) { return keepPlane[static_cast<std::size_t>(e)] && !trimmed[static_cast<std::size_t>(e)]; };
    std::vector<int> R0, X0, I0;
    for (int e : region)
        if (keep(e)) R0.push_back(e);
    for (int e : ext)
        if (keep(e)) X0.push_back(e);
    for (int e : inte)
        if (keep(e)) I0.push_back(e);
    std::vector<int> init = R0;
    init.insert(init.end(), X0.begin(), X0.end());
    init.insert(init.end(), I0.begin(), I0.end());
    std::vector<int> fin;
    for (int t = 0; t < 5; ++t)
        for (int e : init)
            if (typ[static_cast<std::size_t>(e)] == t) fin.push_back(e);

    // Feature points.
    std::map<int, std::vector<int>> ptTypes, ptEdges;
    for (int e : fin)
        for (int v : edges[static_cast<std::size_t>(e)]) {
            ptTypes[v].push_back(typ[static_cast<std::size_t>(e)]);
            ptEdges[v].push_back(e);
        }
    std::vector<int> groups[3];
    std::set<int> isFeature;
    for (const auto& [v, ts] : ptTypes) {
        bool f = ts.size() > 2;
        if (ts.size() == 2) f = cornerTest(v, ptEdges[v][0], ptEdges[v][1]);
        if (!f) continue;
        isFeature.insert(v);
        const bool allExt = std::all_of(ts.begin(), ts.end(), [](int t) { return t == kExternal; });
        const bool allInt = std::all_of(ts.begin(), ts.end(), [](int t) { return t == kInternal; });
        groups[allExt ? 0 : allInt ? 1 : 2].push_back(v);
    }
    std::vector<int> order = groups[0];
    order.insert(order.end(), groups[1].begin(), groups[1].end());
    order.insert(order.end(), groups[2].begin(), groups[2].end());
    std::set<int> seen(isFeature);
    for (int e : init)
        for (int v : edges[static_cast<std::size_t>(e)])
            if (seen.insert(v).second) order.push_back(v);
    std::map<int, int> lab;
    for (std::size_t i = 0; i < order.size(); ++i) lab[order[i]] = static_cast<int>(i);
    R.nConvex = static_cast<int>(groups[0].size());
    R.nConcave = static_cast<int>(groups[1].size());
    R.nMixed = static_cast<int>(groups[2].size());
    for (int v : order) R.points.push_back(P[static_cast<std::size_t>(v)]);
    for (int e : fin) {
        const auto& q = edges[static_cast<std::size_t>(e)];
        R.edges.push_back({lab[q[0]], lab[q[1]]});
        R.edgeType.push_back(typ[static_cast<std::size_t>(e)]);
        ++R.nType[static_cast<std::size_t>(typ[static_cast<std::size_t>(e)])];
    }

    // Faces of an edge, more than two in angular order about the edge.
    auto sortedEF = [&](int e) {
        const auto& fs = ef[static_cast<std::size_t>(e)];
        if (fs.size() <= 2) return fs;
        const auto& q = edges[static_cast<std::size_t>(e)];
        const D3 pa = P[static_cast<std::size_t>(q[0])];
        const D3 ev = unitv(P[static_cast<std::size_t>(q[1])] - pa);
        auto perp = [&](int f) {
            D3 d = c[static_cast<std::size_t>(f)] - pa;
            d = d - dot(d, ev) * ev;
            return unitv(d);
        };
        const D3 r0 = perp(fs[0]);
        std::vector<std::pair<double, int>> a;
        for (int f : fs) {
            if (f == fs[0]) {
                a.push_back({-1.0, f});
                continue;
            }
            const D3 r = perp(f);
            double ang = std::atan2(dot(ev, cross(r0, r)), dot(r0, r));
            if (ang < 0) ang += 2 * kPi;
            a.push_back({ang, f});
        }
        std::sort(a.begin(), a.end());
        std::vector<int> out;
        for (const auto& x : a) out.push_back(x.second);
        return out;
    };

    // Normals.
    std::map<int, int> nidx;
    auto normalOf = [&](int f) {
        auto it = nidx.find(f);
        if (it != nidx.end()) return it->second;
        const int i = static_cast<int>(R.normals.size());
        nidx[f] = i;
        R.normals.push_back(n[static_cast<std::size_t>(f)]);
        const std::string& rn = surf.regionNames[static_cast<std::size_t>(reg[static_cast<std::size_t>(f)])];
        const bool baffle = std::find(opt.baffles.begin(), opt.baffles.end(), rn) != opt.baffles.end();
        R.normalVolumeType.push_back(baffle ? 2 : 0);
        return i;
    };
    for (int e : init)
        for (int f : sortedEF(e)) normalOf(f);
    for (int e : fin) {
        const auto& q = edges[static_cast<std::size_t>(e)];
        std::vector<int> ln, ld;
        for (int f : sortedEF(e)) {
            ln.push_back(normalOf(f));
            // +1 when the face lies on the left of the edge, seen along
            // the face normal; -1 otherwise (also for degenerate faces).
            const D3 a = P[static_cast<std::size_t>(q[0])], b = P[static_cast<std::size_t>(q[1])];
            const double side = dot(cross(n[static_cast<std::size_t>(f)], b - a), c[static_cast<std::size_t>(f)] - a);
            ld.push_back(side > 0 ? 1 : -1);
        }
        R.edgeNormals.push_back(ln);
        R.normalDirections.push_back(ld);
    }
    const int nFeat = static_cast<int>(isFeature.size());
    std::vector<std::vector<int>> fpEdges(static_cast<std::size_t>(nFeat));
    for (std::size_t k = 0; k < R.edges.size(); ++k)
        for (int v : R.edges[k])
            if (v < nFeat) fpEdges[static_cast<std::size_t>(v)].push_back(static_cast<int>(k));
    for (int p = 0; p < nFeat; ++p) {
        std::vector<int> got;
        for (int k : fpEdges[static_cast<std::size_t>(p)])
            for (int ni : R.edgeNormals[static_cast<std::size_t>(k)]) {
                bool close = false;
                for (int g : got) close = close || g == ni || dot(R.normals[static_cast<std::size_t>(ni)], R.normals[static_cast<std::size_t>(g)]) > cosFlat;
                if (!close) got.push_back(ni);
            }
        R.featurePointNormals.push_back(got);
    }
    std::map<int, int> inv;
    for (std::size_t k = 0; k < fin.size(); ++k) inv[fin[k]] = static_cast<int>(k);
    for (int p = 0; p < nFeat; ++p) {
        const int v = order[static_cast<std::size_t>(p)];
        const auto& pes = A.pe[static_cast<std::size_t>(v)];
        std::vector<int> seq;
        bool ok = true;
        for (int x : pes) ok = ok && ef[static_cast<std::size_t>(x)].size() == 2;
        if (ok) {
            // Walk round the point.
            const int start = pes.front();
            int e = start;
            int f = ef[static_cast<std::size_t>(start)][1];
            std::set<int> vis{start};
            seq.push_back(start);
            for (;;) {
                int nxt = -1;
                for (int x : A.fe[static_cast<std::size_t>(f)]) {
                    const auto& q = edges[static_cast<std::size_t>(x)];
                    if (x != e && (q[0] == v || q[1] == v)) nxt = x;
                }
                if (nxt < 0) {
                    ok = false;
                    break;
                }
                if (vis.count(nxt)) break;
                seq.push_back(nxt);
                vis.insert(nxt);
                const auto& fs = ef[static_cast<std::size_t>(nxt)];
                f = fs[0] == f ? fs[1] : fs[0];
                e = nxt;
            }
        }
        if (!ok) seq = pes;
        std::vector<int> out;
        for (int x : seq) {
            auto it = inv.find(x);
            if (it != inv.end()) out.push_back(it->second);
        }
        R.featurePointEdges.push_back(out);
    }
    for (int e : R0) R.regionEdges.push_back(inv.at(e));
}

// ---- writing -----------------------------------------------------------------

void writeObjFiles(const fs::path& dir, const std::string& name, const Result& R, int prec) {
    auto v = [&](D3 p) { return "v " + num(p.x, prec) + " " + num(p.y, prec) + " " + num(p.z, prec) + "\n"; };
    {
        std::string s = "# Wavefront OBJ file written " + isoNow() + "\no " + name + "_edgeMesh\n\n";
        s += "# points : " + std::to_string(R.points.size()) + "\n# lines  : " + std::to_string(R.edges.size()) + "\n\n";
        s += "# <points count=\"" + std::to_string(R.points.size()) + "\">\n";
        for (const D3& p : R.points) s += v(p);
        s += "# </points>\n\n# <edges count=\"" + std::to_string(R.edges.size()) + "\">\n";
        for (const auto& e : R.edges) s += "l " + std::to_string(e[0] + 1) + " " + std::to_string(e[1] + 1) + "\n";
        s += "# </edges>\n";
        writeText(dir / (name + "_edgeMesh.obj"), s);
    }
    auto pts = [&](const std::string& tag, int from, int to) {
        std::string s;
        for (int i = from; i < to; ++i) s += v(R.points[static_cast<std::size_t>(i)]);
        writeText(dir / (name + "_" + tag + ".obj"), s);
    };
    pts("convexFeaturePts", 0, R.nConvex);
    pts("concaveFeaturePts", R.nConvex, R.nConvex + R.nConcave);
    pts("mixedFeaturePts", R.nConvex + R.nConcave, R.nConvex + R.nConcave + R.nMixed);
    auto edgesFile = [&](const std::string& tag, const std::vector<int>& list) {
        std::string s;
        int k = 0;
        for (int e : list) {
            const auto& q = R.edges[static_cast<std::size_t>(e)];
            s += v(R.points[static_cast<std::size_t>(q[0])]) + v(R.points[static_cast<std::size_t>(q[1])]);
            s += "l " + std::to_string(k + 1) + " " + std::to_string(k + 2) + "\n";
            k += 2;
        }
        writeText(dir / (name + "_" + tag + ".obj"), s);
    };
    static const char* kTypeTag[5] = {"externalEdges", "internalEdges", "flatEdges", "openEdges", "multipleEdges"};
    for (int t = 0; t < 5; ++t) {
        std::vector<int> l;
        for (std::size_t k = 0; k < R.edges.size(); ++k)
            if (R.edgeType[k] == t) l.push_back(static_cast<int>(k));
        edgesFile(kTypeTag[t], l);
    }
    {
        std::string s;
        int k = 0;
        for (const auto& q : R.edges) {
            const D3 a = R.points[static_cast<std::size_t>(q[0])];
            const D3 b = R.points[static_cast<std::size_t>(q[1])];
            s += v(a) + v(a + unitv(b - a));
            s += "l " + std::to_string(k + 1) + " " + std::to_string(k + 2) + "\n";
            k += 2;
        }
        writeText(dir / (name + "_edgeDirections.obj"), s);
    }
    edgesFile("regionEdges", R.regionEdges);
    {
        std::vector<int> l;
        // The edges of each mixed point, in edge order.
        for (int p = R.nConvex + R.nConcave; p < R.nConvex + R.nConcave + R.nMixed; ++p)
            for (std::size_t k = 0; k < R.edges.size(); ++k)
                if (R.edges[k][0] == p || R.edges[k][1] == p) l.push_back(static_cast<int>(k));
        edgesFile("mixedFeaturePtsStructure", l);
    }
}

}  // namespace

int runSurfaceFeatureExtract(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            const bool more = i + 1 < args.size();
            if (s == "-case" && more) {
                caseDir = args[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceFeatureExtract [-case <dir>]\n"
                             "Extract feature edges of the surfaces in system/surfaceFeatureExtractDict,\n"
                             "as OpenFOAM's surfaceFeatureExtract does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela surfaceFeatureExtract -help)");
            }
        }
        const fs::path root(caseDir);
        io::ControlDict control;
        try {
            control = io::readControlDict(caseDir);
        } catch (const std::exception& e) {
            io::refuse(kTool, std::string("cannot read the controlDict as OpenFOAM does: ") + e.what());
        }
        const io::WriteOptions wo = control.writeOptions();
        if (wo.compress) io::refuse(kTool, "writeCompression on is not supported yet");
        Fmt fmt;
        fmt.binary = wo.binary;
        fmt.precision = wo.precision > 0 ? wo.precision : 6;
        std::cout << "Create time\n\n\nNote: Feature line extraction only valid on closed manifold surfaces\n\n"
                     "Reading surfaceFeatureExtractDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "surfaceFeatureExtractDict").string(), po);

        for (const io::Entry* entry : dict.entries()) {
            if (!entry->isDict() || entry->keyword() == "FoamFile") continue;
            const std::string key = entry->keyword();
            const io::Dictionary& d = entry->dict();
            if (d.found("surfaces")) io::refuse(kTool, key + ": the surfaces entry is not supported yet");
            const std::string method = d.getOrDefault<std::string>("extractionMethod", "extractFromSurface");
            if (method != "extractFromSurface") io::refuse(kTool, key + ": extractionMethod " + method + " is not supported yet");
            const std::size_t dot = key.rfind('.');
            if (dot == std::string::npos || dot == 0) io::refuse(kTool, key + ": surface name without a file extension");
            const std::string ext = lower(key.substr(dot + 1));
            if (ext != "stl" && ext != "obj") io::refuse(kTool, key + ": surface format ." + ext + " is not supported yet");
            const std::string name = key.substr(0, dot);

            Options opt;
            const io::Dictionary* coeffs = d.findDict("extractFromSurfaceCoeffs");
            const io::Dictionary& cd = coeffs ? *coeffs : d;
            opt.includedAngle = cd.getOrDefault<double>("includedAngle", 150.0);
            if (cd.getOrDefault<bool>("geometricTestOnly", false)) io::refuse(kTool, key + ": geometricTestOnly yes is not supported yet");
            if (d.getOrDefault<std::string>("intersectionMethod", "none") != "none")
                io::refuse(kTool, key + ": intersectionMethod is not supported yet");
            for (const char* k : {"closeness", "curvature", "featureProximity", "writeVTK"})
                if (d.getOrDefault<bool>(k, false)) io::refuse(kTool, key + ": " + k + " yes is not supported yet");
            if (d.found("addFeatures")) io::refuse(kTool, key + ": addFeatures is not supported yet");
            if (d.found("scale") && d.get<double>("scale") != 1.0) io::refuse(kTool, key + ": scale is not supported yet");
            if (const io::Dictionary* sub = d.findDict("subsetFeatures")) {
                opt.nonManifoldEdges = sub->getOrDefault<bool>("nonManifoldEdges", true);
                opt.openEdges = sub->getOrDefault<bool>("openEdges", true);
                if (sub->found("insideBox") || sub->found("outsideBox"))
                    io::refuse(kTool, key + ": insideBox/outsideBox subsets are not supported yet");
                if (sub->found("plane")) {
                    io::TokenStream ts(sub->lookupStream("plane"), key + ": plane");
                    opt.planeNormal = readVec(ts);
                    opt.planeBase = readVec(ts);
                    ts.expectEnd();
                    opt.hasPlane = true;
                }
            }
            if (const io::Dictionary* tr = d.findDict("trimFeatures")) {
                opt.minElem = tr->getOrDefault<std::int32_t>("minElem", 0);
                opt.minLen = tr->getOrDefault<double>("minLen", 0.0);
            }
            if (d.found("baffles")) opt.baffles = d.get<std::vector<std::string>>("baffles");
            opt.writeObj = d.getOrDefault<bool>("writeObj", false);

            // The surface (a compressed copy is found too).
            fs::path file = root / "constant" / "triSurface" / key;
            std::error_code ec;
            if (!fs::exists(file, ec) && fs::exists(fs::path(file.string() + ".gz"), ec)) file = fs::path(file.string() + ".gz");
            if (!fs::exists(file, ec))
                throw std::runtime_error("No surfaces specified/found for entry: " + key);
            std::cout << "Surfaces     : " << key << "\nOutput       : " << name << "\nLoad options : offset\n"
                      << "Write options: writeObj=" << (opt.writeObj ? "yes" : "no") << " writeVTK=off\n\n";
            const std::string raw = io::readFileContents(file.string());
            const Surface surf = ext == "obj" ? readObj(raw, key) : readStl(raw, key);
            if (!opt.baffles.empty())
                for (const std::string& rn : surf.regionNames)
                    if (rn.empty()) io::refuse(kTool, key + ": baffles with unnamed surface regions");
            std::cout << "Statistics:\nTriangles    : " << surf.faces.size() << " in " << surf.regionNames.size()
                      << " region(s)\n\n";
            std::cout << "Constructing feature set from included angle " << opt.includedAngle
                      << "\nSelecting edges based purely on geometric tests: no\n";
            if (!opt.nonManifoldEdges)
                std::cout << "Removing all non-manifold edges (edges with > 2 connected faces) unless they cross multiple regions\n";
            if (!opt.openEdges) std::cout << "Removing all open edges (edges with 1 connected face)\n";
            if (opt.minElem > 0) std::cout << "Removing features with number of edges < " << opt.minElem << "\n";
            if (opt.minLen > 0) std::cout << "Removing features of length < " << opt.minLen << "\n";

            Result R;
            processSurface(surf, opt, key, R);
            std::cout << "\nInitial Feature set:\n    edges  : " << R.nInitRegion + R.nInitExternal + R.nInitInternal
                      << "\n    of which\n        region edges   : " << R.nInitRegion
                      << "\n        external edges : " << R.nInitExternal << "\n        internal edges : " << R.nInitInternal
                      << "\n\nFinal Feature set:\n    points : " << R.points.size() << "\n    of which\n"
                      << "        convex             : " << R.nConvex << "\n        concave            : " << R.nConcave
                      << "\n        mixed              : " << R.nMixed
                      << "\n        non-feature        : " << R.points.size() - static_cast<std::size_t>(R.nConvex + R.nConcave + R.nMixed)
                      << "\n    edges  : " << R.edges.size() << "\n    of which\n"
                      << "        external edges     : " << R.nType[0] << "\n        internal edges     : " << R.nType[1]
                      << "\n        flat edges         : " << R.nType[2] << "\n        open edges         : " << R.nType[3]
                      << "\n        multiply connected : " << R.nType[4] << "\n\n";

            // extendedFeatureEdgeMesh.
            const fs::path extDir = root / "constant" / "extendedFeatureEdgeMesh";
            fs::create_directories(extDir);
            {
                const std::string obj = name + ".extendedFeatureEdgeMesh";
                std::string s = header("extendedFeatureEdgeMesh", "constant/extendedFeatureEdgeMesh", obj, wo);
                const int nf = R.nConvex + R.nConcave + R.nMixed;
                s += "\n// points\n" + pointList(R.points, fmt);
                s += "\n// edges\n" + edgeList(R.edges, fmt);
                s += "\n// concaveStart mixedStart nonFeatureStart\n" + std::to_string(R.nConvex) + " " +
                     std::to_string(R.nConvex + R.nConcave) + " " + std::to_string(nf);
                int acc = R.nType[0];
                s += "\n// internalStart flatStart openStart multipleStart\n" + std::to_string(acc);
                for (int t = 1; t < 4; ++t) {
                    acc += R.nType[static_cast<std::size_t>(t)];
                    s += " " + std::to_string(acc);
                }
                s += "\n// normals\n" + pointList(R.normals, fmt);
                s += "\n// normal volume types\n" + enumList(R.normalVolumeType);
                s += "\n// normalDirections\n" + labelListList(R.normalDirections, fmt);
                s += "\n// edgeNormals\n" + labelListList(R.edgeNormals, fmt);
                s += "\n// featurePointNormals\n" + labelListList(R.featurePointNormals, fmt);
                s += "\n// featurePointEdges\n" + labelListList(R.featurePointEdges, fmt);
                s += "\n// regionEdges\n" + labelList(R.regionEdges, fmt);
                s += "\n" + io::fileFooter();
                std::cout << "Writing extendedFeatureEdgeMesh to \"" << fs::absolute(extDir / obj).lexically_normal().string() << "\"\n";
                writeText(extDir / obj, s);
            }
            if (opt.writeObj) writeObjFiles(extDir, name, R, fmt.precision);
            {
                const std::string obj = name + ".eMesh";
                std::string s = header("featureEdgeMesh", "constant/triSurface", obj, wo);
                s += "\n\n// points:\n" + pointList(R.points, fmt);
                s += "\n\n// edges:\n" + edgeList(R.edges, fmt);
                s += "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n";
                s += io::fileFooter();
                const fs::path p = root / "constant" / "triSurface" / obj;
                std::cout << "\nWriting featureEdgeMesh to \"" << fs::absolute(p).lexically_normal().string() << "\"\n\n";
                writeText(p, s);
            }
        }
        std::cout << "End\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceFeatureExtract):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
