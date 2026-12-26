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
// extraction from feature files), polygons, and trimFeatures cases whose result depends on
// an unmatched rule.
#include "vela/utilities/surface_feature_extract.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../functionObjects/vtk_xml.hpp"
#include "field_files.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/core/platform.hpp"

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

// A Switch as OpenFOAM prints it: the word read, "off" by default.
std::string switchWord(const io::Dictionary& d, const char* key) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e || !e->isStream() || e->stream().size() != 1) return "off";
    return e->stream()[0].text;
}

struct Surface {
    std::vector<D3> points;
    std::vector<Tri> faces;
    std::vector<int> region;
    std::vector<std::string> regionNames;  // empty name: not known
};

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// ---- readers (tri_surface_io) ----------------------------------------------

Surface fromData(TriSurfaceData d) {
    Surface s;
    for (const auto& p : d.points) s.points.push_back({p[0], p[1], p[2]});
    s.faces = std::move(d.faces);
    s.region = std::move(d.region);
    s.regionNames = std::move(d.regionNames);
    return s;
}
Surface readObj(const std::string& text, const std::string& file, bool foundation = false) {
    return fromData(readObjSurface(text, file, kTool, !foundation, !foundation));
}
Surface readStl(const std::string& raw, const std::string& file) { return fromData(readStlSurface(raw, file, kTool)); }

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
        std::sort(cand.begin(), cand.end(),
                  [](const Cand& x, const Cand& y) { return x.key < y.key || (x.key == y.key && x.i < y.i); });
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
                    if ((qa == c.a && qb == c.b) || (qa == c.b && qb == c.a))
                        fe[static_cast<std::size_t>(g)][static_cast<std::size_t>(j)] = e;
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
    bool geometricTestOnly = false;  // region changes are not features by themselves
    int boxMode = 0;                 // 1: insideBox (keep edges inside), 2: outsideBox (drop them)
    D3 boxMin, boxMax;
    int minElem = 0;
    double minLen = 0;
    std::vector<std::string> baffles;
    bool writeObj = false;
    // Two-normal edges are flat when the normals' dot product is above
    // this: cos(0.1 degrees) in v1912, cos(0.1) (radians) in OpenFOAM 13.
    double cosFlat = std::cos(0.1 * kPi / 180.0);
    // OpenFOAM 13: the feature edges in surface edge order before they are
    // grouped by type (v1912: region, external, internal blocks).
    bool edgeOrder = false;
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
    return contiguousList(
        v, f, [](int x) { return std::to_string(x); }, [&](std::string& s) { appendBytes(s, v.data(), v.size()); });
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

std::string header(const std::string& cls, const std::string& location, const std::string& object,
                   const io::WriteOptions& wo);
void writeText(const fs::path& p, const std::string& s);

// OpenFOAM 13/14 surfaceFeatures closeness { pointCloseness yes; } and
// writeVTK: <name>.closeness.{internal,external}PointCloseness
// (triSurfacePointScalarField, local point order) and <name>Features.vtk
// (legacy ascii polydata of all the points and triangles, single precision,
// a line break after the 11th value and then after every 10th).
void writeCloseness13(const fs::path& root, const std::string& name, const Surface& surf,
                      const io::Dictionary* closeness, bool writeVtk, const io::WriteOptions& wo, const Fmt& fmt) {
    std::vector<double> in, ex;
    std::vector<int> local(surf.points.size(), -1);
    {
        int n = 0;
        for (const Tri& f : surf.faces)
            for (int v : f)
                if (local[static_cast<std::size_t>(v)] < 0) local[static_cast<std::size_t>(v)] = n++;
    }
    const bool point = closeness && closeness->getOrDefault<bool>("pointCloseness", false);
    if (closeness) std::cout << "\nExtracting internal and external closeness of surface.\n";
    if (point) {
        TriSurfaceData td;
        for (const D3& q : surf.points) td.points.push_back({q.x, q.y, q.z});
        for (const Tri& f : surf.faces) td.faces.push_back({f[0], f[1], f[2]});
        td.region = surf.region;
        td.regionNames = surf.regionNames;
        triSurfacePointCloseness(td, closeness->getOrDefault<double>("internalAngleTolerance", 80.0),
                                 closeness->getOrDefault<double>("externalAngleTolerance", 80.0), in, ex,
                                 "surfaceFeatures");
        for (int side = 0; side < 2; ++side) {
            const std::vector<double>& v = side == 0 ? in : ex;
            const std::string obj = name + ".closeness." + (side == 0 ? "internal" : "external") + "PointCloseness";
            std::string t = header("triSurfacePointScalarField", "constant/geometry", obj, wo);
            t += "\ndimensions      [0 1 0 0 0 0 0];\n\nvalue           ";
            const bool uniform = !v.empty() && std::all_of(v.begin(), v.end(), [&](double x) { return x == v[0]; });
            if (uniform) {
                t += "uniform " + num(v[0], fmt.precision) + ";\n";
            } else {
                t += "nonuniform List<scalar> \n" + std::to_string(v.size()) + "\n(\n";
                for (double x : v) t += num(x, fmt.precision) + "\n";
                t += ")\n;\n";
            }
            t += io::fileFooter();
            std::cout << "    writing " << obj << "\n";
            writeText(root / "constant" / "geometry" / obj, t);
        }
    }
    if (!writeVtk) return;
    std::ostringstream os;
    int count = 0;
    auto item = [&](const std::string& x) {
        os << x << ((count > 0 && count % 10 == 0) ? '\n' : ' ');
        ++count;
    };
    auto fl = [](double x) {
        std::ostringstream o;
        o << static_cast<float>(x);
        return o.str();
    };
    auto endList = [&]() {
        os << '\n';
        count = 0;
    };
    os << "# vtk DataFile Version 2.0\n" << name << "\nASCII\nDATASET POLYDATA\nPOINTS " << surf.points.size()
       << " float\n";
    for (const D3& q : surf.points) {
        item(fl(q.x));
        item(fl(q.y));
        item(fl(q.z));
    }
    endList();
    os << "POLYGONS " << surf.faces.size() << ' ' << 4 * surf.faces.size() << '\n';
    for (const Tri& f : surf.faces) {
        item("3");
        for (int v : f) item(std::to_string(v));
    }
    endList();
    if (point) {
        os << "POINT_DATA " << surf.points.size() << "\nFIELD attributes 2\n";
        const double great = 1.0 / std::numeric_limits<double>::epsilon();
        for (int side = 0; side < 2; ++side) {
            const std::vector<double>& v = side == 0 ? in : ex;
            os << (side == 0 ? "internal" : "external") << "PointCloseness 1 " << surf.points.size() << " float\n";
            for (std::size_t i = 0; i < surf.points.size(); ++i)
                item(fl(local[i] < 0 ? great : v[static_cast<std::size_t>(local[i])]));
            endList();
        }
    }
    writeText(root / "constant" / "geometry" / (name + "Features.vtk"), os.str());
}

std::string header(const std::string& cls, const std::string& location, const std::string& object,
                   const io::WriteOptions& wo) {
    std::string h = io::fileHeader(cls, location, object, wo);
    if (h.size() >= 2 && h.compare(h.size() - 2, 2, "\n\n") == 0) h.pop_back();
    return h;
}

std::string isoNow() {
    const std::time_t t = std::time(nullptr);
    const std::tm tm = platform::localTime(t);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", &tm);
    return buf;
}

void writeText(const fs::path& p, const std::string& s) { io::writeFileContents(p.string(), s, false); }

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
    std::size_t nInitRegion = 0, nInitExternal = 0, nInitInternal = 0, nInitPoints = 0;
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
    const double cosFlat = opt.cosFlat;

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
            // nonManifoldEdges no: surfaceFeatures::checkFlatRegionEdge
            // (tol 1e-5) on an edge of an even number of faces: the face
            // normals binned (|n.m| > 1 - tol; a third normal keeps the
            // edge); one bin drops it; two bins keep it if two faces make
            // the feature angle, or if a face of the second bin has no face
            // of the first bin with the same region and the opposite
            // direction along the edge; else it is dropped.
            if (!opt.nonManifoldEdges && fs.size() % 2 == 0) {
                std::vector<D3> normals;
                std::vector<std::vector<std::size_t>> bins;
                bool keep = false;
                for (std::size_t k = 0; !keep && k < fs.size(); ++k) {
                    const D3& nk = n[static_cast<std::size_t>(fs[k])];
                    int at = -1;
                    for (std::size_t b = 0; at < 0 && b < normals.size(); ++b)
                        if (std::abs(dot(nk, normals[b])) > 1 - 1e-5) at = static_cast<int>(b);
                    if (at >= 0) {
                        bins[static_cast<std::size_t>(at)].push_back(k);
                    } else if (normals.size() >= 2) {
                        keep = true;
                    } else {
                        normals.push_back(nk);
                        bins.push_back({k});
                    }
                }
                if (!keep && bins.size() == 2) {
                    if (opt.includedAngle >= 0) {
                        const double minCos = std::cos((180.0 - opt.includedAngle) * kPi / 180.0);
                        for (std::size_t i = 0; !keep && i < fs.size(); ++i)
                            for (std::size_t j = i + 1; !keep && j < fs.size(); ++j)
                                keep = std::abs(dot(n[static_cast<std::size_t>(fs[i])],
                                                    n[static_cast<std::size_t>(fs[j])])) < minCos;
                    }
                    // labelledTri::edgeDirection times (region + 1).
                    const auto regionAndNormal = [&](std::size_t k) {
                        const auto f = static_cast<std::size_t>(fs[k]);
                        const auto& tri = lf[f];
                        const int sz = static_cast<int>(tri.size());
                        int dir = 0;
                        for (int q = 0; q < sz; ++q)
                            if (tri[static_cast<std::size_t>(q)] == edges[e][0]) {
                                if (tri[static_cast<std::size_t>((q + 1) % sz)] == edges[e][1]) dir = 1;
                                if (tri[static_cast<std::size_t>((q + sz - 1) % sz)] == edges[e][1]) dir = -1;
                            }
                        if (dir == 0) throw std::runtime_error(name + ": edge not on its face");
                        return dir * (reg[f] + 1);
                    };
                    std::vector<int> first;
                    for (std::size_t k : bins[0]) first.push_back(regionAndNormal(k));
                    for (std::size_t k : bins[1])
                        if (!keep && std::find(first.begin(), first.end(), -regionAndNormal(k)) == first.end())
                            keep = true;
                }
                if (!keep) {
                    ++droppedBySubset;
                    continue;
                }
            }
            region.push_back(ie);
            typ[e] = kMultiple;
            continue;
        }
        const std::size_t f0 = static_cast<std::size_t>(fs[0]), f1 = static_cast<std::size_t>(fs[1]);
        const double d = dot(n[f0], n[f1]);
        const double dd = dot(c[f1] - c[f0], n[f0]);
        int t = dd <= 0 ? kExternal : kInternal;
        if (reg[f0] != reg[f1] && !opt.geometricTestOnly) {
            if (d > cosFlat) t = kFlat;
            region.push_back(ie);
            typ[e] = t;
            continue;
        }
        if (d < cosA) {
            (dd < 0 ? ext : inte).push_back(ie);
            // (A feature edge flatter than the tolerance is classified
            // flat too: only reachable with includedAngle near 180.)
            typ[e] = d > cosFlat ? kFlat : t;
        }
    }
    region.insert(region.end(), open.begin(), open.end());

    // Points of the plane subset.
    std::vector<char> keepPlane(edges.size(), 1);
    if (opt.hasPlane) {
        auto sd = [&](int v) { return dot(P[static_cast<std::size_t>(v)] - opt.planeBase, opt.planeNormal); };
        for (std::size_t e = 0; e < edges.size(); ++e) {
            keepPlane[e] = sd(edges[e][0]) * sd(edges[e][1]) < 0;
            if (typ[e] >= 0 && !keepPlane[e]) ++droppedBySubset;
        }
    }

    // insideBox/outsideBox: by the edge midpoint, box bounds included.
    if (opt.boxMode != 0) {
        for (std::size_t e = 0; e < edges.size(); ++e) {
            const D3& a = P[static_cast<std::size_t>(edges[e][0])];
            const D3& b = P[static_cast<std::size_t>(edges[e][1])];
            const D3 m{0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z)};
            const bool in = m.x >= opt.boxMin.x && m.y >= opt.boxMin.y && m.z >= opt.boxMin.z && m.x <= opt.boxMax.x &&
                            m.y <= opt.boxMax.y && m.z <= opt.boxMax.z;
            if (in == (opt.boxMode == 2) && keepPlane[e]) {
                keepPlane[e] = 0;
                if (typ[e] >= 0) ++droppedBySubset;
            }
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
        // surfaceFeatures::trimFeatures: feature lines walked from each
        // unassigned feature edge (ascending), both ways, never starting at a
        // feature point, stepping on while exactly one other unassigned
        // feature edge leaves the point; too short lines are unmarked.
        std::vector<char> feat(edges.size(), 0);
        for (const auto* l : {&region, &ext, &inte})
            for (int e : *l) feat[static_cast<std::size_t>(e)] = 1;
        std::vector<std::vector<int>> pE(P.size());
        for (std::size_t e = 0; e < edges.size(); ++e)
            for (int v : edges[e]) pE[static_cast<std::size_t>(v)].push_back(static_cast<int>(e));
        auto length = [&](int e) {
            const auto& q = edges[static_cast<std::size_t>(e)];
            return mag(P[static_cast<std::size_t>(q[1])] - P[static_cast<std::size_t>(q[0])]);
        };
        std::vector<char> featPoint(P.size(), 0);
        for (std::size_t v = 0; v < P.size(); ++v) {
            std::vector<int> fe;
            for (int e : pE[v])
                if (feat[static_cast<std::size_t>(e)]) fe.push_back(e);
            if (fe.size() > 2) {
                featPoint[v] = 1;
            } else if (fe.size() == 2) {
                std::vector<D3> vecs;
                for (int e : fe) {
                    const auto& q = edges[static_cast<std::size_t>(e)];
                    const D3 d = P[static_cast<std::size_t>(q[1])] - P[static_cast<std::size_t>(q[0])];
                    const double m = mag(d);
                    if (m > 1e-15) vecs.push_back(D3{d.x / m, d.y / m, d.z / m});
                }
                if (vecs.size() == 2 && std::abs(dot(vecs[0], vecs[1])) < cosA) featPoint[v] = 1;
            }
        }
        std::vector<long> featLines(edges.size(), -1);
        auto next = [&](long unsetVal, int prev, int v) {
            int nx = -1;
            for (int e : pE[static_cast<std::size_t>(v)])
                if (e != prev && feat[static_cast<std::size_t>(e)] &&
                    featLines[static_cast<std::size_t>(e)] == unsetVal) {
                    if (nx != -1) return -1;
                    nx = e;
                }
            return nx;
        };
        auto walkSegment = [&](bool mark, int startE, int startP, long cur, long& n, double& len) {
            n = 0;
            len = 0;
            if (featPoint[static_cast<std::size_t>(startP)]) return;
            int e = startE, v = startP;
            const long unsetVal = mark ? -1 : cur;
            for (;;) {
                e = next(unsetVal, e, v);
                if (e == -1 || e == startE) return;
                featLines[static_cast<std::size_t>(e)] = mark ? cur : -2;
                const auto& q = edges[static_cast<std::size_t>(e)];
                v = q[0] == v ? q[1] : q[0];
                len += length(e);
                ++n;
                if (n > static_cast<long>(edges.size())) {
                    len = 1e15;
                    return;
                }
            }
        };
        long featI = 0;
        for (std::size_t se = 0; se < edges.size(); ++se) {
            if (!feat[se] || featLines[se] != -1) continue;
            featLines[se] = featI;
            const int s0 = edges[se][0], s1 = edges[se][1];
            const int ie = static_cast<int>(se);
            long nl = 0, nr = 0;
            double ll = 0, lr = 0;
            walkSegment(true, ie, s0, featI, nl, ll);
            walkSegment(true, ie, s1, featI, nr, lr);
            if (ll + lr + length(ie) < opt.minLen || nl + nr + 1 < opt.minElem) {
                featLines[se] = -2;
                long a = 0;
                double b = 0;
                walkSegment(false, ie, s0, featI, a, b);
                walkSegment(false, ie, s1, featI, a, b);
            } else {
                ++featI;
            }
        }
        for (std::size_t e = 0; e < edges.size(); ++e) trimmed[e] = feat[e] && featLines[e] == -2;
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
    // "Initial" statistics: the set after trimming and subsetting, its
    // feature points as calcFeatPoints finds them.
    R.nInitRegion = R0.size();
    R.nInitExternal = X0.size();
    R.nInitInternal = I0.size();
    {
        std::map<int, std::vector<int>> pe;
        for (int e : init)
            for (int v : edges[static_cast<std::size_t>(e)]) pe[v].push_back(e);
        for (const auto& [v, l] : pe) {
            if (l.size() > 2) {
                ++R.nInitPoints;
            } else if (l.size() == 2) {
                std::vector<D3> vecs;
                for (int e : l) {
                    const auto& q = edges[static_cast<std::size_t>(e)];
                    const D3 d = P[static_cast<std::size_t>(q[1])] - P[static_cast<std::size_t>(q[0])];
                    const double m = mag(d);
                    if (m > 1e-15) vecs.push_back(D3{d.x / m, d.y / m, d.z / m});
                }
                if (vecs.size() == 2 && std::abs(dot(vecs[0], vecs[1])) < cosA) ++R.nInitPoints;
            }
        }
    }
    if (opt.edgeOrder) std::sort(init.begin(), init.end());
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

    // Faces of an edge, more than two in angular order about the edge
    // (PatchTools::sortedEdgeFaces: each face's direction from the edge
    // start to its vertex most normal to the edge, pseudoAngle from the
    // first face's, stable sort).
    auto sortedEF = [&](int e) {
        const auto& fs = ef[static_cast<std::size_t>(e)];
        if (fs.size() <= 2) return fs;
        const auto& q = edges[static_cast<std::size_t>(e)];
        const D3 pa = P[static_cast<std::size_t>(q[0])];
        const D3 e2 = unitv(P[static_cast<std::size_t>(q[1])] - pa);
        auto maxDir = [&](int f) {
            double maxAngle = 1e300;
            D3 dir{1e300, 1e300, 1e300};
            for (int v : lf[static_cast<std::size_t>(f)]) {
                if (v == q[0]) continue;
                const D3 d = unitv(P[static_cast<std::size_t>(v)] - pa);
                const double angle = dot(e2, d);
                if (std::abs(angle) < maxAngle) {
                    maxAngle = angle;
                    dir = d;
                }
            }
            return dir;
        };
        const D3 e0 = unitv(cross(e2, maxDir(fs[0])));
        const D3 e1 = cross(e2, e0);
        std::vector<double> ang(fs.size(), 0.0);
        for (std::size_t i = 1; i < fs.size(); ++i) {
            const D3 v = unitv(cross(e2, maxDir(fs[i])));
            const double cs = dot(v, e0), sn = dot(v, e1);
            ang[i] = sn < -1e-15 ? (3.0 + cs) * kPi / 2 : (1.0 - cs) * kPi / 2;
        }
        std::vector<std::size_t> idx(fs.size());
        for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
        std::stable_sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) { return ang[x] < ang[y]; });
        std::vector<int> out;
        for (std::size_t i : idx) out.push_back(fs[i]);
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
                for (int g : got)
                    close =
                        close || g == ni ||
                        dot(R.normals[static_cast<std::size_t>(ni)], R.normals[static_cast<std::size_t>(g)]) > cosFlat;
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

// The data of an extendedFeatureEdgeMesh file (after its header).
std::string extendedBody(const Result& R, const Fmt& fmt) {
    std::string s;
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
    return s;
}

// The data of a featureEdgeMesh (.eMesh) file, footer included.
std::string eMeshBody(const Result& R, const Fmt& fmt) {
    std::string s = "\n\n// points:\n" + pointList(R.points, fmt);
    s += "\n\n// edges:\n" + edgeList(R.edges, fmt);
    s += "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n";
    return s;
}

void writeObjFiles(const fs::path& dir, const std::string& name, const Result& R, int prec, bool all = true,
                   bool foundation = false) {
    auto v = [&](D3 p) { return "v " + num(p.x, prec) + " " + num(p.y, prec) + " " + num(p.z, prec) + "\n"; };
    {
        std::string s = "# Wavefront OBJ file written " + isoNow() + "\no " + name + "_edgeMesh\n\n";
        s +=
            "# points : " + std::to_string(R.points.size()) + "\n# lines  : " + std::to_string(R.edges.size()) + "\n\n";
        s += "# <points count=\"" + std::to_string(R.points.size()) + "\">\n";
        for (const D3& p : R.points) s += v(p);
        s += "# </points>\n\n# <edges count=\"" + std::to_string(R.edges.size()) + "\">\n";
        for (const auto& e : R.edges) s += "l " + std::to_string(e[0] + 1) + " " + std::to_string(e[1] + 1) + "\n";
        s += "# </edges>\n";
        writeText(dir / (name + "_edgeMesh.obj"), s);
    }
    if (!all) return;  // OpenFOAM 13 without verboseObj: the edge mesh only
    auto pts = [&](const std::string& tag, int from, int to) {
        std::string s;
        for (int i = from; i < to; ++i) s += v(R.points[static_cast<std::size_t>(i)]);
        writeText(dir / (name + "_" + tag + ".obj"), s);
    };
    if (foundation) {
        // OpenFOAM 13/14 extendedEdgeMesh::writeObj sends the concave points
        // to the convex file too (the concave file stays empty).
        pts("convexFeaturePts", 0, R.nConvex + R.nConcave);
        pts("concaveFeaturePts", 0, 0);
    } else {
        pts("convexFeaturePts", 0, R.nConvex);
        pts("concaveFeaturePts", R.nConvex, R.nConvex + R.nConcave);
    }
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

// ---- curvature (OpenFOAM v2412 triSurfaceTools::writeCurvature) ----------

// Arithmetic of the 3x3 tensors and 2-D symmetric tensors involved, in
// OpenFOAM's operation order (rows are vectors).
using T3 = std::array<D3, 3>;

D3 scaled(D3 a, double s) { return {a.x / s, a.y / s, a.z / s}; }
// Vector::normalise / normalised: zero below ROOTVSMALL.
D3 normalised(D3 a) {
    const double m = mag(a);
    return m < 1e-150 ? D3{} : scaled(a, m);
}

// transform.H rotationTensor(n1, n2).
T3 rotationTensor(D3 n1, D3 n2) {
    const double s = dot(n1, n2);
    const D3 n3 = cross(n1, n2);
    const double m3 = dot(n3, n3);
    if (m3 > 1e-15) {
        // s*I + (1 - s)*sqr(n3)/magSqrN3 + (n2*n1 - n1*n2)
        const double c = 1 - s;
        const double xx = c * (n3.x * n3.x) / m3, xy = c * (n3.x * n3.y) / m3, xz = c * (n3.x * n3.z) / m3;
        const double yy = c * (n3.y * n3.y) / m3, yz = c * (n3.y * n3.z) / m3, zz = c * (n3.z * n3.z) / m3;
        const double sxx = s + xx, syy = s + yy, szz = s + zz;
        return T3{
            D3{sxx + (n2.x * n1.x - n1.x * n2.x), xy + (n2.x * n1.y - n1.x * n2.y), xz + (n2.x * n1.z - n1.x * n2.z)},
            D3{xy + (n2.y * n1.x - n1.y * n2.x), syy + (n2.y * n1.y - n1.y * n2.y), yz + (n2.y * n1.z - n1.y * n2.z)},
            D3{xz + (n2.z * n1.x - n1.z * n2.x), yz + (n2.z * n1.y - n1.z * n2.y), szz + (n2.z * n1.z - n1.z * n2.z)}};
    }
    if (s < 0) {
        // I + 2*n1*n2
        const D3 a = 2.0 * n1;
        return T3{D3{1 + a.x * n2.x, a.x * n2.y, a.x * n2.z}, D3{a.y * n2.x, 1 + a.y * n2.y, a.y * n2.z},
                  D3{a.z * n2.x, a.z * n2.y, 1 + a.z * n2.z}};
    }
    return T3{D3{1, 0, 0}, D3{0, 1, 0}, D3{0, 0, 1}};
}

// Tensor inner product A & B.
T3 innerT(const T3& A, const T3& B) {
    T3 r;
    for (int i = 0; i < 3; ++i) {
        const D3& a = A[static_cast<std::size_t>(i)];
        r[static_cast<std::size_t>(i)] =
            D3{a.x * B[0].x + a.y * B[1].x + a.z * B[2].x, a.x * B[0].y + a.y * B[1].y + a.z * B[2].y,
               a.x * B[0].z + a.y * B[1].z + a.z * B[2].z};
    }
    return r;
}

// triSurfaceTools::vertexNormalWeight.
double vertexNormalWeight(const Surface& S, const Tri& f, int pt, D3 fN) {
    int index = 0;
    while (index < 3 && f[static_cast<std::size_t>(index)] != pt) ++index;
    const D3& p = S.points[static_cast<std::size_t>(f[static_cast<std::size_t>(index)])];
    const D3 e1 = p - S.points[static_cast<std::size_t>(f[static_cast<std::size_t>((index + 1) % 3)])];
    const D3 e2 = p - S.points[static_cast<std::size_t>(f[static_cast<std::size_t>((index + 2) % 3)])];
    return mag(fN) / (dot(e1, e1) * dot(e2, e2) + 1e-300);
}

D3 areaNormal(const Surface& S, const Tri& f) {
    const D3& a = S.points[static_cast<std::size_t>(f[0])];
    return 0.5 * cross(S.points[static_cast<std::size_t>(f[1])] - a, S.points[static_cast<std::size_t>(f[2])] - a);
}

// The surface curvature at each point (the larger principal curvature
// magnitude), as OpenFOAM v2412's triSurfaceTools::curvatures.
std::vector<double> surfaceCurvature(const Surface& S, const std::string& key) {
    const std::size_t nP = S.points.size();
    std::vector<std::vector<int>> pointFaces(nP);
    for (std::size_t f = 0; f < S.faces.size(); ++f)
        for (int v : S.faces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<int>(f));
    for (std::size_t p = 0; p < nP; ++p)
        if (pointFaces[p].empty()) io::refuse(kTool, key + ": curvature of a surface with unused points");

    std::cout << "Calculating vertex normals\n";
    std::vector<D3> normals(nP);
    for (std::size_t p = 0; p < nP; ++p) {
        D3 n{};
        for (int fi : pointFaces[p]) {
            const Tri& f = S.faces[static_cast<std::size_t>(fi)];
            const D3 an = areaNormal(S, f);
            n = n + vertexNormalWeight(S, f, static_cast<int>(p), an) * an;
        }
        normals[p] = normalised(n);
    }

    // vertexTriads: (in-plane direction, its cross with the normal, normal).
    std::vector<T3> triads(nP);
    std::vector<char> triadSet(nP, 0);
    for (std::size_t p = 0; p < nP; ++p) {
        const D3& pt = S.points[p];
        const D3& normal = normals[p];
        if (mag(normal) < 1e-15) continue;
        // plane(pt, normal).somePointInPlane(1e-3)
        const D3 un = scaled(normal, mag(normal));
        const double ax = std::abs(un.x), ay = std::abs(un.y), az = std::abs(un.z);
        double c0, c1, c2;
        if (ax > ay) {
            if (ax > az) {
                c0 = 1;
                c1 = un.y / un.x;
                c2 = un.z / un.x;
            } else {
                c0 = un.x / un.z;
                c1 = un.y / un.z;
                c2 = 1;
            }
        } else if (ay > az) {
            c0 = un.x / un.y;
            c1 = 1;
            c2 = un.z / un.y;
        } else {
            c0 = un.x / un.z;
            c1 = un.y / un.z;
            c2 = 1;
        }
        const double c3 = -c0 * pt.x - c1 * pt.y - c2 * pt.z;
        D3 q{pt.x + 1e-3, pt.y + 1e-3, pt.z + 1e-3};
        if (std::abs(c2) < 1e-15) {
            if (std::abs(c1) < 1e-15)
                q.x = -1.0 * (c1 * q.y + c2 * q.z + c3) / c0;
            else
                q.y = -1.0 * (c0 * q.x + c2 * q.z + c3) / c1;
        } else {
            q.z = -1.0 * (c0 * q.x + c1 * q.y + c3) / c2;
        }
        const D3 dir1 = normalised(pt - q);
        const D3 dir2 = normalised(cross(dir1, normal));
        triads[p] = T3{dir1, dir2, normal};
        triadSet[p] = 1;
    }

    std::cout << "Calculating face curvature\n";
    struct S2 {
        double xx = 0, xy = 0, yy = 0;
    };
    std::vector<S2> fundamental(nP);
    std::vector<double> weights(nP, 0.0);
    for (const Tri& f : S.faces) {
        D3 ev[3], nd[3];
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = static_cast<std::size_t>(f[k]), b = static_cast<std::size_t>(f[(k + 1) % 3]);
            ev[k] = S.points[b] - S.points[a];
            nd[k] = normals[a] - normals[b];
        }
        const D3 e0 = ev[0];
        const D3 eN = areaNormal(S, f);
        const D3 e1 = cross(e0, eN);
        if (dot(eN, eN) < 1e-150) continue;
        const T3 fcs{normalised(e0), normalised(e1), normalised(eN)};

        // Least squares for the second fundamental form; Cholesky solve
        // (scalarMatrices LUDecompose/LUBacksubstitute, symmetric).
        double T[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        double Z[3] = {0, 0, 0};
        for (std::size_t i = 0; i < 3; ++i) {
            const double x = dot(ev[i], fcs[0]), y = dot(ev[i], fcs[1]);
            T[0][0] += x * x;
            T[1][0] += x * y;
            T[1][1] += x * x + y * y;
            T[2][1] += x * y;
            T[2][2] += y * y;
            const double dndx = dot(nd[i], fcs[0]), dndy = dot(nd[i], fcs[1]);
            Z[0] += dndx * x;
            Z[1] += dndx * y + dndy * x;
            Z[2] += dndy * y;
        }
        for (int j = 0; j < 3; ++j)
            for (int k = j + 1; k < 3; ++k) T[j][k] = 0.0;
        for (int j = 0; j < 3; ++j) {
            double d = 0.0;
            for (int k = 0; k < j; ++k) {
                double sum = 0.0;
                for (int i = 0; i < k; ++i) sum += T[i][k] * T[i][j];
                sum = (T[j][k] - sum) / T[k][k];
                T[k][j] = sum;
                T[j][k] = sum;
                d += sum * sum;
            }
            d = T[j][j] - d;
            if (d < 0.0) io::refuse(kTool, key + ": a face whose curvature matrix is not positive-definite");
            T[j][j] = std::sqrt(d);
        }
        {
            int ii = 0;
            for (int i = 0; i < 3; ++i) {
                double sum = Z[i];
                if (ii != 0) {
                    for (int j = ii - 1; j < i; ++j) sum -= T[i][j] * Z[j];
                } else if (sum != 0.0) {
                    ii = i + 1;
                }
                Z[i] = sum / T[i][i];
            }
            for (int i = 2; i >= 0; --i) {
                double sum = Z[i];
                for (int j = i + 1; j < 3; ++j) sum -= T[i][j] * Z[j];
                Z[i] = sum / T[i][i];
            }
        }
        const S2 second{Z[0], Z[1], Z[2]};

        for (std::size_t fp = 0; fp < 3; ++fp) {
            const std::size_t p = static_cast<std::size_t>(f[fp]);
            if (!triadSet[p]) continue;
            const T3& pcs = triads[p];
            const T3 rot = innerT(rotationTensor(pcs[2], fcs[2]), fcs);
            const double px0 = dot(pcs[0], rot[0]), px1 = dot(pcs[0], rot[1]);
            const double py0 = dot(pcs[1], rot[0]), py1 = dot(pcs[1], rot[1]);
            // second & v
            const double sx0 = second.xx * px0 + second.xy * px1, sx1 = second.xy * px0 + second.yy * px1;
            const double sy0 = second.xx * py0 + second.xy * py1, sy1 = second.xy * py0 + second.yy * py1;
            const S2 proj{px0 * sx0 + px1 * sx1, px0 * sy0 + px1 * sy1, py0 * sy0 + py1 * sy1};
            const double w = vertexNormalWeight(S, f, f[fp], areaNormal(S, f));
            fundamental[p].xx += w * proj.xx;
            fundamental[p].xy += w * proj.xy;
            fundamental[p].yy += w * proj.yy;
            weights[p] += w;
        }
    }

    std::vector<double> curvature(nP, 0.0);
    for (std::size_t p = 0; p < nP; ++p) {
        const double den = weights[p] + 1e-15;
        const S2 t{fundamental[p].xx / den, fundamental[p].xy / den, fundamental[p].yy / den};
        // eigenValues(symmTensor2D)
        double l0, l1;
        if (t.xy * t.xy < 3.0e-8) {
            l0 = t.xx;
            l1 = t.yy;
        } else {
            const double skew = t.xx - t.yy, trace = t.xx + t.yy;
            const double gap = (skew >= 0 ? 1.0 : -1.0) * std::hypot(skew, 2 * t.xy);
            l0 = 0.5 * (trace + gap);
            l1 = 0.5 * (trace - gap);
        }
        curvature[p] = std::max(std::abs(l0), std::abs(l1));
    }
    return curvature;
}

// <name>.curvature (triSurfacePointScalarField) in constant/triSurface.
void writeCurvatureFile(const fs::path& root, const std::string& name, const std::vector<double>& c,
                        const io::WriteOptions& wo, const Fmt& fmt) {
    const std::string obj = name + ".curvature";
    std::string s = header("triSurfacePointScalarField", "constant/triSurface", obj, wo);
    s += "\ndimensions      [0 1 0 0 0 0 0];\n\nvalue           ";
    bool uniform = !c.empty();
    for (std::size_t i = 1; i < c.size() && uniform; ++i) uniform = c[i] == c[0];
    if (uniform) {
        s += "uniform " + num(c[0], fmt.precision) + ";\n";
    } else {
        s += "nonuniform List<scalar> ";
        s += contiguousList(
            c, fmt, [&](double v) { return num(v, fmt.precision); },
            [&](std::string& out) { appendBytes(out, c.data(), c.size()); });
        s += ";\n";
    }
    s += io::fileFooter();
    writeText(root / "constant" / "triSurface" / obj, s);
}

// The surface with its point curvature as VTK XML PolyData (vtk::surfaceWriter,
// inline base64; v2412 too reports the connectivity block's size four times
// too large).
void writeCurvatureVtp(const fs::path& file, const Surface& S, const std::vector<double>& c) {
    std::ofstream os(file, std::ios::binary);
    if (!os) throw std::runtime_error("cannot write " + file.string());
    std::vector<float> pts, vals;
    for (const D3& p : S.points) {
        pts.push_back(static_cast<float>(p.x));
        pts.push_back(static_cast<float>(p.y));
        pts.push_back(static_cast<float>(p.z));
    }
    for (double v : c) vals.push_back(static_cast<float>(v));
    std::vector<std::int32_t> conn, offs;
    for (const Tri& f : S.faces) {
        for (int v : f) conn.push_back(v);
        offs.push_back(static_cast<std::int32_t>(conn.size()));
    }
    os << "<?xml version='1.0'?>\n<!-- surface -->\n"
       << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n    <Piece NumberOfPoints='" << S.points.size() << "' NumberOfPolys='" << S.faces.size()
       << "'>\n      <Points>\n        <DataArray type='Float32' Name='Points' NumberOfComponents='3' "
          "format='binary'>\n";
    functionObjects::vtkxml::writeData(os, pts, false, 6);
    os << "        </DataArray>\n      </Points>\n      <Polys>\n"
       << "        <DataArray type='Int32' Name='connectivity' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, conn, false, 6, sizeof(std::int32_t));
    os << "        </DataArray>\n        <DataArray type='Int32' Name='offsets' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, offs, false, 6);
    os << "        </DataArray>\n      </Polys>\n      <PointData>\n"
       << "        <DataArray type='Float32' Name='curvature' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, vals, false, 6);
    os << "        </DataArray>\n      </PointData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

}  // namespace

std::vector<double> triSurfaceCurvatures(const std::vector<std::array<double, 3>>& points,
                                         const std::vector<std::array<int, 3>>& faces, const std::string& what) {
    Surface S;
    S.points.reserve(points.size());
    for (const auto& q : points) S.points.push_back(D3{q[0], q[1], q[2]});
    S.faces = faces;
    S.region.assign(faces.size(), 0);
    return surfaceCurvature(S, what);
}

int runSurfaceFeatureExtract(const std::vector<std::string>& args) {
    const auto cpu0 = std::clock();
    const auto wall0 = std::chrono::steady_clock::now();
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
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "\nNote: Feature line extraction only valid on closed manifold surfaces\n\n"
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
            if (method != "extractFromSurface")
                io::refuse(kTool, key + ": extractionMethod " + method + " is not supported yet");
            const std::size_t dot = key.rfind('.');
            if (dot == std::string::npos || dot == 0)
                io::refuse(kTool, key + ": surface name without a file extension");
            const std::string ext = lower(key.substr(dot + 1));
            if (ext != "stl" && ext != "obj")
                io::refuse(kTool, key + ": surface format ." + ext + " is not supported yet");
            const std::string name = key.substr(0, dot);

            Options opt;
            const io::Dictionary* coeffs = d.findDict("extractFromSurfaceCoeffs");
            const io::Dictionary& cd = coeffs ? *coeffs : d;
            opt.includedAngle = cd.getOrDefault<double>("includedAngle", 150.0);
            opt.geometricTestOnly = cd.getOrDefault<bool>("geometricTestOnly", false);
            if (d.getOrDefault<std::string>("intersectionMethod", "none") != "none")
                io::refuse(kTool, key + ": intersectionMethod is not supported yet");
            for (const char* k : {"closeness", "featureProximity"})
                if (d.getOrDefault<bool>(k, false)) io::refuse(kTool, key + ": " + k + " yes is not supported yet");
            const bool optCurvature = d.getOrDefault<bool>("curvature", false);
            if (optCurvature && io::esiVersion() < 2412)
                io::refuse(kTool, key + ": curvature yes is supported for OpenFOAM v2412 cases only");
            if (d.found("addFeatures")) io::refuse(kTool, key + ": addFeatures is not supported yet");
            if (d.found("scale") && d.get<double>("scale") != 1.0)
                io::refuse(kTool, key + ": scale is not supported yet");
            if (const io::Dictionary* sub = d.findDict("subsetFeatures")) {
                opt.nonManifoldEdges = sub->getOrDefault<bool>("nonManifoldEdges", true);
                opt.openEdges = sub->getOrDefault<bool>("openEdges", true);
                for (const char* bk : {"insideBox", "outsideBox"}) {
                    if (!sub->found(bk)) continue;
                    io::TokenStream ts(sub->lookupStream(bk), key + ": " + bk);
                    opt.boxMin = readVec(ts);
                    opt.boxMax = readVec(ts);
                    ts.expectEnd();
                    opt.boxMode = std::string(bk) == "insideBox" ? 1 : 2;
                    break;  // (insideBox wins)
                }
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
            if (!fs::exists(file, ec) && fs::exists(fs::path(file.string() + ".gz"), ec))
                file = fs::path(file.string() + ".gz");
            if (!fs::exists(file, ec)) throw std::runtime_error("No surfaces specified/found for entry: " + key);
            std::cout << "Surfaces     : " << key << "\nOutput       : " << name << "\nLoad options : offset\n"
                      << "Write options: writeObj=" << switchWord(d, "writeObj")
                      << " writeVTK=" << switchWord(d, "writeVTK") << "\n\n";
            const std::string raw = io::readFileContents(file.string());
            const Surface surf = ext == "obj" ? readObj(raw, key) : readStl(raw, key);
            if (!opt.baffles.empty())
                for (const std::string& rn : surf.regionNames)
                    if (rn.empty()) io::refuse(kTool, key + ": baffles with unnamed surface regions");
            {
                // triSurface::writeStats: used points and their bounding box.
                std::vector<char> used(surf.points.size(), 0);
                std::size_t nUsed = 0;
                D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const auto& f : surf.faces)
                    for (int v : f) {
                        if (used[static_cast<std::size_t>(v)]) continue;
                        used[static_cast<std::size_t>(v)] = 1;
                        ++nUsed;
                        const D3& q = surf.points[static_cast<std::size_t>(v)];
                        lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                std::ostringstream st;
                // (Info writes at the write precision.)
                st << std::setprecision(fmt.precision) << "Statistics:\nTriangles    : " << surf.faces.size() << " in "
                   << surf.regionNames.size() << " region(s)\nVertices     : " << nUsed << "\nBounding Box : (" << lo.x
                   << ' ' << lo.y << ' ' << lo.z << ") (" << hi.x << ' ' << hi.y << ' ' << hi.z << ")\n\n";
                std::cout << st.str();
            }
            std::cout << "Constructing feature set from included angle " << opt.includedAngle
                      << "\nSelecting edges based purely on geometric tests: " << (opt.geometricTestOnly ? "yes" : "no")
                      << "\n";
            // (trimFeatures first, then subsetFeatures.)
            if (opt.minLen > 0) std::cout << "Removing features of length < " << opt.minLen << "\n";
            if (opt.minElem > 0) std::cout << "Removing features with number of edges < " << opt.minElem << "\n";
            if (opt.boxMode != 0) {
                // (The box also goes to subsetBox.obj/deleteBox.obj in the
                // working directory as 8 points and 12 lines.)
                std::ostringstream bl, ob;
                bl << std::setprecision(fmt.precision);
                ob << std::setprecision(fmt.precision);
                const D3& lo = opt.boxMin;
                const D3& hi = opt.boxMax;
                bl << "(" << lo.x << ' ' << lo.y << ' ' << lo.z << ") (" << hi.x << ' ' << hi.y << ' ' << hi.z << ")";
                const std::string objName = opt.boxMode == 1 ? "subsetBox.obj" : "deleteBox.obj";
                std::cout << (opt.boxMode == 1 ? "Subset edges inside box " : "Exclude edges outside box ") << bl.str()
                          << "\nDumping bounding box " << bl.str() << " as lines to obj file \"" << objName << "\"\n";
                for (int k = 0; k < 8; ++k)
                    ob << "v " << ((k & 1) ? hi.x : lo.x) << ' ' << ((k & 2) ? hi.y : lo.y) << ' '
                       << ((k & 4) ? hi.z : lo.z) << "\n";
                // An explicit array: nvcc 12.6 cannot deduce a braced list
                // of pairs in a range-for.
                static const std::pair<int, int> boxEdges[] = {{0, 1}, {1, 3}, {2, 3}, {0, 2}, {4, 5}, {5, 7},
                                                               {6, 7}, {4, 6}, {0, 4}, {1, 5}, {3, 7}, {2, 6}};
                for (const auto& [e0, e1] : boxEdges)
                    ob << "l " << e0 + 1 << ' ' << e1 + 1 << "\n";
                io::writeFileContents(objName, ob.str(), false);
            }
            if (!opt.nonManifoldEdges)
                std::cout << "Removing all non-manifold edges (edges with > 2 connected faces) unless they cross "
                             "multiple regions\n";
            if (!opt.openEdges) std::cout << "Removing all open edges (edges with 1 connected face)\n";
            if (opt.hasPlane) {
                // (plane: the unit normal.)
                const D3& pn = opt.planeNormal;
                const double m = std::sqrt(pn.x * pn.x + pn.y * pn.y + pn.z * pn.z);
                std::ostringstream pl;
                pl << std::setprecision(fmt.precision)
                   << "Only include feature edges that intersect the plane with normal (" << opt.planeNormal.x / m
                   << ' ' << opt.planeNormal.y / m << ' ' << opt.planeNormal.z / m << ") and origin ("
                   << opt.planeBase.x << ' ' << opt.planeBase.y << ' ' << opt.planeBase.z << ")\n";
                std::cout << pl.str();
            }

            Result R;
            processSurface(surf, opt, key, R);
            std::cout << "\nInitial Feature set:\n    points : " << R.nInitPoints
                      << "\n    edges  : " << R.nInitRegion + R.nInitExternal + R.nInitInternal
                      << "\n    of which\n        region edges   : " << R.nInitRegion
                      << "\n        external edges : " << R.nInitExternal
                      << "\n        internal edges : " << R.nInitInternal << "\n";
            {
                // The surface regions named in `baffles`, in region order.
                std::string names;
                std::size_t n = 0;
                for (const std::string& rn : surf.regionNames)
                    if (std::find(opt.baffles.begin(), opt.baffles.end(), rn) != opt.baffles.end()) {
                        names += " " + rn;
                        ++n;
                    }
                if (n) std::cout << "Adding " << n << " baffle regions: (" << names << " )\n\n";
            }
            std::cout << "\nFinal Feature set:\n    points : " << R.points.size() << "\n    of which\n"
                      << "        convex             : " << R.nConvex << "\n        concave            : " << R.nConcave
                      << "\n        mixed              : " << R.nMixed << "\n        non-feature        : "
                      << R.points.size() - static_cast<std::size_t>(R.nConvex + R.nConcave + R.nMixed)
                      << "\n    edges  : " << R.edges.size() << "\n    of which\n"
                      << "        external edges     : " << R.nType[0]
                      << "\n        internal edges     : " << R.nType[1]
                      << "\n        flat edges         : " << R.nType[2]
                      << "\n        open edges         : " << R.nType[3]
                      << "\n        multiply connected : " << R.nType[4] << "\n\n";

            // extendedFeatureEdgeMesh.
            const fs::path extDir = root / "constant" / "extendedFeatureEdgeMesh";
            fs::create_directories(extDir);
            {
                const std::string obj = name + ".extendedFeatureEdgeMesh";
                std::string s = header("extendedFeatureEdgeMesh", "constant/extendedFeatureEdgeMesh", obj, wo);
                s += extendedBody(R, fmt);
                s += "\n" + io::fileFooter();
                std::cout << "Writing extendedFeatureEdgeMesh to \""
                          << fs::absolute(extDir / obj).lexically_normal().string() << "\"\n";
                writeText(extDir / obj, s);
            }
            if (opt.writeObj) {
                writeObjFiles(extDir, name, R, fmt.precision);
                // (extendedEdgeMesh::writeObj reports each file.)
                {
                    const std::string pre = fs::absolute(extDir / name).lexically_normal().string();
                    auto count = [&](int t) { return std::count(R.edgeType.begin(), R.edgeType.end(), t); };
                    std::cout << "\nWriting extendedEdgeMesh components to \"" << pre << "\"\n"
                              << "Writing " << R.nConvex << " convex feature points to \"" << pre
                              << "_convexFeaturePts.obj\"\n"
                              << "Writing " << R.nConcave << " concave feature points to \"" << pre
                              << "_concaveFeaturePts.obj\"\n"
                              << "Writing " << R.nMixed << " mixed feature points to \"" << pre
                              << "_mixedFeaturePts.obj\"\n"
                              << "Writing " << R.nMixed << " mixed feature point structure to \"" << pre
                              << "_mixedFeaturePtsStructure.obj\"\n"
                              << "Writing " << count(0) << " external edges to \"" << pre << "_externalEdges.obj\"\n"
                              << "Writing " << count(1) << " internal edges to \"" << pre << "_internalEdges.obj\"\n"
                              << "Writing " << count(2) << " flat edges to \"" << pre << "_flatEdges.obj\"\n"
                              << "Writing " << count(3) << " open edges to \"" << pre << "_openEdges.obj\"\n"
                              << "Writing " << count(4) << " multiple edges to \"" << pre << "_multipleEdges.obj\"\n"
                              << "Writing " << R.regionEdges.size() << " region edges to \"" << pre
                              << "_regionEdges.obj\"\n"
                              << "Writing " << R.edges.size() << " edge directions to \"" << pre
                              << "_edgeDirections.obj\"\n";
                }
            }
            {
                const std::string obj = name + ".eMesh";
                std::string s = header("featureEdgeMesh", "constant/triSurface", obj, wo);
                s += eMeshBody(R, fmt);
                s += io::fileFooter();
                const fs::path p = root / "constant" / "triSurface" / obj;
                std::cout << "\nWriting featureEdgeMesh to \"" << fs::absolute(p).lexically_normal().string() << "\"\n";
                writeText(p, s);
            }
            if (optCurvature) {
                // (writeVTK only matters with a field to write.)
                const bool vtk = d.getOrDefault<bool>("writeVTK", false);
                if (vtk) std::cout << "Writing VTK to \"constant/triSurface/" << name << ".vtp\"\n";
                std::cout << "Extracting curvature of surface at the points.\n";
                const std::vector<double> c = surfaceCurvature(surf, key);
                writeCurvatureFile(root, name, c, wo, fmt);
                if (vtk) writeCurvatureVtp(root / "constant" / "triSurface" / (name + ".vtp"), surf, c);
                std::cout << "\n";
            }
        }
        // (The run's times before End.)
        {
            const double cpu = static_cast<double>(std::clock() - cpu0) / CLOCKS_PER_SEC;
            const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
            std::cout << "ExecutionTime = " << cpu << " s  ClockTime = " << std::llround(wall) << " s\n\n";
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceFeatureExtract):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// OpenFOAM 13's surfaceFeatures (system/surfaceFeaturesDict): the same
// extraction as surfaceFeatureExtract with OpenFOAM 13's dictionary,
// surface directory (constant/geometry), log, flat-edge tolerance
// (cos(0.1) with 0.1 in radians) and writeObj output (the edge mesh only).
int runSurfaceFeatures(const std::vector<std::string>& args) {
    constexpr const char* kTool13 = "surfaceFeatures";
    std::string caseDir = ".";
    const auto cpu0 = std::clock();
    const auto wall0 = std::chrono::steady_clock::now();
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            const bool more = i + 1 < args.size();
            if (s == "-case" && more) {
                caseDir = args[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceFeatures [-case <dir>]\n"
                             "Extract feature edges of the surfaces in system/surfaceFeaturesDict,\n"
                             "as OpenFOAM 13's surfaceFeatures does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool13, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela surfaceFeatures -help)");
            }
        }
        const fs::path root(caseDir);
        io::ControlDict control;
        try {
            control = io::readControlDict(caseDir);
        } catch (const std::exception& e) {
            io::refuse(kTool13, std::string("cannot read the controlDict as OpenFOAM does: ") + e.what());
        }
        const io::WriteOptions wo = control.writeOptions();
        if (wo.compress) io::refuse(kTool13, "writeCompression on is not supported yet");
        Fmt fmt;
        fmt.binary = wo.binary;
        fmt.precision = wo.precision > 0 ? wo.precision : 6;
        // OpenFOAM 13's Info stream takes the writePrecision.
        const int infoPrec = fmt.precision;
        std::cout << "Create time\n\nReading \"surfaceFeaturesDict\"\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "surfaceFeaturesDict").string(), po);

        // One set of settings at the top level, or one per sub-dictionary.
        std::vector<const io::Dictionary*> sets;
        if (dict.found("surfaces")) {
            sets.push_back(&dict);
        } else {
            for (const io::Entry* entry : dict.entries())
                if (entry->isDict() && entry->keyword() != "FoamFile") sets.push_back(&entry->dict());
        }
        for (const io::Dictionary* dp : sets) {
            const io::Dictionary& d = *dp;
            Options opt;
            // OpenFOAM 13 initialises extendedEdgeMesh's cos(degToRad(0.1))
            // before its degree unit exists (0.1 stays radians); OpenFOAM 14
            // converts it.
            opt.cosFlat = io::foundationVersion() >= 14 ? std::cos(0.1 * kPi / 180.0) : std::cos(0.1);
            opt.includedAngle = d.get<double>("includedAngle");
            opt.geometricTestOnly = d.getOrDefault<bool>("geometricTestOnly", false);
            for (const char* k : {"curvature", "featureProximity"})
                if (d.found(k) && d.getOrDefault<bool>(k, false))
                    io::refuse(kTool13, std::string(k) + " is not supported yet");
            const io::Dictionary* closeness = d.findDict("closeness");
            if (closeness && closeness->getOrDefault<bool>("faceCloseness", false))
                io::refuse(kTool13, "closeness faceCloseness yes is not supported yet");
            const bool writeVtk = d.getOrDefault<bool>("writeVTK", false);
            const bool verboseObj = d.getOrDefault<bool>("verboseObj", false);
            for (const char* k : {"addFeatures", "baffles", "scale", "files", "extractionMethod"})
                if (d.found(k)) io::refuse(kTool13, std::string(k) + " is not supported yet");
            if (const io::Dictionary* sub = d.findDict("subsetFeatures")) {
                opt.nonManifoldEdges = sub->getOrDefault<bool>("nonManifoldEdges", true);
                opt.openEdges = sub->getOrDefault<bool>("openEdges", true);
                for (const char* k : {"insideBox", "outsideBox", "plane"})
                    if (sub->found(k))
                        io::refuse(kTool13, std::string("subsetFeatures ") + k + " is not supported yet");
            }
            const io::Dictionary* trim = d.findDict("trimFeatures");
            if (trim) {
                opt.minElem = trim->getOrDefault<std::int32_t>("minElem", 0);
                opt.minLen = trim->getOrDefault<double>("minLen", 0.0);
            }
            opt.writeObj = d.getOrDefault<bool>("writeObj", false);

            for (const std::string& key : d.get<std::vector<std::string>>("surfaces")) {
                const std::size_t dot = key.rfind('.');
                if (dot == std::string::npos || dot == 0)
                    io::refuse(kTool13, key + ": surface name without a file extension");
                const std::string ext = lower(key.substr(dot + 1));
                if (ext != "stl" && ext != "obj")
                    io::refuse(kTool13, key + ": surface format ." + ext + " is not supported yet");
                const std::string name = key.substr(0, dot);
                fs::path file = root / "constant" / "geometry" / key;
                std::error_code ec;
                if (!fs::exists(file, ec) && fs::exists(fs::path(file.string() + ".gz"), ec))
                    file = fs::path(file.string() + ".gz");
                if (!fs::exists(file, ec)) io::refuse(kTool13, "missing surface constant/geometry/" + key);
                std::cout << "Surface            : \"" << key << "\"\n\n\n"
                          << "Feature line extraction is only valid on closed manifold surfaces.\n";
                const std::string raw = io::readFileContents(file.string());
                const Surface surf = ext == "obj" ? readObj(raw, key, true) : readStl(raw, key);
                auto bbox = [infoPrec](const std::vector<D3>& pts, const std::vector<char>* use) {
                    D3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                    for (std::size_t i = 0; i < pts.size(); ++i) {
                        if (use && !(*use)[i]) continue;
                        const D3& q = pts[i];
                        lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                        hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                    }
                    if (lo.x > hi.x) lo = hi = D3{};  // empty: OpenFOAM 13 prints zeros
                    std::ostringstream st;
                    st << std::setprecision(infoPrec) << "(" << lo.x << ' ' << lo.y << ' ' << lo.z << ") (" << hi.x
                       << ' ' << hi.y << ' ' << hi.z << ")";
                    return st.str();
                };
                {
                    std::vector<char> used(surf.points.size(), 0);
                    std::size_t nUsed = 0;
                    for (const auto& f : surf.faces)
                        for (int v : f)
                            if (!used[static_cast<std::size_t>(v)]) {
                                used[static_cast<std::size_t>(v)] = 1;
                                ++nUsed;
                            }
                    std::cout << "Statistics:\nTriangles    : " << surf.faces.size() << "\nVertices     : " << nUsed
                              << "\nBounding Box : " << bbox(surf.points, &used) << "\n\n\n";
                }
                {
                    std::ostringstream st;
                    st << std::setprecision(infoPrec) << "Constructing feature set from included angle "
                       << opt.includedAngle * (kPi / 180.0)
                       << "\nSelecting edges purely based on geometric tests: "
                       << (opt.geometricTestOnly ? "yes" : "no") << "\n";
                    if (trim && (opt.minElem > 0 || opt.minLen > 0))
                        st << "Removing features of length < "
                           << (trim->found("minLen") ? opt.minLen : -1.0 / std::numeric_limits<double>::epsilon())
                           << "\nRemoving features with number of edges < " << opt.minElem << "\n";
                    if (!opt.nonManifoldEdges)
                        st << "Removing all non-manifold edges (edges with > 2 connected faces) unless they cross "
                              "multiple regions\n";
                    if (!opt.openEdges) st << "Removing all open edges (edges with 1 connected face)\n";
                    std::cout << st.str();
                }
                Result R;
                processSurface(surf, opt, key, R);
                auto row = [](const char* label, long v) {
                    std::ostringstream st;
                    st << "    " << label << ":" << std::setw(9) << v << "\n";
                    return st.str();
                };
                std::cout << "\nInitial feature set:\n    feature points : " << R.nInitPoints
                          << "\n    feature edges  : " << R.nInitRegion + R.nInitExternal + R.nInitInternal
                          << "\n    of which\n        region edges   : " << R.nInitRegion
                          << "\n        external edges : " << R.nInitExternal
                          << "\n        internal edges : " << R.nInitInternal
                          << "\n\n\nFinal feature set:\npoints      : " << R.points.size()
                          << "\nedges       : " << R.edges.size() << "\nboundingBox : " << bbox(R.points, nullptr)
                          << "\npoint classification :\n"
                          << row("convex feature points          ", R.nConvex)
                          << row("concave feature points         ", R.nConcave)
                          << row("mixed feature points           ", R.nMixed)
                          << row("other (non-feature) points     ",
                                 static_cast<long>(R.points.size()) - (R.nConvex + R.nConcave + R.nMixed))
                          << "edge classification :\n"
                          << row("external (convex angle) edges  ", R.nType[0])
                          << row("internal (concave angle) edges ", R.nType[1])
                          << row("flat region edges              ", R.nType[2])
                          << row("open edges                     ", R.nType[3])
                          << row("multiply connected edges       ", R.nType[4]) << "\n";

                const fs::path extDir = root / "constant" / "extendedFeatureEdgeMesh";
                fs::create_directories(extDir);
                {
                    const std::string obj = name + ".extendedFeatureEdgeMesh";
                    std::string s = header("extendedFeatureEdgeMesh", "constant/extendedFeatureEdgeMesh", obj, wo);
                    s += extendedBody(R, fmt);
                    s += "\n" + io::fileFooter();
                    std::cout << "Writing extendedFeatureEdgeMesh to \"constant/extendedFeatureEdgeMesh/" << obj
                              << "\"\n\n";
                    writeText(extDir / obj, s);
                }
                if (opt.writeObj) {
                    const std::string pre = fs::absolute(extDir / name).lexically_normal().string();
                    std::cout << "Writing extendedEdgeMesh components to \"" << pre << "\"\n";
                    if (verboseObj)
                        for (const char* what :
                             {"convex feature points|convexFeaturePts", "concave feature points|concaveFeaturePts",
                              "mixed feature points|mixedFeaturePts",
                              "mixed feature point structure|mixedFeaturePtsStructure", "external edges|externalEdges",
                              "internal edges|internalEdges", "flat edges|flatEdges", "open edges|openEdges",
                              "multiple edges|multipleEdges", "region edges|regionEdges",
                              "edge directions|edgeDirections"}) {
                            const std::string w = what;
                            const std::size_t bar = w.find('|');
                            std::cout << "Writing " << w.substr(0, bar) << " to \"" << pre << "_" << w.substr(bar + 1)
                                      << ".obj\"\n";
                        }
                    std::cout << "\n";
                    writeObjFiles(extDir, name, R, fmt.precision, verboseObj, true);
                }
                {
                    const std::string obj = name + ".eMesh";
                    std::string s = header("featureEdgeMesh", "constant/geometry", obj, wo);
                    s += eMeshBody(R, fmt);
                    s += io::fileFooter();
                    std::cout << "Writing featureEdgeMesh to \"constant/geometry/" << obj << "\"\n";
                    writeText(root / "constant" / "geometry" / obj, s);
                }
                writeCloseness13(root, name, surf, closeness, writeVtk, wo, fmt);
                std::cout << "\n";
            }
        }
        const double cpu = static_cast<double>(std::clock() - cpu0) / CLOCKS_PER_SEC;
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
        std::cout << "ExecutionTime = " << cpu << " s  ClockTime = " << std::llround(wall) << " s\n\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceFeatures):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
