// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceOrient <input> <point> <output>`: OpenFOAM v1912's
// surfaceOrient (orientedSurface::orient without the pierce test):
//  - first every connected part is made consistent: from the lowest
//    unvisited triangle, flip states spread over edges with exactly two
//    triangles (a triangle takes its neighbour's state when the shared edge
//    runs opposite ways in both, the inverse otherwise), sweep by sweep in
//    face-edge order; then the flips are applied and the addressing rebuilt;
//  - then, repeatedly, the unvisited triangle nearest the point (strictly
//    nearer wins, so the lowest index on ties) decides by which side of it
//    the point lies (interior: the face normal; nearest on an edge: the
//    mean of its two face normals; nearest on a vertex: the vertex's edge
//    whose unit step from the vertex lands nearest the point), and the walk
//    spreads that decision over the part;
//  - a flip swaps a triangle's first two vertices.
// Addressing (edges, faceEdges, edgeFaces, pointEdges) is PrimitivePatch's.
#include <array>
#include <cctype>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/utilities/surface_convert.hpp"

namespace vela::utilities {

namespace {

using V3 = std::array<double, 3>;

V3 sub(const V3& a, const V3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V3 add(const V3& a, const V3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
V3 scl(double s, const V3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V3 cross(const V3& a, const V3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Nearest point of triangle abc to p, with where it lies (0 interior,
// 1 vertex nearLabel, 2 edge nearLabel: 0 ab, 1 bc, 2 ca) as
// triangle::nearestPointClassify finds it.
V3 nearestOnTri(const V3& a, const V3& b, const V3& c, const V3& p, int& type, int& lbl) {
    const double rootVSmall = 1e-150;
    const V3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    type = 1;
    if (d1 <= 0.0 && d2 <= 0.0) {
        lbl = 0;
        return a;
    }
    const V3 bp = sub(p, b);
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) {
        lbl = 1;
        return b;
    }
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        if ((d1 - d3) < rootVSmall) {
            lbl = 0;
            return a;
        }
        const double v = d1 / (d1 - d3);
        type = 2;
        lbl = 0;
        return add(a, scl(v, ab));
    }
    const V3 cp = sub(p, c);
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) {
        lbl = 2;
        return c;
    }
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        if ((d2 - d6) < rootVSmall) {
            lbl = 0;
            return a;
        }
        const double w = d2 / (d2 - d6);
        type = 2;
        lbl = 2;
        return add(a, scl(w, ac));
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        if (((d4 - d3) + (d5 - d6)) < rootVSmall) {
            lbl = 1;
            return b;
        }
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        type = 2;
        lbl = 1;
        return add(b, scl(w, sub(c, b)));
    }
    type = 0;
    lbl = 0;
    if ((va + vb + vc) < rootVSmall) return scl(1.0 / 3.0, add(add(a, b), c));
    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom, w = vc * denom;
    return add(add(a, scl(v, ab)), scl(w, ac));
}

enum State { Unvisited = 0, NoFlip = 1, Flip = 2 };

struct Oriented {
    TriSurfaceData& s;
    std::vector<std::vector<label>> faces;
    PrimitivePatch pp{{}};
    std::vector<V3> faceNormals;

    explicit Oriented(TriSurfaceData& surf) : s(surf) { rebuild(); }

    void rebuild() {
        faces.assign(s.faces.size(), {});
        for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f] = {s.faces[f][0], s.faces[f][1], s.faces[f][2]};
        pp = PrimitivePatch(faces);
        faceNormals.resize(s.faces.size());
        for (std::size_t f = 0; f < s.faces.size(); ++f) {
            const auto& t = s.faces[f];
            const V3 &a = s.points[static_cast<std::size_t>(t[0])], &b = s.points[static_cast<std::size_t>(t[1])],
                     &c = s.points[static_cast<std::size_t>(t[2])];
            const V3 n = scl(0.5, cross(sub(b, a), sub(c, a)));
            const double m = std::sqrt(dot(n, n));
            faceNormals[f] = m < 1e-150 ? V3{0, 0, 0} : V3{n[0] / m, n[1] / m, n[2] / m};
        }
    }

    // triFace::edgeDirection(e) > 0 on local faces.
    bool forward(label f, const std::array<label, 2>& e) const {
        const auto& lf = pp.localFaces[static_cast<std::size_t>(f)];
        for (std::size_t i = 0; i < 3; ++i)
            if (lf[i] == e[0] && lf[(i + 1) % 3] == e[1]) return true;
        return false;
    }

    void walk(label start, std::vector<int>& state) const {
        std::vector<label> changed{start};
        while (true) {
            std::vector<label> edges;
            for (label f : changed)
                for (label e : pp.faceEdges[static_cast<std::size_t>(f)]) edges.push_back(e);
            if (edges.empty()) break;
            changed.clear();
            for (label e : edges) {
                const auto& ef = pp.edgeFaces[static_cast<std::size_t>(e)];
                if (ef.size() != 2) continue;
                const label f0 = ef[0], f1 = ef[1];
                const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                const bool consistent = forward(f0, ed) ^ forward(f1, ed);
                int& s0 = state[static_cast<std::size_t>(f0)];
                int& s1 = state[static_cast<std::size_t>(f1)];
                if (s0 == Unvisited) {
                    if (s1 == Unvisited) throw std::runtime_error("orientedSurface: walk reached two unvisited faces");
                    s0 = consistent ? s1 : (s1 == Flip ? NoFlip : Flip);
                    changed.push_back(f0);
                } else if (s1 == Unvisited) {
                    s1 = consistent ? s0 : (s0 == Flip ? NoFlip : Flip);
                    changed.push_back(f1);
                }
            }
            if (changed.empty()) break;
        }
    }

    bool apply(const std::vector<int>& state) {
        bool any = false;
        for (std::size_t f = 0; f < state.size(); ++f) {
            if (state[f] == Unvisited) throw std::runtime_error("orientedSurface: unvisited face " + std::to_string(f));
            if (state[f] == Flip) {
                std::swap(s.faces[f][0], s.faces[f][1]);
                any = true;
            }
        }
        if (any) rebuild();
        return any;
    }

    // triSurfaceTools::edgeSide: true OUTSIDE, false INSIDE; unknown (edge
    // without two faces) reported through `known`.
    bool edgeSide(const V3& sample, const V3& nearest, label e, bool& known) const {
        const auto& ef = pp.edgeFaces[static_cast<std::size_t>(e)];
        if (ef.size() != 2) {
            known = false;
            return false;
        }
        known = true;
        const V3 n =
            scl(0.5, add(faceNormals[static_cast<std::size_t>(ef[0])], faceNormals[static_cast<std::size_t>(ef[1])]));
        return dot(sub(sample, nearest), n) > 0;
    }

    bool surfaceSide(const V3& sample, label fi, bool& known) const {
        const auto& t = s.faces[static_cast<std::size_t>(fi)];
        int type = 0, lbl = 0;
        const V3 nearest =
            nearestOnTri(s.points[static_cast<std::size_t>(t[0])], s.points[static_cast<std::size_t>(t[1])],
                         s.points[static_cast<std::size_t>(t[2])], sample, type, lbl);
        if (type == 0) {
            known = true;
            return dot(sub(sample, nearest), faceNormals[static_cast<std::size_t>(fi)]) > 0;
        }
        if (type == 2)
            return edgeSide(sample, nearest, pp.faceEdges[static_cast<std::size_t>(fi)][static_cast<std::size_t>(lbl)],
                            known);
        const label pi = pp.localFaces[static_cast<std::size_t>(fi)][static_cast<std::size_t>(lbl)];
        const V3& base = s.points[static_cast<std::size_t>(pp.meshPoints[static_cast<std::size_t>(pi)])];
        double minDistSqr = 1e30;  // sqr(GREAT)
        label minEdge = -1;
        for (label e : pp.pointEdges[static_cast<std::size_t>(pi)]) {
            const auto& ed = pp.edges[static_cast<std::size_t>(e)];
            const label other = ed[0] == pi ? ed[1] : ed[0];
            V3 eVec = sub(s.points[static_cast<std::size_t>(pp.meshPoints[static_cast<std::size_t>(other)])], base);
            const double magE = std::sqrt(dot(eVec, eVec));
            if (magE > 1e-300) {
                eVec = {eVec[0] / magE, eVec[1] / magE, eVec[2] / magE};
                const V3 d = sub(sample, add(base, eVec));
                const double distSqr = dot(d, d);
                if (distSqr < minDistSqr) {
                    minDistSqr = distSqr;
                    minEdge = e;
                }
            }
        }
        if (minEdge < 0) throw std::runtime_error("orientedSurface: did not find an edge at the nearest vertex");
        return edgeSide(sample, nearest, minEdge, known);
    }

    bool orient(const V3& sample, bool orientOutside) {
        const std::size_t nF = s.faces.size();
        bool topo = false;
        if (nF > 0) {
            std::vector<int> state(nF, Unvisited);
            for (std::size_t f = 0; f < nF; ++f)
                if (state[f] == Unvisited) {
                    state[f] = NoFlip;
                    walk(static_cast<label>(f), state);
                }
            topo = apply(state);
        }
        std::vector<int> state(nF, Unvisited);
        while (true) {
            double minDist = 1e15;  // GREAT
            label minF = -1;
            for (std::size_t f = 0; f < nF; ++f) {
                if (state[f] != Unvisited) continue;
                const auto& t = s.faces[f];
                int type = 0, lbl = 0;
                const V3 q =
                    nearestOnTri(s.points[static_cast<std::size_t>(t[0])], s.points[static_cast<std::size_t>(t[1])],
                                 s.points[static_cast<std::size_t>(t[2])], sample, type, lbl);
                const V3 d = sub(q, sample);
                const double dist = std::sqrt(dot(d, d));
                if (dist < minDist) {
                    minDist = dist;
                    minF = static_cast<label>(f);
                }
            }
            if (minF < 0) break;
            bool known = false;
            const bool outside = surfaceSide(sample, minF, known);
            state[static_cast<std::size_t>(minF)] = !known || outside == orientOutside ? NoFlip : Flip;
            walk(minF, state);
        }
        const bool geom = apply(state);
        return topo || geom;
    }
};

// A point argument "(x y z)".
V3 parsePoint(const std::string& text) {
    std::string t = text;
    for (char& c : t)
        if (c == '(' || c == ')') c = ' ';
    std::istringstream in(t);
    V3 p{};
    std::string tok[3], extra;
    if (text.find('(') == std::string::npos || !(in >> tok[0] >> tok[1] >> tok[2]) || (in >> extra))
        throw std::runtime_error("cannot read the point " + text + " (expected \"(x y z)\")");
    for (int i = 0; i < 3; ++i) {
        std::size_t used = 0;
        p[static_cast<std::size_t>(i)] = std::stod(tok[i], &used);
        if (used != tok[i].size()) throw std::runtime_error("cannot read the point " + text);
    }
    return p;
}

}  // namespace

int runSurfaceOrient(const std::vector<std::string>& argv) {
    constexpr const char* tool = "surfaceOrient";
    std::vector<std::string> args;
    double scale = -1;
    bool inside = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            if (a == "-scale" && i + 1 < argv.size()) {
                scale = std::stod(argv[++i]);
            } else if (a == "-inside") {
                inside = true;
            } else if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceOrient [-inside] [-scale <factor>] <input> <point> <output>\n"
                             "Orient the triangles of a surface consistently, with <point> (\"(x y z)\")\n"
                             "outside (or inside with -inside), as OpenFOAM's surfaceOrient does.\n";
                return 0;
            } else if (a.size() > 1 && a[0] == '-' && !std::isdigit(static_cast<unsigned char>(a[1])) && a[1] != '.') {
                io::refuse(tool, a + " is not supported yet");
            } else {
                args.push_back(a);
            }
        }
        if (args.size() != 3) throw std::runtime_error("expected <input> <point> <output> (vela surfaceOrient -help)");
        const std::string in = args[0], out = args[2];
        const V3 visible = parsePoint(args[1]);
        const std::string outExt = surfaceExt(out);
        if (outExt != "obj" && outExt != "stl" && outExt != "stlb" && outExt != "vtk")
            io::refuse(tool, "writing surface format ." + outExt + " is not supported yet");
        std::cout.precision(6);
        std::cout << "Reading surface from \"" << in << "\"\nOrienting surface such that visiblePoint (" << visible[0]
                  << ' ' << visible[1] << ' ' << visible[2] << ") is " << (inside ? "inside" : "outside") << "\n";
        if (scale > 0) std::cout << "Input scaling: " << scale << "\n";
        TriSurfaceData s = readTriSurface(in, tool);
        if (scale > 1e-15 && scale != 1.0)
            for (auto& p : s.points)
                for (double& c : p) c *= scale;
        Oriented o(s);
        const bool flipped = o.orient(visible, !inside);
        std::cout << (flipped ? "Flipped orientation of (part of) surface.\n"
                              : "Did not flip orientation of any triangle of surface.\n");
        std::cout << "Writing new surface to \"" << out << "\"\n";
        writeTriSurface(s, out, false, 6);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceOrient):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
