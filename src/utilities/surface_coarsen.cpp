// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceCoarsen <input> <factor> <output> [-scale s]`: OpenFOAM
// v1912's surfaceCoarsen, which runs Stan Melax's progressive-mesh
// reduction ("bunnylod", single precision) on the surface:
//  - every vertex caches the cheapest edge collapse to a neighbour: edge
//    length times the largest, over the vertex's faces, of the smallest
//    (1 - n_f . n_s)/2 over the faces s on that edge (no neighbours: cost
//    -0.01, nothing to collapse to);
//  - the vertex with the lowest cost (first in the live vertex list) is
//    collapsed onto its neighbour, removing the faces on the edge and
//    moving the others to the neighbour, until no vertex is left; the
//    removal order gives the permutation and collapse map;
//  - the first int(factor * nPoints) vertices of the permutation are kept,
//    faces are mapped through the collapse map and degenerate ones
//    dropped; all permuted points are written (unused ones too), as one
//    region.
// Triangles with repeated vertices (bunnylod asserts), results without
// triangles and formats other than obj/stl/stlb/vtk are refused.
#include "vela/utilities/surface_coarsen.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "surfaceCoarsen";

// bunnylod's single-precision vector.
struct FVec {
    float x = 0, y = 0, z = 0;
};
FVec operator-(const FVec& a, const FVec& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
float dotF(const FVec& a, const FVec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
FVec crossF(const FVec& a, const FVec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
float magF(const FVec& v) {
    const float s = v.x * v.x + v.y * v.y + v.z * v.z;
    return static_cast<float>(std::sqrt(static_cast<double>(s)));
}

// The progressive-mesh reduction with vertex and triangle labels in place
// of pointers; lists keep bunnylod's order (append, remove by shifting).
class Reducer {
public:
    Reducer(const std::vector<FVec>& pts, const std::vector<std::array<int, 3>>& tris) {
        const int nV = static_cast<int>(pts.size());
        v_.resize(static_cast<std::size_t>(nV));
        for (int i = 0; i < nV; ++i) {
            v_[static_cast<std::size_t>(i)].pos = pts[static_cast<std::size_t>(i)];
            live_.push_back(i);
        }
        for (const auto& t : tris) {
            Tri tr;
            tr.v = t;
            const int ti = static_cast<int>(t_.size());
            t_.push_back(tr);
            computeNormal(ti);
            for (int i = 0; i < 3; ++i) {
                V(t[static_cast<std::size_t>(i)]).face.push_back(ti);
                for (int j = 0; j < 3; ++j)
                    if (i != j) addUnique(V(t[static_cast<std::size_t>(i)]).nb, t[static_cast<std::size_t>(j)]);
            }
        }
        for (int v : live_) costAtVertex(v);
    }

    // ProgressiveMesh: fills map (collapse map) and permutation.
    void run(std::vector<int>& map, std::vector<int>& perm) {
        const std::size_t n = v_.size();
        perm.assign(n, 0);
        map.assign(n, 0);
        while (!live_.empty()) {
            int mn = live_[0];
            for (int v : live_)
                if (V(v).objdist < V(mn).objdist) mn = v;
            const int last = static_cast<int>(live_.size()) - 1;
            perm[static_cast<std::size_t>(mn)] = last;
            map[static_cast<std::size_t>(last)] = V(mn).collapse;
            collapse(mn, V(mn).collapse);
        }
        for (std::size_t i = 0; i < n; ++i) map[i] = map[i] == -1 ? 0 : perm[static_cast<std::size_t>(map[i])];
    }

private:
    struct Vert {
        FVec pos;
        std::vector<int> nb, face;
        float objdist = 0;
        int collapse = -1;
    };
    struct Tri {
        std::array<int, 3> v{};
        FVec normal;
    };
    Vert& V(int i) { return v_[static_cast<std::size_t>(i)]; }
    Tri& T(int i) { return t_[static_cast<std::size_t>(i)]; }
    static void addUnique(std::vector<int>& l, int x) {
        if (std::find(l.begin(), l.end(), x) == l.end()) l.push_back(x);
    }
    static void remove(std::vector<int>& l, int x) {
        auto it = std::find(l.begin(), l.end(), x);
        if (it == l.end()) throw std::runtime_error("bunnylod: removing an element that is not in the list");
        l.erase(it);
    }
    bool hasVertex(int t, int v) { return T(t).v[0] == v || T(t).v[1] == v || T(t).v[2] == v; }
    void computeNormal(int t) {
        const FVec& p0 = V(T(t).v[0]).pos;
        const FVec& p1 = V(T(t).v[1]).pos;
        const FVec& p2 = V(T(t).v[2]).pos;
        FVec n = crossF(p1 - p0, p2 - p1);
        T(t).normal = n;
        const float d = magF(n);
        if (d == 0) return;
        n.x /= d;
        n.y /= d;
        n.z /= d;
        T(t).normal = n;
    }
    void removeIfNonNeighbor(int v, int n) {
        auto& nb = V(v).nb;
        if (std::find(nb.begin(), nb.end(), n) == nb.end()) return;
        for (int f : V(v).face)
            if (hasVertex(f, n)) return;
        remove(nb, n);
    }
    void deleteTri(int t) {
        for (int i = 0; i < 3; ++i) remove(V(T(t).v[static_cast<std::size_t>(i)]).face, t);
        for (int i = 0; i < 3; ++i) {
            const int a = T(t).v[static_cast<std::size_t>(i)], b = T(t).v[static_cast<std::size_t>((i + 1) % 3)];
            removeIfNonNeighbor(a, b);
            removeIfNonNeighbor(b, a);
        }
    }
    void replaceVertex(int t, int vold, int vnew) {
        auto& tv = T(t).v;
        if (vold == tv[0])
            tv[0] = vnew;
        else if (vold == tv[1])
            tv[1] = vnew;
        else
            tv[2] = vnew;
        remove(V(vold).face, t);
        V(vnew).face.push_back(t);
        for (int i = 0; i < 3; ++i) {
            removeIfNonNeighbor(vold, tv[static_cast<std::size_t>(i)]);
            removeIfNonNeighbor(tv[static_cast<std::size_t>(i)], vold);
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                if (i != j) addUnique(V(tv[static_cast<std::size_t>(i)]).nb, tv[static_cast<std::size_t>(j)]);
        computeNormal(t);
    }
    void deleteVertex(int u) {
        while (!V(u).nb.empty()) {
            const int n = V(u).nb[0];
            remove(V(n).nb, u);
            remove(V(u).nb, n);
        }
        remove(live_, u);
    }
    float edgeCost(int u, int v) {
        const float edgelength = magF(V(v).pos - V(u).pos);
        float curvature = 0;
        std::vector<int> sides;
        for (int f : V(u).face)
            if (hasVertex(f, v)) sides.push_back(f);
        for (int f : V(u).face) {
            float mincurv = 1;
            for (int s : sides) {
                const float dotprod = dotF(T(f).normal, T(s).normal);
                const float c = (1 - dotprod) / 2.0f;
                mincurv = mincurv <= c ? mincurv : c;
            }
            curvature = curvature >= mincurv ? curvature : mincurv;
        }
        return edgelength * curvature;
    }
    void costAtVertex(int v) {
        if (V(v).nb.empty()) {
            V(v).collapse = -1;
            V(v).objdist = -0.01f;
            return;
        }
        V(v).objdist = 1000000;
        V(v).collapse = -1;
        for (int n : V(v).nb) {
            const float d = edgeCost(v, n);
            if (d < V(v).objdist) {
                V(v).collapse = n;
                V(v).objdist = d;
            }
        }
    }
    void collapse(int u, int v) {
        if (v < 0) {
            deleteVertex(u);
            return;
        }
        const std::vector<int> tmp = V(u).nb;
        for (int i = static_cast<int>(V(u).face.size()) - 1; i >= 0; --i) {
            const int f = V(u).face[static_cast<std::size_t>(i)];
            if (hasVertex(f, v)) deleteTri(f);
        }
        for (int i = static_cast<int>(V(u).face.size()) - 1; i >= 0; --i)
            replaceVertex(V(u).face[static_cast<std::size_t>(i)], u, v);
        deleteVertex(u);
        for (int n : tmp) costAtVertex(n);
    }

    std::vector<Vert> v_;
    std::vector<Tri> t_;
    std::vector<int> live_;
};

}  // namespace

int runSurfaceCoarsen(const std::vector<std::string>& argv) {
    std::vector<std::string> pos;
    double scaleFactor = -1;
    try {
        auto number = [](const std::string& s, const std::string& what) {
            std::size_t used = 0;
            double v = 0;
            try {
                v = std::stod(s, &used);
            } catch (const std::exception&) {
                used = 0;
            }
            if (used != s.size() || s.empty()) throw std::runtime_error(what + ": not a number: " + s);
            return v;
        };
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-scale" && i + 1 < argv.size()) {
                scaleFactor = number(argv[++i], "scale");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceCoarsen <input> <factor> <output> [-scale s]\n"
                             "Coarsen a surface with the progressive-mesh (bunnylod) reduction, as\n"
                             "OpenFOAM's surfaceCoarsen does; factor (0..1] is the fraction of vertices kept.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-' && s.size() > 1 &&
                       (std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.')) {
                throw std::runtime_error("Invalid option: " + s.substr(1));
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 3) throw std::runtime_error("expected three arguments: input factor output");
        const std::string inName = pos[0], outName = pos[2];
        const double reduction = number(pos[1], "factor");
        std::ostream& os = std::cout;
        os.precision(6);
        if (reduction <= 0 || reduction > 1) {
            std::ostringstream m;
            m.precision(6);
            m << "Reduction factor " << reduction
              << " should be within 0..1\n(it is the reduction in number of vertices)";
            throw std::runtime_error(m.str());
        }
        for (const std::string& n : {inName, outName}) {
            const std::string ext = surfaceExt(n);
            if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
                io::refuse(kTool, "surface format ." + ext + " is not supported yet");
        }
        os << "Input surface   :\"" << inName << "\"\nScaling factor  :" << scaleFactor
           << "\nReduction factor:" << reduction << "\nOutput surface  :\"" << outName << "\"\n\n";
        TriSurfaceData surf = readTriSurface(inName, kTool);
        if (scaleFactor > 0)
            for (auto& p : surf.points)
                for (double& c : p) c *= scaleFactor;
        os << "Surface:\n";
        writeTriSurfaceStats(surf, os);
        os << "\n";
        for (const auto& f : surf.faces)
            if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0])
                io::refuse(kTool, "triangles with a repeated vertex (bunnylod asserts)");

        std::vector<FVec> vert;
        for (const auto& p : surf.points)
            vert.push_back({static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2])});
        std::vector<std::array<int, 3>> tri = surf.faces;
        std::vector<int> collapseMap, perm;
        {
            Reducer r(vert, tri);
            r.run(collapseMap, perm);
        }
        std::vector<FVec> moved(vert.size());
        for (std::size_t i = 0; i < vert.size(); ++i) moved[static_cast<std::size_t>(perm[i])] = vert[i];
        for (auto& t : tri)
            for (int& v : t) v = perm[static_cast<std::size_t>(v)];

        const int renderNum = static_cast<int>(reduction * static_cast<double>(surf.points.size()));
        os << "Reducing to " << renderNum << " vertices\n";
        auto mapVertex = [&](int a) {
            if (renderNum <= 0) return 0;
            while (a >= renderNum) a = collapseMap[static_cast<std::size_t>(a)];
            return a;
        };
        TriSurfaceData out;
        for (const auto& t : tri) {
            const int p0 = mapVertex(t[0]), p1 = mapVertex(t[1]), p2 = mapVertex(t[2]);
            if (p0 == p1 || p1 == p2 || p2 == p0) continue;
            out.faces.push_back({p0, p1, p2});
            out.region.push_back(0);
        }
        if (out.faces.empty())
            io::refuse(kTool, "a coarsened surface without triangles (OpenFOAM writes an unnamed zone)");
        for (const FVec& v : moved)
            out.points.push_back({static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)});
        os << "Coarsened surface:\n";
        writeTriSurfaceStats(out, os);
        os << "\nWriting to file \"" << outName << "\"\n\n";
        writeTriSurface(out, outName, false, 6);
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceCoarsen):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
