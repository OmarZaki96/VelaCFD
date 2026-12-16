// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceInflate <input> <distance> <factor>`: OpenFOAM v1912's
// surfaceInflate. constant/triSurface/<input> is pushed out along its point
// normals by `distance`:
//  - features: surfaceFeatures with included angle 180 - featureAngle
//    (default featureAngle 180, i.e. only open, non-manifold and region
//    edges); feature points have more than two feature edges, or two at an
//    angle;
//  - point normals: the faces' area normals weighted by
//    |areaNormal| / (|e1|^2 |e2|^2 + VSMALL) over the two edges at the
//    point, normalised; points on feature edges (not feature points) take
//    the normalised sum of the feature edges' average face normals;
//  - each time step (runTime.loop(), writeControl timeStep) moves the
//    initial points by the displacement, logs bounding box, average scale
//    and displacement, and casts a segment from initial + 1e-9*d to
//    initial + factor*d per point against the moved surface (triSurface
//    octree, findLineAny): a hit on a triangle not using the point lowers
//    its scale by 0.2 (not below 0); -checkSelfIntersection adds edges that
//    newly cut the surface;
//  - no hits: write (at write times) and stop; otherwise the scale is
//    min-smoothed nSmooth times (1/length edge weights, min(f, (f+avg)/2)),
//    the displacement rescaled to distance*scale, and the points near the
//    hits are Lloyd-smoothed nSmooth times (feature points along their
//    feature edges' midpoints);
//  - written: <time>/triSurface/<input> and <time>/uniform/time; an empty
//    uniform/functionObjects/functionObjectProperties only when the loop
//    goes on after the write (Time::run executes the function objects at
//    the next call); -debug writes isScaledPoint.obj.
// Formats other than obj/stl/stlb/vtk, non-compact surfaces, a scale field
// to read, write controls other than timeStep and colliding time names are
// refused.
#include "vela/utilities/surface_inflate.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#endif
#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSurfaceInflate(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceInflate):\nunsupported [surfaceInflate]: single-precision "
                 "builds (VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "surfaceInflate";
constexpr double kPi = 3.14159265358979323846;
constexpr double kSmall = 1e-15, kVSmall = 1e-300, kRootVSmall = 1e-150;

std::string vecStr(const Vec3& v) {
    std::ostringstream s;
    s.precision(6);
    s << "(" << v.x << " " << v.y << " " << v.z << ")";
    return s.str();
}

// vector::normalise: divide by the magnitude, zero below ROOTVSMALL.
Vec3 normalised(const Vec3& v) {
    const double s = mag(v);
    if (s < kRootVSmall) return Vec3{0, 0, 0};
    return v / s;
}

// triFace::areaNormal: 0.5*((b - a)^(c - a)).
Vec3 triAreaNormal(const Vec3& a, const Vec3& b, const Vec3& c) { return 0.5 * cross(b - a, c - a); }

struct Surface {
    std::vector<Vec3> pts;                    // all (global) points
    std::vector<std::array<label, 3> > tris;  // global labels
};

// The triSurfaceSearch octree of the (current) surface.
class SurfTree {
public:
    explicit SurfTree(const Surface& s) : s_(s) {
        if (s.tris.empty()) return;
        std::vector<char> used(s.pts.size(), 0);
        for (const auto& f : s.tris)
            for (label v : f) used[static_cast<std::size_t>(v)] = 1;
        std::vector<Vec3> upts;
        for (std::size_t i = 0; i < s.pts.size(); ++i)
            if (used[i]) upts.push_back(s.pts[i]);
        tree_.build(
            octree::searchDomain(upts), static_cast<label>(s.tris.size()),
            [&](label t, const octree::Box& b) { return trigeom::triOverlapsBox(P(t, 0), P(t, 1), P(t, 2), b); }, 10);
    }
    // findLine(Any) with treeDataTriSurface's intersection (tolerance 1e-14);
    // skip(t) excludes triangles.
    template <class Skip>
    label findLine(bool any, const Vec3& a, const Vec3& b, Skip skip) const {
        if (tree_.empty()) return -1;
        Vec3 hp;
        return tree_.findLine(
            any, a, b, 1e-14,
            [&](label t, const Vec3& st, const Vec3& en, Vec3& pt) {
                if (skip(t)) return false;
                double u;
                return trigeom::triIntersect(P(t, 0), P(t, 1), P(t, 2), st, en - st, 1e-14, pt, u) && u <= 1;
            },
            hp);
    }

private:
    const Vec3& P(label t, int k) const {
        return s_.pts[static_cast<std::size_t>(s_.tris[static_cast<std::size_t>(t)][static_cast<std::size_t>(k)])];
    }
    const Surface& s_;
    octree::Tree tree_;
};

}  // namespace

int runSurfaceInflate(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    std::vector<std::string> pos;
    bool checkSelf = false, debug = false;
    long nSmooth = 10;
    double featureAngle = 180;
    const auto wallStart = std::chrono::steady_clock::now();
    const std::clock_t cpuStart = std::clock();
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
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-checkSelfIntersection") {
                checkSelf = true;
            } else if (s == "-debug") {
                debug = true;
            } else if (s == "-nSmooth" && i + 1 < argv.size()) {
                const double v = number(argv[++i], "nSmooth");
                if (v != std::floor(v)) throw std::runtime_error("nSmooth: not an integer: " + argv[i]);
                nSmooth = static_cast<long>(v);
            } else if (s == "-featureAngle" && i + 1 < argv.size()) {
                featureAngle = number(argv[++i], "featureAngle");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceInflate <input> <distance> <factor> [-checkSelfIntersection]\n"
                             "       [-nSmooth n] [-featureAngle a] [-debug] [-case <dir>]\n"
                             "Inflate constant/triSurface/<input> along its point normals, as OpenFOAM's\n"
                             "surfaceInflate does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-' && s.size() > 1 &&
                       (std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.')) {
                // argList takes "-0.05" for an option too (no negative distances).
                throw std::runtime_error("Invalid option: " + s.substr(1));
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 3) throw std::runtime_error("expected three arguments: input distance factor");
        const std::string inputName = pos[0];
        const double distance = number(pos[1], "distance");
        const double extendFactor = number(pos[2], "factor");

        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        if (control.startFrom != "startTime") io::refuse(kTool, "startFrom " + control.startFrom);
        if (control.writeControl != "timeStep") io::refuse(kTool, "writeControl " + control.writeControl);
        if (control.stopAt != "endTime") io::refuse(kTool, "stopAt " + control.stopAt);
        if (control.writeCompression) io::refuse(kTool, "writeCompression on");
        const int prec = control.writePrecision;

        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\n";
        os << "Inflating surface " << inputName << " according to point normals\n"
           << "    distance               : " << distance << "\n"
           << "    safety factor          : " << extendFactor << "\n"
           << "    self intersection test : " << (checkSelf ? 1 : 0) << "\n"
           << "    smoothing iterations   : " << nSmooth << "\n"
           << "    feature angle          : " << featureAngle << "\n\n";
        if (extendFactor < 1 || extendFactor > 10) {
            std::ostringstream m;
            m.precision(6);
            m << "Illegal safety factor " << extendFactor << ". It is usually 1..2";
            throw std::runtime_error(m.str());
        }

        const std::string ext = surfaceExt(inputName);
        if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
            io::refuse(kTool, "surface format ." + ext + " is not supported yet");
        const TriSurfaceData data = readTriSurface((root / "constant" / "triSurface" / inputName).string(), kTool);
        const StartTime startT = startTimeOf(control, caseDir);
        const std::string startName = startT.name;
        if (fs::exists(root / startName / "triSurface" / "scale") ||
            fs::exists(root / startName / "triSurface" / "scale.gz"))
            io::refuse(kTool, "reading a scale field (" + startName + "/triSurface/scale)");

        Surface s;
        for (const auto& p : data.points) s.pts.push_back(Vec3{p[0], p[1], p[2]});
        for (const auto& f : data.faces) s.tris.push_back({f[0], f[1], f[2]});
        std::vector<std::vector<label> > faces;
        for (const auto& f : s.tris) faces.push_back({f[0], f[1], f[2]});
        const PrimitivePatch pp(faces);
        const std::size_t nP = pp.nPoints(), nE = pp.edges.size(), nF = s.tris.size();
        if (nP != s.pts.size()) io::refuse(kTool, "a surface with unused points (not compact)");
        const std::vector<label>& mp = pp.meshPoints;
        std::vector<std::vector<label> > pointFaces(nP);
        for (std::size_t f = 0; f < nF; ++f)
            for (label v : pp.localFaces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
        auto gp = [&](label local) -> Vec3& {
            return s.pts[static_cast<std::size_t>(mp[static_cast<std::size_t>(local)])];
        };

        // Face unit normals (PrimitivePatch::faceNormals on the initial points).
        std::vector<Vec3> faceNormals(nF);
        for (std::size_t f = 0; f < nF; ++f) {
            const auto& t = s.tris[f];
            const Vec3 n = triAreaNormal(s.pts[static_cast<std::size_t>(t[0])], s.pts[static_cast<std::size_t>(t[1])],
                                         s.pts[static_cast<std::size_t>(t[2])]);
            const double m = mag(n);
            faceNormals[f] = m < kRootVSmall ? Vec3{0, 0, 0} : n / m;
        }

        // surfaceFeatures(s, 180 - featureAngle).
        const double includedAngle = 180.0 - featureAngle;
        const double minCos = std::cos((180.0 - includedAngle) * (kPi / 180.0));
        const bool selectAll = std::abs(minCos - 1.0) < kSmall;
        std::vector<char> featEdge(nE, 0);
        for (std::size_t e = 0; e < nE; ++e) {
            const auto& ef = pp.edgeFaces[e];
            if (ef.size() != 2) {
                featEdge[e] = 1;
                continue;
            }
            const auto f0 = static_cast<std::size_t>(ef[0]), f1 = static_cast<std::size_t>(ef[1]);
            if (data.region[f0] != data.region[f1])
                featEdge[e] = 1;
            else if (selectAll || dot(faceNormals[f0], faceNormals[f1]) < minCos)
                featEdge[e] = 1;
        }
        std::vector<char> isFeaturePoint(nP, 0);
        long nFeatPts = 0, nFeatEdges = 0;
        for (char c : featEdge) nFeatEdges += c;
        for (std::size_t p = 0; p < nP; ++p) {
            int n = 0;
            for (label e : pp.pointEdges[p]) n += featEdge[static_cast<std::size_t>(e)];
            bool fp = n > 2;
            if (n == 2) {
                std::vector<Vec3> vecs;
                for (label e : pp.pointEdges[p]) {
                    if (!featEdge[static_cast<std::size_t>(e)]) continue;
                    const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                    const Vec3 v = gp(ed[1]) - gp(ed[0]);
                    const double m = mag(v);
                    if (m > kSmall) vecs.push_back(v / m);
                }
                fp = vecs.size() == 2 && std::abs(dot(vecs[0], vecs[1])) < minCos;
            }
            if (fp) {
                isFeaturePoint[p] = 1;
                ++nFeatPts;
            }
        }
        os << "Detected features:\n    feature points : " << nFeatPts << " out of " << nP
           << "\n    feature edges : " << nFeatEdges << " out of " << nE << "\n\n";

        const std::vector<Vec3> initialPoints = s.pts;
        os << "Constructing field scale\n\n";
        std::vector<double> scale(nP, 1.0);

        os << "Calculating vertex normals\n\n";
        std::vector<Vec3> normals(nP, Vec3{0, 0, 0});
        for (std::size_t p = 0; p < nP; ++p) {
            const label pg = mp[p];
            for (label f : pointFaces[p]) {
                const auto& t = s.tris[static_cast<std::size_t>(f)];
                auto P = [&](int k) -> const Vec3& {
                    return s.pts[static_cast<std::size_t>(t[static_cast<std::size_t>(k)])];
                };
                const Vec3 an = triAreaNormal(P(0), P(1), P(2));
                int idx = 0;
                while (t[static_cast<std::size_t>(idx)] != pg) ++idx;
                const Vec3 e1 = P(idx) - P((idx + 1) % 3);
                const Vec3 e2 = P(idx) - P((idx + 2) % 3);
                const double w = mag(an) / (magSqr(e1) * magSqr(e2) + kVSmall);
                normals[p] += w * an;
            }
            normals[p] = normalised(normals[p]);
        }
        {
            std::vector<long> nNormals(nP, 0);
            for (std::size_t e = 0; e < nE; ++e)
                if (featEdge[e])
                    for (label v : pp.edges[e])
                        if (!isFeaturePoint[static_cast<std::size_t>(v)])
                            normals[static_cast<std::size_t>(v)] = Vec3{0, 0, 0};
            for (std::size_t e = 0; e < nE; ++e) {
                if (!featEdge[e]) continue;
                Vec3 n{0, 0, 0};
                for (label f : pp.edgeFaces[e]) n += faceNormals[static_cast<std::size_t>(f)];
                n /= static_cast<double>(pp.edgeFaces[e].size());
                for (label v : pp.edges[e])
                    if (!isFeaturePoint[static_cast<std::size_t>(v)]) {
                        normals[static_cast<std::size_t>(v)] += n;
                        ++nNormals[static_cast<std::size_t>(v)];
                    }
            }
            for (std::size_t p = 0; p < nP; ++p)
                if (nNormals[p] > 0) normals[p] = normalised(normals[p]);
            for (std::size_t p = 0; p < nP; ++p)
                if (std::abs(mag(normals[p]) - 1) > kSmall) throw std::runtime_error("unitialised");
        }

        os << "Constructing field pointDisplacement\n\n";
        std::vector<Vec3> pd(nP);
        for (std::size_t p = 0; p < nP; ++p) pd[p] = (distance * scale[p]) * normals[p];

        auto detectSelf = [&](const SurfTree& tree, std::vector<char>& hit) {
            hit.assign(nE, 0);
            for (std::size_t e = 0; e < nE; ++e) {
                const auto& ed = pp.edges[e];
                hit[e] = tree.findLine(false, gp(ed[0]), gp(ed[1]), [&](label t) {
                    const auto& f = pp.localFaces[static_cast<std::size_t>(t)];
                    return std::find(f.begin(), f.end(), ed[0]) != f.end() ||
                           std::find(f.begin(), f.end(), ed[1]) != f.end();
                }) >= 0;
            }
        };

        std::vector<char> isScaledPoint(nP, 0);
        std::vector<char> initialIsEdgeIntersecting(nE, 1);
        if (checkSelf) {
            const SurfTree tree(s);
            detectSelf(tree, initialIsEdgeIntersecting);
        }

        // Edge numbering helpers for the smoothers.
        auto avg = [&](const std::vector<double>& fld, const std::vector<double>& w) {
            std::vector<double> res(nP, 0.0), sumW(nP, 0.0);
            for (std::size_t e = 0; e < nE; ++e) {
                const auto a = static_cast<std::size_t>(pp.edges[e][0]), b = static_cast<std::size_t>(pp.edges[e][1]);
                res[a] += w[e] * fld[b];
                sumW[a] += w[e];
                res[b] += w[e] * fld[a];
                sumW[b] += w[e];
            }
            for (std::size_t p = 0; p < nP; ++p) {
                if (std::abs(sumW[p]) < kVSmall)
                    res[p] = fld[p];
                else
                    res[p] /= sumW[p];
            }
            return res;
        };
        auto extend = [&](std::vector<char>& set) {
            std::vector<char> n = set;
            for (const auto& e : pp.edges) {
                if (set[static_cast<std::size_t>(e[0])]) n[static_cast<std::size_t>(e[1])] = 1;
                if (set[static_cast<std::size_t>(e[1])]) n[static_cast<std::size_t>(e[0])] = 1;
            }
            long a = 0, b = 0;
            for (char c : set) a += c;
            for (char c : n) b += c;
            os << "From points-to-smooth " << a << " to " << b << "\n";
            set.swap(n);
        };

        double t = control.startTime;
        long timeIndex = 0;
        const long writeInterval = std::max(1L, static_cast<long>(control.writeInterval));
        std::string prevName = startName;
        auto write = [&](const std::string& tn, bool props) {
            if (timeIndex % writeInterval != 0) return;
            const fs::path dir = root / tn;
            fs::create_directories(dir / "triSurface");
            fs::create_directories(dir / "uniform");
            TriSurfaceData w = data;
            for (std::size_t i = 0; i < s.pts.size(); ++i) w.points[i] = {s.pts[i].x, s.pts[i].y, s.pts[i].z};
            writeTriSurface(w, (dir / "triSurface" / inputName).string(), false, prec);
            io::WriteOptions ascii;
            ascii.precision = prec;
            std::string body = io::fileHeader("dictionary", tn + "/uniform", "time", ascii);
            std::string v, dt;
            io::appendScalar(v, t, 0);
            io::appendScalar(dt, control.deltaT, 0);
            body += "value           " + v + ";\n\nname            \"" + tn + "\";\n\nindex           " +
                    std::to_string(timeIndex) + ";\n\ndeltaT          " + dt + ";\n\ndeltaT0         " + dt + ";\n\n";
            body += io::fileFooter();
            io::writeFileContents((dir / "uniform" / "time").string(), body, false);
            if (!props) return;
            fs::create_directories(dir / "uniform" / "functionObjects");
            io::writeFileContents(
                (dir / "uniform" / "functionObjects" / "functionObjectProperties").string(),
                io::fileHeader("dictionary", tn + "/uniform/functionObjects", "functionObjectProperties", ascii) +
                    "\n" + io::fileFooter(),
                false);
        };

        while (t < control.endTime - 0.5 * control.deltaT) {
            t = t + control.deltaT;
            ++timeIndex;
            const std::string tn = io::timeName(t, control);
            if (tn == prevName)
                io::refuse(kTool, "time names that collide at timePrecision " + std::to_string(control.timePrecision));
            prevName = tn;
            os << "Time = " << tn << "\n\n";

            s.pts = initialPoints;
            for (std::size_t i = 0; i < nP; ++i) gp(static_cast<label>(i)) += pd[i];
            Vec3 bmin{1e300, 1e300, 1e300}, bmax{-1e300, -1e300, -1e300};
            for (const Vec3& p : s.pts) {
                bmin = Vec3{std::min(bmin.x, p.x), std::min(bmin.y, p.y), std::min(bmin.z, p.z)};
                bmax = Vec3{std::max(bmax.x, p.x), std::max(bmax.y, p.y), std::max(bmax.z, p.z)};
            }
            os << "Bounding box : " << vecStr(bmin) << " " << vecStr(bmax) << "\n";
            for (std::size_t p = 0; p < nP; ++p) scale[p] = pointFaces[p].empty() ? 1.0 : mag(pd[p]) / distance;
            double sumS = 0;
            Vec3 sumD{0, 0, 0};
            for (std::size_t p = 0; p < nP; ++p) {
                sumS += scale[p];
                sumD += pd[p];
            }
            const double nPd = static_cast<double>(nP);
            os << "Scale        : " << (nP ? sumS / nPd : 0.0) << "\n";
            os << "Displacement : " << vecStr(nP ? sumD / nPd : Vec3{0, 0, 0}) << "\n";

            // detectIntersectionPoints
            std::vector<char> onHit(nP, 0);
            long nHits = 0;
            {
                const SurfTree tree(s);
                const double tol = 1e-9;  // max(1e-9, 10*1e-14)
                for (std::size_t p = 0; p < nP; ++p) {
                    const Vec3& ip = initialPoints[static_cast<std::size_t>(mp[p])];
                    const Vec3 st = ip + tol * pd[p];
                    const Vec3 en = ip + extendFactor * pd[p];
                    const label h = tree.findLine(true, st, en, [](label) { return false; });
                    if (h < 0) continue;
                    const auto& f = pp.localFaces[static_cast<std::size_t>(h)];
                    if (std::find(f.begin(), f.end(), static_cast<label>(p)) != f.end()) continue;
                    scale[p] = std::max(0.0, scale[p] - 0.2);
                    onHit[p] = 1;
                    ++nHits;
                }
                if (checkSelf) {
                    std::vector<char> inter;
                    detectSelf(tree, inter);
                    for (std::size_t e = 0; e < nE; ++e) {
                        if (!inter[e] || initialIsEdgeIntersecting[e]) continue;
                        for (label v : pp.edges[e]) {
                            const auto vi = static_cast<std::size_t>(v);
                            if (onHit[vi]) continue;
                            onHit[vi] = 1;
                            os << "Additional self intersection at " << vecStr(gp(v)) << "\n";
                            scale[vi] = std::max(0.0, scale[vi] - 0.2);
                            ++nHits;
                        }
                    }
                }
            }
            os << "Detected " << nHits << " intersections\n\n";
            if (nHits == 0) {
                write(tn, false);
                break;
            }
            for (std::size_t p = 0; p < nP; ++p)
                if (onHit[p]) isScaledPoint[p] = 1;

            // minSmooth nSmooth times (all points).
            for (long it = 0; it < nSmooth; ++it) {
                const std::vector<double> old = scale;
                std::vector<double> w(nE);
                for (std::size_t e = 0; e < nE; ++e)
                    w[e] = 1.0 / std::max(mag(gp(pp.edges[e][0]) - gp(pp.edges[e][1])), 1e-15);
                const std::vector<double> a = avg(old, w);
                for (std::size_t p = 0; p < nP; ++p) scale[p] = std::min(old[p], 0.5 * old[p] + 0.5 * a[p]);
            }
            for (std::size_t p = 0; p < nP; ++p) {
                const double m = mag(pd[p]);
                if (m == 0) io::refuse(kTool, "a point displacement of zero length (OpenFOAM divides by zero)");
                pd[p] *= (distance * scale[p]) / m;
            }

            // lloydsSmoothing
            std::vector<char> smooth = onHit;
            extend(smooth);
            for (long it = 0; it < nSmooth; ++it) {
                std::vector<Vec3> fc(nF);
                for (std::size_t f = 0; f < nF; ++f) {
                    const auto& tr = s.tris[f];
                    fc[f] =
                        (1.0 / 3.0) * (s.pts[static_cast<std::size_t>(tr[0])] + s.pts[static_cast<std::size_t>(tr[1])] +
                                       s.pts[static_cast<std::size_t>(tr[2])]);
                }
                std::vector<Vec3> newPoints = s.pts;
                for (std::size_t p = 0; p < nP; ++p) {
                    if (!smooth[p] || isFeaturePoint[p]) continue;
                    Vec3 a{0, 0, 0};
                    for (label f : pointFaces[p]) a += fc[static_cast<std::size_t>(f)];
                    a /= static_cast<double>(pointFaces[p].size());
                    newPoints[static_cast<std::size_t>(mp[p])] = a;
                }
                std::vector<Vec3> pSum(nP, Vec3{0, 0, 0});
                std::vector<long> nSum(nP, 0);
                for (std::size_t e = 0; e < nE; ++e) {
                    if (!featEdge[e]) continue;
                    const auto& ed = pp.edges[e];
                    const Vec3 mid = 0.5 * (gp(ed[0]) + gp(ed[1]));
                    for (label v : ed) {
                        pSum[static_cast<std::size_t>(v)] += mid;
                        ++nSum[static_cast<std::size_t>(v)];
                    }
                }
                for (std::size_t p = 0; p < nP; ++p)
                    if (smooth[p] && isFeaturePoint[p] && nSum[p] >= 2)
                        newPoints[static_cast<std::size_t>(mp[p])] = pSum[p] / static_cast<double>(nSum[p]);
                s.pts = newPoints;
                extend(smooth);
            }
            for (std::size_t i = 0; i < nP; ++i)
                pd[i] = gp(static_cast<label>(i)) - initialPoints[static_cast<std::size_t>(mp[i])];

            write(tn, true);
            const double cpu = static_cast<double>(std::clock() - cpuStart) / CLOCKS_PER_SEC;
            const auto wall =
                std::chrono::duration_cast<std::chrono::seconds>(std::chrono::steady_clock::now() - wallStart);
            os << "ExecutionTime = " << cpu << " s  ClockTime = " << wall.count() << " s\n\n";
        }

        long nScaled = 0;
        for (char c : isScaledPoint) nScaled += c;
        os << "Detected overall intersecting points " << nScaled << " out of " << nP << "\n\n";
        if (debug) {
            std::ostringstream o;
            o.precision(prec);
            for (std::size_t p = 0; p < nP; ++p)
                if (isScaledPoint[p]) {
                    const Vec3& q = initialPoints[static_cast<std::size_t>(mp[p])];
                    o << "v " << q.x << ' ' << q.y << ' ' << q.z << "\n";
                }
            io::writeFileContents((root / "isScaledPoint.obj").string(), o.str(), false);
        }
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceInflate):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
