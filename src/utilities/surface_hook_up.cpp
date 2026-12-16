// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceHookUp`: OpenFOAM v1912's surfaceHookUp. The surfaces listed
// in system/surfaceHookUpDict (triSurfaceMesh entries, read from
// constant/triSurface/<key>) are stitched along their open edges:
//  - each iteration numbers every surface as PrimitivePatch does (points by
//    first use, internal edges first) and builds an octree of its open edges
//    (bounding box of the points extended with Random(17301893), max level
//    8, leaf size 10, duplicity 3; an edge goes into an octant when its
//    segment crosses the box);
//  - every open-edge point (ascending) looks in every surface's tree for the
//    nearest open edge within the hook distance whose foot lies strictly
//    inside the edge, skipping edges whose label is one of the point's own
//    edge labels (in any surface, as OpenFOAM does); the nearest over the
//    trees wins (strictly nearer);
//  - unless the edge's face was already split this iteration or the point
//    lies within the match tolerance (squared distance below
//    max(1e-6*distance, 1e-15)) of an edge end, the face is split at the
//    point into two triangles (the first replacing it, the second appended);
//    a point of another surface is appended to that surface's points;
//  - iterations stop when nothing was split (at most 100).
// Each surface is written as constant/triSurface/hookedSurface_<key>.
// Renamed or scaled surfaces, geometry other than triSurfaceMesh and -dict
// are refused.
#include "vela/utilities/surface_hook_up.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#endif
#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSurfaceHookUp(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceHookUp):\nunsupported [surfaceHookUp]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "surfaceHookUp";

struct Surf {
    std::string key;
    std::vector<std::string> patches;
    std::vector<std::array<label, 3> > faces;  // point labels
    std::vector<int> region;
    std::vector<Vec3> points;
};

// One surface as PrimitivePatch numbers it, with its open-edge tree.
struct Local {
    PrimitivePatch pp;
    std::vector<Vec3> lp;
    std::vector<std::array<label, 3> > lf;
    std::vector<label> bPoints;
    octree::Tree tree;
    explicit Local(const Surf& s) : pp(toFaces(s)) {
        lp.reserve(pp.meshPoints.size());
        for (label m : pp.meshPoints) lp.push_back(s.points[static_cast<std::size_t>(m)]);
        for (const auto& f : pp.localFaces) lf.push_back({f[0], f[1], f[2]});
        std::set<label> bp;
        for (std::size_t e = static_cast<std::size_t>(pp.nInternalEdges); e < pp.edges.size(); ++e) {
            bp.insert(pp.edges[e][0]);
            bp.insert(pp.edges[e][1]);
        }
        bPoints.assign(bp.begin(), bp.end());
        const label nB = static_cast<label>(pp.edges.size()) - pp.nInternalEdges;
        if (nB > 0 && !lp.empty()) {
            const octree::Box bb = octree::searchDomain(lp, 17301893u);
            tree.build(
                bb, nB,
                [&](label i, const octree::Box& b) {
                    const auto& e = pp.edges[static_cast<std::size_t>(pp.nInternalEdges + i)];
                    return b.intersectsSegment(lp[static_cast<std::size_t>(e[0])], lp[static_cast<std::size_t>(e[1])]);
                },
                8, 10, 3.0);
        }
    }
    static std::vector<std::vector<label> > toFaces(const Surf& s) {
        std::vector<std::vector<label> > f;
        f.reserve(s.faces.size());
        for (const auto& t : s.faces) f.push_back({t[0], t[1], t[2]});
        return f;
    }
};


// line::nearestDist: hit only when the foot lies strictly inside the edge.
bool edgeNearest(const Vec3& a, const Vec3& b, const Vec3& p, Vec3& foot, double& dist) {
    const Vec3 v = b - a;
    const Vec3 w = p - a;
    const double c1 = v.x * w.x + v.y * w.y + v.z * w.z;
    if (c1 <= 0) return false;
    const double c2 = v.x * v.x + v.y * v.y + v.z * v.z;
    if (c2 <= c1) return false;
    const double t = c1 / c2;
    foot = a + t * v;
    dist = std::sqrt(magSqr(p - foot));
    return true;
}

}  // namespace

int runSurfaceHookUp(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    std::vector<std::string> pos;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceHookUp <hookTolerance> [-case <dir>]\n"
                             "Hook surfaces (system/surfaceHookUpDict) to each other by splitting faces along\n"
                             "close open edges, as OpenFOAM's surfaceHookUp does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-' &&
                       !(s.size() > 1 && (std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.'))) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 1) throw std::runtime_error("expected one argument: hookTolerance");
        std::size_t used = 0;
        const double dist = std::stod(pos[0], &used);
        if (used != pos[0].size()) throw std::runtime_error("hookTolerance: not a number: " + pos[0]);

        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        (void)control;
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "surfaceHookUpDict").string(), po);
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\nReading surfaceHookUpDict\n\n";

        std::vector<Surf> surfs;
        for (const io::Entry* e : dict.entries()) {
            if (!e->isDict()) throw std::runtime_error("Found non-dictionary entry " + e->keyword());
            const io::Dictionary& g = e->dict();
            const std::string type = g.get<std::string>("type");
            if (type != "triSurfaceMesh") io::refuse(kTool, "geometry type " + type + " (only triSurfaceMesh)");
            for (const io::Entry* ge : g.entries())
                if (ge->keyword() != "type")
                    io::refuse(kTool, "surface entry " + ge->keyword() + " of " + e->keyword());
            Surf s;
            s.key = e->keyword();
            const std::string ext = surfaceExt(s.key);
            if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
                io::refuse(kTool, "surface format ." + ext + " is not supported yet");
            const TriSurfaceData d = readTriSurface((root / "constant" / "triSurface" / s.key).string(), kTool);
            s.patches = patchNames(d);
            s.region = d.region;
            for (const auto& f : d.faces) s.faces.push_back({f[0], f[1], f[2]});
            for (const auto& p : d.points) s.points.push_back(Vec3{p[0], p[1], p[2]});
            surfs.push_back(std::move(s));
        }

        const double matchTolerance = std::max(1e-6 * dist, 1e-15);
        const int maxIters = 100;
        os << "Hooking distance = " << dist << "\n";
        os << "\nReading surfaces: \n";
        for (const Surf& s : surfs) {
            os << "\n    Surface     = " << s.key << "\n";
            for (const std::string& r : s.patches) os << "        Regions = " << r << "\n";
        }

        const std::size_t nS = surfs.size();
        label nChanged = 0;
        int nIters = 1;
        do {
            os << "\nIteration = " << nIters++ << "\n";
            nChanged = 0;
            std::vector<Local> loc;
            loc.reserve(nS);
            for (const Surf& s : surfs) loc.emplace_back(s);
            std::vector<std::vector<std::array<label, 3> > > newFaces(nS);
            std::vector<std::vector<int> > newRegion(nS);
            std::vector<std::vector<Vec3> > newPoints(nS);
            std::vector<std::vector<char> > visited(nS);
            for (std::size_t s = 0; s < nS; ++s) {
                newFaces[s] = loc[s].lf;
                newRegion[s] = surfs[s].region;
                newPoints[s] = loc[s].lp;
                visited[s].assign(loc[s].lf.size(), 0);
            }
            for (std::size_t si = 0; si < nS; ++si) {
                const Local& L = loc[si];
                const std::size_t nBP = L.bPoints.size();
                std::vector<bool> hit(nBP, false);
                std::vector<label> hitIndex(nBP, -1), hitTree(nBP, -1);
                std::vector<Vec3> hitPt(nBP);
                for (std::size_t b = 0; b < nBP; ++b) {
                    const label pointi = L.bPoints[b];
                    const Vec3 sample = L.lp[static_cast<std::size_t>(pointi)];
                    const std::vector<label>& mask = L.pp.pointEdges[static_cast<std::size_t>(pointi)];
                    for (std::size_t t = 0; t < nS; ++t) {
                        const Local& T = loc[t];
                        if (T.tree.empty()) continue;
                        Vec3 nearPt{};
                        const label idx = T.tree.findNearest(
                            sample, dist * dist,
                            [&](const std::vector<label>& indices, const Vec3& smp, double& dSqr, label& minIndex) {
                                for (label index : indices) {
                                    const label edgeIndex = T.pp.nInternalEdges + index;
                                    if (std::find(mask.begin(), mask.end(), edgeIndex) != mask.end()) continue;
                                    const auto& e = T.pp.edges[static_cast<std::size_t>(edgeIndex)];
                                    Vec3 foot;
                                    double d;
                                    if (edgeNearest(T.lp[static_cast<std::size_t>(e[0])],
                                                    T.lp[static_cast<std::size_t>(e[1])], smp, foot, d)) {
                                        const double d2 = d * d;
                                        if (d2 < dSqr) {
                                            dSqr = d2;
                                            minIndex = index;
                                            nearPt = foot;
                                        }
                                    }
                                }
                            });
                        if (idx >= 0 && (!hit[b] || magSqr(nearPt - sample) < magSqr(hitPt[b] - sample))) {
                            hit[b] = true;
                            hitIndex[b] = idx;
                            hitPt[b] = nearPt;
                            hitTree[b] = static_cast<label>(t);
                        }
                    }
                    if (hit[b] && magSqr(hitPt[b] - sample) > dist * dist) hit[b] = false;
                }
                for (std::size_t b = 0; b < nBP; ++b) {
                    if (!hit[b]) continue;
                    const std::size_t hs = static_cast<std::size_t>(hitTree[b]);
                    const Local& H = loc[hs];
                    const std::size_t eIndex = static_cast<std::size_t>(H.pp.nInternalEdges + hitIndex[b]);
                    const auto& e = H.pp.edges[eIndex];
                    const label pointi = L.bPoints[b];
                    const std::vector<label>& eFaces = H.pp.edgeFaces[eIndex];
                    if (eFaces.size() != 1) io::refuse(kTool, "an open edge with more than one face");
                    const std::size_t facei = static_cast<std::size_t>(eFaces[0]);
                    if (visited[hs][facei]) continue;
                    const Vec3 pt = L.lp[static_cast<std::size_t>(pointi)];
                    if (magSqr(pt - H.lp[static_cast<std::size_t>(e[0])]) < matchTolerance ||
                        magSqr(pt - H.lp[static_cast<std::size_t>(e[1])]) < matchTolerance)
                        continue;
                    ++nChanged;
                    label newPointi;
                    if (hs == si) {
                        newPointi = pointi;
                    } else {
                        newPoints[hs].push_back(newPoints[si][static_cast<std::size_t>(pointi)]);
                        newPointi = static_cast<label>(newPoints[hs].size()) - 1;
                    }
                    // greenRefine: split the face at the new point on edge e.
                    const auto& f = H.lf[facei];
                    int fp0 = 0;
                    while (f[static_cast<std::size_t>(fp0)] != e[0]) ++fp0;
                    const int fp1 = (fp0 + 1) % 3, fp2 = (fp1 + 1) % 3;
                    const label a = f[static_cast<std::size_t>(fp0)], bb = f[static_cast<std::size_t>(fp1)],
                                c = f[static_cast<std::size_t>(fp2)];
                    std::array<label, 3> t0, t1;
                    if (bb == e[1]) {
                        t0 = {a, newPointi, c};
                        t1 = {newPointi, bb, c};
                    } else {
                        t0 = {c, newPointi, bb};
                        t1 = {newPointi, a, bb};
                    }
                    visited[hs][facei] = 1;
                    const int reg = newRegion[hs][facei];
                    newFaces[hs][facei] = t0;
                    newFaces[hs].push_back(t1);
                    newRegion[hs].push_back(reg);
                }
            }
            os << "    Number of edges split = " << nChanged << "\n";
            for (std::size_t s = 0; s < nS; ++s) {
                surfs[s].faces = std::move(newFaces[s]);
                surfs[s].region = std::move(newRegion[s]);
                surfs[s].points = std::move(newPoints[s]);
            }
        } while (nChanged > 0 && nIters <= maxIters);
        os << "\n";
        for (const Surf& s : surfs) {
            const std::string name = "hookedSurface_" + s.key;
            os << "Writing hooked surface " << name << "\n";
            TriSurfaceData w;
            for (const Vec3& p : s.points) w.points.push_back({p.x, p.y, p.z});
            for (const auto& f : s.faces)
                w.faces.push_back({static_cast<int>(f[0]), static_cast<int>(f[1]), static_cast<int>(f[2])});
            w.region = s.region;
            w.regionNames = s.patches;
            writeTriSurface(w, (root / "constant" / "triSurface" / name).string(), false, 6);
        }
        os << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceHookUp):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
