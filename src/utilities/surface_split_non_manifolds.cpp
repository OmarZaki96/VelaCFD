// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceSplitNonManifolds <input> <output>`: OpenFOAM v1912's
// surfaceSplitNonManifolds. Edges with four faces are border edges; points
// with exactly two border edges are border points.
//  - border edges without a border point are split at their centre first
//    (triSurfaceTools::greenRefine: split faces first, then the others, in
//    local point numbering) and the surface is written;
//  - each iteration starts at the first border edge with exactly one
//    border point, walks from one face on it and from the face sharing it
//    on the same side (PatchTools::sortedEdgeFaces order) around the border
//    points face-edge-face, collects the visited faces per edge and per
//    point (two Maps), averages the in-face edge normals of each visited
//    border edge onto its points (on top of the (GREAT, GREAT, GREAT) start
//    value, in Map order), duplicates every border point 0.1 * shortest
//    edge along that direction and renumbers the visited faces to the
//    duplicates;
//  - it stops when there are no border edges, no border points, no start
//    or the same counts as the previous iteration, writing the surface
//    every 20 iterations and at the end.
// -debug and formats other than obj/stl/stlb/vtk are refused.
#include "vela/utilities/surface_split_non_manifolds.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/core/vector.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

#ifdef VELA_SINGLE_PRECISION
int runSurfaceSplitNonManifolds(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceSplitNonManifolds):\nunsupported [surfaceSplitNonManifolds]: "
                 "single-precision builds (VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "surfaceSplitNonManifolds";
constexpr double kGreat = 1e15, kSmall = 1e-15, kRootVSmall = 1e-150;
constexpr double kPiByTwo = 1.57079632679489661923;

Vec3 normalised(const Vec3& v) {
    const double s = mag(v);
    return s < kRootVSmall ? Vec3{0, 0, 0} : v / s;
}

std::string vecStr(const Vec3& v) {
    std::ostringstream s;
    s.precision(6);
    s << "(" << v.x << " " << v.y << " " << v.z << ")";
    return s.str();
}

struct Surf {
    std::vector<Vec3> pts;
    std::vector<std::array<label, 3> > tris;
    std::vector<int> region;
};

// A triSurface with its PrimitivePatch addressing (local numbering).
struct Addr {
    explicit Addr(const Surf& s) : pp(faces(s)) {
        lp.resize(pp.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) lp[i] = s.pts[static_cast<std::size_t>(pp.meshPoints[i])];
    }
    static std::vector<std::vector<label> > faces(const Surf& s) {
        std::vector<std::vector<label> > f;
        for (const auto& t : s.tris) f.push_back({t[0], t[1], t[2]});
        return f;
    }
    PrimitivePatch pp;
    std::vector<Vec3> lp;

    // PatchTools::sortedEdgeFaces for one edge.
    std::vector<label> sortedEdgeFaces(std::size_t edgeI) const {
        const auto& nbs = pp.edgeFaces[edgeI];
        if (nbs.size() <= 2) return nbs;
        const auto& e = pp.edges[edgeI];
        const Vec3& edgePt = lp[static_cast<std::size_t>(e[0])];
        const Vec3 e2 = normalised(lp[static_cast<std::size_t>(e[1])] - edgePt);
        auto maxDir = [&](label f) {
            double maxAngle = kGreat;
            Vec3 dir{1e300, 1e300, 1e300};  // vector::max (unused once set)
            for (label v : pp.localFaces[static_cast<std::size_t>(f)]) {
                if (v == e[0]) continue;
                const Vec3 d = normalised(lp[static_cast<std::size_t>(v)] - edgePt);
                const double angle = dot(e2, d);
                if (std::abs(angle) < maxAngle) {
                    maxAngle = angle;
                    dir = d;
                }
            }
            return dir;
        };
        const Vec3 e0 = normalised(cross(e2, maxDir(nbs[0])));
        const Vec3 e1 = cross(e2, e0);
        std::vector<double> ang(nbs.size(), 0.0);
        for (std::size_t i = 1; i < nbs.size(); ++i) {
            const Vec3 v = normalised(cross(e2, maxDir(nbs[i])));
            const double c = dot(v, e0), s = dot(v, e1);
            ang[i] = s < -kSmall ? (3.0 + c) * kPiByTwo : (1.0 - c) * kPiByTwo;
        }
        std::vector<std::size_t> idx(nbs.size());
        for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
        std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return ang[a] < ang[b]; });
        std::vector<label> out;
        for (std::size_t i : idx) out.push_back(nbs[i]);
        return out;
    }
};

// An OpenFOAM Map<label>: values plus insertion order (for hash order).
struct LabelMap {
    explicit LabelMap(label requested) : req(requested) {}
    bool insert(label k, label v) {
        if (!keys.insert(k).second) return false;
        order.push_back(k);
        val.emplace_back(k, v);
        return true;
    }
    bool found(label k) const { return keys.count(k) != 0; }
    label value(label k) const {
        for (const auto& p : val)
            if (p.first == k) return p.second;
        return -1;
    }
    std::vector<label> hashOrder() const { return labelHashSetOrder(order, req); }
    label req;
    std::set<label> keys;
    std::vector<label> order;
    std::vector<std::pair<label, label> > val;
};

[[noreturn]] void fatal(const std::string& m) { throw std::runtime_error(m); }

}  // namespace

int runSurfaceSplitNonManifolds(const std::vector<std::string>& argv) {
    std::vector<std::string> pos;
    try {
        for (const std::string& s : argv) {
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceSplitNonManifolds <input> <output>\n"
                             "Split multiply connected surface edges by duplicating points, as OpenFOAM's\n"
                             "surfaceSplitNonManifolds does.\n";
                return 0;
            }
            if (!s.empty() && s[0] == '-') io::refuse(kTool, s + " is not supported yet");
            pos.push_back(s);
        }
        if (pos.size() != 2) throw std::runtime_error("expected two arguments: input output");
        const std::string inName = pos[0], outName = pos[1];
        for (const std::string& n : {inName, outName}) {
            const std::string ext = surfaceExt(n);
            if (ext != "obj" && ext != "stl" && ext != "stlb" && ext != "vtk")
                io::refuse(kTool, "surface format ." + ext + " is not supported yet");
        }
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Reading surface from \"" << inName << "\"\n";
        const TriSurfaceData data = readTriSurface(inName, kTool);
        Surf surf;
        for (const auto& p : data.points) surf.pts.push_back(Vec3{p[0], p[1], p[2]});
        for (const auto& f : data.faces) surf.tris.push_back({f[0], f[1], f[2]});
        surf.region = data.region;

        auto write = [&](const Surf& s) {
            TriSurfaceData w;
            for (const Vec3& p : s.pts) w.points.push_back({p.x, p.y, p.z});
            for (const auto& t : s.tris)
                w.faces.push_back({static_cast<int>(t[0]), static_cast<int>(t[1]), static_cast<int>(t[2])});
            w.region = s.region;
            w.regionNames = data.regionNames;
            writeTriSurface(w, outName, false, 6);
        };
        auto markBorder = [](const Addr& a, std::vector<char>& be, std::vector<label>& bp, label& nBE, label& nBP) {
            const std::size_t nE = a.pp.edges.size(), nP = a.pp.nPoints();
            be.assign(nE, 0);
            nBE = 0;
            for (std::size_t e = 0; e < nE; ++e)
                if (a.pp.edgeFaces[e].size() == 4) {
                    be[e] = 1;
                    ++nBE;
                }
            bp.assign(nP, -1);
            label n = static_cast<label>(nP);
            for (std::size_t p = 0; p < nP; ++p) {
                int c = 0;
                for (label e : a.pp.pointEdges[p]) c += be[static_cast<std::size_t>(e)];
                if (c == 2) bp[p] = n++;
            }
            nBP = n - static_cast<label>(nP);
        };

        {
            const Addr a(surf);
            std::vector<char> be;
            std::vector<label> bp;
            label nBE, nBP;
            markBorder(a, be, bp, nBE, nBP);
            std::vector<label> split;
            for (std::size_t e = 0; e < be.size(); ++e)
                if (be[e] && bp[static_cast<std::size_t>(a.pp.edges[e][0])] == -1 &&
                    bp[static_cast<std::size_t>(a.pp.edges[e][1])] == -1)
                    split.push_back(static_cast<label>(e));
            if (!split.empty()) {
                os << "Splitting surface along " << split.size()
                   << " borderEdges that don't neighbour other borderEdges\n\n";
                // triSurfaceTools::greenRefine
                const std::size_t nF = surf.tris.size();
                std::vector<char> refined(nF, 0);
                std::vector<Vec3> newPts = a.lp;
                std::vector<std::array<label, 3> > newTris;
                std::vector<int> newReg;
                label newPointI = static_cast<label>(a.lp.size());
                for (label edgeI : split) {
                    const auto& my = a.pp.edgeFaces[static_cast<std::size_t>(edgeI)];
                    bool nbRef = false;
                    for (label f : my) nbRef = nbRef || refined[static_cast<std::size_t>(f)];
                    if (nbRef) continue;
                    const auto& e = a.pp.edges[static_cast<std::size_t>(edgeI)];
                    newPts.push_back(0.5 *
                                     (a.lp[static_cast<std::size_t>(e[0])] + a.lp[static_cast<std::size_t>(e[1])]));
                    for (label f : my) {
                        const auto& lf = a.pp.localFaces[static_cast<std::size_t>(f)];
                        const int reg = surf.region[static_cast<std::size_t>(f)];
                        std::size_t fp0 = 0;
                        while (lf[fp0] != e[0]) ++fp0;
                        const std::size_t fp1 = (fp0 + 1) % 3, fp2 = (fp1 + 1) % 3;
                        if (lf[fp1] == e[1]) {
                            newTris.push_back({lf[fp0], newPointI, lf[fp2]});
                            newTris.push_back({newPointI, lf[fp1], lf[fp2]});
                        } else {
                            newTris.push_back({lf[fp2], newPointI, lf[fp1]});
                            newTris.push_back({newPointI, lf[fp0], lf[fp1]});
                        }
                        newReg.push_back(reg);
                        newReg.push_back(reg);
                        refined[static_cast<std::size_t>(f)] = 1;
                    }
                    ++newPointI;
                }
                for (std::size_t f = 0; f < nF; ++f)
                    if (!refined[f]) {
                        const auto& lf = a.pp.localFaces[f];
                        newTris.push_back({lf[0], lf[1], lf[2]});
                        newReg.push_back(surf.region[f]);
                    }
                surf.pts = std::move(newPts);
                surf.tris = std::move(newTris);
                surf.region = std::move(newReg);
            } else {
                os << "No edges to be split\n\n";
            }
        }
        os << "Writing split surface to \"" << outName << "\"\n\n";
        write(surf);
        os << "Finished writing surface to \"" << outName << "\"\n\n";

        label nOldBE = -1, nOldBP = -1, iteration = 0;
        while (true) {
            const Addr a(surf);
            const PrimitivePatch& pp = a.pp;
            std::vector<char> be;
            std::vector<label> bp;
            label nBE, nBP;
            markBorder(a, be, bp, nBE, nBP);
            if (nBE == 0) {
                os << "Found no border edges. Exiting.\n\n";
                break;
            }
            if (nBP == 0) {
                os << "Found no border points. Exiting.\n\n";
                break;
            }
            os << "Found:\n    border edges :" << nBE << "\n    border points:" << nBP << "\n\n";
            if (nBP == nOldBP && nBE == nOldBE) {
                os << "Stopping since number of border edges and point is same as in previous iteration\n\n";
                break;
            }
            label startEdge = -1, startPoint = -1;
            for (std::size_t e = 0; e < be.size() && startEdge < 0; ++e) {
                if (!be[e]) continue;
                const auto& ed = pp.edges[e];
                const bool b0 = bp[static_cast<std::size_t>(ed[0])] != -1,
                           b1 = bp[static_cast<std::size_t>(ed[1])] != -1;
                if (b0 && !b1) {
                    startEdge = static_cast<label>(e);
                    startPoint = ed[0];
                } else if (!b0 && b1) {
                    startEdge = static_cast<label>(e);
                    startPoint = ed[1];
                }
            }
            if (startEdge == -1) {
                os << "Cannot find starting point of splitLine\n\n";
                break;
            }
            const auto se = static_cast<std::size_t>(startEdge);
            const label firstFace = pp.edgeFaces[se][0];
            label secondFace;
            {
                const auto& e = pp.edges[se];
                const auto& f = pp.localFaces[static_cast<std::size_t>(firstFace)];
                std::size_t si = 0;
                while (f[si] != e[0]) ++si;
                const bool edgeOrder = f[(si + 1) % 3] == e[1];
                const std::vector<label> ef = a.sortedEdgeFaces(se);
                const std::size_t n = ef.size();
                std::size_t fi = 0;
                while (ef[fi] != firstFace) ++fi;
                secondFace = edgeOrder ? ef[(fi + n - 1) % n] : ef[(fi + 1) % n];
            }
            os << "Starting local walk from:\n    edge :" << startEdge << "\n    point:" << startPoint
               << "\n    face0:" << firstFace << "\n    face1:" << secondFace << "\n\n";

            LabelMap faceToEdge(2 * nBE), faceToPoint(2 * nBP);
            auto otherEdge = [&](label facei, label otherE, label pointi) {
                for (label e : pp.faceEdges[static_cast<std::size_t>(facei)]) {
                    const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                    if (e != otherE && (ed[0] == pointi || ed[1] == pointi)) return e;
                }
                fatal("otherEdge: no edge of face " + std::to_string(facei) + " at point " + std::to_string(pointi));
            };
            auto walk = [&](label facei, label edgeI, label pointi) {
                while (true) {
                    while (true) {
                        edgeI = otherEdge(facei, edgeI, pointi);
                        if (be[static_cast<std::size_t>(edgeI)]) {
                            if (!faceToEdge.insert(facei, edgeI)) return;
                            break;
                        }
                        if (!faceToPoint.insert(facei, pointi)) return;
                        const auto& ef = pp.edgeFaces[static_cast<std::size_t>(edgeI)];
                        if (ef.size() != 2) fatal("Can only handle edges with 2 or 4 edges for now.");
                        if (ef[0] == facei)
                            facei = ef[1];
                        else if (ef[1] == facei)
                            facei = ef[0];
                        else
                            fatal("walkSplitLine: face not on edge");
                    }
                    const auto& ed = pp.edges[static_cast<std::size_t>(edgeI)];
                    pointi = ed[0] == pointi ? ed[1] : ed[0];
                    if (bp[static_cast<std::size_t>(pointi)] == -1) return;
                }
            };
            faceToEdge.insert(firstFace, startEdge);
            walk(firstFace, startEdge, startPoint);
            faceToEdge.insert(secondFace, startEdge);
            walk(secondFace, startEdge, startPoint);
            os << "Finished local walk and visited\n    border edges                :" << faceToEdge.keys.size()
               << "\n    border points(but not edges):" << faceToPoint.keys.size() << "\n\n";

            // calcPointVecs
            const std::size_t nP = pp.nPoints();
            std::vector<Vec3> vec(nP, Vec3{kGreat, kGreat, kGreat});
            {
                std::vector<char> done(pp.edges.size(), 0);
                for (label facei : faceToEdge.hashOrder()) {
                    const label edgeI = faceToEdge.value(facei);
                    const auto ue = static_cast<std::size_t>(edgeI);
                    if (done[ue]) continue;
                    done[ue] = 1;
                    label f0 = -1, f1 = -1;
                    for (label f : a.sortedEdgeFaces(ue)) {
                        if (!faceToEdge.found(f)) continue;
                        if (f0 == -1) {
                            f0 = f;
                        } else if (f1 == -1) {
                            f1 = f;
                            break;
                        }
                    }
                    if (f0 == -1 && f1 == -1) fatal("Cannot find two faces using border edge " + std::to_string(edgeI));
                    const auto& e = pp.edges[ue];
                    const Vec3& ps = a.lp[static_cast<std::size_t>(e[0])];
                    const Vec3 eVec = a.lp[static_cast<std::size_t>(e[1])] - ps;
                    auto opposite = [&](label f) {
                        for (label v : pp.localFaces[static_cast<std::size_t>(f)])
                            if (v != e[0] && v != e[1]) return v;
                        fatal("Cannot find vertex opposite edge");
                    };
                    Vec3 mid{0, 0, 0};
                    if (f0 != -1) mid = normalised(cross(a.lp[static_cast<std::size_t>(opposite(f0))] - ps, eVec));
                    if (f1 != -1) mid += normalised(cross(ps - a.lp[static_cast<std::size_t>(opposite(f1))], eVec));
                    const double m = mag(mid);
                    if (m > kSmall) {
                        mid /= m;
                        vec[static_cast<std::size_t>(e[0])] += mid;
                        vec[static_cast<std::size_t>(e[1])] += mid;
                    }
                }
            }
            std::vector<Vec3> newPts = a.lp;
            newPts.resize(nP + static_cast<std::size_t>(nBP));
            for (std::size_t p = 0; p < nP; ++p) {
                if (bp[p] == -1) continue;
                double minLen = kGreat;
                for (label e : pp.pointEdges[p]) {
                    const auto& ed = pp.edges[static_cast<std::size_t>(e)];
                    const double len =
                        mag(a.lp[static_cast<std::size_t>(ed[1])] - a.lp[static_cast<std::size_t>(ed[0])]);
                    if (len < minLen) minLen = len;
                }
                newPts[static_cast<std::size_t>(bp[p])] = newPts[p] + (0.1 * minLen) * normalised(vec[p]);
            }
            std::vector<std::array<label, 3> > newTris(surf.tris.size());
            for (std::size_t f = 0; f < newTris.size(); ++f) {
                const auto& lf = pp.localFaces[f];
                newTris[f] = {lf[0], lf[1], lf[2]};
            }
            for (const LabelMap* m : {&faceToEdge, &faceToPoint})
                for (label f : m->order) {
                    const auto& lf = pp.localFaces[static_cast<std::size_t>(f)];
                    for (std::size_t k = 0; k < 3; ++k)
                        if (bp[static_cast<std::size_t>(lf[k])] != -1)
                            newTris[static_cast<std::size_t>(f)][k] = bp[static_cast<std::size_t>(lf[k])];
                }
            for (std::size_t f = 0; f < newTris.size(); ++f)
                for (std::size_t k = 0; k < 3; ++k) {
                    const Vec3& pt = newPts[static_cast<std::size_t>(newTris[f][k])];
                    if (mag(pt) >= kGreat / 2)
                        os << "newTri:" << f << " verts:3(" << newTris[f][0] << " " << newTris[f][1] << " "
                           << newTris[f][2] << ") vert:" << newTris[f][k] << " point:" << vecStr(pt) << "\n";
                }
            surf.pts = std::move(newPts);
            surf.tris = std::move(newTris);
            if (iteration != 0 && iteration % 20 == 0) {
                os << "Writing surface to \"" << outName << "\"\n\n";
                write(surf);
                os << "Finished writing surface to \"" << outName << "\"\n\n";
            }
            nOldBE = nBE;
            nOldBP = nBP;
            ++iteration;
        }
        os << "Writing final surface to \"" << outName << "\"\n\n";
        write(surf);
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceSplitNonManifolds):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
