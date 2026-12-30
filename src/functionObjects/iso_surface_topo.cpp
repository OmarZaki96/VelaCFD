// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "iso_surface_topo.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>

#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }

constexpr double kVSmall = 1e-300;

// The six tet edges (v2412 tetCell model edges): 0-1, 0-2, 0-3, 3-1, 1-2, 3-2.
constexpr int kEdge[6][2] = {{0, 1}, {0, 2}, {0, 3}, {3, 1}, {1, 2}, {3, 2}};

inline int snapEnd(int pos, int index) { return (index >> (4 + 2 * pos)) & 0x3; }

// Bits 0-3: which tet vertices lie below the iso value; above them, two
// bits per edge: snap the cut to the edge's first (1) or second (2) end
// when that end is within 1% of the edge's value span.
int tetCutIndex(double p0, double p1, double p2, double p3, double val, bool snap) {
    int index = (p0 < val ? 1 : 0) | (p1 < val ? 2 : 0) | (p2 < val ? 4 : 0) | (p3 < val ? 8 : 0);
    if (snap && index && index != 0xF) {
        p0 -= val;
        if (index & 1) p0 = -p0;
        p1 -= val;
        if (index & 2) p1 = -p1;
        p2 -= val;
        if (index & 4) p2 = -p2;
        p3 -= val;
        if (index & 8) p3 = -p3;
        const auto add = [&index](int pos, double d1, double d2, int b1, int b2) {
            const int m = index & (b1 | b2);
            if (m == b1 || m == b2) index |= ((d1 * 100 < d2) ? 1 : (d2 * 100 < d1) ? 2 : 0) << (4 + 2 * pos);
        };
        add(0, p0, p1, 1, 2);
        add(1, p0, p2, 1, 4);
        add(2, p0, p3, 1, 8);
        add(3, p3, p1, 8, 2);
        add(4, p1, p2, 2, 4);
        add(5, p3, p2, 8, 4);
    }
    return index;
}

inline std::uint64_t edgeKey(label a, label b) {
    const auto lo = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::min(a, b)));
    const auto hi = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::max(a, b)));
    return (hi << 32) | lo;
}

struct Addressing {
    std::unordered_map<std::uint64_t, label> vertsToPoint;
    std::unordered_map<label, label> snapVerts;
    std::vector<label> pointToFace;
    std::vector<char> pointFromDiag;
    std::vector<std::pair<label, label>> pointToVerts;
    std::vector<label> cutPoints;  // three per triangle

    label nTriangles() const { return static_cast<label>(cutPoints.size() / 3); }

    label generatePoint(label facei, bool diag, int snap, label v0, label v1) {
        const std::uint64_t key = edgeKey(v0, v1);
        if (const auto it = vertsToPoint.find(key); it != vertsToPoint.end()) return it->second;
        label pointi;
        bool add = true;
        const label snapPoint = snap == 1 ? v0 : snap == 2 ? v1 : -1;
        if (snapPoint == -1) {
            pointi = static_cast<label>(pointToVerts.size());
            pointToVerts.emplace_back(v0, v1);
        } else {
            facei = -1;
            diag = false;
            const auto it = snapVerts.find(snapPoint);
            add = it == snapVerts.end();
            if (add) {
                pointi = static_cast<label>(pointToVerts.size());
                snapVerts.emplace(snapPoint, pointi);
                pointToVerts.emplace_back(snapPoint, snapPoint);
            } else {
                pointi = it->second;
            }
        }
        if (add) {
            pointToFace.push_back(facei);
            pointFromDiag.push_back(diag ? 1 : 0);
        }
        vertsToPoint.emplace(key, pointi);
        return pointi;
    }

    void appendTri(label a, label b, label c, bool flip) {
        if (a == b || b == c || c == a) return;
        cutPoints.push_back(a);
        cutPoints.push_back(flip ? c : b);
        cutPoints.push_back(flip ? b : c);
    }

    void generatePoints(label facei, int index, const std::array<label, 4>& t, const std::array<bool, 6>& diag) {
        const auto cut = [&](int e) {
            return generatePoint(facei, diag[sz(e)], snapEnd(e, index), t[sz(kEdge[e][0])], t[sz(kEdge[e][1])]);
        };
        bool flip = false;
        switch (index & 0x0F) {
            case 0x0E:
                flip = true;
                [[fallthrough]];
            case 0x01: {
                const label a = cut(0), b = cut(1), c = cut(2);
                appendTri(a, b, c, flip);
                break;
            }
            case 0x0D:
                flip = true;
                [[fallthrough]];
            case 0x02: {
                const label a = cut(0), b = cut(3), c = cut(4);
                appendTri(a, b, c, flip);
                break;
            }
            case 0x0C:
                flip = true;
                [[fallthrough]];
            case 0x03: {
                const label a = cut(1), b = cut(2), c = cut(3), d = cut(4);
                appendTri(a, b, c, flip);
                appendTri(a, c, d, flip);
                break;
            }
            case 0x0B:
                flip = true;
                [[fallthrough]];
            case 0x04: {
                const label a = cut(1), b = cut(4), c = cut(5);
                appendTri(a, b, c, flip);
                break;
            }
            case 0x0A:
                flip = true;
                [[fallthrough]];
            case 0x05: {
                const label a = cut(0), b = cut(4), c = cut(5), d = cut(2);
                appendTri(a, b, c, flip);
                appendTri(a, c, d, flip);
                break;
            }
            case 0x09:
                flip = true;
                [[fallthrough]];
            case 0x06: {
                const label a = cut(0), b = cut(3), c = cut(5), d = cut(1);
                appendTri(a, b, c, flip);
                appendTri(a, c, d, flip);
                break;
            }
            case 0x07:
                flip = true;
                [[fallthrough]];
            case 0x08: {
                const label a = cut(2), b = cut(5), c = cut(3);
                appendTri(a, b, c, flip);
                break;
            }
            default:
                break;
        }
    }
};

enum : unsigned char {
    kNotCut = 0,
    kCut = 1,
    kTetCut = 2,
    kSphere = 4,
    kAnyCut = 0xF,
    kUnvisited = 0x10,
    kBlocked = 0x20
};

// The boundary-edge loops of a set of faces (PrimitivePatch::edgeLoops):
// boundary edges are the face edges no other face of the set has, in face
// order and as oriented in their face; each loop starts at the first
// unvisited one's first vertex and steps to the lowest unvisited boundary
// edge at each vertex.
std::vector<std::vector<label>> edgeLoops(const std::vector<std::vector<label>>& faces) {
    std::unordered_map<std::uint64_t, int> count;
    for (const auto& f : faces)
        for (std::size_t i = 0; i < f.size(); ++i) ++count[edgeKey(f[i], f[(i + 1) % f.size()])];
    std::vector<std::pair<label, label>> bEdges;
    for (const auto& f : faces)
        for (std::size_t i = 0; i < f.size(); ++i) {
            const label a = f[i], b = f[(i + 1) % f.size()];
            if (count[edgeKey(a, b)] == 1) bEdges.emplace_back(a, b);
        }
    std::unordered_map<label, std::vector<label>> pointEdges;
    for (std::size_t e = 0; e < bEdges.size(); ++e) {
        pointEdges[bEdges[e].first].push_back(static_cast<label>(e));
        pointEdges[bEdges[e].second].push_back(static_cast<label>(e));
    }
    std::vector<char> unvisited(bEdges.size(), 1);
    std::vector<std::vector<label>> loops;
    for (std::size_t start = 0; start < bEdges.size(); ++start) {
        if (!unvisited[start]) continue;
        std::vector<label> loop;
        label edge = static_cast<label>(start);
        label vert = bEdges[start].first;
        do {
            loop.push_back(vert);
            unvisited[sz(edge)] = 0;
            vert = bEdges[sz(edge)].first == vert ? bEdges[sz(edge)].second : bEdges[sz(edge)].first;
            edge = -1;
            for (const label e : pointEdges[vert]) {
                if (unvisited[sz(e)]) {
                    edge = e;
                    break;
                }
            }
        } while (edge != -1);
        loops.push_back(std::move(loop));
    }
    return loops;
}

}  // namespace

TopoFilter topoFilter(const std::string& regularise, bool present, TopoFilter deflt) {
    if (!present) return deflt;
    static const char* yes[] = {"true", "on", "yes", "y", "t"};
    static const char* no[] = {"false", "off", "no", "n", "f", "none"};
    for (const char* s : yes)
        if (regularise == s) return deflt;
    for (const char* s : no)
        if (regularise == s) return TopoFilter::none;
    if (regularise == "partial") return TopoFilter::partial;
    if (regularise == "full") return TopoFilter::full;
    if (regularise == "clean") return TopoFilter::clean;
    if (regularise == "cell") return TopoFilter::cell;
    if (regularise == "diagcell") return TopoFilter::diagcell;
    throw std::runtime_error("regularise " + regularise +
                             " is not one of none, partial, full, clean, cell, diagcell (or a switch)");
}

TopoIsoSurface isoSurfaceTopo(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                              const std::vector<label>& tetBasePts, const std::vector<double>& cVals,
                              const std::vector<double>& pVals, double iso, TopoFilter filter, bool snap,
                              const std::vector<char>& blockedCells, const std::vector<char>& ignoreBoundaryFaces) {
    const label nCells = mesh.nCells, nPoints = mesh.nPoints(), nInt = mesh.nInternalFaces();
    const auto ignored = [&](label f) {
        return f >= nInt && !ignoreBoundaryFaces.empty() && ignoreBoundaryFaces[sz(f - nInt)];
    };
    // Cell faces as OpenFOAM's primitiveMesh lists them: owned faces, then
    // neighboured faces, each in face order.
    std::vector<label> cStart(sz(nCells) + 1, 0), cFaces;
    for (label f = 0; f < mesh.nFaces(); ++f) ++cStart[sz(mesh.owner[sz(f)]) + 1];
    for (label f = 0; f < nInt; ++f) ++cStart[sz(mesh.neighbour[sz(f)]) + 1];
    for (label c = 0; c < nCells; ++c) cStart[sz(c) + 1] += cStart[sz(c)];
    cFaces.resize(sz(cStart.back()));
    {
        std::vector<label> fill(cStart.begin(), cStart.end() - 1);
        for (label f = 0; f < mesh.nFaces(); ++f) cFaces[sz(fill[sz(mesh.owner[sz(f)])]++)] = f;
        for (label f = 0; f < nInt; ++f) cFaces[sz(fill[sz(mesh.neighbour[sz(f)])]++)] = f;
    }
    const auto isTet = [&](label c) {
        if (cStart[sz(c) + 1] - cStart[sz(c)] != 4) return false;
        for (label k = cStart[sz(c)]; k < cStart[sz(c) + 1]; ++k)
            if (mesh.faceSize(cFaces[sz(k)]) != 3) return false;
        return true;
    };
    const auto faceCut = [&](label f) {
        const label* fp = mesh.face(f);
        const bool lower = pVals[sz(fp[0])] < iso;
        for (label i = 1; i < mesh.faceSize(f); ++i)
            if (lower != (pVals[sz(fp[i])] < iso)) return true;
        return false;
    };

    std::vector<unsigned char> cut(sz(nCells), kUnvisited);
    for (label c = 0; c < nCells; ++c)
        if (!blockedCells.empty() && blockedCells[sz(c)]) cut[sz(c)] = kBlocked;
    for (label c = 0; c < nCells; ++c) {
        if (cut[sz(c)] != kUnvisited) continue;
        if (isTet(c)) {
            unsigned char t = kNotCut;
            for (label k = cStart[sz(c)]; k < cStart[sz(c) + 1]; ++k) {
                const label f = cFaces[sz(k)];
                if (ignored(f)) continue;
                if (faceCut(f)) {
                    t = kTetCut;
                    break;
                }
            }
            cut[sz(c)] = t;
            continue;
        }
        label nPyrEdges = 0, nPyrCuts = 0;
        const bool cellLower = cVals[sz(c)] < iso;
        for (label k = cStart[sz(c)]; k < cStart[sz(c) + 1]; ++k) {
            const label f = cFaces[sz(k)];
            if (ignored(f)) continue;
            const label* fp = mesh.face(f);
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                ++nPyrEdges;
                if (cellLower != (pVals[sz(fp[i])] < iso)) ++nPyrCuts;
            }
        }
        cut[sz(c)] = nPyrCuts == 0 ? kNotCut : nPyrCuts == nPyrEdges ? kSphere : kCut;
    }

    Addressing addr;
    std::vector<label> startTri(sz(nCells) + 1, 0);
    for (label c = 0; c < nCells; ++c) {
        startTri[sz(c)] = addr.nTriangles();
        if (cut[sz(c)] == kBlocked || !(cut[sz(c)] & kAnyCut)) continue;
        if (cut[sz(c)] & kTetCut) {
            const label f0i = cFaces[sz(cStart[sz(c)])];
            const label* f0 = mesh.face(f0i);
            const label* f1 = mesh.face(cFaces[sz(cStart[sz(c)]) + 1]);
            label apex = -1;
            for (label i = 0; i < 3; ++i) {
                apex = f1[i];
                if (apex != f0[0] && apex != f0[1] && apex != f0[2]) break;
            }
            label p1 = f0[1], p2 = f0[2];
            if (mesh.owner[sz(f0i)] == c) std::swap(p1, p2);
            const std::array<label, 4> t{f0[0], p1, p2, apex};
            const int index =
                tetCutIndex(pVals[sz(t[0])], pVals[sz(t[1])], pVals[sz(t[2])], pVals[sz(apex)], iso, snap);
            addr.generatePoints(f0i, index, t, std::array<bool, 6>{});
            continue;
        }
        for (label k = cStart[sz(c)]; k < cStart[sz(c) + 1]; ++k) {
            const label f = cFaces[sz(k)];
            if (ignored(f)) continue;
            const label* fp = mesh.face(f);
            const label n = mesh.faceSize(f);
            label fp0 = tetBasePts.empty() ? 0 : tetBasePts[sz(f)];
            if (fp0 < 0) fp0 = 0;
            const label p0 = fp[fp0];
            label fpi = (fp0 + 1) % n;
            for (label i = 2; i < n; ++i) {
                label p1 = fp[fpi];
                fpi = (fpi + 1) % n;
                label p2 = fp[fpi];
                std::array<bool, 6> diag{};
                if (mesh.owner[sz(f)] == c) {
                    std::swap(p1, p2);
                    if (i != 2) diag[1] = true;
                    if (i != n - 1) diag[0] = true;
                } else {
                    if (i != 2) diag[0] = true;
                    if (i != n - 1) diag[1] = true;
                }
                const std::array<label, 4> t{p0, p1, p2, nPoints + c};
                const int index = tetCutIndex(pVals[sz(p0)], pVals[sz(p1)], pVals[sz(p2)], cVals[sz(c)], iso, snap);
                addr.generatePoints(f, index, t, diag);
            }
        }
    }
    startTri.back() = addr.nTriangles();

    TopoIsoSurface s;
    // Point positions: linear along each cut edge.
    std::vector<Vec3> allPoints(addr.pointToVerts.size());
    const auto node = [&](label v, double& val, Vec3& x) {
        if (v < nPoints) {
            val = pVals[sz(v)];
            x = mesh.points[sz(v)];
        } else {
            val = cVals[sz(v - nPoints)];
            x = cellCentres[sz(v - nPoints)];
        }
    };
    for (std::size_t i = 0; i < allPoints.size(); ++i) {
        const auto [a, b] = addr.pointToVerts[i];
        double s0, s1;
        Vec3 x0, x1;
        node(a, s0, x0);
        if (a == b) {
            allPoints[i] = x0;
            continue;
        }
        node(b, s1, x1);
        const double d = s1 - s0;
        if (std::fabs(d) > kVSmall) {
            const double t = (iso - s0) / d;
            allPoints[i] = static_cast<scalar>(t) * x1 + static_cast<scalar>(1.0 - t) * x0;
        } else {
            allPoints[i] = scalar(0.5) * (x0 + x1);
        }
    }

    // Faces (triangles, or the polygons of each cell's outer loops).
    std::vector<std::vector<label>> faces;
    std::vector<label> faceCells;
    if (filter == TopoFilter::none) {
        for (label c = 0; c < nCells; ++c)
            for (label t = startTri[sz(c)]; t < startTri[sz(c) + 1]; ++t) {
                faces.push_back(
                    {addr.cutPoints[sz(3 * t)], addr.cutPoints[sz(3 * t + 1)], addr.cutPoints[sz(3 * t + 2)]});
                faceCells.push_back(c);
            }
    } else {
        const bool filterDiag = filter == TopoFilter::diagcell || filter == TopoFilter::clean;
        for (label c = 0; c < nCells; ++c) {
            if (startTri[sz(c) + 1] == startTri[sz(c)]) continue;
            std::vector<std::vector<label>> tris;
            for (label t = startTri[sz(c)]; t < startTri[sz(c) + 1]; ++t)
                tris.push_back(
                    {addr.cutPoints[sz(3 * t)], addr.cutPoints[sz(3 * t + 1)], addr.cutPoints[sz(3 * t + 2)]});
            for (const std::vector<label>& loop : edgeLoops(tris)) {
                if (loop.size() <= 2) continue;
                std::vector<label> f;
                for (std::size_t i = 0; i < loop.size(); ++i) {
                    const label p = loop[i];
                    if (filterDiag && addr.pointFromDiag[sz(p)]) {
                        const label next = loop[(i + 1) % loop.size()];
                        if (addr.pointFromDiag[sz(next)] && addr.pointToFace[sz(p)] != addr.pointToFace[sz(next)])
                            f.push_back(p);
                    } else {
                        f.push_back(p);
                    }
                }
                faces.push_back(f.size() > 2 ? std::move(f) : loop);
                faceCells.push_back(c);
            }
        }
    }

    if (filter == TopoFilter::clean) {
        // Erode faces with open edges whose ends do not both come from
        // boundary-face (or exposed blocked-cell face) mesh points.
        std::vector<char> prot(sz(nPoints), 0);
        for (label f = nInt; f < mesh.nFaces(); ++f)
            for (label i = 0; i < mesh.faceSize(f); ++i) prot[sz(mesh.face(f)[i])] = 1;
        bool anyBlocked = false;
        for (const unsigned char t : cut) anyBlocked = anyBlocked || t == kBlocked;
        if (anyBlocked) {
            for (label f = 0; f < nInt; ++f)
                if ((cut[sz(mesh.owner[sz(f)])] == kBlocked) != (cut[sz(mesh.neighbour[sz(f)])] == kBlocked))
                    for (label i = 0; i < mesh.faceSize(f); ++i) prot[sz(mesh.face(f)[i])] = 1;
        }
        const auto isProt = [&](label v) { return v < nPoints && prot[sz(v)]; };
        std::vector<label> keep(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) keep[i] = static_cast<label>(i);
        while (true) {
            std::unordered_map<std::uint64_t, std::pair<int, label>> edgeFaces;
            for (const label fi : keep) {
                const auto& f = faces[sz(fi)];
                for (std::size_t i = 0; i < f.size(); ++i) {
                    auto& e = edgeFaces[edgeKey(f[i], f[(i + 1) % f.size()])];
                    if (e.first++ == 0) e.second = fi;
                }
            }
            std::vector<char> remove(faces.size(), 0);
            bool any = false;
            for (const label fi : keep) {
                const auto& f = faces[sz(fi)];
                for (std::size_t i = 0; i < f.size(); ++i) {
                    const label a = f[i], b = f[(i + 1) % f.size()];
                    const auto& e = edgeFaces[edgeKey(a, b)];
                    if (e.first != 1) continue;
                    const auto& va = addr.pointToVerts[sz(a)];
                    const auto& vb = addr.pointToVerts[sz(b)];
                    if (isProt(va.first) && isProt(va.second) && isProt(vb.first) && isProt(vb.second)) continue;
                    remove[sz(e.second)] = 1;
                    any = true;
                }
            }
            if (!any) break;
            std::vector<label> next;
            for (const label fi : keep)
                if (!remove[sz(fi)]) next.push_back(fi);
            keep = std::move(next);
        }
        std::vector<std::vector<label>> kf;
        std::vector<label> kc;
        for (const label fi : keep) {
            kf.push_back(std::move(faces[sz(fi)]));
            kc.push_back(faceCells[sz(fi)]);
        }
        faces = std::move(kf);
        faceCells = std::move(kc);
    }

    // Compact the points in face-walk order (MeshedSurface::compactPoints),
    // or keep them all (filter none without snapping).
    const bool compact = filter != TopoFilter::none || snap;
    std::vector<label> map(allPoints.size(), -1);
    if (!compact)
        for (std::size_t i = 0; i < allPoints.size(); ++i) map[i] = static_cast<label>(i);
    label n = compact ? 0 : static_cast<label>(allPoints.size());
    for (auto& f : faces)
        for (label& p : f) {
            if (map[sz(p)] < 0) map[sz(p)] = n++;
            p = map[sz(p)];
        }
    s.points.resize(sz(n));
    s.pointToVerts.resize(sz(n));
    for (std::size_t i = 0; i < allPoints.size(); ++i) {
        if (map[i] < 0) continue;
        s.points[sz(map[i])] = allPoints[i];
        s.pointToVerts[sz(map[i])] = addr.pointToVerts[i];
    }
    for (std::size_t k = 0; k < faces.size(); ++k) {
        s.conn.insert(s.conn.end(), faces[k].begin(), faces[k].end());
        s.offsets.push_back(static_cast<label>(s.conn.size()));
    }
    s.cells = std::move(faceCells);
    return s;
}

std::vector<label> tetBasePointsParallel(const PolyMesh& mesh, const MeshGeometry& geo,
                                         const std::vector<parallel::ProcessorPatch>& procs) {
    std::vector<label> base = tetBasePointsOF13(mesh, geo);
    constexpr double tol = 1e-15 * 1e-15;  // minTetQuality, sqr(small)
    label n = 0;
    for (const auto& p : procs) n += p.size;
    std::vector<label> mine(sz(n), -2);
    const int me = parallel::myRank();
    for (const auto& p : procs) {
        if (me > p.neighbProcNo) continue;
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const Vec3& oC = geo.cellCentres[sz(mesh.owner[sz(f)])];
            label b = -1;
            for (label v = 0; v < mesh.faceSize(f) && b < 0; ++v) {
                const double q = std::min(tetFaceQualityOF13(mesh, oC, f, true, v),
                                          tetFaceQualityOF13(mesh, geo.faceCentres[sz(f)], f, false, v));
                if (q > tol) b = v;
            }
            mine[sz(p.ghostStart + k)] = b;
        }
    }
    const std::vector<label> other = parallel::exchangeFaceLabels(procs, mine);
    for (const auto& p : procs) {
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const std::size_t g = sz(p.ghostStart + k);
            if (me < p.neighbProcNo) {
                base[sz(f)] = mine[g];
            } else {
                const label b = other[g];
                if (b == -2) throw std::runtime_error("tetBasePointsParallel: processor face exchange failure");
                base[sz(f)] = b < 1 ? b : mesh.faceSize(f) - b;
            }
        }
    }
    return base;
}

TopoIsoSurface topoCuttingPlane(const PolyMesh& mesh, const MeshGeometry& geo, const io::Dictionary& d,
                                const Vec3& point, const Vec3& normal, bool allowParallel,
                                const std::vector<parallel::ProcessorPatch>* procs) {
    if (parallel::nRanks() > 1 && (!allowParallel || !procs))
        io::refuse("functionObjects", d.path() + ": v2412 cuttingPlane (topo) in a decomposed run");
    // (isoSurfaceBase: coupled patches are boundary faces like any other;
    // cyclicACMI faces, which the cut ignores, are not ported.)
    for (const Patch& pp : mesh.patches)
        if (pp.type == "cyclicACMI")
            io::refuse("functionObjects", d.path() + ": v2412 cuttingPlane (topo) on a mesh with cyclicACMI patches");
    const std::vector<label> base =
        parallel::nRanks() > 1 ? tetBasePointsParallel(mesh, geo, *procs) : tetBasePointsOF13(mesh, geo);
    const TopoFilter filter = topoFilter(d.found("regularise") ? d.get<std::string>("regularise") : std::string(),
                                         d.found("regularise"), TopoFilter::diagcell);
    if (parallel::nRanks() > 1 && filter == TopoFilter::clean)
        io::refuse("functionObjects", d.path() + ": v2412 cuttingPlane (topo) regularise clean in a decomposed run");
    const bool snap = d.getOrDefault<bool>("snap", true);
    d.findEntry("mergeTol");  // topo merges nothing
    for (const char* k : {"zone", "zones"}) {
        if (d.found(k)) io::refuse("functionObjects", d.path() + "/" + k + ": v2412 cuttingPlane (topo) on cellZones");
    }
    d.getOrDefault<bool>("simpleSubMesh", false);
    if (d.getOrDefault<bool>("average", false))
        io::refuse("functionObjects", d.path() + "/average: v2412 cuttingPlane average true");
    std::vector<double> offsets{0.0};
    if (d.found("offsets")) {
        offsets = d.get<std::vector<double>>("offsets");
        std::sort(offsets.begin(), offsets.end());
        offsets.erase(std::unique(offsets.begin(), offsets.end()), offsets.end());
        if (offsets.empty()) offsets = {0.0};
    }
    const label nc = mesh.nCells, np = mesh.nPoints();
    std::vector<double> cDist(sz(nc)), pDist(sz(np));
    for (label c = 0; c < nc; ++c) cDist[sz(c)] = dot(geo.cellCentres[sz(c)] - point, normal);
    for (label p = 0; p < np; ++p) pDist[sz(p)] = dot(mesh.points[sz(p)] - point, normal);
    std::vector<char> blocked;
    if (const io::Entry* be = d.findEntry("bounds")) {
        std::vector<double> v;
        const std::string text = io::toString(be->stream());
        const char* c = text.c_str();
        while (*c) {
            char* end = nullptr;
            const double x = std::strtod(c, &end);
            if (end != c) {
                v.push_back(x);
                c = end;
            } else {
                ++c;
            }
        }
        if (v.size() != 6) throw std::runtime_error(d.path() + ": bounds (xmin ymin zmin) (xmax ymax zmax) expected");
        blocked.assign(sz(nc), 0);
        for (label k = 0; k < nc; ++k) {
            const Vec3& x = geo.cellCentres[sz(k)];
            const bool in = x.x >= v[0] && x.y >= v[1] && x.z >= v[2] && x.x <= v[3] && x.y <= v[4] && x.z <= v[5];
            if (!in) blocked[sz(k)] = 1;
        }
    }
    TopoIsoSurface all;
    for (const double off : offsets) {
        const TopoIsoSurface t =
            isoSurfaceTopo(mesh, geo.cellCentres, base, cDist, pDist, off, filter, snap, blocked, {});
        const label shift = static_cast<label>(all.points.size());
        const label cshift = static_cast<label>(all.conn.size());
        all.points.insert(all.points.end(), t.points.begin(), t.points.end());
        all.pointToVerts.insert(all.pointToVerts.end(), t.pointToVerts.begin(), t.pointToVerts.end());
        for (const label q : t.conn) all.conn.push_back(q + shift);
        for (std::size_t k = 1; k < t.offsets.size(); ++k) all.offsets.push_back(t.offsets[k] + cshift);
        all.cells.insert(all.cells.end(), t.cells.begin(), t.cells.end());
    }
    return all;
}

template <class T>
std::vector<T> interpolateTopo(const TopoIsoSurface& s, label nMeshPoints, const std::vector<double>& cVals,
                               const std::vector<double>& pVals, double iso, const std::vector<T>& cells,
                               const std::vector<T>& points) {
    std::vector<T> out(s.pointToVerts.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
        const auto [a, b] = s.pointToVerts[i];
        const double s0 = a < nMeshPoints ? pVals[sz(a)] : cVals[sz(a - nMeshPoints)];
        const T v0 = a < nMeshPoints ? points[sz(a)] : cells[sz(a - nMeshPoints)];
        if (a == b) {
            out[i] = v0;
            continue;
        }
        const double s1 = b < nMeshPoints ? pVals[sz(b)] : cVals[sz(b - nMeshPoints)];
        const T v1 = b < nMeshPoints ? points[sz(b)] : cells[sz(b - nMeshPoints)];
        const double d = s1 - s0;
        if (std::fabs(d) > kVSmall) {
            const double t = (iso - s0) / d;
            out[i] = static_cast<scalar>(t) * v1 + static_cast<scalar>(1.0 - t) * v0;
        } else {
            out[i] = scalar(0.5) * (v0 + v1);
        }
    }
    return out;
}

template std::vector<scalar> interpolateTopo(const TopoIsoSurface&, label, const std::vector<double>&,
                                             const std::vector<double>&, double, const std::vector<scalar>&,
                                             const std::vector<scalar>&);
template std::vector<Vec3> interpolateTopo(const TopoIsoSurface&, label, const std::vector<double>&,
                                           const std::vector<double>&, double, const std::vector<Vec3>&,
                                           const std::vector<Vec3>&);

}  // namespace vela::functionObjects
