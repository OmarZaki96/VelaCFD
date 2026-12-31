// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/laplacian_motion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>

#include "../fv/coded/coded_library.hpp"
#include "../utilities/tri_surface_io.hpp"
#include "body_motion_detail.hpp"
#include "coded_motion.hpp"
#include "laplacian_motion_device.hpp"
#include "point_smoothing_motion.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/engine_motion.hpp"
#include "vela/solvers/lumped_point_movement.hpp"
#include "vela/solvers/sixdof_motion.hpp"
#include "vela/solvers/wave_maker.hpp"

namespace vela::solvers {

namespace {

// A searchable triangulated surface: triSurfaceMesh (v1912), triSurface
// (OpenFOAM 13).
bool isTriSurfaceType(const std::string& t) { return t == "triSurfaceMesh" || t == "triSurface"; }

// A surface file: constant/geometry (OpenFOAM 13) when it is there, else
// constant/triSurface.
std::string surfaceFilePath(const std::string& caseDir, const std::string& file) {
    const std::string g = caseDir + "/constant/geometry/" + file;
    return io::fileExists(g) ? g : caseDir + "/constant/triSurface/" + file;
}

// surfaceDisplacement (fixedNormal): the triangles of a triSurfaceMesh
// binned on a grid in the plane normal to the projection direction, and
// the signed distance along the direction to the nearest one hit by the
// line through a point.
class SurfaceProjector {
public:
    SurfaceProjector(const utilities::TriSurfaceData& s, const Vec3& dir) : dir_(dir) {
        // A basis of the plane normal to dir.
        const Vec3 a = std::abs(dir.x) < 0.9 ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
        u_ = cross(dir, a);
        u_ = u_ / mag(u_);
        v_ = cross(dir, u_);
        for (const auto& f : s.faces) {
            std::array<Vec3, 3> t;
            for (int k = 0; k < 3; ++k) {
                const auto& q = s.points[static_cast<std::size_t>(f[k])];
                t[k] = Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])};
            }
            tris_.push_back(t);
        }
        lo_[0] = lo_[1] = 1e300;
        hi_[0] = hi_[1] = -1e300;
        for (const auto& t : tris_)
            for (const Vec3& q : t) {
                lo_[0] = std::min(lo_[0], static_cast<double>(dot(q, u_))),
                hi_[0] = std::max(hi_[0], static_cast<double>(dot(q, u_)));
                lo_[1] = std::min(lo_[1], static_cast<double>(dot(q, v_))),
                hi_[1] = std::max(hi_[1], static_cast<double>(dot(q, v_)));
            }
        n_ = std::max(1, static_cast<int>(std::sqrt(static_cast<double>(tris_.size()) / 2)));
        bins_.assign(static_cast<std::size_t>(n_ * n_), {});
        for (std::size_t i = 0; i < tris_.size(); ++i) {
            double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
            for (const Vec3& q : tris_[i]) {
                a0 = std::min(a0, double(dot(q, u_))), a1 = std::max(a1, double(dot(q, u_)));
                b0 = std::min(b0, double(dot(q, v_))), b1 = std::max(b1, double(dot(q, v_)));
            }
            const int i0 = bin(a0, 0), i1 = bin(a1, 0), j0 = bin(b0, 1), j1 = bin(b1, 1);
            for (int x = i0; x <= i1; ++x)
                for (int y = j0; y <= j1; ++y) bins_[static_cast<std::size_t>(x * n_ + y)].push_back(i);
        }
    }
    // The distance t (point + t dir on the surface) of the nearest hit.
    bool project(const Vec3& p, scalar& tBest) const {
        const double a = dot(p, u_), b = dot(p, v_);
        if (a < lo_[0] || a > hi_[0] || b < lo_[1] || b > hi_[1]) return false;
        bool found = false;
        for (std::size_t i : bins_[static_cast<std::size_t>(bin(a, 0) * n_ + bin(b, 1))]) {
            // Moller-Trumbore on the line (both directions).
            const auto& t = tris_[i];
            const Vec3 e1 = t[1] - t[0], e2 = t[2] - t[0];
            const Vec3 h = cross(dir_, e2);
            const scalar det = dot(e1, h);
            if (std::abs(det) < 1e-300) continue;
            const scalar inv = 1 / det;
            const Vec3 sv = p - t[0];
            const scalar uu = inv * dot(sv, h);
            const scalar tol = 1e-12;
            if (uu < -tol || uu > 1 + tol) continue;
            const Vec3 qv = cross(sv, e1);
            const scalar vv = inv * dot(dir_, qv);
            if (vv < -tol || uu + vv > 1 + tol) continue;
            const scalar tt = inv * dot(e2, qv);
            if (!found || std::abs(tt) < std::abs(tBest)) tBest = tt, found = true;
        }
        return found;
    }

private:
    int bin(double x, int c) const {
        const double r = (x - lo_[c]) / std::max(hi_[c] - lo_[c], 1e-300);
        return std::clamp(static_cast<int>(r * n_), 0, n_ - 1);
    }
    Vec3 dir_, u_, v_;
    std::vector<std::array<Vec3, 3>> tris_;
    double lo_[2]{}, hi_[2]{};
    int n_ = 1;
    std::vector<std::vector<std::size_t>> bins_;
};

// surfaceSlipDisplacement: after each solve the patch points (points0 plus
// the interpolated displacement) are put on a triSurfaceMesh: the nearest
// surface point (nearest), or the closer intersection of the line along
// the projection direction (fixedNormal) or the patch point normal
// (pointNormal), both ways within the mesh bounding-box diagonal.
struct SurfaceSlip {
    std::vector<std::array<Vec3, 3>> tris;
    std::shared_ptr<SurfaceProjector> lineProjector;  // fixedNormal
    std::string mode;
    Vec3 dir{};
    int wedgePlane = -1;
    std::vector<char> frozen;  // per patch point (frozenPointsZone)
    label patch = -1;
};

// The point of triangle t nearest to p.
Vec3 nearestOnTriangle(const std::array<Vec3, 3>& t, const Vec3& p) {
    const Vec3 a = t[0], b = t[1], c = t[2];
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const scalar d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + (d1 / (d1 - d3)) * ab;
    const Vec3 cp = p - c;
    const scalar d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + (d2 / (d2 - d6)) * ac;
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
    const scalar den = 1 / (va + vb + vc);
    return a + ab * (vb * den) + ac * (vc * den);
}

// The parameter s in [0, 1] of the hit of segment p + s r nearest to p, if any.
bool segmentHit(const std::vector<std::array<Vec3, 3>>& tris, const Vec3& p, const Vec3& r, scalar& sBest) {
    bool found = false;
    for (const auto& t : tris) {
        const Vec3 e1 = t[1] - t[0], e2 = t[2] - t[0];
        const Vec3 h = cross(r, e2);
        const scalar det = dot(e1, h);
        if (std::abs(det) < 1e-300) continue;
        const scalar inv = 1 / det;
        const Vec3 sv = p - t[0];
        const scalar uu = inv * dot(sv, h);
        const scalar tol = 1e-12;
        if (uu < -tol || uu > 1 + tol) continue;
        const Vec3 qv = cross(sv, e1);
        const scalar vv = inv * dot(r, qv);
        if (vv < -tol || uu + vv > 1 + tol) continue;
        const scalar ss = inv * dot(e2, qv);
        if (ss < 0 || ss > 1) continue;
        if (!found || ss < sBest) sBest = ss, found = true;
    }
    return found;
}

struct SurfaceDisplacement {
    std::shared_ptr<SurfaceProjector> surface;
    Vec3 dir{};
    Vec3 velocity{};
    double lastTime = -1e300;
};

// uniformInterpolatedDisplacement: the point field `field` as written in
// the time directories (and constant), interpolated linearly in time over
// the whole mesh; the patch takes its points' values.
struct UniformInterpolated {
    std::string field;
    std::vector<double> times;       // ascending, as found at the start
    std::vector<std::string> names;  // their directories
    std::map<std::string, std::vector<Vec3>> cache;  // point values by directory
    label index = -1;                                 // the interval in use (v1912 findLower)
};

constexpr scalar kSmall = scalar(1e-15);  // OpenFOAM SMALL (double)
constexpr scalar kGreat = scalar(1e15);   // OpenFOAM GREAT (double)

const char* const kCmptNames[3] = {"x", "y", "z"};

// The points of a patch in order of first appearance over its faces
// (OpenFOAM primitivePatch::meshPoints).
std::vector<label> patchPoints(const PolyMesh& mesh, const Patch& p) {
    std::vector<label> pts;
    std::vector<char> seen(static_cast<std::size_t>(mesh.nPoints()), 0);
    for (label f = p.start; f < p.start + p.size; ++f) {
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            if (!seen[v[k]]) {
                seen[v[k]] = 1;
                pts.push_back(v[k]);
            }
        }
    }
    return pts;
}

Vec3 unit(const Vec3& v) { return v / mag(v); }

bool isConstraintType(const std::string& t) {
    // (OpenFOAM 13's non-conformal patches have no poly faces, so no points)
    return t == "empty" || t == "internal" || t == "wedge" || t == "symmetryPlane" || t == "symmetry" ||
           t == "nonConformalError" || t == "nonConformalCyclic";
}

// Values of point and cell fields: scalars, or vectors.
template <class T>
T fromDoubles(const std::vector<double>& v, std::size_t i);
template <>
scalar fromDoubles<scalar>(const std::vector<double>& v, std::size_t i) {
    return static_cast<scalar>(v[i]);
}
template <>
Vec3 fromDoubles<Vec3>(const std::vector<double>& v, std::size_t i) {
    return Vec3{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]), static_cast<scalar>(v[3 * i + 2])};
}
void appendTo(std::vector<double>& out, scalar v) { out.push_back(v); }
void appendTo(std::vector<double>& out, const Vec3& v) {
    out.push_back(v.x);
    out.push_back(v.y);
    out.push_back(v.z);
}

// OpenFOAM pointConstraint: none, a plane (normal), a line (direction) or
// fixed, combined over the constraint patches of a point.
struct PointConstraint {
    int n = 0;
    Vec3 d{};
    void apply(const Vec3& normal) {
        if (n == 0) {
            n = 1;
            d = normal;
        } else if (n == 1) {
            const Vec3 c = cross(d, normal);
            if (mag(c) > scalar(1e-3)) {
                n = 2;
                d = unit(c);
            }
        } else if (n == 2) {
            if (std::abs(dot(d, normal)) > scalar(1e-3)) {
                n = 3;
                d = Vec3{};
            }
        }
    }
    Vec3 constrain(const Vec3& v) const {
        if (n == 1) return v - d * dot(d, v);
        if (n == 2) return d * dot(d, v);
        if (n == 3) return Vec3{};
        return v;
    }
};

// A motion diffusivity (constant/dynamicMeshDict diffusivity entry):
//   uniform | directional (dx dy dz) | motionDirectional (dx dy dz) |
//   inverseDistance (patches) |
//   inverseFaceDistance (patches) | inversePointDistance (patches) |
//   inverseVolume (patches) | file <name> | quadratic <diffusivity> |
//   exponential <alpha> <diffusivity>
struct Diffusivity {
    std::string type = "uniform";
    Vec3 direction{1, 1, 1};
    std::vector<std::string> patches;
    double alpha = 0;
    std::shared_ptr<Diffusivity> base;
    std::string file;                             // file: the surfaceScalarField in constant/
    std::shared_ptr<std::vector<scalar>> values;  // file: its values (PolyMesh faces)
    std::string description() const {
        if (type == "quadratic") return "quadratic " + base->description();
        if (type == "exponential") return "exponential " + base->description();
        return type;
    }
};

}  // namespace

// Distance from every point to the nearest point of the listed patches, by
// a point-edge wave (OpenFOAM PointEdgeWave of pointEdgePoint): seeded with
// the patches' points (in patch order, each patch's points in the order its
// faces first use them), it alternates points -> edges (judged at the edge
// centre) and edges -> points, an origin only taken over when it is more
// than 1% nearer. Like OpenFOAM's, the result is not always the exact
// nearest patch point. A positive maxDist stops the wave at points and
// edges farther than that from their origin (OpenFOAM's pointDist).
std::vector<scalar> pointEdgeWaveDistance(const PolyMesh& mesh, const std::vector<std::string>& patches,
                                          const std::vector<Vec3>* points, double maxDist,
                                          const std::vector<parallel::ProcessorPatch>* procs) {
    std::vector<label> seeds;
    for (const Patch& p : mesh.patches) {
        if (std::find(patches.begin(), patches.end(), p.name) == patches.end()) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) seeds.push_back(v[k]);
        }
    }
    return pointEdgeWaveDistance(mesh, seeds, points ? *points : mesh.points, maxDist, kGreat, {}, procs);
}

std::vector<scalar> pointEdgeWaveDistance(const PolyMesh& mesh, const std::vector<label>& seeds,
                                          const std::vector<Vec3>& X, double maxDist, scalar unreached,
                                          const std::vector<label>& ends,
                                          const std::vector<parallel::ProcessorPatch>* procs) {
    const bool par = procs && parallel::active() && parallel::nRanks() > 1;
    if (par && !ends.empty()) io::refuse("dynamicMesh", "pointDist end patches or zones in a decomposed run");
    const double maxDistSqr = maxDist > 0 ? maxDist * maxDist : 1e300;
    const label nP = mesh.nPoints();
    std::vector<std::pair<label, label>> edges;
    for (label f = 0; f < mesh.nFaces(); ++f) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            edges.emplace_back(std::min(a, b), std::max(a, b));
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    std::vector<label> peOff(static_cast<std::size_t>(nP) + 1, 0), pe(2 * edges.size());
    for (const auto& [a, b] : edges) {
        ++peOff[a + 1];
        ++peOff[b + 1];
    }
    for (label i = 0; i < nP; ++i) peOff[i + 1] += peOff[i];
    {
        std::vector<label> fill(peOff.begin(), peOff.end() - 1);
        for (std::size_t e = 0; e < edges.size(); ++e) {
            pe[fill[edges[e].first]++] = static_cast<label>(e);
            pe[fill[edges[e].second]++] = static_cast<label>(e);
        }
    }
    struct Info {
        Vec3 origin{0, 0, 0};
        scalar distSqr = -1;
        bool end = false;  // blocks the wave
        bool valid() const { return distSqr > -0.5 || end; }
        bool update(const Vec3& x, const Info& w, double maxD2) {
            if (end || w.end) return false;
            const scalar d2 = magSqr(x - w.origin);
            if (valid()) {
                const scalar diff = distSqr - d2;
                if (diff < 0 || diff < kSmall || (distSqr > kSmall && diff / distSqr < scalar(0.01))) return false;
            }
            distSqr = d2;
            origin = w.origin;
            return double(distSqr) <= maxD2;
        }
        bool sameOrigin(const Info& o) const {
            return valid() == o.valid() && end == o.end && origin.x == o.origin.x && origin.y == o.origin.y &&
                   origin.z == o.origin.z;
        }
        bool equal(const Info& o) const { return distSqr == o.distSqr && sameOrigin(o); }
    };
    std::vector<Info> pInfo(static_cast<std::size_t>(nP)), eInfo(edges.size());
    std::vector<char> pChanged(static_cast<std::size_t>(nP), 0), eChanged(edges.size(), 0);
    std::vector<label> changedPoints, changedEdges;
    for (label q : seeds) {
        if (pChanged[q]) continue;
        pInfo[q].origin = X[q];
        pInfo[q].distSqr = 0;
        pChanged[q] = 1;
        changedPoints.push_back(q);
    }
    for (label q : ends) {
        pInfo[q].origin = X[q];
        pInfo[q].end = true;
        if (pChanged[q]) continue;
        pChanged[q] = 1;
        changedPoints.push_back(q);
    }
    if (par) {
        // OpenFOAM's PointEdgeWave in a decomposed run: after the seeds and
        // after every edge-to-point sweep, each processor patch sends its
        // changed points (in its point order, the origin relative to the
        // point: leaveDomain/enterDomain) to the neighbour, which takes them
        // in that order; collocated points (all copies of a shared point)
        // take the first valid copy when a sweep loop ends.
        struct ProcLink {
            int nbr;
            std::vector<label> pts;     // patch points (first use over the faces)
            std::vector<label> nbrPts;  // the same points' labels on the neighbour
        };
        std::vector<ProcLink> links;
        for (const parallel::ProcessorPatch& pp : *procs) {
            if (pp.referPatch >= 0) io::refuse("dynamicMesh", "point-edge wave across processorCyclic patches");
            ProcLink l;
            l.nbr = pp.neighbProcNo;
            std::vector<label> fv;  // every face vertex, face order
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) fv.push_back(mesh.face(f)[k]);
            const std::vector<label> nfv = parallel::swap(l.nbr, 9401, fv, fv.size());
            std::map<label, label> seen;
            std::size_t o = 0;
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label n = mesh.faceSize(f);
                for (label k = 0; k < n; ++k) {
                    const label q = mesh.face(f)[k];
                    if (seen.emplace(q, 1).second) {
                        l.pts.push_back(q);
                        l.nbrPts.push_back(nfv[o + static_cast<std::size_t>((n - k) % n)]);
                    }
                }
                o += static_cast<std::size_t>(n);
            }
            links.push_back(std::move(l));
        }
        const parallel::SharedPoints shared(mesh, *procs);
        auto markPoint = [&](label q) {
            if (!pChanged[q]) {
                pChanged[q] = 1;
                changedPoints.push_back(q);
            }
        };
        auto handleProcPatches = [&] {
            for (const ProcLink& l : links) {
                std::vector<double> out;  // neighbour label, origin - point, distSqr
                for (std::size_t k = 0; k < l.pts.size(); ++k) {
                    const label q = l.pts[k];
                    if (!pChanged[q]) continue;
                    const Vec3& c = mesh.points[static_cast<std::size_t>(q)];
                    const Info& w = pInfo[q];
                    out.insert(out.end(), {double(l.nbrPts[k]), double(w.origin.x - c.x), double(w.origin.y - c.y),
                                           double(w.origin.z - c.z), double(w.distSqr)});
                }
                const std::vector<long long> nOut{static_cast<long long>(out.size())};
                const std::vector<long long> nIn = parallel::swap(l.nbr, 9403, nOut, 1);
                const std::vector<double> in = parallel::swap(l.nbr, 9405, out, static_cast<std::size_t>(nIn[0]));
                for (std::size_t r = 0; r + 4 < in.size(); r += 5) {
                    const auto q = static_cast<label>(in[r]);
                    const Vec3& c = mesh.points[static_cast<std::size_t>(q)];
                    Info w;
                    w.origin = Vec3{scalar(in[r + 1]) + c.x, scalar(in[r + 2]) + c.y, scalar(in[r + 3]) + c.z};
                    w.distSqr = scalar(in[r + 4]);
                    if (pInfo[q].equal(w)) continue;
                    if (pInfo[q].update(X[q], w, maxDistSqr)) markPoint(q);
                }
            }
        };
        auto handleCollocated = [&]() -> long long {
            const std::vector<label>& sp = shared.points();
            const std::vector<long long>& gid = shared.gids();
            std::vector<double> rec;  // gid, valid, origin, distSqr
            for (std::size_t k = 0; k < sp.size(); ++k) {
                const Info& w = pInfo[sp[k]];
                rec.insert(rec.end(), {double(gid[k]), w.valid() ? 1.0 : 0.0, double(w.origin.x), double(w.origin.y),
                                       double(w.origin.z), double(w.distSqr)});
            }
            const std::vector<double> all = parallel::allGathervOf(rec);
            std::map<long long, Info> first;  // the first valid copy, in processor order
            for (std::size_t r = 0; r + 5 < all.size(); r += 6) {
                if (all[r + 1] == 0) continue;
                Info w;
                w.origin = Vec3{scalar(all[r + 2]), scalar(all[r + 3]), scalar(all[r + 4])};
                w.distSqr = scalar(all[r + 5]);
                first.emplace(static_cast<long long>(all[r]), w);
            }
            for (std::size_t k = 0; k < sp.size(); ++k) {
                const auto it = first.find(gid[k]);
                if (it == first.end() || pInfo[sp[k]].equal(it->second)) continue;
                pInfo[sp[k]] = it->second;
                markPoint(sp[k]);
            }
            return parallel::sum(static_cast<long long>(changedPoints.size()));
        };
        handleCollocated();
        handleProcPatches();
        for (;;) {
            for (;;) {
                for (label p : changedPoints) {
                    for (label k = peOff[p]; k < peOff[p + 1]; ++k) {
                        const label e = pe[k];
                        if (eInfo[e].sameOrigin(pInfo[p])) continue;
                        const Vec3 mid = (X[edges[e].first] + X[edges[e].second]) * scalar(0.5);
                        if (eInfo[e].update(mid, pInfo[p], maxDistSqr) && !eChanged[e]) {
                            eChanged[e] = 1;
                            changedEdges.push_back(e);
                        }
                    }
                    pChanged[p] = 0;
                }
                changedPoints.clear();
                if (parallel::sum(static_cast<long long>(changedEdges.size())) == 0) break;
                for (label e : changedEdges) {
                    for (label p : {edges[e].first, edges[e].second}) {
                        if (pInfo[p].sameOrigin(eInfo[e])) continue;
                        if (pInfo[p].update(X[p], eInfo[e], maxDistSqr)) markPoint(p);
                    }
                    eChanged[e] = 0;
                }
                changedEdges.clear();
                handleProcPatches();
                if (parallel::sum(static_cast<long long>(changedPoints.size())) == 0) break;
            }
            if (handleCollocated() == 0) break;
        }
        std::vector<scalar> d(static_cast<std::size_t>(nP));
        for (label i = 0; i < nP; ++i) d[i] = pInfo[i].valid() ? std::sqrt(pInfo[i].distSqr) : unreached;
        return d;
    }
    for (label iter = 0; iter <= nP && !changedPoints.empty(); ++iter) {
        for (label p : changedPoints) {
            for (label k = peOff[p]; k < peOff[p + 1]; ++k) {
                const label e = pe[k];
                if (eInfo[e].sameOrigin(pInfo[p])) continue;
                const Vec3 mid = (X[edges[e].first] + X[edges[e].second]) * scalar(0.5);
                if (eInfo[e].update(mid, pInfo[p], maxDistSqr) && !eChanged[e]) {
                    eChanged[e] = 1;
                    changedEdges.push_back(e);
                }
            }
            pChanged[p] = 0;
        }
        changedPoints.clear();
        for (label e : changedEdges) {
            for (label p : {edges[e].first, edges[e].second}) {
                if (pInfo[p].sameOrigin(eInfo[e])) continue;
                if (pInfo[p].update(X[p], eInfo[e], maxDistSqr) && !pChanged[p]) {
                    pChanged[p] = 1;
                    changedPoints.push_back(p);
                }
            }
            eChanged[e] = 0;
        }
        changedEdges.clear();
    }
    std::vector<scalar> d(static_cast<std::size_t>(nP));
    for (label i = 0; i < nP; ++i) d[i] = pInfo[i].valid() && !pInfo[i].end ? std::sqrt(pInfo[i].distSqr) : unreached;
    return d;
}

namespace {

Diffusivity parseDiffusivity(const io::TokenList& t, std::size_t& i, const std::string& where,
                             const std::vector<Patch>& patches) {
    if (i >= t.size() || t[i].type != io::Token::Type::Word) {
        throw std::runtime_error(where + ": expected a diffusivity type");
    }
    Diffusivity d;
    d.type = t[i++].text;
    const auto isPunct = [&](char c) { return i < t.size() && t[i].isPunct(c); };
    // A parenthesised list starting at t[i] (or nothing).
    const auto list = [&]() {
        std::vector<io::Token> out;
        // A sized list, e.g. 1(floatingObjectBottom).
        if (i + 1 < t.size() && t[i].type == io::Token::Type::Label && t[i + 1].isPunct('(')) ++i;
        if (!isPunct('(')) return out;
        ++i;
        while (i < t.size() && !isPunct(')')) out.push_back(t[i++]);
        if (!isPunct(')')) throw std::runtime_error(where + ": unterminated list");
        ++i;
        return out;
    };
    const auto number = [](const io::Token& k, double& x) {
        if (k.type == io::Token::Type::Label)
            x = static_cast<double>(k.labelValue);
        else if (k.type == io::Token::Type::Scalar)
            x = k.scalarValue;
        else
            return false;
        return true;
    };
    if (d.type == "uniform") {
    } else if (d.type == "directional" || d.type == "motionDirectional") {
        std::vector<double> v;
        for (const io::Token& k : list()) {
            double x = 0;
            if (number(k, x)) v.push_back(x);
        }
        if (v.size() != 3)
            throw std::runtime_error(where + ": " + d.type + " needs a vector, e.g. " + d.type + " (1 200 0)");
        d.direction = Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
    } else if (d.type == "inverseDistance" || d.type == "inverseFaceDistance" || d.type == "inversePointDistance" ||
               d.type == "inverseVolume") {
        // polyBoundaryMesh::patchSet: words are names, quoted strings
        // regular expressions; kept in patch order.
        std::vector<char> take(patches.size(), 0);
        for (const io::Token& k : list()) {
            if (k.type != io::Token::Type::Word && k.type != io::Token::Type::String) continue;
            bool found = false;
            if (k.type == io::Token::Type::String) {
                const std::regex re(k.text, std::regex::extended);
                for (std::size_t pi = 0; pi < patches.size(); ++pi)
                    if (std::regex_match(patches[pi].name, re)) take[pi] = 1, found = true;
            } else {
                for (std::size_t pi = 0; pi < patches.size(); ++pi)
                    if (patches[pi].name == k.text) take[pi] = 1, found = true;
            }
            if (!found) throw std::runtime_error(where + ": no patch " + k.text);
        }
        for (std::size_t pi = 0; pi < patches.size(); ++pi)
            if (take[pi]) d.patches.push_back(patches[pi].name);
    } else if (d.type == "file") {
        if (i >= t.size() || (t[i].type != io::Token::Type::Word && t[i].type != io::Token::Type::String)) {
            throw std::runtime_error(where + ": file needs a field name, e.g. file faceDiffusivity");
        }
        d.file = t[i++].text;
    } else if (d.type == "quadratic") {
        d.base = std::make_shared<Diffusivity>(parseDiffusivity(t, i, where, patches));
    } else if (d.type == "exponential") {
        if (i >= t.size() || !number(t[i], d.alpha)) {
            throw std::runtime_error(where +
                                     ": exponential needs a coefficient, e.g. exponential 0.5 inverseDistance (wall)");
        }
        ++i;
        d.base = std::make_shared<Diffusivity>(parseDiffusivity(t, i, where, patches));
    } else {
        io::refuse(
            "dynamicMesh",
            where + ": " + io::toString(t) +
                " is not supported yet (uniform, directional, motionDirectional, inverseDistance, "
                "file, inverseFaceDistance, inversePointDistance, inverseVolume, quadratic and exponential are)");
    }
    return d;
}

// OpenFOAM's twoDPointCorrector (wedge: the first wedge patch; planar: the
// first non-empty empty patch), set up on the initial mesh.
class TwoDCorrector {
public:
    explicit TwoDCorrector(const PolyMesh& mesh) {
        const MeshGeometry g = computeGeometry(mesh);
        for (const Patch& p : mesh.patches) {
            if (p.type != "wedge" || mode_ != 0) continue;
            Vec3 s{0, 0, 0};
            for (label f = p.start; f < p.start + p.size; ++f) s = s + g.faceAreas[f] / mag(g.faceAreas[f]);
            // OpenFOAM's wedge patch normal: the plain average of the face
            // unit normals (not normalised again), over all processors
            // (gAverage) in a decomposed run.
            scalar sums[4] = {s.x, s.y, s.z, static_cast<scalar>(p.size)};
            if (parallel::active()) parallel::sum(sums, 4);
            if (sums[3] > 0) {
                const Vec3 n = Vec3{sums[0], sums[1], sums[2]} / sums[3];
                auto part = [](scalar x) {
                    return x > 0 ? std::max(x, scalar(0.5)) - scalar(0.5) : -(std::max(-x, scalar(0.5)) - scalar(0.5));
                };
                planeNormal_ = unit(Vec3{part(n.x), part(n.y), part(n.z)});
                wedgeAxis_ = unit(cross(planeNormal_, n));
                wedgeTan_ = std::tan(std::abs(std::acos(dot(planeNormal_, n))));
                mode_ = 2;
            }
        }
        if (mode_ == 0) {
            for (const Patch& p : mesh.patches) {
                if (p.type == "empty" && p.size > 0) {
                    planeNormal_ = unit(g.faceAreas[p.start]);
                    mode_ = 1;
                    break;
                }
            }
        }
        if (mode_ == 0) return;
        std::set<std::pair<label, label>> edges;
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            for (label k = 0; k < n; ++k) {
                const label a = v[k], b = v[(k + 1) % n];
                if (a == b) continue;
                const Vec3 d = mesh.points[b] - mesh.points[a];
                if (std::abs(dot(d, planeNormal_)) > (1 - 1e-4) * mag(d))
                    edges.insert({std::min(a, b), std::max(a, b)});
            }
        }
        normalEdges_.assign(edges.begin(), edges.end());
    }
    void correct(std::vector<Vec3>& p) const {
        const Vec3 pn = planeNormal_;
        for (const auto& [a, b] : normalEdges_) {
            Vec3 A = scalar(0.5) * (p[a] + p[b]);
            A = A - pn * dot(pn, A);
            if (mode_ == 2) {
                const scalar ad = mag(A - wedgeAxis_ * dot(wedgeAxis_, A));
                const Vec3 pd = ad * wedgeTan_ * pn;
                for (label q : {a, b}) p[q] = A + (dot(pn, p[q]) >= 0 ? pd : scalar(-1) * pd);
            } else {
                for (label q : {a, b}) p[q] = A + pn * dot(pn, p[q] - A);
            }
        }
    }
    std::string description() const {
        return mode_ == 2 ? ", wedge point correction" : mode_ == 1 ? ", 2-D point correction" : "";
    }
    bool active() const { return mode_ != 0; }

private:
    int mode_ = 0;  // 0 none, 1 planar (empty), 2 wedge
    Vec3 planeNormal_{}, wedgeAxis_{};
    scalar wedgeTan_ = 0;
    std::vector<std::pair<label, label>> normalEdges_;
};

// The motion solver for a scalar (velocityComponentLaplacian and
// displacementComponentLaplacian: one component of the point velocity or
// displacement) or vector (velocityLaplacian and displacementLaplacian: the
// point velocity or displacement) field.
template <class T>
class LaplacianMotionImpl : public LaplacianMotion {
public:
    LaplacianMotionImpl(const fv::FvContext& ctx, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                        const io::Case& c, const std::string& startTime, const io::Dictionary& coeffs, int component,
                        bool displacement, bool layered = false, const io::FieldData* presetPointData = nullptr);
    const std::vector<Vec3>* pointDisplacement() const override {
        if constexpr (kVector) {
            return displacement_ ? &pointValues_ : nullptr;
        } else {
            return nullptr;
        }
    }
    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                bool finalIter, const MotionSolveServices& services) override;
    std::vector<io::FieldData> writeData() const override;
    std::string description() const override;
    bool setFixedPointValues(label patchi, const std::vector<label>& points, const std::vector<Vec3>& values) override {
        if constexpr (!kVector) {
            return false;
        } else {
            if (patchi < 0 || static_cast<std::size_t>(patchi) >= pointPatches_.size()) return false;
            PointPatch& pp = pointPatches_[static_cast<std::size_t>(patchi)];
            if (pp.type != "fixedValue") return false;
            std::unordered_map<label, std::size_t> at;
            for (std::size_t k = 0; k < pp.points.size(); ++k) at[pp.points[k]] = k;
            for (std::size_t k = 0; k < points.size(); ++k) {
                const auto it = at.find(points[k]);
                if (it != at.end()) pp.value[it->second] = values[k];
            }
            return true;
        }
    }
    // The diffusivity from the mesh with its own couplings (this motion
    // solved on a copy with some coupled patches made plain).
    void setCoupledDiffusivityMesh(const FvMesh& fvMesh, const std::vector<Patch>& patches) {
        diffFv_ = &fvMesh;
        diffPatches_ = patches;
        shareWallDist();
    }
    ~LaplacianMotionImpl() override {
        // The meshes it registered under (as keys only: the context may be
        // gone by now, the solver destroying it first).
        for (const FvMesh* m : wallDistMeshes_) models::setMotionWallDistPatches(m, this, nullptr);
    }
    void setSolidBody(const fv::MeshMotion& m) {
        solidBody_ = &m;
        solverName_ = "solidBodyDisplacementLaplacian";
    }

private:
    static constexpr bool kVector = std::is_same_v<T, Vec3>;
    // The point field is a displacement from points0 (else a velocity that
    // moves the current points by deltaT times it).
    bool displacement_ = false;
    // exchange (once per solve, as v1912's updateCoeffs before the motion
    // equation): also exchange with the lumped point motion's program.
    // afterSolve: the evaluation after the solve (surfaceSlipDisplacement).
    void updatePointBoundary(double t, double deltaT, const PolyMesh& mesh, bool exchange = false,
                             functionObjects::Host* host = nullptr, bool afterSolve = false);
    double deltaT_ = 0;  // of the current step (surfaceDisplacement)
    // uniformInterpolatedDisplacement: the field's point values in one
    // time directory (after its fixedValue conditions, in patch order).
    const std::vector<Vec3>& interpolatedValues(UniformInterpolated& u, const std::string& dir, const PolyMesh& mesh);
    const io::Case* case_ = nullptr;
    const MotionSolveServices* services_ = nullptr;  // during newPoints
    scalar projectLen_ = 0;  // surfaceSlipDisplacement: the mesh bounding-box diagonal
    // pg: the geometry in PolyMesh face numbering (computeGeometry(mesh)).
    void correctDiffusivity(fv::surfaceScalarField& gamma, const PolyMesh& mesh, const MeshGeometry& pg) const;
    std::vector<scalar> diffusivityValues(const Diffusivity& d, const PolyMesh& mesh, const MeshGeometry& pg) const;
    void interpolateToPoints(const PolyMesh& mesh, const MeshGeometry& pg);
    void buildCoupledPoints(const PolyMesh& mesh);
    void constrainPoints(const PolyMesh& mesh, const MeshGeometry& pg);
    // OpenFOAM's pointConstraints sync: each point shared between processes
    // takes the copy of largest magnitude (ties: the lowest process).
    void syncProcessorPointsMaxMag();
    std::vector<Vec3> layeredPoints(const PolyMesh& mesh);

    // The mesh the wall-distance wave runs on: this mesh with the listed
    // patches made walls and the other walls plain patches. Kept between
    // moves (only its points change), so a move copies the points only.
    const PolyMesh& waveMesh(const Diffusivity& d, const PolyMesh& mesh) const;
    struct WaveMesh {
        const Diffusivity* d = nullptr;
        std::uint64_t topology = ~std::uint64_t(0);
        PolyMesh mesh;
    };
    mutable WaveMesh waveMesh_;
    // OpenFOAM v1912/v2412: the inverseDistance diffusivity makes the mesh's
    // one wallDist object (see models::setMotionWallDistPatches), which
    // updateInterval (fvSchemes patchDist) may keep between moves.
    void shareWallDist();
    mutable models::WallDistance waveY_;
    mutable std::uint64_t waveYTopology_ = ~std::uint64_t(0);
    mutable label waveYCells_ = -1;
    bool waveDue_ = true;          // this move recomputes the distance
    bool waveMoved_ = false;       // newPoints ran before
    long long waveMoveIndex_ = 0;  // the time index of the last newPoints
    const fv::FvSchemes* waveSchemes_ = nullptr;

    const fv::FvContext& ctx_;
    std::vector<const FvMesh*> wallDistMeshes_;  // where shareWallDist registered this motion
    const FvMesh* diffFv_ = nullptr;
    std::vector<Patch> diffPatches_;
    std::string solverName_;
    int cmpt_ = 0;
    std::string cellName_, pointName_, schemeField_;
    io::FieldData pointData_;  // the point field as read (patch types, dicts)
    struct PointPatch {
        std::string type;  // fixedValue, uniformFixedValue, slip, zeroGradient, wedge, empty, ...
        std::vector<label> points;
        std::vector<T> value;  // fixed patches: the point values
        std::unique_ptr<fv::Function1<T>> uniformValue;
        // oscillatingDisplacement: value = amplitude sin(omega t).
        T amplitude{};
        scalar omega = 0;
        // fixedNormalSlip: the given normal n (values projected by I - n n,
        // n as written).
        Vec3 normal{0, 0, 0};
        // solidBodyMotionDisplacement: the displacement of the patch's
        // initial points by this motion.
        std::unique_ptr<fv::SolidBodyMotionFunction> sbmf;
        // waveMaker: the paddle motion.
        std::shared_ptr<WaveMaker> waveMaker;
        // surfaceDisplacement: the projection onto a surface.
        std::shared_ptr<SurfaceDisplacement> surfaceDisp;
        std::shared_ptr<UniformInterpolated> interpolated;
        std::shared_ptr<SurfaceSlip> surfaceSlip;
        // (uncoupled)SixDoFRigidBodyDisplacement: the body, the patch points
        // at its initial placement, the time of its last solve.
        std::shared_ptr<SixDoFMotion> body;
        std::vector<Vec3> initialPoints;
        bool uncoupled = false;
        bool gFromDict = false;  // sixDoF: g given in the condition
        double bodyTime = -1e300;
        std::string rhoName;
        double rhoInf = 1;
        // angularOscillatingDisplacement/Velocity: rotation by
        // angle0 + amplitude sin(omega t) about axis through origin of the
        // patch points p0; oscillatingVelocity: p0 + amplitude sin(omega t);
        // waveDisplacement: amplitude cos(omega t - waveNumber.x).
        Vec3 axis{0, 0, 0}, origin{0, 0, 0}, waveNumber{0, 0, 0};
        scalar angle0 = 0, angularAmplitude = 0;
        std::vector<Vec3> p0;
        // codedFixedValue: the compiled code (its `patch().Cf()` are the
        // patch points) and its label for messages.
        fv::coded::EntryFunction coded = nullptr;
        std::string codedWhat;
        bool fixed() const {
            return type == "fixedValue" || type == "codedFixedValue" || type == "uniformFixedValue" || type == "oscillatingDisplacement" ||
                   type == "waveMaker" || type == "angularOscillatingDisplacement" ||
                   type == "angularOscillatingVelocity" || type == "oscillatingVelocity" ||
                   type == "waveDisplacement" || type == "timeVaryingUniformFixedValue" || type == "zeroFixedValue" ||
                   type == "solidBodyMotionDisplacement" || type == "surfaceDisplacement" ||
                   type == "lumpedPointDisplacement" ||
                   type == "uniformInterpolatedDisplacement" || type == "sixDoFRigidBodyDisplacement" ||
                   type == "uncoupledSixDoFRigidBodyDisplacement";
        }
        bool hasP0() const {
            return type == "angularOscillatingDisplacement" || type == "angularOscillatingVelocity" ||
                   type == "oscillatingVelocity";
        }
        // OpenFOAM's fv surfaceSlipDisplacement is a slip condition.
        bool slipLike() const {
            return type == "slip" || type == "fixedNormalSlip" || type == "surfaceSlipDisplacement";
        }
    };
    std::vector<PointPatch> pointPatches_;
    void projectSurfaceSlip(PointPatch& pp, const PolyMesh& mesh);
    label patchIndex(const PointPatch& pp) const { return static_cast<label>(&pp - pointPatches_.data()); }
    // codedFixedValue point condition: runs the code with the patch points
    // as its faces and the current values; operator== sets the new ones.
    void evaluateCoded(PointPatch& pp, const PolyMesh& mesh, double t, double deltaT) {
        constexpr int nc = kVector ? 3 : 1;
        const std::size_t n = pp.points.size();
        std::vector<double> pts(3 * n), zeros(3 * n, 0.0), mags(n, 0.0), values(nc * n), internal(nc * n);
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3& x = mesh.points[static_cast<std::size_t>(pp.points[k])];
            pts[3 * k] = x.x;
            pts[3 * k + 1] = x.y;
            pts[3 * k + 2] = x.z;
            if constexpr (kVector) {
                values[3 * k] = pp.value[k].x;
                values[3 * k + 1] = pp.value[k].y;
                values[3 * k + 2] = pp.value[k].z;
            } else {
                values[k] = pp.value[k];
            }
        }
        internal = values;
        VelaCodedContext c{};
        c.kind = VELA_CODED_FIXED_VALUE;
        c.nComponents = nc;
        c.nFaces = static_cast<long>(n);
        c.Cf = pts.data();
        c.Sf = zeros.data();
        c.magSf = mags.data();
        c.deltaCoeffs = mags.data();
        c.internal = internal.data();
        c.value = values.data();
        c.patchName = pp.codedWhat.c_str();
        c.fieldName = pointName_.c_str();
        const fv::FieldRegistry& reg = ctx_.registry();
        fv::coded::run(pp.coded, c, pp.codedWhat, t, deltaT, reg.deltaT0(), reg.timeIndex(), reg.timeName());
        for (std::size_t k = 0; k < n; ++k) pp.value[k] = fromDoubles<T>(values, k);
    }
    // Cell conditions read as uniformFixedValue (null elsewhere).
    std::vector<std::unique_ptr<fv::Function1<T>>> cellUniform_;
    std::vector<std::pair<std::size_t, io::Dictionary>> cellUniformDicts_;
    // lumpedPointDisplacement patches: the shared lumped point motion.
    std::unique_ptr<LumpedPointMovement> lumped_;
    std::vector<T> pointValues_;  // one per point
    std::unique_ptr<fv::VolField<T>> cellMotion_;
    Diffusivity diffusivity_;
    // motionDirectional: the first solve is preceded by one with the
    // uniform diffusivity (v1912 motionDirectionalDiffusivity's first
    // correct() solves for the cell motion before reading it).
    bool firstMotionSolve_ = false;
    // displacementSBRStress: the solid-body-rotation stress equation in
    // place of the Laplacian.
    bool sbrStress_ = false;
    std::vector<Tensor> sbrGradCells_, sbrGradBoundary_;

    // displacementLayeredMotion: per cellZone region, the points take the
    // displacement of the region's uniformFollow patch (oneSided).
    struct LayeredRegion {
        std::string zone;
        std::vector<label> cells;
        label followPatch = -1;
    };
    std::vector<LayeredRegion> layered_;
    bool layeredMode_ = false;

public:
    // displacementLayeredMotion (v1912, oneSided interpolation): every
    // point of a region's cells moves with the region's uniformFollow
    // patch; the fixed point conditions then overwrite their points.
    void setLayered(const io::Dictionary& coeffs, const io::MeshExtras& extras, const PolyMesh& mesh);
    void setSBRStress() {
        sbrStress_ = true;
        solverName_ = "displacementSBRStress";
    }
    // laplacian(2 gamma, d) + div(gamma (Sf.(grad(d)^T - grad(d)) - Sf tr(grad(d)))) = 0
    fv::FvMatrix<T> sbrStressEquation(const fv::surfaceScalarField& gamma, const PolyMesh& pm, const MeshGeometry& pg,
                                      const fv::FvSchemes& schemes) const;

private:
    std::vector<Vec3> points0_;  // displacement: the initial points
    // solidBodyDisplacementLaplacian: the solid-body motion of points0.
    const fv::MeshMotion* solidBody_ = nullptr;
    std::vector<label> frozenPoints_;  // displacement: frozenPointsZone
    // Points shared through cyclic patches: groups of the same point seen
    // from each side (each group holds two or more points).
    std::vector<std::vector<label>> coupledPoints_;
    std::vector<label> coupledGroup_;  // per point: its group, or -1
    // Decomposed runs: the points on processor patches, each with its index
    // among all such points of all processes (the same point on every
    // process that holds it).
    std::vector<std::pair<label, label>> procPoints_;
    label nProcPoints_ = 0;
    TwoDCorrector twoD_;
    // interpolateToPoints on the backend (no coupled or processor points):
    // each point's inverse-distance terms, in the host loop's order, built
    // once per mesh topology.
    struct PointStencil {
        std::uint64_t topology = ~std::uint64_t(0);
        label nPoints = -1;
        Array<label> off, src;
        std::vector<char> has;  // per point: has terms
    };
    PointStencil stencil_;
    Array<Vec3> pointsDevice_;
    Array<T> pointOut_;
    bool interpolateToPointsDevice(const PolyMesh& mesh);
    // The backend geometry of the mesh when it was last moved there to
    // exactly these points (nullptr otherwise): the same values as
    // computeGeometry, without computing them again.
    const DeviceGeometry* deviceGeometryAt(const PolyMesh& mesh) const;
    static bool hostInterpolationOnly();
};

template <class T>
LaplacianMotionImpl<T>::LaplacianMotionImpl(const fv::FvContext& ctx, const PolyMesh& mesh,
                                            const std::vector<Vec3>& points0, const io::Case& c,
                                            const std::string& startTime, const io::Dictionary& coeffs, int component,
                                            bool displacement, bool layered, const io::FieldData* presetPointData)
    : displacement_(displacement), ctx_(ctx), cmpt_(component), twoD_(mesh) {
    layeredMode_ = layered;
    const std::string cmptName = kVector ? std::string() : std::string(kCmptNames[cmpt_]);
    if (displacement_) {
        solverName_ = kVector ? "displacementLaplacian" : "displacementComponentLaplacian";
        cellName_ = "cellDisplacement" + cmptName;
        pointName_ = "pointDisplacement" + cmptName;
        schemeField_ = "cellDisplacement";
        points0_ = points0;
        if constexpr (!kVector) {
            // v1912 then reads the points from a pointLocation field.
            if (coeffs.getOrDefault<bool>("applyPointLocation", true)) {
                io::refuse("dynamicMesh", coeffs.path() +
                                              "/applyPointLocation: only false is supported so far (set "
                                              "applyPointLocation false;)");
            }
        }
    } else {
        solverName_ = kVector ? "velocityLaplacian" : "velocityComponentLaplacian";
        cellName_ = "cellMotionU" + cmptName;
        pointName_ = "pointMotionU" + cmptName;
        schemeField_ = "cellMotionU";
    }
    const std::vector<Patch>& patches = mesh.patches;
    // (displacementLayeredMotion solves nothing: no point coupling.)
    if (!layered && (ctx.mesh().nGhosts() > 0 || parallel::active())) buildCoupledPoints(mesh);

    if (const io::Entry* e = coeffs.findEntry("diffusivity")) {
        const io::TokenList& t = e->stream();
        std::size_t i = 0;
        diffusivity_ = parseDiffusivity(t, i, coeffs.path() + "/diffusivity", patches);
        shareWallDist();
        // OpenFOAM's motionDiffusivity::New reads what the model needs and
        // leaves the rest of the stream unread, silently (the overset
        // tutorials have "uniform 1"): a quiet unread notice, which -strict
        // accepts.
        if (i != t.size()) {
            io::notices().add(io::Notice{io::NoticeKind::unread, "constant/dynamicMeshDict",
                                         coeffs.path() + "/diffusivity",
                                         "the tokens after " + diffusivity_.description() + " (" + io::toString(t) +
                                             ") are not read, as in OpenFOAM",
                                         true});
        }
    }
    // motionDirectional reads the cell motion velocity: v1912 fails for any
    // other solver than velocityLaplacian (velocityMotionSolver).
    const std::function<bool(const Diffusivity&)> usesMotion = [&](const Diffusivity& d) {
        return d.type == "motionDirectional" || (d.base && usesMotion(*d.base));
    };
    if (usesMotion(diffusivity_) && (displacement_ || !kVector)) {
        io::refuse("dynamicMesh", coeffs.path() +
                                      "/diffusivity: motionDirectional needs the velocityLaplacian "
                                      "motion solver (OpenFOAM fails for " +
                                      solverName_ + ")");
    }
    firstMotionSolve_ = usesMotion(diffusivity_);
    // file: a surfaceScalarField read once from constant/<name> (v1912
    // fileDiffusivity), kept as the mesh moves.
    for (Diffusivity* d = &diffusivity_; d; d = d->base.get()) {
        if (d->type != "file") continue;
        const io::FieldData f = c.readField(d->file, "constant");
        if (f.nComponents != 1 || f.className != "surfaceScalarField") {
            throw std::runtime_error("constant/" + d->file + ": the file diffusivity needs a surfaceScalarField");
        }
        const label nIn = mesh.nInternalFaces();
        auto v = std::make_shared<std::vector<scalar>>(static_cast<std::size_t>(mesh.nFaces()), scalar(1));
        const std::vector<double> in = f.internalValues(static_cast<std::size_t>(nIn));
        for (label k = 0; k < nIn; ++k) (*v)[k] = static_cast<scalar>(in[k]);
        for (std::size_t pi = 0; pi < patches.size(); ++pi) {
            const Patch& p = patches[pi];
            if (p.type == "empty" || p.size == 0) continue;
            const std::vector<double> pv = f.patchValues(pi, static_cast<std::size_t>(p.size));
            if (pv.empty()) {
                throw std::runtime_error("constant/" + d->file + ": patch " + p.name + " has no value");
            }
            for (label k = 0; k < p.size; ++k) (*v)[p.start + k] = static_cast<scalar>(pv[k]);
        }
        d->values = v;
    }
    if (coeffs.found("fvOptions")) io::refuse("dynamicMesh", coeffs.path() + "/fvOptions is not supported yet");
    if (const io::Entry* e = coeffs.findEntry("frozenPointsZone")) {
        if (displacement_ && kVector) {
            // Points of the zone keep their initial position; the
            // displacement equation itself is unchanged.
            const std::string name = io::toString(e->stream());
            const std::vector<io::Zone>& zones = c.meshExtras().pointZones;
            auto it = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });
            if (it == zones.end()) {
                throw std::runtime_error(coeffs.path() + "/frozenPointsZone: no pointZone '" + name + "'");
            }
            frozenPoints_ = it->labels;
        } else {
            // OpenFOAM v1912's other Laplacian solvers do not read it.
            io::notices().ignored(coeffs, "frozenPointsZone",
                                  solverName_ + " moves every point, as OpenFOAM v1912 does");
        }
    }

    // The point field: point patch sizes are their point counts.
    std::vector<label> sizes;
    std::vector<std::vector<label>> pts;
    for (const Patch& p : patches) {
        pts.push_back(patchPoints(mesh, p));
        sizes.push_back(static_cast<label>(pts.back().size()));
    }
    // A rebuilt solver (layer change) reads it from the case overlay.
    const io::CaseOverlay* overlay = io::caseOverlay();
    const std::string path =
        overlay && overlay->time.name == startTime
            ? overlay->fieldDir + "/" + pointName_
            : c.dataDir() + "/" + startTime + (c.region().empty() ? "" : "/" + c.region()) + "/" + pointName_;
    pointData_ = presetPointData
                     ? *presetPointData
                     : io::readField(path, &c.meshExtras().patches, &sizes, mesh.nPoints(), c.parseOptions());
    if (pointData_.nComponents != (kVector ? 3 : 1)) {
        throw std::runtime_error(path + (kVector ? ": expected a pointVectorField" : ": expected a pointScalarField"));
    }
    {
        const std::vector<double> v = pointData_.internalValues(static_cast<std::size_t>(mesh.nPoints()));
        pointValues_.resize(static_cast<std::size_t>(mesh.nPoints()));
        for (std::size_t i = 0; i < pointValues_.size(); ++i) pointValues_[i] = fromDoubles<T>(v, i);
    }
    pointPatches_.resize(patches.size());
    std::vector<fv::PatchFieldSpec<T>> specs(patches.size());
    for (std::size_t i = 0; i < patches.size(); ++i) {
        PointPatch& pp = pointPatches_[i];
        const io::PatchFieldData& pd = pointData_.patches[i];
        pp.type = pd.type;
        pp.points = std::move(pts[i]);
        specs[i].fieldName = cellName_;
        const std::string& mt = patches[i].type;
        if (isConstraintType(mt) || ctx.coupledPatch(static_cast<label>(i))) {
            // decomposePar writes point fields on processorCyclic patches as processor.
            if (pp.type != mt && pp.type != "calculated" && !(mt == "processorCyclic" && pp.type == "processor")) {
                throw std::runtime_error(path + ": patch " + patches[i].name + " of type " + mt + " needs a " + mt +
                                         " condition, not " + pp.type);
            }
            pp.type = mt;
            continue;  // the constraint condition
        }
        if (pp.type == "fixedValue") {
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            if (v.empty() && !pp.points.empty())
                throw std::runtime_error(path + ": patch " + patches[i].name + ": fixedValue needs a value");
            pp.value.resize(pp.points.size());
            for (std::size_t k = 0; k < pp.value.size(); ++k) pp.value[k] = fromDoubles<T>(v, k);
        } else if (pp.type == "uniformFixedValue") {
            pp.uniformValue = fv::Function1<T>::New("uniformValue", pd.dict);
            pp.value.assign(pp.points.size(), T{});
        } else if (pp.type == "timeVaryingUniformFixedValue") {
            // OpenFOAM's interpolationTable (file, outOfBounds) of the time.
            pp.uniformValue = fv::Function1<T>::InterpolationTable(pd.dict);
            pp.value.assign(pp.points.size(), T{});
        } else if (pp.type == "zeroFixedValue") {
            pp.value.assign(pp.points.size(), T{});
        } else if (pp.type == "codedFixedValue") {
            // Compiled as a codedFixedValue condition of a patch whose
            // faces are the patch points (OpenFOAM's codedFixedValue point
            // patch field): time, Cf (the points) and operator==.
            const io::Dictionary& d = pd.dict;
            fv::coded::Source src;
            src.kind = fv::coded::Source::Kind::fixedValue;
            if (!d.readIfPresent("name", src.name) && !d.readIfPresent("redirectType", src.name))
                throw std::runtime_error(path + ": patch " + patches[i].name + ": codedFixedValue needs name");
            src.fieldType = kVector ? "vector" : "scalar";
            src.code = fv::coded::codeEntry(d, "code");
            src.codeInclude = fv::coded::codeEntry(d, "codeInclude");
            src.localCode = fv::coded::codeEntry(d, "localCode");
            if (src.code.empty())
                io::refuse("coded", path + ": patch " + patches[i].name +
                                        ": codedFixedValue without `code` (code from system/codeDict) is not "
                                        "supported yet");
            io::notices().ignored(d, "codeOptions",
                                  "VelaCFD compiles the code against its own interface header; compiler options "
                                  "for OpenFOAM libraries do not apply");
            io::notices().ignored(d, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded conditions");
            src.where = std::filesystem::path(path).filename().string() + ", patch " + patches[i].name;
            src.caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
            pp.coded = fv::coded::load(src, std::cout);
            pp.codedWhat = src.where + ": codedFixedValue " + src.name;
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            for (std::size_t k = 0; k < v.size() / (kVector ? 3 : 1) && k < pp.value.size(); ++k)
                pp.value[k] = fromDoubles<T>(v, k);
        } else if (kVector && (pp.type == "angularOscillatingDisplacement" || pp.type == "angularOscillatingVelocity" ||
                               pp.type == "oscillatingVelocity" || pp.type == "waveDisplacement")) {
            const std::string where = path + ": patch " + patches[i].name + ": " + pp.type;
            // OpenFOAM v1912 evaluates these without a value before p0 is
            // set (undefined behaviour there): a value is required.
            if (!pd.dict.found("value") && pp.type != "waveDisplacement")
                io::refuse("dynamicMesh", where + " without a value");
            (void)pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            const auto vec = [&](const std::string& key) {
                const std::vector<double> v = pd.dict.get<std::vector<double>>(key);
                if (v.size() != 3) throw std::runtime_error(where + ": " + key + " must be a vector");
                return Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
            };
            pp.omega = static_cast<scalar>(pd.dict.get<double>("omega"));
            if (pp.type == "waveDisplacement") {
                pp.amplitude = fromDoubles<T>(pd.dict.get<std::vector<double>>("amplitude"), 0);
                if (pd.dict.found("waveNumber")) pp.waveNumber = vec("waveNumber");
                // OpenFOAM 13/14 ramp the wave in time and along the
                // wave direction.
                for (const char* k : {"startRamp", "endRamp", "timeRamp"})
                    if (pd.dict.found(k))
                        io::refuse("dynamicMesh", where + ": waveDisplacement " + k + " is not supported");
            } else if (pp.type == "oscillatingVelocity") {
                pp.amplitude = fromDoubles<T>(pd.dict.get<std::vector<double>>("amplitude"), 0);
            } else {
                pp.axis = vec("axis");
                pp.origin = vec("origin");
                pp.angle0 = static_cast<scalar>(pd.dict.get<double>("angle0"));
                pp.angularAmplitude = static_cast<scalar>(pd.dict.get<double>("amplitude"));
            }
            if (pp.hasP0()) {
                // p0 as written, else the patch points at construction.
                pp.p0.resize(pp.points.size());
                if (pd.dict.found("p0")) {
                    const std::vector<Vec3> v =
                        fv::readPatchValues<Vec3>(pd.dict, "p0", static_cast<label>(pp.points.size()));
                    for (std::size_t k = 0; k < pp.p0.size(); ++k) pp.p0[k] = v.size() == 1 ? v[0] : v[k];
                } else {
                    for (std::size_t k = 0; k < pp.p0.size(); ++k)
                        pp.p0[k] = mesh.points[static_cast<std::size_t>(pp.points[k])];
                }
            }
        } else if (kVector && pp.type == "oscillatingDisplacement") {
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            if (v.empty() && !pp.points.empty())
                throw std::runtime_error(path + ": patch " + patches[i].name +
                                         ": oscillatingDisplacement needs a value");
            pp.value.resize(pp.points.size());
            for (std::size_t k = 0; k < pp.value.size(); ++k) pp.value[k] = fromDoubles<T>(v, k);
            const std::vector<double> a = pd.dict.get<std::vector<double>>("amplitude");
            if (a.size() != 3)
                throw std::runtime_error(path + ": patch " + patches[i].name + ": amplitude must be a vector");
            pp.amplitude = fromDoubles<T>(a, 0);
            pp.omega = static_cast<scalar>(pd.dict.get<double>("omega"));
        } else if (kVector && displacement_ && pp.type == "solidBodyMotionDisplacement") {
            pp.sbmf = fv::SolidBodyMotionFunction::New(pd.dict.get<std::string>("solidBodyMotionFunction"), pd.dict,
                                                       c.dataDir());
            pp.value.assign(pp.points.size(), T{});
            if (const io::Entry* v = pd.dict.findEntry("value")) v->markUsed();
        } else if (kVector && pp.type == "waveMaker") {
            if (!displacement_)
                io::refuse("dynamicMesh", path + ": patch " + patches[i].name +
                                              ": waveMaker is a displacement condition (displacementLaplacian)");
            const std::filesystem::path gp = std::filesystem::path(c.dir()) / "constant" / "g";
            if (!std::filesystem::exists(gp))
                throw std::runtime_error(path + ": patch " + patches[i].name + ": waveMaker needs constant/g");
            io::ParseOptions po;
            po.caseDir = c.dir();
            const Vec3 g = fv::options_detail::readDimensionedVector(io::readDictionary(gp.string(), po), "value");
            std::vector<Vec3> pts(pp.points.size());
            for (std::size_t k = 0; k < pts.size(); ++k) pts[k] = mesh.points[static_cast<std::size_t>(pp.points[k])];
            if (!pd.dict.found("value")) {
                io::refuse("dynamicMesh", path + ": patch " + patches[i].name + ": waveMaker without a value");
            }
            (void)pointData_.patchValues(i, pp.points.size());
            pp.waveMaker =
                std::make_shared<WaveMaker>(pd.dict, pts, g, std::stod(startTime), path + ": patch " + patches[i].name);
            pp.value.assign(pp.points.size(), T{});
        } else if (kVector && displacement_ && pp.type == "surfaceDisplacement") {
            const std::string where = path + ": patch " + patches[i].name;
            const std::string mode = pd.dict.get<std::string>("projectMode");
            if (mode != "fixedNormal")
                io::refuse("dynamicMesh", where + ": surfaceDisplacement projectMode " + mode +
                                              " is not supported yet (fixedNormal is)");
            if (pd.dict.getOrDefault<int>("wedgePlane", -1) >= 0)
                io::refuse("dynamicMesh", where + ": surfaceDisplacement wedgePlane is not supported yet (-1 is)");
            if (pd.dict.found("frozenPointsZone"))
                io::refuse("dynamicMesh", where + ": surfaceDisplacement frozenPointsZone is not supported yet");
            const io::Dictionary& geo = pd.dict.subDict("geometry");
            const std::vector<std::string> keys = geo.keys();
            if (keys.size() != 1)
                io::refuse("dynamicMesh", where + ": surfaceDisplacement with one geometry entry only is supported");
            const io::Dictionary& gd = geo.subDict(keys[0]);
            if (!isTriSurfaceType(gd.get<std::string>("type")))
                io::refuse("dynamicMesh", where + ": surfaceDisplacement geometry must be a triSurfaceMesh");
            const std::string file = gd.getOrDefault<std::string>("file", keys[0]);
            const std::string sp = surfaceFilePath(c.dir(), file);
            if (file.size() < 4 || file.substr(file.size() - 4) != ".stl")
                io::refuse("dynamicMesh", where + ": surfaceDisplacement reads STL surfaces only so far");
            const utilities::TriSurfaceData surf =
                utilities::readStlSurface(io::readFileContents(sp), sp, "surfaceDisplacement");
            auto sd = std::make_shared<SurfaceDisplacement>();
            const std::vector<double> dv = pd.dict.get<std::vector<double>>("projectDirection");
            const std::vector<double> vv = pd.dict.get<std::vector<double>>("velocity");
            if (dv.size() != 3 || vv.size() != 3)
                throw std::runtime_error(where + ": projectDirection and velocity must be vectors");
            sd->dir = Vec3{static_cast<scalar>(dv[0]), static_cast<scalar>(dv[1]), static_cast<scalar>(dv[2])};
            sd->dir = sd->dir / mag(sd->dir);
            sd->velocity = Vec3{static_cast<scalar>(vv[0]), static_cast<scalar>(vv[1]), static_cast<scalar>(vv[2])};
            sd->surface = std::make_shared<SurfaceProjector>(surf, sd->dir);
            pp.surfaceDisp = sd;
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            if (!v.empty())
                for (std::size_t k = 0; k < pp.value.size(); ++k) pp.value[k] = fromDoubles<T>(v, k);
        } else if (kVector && pp.type == "surfaceSlipDisplacement") {
            const std::string where = path + ": patch " + patches[i].name;
            if (!displacement_ || solidBody_)
                io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement needs displacementLaplacian");
            auto ss = std::make_shared<SurfaceSlip>();
            ss->mode = pd.dict.get<std::string>("projectMode");
            if (ss->mode != "nearest" && ss->mode != "fixedNormal" && ss->mode != "pointNormal")
                throw std::runtime_error(where + ": projectMode " + ss->mode +
                                         " (nearest, pointNormal or fixedNormal)");
            const std::vector<double> dv = pd.dict.get<std::vector<double>>("projectDirection");
            if (dv.size() != 3) throw std::runtime_error(where + ": projectDirection must be a vector");
            ss->dir = Vec3{static_cast<scalar>(dv[0]), static_cast<scalar>(dv[1]), static_cast<scalar>(dv[2])};
            ss->wedgePlane = pd.dict.getOrDefault<int>("wedgePlane", -1);
            ss->frozen.assign(pp.points.size(), 0);
            if (pd.dict.found("frozenPointsZone")) {
                const std::string zn = pd.dict.get<std::string>("frozenPointsZone");
                const std::vector<io::Zone>& zones = c.meshExtras().pointZones;
                auto it = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == zn; });
                if (it == zones.end()) throw std::runtime_error(where + ": frozenPointsZone: no pointZone '" + zn + "'");
                std::vector<char> in(static_cast<std::size_t>(mesh.nPoints()), 0);
                for (label q : it->labels) in[static_cast<std::size_t>(q)] = 1;
                for (std::size_t k = 0; k < pp.points.size(); ++k)
                    ss->frozen[k] = in[static_cast<std::size_t>(pp.points[k])];
            }
            const io::Dictionary& geo = pd.dict.subDict("geometry");
            for (const std::string& key : geo.keys()) {
                const io::Dictionary& gd = geo.subDict(key);
                if (!isTriSurfaceType(gd.get<std::string>("type")))
                    io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement geometry must be triSurfaceMesh");
                const std::string file = gd.getOrDefault<std::string>("file", key);
                const std::string sp = surfaceFilePath(c.dir(), file);
                if (file.size() < 4 || file.substr(file.size() - 4) != ".stl")
                    io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement reads STL surfaces only so far");
                const utilities::TriSurfaceData surf =
                    utilities::readStlSurface(io::readFileContents(sp), sp, "surfaceSlipDisplacement");
                for (const auto& f : surf.faces) {
                    std::array<Vec3, 3> tri;
                    for (int k = 0; k < 3; ++k) {
                        const auto& q = surf.points[static_cast<std::size_t>(f[k])];
                        tri[k] = Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])};
                    }
                    ss->tris.push_back(tri);
                }
            }
            {
                Vec3 lo = mesh.points.empty() ? Vec3{0, 0, 0} : mesh.points[0], hi = lo;
                for (const Vec3& q : mesh.points) {
                    lo = Vec3{std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                    hi = Vec3{std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                }
                projectLen_ = mag(hi - lo);
            }
            ss->patch = static_cast<label>(i);
            pp.surfaceSlip = ss;
            (void)pointData_.patchValues(i, pp.points.size());
        } else if (kVector && (pp.type == "sixDoFRigidBodyDisplacement" ||
                               pp.type == "uncoupledSixDoFRigidBodyDisplacement")) {
            const std::string where = path + ": patch " + patches[i].name;
            if (!displacement_ || solidBody_)
                io::refuse("dynamicMesh", where + ": " + pp.type + " needs displacementLaplacian");
            if (!pd.dict.found("value"))
                io::refuse("dynamicMesh", where + ": " + pp.type + " without a value (v1912 moves the body then)");
            pp.uncoupled = pp.type == "uncoupledSixDoFRigidBodyDisplacement";
            pp.gFromDict = pd.dict.found("g");
            pp.body = std::make_shared<SixDoFMotion>(pd.dict, SixDoFMotion::BodyOnly{}, !pp.uncoupled);
            if (!pp.uncoupled) {
                pp.rhoName = pd.dict.getOrDefault<std::string>("rho", "rho");
                if (pp.rhoName == "rhoInf") pp.rhoInf = pd.dict.get<double>("rhoInf");
            }
            if (pd.dict.found("initialPoints")) {
                pp.initialPoints =
                    fv::readPatchValues<Vec3>(pd.dict, "initialPoints", static_cast<label>(pp.points.size()));
                if (pp.initialPoints.size() == 1 && pp.points.size() != 1)
                    pp.initialPoints.assign(pp.points.size(), pp.initialPoints[0]);
            } else {
                for (label q : pp.points) pp.initialPoints.push_back(mesh.points[static_cast<std::size_t>(q)]);
            }
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            for (std::size_t k = 0; k < pp.value.size() && !v.empty(); ++k) pp.value[k] = fromDoubles<T>(v, k);
        } else if (kVector && pp.type == "uniformInterpolatedDisplacement") {
            const std::string where = path + ": patch " + patches[i].name;
            auto u = std::make_shared<UniformInterpolated>();
            u->field = pd.dict.get<std::string>("field");
            const std::string scheme = pd.dict.get<std::string>("interpolationScheme");
            if (scheme != "linear")
                io::refuse("dynamicMesh", where + ": uniformInterpolatedDisplacement interpolationScheme " + scheme +
                                              " is not supported yet (linear is)");
            // v1912 Time::findTimes: constant (as time 0) first, then the
            // time directories, at construction only.
            const std::string cdir = c.dataDir();
            if (std::filesystem::exists(cdir + "/constant/" + u->field)) {
                u->times.push_back(0);
                u->names.push_back("constant");
            }
            for (const io::TimeDir& td : io::listTimes(cdir)) {
                if (!std::filesystem::exists(cdir + "/" + td.name + "/" + u->field)) continue;
                u->times.push_back(td.value);
                u->names.push_back(td.name);
            }
            if (u->times.empty())
                throw std::runtime_error(where + ": uniformInterpolatedDisplacement found no time with " + u->field);
            pp.interpolated = u;
            case_ = &c;
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            if (!v.empty())
                for (std::size_t k = 0; k < pp.value.size(); ++k) pp.value[k] = fromDoubles<T>(v, k);
        } else if (kVector && pp.type == "fixedNormalSlip") {
            const std::vector<double> n = pd.dict.get<std::vector<double>>("n");
            if (n.size() != 3) throw std::runtime_error(path + ": patch " + patches[i].name + ": n must be a vector");
            pp.normal = Vec3{static_cast<scalar>(n[0]), static_cast<scalar>(n[1]), static_cast<scalar>(n[2])};
        } else if (pp.type == "exprValue") {
            // v1912's Laplacian motion solvers give the cell motion field
            // the point patch's type where it is not a fixedValue kind, and
            // there is no finite-volume exprValue: they stop with "Unknown
            // patchField type exprValue".
            throw std::runtime_error(path + ": patch " + patches[i].name +
                                     ": exprValue cannot drive a Laplacian mesh motion (OpenFOAM v1912 stops too: "
                                     "Unknown patchField type exprValue for the cell motion field); it works with "
                                     "sixDoFRigidBodyMotion and rigidBodyMotion");
        } else if (pp.type == "lumpedPointDisplacement") {
            if (!kVector || !displacement_)
                io::refuse("dynamicMesh", path + ": patch " + patches[i].name +
                                              ": lumpedPointDisplacement (displacementLaplacian is supported)");
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.assign(pp.points.size(), T{});
            for (std::size_t k = 0; k < v.size() / (kVector ? 3 : 1) && k < pp.value.size(); ++k)
                pp.value[k] = fromDoubles<T>(v, k);
        } else if (pp.type != "slip" && pp.type != "zeroGradient") {
            io::refuse("dynamicMesh",
                       path + ": patch " + patches[i].name + ": point condition " + pp.type +
                           " is not supported yet (fixedValue, uniformFixedValue, "
                           "timeVaryingUniformFixedValue, zeroFixedValue, oscillatingDisplacement, "
                           "oscillatingVelocity, angularOscillatingDisplacement, "
                           "angularOscillatingVelocity, waveDisplacement, waveMaker, lumpedPointDisplacement, "
                           "solidBodyMotionDisplacement, surfaceDisplacement, uniformInterpolatedDisplacement, "
                           "surfaceSlipDisplacement, (uncoupled)SixDoFRigidBodyDisplacement, slip, "
                           "fixedNormalSlip and zeroGradient are)");
        }
        // The cell field: cellMotion where the points are fixed; OpenFOAM's
        // fv fixedNormalSlip (constructed without n) acts as slip.
        specs[i].type = pp.fixed() ? "fixedValue" : pp.slipLike() ? "slip" : "zeroGradient";
        // (the finite-volume patch: couples between regions have stitched
        // faces but no poly faces)
        if (pp.fixed()) specs[i].value.assign(static_cast<std::size_t>(ctx.patches()[i].size), T{});
    }
    if constexpr (kVector) {
        std::vector<label> lumped;
        for (std::size_t i = 0; i < pointPatches_.size(); ++i)
            if (pointPatches_[i].type == "lumpedPointDisplacement") lumped.push_back(static_cast<label>(i));
        if (!lumped.empty()) lumped_ = std::make_unique<LumpedPointMovement>(c, mesh, lumped, points0_, std::cerr);
    }
    // The cell field: its values at the start time if written (the solver's
    // initial guess), else zero.
    std::vector<T> cells(static_cast<std::size_t>(ctx.nCells()), T{});
    if (c.hasField(cellName_, startTime)) {
        const io::FieldData cd = c.readField(cellName_, startTime);
        if (cd.nComponents != (kVector ? 3 : 1)) {
            throw std::runtime_error(startTime + "/" + cellName_ + ": expected a " +
                                     (kVector ? "volVectorField" : "volScalarField"));
        }
        const std::vector<double> v = cd.internalValues(cells.size());
        for (std::size_t i = 0; i < cells.size(); ++i) cells[i] = fromDoubles<T>(v, i);
        // The cellMotion patches start from the file's values (OpenFOAM's
        // fixedValue dictionary constructor): until their first update,
        // which v1912 and OpenFOAM 13 make after displacementSBRStress
        // takes grad(cellDisplacement), they are the written ones.
        for (std::size_t i = 0; i < pointPatches_.size() && i < cd.patches.size(); ++i) {
            const auto n = static_cast<std::size_t>(ctx.patches()[i].size);
            if (!pointPatches_[i].fixed() || n == 0 || !cd.patches[i].hasValue) continue;
            const std::vector<double> pv = cd.patchValues(i, n);
            if (pv.size() != n * static_cast<std::size_t>(kVector ? 3 : 1)) continue;
            specs[i].value.resize(n);
            for (std::size_t k = 0; k < n; ++k) specs[i].value[k] = fromDoubles<T>(pv, k);
        }
        // OpenFOAM's fv fixedNormalSlip writes a fixedValue entry (zero) and
        // reads it back on a restart.
        for (const io::PatchFieldData& pd : cd.patches)
            if (pd.type == "fixedNormalSlip") pd.dict.findEntry("fixedValue");
        // A uniformFixedValue cell condition where the points are fixed
        // (OpenFOAM reads the cell field's own conditions when the file
        // exists): its function, not the point values.
        cellUniform_.resize(patches.size());
        for (std::size_t i = 0; i < patches.size() && i < cd.patches.size(); ++i) {
            const io::PatchFieldData& pd = cd.patches[i];
            if (pd.type != "uniformFixedValue" || !pointPatches_[i].fixed()) continue;
            cellUniform_[i] = fv::Function1<T>::New("uniformValue", pd.dict);
            cellUniformDicts_.emplace_back(i, pd.dict);
        }
    }
    cellMotion_ = std::make_unique<fv::VolField<T>>(ctx, cellName_, std::move(cells), specs);
}

template <class T>
std::string LaplacianMotionImpl<T>::description() const {
    if (layeredMode_) {
        std::string d = solverName_ + " (oneSided:";
        for (const LayeredRegion& r : layered_) d += " " + r.zone;
        return d + ")" + twoD_.description();
    }
    std::string d = solverName_ + " (";
    if constexpr (!kVector) d += std::string(kCmptNames[cmpt_]) + ", ";
    if (solidBody_) d += solidBody_->description() + ", ";
    if (lumped_) d += lumped_->description() + ", ";
    return d + "diffusivity " + diffusivity_.description() + ")" + twoD_.description();
}

template <class T>
void LaplacianMotionImpl<T>::buildCoupledPoints(const PolyMesh& mesh) {
    // Each cyclic face's points matched to its partner face's points (the
    // partner's points less the separation are this face's points).
    const Couplings& cp = ctx_.mesh().couplings();
    const MeshGeometry g = computeGeometry(mesh);
    std::vector<label> parent(static_cast<std::size_t>(mesh.nPoints()));
    for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = static_cast<label>(i);
    const auto find = [&](label a) {
        while (parent[a] != a) a = parent[a] = parent[parent[a]];
        return a;
    };
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        const label g0 = cp.patchGhostStart[pi];
        if (g0 < 0) continue;
        if (p.type == "processor" || p.type == "processorCyclic") continue;
        // cyclicAMI: points are not shared across (OpenFOAM's point
        // interpolation does not synchronise them; matched on relativeMotion).
        if (p.type == "cyclicAMI") continue;
        if (p.type != "cyclic") {
            io::refuse("dynamicMesh", "Laplacian mesh motion with " + p.type + " patches (" + p.name +
                                          ") is not supported yet (cyclic, processor and processorCyclic patches are)");
        }
        for (label k = 0; k < p.size; ++k) {
            const auto gi = static_cast<std::size_t>(g0 + k);
            if (cp.ghostTransform[gi] >= 0) {
                io::refuse("dynamicMesh", "Laplacian mesh motion with rotational cyclic patches (" + p.name +
                                              ") is not supported yet");
            }
            const label f = p.start + k;
            const label nb = cp.donorFaces[static_cast<std::size_t>(cp.donorOffsets[gi])];
            const Vec3 sep = g.faceCentres[nb] - g.faceCentres[f];
            const label* v = mesh.face(f);
            const label* w = mesh.face(nb);
            const scalar tol = scalar(1e-3) * std::sqrt(mag(g.faceAreas[f]));
            for (label a = 0; a < mesh.faceSize(f); ++a) {
                label best = -1;
                scalar bestD = 0;
                for (label b = 0; b < mesh.faceSize(nb); ++b) {
                    const scalar d = mag(mesh.points[w[b]] - sep - mesh.points[v[a]]);
                    if (best < 0 || d < bestD) best = w[b], bestD = d;
                }
                if (bestD > tol) {
                    throw std::runtime_error("cyclic patch " + p.name + ": the points of face " + std::to_string(f) +
                                             " do not match its neighbour face's");
                }
                parent[find(v[a])] = find(best);
            }
        }
    }
    coupledGroup_.assign(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<label> rootGroup(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<std::vector<label>> groups;
    for (label q = 0; q < mesh.nPoints(); ++q) {
        const label r = find(q);
        if (rootGroup[r] < 0) {
            rootGroup[r] = static_cast<label>(groups.size());
            groups.emplace_back();
        }
        groups[rootGroup[r]].push_back(q);
    }
    for (std::vector<label>& gr : groups) {
        if (gr.size() < 2) continue;
        const auto id = static_cast<label>(coupledPoints_.size());
        for (label q : gr) coupledGroup_[q] = id;
        coupledPoints_.push_back(std::move(gr));
    }

    // Decomposed runs: the points shared between processes (on processor
    // and processorCyclic patches) and those of the local cyclic groups get
    // one global id per physical point, so that every copy, on any process
    // and on either side of a cyclic, takes the same value. Every process
    // gathers all such points: the same coordinates are the same point
    // (decomposePar copies them exactly), a local cyclic group joins its
    // members, and a processorCyclic face's points join the neighbouring
    // face's points (found at the point plus the separation of the two face
    // centres).
    std::vector<parallel::ProcessorPatch> procs;
    std::vector<char> onProc(static_cast<std::size_t>(mesh.nPoints()), 0);
    if (!cp.patchNeighbProc.empty()) {
        label slot = 0;
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            if (cp.patchNeighbProc[pi] < 0) continue;
            const Patch& p = mesh.patches[pi];
            parallel::ProcessorPatch pp;
            pp.patchi = static_cast<label>(pi);
            pp.neighbProcNo = cp.patchNeighbProc[pi];
            pp.start = p.start;
            pp.size = p.size;
            pp.ghostStart = slot;
            if (!cp.patchProcTag.empty()) pp.tag = cp.patchProcTag[pi];
            slot += pp.size;
            procs.push_back(pp);
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) onProc[v[k]] = 1;
            }
        }
    }
    if (!parallel::any(!procs.empty())) return;
    std::vector<label> localIndex(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<scalar> xyz;
    std::vector<label> local;
    for (label q = 0; q < mesh.nPoints(); ++q) {
        if (!onProc[q] && coupledGroup_[q] < 0) continue;
        localIndex[q] = static_cast<label>(local.size());
        local.push_back(q);
        xyz.insert(xyz.end(), {mesh.points[q].x, mesh.points[q].y, mesh.points[q].z});
    }
    // Links (local index, local index) and targets (local index, x, y, z, tol).
    std::vector<scalar> links;
    for (const std::vector<label>& gr : coupledPoints_) {
        for (std::size_t k = 1; k < gr.size(); ++k) {
            links.push_back(static_cast<scalar>(localIndex[gr[0]]));
            links.push_back(static_cast<scalar>(localIndex[gr[k]]));
        }
    }
    std::vector<scalar> targets;
    {
        std::vector<Vec3> fc;
        for (const auto& pp : procs)
            for (label k = 0; k < pp.size; ++k) fc.push_back(g.faceCentres[pp.start + k]);
        const std::vector<Vec3> nfc = procs.empty() ? std::vector<Vec3>() : parallel::exchangeFaceVectors(procs, fc);
        for (const auto& pp : procs) {
            if (mesh.patches[static_cast<std::size_t>(pp.patchi)].type != "processorCyclic") continue;
            for (label k = 0; k < pp.size; ++k) {
                const label f = pp.start + k;
                const auto gi = static_cast<std::size_t>(cp.patchGhostStart[pp.patchi] + k);
                if (cp.ghostTransform[gi] >= 0) {
                    io::refuse("dynamicMesh", "Laplacian mesh motion with rotational cyclic patches (" +
                                                  mesh.patches[pp.patchi].name + ") is not supported yet");
                }
                const Vec3 sep = nfc[static_cast<std::size_t>(pp.ghostStart + k)] - g.faceCentres[f];
                const scalar tol = scalar(1e-3) * std::sqrt(mag(g.faceAreas[f]));
                const label* v = mesh.face(f);
                for (label a = 0; a < mesh.faceSize(f); ++a) {
                    const Vec3 x = mesh.points[v[a]] + sep;
                    targets.insert(targets.end(), {static_cast<scalar>(localIndex[v[a]]), x.x, x.y, x.z, tol});
                }
            }
        }
    }
    std::vector<int> nPts, nLinks, nTargets;
    const std::vector<scalar> allXyz = parallel::allGatherv(xyz, &nPts);
    const std::vector<scalar> allLinks = parallel::allGatherv(links, &nLinks);
    const std::vector<scalar> allTargets = parallel::allGatherv(targets, &nTargets);
    const auto nAll = static_cast<label>(allXyz.size() / 3);
    std::vector<label> offset(nPts.size() + 1, 0);
    for (std::size_t r = 0; r < nPts.size(); ++r) offset[r + 1] = offset[r] + nPts[r] / 3;
    std::vector<label> gp(static_cast<std::size_t>(nAll));
    for (label i = 0; i < nAll; ++i) gp[i] = i;
    const auto gfind = [&](label a) {
        while (gp[a] != a) a = gp[a] = gp[gp[a]];
        return a;
    };
    const auto join = [&](label a, label b) {
        a = gfind(a), b = gfind(b);
        if (a != b) gp[std::max(a, b)] = std::min(a, b);
    };
    std::map<std::array<scalar, 3>, label> exact;
    for (label i = 0; i < nAll; ++i) {
        const auto [it, fresh] =
            exact.emplace(std::array<scalar, 3>{allXyz[3 * i], allXyz[3 * i + 1], allXyz[3 * i + 2]}, i);
        if (!fresh) join(it->second, i);
    }
    {
        std::size_t at = 0;
        for (std::size_t r = 0; r < nLinks.size(); ++r) {
            for (int k = 0; k < nLinks[r]; k += 2, at += 2) {
                join(offset[r] + static_cast<label>(allLinks[at]), offset[r] + static_cast<label>(allLinks[at + 1]));
            }
        }
    }
    {
        // Points sorted by x for the target search.
        std::vector<label> byX(static_cast<std::size_t>(nAll));
        for (label i = 0; i < nAll; ++i) byX[i] = i;
        std::sort(byX.begin(), byX.end(), [&](label a, label b) { return allXyz[3 * a] < allXyz[3 * b]; });
        std::size_t at = 0;
        for (std::size_t r = 0; r < nTargets.size(); ++r) {
            for (int k = 0; k < nTargets[r]; k += 5, at += 5) {
                const label me = offset[r] + static_cast<label>(allTargets[at]);
                const Vec3 x{allTargets[at + 1], allTargets[at + 2], allTargets[at + 3]};
                const scalar tol = allTargets[at + 4];
                auto lo = std::lower_bound(byX.begin(), byX.end(), x.x - tol,
                                           [&](label a, scalar v) { return allXyz[3 * a] < v; });
                label best = -1;
                scalar bestD = tol;
                for (; lo != byX.end() && allXyz[3 * *lo] <= x.x + tol; ++lo) {
                    const Vec3 y{allXyz[3 * *lo], allXyz[3 * *lo + 1], allXyz[3 * *lo + 2]};
                    const scalar d = mag(y - x);
                    if (d <= bestD) best = *lo, bestD = d;
                }
                if (best < 0) {
                    throw std::runtime_error("processorCyclic patch: a point has no partner across the cyclic");
                }
                join(me, best);
            }
        }
    }
    std::vector<label> id(static_cast<std::size_t>(nAll), -1);
    nProcPoints_ = 0;
    for (label i = 0; i < nAll; ++i) {
        const label r = gfind(i);
        if (id[r] < 0) id[r] = nProcPoints_++;
        id[i] = id[r];
    }
    const label me = offset[static_cast<std::size_t>(parallel::myRank())];
    for (std::size_t i = 0; i < local.size(); ++i) procPoints_.push_back({local[i], id[me + static_cast<label>(i)]});
    // The groups are joined through the global ids.
    coupledPoints_.clear();
}

template <class T>
void LaplacianMotionImpl<T>::projectSurfaceSlip(PointPatch& pp, const PolyMesh& mesh) {
    if constexpr (kVector) {
        const SurfaceSlip& ss = *pp.surfaceSlip;
        const scalar len = projectLen_;
        const bool wedge = ss.wedgePlane >= 0 && ss.wedgePlane < 3;
        const auto cmpt = [](Vec3& v, int c) -> scalar& { return c == 0 ? v.x : c == 1 ? v.y : v.z; };
        // pointNormal: v1912 PrimitivePatch::pointNormals on the current
        // mesh, the normalised sum of the unit normals of the faces around
        // each point.
        std::vector<Vec3> normals;
        if (ss.mode == "pointNormal") {
            std::vector<Vec3> sum(static_cast<std::size_t>(mesh.nPoints()), Vec3{0, 0, 0});
            const Patch& pt = mesh.patches[static_cast<std::size_t>(ss.patch)];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label* v = mesh.face(f);
                const label n = mesh.faceSize(f);
                Vec3 c0{0, 0, 0};
                for (label j = 0; j < n; ++j) c0 += mesh.points[static_cast<std::size_t>(v[j])];
                c0 /= scalar(n);
                Vec3 area{0, 0, 0};
                for (label j = 0; j < n; ++j) {
                    const Vec3& a = mesh.points[static_cast<std::size_t>(v[j])];
                    const Vec3& b = mesh.points[static_cast<std::size_t>(v[(j + 1) % n])];
                    area += cross(b - a, c0 - a);
                }
                const Vec3 un = area / mag(area);
                for (label j = 0; j < n; ++j) sum[static_cast<std::size_t>(v[j])] += un;
            }
            for (label q : pp.points) normals.push_back(sum[static_cast<std::size_t>(q)] / mag(sum[static_cast<std::size_t>(q)]));
        }
        for (std::size_t k = 0; k < pp.points.size(); ++k) {
            const auto q = static_cast<std::size_t>(pp.points[k]);
            Vec3& d = pointValues_[q];
            if (ss.frozen[k]) {
                // v1912: points0 less the current point.
                d = points0_[q] - mesh.points[q];
                continue;
            }
            Vec3 start = points0_[q] + d;
            if (ss.mode == "nearest") {
                scalar best = len * len;
                bool hit = false;
                Vec3 nearest{};
                for (const auto& t : ss.tris) {
                    const Vec3 x = nearestOnTriangle(t, start);
                    const scalar d2 = dot(x - start, x - start);
                    if (d2 < best) best = d2, nearest = x, hit = true;
                }
                if (hit) d = nearest - points0_[q];
                continue;
            }
            // On the surface already (within SMALL): its nearest point.
            {
                bool on = false;
                Vec3 nearest{};
                scalar best = kSmall * kSmall;
                for (const auto& t : ss.tris) {
                    const Vec3 x = nearestOnTriangle(t, start);
                    const scalar d2 = dot(x - start, x - start);
                    if (d2 < best) best = d2, nearest = x, on = true;
                }
                if (on) {
                    d = nearest - points0_[q];
                    continue;
                }
            }
            Vec3 r = ss.mode == "pointNormal" ? len * normals[k] : len * (ss.dir / mag(ss.dir));
            scalar offset = 0;
            if (wedge) {
                offset = cmpt(start, ss.wedgePlane);
                cmpt(start, ss.wedgePlane) = 0;
                cmpt(r, ss.wedgePlane) = 0;
            }
            scalar sr = 0, sl = 0;
            const bool right = segmentHit(ss.tris, start, r, sr);
            const bool left = segmentHit(ss.tris, start, -1 * r, sl);
            if (!right && !left) continue;
            Vec3 hitPoint = right && (!left || sr * sr * dot(r, r) < sl * sl * dot(r, r)) ? start + sr * r : start - sl * r;
            if (wedge) cmpt(hitPoint, ss.wedgePlane) += offset;
            d = hitPoint - points0_[q];
        }
    } else {
        (void)pp;
        (void)mesh;
    }
}

template <class T>
const std::vector<Vec3>& LaplacianMotionImpl<T>::interpolatedValues(UniformInterpolated& u, const std::string& dir,
                                                                    const PolyMesh& mesh) {
    auto it = u.cache.find(dir);
    if (it != u.cache.end()) return it->second;
    const io::Case& c = *case_;
    const auto& patches = c.meshExtras().patches;
    std::vector<label> sizes;
    std::vector<std::vector<label>> pts;
    for (const Patch& p : mesh.patches) {
        pts.push_back(patchPoints(mesh, p));
        sizes.push_back(static_cast<label>(pts.back().size()));
    }
    const std::string path = c.dataDir() + "/" + dir + (c.region().empty() ? "" : "/" + c.region()) + "/" + u.field;
    const io::FieldData fd = io::readField(path, &patches, &sizes, mesh.nPoints(), c.parseOptions());
    if (fd.nComponents != 3) throw std::runtime_error(path + ": expected a pointVectorField");
    const std::vector<double> v = fd.internalValues(static_cast<std::size_t>(mesh.nPoints()));
    std::vector<Vec3> f(static_cast<std::size_t>(mesh.nPoints()));
    for (std::size_t q = 0; q < f.size(); ++q) f[q] = fromDoubles<Vec3>(v, q);
    // correctBoundaryConditions: fixed values overwrite their points, in
    // patch order.
    for (std::size_t j = 0; j < fd.patches.size() && j < pts.size(); ++j) {
        const std::string& ty = fd.patches[j].type;
        if (ty == "fixedValue" || ty == "zeroFixedValue") {
            const std::vector<double> pv = ty == "fixedValue" ? fd.patchValues(j, pts[j].size()) : std::vector<double>{};
            if (ty == "fixedValue" && pv.empty() && !pts[j].empty())
                throw std::runtime_error(path + ": patch " + patches[j].name + ": fixedValue needs a value");
            for (std::size_t k = 0; k < pts[j].size(); ++k)
                f[static_cast<std::size_t>(pts[j][k])] = ty == "fixedValue" ? fromDoubles<Vec3>(pv, k) : Vec3{0, 0, 0};
        } else if (ty != "calculated" && ty != "zeroGradient" && ty != "empty" && ty != "processor" &&
                   ty != "cyclic" && ty != "wedge" && ty != "symmetryPlane" && ty != "symmetry") {
            io::refuse("dynamicMesh", path + ": patch " + patches[j].name + ": " + ty +
                                          " in a uniformInterpolatedDisplacement field (fixedValue, "
                                          "zeroFixedValue, calculated and zeroGradient are supported)");
        }
    }
    return u.cache.emplace(dir, std::move(f)).first->second;
}

template <class T>
void LaplacianMotionImpl<T>::updatePointBoundary(double t, double deltaT, const PolyMesh& mesh, bool exchange,
                                                 functionObjects::Host* host, bool afterSolve) {
    deltaT_ = deltaT;
    if constexpr (kVector) {
        if (lumped_) {
            if (exchange) lumped_->exchange(mesh, host);
            for (PointPatch& pp : pointPatches_)
                if (pp.type == "lumpedPointDisplacement") pp.value = lumped_->displacements(points0_, pp.points);
        }
    }
    for (PointPatch& pp : pointPatches_) {
        if constexpr (kVector) {
            const auto localPoint = [&](std::size_t k) { return mesh.points[static_cast<std::size_t>(pp.points[k])]; };
            const scalar ts = static_cast<scalar>(t);
            if (pp.type == "angularOscillatingDisplacement" || pp.type == "angularOscillatingVelocity") {
                // OpenFOAM v1912 fvMotionSolver: the rotation of p0 - origin
                // (Rodrigues' formula as written there).
                const bool velocity = pp.type == "angularOscillatingVelocity";
                const scalar angle = pp.angle0 + pp.angularAmplitude * std::sin(pp.omega * ts);
                const Vec3 axisHat = pp.axis / mag(pp.axis);
                const scalar c = std::cos(angle), sn = std::sin(angle);
                for (std::size_t k = 0; k < pp.value.size(); ++k) {
                    const Vec3 rel = pp.p0[k] - pp.origin;
                    const Vec3 d = rel * (c - 1) + cross(axisHat, rel * sn) + dot(axisHat, rel) * (1 - c) * axisHat;
                    pp.value[k] = velocity ? (pp.p0[k] + d - localPoint(k)) / static_cast<scalar>(deltaT) : d;
                }
            } else if (pp.type == "oscillatingVelocity") {
                const Vec3 a = pp.amplitude * std::sin(pp.omega * ts);
                for (std::size_t k = 0; k < pp.value.size(); ++k)
                    pp.value[k] = (pp.p0[k] + a - localPoint(k)) / static_cast<scalar>(deltaT);
            } else if (pp.type == "waveDisplacement") {
                for (std::size_t k = 0; k < pp.value.size(); ++k)
                    pp.value[k] = pp.amplitude * std::cos(pp.omega * ts - dot(pp.waveNumber, localPoint(k)));
            }
            if (pp.waveMaker) {
                std::vector<Vec3> pts(pp.points.size());
                for (std::size_t k = 0; k < pts.size(); ++k)
                    pts[k] = mesh.points[static_cast<std::size_t>(pp.points[k])];
                pp.value = pp.waveMaker->displacement(t, pts);
            }
        }
        if constexpr (kVector) {
            // surfaceDisplacement: once per time step, each point moves
            // towards its projection, clipped to deltaT velocity: each
            // component in v1912, the length to |deltaT velocity| in v2412.
            if (pp.surfaceDisp && pp.surfaceDisp->lastTime != t) {
                SurfaceDisplacement& sd = *pp.surfaceDisp;
                sd.lastTime = t;
                const Vec3 cap = sd.velocity * static_cast<scalar>(deltaT_);
                const scalar magCap = mag(cap);
                const bool v2412 = io::v2412Dialect();
                for (std::size_t k = 0; k < pp.points.size(); ++k) {
                    const Vec3 x = mesh.points[static_cast<std::size_t>(pp.points[k])];
                    scalar d = 0;
                    if (!sd.surface->project(x, d)) continue;
                    const Vec3 r = sd.dir * d;
                    if (v2412) {
                        const scalar magR = mag(r);
                        if (magR > scalar(1e-150)) pp.value[k] += (r / magR) * std::min(magR, magCap);
                    } else {
                        pp.value[k] += Vec3{std::clamp(r.x, -cap.x, cap.x), std::clamp(r.y, -cap.y, cap.y),
                                            std::clamp(r.z, -cap.z, cap.z)};
                    }
                }
            }
        }
        if constexpr (kVector) {
            if (pp.interpolated) {
                // v1912 linearInterpolationWeights: the interval [t_i, t_i+1]
                // with t_i < t (kept while t stays inside it); before the
                // first or past the last time, that time's field alone.
                UniformInterpolated& u = *pp.interpolated;
                const auto n = static_cast<label>(u.times.size());
                const bool valid = u.index >= 0 && u.index < n && u.times[static_cast<std::size_t>(u.index)] <= t &&
                                   (u.index == n - 1 || t <= u.times[static_cast<std::size_t>(u.index + 1)]);
                if (!valid) {
                    u.index = -1;
                    for (label j = 0; j < n && u.times[static_cast<std::size_t>(j)] < t; ++j) u.index = j;
                }
                pp.value.resize(pp.points.size());
                if (u.index == -1 || u.index == n - 1) {
                    const std::vector<Vec3>& f = interpolatedValues(u, u.names[static_cast<std::size_t>(std::max<label>(u.index, 0))], mesh);
                    for (std::size_t k = 0; k < pp.points.size(); ++k)
                        pp.value[k] = f[static_cast<std::size_t>(pp.points[k])];
                } else {
                    const auto j = static_cast<std::size_t>(u.index);
                    const double t0 = u.times[j], t1 = u.times[j + 1];
                    const auto w0 = static_cast<scalar>((t1 - t) / (t1 - t0));
                    const scalar w1 = scalar(1) - w0;
                    const std::vector<Vec3>& f0 = interpolatedValues(u, u.names[j], mesh);
                    const std::vector<Vec3>& f1 = interpolatedValues(u, u.names[j + 1], mesh);
                    for (std::size_t k = 0; k < pp.points.size(); ++k) {
                        const auto q = static_cast<std::size_t>(pp.points[k]);
                        pp.value[k] = w0 * f0[q] + w1 * f1[q];
                    }
                }
            }
        }
        if constexpr (kVector) {
            if (pp.body && !afterSolve) {
                // v1912: once per solve (updateCoeffs), a new time step
                // starting from the step's state; the fluid force from the
                // fields at the start of the step, about the current centre
                // of rotation.
                const bool firstIter = pp.bodyTime != t;
                pp.bodyTime = t;
                Vec3 F{0, 0, 0}, M{0, 0, 0};
                if (!pp.uncoupled) {
                    if (!services_ || !services_->patchForce)
                        throw std::runtime_error(pp.type + ": this solver gives no patch forces");
                    services_->patchForce(patchIndex(pp), pp.rhoName, pp.rhoInf, pp.body->momentPoint(), F, M);
                }
                // ESI v2006 and later (sixDoFRigidBodyDisplacement) look g up
                // in the database when the condition does not give it
                // (v1912: only the condition's own g).
                if (io::esiSince(2006) && !pp.uncoupled && services_ && services_->gravity && !pp.gFromDict)
                    pp.body->setGravity(*services_->gravity);
                pp.body->solveBody(deltaT, F, M, firstIter);
                for (std::size_t k = 0; k < pp.points.size(); ++k)
                    pp.value[k] = pp.body->transformInitial(pp.initialPoints[k]) - pp.initialPoints[k];
            }
        }
        if (pp.uniformValue) std::fill(pp.value.begin(), pp.value.end(), pp.uniformValue->value(t));
        if (pp.coded) evaluateCoded(pp, mesh, t, deltaT);
        if (pp.type == "oscillatingDisplacement")
            std::fill(pp.value.begin(), pp.value.end(), pp.amplitude * std::sin(pp.omega * static_cast<scalar>(t)));
        if constexpr (kVector) {
            if (pp.sbmf) {
                const fv::RigidTransform tr = pp.sbmf->transformation(t);
                for (std::size_t k = 0; k < pp.points.size(); ++k) {
                    const Vec3& x0 = points0_[static_cast<std::size_t>(pp.points[k])];
                    pp.value[k] = tr.apply(x0) - x0;
                }
            }
        }
        if constexpr (kVector) {
            if (pp.surfaceSlip && afterSolve) projectSurfaceSlip(pp, mesh);
        }
        if (!pp.fixed()) continue;
        for (std::size_t k = 0; k < pp.points.size(); ++k)
            pointValues_[static_cast<std::size_t>(pp.points[k])] = pp.value[k];
    }
}

template <class T>
void LaplacianMotionImpl<T>::shareWallDist() {
    if (io::foundationDialect() || io::foundationLegacy()) return;
    const Diffusivity* d = &diffusivity_;
    while (d && d->type != "inverseDistance") d = d->base.get();
    if (!d) return;
    const FvMesh* m = diffFv_ ? diffFv_ : &ctx_.mesh();
    models::setMotionWallDistPatches(m, this, &d->patches);
    if (std::find(wallDistMeshes_.begin(), wallDistMeshes_.end(), m) == wallDistMeshes_.end())
        wallDistMeshes_.push_back(m);
}

template <class T>
const PolyMesh& LaplacianMotionImpl<T>::waveMesh(const Diffusivity& d, const PolyMesh& mesh) const {
    WaveMesh& w = waveMesh_;
    const std::uint64_t topology = ctx_.mesh().topologyVersion();
    const bool same =
        w.d == &d && w.topology == topology && w.mesh.nCells == mesh.nCells && w.mesh.owner == mesh.owner &&
        w.mesh.neighbour == mesh.neighbour && w.mesh.faceOffsets == mesh.faceOffsets &&
        w.mesh.faceVertices == mesh.faceVertices && w.mesh.patches.size() == mesh.patches.size() &&
        std::equal(
            mesh.patches.begin(), mesh.patches.end(), w.mesh.patches.begin(),
            [](const Patch& a, const Patch& b) { return a.name == b.name && a.start == b.start && a.size == b.size; });
    if (same) {
        w.mesh.points = mesh.points;
        return w.mesh;
    }
    w.mesh = mesh;
    for (Patch& p : w.mesh.patches) {
        const bool sel = std::find(d.patches.begin(), d.patches.end(), p.name) != d.patches.end();
        if (sel)
            p.type = "wall";
        else if (p.type == "wall")
            p.type = "patch";
    }
    w.d = &d;
    w.topology = topology;
    return w.mesh;
}

template <class T>
std::vector<scalar> LaplacianMotionImpl<T>::diffusivityValues(const Diffusivity& d, const PolyMesh& meshIn,
                                                              const MeshGeometry& pg) const {
    PolyMesh coupledCopy;
    if (diffFv_) {
        coupledCopy = meshIn;
        coupledCopy.patches = diffPatches_;
    }
    const PolyMesh& mesh = diffFv_ ? coupledCopy : meshIn;
    const label nIn = mesh.nInternalFaces();
    const auto nF = static_cast<std::size_t>(mesh.nFaces());
    std::vector<scalar> v(nF, scalar(1));
    // Linear interpolation of a cell value to the internal faces.
    const auto interpolate = [&](const std::vector<scalar>& cell, label f) {
        const label o = mesh.owner[f], n = mesh.neighbour[f];
        const Vec3 Sf = pg.faceAreas[f];
        const scalar dO = std::abs(dot(Sf, pg.faceCentres[f] - pg.cellCentres[o]));
        const scalar dN = std::abs(dot(Sf, pg.cellCentres[n] - pg.faceCentres[f]));
        const scalar w = dN / (dO + dN);
        return w * cell[o] + (1 - w) * cell[n];
    };
    // Linear interpolation to the coupled faces (cyclic: the cell across;
    // processor: the neighbouring process's cell), with the patch weights.
    // Calls every process (processor exchange). Returns false if there are
    // none.
    const Couplings& cp = diffFv_ ? diffFv_->couplings() : ctx_.mesh().couplings();
    const auto interpolateCoupled = [&](const std::vector<scalar>& cell, std::vector<scalar>& out) {
        std::vector<parallel::ProcessorPatch> procs;
        if (!cp.patchNeighbProc.empty()) {
            label slot = 0;
            for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                if (cp.patchNeighbProc[pi] < 0) continue;
                parallel::ProcessorPatch pp;
                pp.patchi = static_cast<label>(pi);
                pp.neighbProcNo = cp.patchNeighbProc[pi];
                pp.start = mesh.patches[pi].start;
                pp.size = mesh.patches[pi].size;
                pp.ghostStart = slot;
                if (!cp.patchProcTag.empty()) pp.tag = cp.patchProcTag[pi];
                slot += pp.size;
                procs.push_back(pp);
            }
        }
        std::vector<Vec3> send;
        for (const auto& pp : procs)
            for (label k = 0; k < pp.size; ++k) send.push_back(Vec3{cell[mesh.owner[pp.start + k]], 0, 0});
        const std::vector<Vec3> recv = procs.empty() ? std::vector<Vec3>() : parallel::exchangeFaceVectors(procs, send);
        std::vector<label> procSlot(mesh.patches.size(), -1);
        for (const auto& pp : procs) procSlot[static_cast<std::size_t>(pp.patchi)] = pp.ghostStart;
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            const label g0 = pi < cp.patchGhostStart.size() ? cp.patchGhostStart[pi] : -1;
            if (g0 < 0) continue;
            const Patch& p = mesh.patches[pi];
            for (label k = 0; k < p.size; ++k) {
                const auto gi = static_cast<std::size_t>(g0 + k);
                const scalar w = cp.weight[gi];
                scalar nb;
                if (procSlot[pi] >= 0) {
                    nb = recv[static_cast<std::size_t>(procSlot[pi] + k)].x;
                } else {
                    if (p.type != "cyclicAMI" && cp.donorOffsets[gi + 1] - cp.donorOffsets[gi] != 1) {
                        io::refuse("dynamicMesh", "the " + d.type + " motion diffusivity with patch " + p.name + " (" +
                                                      p.type + ") is not supported yet");
                    }
                    if (p.type == "cyclicAMI") {
                        // The AMI-weighted sum of the donor cells.
                        nb = 0;
                        for (label j = cp.donorOffsets[gi]; j < cp.donorOffsets[gi + 1]; ++j)
                            nb += cp.donorWeights[static_cast<std::size_t>(j)] *
                                  cell[cp.donorCells[static_cast<std::size_t>(j)]];
                    } else {
                        nb = cell[cp.donorCells[static_cast<std::size_t>(cp.donorOffsets[gi])]];
                    }
                }
                out[static_cast<std::size_t>(p.start + k)] = w * cell[mesh.owner[p.start + k]] + (1 - w) * nb;
            }
        }
    };
    if (d.type == "inverseDistance") {
        // 1/distance to the listed patches: the meshWave distance with
        // exact near-wall values (cells and boundary faces; the listed
        // patches' faces get SMALL), interpolated linearly to the internal
        // faces.
        const PolyMesh& m = waveMesh(d, mesh);
        // OpenFOAM 13 (fvPatchDistWave::calculate) takes the wave's cell
        // distances without the near-wall correction, and the boundary faces
        // their owner cell's (zeroGradient y).
        // OpenFOAM v2412 (patchDistMethod::patchTypes) keeps the wave's face
        // distances on the listed patches only (fixedValue); the other
        // patches' y is zeroGradient, so their faces take the owner cell's
        // (corrected) distance.
        // OpenFOAM v2606 (inverseDistanceDiffusivity::correct) puts the
        // wave's cell distances in a field that is zeroGradient on every
        // patch: all boundary faces take their owner cell's distance.
        const bool of13 = io::foundationDialect();
        // (meshWave corrects the distance's boundary values from v2306)
        const bool v2412 = io::v2412Dialect() || (!of13 && io::esiSince(2306));
        const bool v2606 = !of13 && io::esiVersion() >= 2606;
        std::vector<char> listed(static_cast<std::size_t>(nF) - static_cast<std::size_t>(nIn), 0);
        for (const Patch& p : mesh.patches)
            if (std::find(d.patches.begin(), d.patches.end(), p.name) != d.patches.end())
                for (label f = p.start; f < p.start + p.size; ++f) listed[static_cast<std::size_t>(f - nIn)] = 1;
        // v1912/v2412: the mesh's wallDist object, which this diffusivity
        // makes (fvSchemes patchDist: correctWalls, updateInterval); between
        // its updates the old distance stays (interpolated with the current
        // weights).
        const io::Dictionary* pd = !of13 && waveSchemes_ ? waveSchemes_->dict().findDict("patchDist") : nullptr;
        const bool correctWalls = !of13 && (!pd || pd->getOrDefault<bool>("correctWalls", true));
        if (pd) {
            const std::string method = pd->getOrDefault<std::string>("method", "meshWave");
            if (method != "meshWave")
                io::refuse("dynamicMesh", "fvSchemes patchDist method " + method +
                                              " for the inverseDistance diffusivity (only meshWave is supported)");
            (void)pd->getOrDefault<bool>("nRequired", false);
        }
        const std::uint64_t topology = ctx_.mesh().topologyVersion();
        if (of13 || waveDue_ || waveYTopology_ != topology || waveYCells_ != mesh.nCells) {
            waveY_ = models::meshWaveWallDistance(m, pg, correctWalls, cp.empty() ? nullptr : &cp);
            waveYTopology_ = topology;
            waveYCells_ = mesh.nCells;
        }
        const models::WallDistance& y = waveY_;
        std::vector<scalar> yf(nF);
        for (label f = 0; f < mesh.nFaces(); ++f)
            yf[f] = f < nIn                                                                  ? interpolate(y.cells, f)
                    : of13 || v2606 || (v2412 && !listed[static_cast<std::size_t>(f - nIn)]) ? y.cells[mesh.owner[f]]
                                                                                             : y.boundary[f - nIn];
        interpolateCoupled(y.cells, yf);
        for (std::size_t f = 0; f < nF; ++f) v[f] = scalar(1) / yf[f];
    } else if (d.type == "inverseFaceDistance") {
        // 1/distance to the listed patches from the face centres, by the
        // FaceCellWave from the listed patches' face centres (no wall
        // correction): the wave's own face distance, except on the listed
        // patches' faces, which take their owner cell's (OpenFOAM v1912).
        const PolyMesh& m = waveMesh(d, mesh);
        const models::WallDistance y = models::meshWaveWallDistance(m, pg, false, cp.empty() ? nullptr : &cp);
        for (std::size_t f = 0; f < nF; ++f) v[f] = scalar(1) / y.faces[f];
        for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
            const Patch& p = m.patches[pi];
            if (std::find(d.patches.begin(), d.patches.end(), p.name) == d.patches.end()) continue;
            for (label f = p.start; f < p.start + p.size; ++f) v[f] = scalar(1) / y.cells[mesh.owner[f]];
        }
    } else if (d.type == "inversePointDistance") {
        // 1/(the mean over the face's points of their distance to the listed
        // patches' points, by the point-edge wave); the listed patches' own
        // faces take the mean over their owner cell's points (OpenFOAM v1912).
        if (!cp.empty()) {
            io::refuse("dynamicMesh",
                       "the inversePointDistance motion diffusivity on meshes with coupled patches "
                       "(cyclic, processor) is not supported yet");
        }
        const std::vector<scalar> pd = pointEdgeWaveDistance(mesh, d.patches);
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* fv = mesh.face(f);
            scalar sum = 0;
            for (label k = 0; k < mesh.faceSize(f); ++k) sum += pd[fv[k]];
            v[f] = scalar(mesh.faceSize(f)) / sum;
        }
        std::vector<std::vector<label>> cellPts;
        for (const Patch& p : mesh.patches) {
            if (std::find(d.patches.begin(), d.patches.end(), p.name) == d.patches.end()) continue;
            if (cellPts.empty()) {
                cellPts.resize(static_cast<std::size_t>(mesh.nCells));
                for (label f = 0; f < mesh.nFaces(); ++f) {
                    const label* fv = mesh.face(f);
                    for (label c : {mesh.owner[f], f < nIn ? mesh.neighbour[f] : label(-1)}) {
                        if (c < 0) continue;
                        for (label k = 0; k < mesh.faceSize(f); ++k) cellPts[c].push_back(fv[k]);
                    }
                }
                for (auto& cpts : cellPts) {
                    std::sort(cpts.begin(), cpts.end());
                    cpts.erase(std::unique(cpts.begin(), cpts.end()), cpts.end());
                }
            }
            for (label f = p.start; f < p.start + p.size; ++f) {
                const auto& cpts = cellPts[mesh.owner[f]];
                scalar sum = 0;
                for (label q : cpts) sum += pd[q];
                v[f] = scalar(cpts.size()) / sum;
            }
        }
    } else if (d.type == "inverseVolume") {
        // 1/(cell volume), linearly interpolated; boundary faces take the
        // adjacent cell's.
        std::vector<scalar> iv(pg.cellVolumes.size());
        for (std::size_t c = 0; c < iv.size(); ++c) iv[c] = pg.cellVolumes[c];
        std::vector<scalar> vf(nF);
        for (label f = 0; f < mesh.nFaces(); ++f) vf[f] = f < nIn ? interpolate(iv, f) : iv[mesh.owner[f]];
        // Coupled faces: interpolated with the cell across.
        interpolateCoupled(iv, vf);
        for (std::size_t f = 0; f < nF; ++f) v[f] = scalar(1) / vf[f];
    } else if (d.type == "directional") {
        const Vec3 dir = d.direction;
        for (std::size_t f = 0; f < nF; ++f) {
            const Vec3 n = pg.faceAreas[f] / mag(pg.faceAreas[f]);
            v[f] = dot(n, Vec3{dir.x * n.x, dir.y * n.y, dir.z * n.z});
        }
    } else if (d.type == "motionDirectional") {
        // D = dy (1 1 1) + (dx - dy) U/(|U| + SMALL) per cell from the cell
        // motion velocity of the last solve, zero-gradient at the boundary,
        // interpolated linearly; gamma = n.(D o n) (OpenFOAM v1912).
        if constexpr (kVector) {
            const std::vector<T> U = cellMotion_->internal().toHost();
            std::vector<Vec3> D(U.size());
            const scalar dx = d.direction.x, dy = d.direction.y;
            for (std::size_t c = 0; c < U.size(); ++c)
                D[c] = Vec3{dy, dy, dy} + ((dx - dy) / (mag(U[c]) + kSmall)) * U[c];
            for (label f = 0; f < mesh.nFaces(); ++f) {
                Vec3 Df = D[mesh.owner[f]];
                if (f < nIn) {
                    const label o = mesh.owner[f], n = mesh.neighbour[f];
                    const Vec3 Sf = pg.faceAreas[f];
                    const scalar dO = std::abs(dot(Sf, pg.faceCentres[f] - pg.cellCentres[o]));
                    const scalar dN = std::abs(dot(Sf, pg.cellCentres[n] - pg.faceCentres[f]));
                    const scalar w = dN / (dO + dN);
                    Df = w * D[o] + (1 - w) * D[n];
                }
                const Vec3 n = pg.faceAreas[f] / mag(pg.faceAreas[f]);
                v[f] = dot(n, Vec3{Df.x * n.x, Df.y * n.y, Df.z * n.z});
            }
            if (!cp.empty()) {
                io::refuse("dynamicMesh",
                           "the motionDirectional motion diffusivity on meshes with coupled patches "
                           "(cyclic, processor) is not supported yet");
            }
        }
    } else if (d.type == "file") {
        v = *d.values;
    } else if (d.type == "quadratic") {
        v = diffusivityValues(*d.base, mesh, pg);
        for (scalar& x : v) x = x * x;
    } else if (d.type == "exponential") {
        v = diffusivityValues(*d.base, mesh, pg);
        for (scalar& x : v) x = static_cast<scalar>(std::exp(-d.alpha / static_cast<double>(x)));
    }
    return v;
}

template <class T>
fv::FvMatrix<T> LaplacianMotionImpl<T>::sbrStressEquation(const fv::surfaceScalarField& gamma, const PolyMesh& pm,
                                                          const MeshGeometry& pg, const fv::FvSchemes& schemes) const {
    if constexpr (!kVector) {
        (void)gamma;
        (void)pm;
        (void)pg;
        (void)schemes;
        throw std::logic_error("displacementSBRStress: vector displacement only");
    } else {
        const std::vector<scalar> g = gamma.toHost();
        fv::surfaceScalarField gamma2(ctx_, "diffusivity", scalar(1));
        {
            std::vector<scalar> g2(g.size());
            for (std::size_t f = 0; f < g.size(); ++f) g2[f] = 2 * g[f];
            gamma2.values().assign(g2);
        }
        fv::FvMatrix<T> eqn =
            fv::fvm::laplacian(gamma2, *cellMotion_, schemes.laplacian("laplacian(diffusivity," + schemeField_ + ")"),
                               schemes.grad("grad(" + cellName_ + ")"));
        // Linear interpolation of the gradient to the faces (the boundary
        // faces take its boundary values).
        const std::vector<Tensor>& Gc = sbrGradCells_;
        const std::vector<Tensor>& Gb = sbrGradBoundary_;
        const std::vector<label>& pf = ctx_.mesh().polyFaces();
        const label nFvIn = ctx_.nInternalFaces();
        std::vector<Vec3> flux(g.size());
        for (std::size_t f = 0; f < g.size(); ++f) {
            const auto q = static_cast<std::size_t>(pf[f]);
            const Vec3 Sf = pg.faceAreas[q];
            Tensor Gf;
            if (static_cast<label>(f) < nFvIn) {
                const label o = pm.owner[q], n = pm.neighbour[q];
                const scalar dO = std::abs(dot(Sf, pg.faceCentres[q] - pg.cellCentres[o]));
                const scalar dN = std::abs(dot(Sf, pg.cellCentres[n] - pg.faceCentres[q]));
                const scalar w = dN / (dO + dN);
                Gf = w * Gc[o] + (1 - w) * Gc[n];
            } else {
                Gf = Gb[f - static_cast<std::size_t>(nFvIn)];
            }
            flux[f] = g[f] * (dot(Sf, transpose(Gf) - Gf) - tr(Gf) * Sf);
        }
        fv::surfaceVectorField F(ctx_, "sbrFlux");
        F.values().assign(flux);
        std::vector<Vec3> div = fv::fvc::surfaceIntegrate(F).toHost();
        for (std::size_t c = 0; c < div.size(); ++c) div[c] = div[c] / pg.cellVolumes[c];
        Array<Vec3> su(div.size());
        su.assign(div);
        eqn.addSource(su, -1);
        return eqn;
    }
}

template <class T>
void LaplacianMotionImpl<T>::correctDiffusivity(fv::surfaceScalarField& gamma, const PolyMesh& mesh,
                                                const MeshGeometry& pg) const {
    const std::vector<scalar> pv = diffusivityValues(diffusivity_, mesh, pg);
    const std::vector<label>& pf = ctx_.mesh().polyFaces();
    std::vector<scalar> v(static_cast<std::size_t>(ctx_.nFaces()));
    for (std::size_t f = 0; f < v.size(); ++f) v[f] = pv[static_cast<std::size_t>(pf[f])];
    gamma.values().assign(v);
}

template <class T>
void LaplacianMotionImpl<T>::interpolateToPoints(const PolyMesh& mesh, const MeshGeometry& g) {
    if (interpolateToPointsDevice(mesh)) return;
    // The cell field's boundary values are in FvMesh face numbering.
    std::vector<label> fvFace(static_cast<std::size_t>(mesh.nFaces()), -1);
    {
        const std::vector<label>& pf = ctx_.mesh().polyFaces();
        for (std::size_t f = 0; f < pf.size(); ++f) fvFace[static_cast<std::size_t>(pf[f])] = static_cast<label>(f);
    }
    const label nIn = mesh.nInternalFaces();
    const label nFvIn = ctx_.nInternalFaces();
    const std::vector<T> cells = cellMotion_->internal().toHost();
    const std::vector<T> bnd = cellMotion_->boundary().toHost();
    const label nP = mesh.nPoints();
    std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
    // Boundary points: faces of the patches with values (not empty, not
    // coupled). Coupled points take part on every side.
    const auto skipPatch = [&](std::size_t i) {
        return mesh.patches[i].type == "empty" || ctx_.coupledPatch(static_cast<label>(i));
    };
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        if (skipPatch(i)) continue;
        const Patch& p = mesh.patches[i];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) onBoundary[v[k]] = 1;
        }
    }
    for (const std::vector<label>& gr : coupledPoints_) {
        char any = 0;
        for (label q : gr) any |= onBoundary[q];
        for (label q : gr) onBoundary[q] = any;
    }
    if (nProcPoints_ > 0) {
        std::vector<scalar> b(static_cast<std::size_t>(nProcPoints_), scalar(0));
        for (const auto& [q, id] : procPoints_) b[id] = onBoundary[q];
        parallel::max(b.data(), nProcPoints_);
        for (const auto& [q, id] : procPoints_) onBoundary[q] = b[id] > 0;
    }
    std::vector<std::vector<std::pair<scalar, T>>> terms(static_cast<std::size_t>(nP));
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        if (skipPatch(i)) continue;
        const Patch& p = mesh.patches[i];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const label pi = v[k];
                terms[pi].push_back({scalar(1) / mag(mesh.points[pi] - g.faceCentres[f]), bnd[fvFace[f] - nFvIn]});
            }
        }
    }
    // Internal points: the point's cells.
    {
        std::vector<std::vector<label>> pointCells(static_cast<std::size_t>(nP));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const label pi = v[k];
                if (onBoundary[pi]) continue;
                pointCells[pi].push_back(mesh.owner[f]);
                if (f < nIn) pointCells[pi].push_back(mesh.neighbour[f]);
            }
        }
        for (label pi = 0; pi < nP; ++pi) {
            auto& pc = pointCells[pi];
            if (pc.empty()) continue;
            std::sort(pc.begin(), pc.end());
            pc.erase(std::unique(pc.begin(), pc.end()), pc.end());
            for (label cc : pc) terms[pi].push_back({scalar(1) / mag(mesh.points[pi] - g.cellCentres[cc]), cells[cc]});
        }
    }
    // A coupled point gathers the terms of every copy (each copy's own
    // distances), so the copies get the same value.
    for (const std::vector<label>& gr : coupledPoints_) {
        std::vector<std::pair<scalar, T>> all;
        for (label q : gr) all.insert(all.end(), terms[q].begin(), terms[q].end());
        for (label q : gr) terms[q] = all;
    }
    for (label pi = 0; pi < nP; ++pi) {
        const auto& t = terms[pi];
        if (t.empty()) continue;
        scalar s = 0;
        for (const auto& e : t) s += e.first;
        T v{};
        for (const auto& e : t) v = v + (e.first / s) * e.second;
        pointValues_[pi] = v;
    }
    // Processor points: the weights and weighted values summed over the
    // processes that hold the point.
    if (nProcPoints_ > 0) {
        constexpr int nc = kVector ? 3 : 1;
        std::vector<scalar> b(static_cast<std::size_t>(nProcPoints_) * (nc + 1), scalar(0));
        for (const auto& [q, id] : procPoints_) {
            scalar* r = &b[static_cast<std::size_t>(id) * (nc + 1)];
            for (const auto& e : terms[q]) {
                r[0] += e.first;
                if constexpr (kVector) {
                    r[1] += e.first * e.second.x;
                    r[2] += e.first * e.second.y;
                    r[3] += e.first * e.second.z;
                } else {
                    r[1] += e.first * e.second;
                }
            }
        }
        parallel::sum(b.data(), static_cast<int>(b.size()));
        for (const auto& [q, id] : procPoints_) {
            const scalar* r = &b[static_cast<std::size_t>(id) * (nc + 1)];
            if (r[0] <= 0) continue;
            if constexpr (kVector) {
                pointValues_[q] = Vec3{r[1] / r[0], r[2] / r[0], r[3] / r[0]};
            } else {
                pointValues_[q] = r[1] / r[0];
            }
        }
    }
}

template <class T>
bool LaplacianMotionImpl<T>::hostInterpolationOnly() {
    // VELA_MOTION_HOST_INTERPOLATION=1: the host loops (the reference).
    static const bool hostOnly = [] {
        const char* e = std::getenv("VELA_MOTION_HOST_INTERPOLATION");
        return e && *e && std::string(e) != "0";
    }();
    return hostOnly;
}

template <class T>
const DeviceGeometry* LaplacianMotionImpl<T>::deviceGeometryAt(const PolyMesh& mesh) const {
    if (hostInterpolationOnly()) return nullptr;
    const FvMesh& fm = ctx_.mesh();
    const DeviceGeometry* dg = fm.deviceGeometry();
    // Coupled faces and non-conformal stitches change the host geometry.
    if (!dg || fm.nGhosts() > 0 || fm.stitchResult() || !dg->matches(mesh) || !dg->computedAt(mesh.points))
        return nullptr;
    return dg;
}

template <class T>
bool LaplacianMotionImpl<T>::interpolateToPointsDevice(const PolyMesh& mesh) {
    // The host loop below is the reference (VELA_MOTION_HOST_INTERPOLATION=1);
    // coupled and processor points gather their copies' terms there.
    if (hostInterpolationOnly() || !coupledPoints_.empty() || nProcPoints_ > 0) return false;
    const FvMesh& fm = ctx_.mesh();
    const label nP = mesh.nPoints();
    if (stencil_.topology != fm.topologyVersion() || stencil_.nPoints != nP) {
        // The terms of the host loop, in its order: the boundary faces of
        // the patches with values (patch, face and face-point order), then
        // the point's cells in ascending order.
        std::vector<label> fvFace(static_cast<std::size_t>(mesh.nFaces()), -1);
        {
            const std::vector<label>& pf = fm.polyFaces();
            for (std::size_t f = 0; f < pf.size(); ++f) fvFace[static_cast<std::size_t>(pf[f])] = static_cast<label>(f);
        }
        const label nIn = mesh.nInternalFaces();
        const auto skipPatch = [&](std::size_t i) {
            return mesh.patches[i].type == "empty" || ctx_.coupledPatch(static_cast<label>(i));
        };
        std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
        std::vector<label> count(static_cast<std::size_t>(nP) + 1, 0);
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            if (skipPatch(i)) continue;
            const Patch& p = mesh.patches[i];
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    onBoundary[v[k]] = 1;
                    ++count[static_cast<std::size_t>(v[k]) + 1];
                }
            }
        }
        // Internal points: their cells, sorted and unique.
        std::vector<label> pcOff(static_cast<std::size_t>(nP) + 1, 0);
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (!onBoundary[v[k]]) pcOff[static_cast<std::size_t>(v[k]) + 1] += f < nIn ? 2 : 1;
        }
        for (label q = 0; q < nP; ++q) pcOff[q + 1] += pcOff[q];
        std::vector<label> pc(static_cast<std::size_t>(pcOff[nP]));
        {
            std::vector<label> at(pcOff.begin(), pcOff.end() - 1);
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const label q = v[k];
                    if (onBoundary[q]) continue;
                    pc[at[q]++] = mesh.owner[f];
                    if (f < nIn) pc[at[q]++] = mesh.neighbour[f];
                }
            }
        }
        std::vector<label> nCellsOf(static_cast<std::size_t>(nP), 0);
        for (label q = 0; q < nP; ++q) {
            auto b = pc.begin() + pcOff[q], e = pc.begin() + pcOff[q + 1];
            std::sort(b, e);
            nCellsOf[q] = static_cast<label>(std::unique(b, e) - b);
            count[static_cast<std::size_t>(q) + 1] += nCellsOf[q];
        }
        for (label q = 0; q < nP; ++q) count[q + 1] += count[q];
        std::vector<label> src(static_cast<std::size_t>(count[nP]));
        std::vector<label> at(count.begin(), count.end() - 1);
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            if (skipPatch(i)) continue;
            const Patch& p = mesh.patches[i];
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) src[at[v[k]]++] = -fvFace[f] - 1;
            }
        }
        stencil_.has.assign(static_cast<std::size_t>(nP), 0);
        for (label q = 0; q < nP; ++q) {
            for (label j = 0; j < nCellsOf[q]; ++j) src[at[q]++] = pc[pcOff[q] + j];
            stencil_.has[q] = count[q + 1] > count[q];
        }
        stencil_.off.assign(count);
        stencil_.src.assign(src);
        stencil_.topology = fm.topologyVersion();
        stencil_.nPoints = nP;
        pointOut_.resize(nP);
    }
    const DeviceGeometry* dg = deviceGeometryAt(mesh);
    if (!dg) pointsDevice_.assign(mesh.points);
    const FvMeshView mv = fm.view();
    inverseDistancePointValues<T>(dg ? dg->points().data() : pointsDevice_.data(), mv.Cf, mv.C, stencil_.off.data(),
                                  stencil_.src.data(), ctx_.nInternalFaces(), cellMotion_->internal().data(),
                                  cellMotion_->boundary().data(), nP, pointOut_.data());
    const std::vector<T> out = pointOut_.toHost();
    for (label q = 0; q < nP; ++q)
        if (stencil_.has[q]) pointValues_[q] = out[q];
    return true;
}

template <class T>
void LaplacianMotionImpl<T>::constrainPoints(const PolyMesh& mesh, const MeshGeometry& g) {
    if constexpr (kVector) {
        // The point normals of a patch (sum of its unit face normals).
        const auto pointNormals = [&](const Patch& p) {
            std::vector<Vec3> pn(static_cast<std::size_t>(mesh.nPoints()), Vec3{});
            for (label f = p.start; f < p.start + p.size; ++f) {
                const scalar a = mag(g.faceAreas[f]);
                if (a <= 0) continue;  // degenerate (wedge axis) faces
                const Vec3 n = g.faceAreas[f] / a;
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) pn[v[k]] = pn[v[k]] + n;
            }
            return pn;
        };
        // The fixed-value and slip conditions in patch order, as OpenFOAM
        // evaluates them: on a point shared by two such patches the later
        // patch wins (a slip wall projects the value it finds, a fixed
        // value overwrites it).
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const PointPatch& pp = pointPatches_[i];
            if (p.size == 0 || isConstraintType(p.type)) continue;
            if (pp.fixed()) {
                for (std::size_t k = 0; k < pp.points.size(); ++k)
                    pointValues_[static_cast<std::size_t>(pp.points[k])] = pp.value[k];
            } else if (pp.type == "fixedNormalSlip") {
                // transform(I - n n, v)
                const Vec3 n = pp.normal;
                const Tensor P{1 - n.x * n.x, -n.x * n.y, -n.x * n.z, -n.y * n.x,   1 - n.y * n.y,
                               -n.y * n.z,    -n.z * n.x, -n.z * n.y, 1 - n.z * n.z};
                for (label q : pp.points) {
                    Vec3& v = pointValues_[static_cast<std::size_t>(q)];
                    v = dot(P, v);
                }
            } else if (pp.type == "slip") {
                const std::vector<Vec3> pn = pointNormals(p);
                for (label q : pp.points) {
                    const Vec3 n = pn[static_cast<std::size_t>(q)];
                    if (mag(n) <= 0) continue;
                    const Vec3 u = unit(n);
                    Vec3& v = pointValues_[static_cast<std::size_t>(q)];
                    v = v - u * dot(u, v);
                }
            }
        }
        // Decomposed runs: OpenFOAM's pointConstraints::constrain then syncs
        // the points shared between processes, each copy taking the value of
        // largest magnitude (maxMagSqrEqOp), so a fixed value on one process
        // does not hold against a larger value from another (a point on a
        // fixedValue patch on one side and a zeroGradient patch on the other).
        // Ties keep the lowest process's value.
        syncProcessorPointsMaxMag();
        // Constraint patches then constrain their points to the patch plane
        // (wedge, symmetryPlane: the patch's mean normal; symmetry and empty:
        // the plane normal to the point normal, as an empty patch usually
        // holds both the front and the back planes), to every point of the
        // patch, fixed ones included.
        std::vector<PointConstraint> pc(static_cast<std::size_t>(mesh.nPoints()));
        bool any = false;
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const PointPatch& pp = pointPatches_[i];
            const bool planar = p.type == "wedge" || p.type == "symmetryPlane";
            const bool slip = p.type == "symmetry" || p.type == "empty";
            if (!planar && !slip) continue;
            if (planar) {
                // The patch normal of OpenFOAM's wedge and symmetryPlane
                // patches averages the face normals over all processors.
                Vec3 s{0, 0, 0};
                for (label f = p.start; f < p.start + p.size; ++f) s = s + g.faceAreas[f] / mag(g.faceAreas[f]);
                if (parallel::active()) {
                    scalar sv[3] = {s.x, s.y, s.z};
                    parallel::sum(sv, 3);
                    s = Vec3{sv[0], sv[1], sv[2]};
                }
                if (p.size == 0) continue;
                any = true;
                const Vec3 n = unit(s);
                for (label q : pp.points) pc[static_cast<std::size_t>(q)].apply(n);
            } else {
                if (p.size == 0) continue;
                any = true;
                const std::vector<Vec3> pn = pointNormals(p);
                for (label q : pp.points) {
                    if (mag(pn[q]) > 0) pc[static_cast<std::size_t>(q)].apply(unit(pn[q]));
                }
            }
        }
        if (!any) return;
        for (std::size_t q = 0; q < pc.size(); ++q) pointValues_[q] = pc[q].constrain(pointValues_[q]);
    } else {
        (void)mesh;
        (void)g;
        syncProcessorPointsMaxMag();
    }
}

template <class T>
void LaplacianMotionImpl<T>::syncProcessorPointsMaxMag() {
    if (nProcPoints_ <= 0) return;
    constexpr int nc = kVector ? 3 : 1;
    const auto magSqr = [](const T& v) -> scalar {
        if constexpr (kVector) {
            return dot(v, v);
        } else {
            return v * v;
        }
    };
    const auto n = static_cast<std::size_t>(nProcPoints_);
    std::vector<scalar> m(n, scalar(-1));
    for (const auto& [q, id] : procPoints_) {
        const auto k = static_cast<std::size_t>(id);
        m[k] = std::max(m[k], magSqr(pointValues_[static_cast<std::size_t>(q)]));
    }
    parallel::max(m.data(), nProcPoints_);
    const auto me = static_cast<scalar>(parallel::myRank());
    std::vector<scalar> who(n, -std::numeric_limits<scalar>::max());
    for (const auto& [q, id] : procPoints_) {
        const auto k = static_cast<std::size_t>(id);
        if (magSqr(pointValues_[static_cast<std::size_t>(q)]) == m[k]) who[k] = -me;
    }
    parallel::max(who.data(), nProcPoints_);
    std::vector<scalar> b(static_cast<std::size_t>(nc) * n, scalar(0));
    std::vector<char> done(n, 0);
    for (const auto& [q, id] : procPoints_) {
        const auto k = static_cast<std::size_t>(id);
        const T& v = pointValues_[static_cast<std::size_t>(q)];
        if (done[k] || who[k] != -me || magSqr(v) != m[k]) continue;
        done[k] = 1;
        if constexpr (kVector) {
            b[3 * k] = v.x, b[3 * k + 1] = v.y, b[3 * k + 2] = v.z;
        } else {
            b[k] = v;
        }
    }
    parallel::sum(b.data(), static_cast<int>(b.size()));
    for (const auto& [q, id] : procPoints_) {
        const auto k = static_cast<std::size_t>(id);
        if constexpr (kVector) {
            pointValues_[static_cast<std::size_t>(q)] = Vec3{b[3 * k], b[3 * k + 1], b[3 * k + 2]};
        } else {
            pointValues_[static_cast<std::size_t>(q)] = b[k];
        }
    }
}

template <class T>
std::vector<Vec3> LaplacianMotionImpl<T>::newPoints(const PolyMesh& mesh, double t, double deltaT,
                                                    const fv::FvSchemes& schemes, bool finalIter,
                                                    const MotionSolveServices& services) {
    deltaT_ = deltaT;
    services_ = &services;
    // OpenFOAM recomputes the wall distance in the mesh moves of the steps
    // whose index updateInterval divides; the move since the last call was
    // made in that call's step.
    {
        const long long index = ctx_.registry().timeIndex();
        waveDue_ = !waveMoved_ || models::wallDistUpdateDue(schemes.dict().findDict("patchDist"), waveMoveIndex_);
        waveMoved_ = true;
        waveMoveIndex_ = index;
        waveSchemes_ = &schemes;
    }
    updatePointBoundary(t, deltaT, mesh, true, services.host);
    if constexpr (kVector) {
        if (layeredMode_) return layeredPoints(mesh);
    }
    // displacementSBRStress: the gradient of the cell displacement. v1912
    // takes it with the boundary values of the previous solve (before the
    // cellMotion conditions update), v2412 after updating them.
    const bool sbrGradAfter = io::v2412Dialect();
    auto sbrGradient = [&] {
        if constexpr (kVector) {
            if (sbrStress_) {
                const fv::volTensorField G = fv::fvc::grad(*cellMotion_, schemes.grad("grad(" + cellName_ + ")"));
                sbrGradCells_ = G.internal().toHost();
                sbrGradBoundary_ = G.boundary().toHost();
            }
        }
    };
    if (!sbrGradAfter) sbrGradient();
    // cellMotion conditions: the face's point values interpolated linearly
    // to the face centre, i.e. averaged over the face's triangles (two
    // points and the point average) with the triangle-area weights of the
    // face centre (OpenFOAM v1912; triangles: the plain average).
    {
        const std::vector<Patch>& patches = mesh.patches;
        for (std::size_t i = 0; i < patches.size(); ++i) {
            if (!pointPatches_[i].fixed()) continue;
            const Patch& p = patches[i];
            std::vector<T> fv(static_cast<std::size_t>(p.size));
            if (i < cellUniform_.size() && cellUniform_[i]) {
                std::fill(fv.begin(), fv.end(), cellUniform_[i]->value(t));
                auto* mp = dynamic_cast<fv::MixedPatchField<T>*>(&cellMotion_->patchField(static_cast<label>(i)));
                if (mp) mp->refValue().assign(fv);
                continue;
            }
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                const label* v = mesh.face(f);
                const label n = mesh.faceSize(f);
                T s{};
                for (label j = 0; j < n; ++j) s = s + pointValues_[v[j]];
                const T avg = s / static_cast<scalar>(n);
                if (n == 3) {
                    fv[k] = avg;
                    continue;
                }
                Vec3 est = mesh.points[v[0]];
                for (label j = 1; j < n; ++j) est += mesh.points[v[j]];
                est /= scalar(n);
                if (foundationGeometry()) {
                    // OpenFOAM 13 face::average: the triangles' areas
                    // projected on the face's mean normal (signed).
                    Vec3 sumA{};
                    for (label j = 0; j < n; ++j) {
                        const Vec3& a = mesh.points[v[j]];
                        sumA += cross(mesh.points[v[(j + 1) % n]] - a, est - a);
                    }
                    const scalar magA = mag(sumA);
                    const Vec3 hat = magA > 0 ? sumA / magA : Vec3{};
                    scalar sumAn = 0;
                    T sumAnf{};
                    for (label j = 0; j < n; ++j) {
                        const label a = v[j], b = v[(j + 1) % n];
                        const scalar an = dot(cross(mesh.points[b] - mesh.points[a], est - mesh.points[a]), hat);
                        sumAn += an;
                        sumAnf = sumAnf + an * (pointValues_[a] + pointValues_[b] + avg);
                    }
                    fv[k] = sumAn > scalar(1e-300) ? (scalar(1) / scalar(3)) * (sumAnf / sumAn) : avg;
                    continue;
                }
                T sumAv{};
                scalar sumA = 0;
                for (label j = 0; j < n; ++j) {
                    const label a = v[j], b = v[(j + 1) % n];
                    const scalar w = mag(cross(mesh.points[b] - mesh.points[a], est - mesh.points[a]));
                    sumA += w;
                    sumAv = sumAv + w * (pointValues_[a] + pointValues_[b] + avg);
                }
                fv[k] = sumA > 0 ? (sumAv / sumA) / scalar(3) : avg;
            }
            auto* mp = dynamic_cast<fv::MixedPatchField<T>*>(&cellMotion_->patchField(static_cast<label>(i)));
            if (mp) mp->refValue().assign(fv);
        }
        // v1912 only updates the cellMotion patches here (fvMatrix's
        // updateCoeffs): slip values keep the previous solve's normals in
        // the non-orthogonal correction's gradient.
        std::vector<T> before = cellMotion_->boundaryToHost();
        cellMotion_->correctBoundaryConditions();
        std::vector<T> after = cellMotion_->boundaryToHost();
        const std::vector<label>& pf = ctx_.mesh().polyFaces();
        const label nFvIn = ctx_.nInternalFaces();
        bool kept = false;
        for (std::size_t b = 0; b < after.size(); ++b) {
            const label q = pf[static_cast<std::size_t>(nFvIn) + b];
            for (std::size_t i = 0; i < patches.size(); ++i) {
                if (q < patches[i].start || q >= patches[i].start + patches[i].size) continue;
                if (pointPatches_[i].slipLike()) {
                    after[b] = before[b];
                    kept = true;
                }
                break;
            }
        }
        if (kept) cellMotion_->boundary().assign(after);
    }
    if (sbrGradAfter) sbrGradient();
    fv::surfaceScalarField gamma(ctx_, "diffusivity", scalar(1));
    const DeviceGeometry* dgNow = deviceGeometryAt(mesh);
    MeshGeometry pg = dgNow ? dgNow->toHost() : computeGeometry(mesh);
    if (dgNow) {
        // The device wall-distance wave reads the centres where they are.
        pg.deviceCellCentres = dgNow->cellCentres().data();
        pg.deviceFaceCentres = dgNow->faceCentres().data();
    }
    if (firstMotionSolve_) {
        firstMotionSolve_ = false;
        fv::FvMatrix<T> eqn =
            fv::fvm::laplacian(gamma, *cellMotion_, schemes.laplacian("laplacian(diffusivity," + schemeField_ + ")"),
                               schemes.grad("grad(" + cellName_ + ")"));
        services.log(eqn.solve(services.solver(cellName_ + (finalIter ? "Final" : ""))));
        cellMotion_->correctBoundaryConditions();
    }
    correctDiffusivity(gamma, mesh, pg);
    fv::FvMatrix<T> eqn =
        sbrStress_
            ? sbrStressEquation(gamma, mesh, pg, schemes)
            : fv::fvm::laplacian(gamma, *cellMotion_, schemes.laplacian("laplacian(diffusivity," + schemeField_ + ")"),
                                 schemes.grad("grad(" + cellName_ + ")"));
    services.log(eqn.solve(services.solver(cellName_ + (finalIter ? "Final" : ""))));
    cellMotion_->correctBoundaryConditions();
    interpolateToPoints(mesh, pg);
    updatePointBoundary(t, deltaT, mesh, false, nullptr, true);
    constrainPoints(mesh, pg);
    std::vector<Vec3> p;
    const scalar dt = static_cast<scalar>(deltaT);
    if constexpr (kVector) {
        if (displacement_) {
            const std::vector<Vec3> base = solidBody_ ? solidBody_->points(t) : points0_;
            p = base;
            for (std::size_t i = 0; i < p.size(); ++i) p[i] = p[i] + pointValues_[i];
            for (const label i : frozenPoints_) p[static_cast<std::size_t>(i)] = base[static_cast<std::size_t>(i)];
        } else {
            p = mesh.points;
            for (std::size_t i = 0; i < p.size(); ++i) p[i] = p[i] + dt * pointValues_[i];
        }
    } else {
        p = mesh.points;
        for (label i = 0; i < mesh.nPoints(); ++i) {
            scalar& x = cmpt_ == 0 ? p[i].x : cmpt_ == 1 ? p[i].y : p[i].z;
            if (displacement_) {
                const Vec3& q0 = points0_[static_cast<std::size_t>(i)];
                x = (cmpt_ == 0 ? q0.x : cmpt_ == 1 ? q0.y : q0.z) + pointValues_[i];
            } else {
                x = x + dt * pointValues_[i];
            }
        }
    }
    if (twoD_.active()) twoD_.correct(p);
    return p;
}

template <class T>
std::vector<io::FieldData> LaplacianMotionImpl<T>::writeData() const {
    std::vector<io::FieldData> out;
    io::FieldData c = toFieldData(*cellMotion_, displacement_ ? dimensions(0, 1, 0) : dimensions(0, 1, -1));
    if (layeredMode_) c.name.clear();  // displacementLayeredMotion has no cell field
    for (std::size_t i = 0; i < c.patches.size() && i < pointPatches_.size(); ++i) {
        const auto u = std::find_if(cellUniformDicts_.begin(), cellUniformDicts_.end(),
                                    [&](const auto& e) { return e.first == i; });
        if (u != cellUniformDicts_.end()) {
            c.patches[i].type = "uniformFixedValue";
            io::Dictionary d = u->second;
            d.remove("value");
            c.patches[i].dict = d;
        } else if (pointPatches_[i].fixed()) {
            c.patches[i].type = "cellMotion";
            c.patches[i].dict.setText("type", "cellMotion");
            // A condition other than overset on an overset patch names the
            // patch type (OpenFOAM's reconstructPar needs it).
            if (cellMotion_->context().patches()[i].type == "overset")
                c.patches[i].dict.setText("patchType", "overset");
        } else if (pointPatches_[i].slipLike()) {
            c.patches[i].type = pointPatches_[i].type;
            c.patches[i].dict.setText("type", pointPatches_[i].type);
            if (pointPatches_[i].type == "fixedNormalSlip") {
                // As OpenFOAM's fv fixedNormalSlip (built without n): the
                // fixed value (zero) instead of value.
                c.patches[i].hasValue = false;
                c.patches[i].dict.setText("fixedValue", kVector ? "uniform (0 0 0)" : "uniform 0");
            }
        }
    }
    if (!c.name.empty()) out.push_back(std::move(c));
    io::FieldData p = pointData_;
    p.internalUniform = false;
    p.internal.clear();
    for (const T& v : pointValues_) appendTo(p.internal, v);
    for (std::size_t i = 0; i < p.patches.size() && i < pointPatches_.size(); ++i) {
        if constexpr (kVector) {
            if (pointPatches_[i].waveMaker) {
                pointPatches_[i].waveMaker->writeEntries(p.patches[i].dict);
            }
        }
        if constexpr (kVector) {
            if (pointPatches_[i].hasP0()) {
                // Full precision: p0 anchors the motion of a restart.
                const auto num = [](scalar v) {
                    char b[64];
                    std::snprintf(b, sizeof b, "%.17g", static_cast<double>(v));
                    return std::string(b);
                };
                std::string txt = "nonuniform List<vector> " + std::to_string(pointPatches_[i].p0.size()) + "(";
                for (const Vec3& q : pointPatches_[i].p0) txt += "(" + num(q.x) + " " + num(q.y) + " " + num(q.z) + ")";
                p.patches[i].dict.setText("p0", txt + ")");
            }
        }
        if constexpr (kVector) {
            if (pointPatches_[i].body) {
                // OpenFOAM's sixDoFRigidBodyMotion::write: the state and the
                // initial placement (a restart reads them back), then the
                // patch points at that placement.
                for (const auto& [k, v] : pointPatches_[i].body->bodyEntries()) p.patches[i].dict.setText(k, v);
                const auto num = [](scalar v) {
                    char b[64];
                    std::snprintf(b, sizeof b, "%.17g", static_cast<double>(v));
                    return std::string(b);
                };
                const std::vector<Vec3>& ip = pointPatches_[i].initialPoints;
                std::string txt = "nonuniform List<vector> " + std::to_string(ip.size()) + "(";
                for (const Vec3& q : ip) txt += "(" + num(q.x) + " " + num(q.y) + " " + num(q.z) + ")";
                p.patches[i].dict.setText("initialPoints", txt + ")");
            }
        }
        const std::string& wt = pointPatches_[i].type;
        if (wt == "fixedValue" || wt == "oscillatingDisplacement" || pointPatches_[i].waveMaker ||
            pointPatches_[i].hasP0() || wt == "angularOscillatingDisplacement" || wt == "waveDisplacement" ||
            wt == "solidBodyMotionDisplacement" || wt == "surfaceDisplacement" || wt == "lumpedPointDisplacement" ||
            wt == "uniformInterpolatedDisplacement" || pointPatches_[i].body) {
            p.patches[i].hasValue = true;
            p.patches[i].valueUniform = false;
            p.patches[i].value.clear();
            for (const T& v : pointPatches_[i].value) appendTo(p.patches[i].value, v);
        }
    }
    out.push_back(std::move(p));
    return out;
}

}  // namespace

template <class T>
void LaplacianMotionImpl<T>::setLayered(const io::Dictionary& coeffs, const io::MeshExtras& extras,
                                        const PolyMesh& mesh) {
    if constexpr (kVector) {
        layeredMode_ = true;
        solverName_ = "displacementLayeredMotion";
        const io::Dictionary* regions = coeffs.findDict("regions");
        if (!regions) throw std::runtime_error(coeffs.path() + ": no regions");
        for (const std::string& name : regions->keys()) {
            const io::Dictionary* rd = regions->findDict(name);
            if (!rd) continue;
            LayeredRegion r;
            r.zone = name;
            const io::Zone* z = nullptr;
            for (const io::Zone& cz : extras.cellZones)
                if (cz.name == name) z = &cz;
            if (!z) throw std::runtime_error(rd->path() + ": no cellZone " + name);
            r.cells = z->labels;
            const std::string scheme = rd->get<std::string>("interpolationScheme");
            if (scheme != "oneSided") {
                io::refuse("dynamicMesh",
                           rd->path() + "/interpolationScheme " + scheme + ": only oneSided is supported so far");
            }
            const io::Dictionary& bf = rd->subDict("boundaryField");
            for (const std::string& bname : bf.keys()) {
                const io::Dictionary* bd = bf.findDict(bname);
                if (!bd) continue;
                bool known = false;
                for (const io::Zone& fz : extras.faceZones) known = known || fz.name == bname;
                for (const Patch& p : mesh.patches) known = known || p.name == bname;
                if (!known) throw std::runtime_error(bd->path() + ": no faceZone or patch " + bname);
                const std::string type = bd->get<std::string>("type");
                if (type == "slip") continue;  // free side of a oneSided region
                if (type != "uniformFollow") {
                    io::refuse("dynamicMesh",
                               bd->path() + "/type " + type + ": only uniformFollow and slip are supported so far");
                }
                if (r.followPatch >= 0) {
                    io::refuse("dynamicMesh", rd->path() +
                                                  ": a oneSided region with two uniformFollow sides is "
                                                  "not supported");
                }
                const std::string patch = bd->get<std::string>("patch");
                for (std::size_t i = 0; i < mesh.patches.size(); ++i)
                    if (mesh.patches[i].name == patch) r.followPatch = static_cast<label>(i);
                if (r.followPatch < 0) throw std::runtime_error(bd->path() + "/patch: no patch " + patch);
            }
            if (r.followPatch < 0) io::refuse("dynamicMesh", rd->path() + ": a region needs a uniformFollow side");
            layered_.push_back(std::move(r));
        }
        if (layered_.empty()) throw std::runtime_error(regions->path() + ": no regions");
    } else {
        (void)coeffs;
        (void)extras;
        (void)mesh;
    }
}

template <class T>
std::vector<Vec3> LaplacianMotionImpl<T>::layeredPoints(const PolyMesh& mesh) {
    if constexpr (kVector) {
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            cellFaces[mesh.owner[f]].push_back(f);
            if (f < mesh.nInternalFaces()) cellFaces[mesh.neighbour[f]].push_back(f);
        }
        for (const LayeredRegion& r : layered_) {
            // uniformFollow: the mean displacement of the patch's points over
            // all processors (gAverage of its patchInternalField); a
            // processor without faces of the patch still moves its region.
            const PointPatch& fp = pointPatches_[static_cast<std::size_t>(r.followPatch)];
            scalar acc[4] = {0, 0, 0, static_cast<scalar>(fp.points.size())};
            for (label q : fp.points) {
                const Vec3& v = pointValues_[static_cast<std::size_t>(q)];
                acc[0] += v.x;
                acc[1] += v.y;
                acc[2] += v.z;
            }
            parallel::sum(acc, 4);
            if (acc[3] == 0) continue;
            const Vec3 d{acc[0] / acc[3], acc[1] / acc[3], acc[2] / acc[3]};
            for (label c : r.cells) {
                for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                    const label* v = mesh.face(f);
                    for (label k = 0; k < mesh.faceSize(f); ++k) pointValues_[static_cast<std::size_t>(v[k])] = d;
                }
            }
        }
        constrainPoints(mesh, computeGeometry(mesh));
        std::vector<Vec3> p = points0_;
        for (std::size_t i = 0; i < p.size(); ++i) p[i] = p[i] + pointValues_[i];
        if (twoD_.active()) {
            // v1912 shifts the new points by the correction of the current
            // ones (so points written off the planes are corrected every
            // other step).
            std::vector<Vec3> c = mesh.points;
            twoD_.correct(c);
            for (std::size_t i = 0; i < p.size(); ++i) p[i] = p[i] + (c[i] - mesh.points[i]);
        }
        return p;
    } else {
        (void)mesh;
        return {};
    }
}

namespace {

// Coupled patches on which the motion's point field overrides the coupling
// (`patchType cyclicAMI; type fixedValue;`, the relativeMotion tutorial):
// OpenFOAM then builds that field's patch from the given type, so the motion
// equation sees a plain boundary there. Empty if there are none.
std::vector<std::size_t> overriddenCoupledPatches(const PolyMesh& mesh, const io::Case& c,
                                                  const std::string& startTime, const std::string& pointName) {
    std::vector<std::size_t> out;
    const io::CaseOverlay* overlay = io::caseOverlay();
    const std::string path =
        overlay && overlay->time.name == startTime
            ? overlay->fieldDir + "/" + pointName
            : c.dataDir() + "/" + startTime + (c.region().empty() ? "" : "/" + c.region()) + "/" + pointName;
    std::vector<label> sizes;
    for (const Patch& p : mesh.patches) sizes.push_back(static_cast<label>(patchPoints(mesh, p).size()));
    const io::FieldData f = io::readField(path, &c.meshExtras().patches, &sizes, mesh.nPoints(), c.parseOptions());
    for (std::size_t i = 0; i < mesh.patches.size() && i < f.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "cyclic" && p.type != "cyclicAMI") continue;
        const io::PatchFieldData& pd = f.patches[i];
        if (pd.type != p.type && pd.dict.getOrDefault<std::string>("patchType", "") == p.type) out.push_back(i);
    }
    return out;
}

// The motion solved on its own copy of the mesh, in which the overridden
// coupled patches are plain patches; the copy follows the mesh's points.
class DecoupledLaplacianMotion final : public LaplacianMotion {
public:
    // coupled: the mesh with its own couplings, kept moving with it.
    DecoupledLaplacianMotion(const PolyMesh& mesh, const FvMesh& coupled, const std::vector<std::size_t>& decoupled)
        : poly_(mesh), decoupled_(decoupled) {
        for (const Patch& p : mesh.patches) types_.push_back(p.type);
        for (std::size_t i : decoupled) {
            poly_.patches[i].type = "patch";
            poly_.patches[i].coupling = PatchCoupling{};
        }
        // The decoupled faces keep the coupled delta, weights and donors.
        std::vector<std::pair<label, label>> ranges;  // [start, end) of each patch
        std::vector<label> ghost0;
        for (std::size_t i : decoupled) {
            ranges.emplace_back(mesh.patches[i].start, mesh.patches[i].start + mesh.patches[i].size);
            ghost0.push_back(coupled.couplings().patchGhostStart[i]);
        }
        const FvMesh* cm = &coupled;
        fvMesh_ = std::make_unique<FvMesh>(poly_, [cm, ranges, ghost0](label f, BoundaryCoupledFace& b) {
            for (std::size_t r = 0; r < ranges.size(); ++r) {
                if (f < ranges[r].first || f >= ranges[r].second) continue;
                const Couplings& cp = cm->couplings();
                const auto gi = static_cast<std::size_t>(ghost0[r] + f - ranges[r].first);
                b.delta = cp.delta[gi];
                b.weight = cp.weight[gi];
                for (label j = cp.donorOffsets[gi]; j < cp.donorOffsets[gi + 1]; ++j) {
                    b.cells.push_back(cp.donorCells[static_cast<std::size_t>(j)]);
                    b.weights.push_back(cp.donorWeights[static_cast<std::size_t>(j)]);
                }
                return true;
            }
            return false;
        });
        ctx_ = std::make_unique<fv::FvContext>(*fvMesh_);
    }
    const fv::FvContext& ctx() const { return *ctx_; }
    const PolyMesh& poly() const { return poly_; }
    void setInner(std::unique_ptr<LaplacianMotion> inner) { inner_ = std::move(inner); }

    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                bool finalIter, const MotionSolveServices& services) override {
        const bool moved = !std::equal(mesh.points.begin(), mesh.points.end(), poly_.points.begin(),
                                       [](const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; });
        if (moved) {
            const std::vector<Vec3> old = poly_.points;
            poly_.points = mesh.points;
            fvMesh_->movePoints(poly_, old);
            ctx_->meshMoved();
        }
        return inner_->newPoints(poly_, t, deltaT, schemes, finalIter, services);
    }
    bool setFixedPointValues(label patchi, const std::vector<label>& points,
                             const std::vector<Vec3>& values) override {
        return inner_->setFixedPointValues(patchi, points, values);
    }
    std::vector<io::FieldData> writeData() const override {
        std::vector<io::FieldData> out = inner_->writeData();
        // As OpenFOAM writes them: the coupled patch type kept as patchType.
        for (io::FieldData& f : out) {
            for (std::size_t i : decoupled_) {
                if (i >= f.patches.size()) continue;
                f.patches[i].dict.setText("patchType", types_[i]);
            }
        }
        return out;
    }
    std::string description() const override {
        std::string d = inner_->description() + " (decoupled:";
        for (std::size_t i : decoupled_) d += " " + poly_.patches[i].name;
        return d + ")";
    }

private:
    std::vector<std::string> types_;  // the mesh's own patch types
    PolyMesh poly_;
    std::vector<std::size_t> decoupled_;
    std::unique_ptr<FvMesh> fvMesh_;
    std::unique_ptr<fv::FvContext> ctx_;
    std::unique_ptr<LaplacianMotion> inner_;
};

std::unique_ptr<LaplacianMotion> newLaplacianMotion(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                    const std::vector<Vec3>& points0, const io::Case& c,
                                                    const std::string& startTime, const fv::MeshMotion& motion);

}  // namespace

namespace {

// A displacementLaplacian solver on its own copy of a mesh (snappyHexMesh's
// displacementMotionSolver).
class OwnMeshLaplacianMotion final : public LaplacianMotion {
public:
    OwnMeshLaplacianMotion(const PolyMesh& mesh, const io::Case& c, const std::string& timeName,
                           const io::Dictionary& coeffs, const std::vector<std::string>& types)
        : poly_(mesh) {
        fvMesh_ = std::make_unique<FvMesh>(poly_);
        ctx_ = std::make_unique<fv::FvContext>(*fvMesh_);
        io::FieldData pd;
        pd.name = "pointDisplacement";
        pd.className = "pointVectorField";
        pd.nComponents = 3;
        pd.internal = {0, 0, 0};
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            io::PatchFieldData p;
            p.name = mesh.patches[i].name;
            p.type = types.at(i);
            if (p.type == "fixedValue") {
                p.hasValue = true;
                p.value = {0, 0, 0};
            }
            pd.patches.push_back(std::move(p));
        }
        inner_ = std::make_unique<LaplacianMotionImpl<Vec3>>(*ctx_, poly_, mesh.points, c, timeName, coeffs, -1, true, false,
                                                             &pd);
    }
    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                bool finalIter, const MotionSolveServices& services) override {
        const bool moved = !std::equal(mesh.points.begin(), mesh.points.end(), poly_.points.begin(),
                                       [](const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; });
        if (moved) {
            const std::vector<Vec3> old = poly_.points;
            poly_.points = mesh.points;
            fvMesh_->movePoints(poly_, old);
            ctx_->meshMoved();
        }
        return inner_->newPoints(poly_, t, deltaT, schemes, finalIter, services);
    }
    bool setFixedPointValues(label patchi, const std::vector<label>& points,
                             const std::vector<Vec3>& values) override {
        return inner_->setFixedPointValues(patchi, points, values);
    }
    const std::vector<Vec3>* pointDisplacement() const override { return inner_->pointDisplacement(); }
    std::vector<io::FieldData> writeData() const override { return inner_->writeData(); }
    std::string description() const override { return inner_->description(); }

private:
    PolyMesh poly_;
    std::unique_ptr<FvMesh> fvMesh_;
    std::unique_ptr<fv::FvContext> ctx_;
    std::unique_ptr<LaplacianMotion> inner_;
};

}  // namespace

std::unique_ptr<LaplacianMotion> LaplacianMotion::NewOwnMesh(const PolyMesh& mesh, const io::Case& c,
                                                             const std::string& timeName,
                                                             const io::Dictionary& coeffs,
                                                             const std::vector<std::string>& pointPatchTypes) {
    return std::make_unique<OwnMeshLaplacianMotion>(mesh, c, timeName, coeffs, pointPatchTypes);
}

void LaplacianMotion::shareWallDist(const fv::FvContext& ctx, const PolyMesh& mesh, const fv::MeshMotion& motion) {
    if (io::foundationDialect() || io::foundationLegacy()) return;
    static const char* const laplacian[] = {"displacementLaplacian",          "velocityLaplacian",
                                            "displacementComponentLaplacian", "velocityComponentLaplacian",
                                            "displacementSBRStress",          "solidBodyDisplacementLaplacian"};
    if (std::find(std::begin(laplacian), std::end(laplacian), motion.solver()) == std::end(laplacian)) return;
    const io::Entry* e = motion.coeffs().findEntry("diffusivity");
    if (!e) return;
    std::size_t i = 0;
    const Diffusivity d0 = parseDiffusivity(e->stream(), i, motion.coeffs().path() + "/diffusivity", mesh.patches);
    const Diffusivity* d = &d0;
    while (d && d->type != "inverseDistance") d = d->base.get();
    if (d) models::setMotionWallDistPatches(&ctx.mesh(), &motion, &d->patches);
}

void LaplacianMotion::unshareWallDist(const fv::FvContext& ctx, const fv::MeshMotion& motion) {
    models::setMotionWallDistPatches(&ctx.mesh(), &motion, nullptr);
}

std::unique_ptr<LaplacianMotion> LaplacianMotion::New(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                      const std::vector<Vec3>& points0, const io::Case& c,
                                                      const std::string& startTime, const fv::MeshMotion& motion) {
    const std::string& s = motion.solver();
    if (s != "engine" && s != "coded" && s != "multiValveEngine") {
        const bool velocity = s == "velocityLaplacian" || s == "velocityComponentLaplacian";
        const bool component = s == "displacementComponentLaplacian" || s == "velocityComponentLaplacian";
        std::string pointName = velocity ? "pointMotionU" : "pointDisplacement";
        if (component) pointName += kCmptNames[motion.component()];
        const std::vector<std::size_t> dec = overriddenCoupledPatches(mesh, c, startTime, pointName);
        if (!dec.empty()) {
            if (parallel::active()) {
                io::refuse("dynamicMesh", "Laplacian mesh motion whose point field overrides a coupled patch (" +
                                              mesh.patches[dec.front()].name +
                                              ") is not supported in decomposed runs yet");
            }
            auto d = std::make_unique<DecoupledLaplacianMotion>(mesh, ctx.mesh(), dec);
            std::unique_ptr<LaplacianMotion> inner = newLaplacianMotion(d->ctx(), d->poly(), points0, c, startTime, motion);
            if (auto* v = dynamic_cast<LaplacianMotionImpl<Vec3>*>(inner.get()))
                v->setCoupledDiffusivityMesh(ctx.mesh(), mesh.patches);
            else if (auto* sc = dynamic_cast<LaplacianMotionImpl<scalar>*>(inner.get()))
                sc->setCoupledDiffusivityMesh(ctx.mesh(), mesh.patches);
            d->setInner(std::move(inner));
            return d;
        }
    }
    return newLaplacianMotion(ctx, mesh, points0, c, startTime, motion);
}

namespace {
std::unique_ptr<LaplacianMotion> newLaplacianMotion(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                    const std::vector<Vec3>& points0, const io::Case& c,
                                                    const std::string& startTime, const fv::MeshMotion& motion) {
    const std::string& s = motion.solver();
    if (s == "engine") return EngineMotion::New(mesh, motion);
    if (s == "displacementPointSmoothing") return newPointSmoothingMotion(mesh, points0, c, startTime, motion);
    if (s == "multiDisplacement") return newMultiDisplacementMotion(ctx, mesh, points0, c, startTime, motion);
    if (s == "displacementLaplacian" && needsV2412PointConditions(c, startTime))
        return newV2412DisplacementLaplacian(ctx, mesh, points0, c, startTime, motion);
    if (s == "coded") return newCodedMotion(mesh, points0, c, motion);
    if (s == "multiValveEngine") return newMultiValveEngineMotion(mesh, motion, c.meshExtras(), c.userTimeScale());
    const bool sbd = s == "solidBodyDisplacementLaplacian";
    const bool sbr = s == "displacementSBRStress";
    const bool displacement = sbd || sbr || s == "displacementLaplacian" || s == "displacementComponentLaplacian";
    const bool layered = s == "displacementLayeredMotion";
    if (sbd || sbr || layered || s == "displacementLaplacian" || s == "velocityLaplacian") {
        auto m = std::make_unique<LaplacianMotionImpl<Vec3>>(ctx, mesh, points0, c, startTime, motion.coeffs(), -1,
                                                             displacement || layered, layered);
        if (layered) m->setLayered(motion.coeffs(), c.meshExtras(), mesh);
        if (sbd) m->setSolidBody(motion);
        if (sbr) m->setSBRStress();
        return m;
    }
    return std::make_unique<LaplacianMotionImpl<scalar>>(ctx, mesh, points0, c, startTime, motion.coeffs(),
                                                         motion.component(), displacement);
}
}  // namespace

}  // namespace vela::solvers
