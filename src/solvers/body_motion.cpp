// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The mesh points that follow a rigid body, and the body-motion factory.
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>

#include "body_motion_detail.hpp"
#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/sixdof_motion.hpp"

namespace vela::solvers {

namespace bodymotion {

namespace {
// Whether every face of the patch has the same unit normal (to 1e-8).
bool planarPatch(const PolyMesh& mesh, const Patch& p) {
    if (p.size == 0) return true;
    const MeshGeometry g = computeGeometry(mesh);
    const Vec3 a0 = g.faceAreas[static_cast<std::size_t>(p.start)];
    const Vec3 n0 = a0 / mag(a0);
    for (label f = p.start; f < p.start + p.size; ++f) {
        const Vec3& a = g.faceAreas[static_cast<std::size_t>(f)];
        if (mag(a / mag(a) - n0) > scalar(1e-8)) return false;
    }
    return true;
}
}  // namespace

void BodyPoints::init(const io::Dictionary& coeffs, const std::vector<std::string>& patches, double innerDistance,
                      double outerDistance, const PolyMesh& mesh, const std::vector<Vec3>& points0, const io::Case& c,
                      const std::string& startTime, const std::string& what) {
    // Points: the motion scale from the distance to the body patches (a
    // point-edge wave in serial runs, the nearest patch point when decomposed).
    this->points0 = points0;
    this->innerDistance = innerDistance;
    this->outerDistance = outerDistance;
    for (const std::string& n : patches) {
        label id = -1;
        for (std::size_t i = 0; i < mesh.patches.size(); ++i)
            if (mesh.patches[i].name == n) id = static_cast<label>(i);
        if (id < 0) throw std::runtime_error(coeffs.path() + "/patches: no patch " + n);
        patchIds.push_back(id);
    }
    std::vector<char> onBody(points0.size(), 0);
    std::vector<Vec3> bodyPts;
    for (label id : patchIds) {
        const Patch& p = mesh.patches[id];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* fv = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                if (!onBody[fv[k]]) {
                    onBody[fv[k]] = 1;
                    bodyPts.push_back(points0[fv[k]]);
                }
            }
        }
    }
    // Decomposed runs: the body points of every processor.
    if (parallel::nRanks() > 1) bodyPts = parallel::allGathervOf(bodyPts);
    // Nearest body point: a uniform grid over the body points.
    Vec3 lo = bodyPts.empty() ? Vec3{} : bodyPts[0], hi = lo;
    for (const Vec3& p : bodyPts) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    // OpenFOAM measures the distance with a wave through the mesh edges from
    // the patch points: points of mesh regions that do not touch the patches
    // (the other zones of an overset mesh) are never reached and stay put.
    // Decomposed runs: a region also reaches the body through the processor
    // faces.
    std::vector<char> reached(points0.size(), 1);
    {
        std::vector<label> root(points0.size());
        for (std::size_t i = 0; i < root.size(); ++i) root[i] = static_cast<label>(i);
        auto find = [&](label a) {
            while (root[a] != a) a = root[a] = root[root[a]];
            return a;
        };
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* fv = mesh.face(f);
            const label r0 = find(fv[0]);
            for (label k = 1; k < mesh.faceSize(f); ++k) {
                const label r = find(fv[k]);
                if (r != r0) root[r] = r0;
            }
        }
        std::vector<char> bodyRoot(points0.size(), 0);
        for (std::size_t i = 0; i < points0.size(); ++i)
            if (onBody[i]) bodyRoot[find(static_cast<label>(i))] = 1;
        if (parallel::nRanks() > 1) {
            const std::vector<parallel::ProcessorPatch> procs = parallel::processorPatches(mesh, c.meshExtras());
            std::size_t nGhost = 0;
            for (const auto& pp : procs) nGhost += static_cast<std::size_t>(pp.size);
            for (;;) {
                std::vector<label> mine(nGhost, 0);
                for (const auto& pp : procs)
                    for (label k = 0; k < pp.size; ++k)
                        mine[static_cast<std::size_t>(pp.ghostStart + k)] = bodyRoot[find(mesh.face(pp.start + k)[0])];
                const std::vector<label> theirs = parallel::exchangeFaceLabels(procs, mine);
                bool changed = false;
                for (const auto& pp : procs)
                    for (label k = 0; k < pp.size; ++k) {
                        const label r = find(mesh.face(pp.start + k)[0]);
                        if (theirs[static_cast<std::size_t>(pp.ghostStart + k)] && !bodyRoot[r]) {
                            bodyRoot[r] = 1;
                            changed = true;
                        }
                    }
                if (!parallel::any(changed)) break;
            }
        }
        for (std::size_t i = 0; i < points0.size(); ++i) reached[i] = bodyRoot[find(static_cast<label>(i))];
    }
    scale.assign(points0.size(), 0.0);
    const double di = innerDistance, dO = outerDistance;
    const double pi = 3.14159265358979323846;
    // Serial runs: OpenFOAM's point-edge wave distance (not always the exact
    // nearest body point; up to ~1% of outerDistance apart on snapped meshes).
    // OpenFOAM 13's pointDist stops the wave beyond outerDistance.
    std::vector<scalar> wave;
    if (parallel::nRanks() == 1)
        wave = pointEdgeWaveDistance(mesh, patches, &points0, io::foundationDialect() ? outerDistance : 0.0);
    for (std::size_t i = 0; i < points0.size(); ++i) {
        if (!reached[i]) continue;
        if (!wave.empty()) {
            const double dist = wave[i];
            const double lin = std::min(std::max((dO - dist) / (dO - di), 0.0), 1.0);
            scale[i] = std::min(std::max(0.5 - 0.5 * std::cos(lin * pi), 0.0), 1.0);
            continue;
        }
        const Vec3& p = points0[i];
        // Lower bound of the distance from the bounding box: skip far points.
        const double bx = std::max({double(lo.x - p.x), 0.0, double(p.x - hi.x)});
        const double by = std::max({double(lo.y - p.y), 0.0, double(p.y - hi.y)});
        const double bz = std::max({double(lo.z - p.z), 0.0, double(p.z - hi.z)});
        if (bx * bx + by * by + bz * bz >= dO * dO) continue;
        double best = 1e300;
        for (const Vec3& b : bodyPts) {
            const double dx = double(p.x - b.x), dy = double(p.y - b.y), dz = double(p.z - b.z);
            best = std::min(best, dx * dx + dy * dy + dz * dz);
        }
        const double dist = std::sqrt(best);
        const double lin = std::min(std::max((dO - dist) / (dO - di), 0.0), 1.0);
        scale[i] = std::min(std::max(0.5 - 0.5 * std::cos(lin * pi), 0.0), 1.0);
    }

    // pointDisplacement: fixedValue patches keep their values; the body's
    // patches and constraint patches follow the body.
    std::vector<label> sizes;
    std::vector<std::vector<label>> pts;
    for (const Patch& p : mesh.patches) {
        std::vector<label> pp;
        std::vector<char> seen(points0.size(), 0);
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* fv = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (!seen[fv[k]]) {
                    seen[fv[k]] = 1;
                    pp.push_back(fv[k]);
                }
        }
        sizes.push_back(static_cast<label>(pp.size()));
        pts.push_back(std::move(pp));
    }
    if (!readPointConditions) {
        fixedPoint.assign(points0.size(), 0);
        fixedValue.assign(points0.size(), Vec3{});
        points = points0;
        return;
    }
    const std::string path = c.dataDir() + "/" + startTime + "/pointDisplacement";
    pointData = io::readField(path, &c.meshExtras().patches, &sizes, mesh.nPoints(), c.parseOptions());
    std::vector<label> symmetryPatches;
    fixedPoint.assign(points0.size(), 0);
    fixedValue.assign(points0.size(), Vec3{});
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const io::PatchFieldData& pd = pointData.patches[i];
        const bool body = std::find(patchIds.begin(), patchIds.end(), static_cast<label>(i)) != patchIds.end();
        if (pd.type == "fixedValue") {
            const std::vector<double> v = pointData.patchValues(i, pts[i].size());
            for (std::size_t k = 0; k < pts[i].size(); ++k) {
                const auto q = static_cast<std::size_t>(pts[i][k]);
                fixedPoint[q] = 1;
                if (!v.empty()) fixedValue[q] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            }
        } else if (pd.type == "symmetryPlane" && mesh.patches[i].type == "symmetryPlane" && !body) {
            symmetryPatches.push_back(static_cast<label>(i));
        } else if (pd.type == "symmetry" && mesh.patches[i].type == "symmetry" && !body &&
                   planarPatch(mesh, mesh.patches[i])) {
            // A planar symmetry patch constrains its points as a symmetry
            // plane does.
            symmetryPatches.push_back(static_cast<label>(i));
        } else if (!body && pd.type != "calculated" && pd.type != "zeroGradient" && pd.type != "processor" &&
                   pd.type != "empty" && pd.type != "internal") {
            io::refuse("dynamicMesh", path + ": patch " + mesh.patches[i].name + ": point condition " + pd.type +
                                          " is not supported with " + what +
                                          " yet (fixedValue, symmetryPlane, planar symmetry, "
                                          "calculated, zeroGradient and empty are)");
        }
    }
    if (!symmetryPatches.empty()) {
        const bool decomposed = parallel::nRanks() > 1;
        const MeshGeometry g = computeGeometry(mesh);
        std::vector<Vec3> normal(mesh.patches.size());
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const bool sym = std::find(symmetryPatches.begin(), symmetryPatches.end(), static_cast<label>(i)) !=
                             symmetryPatches.end();
            if (sym && p.size > 0) {
                // symmetryPlanePolyPatch::n(): the average unit face normal.
                Vec3 sum{};
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const Vec3& a = g.faceAreas[static_cast<std::size_t>(f)];
                    sum = sum + a / mag(a);
                }
                normal[i] = sum / scalar(p.size);
            }
            if (sym && decomposed) {
                // Over the whole patch (gAverage).
                scalar v[4] = {0, 0, 0, scalar(p.size)};
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const Vec3& a = g.faceAreas[static_cast<std::size_t>(f)];
                    const Vec3 u = a / mag(a);
                    v[0] += u.x, v[1] += u.y, v[2] += u.z;
                }
                parallel::sum(v, 4);
                normal[i] = v[3] > 0 ? Vec3{v[0], v[1], v[2]} / v[3] : Vec3{};
            }
            if (pointData.patches[i].type == "fixedValue" || (sym && p.size > 0)) {
                PatchCondition pc;
                pc.symmetry = sym;
                pc.n = normal[i];
                pc.pts = pts[i];
                conditions.push_back(std::move(pc));
            }
        }
        // Points on the edges of each (non-empty) patch: constraint patches
        // add their normal to the point's constraint, in patch order.
        struct Constraint {
            int n = 0;
            Vec3 d{};
        };
        std::vector<Constraint> con(points0.size());
        // pointConstraint::applyConstraint: a plane, then the line of two
        // planes, then a fixed point.
        auto addConstraint = [](Constraint& c, const Vec3& cd) {
            if (c.n == 0) {
                c.n = 1;
                c.d = cd;
            } else if (c.n == 1) {
                const Vec3 pn = cross(cd, c.d);
                const scalar m = mag(pn);
                if (m > scalar(1e-3)) {
                    c.n = 2;
                    c.d = pn / m;
                }
            } else if (c.n == 2) {
                if (std::abs(dot(cd, c.d)) > scalar(1e-3)) {
                    c.n = 3;
                    c.d = Vec3{};
                }
            }
        };
        std::vector<std::vector<label>> memberOf(decomposed ? points0.size() : 0);
        std::vector<char> listed(points0.size(), 0);
        std::vector<label> order;
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const bool symPatch = p.type == "symmetryPlane";
            // (Decomposed: every processor joins a symmetry patch's edge
            // count, also where it has none of its faces.)
            if (p.type == "empty" || (p.size == 0 && !(decomposed && symPatch))) continue;
            std::map<std::pair<label, label>, int> edges;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* fv = mesh.face(f);
                const label nv = mesh.faceSize(f);
                for (label k = 0; k < nv; ++k) {
                    const label a = fv[k], b = fv[(k + 1) % nv];
                    ++edges[{std::min(a, b), std::max(a, b)}];
                }
            }
            std::vector<label> bp;
            if (decomposed && symPatch) {
                // An edge cut by a processor boundary is used once on each
                // side: count the edges over the processors (by the
                // points' coordinates, the same on every processor).
                std::vector<double> mine;
                std::vector<std::pair<label, label>> local;
                for (const auto& [e, cnt] : edges)
                    if (cnt == 1) {
                        local.push_back(e);
                        const Vec3 &x = points0[e.first], &y = points0[e.second];
                        const bool sw = std::make_tuple(y.x, y.y, y.z) < std::make_tuple(x.x, x.y, x.z);
                        const Vec3 &u = sw ? y : x, &w = sw ? x : y;
                        mine.insert(mine.end(),
                                    {double(u.x), double(u.y), double(u.z), double(w.x), double(w.y), double(w.z)});
                    }
                const std::vector<double> all = parallel::allGathervOf(mine);
                std::map<std::array<double, 6>, int> count;
                for (std::size_t k = 0; k + 5 < all.size(); k += 6)
                    ++count[{all[k], all[k + 1], all[k + 2], all[k + 3], all[k + 4], all[k + 5]}];
                for (std::size_t k = 0; k < local.size(); ++k) {
                    const std::array<double, 6> key{mine[6 * k],     mine[6 * k + 1], mine[6 * k + 2],
                                                    mine[6 * k + 3], mine[6 * k + 4], mine[6 * k + 5]};
                    if (count[key] == 1) bp.insert(bp.end(), {local[k].first, local[k].second});
                }
            } else {
                for (const auto& [e, cnt] : edges)
                    if (cnt == 1) bp.insert(bp.end(), {e.first, e.second});
            }
            std::sort(bp.begin(), bp.end());
            bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
            const bool sym = p.type == "symmetryPlane";
            for (const label q : bp) {
                const auto qi = static_cast<std::size_t>(q);
                if (!listed[qi]) {
                    listed[qi] = 1;
                    order.push_back(q);
                }
                if (!sym) continue;
                if (decomposed) {
                    memberOf[qi].push_back(static_cast<label>(i));
                    continue;
                }
                addConstraint(con[qi], normal[i]);
            }
        }
        if (decomposed) {
            // A point on a processor boundary takes the constraints of the
            // symmetry patches it is an edge point of on any processor
            // (pointConstraints' synchronisation), in patch order.
            std::vector<double> mine;
            for (std::size_t q = 0; q < memberOf.size(); ++q)
                for (const label i : memberOf[q]) {
                    const Vec3& x = points0[q];
                    mine.insert(mine.end(), {double(x.x), double(x.y), double(x.z), double(i)});
                }
            const std::vector<double> all = parallel::allGathervOf(mine);
            std::map<std::array<double, 3>, std::vector<label>> byPoint;
            for (std::size_t k = 0; k + 3 < all.size(); k += 4)
                byPoint[{all[k], all[k + 1], all[k + 2]}].push_back(static_cast<label>(all[k + 3]));
            for (std::size_t q = 0; q < points0.size(); ++q) {
                const Vec3& x = points0[q];
                const auto it = byPoint.find({double(x.x), double(x.y), double(x.z)});
                if (it == byPoint.end()) continue;
                std::vector<label> ps = it->second;
                std::sort(ps.begin(), ps.end());
                ps.erase(std::unique(ps.begin(), ps.end()), ps.end());
                for (const label i : ps) addConstraint(con[q], normal[static_cast<std::size_t>(i)]);
                if (!listed[q]) {
                    listed[q] = 1;
                    order.push_back(static_cast<label>(q));
                }
            }
        }
        for (const label q : order) {
            const Constraint& c = con[static_cast<std::size_t>(q)];
            if (c.n == 0) continue;
            cornerPts.push_back(q);
            if (c.n == 1)
                cornerT.push_back(Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} - outer(c.d, c.d));
            else if (c.n == 2)
                cornerT.push_back(outer(c.d, c.d));
            else
                cornerT.push_back(Tensor{});
        }
    }
    points = points0;
}

void BodyPoints::constrain(std::vector<Vec3>& points) const {
    if (conditions.empty() && cornerPts.empty()) return;
    for (const PatchCondition& pc : conditions) {
        if (!pc.symmetry) {
            for (const label q : pc.pts) {
                const auto qi = static_cast<std::size_t>(q);
                points[qi] = points0[qi] + fixedValue[qi];
            }
            continue;
        }
        // (d + (I - 2 n n) & d)/2
        const Vec3& n = pc.n;
        const Tensor T = Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} - scalar(2) * outer(n, n);
        for (const label q : pc.pts) {
            const auto qi = static_cast<std::size_t>(q);
            const Vec3 d = points[qi] - points0[qi];
            points[qi] = points0[qi] + (d + dot(T, d)) / scalar(2);
        }
    }
    for (std::size_t k = 0; k < cornerPts.size(); ++k) {
        const auto qi = static_cast<std::size_t>(cornerPts[k]);
        points[qi] = points0[qi] + dot(cornerT[k], points[qi] - points0[qi]);
    }
}

io::FieldData BodyPoints::writeData() const {
    if (!readPointConditions) return {};
    io::FieldData p = pointData;
    p.internalUniform = false;
    p.internal.clear();
    for (std::size_t i = 0; i < points.size(); ++i) {
        const Vec3 dp = points[i] - points0[i];
        p.internal.insert(p.internal.end(), {double(dp.x), double(dp.y), double(dp.z)});
    }
    return p;
}

std::size_t BodyPoints::nMoving() const {
    std::size_t n = 0;
    for (double s : scale) n += s > 0;
    return n;
}

}  // namespace bodymotion

std::unique_ptr<BodyMotion> BodyMotion::New(const std::string& solver, const io::Dictionary& dict,
                                            const io::Dictionary& coeffs, const PolyMesh& mesh,
                                            const std::vector<Vec3>& points0, const io::Case& c,
                                            const std::string& startTime, const Vec3* gravity) {
    if (solver == "sixDoFRigidBodyMotion")
        return std::make_unique<SixDoFMotion>(coeffs, mesh, points0, c, startTime, gravity);
    if (solver == "rigidBodyMotion")
        return bodymotion::newRigidBodyMotion(dict, coeffs, mesh, points0, c, startTime, gravity);
    throw std::runtime_error("BodyMotion: unknown motion solver " + solver);
}

}  // namespace vela::solvers
