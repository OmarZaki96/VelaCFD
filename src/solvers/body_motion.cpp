// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The mesh points that follow a rigid body, and the body-motion factory.
#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <map>
#include <stdexcept>

#include "../utilities/vol_expr.hpp"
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
// reduce(sumOp) over OpenFOAM's tree communication: process p takes the
// sums of p + 2^j (2^j below p's lowest set bit), in order. n values each.
std::vector<double> treeSum(const std::vector<double>& mine) {
    const std::size_t n = mine.size();
    std::vector<double> all = parallel::allGathervOf(mine);
    const std::size_t np = n ? all.size() / n : 0;
    for (std::size_t step = 1; step < np; step *= 2)
        for (std::size_t q = 0; q + step < np; q += 2 * step)
            for (std::size_t j = 0; j < n; ++j) all[q * n + j] = all[q * n + j] + all[(q + step) * n + j];
    return std::vector<double>(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n));
}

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
    for (label id : patchIds) {
        const Patch& p = mesh.patches[id];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* fv = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                onBody[fv[k]] = 1;
            }
        }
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
    // Decomposed runs: the same wave across the processor patches.
    // OpenFOAM 14 measures them on the mesh of the start time (on a restart
    // the moved mesh, serial and decomposed; OpenFOAM 13 and v1912 on the
    // initial points). VELA_BODY_DISTANCE_INITIAL=1: the initial points (a
    // gate's control).
    const std::vector<Vec3>* at =
        io::foundationBannerVersion(c.dir()) >= 14 && !std::getenv("VELA_BODY_DISTANCE_INITIAL") ? &mesh.points : &points0;
    std::vector<scalar> wave;
    if (parallel::nRanks() == 1) {
        wave = pointEdgeWaveDistance(mesh, patches, at, io::foundationDialect() ? outerDistance : 0.0);
    } else {
        const std::vector<parallel::ProcessorPatch> procs = parallel::processorPatches(mesh, c.meshExtras());
        wave = pointEdgeWaveDistance(mesh, patches, at, io::foundationDialect() ? outerDistance : 0.0, &procs);
    }
    for (std::size_t i = 0; i < points0.size(); ++i) {
        if (!reached[i]) continue;
        const double dist = wave[i];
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
    // (A solver rebuilt after a refinement reads the start time's file of
    // the mesh before it: its conditions only, when the sizes differ.)
    if (io::caseOverlay()) {
        pointData = io::readField(path, &c.meshExtras().patches, nullptr, -1, c.parseOptions());
        valuesFromMapped = !pointData.internalUniform && pointData.internal.size() != 3 * mesh.points.size();
    } else {
        pointData = io::readField(path, &c.meshExtras().patches, &sizes, mesh.nPoints(), c.parseOptions());
    }
    std::vector<label> symmetryPatches;
    std::vector<PatchCondition> exprConditions;  // patch order
    fixedPoint.assign(points0.size(), 0);
    fixedValue.assign(points0.size(), Vec3{});
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const io::PatchFieldData& pd = pointData.patches[i];
        const bool body = std::find(patchIds.begin(), patchIds.end(), static_cast<label>(i)) != patchIds.end();
        if (pd.type == "fixedValue") {
            const std::vector<double> v =
                valuesFromMapped ? std::vector<double>{} : pointData.patchValues(i, pts[i].size());
            for (std::size_t k = 0; k < pts[i].size(); ++k) {
                const auto q = static_cast<std::size_t>(pts[i][k]);
                fixedPoint[q] = 1;
                if (!v.empty() && !valuesFromMapped)
                    fixedValue[q] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            }
        } else if (pd.type == "symmetryPlane" && mesh.patches[i].type == "symmetryPlane" && !body) {
            symmetryPatches.push_back(static_cast<label>(i));
        } else if (pd.type == "symmetry" && mesh.patches[i].type == "symmetry" && !body &&
                   planarPatch(mesh, mesh.patches[i])) {
            // A planar symmetry patch constrains its points as a symmetry
            // plane does.
            symmetryPatches.push_back(static_cast<label>(i));
        } else if (pd.type == "exprValue") {
            const std::string where = path + ": patch " + mesh.patches[i].name + ": exprValue";
            if (parallel::nRanks() > 1) io::refuse("dynamicMesh", where + " in a decomposed run");
            PatchCondition pc;
            pc.patch = static_cast<label>(i);
            pc.expr = true;
            pc.pts = pts[i];
            const io::Dictionary& d = pd.dict;
            for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                                  "lookuptables2D", "functionPlugins"})
                if (d.found(k)) io::refuse("dynamicMesh", where + ": " + k);
            for (const char* k :
                 {"debug", "debugScanner", "debugParser", "searchInMemory", "searchFiles", "cacheReadFields"})
                if (const io::Entry* e = d.findEntry(k)) e->markUsed();
            if (d.getOrDefault<bool>("evalOnConstruct", false)) io::refuse("dynamicMesh", where + ": evalOnConstruct");
            if (!d.found("valueExpr")) throw std::runtime_error(where + ": The valueExpr was not defined!");
            pc.valueExpr =
                utilities::expr::expandExpression(d.get<std::string>("valueExpr"), d, nullptr, 6, "exprValue");
            if (d.found("variables")) pc.variables = utilities::expr::variableStrings(d, nullptr, 6, "exprValue");
            // The start state: the value read (v1912 warns without one and
            // keeps zero).
            const std::vector<double> v = pointData.patchValues(i, pts[i].size());
            pc.values.assign(pts[i].size(), Vec3{});
            for (std::size_t k = 0; k < pts[i].size() && !v.empty(); ++k)
                pc.values[k] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            exprConditions.push_back(std::move(pc));
        } else if (!body && pd.type != "calculated" && pd.type != "zeroGradient" && pd.type != "processor" &&
                   pd.type != "empty" && pd.type != "internal") {
            io::refuse("dynamicMesh", path + ": patch " + mesh.patches[i].name + ": point condition " + pd.type +
                                          " is not supported with " + what +
                                          " yet (fixedValue, symmetryPlane, planar symmetry, exprValue, "
                                          "calculated, zeroGradient and empty are)");
        }
    }
    polyMesh = &mesh;
    std::size_t nextExpr = 0;
    // exprValue patches take their place in the patch order of the
    // conditions (between the fixedValue and symmetry ones).
    const auto takeExpr = [&](std::size_t i) {
        if (nextExpr < exprConditions.size() && exprConditions[nextExpr].patch == static_cast<label>(i)) {
            conditions.push_back(std::move(exprConditions[nextExpr++]));
            return true;
        }
        return false;
    };
    if (symmetryPatches.empty() && !exprConditions.empty()) {
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            if (takeExpr(i)) continue;
            if (pointData.patches[i].type == "fixedValue") {
                PatchCondition pc;
                pc.pts = pts[i];
                conditions.push_back(std::move(pc));
            }
        }
    }
    if (!symmetryPatches.empty()) {
        const bool par = parallel::nRanks() > 1;
        if (par)
            shared = std::make_shared<parallel::SharedPoints>(mesh, parallel::processorPatches(mesh, c.meshExtras()));
        const MeshGeometry g = computeGeometry(mesh);
        std::vector<Vec3> normal(mesh.patches.size());
        // symmetryPlanePolyPatch::n(): the average unit face normal over all
        // processors (gAverage: the local sums in face order, reduced over
        // OpenFOAM's tree, divided by the global face count).
        // (per symmetry patch: the same list on every processor, unlike the
        // processor patches)
        const std::size_t ns = symmetryPatches.size();
        std::vector<double> nsum(3 * ns, 0.0);
        std::vector<long long> nfaces(ns, 0);
        for (std::size_t k = 0; k < ns; ++k) {
            const Patch& p = mesh.patches[static_cast<std::size_t>(symmetryPatches[k])];
            Vec3 sum{};
            for (label f = p.start; f < p.start + p.size; ++f) {
                const Vec3& a = g.faceAreas[static_cast<std::size_t>(f)];
                sum = sum + a / mag(a);
            }
            nsum[3 * k] = double(sum.x);
            nsum[3 * k + 1] = double(sum.y);
            nsum[3 * k + 2] = double(sum.z);
            nfaces[k] = p.size;
        }
        if (par) {
            nsum = treeSum(nsum);
            for (long long& n : nfaces) n = parallel::sum(n);
        }
        for (std::size_t k = 0; k < ns; ++k) {
            const auto i = static_cast<std::size_t>(symmetryPatches[k]);
            if (nfaces[k] > 0)
                normal[i] =
                    Vec3{scalar(nsum[3 * k]), scalar(nsum[3 * k + 1]), scalar(nsum[3 * k + 2])} / scalar(nfaces[k]);
        }
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const bool sym = std::find(symmetryPatches.begin(), symmetryPatches.end(), static_cast<label>(i)) !=
                             symmetryPatches.end();
            if (takeExpr(i)) continue;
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
        std::vector<char> listed(points0.size(), 0);
        std::vector<label> order;
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            if (p.type == "empty" || p.size == 0) continue;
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
            for (const auto& [e, cnt] : edges)
                if (cnt == 1) bp.insert(bp.end(), {e.first, e.second});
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
                Constraint& c = con[qi];
                const Vec3& cd = normal[i];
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
            }
        }
        if (shared) {
            // syncPointList(combineConstraintsEqOp): every copy of a shared
            // point combines the copies' constraints (pointConstraint::
            // combine, in processor order).
            auto apply = [](Constraint& x, const Vec3& cd) {
                if (x.n == 0) {
                    x.n = 1;
                    x.d = cd;
                } else if (x.n == 1) {
                    const Vec3 pn = cross(cd, x.d);
                    const scalar m = mag(pn);
                    if (m > scalar(1e-3)) {
                        x.n = 2;
                        x.d = pn / m;
                    }
                } else if (x.n == 2) {
                    if (std::abs(dot(cd, x.d)) > scalar(1e-3)) {
                        x.n = 3;
                        x.d = Vec3{};
                    }
                }
            };
            auto combine = [&](Constraint& x, const Constraint& y) {
                if (x.n == 0) {
                    x = y;
                } else if (x.n == 1) {
                    const Vec3 n = x.d;
                    x = y;
                    apply(x, n);
                } else if (x.n == 2) {
                    if (y.n == 1) {
                        apply(x, y.d);
                    } else if (y.n == 2) {
                        if (std::abs(dot(x.d, y.d)) <= scalar(1.0 - 1e-3)) {
                            x.n = 3;
                            x.d = Vec3{};
                        }
                    } else if (y.n == 3) {
                        x = y;
                    }
                }
            };
            const std::vector<label>& sp = shared->points();
            const std::vector<long long>& gid = shared->gids();
            std::vector<double> rec;  // gid, n, d per constrained shared point
            for (std::size_t k = 0; k < sp.size(); ++k) {
                const Constraint& x = con[static_cast<std::size_t>(sp[k])];
                if (x.n == 0) continue;
                rec.insert(rec.end(), {double(gid[k]), double(x.n), double(x.d.x), double(x.d.y), double(x.d.z)});
            }
            const std::vector<double> all = parallel::allGathervOf(rec);
            std::map<long long, Constraint> merged;
            for (std::size_t r = 0; r + 4 < all.size(); r += 5) {
                Constraint y;
                y.n = static_cast<int>(all[r + 1]);
                y.d = Vec3{scalar(all[r + 2]), scalar(all[r + 3]), scalar(all[r + 4])};
                combine(merged[static_cast<long long>(all[r])], y);
            }
            for (std::size_t k = 0; k < sp.size(); ++k) {
                const auto it = merged.find(gid[k]);
                if (it == merged.end()) continue;
                const auto qi = static_cast<std::size_t>(sp[k]);
                con[qi] = it->second;
                if (!listed[qi]) {
                    listed[qi] = 1;
                    order.push_back(sp[k]);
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
    if (!shared && conditions.empty() && cornerPts.empty()) return;  // (shared: collective)
    if (lastPoints.empty()) lastPoints = points0;
    bool anyExpr = false;
    for (const PatchCondition& pc : conditions) {
        if (pc.expr) {
            anyExpr = true;
            if (evaluateExpr) evaluateExpression(pc, points);
            for (std::size_t k = 0; k < pc.pts.size(); ++k) {
                const auto q = static_cast<std::size_t>(pc.pts[k]);
                points[q] = points0[q] + pc.values[k];
            }
            continue;
        }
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
    if (shared) {
        // syncUntransformedData(maxMagSqrEqOp): each shared point takes the
        // copy of its displacement of largest magnitude.
        const std::vector<label>& sp = shared->points();
        std::vector<double> d(3 * points.size(), 0.0);
        for (const label q : sp) {
            const auto qi = static_cast<std::size_t>(q);
            const Vec3 dq = points[qi] - points0[qi];
            d[3 * qi] = double(dq.x);
            d[3 * qi + 1] = double(dq.y);
            d[3 * qi + 2] = double(dq.z);
        }
        const std::vector<double> mine = d;
        shared->maxMagSqr(d, 3);
        for (const label q : sp) {
            const auto qi = static_cast<std::size_t>(q);
            if (d[3 * qi] != mine[3 * qi] || d[3 * qi + 1] != mine[3 * qi + 1] || d[3 * qi + 2] != mine[3 * qi + 2])
                points[qi] = points0[qi] + Vec3{scalar(d[3 * qi]), scalar(d[3 * qi + 1]), scalar(d[3 * qi + 2])};
        }
    }
    for (std::size_t k = 0; k < cornerPts.size(); ++k) {
        const auto qi = static_cast<std::size_t>(cornerPts[k]);
        points[qi] = points0[qi] + dot(cornerT[k], points[qi] - points0[qi]);
    }
    if (anyExpr) lastPoints = points;
}

// v1912's valuePointPatchField::evaluate puts the previous values into the
// field first, then updates the condition: pointDisplacement on the
// patch's own points is its previous values, pts() the mesh points before
// this move.
void BodyPoints::evaluateExpression(const PatchCondition& pc, std::vector<Vec3>& points) const {
    namespace ex = utilities::expr;
    for (std::size_t k = 0; k < pc.pts.size(); ++k) {
        const auto q = static_cast<std::size_t>(pc.pts[k]);
        points[q] = points0[q] + pc.values[k];
    }
    std::vector<Vec3> local(pc.pts.size());
    for (std::size_t k = 0; k < pc.pts.size(); ++k) local[k] = lastPoints[static_cast<std::size_t>(pc.pts[k])];
    ex::VolContext ec;
    ec.mesh = polyMesh;
    ec.time = time;
    ec.tool = "exprValue";
    ec.patch = static_cast<int>(pc.patch);
    ec.patchPoints = &local;
    const std::string patchName = polyMesh->patches[static_cast<std::size_t>(pc.patch)].name;
    ec.field = [this, &pc, &points, &patchName](const std::string& name, int, ex::VolValue& out) {
        if (name == "pointDisplacement") {
            out.kind = ex::Kind::vector;
            out.point = true;
            out.cells.clear();
            for (const label q : pc.pts) {
                const Vec3 d = points[static_cast<std::size_t>(q)] - points0[static_cast<std::size_t>(q)];
                out.cells.insert(out.cells.end(), {double(d.x), double(d.y), double(d.z)});
            }
            return true;
        }
        if (name.find('.') != std::string::npos) return false;  // a method suffix: tried again without
        io::refuse("dynamicMesh", "pointDisplacement patch " + patchName + ": exprValue with field " + name +
                                      " (only pointDisplacement is known to these expressions)");
    };
    ex::VolDriver driver(ec);
    driver.addVariables(pc.variables);
    const ex::VolValue r = driver.parse(pc.valueExpr);
    if (!r.point)
        throw std::runtime_error("pointDisplacement patch " + patchName + ": exprValue \"" + pc.valueExpr +
                                 "\": Expected a point field,  but found a field");
    if (r.kind != ex::Kind::vector)
        throw std::runtime_error("pointDisplacement patch " + patchName + ": exprValue \"" + pc.valueExpr +
                                 "\": The expected return type vector is different from the stored result type");
    for (std::size_t k = 0; k < pc.pts.size(); ++k)
        pc.values[k] = Vec3{scalar(r.cells[3 * k]), scalar(r.cells[3 * k + 1]), scalar(r.cells[3 * k + 2])};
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
    for (const PatchCondition& pc : conditions) {
        if (!pc.expr) continue;
        io::PatchFieldData& pd = p.patches[static_cast<std::size_t>(pc.patch)];
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value.clear();
        for (const Vec3& v : pc.values) pd.value.insert(pd.value.end(), {double(v.x), double(v.y), double(v.z)});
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
