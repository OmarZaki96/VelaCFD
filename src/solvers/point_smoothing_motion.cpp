// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's displacementPointSmoothing motion solver: the point
// displacement is smoothed by a point smoother (laplacian: the mean of the
// face centres around a boundary point and of the cell centres around an
// internal one; geometricElementTransform: each cell's points moved towards
// its dual-cell centres, rescaled to the cell's size, and the boundary
// points the same way within their faces), nPointSmootherIter times on the
// geometry of the displaced points, the point conditions applied after
// each pass. With relaxationFactors, the points of faces that fail the
// meshQuality checks fall back step by step towards the previous step's
// points (each factor the share of the new displacement), the geometry kept
// as OpenFOAM's polyMeshGeometry keeps it (faces and cells updated where
// they changed only).
//
// Point patches: the mesh patches and the extra point patches of
// constant/polyMesh/pointMesh/boundary (v2412 meshPoint patches, as
// surfaceMeshExtract -featureAngle writes them). Point conditions: slip,
// fixedValue, uniformFixedValue, solidBodyMotionDisplacement, zeroGradient, calculated,
// surfaceSlipDisplacement (projectMode nearest onto a triSurfaceMesh) and
// edgeSlipDisplacement (nearest point of an edgeMesh, the move clipped to
// velocity*deltaT).
#include "point_smoothing_motion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "../utilities/foam_octree.hpp"
#include "../utilities/foam_tri_geometry.hpp"
#include "../utilities/mesh_quality.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {
namespace {

namespace fs = std::filesystem;
namespace octree = utilities::octree;
namespace trigeom = utilities::trigeom;
constexpr scalar kSmall = 1e-15;        // OpenFOAM SMALL
constexpr scalar kRootVSmall = 1e-150;  // OpenFOAM ROOTVSMALL
constexpr scalar kVSmall = 1e-300;      // OpenFOAM VSMALL

Vec3 crossV(const Vec3& a, const Vec3& b) { return cross(a, b); }

// OpenFOAM face::areaNormal (triangles around the point average) and
// Vector::normalise.
Vec3 faceAreaNormal(const PolyMesh& m, label f, const std::vector<Vec3>& p) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    if (n == 3) return 0.5 * crossV(p[v[1]] - p[v[0]], p[v[2]] - p[v[0]]);
    Vec3 c = p[v[0]];
    for (label k = 1; k < n; ++k) c = c + p[v[k]];
    c = c / static_cast<scalar>(n);
    Vec3 a{0, 0, 0};
    for (label k = 0; k < n; ++k) {
        const Vec3& x = p[v[k]];
        const Vec3& y = p[v[(k + 1) % n]];
        a = a + 0.5 * crossV(y - x, c - x);
    }
    return a;
}
Vec3 normalised(const Vec3& v) {
    const scalar s = mag(v);
    return s < kRootVSmall ? Vec3{0, 0, 0} : v / s;
}

// tensor & vector with OpenFOAM's component order.
Vec3 apply(const Tensor& t, const Vec3& v) {
    return {t.xx * v.x + t.xy * v.y + t.xz * v.z, t.yx * v.x + t.yy * v.y + t.yz * v.z,
            t.zx * v.x + t.zy * v.y + t.zz * v.z};
}

// cell::labels and cell::edges (OpenFOAM order).
std::vector<label> cellLabels(const PolyMesh& m, const std::vector<label>& cFaces) {
    std::vector<label> out;
    for (std::size_t i = 0; i < cFaces.size(); ++i) {
        const label f = cFaces[i];
        const label* v = m.face(f);
        for (label k = 0; k < m.faceSize(f); ++k) {
            if (i == 0 || std::find(out.begin(), out.end(), v[k]) == out.end()) out.push_back(v[k]);
        }
    }
    return out;
}
std::vector<std::array<label, 2>> cellEdges(const PolyMesh& m, const std::vector<label>& cFaces) {
    std::vector<std::array<label, 2>> out;
    for (const label f : cFaces) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        for (label k = 0; k < n; ++k) {
            const std::array<label, 2> e{v[k], v[(k + 1) % n]};
            bool found = false;
            for (const auto& x : out)
                if ((x[0] == e[0] && x[1] == e[1]) || (x[0] == e[1] && x[1] == e[0])) {
                    found = true;
                    break;
                }
            if (!found) out.push_back(e);
        }
    }
    return out;
}

// A file's text, refused (as missing) in the name of the motion solver.
std::string readText(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

// v2412 triSurfaceMesh as surfaceSlipDisplacement searches it: an OBJ read
// as OBJsurfaceFormat reads it into triangles (points as listed, polygons
// fanned from their first point), in an octree over the inflated bounding
// box of the points (maxLevel 10, leaf size 10, duplicity 3), the nearest
// point by triangle::nearestPoint.
class NearestSurface {
public:
    explicit NearestSurface(const std::string& path) {
        std::istringstream in(readText(path));
        std::string line;
        while (std::getline(in, line)) {
            const auto hash = line.find('#');
            if (hash != std::string::npos) line.erase(hash);
            std::istringstream ls(line);
            std::vector<std::string> tok;
            for (std::string w; ls >> w;) tok.push_back(w);
            if (tok.size() < 2) continue;
            if (tok[0] == "v") {
                if (tok.size() < 4) throw std::runtime_error(path + ": bad vertex line: " + line);
                pts_.push_back(octree::v3(std::strtod(tok[1].c_str(), nullptr), std::strtod(tok[2].c_str(), nullptr),
                                          std::strtod(tok[3].c_str(), nullptr)));
            } else if (tok[0] == "f") {
                std::vector<label> f;
                for (std::size_t k = 1; k < tok.size(); ++k)
                    f.push_back(static_cast<label>(std::stol(tok[k].substr(0, tok[k].find('/')))) - 1);
                for (std::size_t k = 1; k + 1 < f.size(); ++k) tris_.push_back({f[0], f[k], f[k + 1]});
            }
        }
        if (tris_.empty()) throw std::runtime_error(path + ": no faces");
        for (const auto& t : tris_)
            for (label v : t)
                if (v < 0 || v >= static_cast<label>(pts_.size()))
                    throw std::runtime_error(path + ": face vertex out of range");
        tree_.build(
            octree::searchDomain(pts_), static_cast<label>(tris_.size()),
            [&](label k, const octree::Box& b) {
                const auto& t = tris_[static_cast<std::size_t>(k)];
                return trigeom::triOverlapsBox(pts_[static_cast<std::size_t>(t[0])],
                                               pts_[static_cast<std::size_t>(t[1])],
                                               pts_[static_cast<std::size_t>(t[2])], b);
            },
            10, 10, 3.0);
    }
    bool nearest(const Vec3& sample, double distSqr, Vec3& hit) const {
        const label k = tree_.findNearest(
            sample, distSqr, [&](const std::vector<label>& shapes, const Vec3& smp, double& best, label& bi) {
                for (label s2 : shapes) {
                    const auto& t = tris_[static_cast<std::size_t>(s2)];
                    const Vec3 np =
                        trigeom::triNearest(pts_[static_cast<std::size_t>(t[0])], pts_[static_cast<std::size_t>(t[1])],
                                            pts_[static_cast<std::size_t>(t[2])], smp);
                    const Vec3 d = np - smp;
                    const double dd = std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z);
                    if (dd * dd < best) {
                        best = dd * dd;
                        bi = s2;
                        hit_ = np;
                    }
                }
            });
        if (k < 0) return false;
        hit = hit_;
        return true;
    }

private:
    std::vector<Vec3> pts_;
    std::vector<std::array<label, 3>> tris_;
    octree::Tree tree_;
    mutable Vec3 hit_{};
};

// v2412 edgeSlipDisplacement's edge tree: an edgeMesh (.eMesh: points then
// edges), an octree over the inflated bounding box of its points (maxLevel
// 8, leaf size 10, duplicity 3), edges in the boxes their segment meets,
// the nearest point by line::nearestDist.
class NearestEdges {
public:
    explicit NearestEdges(const std::string& path) {
        std::string text = readText(path);
        // Past the FoamFile header, without comments or brackets.
        const auto h = text.find("FoamFile");
        if (h != std::string::npos) text.erase(0, text.find('}', h) + 1);
        std::string clean;
        for (std::size_t i = 0; i < text.size(); ++i) {
            if (text.compare(i, 2, "//") == 0) {
                i = text.find('\n', i);
                if (i == std::string::npos) break;
            } else if (text.compare(i, 2, "/*") == 0) {
                i = text.find("*/", i);
                if (i == std::string::npos) break;
                ++i;
            } else {
                clean += (text[i] == '(' || text[i] == ')') ? ' ' : text[i];
            }
        }
        std::istringstream in(clean);
        std::string w;
        auto next = [&]() {
            if (!(in >> w)) throw std::runtime_error(path + ": truncated edgeMesh");
            return w;
        };
        const long nP = std::stol(next());
        for (long i = 0; i < nP; ++i) {
            const double x = std::strtod(next().c_str(), nullptr);
            const double y = std::strtod(next().c_str(), nullptr);
            const double z = std::strtod(next().c_str(), nullptr);
            pts_.push_back(octree::v3(x, y, z));
        }
        const long nE = std::stol(next());
        for (long i = 0; i < nE; ++i) {
            const label a = static_cast<label>(std::stol(next()));
            const label b = static_cast<label>(std::stol(next()));
            if (a < 0 || b < 0 || a >= static_cast<label>(nP) || b >= static_cast<label>(nP))
                throw std::runtime_error(path + ": edge point out of range");
            edges_.push_back({a, b});
        }
        if (edges_.empty()) throw std::runtime_error(path + ": no edges");
        tree_.build(
            octree::searchDomain(pts_), static_cast<label>(edges_.size()),
            [&](label k, const octree::Box& b) {
                const auto& e = edges_[static_cast<std::size_t>(k)];
                return b.intersectsSegment(pts_[static_cast<std::size_t>(e[0])], pts_[static_cast<std::size_t>(e[1])]);
            },
            8, 10, 3.0);
    }
    bool nearest(const Vec3& sample, double distSqr, Vec3& hit) const {
        const label k = tree_.findNearest(
            sample, distSqr, [&](const std::vector<label>& shapes, const Vec3& p, double& best, label& bi) {
                for (label s2 : shapes) {
                    const auto& e = edges_[static_cast<std::size_t>(s2)];
                    const Vec3& a = pts_[static_cast<std::size_t>(e[0])];
                    const Vec3& b = pts_[static_cast<std::size_t>(e[1])];
                    const Vec3 v = b - a;
                    const Vec3 w = p - a;
                    const scalar c1 = v.x * w.x + v.y * w.y + v.z * w.z;
                    Vec3 pb;
                    if (c1 <= 0) {
                        pb = a;
                    } else {
                        const scalar c2 = v.x * v.x + v.y * v.y + v.z * v.z;
                        if (c2 <= c1) {
                            pb = b;
                        } else {
                            const scalar f = c1 / c2;
                            pb = Vec3{a.x + f * v.x, a.y + f * v.y, a.z + f * v.z};
                        }
                    }
                    const Vec3 d = p - pb;
                    const double dd = std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z);
                    if (dd * dd < best) {
                        best = dd * dd;
                        bi = s2;
                        hit_ = pb;
                    }
                }
            });
        if (k < 0) return false;
        hit = hit_;
        return true;
    }
    // pointAttractionDisplacement's point tree: the nearest edgeMesh point
    // (treeDataPoint: magSqr distance), built on first use.
    bool nearestPoint(const Vec3& sample, double distSqr, Vec3& hit) const {
        if (pointTree_.empty())
            pointTree_.build(
                octree::searchDomain(pts_), static_cast<label>(pts_.size()),
                [&](label k, const octree::Box& b) { return b.contains(pts_[static_cast<std::size_t>(k)]); }, 8, 10,
                3.0);
        const label k = pointTree_.findNearest(
            sample, distSqr, [&](const std::vector<label>& shapes, const Vec3& p, double& best, label& bi) {
                for (label s2 : shapes) {
                    const Vec3 d = pts_[static_cast<std::size_t>(s2)] - p;
                    const double dd = double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z;
                    if (dd < best) {
                        best = dd;
                        bi = s2;
                    }
                }
            });
        if (k < 0) return false;
        hit = pts_[static_cast<std::size_t>(k)];
        return true;
    }

private:
    std::vector<Vec3> pts_;
    std::vector<std::array<label, 2>> edges_;
    octree::Tree tree_;
    mutable octree::Tree pointTree_;
    mutable Vec3 hit_{};
};

// OpenFOAM v2412 cellPointConnectivity: for each cell and each of its
// points (cell::labels order), the points joined to it by the cell's edges
// and the faces between them, in turn around the point.
struct CellPointConnectivity {
    std::vector<std::vector<std::vector<label>>> points, faces;
    CellPointConnectivity(const PolyMesh& m, const std::vector<std::vector<label>>& cells) {
        points.resize(cells.size());
        faces.resize(cells.size());
        using L = std::vector<label>;
        for (std::size_t ci = 0; ci < cells.size(); ++ci) {
            const L& cF = cells[ci];
            const L cP = cellLabels(m, cF);
            const auto cE = cellEdges(m, cF);
            std::vector<std::pair<label, label>> pointLabelIdx(cP.size());
            for (std::size_t k = 0; k < cP.size(); ++k) pointLabelIdx[k] = {cP[k], static_cast<label>(k)};
            std::sort(pointLabelIdx.begin(), pointLabelIdx.end());
            std::vector<L> eLE(2 * cE.size(), L(3, -1));
            for (std::size_t e = 0; e < cE.size(); ++e) {
                eLE[2 * e] = {cE[e][0], cE[e][1], static_cast<label>(e)};
                eLE[2 * e + 1] = {cE[e][1], cE[e][0], -static_cast<label>(e) - 1};
            }
            std::sort(eLE.begin(), eLE.end());
            std::vector<L> eLF;
            for (std::size_t fi = 0; fi < cF.size(); ++fi) {
                const label f = cF[fi];
                const label* v = m.face(f);
                const label n = m.faceSize(f);
                const int owner = m.owner[static_cast<std::size_t>(f)] == static_cast<label>(ci) ? 1 : 0;
                for (label k = 0; k < n; ++k)
                    eLF.push_back({v[(k + owner) % n], v[(k + (owner ? 0 : 1)) % n], static_cast<label>(fi)});
            }
            std::sort(eLF.begin(), eLF.end());
            std::vector<L> edgeFace(cE.size()), faceEdge(cF.size());
            for (std::size_t I = 0; I < eLF.size(); ++I) {
                const label eIdx = eLE[I][2];
                const label absE = eIdx >= 0 ? eIdx : -eIdx - 1;
                const label absF = eLF[I][2];
                const label fIdx = eIdx >= 0 ? absF : -absF - 1;
                edgeFace[static_cast<std::size_t>(absE)].push_back(fIdx);
                faceEdge[static_cast<std::size_t>(absF)].push_back(eIdx);
            }
            std::vector<std::array<label, 4>> pe;
            for (std::size_t e = 0; e < cE.size(); ++e) {
                const label f0 = edgeFace[e][0], f1 = edgeFace[e][1];
                const label a0 = f0 >= 0 ? f0 : -f0 - 1, a1 = f1 >= 0 ? f1 : -f1 - 1;
                const bool order = f0 > f1;
                const label ab[2] = {a0, a1};
                pe.push_back({cE[e][0], static_cast<label>(e), ab[order ? 1 : 0], ab[order ? 0 : 1]});
                pe.push_back({cE[e][1], static_cast<label>(e), ab[order ? 0 : 1], ab[order ? 1 : 0]});
            }
            std::sort(pe.begin(), pe.end());
            std::vector<L> pEdges(cP.size());
            std::vector<std::vector<std::pair<label, label>>> pFacePairs(cP.size());
            {
                std::size_t I = 0;
                label old = pe[0][0];
                for (const auto& x : pe) {
                    if (old != x[0]) {
                        ++I;
                        old = x[0];
                    }
                    const std::size_t pi = static_cast<std::size_t>(pointLabelIdx[I].second);
                    pEdges[pi].push_back(x[1]);
                    pFacePairs[pi].push_back({x[2], x[3]});
                }
            }
            points[ci].resize(cP.size());
            faces[ci].resize(cP.size());
            for (std::size_t pi = 0; pi < cP.size(); ++pi) {
                auto& fp = pFacePairs[pi];
                L& ed = pEdges[pi];
                L fIdx{fp[0].first};
                for (std::size_t a = 1; a < fp.size(); ++a) {
                    for (std::size_t b = a; b < fp.size(); ++b) {
                        if (fp[a - 1].second == fp[b].first) {
                            std::swap(ed[a], ed[b]);
                            std::swap(fp[a], fp[b]);
                            break;
                        }
                    }
                    fIdx.push_back(fp[a].first);
                }
                L& pp = points[ci][pi];
                L& ff = faces[ci][pi];
                pp.resize(fIdx.size());
                for (std::size_t k = 0; k < ed.size() && k < pp.size(); ++k) {
                    const auto& e = cE[static_cast<std::size_t>(ed[k])];
                    pp[k] = e[e[0] == cP[pi] ? 1 : 0];
                }
                ff.resize(fIdx.size());
                for (std::size_t k = 0; k < fIdx.size(); ++k) ff[k] = cF[static_cast<std::size_t>(fIdx[k])];
            }
        }
    }
};

class PointSmoothingMotion final : public LaplacianMotion {
public:
    // ctx: displacementLaplacian (the cell displacement's mesh), else null.
    PointSmoothingMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0, const io::Case& c,
                         const std::string& startTime, const fv::MeshMotion& motion, const fv::FvContext* ctx);
    const std::vector<Vec3>* pointDisplacement() const override { return &pd_; }
    bool setPointDisplacement(const std::vector<Vec3>& d) override;
    bool usesContext() const override { return laplacian_; }
    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                bool finalIter, const MotionSolveServices& services) override;
    std::vector<io::FieldData> writeData() const override;
    std::string description() const override {
        return laplacian_ ? "displacementLaplacian (diffusivity uniform; v2412 point conditions)"
                          : "displacementPointSmoothing (" + smootherName_ + ")";
    }

private:
    struct PointPatch {
        std::string name, type;
        bool meshPoint = false;
        label polyPatch = -1;              // mesh patch (facePointPatch), -1 for meshPoint
        std::vector<label> points;         // mesh points (OpenFOAM meshPoints order)
        std::vector<Vec3> constraintDirs;  // meshPoint: the constraints' directions
        std::vector<Vec3> value;
        std::unique_ptr<fv::Function1<Vec3>> uniformValue;
        // solidBodyMotionDisplacement: the motion of the patch's points0.
        std::unique_ptr<fv::SolidBodyMotionFunction> sbmf;
        bool fixed() const {
            return type == "fixedValue" || type == "uniformFixedValue" || type == "solidBodyMotionDisplacement";
        }
        // The values of the time-dependent fixed conditions at time t.
        void setValues(double t, const std::vector<Vec3>& points0) {
            if (uniformValue) value.assign(points.size(), uniformValue->value(t));
            if (sbmf) {
                // transformPoints(SBMF.transformation(), localPoints0) - localPoints0
                const fv::RigidTransform tr = sbmf->transformation(t);
                for (std::size_t k = 0; k < points.size(); ++k) {
                    const Vec3& x0 = points0[static_cast<std::size_t>(points[k])];
                    value[k] = tr.apply(x0) - x0;
                }
            }
        }
        std::unique_ptr<NearestSurface> surface;  // surfaceSlipDisplacement
        std::unique_ptr<NearestEdges> edges;      // edgeSlipDisplacement, pointAttraction
        bool attraction = false;                  // pointAttraction: the nearest edgeMesh point
        Vec3 velocity{};                          // edgeSlipDisplacement, pointAttraction
        bool updated = false;                     // pointPatchField::updated()
    };
    void evaluate(const PolyMesh& mesh, double t, double deltaT);
    void updateCoeffs(PointPatch& pp, double t, double deltaT);
    std::vector<Vec3> patchNormals(const PolyMesh& mesh, const PointPatch& pp) const;
    void markAffectedFaces(const std::vector<char>& changed, std::vector<char>& affected) const;
    std::vector<label> toList(const std::vector<char>& f) const;
    void correctGeometry(const std::vector<Vec3>& p, const std::vector<label>& faces);
    void smooth(const std::vector<label>& faces, const std::vector<Vec3>& current);
    void smoothLaplacian(const std::vector<label>& faces, const std::vector<Vec3>& current);
    void smoothGeometric(const std::vector<label>& faces, const std::vector<Vec3>& current);
    void relax(const PolyMesh& mesh);
    void projectionReach(const PolyMesh& mesh);
    void updateAllCoeffs(double t, double deltaT);
    std::vector<Vec3> laplacianPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                      bool finalIter, const MotionSolveServices& services);

    // displacementLaplacian (diffusivity uniform) with these point
    // conditions: the cell displacement, cellMotion (fixed) on the patches
    // marked in cellMotionPatch_, zeroGradient elsewhere.
    bool laplacian_ = false;
    const fv::FvContext* ctx_ = nullptr;
    std::unique_ptr<fv::VolField<Vec3>> cellDisp_;
    std::vector<char> cellMotionPatch_;

    PolyMesh mesh_;  // topology (points: the working copy for the checks)
    std::vector<std::vector<label>> cells_;
    std::vector<std::vector<label>> pointCells_;
    std::vector<Vec3> points0_, pd_, relaxed_;
    MeshGeometry geo_;  // polyMeshGeometry
    std::vector<PointPatch> patches_;
    std::string smootherName_;
    label nIter_ = 1;
    scalar transformation_ = 0;
    std::vector<scalar> relaxationFactors_;
    utilities::quality::Controls quality_;
    std::vector<char> facesToMove_;
    double projectLen_ = 0;
    std::unique_ptr<CellPointConnectivity> connectivity_;
    io::FieldData pointData_;

    // Decomposed runs: the processor patches, the points shared with other
    // processors and, per face, whether it is a processor face (which the
    // smoother counts as internal, as v2412's isInternalOrProcessorFace).
    std::vector<parallel::ProcessorPatch> procs_;
    std::unique_ptr<parallel::SharedPoints> shared_;
    std::vector<char> procFace_;
    bool internalOrProcessor(label f) const {
        return f < mesh_.nInternalFaces() || (!procFace_.empty() && procFace_[static_cast<std::size_t>(f)]);
    }
    // syncTools::syncPointList with plusEqOp / orEqOp, and
    // pointConstraints::syncUntransformedData with maxMagSqrEqOp.
    void syncSum(std::vector<Vec3>& v) const;
    void syncSum(std::vector<label>& v) const;
    void syncOr(std::vector<char>& v) const;
    void syncMaxMagSqr(std::vector<Vec3>& v) const;
};

void PointSmoothingMotion::syncSum(std::vector<Vec3>& v) const {
    if (!shared_) return;
    std::vector<double> d(3 * v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        d[3 * i] = v[i].x;
        d[3 * i + 1] = v[i].y;
        d[3 * i + 2] = v[i].z;
    }
    shared_->sum(d, 3);
    for (std::size_t i = 0; i < v.size(); ++i)
        v[i] =
            Vec3{static_cast<scalar>(d[3 * i]), static_cast<scalar>(d[3 * i + 1]), static_cast<scalar>(d[3 * i + 2])};
}

void PointSmoothingMotion::syncSum(std::vector<label>& v) const {
    if (!shared_) return;
    std::vector<double> d(v.begin(), v.end());
    shared_->sum(d, 1);
    for (std::size_t i = 0; i < v.size(); ++i) v[i] = static_cast<label>(std::llround(d[i]));
}

void PointSmoothingMotion::syncOr(std::vector<char>& v) const {
    if (shared_) shared_->orFlags(v);
}

void PointSmoothingMotion::syncMaxMagSqr(std::vector<Vec3>& v) const {
    if (!shared_) return;
    std::vector<double> d(3 * v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        d[3 * i] = v[i].x;
        d[3 * i + 1] = v[i].y;
        d[3 * i + 2] = v[i].z;
    }
    shared_->maxMagSqr(d, 3);
    for (std::size_t i = 0; i < v.size(); ++i)
        v[i] =
            Vec3{static_cast<scalar>(d[3 * i]), static_cast<scalar>(d[3 * i + 1]), static_cast<scalar>(d[3 * i + 2])};
}

PointSmoothingMotion::PointSmoothingMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0, const io::Case& c,
                                           const std::string& startTime, const fv::MeshMotion& motion,
                                           const fv::FvContext* ctx)
    : laplacian_(ctx != nullptr), ctx_(ctx), mesh_(mesh), points0_(points0), relaxed_(mesh.points) {
    const std::string solverName = laplacian_ ? "displacementLaplacian" : "displacementPointSmoothing";
    const io::Dictionary& coeffs = motion.coeffs();
    if (laplacian_) {
        std::string dname;
        try {
            dname = coeffs.get<std::string>("diffusivity");
        } catch (const std::exception&) {
            dname = "this diffusivity";
            if (const io::Entry* de = coeffs.findEntry("diffusivity")) io::markAllUsed(*de);
        }
        if (dname != "uniform")
            io::refuse("dynamicMesh", coeffs.path() + "/diffusivity: " + dname +
                                          " with v2412 feature-edge point conditions is not supported yet "
                                          "(uniform is)");
    }
    smootherName_ = laplacian_ ? std::string() : coeffs.get<std::string>("pointSmoother");
    if (laplacian_) {
    } else if (smootherName_ == "geometricElementTransform") {
        transformation_ = coeffs.get<scalar>("transformationParameter");
    } else if (smootherName_ != "laplacian") {
        io::refuse("dynamicMesh", coeffs.path() + "/pointSmoother: " + smootherName_ +
                                      " is not supported yet (laplacian and geometricElementTransform are)");
    }
    nIter_ = laplacian_ ? 0 : coeffs.get<label>("nPointSmootherIter");
    if (!laplacian_ && coeffs.found("relaxationFactors")) {
        relaxationFactors_ = coeffs.get<std::vector<scalar>>("relaxationFactors");
        const io::Dictionary* q = coeffs.findDict("meshQuality");
        if (!q) throw std::runtime_error(coeffs.path() + ": relaxationFactors need a meshQuality dictionary");
        quality_ = utilities::quality::readControls(*q);
        io::markAllUsed(*coeffs.findEntry("meshQuality"));
    }
    if (parallel::nRanks() > 1) {
        if (!laplacian_ && smootherName_ != "laplacian")
            io::refuse("dynamicMesh", "motionSolver displacementPointSmoothing with the " + smootherName_ +
                                          " smoother in a decomposed run is not supported yet (laplacian is)");
        if (!relaxationFactors_.empty())
            io::refuse("dynamicMesh",
                       "motionSolver displacementPointSmoothing with relaxationFactors in a decomposed run is not "
                       "supported yet");
        procs_ = parallel::processorPatches(mesh, c.meshExtras());
        for (const parallel::ProcessorPatch& pp : procs_)
            if (mesh.patches[static_cast<std::size_t>(pp.patchi)].type != "processor")
                io::refuse("dynamicMesh", "motionSolver " + solverName + " with the " +
                                              mesh.patches[static_cast<std::size_t>(pp.patchi)].type + " patch " +
                                              mesh.patches[static_cast<std::size_t>(pp.patchi)].name +
                                              " in a decomposed run is not supported yet (processor patches are)");
        shared_ = std::make_unique<parallel::SharedPoints>(mesh, procs_);
        procFace_.assign(static_cast<std::size_t>(mesh.nFaces()), 0);
        for (const parallel::ProcessorPatch& pp : procs_)
            for (label f = pp.start; f < pp.start + pp.size; ++f) procFace_[static_cast<std::size_t>(f)] = 1;
    }
    const bool moveInternal = laplacian_ || coeffs.getOrDefault<bool>("moveInternalFaces", true);
    facesToMove_.assign(static_cast<std::size_t>(mesh.nFaces()), 0);
    for (label f = moveInternal ? 0 : mesh.nInternalFaces(); f < mesh.nFaces(); ++f) facesToMove_[f] = 1;

    for (const Patch& p : mesh.patches)
        if ((p.type == "empty" || p.type == "wedge") && p.size > 0)
            io::refuse("dynamicMesh",
                       solverName + " on a 2-D mesh (" + p.type + " patch " + p.name + ") is not supported yet");
    cells_ = utilities::quality::cellFaces(mesh);
    pointCells_.resize(static_cast<std::size_t>(mesh.nPoints()));
    for (std::size_t ci = 0; ci < cells_.size(); ++ci) {
        std::vector<label> pts;
        for (label f : cells_[ci]) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) pts.push_back(v[k]);
        }
        std::sort(pts.begin(), pts.end());
        pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
        for (label p : pts) pointCells_[static_cast<std::size_t>(p)].push_back(static_cast<label>(ci));
    }
    geo_ = computeGeometry(mesh);
    if (smootherName_ == "geometricElementTransform")
        connectivity_ = std::make_unique<CellPointConnectivity>(mesh, cells_);

    // Point patches: the mesh's, then constant/polyMesh/pointMesh/boundary's extra ones.
    std::vector<io::PatchInfo> infos = c.meshExtras().patches;
    std::vector<label> sizes;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        PointPatch pp;
        pp.name = mesh.patches[i].name;
        pp.polyPatch = static_cast<label>(i);
        std::vector<char> seen(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (label f = mesh.patches[i].start; f < mesh.patches[i].start + mesh.patches[i].size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (!seen[v[k]]) {
                    seen[v[k]] = 1;
                    pp.points.push_back(v[k]);
                }
        }
        sizes.push_back(static_cast<label>(pp.points.size()));
        patches_.push_back(std::move(pp));
    }
    // The processor's own in a decomposed run (decomposePar splits it).
    const fs::path pmb = fs::path(c.dataDir()) / "constant" / "polyMesh" / "pointMesh" / "boundary";
    if (fs::exists(pmb)) {
        for (io::PointBoundaryPatch& bp : io::readPointMeshBoundary(pmb.string())) {
            const std::string& name = bp.name;
            const std::string type = bp.dict.get<std::string>("type");
            const auto it =
                std::find_if(patches_.begin(), patches_.end(), [&](const PointPatch& q) { return q.name == name; });
            if (it != patches_.end()) continue;  // a mesh patch
            if (type != "meshPoint")
                io::refuse("dynamicMesh", pmb.string() + ": point patch " + name + " of type " + type +
                                              " is not supported yet (meshPoint is)");
            PointPatch pp;
            pp.name = name;
            pp.meshPoint = true;
            pp.points = std::move(bp.meshPoints);
            for (const auto& x : bp.constraints) pp.constraintDirs.push_back(x.second);
            io::PatchInfo info;
            info.name = name;
            info.type = "meshPoint";
            infos.push_back(info);
            sizes.push_back(static_cast<label>(pp.points.size()));
            patches_.push_back(std::move(pp));
        }
    }
    const std::string path = c.dataDir() + "/" + startTime + "/pointDisplacement";
    pointData_ = io::readField(path, &infos, &sizes, mesh.nPoints(), c.parseOptions());
    if (pointData_.nComponents != 3) throw std::runtime_error(path + ": expected a pointVectorField");
    {
        const std::vector<double> v = pointData_.internalValues(static_cast<std::size_t>(mesh.nPoints()));
        pd_.resize(static_cast<std::size_t>(mesh.nPoints()));
        for (std::size_t i = 0; i < pd_.size(); ++i)
            pd_[i] = Vec3{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]),
                          static_cast<scalar>(v[3 * i + 2])};
    }
    for (std::size_t i = 0; i < patches_.size(); ++i) {
        PointPatch& pp = patches_[i];
        const io::PatchFieldData& d = pointData_.patches[i];
        pp.type = d.type;
        if (pp.polyPatch >= 0) {
            const std::string& mt = mesh.patches[static_cast<std::size_t>(pp.polyPatch)].type;
            if (mt == "processor") {
                // processorPointPatchField: nothing of its own (the shared
                // points are synchronised by pointConstraints).
                if (pp.type != "processor" && pp.type != "calculated")
                    throw std::runtime_error(path + ": patch " + pp.name +
                                             " of type processor needs a processor "
                                             "condition, not " +
                                             pp.type);
                pp.type = "processor";
                continue;
            }
            if (mt != "patch" && mt != "wall")
                io::refuse("dynamicMesh", path + ": displacementPointSmoothing with a " + mt + " patch (" + pp.name +
                                              ") is not supported yet");
        }
        if (pp.type == "fixedValue") {
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            pp.value.resize(pp.points.size());
            for (std::size_t k = 0; k < pp.value.size(); ++k)
                pp.value[k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                   static_cast<scalar>(v[3 * k + 2])};
        } else if (pp.type == "uniformFixedValue") {
            pp.uniformValue = fv::Function1<Vec3>::New("uniformValue", d.dict);
            pp.value.assign(pp.points.size(), Vec3{0, 0, 0});
        } else if (pp.type == "solidBodyMotionDisplacement") {
            pp.sbmf = fv::SolidBodyMotionFunction::New(d.dict.get<std::string>("solidBodyMotionFunction"), d.dict,
                                                       c.dataDir());
            pp.value.assign(pp.points.size(), Vec3{0, 0, 0});
            if (const io::Entry* v = d.dict.findEntry("value")) v->markUsed();
        } else if (pp.type == "surfaceSlipDisplacement") {
            const std::string where = path + "/" + pp.name;
            for (const char* k : {"frozenPointsZone", "scale", "wedgePlane"})
                if (d.dict.found(k))
                    io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement " + k + " is not supported yet");
            const std::string mode = d.dict.get<std::string>("projectMode");
            if (mode != "nearest")
                io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement projectMode " + mode +
                                              " with displacementPointSmoothing is not supported yet (nearest is)");
            const io::Dictionary* g = d.dict.findDict("geometry");
            if (!g) throw std::runtime_error(where + ": surfaceSlipDisplacement needs a geometry dictionary");
            const std::vector<std::string> names = g->keys();
            if (names.size() != 1)
                io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement with " + std::to_string(names.size()) +
                                              " geometry surfaces is not supported yet (one is)");
            const io::Dictionary& sd = *g->findDict(names[0]);
            const std::string st = sd.get<std::string>("type");
            if (st != "triSurfaceMesh")
                io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement geometry type " + st +
                                              " is not supported yet (triSurfaceMesh is)");
            const std::string file = sd.get<std::string>("file");
            if (file.size() < 4 || file.substr(file.size() - 4) != ".obj")
                io::refuse("dynamicMesh", where + ": surfaceSlipDisplacement surface " + file +
                                              " is not supported yet (OBJ files are)");
            pp.surface = std::make_unique<NearestSurface>(c.dir() + "/constant/triSurface/" + file);
            io::markAllUsed(*d.dict.findEntry("geometry"));
            // v2412 reads no velocity for this condition.
            if (d.dict.found("velocity")) io::markAllUsed(*d.dict.findEntry("velocity"));
        } else if (pp.type == "edgeSlipDisplacement" || pp.type == "pointAttraction") {
            const std::string where = path + "/" + pp.name;
            if (d.dict.found("frozenPointsZone"))
                io::refuse("dynamicMesh", where + ": " + pp.type + " frozenPointsZone is not supported yet");
            const std::string file = d.dict.get<std::string>("file");
            if (fs::exists(fs::path(c.dir()) / "constant" / "extendedFeatureEdgeMesh" / file))
                io::refuse("dynamicMesh", where + ": " + pp.type + " from an extendedFeatureEdgeMesh (" + file +
                                              ") is not supported yet (constant/triSurface edgeMesh files are)");
            pp.edges = std::make_unique<NearestEdges>(c.dir() + "/constant/triSurface/" + file);
            pp.velocity = d.dict.get<Vec3>("velocity");
            pp.attraction = pp.type == "pointAttraction";
        } else if (pp.type != "slip" && pp.type != "zeroGradient" && pp.type != "calculated") {
            io::refuse("dynamicMesh", path + ": point condition " + pp.type + " on " + pp.name +
                                          " with displacementPointSmoothing is not supported yet (slip, fixedValue, "
                                          "uniformFixedValue, solidBodyMotionDisplacement, zeroGradient, calculated, "
                                          "surfaceSlipDisplacement, "
                                          "edgeSlipDisplacement and pointAttraction are)");
        }
    }
    if (!laplacian_) return;
    // The cell displacement: its start-time file (cellMotion: fixed from
    // the point values; zeroGradient), as v2412 reads it.
    if (!c.hasField("cellDisplacement", startTime))
        io::refuse("dynamicMesh", c.dataDir() + "/" + startTime +
                                      "/cellDisplacement: displacementLaplacian with v2412 feature-edge point "
                                      "conditions needs the cell displacement file");
    const io::FieldData cd = c.readField("cellDisplacement", startTime);
    if (cd.nComponents != 3) throw std::runtime_error(startTime + "/cellDisplacement: expected a volVectorField");
    std::vector<fv::PatchFieldSpec<Vec3>> specs(mesh.patches.size());
    cellMotionPatch_.assign(mesh.patches.size(), 0);
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        if (i >= cd.patches.size()) throw std::runtime_error(startTime + "/cellDisplacement: too few patches");
        const std::string& ct = cd.patches[i].type;
        specs[i].fieldName = "cellDisplacement";
        if (mesh.patches[i].type == "processor") continue;  // the coupled condition
        if (ct == "cellMotion") {
            cellMotionPatch_[i] = 1;
            specs[i].type = "fixedValue";
            specs[i].value.assign(static_cast<std::size_t>(mesh.patches[i].size), Vec3{0, 0, 0});
        } else if (ct == "zeroGradient") {
            specs[i].type = "zeroGradient";
        } else {
            io::refuse("dynamicMesh", startTime + "/cellDisplacement: patch " + mesh.patches[i].name + ": " + ct +
                                          " with v2412 feature-edge point conditions is not supported yet "
                                          "(cellMotion and zeroGradient are)");
        }
    }
    std::vector<Vec3> cells(static_cast<std::size_t>(ctx_->nCells()), Vec3{0, 0, 0});
    const std::vector<double> v = cd.internalValues(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i)
        cells[i] =
            Vec3{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]), static_cast<scalar>(v[3 * i + 2])};
    cellDisp_ = std::make_unique<fv::VolField<Vec3>>(*ctx_, "cellDisplacement", std::move(cells), specs);
}

bool PointSmoothingMotion::setPointDisplacement(const std::vector<Vec3>& d) {
    if (d.size() != pd_.size()) return false;
    pd_ = d;
    // operator==: the fixed conditions' values too.
    for (PointPatch& pp : patches_) {
        if (!pp.fixed()) continue;
        for (std::size_t k = 0; k < pp.points.size(); ++k) pp.value[k] = pd_[static_cast<std::size_t>(pp.points[k])];
    }
    return true;
}

// mesh.bounds().mag() of the current points (the projection reach).
void PointSmoothingMotion::projectionReach(const PolyMesh& mesh) {
    Vec3 lo{std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max()};
    Vec3 hi = -1 * lo;
    for (const Vec3& p : mesh.points) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    if (parallel::nRanks() > 1) {
        // boundBox of a polyMesh reduces over the processors.
        scalar b[6] = {-lo.x, -lo.y, -lo.z, hi.x, hi.y, hi.z};
        parallel::max(b, 6);
        lo = Vec3{-b[0], -b[1], -b[2]};
        hi = Vec3{b[3], b[4], b[5]};
    }
    const Vec3 span = hi - lo;
    projectLen_ = std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
}

// pointDisplacement.boundaryFieldRef().updateCoeffs() in patch order: the
// fixed conditions put their values in the field (valuePointPatchField),
// the slip-displacement ones project.
void PointSmoothingMotion::updateAllCoeffs(double t, double deltaT) {
    for (PointPatch& pp : patches_) {
        if (pp.surface || pp.edges) {
            updateCoeffs(pp, t, deltaT);
            continue;
        }
        if (!pp.fixed()) continue;
        pp.setValues(t, points0_);
        for (std::size_t k = 0; k < pp.points.size(); ++k) pd_[static_cast<std::size_t>(pp.points[k])] = pp.value[k];
    }
}

// displacementLaplacianFvMotionSolver::solve() and curPoints() (v2412):
// the point conditions' updateCoeffs, the cellMotion face values
// (face::average of the point displacement on the current points), the
// Laplacian of the cell displacement, its interpolation to the points
// (volPointInterpolation; then pointConstraints::constrain evaluates the
// conditions, which only reset the updated flags of the projecting ones),
// and, the point field having more patches than the cell field, one more
// evaluation of the conditions (the projections again).
std::vector<Vec3> PointSmoothingMotion::laplacianPoints(const PolyMesh& mesh, double t, double deltaT,
                                                        const fv::FvSchemes& schemes, bool finalIter,
                                                        const MotionSolveServices& services) {
    projectionReach(mesh);
    updateAllCoeffs(t, deltaT);
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        if (!cellMotionPatch_[i]) continue;
        const Patch& p = mesh.patches[i];
        std::vector<Vec3> fvals(static_cast<std::size_t>(p.size));
        for (label k = 0; k < p.size; ++k) {
            const label f = p.start + k;
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            const auto P = [&](label j) { return mesh.points[static_cast<std::size_t>(v[j])]; };
            const auto F = [&](label j) { return pd_[static_cast<std::size_t>(v[j])]; };
            if (n == 3) {
                fvals[static_cast<std::size_t>(k)] = (scalar(1) / scalar(3)) * ((F(0) + F(1)) + F(2));
                continue;
            }
            Vec3 centre{0, 0, 0}, cf{0, 0, 0};
            for (label j = 0; j < n; ++j) {
                centre += P(j);
                cf += F(j);
            }
            centre /= scalar(n);
            cf /= scalar(n);
            scalar sumA = 0;
            Vec3 sumAf{0, 0, 0};
            for (label j = 0; j < n; ++j) {
                const Vec3 ttcf = (F(j) + F((j + 1) % n)) + cf;
                const scalar ta = mag(cross(P(j) - centre, P((j + 1) % n) - centre));
                sumA += ta;
                sumAf += ta * ttcf;
            }
            fvals[static_cast<std::size_t>(k)] = sumA > kVSmall ? sumAf / (3 * sumA) : cf;
        }
        auto* mp = dynamic_cast<fv::MixedPatchField<Vec3>*>(&cellDisp_->patchField(static_cast<label>(i)));
        if (!mp) throw std::logic_error("displacementLaplacian: cellMotion patch is not a fixed patch");
        mp->refValue().assign(fvals);
    }
    cellDisp_->correctBoundaryConditions();
    fv::surfaceScalarField gamma(*ctx_, "diffusivity", scalar(1));
    fv::FvMatrix<Vec3> eqn =
        fv::fvm::laplacian(gamma, *cellDisp_, schemes.laplacian("laplacian(diffusivity,cellDisplacement)"),
                           schemes.grad("grad(cellDisplacement)"));
    services.log(eqn.solve(services.solver(std::string("cellDisplacement") + (finalIter ? "Final" : ""))));
    cellDisp_->correctBoundaryConditions();
    {
        const functionObjects::CellPointInterpolation interp =
            procs_.empty() ? functionObjects::CellPointInterpolation(mesh)
                           : functionObjects::CellPointInterpolation(mesh, procs_);
        pd_ = interp.pointValues(*cellDisp_);
    }
    // pointConstraints::constrain: correctBoundaryConditions, the shared
    // points' largest copy (no corner constraints from plain and meshPoint
    // patches); then, the point field having more patches than the cell
    // field, correctBoundaryConditions once more.
    evaluate(mesh, t, deltaT);
    syncMaxMagSqr(pd_);
    if (patches_.size() != mesh.patches.size()) evaluate(mesh, t, deltaT);
    std::vector<Vec3> p(pd_.size());
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = points0_[i] + pd_[i];
    return p;
}

// facePointPatch::pointNormals (PrimitivePatch: the face unit normals
// around each point, summed and normalised) or meshPointPatch's.
std::vector<Vec3> PointSmoothingMotion::patchNormals(const PolyMesh& mesh, const PointPatch& pp) const {
    if (pp.meshPoint) return pp.constraintDirs;
    const Patch& p = mesh.patches[static_cast<std::size_t>(pp.polyPatch)];
    std::vector<label> local(static_cast<std::size_t>(mesh.nPoints()), -1);
    for (std::size_t k = 0; k < pp.points.size(); ++k)
        local[static_cast<std::size_t>(pp.points[k])] = static_cast<label>(k);
    std::vector<Vec3> n(pp.points.size(), Vec3{0, 0, 0});
    for (label f = p.start; f < p.start + p.size; ++f) {
        const Vec3 u = normalised(faceAreaNormal(mesh, f, mesh.points));
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            Vec3& x = n[static_cast<std::size_t>(local[static_cast<std::size_t>(v[k])])];
            x = x + u;
        }
    }
    for (Vec3& x : n) x = normalised(x);
    return n;
}

// pointConstraints::constrainDisplacement(pd, false) on a 3-D mesh without
// constraint patches: the conditions evaluated in patch order.
void PointSmoothingMotion::evaluate(const PolyMesh& mesh, double t, double deltaT) {
    for (PointPatch& pp : patches_) {
        if (pp.surface || pp.edges) {
            // pointPatchField::evaluate: updateCoeffs unless already updated.
            if (!pp.updated) updateCoeffs(pp, t, deltaT);
            pp.updated = false;
        } else if (pp.type == "slip") {
            const std::vector<Vec3> n = patchNormals(mesh, pp);
            for (std::size_t k = 0; k < pp.points.size(); ++k) {
                const Vec3 nh = n[k];
                Tensor T;
                T.xx = 1 - 2 * (nh.x * nh.x);
                T.xy = 0 - 2 * (nh.x * nh.y);
                T.xz = 0 - 2 * (nh.x * nh.z);
                T.yx = 0 - 2 * (nh.y * nh.x);
                T.yy = 1 - 2 * (nh.y * nh.y);
                T.yz = 0 - 2 * (nh.y * nh.z);
                T.zx = 0 - 2 * (nh.z * nh.x);
                T.zy = 0 - 2 * (nh.z * nh.y);
                T.zz = 1 - 2 * (nh.z * nh.z);
                Vec3& v = pd_[static_cast<std::size_t>(pp.points[k])];
                v = (v + apply(T, v)) / scalar(2);
            }
        } else if (pp.fixed()) {
            pp.setValues(t, points0_);
            for (std::size_t k = 0; k < pp.points.size(); ++k)
                pd_[static_cast<std::size_t>(pp.points[k])] = pp.value[k];
        }
    }
}

// surfaceSlipDisplacement / edgeSlipDisplacement updateCoeffs: each patch
// point (from points0 + its displacement) to its nearest point on the
// surface or edges within the mesh's bounding-box diagonal; the edge move
// clipped to |velocity*deltaT|. Values go into the field.
void PointSmoothingMotion::updateCoeffs(PointPatch& pp, double, double deltaT) {
    const double lenSqr = projectLen_ * projectLen_;
    if (pp.surface) {
        for (const label q : pp.points) {
            const auto i = static_cast<std::size_t>(q);
            const Vec3 start = points0_[i] + pd_[i];
            Vec3 hit;
            if (pp.surface->nearest(start, lenSqr, hit)) pd_[i] = hit - points0_[i];
        }
    } else {
        const Vec3 clip{static_cast<scalar>(pp.velocity.x * deltaT), static_cast<scalar>(pp.velocity.y * deltaT),
                        static_cast<scalar>(pp.velocity.z * deltaT)};
        const scalar magClip = std::sqrt(clip.x * clip.x + clip.y * clip.y + clip.z * clip.z);
        for (const label q : pp.points) {
            const auto i = static_cast<std::size_t>(q);
            const Vec3 cur = pd_[i];
            Vec3 disp = cur;
            Vec3 hit;
            const bool found = pp.attraction ? pp.edges->nearestPoint(points0_[i] + cur, lenSqr, hit)
                                             : pp.edges->nearest(points0_[i] + cur, lenSqr, hit);
            if (found) disp = hit - points0_[i];
            Vec3 d = disp - cur;
            const scalar magD = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
            if (magD > scalar(1e-150)) {
                d /= magD;
                d *= std::min(magD, magClip);
            }
            pd_[i] = cur + d;
        }
    }
    pp.updated = true;
}

// The faces of every cell around the points of the changed faces.
void PointSmoothingMotion::markAffectedFaces(const std::vector<char>& changed, std::vector<char>& affected) const {
    std::vector<char> pts(static_cast<std::size_t>(mesh_.nPoints()), 0);
    for (label f = 0; f < mesh_.nFaces(); ++f) {
        if (!changed[static_cast<std::size_t>(f)]) continue;
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) pts[static_cast<std::size_t>(v[k])] = 1;
    }
    syncOr(pts);
    for (label p = 0; p < mesh_.nPoints(); ++p) {
        if (!pts[static_cast<std::size_t>(p)]) continue;
        for (label c : pointCells_[static_cast<std::size_t>(p)])
            for (label f : cells_[static_cast<std::size_t>(c)]) affected[static_cast<std::size_t>(f)] = 1;
    }
}

std::vector<label> PointSmoothingMotion::toList(const std::vector<char>& f) const {
    std::vector<label> out;
    for (std::size_t i = 0; i < f.size(); ++i)
        if (f[i]) out.push_back(static_cast<label>(i));
    return out;
}

// polyMeshGeometry::correct(p, changedFaces).
void PointSmoothingMotion::correctGeometry(const std::vector<Vec3>& p, const std::vector<label>& faces) {
    for (const label f : faces) {
        const label n = mesh_.faceSize(f);
        const label* v = mesh_.face(f);
        const std::size_t fi = static_cast<std::size_t>(f);
        if (n == 3) {
            geo_.faceCentres[fi] = (p[v[0]] + p[v[1]] + p[v[2]]) / scalar(3);
            geo_.faceAreas[fi] = 0.5 * crossV(p[v[1]] - p[v[0]], p[v[2]] - p[v[0]]);
            continue;
        }
        Vec3 sumN{0, 0, 0}, sumAc{0, 0, 0};
        scalar sumA = 0;
        Vec3 fc = p[v[0]];
        for (label k = 1; k < n; ++k) fc = fc + p[v[k]];
        fc = fc / static_cast<scalar>(n);
        for (label k = 0; k < n; ++k) {
            const Vec3& a = p[v[k]];
            const Vec3& b = p[v[(k + 1) % n]];
            const Vec3 c = a + b + fc;
            const Vec3 nn = crossV(b - a, fc - a);
            const scalar ar = mag(nn);
            sumN = sumN + nn;
            sumA += ar;
            sumAc = sumAc + ar * c;
        }
        if (sumA < kRootVSmall) {
            geo_.faceCentres[fi] = fc;
            geo_.faceAreas[fi] = Vec3{0, 0, 0};
        } else {
            geo_.faceCentres[fi] = (1.0 / 3.0) * sumAc / sumA;
            geo_.faceAreas[fi] = 0.5 * sumN;
        }
    }
    std::vector<char> cellIn(static_cast<std::size_t>(mesh_.nCells), 0);
    for (const label f : faces) {
        cellIn[static_cast<std::size_t>(mesh_.owner[static_cast<std::size_t>(f)])] = 1;
        if (f < mesh_.nInternalFaces())
            cellIn[static_cast<std::size_t>(mesh_.neighbour[static_cast<std::size_t>(f)])] = 1;
    }
    for (label ci = 0; ci < mesh_.nCells; ++ci) {
        if (!cellIn[static_cast<std::size_t>(ci)]) continue;
        const std::vector<label>& cF = cells_[static_cast<std::size_t>(ci)];
        Vec3 cEst{0, 0, 0};
        Vec3 lo{std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max(),
                std::numeric_limits<scalar>::max()};
        Vec3 hi = -1 * lo;
        for (label f : cF) {
            const Vec3& c = geo_.faceCentres[static_cast<std::size_t>(f)];
            cEst = cEst + c;
            lo = Vec3{std::min(lo.x, c.x), std::min(lo.y, c.y), std::min(lo.z, c.z)};
            hi = Vec3{std::max(hi.x, c.x), std::max(hi.y, c.y), std::max(hi.z, c.z)};
        }
        cEst = cEst / static_cast<scalar>(cF.size());
        scalar vol = 0;
        Vec3 cc{0, 0, 0};
        for (label f : cF) {
            const std::size_t fi = static_cast<std::size_t>(f);
            scalar pyr3 = dot(geo_.faceAreas[fi], geo_.faceCentres[fi] - cEst);
            if (mesh_.owner[fi] != ci) pyr3 = -pyr3;
            vol += pyr3;
            const Vec3 pCtr = (3.0 / 4.0) * geo_.faceCentres[fi] + (1.0 / 4.0) * cEst;
            cc = cc + pyr3 * pCtr;
        }
        if (std::abs(vol) > kVSmall) {
            const Vec3 x = cc / vol;
            const bool inside = x.x >= lo.x && x.x <= hi.x && x.y >= lo.y && x.y <= hi.y && x.z >= lo.z && x.z <= hi.z;
            cc = inside ? x : cEst;
        } else {
            cc = cEst;
        }
        geo_.cellCentres[static_cast<std::size_t>(ci)] = cc;
        geo_.cellVolumes[static_cast<std::size_t>(ci)] = vol * (1.0 / 3.0);
    }
}

void PointSmoothingMotion::smooth(const std::vector<label>& faces, const std::vector<Vec3>& current) {
    if (smootherName_ == "laplacian")
        smoothLaplacian(faces, current);
    else
        smoothGeometric(faces, current);
}

// laplacianPointSmoother::calculate: processor faces count as internal;
// the points to reset and to average (pointsToMove) and the sums are
// synchronised over the processors.
void PointSmoothingMotion::smoothLaplacian(const std::vector<label>& faces, const std::vector<Vec3>& current) {
    (void)current;
    std::vector<label> counts(static_cast<std::size_t>(mesh_.nPoints()), 0);
    std::vector<char> move(static_cast<std::size_t>(mesh_.nPoints()), 0);
    for (label f : faces) {
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) move[static_cast<std::size_t>(v[k])] = 1;
    }
    syncOr(move);
    for (std::size_t p = 0; p < move.size(); ++p)
        if (move[p]) {
            counts[p] = 0;
            pd_[p] = Vec3{0, 0, 0};
        }
    for (label f : faces) {
        if (internalOrProcessor(f)) continue;
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) {
            const std::size_t p = static_cast<std::size_t>(v[k]);
            pd_[p] = pd_[p] + (geo_.faceCentres[static_cast<std::size_t>(f)] - points0_[p]);
            ++counts[p];
        }
    }
    for (label f : faces) {
        if (!internalOrProcessor(f)) continue;
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) {
            const std::size_t p = static_cast<std::size_t>(v[k]);
            if (counts[p] != 0) continue;
            for (label c : pointCells_[p]) {
                pd_[p] = pd_[p] + (geo_.cellCentres[static_cast<std::size_t>(c)] - points0_[p]);
                ++counts[p];
            }
        }
    }
    syncSum(counts);
    syncSum(pd_);
    for (std::size_t p = 0; p < move.size(); ++p)
        if (move[p] && counts[p] != 0) pd_[p] = pd_[p] / static_cast<scalar>(counts[p]);
}

// geometricElementTransformPointSmoother::calculate.
void PointSmoothingMotion::smoothGeometric(const std::vector<label>& faces, const std::vector<Vec3>& cur) {
    const label nIF = mesh_.nInternalFaces();
    const std::size_t nP = static_cast<std::size_t>(mesh_.nPoints());
    std::vector<label> counts(nP, -1);
    std::vector<char> moveAll(nP, 0), moveBoundary(nP, 0);
    for (label f : faces) {
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) {
            moveAll[static_cast<std::size_t>(v[k])] = 1;
            if (f >= nIF) moveBoundary[static_cast<std::size_t>(v[k])] = 1;
        }
    }
    for (std::size_t p = 0; p < nP; ++p)
        if (moveAll[p]) {
            counts[p] = 0;
            pd_[p] = Vec3{0, 0, 0};
        }
    std::vector<char> cellIn(static_cast<std::size_t>(mesh_.nCells), 0);
    for (label f : faces) {
        cellIn[static_cast<std::size_t>(mesh_.owner[static_cast<std::size_t>(f)])] = 1;
        if (f < nIF) cellIn[static_cast<std::size_t>(mesh_.neighbour[static_cast<std::size_t>(f)])] = 1;
    }
    std::vector<Vec3> tp(cur);
    const auto& fc = geo_.faceCentres;
    for (label ci = 0; ci < mesh_.nCells; ++ci) {
        if (!cellIn[static_cast<std::size_t>(ci)]) continue;
        const std::vector<label>& cF = cells_[static_cast<std::size_t>(ci)];
        const std::vector<label> cP = cellLabels(mesh_, cF);
        const auto cE = cellEdges(mesh_, cF);
        for (std::size_t cpi = 0; cpi < cP.size(); ++cpi) {
            const std::size_t p = static_cast<std::size_t>(cP[cpi]);
            if (counts[p] == -1) continue;
            const std::vector<label>& pP = connectivity_->points[static_cast<std::size_t>(ci)][cpi];
            const std::vector<label>& pF = connectivity_->faces[static_cast<std::size_t>(ci)][cpi];
            const std::size_t n = pP.size();
            Vec3 dualAverage{0, 0, 0};
            for (std::size_t k = 0; k < n; ++k)
                dualAverage = dualAverage + (cur[pP[k]] + fc[static_cast<std::size_t>(pF[k])]);
            dualAverage = dualAverage / static_cast<scalar>(2 * n);
            Vec3 dualNormal{0, 0, 0};
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t nx = (k + 1) % n;
                const Vec3 edgeCentre = 0.5 * (cur[pP[k]] + cur[p]);
                const Vec3 nextFaceCentre = fc[static_cast<std::size_t>(pF[nx])];
                const Vec3 nextEdgeCentre = 0.5 * (cur[pP[nx]] + cur[p]);
                dualNormal = dualNormal + crossV(nextFaceCentre - edgeCentre, edgeCentre - dualAverage);
                dualNormal = dualNormal + crossV(nextEdgeCentre - nextFaceCentre, nextFaceCentre - dualAverage);
            }
            const Vec3 dualNormalHat = dualNormal / std::max(mag(dualNormal), kRootVSmall);
            scalar sumA = 0;
            Vec3 sumAc{0, 0, 0};
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t nx = (k + 1) % n;
                const Vec3 edgeCentre = 0.5 * (cur[pP[k]] + cur[p]);
                const Vec3 nextFaceCentre = fc[static_cast<std::size_t>(pF[nx])];
                const Vec3 nextEdgeCentre = 0.5 * (cur[pP[nx]] + cur[p]);
                const Vec3 c1 = edgeCentre + nextFaceCentre + dualAverage;
                const Vec3 c2 = nextFaceCentre + nextEdgeCentre + dualAverage;
                const Vec3 n1 = crossV(nextFaceCentre - edgeCentre, edgeCentre - dualAverage);
                const Vec3 n2 = crossV(nextEdgeCentre - nextFaceCentre, nextFaceCentre - dualAverage);
                const scalar a1 = dot(n1, dualNormalHat);
                const scalar a2 = dot(n2, dualNormalHat);
                sumA += a1 + a2;
                sumAc = sumAc + (a1 * c1 + a2 * c2);
            }
            const Vec3 dualCentre = sumAc / std::max(sumA, kRootVSmall) / scalar(3);
            tp[p] = dualCentre + transformation_ * dualNormal / std::sqrt(std::max(mag(dualNormal), kRootVSmall));
        }
        scalar ls = 0, tls = 0;
        for (const auto& e : cE) {
            ls += mag(cur[e[1]] - cur[e[0]]);
            tls += mag(tp[e[1]] - tp[e[0]]);
        }
        ls /= static_cast<scalar>(cE.size());
        tls /= static_cast<scalar>(cE.size());
        const scalar ratio = tls > kSmall ? ls / tls : scalar(0);
        const Vec3& cc = geo_.cellCentres[static_cast<std::size_t>(ci)];
        for (const label q : cP) {
            const std::size_t p = static_cast<std::size_t>(q);
            if (counts[p] == -1) continue;
            const Vec3 np = cc + ratio * (tp[p] - cc);
            ++counts[p];
            pd_[p] = pd_[p] + (np - points0_[p]);
        }
    }
    for (std::size_t p = 0; p < nP; ++p)
        if (moveBoundary[p]) {
            counts[p] = 0;
            pd_[p] = Vec3{0, 0, 0};
        }
    for (label f : faces) {
        if (f < nIF) continue;
        const label n = mesh_.faceSize(f);
        const label* v = mesh_.face(f);
        Vec3 nh = geo_.faceAreas[static_cast<std::size_t>(f)];
        nh = nh / std::max(kSmall, mag(nh));
        for (label k = 0; k < n; ++k) {
            const label prev = v[(k - 1 + n) % n], next = v[(k + 1) % n];
            const Vec3 dualCentre = cur[v[k]] / scalar(2) + (cur[next] + cur[prev]) / scalar(4);
            const Vec3 dualNormal = crossV((cur[next] - cur[prev]) / scalar(2), nh);
            tp[static_cast<std::size_t>(v[k])] =
                dualCentre + transformation_ * dualNormal / std::sqrt(std::max(mag(dualNormal), kRootVSmall));
        }
        scalar ls = 0, tls = 0;
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            ls += mag(cur[b] - cur[a]);
            tls += mag(tp[b] - tp[a]);
        }
        ls /= static_cast<scalar>(n);
        tls /= static_cast<scalar>(n);
        const scalar ratio = tls > kSmall ? ls / tls : scalar(0);
        const Vec3& c = fc[static_cast<std::size_t>(f)];
        for (label k = 0; k < n; ++k) {
            const std::size_t p = static_cast<std::size_t>(v[k]);
            const Vec3 np = c + ratio * (tp[p] - c);
            ++counts[p];
            pd_[p] = pd_[p] + (np - points0_[p]);
        }
    }
    for (std::size_t p = 0; p < nP; ++p)
        if (moveAll[p] && counts[p] != 0) pd_[p] = pd_[p] / static_cast<scalar>(counts[p]);
}

// displacementPointSmoothingMotionSolver::relax.
void PointSmoothingMotion::relax(const PolyMesh& mesh) {
    (void)mesh;
    const std::size_t nP = static_cast<std::size_t>(mesh_.nPoints());
    if (relaxationFactors_.empty() || (relaxationFactors_.size() == 1 && relaxationFactors_[0] == 1.0)) {
        for (std::size_t p = 0; p < nP; ++p) relaxed_[p] = points0_[p] + pd_[p];
        return;
    }
    const std::vector<Vec3> oldRelaxed = relaxed_;
    std::vector<char> affected = facesToMove_;
    std::vector<label> level(nP, -1);
    for (label f = 0; f < mesh_.nFaces(); ++f) {
        if (!affected[static_cast<std::size_t>(f)]) continue;
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k) level[static_cast<std::size_t>(v[k])] = 0;
    }
    const label nLevels = static_cast<label>(relaxationFactors_.size());
    bool complete = false;
    while (!complete) {
        for (std::size_t p = 0; p < nP; ++p)
            if (level[p] >= 0) {
                const scalar x = relaxationFactors_[static_cast<std::size_t>(level[p])];
                relaxed_[p] = (1 - x) * oldRelaxed[p] + x * (points0_[p] + pd_[p]);
            }
        std::vector<char> marked(static_cast<std::size_t>(mesh_.nFaces()), 0);
        markAffectedFaces(affected, marked);
        const std::vector<label> markedList = toList(marked);
        correctGeometry(relaxed_, markedList);
        mesh_.points = relaxed_;
        std::vector<char> wrong(static_cast<std::size_t>(mesh_.nFaces()), 0);
        std::string log;
        utilities::quality::checkMesh(mesh_, geo_, cells_, quality_, markedList, {}, wrong, log, nullptr, false);
        std::fill(affected.begin(), affected.end(), 0);
        markAffectedFaces(wrong, affected);
        std::vector<char> toRelax(nP, 0);
        for (label f = 0; f < mesh_.nFaces(); ++f) {
            if (!affected[static_cast<std::size_t>(f)]) continue;
            const label* v = mesh_.face(f);
            for (label k = 0; k < mesh_.faceSize(f); ++k) toRelax[static_cast<std::size_t>(v[k])] = 1;
        }
        complete = true;
        for (std::size_t p = 0; p < nP; ++p)
            if (toRelax[p] && level[p] < nLevels - 1) {
                ++level[p];
                complete = false;
            }
    }
    for (label f = 0; f < mesh_.nFaces(); ++f) {
        const label* v = mesh_.face(f);
        for (label k = 0; k < mesh_.faceSize(f); ++k)
            if (level[static_cast<std::size_t>(v[k])] > 0) {
                facesToMove_[static_cast<std::size_t>(f)] = 1;
                break;
            }
    }
}

// displacementPointSmoothingMotionSolver::solve, then curPoints.
std::vector<Vec3> PointSmoothingMotion::newPoints(const PolyMesh& mesh, double t, double deltaT,
                                                  const fv::FvSchemes& schemes, bool finalIter,
                                                  const MotionSolveServices& services) {
    if (laplacian_) return laplacianPoints(mesh, t, deltaT, schemes, finalIter, services);
    projectionReach(mesh);
    updateAllCoeffs(t, deltaT);
    std::vector<char> affected(static_cast<std::size_t>(mesh_.nFaces()), 0);
    markAffectedFaces(facesToMove_, affected);
    const std::vector<label> faces = toList(affected);
    const std::size_t nP = static_cast<std::size_t>(mesh_.nPoints());
    std::vector<Vec3> cur(nP);
    for (label i = 0; i < nIter_; ++i) {
        for (std::size_t p = 0; p < nP; ++p) cur[p] = points0_[p] + pd_[p];
        correctGeometry(cur, faces);
        smooth(faces, cur);
        evaluate(mesh, t, deltaT);
        syncMaxMagSqr(pd_);
    }
    relax(mesh);
    for (std::size_t p = 0; p < nP; ++p) pd_[p] = relaxed_[p] - points0_[p];
    evaluate(mesh, t, deltaT);
    syncMaxMagSqr(pd_);
    for (std::size_t p = 0; p < nP; ++p) relaxed_[p] = points0_[p] + pd_[p];
    return relaxed_;
}

std::vector<io::FieldData> PointSmoothingMotion::writeData() const {
    std::vector<io::FieldData> out;
    if (cellDisp_) {
        io::FieldData cdata = toFieldData(*cellDisp_, dimensions(0, 1, 0));
        for (std::size_t i = 0; i < cdata.patches.size() && i < cellMotionPatch_.size(); ++i) {
            if (!cellMotionPatch_[i]) continue;
            cdata.patches[i].type = "cellMotion";
            cdata.patches[i].dict.setText("type", "cellMotion");
        }
        out.push_back(std::move(cdata));
    }
    io::FieldData p = pointData_;
    p.internalUniform = false;
    p.internal.clear();
    for (const Vec3& v : pd_) {
        p.internal.push_back(v.x);
        p.internal.push_back(v.y);
        p.internal.push_back(v.z);
    }
    for (std::size_t i = 0; i < patches_.size() && i < p.patches.size(); ++i) {
        const PointPatch& pp = patches_[i];
        if (!pp.fixed()) continue;
        p.patches[i].hasValue = true;
        p.patches[i].valueUniform = false;
        p.patches[i].value.clear();
        for (const label q : pp.points) {
            const Vec3& v = pd_[static_cast<std::size_t>(q)];
            p.patches[i].value.push_back(v.x);
            p.patches[i].value.push_back(v.y);
            p.patches[i].value.push_back(v.z);
        }
    }
    out.push_back(std::move(p));
    return out;
}

}  // namespace

std::unique_ptr<LaplacianMotion> newPointSmoothingMotion(const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                                         const io::Case& c, const std::string& startTime,
                                                         const fv::MeshMotion& motion) {
    return std::make_unique<PointSmoothingMotion>(mesh, points0, c, startTime, motion, nullptr);
}

bool needsV2412PointConditions(const io::Case& c, const std::string& startTime) {
    if (!io::v2412Dialect()) return false;
    // A pointMesh/boundary with extra point patches (meshPoint, from the
    // pointBoundaryMesh debug switch); v2412 also writes one that only lists
    // the mesh's own patches (e.g. after topoSet on overset cases).
    const fs::path pmb = fs::path(c.dataDir()) / "constant" / "polyMesh" / "pointMesh" / "boundary";
    if (fs::exists(pmb))
        for (const io::PointBoundaryPatch& bp : io::readPointMeshBoundary(pmb.string()))
            if (bp.dict.getOrDefault<std::string>("type", "") == "meshPoint") return true;
    const fs::path f = fs::path(c.dataDir()) / startTime / "pointDisplacement";
    if (!fs::exists(f)) return false;
    const std::string s = readText(f.string());
    return s.find("edgeSlipDisplacement") != std::string::npos || s.find("pointAttraction") != std::string::npos;
}

std::unique_ptr<LaplacianMotion> newV2412DisplacementLaplacian(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                               const std::vector<Vec3>& points0, const io::Case& c,
                                                               const std::string& startTime,
                                                               const fv::MeshMotion& motion) {
    return std::make_unique<PointSmoothingMotion>(mesh, points0, c, startTime, motion, &ctx);
}

namespace {

// multiDisplacementMotionSolver (v2412): the displacement solvers in turn;
// each gets the displacement the previous one left (operator==), solves on
// the points it left, and at the end every solver holds the last
// displacement.
class MultiDisplacementMotion final : public LaplacianMotion {
public:
    MultiDisplacementMotion(const fv::FvContext& ctx, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                            const io::Case& c, const std::string& startTime, const fv::MeshMotion& motion) {
        for (const auto& [name, sub] : motion.sequence()) {
            std::unique_ptr<LaplacianMotion> m;
            if (sub->solver() == "displacementLaplacian" && needsV2412PointConditions(c, startTime))
                m = newV2412DisplacementLaplacian(ctx, mesh, points0, c, startTime, *sub);
            else
                m = LaplacianMotion::New(ctx, mesh, points0, c, startTime, *sub);
            if (!subs_.empty() && m->usesContext())
                io::refuse("dynamicMesh", "constant/dynamicMeshDict: multiDisplacement: " + name + " (" +
                                              sub->solver() +
                                              ") after another solver is not supported yet (only first)");
            if (!m->pointDisplacement())
                throw std::runtime_error("constant/dynamicMeshDict: multiDisplacement: " + name +
                                         " has no point displacement");
            names_.push_back(name);
            subs_.push_back(std::move(m));
        }
        pd_ = *subs_.front()->pointDisplacement();
    }
    const std::vector<Vec3>* pointDisplacement() const override { return &pd_; }
    bool setPointDisplacement(const std::vector<Vec3>& d) override {
        pd_ = d;
        for (auto& m : subs_) m->setPointDisplacement(pd_);
        return true;
    }
    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                bool finalIter, const MotionSolveServices& services) override {
        std::vector<Vec3> p;
        PolyMesh moved;
        for (std::size_t i = 0; i < subs_.size(); ++i) {
            if (!subs_[i]->setPointDisplacement(pd_))
                throw std::runtime_error("multiDisplacement: " + names_[i] + " cannot take a displacement");
            if (i == 0) {
                p = subs_[i]->newPoints(mesh, t, deltaT, schemes, finalIter, services);
            } else {
                if (i == 1) moved = mesh;
                moved.points = p;
                p = subs_[i]->newPoints(moved, t, deltaT, schemes, finalIter, services);
            }
            pd_ = *subs_[i]->pointDisplacement();
        }
        for (auto& m : subs_) m->setPointDisplacement(pd_);
        return p;
    }
    std::vector<io::FieldData> writeData() const override {
        std::vector<io::FieldData> out;
        for (std::size_t i = subs_.size(); i-- > 0;) {
            for (io::FieldData& f : subs_[i]->writeData()) {
                const bool have =
                    std::any_of(out.begin(), out.end(), [&](const io::FieldData& g) { return g.name == f.name; });
                if (!have && !f.name.empty()) out.push_back(std::move(f));
            }
        }
        return out;
    }
    std::string description() const override {
        std::string d = "multiDisplacement (";
        for (std::size_t i = 0; i < subs_.size(); ++i)
            d += (i ? "; " : "") + names_[i] + ": " + subs_[i]->description();
        return d + ")";
    }

private:
    std::vector<std::string> names_;
    std::vector<std::unique_ptr<LaplacianMotion>> subs_;
    std::vector<Vec3> pd_;
};

}  // namespace

std::unique_ptr<LaplacianMotion> newMultiDisplacementMotion(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                            const std::vector<Vec3>& points0, const io::Case& c,
                                                            const std::string& startTime,
                                                            const fv::MeshMotion& motion) {
    return std::make_unique<MultiDisplacementMotion>(ctx, mesh, points0, c, startTime, motion);
}

}  // namespace vela::solvers
