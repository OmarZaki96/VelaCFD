// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/laplacian_motion.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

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

}  // namespace

LaplacianMotion::~LaplacianMotion() = default;

LaplacianMotion::LaplacianMotion(const fv::FvContext& ctx, const PolyMesh& mesh, const io::Case& c,
                                 const std::string& startTime, const io::Dictionary& coeffs, int component)
    : ctx_(ctx), cmpt_(component) {
    cellName_ = std::string("cellMotionU") + kCmptNames[cmpt_];
    pointName_ = std::string("pointMotionU") + kCmptNames[cmpt_];
    if (ctx.mesh().nGhosts() > 0) {
        io::refuse("dynamicMesh",
                   "Laplacian mesh motion with coupled (cyclic, AMI or processor) patches is not "
                   "supported yet");
    }
    const std::vector<Patch>& patches = mesh.patches;

    // Diffusivity: "uniform" or "directional (dx dy dz)".
    if (const io::Entry* e = coeffs.findEntry("diffusivity")) {
        const io::TokenList& t = e->stream();
        if (t.empty() || t[0].type != io::Token::Type::Word) {
            throw std::runtime_error(coeffs.path() + "/diffusivity: expected a diffusivity type");
        }
        diffusivityType_ = t[0].text;
        if (diffusivityType_ == "directional") {
            std::vector<double> v;
            for (std::size_t i = 1; i < t.size(); ++i) {
                if (t[i].type == io::Token::Type::Label) v.push_back(static_cast<double>(t[i].labelValue));
                if (t[i].type == io::Token::Type::Scalar) v.push_back(t[i].scalarValue);
            }
            if (v.size() != 3) {
                throw std::runtime_error(coeffs.path() +
                                         "/diffusivity: directional needs a vector, e.g. directional (1 200 0)");
            }
            diffusivityVector_ = Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
        } else if (diffusivityType_ != "uniform" || t.size() != 1) {
            io::refuse("dynamicMesh", coeffs.path() + "/diffusivity: " + io::toString(t) +
                                          " is not supported yet (uniform and directional are)");
        }
    }

    // pointMotionU<x>: point patch sizes are their point counts.
    std::vector<label> sizes;
    std::vector<std::vector<label>> pts;
    for (const Patch& p : patches) {
        pts.push_back(patchPoints(mesh, p));
        sizes.push_back(static_cast<label>(pts.back().size()));
    }
    const std::string path = c.dataDir() + "/" + startTime + "/" + pointName_;
    pointData_ = io::readField(path, &c.meshExtras().patches, &sizes, mesh.nPoints(), c.parseOptions());
    if (pointData_.nComponents != 1) throw std::runtime_error(path + ": expected a pointScalarField");
    {
        const std::vector<double> v = pointData_.internalValues(static_cast<std::size_t>(mesh.nPoints()));
        pointValues_.assign(v.begin(), v.end());
    }
    pointPatches_.resize(patches.size());
    std::vector<fv::PatchFieldSpec<scalar>> specs(patches.size());
    for (std::size_t i = 0; i < patches.size(); ++i) {
        PointPatch& pp = pointPatches_[i];
        const io::PatchFieldData& pd = pointData_.patches[i];
        pp.type = pd.type;
        pp.points = std::move(pts[i]);
        specs[i].fieldName = cellName_;
        const std::string& mt = patches[i].type;
        if (mt == "empty" || mt == "wedge" || mt == "symmetryPlane" || mt == "symmetry") {
            if (pp.type != mt && pp.type != "calculated") {
                throw std::runtime_error(path + ": patch " + patches[i].name + " of type " + mt + " needs a " + mt +
                                         " condition, not " + pp.type);
            }
            pp.type = mt;
            continue;  // the constraint condition
        }
        if (pp.type == "fixedValue") {
            pp.value.resize(pp.points.size());
            const std::vector<double> v = pointData_.patchValues(i, pp.points.size());
            if (v.empty()) throw std::runtime_error(path + ": patch " + patches[i].name + ": fixedValue needs a value");
            std::copy(v.begin(), v.end(), pp.value.begin());
        } else if (pp.type == "uniformFixedValue") {
            pp.uniformValue = fv::Function1<scalar>::New("uniformValue", pd.dict);
            pp.value.assign(pp.points.size(), scalar(0));
        } else if (pp.type != "slip" && pp.type != "zeroGradient") {
            io::refuse("dynamicMesh", path + ": patch " + patches[i].name + ": point condition " + pp.type +
                                          " is not supported yet (fixedValue, uniformFixedValue, slip and "
                                          "zeroGradient are)");
        }
        specs[i].type = pp.fixed() ? "fixedValue" : pp.type == "slip" ? "slip" : "zeroGradient";
        if (pp.fixed()) specs[i].value.assign(static_cast<std::size_t>(patches[i].size), scalar(0));
    }
    cellMotion_ = std::make_unique<fv::volScalarField>(
        ctx, cellName_, std::vector<scalar>(static_cast<std::size_t>(ctx.nCells()), scalar(0)), specs);

    // Two-dimensional meshes: the point correction of OpenFOAM's
    // twoDPointCorrector (wedge: the first wedge patch; planar: the first
    // non-empty empty patch).
    const MeshGeometry g = computeGeometry(mesh);
    for (const Patch& p : patches) {
        if (p.type == "wedge" && p.size > 0 && twoD_ == 0) {
            Vec3 s{0, 0, 0};
            for (label f = p.start; f < p.start + p.size; ++f) s = s + g.faceAreas[f] / mag(g.faceAreas[f]);
            const Vec3 n = unit(s / static_cast<scalar>(p.size));
            auto part = [](scalar x) {
                return x > 0 ? std::max(x, scalar(0.5)) - scalar(0.5) : -(std::max(-x, scalar(0.5)) - scalar(0.5));
            };
            planeNormal_ = unit(Vec3{part(n.x), part(n.y), part(n.z)});
            wedgeAxis_ = unit(cross(planeNormal_, n));
            wedgeTan_ = std::tan(std::abs(std::acos(dot(planeNormal_, n))));
            twoD_ = 2;
        }
    }
    if (twoD_ == 0) {
        for (const Patch& p : patches) {
            if (p.type == "empty" && p.size > 0) {
                planeNormal_ = unit(g.faceAreas[p.start]);
                twoD_ = 1;
                break;
            }
        }
    }
    if (twoD_ != 0) {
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
}

std::string LaplacianMotion::description() const {
    std::string d =
        "velocityComponentLaplacian (" + std::string(kCmptNames[cmpt_]) + ", diffusivity " + diffusivityType_ + ")";
    if (twoD_ == 2) d += ", wedge point correction";
    if (twoD_ == 1) d += ", 2-D point correction";
    return d;
}

void LaplacianMotion::updatePointBoundary(double t) {
    for (PointPatch& pp : pointPatches_) {
        if (pp.uniformValue) std::fill(pp.value.begin(), pp.value.end(), pp.uniformValue->value(t));
        if (!pp.fixed()) continue;
        for (std::size_t k = 0; k < pp.points.size(); ++k)
            pointValues_[static_cast<std::size_t>(pp.points[k])] = pp.value[k];
    }
}

void LaplacianMotion::correctDiffusivity(fv::surfaceScalarField& gamma) const {
    const MeshGeometry& g = ctx_.mesh().hostGeometry();
    std::vector<scalar> v(static_cast<std::size_t>(ctx_.nFaces()), scalar(1));
    if (diffusivityType_ == "directional") {
        const Vec3 d = diffusivityVector_;
        for (std::size_t f = 0; f < v.size(); ++f) {
            const Vec3 n = g.faceAreas[f] / mag(g.faceAreas[f]);
            v[f] = dot(n, Vec3{d.x * n.x, d.y * n.y, d.z * n.z});
        }
    }
    gamma.values().assign(v);
}

void LaplacianMotion::interpolateToPoints(const PolyMesh& mesh) {
    const MeshGeometry& g = ctx_.mesh().hostGeometry();
    const label nIn = mesh.nInternalFaces();
    const std::vector<scalar> cells = cellMotion_->internal().toHost();
    const std::vector<scalar> bnd = cellMotion_->boundary().toHost();
    const label nP = mesh.nPoints();
    std::vector<char> onBoundary(static_cast<std::size_t>(nP), 0);
    // Boundary points: faces of the patches with values (not empty).
    for (const Patch& p : mesh.patches) {
        if (p.type == "empty") continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) onBoundary[v[k]] = 1;
        }
    }
    std::vector<std::vector<std::pair<scalar, scalar>>> terms(static_cast<std::size_t>(nP));
    for (const Patch& p : mesh.patches) {
        if (p.type == "empty") continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const label pi = v[k];
                terms[pi].push_back({scalar(1) / mag(mesh.points[pi] - g.faceCentres[f]), bnd[f - nIn]});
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
    for (label pi = 0; pi < nP; ++pi) {
        const auto& t = terms[pi];
        if (t.empty()) continue;
        scalar s = 0;
        for (const auto& e : t) s += e.first;
        scalar v = 0;
        for (const auto& e : t) v += e.first / s * e.second;
        pointValues_[pi] = v;
    }
}

void LaplacianMotion::twoDCorrect(std::vector<Vec3>& p) const {
    const Vec3 pn = planeNormal_;
    for (const auto& [a, b] : normalEdges_) {
        Vec3 A = scalar(0.5) * (p[a] + p[b]);
        A = A - pn * dot(pn, A);
        if (twoD_ == 2) {
            const scalar ad = mag(A - wedgeAxis_ * dot(wedgeAxis_, A));
            const Vec3 pd = ad * wedgeTan_ * pn;
            for (label q : {a, b}) p[q] = A + (dot(pn, p[q]) >= 0 ? pd : scalar(-1) * pd);
        } else {
            for (label q : {a, b}) p[q] = A + pn * dot(pn, p[q] - A);
        }
    }
}

std::vector<Vec3> LaplacianMotion::newPoints(const PolyMesh& mesh, double t, double deltaT,
                                             const fv::FvSchemes& schemes,
                                             const std::function<void(fv::fvScalarMatrix&)>& solve) {
    updatePointBoundary(t);
    // cellMotion conditions: the average of the face's point values.
    {
        const std::vector<Patch>& patches = mesh.patches;
        for (std::size_t i = 0; i < patches.size(); ++i) {
            if (!pointPatches_[i].fixed()) continue;
            const Patch& p = patches[i];
            std::vector<scalar> fv(static_cast<std::size_t>(p.size));
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                const label* v = mesh.face(f);
                scalar s = 0;
                for (label j = 0; j < mesh.faceSize(f); ++j) s += pointValues_[v[j]];
                fv[k] = s / static_cast<scalar>(mesh.faceSize(f));
            }
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&cellMotion_->patchField(static_cast<label>(i)));
            if (mp) mp->refValue().assign(fv);
        }
        cellMotion_->correctBoundaryConditions();
    }
    fv::surfaceScalarField gamma(ctx_, "diffusivity", scalar(1));
    correctDiffusivity(gamma);
    const std::string base = std::string("cellMotionU");
    fv::fvScalarMatrix eqn =
        fv::fvm::laplacian(gamma, *cellMotion_, schemes.laplacian("laplacian(diffusivity," + base + ")"),
                           schemes.grad("grad(" + cellName_ + ")"));
    solve(eqn);
    cellMotion_->correctBoundaryConditions();
    interpolateToPoints(mesh);
    updatePointBoundary(t);
    std::vector<Vec3> p = mesh.points;
    const scalar dt = static_cast<scalar>(deltaT);
    for (label i = 0; i < mesh.nPoints(); ++i) {
        scalar& x = cmpt_ == 0 ? p[i].x : cmpt_ == 1 ? p[i].y : p[i].z;
        x = x + dt * pointValues_[i];
    }
    if (twoD_ != 0) twoDCorrect(p);
    return p;
}

std::vector<io::FieldData> LaplacianMotion::writeData() const {
    std::vector<io::FieldData> out;
    io::FieldData c = toFieldData(*cellMotion_, dimensions(0, 1, -1));
    for (std::size_t i = 0; i < c.patches.size() && i < pointPatches_.size(); ++i) {
        if (pointPatches_[i].fixed()) {
            c.patches[i].type = "cellMotion";
            c.patches[i].dict.setText("type", "cellMotion");
        } else if (pointPatches_[i].type == "slip") {
            c.patches[i].type = "slip";
            c.patches[i].dict.setText("type", "slip");
        }
    }
    out.push_back(std::move(c));
    io::FieldData p = pointData_;
    p.internalUniform = false;
    p.internal.assign(pointValues_.begin(), pointValues_.end());
    for (std::size_t i = 0; i < p.patches.size() && i < pointPatches_.size(); ++i) {
        if (pointPatches_[i].type == "fixedValue") {
            p.patches[i].hasValue = true;
            p.patches[i].valueUniform = false;
            p.patches[i].value.assign(pointPatches_[i].value.begin(), pointPatches_[i].value.end());
        }
    }
    out.push_back(std::move(p));
    return out;
}

}  // namespace vela::solvers
