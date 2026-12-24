// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cyclicACMI `scale` (OpenFOAM v2412 cyclicACMIPolyPatch::updateAreas and
// scalePatchFaceAreas, primitiveMeshTools::updateCellCentresAndVols),
// written from the OpenFOAM v2412 sources' behaviour.
#include "vela/fv/acmi_scaling.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "vela/fv/coded_patch_function1.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv {

namespace {

// One side of a cyclicACMI pair: its patch, its nonOverlapPatch, the
// unscaled areas of both, its overlap mask and its scale function (the
// owner's, or the clone of it on the neighbour patch).
struct Side {
    const Patch* patch = nullptr;
    const Patch* nonOverlap = nullptr;
    std::vector<Vec3> rawAreas, rawNonOverlapAreas;
    std::vector<scalar> mask;
    std::unique_ptr<CodedPatchFunction1<scalar>> coded;
};

struct Pair {
    Side src, tgt;
    std::unique_ptr<Function1<scalar>> uniform;  // a scale that is not coded: one value per time
};

const Patch* findPatch(const PolyMesh& m, const std::string& name) {
    for (const Patch& p : m.patches)
        if (p.name == name) return &p;
    return nullptr;
}

label patchIndex(const PolyMesh& m, const Patch* p) { return static_cast<label>(p - m.patches.data()); }

}  // namespace

struct AcmiScaling::Impl {
    FvMesh* mesh = nullptr;
    const PolyMesh* poly = nullptr;
    std::vector<Pair> pairs;
    MeshGeometry geom;  // the poly mesh's geometry, with the current scaled areas
    // poly face -> FvMesh faces (a coupled face is an internal face to its
    // ghost cell and keeps its boundary slot as well).
    std::vector<std::vector<label>> fvFacesOf;
    long long lastIndex = -1;

    void buildSide(Side& s, const Patch* p, const MeshGeometry& raw) {
        s.patch = p;
        s.nonOverlap = findPatch(*poly, p->coupling.nonOverlapPatch);
        if (!s.nonOverlap || s.nonOverlap->size != p->size)
            throw std::runtime_error("cyclicACMI patch " + p->name + ": nonOverlapPatch '" +
                                     p->coupling.nonOverlapPatch + "' not found or of a different size");
        if (isWallPatchType(s.nonOverlap->type))
            io::refuse("cyclicACMI", "patch " + p->name + ": a `scale` with a wall nonOverlapPatch (" +
                                         s.nonOverlap->name + ": its wall functions weigh the faces by the mask)");
        for (label i = 0; i < p->size; ++i) {
            s.rawAreas.push_back(raw.faceAreas[static_cast<std::size_t>(p->start + i)]);
            s.rawNonOverlapAreas.push_back(raw.faceAreas[static_cast<std::size_t>(s.nonOverlap->start + i)]);
        }
        s.mask = acmiOverlapMask(*poly, raw, patchIndex(*poly, p));
    }

    std::unique_ptr<CodedPatchFunction1<scalar>> codedOn(const std::shared_ptr<const io::Dictionary>& owner,
                                                         const Patch* p) const {
        std::vector<double> Cf(3 * static_cast<std::size_t>(p->size)), Sf(Cf.size());
        for (label i = 0; i < p->size; ++i) {
            const Vec3& c = geom.faceCentres[static_cast<std::size_t>(p->start + i)];
            const Vec3& a = geom.faceAreas[static_cast<std::size_t>(p->start + i)];
            const std::size_t k = 3 * static_cast<std::size_t>(i);
            Cf[k] = c.x, Cf[k + 1] = c.y, Cf[k + 2] = c.z;
            Sf[k] = a.x, Sf[k + 1] = a.y, Sf[k + 2] = a.z;
        }
        return std::make_unique<CodedPatchFunction1<scalar>>(
            owner, "scale", p->name, static_cast<int>(patchIndex(*poly, p)), std::move(Cf), std::move(Sf));
    }

    // The scaled masks of one side at time t.
    std::vector<scalar> scaledMask(const Pair& pr, const Side& s, double t, double dt, double dt0, long long index,
                                   const std::string& name) const {
        std::vector<scalar> v;
        if (s.coded) {
            v = s.coded->value(t, t, dt, dt0, index, name);
            if (v.size() != s.mask.size())
                throw std::runtime_error("cyclicACMI patch " + s.patch->name + ": its scale gave " +
                                         std::to_string(v.size()) + " values for " + std::to_string(s.mask.size()) +
                                         " faces");
        } else {
            v.assign(s.mask.size(), pr.uniform->value(t));
        }
        const scalar tol = acmiMaskTolerance();
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = std::min(scalar(1) - tol, std::max(tol, v[i] * s.mask[i]));
        return v;
    }
};

AcmiScaling::~AcmiScaling() = default;

AcmiScaling::AcmiScaling(FvMesh& mesh, const PolyMesh& poly) : impl_(std::make_unique<Impl>()) {
    Impl& m = *impl_;
    m.mesh = &mesh;
    m.poly = &poly;
    bool any = false;
    for (const Patch& p : poly.patches) any = any || (p.type == "cyclicACMI" && p.coupling.hasScale);
    if (!any) return;
    // The unscaled face geometry (the AMI and the masks are computed on it).
    MeshGeometry raw;
    raw.faceCentres.resize(static_cast<std::size_t>(poly.nFaces()));
    raw.faceAreas.resize(raw.faceCentres.size());
    for (label f = 0; f < poly.nFaces(); ++f) faceCentreAndArea(poly, f, raw.faceCentres[f], raw.faceAreas[f]);
    m.geom = computeGeometry(poly);
    for (std::size_t i = 0; i < poly.patches.size(); ++i) {
        const Patch& p = poly.patches[i];
        if (p.type != "cyclicACMI") continue;
        const Patch* nb = findPatch(poly, p.coupling.neighbourPatch);
        if (!nb) throw std::runtime_error("cyclicACMI patch " + p.name + ": no neighbourPatch");
        // The owner of a pair is the patch with the lower index; OpenFOAM
        // ignores a scale on the other one.
        if (patchIndex(poly, nb) < static_cast<label>(i)) {
            if (p.coupling.hasScale)
                io::notices().ignored("constant/polyMesh/boundary", p.name + "/scale",
                                      "OpenFOAM ignores the scale of the neighbour patch of a cyclicACMI pair");
            continue;
        }
        if (!p.coupling.hasScale) continue;
        Pair pr;
        m.buildSide(pr.src, &p, raw);
        m.buildSide(pr.tgt, nb, raw);
        const std::shared_ptr<const io::Dictionary>& owner = p.coupling.scaleOwner;
        if (!owner) throw std::runtime_error("cyclicACMI patch " + p.name + ": its scale entry was not kept");
        if (isCodedFunction1Entry(*owner, "scale")) {
            pr.src.coded = m.codedOn(owner, &p);
            pr.tgt.coded = m.codedOn(owner, nb);
        } else {
            pr.uniform = Function1<scalar>::New("scale", *owner);
        }
        m.pairs.push_back(std::move(pr));
    }
    if (m.pairs.empty()) return;
    // poly face -> FvMesh face.
    m.fvFacesOf.assign(static_cast<std::size_t>(poly.nFaces()), {});
    const std::vector<label>& pf = mesh.polyFaces();
    for (std::size_t f = 0; f < pf.size(); ++f)
        if (pf[f] >= 0 && pf[f] < poly.nFaces())
            m.fvFacesOf[static_cast<std::size_t>(pf[f])].push_back(static_cast<label>(f));
    if (mesh.moving()) io::refuse("cyclicACMI", "a cyclicACMI `scale` on a moving mesh");
}

bool AcmiScaling::active() const { return !impl_->pairs.empty(); }

void AcmiScaling::update(double t, double deltaT, double deltaT0, long long timeIndex, const std::string& timeName) {
    Impl& m = *impl_;
    if (m.pairs.empty() || timeIndex == m.lastIndex) return;
    m.lastIndex = timeIndex;
    const PolyMesh& poly = *m.poly;
    std::vector<std::pair<label, Vec3>> fvAreas;
    std::vector<label> cells;
    const auto setFace = [&](label f, const Vec3& a) {
        m.geom.faceAreas[static_cast<std::size_t>(f)] = a;
        for (const label fv : m.fvFacesOf[static_cast<std::size_t>(f)]) fvAreas.emplace_back(fv, a);
        cells.push_back(poly.owner[static_cast<std::size_t>(f)]);
    };
    for (const Pair& pr : m.pairs) {
        for (const Side* s : {&pr.src, &pr.tgt}) {
            const std::vector<scalar> mask = m.scaledMask(pr, *s, t, deltaT, deltaT0, timeIndex, timeName);
            for (label i = 0; i < s->patch->size; ++i) {
                const auto k = static_cast<std::size_t>(i);
                // scalePatchFaceAreas: the non-overlap faces take
                // 1 - clamp(mask), the coupled faces max(tol, mask).
                setFace(s->nonOverlap->start + i, s->rawNonOverlapAreas[k] * (scalar(1) - mask[k]));
                setFace(s->patch->start + i, s->rawAreas[k] * mask[k]);
            }
        }
    }
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    // updateCellCentresAndVols: the cells' faces in cell order (owned faces,
    // then neighbour faces, each ascending).
    std::vector<std::vector<label>> cellFaces(cells.size());
    for (label f = 0; f < poly.nFaces(); ++f) {
        const auto it = std::lower_bound(cells.begin(), cells.end(), poly.owner[static_cast<std::size_t>(f)]);
        if (it != cells.end() && *it == poly.owner[static_cast<std::size_t>(f)])
            cellFaces[static_cast<std::size_t>(it - cells.begin())].push_back(f);
    }
    for (label f = 0; f < poly.nInternalFaces(); ++f) {
        const auto it = std::lower_bound(cells.begin(), cells.end(), poly.neighbour[static_cast<std::size_t>(f)]);
        if (it != cells.end() && *it == poly.neighbour[static_cast<std::size_t>(f)])
            cellFaces[static_cast<std::size_t>(it - cells.begin())].push_back(f);
    }
    std::vector<scalar> V(cells.size());
    std::vector<Vec3> C(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const label c = cells[i];
        Vec3 cEst{};
        for (label f : cellFaces[i]) cEst += m.geom.faceCentres[static_cast<std::size_t>(f)];
        cEst /= scalar(cellFaces[i].size());
        Vec3 cc{};
        scalar vol = 0;
        for (label f : cellFaces[i]) {
            const Vec3& fc = m.geom.faceCentres[static_cast<std::size_t>(f)];
            const Vec3& fA = m.geom.faceAreas[static_cast<std::size_t>(f)];
            const scalar pyr3 = poly.owner[static_cast<std::size_t>(f)] == c ? dot(fA, fc - cEst) : dot(fA, cEst - fc);
            const Vec3 pc = scalar(3.0 / 4.0) * fc + scalar(1.0 / 4.0) * cEst;
            cc += pyr3 * pc;
            vol += pyr3;
        }
        // (As OpenFOAM: a degenerate cell keeps 3x its volume.)
        if (std::abs(vol) > scalar(1e-300)) {
            cc /= vol;
            vol *= scalar(1.0 / 3.0);
        } else {
            cc = cEst;
        }
        V[i] = vol;
        C[i] = cc;
        m.geom.cellVolumes[static_cast<std::size_t>(c)] = vol;
        m.geom.cellCentres[static_cast<std::size_t>(c)] = cc;
    }
    m.mesh->setFaceAreas(fvAreas);
    m.mesh->setCellGeometry(cells, V, C);
}

}  // namespace vela::fv
