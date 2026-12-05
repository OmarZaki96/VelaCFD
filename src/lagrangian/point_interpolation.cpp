// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/lagrangian/point_interpolation.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "vela/core/exec.hpp"

namespace vela::lagrangian {

PointInterpolation::PointInterpolation(const PolyMesh& mesh, const MeshGeometry& geometry) {
    using sz = std::size_t;
    nPoints_ = mesh.nPoints();
    nCells_ = mesh.nCells;
    const label ni = mesh.nInternalFaces(), nf = mesh.nFaces();
    // Proper patch faces: neither empty nor coupled.
    std::vector<char> proper(static_cast<sz>(nf - ni), 0), patchPoint(static_cast<sz>(nPoints_), 0);
    for (const Patch& p : mesh.patches) {
        const std::string& t = p.type;
        if (t == "symmetry" || t == "symmetryPlane" || t == "wedge") constrained_ = true;
        const bool coupled = t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "processor" ||
                             t == "processorCyclic" || t == "cyclicSlip";
        if (t == "empty" || coupled) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            proper[static_cast<sz>(f - ni)] = 1;
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                patchPoint[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])] = 1;
        }
    }
    // Sources per point: cells (non-patch points) or proper boundary faces.
    std::vector<std::vector<label>> src(static_cast<sz>(nPoints_));
    for (label f = 0; f < nf; ++f) {
        const label o = mesh.owner[static_cast<sz>(f)];
        const label nb = f < ni ? mesh.neighbour[static_cast<sz>(f)] : -1;
        for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k) {
            const label pt = mesh.faceVertices[static_cast<sz>(k)];
            auto& s = src[static_cast<sz>(pt)];
            if (patchPoint[static_cast<sz>(pt)]) {
                if (f >= ni && proper[static_cast<sz>(f - ni)]) s.push_back(nCells_ + (f - ni));
            } else {
                s.push_back(o);
                if (nb >= 0) s.push_back(nb);
            }
        }
    }
    std::vector<label> off(static_cast<sz>(nPoints_) + 1, 0), ids;
    std::vector<scalar> w;
    for (label p = 0; p < nPoints_; ++p) {
        auto& s = src[static_cast<sz>(p)];
        std::sort(s.begin(), s.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        const Vec3& x = mesh.points[static_cast<sz>(p)];
        double sum = 0;
        std::vector<double> wp;
        for (label id : s) {
            const Vec3& c = id < nCells_ ? geometry.cellCentres[static_cast<sz>(id)]
                                         : geometry.faceCentres[static_cast<sz>(ni + id - nCells_)];
            const double dx = double(x.x) - c.x, dy = double(x.y) - c.y, dz = double(x.z) - c.z;
            wp.push_back(1.0 / std::sqrt(dx * dx + dy * dy + dz * dz));
            sum += wp.back();
        }
        for (std::size_t i = 0; i < s.size(); ++i) {
            ids.push_back(s[i]);
            w.push_back(static_cast<scalar>(wp[i] / sum));
        }
        off[static_cast<sz>(p) + 1] = static_cast<label>(ids.size());
    }
    offsets_.assign(off);
    sources_.assign(ids);
    weights_.assign(w);
}

namespace {
template <class T>
void interp(label n, label nCells, const label* off, const label* ids, const scalar* w, const T* in, const T* bnd,
            T* out) {
    parallel_for(
        n, VELA_LAMBDA(label p) {
            T s = T{};
            for (label k = off[p]; k < off[p + 1]; ++k) {
                const label id = ids[k];
                s += w[k] * (id < nCells ? in[id] : bnd[id - nCells]);
            }
            out[p] = s;
        });
}
}  // namespace

void PointInterpolation::interpolate(const Array<scalar>& in, const Array<scalar>& b, Array<scalar>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
}

void PointInterpolation::interpolate(const Array<Vec3>& in, const Array<Vec3>& b, Array<Vec3>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
}

}  // namespace vela::lagrangian
