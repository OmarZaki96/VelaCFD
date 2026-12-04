// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "point_interpolation.hpp"

#include <algorithm>
#include <cmath>

namespace vela::functionObjects {

bool isCoupledPatchType(const std::string& type) {
    return type == "cyclic" || type == "cyclicAMI" || type == "cyclicACMI" || type == "cyclicSlip" ||
           type == "processor" || type == "processorCyclic" || type == "cyclicRepeatAMI";
}

CellPointInterpolation::CellPointInterpolation(const PolyMesh& mesh) : mesh_(mesh), geo_(computeGeometry(mesh)) {
    const label nPoints = mesh.nPoints(), nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };

    // Boundary faces whose patch values define the point values, and points
    // touching coupled faces.
    std::vector<char> patchFace(sz(nFaces - nInt), 0);
    std::vector<char> patchPoint(sz(nPoints), 0), coupledPoint(sz(nPoints), 0);
    for (const Patch& p : mesh.patches) {
        const bool coupled = isCoupledPatchType(p.type);
        if (p.type == "empty") continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* v = mesh.face(f);
            for (label i = 0; i < mesh.faceSize(f); ++i) (coupled ? coupledPoint : patchPoint)[sz(v[i])] = 1;
            if (!coupled) patchFace[sz(f - nInt)] = 1;
        }
    }

    // Sources of every point: the boundary faces of patch points, else the
    // cells around the point.
    std::vector<std::vector<label>> src(sz(nPoints));
    for (label f = 0; f < nFaces; ++f) {
        const label* v = mesh.face(f);
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            auto& s = src[sz(v[i])];
            if (patchPoint[sz(v[i])]) {
                if (f >= nInt && patchFace[sz(f - nInt)]) s.push_back(-(f - nInt) - 1);
            } else {
                s.push_back(mesh.owner[sz(f)]);
                if (f < nInt) s.push_back(mesh.neighbour[sz(f)]);
            }
        }
    }
    pointOffsets_.assign(sz(nPoints) + 1, 0);
    for (label p = 0; p < nPoints; ++p) {
        auto& s = src[sz(p)];
        std::sort(s.begin(), s.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        if (!patchPoint[sz(p)] && coupledPoint[sz(p)]) coupledPoints_ = true;
        const Vec3 x = mesh.points[sz(p)];
        double sum = 0;
        std::vector<double> w;
        for (label k : s) {
            const Vec3 c = k >= 0 ? geo_.cellCentres[sz(k)] : geo_.faceCentres[sz(nInt - k - 1)];
            w.push_back(1.0 / std::sqrt(static_cast<double>(magSqr(x - c))));
            sum += w.back();
        }
        for (std::size_t i = 0; i < s.size(); ++i) {
            pointSources_.push_back(s[i]);
            pointWeights_.push_back(static_cast<scalar>(w[i] / sum));
        }
        pointOffsets_[sz(p) + 1] = static_cast<label>(pointSources_.size());
    }

    // Faces of every cell.
    cellFaceOffsets_.assign(sz(mesh.nCells) + 1, 0);
    for (label f = 0; f < nFaces; ++f) {
        ++cellFaceOffsets_[sz(mesh.owner[sz(f)]) + 1];
        if (f < nInt) ++cellFaceOffsets_[sz(mesh.neighbour[sz(f)]) + 1];
    }
    for (label c = 0; c < mesh.nCells; ++c) cellFaceOffsets_[sz(c) + 1] += cellFaceOffsets_[sz(c)];
    cellFaces_.assign(sz(cellFaceOffsets_.back()), 0);
    std::vector<label> fill(cellFaceOffsets_.begin(), cellFaceOffsets_.end() - 1);
    for (label f = 0; f < nFaces; ++f) {
        cellFaces_[sz(fill[sz(mesh.owner[sz(f)])]++)] = f;
        if (f < nInt) cellFaces_[sz(fill[sz(mesh.neighbour[sz(f)])]++)] = f;
    }
}

template <class T>
std::vector<T> CellPointInterpolation::pointValues(const std::vector<T>& cellValues,
                                                   const std::vector<T>& boundaryValues) const {
    const label nPoints = mesh_.nPoints();
    std::vector<T> out(static_cast<std::size_t>(nPoints), T{});
    for (label p = 0; p < nPoints; ++p) {
        T v{};
        for (label i = pointOffsets_[static_cast<std::size_t>(p)]; i < pointOffsets_[static_cast<std::size_t>(p) + 1];
             ++i) {
            const label k = pointSources_[static_cast<std::size_t>(i)];
            const T& s =
                k >= 0 ? cellValues[static_cast<std::size_t>(k)] : boundaryValues[static_cast<std::size_t>(-k - 1)];
            v = v + pointWeights_[static_cast<std::size_t>(i)] * s;
        }
        out[static_cast<std::size_t>(p)] = v;
    }
    return out;
}

template <class T>
std::vector<T> CellPointInterpolation::pointValues(const fv::VolField<T>& f) const {
    return pointValues(f.internalToHost(), f.boundaryToHost());
}

template std::vector<scalar> CellPointInterpolation::pointValues(const std::vector<scalar>&,
                                                                 const std::vector<scalar>&) const;
template std::vector<Vec3> CellPointInterpolation::pointValues(const std::vector<Vec3>&,
                                                               const std::vector<Vec3>&) const;
template std::vector<scalar> CellPointInterpolation::pointValues(const fv::VolField<scalar>&) const;
template std::vector<Vec3> CellPointInterpolation::pointValues(const fv::VolField<Vec3>&) const;

CellPointInterpolation::Weights CellPointInterpolation::weights(const Vec3& x, label cell) const {
    // Tetrahedra (cell centre, face fan triangle from the face's first
    // vertex). The first one holding x is used; if none does (x slightly
    // outside the cell) the one with the largest smallest weight.
    Weights best;
    best.cell = cell;
    double bestMin = -1e300;
    const Vec3 c = geo_.cellCentres[static_cast<std::size_t>(cell)];
    for (label i = cellFaceOffsets_[static_cast<std::size_t>(cell)];
         i < cellFaceOffsets_[static_cast<std::size_t>(cell) + 1]; ++i) {
        const label f = cellFaces_[static_cast<std::size_t>(i)];
        const label n = mesh_.faceSize(f);
        const label* v = mesh_.face(f);
        for (label k = 1; k + 1 < n; ++k) {
            const label ids[3] = {v[0], v[k], v[k + 1]};
            const Vec3 a = mesh_.points[static_cast<std::size_t>(ids[0])] - c;
            const Vec3 b = mesh_.points[static_cast<std::size_t>(ids[1])] - c;
            const Vec3 d = mesh_.points[static_cast<std::size_t>(ids[2])] - c;
            const Vec3 r = x - c;
            const double det = static_cast<double>(dot(a, cross(b, d)));
            if (std::abs(det) < 1e-300) continue;
            const double l1 = static_cast<double>(dot(r, cross(b, d))) / det;
            const double l2 = static_cast<double>(dot(a, cross(r, d))) / det;
            const double l3 = static_cast<double>(dot(a, cross(b, r))) / det;
            const double l0 = 1 - l1 - l2 - l3;
            const double mn = std::min(std::min(l0, l1), std::min(l2, l3));
            if (mn > bestMin) {
                bestMin = mn;
                best.p[0] = ids[0];
                best.p[1] = ids[1];
                best.p[2] = ids[2];
                best.w[0] = static_cast<scalar>(l0);
                best.w[1] = static_cast<scalar>(l1);
                best.w[2] = static_cast<scalar>(l2);
                best.w[3] = static_cast<scalar>(l3);
            }
            if (mn >= -1e-10) return best;
        }
    }
    return best;
}

}  // namespace vela::functionObjects
