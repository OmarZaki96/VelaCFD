// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Helpers for fv operator tests: meshes, manufactured fields, norms.
#pragma once

#include <cmath>
#include <functional>
#include <vector>

#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/fv_mesh.hpp"

namespace vela::test {

constexpr double pi = 3.14159265358979323846;

// Box mesh with interior points displaced by a smooth bump that vanishes,
// with zero slope, on the boundary: interior cells are non-orthogonal and
// skewed, boundary cells stay orthogonal to O(h). Smooth, so errors
// converge at the design order. (Non-orthogonal cells at fixedValue
// boundaries reduce OpenFOAM's scheme to first order there; that is the
// reference behaviour and is not what these tests measure.)
inline PolyMesh distortedBox(label nx, label ny, label nz, double amp) {
    PolyMesh m = makeBoxMesh(nx, ny, nz);
    auto s2 = [](double t) { return std::sin(pi * t) * std::sin(pi * t); };
    for (Vec3& p : m.points) {
        const double b = s2(p.x) * s2(p.y) * (nz > 1 ? s2(p.z) : 1.0);
        const double s = std::sin(2 * pi * p.y);
        p.x += scalar(amp * b * s);
        p.y += scalar(0.5 * amp * b * std::cos(pi * p.x));
        if (nz > 1) p.z += scalar(0.5 * amp * b);
    }
    return m;
}

// Marks patches as empty (for 2D cases on nz=1 meshes).
inline void setPatchType(PolyMesh& m, const std::string& name, const std::string& type) {
    for (auto& p : m.patches)
        if (p.name == name) p.type = type;
}

struct Case {
    PolyMesh poly;
    std::unique_ptr<FvMesh> mesh;
    std::unique_ptr<fv::FvContext> ctx;
    explicit Case(PolyMesh p) : poly(std::move(p)) {
        mesh = std::make_unique<FvMesh>(poly);
        ctx = std::make_unique<fv::FvContext>(*mesh);
    }
    const MeshGeometry& geo() const { return mesh->hostGeometry(); }
};

template <class T>
std::vector<T> cellValues(const Case& c, const std::function<T(const Vec3&)>& f) {
    std::vector<T> v;
    for (const Vec3& x : c.geo().cellCentres) v.push_back(f(x));
    return v;
}

// fixedValue spec on every non-empty patch with the exact face values.
template <class T>
std::vector<fv::PatchFieldSpec<T>> fixedValueSpecs(const Case& c, const std::function<T(const Vec3&)>& f) {
    std::vector<fv::PatchFieldSpec<T>> specs;
    for (const Patch& p : c.mesh->patches()) {  // fv numbering, like geo()
        fv::PatchFieldSpec<T> s;
        if (p.type == "empty") {
            s.type = "empty";
        } else {
            s.type = "fixedValue";
            for (label i = 0; i < p.size; ++i) s.value.push_back(f(c.geo().faceCentres[p.start + i]));
        }
        specs.push_back(s);
    }
    return specs;
}

// Volume-weighted L2 error.
inline double l2Error(const Case& c, const std::vector<scalar>& v, const std::vector<scalar>& exact) {
    double e = 0, vol = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        const double V = c.geo().cellVolumes[i];
        e += V * (v[i] - exact[i]) * (v[i] - exact[i]);
        vol += V;
    }
    return std::sqrt(e / vol);
}

inline double maxAbs(const std::vector<scalar>& a, const std::vector<scalar>& b) {
    double m = 0;
    for (std::size_t i = 0; i < a.size(); ++i) m = std::max(m, std::abs(double(a[i]) - double(b[i])));
    return m;
}

// L(psi)/V = A*psi - H for an assembled equation (host copy): the
// operator applied to the current psi, comparable with the fvc result.
template <class T>
std::vector<T> applyOperator(const fv::FvMatrix<T>& M) {
    const auto A = M.A().toHost();
    const auto H = M.H().toHost();
    const auto psi = M.psi().internalToHost();
    std::vector<T> r(A.size());
    for (std::size_t i = 0; i < A.size(); ++i) r[i] = A[i] * psi[i] - H[i];
    return r;
}

}  // namespace vela::test
