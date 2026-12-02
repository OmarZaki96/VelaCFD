// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
// Helpers for linear-algebra tests: model matrices on box meshes and a
// dense host reference.
#pragma once

#include <cmath>
#include <vector>

#include "vela/linalg/ldu_matrix.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::test {

struct HostLdu {
    label n = 0;
    std::vector<label> l, u;
    std::vector<scalar> diag, upper, lower;

    std::vector<double> dense() const {
        std::vector<double> a(static_cast<std::size_t>(n) * n, 0);
        for (label c = 0; c < n; ++c) a[c * n + c] = diag[c];
        for (std::size_t f = 0; f < l.size(); ++f) {
            a[l[f] * n + u[f]] += upper[f];
            a[u[f] * n + l[f]] += lower[f];
        }
        return a;
    }
    std::vector<double> mul(const std::vector<double>& x) const {
        std::vector<double> y(n, 0);
        for (label c = 0; c < n; ++c) y[c] = diag[c] * x[c];
        for (std::size_t f = 0; f < l.size(); ++f) {
            y[l[f]] += upper[f] * x[u[f]];
            y[u[f]] += lower[f] * x[l[f]];
        }
        return y;
    }
    void upload(linalg::LduMatrix& A) const {
        copyTo(A.diag(), diag);
        copyTo(A.upper(), upper);
        if (lower != upper) copyTo(A.lower(), lower);
    }
    static void copyTo(Span<scalar> dst, const std::vector<scalar>& src) {
        mem::copyHostToBackend(dst.data(), src.data(), sizeof(scalar) * src.size());
    }
};

// 7-point (on a box) diffusion operator, made SPD by Dirichlet-like
// boundary terms (dirichlet=true) or singular pure-Neumann otherwise.
// convection > 0 adds an upwind-like asymmetric part.
inline HostLdu modelMatrix(const PolyMesh& mesh, bool dirichlet, scalar convection = 0,
                           scalar anisotropyZ = 1) {
    HostLdu m;
    m.n = mesh.nCells;
    const label nif = mesh.nInternalFaces();
    m.l.assign(mesh.owner.begin(), mesh.owner.begin() + nif);
    m.u = mesh.neighbour;
    m.upper.assign(nif, 0);
    m.lower.assign(nif, 0);
    m.diag.assign(m.n, 0);
    // Face orientation by vertex z-extent: faces normal to z get anisotropyZ.
    for (label f = 0; f < nif; ++f) {
        const label* fv = mesh.face(f);
        scalar zmin = 1e30, zmax = -1e30;
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            zmin = std::min(zmin, mesh.points[fv[k]].z);
            zmax = std::max(zmax, mesh.points[fv[k]].z);
        }
        const scalar k = (zmax - zmin < 1e-12) ? anisotropyZ : 1;
        m.upper[f] = -k + convection;
        m.lower[f] = -k - convection;
        m.diag[m.l[f]] += k + convection;
        m.diag[m.u[f]] += k - convection;
    }
    if (dirichlet) {
        for (label f = nif; f < mesh.nFaces(); ++f) m.diag[mesh.owner[f]] += 2;
    }
    if (convection == 0) m.lower = m.upper;
    return m;
}

inline double maxAbsDiff(const std::vector<double>& a, const std::vector<scalar>& b) {
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - double(b[i])));
    return d;
}

}  // namespace vela::test
