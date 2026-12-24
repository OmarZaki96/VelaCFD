// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Mesh geometry formulas shared by the host (computeGeometry,
// faceSweptVolumes) and the device (DeviceGeometry), so that both give the
// same values bit for bit. The device file is compiled without FMA
// contraction (--fmad=false); division and square root are IEEE on both.

#include <cmath>
#include <limits>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela {
namespace geom {

constexpr scalar vSmall = std::numeric_limits<scalar>::min() * 1e3;
// OpenFOAM ROOTVSMALL (1e-150 in double; 1e-18 in single).
constexpr scalar rootVSmall = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);

// Centre and area vector of the face with n points v (indices into p): the
// triangles fanned around the vertex average, each weighted by its area,
// exact for triangles (OpenFOAM primitiveMeshFaceCentresAndAreas, v1912
// operations and order). foundation: OpenFOAM 13 face::areaAndCentre.
VELA_HD inline void faceCentreAndArea(const label* v, label n, const Vec3* p, bool foundation, Vec3& centre,
                                      Vec3& area) {
    if (n == 3) {
        const Vec3 &a = p[v[0]], &b = p[v[1]], &c = p[v[2]];
        centre = (scalar(1) / scalar(3)) * (a + b + c);
        area = scalar(0.5) * cross(b - a, c - a);
        return;
    }
    Vec3 est = p[v[0]];
    for (label k = 1; k < n; ++k) est += p[v[k]];
    est /= scalar(n);

    if (foundation) {
        // The triangles' centres weighted by their areas projected on the
        // face normal (v1912: their magnitudes); the same centre up to
        // round-off.
        Vec3 sumA{};
        for (label k = 0; k < n; ++k) {
            const Vec3& a = p[v[k]];
            const Vec3& b = p[v[(k + 1) % n]];
            sumA += cross(b - a, est - a);
        }
        const scalar magA = mag(sumA);
        const Vec3 hat = magA > vSmall ? sumA / magA : Vec3{};
        scalar sumAn = 0;
        Vec3 sumAnc{};
        for (label k = 0; k < n; ++k) {
            const Vec3& a = p[v[k]];
            const Vec3& b = p[v[(k + 1) % n]];
            const Vec3 t = cross(b - a, est - a);
            const Vec3 c = a + b + est;
            const scalar an = dot(t, hat);
            sumAn += an;
            sumAnc += an * c;
        }
        area = scalar(0.5) * sumA;
        centre = sumAn > vSmall ? ((scalar(1) / scalar(3)) * sumAnc) / sumAn : est;
        return;
    }

    Vec3 sumN{}, sumAc{};
    scalar sumA = 0;
    for (label k = 0; k < n; ++k) {
        const Vec3& a = p[v[k]];
        const Vec3& b = p[v[(k + 1) % n]];
        const Vec3 c = a + b + est;
        const Vec3 nTri = cross(b - a, est - a);
        const scalar m = mag(nTri);
        sumN += nTri;
        sumA += m;
        sumAc += m * c;
    }
    if (sumA < rootVSmall) {
        centre = est;
        area = Vec3{};
    } else {
        centre = ((scalar(1) / scalar(3)) * sumAc) / sumA;
        area = scalar(0.5) * sumN;
    }
}

// Volume swept by triangle (a, b, c) moving linearly to (A, B, C), with the
// arithmetic of OpenFOAM v1912 (bit for bit, so mesh fluxes agree to the
// last place): the prism between the two triangles split into three
// tetrahedra in two ways, the two sums averaged. (The swept volume is exact
// either way; only the round-off depends on the formula, and on meshes with
// rigidly moving layers that round-off decides the relative flux.)
VELA_HD inline scalar triangleSweptVolume(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& A, const Vec3& B,
                                          const Vec3& C) {
    const scalar s = dot(A - a, cross(b - a, c - a)) + dot(B - b, cross(c - b, A - b)) +
                     dot(c - C, cross(B - C, A - C)) + dot(A - a, cross(b - a, c - a)) +
                     dot(b - B, cross(A - B, C - B)) + dot(c - C, cross(b - C, A - C));
    return scalar(1.0 / 12.0) * s;
}

// The decomposition point of a face: the area-weighted centre of the
// triangles (point, next point, point average), as v1912 face::centre.
VELA_HD inline Vec3 decompositionCentre(const label* v, label n, const Vec3* p, bool foundation) {
    if (n == 3) return scalar(1.0 / 3.0) * (p[v[0]] + p[v[1]] + p[v[2]]);
    Vec3 mid{};
    for (label k = 0; k < n; ++k) mid += p[v[k]];
    mid /= scalar(n);
    if (foundation) {
        // OpenFOAM 13's face::centre: weights projected on the face normal
        // (they differ on the non-planar faces of a deforming mesh).
        Vec3 sumN{};
        for (label k = 0; k < n; ++k) {
            const Vec3& q = p[v[k]];
            const Vec3& r = p[v[(k + 1) % n]];
            sumN += cross(r - q, mid - q);
        }
        const scalar magN = mag(sumN);
        const Vec3 hat = magN > vSmall ? sumN / magN : Vec3{};
        scalar sumAn = 0;
        Vec3 sumAnc{};
        for (label k = 0; k < n; ++k) {
            const Vec3& q = p[v[k]];
            const Vec3& r = p[v[(k + 1) % n]];
            const scalar an = dot(cross(r - q, mid - q), hat);
            sumAn += an;
            sumAnc += an * (q + r + mid);
        }
        return sumAn > vSmall ? ((scalar(1) / scalar(3)) * sumAnc) / sumAn : mid;
    }
    scalar sumA = 0;
    Vec3 sumAc{};
    for (label k = 0; k < n; ++k) {
        const Vec3& q = p[v[k]];
        const Vec3& r = p[v[(k + 1) % n]];
        const Vec3 c3 = q + r + mid;
        const scalar a2 = mag(cross(q - mid, r - mid));
        sumA += a2;
        sumAc += a2 * c3;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3) * sumA) : mid;
}

// Volume swept by the face with n points v moving from points p0 to p1:
// triangles from its decomposition centre to its edges, the centre last.
VELA_HD inline scalar faceSweptVolume(const label* v, label n, const Vec3* p0, const Vec3* p1, bool foundation) {
    const Vec3 c0 = decompositionCentre(v, n, p0, foundation);
    const Vec3 c1 = decompositionCentre(v, n, p1, foundation);
    scalar s = 0;
    for (label k = 0; k < n; ++k) {
        const label a = v[k], b = v[(k + 1) % n];
        s += triangleSweptVolume(c0, p0[a], p0[b], c1, p1[a], p1[b]);
    }
    return s;
}

// The interpolation weight and delta coefficients of a face, as
// FvMesh::build computes them. kind: 0 internal (Cn used), 1 coupled
// (cw, cd: the coupling's weight and delta), 2 plain boundary.
struct FaceCoeffs {
    scalar magSf, weight, deltaCoeff, nonOrthDeltaCoeff;
};
VELA_HD inline FaceCoeffs faceCoeffs(int kind, const Vec3& Sf, const Vec3& Cf, const Vec3& Co, const Vec3& Cn,
                                     scalar cw, const Vec3& cd) {
    FaceCoeffs r;
    r.magSf = mag(Sf);
    const Vec3 nf = Sf / (r.magSf < scalar(1e-300) ? scalar(1e-300) : r.magSf);  // std::max
    Vec3 d;
    if (kind == 0) {
        // OpenFOAM surfaceInterpolation::makeWeights
        const scalar dOwn = std::abs(dot(Sf, Cf - Co));
        const scalar dNei = std::abs(dot(Sf, Cn - Cf));
        r.weight = (dOwn + dNei > 0) ? dNei / (dOwn + dNei) : scalar(0.5);
        d = Cn - Co;
    } else if (kind == 1) {
        r.weight = cw;
        d = cd;
    } else if (kind == 3) {
        // nonConformalErrorFvPatch::delta: Cf - C.
        r.weight = 1;
        d = Cf - Co;
    } else {
        r.weight = 1;
        // OpenFOAM fvPatch::delta(): patch-normal component of Cf - C.
        d = nf * dot(nf, Cf - Co);
    }
    const scalar md = mag(d);
    const scalar magD = md < scalar(1e-300) ? scalar(1e-300) : md;  // std::max
    r.deltaCoeff = 1 / magD;
    const scalar nd = dot(nf, d), lo = scalar(0.05) * magD;
    r.nonOrthDeltaCoeff = 1 / (nd < lo ? lo : nd);  // std::max
    return r;
}

}  // namespace geom
}  // namespace vela
