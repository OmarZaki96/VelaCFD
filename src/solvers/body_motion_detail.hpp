// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Internal helpers of the rigid-body mesh motions (sixDoFRigidBodyMotion,
// rigidBodyMotion): 3-vector and 3x3 algebra in double precision,
// quaternions, and the mesh points that follow a body.

#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"
#include "vela/solvers/body_motion.hpp"

namespace vela::solvers {
// Distance from every point (of `points`, default the mesh points) to the
// nearest point of the listed patches by an OpenFOAM-style point-edge wave
// (laplacian_motion.cpp); unreached points get 1e15.
// maxDist: a point farther than that from its origin keeps the distance
// but passes nothing on (OpenFOAM's pointDist).
std::vector<scalar> pointEdgeWaveDistance(const PolyMesh& mesh, const std::vector<std::string>& patches,
                                          const std::vector<Vec3>* points = nullptr, double maxDist = 0,
                                          const std::vector<parallel::ProcessorPatch>* procs = nullptr);
// The same wave from the given seed points (in this order; repeats are
// skipped) at positions X; unreached points get `unreached`.
// Decomposed runs pass the processor patches (collective): OpenFOAM's
// processor-patch and collocated-point exchanges.
std::vector<scalar> pointEdgeWaveDistance(const PolyMesh& mesh, const std::vector<label>& seeds,
                                          const std::vector<Vec3>& X, double maxDist, scalar unreached,
                                          const std::vector<parallel::ProcessorPatch>* procs = nullptr);
}  // namespace vela::solvers

namespace vela::solvers::bodymotion {

using V = std::array<double, 3>;
using M = std::array<double, 9>;  // row-major

inline V vadd(const V& a, const V& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline V vsub(const V& a, const V& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline V vscale(double s, const V& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline double vdot(const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline V vcross(const V& a, const V& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline double vmag(const V& a) { return std::sqrt(vdot(a, a)); }
inline V mv(const M& m, const V& v) {
    return {m[0] * v[0] + m[1] * v[1] + m[2] * v[2], m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
            m[6] * v[0] + m[7] * v[1] + m[8] * v[2]};
}
inline M mT(const M& m) { return {m[0], m[3], m[6], m[1], m[4], m[7], m[2], m[5], m[8]}; }
inline M mm(const M& a, const M& b) {
    M r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
    return r;
}
inline M eye() { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
inline M msub(const M& a, const M& b) {
    M r;
    for (int i = 0; i < 9; ++i) r[i] = a[i] - b[i];
    return r;
}
inline M outer(const V& a, const V& b) {
    return {a[0] * b[0], a[0] * b[1], a[0] * b[2], a[1] * b[0], a[1] * b[1],
            a[1] * b[2], a[2] * b[0], a[2] * b[1], a[2] * b[2]};
}
inline V toV(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
inline Vec3 toVec(const V& v) { return Vec3{scalar(v[0]), scalar(v[1]), scalar(v[2])}; }

// Rotation about coordinate axis `ax` by angle phi.
inline M axisRotation(int ax, double phi) {
    const double c = std::cos(phi), s = std::sin(phi);
    if (ax == 0) return {1, 0, 0, 0, c, -s, 0, s, c};
    if (ax == 1) return {c, 0, s, 0, 1, 0, -s, 0, c};
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

// The rotation taking unit vector n1 to unit vector n2 (about n1 x n2).
inline M rotationTensor(V n1, V n2) {
    n1 = vscale(1 / vmag(n1), n1);
    n2 = vscale(1 / vmag(n2), n2);
    const double c = vdot(n1, n2);
    V k = vcross(n1, n2);
    const double s = vmag(k);
    if (s < 1e-15) return eye();
    k = vscale(1 / s, k);
    const M K = {0, -k[2], k[1], k[2], 0, -k[0], -k[1], k[0], 0};
    const M K2 = mm(K, K);
    M r = eye();
    for (int i = 0; i < 9; ++i) r[i] += s * K[i] + (1 - c) * K2[i];
    return r;
}

// Unit quaternion (w, x, y, z) of a rotation matrix, and back.
inline std::array<double, 4> quaternionOf(const M& R) {
    std::array<double, 4> q{};
    const double tr = R[0] + R[4] + R[8];
    if (tr > 0) {
        const double s = 2 * std::sqrt(tr + 1);
        q = {s / 4, (R[7] - R[5]) / s, (R[2] - R[6]) / s, (R[3] - R[1]) / s};
    } else if (R[0] > R[4] && R[0] > R[8]) {
        const double s = 2 * std::sqrt(1 + R[0] - R[4] - R[8]);
        q = {(R[7] - R[5]) / s, s / 4, (R[1] + R[3]) / s, (R[2] + R[6]) / s};
    } else if (R[4] > R[8]) {
        const double s = 2 * std::sqrt(1 + R[4] - R[0] - R[8]);
        q = {(R[2] - R[6]) / s, (R[1] + R[3]) / s, s / 4, (R[5] + R[7]) / s};
    } else {
        const double s = 2 * std::sqrt(1 + R[8] - R[0] - R[4]);
        q = {(R[3] - R[1]) / s, (R[2] + R[6]) / s, (R[5] + R[7]) / s, s / 4};
    }
    if (q[0] < 0)
        for (double& c : q) c = -c;
    return q;
}
// OpenFOAM 13's quaternion(rotationTensor) (its rounding matters: the
// slerp takes acos of w).
inline std::array<double, 4> quaternionOfOf13(const M& R) {
    const double tr = R[0] + R[4] + R[8];
    if (tr > 0) {
        const double s = 0.5 / std::sqrt(tr + 1.0);
        return {0.25 / s, (R[7] - R[5]) * s, (R[2] - R[6]) * s, (R[3] - R[1]) * s};
    }
    if (R[0] > R[4] && R[0] > R[8]) {
        const double s = 2.0 * std::sqrt(1.0 + R[0] - R[4] - R[8]);
        return {(R[7] - R[5]) / s, 0.25 * s, (R[1] + R[3]) / s, (R[2] + R[6]) / s};
    }
    if (R[4] > R[8]) {
        // OpenFOAM 13 writes w = (xz - xz)/s here.
        const double s = 2.0 * std::sqrt(1.0 + R[4] - R[0] - R[8]);
        return {(R[2] - R[2]) / s, (R[1] + R[3]) / s, 0.25 * s, (R[5] + R[7]) / s};
    }
    const double s = 2.0 * std::sqrt(1.0 + R[8] - R[0] - R[4]);
    return {(R[3] - R[1]) / s, (R[2] + R[6]) / s, (R[5] + R[7]) / s, 0.25 * s};
}
inline M matrixOf(std::array<double, 4> q) {
    const double n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (double& c : q) c /= n;
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    return {1 - 2 * (y * y + z * z), 2 * (x * y - z * w),     2 * (x * z + y * w),
            2 * (x * y + z * w),     1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
            2 * (x * z - y * w),     2 * (y * z + x * w),     1 - 2 * (x * x + y * y)};
}
// OpenFOAM 13's quaternion::R() (no normalisation).
inline M matrixOfOf13(const std::array<double, 4>& q) {
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    const double w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
    const double txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y, tyz = 2 * y * z, twx = 2 * w * x;
    return {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
            tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
}
// Spherical interpolation from the identity to q at fraction t.
inline std::array<double, 4> slerpFromIdentity(const std::array<double, 4>& q, double t) {
    const double c = std::min(1.0, q[0]);
    const double ang = std::acos(c);
    if (ang < 1e-300) return {1, 0, 0, 0};
    const double s = std::sin(ang);
    const double a = std::sin((1 - t) * ang) / s, b = std::sin(t * ang) / s;
    return {a + b * q[0], b * q[1], b * q[2], b * q[3]};
}
// OpenFOAM 13's slerp(I, q, t) = I*pow(q, t), pow through exp(t log q)
// (its own rounding: acos(w/|q|) of a small rotation).
inline std::array<double, 4> slerpFromIdentityOf13(const std::array<double, 4>& q, double t) {
    const double vv = q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    const double magQ = std::sqrt(q[0] * q[0] + vv), magV = std::sqrt(vv);
    double p[3] = {q[1], q[2], q[3]};
    if (magV != 0 && magQ != 0) {
        const double a = t * std::acos(q[0] / magQ);
        for (double& x : p) x = x / magV * a;
    }
    const double magP = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    std::array<double, 4> e{1, 0, 0, 0};
    if (magP != 0) {
        const double sn = std::sin(magP);
        e = {std::cos(magP), sn * p[0] / magP, sn * p[1] / magP, sn * p[2] / magP};
    }
    const double s = std::pow(magQ, t);
    return {s * e[0], s * e[1], s * e[2], s * e[3]};
}

inline V readV(const io::Dictionary& d, const std::string& key, const V& def) {
    if (!d.found(key)) return def;
    return toV(d.get<Vec3>(key));
}
inline M readTensor(const io::Dictionary& d, const std::string& key) {
    if (!d.found(key)) return eye();
    const std::vector<scalar> v = d.get<std::vector<scalar>>(key);
    if (v.size() != 9) throw std::runtime_error(d.path() + "/" + key + ": expected a tensor (9 values)");
    M m{};
    for (int i = 0; i < 9; ++i) m[i] = double(v[i]);
    return m;
}

// The points of a mesh moved by a body: each point's weight is 1 within
// innerDistance of the body's patch points and falls to 0 at outerDistance
// (0.5 - 0.5 cos(pi (outer - d)/(outer - inner)), d the distance to the
// nearest patch point by a point-edge wave in serial runs); points on fixedValue patches of pointDisplacement
// keep their values.
struct BodyPoints {
    std::vector<Vec3> points0;
    std::vector<double> scale;
    double innerDistance = 0, outerDistance = 0;
    std::vector<char> fixedPoint;
    std::vector<Vec3> fixedValue;
    io::FieldData pointData;   // pointDisplacement as read (patch conditions)
    std::vector<Vec3> points;  // current
    std::vector<label> patchIds;
    struct PatchCondition {
        bool symmetry = false;  // else fixedValue
        Vec3 n{};               // symmetryPlane: mean unit face normal
        std::vector<label> pts;
    };
    std::vector<PatchCondition> conditions;  // patch order
    std::vector<label> cornerPts;
    std::vector<Tensor> cornerT;
    // Decomposed runs: the processor-shared points (their displacement is
    // synchronised before the corner constraints).
    std::shared_ptr<const parallel::SharedPoints> shared;

    // what: the motion solver's name (for messages).
    void init(const io::Dictionary& coeffs, const std::vector<std::string>& patches, double innerDistance,
              double outerDistance, const PolyMesh& mesh, const std::vector<Vec3>& points0, const io::Case& c,
              const std::string& startTime, const std::string& what);
    // pointDisplacement = points - points0.
    io::FieldData writeData() const;
    // With symmetryPlane patches: the pointDisplacement conditions after the
    // body motion, as OpenFOAM v1912's constrainDisplacement (each patch in
    // order: fixedValue sets its value, symmetryPlane takes the mean of the
    // displacement and its mirror image; then points on the edges of
    // constraint patches get their combined constraint).
    void constrain(std::vector<Vec3>& points) const;
    std::size_t nMoving() const;
};

std::unique_ptr<BodyMotion> newRigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& coeffs,
                                               const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                               const io::Case& c, const std::string& startTime, const Vec3* gravity);

}  // namespace vela::solvers::bodymotion
