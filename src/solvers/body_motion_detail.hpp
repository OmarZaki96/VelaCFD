// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Internal helpers of the rigid-body mesh motions (sixDoFRigidBodyMotion,
// rigidBodyMotion): 3-vector and 3x3 algebra in double precision,
// quaternions, and the mesh points that follow a body.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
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
// skipped) at positions X; unreached points get `unreached`. End points
// (OpenFOAM 14's pointDist end patches and zones) block the wave: nothing
// passes into or through them, and they get `unreached`. A point that is
// both a seed and an end point is an end point (the later setting wins).
// Decomposed runs pass the processor patches (collective): OpenFOAM's
// processor-patch and collocated-point exchanges.
std::vector<scalar> pointEdgeWaveDistance(const PolyMesh& mesh, const std::vector<label>& seeds,
                                          const std::vector<Vec3>& X, double maxDist, scalar unreached,
                                          const std::vector<label>& ends = {},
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

// OpenFOAM 13 form: slerp(I, q, t) = pow(q, t) = |q|^t exp(t acos(w/|q|) v/|v|),
// and the point transform q (p - t) q*. The acos near 1 loses digits for
// small angles, so this differs from slerpFromIdentity by round-off of the
// angle (relative 1e-5 at 1e-6 rad), which mesh-point comparisons see.
inline std::array<double, 4> powQuaternion13(const std::array<double, 4>& q, double t) {
    const double magQ = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    const double magV = std::sqrt(q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    std::array<double, 3> v{q[1], q[2], q[3]};
    if (magV != 0 && magQ != 0) {
        const double a = t * std::acos(q[0] / magQ);
        for (double& c : v) {
            c /= magV;
            c *= a;
        }
    }
    const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    std::array<double, 4> e{1, 0, 0, 0};
    if (m != 0) {
        const double sm = std::sin(m);
        e = {std::cos(m), sm * v[0] / m, sm * v[1] / m, sm * v[2] / m};
    }
    const double scale = std::pow(magQ, t);
    for (double& c : e) c *= scale;
    return e;
}
// q u q* as OpenFOAM's quaternion::transform: (q * (0, u)) * conjugate(q).
inline V quaternionTransform13(const std::array<double, 4>& q, const V& u) {
    const double w = q[0];
    const V qv{q[1], q[2], q[3]};
    // mulq0v(u) = (-(v.u), w u + v x u)
    const double aw = -(qv[0] * u[0] + qv[1] * u[1] + qv[2] * u[2]);
    const V av{w * u[0] + (qv[1] * u[2] - qv[2] * u[1]), w * u[1] + (qv[2] * u[0] - qv[0] * u[2]),
               w * u[2] + (qv[0] * u[1] - qv[1] * u[0])};
    // (aw, av) * (w, -qv): vector part = aw (-qv) + w av + av x (-qv)
    const V b{-qv[0], -qv[1], -qv[2]};
    return {aw * b[0] + w * av[0] + (av[1] * b[2] - av[2] * b[1]),
            aw * b[1] + w * av[1] + (av[2] * b[0] - av[0] * b[2]),
            aw * b[2] + w * av[2] + (av[0] * b[1] - av[1] * b[0])};
}

// OpenFOAM's quaternion arithmetic (w, x, y, z), as OpenFOAM 14's point
// movers use it.
inline std::array<double, 4> ofQmul(const std::array<double, 4>& a, const std::array<double, 4>& b) {
    const V av{a[1], a[2], a[3]}, bv{b[1], b[2], b[3]};
    const V c = vcross(av, bv);
    return {a[0] * b[0] - (av[0] * bv[0] + av[1] * bv[1] + av[2] * bv[2]), a[0] * bv[0] + b[0] * av[0] + c[0],
            a[0] * bv[1] + b[0] * av[1] + c[1], a[0] * bv[2] + b[0] * av[2] + c[2]};
}
// quaternion::transform: (mulq0v(u)*conjugate(q)).v().
inline V ofQtransform(const std::array<double, 4>& q, const V& u) {
    const V qv{q[1], q[2], q[3]};
    const V c = vcross(qv, u);
    const std::array<double, 4> m{-(qv[0] * u[0] + qv[1] * u[1] + qv[2] * u[2]), q[0] * u[0] + c[0], q[0] * u[1] + c[1],
                                  q[0] * u[2] + c[2]};
    const std::array<double, 4> r = ofQmul(m, {q[0], -q[1], -q[2], -q[3]});
    return {r[1], r[2], r[3]};
}
// OpenFOAM 14 multiRigidBody: a point's weights from its body weights w_b
// (bodies, then the exterior, in w on entry): w_b/(1 - w_b)^0.62, limited by
// 1/(1 + their sum), the exterior taking the rest; and the weighted average
// of the septernions (r, t) (septernion::average: the sign test, normalised).
inline void of14Average(std::vector<double>& w, const std::vector<std::array<double, 4>>& r, const std::vector<V>& t,
                        std::array<double, 4>& sr, V& st) {
    const double small = std::numeric_limits<double>::epsilon();
    const std::size_t nb = w.size() - 1;
    double sumw = 1;
    for (std::size_t j = 0; j <= nb; ++j) {
        w[j] = w[j] / std::pow(std::max(1 - w[j], small), 0.62);
        sumw += w[j];
    }
    const double lambda = 1 / sumw;
    sumw = 0;
    for (std::size_t j = 0; j < nb; ++j) {
        w[j] = lambda * w[j];
        sumw += w[j];
    }
    w[nb] = 1 - sumw;
    st = vscale(w[0], t[0]);
    sr = {w[0] * r[0][0], w[0] * r[0][1], w[0] * r[0][2], w[0] * r[0][3]};
    for (std::size_t j = 1; j <= nb; ++j) {
        st = vadd(st, vscale(w[j], t[j]));
        const double d = sr[0] * r[j][0] + (sr[1] * r[j][1] + sr[2] * r[j][2] + sr[3] * r[j][3]);
        const double sg = d > 0 ? 1.0 : -1.0;
        for (int c = 0; c < 4; ++c) sr[c] += sg * (w[j] * r[j][c]);
    }
    const double mq = std::sqrt(sr[0] * sr[0] + (sr[1] * sr[1] + sr[2] * sr[2] + sr[3] * sr[3]));
    for (double& c : sr) c /= mq;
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
        bool symmetry = false;  // else fixedValue (or exprValue)
        Vec3 n{};               // symmetryPlane: mean unit face normal
        std::vector<label> pts;
        // exprValue: the patch, its expression, and its last values (the
        // start state: the values read).
        bool expr = false;
        label patch = -1;
        std::string valueExpr;
        std::vector<std::string> variables;
        mutable std::vector<Vec3> values;
    };
    std::vector<PatchCondition> conditions;  // patch order
    // exprValue patches: the mesh, the time of the step being solved, and
    // whether constrain() evaluates the expressions (false at the start
    // state: the values read); lastPoints are the mesh points before the
    // current move (pts()).
    const PolyMesh* polyMesh = nullptr;
    double time = 0;
    bool evaluateExpr = false;
    mutable std::vector<Vec3> lastPoints;
    std::vector<label> cornerPts;
    std::vector<Tensor> cornerT;
    // Decomposed runs: the processor-shared points (their displacement is
    // synchronised before the corner constraints).
    std::shared_ptr<const parallel::SharedPoints> shared;
    // OpenFOAM 14's point movers read no pointDisplacement: no patch
    // conditions, and nothing to write.
    bool readPointConditions = true;
    // A solver rebuilt after a refinement of a restarted run: the start
    // time's pointDisplacement is of the mesh before the refinement, so only
    // its conditions are read; the fixed points take the displacement mapped
    // through the refinement (heldValues), as OpenFOAM maps pointDisplacement.
    bool valuesFromMapped = false;

    // what: the motion solver's name (for messages).
    void init(const io::Dictionary& coeffs, const std::vector<std::string>& patches, double innerDistance,
              double outerDistance, const PolyMesh& mesh, const std::vector<Vec3>& points0, const io::Case& c,
              const std::string& startTime, const std::string& what);
    // pointDisplacement = points - points0.
    io::FieldData writeData() const;
    // With symmetryPlane patches: the pointDisplacement conditions after the
    // body motion, as OpenFOAM v1912's constrainDisplacement (each patch in
    // order: fixedValue sets its value, symmetryPlane takes the mean of the
    // displacement and its mirror image, exprValue puts its previous values
    // and then its expression; then points on the edges of constraint
    // patches get their combined constraint).
    void constrain(std::vector<Vec3>& points) const;
    void evaluateExpression(const PatchCondition& pc, std::vector<Vec3>& points) const;
    std::size_t nMoving() const;
};

std::unique_ptr<BodyMotion> newRigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& coeffs,
                                               const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                               const io::Case& c, const std::string& startTime, const Vec3* gravity);

}  // namespace vela::solvers::bodymotion
