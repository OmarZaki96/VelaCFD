// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Six-degree-of-freedom rigid-body motion. The algorithm follows OpenFOAM
// v1912's sixDoFRigidBodyMotion as measured by running it (clean-room: the
// state it writes after each step was matched to round-off on probe cases):
//
// - State: centre of rotation x, orientation Q (global = Q body), velocity
//   v, acceleration a, body angular momentum pi and body torque tau.
//   Inertia about the centre of rotation: the given principal moments plus
//   the parallel-axis terms m (|r|^2 - r_i^2), r = centre of mass - centre
//   of rotation.
// - Rotation by a body-frame vector p over a time h: the symmetric split
//   x(h/2) y(h/2) z(h) y(h/2) x(h/2), each a rotation R by -p_i h / I_i
//   about body axis i that turns p (p = R p) and Q (Q = Q R^T).
// - Forces: fluid force and moment (about x), weight at the centre of mass,
//   and the restraints. Accelerations a = F/m, tau = Q^T T, relaxed by
//   accelerationRelaxation from the second step on, projected by the
//   translational and rotational constraints.
// - Newmark (gamma, beta), symplectic and CrankNicolson (voc, aoc) steps as
//   documented in solve() below; accelerationDamping multiplies the
//   acceleration terms.

#include "vela/solvers/sixdof_motion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <stdexcept>

#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::solvers {

namespace {

using V = std::array<double, 3>;
using M = std::array<double, 9>;  // row-major

V vadd(const V& a, const V& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
V vsub(const V& a, const V& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V vscale(double s, const V& a) { return {s * a[0], s * a[1], s * a[2]}; }
double vdot(const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V vcross(const V& a, const V& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double vmag(const V& a) { return std::sqrt(vdot(a, a)); }
V mv(const M& m, const V& v) {
    return {m[0] * v[0] + m[1] * v[1] + m[2] * v[2], m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
            m[6] * v[0] + m[7] * v[1] + m[8] * v[2]};
}
M mT(const M& m) { return {m[0], m[3], m[6], m[1], m[4], m[7], m[2], m[5], m[8]}; }
M mm(const M& a, const M& b) {
    M r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
    return r;
}
M eye() { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
M outer(const V& a, const V& b) {
    return {a[0] * b[0], a[0] * b[1], a[0] * b[2], a[1] * b[0], a[1] * b[1],
            a[1] * b[2], a[2] * b[0], a[2] * b[1], a[2] * b[2]};
}
V toV(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
Vec3 toVec(const V& v) { return Vec3{scalar(v[0]), scalar(v[1]), scalar(v[2])}; }

// Rotation about coordinate axis `ax` by angle phi.
M axisRotation(int ax, double phi) {
    const double c = std::cos(phi), s = std::sin(phi);
    if (ax == 0) return {1, 0, 0, 0, c, -s, 0, s, c};
    if (ax == 1) return {c, 0, s, 0, 1, 0, -s, 0, c};
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

// The rotation taking unit vector n1 to unit vector n2 (about n1 x n2).
M rotationTensor(V n1, V n2) {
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
std::array<double, 4> quaternionOf(const M& R) {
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
M matrixOf(std::array<double, 4> q) {
    const double n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (double& c : q) c /= n;
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    return {1 - 2 * (y * y + z * z), 2 * (x * y - z * w),     2 * (x * z + y * w),
            2 * (x * y + z * w),     1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
            2 * (x * z - y * w),     2 * (y * z + x * w),     1 - 2 * (x * x + y * y)};
}
// Spherical interpolation from the identity to q at fraction t.
std::array<double, 4> slerpFromIdentity(const std::array<double, 4>& q, double t) {
    const double c = std::min(1.0, q[0]);
    const double ang = std::acos(c);
    if (ang < 1e-300) return {1, 0, 0, 0};
    const double s = std::sin(ang);
    const double a = std::sin((1 - t) * ang) / s, b = std::sin(t * ang) / s;
    return {a + b * q[0], b * q[1], b * q[2], b * q[3]};
}

V readV(const io::Dictionary& d, const std::string& key, const V& def) {
    if (!d.found(key)) return def;
    return toV(d.get<Vec3>(key));
}
M readTensor(const io::Dictionary& d, const std::string& key) {
    if (!d.found(key)) return eye();
    const std::vector<scalar> v = d.get<std::vector<scalar>>(key);
    if (v.size() != 9) throw std::runtime_error(d.path() + "/" + key + ": expected a tensor (9 values)");
    M m{};
    for (int i = 0; i < 9; ++i) m[i] = double(v[i]);
    return m;
}

struct Restraint {
    std::string name, type;
    V anchor{}, refAttachment{};
    double stiffness = 0, damping = 0, restLength = 0, coeff = 0;
    V axis{};
    M refQ = eye();
};

}  // namespace

struct SixDoFMotion::Impl {
    // Settings.
    std::vector<std::string> patches;
    double innerDistance = 0, outerDistance = 0;
    double mass = 0;
    V momentOfInertia{};  // principal, about the centre of mass
    V com0{}, cor0{};     // initial centre of mass and of rotation
    M Q0init = eye();     // initial orientation
    V g{};
    std::string rhoName = "rho";
    double rhoInf = 1;
    double aRelax = 1, aDamp = 1;
    std::string solver = "Newmark";
    double gamma = 0.5, beta = 0.25, voc = 0.5, aoc = 0.5;
    M tC = eye(), rC = eye();
    std::vector<Restraint> restraints;
    bool report = false;

    // State.
    V x{}, v{}, a{}, pi{}, tau{};
    M Q = eye();
    int nSolves = 0;

    // Mesh.
    std::vector<Vec3> points0;
    std::vector<double> scale;
    std::vector<char> fixedPoint;
    std::vector<Vec3> fixedValue;
    io::FieldData pointData;
    std::vector<Vec3> points;  // current

    V inertia() const {
        const V r = vsub(com0, cor0);
        const double r2 = vdot(r, r);
        return {momentOfInertia[0] + mass * (r2 - r[0] * r[0]), momentOfInertia[1] + mass * (r2 - r[1] * r[1]),
                momentOfInertia[2] + mass * (r2 - r[2] * r[2])};
    }
    V omega() const {
        const V I = inertia();
        return mv(Q, V{pi[0] / I[0], pi[1] / I[1], pi[2] / I[2]});
    }
    V centreOfMass() const { return vadd(x, mv(Q, mv(mT(Q0init), vsub(com0, cor0)))); }
    // A body point given at the initial position.
    V transformInitial(const V& p) const { return vadd(x, mv(Q, mv(mT(Q0init), vsub(p, cor0)))); }

    void rotate(V p, double h) {
        const V I = inertia();
        const int ax[5] = {0, 1, 2, 1, 0};
        const double f[5] = {0.5, 0.5, 1, 0.5, 0.5};
        for (int k = 0; k < 5; ++k) {
            const int i = ax[k];
            const M R = axisRotation(i, -f[k] * h * p[i] / I[i]);
            p = mv(R, p);
            Q = mm(Q, mT(R));
        }
    }
    void rotateMomentum(double h) {
        const V I = inertia();
        const int ax[5] = {0, 1, 2, 1, 0};
        const double f[5] = {0.5, 0.5, 1, 0.5, 0.5};
        for (int k = 0; k < 5; ++k) {
            const int i = ax[k];
            const M R = axisRotation(i, -f[k] * h * pi[i] / I[i]);
            pi = mv(R, pi);
            Q = mm(Q, mT(R));
        }
    }

    // Restraint force and moment (global, moment about x) at the current state.
    void restraintForces(V& F, V& T) const {
        F = {0, 0, 0};
        T = {0, 0, 0};
        const V w = omega();
        for (const Restraint& r : restraints) {
            if (r.type == "linearSpring") {
                const V att = transformInitial(r.refAttachment);
                const V d = vsub(att, r.anchor);
                const double L = vmag(d);
                const V e = vscale(1 / L, d);
                const V va = vadd(v, vcross(w, vsub(att, x)));
                const V f = vsub(vscale(-r.stiffness * (L - r.restLength), e), vscale(r.damping * vdot(va, e), e));
                F = vadd(F, f);
                T = vadd(T, vcross(vsub(att, x), f));
            } else if (r.type == "linearDamper") {
                // v1912 places this force at the origin.
                const V f = vscale(-r.coeff, v);
                F = vadd(F, f);
                T = vadd(T, vcross(vscale(-1, x), f));
            } else if (r.type == "sphericalAngularDamper") {
                T = vsub(T, vscale(r.coeff, w));
            } else if (r.type == "linearAxialAngularSpring") {
                const V refDir = mv(rotationTensor({1, 0, 0}, r.axis), V{0, 1, 0});
                V oldDir = mv(r.refQ, refDir), newDir = mv(Q, refDir);
                oldDir = vsub(oldDir, vscale(vdot(oldDir, r.axis), r.axis));
                newDir = vsub(newDir, vscale(vdot(newDir, r.axis), r.axis));
                oldDir = vscale(1 / vmag(oldDir), oldDir);
                newDir = vscale(1 / vmag(newDir), newDir);
                const double theta = std::acos(std::clamp(vdot(oldDir, newDir), -1.0, 1.0));
                V aDir = vscale(vdot(vcross(oldDir, newDir), r.axis), r.axis);
                const double m = vmag(aDir);
                if (m > 1e-300) {
                    aDir = vscale(1 / m, aDir);
                    T = vsub(T, vadd(vscale(r.stiffness * theta, aDir), vscale(r.damping * vdot(w, aDir), aDir)));
                }
            } else if (r.type == "sphericalAngularSpring") {
                for (int c = 0; c < 3; ++c) {
                    V e{}, f{};
                    e[c] = 1;
                    f[(c + 1) % 3] = 1;
                    const V ax = mv(r.refQ, e), ref = mv(r.refQ, f);
                    V nw = mv(Q, f);
                    nw = vsub(nw, vscale(vdot(nw, ax), ax));
                    T = vsub(T, vscale(r.stiffness * vdot(vcross(ref, nw), ax), ax));
                }
                T = vsub(T, vscale(r.damping, w));
            }
        }
    }

    // New accelerations from the external force and moment plus restraints
    // and weight, at the current state.
    void updateAcceleration(const V& fExt, const V& tExt) {
        V Fr, Tr;
        restraintForces(Fr, Tr);
        const V com = centreOfMass();
        const V W = vscale(mass, g);
        const V F = vadd(vadd(fExt, Fr), W);
        const V T = vadd(vadd(tExt, Tr), vcross(vsub(com, x), W));
        const V aNew = vscale(1 / mass, F);
        const V tauNew = mv(mT(Q), T);
        if (nSolves == 0) {
            a = aNew;
            tau = tauNew;
        } else {
            a = vadd(vscale(aRelax, aNew), vscale(1 - aRelax, a));
            tau = vadd(vscale(aRelax, tauNew), vscale(1 - aRelax, tau));
        }
    }

    // The state at the start of the time step: repeated solves in one step
    // (moveMeshOuterCorrectors) all advance from it, and relax the
    // accelerations against the previous solve's.
    V xS{}, vS{}, aS{}, piS{}, tauS{};
    M QS = eye();

    void solve(double dt, const V& fExt, const V& tExt, bool firstIter) {
        if (firstIter) {
            xS = x, vS = v, aS = a, piS = pi, tauS = tau;
            QS = Q;
        }
        const V x0 = xS, v0 = vS, a0 = aS, pi0 = piS, tau0 = tauS;
        const M Qs = QS;
        // (A repeated solve evaluates the accelerations at the previous
        // solve's state; the updates start from the step's.)
        if (solver == "Newmark") {
            updateAcceleration(fExt, tExt);
            v = mv(tC, vadd(v0, vscale(aDamp * dt, vadd(vscale(gamma, a), vscale(1 - gamma, a0)))));
            pi = mv(rC, vadd(pi0, vscale(aDamp * dt, vadd(vscale(gamma, tau), vscale(1 - gamma, tau0)))));
            x = vadd(x0, mv(tC, vadd(vscale(dt, v0),
                                     vscale(aDamp * dt * dt, vadd(vscale(beta, a), vscale(0.5 - beta, a0))))));
            const V pidt = mv(
                rC, vadd(vscale(dt, pi0), vscale(aDamp * dt * dt, vadd(vscale(beta, tau), vscale(0.5 - beta, tau0)))));
            Q = Qs;
            rotate(pidt, 1);
        } else if (solver == "symplectic") {
            v = mv(tC, vadd(v0, vscale(0.5 * aDamp * dt, a0)));
            pi = mv(rC, vadd(pi0, vscale(0.5 * aDamp * dt, tau0)));
            x = vadd(x0, mv(tC, vscale(dt, v)));
            Q = Qs;
            rotateMomentum(dt);
            updateAcceleration(fExt, tExt);
            v = mv(tC, vadd(v, vscale(0.5 * aDamp * dt, a)));
            pi = mv(rC, vadd(pi, vscale(0.5 * aDamp * dt, tau)));
        } else {  // CrankNicolson
            updateAcceleration(fExt, tExt);
            v = mv(tC, vadd(v0, vscale(aDamp * dt, vadd(vscale(aoc, a), vscale(1 - aoc, a0)))));
            pi = mv(rC, vadd(pi0, vscale(aDamp * dt, vadd(vscale(aoc, tau), vscale(1 - aoc, tau0)))));
            x = vadd(x0, mv(tC, vscale(dt, vadd(vscale(voc, v), vscale(1 - voc, v0)))));
            Q = Qs;
            rotate(mv(rC, vadd(vscale(voc, pi), vscale(1 - voc, pi0))), aDamp * dt);
        }
        ++nSolves;
    }

    void updatePoints() {
        // The body transform relative to its initial placement.
        const M R = mm(Q, mT(Q0init));
        const auto q = quaternionOf(R);
        const V dx = vsub(x, cor0);
        points.resize(points0.size());
        for (std::size_t i = 0; i < points0.size(); ++i) {
            if (fixedPoint[i]) {
                points[i] = points0[i] + fixedValue[i];
                continue;
            }
            const double s = scale[i];
            const V p0 = toV(points0[i]);
            if (s <= 0) {
                points[i] = points0[i];
                continue;
            }
            const M Rs = s >= 1 ? R : matrixOf(slerpFromIdentity(q, s));
            points[i] = toVec(vadd(vadd(cor0, vscale(s, dx)), mv(Rs, vsub(p0, cor0))));
        }
    }
};

SixDoFMotion::~SixDoFMotion() = default;

SixDoFMotion::SixDoFMotion(const io::Dictionary& c, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                           const io::Case& cs, const std::string& startTime, const Vec3* gravity)
    : d_(std::make_unique<Impl>()) {
    Impl& d = *d_;
    d.patches = c.get<std::vector<std::string>>("patches");
    d.innerDistance = c.get<scalar>("innerDistance");
    d.outerDistance = c.get<scalar>("outerDistance");
    d.mass = c.get<scalar>("mass");
    {
        const io::Entry* e = c.findEntry("momentOfInertia");
        if (!e) throw std::runtime_error(c.path() + "/momentOfInertia: missing");
        d.momentOfInertia = toV(c.get<Vec3>("momentOfInertia"));
    }
    d.com0 = toV(c.get<Vec3>("centreOfMass"));
    d.cor0 = readV(c, "centreOfRotation", d.com0);
    d.Q0init = readTensor(c, "orientation");
    d.Q = d.Q0init;
    d.v = readV(c, "velocity", {0, 0, 0});
    d.a = readV(c, "acceleration", {0, 0, 0});
    d.pi = readV(c, "angularMomentum", {0, 0, 0});
    d.tau = readV(c, "torque", {0, 0, 0});
    if (c.found("g"))
        d.g = toV(c.get<Vec3>("g"));
    else if (gravity)
        d.g = toV(*gravity);
    d.rhoName = c.getOrDefault<std::string>("rho", "rho");
    if (d.rhoName == "rhoInf") d.rhoInf = c.get<scalar>("rhoInf");
    d.aRelax = c.getOrDefault<scalar>("accelerationRelaxation", 1);
    d.aDamp = c.getOrDefault<scalar>("accelerationDamping", 1);
    d.report = c.getOrDefault<bool>("report", false);
    if (const io::Dictionary* sd = c.findDict("solver")) {
        d.solver = sd->get<std::string>("type");
        if (d.solver == "Newmark") {
            d.gamma = sd->getOrDefault<scalar>("gamma", 0.5);
            d.beta = sd->getOrDefault<scalar>("beta", 0.25);
        } else if (d.solver == "CrankNicolson") {
            d.voc = sd->getOrDefault<scalar>("voc", 0.5);
            d.aoc = sd->getOrDefault<scalar>("aoc", 0.5);
        } else if (d.solver != "symplectic") {
            io::refuse("dynamicMesh", sd->path() + "/type: sixDoF solver " + d.solver +
                                          " is not supported (Newmark, symplectic and CrankNicolson are)");
        }
    }
    for (const char* k : {"updateControl", "updateInterval"}) {
        if (c.found(k)) io::notices().ignored(c, k, "the body moves every time step, as with updateControl timeStep 1");
    }
    if (const io::Dictionary* cd = c.findDict("constraints")) {
        for (const io::Entry* e : cd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& k = *cd->findDict(e->keyword());
            const std::string t = k.get<std::string>("sixDoFRigidBodyMotionConstraint");
            if (t == "line") {
                V dir = toV(k.get<Vec3>("direction"));
                dir = vscale(1 / vmag(dir), dir);
                d.tC = mm(d.tC, outer(dir, dir));
                if (k.found("centreOfRotation")) d.cor0 = toV(k.get<Vec3>("centreOfRotation"));
            } else if (t == "axis") {
                V ax = toV(k.get<Vec3>("axis"));
                ax = vscale(1 / vmag(ax), ax);
                d.rC = mm(d.rC, outer(ax, ax));
            } else {
                io::refuse("dynamicMesh",
                           k.path() + ": sixDoF constraint " + t + " is not supported yet (line and axis are)");
            }
        }
    }
    if (const io::Dictionary* rd = c.findDict("restraints")) {
        for (const io::Entry* e : rd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& k = *rd->findDict(e->keyword());
            Restraint r;
            r.name = e->keyword();
            r.type = k.get<std::string>("sixDoFRigidBodyMotionRestraint");
            if (r.type == "linearSpring") {
                r.anchor = toV(k.get<Vec3>("anchor"));
                r.refAttachment = toV(k.get<Vec3>("refAttachmentPt"));
                r.stiffness = k.get<scalar>("stiffness");
                r.damping = k.get<scalar>("damping");
                r.restLength = k.get<scalar>("restLength");
            } else if (r.type == "linearDamper" || r.type == "sphericalAngularDamper") {
                r.coeff = k.get<scalar>("coeff");
            } else if (r.type == "linearAxialAngularSpring") {
                r.axis = toV(k.get<Vec3>("axis"));
                r.axis = vscale(1 / vmag(r.axis), r.axis);
                r.stiffness = k.get<scalar>("stiffness");
                r.damping = k.get<scalar>("damping");
                r.refQ = readTensor(k, "referenceOrientation");
            } else if (r.type == "sphericalAngularSpring") {
                r.stiffness = k.get<scalar>("stiffness");
                r.damping = k.get<scalar>("damping");
                r.refQ = readTensor(k, "referenceOrientation");
            } else {
                io::refuse("dynamicMesh", k.path() + ": sixDoF restraint " + r.type +
                                              " is not supported yet (linearSpring, linearDamper, "
                                              "linearAxialAngularSpring, sphericalAngularSpring and "
                                              "sphericalAngularDamper are)");
            }
            d.restraints.push_back(r);
        }
    }
    d.x = d.cor0;
    // The initial velocity and angular momentum obey the constraints.
    d.v = mv(d.tC, d.v);
    d.pi = mv(d.rC, d.pi);

    // A restart: the state written at the start time.
    namespace fs = std::filesystem;
    const fs::path stateFile = fs::path(cs.dataDir()) / startTime / "uniform" / "sixDoFRigidBodyMotionState";
    if (fs::exists(stateFile)) {
        const io::Dictionary s = io::readDictionary(stateFile.string(), cs.parseOptions());
        d.x = readV(s, "centreOfRotation", d.x);
        d.Q = readTensor(s, "orientation");
        d.v = readV(s, "velocity", d.v);
        d.a = readV(s, "acceleration", d.a);
        d.pi = readV(s, "angularMomentum", d.pi);
        d.tau = readV(s, "torque", d.tau);
    }

    // Points: the motion scale from the distance to the nearest patch point.
    d.points0 = points0;
    std::vector<label> patchIds;
    for (const std::string& n : d.patches) {
        label id = -1;
        for (std::size_t i = 0; i < mesh.patches.size(); ++i)
            if (mesh.patches[i].name == n) id = static_cast<label>(i);
        if (id < 0) throw std::runtime_error(c.path() + "/patches: no patch " + n);
        patchIds.push_back(id);
    }
    std::vector<char> onBody(points0.size(), 0);
    std::vector<Vec3> bodyPts;
    for (label id : patchIds) {
        const Patch& p = mesh.patches[id];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* fv = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                if (!onBody[fv[k]]) {
                    onBody[fv[k]] = 1;
                    bodyPts.push_back(points0[fv[k]]);
                }
            }
        }
    }
    // Nearest body point: a uniform grid over the body points.
    Vec3 lo = bodyPts.empty() ? Vec3{} : bodyPts[0], hi = lo;
    for (const Vec3& p : bodyPts) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    d.scale.assign(points0.size(), 0.0);
    const double di = d.innerDistance, dO = d.outerDistance;
    const double pi = 3.14159265358979323846;
    for (std::size_t i = 0; i < points0.size(); ++i) {
        const Vec3& p = points0[i];
        // Lower bound of the distance from the bounding box: skip far points.
        const double bx = std::max({double(lo.x - p.x), 0.0, double(p.x - hi.x)});
        const double by = std::max({double(lo.y - p.y), 0.0, double(p.y - hi.y)});
        const double bz = std::max({double(lo.z - p.z), 0.0, double(p.z - hi.z)});
        if (bx * bx + by * by + bz * bz >= dO * dO) continue;
        double best = 1e300;
        for (const Vec3& b : bodyPts) {
            const double dx = double(p.x - b.x), dy = double(p.y - b.y), dz = double(p.z - b.z);
            best = std::min(best, dx * dx + dy * dy + dz * dz);
        }
        const double dist = std::sqrt(best);
        const double lin = std::min(std::max((dO - dist) / (dO - di), 0.0), 1.0);
        d.scale[i] = std::min(std::max(0.5 - 0.5 * std::cos(lin * pi), 0.0), 1.0);
    }

    // pointDisplacement: fixedValue patches keep their values; the body's
    // patches and constraint patches follow the body.
    std::vector<label> sizes;
    std::vector<std::vector<label>> pts;
    for (const Patch& p : mesh.patches) {
        std::vector<label> pp;
        std::vector<char> seen(points0.size(), 0);
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label* fv = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (!seen[fv[k]]) {
                    seen[fv[k]] = 1;
                    pp.push_back(fv[k]);
                }
        }
        sizes.push_back(static_cast<label>(pp.size()));
        pts.push_back(std::move(pp));
    }
    const std::string path = cs.dataDir() + "/" + startTime + "/pointDisplacement";
    d.pointData = io::readField(path, &cs.meshExtras().patches, &sizes, mesh.nPoints(), cs.parseOptions());
    d.fixedPoint.assign(points0.size(), 0);
    d.fixedValue.assign(points0.size(), Vec3{});
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const io::PatchFieldData& pd = d.pointData.patches[i];
        const bool body = std::find(patchIds.begin(), patchIds.end(), static_cast<label>(i)) != patchIds.end();
        if (pd.type == "fixedValue") {
            const std::vector<double> v = d.pointData.patchValues(i, pts[i].size());
            for (std::size_t k = 0; k < pts[i].size(); ++k) {
                const auto q = static_cast<std::size_t>(pts[i][k]);
                d.fixedPoint[q] = 1;
                if (!v.empty()) d.fixedValue[q] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            }
        } else if (!body && pd.type != "calculated" && pd.type != "zeroGradient") {
            io::refuse("dynamicMesh", path + ": patch " + mesh.patches[i].name + ": point condition " + pd.type +
                                          " is not supported with sixDoFRigidBodyMotion yet (fixedValue, "
                                          "calculated and zeroGradient are)");
        }
    }
    // The points of the start time (the current state).
    d.updatePoints();
}

const std::vector<std::string>& SixDoFMotion::patches() const { return d_->patches; }
const std::string& SixDoFMotion::rhoName() const { return d_->rhoName; }
double SixDoFMotion::rhoInf() const { return d_->rhoInf; }
Vec3 SixDoFMotion::centreOfRotation() const { return toVec(d_->x); }

std::vector<Vec3> SixDoFMotion::newPoints(double deltaT, double, const Vec3& fluidForce, const Vec3& fluidMoment,
                                          bool firstIter) {
    d_->solve(deltaT, toV(fluidForce), toV(fluidMoment), firstIter);
    d_->updatePoints();
    return d_->points;
}

io::FieldData SixDoFMotion::writeData() const {
    io::FieldData p = d_->pointData;
    p.internalUniform = false;
    p.internal.clear();
    for (std::size_t i = 0; i < d_->points.size(); ++i) {
        const Vec3 dp = d_->points[i] - d_->points0[i];
        p.internal.insert(p.internal.end(), {double(dp.x), double(dp.y), double(dp.z)});
    }
    return p;
}

void SixDoFMotion::writeState(const std::string& timeDir, const std::string& location) const {
    const Impl& d = *d_;
    io::WriteOptions opts;
    std::string s = io::fileHeader("dictionary", location, "sixDoFRigidBodyMotionState", opts);
    const auto vec = [](const V& v) {
        std::string o = "(";
        for (int i = 0; i < 3; ++i) {
            if (i) o += " ";
            io::appendScalar(o, v[i], 0);
        }
        return o + ")";
    };
    std::string q = "(";
    for (int i = 0; i < 9; ++i) {
        if (i) q += " ";
        io::appendScalar(q, d.Q[i], 0);
    }
    q += ")";
    s += "\ncentreOfRotation " + vec(d.x) + ";\n\norientation     " + q + ";\n\nvelocity        " + vec(d.v) +
         ";\n\nacceleration    " + vec(d.a) + ";\n\nangularMomentum " + vec(d.pi) + ";\n\ntorque          " +
         vec(d.tau) + ";\n\n" + io::fileFooter();
    std::filesystem::create_directories(std::filesystem::path(timeDir) / "uniform");
    io::writeFileContents((std::filesystem::path(timeDir) / "uniform" / "sixDoFRigidBodyMotionState").string(), s,
                          false);
}

std::string SixDoFMotion::description() const {
    const Impl& d = *d_;
    std::size_t n = 0;
    for (double s : d.scale) n += s > 0;
    return "sixDoFRigidBodyMotion (" + d.solver + ", mass " + std::to_string(d.mass) + ", " +
           std::to_string(d.restraints.size()) + " restraint(s), " + std::to_string(n) + " points moving)";
}

}  // namespace vela::solvers
