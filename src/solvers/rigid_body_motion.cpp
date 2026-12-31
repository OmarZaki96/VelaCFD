// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// rigidBodyMotion (OpenFOAM's rigidBodyMeshMotion): a rigid body attached
// to the fixed frame by a chain of joints moves under the fluid force and
// moment on its patches, gravity and its restraints. The algorithm follows
// OpenFOAM v1912 as measured by running it (clean-room: the state it writes
// after each step was matched to round-off on probe cases):
//
// - Generalised coordinates q: one per joint of the chain (Px, Py, Pz, Pa
//   translations and Rx, Ry, Rz, Ra rotations, each along or about its axis
//   in the frame the previous joints leave; Pxyz, Rxyz, Ryxz and Rzyx are
//   three of them; composite lists them). The body's initial placement is
//   `transform (E) (r)`: rotation E^T (E is the coordinate transform) about
//   the origin r.
// - Forward dynamics H(q) qDdot = Q - c(q, qDot), with H = m Jv^T Jv + Jw^T
//   I Jw (Jv the Jacobian of the centre of mass, Jw of the angular velocity),
//   c the velocity-product terms, Q the generalised forces of gravity, the
//   fluid force and moment and the restraints.
// - Accelerations relaxed in every solve: qDdot = r a + (1 - r) qDdot.
// - Newmark (gamma, beta) and Crank-Nicolson (voc, aoc) evaluate the forces
//   at the current state; symplectic at the half-step-updated one.
// - Mesh points: the relative body transform as a rotation Rrel about the
//   global origin after a translation t, interpolated by the point weight w:
//   x = slerp(I, Rrel, w) (p0 - w t).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "body_motion_detail.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::solvers::bodymotion {

namespace {

using Vn = std::vector<double>;

struct Joint {
    bool prismatic = false;
    V axis{};  // unit, in the frame of the previous joint
};

struct Restraint {
    std::string name, type;
    std::size_t body = 0;
    V anchor{}, refAttachment{};
    double stiffness = 0, damping = 0, restLength = 0, coeff = 0;
    V axis{};
    M refQ = eye();
    std::shared_ptr<fv::Function1<Vec3>> omega;  // prescribedRotation
    std::shared_ptr<fv::Function1<Vec3>> force;  // externalForce (global, at the fixed anchor)
};

// Numbers of an entry's tokens, punctuation skipped.
std::vector<double> numbers(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || e->isDict()) throw std::runtime_error(d.path() + "/" + key + ": missing");
    std::vector<double> v;
    for (const io::Token& t : e->stream()) {
        if (t.isNumber())
            v.push_back(t.number());
        else if (t.isCompound() && !t.compound->isLabel)
            v.insert(v.end(), t.compound->data.begin(), t.compound->data.end());
        else if (!t.isPunct())
            throw std::runtime_error(d.path() + "/" + key + ": unexpected " + t.toString());
    }
    return v;
}

// The dictionaries of a list entry such as `joints ( { type Px; } ... );`.
std::vector<io::Dictionary> dictList(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || e->isDict()) throw std::runtime_error(d.path() + "/" + key + ": missing");
    std::vector<io::Dictionary> out;
    const io::TokenList& ts = e->stream();
    std::size_t i = 0;
    while (i < ts.size()) {
        if (!ts[i].isPunct('{')) {
            ++i;
            continue;
        }
        int depth = 0;
        std::size_t j = i;
        io::TokenList body;
        for (; j < ts.size(); ++j) {
            if (ts[j].isPunct('{')) ++depth;
            if (ts[j].isPunct('}') && --depth == 0) break;
            if (j > i) body.push_back(ts[j]);
        }
        out.push_back(io::parseDictionary(io::toString(body), d.path() + "/" + key));
        i = j + 1;
    }
    return out;
}

V unit(V a) { return vscale(1 / vmag(a), a); }

void addJoint(const io::Dictionary& jd, const std::string& path, std::vector<Joint>& joints) {
    const std::string t = jd.get<std::string>("type");
    const auto ax = [](int i) {
        V a{0, 0, 0};
        a[i] = 1;
        return a;
    };
    if (t == "composite") {
        for (const io::Dictionary& sub : dictList(jd, "joints")) addJoint(sub, path + "/joints", joints);
    } else if (t.size() == 2 && (t[0] == 'P' || t[0] == 'R') && (t[1] == 'x' || t[1] == 'y' || t[1] == 'z')) {
        joints.push_back({t[0] == 'P', ax(t[1] - 'x')});
    } else if (t == "Pa" || t == "Ra") {
        joints.push_back({t[0] == 'P', unit(toV(jd.get<Vec3>("axis")))});
    } else if (t == "Pxyz") {
        for (int i = 0; i < 3; ++i) joints.push_back({true, ax(i)});
    } else if (t == "Rxyz" || t == "Ryxz" || t == "Rzyx") {
        for (int i = 1; i < 4; ++i) joints.push_back({false, ax(t[i] - 'x')});
    } else {
        io::refuse("dynamicMesh", path + ": rigidBody joint " + t +
                                      " is not supported yet (Px, Py, Pz, Pa, Rx, Ry, Rz, Ra, Pxyz, Rxyz, Ryxz, "
                                      "Rzyx and composite are)");
    }
}

// Rotation about the unit axis n by angle phi (axisRotation for the
// coordinate axes, so that those match exactly).
M rotation(const V& n, double phi) {
    for (int i = 0; i < 3; ++i)
        if (n[i] == 1 && n[(i + 1) % 3] == 0 && n[(i + 2) % 3] == 0) return axisRotation(i, phi);
    const double c = std::cos(phi), s = std::sin(phi);
    const M K = {0, -n[2], n[1], n[2], 0, -n[0], -n[1], n[0], 0};
    const M K2 = mm(K, K);
    M r = eye();
    for (int i = 0; i < 9; ++i) r[i] += s * K[i] + (1 - c) * K2[i];
    return r;
}

// Solves the symmetric positive definite system H x = b (n x n, row-major).
Vn solve(Vn H, Vn b) {
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(H[i * n + k]) > std::abs(H[p * n + k])) p = i;
        if (p != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(H[k * n + j], H[p * n + j]);
            std::swap(b[k], b[p]);
        }
        if (H[k * n + k] == 0) throw std::runtime_error("rigidBodyMotion: singular joint-space inertia");
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = H[i * n + k] / H[k * n + k];
            for (std::size_t j = k; j < n; ++j) H[i * n + j] -= f * H[k * n + j];
            b[i] -= f * b[k];
        }
    }
    Vn x(n);
    for (std::size_t k = n; k-- > 0;) {
        double s = b[k];
        for (std::size_t j = k + 1; j < n; ++j) s -= H[k * n + j] * x[j];
        x[k] = s / H[k * n + k];
    }
    return x;
}

class RigidBodyMotion final : public BodyMotion {
public:
    RigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& c, const PolyMesh& mesh,
                    const std::vector<Vec3>& points0, const io::Case& cs, const std::string& startTime,
                    const Vec3* gravity);

    const std::vector<std::string>& patches() const override { return bodies_[forceBodies_.at(0)].patches; }
    const std::string& rhoName() const override { return rhoName_; }
    double rhoInf() const override { return rhoInf_; }
    Vec3 momentPoint() const override { return forceMomentPoint(0); }
    std::size_t nForceBodies() const override { return forceBodies_.size(); }
    std::vector<std::string> forcePatches(std::size_t b) const override {
        return bodies_[forceBodies_.at(b)].patches;
    }
    Vec3 forceMomentPoint(std::size_t b) const override {
        return toVec(kin(q_, qd_)[forceBodies_.at(b)].o);
    }
    const std::string& displacementName() const override { return displacementName_; }
    bool displacementPoint(Vec3& out) const override {
        if (bodyCofG_ < 0) return false;
        out = toVec(kin(q_, qd_)[static_cast<std::size_t>(bodyCofG_)].o);
        return true;
    }
    bool bodyOrigin(const std::string& body, Vec3& out) const override {
        const int b = bodyIndex(body);
        if (b < 0) return false;
        out = toVec(kin(q_, qd_)[static_cast<std::size_t>(b)].o);
        return true;
    }
    bool bodyStates(std::vector<BodyState>& out) const override {
        const Kin k = kin(q_, qd_);
        out.clear();
        for (std::size_t b = 0; b < bodies_.size(); ++b) {
            BodyState st;
            st.name = bodies_[b].name;
            st.origin = k[b].o;
            st.omega = k[b].w;
            st.velocity = k[b].vo;
            st.E = mT(k[b].R);
            out.push_back(std::move(st));
        }
        return true;
    }
    std::vector<Vec3> newPoints(double deltaT, double deltaT0, const Vec3& fluidForce, const Vec3& fluidMoment,
                                bool firstIter) override {
        return newPointsBodies(deltaT, deltaT0, {fluidForce}, {fluidMoment}, firstIter);
    }
    std::vector<Vec3> newPointsBodies(double deltaT, double deltaT0, const std::vector<Vec3>& fluidForce,
                                      const std::vector<Vec3>& fluidMoment, bool firstIter) override;
    io::FieldData writeData() const override { return pointsWriter_.writeData(); }
    void setTime(double t) override { pointsWriter_.time = t; }
    void writeState(const std::string& timeDir, const std::string& location) const override;
    std::string description() const override;
    std::vector<double> state() const override;
    void setState(const std::vector<double>& s) override;
    bool topoChangePoints0(const PolyMesh& newMesh, const std::vector<label>& pointMap,
                           const std::vector<Vec3>& oldPoints0, const std::vector<double>& oldWeights,
                           std::vector<Vec3>& newPoints0, std::vector<double>& newWeights) const override;
    void setWeights(const std::vector<double>& w) override;
    std::vector<double> pointWeights() const override {
        if (of14_) {
            // One list per body and the exterior, back to back (topoChange14).
            std::vector<double> w;
            for (const std::size_t b : forceBodies_)
                w.insert(w.end(), bodies_[b].mesh.scale.begin(), bodies_[b].mesh.scale.end());
            w.insert(w.end(), exterior_.scale.begin(), exterior_.scale.end());
            return w;
        }
        return forceBodies_.size() == 1 ? bodies_[forceBodies_[0]].mesh.scale : std::vector<double>{};
    }
    using Q = std::array<double, 4>;
    void updatePoints14();
    void transforms14(std::vector<Q>& r, std::vector<V>& t) const;
    static void average14(const std::vector<const std::vector<double>*>& scales, std::size_t i, const std::vector<Q>& r,
                          const std::vector<V>& t, std::vector<double>& w, Q& sr, V& st);
    std::vector<const std::vector<double>*> scales14() const;
    bool topoChange14(const PolyMesh& newMesh, const std::vector<label>& pointMap, const std::vector<Vec3>& oldPoints0,
                      const std::vector<double>& oldWeights, std::vector<Vec3>& newPoints0,
                      std::vector<double>& newWeights) const;
    void setHeldDisplacement(const std::vector<Vec3>& d) override {
        heldDisplacement_ = d;
        updatePoints();
    }

private:
    // A body of the tree: its joints are q_[q0, q0 + joints.size()), in the
    // frame its parent's joints leave, after its fixed transform.
    struct Body {
        std::string name;
        int parent = -1;  // -1: root
        double mass = 0;
        V com{};      // body frame
        M inertia{};  // about the centre of mass, body frame
        M Rt = eye(); // transform: rotation (E^T) and origin, in the parent frame
        V rt{};
        std::vector<Joint> joints;
        std::size_t q0 = 0;
        std::vector<std::size_t> chain;  // joint indices from the root to this body
        std::vector<std::string> patches;
        BodyPoints mesh;  // only for bodies with patches
    };
    // A body frame: rotation R (body to global), origin o, angular velocity
    // w, origin velocity vo, and the accelerations with qDdot = 0 (al, ao).
    struct Frame {
        M R = eye();
        V o{}, w{}, vo{}, al{}, ao{};
    };
    struct Kin : std::vector<Frame> {
        std::vector<V> u, ob;  // per joint: axis (global) and the origin before it
    };
    Kin kin(const Vn& q, const Vn& qd) const;
    // Columns of the velocity Jacobian of the point x fixed to body b.
    void jacobian(const Kin& k, std::size_t b, const V& x, std::vector<V>& Jv, std::vector<V>& Jw) const;
    Vn dynamics(const Vn& q, const Vn& qd, const std::vector<V>& F, const std::vector<V>& Mo) const;
    // One solve of the step from its start state.
    void solveStep(double dt, const std::vector<Vec3>& fluidForce, const std::vector<Vec3>& fluidMoment);
    void updatePoints();
    int bodyIndex(const std::string& name) const {
        for (std::size_t b = 0; b < bodies_.size(); ++b)
            if (bodies_[b].name == name) return static_cast<int>(b);
        return -1;
    }

    std::string rhoName_ = "rho", solver_ = "Newmark";
    double rhoInf_ = 1, aRelax_ = 1, aDamp_ = 1;
    // ESI v2112+: accelerationRelaxation is a Function1 of time.
    std::unique_ptr<fv::Function1<scalar>> aRelaxFn_;
    // v2412 cOfGdisplacement: the displacement name and the body whose
    // frame origin (cCofR(bodyIdCofG)) it follows.
    std::string displacementName_;
    int bodyCofG_ = -1;
    label nIter_ = 1;  // solves per call (each from the step's start state)
    double gamma_ = 0.5, beta_ = 0.25, voc_ = 0.5, aoc_ = 0.5;
    std::vector<Body> bodies_;
    std::vector<std::size_t> forceBodies_;  // bodies with patches
    std::size_t nq_ = 0;
    std::vector<Joint> joints_;  // all joints, by coordinate
    std::vector<Frame> frames0_;  // the bodies at q = 0 (the mesh's placement)
    V g_{};
    std::vector<Restraint> restraints_;
    Vn q_, qd_, qdd_, q0_, qd0_, qdd0_;
    BodyPoints pointsWriter_;   // the combined points (first moving body's patch conditions)
    // OpenFOAM 14's multiRigidBody point mover: the SLERP-like average of
    // the body transformations and the stationary exterior's, weighted by
    // w/(1 - w)^0.62; no pointDisplacement.
    bool of14_ = false;
    int writePrecision_ = 0;  // the case's (OpenFOAM 13/14 state files)
    BodyPoints exterior_;     // its weights (all 0 without `exterior`)
    std::vector<std::string> exteriorPatches_;
    std::vector<Vec3> heldDisplacement_;  // of points of zero weight (empty: none)
    double time_ = 0, dt_ = 0;  // the time step being solved (prescribedRotation)
    std::vector<V> forceOrigins_;  // where the fluid moments were taken
};

RigidBodyMotion::Kin RigidBodyMotion::kin(const Vn& q, const Vn& qd) const {
    Kin k;
    k.resize(bodies_.size());
    k.u.resize(nq_);
    k.ob.resize(nq_);
    for (std::size_t b = 0; b < bodies_.size(); ++b) {
        const Body& body = bodies_[b];
        Frame f = body.parent >= 0 ? k[static_cast<std::size_t>(body.parent)] : Frame{};
        if (body.parent >= 0) {
            // The fixed transform from the parent's frame.
            const V d = mv(f.R, body.rt);
            f.ao = vadd(vadd(f.ao, vcross(f.al, d)), vcross(f.w, vcross(f.w, d)));
            f.vo = vadd(f.vo, vcross(f.w, d));
            f.o = vadd(f.o, d);
            f.R = mm(f.R, body.Rt);
        } else {
            f.R = body.Rt;
            f.o = body.rt;
        }
        for (std::size_t jj = 0; jj < body.joints.size(); ++jj) {
            const std::size_t j = body.q0 + jj;
            const Joint& jt = body.joints[jj];
            const V u = mv(f.R, jt.axis);
            k.u[j] = u;
            k.ob[j] = f.o;
            if (jt.prismatic) {
                const V d = vscale(q[j], u);
                const V vo = vadd(vadd(f.vo, vcross(f.w, d)), vscale(qd[j], u));
                const V ao = vadd(vadd(vadd(f.ao, vcross(f.al, d)), vcross(f.w, vcross(f.w, d))),
                                  vscale(2 * qd[j], vcross(f.w, u)));
                f.o = vadd(f.o, d);
                f.vo = vo;
                f.ao = ao;
            } else {
                f.al = vadd(f.al, vscale(qd[j], vcross(f.w, u)));
                f.w = vadd(f.w, vscale(qd[j], u));
                f.R = mm(f.R, rotation(jt.axis, q[j]));
            }
        }
        k[b] = f;
    }
    return k;
}

void RigidBodyMotion::jacobian(const Kin& k, std::size_t b, const V& x, std::vector<V>& Jv,
                               std::vector<V>& Jw) const {
    Jv.assign(nq_, V{0, 0, 0});
    Jw.assign(nq_, V{0, 0, 0});
    for (const std::size_t j : bodies_[b].chain) {
        const Joint& jt = joints_[j];
        if (jt.prismatic) {
            Jv[j] = k.u[j];
        } else {
            Jv[j] = vcross(k.u[j], vsub(x, k.ob[j]));
            Jw[j] = k.u[j];
        }
    }
}

// Generalised accelerations at (q, qd) under the fluid forces F and moments
// Mo (about each force body's origin), gravity and the restraints.
Vn RigidBodyMotion::dynamics(const Vn& q, const Vn& qd, const std::vector<V>& F, const std::vector<V>& Mo) const {
    const std::size_t n = nq_;
    const Kin k = kin(q, qd);
    Vn H(n * n, 0.0), Q(n, 0.0);
    std::vector<V> Jv, Jw;
    for (std::size_t b = 0; b < bodies_.size(); ++b) {
        const Body& body = bodies_[b];
        const Frame& f = k[b];
        const V xc = vadd(f.o, mv(f.R, body.com));
        const V r = vsub(xc, f.o);
        jacobian(k, b, xc, Jv, Jw);
        const M Ig = mm(mm(f.R, body.inertia), mT(f.R));
        for (const std::size_t i : body.chain)
            for (const std::size_t j : body.chain)
                H[i * n + j] += body.mass * vdot(Jv[i], Jv[j]) + vdot(Jw[i], mv(Ig, Jw[j]));
        const V ac0 = vadd(vadd(f.ao, vcross(f.al, r)), vcross(f.w, vcross(f.w, r)));
        const V bw = vadd(mv(Ig, f.al), vcross(f.w, mv(Ig, f.w)));
        for (const std::size_t i : body.chain)
            Q[i] += vdot(Jv[i], vscale(body.mass, g_)) - body.mass * vdot(Jv[i], ac0) - vdot(Jw[i], bw);
    }
    // Generalised force of a force at a point of body b and of a moment on it.
    const auto addForce = [&](std::size_t b, const V& x, const V& f) {
        std::vector<V> jv, jw;
        jacobian(k, b, x, jv, jw);
        for (const std::size_t i : bodies_[b].chain) Q[i] += vdot(jv[i], f);
    };
    const auto addMoment = [&](std::size_t b, const V& m) {
        std::vector<V> jv, jw;
        jacobian(k, b, k[b].o, jv, jw);
        for (const std::size_t i : bodies_[b].chain) Q[i] += vdot(jw[i], m);
    };
    const auto pointVelocity = [&](std::size_t b, const V& x) {
        std::vector<V> jv, jw;
        jacobian(k, b, x, jv, jw);
        V v{0, 0, 0};
        for (const std::size_t i : bodies_[b].chain) v = vadd(v, vscale(qd[i], jv[i]));
        return v;
    };
    for (std::size_t fb = 0; fb < forceBodies_.size(); ++fb) {
        const std::size_t b = forceBodies_[fb];
        addForce(b, k[b].o, F[fb]);
        addMoment(b, Mo[fb]);
    }
    for (const Restraint& rs : restraints_) {
        const std::size_t b = rs.body;
        const Frame& f = k[b];
        if (rs.type == "linearSpring") {
            const V xa = vadd(f.o, mv(f.R, rs.refAttachment));
            const V va = pointVelocity(b, xa);
            const V d = vsub(xa, rs.anchor);
            const double L = vmag(d);
            const V e = vscale(1 / (L + 1e-300), d);  // OpenFOAM: r/(mag(r) + VSMALL)
            addForce(b, xa, vsub(vscale(-rs.stiffness * (L - rs.restLength), e), vscale(rs.damping * vdot(va, e), e)));
        } else if (rs.type == "linearDamper") {
            // v1912: the velocity of the body origin, applied there.
            addForce(b, f.o, vscale(-rs.coeff, f.vo));
        } else if (rs.type == "sphericalAngularDamper") {
            addMoment(b, vscale(-rs.coeff, f.w));
        } else if (rs.type == "linearAxialAngularSpring") {
            // v1912 takes the reference direction through the body's
            // coordinate transform (R^T) and the angular velocity in the
            // body frame, and returns the moment through R.
            const V refDir = mv(rotationTensor({1, 0, 0}, rs.axis), V{0, 1, 0});
            V oldDir = mv(rs.refQ, refDir), newDir = mv(mT(f.R), refDir);
            oldDir = vsub(oldDir, vscale(vdot(oldDir, rs.axis), rs.axis));
            newDir = vsub(newDir, vscale(vdot(newDir, rs.axis), rs.axis));
            oldDir = vscale(1 / vmag(oldDir), oldDir);
            newDir = vscale(1 / vmag(newDir), newDir);
            const double theta = std::acos(std::clamp(vdot(oldDir, newDir), -1.0, 1.0));
            V aDir = vscale(vdot(vcross(oldDir, newDir), rs.axis), rs.axis);
            const double m = vmag(aDir);
            if (m > 1e-300) {
                aDir = vscale(1 / m, aDir);
                const V wb = mv(mT(f.R), f.w);
                const V Mb = vsub(vscale(-rs.stiffness * theta, aDir), vscale(rs.damping * vdot(wb, aDir), aDir));
                addMoment(b, mv(f.R, Mb));
            }
        } else if (rs.type == "externalForce") {
            // v2412: the force at a fixed global location (moment location x
            // force about the global origin).
            addForce(b, rs.anchor, toV(rs.force->value(time_)));
        } else if (rs.type == "prescribedRotation") {
            // v1912: a moment along the axis (taken as global) of
            // 0.5 |I| ((omega - w) . axis)/deltaT, |I| the Frobenius norm of
            // the body's inertia about its centre of mass, omega and the
            // body's angular velocity w in the body frame; none while the
            // body's direction normal to the axis is that of the reference
            // orientation (the linearAxialAngularSpring construction).
            const V refDir = mv(rotationTensor({1, 0, 0}, rs.axis), V{0, 1, 0});
            V oldDir = mv(rs.refQ, refDir), newDir = mv(mT(f.R), refDir);
            oldDir = vsub(oldDir, vscale(vdot(oldDir, rs.axis), rs.axis));
            newDir = vsub(newDir, vscale(vdot(newDir, rs.axis), rs.axis));
            oldDir = vscale(1 / vmag(oldDir), oldDir);
            newDir = vscale(1 / vmag(newDir), newDir);
            if (vmag(vscale(vdot(vcross(oldDir, newDir), rs.axis), rs.axis)) <= 1e-300) continue;
            const Body& body = bodies_[b];
            double nI = 0;
            for (int i = 0; i < 9; ++i) nI += body.inertia[i] * body.inertia[i];
            const V Om = toV(rs.omega->value(time_));
            const double dw = vdot(vsub(Om, mv(mT(f.R), f.w)), rs.axis);
            addMoment(b, vscale(0.5 * std::sqrt(nI) * dw / dt_, rs.axis));
        }
    }
    return solve(H, Q);
}

RigidBodyMotion::RigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& c, const PolyMesh& mesh,
                                 const std::vector<Vec3>& points0, const io::Case& cs, const std::string& startTime,
                                 const Vec3* gravity) {
    of14_ = io::foundationBannerVersion(cs.dir()) >= 14;
    writePrecision_ = cs.control().writeOptions().precision;
    c.getOrDefault<bool>("report", false);
    // v1912 reads rho from the coefficients and rhoInf from the dictionary itself.
    rhoName_ = c.getOrDefault<std::string>("rho", "rho");
    if (rhoName_ == "rhoInf") rhoInf_ = dict.found("rhoInf") ? dict.get<scalar>("rhoInf") : c.get<scalar>("rhoInf");
    // (A Function1 of time from ESI v2112.)
    if (io::esiSince(2112) && c.found("accelerationRelaxation"))
        aRelaxFn_ = fv::Function1<scalar>::New("accelerationRelaxation", c);
    else
        aRelax_ = c.getOrDefault<scalar>("accelerationRelaxation", 1);
    nIter_ = c.getOrDefault<label>("nIter", 1);
    if (nIter_ < 1) throw std::runtime_error(c.path() + "/nIter: must be at least 1");
    // accelerationDamping: v2412 scales the relaxed acceleration by it.
    aDamp_ = c.getOrDefault<scalar>("accelerationDamping", 1);
    if (aDamp_ != 1 && !io::v2412Dialect()) {
        io::refuse("dynamicMesh", c.path() + "/accelerationDamping: not supported yet with rigidBodyMotion");
    }
    if (c.found("g"))
        g_ = toV(c.get<Vec3>("g"));
    else if (gravity)
        g_ = toV(*gravity);
    if (const io::Dictionary* sd = c.findDict("solver")) {
        solver_ = sd->get<std::string>("type");
        if (solver_ == "Newmark") {
            gamma_ = sd->getOrDefault<scalar>("gamma", 0.5);
            beta_ = sd->getOrDefault<scalar>("beta", 0.25);
        } else if (solver_ == "CrankNicolson") {
            voc_ = sd->getOrDefault<scalar>("voc", 0.5);
            aoc_ = sd->getOrDefault<scalar>("aoc", 0.5);
        } else if (solver_ != "symplectic") {
            io::refuse("dynamicMesh", sd->path() + "/type: rigidBody solver " + solver_ +
                                          " is not supported (Newmark, symplectic and CrankNicolson are)");
        }
    }
    const io::Dictionary& bodies = c.subDict("bodies");
    std::vector<std::pair<double, double>> distances;
    std::vector<std::vector<std::size_t>> ofBodyJoints;
    for (const io::Entry* e : bodies.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& b = *bodies.findDict(e->keyword());
        Body body;
        body.name = e->keyword();
        if (bodyIndex(body.name) >= 0) throw std::runtime_error(b.path() + ": body defined twice");
        const std::string type = b.get<std::string>("type");
        const std::string parent = b.get<std::string>("parent");
        if (parent != "root") {
            body.parent = bodyIndex(parent);
            if (body.parent < 0)
                throw std::runtime_error(b.path() + "/parent: no body " + parent + " defined before " + body.name);
        }
        if (b.found("mergeWith")) io::refuse("dynamicMesh", b.path() + "/mergeWith: not supported yet");
        body.mass = b.get<scalar>("mass");
        body.com = readV(b, "centreOfMass", V{0, 0, 0});
        if (type == "cuboid") {
            const V L = toV(b.get<Vec3>("L"));
            const double f = body.mass / 12;
            body.inertia = {f * (L[1] * L[1] + L[2] * L[2]), 0, 0, 0, f * (L[0] * L[0] + L[2] * L[2]), 0, 0, 0,
                            f * (L[0] * L[0] + L[1] * L[1])};
        } else if (type == "sphere") {
            const double rr = b.get<scalar>("radius");
            const double I = 0.4 * body.mass * rr * rr;
            body.inertia = {I, 0, 0, 0, I, 0, 0, 0, I};
        } else if (type == "rigidBody") {
            const std::vector<double> I = numbers(b, "inertia");
            if (I.size() != 6) throw std::runtime_error(b.path() + "/inertia: expected (xx xy xz yy yz zz)");
            body.inertia = {I[0], I[1], I[2], I[1], I[3], I[4], I[2], I[4], I[5]};
        } else {
            io::refuse("dynamicMesh", b.path() + "/type: rigidBody body type " + type +
                                          " is not supported yet (cuboid, sphere and rigidBody are)");
        }
        if (b.found("transform")) {
            const std::vector<double> t = numbers(b, "transform");
            if (t.size() != 12) throw std::runtime_error(b.path() + "/transform: expected (E) (r)");
            const M E = {t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8]};
            body.Rt = mT(E);
            body.rt = {t[9], t[10], t[11]};
        }
        addJoint(b.subDict("joint"), b.path() + "/joint", body.joints);
        {
            // OpenFOAM numbers a composite joint's leading sub-joints as
            // massless bodies before the body itself (root is 0).
            const io::Dictionary& jd = b.subDict("joint");
            std::vector<std::size_t> sub;  // elementary joints per sub-joint
            if (jd.get<std::string>("type") == "composite") {
                for (const io::Dictionary& sd : dictList(jd, "joints")) {
                    std::vector<Joint> tmp;
                    addJoint(sd, jd.path() + "/joints", tmp);
                    sub.push_back(tmp.size());
                }
            } else {
                sub.push_back(body.joints.size());
            }
            ofBodyJoints.push_back(std::move(sub));
        }
        body.q0 = nq_;
        if (body.parent >= 0) body.chain = bodies_[static_cast<std::size_t>(body.parent)].chain;
        for (std::size_t j = 0; j < body.joints.size(); ++j) {
            body.chain.push_back(nq_ + j);
            joints_.push_back(body.joints[j]);
        }
        nq_ += body.joints.size();
        if (b.found("patches")) {
            body.patches = b.get<std::vector<std::string>>("patches");
            // OpenFOAM 14: innerDistance defaults to 0.
            distances.emplace_back(of14_ ? b.getOrDefault<scalar>("innerDistance", 0) : b.get<scalar>("innerDistance"),
                                   b.get<scalar>("outerDistance"));
            forceBodies_.push_back(bodies_.size());
        }
        bodies_.push_back(std::move(body));
    }
    if (bodies_.empty()) throw std::runtime_error(bodies.path() + ": no bodies");
    displacementName_ = c.getOrDefault<std::string>("cOfGdisplacement", "none");
    if (displacementName_ == "none") displacementName_.clear();
    const label idCofG = c.getOrDefault<label>("bodyIdCofG", -1);
    if (!displacementName_.empty()) {
        if (idCofG < 0) throw std::runtime_error(c.path() + "/bodyIdCofG: needed with cOfGdisplacement");
        // The OpenFOAM body id: a composite joint's leading sub-joints are
        // bodies of their own; their frame origin is the body's when the
        // sub-joints after them only rotate.
        label id = 1;
        for (std::size_t b = 0; b < bodies_.size() && bodyCofG_ < 0; ++b) {
            const std::vector<std::size_t>& sub = ofBodyJoints[b];
            std::size_t j0 = 0;
            for (std::size_t k = 0; k < sub.size(); ++k, ++id) {
                j0 += sub[k];
                if (id != idCofG) continue;
                for (std::size_t j = j0; j < bodies_[b].joints.size(); ++j)
                    if (bodies_[b].joints[j].prismatic)
                        io::refuse("dynamicMesh", c.path() +
                                                      "/bodyIdCofG: a composite sub-joint followed by a "
                                                      "prismatic one is not supported");
                bodyCofG_ = static_cast<int>(b);
                break;
            }
        }
        if (bodyCofG_ < 0) throw std::runtime_error(c.path() + "/bodyIdCofG: no body " + std::to_string(idCofG));
    }
    if (forceBodies_.empty()) throw std::runtime_error(bodies.path() + ": no body has patches");
    if (const io::Dictionary* rd = c.findDict("restraints")) {
        for (const io::Entry* e : rd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& k = *rd->findDict(e->keyword());
            Restraint r;
            r.name = e->keyword();
            r.type = k.get<std::string>("type");
            const int bi = bodyIndex(k.get<std::string>("body"));
            if (bi < 0) throw std::runtime_error(k.path() + "/body: no body " + k.get<std::string>("body"));
            r.body = static_cast<std::size_t>(bi);
            if (r.type == "linearSpring") {
                r.anchor = toV(k.get<Vec3>("anchor"));
                r.refAttachment = toV(k.get<Vec3>("refAttachmentPt"));
                r.stiffness = k.get<scalar>("stiffness");
                r.damping = k.get<scalar>("damping");
                r.restLength = k.get<scalar>("restLength");
            } else if (r.type == "linearDamper" || r.type == "sphericalAngularDamper") {
                r.coeff = k.get<scalar>("coeff");
            } else if (r.type == "linearAxialAngularSpring") {
                r.axis = unit(toV(k.get<Vec3>("axis")));
                r.stiffness = k.get<scalar>("stiffness");
                r.damping = k.get<scalar>("damping");
                r.refQ = readTensor(k, "referenceOrientation");
            } else if (r.type == "externalForce" && io::v2412Dialect()) {
                r.anchor = toV(k.get<Vec3>("location"));
                r.force = fv::Function1<Vec3>::New("force", k);
            } else if (r.type == "prescribedRotation") {
                r.axis = unit(toV(k.get<Vec3>("axis")));
                r.refQ = readTensor(k, "referenceOrientation");
                r.omega = fv::Function1<Vec3>::New("omega", k);
            } else {
                io::refuse("dynamicMesh", k.path() + ": rigidBody restraint " + r.type +
                                              " is not supported yet (linearSpring, linearDamper, "
                                              "linearAxialAngularSpring, sphericalAngularDamper, prescribedRotation "
                                              "and, v2412, externalForce are)");
            }
            restraints_.push_back(r);
        }
    }
    const std::size_t n = nq_;
    q_.assign(n, 0.0);
    qd_.assign(n, 0.0);
    qdd_.assign(n, 0.0);
    // A restart: the state written at the start time.
    namespace fs = std::filesystem;
    const fs::path stateFile = fs::path(cs.dataDir()) / startTime / "uniform" / "rigidBodyMotionState";
    if (fs::exists(stateFile)) {
        const io::Dictionary s = io::readDictionary(stateFile.string(), cs.parseOptions());
        const std::array<std::pair<const char*, Vn*>, 3> entries{{{"q", &q_}, {"qDot", &qd_}, {"qDdot", &qdd_}}};
        for (const auto& [key, v] : entries) {
            const std::vector<scalar> x = s.get<std::vector<scalar>>(key);
            if (x.size() != n) {
                throw std::runtime_error(stateFile.string() + ": " + key + " has " + std::to_string(x.size()) +
                                         " values, the joints " + std::to_string(n));
            }
            for (std::size_t i = 0; i < n; ++i) (*v)[i] = double(x[i]);
        }
        s.findEntry("t");
        s.findEntry("deltaT");
    }
    q0_ = q_, qd0_ = qd_, qdd0_ = qdd_;
    time_ = std::stod(startTime);
    const Kin k0 = kin(Vn(n, 0.0), Vn(n, 0.0));
    frames0_.assign(k0.begin(), k0.end());
    for (std::size_t fb = 0; fb < forceBodies_.size(); ++fb) {
        Body& body = bodies_[forceBodies_[fb]];
        body.mesh.readPointConditions = !of14_;
        body.mesh.init(c, body.patches, distances[fb].first, distances[fb].second, mesh, points0, cs, startTime,
                       "rigidBodyMotion");
    }
    pointsWriter_ = bodies_[forceBodies_[0]].mesh;
    if (of14_) {
        // The exterior: by default every non-constraint patch that is not a
        // body's; without the dictionary it holds no weight.
        exterior_.readPointConditions = false;
        if (const io::Dictionary* ed = c.findDict("exterior")) {
            std::vector<std::string> patches;
            if (ed->found("patches")) {
                patches = ed->get<std::vector<std::string>>("patches");
            } else {
                static const char* const kConstraint[] = {"empty",
                                                          "wedge",
                                                          "symmetry",
                                                          "symmetryPlane",
                                                          "cyclic",
                                                          "cyclicAMI",
                                                          "cyclicACMI",
                                                          "cyclicSlip",
                                                          "cyclicRepeatAMI",
                                                          "processor",
                                                          "processorCyclic",
                                                          "nonConformalCyclic",
                                                          "nonConformalError",
                                                          "nonConformalProcessorCyclic",
                                                          "nonConformalMapped"};
                for (const Patch& pt : mesh.patches) {
                    if (std::find(std::begin(kConstraint), std::end(kConstraint), pt.type) != std::end(kConstraint))
                        continue;
                    bool onBody = false;
                    for (const std::size_t fb : forceBodies_)
                        for (const std::string& n : bodies_[fb].patches) onBody = onBody || n == pt.name;
                    if (!onBody) patches.push_back(pt.name);
                }
            }
            exteriorPatches_ = patches;
            exterior_.init(*ed, patches, ed->getOrDefault<scalar>("innerDistance", 0), ed->get<scalar>("outerDistance"),
                           mesh, points0, cs, startTime, "rigidBodyMotion");
        } else {
            exterior_.points0 = points0;
            exterior_.scale.assign(points0.size(), 0.0);
        }
    }
    // A point moved by two bodies would need v1912's weighted average of
    // their transformations (OpenFOAM 14's is ported).
    for (std::size_t i = 0; i < points0.size() && !of14_; ++i) {
        int nb = 0;
        for (const std::size_t b : forceBodies_) {
            const BodyPoints& m = bodies_[b].mesh;
            if (!m.fixedPoint[i] && m.scale[i] > 0) ++nb;
        }
        if (nb > 1) {
            io::refuse("dynamicMesh", bodies.path() +
                                          ": a mesh point moved by more than one body (overlapping inner/outer "
                                          "distances) is not supported yet");
        }
    }
    // OpenFOAM 13 with one body leaves the displacement of points of zero
    // weight as it was: on a restart, the pointDisplacement read. Points
    // added by a refinement while they moved keep their mapped displacement,
    // which is not zero although their weight now is.
    if (io::foundationDialect() && !of14_ && forceBodies_.size() == 1 && heldDisplacement_.empty() &&
        !(std::getenv("VELA_RIGID_BODY_HOLD_READ") && std::string(std::getenv("VELA_RIGID_BODY_HOLD_READ")) == "0")) {
        const BodyPoints& m = bodies_[forceBodies_.front()].mesh;
        const io::FieldData& pd = m.pointData;
        if (!m.valuesFromMapped && !pd.internalUniform && pd.internal.size() == 3 * points0.size()) {
            heldDisplacement_.resize(points0.size());
            for (std::size_t i = 0; i < points0.size(); ++i)
                heldDisplacement_[i] = Vec3{static_cast<scalar>(pd.internal[3 * i]), static_cast<scalar>(pd.internal[3 * i + 1]), static_cast<scalar>(pd.internal[3 * i + 2])};
        }
    }
    updatePoints();
}

std::vector<Vec3> RigidBodyMotion::newPointsBodies(double dt, double, const std::vector<Vec3>& fluidForce,
                                                   const std::vector<Vec3>& fluidMoment, bool firstIter) {
    if (firstIter) q0_ = q_, qd0_ = qd_, qdd0_ = qdd_, time_ += dt;
    dt_ = dt;
    // The fluid moments are about the body origins of the state they were
    // taken at (this one); repeated solves (nIter) evaluate the dynamics at
    // moved states.
    const Kin kF = kin(q_, qd_);
    forceOrigins_.resize(forceBodies_.size());
    for (std::size_t fb = 0; fb < forceBodies_.size(); ++fb) forceOrigins_[fb] = kF[forceBodies_[fb]].o;
    for (label it = 0; it < nIter_; ++it) solveStep(dt, fluidForce, fluidMoment);
    pointsWriter_.evaluateExpr = true;  // (the start state keeps the exprValue values read)
    updatePoints();
    return pointsWriter_.points;
}

void RigidBodyMotion::solveStep(double dt, const std::vector<Vec3>& fluidForce, const std::vector<Vec3>& fluidMoment) {
    const std::size_t n = q_.size();
    std::vector<V> F(forceBodies_.size()), Mo0(forceBodies_.size());
    for (std::size_t b = 0; b < F.size(); ++b) F[b] = toV(fluidForce.at(b)), Mo0[b] = toV(fluidMoment.at(b));
    // The fluid moments about the body origins at (q, qd).
    const auto moments = [&](const Vn& q, const Vn& qd) {
        const Kin k = kin(q, qd);
        std::vector<V> Mo(F.size());
        for (std::size_t fb = 0; fb < F.size(); ++fb)
            Mo[fb] = vadd(Mo0[fb], vcross(vsub(forceOrigins_[fb], k[forceBodies_[fb]].o), F[fb]));
        return Mo;
    };
    const scalar aRelax = aRelaxFn_ ? aRelaxFn_->value(time_) : aRelax_;
    const auto relax = [&](const Vn& a) {
        for (std::size_t i = 0; i < n; ++i) qdd_[i] = aDamp_ * (aRelax * a[i] + (1 - aRelax) * qdd_[i]);
    };
    if (solver_ == "Newmark") {
        relax(dynamics(q_, qd_, F, moments(q_, qd_)));
        for (std::size_t i = 0; i < n; ++i) {
            q_[i] = q0_[i] + dt * qd0_[i] + dt * dt * (beta_ * qdd_[i] + (0.5 - beta_) * qdd0_[i]);
            qd_[i] = qd0_[i] + dt * (gamma_ * qdd_[i] + (1 - gamma_) * qdd0_[i]);
        }
    } else if (solver_ == "symplectic") {
        for (std::size_t i = 0; i < n; ++i) {
            qd_[i] = qd0_[i] + 0.5 * dt * qdd0_[i];
            q_[i] = q0_[i] + dt * qd_[i];
        }
        relax(dynamics(q_, qd_, F, moments(q_, qd_)));
        for (std::size_t i = 0; i < n; ++i) qd_[i] += 0.5 * dt * qdd_[i];
    } else {  // CrankNicolson
        relax(dynamics(q_, qd_, F, moments(q_, qd_)));
        for (std::size_t i = 0; i < n; ++i) {
            qd_[i] = qd0_[i] + dt * (aoc_ * qdd_[i] + (1 - aoc_) * qdd0_[i]);
            q_[i] = q0_[i] + dt * (voc_ * qd_[i] + (1 - voc_) * qd0_[i]);
        }
    }
}

namespace {
using Q = std::array<double, 4>;
V qtransform(const Q& q, const V& u) { return ofQtransform(q, u); }
}  // namespace

void RigidBodyMotion::updatePoints() {
    if (of14_) {
        updatePoints14();
        return;
    }
    const bool of13 = io::foundationDialect();
    const double small = std::numeric_limits<double>::epsilon();
    const Kin k = kin(q_, qd_);
    std::vector<Vec3>& points = pointsWriter_.points;
    const std::vector<Vec3>& points0 = pointsWriter_.points0;
    points = points0;
    std::vector<char> done(points0.size(), 0);
    for (const std::size_t b : forceBodies_) {
        const BodyPoints& m = bodies_[b].mesh;
        const M Rrel = mm(k[b].R, mT(frames0_[b].R));
        const V t = vsub(frames0_[b].o, mv(mT(Rrel), k[b].o));
        const auto qr = of13 ? quaternionOfOf13(Rrel) : quaternionOf(Rrel);
        for (std::size_t i = 0; i < points0.size(); ++i) {
            if (m.fixedPoint[i]) {
                points[i] = points0[i] +
                            (m.valuesFromMapped && !heldDisplacement_.empty() ? heldDisplacement_[i] : m.fixedValue[i]);
                done[i] = 1;
                continue;
            }
            if (done[i]) continue;
            // OpenFOAM 13: no motion at weights up to SMALL (DBL_EPSILON),
            // the full one above 1 - SMALL.
            double s = m.scale[i];
            if (s <= (of13 ? small : 0.0)) {
                if (!heldDisplacement_.empty()) points[i] = points0[i] + heldDisplacement_[i];
                continue;
            }
            if (of13 && s > 1 - small) s = 1;
            // OpenFOAM 13 turns the body's transformation into a septernion
            // and moves points by its quaternion, which keeps any
            // non-orthogonality of the given body transform out of them.
            if (of13 && s >= 1) {
                points[i] = toVec(qtransform(qr, vsub(toV(points0[i]), t)));
                continue;
            }
            const M Rs = s >= 1 ? Rrel
                         : of13 ? matrixOfOf13(slerpFromIdentityOf13(qr, s))
                                : matrixOf(slerpFromIdentity(qr, s));
            points[i] = toVec(mv(Rs, vsub(toV(points0[i]), vscale(s, t))));
        }
    }
    // pointDisplacement's patch conditions are the same for every body
    // (pointsWriter_ holds them, with the exprValue state).
    if (!forceBodies_.empty()) pointsWriter_.constrain(points);
}

// OpenFOAM 14 multiRigidBody: the bodies' septernions (the exterior's the
// identity, last) and, per point, the weights w_b/(1 - w_b)^0.62 of the
// bodies and the exterior, limited by 1/(1 + their sum), the exterior taking
// the rest; the point's transformation is the weighted average.
void RigidBodyMotion::transforms14(std::vector<Q>& r, std::vector<V>& t) const {
    const Kin k = kin(q_, qd_);
    const std::size_t nb = forceBodies_.size();
    r.assign(nb + 1, Q{1, 0, 0, 0});
    t.assign(nb + 1, V{0, 0, 0});
    for (std::size_t j = 0; j < nb; ++j) {
        const std::size_t b = forceBodies_[j];
        const M Rrel = mm(k[b].R, mT(frames0_[b].R));
        t[j] = vsub(frames0_[b].o, mv(mT(Rrel), k[b].o));
        r[j] = quaternionOfOf13(Rrel);
    }
}

void RigidBodyMotion::average14(const std::vector<const std::vector<double>*>& scales, std::size_t i,
                                const std::vector<Q>& r, const std::vector<V>& t, std::vector<double>& w, Q& sr,
                                V& st) {
    w.resize(scales.size());
    for (std::size_t j = 0; j < scales.size(); ++j) w[j] = (*scales[j])[i];
    of14Average(w, r, t, sr, st);
}

std::vector<const std::vector<double>*> RigidBodyMotion::scales14() const {
    std::vector<const std::vector<double>*> sc;
    for (const std::size_t b : forceBodies_) sc.push_back(&bodies_[b].mesh.scale);
    sc.push_back(&exterior_.scale);
    return sc;
}

// OpenFOAM 14 multiRigidBody::newPoints.
void RigidBodyMotion::updatePoints14() {
    std::vector<Q> r;
    std::vector<V> t;
    transforms14(r, t);
    std::vector<Vec3>& points = pointsWriter_.points;
    const std::vector<Vec3>& points0 = pointsWriter_.points0;
    const std::vector<const std::vector<double>*> sc = scales14();
    std::vector<double> w;
    points.resize(points0.size());
    for (std::size_t i = 0; i < points0.size(); ++i) {
        Q sr;
        V st;
        average14(sc, i, r, t, w, sr, st);
        points[i] = toVec(qtransform(sr, vsub(toV(points0[i]), st)));
    }
}

// OpenFOAM 14 multiRigidBody::topoChange: a kept point keeps its points0 and
// weights; a new point takes the weights of the distances from its points0
// (three passes, from its current position) and the inverse average
// transformation of its position. The weights are carried as one list per
// body and the exterior, back to back.
bool RigidBodyMotion::topoChange14(const PolyMesh& newMesh, const std::vector<label>& pointMap,
                                   const std::vector<Vec3>& oldPoints0, const std::vector<double>& oldWeights,
                                   std::vector<Vec3>& newPoints0, std::vector<double>& newWeights) const {
    const std::size_t nb = forceBodies_.size();
    std::vector<const BodyPoints*> meshes;
    std::vector<const std::vector<std::string>*> patches;
    for (const std::size_t b : forceBodies_) {
        meshes.push_back(&bodies_[b].mesh);
        patches.push_back(&bodies_[b].patches);
    }
    meshes.push_back(&exterior_);
    patches.push_back(&exteriorPatches_);
    const std::size_t nOld = oldPoints0.size();
    std::vector<double> w0 = oldWeights;
    if (w0.empty())
        for (const BodyPoints* m : meshes) w0.insert(w0.end(), m->scale.begin(), m->scale.end());
    if (w0.size() != (nb + 1) * nOld) throw std::logic_error("RigidBodyMotion::topoChange14: wrong weights");
    const std::vector<Vec3>& points = newMesh.points;
    const std::size_t n = points.size();
    newPoints0 = points;
    std::vector<std::vector<double>> weight(nb + 1, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j <= nb; ++j)
        for (std::size_t i = 0; i < n; ++i)
            if (pointMap[i] >= 0) weight[j][i] = w0[j * nOld + static_cast<std::size_t>(pointMap[i])];
    std::vector<Q> r;
    std::vector<V> t;
    transforms14(r, t);
    std::vector<const std::vector<double>*> sc;
    for (const auto& v : weight) sc.push_back(&v);
    const double pi = 3.14159265358979323846;
    std::vector<double> w;
    for (int iter = 0; iter < 3; ++iter) {
        for (std::size_t j = 0; j <= nb; ++j) {
            const double di = meshes[j]->innerDistance, dO = meshes[j]->outerDistance;
            if (dO <= 0) {
                std::fill(weight[j].begin(), weight[j].end(), 0.0);
                continue;
            }
            const std::vector<scalar> wave = pointEdgeWaveDistance(newMesh, *patches[j], &newPoints0, dO);
            for (std::size_t i = 0; i < n; ++i) {
                if (pointMap[i] >= 0) continue;
                const double lin = std::min(std::max((dO - double(wave[i])) / (dO - di), 0.0), 1.0);
                weight[j][i] = std::min(std::max(0.5 - 0.5 * std::cos(lin * pi), 0.0), 1.0);
            }
        }
        for (std::size_t i = 0; i < n; ++i)
            if (pointMap[i] >= 0) newPoints0[i] = oldPoints0[static_cast<std::size_t>(pointMap[i])];
        for (std::size_t i = 0; i < n; ++i) {
            if (pointMap[i] >= 0) continue;
            Q sr;
            V st;
            average14(sc, i, r, t, w, sr, st);
            // septernion::invTransformPoint: t + r.invTransform(v).
            newPoints0[i] = toVec(vadd(st, qtransform(Q{sr[0], -sr[1], -sr[2], -sr[3]}, toV(points[i]))));
        }
    }
    newWeights.clear();
    for (const auto& v : weight) newWeights.insert(newWeights.end(), v.begin(), v.end());
    return true;
}

std::vector<double> RigidBodyMotion::state() const {
    std::vector<double> s{time_, dt_};
    for (const Vn* v : {&q_, &qd_, &qdd_, &q0_, &qd0_, &qdd0_}) {
        s.push_back(static_cast<double>(v->size()));
        s.insert(s.end(), v->begin(), v->end());
    }
    return s;
}

void RigidBodyMotion::setState(const std::vector<double>& s) {
    std::size_t k = 0;
    time_ = s.at(k++);
    dt_ = s.at(k++);
    for (Vn* v : {&q_, &qd_, &qdd_, &q0_, &qd0_, &qdd0_}) {
        const auto n = static_cast<std::size_t>(s.at(k++));
        v->assign(s.begin() + static_cast<std::ptrdiff_t>(k), s.begin() + static_cast<std::ptrdiff_t>(k + n));
        k += n;
    }
    updatePoints();
}

// OpenFOAM's rigidBodyMeshMotion::topoChange (one moving body): a kept point
// keeps its initial position; a new one takes the inverse of the body's
// transformation scaled by its weight (slerp), the weights from the
// point-edge wave distance over the new initial points, three times over.
void RigidBodyMotion::setWeights(const std::vector<double>& w) {
    if (of14_) {
        // One list per body and the exterior (topoChange14).
        const std::size_t n = exterior_.scale.size(), nb = forceBodies_.size();
        if (w.size() != (nb + 1) * n)
            throw std::logic_error("RigidBodyMotion::setWeights: wrong size " + std::to_string(w.size()) + " for " +
                                   std::to_string(nb + 1) + " x " + std::to_string(n));
        for (std::size_t j = 0; j <= nb; ++j) {
            std::vector<double>& s = j < nb ? bodies_[forceBodies_[j]].mesh.scale : exterior_.scale;
            s.assign(w.begin() + static_cast<std::ptrdiff_t>(j * n),
                     w.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
        }
        updatePoints();
        return;
    }
    Body& body = bodies_[forceBodies_.at(0)];
    if (w.size() != body.mesh.scale.size()) throw std::logic_error("RigidBodyMotion::setWeights: wrong size");
    body.mesh.scale = w;
    pointsWriter_.scale = w;
    updatePoints();
}

bool RigidBodyMotion::topoChangePoints0(const PolyMesh& newMesh, const std::vector<label>& pointMap,
                                        const std::vector<Vec3>& oldPoints0, const std::vector<double>& oldWeights,
                                        std::vector<Vec3>& newPoints0, std::vector<double>& newWeights) const {
    if (of14_) return topoChange14(newMesh, pointMap, oldPoints0, oldWeights, newPoints0, newWeights);
    if (forceBodies_.size() != 1) return false;
    const std::size_t b = forceBodies_[0];
    const Body& body = bodies_[b];
    const Kin k = kin(q_, qd_);
    const M Rrel = mm(k[b].R, mT(frames0_[b].R));
    const V t = vsub(frames0_[b].o, mv(mT(Rrel), k[b].o));
    const bool of13 = io::foundationDialect();
    const auto qr = of13 ? quaternionOfOf13(Rrel) : quaternionOf(Rrel);
    const std::vector<Vec3>& points = newMesh.points;
    newPoints0 = points;
    const double di = body.mesh.innerDistance, dO = body.mesh.outerDistance;
    // OpenFOAM 13's small: DBL_EPSILON.
    const double pi = 3.14159265358979323846, small = std::numeric_limits<double>::epsilon();
    const std::vector<double>& w0 = oldWeights.empty() ? body.mesh.scale : oldWeights;
    std::vector<double> weight(points.size(), 0.0);
    for (std::size_t i = 0; i < points.size(); ++i)
        if (pointMap[i] >= 0) weight[i] = w0[static_cast<std::size_t>(pointMap[i])];
    for (int iter = 0; iter < 3; ++iter) {
        const std::vector<scalar> wave = pointEdgeWaveDistance(newMesh, body.patches, &newPoints0, dO);
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (pointMap[i] >= 0) continue;
            const double lin = std::min(std::max((dO - double(wave[i])) / (dO - di), 0.0), 1.0);
            weight[i] = std::min(std::max(0.5 - 0.5 * std::cos(lin * pi), 0.0), 1.0);
        }
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (pointMap[i] >= 0) {
                newPoints0[i] = oldPoints0[static_cast<std::size_t>(pointMap[i])];
                continue;
            }
            const double w = weight[i];
            if (w <= small) {
                newPoints0[i] = points[i];
            } else {
                // points = Rs (points0 - w t): points0 = Rs^T points + w t.
                const M Rs = w > 1 - small ? Rrel
                                           : (of13 ? matrixOfOf13(slerpFromIdentityOf13(qr, w))
                                                   : matrixOf(slerpFromIdentity(qr, w)));
                const double s = w > 1 - small ? 1.0 : w;
                newPoints0[i] = toVec(vadd(mv(mT(Rs), toV(points[i])), vscale(s, t)));
            }
        }
    }
    newWeights = std::move(weight);
    return true;
}

void RigidBodyMotion::writeState(const std::string& timeDir, const std::string& location) const {
    io::WriteOptions opts;
    std::string s = io::fileHeader("dictionary", location, "rigidBodyMotionState", opts);
    const auto list = [](const Vn& v) {
        std::string o = std::to_string(v.size()) + " (";
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) o += " ";
            io::appendScalar(o, v[i], 0);
        }
        return o + ")";
    };
    const std::string tn = location.substr(0, location.find('/'));
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 rigidBodyModelState::write: "N ( a b )" lists, t
        // and deltaT, at the case's writePrecision.
        const int p = writePrecision_ > 0 ? writePrecision_ : 6;
        const auto flist = [p](const Vn& v) {
            std::string o = std::to_string(v.size()) + " (";
            for (const double x : v) {
                o += " ";
                io::appendScalar(o, x, p);
            }
            return o + " )";
        };
        std::string tv, dtv;
        io::appendScalar(tv, time_, p);
        io::appendScalar(dtv, dt_, p);
        // (One blank line after the header, two before the end line.)
        s += "q               " + flist(q_) + ";\n\nqDot            " + flist(qd_) + ";\n\nqDdot           " +
             flist(qdd_) + ";\n\nt               " + tv + ";\n\ndeltaT          " + dtv + ";\n\n\n" +
             "// ************************************************************************* //\n";
    } else {
        s += "\nq               " + list(q_) + ";\n\nqDot            " + list(qd_) + ";\n\nqDdot           " +
             list(qdd_) + ";\n\nt               " + tn + ";\n\n" + io::fileFooter();
    }
    std::filesystem::create_directories(std::filesystem::path(timeDir) / "uniform");
    io::writeFileContents((std::filesystem::path(timeDir) / "uniform" / "rigidBodyMotionState").string(), s, false);
}

std::string RigidBodyMotion::description() const {
    std::string names;
    std::size_t moving = 0;
    for (const Body& b : bodies_) names += (names.empty() ? "" : " ") + b.name;
    for (const std::size_t b : forceBodies_) moving += bodies_[b].mesh.nMoving();
    return "rigidBodyMotion (" + solver_ + ", " + (bodies_.size() > 1 ? "bodies " : "body ") + names + ", " +
           std::to_string(nq_) + " joint coordinate(s), " + std::to_string(restraints_.size()) + " restraint(s), " +
           std::to_string(moving) + " points moving)";
}

}  // namespace

std::unique_ptr<BodyMotion> newRigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& coeffs,
                                               const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                               const io::Case& c, const std::string& startTime, const Vec3* gravity) {
    return std::make_unique<RigidBodyMotion>(dict, coeffs, mesh, points0, c, startTime, gravity);
}

}  // namespace vela::solvers::bodymotion
