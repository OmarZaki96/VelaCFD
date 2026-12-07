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
#include <filesystem>
#include <stdexcept>

#include "body_motion_detail.hpp"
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
    V anchor{}, refAttachment{};
    double stiffness = 0, damping = 0, restLength = 0, coeff = 0;
    V axis{};
    M refQ = eye();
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

    const std::vector<std::string>& patches() const override { return patches_; }
    const std::string& rhoName() const override { return rhoName_; }
    double rhoInf() const override { return rhoInf_; }
    Vec3 momentPoint() const override {
        Kin k = kin(q_, qd_);
        return toVec(k.o);
    }
    std::vector<Vec3> newPoints(double deltaT, double, const Vec3& fluidForce, const Vec3& fluidMoment,
                                bool firstIter) override;
    io::FieldData writeData() const override { return mesh_.writeData(); }
    void writeState(const std::string& timeDir, const std::string& location) const override;
    std::string description() const override;

private:
    struct Kin {
        M R = eye();
        V o{}, w{}, vo{}, al{}, ao{};
        std::vector<V> u, ob;  // per joint: axis (global) and the origin before it
    };
    Kin kin(const Vn& q, const Vn& qd) const;
    // Columns of the velocity Jacobian of the body-fixed point at x.
    void jacobian(const Kin& k, const V& x, std::vector<V>& Jv, std::vector<V>& Jw) const;
    Vn dynamics(const Vn& q, const Vn& qd, const V& F, const V& Mo) const;
    void updatePoints();

    std::vector<std::string> patches_;
    std::string rhoName_ = "rho", solver_ = "Newmark", bodyName_;
    double rhoInf_ = 1, aRelax_ = 1;
    double gamma_ = 0.5, beta_ = 0.25, voc_ = 0.5, aoc_ = 0.5;
    std::vector<Joint> joints_;
    double mass_ = 0;
    V com_{};       // body frame
    M inertia_{};   // about the centre of mass, body frame
    M R0_ = eye();  // initial body rotation
    V o0_{};        // initial body origin
    V g_{};
    std::vector<Restraint> restraints_;
    Vn q_, qd_, qdd_, q0_, qd0_, qdd0_;
    BodyPoints mesh_;
};

RigidBodyMotion::Kin RigidBodyMotion::kin(const Vn& q, const Vn& qd) const {
    Kin k;
    k.R = R0_;
    k.o = o0_;
    for (std::size_t j = 0; j < joints_.size(); ++j) {
        const V u = mv(k.R, joints_[j].axis);
        k.u.push_back(u);
        k.ob.push_back(k.o);
        if (joints_[j].prismatic) {
            const V d = vscale(q[j], u);
            const V vo = vadd(vadd(k.vo, vcross(k.w, d)), vscale(qd[j], u));
            const V ao =
                vadd(vadd(vadd(k.ao, vcross(k.al, d)), vcross(k.w, vcross(k.w, d))), vscale(2 * qd[j], vcross(k.w, u)));
            k.o = vadd(k.o, d);
            k.vo = vo;
            k.ao = ao;
        } else {
            k.al = vadd(k.al, vscale(qd[j], vcross(k.w, u)));
            k.w = vadd(k.w, vscale(qd[j], u));
            k.R = mm(k.R, rotation(joints_[j].axis, q[j]));
        }
    }
    return k;
}

void RigidBodyMotion::jacobian(const Kin& k, const V& x, std::vector<V>& Jv, std::vector<V>& Jw) const {
    Jv.resize(joints_.size());
    Jw.resize(joints_.size());
    for (std::size_t j = 0; j < joints_.size(); ++j) {
        if (joints_[j].prismatic) {
            Jv[j] = k.u[j];
            Jw[j] = {0, 0, 0};
        } else {
            Jv[j] = vcross(k.u[j], vsub(x, k.ob[j]));
            Jw[j] = k.u[j];
        }
    }
}

// Generalised accelerations at (q, qd) under the fluid force F and moment
// Mo (about the body origin), gravity and the restraints.
Vn RigidBodyMotion::dynamics(const Vn& q, const Vn& qd, const V& F, const V& Mo) const {
    const std::size_t n = joints_.size();
    const Kin k = kin(q, qd);
    const V xc = vadd(k.o, mv(k.R, com_));
    const V r = vsub(xc, k.o);
    std::vector<V> Jv, Jw;
    jacobian(k, xc, Jv, Jw);
    const M Ig = mm(mm(k.R, inertia_), mT(k.R));
    Vn H(n * n), Q(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) H[i * n + j] = mass_ * vdot(Jv[i], Jv[j]) + vdot(Jw[i], mv(Ig, Jw[j]));
    const V ac0 = vadd(vadd(k.ao, vcross(k.al, r)), vcross(k.w, vcross(k.w, r)));
    const V bw = vadd(mv(Ig, k.al), vcross(k.w, mv(Ig, k.w)));
    // Generalised force of a force at a point and of a moment.
    const auto addForce = [&](const V& x, const V& f) {
        std::vector<V> jv, jw;
        jacobian(k, x, jv, jw);
        for (std::size_t i = 0; i < n; ++i) Q[i] += vdot(jv[i], f);
    };
    const auto addMoment = [&](const V& m) {
        for (std::size_t i = 0; i < n; ++i) Q[i] += vdot(Jw[i], m);
    };
    const auto pointVelocity = [&](const V& x) {
        std::vector<V> jv, jw;
        jacobian(k, x, jv, jw);
        V v{0, 0, 0};
        for (std::size_t i = 0; i < n; ++i) v = vadd(v, vscale(qd[i], jv[i]));
        return v;
    };
    for (std::size_t i = 0; i < n; ++i)
        Q[i] += vdot(Jv[i], vscale(mass_, g_)) - mass_ * vdot(Jv[i], ac0) - vdot(Jw[i], bw);
    addForce(k.o, F);
    addMoment(Mo);
    for (const Restraint& rs : restraints_) {
        if (rs.type == "linearSpring") {
            const V xa = vadd(k.o, mv(k.R, rs.refAttachment));
            const V va = pointVelocity(xa);
            const V d = vsub(xa, rs.anchor);
            const double L = vmag(d);
            const V e = vscale(1 / L, d);
            addForce(xa, vsub(vscale(-rs.stiffness * (L - rs.restLength), e), vscale(rs.damping * vdot(va, e), e)));
        } else if (rs.type == "linearDamper") {
            // v1912: the velocity of the body origin, applied there.
            addForce(k.o, vscale(-rs.coeff, k.vo));
        } else if (rs.type == "sphericalAngularDamper") {
            addMoment(vscale(-rs.coeff, k.w));
        } else if (rs.type == "linearAxialAngularSpring") {
            // v1912 takes the reference direction through the body's
            // coordinate transform (R^T) and the angular velocity in the
            // body frame, and returns the moment through R.
            const V refDir = mv(rotationTensor({1, 0, 0}, rs.axis), V{0, 1, 0});
            V oldDir = mv(rs.refQ, refDir), newDir = mv(mT(k.R), refDir);
            oldDir = vsub(oldDir, vscale(vdot(oldDir, rs.axis), rs.axis));
            newDir = vsub(newDir, vscale(vdot(newDir, rs.axis), rs.axis));
            oldDir = vscale(1 / vmag(oldDir), oldDir);
            newDir = vscale(1 / vmag(newDir), newDir);
            const double theta = std::acos(std::clamp(vdot(oldDir, newDir), -1.0, 1.0));
            V aDir = vscale(vdot(vcross(oldDir, newDir), rs.axis), rs.axis);
            const double m = vmag(aDir);
            if (m > 1e-300) {
                aDir = vscale(1 / m, aDir);
                const V wb = mv(mT(k.R), k.w);
                const V Mb = vsub(vscale(-rs.stiffness * theta, aDir), vscale(rs.damping * vdot(wb, aDir), aDir));
                addMoment(mv(k.R, Mb));
            }
        }
    }
    return solve(H, Q);
}

RigidBodyMotion::RigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& c, const PolyMesh& mesh,
                                 const std::vector<Vec3>& points0, const io::Case& cs, const std::string& startTime,
                                 const Vec3* gravity) {
    c.getOrDefault<bool>("report", false);
    // v1912 reads rho from the coefficients and rhoInf from the dictionary itself.
    rhoName_ = c.getOrDefault<std::string>("rho", "rho");
    if (rhoName_ == "rhoInf") rhoInf_ = dict.found("rhoInf") ? dict.get<scalar>("rhoInf") : c.get<scalar>("rhoInf");
    aRelax_ = c.getOrDefault<scalar>("accelerationRelaxation", 1);
    if (c.getOrDefault<scalar>("accelerationDamping", 1) != 1) {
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
    double inner = 0, outer = 0;
    for (const io::Entry* e : bodies.entries()) {
        if (!e->isDict()) continue;
        if (!bodyName_.empty()) {
            io::refuse("dynamicMesh", bodies.path() + ": more than one body is not supported yet");
        }
        bodyName_ = e->keyword();
        const io::Dictionary& b = *bodies.findDict(e->keyword());
        const std::string type = b.get<std::string>("type");
        if (b.get<std::string>("parent") != "root") {
            io::refuse("dynamicMesh", b.path() + "/parent: bodies attached to other bodies are not supported yet");
        }
        if (b.found("mergeWith")) io::refuse("dynamicMesh", b.path() + "/mergeWith: not supported yet");
        mass_ = b.get<scalar>("mass");
        com_ = readV(b, "centreOfMass", V{0, 0, 0});
        if (type == "cuboid") {
            const V L = toV(b.get<Vec3>("L"));
            const double f = mass_ / 12;
            inertia_ = {f * (L[1] * L[1] + L[2] * L[2]), 0, 0, 0, f * (L[0] * L[0] + L[2] * L[2]), 0, 0, 0,
                        f * (L[0] * L[0] + L[1] * L[1])};
        } else if (type == "sphere") {
            const double rr = b.get<scalar>("radius");
            const double I = 0.4 * mass_ * rr * rr;
            inertia_ = {I, 0, 0, 0, I, 0, 0, 0, I};
        } else if (type == "rigidBody") {
            const std::vector<double> I = numbers(b, "inertia");
            if (I.size() != 6) throw std::runtime_error(b.path() + "/inertia: expected (xx xy xz yy yz zz)");
            inertia_ = {I[0], I[1], I[2], I[1], I[3], I[4], I[2], I[4], I[5]};
        } else {
            io::refuse("dynamicMesh", b.path() + "/type: rigidBody body type " + type +
                                          " is not supported yet (cuboid, sphere and rigidBody are)");
        }
        if (b.found("transform")) {
            const std::vector<double> t = numbers(b, "transform");
            if (t.size() != 12) throw std::runtime_error(b.path() + "/transform: expected (E) (r)");
            const M E = {t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8]};
            R0_ = mT(E);
            o0_ = {t[9], t[10], t[11]};
        }
        addJoint(b.subDict("joint"), b.path() + "/joint", joints_);
        patches_ = b.get<std::vector<std::string>>("patches");
        inner = b.get<scalar>("innerDistance");
        outer = b.get<scalar>("outerDistance");
    }
    if (bodyName_.empty()) throw std::runtime_error(bodies.path() + ": no bodies");
    if (const io::Dictionary* rd = c.findDict("restraints")) {
        for (const io::Entry* e : rd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& k = *rd->findDict(e->keyword());
            Restraint r;
            r.name = e->keyword();
            r.type = k.get<std::string>("type");
            if (k.get<std::string>("body") != bodyName_)
                throw std::runtime_error(k.path() + "/body: no body " + k.get<std::string>("body"));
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
            } else {
                io::refuse("dynamicMesh", k.path() + ": rigidBody restraint " + r.type +
                                              " is not supported yet (linearSpring, linearDamper, "
                                              "linearAxialAngularSpring and sphericalAngularDamper are)");
            }
            restraints_.push_back(r);
        }
    }
    const std::size_t n = joints_.size();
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
    mesh_.init(c, patches_, inner, outer, mesh, points0, cs, startTime, "rigidBodyMotion");
    updatePoints();
}

std::vector<Vec3> RigidBodyMotion::newPoints(double dt, double, const Vec3& fluidForce, const Vec3& fluidMoment,
                                             bool firstIter) {
    if (firstIter) q0_ = q_, qd0_ = qd_, qdd0_ = qdd_;
    const std::size_t n = q_.size();
    const V F = toV(fluidForce), Mo = toV(fluidMoment);
    // The fluid moment is about the body origin of the state it was taken at.
    const auto relax = [&](const Vn& a) {
        for (std::size_t i = 0; i < n; ++i) qdd_[i] = aRelax_ * a[i] + (1 - aRelax_) * qdd_[i];
    };
    if (solver_ == "Newmark") {
        relax(dynamics(q_, qd_, F, Mo));
        for (std::size_t i = 0; i < n; ++i) {
            q_[i] = q0_[i] + dt * qd0_[i] + dt * dt * (beta_ * qdd_[i] + (0.5 - beta_) * qdd0_[i]);
            qd_[i] = qd0_[i] + dt * (gamma_ * qdd_[i] + (1 - gamma_) * qdd0_[i]);
        }
    } else if (solver_ == "symplectic") {
        // The fluid force and moment act as computed (about the origin of
        // the state they were taken at): move the moment to the new origin.
        const V oOld = toV(momentPoint());
        for (std::size_t i = 0; i < n; ++i) {
            qd_[i] = qd0_[i] + 0.5 * dt * qdd0_[i];
            q_[i] = q0_[i] + dt * qd_[i];
        }
        const V oNew = kin(q_, qd_).o;
        relax(dynamics(q_, qd_, F, vadd(Mo, vcross(vsub(oOld, oNew), F))));
        for (std::size_t i = 0; i < n; ++i) qd_[i] += 0.5 * dt * qdd_[i];
    } else {  // CrankNicolson
        relax(dynamics(q_, qd_, F, Mo));
        for (std::size_t i = 0; i < n; ++i) {
            qd_[i] = qd0_[i] + dt * (aoc_ * qdd_[i] + (1 - aoc_) * qdd0_[i]);
            q_[i] = q0_[i] + dt * (voc_ * qd_[i] + (1 - voc_) * qd0_[i]);
        }
    }
    updatePoints();
    return mesh_.points;
}

void RigidBodyMotion::updatePoints() {
    const Kin k = kin(q_, qd_);
    const M Rrel = mm(k.R, mT(R0_));
    const V t = vsub(o0_, mv(mT(Rrel), k.o));
    const auto qr = quaternionOf(Rrel);
    std::vector<Vec3>& points = mesh_.points;
    const std::vector<Vec3>& points0 = mesh_.points0;
    points.resize(points0.size());
    for (std::size_t i = 0; i < points0.size(); ++i) {
        if (mesh_.fixedPoint[i]) {
            points[i] = points0[i] + mesh_.fixedValue[i];
            continue;
        }
        const double s = mesh_.scale[i];
        if (s <= 0) {
            points[i] = points0[i];
            continue;
        }
        const M Rs = s >= 1 ? Rrel : matrixOf(slerpFromIdentity(qr, s));
        points[i] = toVec(mv(Rs, vsub(toV(points0[i]), vscale(s, t))));
    }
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
    s += "\nq               " + list(q_) + ";\n\nqDot            " + list(qd_) + ";\n\nqDdot           " + list(qdd_) +
         ";\n\nt               " + tn + ";\n\n" + io::fileFooter();
    std::filesystem::create_directories(std::filesystem::path(timeDir) / "uniform");
    io::writeFileContents((std::filesystem::path(timeDir) / "uniform" / "rigidBodyMotionState").string(), s, false);
}

std::string RigidBodyMotion::description() const {
    return "rigidBodyMotion (" + solver_ + ", body " + bodyName_ + ", " + std::to_string(joints_.size()) +
           " joint coordinate(s), " + std::to_string(restraints_.size()) + " restraint(s), " +
           std::to_string(mesh_.nMoving()) + " points moving)";
}

}  // namespace

std::unique_ptr<BodyMotion> newRigidBodyMotion(const io::Dictionary& dict, const io::Dictionary& coeffs,
                                               const PolyMesh& mesh, const std::vector<Vec3>& points0,
                                               const io::Case& c, const std::string& startTime, const Vec3* gravity) {
    return std::make_unique<RigidBodyMotion>(dict, coeffs, mesh, points0, c, startTime, gravity);
}

}  // namespace vela::solvers::bodymotion
