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
#include <cstdlib>
#include <filesystem>
#include <stdexcept>

#include "body_motion_detail.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::solvers {

using namespace bodymotion;

namespace {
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
    std::string velocityName;
    std::string displacementName;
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
    // VELA_SIXDOF_RESTART_RELAX=1 (a gate's control): a restart relaxes its
    // first solve against the stored accelerations, as the uninterrupted
    // run does. OpenFOAM's restarts, serial and decomposed, do not.
    bool relaxFirst = false;

    // Mesh.
    BodyPoints mesh;
    // OpenFOAM 14's sixDoFRigidBodyMotion point mover (a multiRigidBody):
    // no pointDisplacement; each point takes the weighted average of the
    // body's septernion and the still exterior's.
    bool of14 = false;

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
                const V e = vscale(1 / (L + 1e-300), d);  // OpenFOAM: r/(mag(r) + VSMALL)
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

    // New accelerations from the external force and moment (the fluid's
    // and the weight's, taken before the solve moved the body, as every
    // OpenFOAM version's motion solver does) plus the restraints at the
    // current state.
    void updateAcceleration(const V& fExt, const V& tExt) {
        V Fr, Tr;
        restraintForces(Fr, Tr);
        const V aNew = vadd(vscale(1 / mass, fExt), vscale(1 / mass, Fr));
        const V tauNew = vadd(mv(mT(Q), tExt), mv(mT(Q), Tr));
        if (nSolves == 0 && !relaxFirst) {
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

    void solve(double dt, const V& fluidForce, const V& fluidMoment, bool firstIter) {
        // The weight and its moment about the centre of rotation, at the
        // state the solve starts from.
        const V W = vscale(mass, g);
        const V fExt = vadd(fluidForce, W);
        const V tExt = vadd(fluidMoment, vcross(vsub(centreOfMass(), x), W));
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
            // As in v1912 the rotation is neither damped nor constrained
            // again: the first step turns by an initial angular momentum
            // that the constraints remove.
            rotate(vadd(vscale(voc, pi), vscale(1 - voc, pi0)), dt);
        }
        ++nSolves;
    }

    // sixDoFRigidBodyMotion::transform0: septernion(q.transform(initial
    // centre of rotation) - centre of rotation, q), q = quaternion(Q Q0^T);
    // the exterior's the identity.
    void updatePoints14() {
        const std::array<double, 4> q = quaternionOfOf13(mm(Q, mT(Q0init)));
        const std::vector<std::array<double, 4>> r{q, {1, 0, 0, 0}};
        const std::vector<V> t{vsub(ofQtransform(q, cor0), x), V{0, 0, 0}};
        std::vector<Vec3>& points = mesh.points;
        const std::vector<Vec3>& points0 = mesh.points0;
        points.resize(points0.size());
        std::vector<double> w(2);
        std::array<double, 4> sr;
        V st;
        for (std::size_t i = 0; i < points0.size(); ++i) {
            w[0] = mesh.scale[i];
            w[1] = 0;
            of14Average(w, r, t, sr, st);
            points[i] = toVec(ofQtransform(sr, vsub(toV(points0[i]), st)));
        }
    }

    void updatePoints() {
        if (of14) {
            updatePoints14();
            return;
        }
        // The body transform relative to its initial placement.
        const M R = mm(Q, mT(Q0init));
        // Partly moving points (v1912): the quaternion of Q^T Q0 is raised
        // to the power s (exp(s log q), keeping |q|^s) and applied
        // inversely without normalisation, so an initial orientation that
        // is not exactly orthonormal scales those points by |q|^(2s).
        const auto qr = quaternionOf(mm(mT(Q), Q0init));
        const double qn = std::sqrt(qr[0] * qr[0] + qr[1] * qr[1] + qr[2] * qr[2] + qr[3] * qr[3]);
        const double qang = std::acos(std::min(1.0, std::max(-1.0, qr[0] / qn)));
        const double qvn = std::sqrt(qr[1] * qr[1] + qr[2] * qr[2] + qr[3] * qr[3]);
        auto partial = [&](double s) {
            const double f = std::pow(qn, s);
            const double w = f * std::cos(s * qang);
            const double k = qvn > 0 ? f * std::sin(s * qang) / qvn : 0.0;
            // conj(q) applied to v as q* v q: the transpose of the
            // (unnormalised) matrix of q.
            const double x = -k * qr[1], y = -k * qr[2], z = -k * qr[3];
            return M{w * w + x * x - y * y - z * z, 2 * (x * y - z * w),           2 * (x * z + y * w),
                     2 * (x * y + z * w),           w * w - x * x + y * y - z * z, 2 * (y * z - x * w),
                     2 * (x * z - y * w),           2 * (y * z + x * w),           w * w - x * x - y * y + z * z};
        };
        const V dx = vsub(x, cor0);
        std::vector<Vec3>& points = mesh.points;
        const std::vector<Vec3>& points0 = mesh.points0;
        points.resize(points0.size());
        for (std::size_t i = 0; i < points0.size(); ++i) {
            if (mesh.fixedPoint[i]) {
                points[i] = points0[i] + mesh.fixedValue[i];
                continue;
            }
            const double s = mesh.scale[i];
            const V p0 = toV(points0[i]);
            if (s <= 0) {
                points[i] = points0[i];
                continue;
            }
            const M Rs = s >= 1 ? R : partial(s);
            points[i] = toVec(vadd(vadd(cor0, vscale(s, dx)), mv(Rs, vsub(p0, cor0))));
        }
        mesh.constrain(points);
    }
};

SixDoFMotion::~SixDoFMotion() = default;

namespace {
// The body: mass, inertia, initial state, solver, constraints, restraints
// (the sixDoFRigidBodyMotion dictionary; gravity: its g, else `gravity`).
void readBody(SixDoFMotion::Impl& d, const io::Dictionary& c, const Vec3* gravity, bool readG = true) {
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
    if (readG && c.found("g"))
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
    // dynamicFvMesh::controlledUpdate (timeControl "update"): the body moves
    // when the control fires. Only the every-step default is supported.
    if (c.found("updateControl") || c.found("updateInterval")) {
        const std::string ctl = c.getOrDefault<std::string>("updateControl", "timeStep");
        const scalar every = c.getOrDefault<scalar>("updateInterval", 1);
        if (!(ctl == "none" || (ctl == "timeStep" && every <= 1)))
            io::refuse("dynamicMesh", c.path() + ": updateControl " + ctl + " with updateInterval " +
                                          std::to_string(every) + " (the mesh moves every time step only)");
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
            } else if (t == "plane") {
                // Translation in the plane normal to `normal`.
                V n = toV(k.get<Vec3>("normal"));
                n = vscale(1 / vmag(n), n);
                d.tC = mm(d.tC, msub(eye(), outer(n, n)));
                if (k.found("centreOfRotation")) d.cor0 = toV(k.get<Vec3>("centreOfRotation"));
            } else if (t == "point") {
                // No translation: rotation about the centre of rotation.
                d.tC = M{};
                if (k.found("centreOfRotation")) d.cor0 = toV(k.get<Vec3>("centreOfRotation"));
            } else if (t == "orientation") {
                // No rotation.
                d.rC = M{};
            } else if (t == "axis") {
                V ax = toV(k.get<Vec3>("axis"));
                ax = vscale(1 / vmag(ax), ax);
                d.rC = mm(d.rC, outer(ax, ax));
            } else {
                io::refuse("dynamicMesh",
                           k.path() + ": sixDoF constraint " + t + " is not supported yet (line, plane, point, orientation and axis are)");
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
}
}  // namespace

SixDoFMotion::SixDoFMotion(const io::Dictionary& c, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                           const io::Case& cs, const std::string& startTime, const Vec3* gravity)
    : d_(std::make_unique<Impl>()) {
    Impl& d = *d_;
    d.patches = c.get<std::vector<std::string>>("patches");
    // In a list of motion solvers (dynamicOversetFvMesh's solvers) the
    // moving cells (the mesh motion reads it) and the published velocity.
    c.findEntry("cellSet");
    c.findEntry("cellZone");
    d.velocityName = c.getOrDefault<std::string>("CofGvelocity", "");
    d.displacementName = c.getOrDefault<std::string>("cOfGdisplacement", "none");
    if (d.displacementName == "none") d.displacementName.clear();
    d.innerDistance = io::foundationBannerVersion(cs.dir()) >= 14 ? c.getOrDefault<scalar>("innerDistance", 0)
                                                                  : c.get<scalar>("innerDistance");
    d.outerDistance = c.get<scalar>("outerDistance");
    readBody(d, c, gravity);
    d.x = d.cor0;
    // The initial velocity and angular momentum are kept as given (v1912
    // constrains only the updated ones).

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
        d.relaxFirst = std::getenv("VELA_SIXDOF_RESTART_RELAX") != nullptr;
    }

    d.of14 = io::foundationBannerVersion(cs.dir()) >= 14;
    if (d.of14) {
        if (c.getOrDefault<bool>("test", false))
            io::refuse("dynamicMesh", c.path() + "/test: the sixDoFRigidBodyMotion test mode is not supported yet");
        if (c.found("exterior") || c.found("bodies") || c.found("pointZones"))
            io::refuse("dynamicMesh", c.path() +
                                          ": sixDoFRigidBodyMotion with exterior, bodies or pointZones is not "
                                          "supported yet (a body of patches with a still exterior is)");
        d.mesh.readPointConditions = false;
    }
    d.mesh.init(c, d.patches, d.innerDistance, d.outerDistance, mesh, points0, cs, startTime, "sixDoFRigidBodyMotion");
    // The points of the start time (the current state).
    d.updatePoints();
}

void SixDoFMotion::setGravity(const Vec3& g) { d_->g = toV(g); }

SixDoFMotion::SixDoFMotion(const io::Dictionary& c, BodyOnly, bool readG) : d_(std::make_unique<Impl>()) {
    Impl& d = *d_;
    readBody(d, c, nullptr, readG);
    // v1912: the initial centre of rotation is the initial centre of mass
    // (a constraint may set it); the state's centre of rotation defaults
    // to the centre of mass; a restart's dictionary holds the initial
    // orientation apart from the current one.
    bool corFromConstraint = false;
    if (const io::Dictionary* cd = c.findDict("constraints")) {
        for (const io::Entry* e : cd->entries())
            if (e->isDict() && cd->findDict(e->keyword())->found("centreOfRotation")) corFromConstraint = true;
    }
    if (!corFromConstraint) d.cor0 = d.com0;
    d.x = readV(c, "centreOfRotation", d.com0);
    if (c.found("initialOrientation")) d.Q0init = readTensor(c, "initialOrientation");
    d.Q = c.found("orientation") ? readTensor(c, "orientation") : eye();
    for (const char* k : {"initialCentreOfMass", "initialCentreOfRotation"}) {
        if (c.found(k)) io::refuse("dynamicMesh", c.path() + "/" + k + ": not supported in this condition yet");
    }
}

void SixDoFMotion::solveBody(double deltaT, const Vec3& fluidForce, const Vec3& fluidMoment, bool firstIter) {
    d_->solve(deltaT, toV(fluidForce), toV(fluidMoment), firstIter);
}

Vec3 SixDoFMotion::transformInitial(const Vec3& p) const { return toVec(d_->transformInitial(toV(p))); }

std::vector<std::pair<std::string, std::string>> SixDoFMotion::bodyEntries() const {
    const Impl& d = *d_;
    const auto num = [](double v) {
        char b[40];
        std::snprintf(b, sizeof b, "%.17g", v);
        return std::string(b);
    };
    const auto vec = [&](const V& v) { return "(" + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + ")"; };
    const auto ten = [&](const M& m) {
        std::string o = "(";
        for (int i = 0; i < 9; ++i) o += (i ? " " : "") + num(m[i]);
        return o + ")";
    };
    return {{"centreOfRotation", vec(d.x)},      {"orientation", ten(d.Q)},  {"velocity", vec(d.v)},
            {"acceleration", vec(d.a)},          {"angularMomentum", vec(d.pi)}, {"torque", vec(d.tau)},
            {"centreOfMass", vec(d.com0)},       {"initialOrientation", ten(d.Q0init)}};
}

const std::vector<std::string>& SixDoFMotion::patches() const { return d_->patches; }
const std::string& SixDoFMotion::rhoName() const { return d_->rhoName; }
double SixDoFMotion::rhoInf() const { return d_->rhoInf; }
Vec3 SixDoFMotion::momentPoint() const { return toVec(d_->x); }

std::vector<Vec3> SixDoFMotion::newPoints(double deltaT, double, const Vec3& fluidForce, const Vec3& fluidMoment,
                                          bool firstIter) {
    d_->solve(deltaT, toV(fluidForce), toV(fluidMoment), firstIter);
    d_->mesh.evaluateExpr = true;  // (the start state keeps the values read)
    d_->updatePoints();
    return d_->mesh.points;
}

void SixDoFMotion::setTime(double t) { d_->mesh.time = t; }

io::FieldData SixDoFMotion::writeData() const { return d_->mesh.writeData(); }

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

const std::string& SixDoFMotion::velocityName() const { return d_->velocityName; }
const std::string& SixDoFMotion::displacementName() const { return d_->displacementName; }
bool SixDoFMotion::displacementPoint(Vec3& out) const {
    out = toVec(d_->x);
    return true;
}
Vec3 SixDoFMotion::velocity() const { return toVec(d_->v); }

std::string SixDoFMotion::description() const {
    const Impl& d = *d_;
    const std::size_t n = d.mesh.nMoving();
    return "sixDoFRigidBodyMotion (" + d.solver + ", mass " + std::to_string(d.mass) + ", " +
           std::to_string(d.restraints.size()) + " restraint(s), " + std::to_string(n) + " points moving)";
}

bool SixDoFMotion::sixDoFState(SixDoFState& out) const {
    out.centreOfRotation = d_->x;
    out.centreOfMass = d_->centreOfMass();
    out.velocity = d_->v;
    out.omega = d_->omega();
    out.orientation = d_->Q;
    return true;
}

}  // namespace vela::solvers
