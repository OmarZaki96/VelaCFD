// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/mesh_motion.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/coupling.hpp"

namespace vela::fv {

namespace {

// The function's coefficients: its <type>Coeffs sub-dictionary if present
// (OpenFOAM optionalSubDict), otherwise the dictionary itself.
const std::string kSolidBody = "solidBody";

const io::Dictionary& coeffs(const io::Dictionary& d, const std::string& type) {
    const io::Dictionary* c = d.findDict(type + "Coeffs");
    return c ? *c : d;
}

// The rotation tensor of the unit quaternion (cos(angle/2), sin(angle/2) a)
// for a unit axis a, with OpenFOAM's operation order (quaternion::R()), so
// that the moved points are bit-identical to OpenFOAM's.
Tensor quaternionRotation(const Vec3& a, scalar angle) {
    const scalar w = std::cos(scalar(0.5) * angle), s = std::sin(scalar(0.5) * angle);
    const scalar x = s * a.x, y = s * a.y, z = s * a.z;
    const scalar w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
    const scalar txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y, tyz = 2 * y * z, twx = 2 * w * x;
    return Tensor(w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz, w2 - x2 + y2 - z2, tyz - twx, txz - twy,
                  tyz + twx, w2 - x2 - y2 + z2);
}

// rotatingMotion: rotation by the integral of omega about the axis
// through origin.
class RotatingMotion : public SolidBodyMotionFunction {
public:
    explicit RotatingMotion(const io::Dictionary& d) {
        origin_ = d.get<Vec3>("origin");
        const Vec3 a = d.get<Vec3>("axis");
        if (mag(a) < 1e-300) throw std::runtime_error(d.path() + "/axis: zero vector");
        axis_ = a / mag(a);
        omega_ = Function1<scalar>::New("omega", d);
        if (!omega_->isConstant()) {
            io::refuse("dynamicMesh", d.path() + "/omega: rotatingMotion with a time-varying omega (" + omega_->type() +
                                          ") is not supported yet; give a constant omega");
        }
    }
    RigidTransform transformation(double t) const override {
        RigidTransform r;
        // The integral of a constant omega from 0 to t.
        const scalar angle = omega_->value(0) * static_cast<scalar>(t);
        r.R = quaternionRotation(axis_, angle);
        r.origin = origin_;
        return r;
    }

private:
    Vec3 origin_{}, axis_{};
    std::unique_ptr<Function1<scalar>> omega_;
};

// linearMotion: translation by velocity * t.
class LinearMotion : public SolidBodyMotionFunction {
public:
    explicit LinearMotion(const io::Dictionary& d) : velocity_(d.get<Vec3>("velocity")) {}
    RigidTransform transformation(double t) const override {
        RigidTransform r;
        r.translation = static_cast<scalar>(t) * velocity_;
        return r;
    }

private:
    Vec3 velocity_{};
};

// oscillatingLinearMotion: translation by amplitude * sin(omega t).
class OscillatingLinearMotion : public SolidBodyMotionFunction {
public:
    explicit OscillatingLinearMotion(const io::Dictionary& d)
        : amplitude_(d.get<Vec3>("amplitude")), omega_(d.get<scalar>("omega")) {}
    RigidTransform transformation(double t) const override {
        RigidTransform r;
        r.translation = std::sin(omega_ * static_cast<scalar>(t)) * amplitude_;
        return r;
    }

private:
    Vec3 amplitude_{};
    scalar omega_ = 0;
};

// The product of rotation tensors a.b.
Tensor product(const Tensor& a, const Tensor& b) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar v = 0;
            for (int k = 0; k < 3; ++k) v += a[3 * i + k] * b[3 * k + j];
            r[3 * i + j] = v;
        }
    return r;
}

// oscillatingRotatingMotion: rotation about origin by the Euler angles
// amplitude sin(omega t) (degrees), x then y then z axes (R = Rx Ry Rz).
class OscillatingRotatingMotion : public SolidBodyMotionFunction {
public:
    explicit OscillatingRotatingMotion(const io::Dictionary& d)
        : origin_(d.get<Vec3>("origin")), amplitude_(d.get<Vec3>("amplitude")), omega_(d.get<scalar>("omega")) {}
    RigidTransform transformation(double t) const override {
        const scalar k = std::sin(omega_ * static_cast<scalar>(t)) * scalar(M_PI / 180.0);
        RigidTransform r;
        r.R = product(quaternionRotation(Vec3{1, 0, 0}, k * amplitude_.x),
                      product(quaternionRotation(Vec3{0, 1, 0}, k * amplitude_.y),
                              quaternionRotation(Vec3{0, 0, 1}, k * amplitude_.z)));
        r.origin = origin_;
        return r;
    }

private:
    Vec3 origin_{}, amplitude_{};
    scalar omega_ = 0;
};

// SDA (ship design analysis): roll about the x axis through CofG with
// sway (y) and heave (z) translations, the roll period drifting linearly
// in time, scaled from full scale by the model scale lamda (periods by
// sqrt(lamda), heave and sway amplitudes by lamda).
class SdaMotion : public SolidBodyMotionFunction {
public:
    explicit SdaMotion(const io::Dictionary& d)
        : cofg_(d.get<Vec3>("CofG")),
          lamda_(d.get<scalar>("lamda")),
          rollAmax_(d.get<scalar>("rollAmax")),
          rollAmin_(d.get<scalar>("rollAmin")),
          heaveA_(d.get<scalar>("heaveA")),
          swayA_(d.get<scalar>("swayA")),
          q_(d.get<scalar>("Q")),
          tp_(d.get<scalar>("Tp")),
          tpn_(d.get<scalar>("Tpn")),
          dTi_(d.get<scalar>("dTi")),
          dTp_(d.get<scalar>("dTp")) {
        const scalar s = std::sqrt(lamda_);
        tp_ /= s;
        tpn_ /= s;
        dTi_ /= s;
        dTp_ /= s;
        heaveA_ /= lamda_;
        swayA_ /= lamda_;
        if (dTp_ == 0 || dTi_ == 0) throw std::runtime_error(d.path() + ": SDA needs nonzero dTp and dTi");
    }
    RigidTransform transformation(double time) const override {
        const scalar t = static_cast<scalar>(time);
        const scalar twoPi = scalar(2 * M_PI);
        const scalar tpi = tp_ + dTp_ * (t / dTi_);  // current roll period
        const scalar wr = twoPi / tpi;
        // Phase of the roll: the integral of the drifting frequency.
        const scalar r = dTp_ / dTi_;
        const scalar u = tp_ + r * t;
        const scalar phr = twoPi * ((tp_ / u - 1) + std::log(std::abs(u)) - std::log(tp_)) / r;
        const scalar phs = phr + scalar(M_PI), phh = phr + scalar(M_PI / 2);
        const scalar rollA = std::max(rollAmax_ * std::exp(-(tpi - tpn_) * (tpi - tpn_) / (2 * q_)), rollAmin_);
        RigidTransform tr;
        tr.R = quaternionRotation(Vec3{1, 0, 0}, rollA * std::sin(wr * t + phr));
        tr.origin = cofg_;
        tr.translation = Vec3{0, swayA_ * (std::sin(wr * t + phs) - std::sin(phs)),
                              heaveA_ * (std::sin(wr * t + phh) - std::sin(phh))};
        return tr;
    }

private:
    Vec3 cofg_{};
    scalar lamda_, rollAmax_, rollAmin_, heaveA_, swayA_, q_, tp_, tpn_, dTi_, dTp_;
};

// multiMotion: the listed motions composed, the last applied first:
// x -> f1(f2(...fn(x))).
class MultiMotion : public SolidBodyMotionFunction {
public:
    explicit MultiMotion(const io::Dictionary& d) {
        for (const std::string& k : d.keys()) {
            const io::Dictionary* sub = d.findDict(k);
            if (!sub || !sub->found("solidBodyMotionFunction")) continue;  // FoamFile, ...
            const std::string type = sub->get<std::string>("solidBodyMotionFunction");
            parts_.push_back(SolidBodyMotionFunction::New(type, *sub));
        }
        if (parts_.empty()) throw std::runtime_error(d.path() + ": multiMotion lists no motions");
    }
    RigidTransform transformation(double t) const override {
        // As x -> R x + b, applied from the last motion to the first.
        Tensor R{1, 0, 0, 0, 1, 0, 0, 0, 1};
        Vec3 b{};
        for (auto it = parts_.rbegin(); it != parts_.rend(); ++it) {
            const RigidTransform f = (*it)->transformation(t);
            // f(R x + b) = Rf R x + Rf (b - of) + of + Tf
            R = product(f.R, R);
            b = transform(f.R, b - f.origin) + f.origin + f.translation;
        }
        RigidTransform r;
        r.R = R;
        r.translation = b;
        return r;
    }

private:
    std::vector<std::unique_ptr<SolidBodyMotionFunction>> parts_;
};

}  // namespace

std::unique_ptr<SolidBodyMotionFunction> SolidBodyMotionFunction::New(const std::string& type,
                                                                      const io::Dictionary& dict) {
    const io::Dictionary& c = coeffs(dict, type);
    if (type == "rotatingMotion") return std::make_unique<RotatingMotion>(c);
    if (type == "linearMotion") return std::make_unique<LinearMotion>(c);
    if (type == "oscillatingLinearMotion") return std::make_unique<OscillatingLinearMotion>(c);
    if (type == "oscillatingRotatingMotion") return std::make_unique<OscillatingRotatingMotion>(c);
    if (type == "SDA") return std::make_unique<SdaMotion>(c);
    if (type == "multiMotion") return std::make_unique<MultiMotion>(c);
    io::refuse("dynamicMesh", dict.path() + "/solidBodyMotionFunction: " + type +
                                  " is not supported yet (rotatingMotion, linearMotion, oscillatingLinearMotion, "
                                  "oscillatingRotatingMotion, SDA and multiMotion are)");
    return nullptr;
}

std::unique_ptr<MeshMotion> MeshMotion::New(const std::string& caseDir, const PolyMesh& mesh,
                                            const io::MeshExtras& extras) {
    namespace fs = std::filesystem;
    const fs::path file = fs::path(caseDir) / "constant" / "dynamicMeshDict";
    if (!fs::exists(file)) return nullptr;
    io::ParseOptions po;
    po.caseDir = caseDir;
    auto m = std::unique_ptr<MeshMotion>(new MeshMotion);
    // Watched for unread keywords: kept by the motion, which lives as long as the run.
    m->dict_ = std::make_unique<io::Dictionary>(io::readDictionary(file.string(), po));
    const io::Dictionary& dict = *m->dict_;
    // Adaptive refinement: no motion (the solver reads the dictionary).
    if (const io::Entry* e = dict.findEntry("dynamicFvMesh");
        e && e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord("dynamicRefineFvMesh"))
        return nullptr;
    io::notices().watch(dict, "constant/dynamicMeshDict");
    const std::string type = dict.getOrDefault<std::string>("dynamicFvMesh", "staticFvMesh");
    if (type == "staticFvMesh") return nullptr;
    if (type == "dynamicMultiMotionSolverFvMesh") {
        // One motion solver per cellZone, applied in order to the zone's
        // points (a point in two zones takes the later solver's position).
        const io::Dictionary& mc = fv::coeffs(dict, type);
        for (const io::Entry* e : mc.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& sub = *mc.findDict(e->keyword());  // (marks it read)
            auto part = std::unique_ptr<MeshMotion>(new MeshMotion);
            part->parse(sub, mesh, extras);
            const std::string zone = sub.get<std::string>("cellZone");
            const io::Zone* z = nullptr;
            for (const io::Zone& cz : extras.cellZones) {
                if (cz.name == zone) z = &cz;
            }
            if (!z) throw std::runtime_error(sub.path() + "/cellZone: no cellZone " + zone + " in the mesh");
            std::vector<char> in(static_cast<std::size_t>(mesh.nPoints()), 0);
            std::vector<char> cellIn(static_cast<std::size_t>(mesh.nCells), 0);
            for (label ci : z->labels) cellIn[static_cast<std::size_t>(ci)] = 1;
            for (label f = 0; f < mesh.nFaces(); ++f) {
                if (!cellIn[mesh.owner[f]] && !(f < mesh.nInternalFaces() && cellIn[mesh.neighbour[f]])) continue;
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) in[static_cast<std::size_t>(v[k])] = 1;
            }
            for (label q = 0; q < mesh.nPoints(); ++q) {
                if (in[q]) part->zonePoints_.push_back(q);
            }
            part->description_ = e->keyword() + ": " + part->solver_ + " on cellZone " + zone + " (" +
                                 std::to_string(part->zonePoints_.size()) + " points)";
            m->parts_.push_back(std::move(part));
        }
        if (m->parts_.empty()) throw std::runtime_error(mc.path() + ": no motion solvers");
        m->solver_ = type;
        m->description_ = type + " (";
        for (std::size_t k = 0; k < m->parts_.size(); ++k)
            m->description_ += (k ? "; " : "") + m->parts_[k]->description_;
        m->description_ += ")";
        return m;
    }
    if (type != "dynamicMotionSolverFvMesh") {
        io::refuse("dynamicMesh", "constant/dynamicMeshDict: dynamicFvMesh " + type +
                                      " is not supported yet (staticFvMesh, dynamicMotionSolverFvMesh and "
                                      "dynamicMultiMotionSolverFvMesh are)");
    }
    m->parse(dict, mesh, extras);
    return m;
}

void MeshMotion::parse(const io::Dictionary& dict, const PolyMesh& mesh, const io::MeshExtras& extras) {
    dict.findEntry("motionSolverLibs");  // libraries: nothing to load
    std::string solver;
    if (!dict.readIfPresent("motionSolver", solver)) dict.readIfPresent("solver", solver);
    if (solver.empty()) throw std::runtime_error("constant/dynamicMeshDict: no motionSolver given");
    if (solver == "velocityComponentLaplacian" || solver == "displacementComponentLaplacian") {
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        const io::Dictionary& lc = sub ? *sub : dict;
        const std::string cmpt = lc.get<std::string>("component");
        if (cmpt != "x" && cmpt != "y" && cmpt != "z") {
            throw std::runtime_error(lc.path() + "/component: " + cmpt + " (x, y or z)");
        }
        component_ = cmpt == "x" ? 0 : cmpt == "y" ? 1 : 2;
        coeffs_ = &lc;
        lc.findEntry("diffusivity");
        solver_ = solver;
        description_ = solver;
        return;
    }
    if (solver == "displacementLaplacian" || solver == "velocityLaplacian") {
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        const io::Dictionary& lc = sub ? *sub : dict;
        coeffs_ = &lc;
        solver_ = solver;
        description_ = solver;
        return;
    }
    if (solver != "solidBody" && solver != "solidBodyDisplacementLaplacian") {
        io::refuse("dynamicMesh", "constant/dynamicMeshDict: motionSolver " + solver +
                                      " is not supported yet (solidBody, solidBodyDisplacementLaplacian, "
                                      "velocityComponentLaplacian, velocityLaplacian, displacementComponentLaplacian "
                                      "and displacementLaplacian are)");
    }
    // solidBodyDisplacementLaplacian: displacementLaplacian on top of the
    // solid-body motion (points = moved initial points + displacement).
    const io::Dictionary& c = fv::coeffs(dict, solver);

    points0_ = mesh.points;
    std::vector<char> cellIn(static_cast<std::size_t>(mesh.nCells), 0);
    std::string zone;
    if (c.readIfPresent("cellZone", zone)) {
        if (zone == "none") {
            std::fill(cellIn.begin(), cellIn.end(), 1);
        } else {
            const io::Zone* z = nullptr;
            for (const io::Zone& cz : extras.cellZones) {
                if (cz.name == zone) z = &cz;
            }
            if (!z) throw std::runtime_error(c.path() + "/cellZone: no cellZone " + zone + " in the mesh");
            for (label ci : z->labels) cellIn[static_cast<std::size_t>(ci)] = 1;
        }
    } else if (c.found("cellSet")) {
        io::refuse("dynamicMesh", c.path() + "/cellSet: select the moving cells with a cellZone");
    } else {
        // Neither: the whole mesh (as cellZone none).
        std::fill(cellIn.begin(), cellIn.end(), 1);
    }
    std::vector<char> pointIn(static_cast<std::size_t>(mesh.nPoints()), 0);
    for (label f = 0; f < mesh.nFaces(); ++f) {
        const bool in = cellIn[mesh.owner[f]] || (f < mesh.nInternalFaces() && cellIn[mesh.neighbour[f]]);
        if (!in) continue;
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k) pointIn[static_cast<std::size_t>(v[k])] = 1;
    }
    for (label p = 0; p < mesh.nPoints(); ++p) {
        if (pointIn[p]) moving_.push_back(p);
    }
    const std::string fn = c.get<std::string>("solidBodyMotionFunction");
    function_ = SolidBodyMotionFunction::New(fn, c);
    description_ = "solidBody " + fn + " of " + std::to_string(moving_.size()) + " points" +
                      (zone.empty() || zone == "none" ? std::string() : " (cellZone " + zone + ")");
    if (solver != "solidBody") {
        solver_ = solver;
        coeffs_ = &c;
    }
    return;
}

MeshMotion::MeshMotion() = default;
MeshMotion::~MeshMotion() = default;

std::vector<Vec3> MeshMotion::points(double t) const {
    std::vector<Vec3> p = points0_;
    const RigidTransform r = function_->transformation(t);
    for (label i : moving_) p[static_cast<std::size_t>(i)] = r.apply(points0_[static_cast<std::size_t>(i)]);
    return p;
}

}  // namespace vela::fv
