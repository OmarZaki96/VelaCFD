// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/mesh_motion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "vela/core/case_local.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/table_file.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

// The function's coefficients: its <type>Coeffs sub-dictionary if present
// (OpenFOAM optionalSubDict), otherwise the dictionary itself.
const std::string kSolidBody = "solidBody";

const io::Dictionary& coeffs(const io::Dictionary& d, const std::string& type) {
    const io::Dictionary* c = d.findDict(type + "Coeffs");
    return c ? *c : d;
}

// OpenFOAM's quaternion and septernion arithmetic, operation by operation
// (quaternionI.H, septernionI.H), so that solid-body points are
// bit-identical to OpenFOAM's: the overset hole and donor searches flip on
// last-bit differences.
struct Quat {
    scalar w = 1;
    Vec3 v{};
};

Quat qmul(const Quat& a, const Quat& b) { return {a.w * b.w - dot(a.v, b.v), a.w * b.v + b.w * a.v + cross(a.v, b.v)}; }
Quat conj(const Quat& q) { return {q.w, -q.v}; }
Quat mulq0v(const Quat& q, const Vec3& u) { return {-dot(q.v, u), q.w * u + cross(q.v, u)}; }
Vec3 invTransform(const Quat& q, const Vec3& u) { return qmul(mulq0v(conj(q), u), q).v; }
Quat normalised(const Quat& q) {
    const scalar m = std::sqrt(q.w * q.w + dot(q.v, q.v));
    return {q.w / m, Vec3{q.v.x / m, q.v.y / m, q.v.z / m}};
}
Tensor rotationTensor(const Quat& q) {
    const scalar w = q.w, x = q.v.x, y = q.v.y, z = q.v.z;
    const scalar w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
    const scalar txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y, tyz = 2 * y * z, twx = 2 * w * x;
    return Tensor(w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz, w2 - x2 + y2 - z2, tyz - twx, txz - twy,
                  tyz + twx, w2 - x2 - y2 + z2);
}

// septernion(-origin)*quaternion(axis, angle)*septernion(origin).
RigidTransform rotationAbout(const Vec3& origin, const Vec3& axis, scalar angle) {
    Quat R;
    R.w = std::cos(scalar(0.5) * angle);
    R.v = (std::sin(scalar(0.5) * angle) / mag(axis)) * axis;
    const Quat I;
    // septernion(-o)*R = (R.invTransform(-o), I*R); then *septernion(o) =
    // (I.invTransform(t1) + o, normalise((I*R)*I)).
    const Vec3 t1 = invTransform(R, -origin);
    const Quat r1 = qmul(I, R);
    RigidTransform tr;
    tr.t = invTransform(I, t1) + origin;
    const Quat r = normalised(qmul(r1, I));
    tr.R = rotationTensor(r);
    const Tensor d = tr.R - Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
    scalar m2 = 0;
    for (int i = 0; i < 9; ++i) m2 += d[i] * d[i];
    tr.rotate = std::sqrt(m2) > 1e-15;
    return tr;
}

// rotatingMotion: rotation by the integral of omega about the axis
// through origin.
class RotatingMotion : public SolidBodyMotionFunction {
public:
    explicit RotatingMotion(const io::Dictionary& d) {
        origin_ = d.get<Vec3>("origin");
        axis_ = d.get<Vec3>("axis");
        if (mag(axis_) < 1e-300) throw std::runtime_error(d.path() + "/axis: zero vector");
        omega_ = Function1<scalar>::New("omega", d);
        if (!omega_->integrable()) {
            io::refuse("dynamicMesh", d.path() + "/omega: rotatingMotion needs the integral of omega, which OpenFOAM "
                                          "v1912 has only for constant, table (linear) and polynomial (not " +
                                          omega_->type() + ")");
        }
    }
    RigidTransform transformation(double t) const override {
        // The integral of omega from 0 to t.
        const scalar angle = omega_->integrate(0, t);
        return rotationAbout(origin_, axis_, angle);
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
        // septernion(-velocity t): x - (-d).
        RigidTransform r;
        r.t = -(velocity_ * static_cast<scalar>(t));
        return r;
    }

private:
    Vec3 velocity_{};
};

// oscillatingLinearMotion: translation by amplitude * sin(omega t). OpenFOAM
// v2412 reads omega and amplitude as Function1s of time and adds the optional
// phaseShift (time) and verticalShift (vector) Function1s:
// amplitude sin(omega (t + phaseShift)) + verticalShift; v1912 reads
// constants and has neither shift.
class OscillatingLinearMotion : public SolidBodyMotionFunction {
public:
    explicit OscillatingLinearMotion(const io::Dictionary& d) {
        if (!io::foundationDialect() && io::v2412Dialect()) {
            omegaFn_ = Function1<scalar>::New("omega", d);
            amplitudeFn_ = Function1<Vec3>::New("amplitude", d);
            if (d.found("phaseShift")) phaseShift_ = Function1<scalar>::New("phaseShift", d);
            if (d.found("verticalShift")) verticalShift_ = Function1<Vec3>::New("verticalShift", d);
        } else {
            amplitude_ = d.get<Vec3>("amplitude");
            omega_ = d.get<scalar>("omega");
        }
    }
    RigidTransform transformation(double t) const override {
        RigidTransform r;
        if (omegaFn_) {
            const scalar ts = static_cast<scalar>(t);
            const Vec3 amplitude = amplitudeFn_->value(t);
            const scalar omega = omegaFn_->value(t);
            const scalar shift = phaseShift_ ? phaseShift_->value(t) : scalar(0);
            const Vec3 vshift = verticalShift_ ? verticalShift_->value(t) : Vec3{};
            r.t = -(amplitude * std::sin(omega * (ts + shift)) + vshift);
            return r;
        }
        r.t = -(amplitude_ * std::sin(omega_ * static_cast<scalar>(t)));
        return r;
    }

private:
    Vec3 amplitude_{};
    scalar omega_ = 0;
    std::unique_ptr<Function1<scalar>> omegaFn_, phaseShift_;
    std::unique_ptr<Function1<Vec3>> amplitudeFn_, verticalShift_;
};

// The rotation tensor of the quaternion (cos(angle/2), sin(angle/2) a) for
// a unit axis a, with OpenFOAM's operation order (quaternion::R()).
Tensor quaternionRotation(const Vec3& a, scalar angle) {
    const scalar w = std::cos(scalar(0.5) * angle), s = std::sin(scalar(0.5) * angle);
    return rotationTensor(Quat{w, Vec3{s * a.x, s * a.y, s * a.z}});
}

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
        r.general = true;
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
          lamda_(d.get<scalar>(d.found("lambda") && !d.found("lamda") ? "lambda" : "lamda")),  // OpenFOAM Foundation: lambda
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
        tr.general = true;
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
            // f is affine: f(R x + b) = Rf R x + f(b).
            R = product(f.R, R);
            b = f.apply(b);
        }
        RigidTransform r;
        r.general = true;
        r.R = R;
        r.translation = b;
        return r;
    }

private:
    std::vector<std::unique_ptr<SolidBodyMotionFunction>> parts_;
};

// septernion(-CofG - T) * quaternion(XYZ, angles) * septernion(CofG), with
// OpenFOAM's operation order (angles in radians, x then y then z).
RigidTransform sixDoFTransform(const Vec3& cofg, const Vec3& T, const Vec3& angles) {
    const auto axisQ = [](const Vec3& a, scalar angle) {
        const scalar s = std::sin(scalar(0.5) * angle) / mag(a);
        return Quat{std::cos(scalar(0.5) * angle), Vec3{s * a.x, s * a.y, s * a.z}};
    };
    Quat R = axisQ(Vec3{1, 0, 0}, angles.x);
    R = qmul(R, axisQ(Vec3{0, 1, 0}, angles.y));
    R = qmul(R, axisQ(Vec3{0, 0, 1}, angles.z));
    const Quat I;
    // septernion(-CofG + -T)*R = (R.invTransform(-CofG + -T), I*R); then
    // *septernion(CofG) = (I.invTransform(t1) + CofG, normalise((I*R)*I)).
    const Vec3 t1 = invTransform(R, -cofg + -T);
    const Quat r1 = qmul(I, R);
    RigidTransform tr;
    tr.t = invTransform(I, t1) + cofg;
    tr.R = rotationTensor(normalised(qmul(r1, I)));
    const Tensor dR = tr.R - Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
    scalar m2 = 0;
    for (int i = 0; i < 9; ++i) m2 += dR[i] * dR[i];
    tr.rotate = std::sqrt(m2) > 1e-15;
    return tr;
}

// OpenFOAM Foundation sixDoFMotion: translation and rotation (Euler angles
// in degrees, x then y then z) about CofG, each a Function1 of time (a
// table interpolates linearly, unlike tabulated6DoFMotion's spline).
class SixDoFMotion : public SolidBodyMotionFunction {
public:
    explicit SixDoFMotion(const io::Dictionary& d)
        : cofg_(d.get<Vec3>("CofG")),
          translation_(Function1<Vec3>::New("translation", d)),
          rotation_(Function1<Vec3>::New("rotation", d)) {}
    RigidTransform transformation(double time) const override {
        const scalar t = static_cast<scalar>(time);
        const scalar d2r = scalar(1) * scalar(M_PI) / scalar(180.0);
        const Vec3 deg = rotation_->value(t);
        return sixDoFTransform(cofg_, translation_->value(t), Vec3{deg.x * d2r, deg.y * d2r, deg.z * d2r});
    }

private:
    Vec3 cofg_;
    std::unique_ptr<Function1<Vec3>> translation_;
    std::unique_ptr<Function1<Vec3>> rotation_;
};

// tabulated6DoFMotion: translation and rotation (Euler angles in degrees,
// x then y then z) about CofG from a table of times, interpolated with
// OpenFOAM's Catmull-Rom spline (interpolateSplineXY). Times outside the
// table are an error, as in OpenFOAM. TR = septernion(-CofG - T) *
// quaternion(XYZ, angles) * septernion(CofG), with OpenFOAM's operation
// order.
class Tabulated6DoFMotion : public SolidBodyMotionFunction {
public:
    explicit Tabulated6DoFMotion(const io::Dictionary& d) : cofg_(d.get<Vec3>("CofG")) {
        std::string file = d.get<std::string>("timeDataFileName");
        const std::string caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
        for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
            const std::size_t at = file.find(var);
            if (at != std::string::npos) file.replace(at, std::string(var).size(), caseDir);
        }
        for (const char* var : {"<constant>", "<system>"}) {
            const std::string v(var);
            const std::size_t at = file.find(v);
            if (at != std::string::npos) file.replace(at, v.size(), caseDir + "/" + v.substr(1, v.size() - 2));
        }
        if (!file.empty() && file[0] != '/' && file.rfind(caseDir, 0) != 0) file = caseDir + "/" + file;
        readTable(file, d.path() + "/timeDataFileName");
    }
    RigidTransform transformation(double time) const override {
        const scalar t = static_cast<scalar>(time);
        if (t < times_.front() || t > times_.back()) {
            throw std::runtime_error("tabulated6DoFMotion: current time (" + std::to_string(time) +
                                     ") is outside the data table (" + std::to_string(times_.front()) + " to " +
                                     std::to_string(times_.back()) + ")");
        }
        std::array<scalar, 6> v = spline(t);
        const scalar d2r = scalar(1) * scalar(M_PI) / scalar(180.0);
        for (int k = 3; k < 6; ++k) v[k] *= d2r;
        return sixDoFTransform(cofg_, Vec3{v[0], v[1], v[2]}, Vec3{v[3], v[4], v[5]});
    }

private:
    void readTable(const std::string& file, const std::string& where) {
        std::ifstream in(file);
        if (!in) throw std::runtime_error(where + ": cannot open time data file " + file);
        std::stringstream ss;
        ss << in.rdbuf();
        const io::TokenList ts = io::tokenize(ss.str(), file);
        using TT = io::Token::Type;
        std::vector<double> nums;
        for (const io::Token& tk : ts) {
            if (tk.type == TT::Scalar) nums.push_back(tk.scalarValue);
            else if (tk.type == TT::Label) nums.push_back(static_cast<double>(tk.labelValue));
        }
        // An optional leading list size, then (t ((x y z) (rx ry rz))) entries.
        std::size_t i0 = nums.size() % 7 == 1 ? 1 : 0;
        if ((nums.size() - i0) % 7 != 0 || nums.size() == i0)
            throw std::runtime_error(file + ": expected a list of (time ((x y z) (rx ry rz))) entries");
        for (std::size_t i = i0; i < nums.size(); i += 7) {
            times_.push_back(static_cast<scalar>(nums[i]));
            std::array<scalar, 6> v{};
            for (int k = 0; k < 6; ++k) v[k] = static_cast<scalar>(nums[i + 1 + k]);
            values_.push_back(v);
        }
    }
    // interpolateSplineXY, component by component.
    std::array<scalar, 6> spline(scalar x) const {
        const std::size_t n = times_.size();
        if (n == 1 || x < times_[0]) return values_[0];
        if (x > times_[n - 1]) return values_[n - 1];
        std::array<scalar, 6> r{};
        if (n == 2) {
            for (int k = 0; k < 6; ++k)
                r[k] = (x - times_[0]) / (times_[1] - times_[0]) * (values_[1][k] - values_[0][k]) + values_[0][k];
            return r;
        }
        std::size_t hi = 0;
        while (hi < n && times_[hi] < x) ++hi;
        const std::size_t lo = hi - 1;
        const scalar mu = (x - times_[lo]) / (times_[hi] - times_[lo]);
        for (int k = 0; k < 6; ++k) {
            const scalar y1 = values_[lo][k], y2 = values_[hi][k];
            const scalar y0 = lo == 0 ? 2 * y1 - y2 : values_[lo - 1][k];
            const scalar y3 = hi + 1 == n ? 2 * y2 - y1 : values_[hi + 1][k];
            r[k] = scalar(0.5) *
                   (2 * y1 + mu * (-y0 + y2 + mu * ((2 * y0 - 5 * y1 + 4 * y2 - y3) + mu * (-y0 + 3 * y1 - 3 * y2 + y3))));
        }
        return r;
    }

    Vec3 cofg_{};
    std::vector<scalar> times_;
    std::vector<std::array<scalar, 6>> values_;
};

// OpenFOAM 14's multiValveEnginePistonMotion and multiValveEngineValveMotion:
// a solid region that follows a piston or valve of the multiValveEngine
// mover of its fluid region. The piston moves by position * axis; a valve by
// lift * axis while open (lift at least minLift), else not at all. Both are
// evaluated at the user time (crank angle) of the current time.
class EngineObjectMotion : public SolidBodyMotionFunction {
public:
    EngineObjectMotion(const io::Dictionary& d, const std::string& caseDir, bool valve) {
        const std::string region = d.get<std::string>("fluidRegion");
        const std::string type = valve ? "multiValveEngineValveMotion" : "multiValveEnginePistonMotion";
        const std::filesystem::path file =
            std::filesystem::path(caseDir.empty() ? "." : caseDir) / "constant" / region / "dynamicMeshDict";
        if (!std::filesystem::exists(file))
            throw std::runtime_error(d.path() + ": " + type + " needs the fluid region's " + file.string());
        io::ParseOptions po;
        po.caseDir = caseDir;
        fluid_ = std::make_unique<io::Dictionary>(io::readDynamicMeshDict(file.string(), po));
        std::string solver;
        if (!fluid_->readIfPresent("motionSolver", solver)) fluid_->readIfPresent("solver", solver);
        if (solver != "multiValveEngine")
            throw std::runtime_error(d.path() + ": the " + type +
                                     " motion function requires the motion solver for the associated fluid region "
                                     "(i.e., " +
                                     region + ") to be of type multiValveEngine");
        const io::Dictionary* object = fluid_->findDict("piston");
        if (valve) {
            const std::string name = d.get<std::string>("valve");
            const io::Dictionary* vd = fluid_->findDict("valves");
            object = vd ? vd->findDict(name) : nullptr;
            if (!object)
                throw std::runtime_error(d.path() + ": a valve named '" + name +
                                         "' was not found in the multiValveEngine mover for region " + region);
            minLift_ = object->get<double>("minLift");
        }
        if (!object) throw std::runtime_error(file.string() + ": no piston");
        axis_ = object->get<Vec3>("axis");
        // Evaluated at the crank angle itself, not at a time in seconds.
        const Function1ArgumentUnit raw(1.0);
        motion_ = Function1<scalar>::New("motion", *object);
        valve_ = valve;
        userScale_ = 1.0 / io::userTimeUnitSeconds();
    }

    RigidTransform transformation(double t) const override {
        const double theta = t * userScale_;
        const double x = motion_->value(theta);
        RigidTransform r;
        if (!valve_ || x >= minLift_) r.t = axis_ * static_cast<scalar>(x);
        return r;
    }

private:
    std::unique_ptr<io::Dictionary> fluid_;
    std::unique_ptr<Function1<scalar>> motion_;
    Vec3 axis_{};
    bool valve_ = false;
    double minLift_ = 0;
    double userScale_ = 1;
};

}  // namespace

DrivenLinearMotion::DrivenLinearMotion(const io::Dictionary& d)
    : velocityName_(d.found("cOfGdisplacement") ? std::string() : d.get<std::string>("CofGvelocity")),
      displacementName_(d.found("cOfGdisplacement") ? d.get<std::string>("cOfGdisplacement") : std::string()),
      normal_(d.found("normal") ? d.get<Vec3>("normal") : Vec3{}) {}

void DrivenLinearMotion::advance(const Vec3& velocity, double deltaT) {
    const Vec3 v = velocity - normal_ * dot(velocity, normal_);
    displacement_ = displacement_ + v * static_cast<scalar>(deltaT);
}

RigidTransform DrivenLinearMotion::transformation(double) const {
    RigidTransform r;
    r.t = -displacement_;
    return r;
}

std::unique_ptr<SolidBodyMotionFunction> SolidBodyMotionFunction::New(const std::string& type,
                                                                      const io::Dictionary& dict,
                                                                      const std::string& caseDir) {
    const io::Dictionary& c = coeffs(dict, type);
    // OpenFOAM 13 reads the functions' arguments in the time's user unit.
    const Function1ArgumentUnit userTime(io::foundationDialect() ? io::userTimeUnitSeconds() : 1.0);
    if (type == "rotatingMotion") return std::make_unique<RotatingMotion>(c);
    if (type == "linearMotion") return std::make_unique<LinearMotion>(c);
    if (type == "oscillatingLinearMotion") return std::make_unique<OscillatingLinearMotion>(c);
    if (type == "oscillatingRotatingMotion") return std::make_unique<OscillatingRotatingMotion>(c);
    if (type == "SDA") return std::make_unique<SdaMotion>(c);
    if (type == "multiMotion") return std::make_unique<MultiMotion>(c);
    if (type == "tabulated6DoFMotion") return std::make_unique<Tabulated6DoFMotion>(c);
    if (type == "sixDoFMotion") return std::make_unique<SixDoFMotion>(c);
    if (type == "drivenLinearMotion") return std::make_unique<DrivenLinearMotion>(dict);
    if (type == "multiValveEnginePistonMotion" || type == "multiValveEngineValveMotion")
        return std::make_unique<EngineObjectMotion>(dict, caseDir.empty() ? io::notices().caseDir() : caseDir,
                                                    type == "multiValveEngineValveMotion");
    io::refuse("dynamicMesh", dict.path() + "/solidBodyMotionFunction: " + type +
                                  " is not supported yet (rotatingMotion, linearMotion, oscillatingLinearMotion, "
                                  "oscillatingRotatingMotion, SDA, tabulated6DoFMotion, sixDoFMotion, multiMotion, "
                                  "multiValveEnginePistonMotion, multiValveEngineValveMotion and, in a list of motion "
                                  "solvers, drivenLinearMotion are)");
    return nullptr;
}

// A list of motion solvers (v2412 dynamicMotionSolverListFvMesh, OpenFOAM
// Foundation motionSolverList): each part moves the points of its cells and
// the parts' displacements add up.
void MeshMotion::parseList(const io::Dictionary& sl, const PolyMesh& mesh, const io::MeshExtras& extras) {
    for (const io::Entry* e : sl.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& sub = *sl.findDict(e->keyword());
        auto part = std::unique_ptr<MeshMotion>(new MeshMotion);
        part->caseDir_ = caseDir_;
        part->parse(sub, mesh, extras);
        if (part->solidBody()) {
            part->zonePoints_ = part->moving_;
            if (!part->extraMoving_.empty())
                io::refuse("dynamicMesh", sub.path() + ": multiSolidBodyMotionSolver in a list");
        } else if (part->bodyMotion()) {
            for (const auto& q : parts_)
                if (q->bodyMotion())
                    io::refuse("dynamicMesh", sub.path() + ": more than one moving body in a list of "
                                                           "motion solvers is not supported yet");
            if (part->solver_ != "sixDoFRigidBodyMotion" && part->solver_ != "rigidBodyMotion")
                io::refuse("dynamicMesh", sub.path() + ": " + part->solver_ + " in a list of motion solvers");
            part->zonePoints_ = part->selectedPoints(*part->coeffs_, mesh, extras);
        } else {
            io::refuse("dynamicMesh", sub.path() + ": motionSolver " + part->solver_ +
                                          " in a list of motion solvers is not supported yet (solidBody, "
                                          "sixDoFRigidBodyMotion and rigidBodyMotion are)");
        }
        part->description_ = e->keyword() + ": " + part->description_ + " (" +
                             std::to_string(part->zonePoints_.size()) + " points)";
        parts_.push_back(std::move(part));
    }
    if (parts_.empty()) throw std::runtime_error(sl.path() + ": no motion solvers");
    list_ = true;
    solver_ = "list";
    description_ = "motion solvers (";
    for (std::size_t k = 0; k < parts_.size(); ++k)
        description_ += (k ? "; " : "") + parts_[k]->description_;
    description_ += ")";
}

namespace {
CaseLocal<bool> motionSolverOnlyValue(false);  // per case (vela ensemble)
}  // namespace
bool& MeshMotion::motionSolverOnly() { return motionSolverOnlyValue.get(); }

std::unique_ptr<MeshMotion> MeshMotion::New(const std::string& caseDir, const PolyMesh& mesh,
                                            const io::MeshExtras& extras, const std::string& region) {
    namespace fs = std::filesystem;
    const fs::path file = region.empty() ? fs::path(caseDir) / "constant" / "dynamicMeshDict"
                                         : fs::path(caseDir) / "constant" / region / "dynamicMeshDict";
    if (!fs::exists(file)) return nullptr;
    io::ParseOptions po;
    po.caseDir = caseDir;
    auto m = std::unique_ptr<MeshMotion>(new MeshMotion);
    // Watched for unread keywords: kept by the motion, which lives as long as the run.
    m->dict_ = std::make_unique<io::Dictionary>(io::readDynamicMeshDict(file.string(), po));
    const io::Dictionary& dict = *m->dict_;
    if (motionSolverOnly()) {
        // moveMesh: the motionSolver alone (dynamicFvMesh is not read).
        io::notices().watch(dict, "constant/dynamicMeshDict");
        dict.findEntry("dynamicFvMesh");
        dict.findEntry("dynamicFvMeshLibs");
        if (!dict.found("motionSolver") && !dict.found("solver"))
            throw std::runtime_error(file.string() + ": keyword motionSolver is undefined");
        m->caseDir_ = caseDir;
        m->parse(dict, mesh, extras);
        return m;
    }
    // Adaptive refinement: no motion (the solver reads the dictionary).
    // OpenFOAM v2412's dynamicRefineFvMesh is a dynamicMotionSolverListFvMesh
    // too: the solvers of an optional `solvers` dictionary move the refined
    // mesh (v1912 ignores the dictionary).
    if (const io::Entry* e = dict.findEntry("dynamicFvMesh");
        e && e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord("dynamicRefineFvMesh")) {
        if (io::foundationDialect() || !io::v2412Dialect() || !dict.found("solvers")) return nullptr;
        io::notices().watch(dict, "constant/dynamicMeshDict");
        // The refinement's keywords: read by the solver's own copy.
        for (const io::Entry* k : dict.entries())
            if (k->keyword() != "solvers") dict.findEntry(k->keyword());
        m->caseDir_ = caseDir;
        m->refining_ = true;
        m->parseList(*dict.findDict("solvers"), mesh, extras);
        return m;
    }
    io::notices().watch(dict, "constant/dynamicMeshDict");
    dict.findEntry("dynamicFvMeshLibs");  // libraries: nothing to load
    const std::string type = dict.getOrDefault<std::string>("dynamicFvMesh", "staticFvMesh");
    // staticOversetFvMesh: an overset mesh that does not move (the stencil
    // is built once; the overset solver sets it up itself).
    if (type == "staticFvMesh") return nullptr;
    if (type == "staticOversetFvMesh") {
        // OpenFOAM ignores its motion solver entries too.
        std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& d) {
            for (const io::Entry* e : d.entries()) {
                e->markUsed();
                if (e->isDict()) markAll(e->dict());
            }
        };
        markAll(dict);
        return nullptr;
    }
    if (type == "dynamicMultiMotionSolverFvMesh") {
        // One motion solver per cellZone, applied in order to the zone's
        // points (a point in two zones takes the later solver's position).
        const io::Dictionary& mc = fv::coeffs(dict, type);
        for (const io::Entry* e : mc.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& sub = *mc.findDict(e->keyword());  // (marks it read)
            auto part = std::unique_ptr<MeshMotion>(new MeshMotion);
            part->parse(sub, mesh, extras);
            if (part->bodyMotion()) {
                io::refuse("dynamicMesh", sub.path() + ": " + part->solver_ +
                                              " in dynamicMultiMotionSolverFvMesh is not supported yet");
            }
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
    m->caseDir_ = caseDir;
    if (type == "dynamicOversetFvMesh") {
        m->overset_ = true;
        // A list of motion solvers (dynamicMotionSolverListFvMesh).
        const io::Dictionary* sl = dict.findDict("solvers");
        if (sl && !dict.found("motionSolver") && !dict.found("solver")) {
            dict.findDict(type + "Coeffs");
            m->parseList(*sl, mesh, extras);
            return m;
        }
        // dynamicFvMesh keeps the (optional) coefficient dictionary;
        // dynamicOversetFvMesh reads nothing from it, so an empty one is
        // used (entries in it stay unread and are reported).
        dict.findDict(type + "Coeffs");
    } else if (type == "interfaceTrackingFvMesh") {
        m->interfaceTracking_ = true;
    } else if (type == "dynamicMotionSolverTopoFvMesh") {
        // The motion as dynamicMotionSolverFvMesh's; the mesh modifiers are
        // read by the solver.
        m->topoChanger_ = true;
    } else if (type == "dynamicMotionSolverFvMesh" && io::foundationDialect() && dict.found("topoChanger")) {
        // OpenFOAM Foundation's mover with the refiner or meshToMesh
        // topology changer (io::readDynamicMeshDict keeps topoChanger): read
        // by the solver.
        std::string topo;
        dict.findDict("topoChanger")->readIfPresent("type", topo);
        io::markAllUsed(*dict.findEntry("topoChanger"));
        (topo == "meshToMesh" ? m->meshToMesh_ : m->refiner_) = true;
    } else if (type == "dynamicMotionSolverFvMeshAMI") {
        m->amiTopoChanger_ = true;
    } else if (type != "dynamicMotionSolverFvMesh") {
        io::refuse("dynamicMesh",
                   "constant/dynamicMeshDict: dynamicFvMesh " + type +
                       " is not supported yet (staticFvMesh, dynamicMotionSolverFvMesh, "
                       "dynamicMotionSolverTopoFvMesh, dynamicMotionSolverFvMeshAMI, dynamicMultiMotionSolverFvMesh, "
                       "interfaceTrackingFvMesh and, with the overset solvers, dynamicOversetFvMesh "
                       "are)");
    }
    m->parse(dict, mesh, extras);
    return m;
}

void MeshMotion::parse(const io::Dictionary& dict, const PolyMesh& mesh, const io::MeshExtras& extras) {
    dict.findEntry("motionSolverLibs");  // libraries: nothing to load
    std::string solver;
    if (!dict.readIfPresent("motionSolver", solver)) dict.readIfPresent("solver", solver);
    if (solver.empty()) throw std::runtime_error("constant/dynamicMeshDict: no motionSolver given");
    if (solver == "motionSolverList") {
        // OpenFOAM Foundation: the displacements of the listed solvers add up.
        const io::Dictionary* sl = dict.findDict("solvers");
        if (!sl) throw std::runtime_error(dict.path() + ": motionSolverList without a solvers dictionary");
        parseList(*sl, mesh, extras);
        return;
    }
    if (solver == "multiDisplacement") {
        // OpenFOAM v2412: the listed displacement solvers in turn, each on
        // the points and displacement the previous one left.
        const io::Dictionary* sl = dict.findDict("solvers");
        if (!sl) throw std::runtime_error(dict.path() + ": multiDisplacement without a solvers dictionary");
        std::string desc;
        for (const io::Entry* e : sl->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& sub = *sl->findDict(e->keyword());
            auto part = std::unique_ptr<MeshMotion>(new MeshMotion);
            part->caseDir_ = caseDir_;
            part->parse(sub, mesh, extras);
            const std::string& s = part->solver_;
            if (s != "displacementLaplacian" && s != "displacementPointSmoothing")
                io::refuse("dynamicMesh", sub.path() + ": motionSolver " + s +
                                              " in multiDisplacement is not supported yet (displacementLaplacian "
                                              "and displacementPointSmoothing are)");
            desc += (desc.empty() ? "" : ", ") + e->keyword();
            sequence_.emplace_back(e->keyword(), std::move(part));
        }
        if (sequence_.empty()) throw std::runtime_error(sl->path() + ": no motion solvers");
        coeffs_ = &dict;
        solver_ = solver;
        description_ = "multiDisplacement (" + desc + ")";
        return;
    }
    if (solver == "multiValveEngine" && io::foundationDialect()) {
        // OpenFOAM 13's mover (io::readDynamicMeshDict names it as a motion
        // solver); moved by solvers::newMultiValveEngineMotion.
        coeffs_ = &dict;
        solver_ = solver;
        description_ = "multiValveEngine";
        return;
    }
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
    if (solver == "displacementLaplacian" || solver == "velocityLaplacian" || solver == "displacementSBRStress" ||
        solver == "displacementLayeredMotion" || solver == "displacementPointSmoothing" || solver == "coded") {
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        const io::Dictionary& lc = sub ? *sub : dict;
        coeffs_ = &lc;
        solver_ = solver;
        description_ = solver;
        return;
    }
    if (solver == "multiSolidBodyMotionSolver") {
        // One solid-body motion per cellZone: the points of the zone's
        // cells move with the zone's function.
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        if (!sub) throw std::runtime_error("constant/dynamicMeshDict: no " + solver + "Coeffs");
        points0_ = mesh.points;
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
        for (label f = 0; f < mesh.nFaces(); ++f) {
            cellFaces[mesh.owner[f]].push_back(f);
            if (f < mesh.nInternalFaces()) cellFaces[mesh.neighbour[f]].push_back(f);
        }
        std::string desc;
        bool first = true;
        for (const std::string& zone : sub->keys()) {
            const io::Dictionary* zd = sub->findDict(zone);
            if (!zd) continue;
            const io::Zone* z = nullptr;
            for (const io::Zone& cz : extras.cellZones) {
                if (cz.name == zone) z = &cz;
            }
            if (!z) throw std::runtime_error(sub->path() + ": cannot find cellZone named " + zone);
            std::vector<char> pointIn(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (label ci : z->labels) {
                for (label f : cellFaces[ci]) {
                    const label* v = mesh.face(f);
                    for (label k = 0; k < mesh.faceSize(f); ++k) pointIn[static_cast<std::size_t>(v[k])] = 1;
                }
            }
            std::vector<label> pts;
            for (label p = 0; p < mesh.nPoints(); ++p) {
                if (pointIn[p]) pts.push_back(p);
            }
            const std::string fn = zd->get<std::string>("solidBodyMotionFunction");
            auto fun = SolidBodyMotionFunction::New(fn, *zd, caseDir_);
            desc += (first ? "" : ", ") + fn + " of " + std::to_string(pts.size()) + " points (cellZone " + zone + ")";
            if (first) {
                moving_ = std::move(pts);
                function_ = std::move(fun);
                first = false;
            } else {
                extraMoving_.push_back(std::move(pts));
                extraFunctions_.push_back(std::move(fun));
            }
        }
        if (first) throw std::runtime_error(sub->path() + ": no zone motions");
        description_ = "multiSolidBody " + desc;
        return;
    }
    if (solver == "sixDoFRigidBodyMotion" || solver == "rigidBodyMotion") {
        // The bodies and their mesh motion live in the solver (they need the fluid forces).
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        coeffs_ = sub ? sub : &dict;
        top_ = &dict;
        solver_ = solver;
        description_ = solver;
        return;
    }
    if (solver != "solidBody" && solver != "solidBodyDisplacementLaplacian") {
        io::refuse("dynamicMesh",
                   "constant/dynamicMeshDict: motionSolver " + solver +
                       " is not supported yet (solidBody, solidBodyDisplacementLaplacian, "
                       "multiSolidBodyMotionSolver, motionSolverList, velocityComponentLaplacian, velocityLaplacian, "
                       "displacementComponentLaplacian, displacementLaplacian, displacementSBRStress, "
                       "displacementLayeredMotion, displacementPointSmoothing, multiDisplacement, coded, "
                       "sixDoFRigidBodyMotion and "
                       "rigidBodyMotion are)");
    }
    // solidBodyDisplacementLaplacian: displacementLaplacian on top of the
    // solid-body motion (points = moved initial points + displacement).
    const io::Dictionary& c = fv::coeffs(dict, solver);

    points0_ = mesh.points;
    std::vector<char> cellIn(static_cast<std::size_t>(mesh.nCells), 0);
    std::string zone;
    if (c.readIfPresent("cellZone", zone)) {
        const io::Zone* z = nullptr;
        for (const io::Zone& cz : extras.cellZones) {
            if (cz.name == zone) z = &cz;
        }
        // OpenFOAM Foundation: `all` is every cell unless the mesh has a zone of that name.
        if (zone == "none" || (!z && zone == "all" && io::foundationDialect())) {
            std::fill(cellIn.begin(), cellIn.end(), 1);
        } else {
            if (!z) throw std::runtime_error(c.path() + "/cellZone: no cellZone " + zone + " in the mesh");
            for (label ci : z->labels) cellIn[static_cast<std::size_t>(ci)] = 1;
            cellZone_ = zone;
        }
    } else if (c.found("cellSet")) {
        if (caseDir_.empty()) io::refuse("dynamicMesh", c.path() + "/cellSet: select the moving cells with a cellZone");
        for (label ci : readCellSet(c.get<std::string>("cellSet"), c.path())) cellIn[static_cast<std::size_t>(ci)] = 1;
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
    function_ = SolidBodyMotionFunction::New(fn, c, caseDir_);
    description_ = "solidBody " + fn + " of " + std::to_string(moving_.size()) + " points" +
                   (zone.empty() || zone == "none" ? std::string() : " (cellZone " + zone + ")");
    if (solver != "solidBody") {
        solver_ = solver;
        coeffs_ = &c;
    }
    return;
}

std::vector<label> MeshMotion::readCellSet(const std::string& name, const std::string& where) const {
    namespace fs = std::filesystem;
    fs::path f = fs::path(caseDir_) / "constant" / "polyMesh" / "sets" / name;
    // Decomposed runs: the processor's own set (decomposePar decomposes
    // the sets; the case's set has undecomposed cell labels).
    if (parallel::nRanks() > 1) {
        f = fs::path(caseDir_) / ("processor" + std::to_string(parallel::myRank())) / "constant" / "polyMesh" / "sets" /
            name;
        if (!fs::exists(f))
            io::refuse("dynamicMesh", where + "/cellSet: decomposed run without " + f.string() +
                                          " (decompose the case with its sets, or select the cells with a cellZone)");
    }
    if (!fs::exists(f)) throw std::runtime_error(where + "/cellSet: cannot find " + f.string());
    return io::readSetLabels(f.string());
}

// The points of the cells a body motion in a list selects (cellSet or
// cellZone; every point without either).
std::vector<label> MeshMotion::selectedPoints(const io::Dictionary& c, const PolyMesh& mesh,
                                              const io::MeshExtras& extras) const {
    std::vector<char> cellIn(static_cast<std::size_t>(mesh.nCells), 0);
    std::string zone;
    if (c.readIfPresent("cellZone", zone) && zone != "none") {
        const io::Zone* z = nullptr;
        for (const io::Zone& cz : extras.cellZones)
            if (cz.name == zone) z = &cz;
        if (!z) throw std::runtime_error(c.path() + "/cellZone: no cellZone " + zone + " in the mesh");
        for (label ci : z->labels) cellIn[static_cast<std::size_t>(ci)] = 1;
    } else if (c.found("cellSet")) {
        for (label ci : readCellSet(c.get<std::string>("cellSet"), c.path())) cellIn[static_cast<std::size_t>(ci)] = 1;
    } else {
        std::fill(cellIn.begin(), cellIn.end(), 1);
    }
    std::vector<char> in(static_cast<std::size_t>(mesh.nPoints()), 0);
    for (label f = 0; f < mesh.nFaces(); ++f) {
        if (!cellIn[mesh.owner[f]] && !(f < mesh.nInternalFaces() && cellIn[mesh.neighbour[f]])) continue;
        const label* v = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k) in[static_cast<std::size_t>(v[k])] = 1;
    }
    std::vector<label> pts;
    for (label q = 0; q < mesh.nPoints(); ++q)
        if (in[q]) pts.push_back(q);
    return pts;
}

MeshMotion::MeshMotion() = default;

std::unique_ptr<MeshMotion> MeshMotion::Engine(const std::string& caseDir) {
    const std::string file = caseDir + "/constant/engineGeometry";
    if (!std::filesystem::exists(file)) throw std::runtime_error("cannot find " + file);
    io::ParseOptions po;
    po.caseDir = caseDir;
    auto m = std::unique_ptr<MeshMotion>(new MeshMotion);
    m->dict_ = std::make_unique<io::Dictionary>(io::readDictionary(file, po));
    io::notices().watch(*m->dict_, "constant/engineGeometry");
    m->solver_ = "engine";
    m->coeffs_ = m->dict_.get();
    m->top_ = m->dict_.get();
    m->description_ = "engine mesh (constant/engineGeometry)";
    return m;
}
MeshMotion::~MeshMotion() = default;

void MeshMotion::setPoints0(const std::vector<Vec3>& points0) {
    // A list keeps its initial points in its parts.
    if (!points0_.empty() || parts_.empty()) points0_ = points0;
    for (auto& part : parts_) part->setPoints0(points0);
}

std::vector<Vec3> MeshMotion::points(double t) const {
    std::vector<Vec3> p = points0_;
    const RigidTransform r = function_->transformation(t);
    for (label i : moving_) p[static_cast<std::size_t>(i)] = r.apply(points0_[static_cast<std::size_t>(i)]);
    for (std::size_t z = 0; z < extraMoving_.size(); ++z) {
        const RigidTransform rz = extraFunctions_[z]->transformation(t);
        for (label i : extraMoving_[z])
            p[static_cast<std::size_t>(i)] = rz.apply(points0_[static_cast<std::size_t>(i)]);
    }
    return p;
}

}  // namespace vela::fv
