// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/mesh_motion.hpp"

#include <cmath>
#include <filesystem>
#include <stdexcept>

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

}  // namespace

std::unique_ptr<SolidBodyMotionFunction> SolidBodyMotionFunction::New(const std::string& type,
                                                                      const io::Dictionary& dict) {
    const io::Dictionary& c = coeffs(dict, type);
    if (type == "rotatingMotion") return std::make_unique<RotatingMotion>(c);
    if (type == "linearMotion") return std::make_unique<LinearMotion>(c);
    if (type == "oscillatingLinearMotion") return std::make_unique<OscillatingLinearMotion>(c);
    io::refuse("dynamicMesh", dict.path() + "/solidBodyMotionFunction: " + type +
                                  " is not supported yet (rotatingMotion, linearMotion and oscillatingLinearMotion "
                                  "are)");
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
    io::notices().watch(dict, "constant/dynamicMeshDict");
    const std::string type = dict.getOrDefault<std::string>("dynamicFvMesh", "staticFvMesh");
    if (type == "staticFvMesh") return nullptr;
    if (type != "dynamicMotionSolverFvMesh") {
        io::refuse("dynamicMesh", "constant/dynamicMeshDict: dynamicFvMesh " + type +
                                      " is not supported yet (staticFvMesh and dynamicMotionSolverFvMesh are)");
    }
    dict.findEntry("motionSolverLibs");  // libraries: nothing to load
    std::string solver;
    if (!dict.readIfPresent("motionSolver", solver)) dict.readIfPresent("solver", solver);
    if (solver.empty()) throw std::runtime_error("constant/dynamicMeshDict: no motionSolver given");
    if (solver == "velocityComponentLaplacian") {
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        const io::Dictionary& lc = sub ? *sub : dict;
        const std::string cmpt = lc.get<std::string>("component");
        if (cmpt != "x" && cmpt != "y" && cmpt != "z") {
            throw std::runtime_error(lc.path() + "/component: " + cmpt + " (x, y or z)");
        }
        m->component_ = cmpt == "x" ? 0 : cmpt == "y" ? 1 : 2;
        m->coeffs_ = &lc;
        lc.findEntry("diffusivity");
        m->solver_ = solver;
        m->description_ = solver;
        return m;
    }
    if (solver == "displacementLaplacian") {
        const io::Dictionary* sub = dict.findDict(solver + "Coeffs");
        const io::Dictionary& lc = sub ? *sub : dict;
        m->coeffs_ = &lc;
        m->solver_ = solver;
        m->description_ = solver;
        return m;
    }
    if (solver != "solidBody") {
        io::refuse("dynamicMesh", "constant/dynamicMeshDict: motionSolver " + solver +
                                      " is not supported yet (solidBody, velocityComponentLaplacian and "
                                      "displacementLaplacian are)");
    }
    const io::Dictionary& c = fv::coeffs(dict, kSolidBody);

    m->points0_ = mesh.points;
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
        if (pointIn[p]) m->moving_.push_back(p);
    }
    const std::string fn = c.get<std::string>("solidBodyMotionFunction");
    m->function_ = SolidBodyMotionFunction::New(fn, c);
    m->description_ = "solidBody " + fn + " of " + std::to_string(m->moving_.size()) + " points" +
                      (zone == "none" ? std::string() : " (cellZone " + zone + ")");
    return m;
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
