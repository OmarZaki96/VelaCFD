// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's multiValveEngine mesh mover (constant/dynamicMeshDict
// `mover { type multiValveEngine; piston {...} valves {...} }`), in the
// engine user time (controlDict `userTime { type engine; ... }`, crank-angle
// degrees). Each moving object (the piston, then each valve) adds a
// translation along its axis to the points:
//   displacement = motion(theta - dTheta) - motion(theta),
// scaled per point by a factor from 1 at the object to 0 at the static
// patches. The factor comes from two point-edge wave distances (to the
// object's patches and moving zones, and to the static patches and frozen
// zones):
//   both within their frozen layers: both layer thicknesses become 0 (for
//     this and all later points, as OpenFOAM's loop does);
//   within the static layer: 0; within the moving layer: 1; at or past
//     maxMotionDistance from the object: 0;
//   else 1 - d1/(d1 + d2 + rootVSmall), d1 = dMoving - movingLayer,
//     d2 = min(maxMotionDistance - dMoving, dStatic - staticLayer);
// optionally blended with a cosine profile (cosineScale c):
//   c*clamp(0.5 - 0.5 cos(pi s), 0, 1) + (1 - c)*s.
// The factor is kept until the object has travelled more than
// travelInterval since it was made (piston: its position; valve: its lift,
// at least minLift). A valve moves only while its lift is at least minLift.
// Static patches: those not of a constraint type, not sliding and not the
// object's. Displacements below small are not applied (per object and per
// point).
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

#include "body_motion_detail.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/engine_motion.hpp"

namespace vela::solvers {

namespace {

// OpenFOAM 13's double constants: small = epsilon, great = 1/small,
// vSmall = the smallest normal double.
constexpr double kSmall13 = std::numeric_limits<double>::epsilon();
constexpr double kGreat13 = 1.0 / kSmall13;
constexpr double kVSmall13 = std::numeric_limits<double>::min();
const double kRootVSmall13 = std::sqrt(kVSmall13);
constexpr double kPi = 3.14159265358979323846;

// Whether `name` is selected by an OpenFOAM wordRe list entry (a regular
// expression when it has one's characters).
bool nameMatches(const std::string& pattern, const std::string& name) {
    if (pattern == name) return true;
    if (pattern.find_first_of(".*+?[]()|^$\\{}") == std::string::npos) return false;
    try {
        return std::regex_match(name, std::regex(pattern));
    } catch (const std::regex_error&) {
        return false;
    }
}

std::vector<std::string> wordList(const io::Dictionary& d, const std::string& key) {
    return d.found(key) ? d.get<std::vector<std::string>>(key) : std::vector<std::string>{};
}

std::vector<char> patchSet(const PolyMesh& mesh, const std::vector<std::string>& names) {
    std::vector<char> in(mesh.patches.size(), 0);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (const std::string& n : names)
            if (nameMatches(n, mesh.patches[p].name)) in[p] = 1;
    return in;
}

// The labels of the point zones selected by `names` (zone order), in the
// order of their point lists.
std::vector<label> zonePoints(const io::MeshExtras& extras, const std::vector<std::string>& names) {
    std::vector<label> pts;
    for (const io::Zone& z : extras.pointZones) {
        bool sel = false;
        for (const std::string& n : names) sel = sel || nameMatches(n, z.name);
        if (sel) pts.insert(pts.end(), z.labels.begin(), z.labels.end());
    }
    return pts;
}

// OpenFOAM's crankConnectingRodMotion Function1: the piston's distance
// below top dead centre at crank angle theta (degrees).
struct CrankConRod {
    double L = 0, S = 0;
    double value(double theta) const {
        const double a = theta * kPi / 180.0;
        return (L + S / 2) - (S * std::cos(a) / 2 + std::sqrt(L * L - (S * std::sin(a) / 2) * (S * std::sin(a) / 2)));
    }
};

// A decomposed run: the undecomposed mesh (topology, zones) and this
// processor's points in it; the distance waves run on it as in a serial run,
// with the points the processors hold.
struct GlobalMesh {
    PolyMesh mesh;
    io::MeshExtras extras;
    std::vector<label> pointAddr;
    // The current points of the undecomposed mesh, gathered from all.
    std::vector<Vec3> gather(const std::vector<Vec3>& X) const {
        std::vector<scalar> mine;
        mine.reserve(4 * X.size());
        for (std::size_t i = 0; i < X.size(); ++i)
            mine.insert(mine.end(), {scalar(pointAddr[i]), X[i].x, X[i].y, X[i].z});
        const std::vector<scalar> all = parallel::allGatherv(mine);
        std::vector<Vec3> g = mesh.points;
        for (std::size_t k = 0; k + 3 < all.size(); k += 4)
            g[static_cast<std::size_t>(all[k])] = Vec3{all[k + 1], all[k + 2], all[k + 3]};
        return g;
    }
};

class MovingObject {
public:
    MovingObject(const std::string& name, const io::Dictionary& d, const PolyMesh& mesh, const io::MeshExtras& extras,
                 const std::vector<char>& sliding, const std::vector<std::string>& globalFrozen)
        : name_(name) {
        of14_ = io::foundationBannerVersion(io::notices().caseDir().empty() ? "." : io::notices().caseDir()) >= 14;
        axis_ = d.get<Vec3>("axis");
        const io::Dictionary* md = d.findDict("motion");
        std::string mtype;
        if (md && md->readIfPresent("type", mtype) && mtype == "crankConnectingRodMotion") {
            crank_ = std::make_unique<CrankConRod>();
            crank_->L = md->get<double>("conRodLength");
            crank_->S = md->get<double>("stroke");
        } else {
            motion_ = fv::Function1<scalar>::New("motion", d);
        }
        const auto names = d.get<std::vector<std::string>>("patches");
        own_ = patchSet(mesh, names);
        if (std::find(own_.begin(), own_.end(), 1) == own_.end())
            throw std::runtime_error(d.path() + "/patches: Empty patchSet");
        maxMotionDistance_ = d.getOrDefault<double>("maxMotionDistance", kGreat13);
        movingLayer_ = d.getOrDefault<double>("movingFrozenLayerThickness", 0.0);
        staticLayer_ = d.getOrDefault<double>("staticFrozenLayerThickness", 0.0);
        cosineScale_ = d.getOrDefault<double>("cosineScale", 0.0);
        travelInterval_ = d.getOrDefault<double>("travelInterval", kGreat13);
        movingZonePoints_ = zonePoints(extras, wordList(d, "movingZones"));
        std::vector<std::string> frozen = wordList(d, "frozenZones");
        frozen.insert(frozen.end(), globalFrozen.begin(), globalFrozen.end());
        staticZonePoints_ = zonePoints(extras, frozen);
        // (An OpenFOAM 13 non-conformal couple's original patch run as a
        // cyclicAMI stand-in keeps its written, non-constraint type here.)
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const bool asAMI = p < extras.patches.size() && extras.patches[p].nonConformalAsAMI;
            static_.push_back((asAMI || !io::isConstraintPatchType(mesh.patches[p].type)) && !sliding[p] && !own_[p]);
        }
    }
    virtual ~MovingObject() = default;

    double motion(double theta) const { return crank_ ? crank_->value(theta) : motion_->value(theta); }
    const std::string& name() const { return name_; }

protected:
    // The points of a patch set (patch order, each patch's points as its
    // faces first use them), then the zone points.
    static std::vector<label> setPoints(const PolyMesh& mesh, const std::vector<char>& set,
                                        const std::vector<label>& zone) {
        std::vector<label> pts;
        std::vector<char> seen(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            if (!set[p]) continue;
            const Patch& pp = mesh.patches[p];
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    if (seen[v[k]]) continue;
                    seen[v[k]] = 1;
                    pts.push_back(v[k]);
                }
            }
        }
        pts.insert(pts.end(), zone.begin(), zone.end());
        return pts;
    }
    // Distances (OpenFOAM pointDist) from the points to the points of a
    // patch set and its zone points (set to 0 afterwards). OpenFOAM 14 ends
    // the wave at the other set's points (the moving object's for the static
    // distance and the other way round): they block it and get the maximum.
    std::vector<scalar> pointDist(const PolyMesh& mesh, const std::vector<char>& set, const std::vector<label>& zone,
                                  const std::vector<char>& endSet, const std::vector<label>& endZone,
                                  const std::vector<Vec3>& X) const {
        const std::vector<label> seeds = setPoints(mesh, set, zone);
        const std::vector<label> ends = of14_ ? setPoints(mesh, endSet, endZone) : std::vector<label>{};
        std::vector<scalar> d =
            pointEdgeWaveDistance(mesh, seeds, X, maxMotionDistance_, static_cast<scalar>(maxMotionDistance_), ends);
        for (label q : zone) d[static_cast<std::size_t>(q)] = 0;
        return d;
    }

    void calcScale(const std::vector<scalar>& dMovingField, const std::vector<scalar>& dStaticField) {
        double dMoving = movingLayer_, dStatic = staticLayer_;
        const double dMax = maxMotionDistance_;
        scale_.assign(dMovingField.size(), 0.0);
        for (std::size_t i = 0; i < scale_.size(); ++i) {
            const double pm = dMovingField[i], ps = dStaticField[i];
            if (pm - dMoving <= 0 && ps - dStatic <= 0) {
                dMoving = 0;
                dStatic = 0;
            }
            if (ps - dStatic <= 0) {
                scale_[i] = 0;
            } else if (pm - dMoving <= 0) {
                scale_[i] = 1;
            } else if (dMax - pm <= 0) {
                scale_[i] = 0;
            } else {
                const double d1 = pm - dMoving;
                const double d2 = std::min(dMax - pm, ps - dStatic);
                scale_[i] = 1 - d1 / (d1 + d2 + kRootVSmall13);
            }
        }
        if (cosineScale_ > 0) {
            for (double& s : scale_)
                s = cosineScale_ * std::min(std::max(0.5 - 0.5 * std::cos(s * kPi), 0.0), 1.0) + (1 - cosineScale_) * s;
        }
    }

    void updateScale(const PolyMesh& mesh, const std::vector<Vec3>& X, double position) {
        if (executionCount_ == 0 || std::abs(position - position0_) > travelInterval_) {
            std::vector<scalar> dMoving(X.size()), dStatic(X.size());
            if (global_) {
                // The distances of the undecomposed mesh's points, then the
                // scale of this processor's points in its own order.
                const std::vector<Vec3> gX = global_->gather(X);
                const std::vector<scalar> gm =
                    pointDist(global_->mesh, own_, movingZonePoints_, static_, staticZonePoints_, gX);
                const std::vector<scalar> gs =
                    pointDist(global_->mesh, static_, staticZonePoints_, own_, movingZonePoints_, gX);
                for (std::size_t i = 0; i < X.size(); ++i) {
                    dMoving[i] = gm[static_cast<std::size_t>(global_->pointAddr[i])];
                    dStatic[i] = gs[static_cast<std::size_t>(global_->pointAddr[i])];
                }
            } else {
                dMoving = pointDist(mesh, own_, movingZonePoints_, static_, staticZonePoints_, X);
                dStatic = pointDist(mesh, static_, staticZonePoints_, own_, movingZonePoints_, X);
            }
            // The piston's clearance: the smallest distance from it to a
            // point of the static patches.
            clearance_ = kGreat13;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                if (!static_[p]) continue;
                const Patch& pp = mesh.patches[p];
                for (label f = pp.start; f < pp.start + pp.size; ++f) {
                    const label* v = mesh.face(f);
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        clearance_ = std::min(clearance_, double(dMoving[static_cast<std::size_t>(v[k])]));
                }
            }
            if (global_) clearance_ = double(parallel::min(scalar(clearance_)));
            calcScale(dMoving, dStatic);
            position0_ = position;
        }
    }

public:
    void setGlobal(const GlobalMesh* g) { global_ = g; }

protected:
    const GlobalMesh* global_ = nullptr;

    void transformPoints(std::vector<Vec3>& newPoints, double displacement) {
        const Vec3 t = axis_ * static_cast<scalar>(displacement);
        if (std::sqrt(double(t.x) * t.x + double(t.y) * t.y + double(t.z) * t.z) < kSmall13) {
            ++executionCount_;
            return;
        }
        for (std::size_t i = 0; i < newPoints.size(); ++i) {
            const Vec3 v = t * static_cast<scalar>(scale_[i]);
            if (std::sqrt(double(v.x) * v.x + double(v.y) * v.y + double(v.z) * v.z) > kSmall13) newPoints[i] += v;
        }
        ++executionCount_;
    }

    std::string name_;
    Vec3 axis_{0, 0, 1};
    std::unique_ptr<fv::Function1<scalar>> motion_;
    std::unique_ptr<CrankConRod> crank_;
    std::vector<char> own_, static_;
    std::vector<label> movingZonePoints_, staticZonePoints_;
    double maxMotionDistance_ = kGreat13, movingLayer_ = 0, staticLayer_ = 0, cosineScale_ = 0;
    double travelInterval_ = kGreat13;
    bool of14_ = false;  // an OpenFOAM 14 case: the distance waves have end points
    std::vector<double> scale_;
    long executionCount_ = 0;
    double position0_ = -kGreat13;
    double clearance_ = 0;
};

class Piston : public MovingObject {
public:
    using MovingObject::MovingObject;
    // OpenFOAM 13 pistonObject: position below TDC, displacement over the
    // step (old minus new position), speed (per second) and clearance
    // (the last distance estimate, less the displacement since, while the
    // piston is within travelInterval of where it was taken).
    void state(double theta, double dTheta, double deltaT, MultiValveEngineState& st) const {
        st.position = motion(theta);
        st.displacement = motion(theta - dTheta) - st.position;
        st.speed = st.displacement / (deltaT + kVSmall13);
        st.clearance = std::abs(st.position - position0_) > travelInterval_ ? clearance_ : clearance_ - st.displacement;
    }
    void updatePoints(const PolyMesh& mesh, std::vector<Vec3>& newPoints, double theta, double dTheta) {
        updateScale(mesh, mesh.points, motion(theta));
        transformPoints(newPoints, motion(theta - dTheta) - motion(theta));
    }
};

class Valve : public MovingObject {
public:
    Valve(const std::string& name, const io::Dictionary& d, const PolyMesh& mesh, const io::MeshExtras& extras,
          const std::vector<char>& sliding, const std::vector<std::string>& globalFrozen)
        : MovingObject(name, d, mesh, extras, sliding, globalFrozen), minLift_(d.get<double>("minLift")) {}
    // OpenFOAM 13 valveObject: lift (0 when closed, below minLift), speed
    // from the lifts clipped at minLift, displacement of the raw lifts.
    EngineValveState state(double theta, double dTheta, double deltaT) const {
        EngineValveState v;
        v.name = name();
        const double lift = std::max(motion(theta), minLift_);
        v.lift = motion(theta) >= minLift_ ? lift : 0.0;
        v.speed = -(lift - std::max(motion(theta - dTheta), minLift_)) / (deltaT + kVSmall13);
        v.displacement = motion(theta - dTheta) - motion(theta);
        return v;
    }
    void updatePoints(const PolyMesh& mesh, std::vector<Vec3>& newPoints, double theta, double dTheta) {
        if (!(motion(theta) >= minLift_)) return;
        updateScale(mesh, mesh.points, std::max(motion(theta), minLift_));
        transformPoints(newPoints, motion(theta - dTheta) - motion(theta));
    }

private:
    double minLift_ = 0;
};

class MultiValveEngineMotion : public LaplacianMotion {
public:
    MultiValveEngineMotion(const PolyMesh& mesh, const io::Dictionary& d, const io::MeshExtras& extras,
                           double userScale)
        : userScale_(userScale) {
        if (parallel::active()) {
            const std::string root = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
            const std::string gdir = root + "/constant/polyMesh";
            const std::string ldir = root + "/processor" + std::to_string(parallel::myRank()) + "/constant/polyMesh";
            if (!io::fileExists(gdir + "/faces") || !io::fileExists(ldir + "/pointProcAddressing"))
                io::refuse("dynamicMesh", "the multiValveEngine mover in a decomposed run needs the undecomposed " +
                                              gdir + " and " + ldir + "/pointProcAddressing (written by decomposePar)");
            global_ = std::make_unique<GlobalMesh>();
            {
                struct Scope {
                    Scope() { io::setNonConformalAsAMI(false); }
                    ~Scope() { io::setNonConformalAsAMI(true); }
                } scope;
                global_->mesh = io::readPolyMesh(gdir, &global_->extras, false);
            }
            global_->pointAddr = io::readSetLabels(ldir + "/pointProcAddressing");
            if (global_->pointAddr.size() != static_cast<std::size_t>(mesh.nPoints()))
                throw std::runtime_error(ldir + "/pointProcAddressing: not one label per point");
        }
        const PolyMesh& om = global_ ? global_->mesh : mesh;
        const io::MeshExtras& oe = global_ ? global_->extras : extras;
        build(om, oe, d);
        if (global_) {
            piston_->setGlobal(global_.get());
            for (auto& v : valves_) v->setGlobal(global_.get());
        }
    }

    void build(const PolyMesh& mesh, const io::MeshExtras& extras, const io::Dictionary& d) {
        const std::vector<char> sliding = patchSet(mesh, d.get<std::vector<std::string>>("slidingPatches"));
        d.get<std::vector<std::string>>("linerPatches");  // diagnostics only in OpenFOAM
        const auto frozen = wordList(d, "frozenZones");
        const io::Dictionary* pd = d.findDict("piston");
        if (!pd) throw std::runtime_error(d.path() + ": no piston dictionary");
        piston_ = std::make_unique<Piston>("piston", *pd, mesh, extras, sliding, frozen);
        if (const io::Dictionary* vd = d.findDict("valves")) {
            for (const io::Entry* e : vd->entries())
                if (e->isDict())
                    valves_.push_back(std::make_unique<Valve>(e->keyword(), *vd->findDict(e->keyword()), mesh, extras,
                                                              sliding, frozen));
        }
    }

    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes&, bool,
                                const MotionSolveServices&) override {
        // OpenFOAM Time::userTimeValue and userDeltaTValue.
        const double theta = t * userScale_;
        const double dTheta = deltaT * userScale_;  // userDeltaTValue
        std::vector<Vec3> p = mesh.points;
        piston_->updatePoints(mesh, p, theta, dTheta);
        for (auto& v : valves_) v->updatePoints(mesh, p, theta, dTheta);
        return p;
    }

    bool engineState(double t, double deltaT, MultiValveEngineState& st) const override {
        const double theta = t * userScale_;
        const double dTheta = deltaT * userScale_;  // userDeltaTValue
        piston_->state(theta, dTheta, deltaT, st);
        st.valves.clear();
        for (const auto& v : valves_) st.valves.push_back(v->state(theta, dTheta, deltaT));
        return true;
    }

    std::vector<io::FieldData> writeData() const override { return {}; }
    std::string description() const override {
        std::string s = "multiValveEngine (piston";
        for (const auto& v : valves_) s += ", valve " + v->name();
        return s + ")";
    }

private:
    double userScale_ = 1;
    std::unique_ptr<GlobalMesh> global_;
    std::unique_ptr<Piston> piston_;
    std::vector<std::unique_ptr<Valve>> valves_;
};

}  // namespace

std::unique_ptr<LaplacianMotion> newMultiValveEngineMotion(const PolyMesh& mesh, const fv::MeshMotion& motion,
                                                           const io::MeshExtras& extras, double userScale) {
    return std::make_unique<MultiValveEngineMotion>(mesh, motion.coeffs(), extras, userScale);
}

}  // namespace vela::solvers
