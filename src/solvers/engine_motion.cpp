// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The engine mesh of OpenFOAM v1912's engine solvers (coldEngineFoam,
// XiEngineFoam): constant/engineGeometry selects the engine time
// (engineType: the piston position as a function of the engine time) and the
// mesh motion (engineMesh). layered: each step the piston moves by
// deltaZ = position(theta - deltaTheta) - position(theta); points below the
// piston plus its static layers move with it, points between there and the
// deck (cylinder head) are stretched linearly, the others stay.
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "vela/fv/function1.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/engine_motion.hpp"

namespace vela::solvers {

namespace {

class EngineMotionImpl : public EngineMotion {
public:
    EngineMotionImpl(const PolyMesh& mesh, const io::Dictionary& dict) {
        meshType_ = dict.get<std::string>("engineMesh");
        // engineMesh static has no mesh flux, and v1912 coldEngineFoam aborts
        // on it ("mesh flux field does not exist").
        if (meshType_ != "layered")
            io::refuse("engineMesh " + meshType_, "engineMesh " + meshType_ + " (only layered is supported)");
        engineType_ = dict.get<std::string>("engineType");
        if (engineType_ == "freePiston") {
            position_ = fv::Function1<scalar>::New("pistonPositionTime", dict);
        } else {
            io::refuse("engineType " + engineType_,
                       "engineType " + engineType_ + " (only freePiston is supported; crankConRod needs crank-angle user time)");
        }
        if (meshType_ == "layered" && dict.findEntry("pistonLayers")) pistonLayers_ = dict.get<scalar>("pistonLayers");
        // engineMesh: the piston, liner and cylinderHead patches.
        label piston = -1, liner = -1, head = -1;
        for (label i = 0; i < static_cast<label>(mesh.patches.size()); ++i) {
            const std::string& n = mesh.patches[i].name;
            if (n == "piston") piston = i;
            if (n == "liner") liner = i;
            if (n == "cylinderHead") head = i;
        }
        if (parallel::max(piston) < 0) throw std::runtime_error("engineMesh: cannot find piston patch");
        if (parallel::max(liner) < 0) throw std::runtime_error("engineMesh: cannot find liner patch");
        if (parallel::max(head) < 0) throw std::runtime_error("engineMesh: cannot find cylinderHead patch");
        const auto zRange = [&](label pi, bool wantMax) {
            scalar v = wantMax ? -kGreat : kGreat;
            if (pi < 0) return v;
            const Patch& p = mesh.patches[pi];
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* fv = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const scalar z = mesh.points[fv[k]].z;
                    v = wantMax ? std::max(v, z) : std::min(v, z);
                }
            }
            return v;
        };
        pistonPosition_ = parallel::max(zRange(piston, true));
        deckHeight_ = parallel::min(zRange(head, false));
    }

    // engineTime::pistonPosition(theta).
    scalar position(double theta) const { return position_->value(theta); }

    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes&, bool,
                                const MotionSolveServices&) override {
        // freePiston: theta = time, deltaTheta = deltaT.
        const double theta = t, dTheta = deltaT;
        deltaZ_ = position(theta - dTheta) - position(theta);
        std::vector<Vec3> p = mesh.points;
        if (meshType_ == "layered") {
            const scalar pistonPlusLayers = pistonPosition_ + pistonLayers_;
            for (Vec3& q : p) {
                if (q.z < pistonPlusLayers) {
                    q.z += deltaZ_;
                } else if (q.z < deckHeight_) {
                    q.z += deltaZ_ * (deckHeight_ - q.z) / (deckHeight_ - pistonPlusLayers);
                }
            }
            pistonPosition_ += deltaZ_;
        }
        pistonSpeed_ = deltaZ_ / static_cast<scalar>(deltaT);
        return p;
    }

    std::vector<io::FieldData> writeData() const override { return {}; }
    std::string description() const override {
        return "engine mesh " + meshType_ + ", engine type " + engineType_;
    }

    scalar deltaZ() const override { return deltaZ_; }
    scalar clearance() const override { return deckHeight_ - pistonPosition_; }
    scalar pistonSpeed() const override { return pistonSpeed_; }
    bool layered() const override { return meshType_ == "layered"; }

private:
    static constexpr scalar kGreat = std::numeric_limits<scalar>::max() / 4;
    std::string meshType_, engineType_;
    std::unique_ptr<fv::Function1<scalar>> position_;
    scalar pistonLayers_ = 0, pistonPosition_ = 0, deckHeight_ = 0;
    scalar deltaZ_ = 0, pistonSpeed_ = 0;
};

}  // namespace

std::unique_ptr<EngineMotion> EngineMotion::New(const PolyMesh& mesh, const fv::MeshMotion& motion) {
    return std::make_unique<EngineMotionImpl>(mesh, motion.coeffs());
}

}  // namespace vela::solvers
