// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Rigid bodies moved by the flow (constant/dynamicMeshDict motionSolver
// sixDoFRigidBodyMotion or rigidBodyMotion): the bodies move under the fluid
// force and moment on their patches, and the mesh points follow them.

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::solvers {

class BodyMotion {
public:
    virtual ~BodyMotion() = default;

    // solver: sixDoFRigidBodyMotion or rigidBodyMotion; dict: the whole
    // dynamicMeshDict; coeffs: the solver's coefficients; mesh: the mesh at
    // the start time; points0: the initial points (constant/polyMesh);
    // gravity: constant/g when the coefficients give none (nullptr: none).
    static std::unique_ptr<BodyMotion> New(const std::string& solver, const io::Dictionary& dict,
                                           const io::Dictionary& coeffs, const PolyMesh& mesh,
                                           const std::vector<Vec3>& points0, const io::Case& c,
                                           const std::string& startTime, const Vec3* gravity);

    // The patches the fluid force acts on.
    virtual const std::vector<std::string>& patches() const = 0;
    // "rhoInf" (incompressible: rhoInf scales the kinematic pressure and
    // viscous stress) or the density field's name.
    virtual const std::string& rhoName() const = 0;
    virtual double rhoInf() const = 0;
    // The point the fluid moment passed to newPoints is taken about.
    virtual Vec3 momentPoint() const = 0;
    // Advances the body over a step deltaT (the previous step deltaT0) under
    // the fluid force and moment (global, moment about momentPoint()) and
    // returns the new points. Later calls in the same step (firstIter
    // false, moveMeshOuterCorrectors) solve the step again from its start.
    virtual std::vector<Vec3> newPoints(double deltaT, double deltaT0, const Vec3& fluidForce, const Vec3& fluidMoment,
                                        bool firstIter) = 0;
    // Bodies the fluid acts on separately (rigidBodyMotion with several
    // bodies on patches): their number, each one's patches and the point
    // its moment is taken about, and the step under each one's force and
    // moment. One body by default: the calls above.
    // The time of the step being solved (exprValue point conditions).
    virtual void setTime(double /*t*/) {}
    virtual std::size_t nForceBodies() const { return 1; }
    virtual std::vector<std::string> forcePatches(std::size_t) const { return patches(); }
    virtual Vec3 forceMomentPoint(std::size_t) const { return momentPoint(); }
    virtual std::vector<Vec3> newPointsBodies(double deltaT, double deltaT0, const std::vector<Vec3>& fluidForce,
                                              const std::vector<Vec3>& fluidMoment, bool firstIter) {
        return newPoints(deltaT, deltaT0, fluidForce.at(0), fluidMoment.at(0), firstIter);
    }
    // pointDisplacement (points - points0) for writing.
    virtual io::FieldData writeData() const = 0;
    // A topology change (an OpenFOAM Foundation mover with the refiner):
    // the body state the rebuilt solver's motion continues from, and the
    // initial points of the new mesh as OpenFOAM's topoChange makes them
    // (pointMap: new point -> old point, -1 for a new point) with the
    // points' motion weights (oldWeights empty: this motion's own; a kept
    // point keeps its weight, OpenFOAM's mapped weight field); false when
    // this motion cannot follow a topology change. setWeights gives the
    // rebuilt motion those weights.
    virtual std::vector<double> state() const { return {}; }
    virtual void setState(const std::vector<double>& /*s*/) {}
    virtual bool topoChangePoints0(const PolyMesh& /*newMesh*/, const std::vector<label>& /*pointMap*/,
                                   const std::vector<Vec3>& /*oldPoints0*/, const std::vector<double>& /*oldWeights*/,
                                   std::vector<Vec3>& /*newPoints0*/, std::vector<double>& /*newWeights*/) const {
        return false;
    }
    virtual void setWeights(const std::vector<double>& /*w*/) {}
    // The motion weight of every point (one moving body), else empty.
    virtual std::vector<double> pointWeights() const { return {}; }
    // The displacement a point of zero weight keeps (OpenFOAM leaves its
    // pointDisplacement as mapped: a new point takes its master's).
    virtual void setHeldDisplacement(const std::vector<Vec3>& /*d*/) {}
    // Writes the body state to <timeDir>/uniform.
    virtual void writeState(const std::string& timeDir, const std::string& location) const = 0;
    virtual std::string description() const = 0;
    // sixDoFRigidBodyMotion's CofGvelocity: the name under which the body
    // publishes its velocity for other motion solvers (drivenLinearMotion),
    // empty when it publishes none.
    virtual const std::string& velocityName() const {
        static const std::string none;
        return none;
    }
    virtual Vec3 velocity() const { return Vec3{}; }
    // v2412 sixDoFRigidBodyMotion's cOfGdisplacement: the name of the
    // displacement (sum of the centre of rotation's moves) the body adds
    // to for a drivenLinearMotion, empty when it keeps none.
    virtual const std::string& displacementName() const {
        static const std::string none;
        return none;
    }
    // The point whose moves add up to that displacement (sixDoF: the
    // centre of rotation; rigidBody: the bodyIdCofG body's frame origin).
    virtual bool displacementPoint(Vec3& /*out*/) const { return false; }

    // The state OpenFOAM's sixDoFRigidBodyState function object reports
    // (sixDoFRigidBodyMotion only; false for other motions): centre of
    // rotation, centre of mass, orientation (row-major), velocity and
    // angular velocity (global).
    struct SixDoFState {
        std::array<double, 3> centreOfRotation{}, centreOfMass{}, velocity{}, omega{};
        std::array<double, 9> orientation{};
    };
    virtual bool sixDoFState(SixDoFState& /*out*/) const { return false; }
    // rigidBodyMotion: the current origin of the named body's frame
    // (OpenFOAM's rigidBodyMotion::X0(body).r()); false for other motions or
    // an unknown body.
    virtual bool bodyOrigin(const std::string& /*body*/, Vec3& /*out*/) const { return false; }
    // rigidBodyMotion: the state OpenFOAM 13's rigidBodyState function
    // object reports for each moving body, in body order: the origin of the
    // body frame, the rotation E from global to body axes (row-major,
    // OpenFOAM's X0(body).E()), and the angular velocity and the velocity of
    // the origin in global axes (OpenFOAM's v(body, Zero)). False for other
    // motions.
    struct BodyState {
        std::string name;
        std::array<double, 3> origin{}, omega{}, velocity{};
        std::array<double, 9> E{};
    };
    virtual bool bodyStates(std::vector<BodyState>& /*out*/) const { return false; }
};

}  // namespace vela::solvers
