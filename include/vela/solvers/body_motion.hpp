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
    // pointDisplacement (points - points0) for writing.
    virtual io::FieldData writeData() const = 0;
    // Writes the body state to <timeDir>/uniform.
    virtual void writeState(const std::string& timeDir, const std::string& location) const = 0;
    virtual std::string description() const = 0;

    // The state OpenFOAM's sixDoFRigidBodyState function object reports
    // (sixDoFRigidBodyMotion only; false for other motions): centre of
    // rotation, centre of mass, orientation (row-major), velocity and
    // angular velocity (global).
    struct SixDoFState {
        std::array<double, 3> centreOfRotation{}, centreOfMass{}, velocity{}, omega{};
        std::array<double, 9> orientation{};
    };
    virtual bool sixDoFState(SixDoFState& /*out*/) const { return false; }
};

}  // namespace vela::solvers
