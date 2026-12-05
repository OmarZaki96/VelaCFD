// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Six-degree-of-freedom rigid-body mesh motion (constant/dynamicMeshDict
// `motionSolver sixDoFRigidBodyMotion;`, OpenFOAM's sixDoFRigidBodyMotion):
// a rigid body bounded by the listed patches moves under the fluid force and
// moment on those patches, its weight and the restraints (springs, dampers),
// limited by the constraints (line, plane, point, axis, orientation), with
// the Newmark, symplectic or CrankNicolson integrator. The mesh points follow
// the body with a weight that is 1 within innerDistance of the patches and
// falls to 0 at outerDistance (a cosine of the distance to the nearest patch
// point): points = c0 + s (c - c0) + slerp(1, q, s) (p0 - c0), with c the
// centre of rotation (c0 initially) and q the body's rotation.
//
// The body state is written to <time>/uniform/sixDoFRigidBodyMotionState and
// read from the start time when present (restarts).

#include <memory>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::solvers {

class SixDoFMotion {
public:
    // coeffs: the sixDoFRigidBodyMotion coefficients; mesh: the mesh at the
    // start time; points0: the initial points (constant/polyMesh); gravity:
    // constant/g when the coefficients give none (nullptr: none).
    SixDoFMotion(const io::Dictionary& coeffs, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                 const io::Case& c, const std::string& startTime, const Vec3* gravity);
    ~SixDoFMotion();

    // The patches the fluid force acts on.
    const std::vector<std::string>& patches() const;
    // "rhoInf" (incompressible: rhoInf scales the kinematic pressure and
    // viscous stress) or the density field's name.
    const std::string& rhoName() const;
    double rhoInf() const;
    // The current centre of rotation (the fluid moment is taken about it).
    Vec3 centreOfRotation() const;

    // Advances the body over a step deltaT (the previous step deltaT0)
    // under the fluid force and moment (global, moment about
    // centreOfRotation()), and returns the new points. Later calls in the
    // same step (firstIter false) solve the step again from its start.
    std::vector<Vec3> newPoints(double deltaT, double deltaT0, const Vec3& fluidForce, const Vec3& fluidMoment,
                                bool firstIter = true);

    // pointDisplacement (points - points0) for writing.
    io::FieldData writeData() const;
    // Writes <timeDir>/uniform/sixDoFRigidBodyMotionState.
    void writeState(const std::string& timeDir, const std::string& location) const;
    std::string description() const;

private:
    struct Impl;
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::solvers
