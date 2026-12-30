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
#include <utility>
#include <string>
#include <vector>

#include "vela/solvers/body_motion.hpp"

namespace vela::solvers {

class SixDoFMotion final : public BodyMotion {
public:
    // coeffs: the sixDoFRigidBodyMotion coefficients; mesh: the mesh at the
    // start time; points0: the initial points (constant/polyMesh); gravity:
    // constant/g when the coefficients give none (nullptr: none).
    SixDoFMotion(const io::Dictionary& coeffs, const PolyMesh& mesh, const std::vector<Vec3>& points0,
                 const io::Case& c, const std::string& startTime, const Vec3* gravity);
    ~SixDoFMotion() override;

    const std::vector<std::string>& patches() const override;
    const std::string& rhoName() const override;
    double rhoInf() const override;
    // The current centre of rotation.
    Vec3 momentPoint() const override;
    std::vector<Vec3> newPoints(double deltaT, double deltaT0, const Vec3& fluidForce, const Vec3& fluidMoment,
                                bool firstIter) override;
    io::FieldData writeData() const override;
    void setTime(double t) override;
    // Writes <timeDir>/uniform/sixDoFRigidBodyMotionState.
    void writeState(const std::string& timeDir, const std::string& location) const override;
    std::string description() const override;
    const std::string& velocityName() const override;
    const std::string& displacementName() const override;
    bool displacementPoint(Vec3& out) const override;
    Vec3 velocity() const override;
    bool sixDoFState(SixDoFState& out) const override;

    // The body alone, as OpenFOAM's sixDoFRigidBodyDisplacement point
    // condition holds it (its dictionary: coefficients and state; no
    // patches or distances; gravity only from its own g).
    struct BodyOnly {};
    // readG false: g is not read (uncoupledSixDoFRigidBodyDisplacement).
    SixDoFMotion(const io::Dictionary& dict, BodyOnly, bool readG = true);
    // One solve with the fluid force and moment (about the current centre
    // of rotation); firstIter: the first of a time step.
    void solveBody(double deltaT, const Vec3& fluidForce, const Vec3& fluidMoment, bool firstIter);
    // Gravity from outside the dictionary (v2412: the database's g).
    void setGravity(const Vec3& g);
    // The body transform of a point given at the initial placement.
    Vec3 transformInitial(const Vec3& p) const;
    // OpenFOAM's sixDoFRigidBodyMotion::write entries (state, initial
    // placement, mass, inertia, relaxation) as keyword/value text.
    std::vector<std::pair<std::string, std::string>> bodyEntries() const;

    struct Impl;

private:
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::solvers
