// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Mesh motion of constant/dynamicMeshDict (OpenFOAM's
// dynamicMotionSolverFvMesh): the new point positions at a given time.
//
//   dynamicFvMesh   dynamicMotionSolverFvMesh;
//   motionSolver    solidBody;            // (or "solver")
//   cellZone        rotor;                // or cellSet, or none: every point
//   solidBodyMotionFunction  rotatingMotion;
//   origin (0 0 0); axis (0 0 1); omega 6.2832;
//
// The solid-body motion moves the points of the selected cells rigidly
// from their initial positions (constant/polyMesh/points) by the motion
// function's transformation at the current time; the other points stay
// where they started.

#include <memory>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::fv {

// x -> R (x - origin) + origin + translation
// OpenFOAM's septernion applied by transformPoints: x - t (when |t| >
// VSMALL), then rotated by R (when R is not the identity), with OpenFOAM's
// operation order so that the moved points are bit-identical.
struct RigidTransform {
    Tensor R{1, 0, 0, 0, 1, 0, 0, 0, 1};
    bool rotate = false;
    Vec3 t{};
    // The general form, for motions not built from OpenFOAM septernions:
    // x -> R (x - origin) + origin + translation.
    bool general = false;
    Vec3 origin{};
    Vec3 translation{};
    Vec3 apply(const Vec3& x) const {
        if (general) return transform(R, x - origin) + origin + translation;
        Vec3 y = mag(t) > 1e-300 ? x - t : x;
        return rotate ? transform(R, y) : y;
    }
    // The point that apply() moves to y.
    Vec3 invApply(const Vec3& y) const {
        if (general) return transform(transpose(R), y - origin - translation) + origin;
        const Vec3 x = rotate ? transform(transpose(R), y) : y;
        return mag(t) > 1e-300 ? x + t : x;
    }
};

// OpenFOAM solidBodyMotionFunction: the transformation of the initial
// points at time t.
class SolidBodyMotionFunction {
public:
    virtual ~SolidBodyMotionFunction() = default;
    virtual RigidTransform transformation(double t) const = 0;
    // Reads the function named `type` from `dict` (its <type>Coeffs
    // sub-dictionary when present).
    // caseDir: the case, for functions that read another region (multiValveEngine piston and valve motions);
    // the notices case when empty (tabulated6DoFMotion finds its file from it).
    static std::unique_ptr<SolidBodyMotionFunction> New(const std::string& type, const io::Dictionary& dict,
                                                        const std::string& caseDir = {});
};

// drivenLinearMotion: translation that follows the velocity another motion
// solver publishes (sixDoFRigidBodyMotion's CofGvelocity), without its
// component along `normal`. Driven once per time step by the flow solver,
// with the velocity at the start of the step.
class DrivenLinearMotion final : public SolidBodyMotionFunction {
public:
    explicit DrivenLinearMotion(const io::Dictionary& d);
    RigidTransform transformation(double t) const override;
    // Name of the published velocity followed (v1912 CofGvelocity), empty
    // when it follows a displacement.
    const std::string& velocityName() const { return velocityName_; }
    // Name of the displacement followed (v2412 cOfGdisplacement), empty
    // when it follows a velocity.
    const std::string& displacementName() const { return displacementName_; }
    // Advance the displacement by velocity deltaT.
    void advance(const Vec3& velocity, double deltaT);
    void setDisplacement(const Vec3& d) { displacement_ = d; }

private:
    std::string velocityName_, displacementName_;
    Vec3 normal_{};
    Vec3 displacement_{};
};

class MeshMotion {
public:
    // Null when the case has no dynamicMeshDict or it selects a static mesh.
    // Refuses (io::refuse) motions VelaCFD cannot do.
    // A region's motion (foamMultiRun): constant/<region>/dynamicMeshDict.
    static std::unique_ptr<MeshMotion> New(const std::string& caseDir, const PolyMesh& mesh,
                                           const io::MeshExtras& extras, const std::string& region = "");
    // moveMesh (OpenFOAM's utility): New reads only the motionSolver of
    // dynamicMeshDict, whatever its dynamicFvMesh selects. Process-wide.
    static bool& motionSolverOnly();
    // The engine solvers' mesh (coldEngineFoam, XiEngineFoam):
    // constant/engineGeometry, solver() "engine", coeffs() the dictionary
    // (moved by solvers::LaplacianMotion's engine implementation).
    static std::unique_ptr<MeshMotion> Engine(const std::string& caseDir);

    // Solid-body motion (also under solidBodyDisplacementLaplacian): the
    // points at time t.
    std::vector<Vec3> points(double t) const;
    // Solid-body motion: the initial points (which points(t) transforms),
    // replaced after a topology change; the transformation of the initial
    // points at time t (one function: no multiSolidBodyMotionSolver).
    const std::vector<Vec3>& points0() const { return points0_; }
    RigidTransform transformation(double t) const { return function_->transformation(t); }
    std::size_t nMovingPoints() const { return moving_.size(); }
    // Solid-body motion of a cellZone: its name (empty: every cell, or a cellSet).
    const std::string& cellZone() const { return cellZone_; }
    // OpenFOAM Foundation `mover` with a `topoChanger { type refiner; }`:
    // the motion is this one's, the solver refines (dictionary topoChanger).
    bool refiner() const { return refiner_; }
    // ... with `topoChanger { type meshToMesh; }`: the solver swaps to the
    // meshes of constant/meshes/<time> (dictionary topoChanger).
    bool meshToMesh() const { return meshToMesh_; }
    // Laplacian motion solvers (velocityComponentLaplacian,
    // displacementLaplacian): solved by the flow solver on its mesh
    // (solvers::LaplacianMotion), with these settings.
    bool solidBody() const { return solver_ == "solidBody"; }
    const std::string& solver() const { return solver_; }
    // velocityComponentLaplacian: the component, 0..2.
    int component() const { return component_; }
    const io::Dictionary& coeffs() const { return *coeffs_; }
    // dynamicOversetFvMesh (overset solvers only).
    bool overset() const { return overset_; }
    // dynamicFvMesh interfaceTrackingFvMesh: a motion solver whose free-
    // surface patch points the solver moves (solvers::InterfaceTracking).
    bool interfaceTracking() const { return interfaceTracking_; }
    // The dynamicMeshDict (top level).
    const io::Dictionary& meshDict() const { return *dict_; }
    // dynamicMotionSolverTopoFvMesh: the motion of a dynamicMotionSolverFvMesh
    // plus the topology changers of constant/polyMesh/meshModifiers
    // (vela/mesh/layer_addition_removal.hpp).
    bool topoChanger() const { return topoChanger_; }
    // OpenFOAM v2412 dynamicRefineFvMesh with a `solvers` list: the mesh is
    // refined (the solver's dynamicRefineFvMesh) and then moved.
    bool refining() const { return refining_; }
    // Replaces the initial points of the solid-body motions (and of the
    // listed parts): the points0 a topology change mapped.
    void setPoints0(const std::vector<Vec3>& points0);
    // dynamicMotionSolverFvMeshAMI (OpenFOAM v2412): the motion of a
    // dynamicMotionSolverFvMesh, with the cyclicAMI faces split 1-to-1 at
    // every update (createAMIFaces).
    bool amiTopoChanger() const { return amiTopoChanger_; }
    // sixDoFRigidBodyMotion or rigidBodyMotion: bodies moved by the flow
    // (solvers::BodyMotion); topDict() is the dictionary holding motionSolver.
    bool bodyMotion() const { return solver_ == "sixDoFRigidBodyMotion" || solver_ == "rigidBodyMotion"; }
    const io::Dictionary& topDict() const { return *top_; }
    // A one-line description for the log.
    const std::string& description() const { return description_; }

    // dynamicMultiMotionSolverFvMesh: the motions, in order, each applied
    // to the points of its cellZone (zonePoints()).
    bool multi() const { return !parts_.empty(); }
    const std::vector<std::unique_ptr<MeshMotion>>& parts() const { return parts_; }
    // multiDisplacement (OpenFOAM v2412): the displacement solvers, each
    // started from the previous one's displacement and points.
    const std::vector<std::pair<std::string, std::unique_ptr<MeshMotion>>>& sequence() const { return sequence_; }
    const std::vector<label>& zonePoints() const { return zonePoints_; }
    // dynamicOversetFvMesh with a list of motion solvers (`solvers`, as
    // OpenFOAM's dynamicMotionSolverListFvMesh): each part (solidBody or a
    // body motion) moves the points of its cellSet/cellZone (zonePoints());
    // the displacements add up.
    bool list() const { return list_; }
    // The solid-body function (drivenLinearMotion is advanced by the solver).
    SolidBodyMotionFunction* function() const { return function_.get(); }

    ~MeshMotion();

private:
    MeshMotion();
    // Reads one motion solver (dynamicMeshDict, or an entry of
    // dynamicMultiMotionSolverFvMeshCoeffs).
    void parse(const io::Dictionary& dict, const PolyMesh& mesh, const io::MeshExtras& extras);
    void parseList(const io::Dictionary& solvers, const PolyMesh& mesh, const io::MeshExtras& extras);
    std::vector<label> readCellSet(const std::string& name, const std::string& where) const;
    std::vector<label> selectedPoints(const io::Dictionary& c, const PolyMesh& mesh,
                                      const io::MeshExtras& extras) const;
    std::vector<std::unique_ptr<MeshMotion>> parts_;
    std::vector<std::pair<std::string, std::unique_ptr<MeshMotion>>> sequence_;
    std::vector<label> zonePoints_;
    std::string cellZone_;
    std::unique_ptr<io::Dictionary> dict_;
    std::vector<Vec3> points0_;
    std::vector<label> moving_;  // the moving points
    std::unique_ptr<SolidBodyMotionFunction> function_;
    // multiSolidBodyMotionSolver: further zones, each with its points and
    // function (applied after the first).
    std::vector<std::vector<label>> extraMoving_;
    std::vector<std::unique_ptr<SolidBodyMotionFunction>> extraFunctions_;
    bool overset_ = false;
    bool interfaceTracking_ = false;
    bool list_ = false;
    std::string caseDir_;
    bool topoChanger_ = false;
    bool refining_ = false;
    bool refiner_ = false;
    bool meshToMesh_ = false;
    bool amiTopoChanger_ = false;
    std::string description_;
    std::string solver_ = "solidBody";
    int component_ = -1;
    const io::Dictionary* coeffs_ = nullptr;
    const io::Dictionary* top_ = nullptr;
};

}  // namespace vela::fv
