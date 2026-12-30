// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Laplacian mesh-motion solvers of constant/dynamicMeshDict (OpenFOAM's
// fvMotionSolvers), on the current mesh:
//
//   motionSolver    velocityComponentLaplacian;   // one velocity component
//   component       x;
//   diffusivity     directional (1 200 0);        // or uniform
//
//   motionSolver    displacementLaplacian;        // the displacement vector
//   (velocityLaplacian: the velocity vector; displacementComponentLaplacian:
//   one displacement component)
//   displacementLaplacianCoeffs { diffusivity uniform; }
//
// Each move solves laplacian(diffusivity, cellMotionUx) = 0 for the cell
// motion velocity (or laplacian(diffusivity, cellDisplacement) = 0 for the
// cell displacement), with the values of the point field (pointMotionUx,
// pointDisplacement) on its fixed patches (face averages of the point
// values), interpolates the solution to the points (inverse-distance
// weights: cell centres for internal points, boundary-face centres for
// boundary points), applies the fixed point values and, for vectors, the
// point constraints of slip, wedge, symmetry and empty patches. The
// velocity solver moves the points by deltaT times the point velocity; the
// displacement solver puts them at their initial positions plus the
// displacement. Two-dimensional meshes keep their points on the empty or
// wedge planes (OpenFOAM's twoDPointCorrector).

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_dicts.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv {
class FvContext;
class MeshMotion;
}  // namespace vela::fv
namespace vela::functionObjects {
class Host;
}

namespace vela::solvers {

// What a motion solver needs from the flow solver to solve its equation.
struct MotionSolveServices {
    std::function<linalg::LinearSolver&(const std::string&)> solver;
    std::function<void(const std::vector<linalg::SolverPerformance>&)> log;
    // The solver's fields and time (lumpedPointDisplacement: pressure
    // forces, time stamps, stop requests); may be null.
    functionObjects::Host* host = nullptr;
    // sixDoFRigidBodyDisplacement: the fluid force and moment about cofR on
    // a patch (OpenFOAM forces with rho, rhoInf), and the previous step.
    std::function<void(label patch, const std::string& rhoName, double rhoInf, const Vec3& cofR, Vec3& force,
                       Vec3& moment)>
        patchForce;
    // The solver's gravity (constant/g), or null: OpenFOAM v2412's
    // sixDoFRigidBodyDisplacement takes g from the database.
    const Vec3* gravity = nullptr;
    double deltaT0 = 0;
};

// OpenFOAM 13 multiValveEngine state (multiValveEngineState function
// object): the piston's position below top dead centre, speed,
// displacement and clearance, and each valve's lift (0 when closed),
// speed and displacement, at the current (user) time.
struct EngineValveState {
    std::string name;
    double lift = 0, speed = 0, displacement = 0;
};
struct MultiValveEngineState {
    double position = 0, speed = 0, displacement = 0, clearance = 0;
    std::vector<EngineValveState> valves;
};

class LaplacianMotion {
public:
    // The solver selected by `motion` (not a solid-body motion), on the
    // current mesh (mesh.points, those of the start time); points0 are the
    // initial points (constant/polyMesh), to which displacements are added.
    // The point field and, if present, the cell field are read from the
    // start time.
    static std::unique_ptr<LaplacianMotion> New(const fv::FvContext& ctx, const PolyMesh& mesh,
                                                const std::vector<Vec3>& points0, const io::Case& c,
                                                const std::string& startTime, const fv::MeshMotion& motion);
    // snappyHexMesh's displacementMotionSolver shrinker: a
    // displacementLaplacian solver on its own copy of `mesh` (moved along
    // in newPoints), points0 = mesh.points, with the point conditions given
    // per patch (fixedValue, zeroFixedValue, slip or the patch's constraint
    // type) instead of read from a time directory. coeffs holds the
    // diffusivity (displacementLaplacianCoeffs); the cell field is read
    // from <timeName>/cellDisplacement when present.
    static std::unique_ptr<LaplacianMotion> NewOwnMesh(const PolyMesh& mesh, const io::Case& c,
                                                       const std::string& timeName, const io::Dictionary& coeffs,
                                                       const std::vector<std::string>& pointPatchTypes);
    virtual ~LaplacianMotion() = default;
    // OpenFOAM v1912/v2412 build the motion solver, and so its diffusivity,
    // with the mesh: an inverseDistance diffusivity makes the mesh's one
    // wallDist object before any turbulence model (models::
    // setMotionWallDistPatches). Registers its patches for ctx's mesh as
    // soon as the motion is read, owned by `motion` (unshareWallDist clears).
    static void shareWallDist(const fv::FvContext& ctx, const PolyMesh& mesh, const fv::MeshMotion& motion);
    static void unshareWallDist(const fv::FvContext& ctx, const fv::MeshMotion& motion);

    // The point displacement after newPoints (vector displacement solvers;
    // null otherwise).
    virtual const std::vector<Vec3>* pointDisplacement() const { return nullptr; }

    // Solves for the motion on the current mesh (ctx at the current points,
    // mesh.points) and returns the new points after a step deltaT ending at
    // time t. finalIter selects the <field>Final solver settings.
    virtual std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                        bool finalIter, const MotionSolveServices& services) = 0;

    // Overrides the values of a fixedValue point patch (vector point
    // fields only): values[k] for mesh point points[k] (interfaceTracking
    // drives its free-surface points this way). False if the patch is not
    // a fixed vector patch.
    virtual bool setFixedPointValues(label /*patchi*/, const std::vector<label>& /*points*/,
                                     const std::vector<Vec3>& /*values*/) {
        return false;
    }

    // The multiValveEngine mover's state at time t after a step deltaT
    // (seconds); false for other motions.
    virtual bool engineState(double /*t*/, double /*deltaT*/, MultiValveEngineState& /*state*/) const { return false; }
    // Sets the point displacement, the patch values with it (OpenFOAM's
    // pointDisplacement() == d; v2412 multiDisplacement). False if the
    // solver has no such field.
    virtual bool setPointDisplacement(const std::vector<Vec3>& /*d*/) { return false; }
    // True if newPoints uses the solver's FvContext (the geometry of the
    // mesh at its start-of-step points).
    virtual bool usesContext() const { return true; }

    // The cell and point fields for writing.
    virtual std::vector<io::FieldData> writeData() const = 0;
    virtual std::string description() const = 0;
};

}  // namespace vela::solvers
