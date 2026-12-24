// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// interfaceTrackingFvMesh: a free surface tracked by the mesh (pimpleFoam).
// The free-surface patch moves with the flux through it; its velocity has
// the stress-free gradient and its pressure the capillary, hydrostatic and
// viscous normal-stress jump. Matched against OpenFOAM v1912 by running it
// (black box): see docs/solvers.md. Two-dimensional free surfaces only (a
// strip of faces one cell deep, between two side walls).
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv {
class FvContext;
class MeshMotion;
template <class T>
class VolField;
}  // namespace vela::fv

namespace vela::solvers {

class LaplacianMotion;
class FaFreeSurface;

class InterfaceTracking {
public:
    // motion: the interfaceTrackingFvMesh motion (its dictionary holds the
    // free-surface settings); transport: transportProperties (rho, sigma);
    // mesh: the current points; fvPatches: the patches in the FvMesh face
    // numbering of fields and fluxes, polyFaceOfFv the PolyMesh face of
    // each FvMesh face; nu: the kinematic viscosity (laminar).
    InterfaceTracking(const fv::MeshMotion& motion, const io::Case& c, const io::Dictionary& transport,
                      const PolyMesh& mesh, const std::vector<Patch>& fvPatches, const std::vector<label>& polyFaceOfFv,
                      const std::string& startTime, scalar nu, std::ostream& log);
    ~InterfaceTracking();

    // Before the motion solve of an outer corrector: moves the control
    // points by the relative flux through the surface (phiRel, FvMesh face
    // numbering) and sets the surface points' motion velocities.
    // ddtCoeff: 1 (Euler) or 1 + dt/(dt + dt0) (backward).
    // newStep: the first call of a time step.
    void setSurfaceMotion(const PolyMesh& mesh, const std::vector<scalar>& phiRel, double deltaT, double ddtCoeff,
                          bool newStep, LaplacianMotion& motion);

    // After the mesh moved: the surface velocity Us, the velocity gradient
    // and the pressure of the free-surface conditions.
    void meshMoved(const PolyMesh& mesh, fv::VolField<Vec3>& U, fv::VolField<scalar>& p, double deltaT);

    // A soluble surfactant (finite-area surfaces): the bulk concentration C
    // that the flow solver solves (in mol/m^3), its diffusivity and the
    // value it starts from. The solver sets the hooks that solve it.
    bool solubleSurfactant() const;
    scalar bulkConc() const;
    scalar bulkDiffusion() const;
    // patchValues(): C on the free-surface patch (patch-face order);
    // solve(gradient): sets the patch gradient, solves C and returns the
    // new patch values.
    void setBulkHooks(std::function<std::vector<scalar>()> patchValues,
                      std::function<std::vector<scalar>(const std::vector<scalar>&)> solve);

    // The area fields and control points, written at write times.
    void write(const std::string& timeDir, const std::string& timeName, const io::WriteOptions& opts) const;

    label patch() const { return patchi_; }
    // The control points in faMesh face order (empty before they exist).
    std::vector<Vec3> controlPointsFaOrder() const;

private:
    void setupFiniteArea(const io::Case& c, const io::Dictionary& transport, const PolyMesh& mesh, const Patch& pp,
                         const std::string& fsName, const std::vector<label>& faceLabels,
                         const std::vector<std::string>& normalsCorrection, const std::string& startTime);

    struct Geometry {
        std::vector<Vec3> Cf, Sf, n;   // faces: centre, area vector, unit normal
        std::vector<scalar> A;         // |Sf|
        std::vector<Vec3> ne, Le, Ce;  // columns: edge normal, edge length vector (towards face j), centre
        std::vector<scalar> kappa;     // faces: div_s(n)
    };
    Geometry geometry(const PolyMesh& mesh) const;
    // The surface gradient of Us (freeSurfaceVelocity), with the given
    // values on the two end (slip) edges.
    std::vector<Vec3> velocityGradient(const Geometry& g, const std::vector<Vec3>& us, const Vec3 ends[2]) const;
    void slipEnds(const Geometry& g, const std::vector<Vec3>& us, Vec3 ends[2]) const;

    std::ostream& log_;
    const io::Dictionary* motionDict_ = nullptr;
    std::string caseDir_;
    label patchi_ = -1;                 // free-surface patch (FvMesh/PolyMesh patch index)
    label fvStart_ = 0;                 // first FvMesh face of the patch
    std::vector<label> faces_;          // FvMesh faces, ordered along the surface
    std::vector<std::size_t> faOrder_;  // faMesh face k = faces_[faOrder_[k]]
    std::vector<label> polyFaces_;      // the same in PolyMesh numbering
    // Columns (spanwise edges) 0..n: the two points of each.
    std::vector<std::array<label, 2>> columns_;
    std::array<std::string, 2> endPatches_;  // faMesh patch at each end
    std::array<scalar, 2> contactAngle_{};   // degrees
    // pointNormalsCorrectionPatches: the end's side-wall face (PolyMesh)
    // whose normal is taken out of the end point normal, -1 if not listed.
    std::array<label, 2> correctedEndWallFace_{-1, -1};
    bool hasContactAngle_ = true;
    std::string faSub_;                     // "/finite-area" in the OpenFOAM v2412 layout
    std::vector<io::PatchInfo> faPatches_;  // name, type (faBoundary)
    io::Dictionary contactAngleDict_;       // 0/contactAngle as read
    std::string contactAngleText_;
    Vec3 motionDir_{0, 1, 0};
    Vec3 g_{0, 0, 0};
    scalar rho_ = 1, sigma_ = 0, nu_ = 0;
    std::vector<Vec3> controlPoints_;
    bool haveControlPoints_ = false;
    std::vector<scalar> fsNetPhi_;
    std::vector<Vec3> Us_;
    Vec3 UsEnds_[2]{};
    std::vector<scalar> pa_;
    // Curved, closed or surfactant-laden surfaces (normalMotionDir,
    // pureFreeSurface false): the finite-area implementation.
    std::unique_ptr<FaFreeSurface> fa_;
    std::function<std::vector<scalar>()> bulkPatchValues_;
    std::function<std::vector<scalar>(const std::vector<scalar>&)> bulkSolve_;
    io::FieldData CsFile_;
};

}  // namespace vela::solvers
