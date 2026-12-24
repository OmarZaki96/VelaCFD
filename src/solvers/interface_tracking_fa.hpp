// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The finite-area free surface of interfaceTrackingFvMesh for curved and
// closed surfaces: the surface moves along its normals, the points are
// rebuilt from the control points by least-squares planes, and an
// insoluble or soluble surfactant changes the surface tension. Written to
// match OpenFOAM v1912 (interfaceTrackingFvMesh and the finiteArea
// library); see docs/solvers.md. Used by InterfaceTracking.
#pragma once

#include <array>
#include <functional>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::solvers {

class LaplacianMotion;

// The geometry of a finite-area mesh (faMesh) on a patch, as v1912 makes
// it from the patch's faces and points.
struct FaGeometry {
    std::vector<Vec3> Cf, n;   // faces: centre (face::centre), unit normal
    std::vector<scalar> S;     // faces: area
    std::vector<Vec3> pointN;  // local points: unit point normals
    // Internal edges.
    std::vector<Vec3> Ce, Le, ne;                   // centre, length vector (out of owner), edge normal
    std::vector<scalar> w, dc, corr;                // linear weights, delta coefficients, edge length correction
    std::vector<std::array<scalar, 9>> Te, TP, TN;  // interpolation frames (rows il, jl, kl)
    std::vector<scalar> K;                          // faces: curvature
};

class FaFreeSurface {
public:
    struct Surfactant {
        bool on = false, soluble = false;
        scalar bulkConc = 0, saturatedConc = 0, ka = 0, kb = 0, bulkDiffusion = 0, diffusion = 0, T = 0;
        scalar R = scalar(8.3144);
    };
    // The bulk concentration C, solved by the flow solver: given the
    // gradient on the free-surface patch (patch-face order), it solves C
    // and returns its values on the patch; patchValues() gives the values
    // before the solve.
    struct BulkHooks {
        std::function<std::vector<scalar>()> patchValues;
        std::function<std::vector<scalar>(const std::vector<scalar>& gradient)> solve;
    };

    // faces: the patch's faces (PolyMesh), in patch (= faMesh) order.
    FaFreeSurface(const PolyMesh& mesh, std::vector<label> faces, const io::Dictionary& meshDict,
                  const Surfactant& surfactant, const std::vector<double>& Cs0, scalar sigma0, scalar rho, Vec3 g,
                  scalar nu, std::vector<scalar> pa, std::ostream& log);

    // Before the motion solve of an outer corrector (OpenFOAM's
    // interfaceTrackingFvMesh::update up to the motion).
    void setSurfaceMotion(const PolyMesh& mesh, const std::vector<scalar>& phiRelPatch, double deltaT, double ddtCoeff,
                          bool newStep, label fsPatch, LaplacianMotion& motion);
    // After the motion: U's condition is evaluated with the previous Us,
    // Us takes U's new patch values, the surfactant is solved, and the
    // conditions get their new gradient and pressure.
    // evaluateU(gradient) sets the gradient of U's patch and evaluates it;
    // UPatch() reads its values; setU(gradient) sets it without evaluating.
    void meshMoved(const PolyMesh& mesh, double deltaT, bool newStep,
                   const std::function<void(const std::vector<Vec3>&)>& evaluateU,
                   const std::function<std::vector<Vec3>()>& UPatch,
                   const std::function<void(const std::vector<Vec3>&)>& setU,
                   const std::function<void(const std::vector<scalar>&)>& setP, const BulkHooks* bulk);

    const std::vector<Vec3>& controlPoints() const { return controlPoints_; }
    bool haveControlPoints() const { return !controlPoints_.empty(); }
    const std::vector<Vec3>& Us() const { return Us_; }
    const std::vector<scalar>& fsNetPhi() const { return fsNetPhi_; }
    const std::vector<scalar>& Cs() const { return Cs_; }
    const Surfactant& surfactant() const { return surf_; }

private:
    FaGeometry geometry(const PolyMesh& mesh) const;
    std::vector<Vec3> pointDisplacement(const PolyMesh& mesh, const FaGeometry& g) const;
    std::vector<Vec3> snGradU(const FaGeometry& g, const std::vector<Vec3>& us) const;
    std::vector<scalar> divUs(const FaGeometry& g, const std::vector<Vec3>& us) const;
    Vec3 interpolate(const FaGeometry& g, std::size_t e, const Vec3& vo, const Vec3& vn) const;
    void makeLeastSquares(const FaGeometry& g);
    std::vector<Vec3> lsGrad(const FaGeometry& g, const std::vector<scalar>& f) const;
    std::vector<std::array<scalar, 9>> lsGrad(const FaGeometry& g, const std::vector<Vec3>& f) const;
    void solveSurfactant(const FaGeometry& g, double deltaT, const BulkHooks* bulk);
    void updateSurfaceTension();

    std::ostream& log_;
    std::vector<label> faces_;                      // PolyMesh faces, faMesh order
    std::vector<label> meshPoints_;                 // local point -> PolyMesh point
    std::vector<std::vector<label>> lfaces_;        // local faces
    std::vector<std::array<label, 2>> edgeFaces_;   // internal edges: owner, neighbour
    std::vector<std::array<label, 2>> edgePoints_;  // internal edges: local points (owner's orientation)
    // Boundary edges (all in empty finite-area patches): face, local points,
    // the neighbouring PolyMesh face (mirror plane).
    struct BoundaryEdge {
        label face;
        std::array<label, 2> points;
        label polyFace;
    };
    std::vector<BoundaryEdge> boundaryEdges_;
    std::vector<std::vector<label>> pointFaces_, pointBoundaryEdges_;
    std::vector<bool> boundaryPoint_;
    // For each local point: its neighbours along the boundary loop of its
    // faces (v1912 point normals), in order.
    std::vector<std::vector<label>> pointLoop_;
    std::vector<bool> loopClosed_;

    Surfactant surf_;
    scalar sigma0_ = 0, rho_ = 1, nu_ = 0;
    Vec3 g_{};
    std::vector<scalar> pa_;
    std::vector<Vec3> controlPoints_, pointsDir_, facesDir_;
    std::vector<Vec3> Us_;
    std::vector<scalar> fsNetPhi_;
    std::vector<scalar> Cs_, Cs0_, sigma_;  // surfactant concentration (current, old time), surface tension
    std::vector<scalar> S0_;
    bool haveS0_ = false;
    // Least-squares vectors: made at the first gradient and never updated
    // (v1912 does not move finite-area mesh objects).
    std::vector<Vec3> lsP_, lsN_;
    bool haveLs_ = false;
};

// face::sweptVol (centre fan) and the face centre and area normal, as the
// finite-area path computes them.
scalar itFaceSweptVol(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, const std::vector<label>& f);
void itFaceGeometry(const std::vector<Vec3>& p, const std::vector<label>& f, Vec3& centre, Vec3& areaNormal);

}  // namespace vela::solvers
