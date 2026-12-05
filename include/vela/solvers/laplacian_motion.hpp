// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Laplacian mesh-motion solvers of constant/dynamicMeshDict (OpenFOAM's
// fvMotionSolvers), on the current mesh:
//
//   motionSolver    velocityComponentLaplacian;
//   component       x;
//   diffusivity     directional (1 200 0);   // or uniform
//
// Each move solves laplacian(diffusivity, cellMotionUx) = 0 for the cell
// motion velocity, with the values of the point field pointMotionUx on its
// fixed patches (face averages of the point values), interpolates the
// solution to the points (inverse-distance weights: cell centres for
// internal points, boundary-face centres for boundary points), applies the
// fixed point values and moves the points by deltaT times the point
// velocity. Two-dimensional meshes keep their points on the empty or wedge
// planes (OpenFOAM's twoDPointCorrector).

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::solvers {

class LaplacianMotion {
public:
    // coeffs: the motion solver's dictionary; component 0..2.
    LaplacianMotion(const fv::FvContext& ctx, const PolyMesh& mesh, const io::Case& c, const std::string& startTime,
                    const io::Dictionary& coeffs, int component);
    ~LaplacianMotion();

    // Solves for the motion on the current mesh (ctx at the current points,
    // mesh.points) and returns the new points after a step deltaT ending at
    // time t. solve() solves the cellMotion equation and logs it.
    std::vector<Vec3> newPoints(const PolyMesh& mesh, double t, double deltaT, const fv::FvSchemes& schemes,
                                const std::function<void(fv::fvScalarMatrix&)>& solve);

    // The cellMotionU<x> and pointMotionU<x> fields for writing.
    std::vector<io::FieldData> writeData() const;
    std::string description() const;

private:
    void updatePointBoundary(double t);
    void correctDiffusivity(fv::surfaceScalarField& gamma) const;
    void interpolateToPoints(const PolyMesh& mesh);
    void twoDCorrect(std::vector<Vec3>& points) const;

    const fv::FvContext& ctx_;
    int cmpt_ = 0;
    std::string cellName_, pointName_;
    io::FieldData pointData_;  // pointMotionU<x> as read (patch types, dicts)
    // Point patches: their points (OpenFOAM meshPoints order) and conditions.
    struct PointPatch {
        std::string type;  // fixedValue, uniformFixedValue, slip, zeroGradient, wedge, empty, ...
        std::vector<label> points;
        std::vector<scalar> value;  // fixed patches: the point values
        std::unique_ptr<fv::Function1<scalar>> uniformValue;
        bool fixed() const { return type == "fixedValue" || type == "uniformFixedValue"; }
    };
    std::vector<PointPatch> pointPatches_;
    std::vector<scalar> pointValues_;  // pointMotionU<x>, one per point
    std::unique_ptr<fv::volScalarField> cellMotion_;
    // Diffusivity: uniform, or directional with a vector.
    std::string diffusivityType_ = "uniform";
    Vec3 diffusivityVector_{1, 1, 1};
    // Two-dimensional point correction: 0 none, 1 planar (empty), 2 wedge.
    int twoD_ = 0;
    Vec3 planeNormal_{}, wedgeAxis_{};
    scalar wedgeTan_ = 0;
    std::vector<std::pair<label, label>> normalEdges_;
};

}  // namespace vela::solvers
