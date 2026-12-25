// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Shape parameterisations of adjointOptimisationFoam (OpenFOAM v1912):
// volumetric B-splines morphing boxes (volumetricBSplinesMotionSolverCoeffs
// of constant/dynamicMeshDict), the map of the mesh points inside each box to
// its parametric space, and the derivatives of face centres and areas with
// respect to their points (deltaBoundary). Host code.
#pragma once

#include <functional>
#include <iosfwd>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::solvers::adjoint {

// Formats a number for the log and the text files (the case's precision).
using NumberFormat = std::function<std::string(double)>;

// B-splines basis of one direction with a clamped uniform knot vector
// (NURBSbasis).
class BSplinesBasis {
public:
    BSplinesBasis() = default;
    BSplinesBasis(label nCPs, label degree);
    label nCPs() const { return nCPs_; }
    label degree() const { return degree_; }
    // Basis function i of the given degree at u, and its derivative.
    scalar value(label i, label degree, scalar u) const;
    scalar derivative(label i, label degree, scalar u) const;

private:
    bool inRange(scalar u, label i, label degree) const;
    label nCPs_ = 0, degree_ = 0;
    std::vector<scalar> knots_;
};

// One cartesian morphing box (NURBS3DVolumeCartesian).
class VolBSplinesBox {
public:
    // Reads the box dictionary and places the control points (axisAligned
    // or fromFile, the latter read from `cpsFile`).
    VolBSplinesBox(const std::string& name, const io::Dictionary& dict, const std::string& cpsFileDir,
                   const std::string& timeName);

    const std::string& name() const { return name_; }
    label nCPs() const { return static_cast<label>(cps_.size()); }
    const std::vector<Vec3>& controlPoints() const { return cps_; }
    void setControlPoints(const std::vector<Vec3>& cps) { cps_ = cps; }
    // 3 entries per control point: free to move in x, y, z.
    const std::vector<char>& activeDesignVariables() const { return activeDV_; }
    // Control points per direction (u, v, w) and the index of point (i, j, k).
    label nCPsDir(int d) const { return d == 0 ? bu_.nCPs() : d == 1 ? bv_.nCPs() : bw_.nCPs(); }
    label cpIndex(label i, label j, label k) const { return cpId(i, j, k); }
    bool activeControlPoint(label cp) const {
        return activeDV_[3 * cp] || activeDV_[3 * cp + 1] || activeDV_[3 * cp + 2];
    }
    // Zeroes the components of confined design variables.
    void boundMovement(Vec3* movement) const;

    // Maps the mesh points inside the box to parametric coordinates (Newton
    // iterations), or takes them from `stored` (a previous run's
    // parametricCoordinates<name>, non-zero entries only) when given.
    void computeParametricCoordinates(const std::vector<Vec3>& points, const std::vector<Vec3>* stored,
                                      std::ostream& log, const NumberFormat& num);
    // Parametric coordinates of every mesh point (zero outside the box) and
    // the index of each mesh point among the parameterised ones (-1 outside).
    const std::vector<Vec3>& parametricCoordinates() const { return paramCoords_; }
    const std::vector<label>& reverseMap() const { return reverseMap_; }
    const std::vector<label>& map() const { return map_; }
    bool parameterised(label point) const { return reverseMap_[point] >= 0; }

    // x(u) and the Jacobian dx/du.
    Vec3 coordinates(const Vec3& u) const;
    Tensor jacobian(const Vec3& u) const;
    // dx/db of control point cp at u (the scalar of the isotropic tensor).
    scalar cpDerivative(const Vec3& u, label cp) const;

    // CSV of the control points (optimisation/controlPoints/<file>.csv).
    // activeFlags false writes 0 in the active columns (v2412 writes the
    // csv before it determines the active design variables).
    std::string cpsCsv(const NumberFormat& num, bool activeFlags = true) const;

private:
    label cpId(label i, label j, label k) const { return k * bu_.nCPs() * bv_.nCPs() + j * bu_.nCPs() + i; }
    void confine(label cp);
    void confine(label cp, const std::vector<bool>& dirs);

    std::string name_;
    BSplinesBasis bu_, bv_, bw_;
    label maxIter_ = 10;
    scalar tolerance_ = 1e-10, nMaxBound_ = 4;
    std::vector<Vec3> cps_;
    std::vector<char> activeDV_;
    std::vector<label> map_, reverseMap_;
    std::vector<Vec3> paramCoords_;
};

// Writes a box's control points as optimisation/controlPoints/<box>cpsBsplines
// <time>.csv and constant/controlPoints/<box>cpsBsplines<time> (master only).
void writeControlPoints(const std::string& caseDir, const VolBSplinesBox& box, const std::string& timeName,
                        const NumberFormat& num, const io::WriteOptions& o, bool initial = false);

// Writes a point field (pointScalarField with nComponents 1, else
// pointVectorField) as the adjoint library does: the values in the internal
// field and calculated boundaries (empty patches stay empty). `patches`
// holds (name, type) in mesh order.
void writePointField(const std::string& timeDir, const std::string& timeName, const std::string& name,
                     const std::vector<double>& values, int nComponents,
                     const std::vector<std::pair<std::string, std::string>>& patches, const io::WriteOptions& o);

// derivatives of a face's centre, area vector and unit normal along the
// point derivatives pd (deltaBoundary::makeFaceCentresAndAreas_d).
void faceCentreAndAreaDerivatives(const std::vector<Vec3>& p, const std::vector<Tensor>& pd, Tensor& dCf, Tensor& dSf,
                                  Tensor& dnf);
// The same along one derivative vector per point (the vectorField overload,
// whose operation order differs from the tensor one).
void faceCentreAndAreaDerivatives(const std::vector<Vec3>& p, const std::vector<Vec3>& pd, Vec3& dCf, Vec3& dSf,
                                  Vec3& dnf);

}  // namespace vela::solvers::adjoint
