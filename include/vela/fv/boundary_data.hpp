// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// constant/boundaryData/<patch> files and OpenFOAM's
// pointToPointPlanarInterpolation (the mapping from the sample points of
// those files to patch faces), shared by timeVaryingMappedFixedValue and
// turbulentDFSEMInlet.

#include <array>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::fv::boundary_data {

using P3 = std::array<double, 3>;

// A list file of constant/boundaryData: optional FoamFile header, then
// N ( values ), each value a number or a parenthesised tuple of nc numbers.
// Numbers after the list (the average of an AverageField file) are returned
// in *trailing when it is given.
std::vector<double> readList(const std::string& path, int nc, std::vector<double>* trailing = nullptr);

// Sample points of a points file.
std::vector<P3> readPoints(const std::string& path);

// matchPoints with an unlimited tolerance: for every destination point the
// nearest source point, candidates in order of distance from the sources'
// mean (stable).
std::vector<label> nearestPoints(const std::vector<P3>& dest, const std::vector<P3>& src);

// pointToPointPlanarInterpolation: weights of up to three source points per
// destination point. Planar: the sources' own plane (first point, furthest
// point, furthest from that line), positions perturbed by
// perturb*(Random(123456).position(bb) - bb mid), Delaunay triangulated;
// a destination inside a triangle takes its barycentric weights, otherwise
// the nearest edge or point of all triangles. nearestOnly: nearestPoints.
class PlanarInterpolation {
public:
    PlanarInterpolation(const std::vector<P3>& src, const std::vector<P3>& dest, double perturb, bool nearestOnly);

    std::size_t sourceSize() const { return nSource_; }
    // Interpolates a source field of nc components per point (n*nc values).
    std::vector<double> interpolate(const std::vector<double>& srcValues, int nc) const;

    struct Stencil {
        std::array<label, 3> v{-1, -1, -1};
        std::array<double, 3> w{1, 0, 0};
    };
    const std::vector<Stencil>& stencils() const { return stencil_; }

private:
    std::size_t nSource_ = 0;
    std::vector<Stencil> stencil_;
};

// Delaunay triangulation of 2-D points (counter-clockwise triangles of
// point indices), covering their convex hull. Throws on fewer than three
// points, coincident points or all points on one line.
std::vector<std::array<label, 3>> delaunay2D(const std::vector<std::array<double, 2>>& pts);

}  // namespace vela::fv::boundary_data
