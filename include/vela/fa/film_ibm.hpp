// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Immersed moving bodies on a liquid film (OpenFOAM v2606
// kinematicThinFilmIBM, constant/regionFaIBMProperties): each body is a
// closed surface moved rigidly by a solid-body motion function. Every step
// the film faces whose centres lie inside a body get the body's velocity,
// and the faces next to them (forcing faces) a blend of the body velocity at
// the nearest surface point and the film velocity interpolated from the
// faces around a point a little further out. The result, Ustar, drives a
// forcing term in the film momentum equation.
//
//   IBM1
//   {
//       surface   "<constant>/wiper.obj";
//       solidBodyMotionFunction rotatingMotion;
//       origin (0.5 0 0); axis (0 0 1); omega sine; ...
//       solveType           direct;   // or invDistance
//       stencilRadiusFactor 1.5;
//   }

#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_fields.hpp"
#include "vela/fa/fa_mesh.hpp"

namespace vela::fa {

class FilmIbm {
public:
    // Reads <dataDir>/constant/regionFaIBMProperties; `startTime`: the
    // start time's value (where the motion's previous transformation starts).
    FilmIbm(const std::string& dataDir, const FaMesh& mesh, double startTime, const std::string& where);
    ~FilmIbm();
    FilmIbm(const FilmIbm&) = delete;
    FilmIbm& operator=(const FilmIbm&) = delete;

    // regionFaIBMList::correct(Us) at time t: Ustar = Us, then each body's
    // inside and forcing faces get their velocities.
    void correct(const AreaField<P3>& Us, double t);
    // regionFaIBMList::zeroFilter: zero outside every body's inside and
    // forcing faces.
    void zeroFilter(std::vector<P3>& f) const;
    AreaField<P3>& Ustar() { return ustar_; }
    // The last body's face types (0 film, 1 forcing, 2 inside), as OpenFOAM
    // writes them into the time directory at write times.
    const std::vector<int>& faceTypes() const;
    std::size_t size() const { return bodies_.size(); }

    struct Body;

private:
    const FaMesh& mesh_;
    std::vector<std::unique_ptr<Body>> bodies_;
    AreaField<P3> ustar_;
    bool hasOld_ = false;
};

}  // namespace vela::fa
