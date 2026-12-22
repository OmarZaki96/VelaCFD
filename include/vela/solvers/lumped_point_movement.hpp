// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// lumpedPointDisplacement: the point displacement of patches that follow a
// structure modelled as a chain of lumped points (OpenFOAM v1912
// lumpedPointMotion), driven by an external program through files.
//
// system/lumpedPointMovement places the lumped points along `axis` at
// `locations`. The patch faces are split into one zone per lumped point by
// their centre's position along the axis (thresholds at `division` of the
// way to the next location). Each time the motion solver updates its
// boundary (once per time step), the pressure force and moment on each
// zone are written to <commsDir>/<outputName> (and appended to the log
// file), the lock file <commsDir>/OpenFOAM.lock is removed, and the run
// waits until the external program has written the new positions and
// rotations of the lumped points (<commsDir>/<inputName>) and created the
// lock file again. Each patch point then moves with the lumped points
// interpolated linearly along the axis: rotated about, and moved with, the
// interpolated point.

#include <array>
#include <functional>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
class Case;
class Dictionary;
}  // namespace vela::io
namespace vela::functionObjects {
class Host;
}

namespace vela::solvers {

// Positions and Euler angles of the lumped points (OpenFOAM's
// lumpedPointState), in double precision.
struct LumpedPointState {
    using V = std::array<double, 3>;
    std::vector<V> points, angles;
    std::string order = "zxz";
    bool degrees = false;

    // OpenFOAM's lumpedPointState::relax: this = prev + alpha (this - prev),
    // the previous angles converted to this state's units first.
    void relax(double alpha, const LumpedPointState& prev);
    // The rotation tensors (row-major) of the Euler angles.
    std::vector<std::array<double, 9>> rotations() const;
    // The state as the external program writes it: a dictionary (with a
    // leading `time` entry when `time` is given) or the plain format.
    void write(std::ostream& os, bool plain, int precision, const double* time = nullptr) const;
    // A state dictionary (points, angles, order, degrees).
    static LumpedPointState fromDict(const io::Dictionary& d, const std::string& where);
};

class LumpedPointMovement {
public:
    // Reads system/lumpedPointMovement; `patchIds` are the patches with the
    // lumpedPointDisplacement condition and `points0` the initial points.
    LumpedPointMovement(const io::Case& c, const PolyMesh& mesh, const std::vector<label>& patchIds,
                        const std::vector<Vec3>& points0, std::ostream& log);
    ~LumpedPointMovement();
    LumpedPointMovement(const LumpedPointMovement&) = delete;
    LumpedPointMovement& operator=(const LumpedPointMovement&) = delete;

    // One exchange with the external program: the forces and moments on
    // the current mesh (`mesh`, pressure from `host`), then the new state.
    // Calls every process.
    void exchange(const PolyMesh& mesh, functionObjects::Host* host);

    // Displacements of points0[points[i]] for the current state.
    std::vector<Vec3> displacements(const std::vector<Vec3>& points0, const std::vector<label>& points) const;

    // Displacements of points0[points[i]] for the state `s`.
    std::vector<Vec3> displacements(const LumpedPointState& s, const std::vector<Vec3>& points0,
                                    const std::vector<label>& points) const;

    std::string description() const;

    // For the lumpedPoint* utilities.
    const LumpedPointState& state0() const;
    const LumpedPointState& state() const;
    LumpedPointState::V axis() const;
    double relax() const;
    // Mesh faces of each pressure zone (by their position along the axis).
    const std::vector<std::vector<label>>& zones() const;
    // Pressure force and moment on each zone of `mesh` (face centres and
    // areas from its points), with the boundary pressure `pFace(meshFace)`;
    // `kinematic`: p is p/rho (scaled by rhoRef). Moments are about the
    // current lumped points.
    void forcesAndMoments(const PolyMesh& mesh, const std::function<double(label)>& pFace, bool kinematic,
                          std::vector<LumpedPointState::V>& forces, std::vector<LumpedPointState::V>& moments) const;
    // The communication settings.
    std::string commsDir() const;
    std::string inputFile() const;  // commsDir/inputName
    bool plainInput() const;
    double waitInterval() const;
    int precision() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::solvers
