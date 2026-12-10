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

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::io {
class Case;
}
namespace vela::functionObjects {
class Host;
}

namespace vela::solvers {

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

    std::string description() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::solvers
