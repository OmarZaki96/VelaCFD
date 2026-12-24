// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The engine mesh motion of coldEngineFoam / XiEngineFoam
// (constant/engineGeometry): see src/solvers/engine_motion.cpp.

#include <memory>

#include "vela/solvers/laplacian_motion.hpp"

namespace vela::fv {
class MeshMotion;
}
namespace vela::io {
class Dictionary;
struct MeshExtras;
}

namespace vela::solvers {

// User time units per second of an engine time (constant/engineGeometry):
// crankConRod (the default) runs in crank-angle degrees, 6 rpm per second;
// freePiston in seconds (1).
double engineUserTimeScale(const io::Dictionary& engineGeometry);

// OpenFOAM 13's multiValveEngine mover (src/solvers/multi_valve_engine_motion.cpp):
// the piston and valves of motion.coeffs(), moved in the engine user time
// (userScale user units per second).
std::unique_ptr<LaplacianMotion> newMultiValveEngineMotion(const PolyMesh& mesh, const fv::MeshMotion& motion,
                                                           const io::MeshExtras& extras, double userScale);

class EngineMotion : public LaplacianMotion {
public:
    static std::unique_ptr<EngineMotion> New(const PolyMesh& mesh, const fv::MeshMotion& motion);
    // Of the last move: the piston displacement, the clearance (deck height
    // minus piston position) and the piston speed.
    virtual scalar deltaZ() const = 0;
    virtual scalar clearance() const = 0;
    virtual scalar pistonSpeed() const = 0;
    virtual bool layered() const = 0;
};

}  // namespace vela::solvers
