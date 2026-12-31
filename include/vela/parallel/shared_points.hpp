// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Mesh points shared by several processors of a decomposed case: the points
// of the processor patches, each identified across all its copies (also on
// processors that share only an edge or a corner with this one). Point data
// summed over the copies is what OpenFOAM's syncPointList with a plus
// operation gives: every copy ends with the same total.

#include <vector>

#include "vela/core/config.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::parallel {

class SharedPoints {
public:
    // What to do with processorCyclic patches: refuse them, join their
    // points as the same point (see below), or leave them out (their points
    // are images, coupled by the caller: volPointInterpolation's
    // syncUntransformedData, then addSeparated).
    enum class Cyclics { refuse, join, skip };
    SharedPoints() = default;
    SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches, Cyclics cyclics);
    // Collective over all ranks. Refuses processorCyclic patches (their
    // points are images of each other, not the same points).
    SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches);
    // translationalCyclics: also join the points across processorCyclic
    // patches (processorPatches() keeps only translational ones), as the
    // same point: for data that a cyclic sums without a transform (MPPIC's
    // dual averages, globalMeshData::syncPointData). The cyclic copies on
    // one processor are not joined; the caller sums those first.
    SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches, bool translationalCyclics);
    // Local indices of the shared points (ascending).
    const std::vector<label>& points() const { return points_; }
    bool shared(label point) const;
    // Global id of points()[k], equal on every copy of the point.
    const std::vector<long long>& gids() const { return gid_; }
    // values: nComp entries per mesh point (host). Each shared point gets
    // the sum of its copies' values, added in rank order. Collective.
    void sum(std::vector<double>& values, int nComp) const;
    // Each shared point gets the copy of largest magnitude (sum of squares
    // of its nComp components), as OpenFOAM's maxMagSqrEqOp. Collective.
    void maxMagSqr(std::vector<double>& values, int nComp) const;
    // Each shared point gets the value of its copy on the lowest rank
    // (OpenFOAM's pushUntransformedData: master to slaves). Collective.
    void first(std::vector<double>& values, int nComp) const;
    // flags: one per mesh point; each shared point gets the OR of its
    // copies. Collective.
    void orFlags(std::vector<char>& flags) const;

private:
    // mode 0 sum, 1 largest magnitude, 2 lowest rank's copy
    void combine(std::vector<double>& values, int nComp, int mode) const;
    std::vector<label> points_;
    std::vector<long long> gid_;  // global id of points_[k] (equal on all copies)
    std::vector<char> isShared_;
};

}  // namespace vela::parallel
