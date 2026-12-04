// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Ghost cells of cyclicAMI patches split between processes (decomposed
// runs). Such a ghost is a weighted sum of cells that may live on any
// process:
//
//     ghost = sum_j w_j x[cell_j on process_j]
//
// (the patch rotation, if any, is applied by the caller like for other
// ghosts). Every process sends the values of its cells that other processes
// need, then each process combines the received and its own values.

#include <memory>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/linalg/ldu_addressing.hpp"

namespace vela::parallel {

struct AmiHaloPlan {
    // Ghost slots this halo fills (offsets after the owned cells), with
    // their donors (CSR, slotOffsets has slots.size()+1 entries). A donor
    // index d < localCells.size() reads x[localCells[d]], otherwise the
    // received value d - localCells.size().
    std::vector<label> slots;
    std::vector<label> slotOffsets{0};
    std::vector<label> donors;
    std::vector<scalar> weights;
    std::vector<label> localCells;
    // Cells sent to other processes and the counts received from them, by
    // process (CSR; received values are stored in recvProcs order).
    std::vector<int> sendProcs;
    std::vector<label> sendOffsets{0};
    std::vector<label> sendCells;
    std::vector<int> recvProcs;
    std::vector<label> recvOffsets{0};
};

class AmiHalo {
public:
    AmiHalo(AmiHaloPlan plan, label nCells);

    label nCells() const { return nCells_; }
    const AmiHaloPlan& plan() const { return plan_; }

    // Fills ghosts[slot] (backend memory) from x (backend memory, nCells
    // owned values). Collective over the processes of the plan.
    template <class T>
    void updateInto(const T* x, T* ghosts) const;
    // Same, into the ghost slots after the owned cells of x.
    template <class T>
    void update(T* x) const {
        updateInto<T>(x, x + nCells_);
    }

    // The halo of an agglomerated (GAMG coarse) level: the same slots and
    // weights, donor cells mapped through agg (fine cell -> coarse cell).
    std::shared_ptr<const AmiHalo> coarsened(const std::vector<label>& agg, label nCoarse) const;

    // (global id, weight) of the donors of each slot, given the global ids
    // of this process's cells. Collective.
    std::vector<std::vector<std::pair<long long, scalar>>> slotDonors(const std::vector<long long>& ownGlobalIds) const;

private:
    AmiHaloPlan plan_;
    label nCells_ = 0;
    Array<label> slots_, slotOffsets_, donors_, localCells_, sendCells_;
    Array<scalar> weights_;
    mutable Array<unsigned char> sendDev_, recvDev_;  // staging, sized for Tensor values
};

// linalg::HaloExchange over several halos run one after the other (fixed
// order on every process).
std::shared_ptr<const linalg::HaloExchange> combineHalos(
    std::vector<std::shared_ptr<const linalg::HaloExchange>> parts);

// The HaloExchange of an AMI halo (its slots index the matrix halo).
std::shared_ptr<const linalg::HaloExchange> makeLduHalo(std::shared_ptr<const AmiHalo> halo);

}  // namespace vela::parallel
