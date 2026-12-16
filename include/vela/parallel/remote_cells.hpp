// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Values of cells owned by other processors, fetched into a list of slots:
// each processor sends the values of listed cells to the processors that
// need them, and receives the values it needs into consecutive slots, the
// slots of each sending processor together in processor order. Unlike the
// processor halo the exchange is not symmetric: what a processor sends to
// another and receives from it are unrelated lists (overset donors).

#include <cstddef>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::parallel {

class RemoteCells {
public:
    // sendCells[r]: own cells whose values go to processor r, in the order
    // processor r expects them; recvCount[r]: values received from r. Both
    // have one entry per processor. Collective tags: `tag` and up.
    RemoteCells(std::vector<std::vector<label>> sendCells, std::vector<label> recvCount, label nCells, int tag);

    label nSlots() const { return nSlots_; }
    label nCells() const { return nCells_; }
    // First slot of the values from processor r.
    label slotStart(int r) const { return recvStart_[static_cast<std::size_t>(r)]; }
    const std::vector<std::vector<label>>& sendCells() const { return send_; }

    // x: nCells values in backend memory; slots: nSlots values in backend
    // memory. Collective.
    template <class T>
    void fetch(const T* x, T* slots) const {
        fetchBytes(x, sizeof(T), slots, false);
    }
    // Same with host arrays.
    template <class T>
    void fetchHost(const T* x, T* slots) const {
        fetchBytes(x, sizeof(T), slots, true);
    }

private:
    void fetchBytes(const void* x, std::size_t bytes, void* slots, bool host) const;
    std::vector<std::vector<label>> send_;
    std::vector<label> recvCount_, recvStart_;
    label nCells_ = 0, nSlots_ = 0;
    int tag_ = 0;
};

}  // namespace vela::parallel
