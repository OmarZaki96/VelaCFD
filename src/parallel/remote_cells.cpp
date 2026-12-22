// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/remote_cells.hpp"

#include <cstring>
#include <stdexcept>

#include "vela/core/memory.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

RemoteCells::RemoteCells(std::vector<std::vector<label>> sendCells, std::vector<label> recvCount, label nCells, int tag)
    : send_(std::move(sendCells)), recvCount_(std::move(recvCount)), nCells_(nCells), tag_(tag) {
    if (send_.size() != recvCount_.size())
        throw std::logic_error("RemoteCells: one send list and one receive count per processor expected");
    recvStart_.assign(recvCount_.size() + 1, 0);
    for (std::size_t r = 0; r < recvCount_.size(); ++r) recvStart_[r + 1] = recvStart_[r] + recvCount_[r];
    nSlots_ = recvStart_.back();
}

void RemoteCells::fetchBytes(const void* x, std::size_t bytes, void* slots, bool host) const {
    const std::size_t nr = send_.size();
    std::vector<unsigned char> own;
    const unsigned char* src = static_cast<const unsigned char*>(x);
    bool anySend = false;
    for (const auto& s : send_) anySend = anySend || !s.empty();
    if (anySend && !host) {
        own.resize(static_cast<std::size_t>(nCells_) * bytes);
        mem::copyBackendToHost(own.data(), x, own.size());
        src = own.data();
    }
    std::vector<std::vector<unsigned char>> out(nr);
    for (std::size_t r = 0; r < nr; ++r) {
        out[r].resize(send_[r].size() * bytes);
        for (std::size_t i = 0; i < send_[r].size(); ++i)
            std::memcpy(out[r].data() + i * bytes, src + static_cast<std::size_t>(send_[r][i]) * bytes, bytes);
    }
    std::vector<unsigned char> in(static_cast<std::size_t>(nSlots_) * bytes);
    {
        Exchange ex;
        for (std::size_t r = 0; r < nr; ++r)
            if (recvCount_[r] > 0)
                ex.receive(static_cast<int>(r), tag_, in.data() + static_cast<std::size_t>(recvStart_[r]) * bytes,
                           static_cast<std::size_t>(recvCount_[r]) * bytes);
        for (std::size_t r = 0; r < nr; ++r)
            if (!out[r].empty()) ex.send(static_cast<int>(r), tag_, out[r].data(), out[r].size());
        ex.waitAll();
    }
    if (in.empty()) return;
    if (host)
        std::memcpy(slots, in.data(), in.size());
    else
        mem::copyHostToBackend(slots, in.data(), in.size());
}

}  // namespace vela::parallel
