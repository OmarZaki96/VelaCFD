// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Inter-process communication for decomposed (multi-GPU) runs.
//
// One process (MPI rank) per processor directory of a decomposePar case and
// per GPU. Built without MPI (VELA_ENABLE_MPI off) everything here is the
// single-process identity, so serial code can call it unconditionally.
//
// Reductions are deterministic: every rank gathers all ranks' partial values
// and combines them in rank order, so results do not depend on the MPI
// library's reduction tree and are identical on every rank and run to run.

#include <cstddef>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::parallel {

// Starts MPI when the executable was given -parallel (or runs under an MPI
// launcher) and VelaCFD was built with MPI. Safe to call once at start-up;
// returns false if -parallel was requested but MPI is not available.
bool init(int& argc, char**& argv, bool requested);
// The same for a process of a multi-world run (OpenFOAM v2412's -world:
// several cases started together, e.g. `mpirun -app`, each process naming
// its world). MPI is started and split by world name; the ranks, sizes and
// collectives below then refer to the processes of this world only.
// `requested` (-parallel) decomposes the world's case as usual. An empty
// world is init(argc, argv, requested).
bool init(int& argc, char**& argv, bool requested, const std::string& world);
// Ends MPI (no-op otherwise). Called automatically at exit if init started it.
void finalize();
// Aborts all ranks after a fatal error on one of them.
[[noreturn]] void abort(int code);

// True if the run is decomposed (started with -parallel).
bool active();
int myRank();
int nRanks();
inline bool master() { return myRank() == 0; }
// Rank among the processes on this node (picks the GPU).
int localRank();
// Number of processes on this node.
int localSize();
// True if built with MPI support.
bool mpiAvailable();

// ---- multi-world runs (-world) ------------------------------------------
// True if this process was started with -world.
bool multiWorld();
// This process's world name (empty without -world).
const std::string& worldName();
// Rank in MPI_COMM_WORLD (spanning all worlds) of the first process of
// world `name`; -1 if no process named that world.
int worldLeader(const std::string& name);
// Blocking exchange of bytes with the process of global rank `rank` of
// another world: sends `bytes` bytes and returns the message that process
// sends with the same tag (any size). The send is posted first, so two
// processes calling it for each other in any order do not deadlock.
std::vector<unsigned char> interWorldSwap(int rank, int tag, const void* data, std::size_t bytes);
template <class T>
std::vector<T> interWorldSwap(int rank, int tag, const std::vector<T>& send) {
    const std::vector<unsigned char> raw = interWorldSwap(rank, tag, send.data(), send.size() * sizeof(T));
    std::vector<T> out(raw.size() / sizeof(T));
    if (!out.empty()) std::memcpy(static_cast<void*>(out.data()), raw.data(), out.size() * sizeof(T));
    return out;
}
// True if the MPI library can read and write GPU memory directly.
bool cudaAware();

// Runs `work` on this process alone: until it returns, the run looks serial
// to it (not active, one rank, collectives return their own value). For a
// utility that one process runs while the others wait.
int runAlone(const std::function<int()>& work);

// ---- deterministic reductions (all ranks receive the result) -----------
scalar sum(scalar local);
long long sum(long long local);
scalar max(scalar local);
scalar min(scalar local);
bool any(bool local);
// Element-wise maximum of a byte array over all ranks, in place.
void maxBytes(unsigned char* values, std::size_t n);
// Element-wise sum of n values (in place).
void sum(scalar* values, int n);
void max(scalar* values, int n);

// ---- collectives --------------------------------------------------------
void barrier();
// Values of every rank, in rank order.
std::vector<long long> allGather(long long local);
// Every rank's values concatenated in rank order (counts may differ);
// counts, if given, receives each rank's count.
std::vector<scalar> allGatherv(const std::vector<scalar>& local, std::vector<int>* counts = nullptr);
// Every rank's bytes concatenated in rank order; byteCounts, if given,
// receives each rank's byte count.
std::vector<unsigned char> allGathervBytes(const void* local, std::size_t bytes,
                                           std::vector<long long>* byteCounts = nullptr);
// The same for a vector of any trivially copyable type (counts in elements).
template <class T>
std::vector<T> allGathervOf(const std::vector<T>& local, std::vector<int>* counts = nullptr) {
    std::vector<long long> bc;
    const std::vector<unsigned char> b = allGathervBytes(local.data(), local.size() * sizeof(T), &bc);
    std::vector<T> all(b.size() / sizeof(T));
    if (!b.empty()) std::memcpy(all.data(), b.data(), b.size());
    if (counts) {
        counts->clear();
        for (long long c : bc) counts->push_back(static_cast<int>(c / static_cast<long long>(sizeof(T))));
    }
    return all;
}
// Every rank's bytes concatenated in rank order on the master only (the
// other ranks get nothing); byteCounts, if given, the same on the master.
std::vector<unsigned char> gathervBytes(const void* local, std::size_t bytes,
                                        std::vector<long long>* byteCounts = nullptr);
template <class T>
std::vector<T> gathervOf(const std::vector<T>& local, std::vector<int>* counts = nullptr) {
    std::vector<long long> bc;
    const std::vector<unsigned char> b = gathervBytes(local.data(), local.size() * sizeof(T), &bc);
    std::vector<T> all(b.size() / sizeof(T));
    if (!b.empty()) std::memcpy(all.data(), b.data(), b.size());
    if (counts) {
        counts->clear();
        for (long long c : bc) counts->push_back(static_cast<int>(c / static_cast<long long>(sizeof(T))));
    }
    return all;
}
// OpenFOAM's gSum of each entry over the ranks, in the order of its tree
// reduction (rank p adds what rank p + 2^j holds, j = 0, 1, ...): every
// rank gets rank 0's result. Serial runs return `mine`.
inline std::vector<double> treeSum(const std::vector<double>& mine) {
    if (!active()) return mine;
    const std::size_t n = mine.size();
    std::vector<double> all = allGathervOf(mine);
    const std::size_t np = n ? all.size() / n : 0;
    for (std::size_t step = 1; step < np; step *= 2)
        for (std::size_t q = 0; q + step < np; q += 2 * step)
            for (std::size_t j = 0; j < n; ++j) all[q * n + j] = all[q * n + j] + all[(q + step) * n + j];
    return std::vector<double>(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n));
}
// Broadcast from rank 0.
void broadcast(std::string& s);
void broadcastBytes(void* data, std::size_t bytes);
void broadcast(scalar* values, int n);

// ---- point to point -----------------------------------------------------
// Non-blocking exchange of raw buffers with neighbouring ranks. Buffers are
// host memory, or device memory when cudaAware(). Requests complete in
// waitAll().
class Exchange {
public:
    Exchange() = default;
    ~Exchange();
    Exchange(const Exchange&) = delete;
    Exchange& operator=(const Exchange&) = delete;

    void send(int rank, int tag, const void* data, std::size_t bytes);
    void receive(int rank, int tag, void* data, std::size_t bytes);
    void waitAll();
    bool pending() const { return !requests_.empty(); }

private:
    std::vector<void*> requests_;  // MPI_Request*, opaque here
};

// Blocking send/receive of a host vector between two ranks (setup code).
template <class T>
std::vector<T> swap(int rank, int tag, const std::vector<T>& send, std::size_t receiveCount) {
    std::vector<T> recv(receiveCount);
    Exchange ex;
    ex.receive(rank, tag, recv.data(), receiveCount * sizeof(T));
    ex.send(rank, tag, send.data(), send.size() * sizeof(T));
    ex.waitAll();
    return recv;
}

// ---- device-resident exchanges (GPU communication library) --------------
// Starts NCCL (loaded at run time from libnccl.so.2) for a decomposed run on
// GPUs, after the device is selected: halo exchanges and the reductions of
// the linear solvers then run on the device, queued on the current stream
// without host waits, and solver loops are recorded as CUDA graphs. Off
// with VELA_NCCL=0, and when NCCL cannot be loaded or started (the run then
// exchanges through MPI). Every process must call it. Returns a line for
// the log saying which path is used.
std::string initDeviceComm();
// True once initDeviceComm() has started NCCL.
bool deviceComm();

// One message of deviceExchange(): device memory sent to or received from
// rank `rank`.
struct DeviceTransfer {
    int rank = 0;
    bool send = false;
    void* data = nullptr;
    std::size_t bytes = 0;
};
// Queues the transfers as one group on the backend's current stream (no
// host wait; recordable in a CUDA graph). Messages between the same two
// processes are matched in the order they are listed, so both sides must
// list them in the same order. Requires deviceComm().
void deviceExchange(const std::vector<DeviceTransfer>& transfers);
// Same, queued on `stream` (a cudaStream_t) instead of the current stream.
void deviceExchangeOn(const std::vector<DeviceTransfer>& transfers, void* stream);

}  // namespace vela::parallel
