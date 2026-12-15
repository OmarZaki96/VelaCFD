// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Device-resident exchanges of decomposed runs through NCCL.
//
// NCCL is loaded at run time (dlopen of libnccl.so.2), so building VelaCFD
// needs neither NCCL's headers nor its library, and a binary built anywhere
// uses NCCL wherever it is installed. Only the few entry points below are
// used; their C signatures have been stable since NCCL 2.0 (p2p send and
// receive since 2.7).
//
// Halo exchanges become grouped ncclSend/ncclRecv on the current stream.
// Global sums gather every process's partial values with ncclAllGather and
// add them in rank order on the device, exactly as the MPI path does on the
// host, so results are bit-identical with and without NCCL. Neither waits
// for the host, so solver loops containing them are recorded as CUDA graphs.

#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/distributed.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/parallel/comm.hpp"

#if defined(VELA_ENABLE_CUDA) && defined(VELA_ENABLE_MPI) && defined(__linux__)
#define VELA_DEVICE_COMM 1
#include <dlfcn.h>
#endif

namespace vela::parallel {

#if defined(VELA_DEVICE_COMM)
namespace {

// ---- the part of nccl.h used here ----------------------------------------
using ncclResult = int;  // ncclSuccess = 0
using ncclComm = void*;
struct ncclUniqueId {
    char internal[128];
};
constexpr int ncclInt8 = 0;
constexpr int ncclFloat64 = 8;
constexpr int ncclFloat32 = 7;

struct Nccl {
    void* lib = nullptr;
    ncclResult (*getVersion)(int*) = nullptr;
    ncclResult (*getUniqueId)(ncclUniqueId*) = nullptr;
    ncclResult (*commInitRank)(ncclComm*, int, ncclUniqueId, int) = nullptr;
    ncclResult (*allGather)(const void*, void*, std::size_t, int, ncclComm, cudaStream_t) = nullptr;
    ncclResult (*broadcast)(const void*, void*, std::size_t, int, int, ncclComm, cudaStream_t) = nullptr;
    ncclResult (*send)(const void*, std::size_t, int, int, ncclComm, cudaStream_t) = nullptr;
    ncclResult (*recv)(void*, std::size_t, int, int, ncclComm, cudaStream_t) = nullptr;
    ncclResult (*groupStart)() = nullptr;
    ncclResult (*groupEnd)() = nullptr;
    const char* (*errorString)(ncclResult) = nullptr;
    ncclComm comm = nullptr;
    int version = 0;
};

Nccl& nccl() {
    static Nccl n;
    return n;
}

template <class F>
bool loadSymbol(void* lib, const char* name, F& f) {
    f = reinterpret_cast<F>(dlsym(lib, name));
    return f != nullptr;
}

// Loads libnccl; returns an empty string or the reason it failed.
std::string loadNccl() {
    Nccl& n = nccl();
    const char* names[] = {"libnccl.so.2", "libnccl.so"};
    for (const char* name : names) {
        n.lib = dlopen(name, RTLD_NOW | RTLD_LOCAL);
        if (n.lib) break;
    }
    if (!n.lib) return "libnccl.so.2 not found";
    const bool ok =
        loadSymbol(n.lib, "ncclGetVersion", n.getVersion) && loadSymbol(n.lib, "ncclGetUniqueId", n.getUniqueId) &&
        loadSymbol(n.lib, "ncclCommInitRank", n.commInitRank) && loadSymbol(n.lib, "ncclAllGather", n.allGather) &&
        loadSymbol(n.lib, "ncclBroadcast", n.broadcast) && loadSymbol(n.lib, "ncclSend", n.send) &&
        loadSymbol(n.lib, "ncclRecv", n.recv) && loadSymbol(n.lib, "ncclGroupStart", n.groupStart) &&
        loadSymbol(n.lib, "ncclGroupEnd", n.groupEnd) && loadSymbol(n.lib, "ncclGetErrorString", n.errorString);
    if (!ok) return "libnccl.so.2 lacks ncclSend/ncclRecv (NCCL 2.7 or later is needed)";
    if (n.getVersion(&n.version) != 0) return "ncclGetVersion failed";
    if (n.version < 2700) return "NCCL " + std::to_string(n.version) + " is older than 2.7";
    return {};
}

void check(ncclResult r, const char* what) {
    if (r != 0) {
        throw std::runtime_error(std::string("NCCL ") + what + " failed: " + nccl().errorString(r));
    }
}

int scalarType() { return sizeof(scalar) == sizeof(double) ? ncclFloat64 : ncclFloat32; }

constexpr int maxSumValues = 16;

// Scratch for the gathered partial values of global sums.
scalar* gatherScratch(std::size_t n) {
    static thread_local Array<scalar> buf;
    if (static_cast<std::size_t>(buf.size()) < n) {
        if (detail::capturing()) throw std::logic_error("device sum scratch grown while recording a graph");
        buf = Array<scalar>(static_cast<label>(n));
    }
    return buf.data();
}

// all[r * n + i] summed over r in rank order into v[i] (the order of the
// MPI path's host loop: s = 0; s += v_r).
void addInRankOrder(int n, int nRanks, const scalar* all, scalar* v) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar s = 0;
            for (int r = 0; r < nRanks; ++r) s += all[static_cast<std::size_t>(r) * n + i];
            v[i] = s;
        });
}

void deviceSum(scalar* v, int n, void* stream) {
    if (n <= 0) return;
    if (n > maxSumValues) throw std::logic_error("device global sum of too many values");
    const int p = nRanks();
    scalar* all = gatherScratch(static_cast<std::size_t>(maxSumValues) * p);
    detail::flushDeferredLaunches();  // queued kernels (the partial sums) go first
    ++execCounters().mpiCollectives;
    check(nccl().allGather(v, all, static_cast<std::size_t>(n), scalarType(), nccl().comm,
                           static_cast<cudaStream_t>(stream)),
          "allGather");
    addInRankOrder(n, p, all, v);
}

void deviceGatherv(const scalar* local, scalar* all, const int* counts, void* stream) {
    const int p = nRanks();
    const int me = myRank();
    detail::flushDeferredLaunches();
    ++execCounters().mpiCollectives;
    std::size_t at = 0;
    check(nccl().groupStart(), "groupStart");
    for (int r = 0; r < p; ++r) {
        const std::size_t c = static_cast<std::size_t>(counts[r]);
        if (c > 0) {
            check(nccl().broadcast(r == me ? local : nullptr, all + at, c, scalarType(), r, nccl().comm,
                                   static_cast<cudaStream_t>(stream)),
                  "broadcast");
        }
        at += c;
    }
    check(nccl().groupEnd(), "groupEnd");
}

const dist::DeviceHooks& hooks() {
    static const dist::DeviceHooks h{deviceSum, deviceGatherv};
    return h;
}

// Every process exchanges a word with every other and takes part in one
// all-gather, so NCCL sets up its connections now rather than inside a
// graph recording.
void warmUp() {
    const int p = nRanks();
    Array<scalar> a(static_cast<label>(2 * p)), b(static_cast<label>(2 * p));
    std::vector<DeviceTransfer> t;
    for (int r = 0; r < p; ++r) {
        if (r == myRank()) continue;
        t.push_back({r, false, b.data() + r, sizeof(scalar)});
        t.push_back({r, true, a.data() + r, sizeof(scalar)});
    }
    gatherScratch(static_cast<std::size_t>(maxSumValues) * p);  // allocated before any graph records
    deviceExchange(t);
    deviceSum(a.data(), 1, detail::currentStream());
    mem::synchronize();
}

}  // namespace

bool deviceComm() { return nccl().comm != nullptr; }

std::string initDeviceComm() {
    if (!active() || nRanks() <= 1) return {};
    if (std::string(mem::backendName()) != "cuda") return {};
    // Every process decides the same way: rank 0's result is broadcast.
    char reason[256] = {0};
    if (myRank() == 0) {
        std::string why;
        if (const char* e = std::getenv("VELA_NCCL"); e && std::strcmp(e, "0") == 0) {
            why = "off (VELA_NCCL=0)";
        } else {
            why = loadNccl();
        }
        std::strncpy(reason, why.c_str(), sizeof(reason) - 1);
    }
    broadcastBytes(reason, sizeof(reason));
    if (reason[0] == 0 && myRank() != 0) {
        const std::string why = loadNccl();
        if (!why.empty()) {
            throw std::runtime_error("processor " + std::to_string(myRank()) + ": " + why +
                                     " (rank 0 loaded NCCL; install it on every node or set VELA_NCCL=0)");
        }
    }
    if (reason[0] != 0) {
        return std::string("Exchanges: MPI through host memory (NCCL ") + reason + ")";
    }
    ncclUniqueId id{};
    if (myRank() == 0) check(nccl().getUniqueId(&id), "getUniqueId");
    broadcastBytes(&id, sizeof(id));
    ncclComm comm = nullptr;
    check(nccl().commInitRank(&comm, nRanks(), id, myRank()), "commInitRank");
    nccl().comm = comm;
    warmUp();
    dist::deviceHooks() = &hooks();
    const int v = nccl().version;
    const int major = v >= 10000 ? v / 10000 : v / 1000;
    const int minor = v >= 10000 ? (v / 100) % 100 : (v / 100) % 10;
    const int patch = v % 100;
    return "Exchanges: NCCL " + std::to_string(major) + "." + std::to_string(minor) + "." + std::to_string(patch) +
           " on the device (no host waits; solver loops as CUDA graphs)";
}

void deviceExchange(const std::vector<DeviceTransfer>& transfers) {
    deviceExchangeOn(transfers, detail::currentStream());
}

void deviceExchangeOn(const std::vector<DeviceTransfer>& transfers, void* stream) {
    if (!deviceComm()) throw std::logic_error("parallel::deviceExchange without NCCL");
    if (transfers.empty()) return;
    const cudaStream_t s = static_cast<cudaStream_t>(stream);
    detail::flushDeferredLaunches();  // queued kernels (packing the send buffers) go first
    check(nccl().groupStart(), "groupStart");
    for (const DeviceTransfer& t : transfers) {
        if (t.bytes == 0) continue;
        if (t.send) {
            check(nccl().send(t.data, t.bytes, ncclInt8, t.rank, nccl().comm, s), "send");
        } else {
            check(nccl().recv(t.data, t.bytes, ncclInt8, t.rank, nccl().comm, s), "recv");
        }
    }
    check(nccl().groupEnd(), "groupEnd");
}

#else  // no NCCL support in this build

bool deviceComm() { return false; }
std::string initDeviceComm() { return {}; }
void deviceExchange(const std::vector<DeviceTransfer>&) {
    throw std::logic_error("parallel::deviceExchange: this VelaCFD was built without GPU exchanges");
}
void deviceExchangeOn(const std::vector<DeviceTransfer>&, void*) {
    throw std::logic_error("parallel::deviceExchange: this VelaCFD was built without GPU exchanges");
}

#endif

}  // namespace vela::parallel
