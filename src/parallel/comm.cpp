// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/comm.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

#include "vela/core/distributed.hpp"
#include "vela/core/memory.hpp"

#ifdef VELA_ENABLE_MPI
#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1
#include <mpi.h>
#if __has_include(<mpi-ext.h>)
#include <mpi-ext.h>
#endif
#endif

namespace vela::parallel {

namespace {

// Charges the wall time of an MPI call to execCounters().mpiSeconds.
class MpiTimer {
public:
    MpiTimer() : t0_(std::chrono::steady_clock::now()) {}
    ~MpiTimer() {
        execCounters().mpiSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
    }
    MpiTimer(const MpiTimer&) = delete;
    MpiTimer& operator=(const MpiTimer&) = delete;

private:
    std::chrono::steady_clock::time_point t0_;
};

struct State {
    bool active = false;
    bool startedMpi = false;
    int rank = 0;
    int size = 1;
    int localRank = 0;
    int localSize = 1;
    bool cudaAware = false;
};

State& state() {
    static State s;
    return s;
}

#ifdef VELA_ENABLE_MPI
MPI_Datatype scalarType() { return sizeof(scalar) == sizeof(double) ? MPI_DOUBLE : MPI_FLOAT; }

bool detectCudaAware() {
    if (const char* e = std::getenv("VELA_CUDA_AWARE_MPI")) return std::strcmp(e, "0") != 0;
#if defined(MPIX_CUDA_AWARE_SUPPORT) && MPIX_CUDA_AWARE_SUPPORT
    return MPIX_Query_cuda_support() == 1;
#else
    return false;
#endif
}

// Gathers n values from every rank (rank-major) into all.
template <class T>
void gatherAll(const T* local, int n, std::vector<T>& all, MPI_Datatype type) {
    all.resize(static_cast<std::size_t>(n) * static_cast<std::size_t>(state().size));
    ++execCounters().mpiCollectives;
    MpiTimer timer;
    MPI_Allgather(local, n, type, all.data(), n, type, MPI_COMM_WORLD);
}
#endif

}  // namespace

bool mpiAvailable() {
#ifdef VELA_ENABLE_MPI
    return true;
#else
    return false;
#endif
}

bool init(int& argc, char**& argv, bool requested) {
#ifdef VELA_ENABLE_MPI
    State& s = state();
    if (!requested) return true;
    int initialised = 0;
    MPI_Initialized(&initialised);
    if (!initialised) {
        MPI_Init(&argc, &argv);
        s.startedMpi = true;
        std::atexit([] { finalize(); });
    }
    MPI_Comm_rank(MPI_COMM_WORLD, &s.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &s.size);
    MPI_Comm local;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, s.rank, MPI_INFO_NULL, &local);
    MPI_Comm_rank(local, &s.localRank);
    MPI_Comm_size(local, &s.localSize);
    MPI_Comm_free(&local);
    s.cudaAware = detectCudaAware();
    s.active = true;
    // Linear-solver reductions in the core layer go through this hook.
    if (s.size > 1) {
        dist::sumHook() = [](scalar* v, int n) { sum(v, n); };
        dist::gatherHook() = [](const std::vector<scalar>& v, std::vector<int>* c) { return allGatherv(v, c); };
        dist::rankHook() = [] { return myRank(); };
    }
    return true;
#else
    (void)argc;
    (void)argv;
    return !requested;
#endif
}

void finalize() {
#ifdef VELA_ENABLE_MPI
    State& s = state();
    if (!s.startedMpi) return;
    int finalised = 0;
    MPI_Finalized(&finalised);
    if (!finalised) MPI_Finalize();
    s.startedMpi = false;
#endif
}

void abort(int code) {
#ifdef VELA_ENABLE_MPI
    if (state().active) MPI_Abort(MPI_COMM_WORLD, code);
#endif
    std::exit(code);
}

bool active() { return state().active; }
int myRank() { return state().rank; }
int nRanks() { return state().size; }
int localRank() { return state().localRank; }
int localSize() { return state().localSize; }
bool cudaAware() { return state().cudaAware; }

// ---- reductions ----------------------------------------------------------

void sum(scalar* v, int n) {
#ifdef VELA_ENABLE_MPI
    if (state().size <= 1) return;
    std::vector<scalar> all;
    gatherAll(v, n, all, scalarType());
    for (int i = 0; i < n; ++i) {
        scalar s = 0;
        for (int r = 0; r < state().size; ++r) s += all[static_cast<std::size_t>(r) * n + i];
        v[i] = s;
    }
#else
    (void)v;
    (void)n;
#endif
}

void max(scalar* v, int n) {
#ifdef VELA_ENABLE_MPI
    if (state().size <= 1) return;
    std::vector<scalar> all;
    gatherAll(v, n, all, scalarType());
    for (int i = 0; i < n; ++i) {
        scalar m = all[i];
        for (int r = 1; r < state().size; ++r) m = std::max(m, all[static_cast<std::size_t>(r) * n + i]);
        v[i] = m;
    }
#else
    (void)v;
    (void)n;
#endif
}

scalar sum(scalar local) {
    sum(&local, 1);
    return local;
}

scalar max(scalar local) {
    max(&local, 1);
    return local;
}

scalar min(scalar local) { return -max(-local); }

long long sum(long long local) {
#ifdef VELA_ENABLE_MPI
    if (state().size <= 1) return local;
    long long out = 0;
    ++execCounters().mpiCollectives;
    MpiTimer timer;
    MPI_Allreduce(&local, &out, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);  // integers: exact
    return out;
#else
    return local;
#endif
}

bool any(bool local) { return sum(static_cast<long long>(local ? 1 : 0)) > 0; }

std::vector<long long> allGather(long long local) {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) {
        std::vector<long long> all;
        gatherAll(&local, 1, all, MPI_LONG_LONG);
        return all;
    }
#endif
    return {local};
}

std::vector<scalar> allGatherv(const std::vector<scalar>& local, std::vector<int>* counts) {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) {
        const int n = static_cast<int>(local.size());
        std::vector<int> cnt;
        gatherAll(&n, 1, cnt, MPI_INT);
        std::vector<int> displ(cnt.size(), 0);
        for (std::size_t r = 1; r < cnt.size(); ++r) displ[r] = displ[r - 1] + cnt[r - 1];
        std::vector<scalar> all(static_cast<std::size_t>(displ.back() + cnt.back()));
        ++execCounters().mpiCollectives;
        MpiTimer timer;
        MPI_Allgatherv(local.data(), n, scalarType(), all.data(), cnt.data(), displ.data(), scalarType(),
                       MPI_COMM_WORLD);
        if (counts) *counts = cnt;
        return all;
    }
#endif
    if (counts) *counts = {static_cast<int>(local.size())};
    return local;
}

std::vector<unsigned char> allGathervBytes(const void* local, std::size_t bytes, std::vector<long long>* byteCounts) {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) {
        const int n = static_cast<int>(bytes);
        std::vector<int> cnt;
        gatherAll(&n, 1, cnt, MPI_INT);
        std::vector<int> displ(cnt.size(), 0);
        for (std::size_t r = 1; r < cnt.size(); ++r) displ[r] = displ[r - 1] + cnt[r - 1];
        std::vector<unsigned char> all(static_cast<std::size_t>(displ.back() + cnt.back()));
        ++execCounters().mpiCollectives;
        MpiTimer timer;
        MPI_Allgatherv(local, n, MPI_BYTE, all.data(), cnt.data(), displ.data(), MPI_BYTE, MPI_COMM_WORLD);
        if (byteCounts) byteCounts->assign(cnt.begin(), cnt.end());
        return all;
    }
#endif
    if (byteCounts) *byteCounts = {static_cast<long long>(bytes)};
    const auto* p = static_cast<const unsigned char*>(local);
    return std::vector<unsigned char>(p, p + bytes);
}

void barrier() {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) MPI_Barrier(MPI_COMM_WORLD);
#endif
}

void broadcast(std::string& s) {
#ifdef VELA_ENABLE_MPI
    if (state().size <= 1) return;
    long long n = static_cast<long long>(s.size());
    MPI_Bcast(&n, 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    s.resize(static_cast<std::size_t>(n));
    MPI_Bcast(s.data(), static_cast<int>(n), MPI_CHAR, 0, MPI_COMM_WORLD);
#else
    (void)s;
#endif
}

void broadcastBytes(void* data, std::size_t bytes) {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) MPI_Bcast(data, static_cast<int>(bytes), MPI_BYTE, 0, MPI_COMM_WORLD);
#else
    (void)data;
    (void)bytes;
#endif
}

void broadcast(scalar* v, int n) {
#ifdef VELA_ENABLE_MPI
    if (state().size > 1) MPI_Bcast(v, n, scalarType(), 0, MPI_COMM_WORLD);
#else
    (void)v;
    (void)n;
#endif
}

// ---- point to point ---------------------------------------------------------

Exchange::~Exchange() {
    if (!requests_.empty()) {
        try {
            waitAll();
        } catch (...) {
        }
    }
}

void Exchange::send(int rank, int tag, const void* data, std::size_t bytes) {
#ifdef VELA_ENABLE_MPI
    auto* req = new MPI_Request;
    MPI_Isend(const_cast<void*>(data), static_cast<int>(bytes), MPI_BYTE, rank, tag, MPI_COMM_WORLD, req);
    requests_.push_back(req);
#else
    (void)rank;
    (void)tag;
    (void)data;
    (void)bytes;
    throw std::logic_error("parallel::Exchange::send: VelaCFD was built without MPI");
#endif
}

void Exchange::receive(int rank, int tag, void* data, std::size_t bytes) {
#ifdef VELA_ENABLE_MPI
    auto* req = new MPI_Request;
    MPI_Irecv(data, static_cast<int>(bytes), MPI_BYTE, rank, tag, MPI_COMM_WORLD, req);
    requests_.push_back(req);
#else
    (void)rank;
    (void)tag;
    (void)data;
    (void)bytes;
    throw std::logic_error("parallel::Exchange::receive: VelaCFD was built without MPI");
#endif
}

void Exchange::waitAll() {
#ifdef VELA_ENABLE_MPI
    std::vector<MPI_Request> reqs;
    reqs.reserve(requests_.size());
    for (void* r : requests_) reqs.push_back(*static_cast<MPI_Request*>(r));
    MpiTimer timer;
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
    for (void* r : requests_) delete static_cast<MPI_Request*>(r);
#endif
    requests_.clear();
}

}  // namespace vela::parallel
