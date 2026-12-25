// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// `vela ensemble`: runs many independent cases at once in one process, so
// that small cases share one GPU. Each case runs on its own host thread with
// its own CUDA stream (the per-thread default stream), its own memory pools,
// graph caches and notices; nothing numerical is shared, so every case gives
// the bytes it gives when run alone.
//
//   vela ensemble [-jobs <n>] [-log <name>] [-caseList <file>] [-strict]
//                 [-notices all] [-solver <application>] <case>...

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <streambuf>
#include <string>
#include <thread>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "solver_main.hpp"
#include "vela/core/case_local.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/core/memory.hpp"

namespace vela::apps {

// A stream buffer for std::cout / std::cerr that sends what a thread writes
// to that thread's case log (the process's own stream for other threads).
class ThreadRoutingBuf : public std::streambuf {
public:
    explicit ThreadRoutingBuf(std::streambuf* fallback) : fallback_(fallback) {}
    static std::streambuf*& target() {
        static thread_local std::streambuf* t = nullptr;
        return t;
    }
    std::streambuf* fallback() const { return fallback_; }

protected:
    int_type overflow(int_type c) override {
        if (traits_type::eq_int_type(c, traits_type::eof())) return traits_type::not_eof(c);
        return dest()->sputc(traits_type::to_char_type(c));
    }
    std::streamsize xsputn(const char* s, std::streamsize n) override { return dest()->sputn(s, n); }
    int sync() override { return dest()->pubsync(); }

private:
    std::streambuf* dest() const { return target() ? target() : fallback_; }
    std::streambuf* fallback_;
};

struct EnsembleOptions {
    std::vector<std::string> cases;
    int jobs = 0;  // 0: all cases at once, at most 8
    std::string logName = "log.vela";
    Options base;  // -strict, -notices, -solver
};

inline bool parseEnsembleOptions(const std::vector<std::string>& args, EnsembleOptions& e) {
    auto bad = [](const std::string& msg) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela ensemble):\n" << msg << "\n";
        return false;
    };
    for (std::size_t i = 0; i < args.size(); ++i) {
        std::string a = args[i];
        if (a.size() > 2 && a[0] == '-' && a[1] == '-') a.erase(0, 1);
        auto value = [&](std::string& v) {
            if (i + 1 >= args.size()) return false;
            v = args[++i];
            return true;
        };
        std::string v;
        if (a == "-help") {
            std::cout << "Usage: vela ensemble [options] <case>...\n\n"
                         "Runs independent cases at the same time in one process (one GPU), each\n"
                         "with the solver its controlDict names. Each case writes its log to\n"
                         "<case>/<log name>; results are those of running the case alone.\n\n"
                         "Options:\n"
                         "  -jobs <n>          cases running at once (default: all, at most 8)\n"
                         "  -log <name>        log file name in each case (default log.vela)\n"
                         "  -caseList <file>   read case directories from a file, one per line\n"
                         "  -solver <app>      run every case with this application\n"
                         "  -strict            stop a case if any setting is ignored or unread\n"
                         "  -notices all       also list defaulted settings and unused entries\n";
            e.cases.clear();
            e.jobs = -1;
            return true;
        } else if (a == "-jobs") {
            if (!value(v)) return bad("-jobs needs a number");
            try {
                e.jobs = std::stoi(v);
            } catch (const std::exception&) {
                return bad("-jobs needs a number, not " + v);
            }
            if (e.jobs < 1) return bad("-jobs must be at least 1");
        } else if (a == "-log") {
            if (!value(e.logName) || e.logName.empty() || e.logName.find('/') != std::string::npos)
                return bad("-log needs a file name");
        } else if (a == "-caseList") {
            if (!value(v)) return bad("-caseList needs a file");
            std::ifstream in(v);
            if (!in) return bad("cannot read case list " + v);
            std::string line;
            while (std::getline(in, line)) {
                const auto b = line.find_first_not_of(" \t\r");
                if (b == std::string::npos || line[b] == '#') continue;
                const auto f = line.find_last_not_of(" \t\r");
                e.cases.push_back(line.substr(b, f - b + 1));
            }
        } else if (a == "-solver") {
            if (!value(e.base.solver)) return bad("-solver needs an application name");
        } else if (a == "-strict") {
            e.base.strict = true;
        } else if (a == "-notices") {
            if (!value(v) || (v != "all" && v != "default")) return bad("-notices takes 'all' or 'default'");
            e.base.noticesAll = v == "all";
        } else if (a == "-parallel") {
            return bad(
                "unsupported [ensemble]: -parallel; an ensemble runs whole cases side by side in one process. "
                "Run decomposed cases on their own with mpirun");
        } else if (!a.empty() && a[0] == '-') {
            return bad("unknown option " + a + " (see vela ensemble -help)");
        } else {
            e.cases.push_back(args[i]);
        }
    }
    if (e.cases.empty()) return bad("no cases given (see vela ensemble -help)");
    return true;
}

// Runs the cases with `runCase` (which runs one case, writing its log to the
// given stream) on a pool of host threads. Returns the largest exit code.
inline int runEnsemble(const std::vector<std::string>& args,
                       const std::function<int(const Options&, std::ostream&)>& runCase) {
    EnsembleOptions e;
    if (!parseEnsembleOptions(args, e)) return 1;
    if (e.jobs < 0) return 0;  // -help
    const int nCases = static_cast<int>(e.cases.size());
    const int jobs = std::min(nCases, e.jobs > 0 ? e.jobs : std::min(nCases, 8));

    // Route stray std::cout / std::cerr output of a case to its log.
    static ThreadRoutingBuf outRouter(std::cout.rdbuf()), errRouter(std::cerr.rdbuf());
    std::cout.rdbuf(&outRouter);
    std::cerr.rdbuf(&errRouter);
    // Host threads are shared among the cases (unless OMP_NUM_THREADS is set).
    setHostProcessesOnNode(jobs);
#if defined(_OPENMP)
    const int ompThreads = std::getenv("OMP_NUM_THREADS") ? 0 : std::max(1, omp_get_num_procs() / jobs);
#endif

    struct Result {
        std::string application;
        int code = -1;
        double seconds = 0;
    };
    std::vector<Result> results(nCases);
    std::atomic<int> next{0};
    std::mutex progress;
    std::ostream console(outRouter.fallback());
    console << "vela ensemble: " << nCases << " case" << (nCases == 1 ? "" : "s") << ", " << jobs << " at once ("
            << mem::backendName() << ")\n";
#if defined(_OPENMP)
    // The sums of OpenMP reductions depend on the number of threads.
    console << "  CPU backend: " << (ompThreads > 0 ? ompThreads : omp_get_max_threads())
            << " OpenMP thread(s) per case; a single run matches bit for bit with the same OMP_NUM_THREADS\n";
#endif
    console << std::flush;
    const auto start = std::chrono::steady_clock::now();
    auto worker = [&] {
#if defined(_OPENMP)
        if (ompThreads > 0) omp_set_num_threads(ompThreads);
#endif
        for (int i = next++; i < nCases; i = next++) {
            // The case's own settings (dialect, geometry rules, ...), as when it runs alone.
            CaseFrame frame;
            const CaseFrameScope caseFrame(&frame);
            Options o = e.base;
            o.caseDir = e.cases[i];
            Result& r = results[i];
            const auto t0 = std::chrono::steady_clock::now();
            std::ofstream log(o.caseDir + "/" + e.logName);
            if (!log) {
                std::lock_guard<std::mutex> lock(progress);
                console << "  " << o.caseDir << ": cannot write " << e.logName << "\n" << std::flush;
                r.code = 1;
                continue;
            }
            ThreadRoutingBuf::target() = log.rdbuf();
            try {
                r.application = o.solver.empty() ? io::readControlDict(o.caseDir).application : o.solver;
            } catch (const std::exception&) {
                // runCase reports it.
            }
            r.code = runCase(o, log);
            log << std::flush;
            ThreadRoutingBuf::target() = nullptr;
            r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::lock_guard<std::mutex> lock(progress);
            console << "  " << (r.code == 0 ? "done  " : "FAILED") << " " << o.caseDir << " ("
                    << (r.application.empty() ? "?" : r.application) << ", " << std::fixed << std::setprecision(2)
                    << r.seconds << " s)\n"
                    << std::defaultfloat << std::flush;
        }
    };
    std::vector<std::thread> pool;
    for (int j = 0; j < jobs; ++j) pool.emplace_back(worker);
    for (auto& t : pool) t.join();
    const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout.rdbuf(outRouter.fallback());
    std::cerr.rdbuf(errRouter.fallback());

    int worst = 0, failed = 0;
    double serial = 0;
    for (const Result& r : results) {
        worst = std::max(worst, r.code);
        failed += r.code != 0;
        serial += r.seconds;
    }
    std::cout << "vela ensemble: " << (nCases - failed) << " of " << nCases << " cases finished in " << std::fixed
              << std::setprecision(2) << total << " s (sum of case times " << serial << " s)" << std::defaultfloat
              << "\n";
    if (failed) {
        std::cout << "failed:";
        for (int i = 0; i < nCases; ++i)
            if (results[i].code != 0) std::cout << " " << e.cases[i];
        std::cout << " (see each case's " << e.logName << ")\n";
    }
    return worst;
}

}  // namespace vela::apps
