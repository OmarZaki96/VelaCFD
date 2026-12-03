// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Command line shared by `vela` and the solver executables (OpenFOAM style,
// single or double dash):
//   -case <dir>        case directory (default: current directory)
//   -notices all       also list defaulted settings and unused entries
//   -strict            stop if any setting is ignored or unread
//   -parallel          decomposed run: mpirun -np <n> <solver> -parallel
//   -help, -version

#include <cstring>
#include <exception>
#include <iostream>
#include <string>

#include "vela/core/memory.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

#ifndef VELA_VERSION_STRING
#define VELA_VERSION_STRING "unknown"
#endif

namespace vela::apps {

struct Options {
    std::string caseDir = ".";
    std::string solver;  // vela -solver <application>
    bool noticesAll = false;
    bool strict = false;
    bool parallel = false;
    bool help = false;
    bool version = false;
};

inline bool isOpt(const char* arg, const char* name) {
    if (arg[0] != '-') return false;
    const char* a = arg[1] == '-' ? arg + 2 : arg + 1;
    return !std::strcmp(a, name);
}

// Parses the options. Returns false (after printing a message) on error.
inline bool parseOptions(int argc, char** argv, const char* name, bool allowSolver, Options& o) {
    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        const bool hasValue = i + 1 < argc;
        if (isOpt(a, "case") && hasValue) {
            o.caseDir = argv[++i];
        } else if (allowSolver && isOpt(a, "solver") && hasValue) {
            o.solver = argv[++i];
        } else if (isOpt(a, "notices") && hasValue) {
            const std::string v = argv[++i];
            if (v != "all" && v != "default") {
                std::cerr << name << ": -notices takes 'all' or 'default'\n";
                return false;
            }
            o.noticesAll = v == "all";
        } else if (isOpt(a, "strict")) {
            o.strict = true;
        } else if (isOpt(a, "help") || !std::strcmp(a, "-h")) {
            o.help = true;
        } else if (isOpt(a, "version")) {
            o.version = true;
        } else if (isOpt(a, "parallel")) {
            o.parallel = true;
        } else {
            std::cerr << name << ": unknown option " << a << " (see -help)\n";
            return false;
        }
    }
    return true;
}

inline const char* commonUsage() {
    return "  -case <dir>      case directory (default: the current directory)\n"
           "  -notices all     also list defaulted settings and entries this run does not use\n"
           "  -strict          stop if any setting is ignored or not read (useful in scripts and CI)\n"
           "  -parallel        run a decomposePar case, one process per processor directory and GPU:\n"
           "                   mpirun -np <n> vela -parallel\n"
           "  -help            this text\n"
           "  -version         print the version\n";
}

inline void printBanner(std::ostream& os, const char* name, const std::string& caseDir) {
    os << "VelaCFD " << VELA_VERSION_STRING << " " << name << " (" << mem::backendName() << " backend)\n"
       << "Case   : " << caseDir << "\n";
    if (parallel::active()) os << "nProcs : " << parallel::nRanks() << "\n";
    os << "\n";
}

// Starts MPI for -parallel. Only rank 0 writes the log (as OpenFOAM's Info);
// errors are printed by whichever rank meets them. Returns false (after a
// message) if -parallel cannot be honoured.
inline bool startParallel(int& argc, char**& argv, const char* name, const Options& o) {
    if (!parallel::init(argc, argv, o.parallel)) {
        std::cerr << "--> VelaCFD FATAL ERROR (" << name
                  << "):\nunsupported [parallel]: this VelaCFD was built without MPI (VELA_ENABLE_MPI); rebuild with "
                     "an MPI library installed, or run the reconstructed case without -parallel\n";
        return false;
    }
    if (parallel::active()) {
        mem::selectDevice(parallel::localRank());
        mem::shareHostThreads(parallel::localSize());
    }
    if (parallel::active() && !parallel::master()) {
        static std::ostream* null = new std::ostream(nullptr);
        std::cout.rdbuf(null->rdbuf());
    }
    return true;
}

// Reports a fatal error; in a decomposed run the other ranks are stopped.
inline int fatal(const char* name, const std::exception& e, int code, bool noticesAll) {
    std::cout << std::flush;
    io::notices().print(std::cerr, noticesAll);
    std::cerr << "\n--> VelaCFD FATAL ERROR (" << name << ")";
    if (parallel::active() && parallel::nRanks() > 1) std::cerr << " on processor " << parallel::myRank();
    std::cerr << ":\n" << e.what() << "\n" << std::flush;
    if (parallel::active() && parallel::nRanks() > 1) parallel::abort(code);
    return code;
}

// Runs `Solver` on the case, reporting errors as OpenFOAM does.
template <class Solver>
int runSolver(const Options& o, const char* name) {
    io::notices().setShowAll(o.noticesAll);
    io::notices().setStrict(o.strict);
    try {
        Solver solver(o.caseDir, std::cout);
        return solver.run();
    } catch (const io::UnsupportedError& e) {
        return fatal(name, e, 2, o.noticesAll);
    } catch (const std::exception& e) {
        return fatal(name, e, 1, o.noticesAll);
    }
}

template <class Solver>
int solverMain(int argc, char** argv, const char* name, const char* description) {
    Options o;
    if (!parseOptions(argc, argv, name, false, o)) return 1;
    if (o.version) {
        std::cout << "VelaCFD " << VELA_VERSION_STRING << "\n";
        return 0;
    }
    if (o.help) {
        std::cout << "Usage: " << name << " [options]\n\n"
                  << description << "\n\nOptions:\n"
                  << commonUsage() << "\nThe `vela` command picks the solver from controlDict; see vela -help.\n";
        return 0;
    }
    if (!startParallel(argc, argv, name, o)) return 2;
    printBanner(std::cout, name, o.caseDir);
    return runSolver<Solver>(o, name);
}

}  // namespace vela::apps
