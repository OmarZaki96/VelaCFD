// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Command line shared by `vela` and the solver executables (OpenFOAM style,
// single or double dash):
//   -case <dir>        case directory (default: current directory)
//   -notices all       also list defaulted settings and unused entries
//   -strict            stop if any setting is ignored or unread
//   -parallel          decomposed run: mpirun -np <n> <solver> -parallel
//   -fileHandler <uncollated|masterUncollated|collated>, -ioRanks '(0 r ...)',
//   -roots '("dir" ...)'  decomposed file layout (see io/file_handler.hpp)
//   -postProcess       run the function objects on existing time directories
//                      (-time <list>, -latestTime, -noZero select them)
//   -help, -version

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/incompressible.hpp"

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
    std::string world;  // -world <name> (multi-world runs)
    bool help = false;
    bool version = false;
    bool postProcess = false;
    bool fieldsOption = false;  // -field/-fields given
    std::string time;  // -time: comma-separated times and ranges (a:b, :b, a:)
    bool latestTime = false, noZero = false;
    std::vector<std::string> funcs;  // -func / -funcs: function objects to run instead of controlDict's
    std::string dict;                // -dict: file whose `functions` replace controlDict's
    // Application-specific switches (potentialFoam's -writep, -writephi,
    // -writePhi, -initialiseUBCs, -withFunctionObjects; -pName <name>).
    std::vector<std::string> appFlags;
    std::string pName;
    std::string cloud;  // -cloud <name> (Lagrangian solvers)
};

// Splits a -funcs list "(mag(U) flowRatePatch(name=outlet))" at top-level
// whitespace; a quoted entry ("grad(U)") is one entry, without its quotes
// (OpenFOAM reads the list as tokens, strings quoted).
inline std::vector<std::string> splitFuncs(const std::string& text) {
    std::string s = text;
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) s.erase(s.begin());
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
    if (s.size() >= 2 && s.front() == '(' && s.back() == ')') s = s.substr(1, s.size() - 2);
    std::vector<std::string> out;
    std::string item;
    int depth = 0;
    bool quoted = false;
    for (char ch : s) {
        if (ch == '"') {
            quoted = !quoted;
            continue;
        }
        if (quoted) {
            item += ch;
            continue;
        }
        if (ch == '(') ++depth;
        if (ch == ')') --depth;
        if (depth == 0 && std::isspace(static_cast<unsigned char>(ch))) {
            if (!item.empty()) out.push_back(item);
            item.clear();
        } else {
            item += ch;
        }
    }
    if (!item.empty()) out.push_back(item);
    return out;
}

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
        } else if (isOpt(a, "world") && hasValue) {
            o.world = argv[++i];
        } else if (isOpt(a, "postProcess")) {
            o.postProcess = true;
        } else if (isOpt(a, "time") && hasValue) {
            o.time = argv[++i];
        } else if (isOpt(a, "latestTime")) {
            o.latestTime = true;
        } else if (isOpt(a, "noZero")) {
            o.noZero = true;
        } else if (isOpt(a, "func") && hasValue) {
            o.funcs.push_back(argv[++i]);
        } else if (isOpt(a, "dict") && hasValue) {
            o.dict = argv[++i];
        } else if (isOpt(a, "funcs") && hasValue) {
            for (const auto& f : splitFuncs(argv[++i])) o.funcs.push_back(f);
        } else if ((isOpt(a, "field") || isOpt(a, "fields")) && hasValue) {
            // (OpenFOAM's solvers take them with -postProcess and use them
            // only in the standalone postProcess: the solver reads its own
            // fields.)
            o.fieldsOption = true;
            ++i;
        } else if (allowSolver && (isOpt(a, "writep") || isOpt(a, "writephi") || isOpt(a, "writePhi") ||
                                   isOpt(a, "initialiseUBCs") || isOpt(a, "withFunctionObjects") ||
                                   isOpt(a, "functionObjects") || isOpt(a, "checkAMI") || isOpt(a, "overwrite"))) {
            o.appFlags.push_back(a[1] == '-' ? a + 2 : a + 1);
        } else if (allowSolver && isOpt(a, "pName") && hasValue) {
            o.pName = argv[++i];
        } else if (isOpt(a, "cloud") && hasValue) {
            o.cloud = argv[++i];
        } else if (isOpt(a, "decomposeParDict") && hasValue) {
            // (OpenFOAM's tutorial scripts pass it to parallel solver runs;
            // the processor directories are read, so it changes nothing.)
            ++i;
        } else {
            std::cerr << name << ": unknown option " << a << " (see -help)\n";
            return false;
        }
    }
    if (o.fieldsOption && !o.postProcess) {
        std::cerr << name << ": -field and -fields go with -postProcess\n";
        return false;
    }
    if ((!o.funcs.empty() || !o.dict.empty()) && !o.postProcess) {
        std::cerr << name << ": -func, -funcs and -dict go with -postProcess\n";
        return false;
    }
    return true;
}

inline const char* commonUsage() {
    return "  -case <dir>      case directory (default: the current directory)\n"
           "  -notices all     also list defaulted settings and entries this run does not use\n"
           "  -strict          stop if any setting is ignored or not read (useful in scripts and CI)\n"
           "  -parallel        run a decomposePar case, one process per processor directory and GPU:\n"
           "                   mpirun -np <n> vela -parallel\n"
           "  -decomposeParDict <file>  accepted for OpenFOAM scripts; not needed (the processor\n"
           "                   directories are read)\n"
           "  -fileHandler <h> decomposed files: uncollated (processor<N>/, default), masterUncollated or\n"
           "                   collated (processors<n>/, one file per object); -ioRanks '(0 r ...)' groups\n"
           "                   the collated files, -roots '(\"dir\" ...)' gives the case roots of ranks 1, 2, ...\n"
           "  -world <name>    one case of a multi-world run (OpenFOAM v2412 mappedMixedField with\n"
           "                   sampleWorld): mpirun -app <schema>, one line per world, e.g.\n"
           "                   -np 1 vela -case left -world left\n"
           "  -postProcess     run the controlDict function objects on existing time directories\n"
           "                   without solving; select times with -time <t1,t2,a:b>, -latestTime,\n"
           "                   -noZero (default: all times)\n"
           "  -func <call>     with -postProcess: run this function object instead of controlDict's,\n"
           "                   e.g. -func 'mag(U)' or -func 'flowRatePatch(name=outlet)'\n"
           "  -funcs <list>    with -postProcess: several, e.g. -funcs '(vorticity mag(U))'\n"
           "  -dict <file>     with -postProcess: run the `functions` of this file (e.g. system/preProcess)\n"
           "  -fields <list>   with -postProcess: accepted, as OpenFOAM's solvers (they read their own fields)\n"
           "  -cloud <name>    Lagrangian solvers: the cloud (default kinematicCloud)\n"
           "  -help            this text\n"
           "  -version         print the version\n";
}

// How the processes of a decomposed run exchange data (set by startParallel).
inline std::string& exchangeLine() {
    static std::string s;
    return s;
}

inline void printBanner(std::ostream& os, const char* name, const std::string& caseDir) {
    os << "VelaCFD " << VELA_VERSION_STRING << " " << name << " (" << mem::backendName() << " backend)\n"
       << "Case   : " << caseDir << "\n";
    if (parallel::multiWorld()) os << "World  : " << parallel::worldName() << "\n";
    if (parallel::active()) os << "nProcs : " << parallel::nRanks() << "\n";
    if (!exchangeLine().empty()) os << exchangeLine() << "\n";
    os << "\n";
}

// Starts MPI for -parallel. Only rank 0 writes the log (as OpenFOAM's Info);
// errors are printed by whichever rank meets them. Returns false (after a
// message) if -parallel cannot be honoured.
inline bool startParallel(int& argc, char**& argv, const char* name, const Options& o) {
    bool started = false;
    try {
        started = parallel::init(argc, argv, o.parallel, o.world);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (" << name << "):\n" << e.what() << "\n";
        parallel::abort(1);
    }
    if (!started) {
        std::cerr << "--> VelaCFD FATAL ERROR (" << name
                  << "):\nunsupported [parallel]: this VelaCFD was built without MPI (VELA_ENABLE_MPI); rebuild with "
                     "an MPI library installed, or run the reconstructed case without -parallel"
                  << (o.world.empty() ? "" : " (and without -world)") << "\n";
        return false;
    }
    if (parallel::active() || parallel::multiWorld()) {
        mem::selectDevice(parallel::localRank());
        mem::shareHostThreads(parallel::localSize());
    }
    if (parallel::active()) exchangeLine() = parallel::initDeviceComm();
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
    // A multi-world run stops every world (the others would wait for this
    // one's exchanges forever).
    if ((parallel::active() && parallel::nRanks() > 1) || parallel::multiWorld()) parallel::abort(code);
    return code;
}

// Time directories chosen by -time / -latestTime / -noZero (all by default).
inline std::vector<std::string> selectTimes(const Options& o) {
    const io::Case c(o.caseDir);
    const std::vector<io::TimeDir> all = io::listTimes(c.dataDir());
    std::vector<std::string> out;
    auto close = [](double a, double b) { return std::abs(a - b) <= 1e-12 * std::max(1.0, std::abs(b)); };
    for (const io::TimeDir& t : all) {
        if (o.noZero && t.value == 0) continue;
        bool take = o.time.empty();
        std::size_t at = 0;
        while (!take && at <= o.time.size()) {
            std::size_t comma = o.time.find(',', at);
            if (comma == std::string::npos) comma = o.time.size();
            const std::string item = o.time.substr(at, comma - at);
            at = comma + 1;
            if (item.empty()) continue;
            const std::size_t colon = item.find(':');
            if (colon == std::string::npos) {
                take = close(t.value, std::stod(item));
            } else {
                const std::string lo = item.substr(0, colon), hi = item.substr(colon + 1);
                take = (lo.empty() || t.value >= std::stod(lo) - 1e-12) &&
                       (hi.empty() || t.value <= std::stod(hi) + 1e-12);
            }
        }
        if (take) out.push_back(t.name);
    }
    if (o.latestTime && !out.empty()) out.erase(out.begin(), out.end() - 1);
    if (out.empty()) throw std::runtime_error(o.caseDir + ": no time directory matches the time selection");
    return out;
}

// Runs `Solver` on the case, reporting errors as OpenFOAM does. The log goes
// to `out`: std::cout, or the case's own log file in `vela ensemble`.
namespace detail {
template <class S, class = void>
struct HasResumeState : std::false_type {};
template <class S>
struct HasResumeState<S, std::void_t<decltype(std::declval<S&>().takeResumeState())>> : std::true_type {};
}  // namespace detail

template <class Solver>
int runSolver(const Options& o, const char* name, std::ostream& out = std::cout) {
    io::notices().setShowAll(o.noticesAll);
    io::notices().setStrict(o.strict);
    try {
        // -fileHandler collated: this rank's files staged in a processor
        // directory before the run, gathered into the collated ones after.
        struct FileHandlerRun {
            explicit FileHandlerRun(const std::string& dir) { io::fileHandler::beginRun(dir); }
            int finish(int rc) {
                io::fileHandler::endRun();
                return rc;
            }
        } fileHandlerRun(o.caseDir);
        if (o.postProcess) {
            const std::vector<std::string> times = selectTimes(o);
            io::setStartTimeOverride(times.front());
            std::string entries;
            for (const auto& f : o.funcs) entries += functionObjects::funcSpecDictionary(f) + "\n";
            io::setFunctionsOverride(entries);
            io::setFunctionsDictFile(o.dict);
            Solver solver(o.caseDir, out);
            io::setStartTimeOverride("");
            io::setFunctionsOverride("");
            io::setFunctionsDictFile("");
            solver.postProcess(times);
            io::notices().printSummary(out);
            out << "End\n\n" << std::flush;
            return fileHandlerRun.finish(0);
        }
        if constexpr (std::is_base_of_v<solvers::IncompressibleSolver, Solver>) {
            // Adaptive refinement rebuilds the solver on each new mesh; the
            // rebuilt solver continues the time step (its set-up is not logged).
            std::ostream log(out.rdbuf());
            auto solver = std::make_unique<Solver>(o.caseDir, log);
            solver->releaseSetupMemory();
            int rc = solver->run();
            while (auto state = solver->takeResumeState()) {
                solver.reset();
                log.rdbuf(nullptr);
                solver = std::make_unique<Solver>(o.caseDir, log);
                log.rdbuf(out.rdbuf());
                solver->resume(std::move(state));
                solver->releaseSetupMemory();
                rc = solver->run();
            }
            solver.reset();
            return fileHandlerRun.finish(rc);
        } else if constexpr (detail::HasResumeState<Solver>::value) {
            // The multi-region solver is rebuilt at a region's mesh swap.
            std::ostream log(out.rdbuf());
            auto solver = std::make_unique<Solver>(o.caseDir, log);
            int rc = solver->run();
            while (auto state = solver->takeResumeState()) {
                solver.reset();
                log.rdbuf(nullptr);
                solver = std::make_unique<Solver>(o.caseDir, log);
                log.rdbuf(out.rdbuf());
                solver->resume(std::move(state));
                rc = solver->run();
            }
            solver.reset();
            return fileHandlerRun.finish(rc);
        } else {
            int rc = 0;
            {
                Solver solver(o.caseDir, out);
                rc = solver.run();
            }
            return fileHandlerRun.finish(rc);
        }
    } catch (const io::UnsupportedError& e) {
        return fatal(name, e, 2, o.noticesAll);
    } catch (const std::exception& e) {
        return fatal(name, e, 1, o.noticesAll);
    }
}

template <class Solver>
int solverMain(int argc, char** argv, const char* name, const char* description) {
    Options o;
    try {
        io::fileHandler::takeOptions(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << name << ": " << e.what() << "\n";
        return 1;
    }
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
    io::setSolverDimensionChecks(true);
    printBanner(std::cout, name, o.caseDir);
    return runSolver<Solver>(o, name);
}

}  // namespace vela::apps
