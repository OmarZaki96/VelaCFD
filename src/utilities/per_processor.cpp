// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `-parallel` for utilities that work on each processor mesh on its own.
// OpenFOAM runs such a utility on every processor at once and reduces its
// report; VelaCFD runs the serial utility per processor (the files it
// writes are the same) and shows the report of processor 0 only, with a
// notice saying so.

#include "vela/utilities/per_processor.hpp"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

#include "vela/io/file_handler.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

int launcherRank() {
    for (const char* v : {"OMPI_COMM_WORLD_RANK", "PMIX_RANK", "PMI_RANK", "MV2_COMM_WORLD_RANK", "SLURM_PROCID"})
        if (const char* r = std::getenv(v); r && *r) return std::atoi(r);
    return 0;
}

int launcherSize() {
    for (const char* v : {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "MV2_COMM_WORLD_SIZE", "SLURM_NTASKS"})
        if (const char* r = std::getenv(v); r && *r) return std::atoi(r);
    return 1;
}

int runPerProcessor(const std::string& tool, const std::vector<std::string>& args,
                    const std::function<int(const std::vector<std::string>&)>& run) {
    std::string caseDir = ".";
    std::vector<std::string> serial;
    for (std::size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "-parallel") continue;
        if (args[i] == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
            continue;
        }
        if (args[i] == "-decomposeParDict" && i + 1 < args.size()) {
            ++i;  // (the processor directories are already there)
            continue;
        }
        serial.push_back(args[i]);
    }
    fs::path root = fs::absolute(caseDir).lexically_normal();
    if (root.filename().empty()) root = root.parent_path();
    if (io::fileHandler::hasCollated(root.string())) io::refuse(tool, "-parallel with collated processor data");
    int nProcs = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
    // Without an MPI launcher the one process does every processor in turn
    // (the report is processor 0's).
    static int sequentialRank = -1;
    if (sequentialRank < 0 && launcherSize() == 1 && nProcs > 1) {
        int rc = 0;
        for (int r = 0; r < nProcs; ++r) {
            sequentialRank = r;
            try {
                const int rr = runPerProcessor(tool, args, run);
                if (rc == 0) rc = rr;
            } catch (...) {
                sequentialRank = -1;
                throw;
            }
        }
        sequentialRank = -1;
        return rc;
    }
    const int rank = sequentialRank >= 0 ? sequentialRank : launcherRank();
    const fs::path proc = root / ("processor" + std::to_string(rank));
    if (!fs::is_directory(proc)) throw std::runtime_error("-parallel: no " + proc.string());
    if (sequentialRank < 0 && launcherSize() != nProcs)
        throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                 std::to_string(nProcs) + " processor directories");
    // The scratch case.
    const fs::path work = root / (".vela" + tool + "Proc" + std::to_string(rank));
    fs::remove_all(work);
    fs::create_directories(work / "constant");
    fs::create_directory_symlink(root / "system", work / "system");
    std::set<std::string> procConstant;
    if (fs::is_directory(proc / "constant"))
        for (const auto& e : fs::directory_iterator(proc / "constant")) {
            procConstant.insert(e.path().filename().string());
            if (e.is_directory())
                fs::create_directory_symlink(e.path(), work / "constant" / e.path().filename());
            else
                fs::create_symlink(e.path(), work / "constant" / e.path().filename());
        }
    for (const auto& e : fs::directory_iterator(root / "constant")) {
        const std::string n = e.path().filename().string();
        if (n == "polyMesh" || procConstant.count(n)) continue;
        if (e.is_directory())
            fs::create_directory_symlink(e.path(), work / "constant" / n);
        else
            fs::create_symlink(e.path(), work / "constant" / n);
    }
    std::set<std::string> procEntries;
    for (const auto& e : fs::directory_iterator(proc)) {
        const std::string n = e.path().filename().string();
        if (n == "constant" || n == "system") continue;
        procEntries.insert(n);
        if (e.is_directory())
            fs::create_directory_symlink(e.path(), work / n);
        else
            fs::create_symlink(e.path(), work / n);
    }
    std::vector<std::string> sargs = {"-case", work.string()};
    sargs.insert(sargs.end(), serial.begin(), serial.end());
    std::streambuf* old = nullptr;
    static std::ostream null(nullptr);
    if (rank != 0) old = std::cout.rdbuf(null.rdbuf());
    int rc = 0;
    try {
        rc = run(sargs);
    } catch (...) {
        if (old) std::cout.rdbuf(old);
        fs::remove_all(work);
        throw;
    }
    if (old) std::cout.rdbuf(old);
    // New entries (time directories, postProcessing) go to the processor.
    for (const auto& e : fs::directory_iterator(work)) {
        const std::string n = e.path().filename().string();
        if (n == "constant" || n == "system" || procEntries.count(n)) continue;
        fs::remove_all(proc / n);
        fs::rename(e.path(), proc / n);
    }
    for (const auto& e : fs::directory_iterator(work / "constant")) {
        const std::string n = e.path().filename().string();
        if (fs::is_symlink(e.symlink_status())) continue;
        fs::remove_all(proc / "constant" / n);
        fs::rename(e.path(), proc / "constant" / n);
    }
    fs::remove_all(work);
    if (rank == 0) {
        std::cout << "Finalising parallel run\n";
        io::notices().approximated((root / "system").string(), "-parallel",
                                   tool +
                                       " ran on each processor mesh on its own; the report above is "
                                       "processor 0's (OpenFOAM reports the totals of all processors)");
        io::notices().print(std::cerr, false);
    }
    return rc;
}

}  // namespace vela::utilities
