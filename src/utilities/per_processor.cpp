// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `-parallel` for utilities that work on each processor mesh on its own.
// OpenFOAM runs such a utility on every processor at once and reduces its
// report; VelaCFD runs the serial utility per processor (the files it
// writes are the same) and shows the report of processor 0 only, with a
// notice saying so.

#include "vela/utilities/per_processor.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/decompose_par.hpp"
#include "vela/utilities/reconstruct_par_mesh.hpp"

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

namespace {
std::string g_caseName;
bool g_sequential = false;  // (one process does every processor: collated data)
}  // namespace

void collateProcessorsParallel(const fs::path& root, int nProcs);  // (par.cpp)

std::string perProcessorCaseName(const std::string& caseDir) {
    if (!g_caseName.empty()) return g_caseName;
    fs::path p = fs::absolute(caseDir).lexically_normal();
    if (p.filename().empty()) p = p.parent_path();
    return p.filename().string();
}

namespace {

using FileTimes = std::map<fs::path, fs::file_time_type>;

FileTimes filesOf(const fs::path& d) {
    FileTimes f;
    std::error_code ec;
    for (auto it = fs::recursive_directory_iterator(d, ec); it != fs::recursive_directory_iterator(); ++it)
        if (it->is_regular_file(ec)) f[fs::relative(it->path(), d)] = it->last_write_time(ec);
    return f;
}

// A set written on some processors only: OpenFOAM writes a set on every
// processor (empty where nothing was found). `written`: the files each
// processor directory got in this run.
void writeEmptySets(const std::vector<fs::path>& dirs, const std::vector<std::set<fs::path>>& written) {
    std::set<fs::path> rels;
    for (const auto& w : written) rels.insert(w.begin(), w.end());
    for (const fs::path& rel : rels) {
        std::string text;
        for (std::size_t p = 0; p < dirs.size() && text.empty(); ++p)
            if (written[p].count(rel)) text = io::readFileContents((dirs[p] / rel).string());
        const std::size_t sep = text.find("// * * *");
        const std::size_t body = sep == std::string::npos ? sep : text.find('\n', sep);
        if (body == std::string::npos ||
            !std::regex_search(text.substr(0, sep), std::regex(R"(class\s+(cell|face|point)Set\s*;)")))
            continue;
        for (std::size_t p = 0; p < dirs.size(); ++p) {
            if (written[p].count(rel)) continue;
            const fs::path f = dirs[p] / rel;
            fs::create_directories(f.parent_path());
            std::ofstream(f, std::ios::binary) << text.substr(0, body + 1) + "\n0()" + io::fileFooter();
        }
    }
}

// The files of processor directories that changed since `before`.
std::vector<std::set<fs::path>> changedFiles(const std::vector<fs::path>& dirs, const std::vector<FileTimes>& before) {
    std::vector<std::set<fs::path>> r(dirs.size());
    for (std::size_t p = 0; p < dirs.size(); ++p)
        for (const auto& [rel, t] : filesOf(dirs[p])) {
            const auto it = before[p].find(rel);
            if (it == before[p].end() || it->second != t) r[p].insert(rel);
        }
    return r;
}

}  // namespace

// checkMesh -parallel on processor<N>/ directories: rank 0 checks every
// processor in turn (the other ranks have nothing to do), so that a set
// found on some processors is written, empty, on the others, as OpenFOAM
// writes it.
static int runCheckMeshPerProcessor(const std::string& tool, const std::vector<std::string>& args,
                                    const std::function<int(const std::vector<std::string>&)>& run,
                                    const fs::path& root) {
    int nProcs = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
    if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
    if (launcherSize() > 1 && launcherSize() != nProcs)
        throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                 std::to_string(nProcs) + " processor directories");
    if (launcherSize() > 1 && launcherRank() != 0) return 0;
    std::vector<fs::path> dirs;
    std::vector<FileTimes> before;
    for (int p = 0; p < nProcs; ++p) {
        dirs.push_back(root / ("processor" + std::to_string(p)));
        before.push_back(filesOf(dirs.back()));
    }
    struct Reset {
        ~Reset() { g_sequential = false; }
    } reset;
    g_sequential = true;
    const int rc = runPerProcessor(tool, args, run);
    g_sequential = false;
    writeEmptySets(dirs, changedFiles(dirs, before));
    return rc;
}

// Collated processor data (processors<n>/, v2412 and later): each
// processor's view is written out as processor<p>/ of a staging case (with
// the case's system and constant), the utility runs there on every
// processor in turn (with an MPI launcher, in rank 0; the other ranks have
// nothing to do), and the files it wrote or changed go back into
// processors<n>/ in the collated form of a decomposed run's writes.
static int runCollatedPerProcessor(const std::string& tool, const std::vector<std::string>& args,
                                   const std::function<int(const std::vector<std::string>&)>& run,
                                   const fs::path& root) {
    if (io::esiBannerVersion(root.string()) < 2412)
        io::refuse(tool, "-parallel with collated processor data outside a v2412 case");
    const int nProcs = io::fileHandler::nProcessors(root.string());
    if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
    if (launcherSize() > 1 && launcherSize() != nProcs)
        throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                 std::to_string(nProcs) + " processors");
    if (launcherSize() > 1 && launcherRank() != 0) return 0;
    for (int p = 0; p < nProcs; ++p)
        if (fs::exists(root / ("processor" + std::to_string(p))))
            io::refuse(tool, "-parallel with both collated and uncollated processor directories");
    // (The staging case keeps the case's name: the utility's banner shows it.)
    const fs::path stageTop = root / (".vela" + tool + "Collated");
    const fs::path stage = stageTop / root.filename();
    fs::remove_all(stageTop);
    fs::create_directories(stage);
    struct Cleanup {
        fs::path p;
        ~Cleanup() {
            std::error_code ec;
            fs::remove_all(p, ec);
            g_sequential = false;
        }
    } cleanup{stageTop};
    fs::create_directory_symlink(root / "system", stage / "system");
    fs::create_directory_symlink(root / "constant", stage / "constant");
    std::vector<FileTimes> before(static_cast<std::size_t>(nProcs));
    for (int p = 0; p < nProcs; ++p) {
        const fs::path pd = stage / ("processor" + std::to_string(p));
        io::fileHandler::explode(root.string(), nProcs, p, pd.string());
        before[static_cast<std::size_t>(p)] = filesOf(pd);
    }
    // (The utility's own files are uncollated; they are collated below.)
    io::fileHandler::Settings& fh = io::fileHandler::settings();
    const io::fileHandler::Kind kind0 = fh.kind;
    fh.kind = io::fileHandler::Kind::uncollated;
    struct RestoreKind {
        io::fileHandler::Settings& f;
        io::fileHandler::Kind k;
        ~RestoreKind() { f.kind = k; }
    } restoreKind{fh, kind0};
    std::vector<std::string> sargs;
    for (std::size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "-case" && i + 1 < args.size()) {
            ++i;
            continue;
        }
        sargs.push_back(args[i]);
    }
    sargs.insert(sargs.begin(), {"-case", stage.string()});
    g_sequential = true;
    const int rc = runPerProcessor(tool, sargs, run);
    g_sequential = false;
    // The written files: on every processor, or on none (OpenFOAM's
    // collated objects are written by all processors together).
    const fs::path out = stageTop / "written";
    bool any = false;
    for (int p = 0; p < nProcs; ++p) {
        const fs::path pd = stage / ("processor" + std::to_string(p));
        const FileTimes& b = before[static_cast<std::size_t>(p)];
        for (const auto& [rel, t] : filesOf(pd)) {
            const auto it = b.find(rel);
            if (it != b.end() && it->second == t) continue;
            const fs::path to = out / ("processor" + std::to_string(p)) / rel;
            fs::create_directories(to.parent_path());
            fs::copy_file(pd / rel, to, fs::copy_options::overwrite_existing);
            any = true;
        }
    }
    if (any) {
        for (int p = 0; p < nProcs; ++p) fs::create_directories(out / ("processor" + std::to_string(p)));
        std::vector<fs::path> dirs;
        std::vector<std::set<fs::path>> written(static_cast<std::size_t>(nProcs));
        for (int p = 0; p < nProcs; ++p) {
            dirs.push_back(out / ("processor" + std::to_string(p)));
            for (const auto& [rel, t] : filesOf(dirs.back())) written[static_cast<std::size_t>(p)].insert(rel);
        }
        writeEmptySets(dirs, written);
        collateProcessorsParallel(out, nProcs);
        const std::string group = "processors" + std::to_string(nProcs);
        fs::copy(out / group, root / group, fs::copy_options::recursive | fs::copy_options::overwrite_existing);
    }
    return rc;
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
    if (!g_sequential && io::fileHandler::hasCollated(root.string()))
        return runCollatedPerProcessor(tool, args, run, root);
    if (!g_sequential && tool == "checkMesh") return runCheckMeshPerProcessor(tool, args, run, root);
    int nProcs = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
    // Without an MPI launcher the one process does every processor in turn
    // (the report is processor 0's).
    static int sequentialRank = -1;
    if (sequentialRank < 0 && (launcherSize() == 1 || g_sequential) && nProcs > 1) {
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
    if (sequentialRank < 0 && !g_sequential && launcherSize() != nProcs)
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
    if (fs::is_directory(root / "constant"))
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
    struct NameGuard {
        explicit NameGuard(std::string n) { g_caseName = std::move(n); }
        ~NameGuard() { g_caseName.clear(); }
    } nameGuard(root.filename().string() + "processor" + std::to_string(rank));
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

namespace {

// Runs f with std::cout silenced.
template <class F>
int quietly(F&& f) {
    std::ostringstream quiet;
    std::streambuf* old = std::cout.rdbuf(quiet.rdbuf());
    try {
        const int rc = f();
        std::cout.rdbuf(old);
        return rc;
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
}

label nCellsOf(const fs::path& meshDir) {
    // (a cell can be the neighbour of all its faces)
    label n = 0;
    for (const char* f : {"owner", "neighbour"})
        for (label c : io::readSetLabels((meshDir / f).string())) n = std::max(n, c + 1);
    return n;
}

bool isTimeName(const std::string& n) {
    return !n.empty() && (std::isdigit(static_cast<unsigned char>(n[0])) || n[0] == '-');
}

std::string fileText(const fs::path& p) {
    try {
        return io::readFileContents(p.string());
    } catch (const std::exception&) {
        return std::string();
    }
}

// The polyMesh directories of a case (constant and time directories, the
// default region and one level of regions), each with its owner file's
// write time.
std::map<fs::path, fs::file_time_type> meshDirs(const fs::path& c) {
    std::map<fs::path, fs::file_time_type> out;
    const auto look = [&](const fs::path& instance) {
        if (!fs::is_directory(c / instance)) return;
        const auto add = [&](const fs::path& rel) {
            if (fs::is_regular_file(c / rel / "owner")) out[rel] = fs::last_write_time(c / rel / "owner");
        };
        add(instance / "polyMesh");
        for (const auto& e : fs::directory_iterator(c / instance))
            if (e.is_directory() && e.path().filename() != "polyMesh") add(instance / e.path().filename() / "polyMesh");
    };
    look("constant");
    for (const auto& e : fs::directory_iterator(c))
        if (e.is_directory() && isTimeName(e.path().filename().string())) look(e.path().filename());
    return out;
}

}  // namespace

namespace {

int mergedCase(const std::string& tool, const std::vector<std::string>& args,
               const std::function<int(const std::vector<std::string>&)>& run, const MergedCaseHooks& hooks,
               fs::path& workOut) {
    std::string caseDir = ".", region;
    std::vector<std::string> serial;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        if (s == "-parallel") continue;
        if (s == "-case" && i + 1 < args.size()) {
            caseDir = args[++i];
            continue;
        }
        if (s == "-decomposeParDict" && i + 1 < args.size()) {
            ++i;  // (the cells stay on their processors)
            continue;
        }
        if (s == "-region" && i + 1 < args.size()) region = args[i + 1];
        serial.push_back(s);
    }
    fs::path root = fs::absolute(caseDir).lexically_normal();
    if (root.filename().empty()) root = root.parent_path();
    if (io::fileHandler::hasCollated(root.string())) io::refuse(tool, "-parallel with collated processor data");
    label nProcs = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
    if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
    const fs::path meshRel =
        region.empty() ? fs::path("constant/polyMesh") : fs::path("constant") / region / "polyMesh";
    // Decomposed fields of this mesh (other than copies of the undecomposed
    // files: decomposePar -copyZero's, or restore0Dir -processor's of
    // <time>.orig) are not carried through yet. The copies go into the
    // merged case, so that fields the utility writes from them (a region's
    // fields from splitMeshRegions) are decomposed with its meshes.
    std::vector<fs::path> copies;  // (relative to a processor directory)
    for (const auto& e : fs::directory_iterator(root / "processor0")) {
        if (hooks.keepDecomposedFields) break;
        const std::string t = e.path().filename().string();
        if (!e.is_directory() || !isTimeName(t)) continue;
        const fs::path d = region.empty() ? e.path() : e.path() / region;
        if (!fs::is_directory(d)) continue;
        for (const auto& f : fs::directory_iterator(d)) {
            if (!f.is_regular_file()) continue;
            const fs::path rel = f.path().lexically_relative(root / "processor0");
            const std::string text = fileText(f.path());
            const fs::path orig = fs::path(t + ".orig") / f.path().lexically_relative(e.path());
            bool copy = text == fileText(root / rel) || text == fileText(root / orig);
            for (label p = 1; p < nProcs && copy; ++p)
                copy = fileText(root / ("processor" + std::to_string(p)) / rel) == text;
            if (!copy)
                io::refuse(tool, "-parallel with decomposed fields (" + ("processor0" / rel).string() +
                                     "); only copies of the undecomposed files (decomposePar -copyZero, "
                                     "restore0Dir -processor) are kept as they are");
            copies.push_back(rel);
        }
    }
    const fs::path work = root / (".vela" + tool + "Parallel");
    workOut = work;
    const fs::path merged = work / "merged";
    fs::remove_all(work);
    fs::create_directories(merged);
    fs::copy(root / "system", merged / "system", fs::copy_options::recursive);
    fs::create_directories(merged / "constant");
    for (auto it = fs::recursive_directory_iterator(root / "constant"); it != fs::recursive_directory_iterator();
         ++it) {
        const auto& e = *it;
        // (Lexically: fs::relative would follow a symbolic link.)
        const fs::path rel = e.path().lexically_relative(root);
        if (rel == meshRel ||
            std::mismatch(meshRel.begin(), meshRel.end(), rel.begin(), rel.end()).first == meshRel.end())
            continue;
        if (e.is_symlink()) {
            // Kept a link (tutorials link one region's files to another's).
            fs::create_directories((merged / rel).parent_path());
            fs::copy_symlink(e.path(), merged / rel);
            if (e.is_directory()) it.disable_recursion_pending();
        } else if (e.is_directory())
            fs::create_directories(merged / rel);
        else if (e.is_regular_file())
            fs::copy_file(e.path(), merged / rel, fs::copy_options::overwrite_existing);
    }
    // The undecomposed mesh when the processors are its decomposition (each
    // processor's faceProcAddressing fits its faces and the cells add up),
    // else the processor meshes merged.
    const auto procMesh = [&](const fs::path& c, label p) { return c / ("processor" + std::to_string(p)) / meshRel; };
    bool useRoot = fs::exists(root / meshRel / "owner");
    if (useRoot) {
        std::size_t nCellsProcs = 0;
        for (label p = 0; p < nProcs && useRoot; ++p) {
            const fs::path pm = procMesh(root, p);
            if (!fs::exists(pm / "faceProcAddressing") || !fs::exists(pm / "cellProcAddressing")) {
                useRoot = false;
                break;
            }
            useRoot = io::readSetLabels((pm / "faceProcAddressing").string()).size() ==
                      io::readSetLabels((pm / "owner").string()).size();
            nCellsProcs += io::readSetLabels((pm / "cellProcAddressing").string()).size();
        }
        useRoot = useRoot && static_cast<std::size_t>(nCellsOf(root / meshRel)) == nCellsProcs;
    }
    // Each merged cell's processor (and its cell there).
    std::vector<label> cellProc, cellLocal;
    const auto readAddressing = [&](const fs::path& c) {
        for (label p = 0; p < nProcs; ++p) {
            const std::vector<label> ca = io::readSetLabels((procMesh(c, p) / "cellProcAddressing").string());
            for (std::size_t i = 0; i < ca.size(); ++i) {
                const auto g = static_cast<std::size_t>(ca[i]);
                if (g >= cellProc.size()) cellProc.resize(g + 1, -1), cellLocal.resize(g + 1, -1);
                cellProc[g] = p;
                cellLocal[g] = static_cast<label>(i);
            }
        }
    };
    if (useRoot) {
        copyRootMesh((root / meshRel).string(), procMesh(root, 0).string(), (merged / meshRel).string());
        readAddressing(root);
    } else {
        for (label p = 0; p < nProcs; ++p) {
            fs::create_directories(procMesh(merged, p));
            fs::copy(procMesh(root, p), procMesh(merged, p),
                     fs::copy_options::recursive | fs::copy_options::overwrite_existing);
        }
        std::vector<std::string> rargs = {"-case", merged.string(), "-constant"};
        if (!region.empty()) rargs.insert(rargs.end(), {"-region", region});
        // (Merged in binary: reconstructParMesh stops when an ASCII
        // writePrecision is coarser than its merge tolerance. The case's
        // own controlDict is back before the utility runs.)
        const fs::path cd = merged / "system" / "controlDict";
        const std::string cdText = fs::exists(cd) ? io::readFileContents(cd.string()) : std::string();
        if (!cdText.empty()) io::writeFileContents(cd.string(), cdText + "\nwriteFormat binary;\n", false);
        const int mrc = quietly([&] { return runReconstructParMesh(rargs); });
        if (!cdText.empty()) io::writeFileContents(cd.string(), cdText, false);
        if (mrc != 0) throw std::runtime_error("-parallel: merging the processor meshes failed");
        carryLevel0Edge(procMesh(root, 0).string(), (merged / meshRel).string());
        readAddressing(merged);
        for (label p = 0; p < nProcs; ++p) fs::remove_all(merged / ("processor" + std::to_string(p)));
    }
    const label nCellsIn = nCellsOf(merged / meshRel);
    if (static_cast<label>(cellProc.size()) != nCellsIn ||
        std::find(cellProc.begin(), cellProc.end(), -1) != cellProc.end())
        throw std::runtime_error("-parallel: the processors' cellProcAddressing does not cover the mesh");
    for (const fs::path& rel : copies) {
        fs::create_directories((merged / rel).parent_path());
        fs::copy_file(root / "processor0" / rel, merged / rel, fs::copy_options::overwrite_existing);
    }
    const std::map<fs::path, fs::file_time_type> before = meshDirs(merged);
    const auto timeFiles = [](const fs::path& c) {
        std::map<fs::path, fs::file_time_type> out;
        for (const auto& e : fs::directory_iterator(c)) {
            if (!e.is_directory() || !isTimeName(e.path().filename().string())) continue;
            for (const auto& f : fs::recursive_directory_iterator(e.path()))
                if (f.is_regular_file() && f.path().parent_path().filename() != "polyMesh")
                    out[f.path().lexically_relative(c)] = fs::last_write_time(f.path());
        }
        return out;
    };
    const std::map<fs::path, fs::file_time_type> fieldsBefore = timeFiles(merged);
    io::notices().approximated((root / "system").string(), "-parallel",
                               tool +
                                   " ran on the processor meshes merged into one, and each mesh it wrote was "
                                   "decomposed again with every cell on its processor; OpenFOAM's decomposed " +
                                   tool + " can number the faces of the processor meshes differently");
    std::vector<std::string> sargs = {"-case", merged.string()};
    sargs.insert(sargs.end(), serial.begin(), serial.end());
    const int rc = run(sargs);
    if (rc != 0) {
        fs::remove_all(work);
        return rc;
    }
    // Field files the utility wrote (new or changed), by region.
    std::map<std::string, std::vector<fs::path>> newFields;
    for (const auto& [rel, stamp] : timeFiles(merged)) {
        const auto it = fieldsBefore.find(rel);
        if (it != fieldsBefore.end() && it->second == stamp) continue;
        const fs::path dir = rel.parent_path().lexically_relative(*rel.begin());
        if (std::distance(dir.begin(), dir.end()) > 1 || dir.filename() == "uniform") continue;
        newFields[dir == "." ? std::string() : dir.string()].push_back(rel);
    }
    // Each mesh the utility wrote, decomposed as its parent cells are.
    std::size_t k = 0;
    for (const auto& [rel, stamp] : meshDirs(merged)) {
        const auto it = before.find(rel);
        if (it != before.end() && it->second == stamp) continue;
        const fs::path meshDir = merged / rel;
        const label nCells = nCellsOf(meshDir);
        std::vector<label> parent;
        if (hooks.parentCells) parent = hooks.parentCells(meshDir.string(), nCellsIn);
        if (parent.empty()) {
            if (nCells != nCellsIn)
                throw std::runtime_error("-parallel: " + rel.string() + " has " + std::to_string(nCells) +
                                         " cells, the mesh read " + std::to_string(nCellsIn));
            parent.resize(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) parent[static_cast<std::size_t>(c)] = c;
        }
        if (static_cast<label>(parent.size()) != nCells)
            throw std::runtime_error("-parallel: " + rel.string() + ": parent cells for " +
                                     std::to_string(parent.size()) + " of " + std::to_string(nCells) + " cells");
        // The processor of each cell: its parent's.
        std::vector<label> proc(parent.size());
        for (std::size_t c = 0; c < parent.size(); ++c) {
            const label pc = parent[c];
            if (pc < 0 || pc >= nCellsIn)
                io::refuse(tool, "-parallel for a mesh with new cells (" + rel.string() + ")");
            proc[c] = cellProc[static_cast<std::size_t>(pc)];
        }
        const fs::path instance = *rel.begin();
        const fs::path regionRel = rel.parent_path().lexically_relative(instance);  // "." or <region>
        const std::string outRegion = regionRel == "." ? std::string() : regionRel.string();
        const fs::path sp = work / ("split" + std::to_string(k++));
        const fs::path spMesh = outRegion.empty() ? sp / "constant/polyMesh" : sp / "constant" / outRegion / "polyMesh";
        fs::create_directories(sp / "system");
        fs::create_directories(spMesh);
        fs::copy(meshDir, spMesh, fs::copy_options::recursive);
        const std::string dict = io::fileHeader("dictionary", "system", "decomposeParDict", io::WriteOptions{}) +
                                 "\nnumberOfSubdomains " + std::to_string(nProcs) +
                                 ";\nmethod manual;\nmanualCoeffs\n{\n    dataFile \"velaCellProc\";\n}\n";
        // (The whole system directory: controlDict may include files of it.)
        if (fs::is_directory(merged / "system"))
            fs::copy(merged / "system", sp / "system",
                     fs::copy_options::recursive | fs::copy_options::overwrite_existing);
        io::writeFileContents((sp / "system/decomposeParDict").string(), dict, false);
        if (!outRegion.empty()) {
            fs::create_directories(sp / "system" / outRegion);
            io::writeFileContents((sp / "system" / outRegion / "decomposeParDict").string(), dict, false);
        }
        std::string list = std::to_string(proc.size()) + "\n(\n";
        for (label p : proc) list += std::to_string(p) + "\n";
        list += ")\n";
        io::writeFileContents((spMesh.parent_path() / "velaCellProc").string(),
                              io::fileHeader("labelList", "constant", "velaCellProc", io::WriteOptions{}) + "\n" + list,
                              false);
        std::vector<std::string> dargs = {"-case", sp.string()};
        if (!outRegion.empty()) dargs.insert(dargs.end(), {"-region", outRegion});
        // The fields the utility wrote for this mesh go with it.
        std::set<std::string> fieldTimes;
        const auto nf = newFields.find(outRegion);
        if (nf != newFields.end())
            for (const fs::path& f : nf->second) {
                fs::create_directories((sp / f).parent_path());
                fs::copy_file(merged / f, sp / f, fs::copy_options::overwrite_existing);
                fieldTimes.insert(f.begin()->string());
            }
        if (!fieldTimes.empty()) {
            std::string list;
            for (const std::string& t : fieldTimes) list += (list.empty() ? "" : ",") + t;
            dargs.insert(dargs.end(), {"-time", list});
        }
        if (quietly([&] { return runDecomposePar(dargs); }) != 0)
            throw std::runtime_error("-parallel: decomposing " + rel.string() + " failed");
        if (nf != newFields.end())
            for (label p = 0; p < nProcs; ++p)
                for (const fs::path& f : nf->second) {
                    const fs::path from = sp / ("processor" + std::to_string(p)) / f;
                    if (!fs::exists(from)) continue;
                    const fs::path to = root / ("processor" + std::to_string(p)) / f;
                    fs::create_directories(to.parent_path());
                    fs::copy_file(from, to, fs::copy_options::overwrite_existing);
                }
        for (label p = 0; p < nProcs; ++p) {
            const fs::path from = sp / ("processor" + std::to_string(p)) / spMesh.lexically_relative(sp);
            const fs::path to = root / ("processor" + std::to_string(p)) / rel;
            if (!fs::is_directory(from))
                throw std::runtime_error("-parallel: no processor mesh " + from.string() + " after decomposing");
            fs::remove_all(to);
            fs::create_directories(to.parent_path());
            fs::copy(from, to, fs::copy_options::recursive);
            carryLevel0Edge(spMesh.string(), to.string());
        }
        // The undecomposed case gets the serial mesh (so that serial tools
        // and later -parallel runs see the mesh the processors hold), with
        // the decomposition OpenFOAM 13's decomposePar writes beside it.
        fs::remove_all(root / rel);
        fs::create_directories((root / rel).parent_path());
        fs::copy(spMesh, root / rel, fs::copy_options::recursive);
    }
    fs::remove_all(work);
    return rc;
}

}  // namespace

void copyRootMesh(const std::string& rootMesh, const std::string& procMesh, const std::string& to) {
    static const std::set<std::string> core = {"points",   "faces",     "owner",     "neighbour",
                                               "boundary", "cellZones", "faceZones", "pointZones"};
    fs::create_directories(to);
    for (const auto& e : fs::directory_iterator(rootMesh)) {
        const std::string n = e.path().filename().string();
        std::string base = n;
        if (base.size() > 3 && base.compare(base.size() - 3, 3, ".gz") == 0) base.resize(base.size() - 3);
        if (!core.count(base) && !fs::exists(fs::path(procMesh) / n)) continue;
        fs::copy(e.path(), fs::path(to) / n, fs::copy_options::recursive | fs::copy_options::overwrite_existing);
    }
    // level0Edge is one value for the whole mesh: the processors' copy when
    // the undecomposed mesh has none (OpenFOAM 13's decomposePar leaves it
    // out, its decomposed runs keep each processor's).
    carryLevel0Edge(procMesh, to);
}

void carryLevel0Edge(const std::string& fromMesh, const std::string& toMesh) {
    const fs::path from = fs::path(fromMesh) / "level0Edge", to = fs::path(toMesh) / "level0Edge";
    if (fs::exists(from) && !fs::exists(to) && fs::is_directory(toMesh)) fs::copy_file(from, to);
}

int runOnMergedCase(const std::string& tool, const std::vector<std::string>& args,
                    const std::function<int(const std::vector<std::string>&)>& run, const MergedCaseHooks& hooks) {
    if (launcherRank() != 0) return 0;
    fs::path work;
    int rc = 0;
    try {
        rc = mergedCase(tool, args, run, hooks, work);
    } catch (const std::exception& e) {
        std::error_code ec;
        if (!work.empty()) fs::remove_all(work, ec);
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    io::notices().print(std::cerr, false);
    return rc;
}

}  // namespace vela::utilities
