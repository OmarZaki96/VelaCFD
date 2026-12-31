// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's -fileHandler (uncollated, masterUncollated, collated),
// -ioRanks and -roots for decomposed cases. See file_handler.hpp.
//
// The collated object file (OpenFOAM v1912 decomposedBlockData, written in
// binary): the usual header with class decomposedBlockData and the file's
// absolute path as location, then for each processor of the group
//     "\n// Processor<i>\n" (first) or "\n\n// Processor<i>\n" (others),
//     "\n<n>\n(" <n bytes> ")"
// and a final newline. Processor 0's block is its whole file; the others
// hold only what follows the header (their header is processor 0's).

#include "vela/io/file_handler.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/cloud_files.hpp"

namespace vela::io::fileHandler {

namespace fs = std::filesystem;

namespace {

struct State {
    // Serial staging (all processors) or this rank's run staging.
    bool staging = false;
    std::string stageRoot;  // <case>/.velaCollated
    std::string caseDir;    // the case being staged
    bool run = false;       // a decomposed run's staging (beginRun)
    std::map<std::string, std::pair<std::uintmax_t, fs::file_time_type>> before;
};
State& state() {
    static State s;
    return s;
}

std::string readAll(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    if (!f) throw std::runtime_error("cannot read " + p.string());
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

void writeAll(const fs::path& p, const std::string& s) {
    std::error_code ec;
    fs::create_directories(p.parent_path(), ec);
    std::ofstream f(p, std::ios::binary | std::ios::trunc);
    if (!f) throw std::runtime_error("cannot write " + p.string());
    f.write(s.data(), static_cast<std::streamsize>(s.size()));
    if (!f) throw std::runtime_error("cannot write " + p.string());
}

// "(0 2)" or "0 2" -> integers.
std::vector<int> parseRanks(const std::string& text) {
    std::string t = text;
    for (char& c : t)
        if (c == '(' || c == ')' || c == ',') c = ' ';
    std::istringstream is(t);
    std::vector<int> out;
    std::string w;
    while (is >> w) {
        std::size_t used = 0;
        const int v = std::stoi(w, &used);
        if (used != w.size() || v < 0) throw std::runtime_error("-ioRanks: bad rank '" + w + "'");
        out.push_back(v);
    }
    return out;
}

// '("a" "b")' -> {"a", "b"} (quotes optional).
std::vector<std::string> parseRoots(const std::string& text) {
    std::vector<std::string> out;
    std::size_t i = 0;
    std::string s = text;
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) s.erase(s.begin());
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
    if (s.size() >= 2 && s.front() == '(' && s.back() == ')') s = s.substr(1, s.size() - 2);
    while (i < s.size()) {
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
        if (i >= s.size()) break;
        std::string item;
        if (s[i] == '"') {
            const std::size_t e = s.find('"', i + 1);
            if (e == std::string::npos) throw std::runtime_error("-roots: unterminated string in " + text);
            item = s.substr(i + 1, e - i - 1);
            i = e + 1;
        } else {
            const std::size_t b = i;
            while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            item = s.substr(b, i - b);
        }
        out.push_back(item);
    }
    return out;
}

Kind kindOf(const std::string& n) {
    if (n == "uncollated") return Kind::uncollated;
    if (n == "masterUncollated") return Kind::masterUncollated;
    if (n == "collated") return Kind::collated;
    if (n == "hostUncollated" || n == "hostCollated")
        refuse("fileHandler", n + " (VelaCFD has uncollated, masterUncollated and collated)");
    throw std::runtime_error("unknown fileHandler '" + n + "' (uncollated, masterUncollated or collated)");
}

// The first ranks of the I/O groups (0 always), sorted.
std::vector<int> groupStarts(int nProcs) {
    std::vector<int> s{0};
    for (int r : settings().ioRanks)
        if (r > 0 && r < nProcs) s.push_back(r);
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    return s;
}

std::string caseName(const std::string& caseDir) {
    fs::path p = fs::absolute(caseDir).lexically_normal();
    if (p.filename().empty()) p = p.parent_path();
    return p.filename().string();
}

// The case directory of rank r (-roots).
fs::path rankCase(const std::string& caseDir, int r) {
    const auto& roots = settings().roots;
    if (r <= 0 || roots.empty() || !parallel::active()) return fs::path(caseDir);
    if (static_cast<std::size_t>(r - 1) >= roots.size())
        throw std::runtime_error("-roots gives " + std::to_string(roots.size()) + " roots for " +
                                 std::to_string(parallel::nRanks()) + " processes (one per rank after the first)");
    return fs::path(roots[r - 1]) / caseName(caseDir);
}

// Directories of the case holding collated data: (path, first processor,
// last processor) for processors<n> (0..n-1) and processors<n>_<a>-<b>.
struct CollatedDir {
    fs::path path;
    int n = 0, first = 0, last = -1;
};
std::vector<CollatedDir> collatedDirs(const std::string& caseDir) {
    std::vector<CollatedDir> out;
    std::error_code ec;
    if (!fs::is_directory(caseDir, ec)) return out;
    for (const auto& e : fs::directory_iterator(caseDir, ec)) {
        if (!e.is_directory(ec)) continue;
        const std::string n = e.path().filename().string();
        if (n.rfind("processors", 0) != 0) continue;
        std::string rest = n.substr(10);
        CollatedDir d;
        d.path = e.path();
        const std::size_t us = rest.find('_');
        const std::string num = rest.substr(0, us);
        if (num.empty() || !std::all_of(num.begin(), num.end(), [](char c) { return std::isdigit(static_cast<unsigned char>(c)); }))
            continue;
        d.n = std::stoi(num);
        if (us == std::string::npos) {
            d.first = 0;
            d.last = d.n - 1;
        } else {
            const std::string range = rest.substr(us + 1);
            const std::size_t dash = range.find('-');
            if (dash == std::string::npos) continue;
            try {
                d.first = std::stoi(range.substr(0, dash));
                d.last = std::stoi(range.substr(dash + 1));
            } catch (const std::exception&) {
                continue;
            }
        }
        out.push_back(d);
    }
    // processors<n>_<a>-<b> before processors<n> (OpenFOAM's search finds the
    // group directory of the processor first).
    std::sort(out.begin(), out.end(), [](const CollatedDir& a, const CollatedDir& b) {
        const bool ga = a.first != 0 || a.last != a.n - 1, gb = b.first != 0 || b.last != b.n - 1;
        if (ga != gb) return ga;
        return a.path.filename().string() < b.path.filename().string();
    });
    return out;
}

// End of the FoamFile header in a file's text: after the header's closing
// brace and the "// * * *" line that follows it (npos without a header).
std::size_t headerEnd(const std::string& s) {
    const std::size_t ff = s.find("FoamFile");
    if (ff == std::string::npos) return std::string::npos;
    const std::size_t open = s.find('{', ff);
    if (open == std::string::npos) return std::string::npos;
    int depth = 0;
    std::size_t i = open;
    for (; i < s.size(); ++i) {
        if (s[i] == '{') ++depth;
        if (s[i] == '}' && --depth == 0) break;
    }
    if (i >= s.size()) return std::string::npos;
    std::size_t e = s.find('\n', i);
    if (e == std::string::npos) return s.size();
    ++e;
    // the divider comment line
    std::size_t k = e;
    while (k < s.size() && (s[k] == ' ' || s[k] == '\t')) ++k;
    if (s.compare(k, 4, "// *") == 0) {
        const std::size_t nl = s.find('\n', k);
        e = nl == std::string::npos ? s.size() : nl + 1;
    }
    return e;
}

std::string headerValue(const std::string& s, const std::string& key) {
    const std::size_t he = headerEnd(s);
    if (he == std::string::npos) return {};
    const std::string h = s.substr(0, he);
    std::size_t p = h.find(key);
    while (p != std::string::npos) {
        const bool startOk = p == 0 || std::isspace(static_cast<unsigned char>(h[p - 1])) || h[p - 1] == '{';
        const std::size_t after = p + key.size();
        if (startOk && after < h.size() && std::isspace(static_cast<unsigned char>(h[after]))) {
            std::size_t b = after;
            while (b < h.size() && std::isspace(static_cast<unsigned char>(h[b]))) ++b;
            const std::size_t semi = h.find(';', b);
            if (semi == std::string::npos) return {};
            std::string v = h.substr(b, semi - b);
            while (!v.empty() && std::isspace(static_cast<unsigned char>(v.back()))) v.pop_back();
            return v;
        }
        p = h.find(key, p + 1);
    }
    return {};
}

bool isCollatedText(const std::string& s) { return headerValue(s, "class") == "decomposedBlockData"; }

// The blocks of a decomposedBlockData file.
std::vector<std::string> blocksOf(const std::string& s, const std::string& where) {
    std::vector<std::string> out;
    std::size_t i = headerEnd(s);
    if (i == std::string::npos) throw std::runtime_error(where + ": no FoamFile header");
    while (true) {
        // skip blanks and // comment lines
        while (i < s.size()) {
            if (std::isspace(static_cast<unsigned char>(s[i]))) {
                ++i;
            } else if (s.compare(i, 2, "//") == 0) {
                const std::size_t nl = s.find('\n', i);
                i = nl == std::string::npos ? s.size() : nl + 1;
            } else if (s.compare(i, 2, "/*") == 0) {
                const std::size_t e = s.find("*/", i + 2);
                i = e == std::string::npos ? s.size() : e + 2;
            } else {
                break;
            }
        }
        if (i >= s.size()) break;
        std::size_t j = i;
        while (j < s.size() && std::isdigit(static_cast<unsigned char>(s[j]))) ++j;
        if (j == i) throw std::runtime_error(where + ": bad decomposedBlockData block (expected a size)");
        const std::size_t n = std::stoull(s.substr(i, j - i));
        while (j < s.size() && std::isspace(static_cast<unsigned char>(s[j]))) ++j;
        if (j >= s.size() || s[j] != '(' || j + 1 + n > s.size())
            throw std::runtime_error(where + ": bad decomposedBlockData block");
        out.push_back(s.substr(j + 1, n));
        i = j + 1 + n;
        if (i >= s.size() || s[i] != ')') throw std::runtime_error(where + ": unterminated decomposedBlockData block");
        ++i;
    }
    return out;
}

// What follows the header of a processor's own file, as a block of a
// collated file (OpenFOAM: the object's data without header or end line).
std::string bodyOf(const std::string& s) {
    std::size_t b = headerEnd(s);
    if (b == std::string::npos) return s;
    while (b < s.size() && s[b] == '\n') ++b;
    std::string body = s.substr(b);
    // the closing "// ****...//" line
    const std::size_t last = body.rfind("// *");
    if (last != std::string::npos && body.find('\n', last) >= body.size() - 1 &&
        (last == 0 || body[last - 1] == '\n')) {
        body.erase(last);
    }
    while (!body.empty() && (body.back() == '\n' || body.back() == ' ')) body.pop_back();
    body += '\n';
    return body;
}

// The file of block `idx` of a collated file.
std::string fileOfBlock(const std::vector<std::string>& blocks, std::size_t idx) {
    if (idx == 0) return blocks[0];
    const std::size_t he = headerEnd(blocks[0]);
    const std::string head = he == std::string::npos ? std::string() : blocks[0].substr(0, he);
    return head + "\n" + blocks[idx];
}

bool isUniform(const fs::path& rel) {
    auto it = rel.begin();
    if (it == rel.end()) return false;
    ++it;
    return it != rel.end() && it->string() == "uniform";
}

// <time>/lagrangian/<cloud>/<object>
bool isLagrangian(const fs::path& rel) {
    for (const fs::path& part : rel)
        if (part == "lagrangian") return true;
    return false;
}

std::vector<fs::path> filesUnder(const fs::path& dir) {
    std::vector<fs::path> out;
    std::error_code ec;
    if (!fs::is_directory(dir, ec)) return out;
    for (auto it = fs::recursive_directory_iterator(dir, ec); it != fs::recursive_directory_iterator();
         it.increment(ec)) {
        if (ec) break;
        if (it->is_regular_file(ec)) out.push_back(fs::relative(it->path(), dir, ec));
    }
    std::sort(out.begin(), out.end());
    return out;
}

// Copies the missing files of `from` into `to`, recursively.
void copyMissing(const fs::path& from, const fs::path& to) {
    for (const fs::path& rel : filesUnder(from)) {
        std::error_code ec;
        if (fs::exists(to / rel, ec)) continue;
        fs::create_directories((to / rel).parent_path(), ec);
        fs::copy_file(from / rel, to / rel, ec);
        if (ec) throw std::runtime_error("cannot copy " + (from / rel).string() + ": " + ec.message());
    }
}

void removeTree(const fs::path& p) {
    std::error_code ec;
    fs::remove_all(p, ec);
}

}  // namespace

Settings& settings() {
    static Settings s;
    return s;
}

const char* kindName(Kind k) {
    switch (k) {
        case Kind::uncollated: return "uncollated";
        case Kind::masterUncollated: return "masterUncollated";
        case Kind::collated: return "collated";
    }
    return "uncollated";
}

namespace {
// -opt-switch name=value for the switches that only change how the
// collated writer buffers its output (threaded writing), not what it writes.
bool bufferOptSwitch(const std::string& bare, const std::string& value) {
    const std::string name = value.substr(0, value.find('='));
    // -debug-switch for classes whose debug level only adds diagnostic
    // log lines (the solution is the same).
    if (bare == "debug-switch") return name == "GAMGAgglomeration";
    if (bare != "opt-switch") return false;
    return name == "maxThreadFileBufferSize" || name == "maxMasterFileBufferSize";
}
}  // namespace

void takeOptions(std::vector<std::string>& args) {
    static bool envRead = false;
    if (!envRead) {
        envRead = true;
        if (const char* e = std::getenv("FOAM_FILEHANDLER"); e && *e) settings().kind = kindOf(e);
        if (const char* e = std::getenv("FOAM_IORANKS"); e && *e) settings().ioRanks = parseRanks(e);
    }
    std::vector<std::string> keep;
    for (std::size_t i = 0; i < args.size(); ++i) {
        std::string a = args[i];
        const std::string bare = a.rfind("--", 0) == 0 ? a.substr(2) : a.rfind('-', 0) == 0 ? a.substr(1) : a;
        const bool known = a[0] == '-' && (bare == "fileHandler" || bare == "ioRanks" || bare == "roots" ||
                                           (i + 1 < args.size() && bufferOptSwitch(bare, args[i + 1])));
        if (!known) {
            keep.push_back(a);
            continue;
        }
        if (i + 1 >= args.size()) throw std::runtime_error(a + " needs a value");
        const std::string v = args[++i];
        if (bare == "opt-switch") continue;  // (no effect on the files)
        if (bare == "debug-switch") {
            notices().approximated("-debug-switch", v,
                                   "the debug output of " + v.substr(0, v.find('=')) +
                                       " is not written (it does not change the solution)");
            continue;
        }
        if (bare == "fileHandler")
            settings().kind = kindOf(v);
        else if (bare == "ioRanks")
            settings().ioRanks = parseRanks(v);
        else
            settings().roots = parseRoots(v);
    }
    args.swap(keep);
}

void takeOptions(int& argc, char** argv) {
    std::vector<std::string> args(argv + 1, argv + argc);
    const std::size_t before = args.size();
    takeOptions(args);
    if (args.size() == before) return;
    // Move the kept arguments down (argv's strings outlive main).
    int out = 1;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const std::string bare = a.rfind("--", 0) == 0 ? a.substr(2) : a.rfind('-', 0) == 0 ? a.substr(1) : a;
        if (a[0] == '-' && (bare == "fileHandler" || bare == "ioRanks" || bare == "roots" ||
                            (i + 1 < argc && bufferOptSwitch(bare, argv[i + 1])))) {
            ++i;
            continue;
        }
        argv[out++] = argv[i];
    }
    argc = out;
    argv[argc] = nullptr;
}

std::string processorDir(const std::string& caseDir, int proc) {
    const State& st = state();
    if (st.staging) return (fs::path(st.stageRoot) / ("processor" + std::to_string(proc))).string();
    return (rankCase(caseDir, proc) / ("processor" + std::to_string(proc))).string();
}

int nProcessors(const std::string& caseDir) {
    int n = 0;
    std::error_code ec;
    while (fs::is_directory(fs::path(caseDir) / ("processor" + std::to_string(n)), ec)) ++n;
    for (const auto& d : collatedDirs(caseDir)) n = std::max(n, d.n);
    return n;
}

bool hasCollated(const std::string& caseDir) { return !collatedDirs(caseDir).empty(); }

void explode(const std::string& caseDir, int nProcs, int proc, const std::string& target) {
    const fs::path to(target);
    std::error_code ec;
    fs::create_directories(to, ec);
    for (const CollatedDir& d : collatedDirs(caseDir)) {
        if (d.n != nProcs || proc < d.first || proc > d.last) continue;
        const std::size_t idx = static_cast<std::size_t>(proc - d.first);
        for (const fs::path& rel : filesUnder(d.path)) {
            if (fs::exists(to / rel, ec)) continue;
            const std::string text = readAll(d.path / rel);
            if (!isCollatedText(text)) {
                writeAll(to / rel, text);
                continue;
            }
            const std::vector<std::string> blocks = blocksOf(text, (d.path / rel).string());
            if (idx >= blocks.size() || blocks[idx].empty()) continue;
            writeAll(to / rel, fileOfBlock(blocks, idx));
        }
    }
}

std::string collatedFile(const std::string& location, const std::string& object,
                         const std::vector<const std::string*>& blocks) {
    WriteOptions o;
    o.binary = true;
    std::string s = fileHeader("decomposedBlockData", location, object, o);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        s += i == 0 ? "\n// Processor" : "\n\n// Processor";
        s += std::to_string(i) + "\n";
        const std::string& b = blocks[i] ? *blocks[i] : std::string();
        s += "\n" + std::to_string(b.size()) + "\n(";
        s += b;
        s += ")";
    }
    s += "\n";
    return s;
}

std::string groupDir(int nProcs, int proc, int* first, int* last) {
    const std::vector<int> starts = groupStarts(nProcs);
    int a = 0, b = nProcs - 1;
    for (std::size_t k = 0; k < starts.size(); ++k) {
        if (starts[k] <= proc) {
            a = starts[k];
            b = k + 1 < starts.size() ? starts[k + 1] - 1 : nProcs - 1;
        }
    }
    if (first) *first = a;
    if (last) *last = b;
    std::string n = "processors" + std::to_string(nProcs);
    if (starts.size() > 1) n += "_" + std::to_string(a) + "-" + std::to_string(b);
    return n;
}

namespace {

// Writes one object of one group: `blocks[i]` is processor (first + i)'s file
// text (null if it has none).
void writeGroupObject(const fs::path& groupPath, const fs::path& rel, const std::vector<const std::string*>& files) {
    const fs::path out = groupPath / rel;
    if (isUniform(rel)) {
        // OpenFOAM writes <time>/uniform objects once, as plain files.
        for (const std::string* f : files)
            if (f) {
                writeAll(out, *f);
                return;
            }
        return;
    }
    std::vector<std::string> bodies(files.size());
    std::vector<const std::string*> blocks(files.size(), nullptr);
    // A cloud has a block on every processor: a processor without parcels
    // writes nothing in its own directory, but its collated block is the
    // empty list (processor 0's with the header of another processor's
    // file).
    const std::string* any = nullptr;
    if (isLagrangian(rel))
        for (const std::string* f : files)
            if (f && !any && headerEnd(*f) != std::string::npos) any = f;
    std::string empty0;
    std::string emptyBody;
    if (any) {
        try {
            const auto l = utilities::cloud::readListText(*any, (groupPath / rel).string());
            WriteOptions o;
            o.binary = headerValue(*any, "format") == "binary";
            std::string loc = headerValue(*any, "location");
            if (loc.size() >= 2 && loc.front() == '"' && loc.back() == '"') loc = loc.substr(1, loc.size() - 2);
            empty0 = utilities::cloud::listText(utilities::cloud::emptyLike(l), loc, o);
            emptyBody = bodyOf(empty0);
        } catch (const std::exception&) {
            any = nullptr;  // not a list VelaCFD knows: no block
        }
    }
    for (std::size_t i = 0; i < files.size(); ++i) {
        if (!files[i]) {
            if (!any) continue;
            bodies[i] = i == 0 ? empty0 : emptyBody;
        } else {
            bodies[i] = i == 0 ? *files[i] : bodyOf(*files[i]);
        }
        blocks[i] = &bodies[i];
    }
    writeAll(out, collatedFile(fs::absolute(out).lexically_normal().string(), rel.filename().string(), blocks));
}

}  // namespace

void collateSerial(const std::string& caseDir, int nProcs, const std::function<std::string(int)>& sourceDir,
                   const std::vector<std::string>& only) {
    std::set<fs::path> rels;
    for (int p = 0; p < nProcs; ++p) {
        const fs::path src(sourceDir(p));
        if (only.empty()) {
            for (const fs::path& r : filesUnder(src)) rels.insert(r);
        } else {
            for (const std::string& sub : only)
                for (const fs::path& r : filesUnder(src / sub)) rels.insert(fs::path(sub) / r);
        }
    }
    for (int a = 0; a < nProcs;) {
        int first = 0, last = 0;
        const std::string g = groupDir(nProcs, a, &first, &last);
        const fs::path gp = fs::path(caseDir) / g;
        for (const fs::path& rel : rels) {
            std::vector<std::string> texts(static_cast<std::size_t>(last - first + 1));
            std::vector<const std::string*> files(texts.size(), nullptr);
            for (int p = first; p <= last; ++p) {
                const fs::path f = fs::path(sourceDir(p)) / rel;
                std::error_code ec;
                if (!fs::is_regular_file(f, ec)) continue;
                texts[p - first] = readAll(f);
                files[p - first] = &texts[p - first];
            }
            writeGroupObject(gp, rel, files);
        }
        a = last + 1;
    }
}

void beginStage(const std::string& caseDir, int nProcs) {
    State& st = state();
    st.caseDir = caseDir;
    st.stageRoot = (fs::path(caseDir) / ".velaCollated").string();
    removeTree(st.stageRoot);
    for (int p = 0; p < nProcs; ++p) {
        const fs::path target = fs::path(st.stageRoot) / ("processor" + std::to_string(p));
        explode(caseDir, nProcs, p, target.string());
        copyMissing(fs::path(caseDir) / ("processor" + std::to_string(p)), target);
    }
    st.staging = true;
}

void endStage() {
    State& st = state();
    if (!st.staging) return;
    st.staging = false;
    removeTree(st.stageRoot);
}

bool staging() { return state().staging; }

void beginRun(const std::string& caseDir) {
    // Serial runs: OpenFOAM accepts the options; they change nothing there.
    if (!parallel::active()) return;
    const int r = parallel::myRank(), n = parallel::nRanks();
    State& st = state();
    st.caseDir = caseDir;
    const fs::path own = rankCase(caseDir, r) / ("processor" + std::to_string(r));
    if (settings().kind != Kind::collated) {
        // A processor directory missing (or incomplete) next to collated
        // ones: its files from them, as OpenFOAM reads either.
        if (hasCollated(caseDir)) explode(caseDir, n, r, own.string());
        return;
    }
    st.stageRoot = (rankCase(caseDir, r) / ".velaCollated").string();
    const fs::path target = fs::path(st.stageRoot) / ("processor" + std::to_string(r));
    removeTree(target);
    explode(caseDir, n, r, target.string());
    std::error_code ec;
    if (fs::is_directory(own, ec)) copyMissing(own, target);
    st.before.clear();
    for (const fs::path& rel : filesUnder(target)) {
        const fs::path f = target / rel;
        st.before[rel.generic_string()] = {fs::file_size(f, ec), fs::last_write_time(f, ec)};
    }
    st.staging = true;
    st.run = true;
}

void endRun() {
    State& st = state();
    if (!st.run) return;
    st.run = false;
    st.staging = false;
    const int r = parallel::myRank(), n = parallel::nRanks();
    const fs::path target = fs::path(st.stageRoot) / ("processor" + std::to_string(r));
    // The files this rank wrote (new or changed).
    std::string mine;
    std::error_code ec;
    for (const fs::path& rel : filesUnder(target)) {
        const std::string key = rel.generic_string();
        const fs::path f = target / rel;
        const auto it = st.before.find(key);
        if (it != st.before.end() && it->second.first == fs::file_size(f, ec) &&
            it->second.second == fs::last_write_time(f, ec))
            continue;
        mine += key + "\n";
    }
    const std::vector<unsigned char> allNames = parallel::allGathervBytes(mine.data(), mine.size());
    std::set<std::string> names;
    {
        std::string cur;
        for (unsigned char c : allNames) {
            if (c == '\n') {
                if (!cur.empty()) names.insert(cur);
                cur.clear();
            } else {
                cur += static_cast<char>(c);
            }
        }
    }
    int first = 0, last = 0;
    const std::string g = groupDir(n, r, &first, &last);
    const fs::path groupPath = rankCase(st.caseDir, first) / g;
    for (const std::string& key : names) {
        // 1 byte presence + content.
        std::string payload;
        const fs::path f = target / key;
        if (fs::is_regular_file(f, ec)) {
            payload = "1" + readAll(f);
        } else {
            payload = "0";
        }
        std::vector<long long> counts;
        const std::vector<unsigned char> all = parallel::allGathervBytes(payload.data(), payload.size(), &counts);
        if (r != first) continue;
        std::vector<std::string> texts(static_cast<std::size_t>(last - first + 1));
        std::vector<const std::string*> files(texts.size(), nullptr);
        std::size_t off = 0;
        for (int p = 0; p < n; ++p) {
            const std::size_t len = static_cast<std::size_t>(counts[p]);
            if (p >= first && p <= last && len > 0 && all[off] == '1') {
                texts[p - first].assign(reinterpret_cast<const char*>(all.data()) + off + 1, len - 1);
                files[p - first] = &texts[p - first];
            }
            off += len;
        }
        writeGroupObject(groupPath, fs::path(key), files);
    }
    parallel::barrier();
    removeTree(target);
    parallel::barrier();
    if (r == 0) {
        std::error_code e2;
        fs::remove(st.stageRoot, e2);  // only when empty
    }
}

}  // namespace vela::io::fileHandler
