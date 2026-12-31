// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Notices: everything in a case that VelaCFD does not apply exactly as
// OpenFOAM would is reported, so a user never gets a different answer
// silently.
//
//   ignored       a setting is read but has no effect in VelaCFD (for
//                 example function objects, or `libs`)
//   approximated  a setting is honoured with a documented deviation
//   defaulted     a keyword is absent and a default value was used
//                 (recorded automatically by Dictionary::getOrDefault;
//                 listed only with `-notices all`)
//   unread        a keyword that no code looked at: usually a typo or an
//                 option VelaCFD does not know about
//
// Anything that would change the answer stops the run instead, with
// `refuse()`: the error names the feature, e.g. "unsupported [fvOptions]".
//
// Usage in solver and model code:
//   io::notices().ignored(dict, "mergeLevels", "GAMG uses one merge level");
//   io::notices().approximated(file, "solvers/p/agglomerator", "...");
//   io::refuse("fvOptions", "constant/fvOptions is not supported yet");
// Dictionaries read from case files are registered with watch() (Case and
// readField do this), and the solvers call scanUnread() after the first
// iteration, when every keyword they need has been looked up.
#pragma once

#include <iosfwd>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "vela/io/dictionary.hpp"

namespace vela::io {

// Thrown by refuse(): a case uses something VelaCFD cannot do correctly.
class UnsupportedError : public std::runtime_error {
public:
    UnsupportedError(std::string code, const std::string& message)
        : std::runtime_error("unsupported [" + code + "]: " + message), code_(std::move(code)) {}
    const std::string& code() const { return code_; }

private:
    std::string code_;
};

[[noreturn]] void refuse(const std::string& code, const std::string& message);

enum class NoticeKind { ignored, approximated, defaulted, unread };
const char* noticeKindName(NoticeKind k);

struct Notice {
    NoticeKind kind;
    std::string file;     // case file, relative to the case when possible
    std::string key;      // scoped keyword, e.g. "solvers/p/agglomerator"
    std::string message;  // what VelaCFD does instead
    bool quiet = false;   // listed only with -notices all (unread entries that
                          // are commonly present but unneeded, e.g. schemes
                          // for fields this run does not solve)
};

// How an unread keyword is reported, by glob on its scoped path. In a
// pattern, '*' matches any characters within one path segment and "**" any
// number of segments.
enum class UnreadLevel { loud, quiet, silent };
struct UnreadRule {
    std::string pattern;
    UnreadLevel level;
};
bool globMatch(const std::string& pattern, const std::string& path);
// Up to `max` of `candidates` closest to a misspelt `name` (containing it,
// or a few edits away, case ignored), joined with ", "; empty if none is.
std::string closestNames(const std::string& name, const std::vector<std::string>& candidates, std::size_t max = 3);

class Notices {
public:
    // Recording. Duplicates (same kind, file and key) are dropped.
    void add(Notice n);
    void ignored(const std::string& file, const std::string& key, const std::string& message);
    void approximated(const std::string& file, const std::string& key, const std::string& message);
    void defaulted(const std::string& file, const std::string& key, const std::string& value);
    // Dictionary forms: record only if `key` is present in `d` (and mark it
    // read), so callers can list every option they skip unconditionally.
    void ignored(const Dictionary& d, const std::string& key, const std::string& message);
    void approximated(const Dictionary& d, const std::string& key, const std::string& message);

    // Register a dictionary read from `file` for the unread-keyword scan.
    // A copy is kept (it shares the read flags with the original), so the
    // original may go out of scope. Watching the same file again replaces
    // the earlier registration (files that are re-read).
    void watch(const Dictionary& d, const std::string& file, std::vector<UnreadRule> rules = {});
    // Records an "unread" notice for every keyword of the watched
    // dictionaries that nothing has looked up. A sub-dictionary that was
    // never looked up is reported once, not entry by entry.
    void scanUnread();

    // Print notices not printed yet. `all` includes defaulted and quiet
    // notices; otherwise they are only counted. Returns the number printed.
    // countHidden false: no line counting the hidden ones.
    std::size_t print(std::ostream& os, bool all, bool countHidden = true);
    // One-line summary of everything recorded (for the end of the log).
    // Prints notices raised after the last report that a report would show
    // (to stderr, as report does; late defaulted keywords are not counted
    // again), then the counts.
    void printSummary(std::ostream& os);

    // Number of notices that `-strict` turns into an error (ignored and
    // loud unread).
    std::size_t strictCount() const;
    const std::vector<Notice>& list() const { return notices_; }

    // Command-line options: `all` lists defaulted and quiet notices too;
    // `strict` makes report() throw if any ignored or loud unread notice
    // exists.
    void setShowAll(bool all) { showAll_ = all; }
    bool showAll() const { return showAll_; }
    void setStrict(bool strict) { strict_ = strict; }
    bool strict() const { return strict_; }
    // Flushes `log`, prints new notices to stderr, and in strict mode throws
    // UnsupportedError("strict") if there are any to fix.
    void report(std::ostream& log);

    // Relative file names are printed relative to this directory.
    void setCaseDir(const std::string& dir) { caseDir_ = dir; }
    const std::string& caseDir() const { return caseDir_; }
    void clear();

private:
    struct Watched {
        std::string file;
        Dictionary dict;
        std::vector<UnreadRule> rules;
        // Earlier copies of the same file (a region's own Case, a rebuilt
        // solver): what any copy read counts as read.
        std::vector<Dictionary> earlier;
    };
    void scan(const Dictionary& d, const std::string& prefix, const Watched& w, UnreadLevel floor);
    std::string relative(const std::string& file) const;

    std::vector<Notice> notices_;
    std::set<std::tuple<int, std::string, std::string>> seen_;
    std::vector<Watched> watched_;
    std::size_t printed_ = 0;
    std::string caseDir_;
    bool showAll_ = false, strict_ = false;
};

// Process-wide notice list (one case per process).
Notices& notices();

// Checks for case features VelaCFD does not support and that would change
// the answer if skipped (fvOptions/fvModels/fvConstraints, MRF, dynamic
// meshes, decomposed-only cases); calls refuse() for those and records
// notices for harmless ones (function objects, libs, ...).
// movingMesh: the solver moves meshes (a dynamicMotionSolverFvMesh is then
// checked by the motion itself, vela/fv/mesh_motion.hpp).
// True when every library of a `libs` entry holds only models VelaCFD
// implements itself (or refuses by name), so the entry needs no notice.
bool knownLibraries(const Entry& libs);

void checkCaseSupport(const std::string& caseDir, const Dictionary& controlDict, bool movingMesh = false,
                      bool refiningMesh = false, bool interfaceTracking = false, bool meshToMesh = false,
                      bool staticSolver = false);

}  // namespace vela::io
