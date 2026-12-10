// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// foamRestoreFields as OpenFOAM v1912 behaves: the files of each selected
// time directory are listed in directory order (hidden files, backups and
// names with quotes or white space left out, ".gz" dropped), put in a word
// hash set, and the targets (the named fields, else every listed name that
// loses the ending) are renamed in hash-table order.

#include "vela/utilities/foam_restore_fields.hpp"

#include <dirent.h>
#include <sys/stat.h>

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <iostream>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

#include "time_selector.hpp"
#include "vela/io/notices.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "vela foamRestoreFields";

bool endsWith(const std::string& s, const std::string& e) {
    return s.size() >= e.size() && s.compare(s.size() - e.size(), e.size(), e) == 0;
}

int statType(const std::string& path) {  // 1 file, 2 directory, 0 other (links followed)
    struct stat st {};
    if (::stat(path.c_str(), &st) != 0) return 0;
    if (S_ISREG(st.st_mode)) return 1;
    if (S_ISDIR(st.st_mode)) return 2;
    return 0;
}

// fileName::isBackup.
bool isBackup(const std::string& s) {
    if (s.empty()) return false;
    if (s.back() == '~') return true;
    const std::size_t dot = s.find_last_of("./");
    if (dot == std::string::npos || dot == 0 || s[dot] == '/') return false;
    const std::string ext = s.substr(dot + 1);
    return ext == "bak" || ext == "BAK" || ext == "old" || ext == "save";
}

bool validName(const std::string& s) {
    for (char c : s)
        if (c == '"' || c == '\'' || std::isspace(static_cast<unsigned char>(c))) return false;
    return true;
}

// Foam::readDir(dir, FILE) in readdir order.
std::vector<std::string> readFiles(const std::string& dir) {
    std::vector<std::string> out;
    DIR* d = ::opendir(dir.c_str());
    if (!d) return out;
    while (const dirent* e = ::readdir(d)) {
        const std::string name = e->d_name;
        if (name.empty() || name[0] == '.' || !validName(name) || isBackup(name)) continue;
        if (statType(dir + "/" + name) != 1) continue;
        const std::size_t dot = name.find_last_of("./");
        if (dot != std::string::npos && dot != 0 && name[dot] == '.' && name.substr(dot + 1) == "gz") {
            out.push_back(name.substr(0, dot));
        } else {
            out.push_back(name);
        }
    }
    ::closedir(d);
    return out;
}

std::vector<std::string> readDirs(const std::string& dir) {
    std::vector<std::string> out;
    DIR* d = ::opendir(dir.c_str());
    if (!d) return out;
    while (const dirent* e = ::readdir(d)) {
        const std::string name = e->d_name;
        if (name.empty() || name[0] == '.' || !validName(name)) continue;
        if (statType(dir + "/" + name) == 2) out.push_back(name);
    }
    ::closedir(d);
    return out;
}

std::size_t hashCapacity(std::size_t n) { return std::max<std::size_t>(8, 2 * n); }

// Foam::mv: into a directory when dst is one.
bool moveFile(const std::string& src, const std::string& dst) {
    if (statType(dst) == 2 && statType(src) != 2) {
        const std::size_t slash = src.find_last_of('/');
        return std::rename(src.c_str(), (dst + "/" + src.substr(slash + 1)).c_str()) == 0;
    }
    return std::rename(src.c_str(), dst.c_str()) == 0;
}

struct Settings {
    std::string ending, bak;
    bool dryRun = false, verbose = false;
};

long restoreFields(const Settings& s, const std::string& dirPath, const std::string& dirName,
                   const std::vector<std::string>& files, const std::vector<std::string>& targetNames) {
    FoamHashOrder existing(hashCapacity(files.size()));
    for (const std::string& f : files) existing.insert(f);
    // An empty set grows to 8 buckets on its first insert.
    FoamHashOrder targets(hashCapacity(targetNames.size()));
    for (const std::string& t : targetNames) targets.insert(t);
    if (targetNames.empty()) {
        for (std::string f : existing.keys()) {
            if (endsWith(f, s.ending)) {
                f.resize(f.size() - s.ending.size());
                if (!f.empty()) targets.insert(f);
            }
        }
    }
    if (s.verbose) std::cout << "directory " << dirName << "\n";
    long count = 0;
    for (const std::string& dst : targets.keys()) {
        const std::string src = dst + s.ending;
        if (!existing.contains(src)) continue;
        if (!s.bak.empty() && existing.contains(dst)) {
            if (s.dryRun || moveFile(dirPath + "/" + dst, dirPath + "/" + dst + s.bak)) {
                std::cout << "    mv  " << dst << "  " << dst + s.bak << "\n";
                ++count;
            }
        }
        if (s.dryRun || moveFile(dirPath + "/" + src, dirPath + "/" + dst)) {
            std::cout << "    mv  " << src << "  " << dst << "\n";
            ++count;
        }
    }
    return count;
}

// OpenFOAM's natural sort of processor directory names (digit runs compared
// as numbers).
bool naturalLess(const std::string& a, const std::string& b) {
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        const bool da = std::isdigit(static_cast<unsigned char>(a[i]));
        const bool db = std::isdigit(static_cast<unsigned char>(b[j]));
        if (da && db) {
            std::size_t ie = i, je = j;
            while (ie < a.size() && std::isdigit(static_cast<unsigned char>(a[ie]))) ++ie;
            while (je < b.size() && std::isdigit(static_cast<unsigned char>(b[je]))) ++je;
            const unsigned long long na = std::stoull(a.substr(i, ie - i));
            const unsigned long long nb = std::stoull(b.substr(j, je - j));
            if (na != nb) return na < nb;
            i = ie, j = je;
        } else {
            if (a[i] != b[j]) return a[i] < b[j];
            ++i, ++j;
        }
    }
    return a.size() - i < b.size() - j;
}

}  // namespace

int runFoamRestoreFields(const std::vector<std::string>& argv) {
    std::string caseDir = ".", method;
    bool haveMethod = false, processor = false;
    Settings settings;
    TimeOptions timeOpts;
    timeOpts.withZeroOption = true;
    bool constant = false;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-method") {
                method = value();
                haveMethod = true;
            } else if (s == "-dry-run") {
                settings.dryRun = true;
            } else if (s == "-verbose") {
                settings.verbose = true;
            } else if (s == "-processor") {
                processor = true;
            } else if (s == "-time") {
                timeOpts.ranges = value();
                timeOpts.time = true;
            } else if (s == "-latestTime") {
                timeOpts.latest = true;
            } else if (s == "-noZero") {
                timeOpts.noZero = true;
            } else if (s == "-withZero") {
                timeOpts.withZero = true;
            } else if (s == "-constant") {
                constant = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamRestoreFields [-case <dir>] -method mean|orig [-dry-run] [-verbose]\n"
                             "                              [-processor] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "                              [-withZero] [-constant] [fieldName ...]\n"
                             "Restore field names by removing the ending, as OpenFOAM's foamRestoreFields\n"
                             "does: -method mean renames <f>Mean to <f> (an existing <f> becomes <f>.orig),\n"
                             "-method orig renames <f>.orig to <f>.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (!haveMethod || (method != "mean" && method != "orig")) {
            std::cout << "Unspecified or unknown method name\nValid methods: 2(mean orig)\n... stopping\n\n";
            return 1;
        }
        if (method == "mean") {
            settings.ending = "Mean";
            settings.bak = ".orig";
        } else {
            settings.ending = ".orig";
        }
        std::vector<std::string> targetNames;
        {
            FoamHashOrder uniq(hashCapacity(args.size()));
            for (const std::string& a : args)
                if (uniq.insert(a)) targetNames.push_back(a);
        }
        if (settings.verbose) {
            std::cout << "\nusing method=" << method << "\n";
            if (targetNames.empty()) {
                std::cout << "autodetect fields\n";
            } else {
                std::cout << "with fields " << targetNames.size() << "(";
                for (std::size_t i = 0; i < targetNames.size(); ++i) std::cout << (i ? " " : "") << targetNames[i];
                std::cout << ")\n";
            }
        }

        std::vector<std::string> procDirs;
        std::string timeCase = caseDir;
        if (processor) {
            static const std::regex procRe("processors?[0-9]+(_[0-9]+-[0-9]+)?");
            long maxProc = -1;
            for (const std::string& d : readDirs(caseDir)) {
                if (d.rfind("processors", 0) == 0) {
                    io::refuse(kTool, "collated processor directories (" + d + ")");
                }
                if (d.rfind("processor", 0) == 0 && std::regex_match(d, procRe)) {
                    procDirs.push_back(d);
                    maxProc = std::max(maxProc, std::stol(d.substr(9)));
                }
            }
            if (maxProc < 0) throw std::runtime_error("No processor* directories found");
            std::sort(procDirs.begin(), procDirs.end(), naturalLess);
            timeCase = caseDir + "/processor0";
        }

        std::vector<io::TimeDir> times = selectTimeDirs(timeCase, timeOpts, &std::cout);
        if (constant && statType(timeCase + "/constant") == 2) times.insert(times.begin(), io::TimeDir{0, "constant"});

        long lead = -1;
        if (times.empty()) {
            std::cout << "No times selected\n";
        } else if (processor && !procDirs.empty()) {
            const auto it = std::find(procDirs.begin(), procDirs.end(), "processor0");
            lead = it == procDirs.end() ? 0 : static_cast<long>(it - procDirs.begin());
        }
        for (const io::TimeDir& t : times) {
            std::cout << "\nTime = " << t.name << "\n";
            long count = 0;
            if (processor) {
                std::vector<std::string> files;
                if (lead >= 0)
                    files = readFiles(caseDir + "/" + procDirs[static_cast<std::size_t>(lead)] + "/" + t.name);
                for (const std::string& pd : procDirs)
                    count += restoreFields(settings, caseDir + "/" + pd + "/" + t.name, t.name, files, targetNames);
            } else {
                count += restoreFields(settings, caseDir + "/" + t.name, t.name, readFiles(caseDir + "/" + t.name),
                                       targetNames);
            }
            if (settings.dryRun) std::cout << "dry-run: ";
            std::cout << "moved " << count << " files\n";
        }
        std::cout << "\nEnd\n\n";
        std::cout.flush();
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
