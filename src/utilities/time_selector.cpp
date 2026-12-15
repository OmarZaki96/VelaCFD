// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "time_selector.hpp"

#include <dirent.h>
#include <sys/stat.h>

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <ostream>
#include <string>

#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

bool equalish(double a, double b) { return std::abs(a - b) <= 1e-300; }  // OpenFOAM equal(): VSMALL

struct Range {
    enum Kind { none, single, ge, le, between, always } kind = none;
    double lo = 0, hi = 0;
    bool matches(double v) const {
        switch (kind) {
            case single:
                return equalish(v, lo);
            case ge:
                return v >= lo;
            case le:
                return v <= hi;
            case between:
                return v >= lo && v <= hi;
            case always:
                return true;
            default:
                return false;
        }
    }
};

bool readNumber(const std::string& s, double& v) {
    if (s.empty()) return false;
    char* end = nullptr;
    errno = 0;
    v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || errno == ERANGE) return false;
    while (*end == ' ' || *end == '\t' || *end == '\n' || *end == '\r') ++end;
    return *end == '\0';
}

// scalarRange::parse; false for an item OpenFOAM reports as bad.
bool parseRange(const std::string& item, Range& r) {
    r = Range{};
    const std::size_t colon = item.find(':');
    double a = 0, b = 0;
    if (colon == std::string::npos) {
        if (item.size() >= 4) {
            // The only Switch words of four or more letters.
            if (item == "true") return r.kind = Range::always, true;
            if (item == "false" || item == "none") return true;
        }
        if (readNumber(item, a)) r.kind = Range::single, r.lo = r.hi = a;
    } else if (item.find(':', colon + 1) != std::string::npos) {
        return false;
    } else if (colon == 0) {
        if (readNumber(item.substr(1), b)) r.kind = Range::le, r.hi = b;
    } else if (colon == item.size() - 1) {
        if (readNumber(item.substr(0, colon), a)) r.kind = Range::ge, r.lo = a;
    } else if (readNumber(item.substr(0, colon), a) && readNumber(item.substr(colon + 1), b)) {
        if (a > b) {
            r.kind = Range::none;
        } else if (equalish(a, b)) {
            r.kind = Range::single, r.lo = r.hi = a;
        } else {
            r.kind = Range::between, r.lo = a, r.hi = b;
        }
    }
    return r.kind != Range::none;
}

std::vector<Range> parseRanges(const std::string& text, std::ostream* info) {
    std::vector<Range> out;
    std::string item;
    auto flush = [&] {
        if (item.empty()) return;
        Range r;
        if (parseRange(item, r)) {
            out.push_back(r);
        } else if (info) {
            *info << "Bad scalar-range while parsing: \"" << item << "\"\n";
        }
        item.clear();
    };
    for (char c : text) {
        if (c == ' ' || c == ',' || c == ';') {
            flush();
        } else {
            item += c;
        }
    }
    flush();
    return out;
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

}  // namespace

// Foam::readDir(dir, FILE) in readdir order.
std::vector<std::string> foamReadDirFiles(const std::string& dir) {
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

std::vector<std::string> foamReadDirDirs(const std::string& dir) {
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

std::vector<io::TimeDir> selectTimeDirs(const std::string& caseDir, const TimeOptions& o, std::ostream* info) {
    const std::vector<io::TimeDir> times = io::listTimes(caseDir);
    if (times.empty()) return times;
    std::vector<char> take(times.size(), 1);
    long zeroIdx = -1;
    for (std::size_t i = 0; i < times.size(); ++i) {
        if (times[i].value == 0) {
            zeroIdx = static_cast<long>(i);
            break;
        }
    }
    if (o.latest) take.assign(times.size(), 0);
    if (o.time) {
        const std::vector<Range> ranges = parseRanges(o.ranges, info);
        take.assign(times.size(), 0);
        for (std::size_t i = 0; i < times.size(); ++i)
            for (const Range& r : ranges) take[i] = take[i] || r.matches(times[i].value);
        for (const Range& r : ranges) {
            if (r.kind != Range::single) continue;
            // The nearest time (the first of equally near ones).
            long best = -1;
            double d = 1e15;
            for (std::size_t i = 0; i < times.size(); ++i) {
                const double diff = std::abs(times[i].value - r.lo);
                if (diff < d) d = diff, best = static_cast<long>(i);
            }
            if (best >= 0) take[static_cast<std::size_t>(best)] = 1;
        }
    }
    if (o.latest) take.back() = 1;
    if (zeroIdx >= 0) {
        if (o.noZero) {
            take[static_cast<std::size_t>(zeroIdx)] = 0;
        } else if (o.withZeroOption) {
            take[static_cast<std::size_t>(zeroIdx)] = o.withZero;
        }
    }
    std::vector<io::TimeDir> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (take[i]) out.push_back(times[i]);
    return out;
}

void warnBinaryCompression(const std::string& caseDir, std::ostream& os) {
    namespace fs = std::filesystem;
    // Time::readDict refuses to compress binary files.
    const std::string cdPath = (fs::path(caseDir) / "system" / "controlDict").string();
    const io::TokenList toks = io::tokenize(io::readFileContents(cdPath), cdPath);
    std::size_t first = 0;
    if (!toks.empty() && toks[0].isWord() && toks[0].text == "FoamFile") {
        int depth = 0;
        for (first = 1; first < toks.size(); ++first) {
            if (toks[first].isPunct('{')) ++depth;
            if (toks[first].isPunct('}') && --depth == 0) {
                ++first;
                break;
            }
        }
    }
    int from = first < toks.size() ? toks[first].line : 0;
    int to = toks.empty() ? 0 : toks.back().line;
    // dictionary::startLineNumber/endLineNumber: the first token of the
    // first entry and the last token of the last entry, recursing into
    // sub-dictionaries; included files keep their own line numbers.
    try {
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(cdPath, po);
        auto edge = [](const io::Dictionary& dict, bool last, auto&& self) -> int {
            const io::Entry* pick = nullptr;
            for (const io::Entry* e : dict.entries()) {
                if (!last && !pick) pick = e;
                if (last) pick = e;
            }
            if (!pick) return -1;
            if (pick->isDict()) return self(pick->dict(), last, self);
            const io::TokenList& t = pick->stream();
            return t.empty() ? -1 : (last ? t.back().line : t.front().line);
        };
        const int a = edge(d, false, edge), b = edge(d, true, edge);
        if (a >= 0 && b >= 0) {
            from = a;
            to = b;
        }
    } catch (const std::exception&) {
    }
    os << "--> FOAM Warning : \n    From function virtual void Foam::Time::readDict()\n    in file "
          "db/Time/TimeIO.C at line 410\n    Reading \""
       << fs::absolute(cdPath).lexically_normal().string() << "\""
       << (from < to ? " from line " + std::to_string(from) + " to line " + std::to_string(to)
                     : " at line " + std::to_string(from))
       << "\n    Disabled binary format compression (inefficient/ineffective)\n";
}

}  // namespace vela::utilities
