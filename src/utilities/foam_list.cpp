// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamListTimes` and `vela foamListRegions`: OpenFOAM v1912's
// listing tools, as scripts use them ($(foamListTimes -latestTime),
// for region in $(foamListRegions solid)).
//
// foamListTimes selects like OpenFOAM's timeSelector with -constant and
// -withZero offered:
//  - the times are constant/ (when it exists) then every directory whose
//    name reads as a number, sorted by value;
//  - by default all are selected; -latestTime keeps only the last (never
//    constant/); -time <ranges> keeps the times in "a:b", ":b", "a:" ranges
//    and, for each single value, the nearest time; -latestTime adds the
//    last one to -time's;
//  - constant/ only with -constant; 0/ only with -withZero (always dropped
//    with -noZero), even when -latestTime or -time picked it;
//  - -processor lists processor0/'s times; -rm removes the selected time
//    directories (in every processor directory with -processor) instead
//    of listing them.
// foamListRegions prints the regions of constant/regionProperties, by
// region type in alphabetical order, or for the types given (an unknown
// type is reported on standard error).
#include "vela/utilities/foam_list.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>

#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct Instant {
    double value;
    std::string name;
};

bool readNumber(const std::string& s, double& v) {
    if (s.empty()) return false;
    const char* b = s.data();
    const char* e = s.data() + s.size();
    if (*b == '+') ++b;
    auto r = std::from_chars(b, e, v);
    return r.ec == std::errc() && r.ptr == e;
}

std::vector<Instant> findTimes(const fs::path& dir) {
    std::vector<Instant> times;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_directory(ec)) continue;
        const std::string name = e.path().filename().string();
        double v = 0;
        if (readNumber(name, v)) times.push_back({v, name});
    }
    std::sort(times.begin(), times.end(), [](const Instant& a, const Instant& b) { return a.value < b.value; });
    if (fs::is_directory(dir / "constant", ec)) times.insert(times.begin(), Instant{0, "constant"});
    return times;
}

// OpenFOAM's timeSelector on `times`.
std::vector<Instant> select(const std::vector<Instant>& times, bool latest, const std::string* ranges, bool constant,
                            bool withZero, bool noZero) {
    if (times.empty()) return times;
    std::vector<bool> sel(times.size(), true);
    int constantIdx = -1, zeroIdx = -1, latestIdx = -1;
    for (std::size_t i = 0; i < times.size(); ++i) {
        if (times[i].name == "constant")
            constantIdx = static_cast<int>(i);
        else if (times[i].value == 0 && zeroIdx < 0)
            zeroIdx = static_cast<int>(i);
        if (constantIdx >= 0 && zeroIdx >= 0) break;
    }
    if (latest) {
        std::fill(sel.begin(), sel.end(), false);
        latestIdx = static_cast<int>(times.size()) - 1;
        if (latestIdx == constantIdx) latestIdx = -1;
    }
    if (ranges) {
        std::fill(sel.begin(), sel.end(), false);
        std::string r = *ranges;
        for (char& c : r)
            if (c == ',') c = ' ';
        std::size_t pos = 0;
        while (pos < r.size()) {
            while (pos < r.size() && std::isspace(static_cast<unsigned char>(r[pos]))) ++pos;
            std::size_t end = pos;
            while (end < r.size() && !std::isspace(static_cast<unsigned char>(r[end]))) ++end;
            if (end == pos) break;
            const std::string item = r.substr(pos, end - pos);
            pos = end;
            if (item == "none") continue;
            const auto colon = item.find(':');
            if (colon == std::string::npos) {
                double v = 0;
                if (!readNumber(item, v)) throw std::runtime_error("-time: cannot read '" + item + "'");
                int nearest = -1;
                double best = 1e300;
                for (std::size_t i = 0; i < times.size(); ++i) {
                    if (times[i].name == "constant") continue;
                    const double d = std::abs(times[i].value - v);
                    if (d < best) best = d, nearest = static_cast<int>(i);
                }
                if (nearest >= 0) sel[static_cast<std::size_t>(nearest)] = true;
            } else {
                const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                double lo = -1e300, hi = 1e300;
                if (!a.empty() && !readNumber(a, lo)) throw std::runtime_error("-time: cannot read '" + item + "'");
                if (!b.empty() && !readNumber(b, hi)) throw std::runtime_error("-time: cannot read '" + item + "'");
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (times[i].name != "constant" && times[i].value >= lo && times[i].value <= hi) sel[i] = true;
            }
        }
    }
    if (latestIdx >= 0) sel[static_cast<std::size_t>(latestIdx)] = true;
    if (constantIdx >= 0) sel[static_cast<std::size_t>(constantIdx)] = constant;
    if (zeroIdx >= 0) sel[static_cast<std::size_t>(zeroIdx)] = noZero ? false : withZero;
    std::vector<Instant> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (sel[i]) out.push_back(times[i]);
    return out;
}

bool isProcessorDir(const std::string& name) {
    if (name.rfind("processor", 0) != 0 || name.size() == 9) return false;
    return std::all_of(name.begin() + 9, name.end(),
                       [](char c) { return std::isdigit(static_cast<unsigned char>(c)); });
}

}  // namespace

int runFoamListTimes(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::optional<std::string> ranges;
        bool latest = false, constant = false, withZero = false, noZero = false, processor = false, rm = false,
             verbose = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamListTimes [-case <dir>] [-time <ranges>] [-latestTime] [-constant]\n"
                             "       [-withZero] [-noZero] [-processor] [-rm] [-verbose]\n"
                             "List the time directories of a case (or remove them with -rm), as OpenFOAM's\n"
                             "foamListTimes does.\n";
                return 0;
            } else if (s == "-case" && more) {
                caseDir = argv[++i];
            } else if (s == "-time" && more) {
                ranges = argv[++i];
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-constant") {
                constant = true;
            } else if (s == "-withZero") {
                withZero = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-processor") {
                processor = true;
            } else if (s == "-rm") {
                rm = true;
            } else if (s == "-verbose") {
                verbose = true;
            } else {
                io::refuse("foamListTimes", s + " is not supported");
            }
        }
        const fs::path root(caseDir);
        if (!fs::is_directory(root)) throw std::runtime_error("Case directory " + caseDir + " does not exist");
        std::vector<std::string> procDirs;
        if (processor) {
            std::error_code ec;
            for (const auto& e : fs::directory_iterator(root, ec))
                if (e.is_directory(ec) && isProcessorDir(e.path().filename().string()))
                    procDirs.push_back(e.path().filename().string());
            if (procDirs.empty()) throw std::runtime_error("No processor* directories found");
        }
        const std::vector<Instant> times = select(findTimes(processor ? root / "processor0" : root), latest,
                                                  ranges ? &*ranges : nullptr, constant, withZero, noZero);
        if (!rm) {
            for (const Instant& t : times) std::cout << t.name << "\n";
            std::cout.flush();
            return 0;
        }
        const std::size_t n = times.size();
        if (verbose && (!processor || !procDirs.empty())) {
            if (processor)
                std::cerr << "Removing " << n << " times in " << procDirs.size() << " processor directories\n";
            else
                std::cerr << "Removing " << n << " time directories\n";
        }
        for (std::size_t k = n; k-- > 0;) {
            const std::string& name = times[k].name;
            if (verbose) std::cerr << "    rm " << name << " [" << (n - k) << '/' << n << "]\n";
            std::error_code ec;
            if (processor)
                for (const std::string& p : procDirs) fs::remove_all(root / p / name, ec);
            else
                fs::remove_all(root / name, ec);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamListTimes):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

int runFoamListRegions(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::vector<std::string> types;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamListRegions [-case <dir>] [regionType ...]\n"
                             "List the regions of constant/regionProperties (of the given types), as\n"
                             "OpenFOAM's foamListRegions does.\n";
                return 0;
            } else if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("foamListRegions", s + " is not supported");
            } else {
                types.push_back(s);
            }
        }
        const fs::path file = fs::path(caseDir) / "constant" / "regionProperties";
        if (!io::fileExists(file.string())) throw std::runtime_error("Cannot find " + file.string());
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(file.string(), po);
        // regions ( type (names...) type (names...) ... );
        std::map<std::string, std::vector<std::string>> byType;
        const io::TokenList& t = d.lookupStream("regions");
        std::size_t i = 0;
        auto expect = [&](char c) {
            if (i >= t.size() || !t[i].isPunct(c))
                throw std::runtime_error(file.string() + ": cannot read the regions list");
            ++i;
        };
        expect('(');
        while (i < t.size() && !t[i].isPunct(')')) {
            if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
            const std::string type = t[i++].text;
            expect('(');
            std::vector<std::string>& names = byType[type];
            names.clear();
            while (i < t.size() && !t[i].isPunct(')')) {
                if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
                names.push_back(t[i++].text);
            }
            expect(')');
        }
        expect(')');
        if (types.empty()) {
            for (const auto& [type, names] : byType)
                for (const std::string& n : names) std::cout << n << "\n";
        } else {
            std::vector<std::string> known;
            for (const std::string& ty : types) {
                if (byType.count(ty))
                    known.push_back(ty);
                else
                    std::cerr << "No region-type: " << ty << "\n";
            }
            for (const std::string& ty : known)
                for (const std::string& n : byType[ty]) std::cout << n << "\n";
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamListRegions):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
