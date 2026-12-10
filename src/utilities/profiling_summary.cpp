// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela profilingSummary`: OpenFOAM v1912's profilingSummary. For every
// selected time of a decomposed case it reads <time>/uniform/profiling of
// each processor<N> directory and writes
// postProcessing/profiling/<time>/profiling, a copy of processor0's
// `profiling` and `memInfo` sections in which every number that differs
// between processors becomes "( max avg min )":
//  - `profiling` holds one dictionary per trigger, written in natural order
//    (trigger2 before trigger10), with calls, totalTime, childTime and
//    maxMem summarized and "processor0" removed from the end of
//    descriptions; `memInfo` holds size and free;
//  - a trigger missing on any processor is left out, as is a number some
//    processor lacks; other sections (sysInfo, cpuInfo) are dropped;
//  - a time for which some processor has no profiling file is skipped
//    ("found n/N profiling files").
// The average is the sum of the sorted values divided by the processor
// count; numbers are written at controlDict's writePrecision. Times are
// selected as OpenFOAM's timeSelector does with -constant and -withZero
// offered (0/ and constant/ only on request), from processor0's times.
#include "vela/utilities/profiling_summary.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>

#include "vela/io/dictionary.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_dictionary.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;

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

// constant/ (if present) then the numeric directories, by value.
std::vector<Instant> findTimes(const fs::path& dir) {
    std::vector<Instant> times;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_directory(ec)) continue;
        const std::string name = e.path().filename().string();
        double v = 0;
        if (readNumber(name, v)) times.push_back({v, name});
    }
    std::stable_sort(times.begin(), times.end(),
                     [](const Instant& a, const Instant& b) { return a.value < b.value; });
    if (fs::is_directory(dir / "constant", ec)) times.insert(times.begin(), Instant{0, "constant"});
    return times;
}

// timeSelector::select with -constant and -withZero offered.
std::vector<Instant> select(const std::vector<Instant>& times, bool latest, const std::optional<std::string>& ranges,
                            bool constant, bool withZero, bool noZero) {
    std::vector<bool> sel(times.size(), !latest && !ranges);
    int constantIdx = -1, zeroIdx = -1;
    for (std::size_t i = 0; i < times.size(); ++i) {
        if (times[i].name == "constant")
            constantIdx = static_cast<int>(i);
        else if (times[i].value == 0 && zeroIdx < 0)
            zeroIdx = static_cast<int>(i);
    }
    if (ranges) {
        std::string r = *ranges;
        for (char& c : r)
            if (c == ',' || c == ';') c = ' ';
        std::size_t pos = 0;
        while (pos < r.size()) {
            while (pos < r.size() && std::isspace(static_cast<unsigned char>(r[pos]))) ++pos;
            std::size_t end = pos;
            while (end < r.size() && !std::isspace(static_cast<unsigned char>(r[end]))) ++end;
            if (end == pos) break;
            const std::string item = r.substr(pos, end - pos);
            pos = end;
            if (item == "none" || item == "false") continue;
            const auto colon = item.find(':');
            if (colon == std::string::npos) {
                double v = 0;
                if (!readNumber(item, v)) {
                    std::cout << "Bad scalar-range while parsing: \"" << item << "\"\n";
                    continue;
                }
                int nearest = -1;
                double best = 1e15;
                for (std::size_t i = 0; i < times.size(); ++i) {
                    if (times[i].name == "constant") continue;
                    const double d = std::abs(times[i].value - v);
                    if (d < best) best = d, nearest = static_cast<int>(i);
                }
                if (nearest >= 0) sel[static_cast<std::size_t>(nearest)] = true;
            } else {
                const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                double lo = -1e300, hi = 1e300;
                if ((!a.empty() && !readNumber(a, lo)) || (!b.empty() && !readNumber(b, hi))) {
                    std::cout << "Bad scalar-range while parsing: \"" << item << "\"\n";
                    continue;
                }
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (times[i].name != "constant" && times[i].value >= lo && times[i].value <= hi) sel[i] = true;
            }
        }
    }
    if (latest && !times.empty() && static_cast<int>(times.size()) - 1 != constantIdx) sel.back() = true;
    if (constantIdx >= 0) sel[static_cast<std::size_t>(constantIdx)] = constant;
    if (zeroIdx >= 0) sel[static_cast<std::size_t>(zeroIdx)] = sel[static_cast<std::size_t>(zeroIdx)] && withZero && !noZero;
    std::vector<Instant> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (sel[i]) out.push_back(times[i]);
    return out;
}

// stringOps::natural_sort: digit runs compare by value.
bool naturalLess(const std::string& a, const std::string& b) {
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        const bool da = std::isdigit(static_cast<unsigned char>(a[i])) != 0;
        const bool db = std::isdigit(static_cast<unsigned char>(b[j])) != 0;
        if (da && db) {
            std::size_t ie = i, je = j;
            while (ie < a.size() && std::isdigit(static_cast<unsigned char>(a[ie]))) ++ie;
            while (je < b.size() && std::isdigit(static_cast<unsigned char>(b[je]))) ++je;
            // Compare the runs as numbers: strip leading zeros, then length, then digits.
            std::size_t is = i, js = j;
            while (is + 1 < ie && a[is] == '0') ++is;
            while (js + 1 < je && b[js] == '0') ++js;
            if (ie - is != je - js) return ie - is < je - js;
            const int c = a.compare(is, ie - is, b, js, je - js);
            if (c != 0) return c < 0;
            i = ie;
            j = je;
        } else {
            if (a[i] != b[j]) return a[i] < b[j];
            ++i;
            ++j;
        }
    }
    return (a.size() - i) < (b.size() - j);
}

// A plain number entry, as dictionary::readIfPresent<scalar> reads it.
std::optional<double> numberEntry(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e || !e->isStream()) return std::nullopt;
    const io::TokenList& t = e->stream();
    if (t.size() != 1) return std::nullopt;
    if (t[0].type == io::Token::Type::Label) return static_cast<double>(t[0].labelValue);
    if (t[0].type == io::Token::Type::Scalar) return t[0].scalarValue;
    return std::nullopt;
}

io::Token scalarToken(double v) {
    io::Token t;
    t.type = io::Token::Type::Scalar;
    t.scalarValue = v;
    return t;
}

bool isProcessorDir(const fs::path& p) {
    std::error_code ec;
    return fs::is_directory(p, ec);
}

const std::vector<std::pair<std::string, std::vector<std::string>>>& processing() {
    static const std::vector<std::pair<std::string, std::vector<std::string>>> p{
        {"profiling", {"calls", "totalTime", "childTime", "maxMem"}},
        {"memInfo", {"size", "free"}},
    };
    return p;
}

const std::vector<std::string>* tagsOf(const std::string& level1) {
    for (const auto& [k, v] : processing())
        if (k == level1) return &v;
    return nullptr;
}

// OpenFOAM's fileName::clean on an absolute path.
std::string cleanAbsolute(const fs::path& p) {
    std::string s = fs::absolute(p).lexically_normal().string();
    while (s.size() > 1 && s.back() == '/') s.pop_back();
    return s;
}

}  // namespace

int runProfilingSummary(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        std::optional<std::string> ranges;
        bool latest = false, constant = false, withZero = false, noZero = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela profilingSummary [-case <dir>] [-time <ranges>] [-latestTime] [-constant]\n"
                             "       [-withZero] [-noZero]\n"
                             "Collect profiling information from processor directories and summarize time spent\n"
                             "and number of calls as (max avg min) values, as OpenFOAM's profilingSummary does.\n";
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
            } else {
                throw std::runtime_error("unknown option " + s + " (see vela profilingSummary -help)");
            }
        }
        const fs::path root = cleanAbsolute(caseDir);
        int precision = 6;
        bool profilingActive = false;
        {
            const io::Dictionary control = io::readDictionary((root / "system" / "controlDict").string());
            if (const io::Entry* e = control.findEntry("writePrecision", false, false); e && e->isStream())
                precision = static_cast<int>(control.get<double>("writePrecision"));
            if (const io::Dictionary* p = control.findDict("profiling"))
                profilingActive = p->getOrDefault<bool>("active", true);
        }
        std::cout << "Create time\n\n";
        if (profilingActive) std::cout << "profiling initialized\n";

        int nProcs = 0;
        while (isProcessorDir(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
        if (nProcs == 0) {
            std::cout.flush();
            std::cerr << "\n\n--> FOAM FATAL ERROR: \nNo processor* directories found\n\n"
                         "    From function int main(int, char**)\n    in file profilingSummary.C at line 118.\n\n"
                         "FOAM exiting\n\n";
            return 1;
        }
        const std::vector<Instant> timeDirs =
            select(findTimes(root / "processor0"), latest, ranges, constant, withZero, noZero);
        if (timeDirs.empty()) {
            std::cerr << "\n--> FOAM Warning : \n    From function int main(int, char**)\n"
                         "    in file profilingSummary.C\n    No times selected\n\n";
            return 1;
        }

        std::vector<std::optional<io::Dictionary>> profiles(static_cast<std::size_t>(nProcs));
        for (const Instant& t : timeDirs) {
            std::cout << "Time = " << t.name << "\n";
            const std::string outputName = "postProcessing/profiling/" + t.name + "/profiling";
            int nDict = 0;
            for (int proci = 0; proci < nProcs; ++proci) {
                auto& prof = profiles[static_cast<std::size_t>(proci)];
                prof.reset();
                const fs::path file = root / ("processor" + std::to_string(proci)) / t.name / "uniform" / "profiling";
                std::error_code ec;
                if (fs::is_regular_file(file, ec)) {
                    io::FileHeader header;
                    try {
                        io::Dictionary d = io::readDictionary(file.string(), {}, &header);
                        if (header.present) {
                            if (d.findDict("profiling")) ++nDict;
                            prof = std::move(d);
                        }
                    } catch (const std::exception&) {
                    }
                }
                if (nDict < proci) break;
            }
            if (nDict != nProcs) {
                std::cout << "found " << nDict << "/" << nProcs << " profiling files\n\n";
                continue;
            }

            io::Dictionary summary;
            const io::Dictionary& first = *profiles[0];
            for (const io::Entry* mainEntry : first.entries()) {
                const std::string& level1Name = mainEntry->keyword();
                const std::vector<std::string>* tags = tagsOf(level1Name);
                if (!tags || !mainEntry->isDict() || mainEntry->dict().empty()) continue;
                const io::Dictionary& level1Dict = mainEntry->dict();
                std::vector<std::string> level2Names;
                const bool hasDictEntries = level1Dict.entries().front()->isDict();
                if (hasDictEntries) {
                    level2Names = level1Dict.keys();
                    std::sort(level2Names.begin(), level2Names.end(), naturalLess);
                } else {
                    level2Names = {level1Name};
                }
                summary.set(level1Name, io::Dictionary(level1Name));
                io::Dictionary& outputDict = summary.subDict(level1Name);
                for (const std::string& level2Name : level2Names) {
                    std::vector<std::vector<double>> stats(tags->size());
                    int nEntry = 0;
                    for (const auto& procDict : profiles) {
                        const io::Dictionary* in = procDict->findDict(level1Name);
                        if (in && hasDictEntries) in = in->findDict(level2Name);
                        if (!in) break;
                        ++nEntry;
                        for (std::size_t k = 0; k < tags->size(); ++k)
                            if (auto v = numberEntry(*in, (*tags)[k])) stats[k].push_back(*v);
                    }
                    if (nEntry != nProcs) continue;
                    io::Dictionary* out = nullptr;
                    if (hasDictEntries) {
                        outputDict.set(level2Name, level1Dict.subDict(level2Name));
                        out = outputDict.findDict(level2Name);
                    } else {
                        outputDict.merge(level1Dict, io::Dictionary::MergeMode::Merge);
                        out = &outputDict;
                    }
                    if (const io::Entry* e = out->findEntry("description", false, false);
                        e && e->isStream() && e->stream().size() == 1 &&
                        e->stream()[0].type == io::Token::Type::String) {
                        std::string val = e->stream()[0].text;
                        const std::string suffix = "processor0";
                        if (val.size() >= suffix.size() &&
                            val.compare(val.size() - suffix.size(), suffix.size(), suffix) == 0) {
                            val.erase(val.size() - suffix.size());
                            out->set("description", io::TokenList{io::Token::makeString(val)});
                        }
                    }
                    for (std::size_t k = 0; k < tags->size(); ++k) {
                        std::vector<double>& lst = stats[k];
                        if (static_cast<int>(lst.size()) != nProcs) continue;
                        std::sort(lst.begin(), lst.end());
                        double sum = 0;
                        for (double v : lst) sum += v;
                        const double avg = sum / nProcs;
                        if (lst.front() != lst.back())
                            out->set((*tags)[k], io::TokenList{io::Token::makePunct('('), scalarToken(lst.back()),
                                                               scalarToken(avg), scalarToken(lst.front()),
                                                               io::Token::makePunct(')')});
                    }
                }
            }

            const fs::path outDir = root / "postProcessing" / "profiling" / t.name;
            io::WriteOptions opts;
            opts.precision = precision;
            std::string text = io::fileHeader("dictionary", outDir.string(), "profiling", opts,
                                              "summarized (max avg min) values from " + std::to_string(nProcs) +
                                                  " processors");
            text += openfoamDictionaryText(summary, precision);
            text += io::fileFooter();
            io::writeFileContents((outDir / "profiling").string(), text, false);
            std::cout << "Wrote to \"" << outputName << "\"\n\n";
        }
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "vela profilingSummary: " << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::utilities
