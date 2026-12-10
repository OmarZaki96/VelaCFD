// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamUpgradeCyclics`: OpenFOAM v1912's foamUpgradeCyclics. Splits
// every old-style cyclic patch (type cyclic without neighbourPatch) of
// constant/polyMesh/boundary, and of <time>/polyMesh/boundary, into
// <name>_half0 and <name>_half1 (half the faces each, neighbourPatch
// appended), then renames the old patch's entry in the boundaryField of
// every vol, point and surface field of the selected times to _half0 (its
// value removed) and appends a copy as _half1. Already split patches named
// <old>_half0/_half1 register <old> the same way. Fields are processed in
// OpenFOAM's HashTable order of the old names; each rewritten file is first
// moved to <file>.old (.old01, ... when taken), and is written back as
// OpenFOAM writes a dictionary (numbers at writePrecision).
//
// Times: all time directories (0 included) unless -time, -latestTime,
// -noZero or -constant say otherwise; with none, constant.
//
// Refused: -region, writeFormat binary, compressed (.gz) field or boundary
// files, fields named *.old, dictionary directives and $variables in the
// files rewritten, boundaryField entries matched only through a regular
// expression, and split patches with only one half.
#include "vela/utilities/foam_upgrade_cyclics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamUpgradeCyclics";

// HashTable<word> as foamUpgradeCyclics fills it: insert keeps the first value.
struct NameTable {
    FoamHashOrder order;
    std::map<std::string, std::string> values;
    void insert(const std::string& k, const std::string& v) {
        if (order.insert(k)) values[k] = v;
    }
};

std::string absPath(const fs::path& p) { return fs::absolute(p).lexically_normal().string(); }

void refuseDirectives(const fs::path& file) {
    const std::string text = io::readFileContents(file.string());
    static const std::regex re(
        R"(#(include|calc|codeStream|eval|remove|input|inputMode|neg|if|ifeq|ifneq|else|endif|word)\b|\$)");
    // Comments are harmless; strip them roughly before the check.
    static const std::regex comments(R"(//[^\n]*|/\*[\s\S]*?\*/)");
    if (std::regex_search(std::regex_replace(text, comments, ""), re))
        io::refuse(kTool, file.string() + ": dictionary directives or $variables (kept verbatim by OpenFOAM)");
}

// mvBak(path, "old"): the first free of path.old, path.old01 .. path.old99.
std::string moveToBackup(const fs::path& src) {
    if (!fs::exists(src)) return "";
    for (int n = 0; n <= 99; ++n) {
        std::string dst = src.string() + ".old";
        if (n) {
            char idx[8];
            std::snprintf(idx, sizeof idx, "%02d", n);
            dst += idx;
        }
        if (!fs::exists(dst) || n == 99) {
            fs::rename(src, dst);
            return dst;
        }
    }
    return "";
}

// A copy of `d` with the entry `oldKey` (literal) renamed to `newKey`.
io::Dictionary renamed(const io::Dictionary& d, const std::string& oldKey, const std::string& newKey) {
    io::Dictionary out(d.name());
    for (const io::Entry* e : d.entries()) {
        std::unique_ptr<io::Entry> c;
        const bool hit = e->keyword() == oldKey && !e->isPattern();
        const std::string key = hit ? newKey : e->keyword();
        if (e->isDict())
            c = std::make_unique<io::Entry>(key, hit ? false : e->isPattern(),
                                            std::make_unique<io::Dictionary>(e->dict()));
        else
            c = std::make_unique<io::Entry>(key, hit ? false : e->isPattern(), e->stream());
        if (!hit) c->setQuoted(e->quoted());
        out.add(std::move(c), io::Dictionary::MergeMode::Error);
    }
    return out;
}

std::string headerOf(const std::string& cls, const std::string& location, const std::string& object,
                     const io::WriteOptions& wo) {
    return io::fileHeader(cls, location, object, wo);
}

void rewriteBoundary(bool dryRun, const fs::path& file, const std::string& location, NameTable& thisNames,
                     NameTable& nbrNames, const io::WriteOptions& wo, int precision) {
    std::cout << "Reading boundary from \"" << absPath(file) << "\"\n";
    if (fs::exists(file.string() + ".gz")) io::refuse(kTool, file.string() + ".gz: compressed boundary files");
    refuseDirectives(file);
    std::vector<io::PatchInfo> patches = io::readBoundary(file.parent_path().string());

    int nOld = 0;
    for (const io::PatchInfo& p : patches)
        if (p.dict.get<std::string>("type") == "cyclic" && !p.dict.found("neighbourPatch")) {
            std::cout << "Patch " << p.name
                      << " does not have 'neighbourPatch' entry; assuming it is of the old type.\n";
            ++nOld;
        }
    std::cout << "Detected " << nOld << " old cyclics.\n\n";

    struct Out {
        std::string name;
        io::Dictionary dict;
    };
    std::vector<Out> all;  // added halves right after their first halves (PtrList::reorder)
    for (const io::PatchInfo& p : patches) {
        const std::string& name = p.name;
        if (p.dict.get<std::string>("type") != "cyclic") {
            all.push_back({name, p.dict});
            continue;
        }
        if (p.dict.found("neighbourPatch")) {
            all.push_back({name, p.dict});
            auto i = name.rfind("_half0");
            if (i != std::string::npos) {
                thisNames.insert(name.substr(0, i), name);
                std::cout << "Detected converted cyclic patch " << name << " ; assuming it originates from "
                          << name.substr(0, i) << "\n";
            } else if ((i = name.rfind("_half1")) != std::string::npos) {
                nbrNames.insert(name.substr(0, i), name);
                std::cout << "Detected converted cyclic patch " << name << " ; assuming it originates from "
                          << name.substr(0, i) << "\n";
            }
            continue;
        }
        const std::int64_t nFaces = p.dict.get<std::int64_t>("nFaces");
        const std::int64_t startFace = p.dict.get<std::int64_t>("startFace");
        std::cout << "Detected old style cyclic patch " << name << " with\n    nFaces    : " << nFaces
                  << "\n    startFace : " << startFace << "\n";
        const std::string thisName = name + "_half0", nbrName = name + "_half1";
        thisNames.insert(name, thisName);
        nbrNames.insert(name, nbrName);
        io::Dictionary thisDict = p.dict;
        thisDict.setText("neighbourPatch", nbrName);
        thisDict.setText("nFaces", std::to_string(nFaces / 2));
        io::Dictionary nbrDict = p.dict;
        nbrDict.setText("neighbourPatch", thisName);
        nbrDict.setText("nFaces", std::to_string(nFaces / 2));
        nbrDict.setText("startFace", std::to_string(startFace + nFaces / 2));
        std::cout << "Replaced with patches\n"
                  << thisName << " with\n    nFaces    : " << nFaces / 2 << "\n    startFace : " << startFace << "\n"
                  << nbrName << " with\n    nFaces    : " << nFaces / 2
                  << "\n    startFace : " << startFace + nFaces / 2 << "\n\n";
        all.push_back({thisName, thisDict});
        all.push_back({nbrName, nbrDict});
    }
    if (nOld == 0) {
        std::cout << "No changes made to boundary file.\n\n";
        return;
    }
    if (dryRun) return;
    std::string out = headerOf("polyBoundaryMesh", location, "boundary", wo) + "\n";
    out += std::to_string(all.size()) + "\n(\n";
    for (const Out& o : all) {
        io::Dictionary wrap;
        wrap.set(o.name, o.dict);
        std::string s = openfoamDictionaryText(wrap, precision);
        // Indent the entry one level, as a list element.
        std::string ind;
        std::size_t pos = 0;
        while (pos < s.size()) {
            const std::size_t e = s.find('\n', pos);
            const std::string line = s.substr(pos, e - pos);
            ind += (line.empty() ? "" : "    ") + line + "\n";
            pos = e + 1;
        }
        out += ind + "\n";
    }
    out += ")\n" + io::fileFooter();
    const std::string bak = moveToBackup(file);
    if (!bak.empty()) std::cout << "Backup to    \"" << absPath(bak) << "\"\n";
    std::cout << "Write  to    \"" << absPath(file) << "\"\n\n";
    io::writeFileContents(file.string(), out, false);
}

void rewriteField(bool dryRun, const fs::path& file, const std::string& cls, const std::string& location,
                  const NameTable& thisNames, const NameTable& nbrNames, const io::WriteOptions& wo, int precision,
                  const io::ParseOptions& po) {
    const std::string fieldName = file.filename().string();
    std::cout << "Loading field " << fieldName << "\n";
    refuseDirectives(file);
    io::Dictionary dict = io::readDictionary(file.string(), po);
    if (!dict.isDict("boundaryField")) throw std::runtime_error(file.string() + ": Entry 'boundaryField' not found");
    io::Dictionary bf = dict.subDict("boundaryField");
    int nChanged = 0;
    for (const std::string& patchName : thisNames.order.keys()) {
        const std::string& newName = thisNames.values.at(patchName);
        std::cout << "Looking for entry for patch " << patchName << "\n";
        const bool foundOld = bf.findEntry(patchName, false, true) != nullptr;
        const bool foundNew = bf.findEntry(newName, false, false) != nullptr;
        if (!foundOld || foundNew) continue;
        const io::Entry* lit = bf.findEntry(patchName, false, false);
        if (!lit || lit->isPattern())
            io::refuse(kTool, file.string() + ": patch " + patchName + " matched only through a regular expression");
        if (!lit->isDict())
            throw std::runtime_error(file.string() + ": boundaryField/" + patchName + " is not a dictionary");
        auto nb = nbrNames.values.find(patchName);
        if (nb == nbrNames.values.end())
            io::refuse(kTool, "split cyclic " + newName + " without a matching _half1 patch");
        std::cout << "    Changing entry " << patchName << " to " << newName << "\n";
        io::Dictionary patchDict = lit->dict();
        patchDict.remove("value");
        bf = renamed(bf, patchName, newName);
        bf.set(newName, patchDict);
        if (bf.findEntry(nb->second, false, false)) {
            std::cout << "--> FOAM Warning : attempt to add entry " << nb->second << " which already exists\n";
        } else {
            bf.set(nb->second, patchDict);
        }
        std::cout << "    Adding entry " << nb->second << "\n";
        ++nChanged;
    }
    if (nChanged == 0) {
        std::cout << "No changes made to field " << fieldName << "\n\n";
        return;
    }
    if (!dryRun) {
        dict.set("boundaryField", bf);
        std::string out = headerOf(cls, location, fieldName, wo);
        out += openfoamDictionaryText(dict, precision) + io::fileFooter();
        const std::string bak = moveToBackup(file);
        if (!bak.empty()) std::cout << "Backup to    \"" << absPath(bak) << "\"\n";
        std::cout << "Write  to    \"" << absPath(file) << "\"\n";
        io::writeFileContents(file.string(), out, wo.compress);
    }
    std::cout << "\n";
}

// OpenFOAM's timeSelector: a single value picks the nearest time, ranges
// a:b are inclusive.
std::vector<io::TimeDir> selectByRanges(const std::vector<io::TimeDir>& times, const std::string& ranges) {
    std::string r = ranges;
    std::replace(r.begin(), r.end(), ',', ' ');
    std::vector<bool> sel(times.size(), false);
    std::size_t pos = 0;
    while (pos < r.size()) {
        while (pos < r.size() && r[pos] == ' ') ++pos;
        std::size_t end = r.find(' ', pos);
        if (end == std::string::npos) end = r.size();
        if (end > pos) {
            const std::string item = r.substr(pos, end - pos);
            const auto colon = item.find(':');
            if (colon == std::string::npos) {
                const double v = std::stod(item);
                std::size_t best = 0;
                for (std::size_t i = 1; i < times.size(); ++i)
                    if (std::abs(times[i].value - v) < std::abs(times[best].value - v)) best = i;
                if (!times.empty()) sel[best] = true;
            } else {
                const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                const double lo = a.empty() ? -1e300 : std::stod(a), hi = b.empty() ? 1e300 : std::stod(b);
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (times[i].value >= lo && times[i].value <= hi) sel[i] = true;
            }
        }
        pos = end;
    }
    std::vector<io::TimeDir> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (sel[i]) out.push_back(times[i]);
    return out;
}

}  // namespace

int runFoamUpgradeCyclics(const std::vector<std::string>& argv) {
    std::string caseDir = ".", ranges;
    bool dryRun = false, latest = false, noZero = false, constant = false, haveTime = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dry-run" || s == "-test") {
                dryRun = true;
            } else if (s == "-enableFunctionEntries") {
                // Directives are refused either way.
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-constant") {
                constant = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                ranges = argv[++i];
                haveTime = true;
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamUpgradeCyclics [-case <dir>] [-dry-run] [-time <ranges>] [-latestTime]\n"
                             "                               [-noZero] [-constant] [-enableFunctionEntries]\n";
                return 0;
            } else {
                throw std::runtime_error("foamUpgradeCyclics: unknown argument " + s);
            }
        }
        io::Case c(caseDir);
        io::WriteOptions wo = c.control().writeOptions();
        if (wo.binary) io::refuse(kTool, "writeFormat binary");
        const int precision = wo.precision > 0 ? wo.precision : 6;
        std::cout << "Create time\n\n";

        // Times (timeSelector::select0).
        const std::vector<io::TimeDir> all = io::listTimes(caseDir);
        std::vector<io::TimeDir> times;
        if (latest || haveTime) {
            if (haveTime) times = selectByRanges(all, ranges);
            if (latest && !all.empty()) {
                const io::TimeDir& last = all.back();
                if (std::none_of(times.begin(), times.end(), [&](const io::TimeDir& t) { return t.name == last.name; }))
                    times.push_back(last);
                std::sort(times.begin(), times.end(),
                          [](const io::TimeDir& x, const io::TimeDir& y) { return x.value < y.value; });
            }
        } else {
            times = all;
        }
        if (noZero)
            times.erase(std::remove_if(times.begin(), times.end(), [](const io::TimeDir& t) { return t.value == 0; }),
                        times.end());
        std::vector<std::string> names;
        if (constant) names.push_back("constant");
        for (const io::TimeDir& t : times) names.push_back(t.name);
        if (names.empty()) {
            std::cout << "--> FOAM Warning : No time specified or available, selecting 'constant'\n";
            names.push_back("constant");
        }
        if (dryRun) std::cout << "-dry-run option: no changes made\n\n";

        NameTable thisNames, nbrNames;
        const fs::path cb = fs::path(caseDir) / "constant" / "polyMesh" / "boundary";
        if (fs::exists(cb)) rewriteBoundary(dryRun, cb, "constant/polyMesh", thisNames, nbrNames, wo, precision);

        static const char* const kinds[] = {"vol", "point", "surface"};
        static const char* const types[] = {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"};
        for (const std::string& t : names) {
            std::cout << "Time: " << t << "\n";
            const fs::path dir = fs::path(caseDir) / t;
            const fs::path tb = dir / "polyMesh" / "boundary";
            if (t != "constant" && fs::exists(tb))
                rewriteBoundary(dryRun, tb, t + "/polyMesh", thisNames, nbrNames, wo, precision);
            std::map<std::string, std::string> fields;  // name -> class
            if (fs::is_directory(dir))
                for (const auto& de : fs::directory_iterator(dir)) {
                    if (!de.is_regular_file()) continue;
                    const std::string n = de.path().filename().string();
                    const std::string cls = fieldClass(de.path().string());
                    bool isField = false;
                    for (const char* k : kinds)
                        for (const char* ty : types)
                            if (cls == std::string(k) + ty + "Field") isField = true;
                    if (!isField) continue;
                    if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0)
                        io::refuse(kTool, de.path().string() + ": compressed field files");
                    if (n.find(".old") != std::string::npos)
                        io::refuse(kTool,
                                   de.path().string() + ": a field named *.old (OpenFOAM's backups would collide)");
                    fields[n] = cls;
                }
            for (const char* k : kinds)
                for (const char* ty : types) {
                    const std::string want = std::string(k) + ty + "Field";
                    for (const auto& [n, cls] : fields)
                        if (cls == want)
                            rewriteField(dryRun, dir / n, cls, t, thisNames, nbrNames, wo, precision, c.parseOptions());
                }
        }
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamUpgradeCyclics):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
