// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela changeDictionary`: OpenFOAM's changeDictionary. Each top-level
// dictionary of system/changeDictionaryDict (or of its -subDict) names a
// file to change: `boundary` is constant/polyMesh/boundary, anything else a
// file of the start time (or of constant/ with -constant). Its entries are
// merged in, as OpenFOAM v1912 does:
//  - a literal key that exists is merged (dictionaries recursively, other
//    values replaced in place); one that does not is appended, except
//  - in `boundary` and `boundaryField`, a patch group name (inGroups, or a
//    constraint type) applies to every patch of the group;
//  - a quoted (regular expression) key applies to every existing key it
//    matches, and adds nothing.
// Only the changed files are written, as plain dictionaries (includes and
// variables expanded, comments dropped).
#include "vela/utilities/change_dictionary.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

using Groups = std::map<std::string, std::vector<std::string>>;

void apply(io::Dictionary& dst, const std::string& key, const io::Entry& e);

// An existing key with a literal replacement entry takes that entry alone.
// Any other existing key takes, in the order written, every regular
// expression that matches it and (boundary levels) every group of the
// patch. Literal keys that are neither existing keys nor group names are
// appended.
void mergeInto(io::Dictionary& dst, const io::Dictionary& src, const Groups* groups) {
    const std::vector<const io::Entry*> rep = src.entries();
    auto inGroup = [&](const io::Entry* e, const std::string& k) {
        if (!groups || e->isPattern()) return false;
        auto it = groups->find(e->keyword());
        return it != groups->end() && std::find(it->second.begin(), it->second.end(), k) != it->second.end();
    };
    for (const std::string& k : dst.keys()) {
        const io::Entry* literal = nullptr;
        for (const io::Entry* e : rep)
            if (!e->isPattern() && e->keyword() == k) literal = e;
        if (literal) {
            apply(dst, k, *literal);
            continue;
        }
        for (const io::Entry* e : rep)
            if ((e->isPattern() && e->matches(k)) || inGroup(e, k)) apply(dst, k, *e);
    }
    for (const io::Entry* e : rep) {
        if (e->isPattern() || dst.findEntry(e->keyword(), false, false)) continue;
        if (groups && groups->count(e->keyword())) continue;
        if (e->isDict())
            dst.set(e->keyword(), e->dict());
        else
            dst.set(e->keyword(), e->stream());
    }
}

void apply(io::Dictionary& dst, const std::string& key, const io::Entry& e) {
    io::Entry* old = dst.findEntry(key, false, false);
    if (old && old->isDict() && e.isDict()) {
        mergeInto(old->dict(), e.dict(), nullptr);
    } else if (e.isDict()) {
        dst.set(key, e.dict());
    } else {
        dst.set(key, e.stream());
    }
}

std::string header(const std::string& cls, const std::string& location, const std::string& object,
                   const io::WriteOptions& opts) {
    return io::fileHeader(cls, location, object, opts);
}

// A wordList as OpenFOAM's Info prints it: "N(a b)" up to 10 words, else
// "\nN\n(\na\nb\n)\n".
std::string tocText(const std::vector<std::string>& v) {
    std::string s;
    if (v.size() <= 10) {
        s = std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + v[i];
        return s + ")";
    }
    s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const std::string& w : v) s += w + "\n";
    return s + ")\n";
}

std::vector<std::string> keysOf(const io::Dictionary& d) {
    std::vector<std::string> k;
    for (const io::Entry* e : d.entries()) k.push_back(e->keyword());
    return k;
}

// OpenFOAM v2412 writes what it read as a dictionary: every primitive
// entry token by token (separated by spaces), a blank line between the
// top-level entries (none after the last).
void writeDictionary2412(std::string& s, io::Dictionary d, const io::WriteOptions& wo) {
    spaceDictEntries(d, wo, false);
    bool first = true;
    for (const io::Entry* e : d.entries()) {
        if (!first) s += "\n";
        first = false;
        io::Dictionary one;
        if (e->isDict())
            one.set(e->keyword(), e->dict());
        else
            one.set(e->keyword(), e->stream());
        io::writeDictionary(s, one, 0, wo);
    }
}

}  // namespace

int runChangeDictionary(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region, subDict, ranges;
    bool constantDir = false, disableGroups = false, latest = false, noZero = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-subDict" && i + 1 < argv.size()) {
                subDict = argv[++i];
            } else if (s == "-time" && i + 1 < argv.size()) {
                ranges = argv[++i];
            } else if (s == "-constant") {
                constantDir = true;
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-disablePatchGroups") {
                disableGroups = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela changeDictionary [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "                               [-subDict <name>] [-disablePatchGroups]\n"
                             "                               [-time <ranges>] [-latestTime] [-noZero] [-constant]\n"
                             "Change entries of case files (system/changeDictionaryDict), as OpenFOAM's\n"
                             "changeDictionary does.\n";
                return 0;
            } else if (s == "-literalRE" || s == "-enableFunctionEntries" || s == "-instance" || s == "-parallel") {
                io::refuse("changeDictionary", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela changeDictionary -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty())
            dictPath = (root / "system" / regionPath / "changeDictionaryDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (root / dictPath).string();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        // Times as OpenFOAM's timeSelector picks them: the start time unless
        // a time option is given; -constant adds constant/ (and, alone, all
        // times).
        std::vector<std::string> times;
        if (latest || noZero || !ranges.empty()) {
            times = selectTimes(caseDir, control, latest, noZero, ranges);
        } else if (constantDir) {
            for (const io::TimeDir& t : io::listTimes(caseDir)) times.push_back(t.name);
        } else {
            io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
            if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
            times.push_back(start.name);
        }
        if (constantDir) times.insert(times.begin(), "constant");
        std::cout << "Create time\n\n";
        if (esi2412) printOptimisationSwitches(control, "changeDictionary");

        io::ParseOptions po;
        po.caseDir = caseDir;
        po.keepVariables = true;  // function entries stay disabled, as in OpenFOAM
        const io::Dictionary whole = io::readDictionary(dictPath, po);
        const io::Dictionary& repl = subDict.empty() ? whole : whole.subDict(subDict);

        for (const std::string& when : times) {
            if (esi2412 && !region.empty())
                std::cout << "Create mesh " << region << " for time = " << when << "\n\n";
            else
                std::cout << "Create mesh for time = " << when << "\n\n";
            if (esi2412 && disableGroups)
                std::cout << "Not interpreting any keys in the changeDictionary as patchGroups\n";
            // The mesh of a time is the latest polyMesh at or before it.
            std::string pmDir = io::polyMeshDir(caseDir, region);
            if (when != "constant") {
                const double tv = std::stod(when);
                for (const io::TimeDir& t : io::listTimes(caseDir)) {
                    const fs::path d = root / t.name / regionPath / "polyMesh";
                    if (t.value <= tv && fs::exists(d / "boundary")) pmDir = d.string();
                }
            }
            std::vector<io::PatchInfo> patches = io::readBoundary(pmDir);
            Groups groups;
            if (!disableGroups)
                for (const io::PatchInfo& p : patches)
                    for (const std::string& g : p.groups) groups[g].push_back(p.name);

            // v2412's log: the replacements, the boundary's patches and
            // groups (from their inGroups entries, sorted).
            if (esi2412) {
                std::vector<std::string> names;
                for (const io::Entry* e : repl.entries())
                    if (e->isDict()) names.push_back(e->keyword());
                std::cout << "Read dictionary " << fs::path(dictPath).filename().string()
                          << " with replacements for dictionaries " << tocText(names) << "\n"
                          << "Reading polyMesh/boundary file to extract patch names\n";
                std::vector<std::string> pn;
                Groups fileGroups;
                for (const io::PatchInfo& p : patches) {
                    pn.push_back(p.name);
                    if (const io::Entry* g = p.dict.findEntry("inGroups", false, false))
                        if (g->isStream())
                            for (const io::Token& t : g->stream())
                                if (t.isWord() && t.text != "List<word>") fileGroups[t.text].push_back(p.name);
                }
                if (!pn.empty()) std::cout << "Loaded dictionary boundary with entries " << tocText(pn) << "\n";
                if (!disableGroups && !fileGroups.empty()) {
                    std::cout << "Extracted patch groups:\n";
                    for (const auto& [g, ps] : fileGroups)
                        std::cout << "    group " << g << " with patches " << tocText(ps) << "\n";
                }
            }
            for (const io::Entry* e : repl.entries()) {
                if (!e->isDict()) continue;
                const std::string& name = e->keyword();
                if (esi2412) std::cout << "Replacing entries in dictionary " << name << "\n";
                if (name == "boundary") {
                    io::Dictionary all;
                    for (const io::PatchInfo& p : patches) all.set(p.name, p.dict);
                    mergeInto(all, e->dict(), &groups);
                    if (esi2412) {
                        io::Dictionary dump = all;
                        spaceDictEntries(dump, wo, false);
                        std::string t;
                        io::writeDictionary(t, dump, 4, wo);
                        std::cout << "Special handling of boundary as polyMesh/boundary file.\nMerging entries from "
                                  << tocText(keysOf(e->dict())) << "\nfieldDict:\n{\n"
                                  << t << "}\n\n";
                    }
                    std::cout << "Writing modified boundary\n";
                    const std::string loc = fs::relative(fs::path(pmDir), root).lexically_normal().generic_string();
                    std::string s = header("polyBoundaryMesh", loc, "boundary", wo);
                    // (v2412: the patches as dictionaries, token by token,
                    // a blank line after each.)
                    s += (esi2412 ? "\n" : "") + std::to_string(all.size()) + "\n(\n";
                    for (const io::Entry* pe : all.entries()) {
                        s += "    " + pe->keyword() + "\n    {\n";
                        io::Dictionary pd = pe->dict();
                        if (esi2412) spaceDictEntries(pd, wo, false);
                        io::writeDictionary(s, pd, 8, wo);
                        s += esi2412 ? "    }\n\n" : "    }\n";
                    }
                    s += ")\n";
                    s += io::fileFooter();
                    io::writeFileContents((fs::path(pmDir) / "boundary").string(), s, false);
                    patches = io::readBoundary(pmDir);
                    continue;
                }
                const fs::path file = root / when / regionPath / name;
                if (!fs::exists(file) && !fs::exists(file.string() + ".gz") && esi2412) {
                    std::string a = fs::absolute(root / when / regionPath).lexically_normal().string();
                    while (a.size() > 1 && a.back() == '/') a.pop_back();
                    std::cout << "Loading dictionary " << name
                              << "\n--> FOAM Warning : \n    From int main(int, char**)\n    in file "
                                 "changeDictionary.C at line 703\n    Requested field to change "
                              << name << " does not exist in \"" << a << "\"\n";
                    continue;
                }
                if (!fs::exists(file) && !fs::exists(file.string() + ".gz")) {
                    std::cout << "--> Warning: requested field to change " << name << " does not exist in \""
                              << (root / when / regionPath).string() << "\"\n";
                    continue;
                }
                if (!esi2412) std::cout << "Replacing entries in dictionary " << name << "\n";
                io::FileHeader h;
                const bool gz = !fs::exists(file);
                // (v2412 expands the file's variables as it reads it.)
                io::ParseOptions fpo = po;
                if (esi2412) fpo.keepVariables = false;
                io::Dictionary d = io::readDictionary(file.string(), fpo, &h);
                if (esi2412)
                    std::cout << "Loading dictionary " << name << "\nLoaded dictionary " << name << " with entries "
                              << tocText(keysOf(d)) << "\nMerging entries from " << tocText(keysOf(e->dict())) << "\n";
                // boundaryField takes patch-group keys.
                io::Dictionary top = e->dict();
                top.remove("boundaryField");
                mergeInto(d, top, nullptr);
                if (e->dict().isDict("boundaryField")) {
                    if (!d.isDict("boundaryField")) d.set("boundaryField", io::Dictionary());
                    mergeInto(d.subDict("boundaryField"), e->dict().subDict("boundaryField"), &groups);
                }
                const std::string cls = h.className.empty() ? "dictionary" : h.className;
                const std::string loc = region.empty() ? when : (fs::path(when) / regionPath).string();
                std::string s = header(cls, loc, h.object.empty() ? name : h.object, wo);
                if (esi2412)
                    writeDictionary2412(s, d, wo);
                else
                    io::writeDictionary(s, d, 0, wo);
                s += io::fileFooter();
                std::cout << (esi2412 ? "Writing modified fieldDict " : "Writing modified ") << name << "\n";
                if (esi2412) {
                    // (v2412 writes with the controlDict's compression and
                    // removes the other form.)
                    std::error_code rec;
                    fs::remove(wo.compress ? file : fs::path(file.string() + ".gz"), rec);
                    io::writeFileContents(file.string(), s, wo.compress);
                } else {
                    io::writeFileContents(file.string(), s, gz);
                }
            }
        }
        std::cout << (esi2412 ? "\nEnd\n\n" : "\nEnd\n");
    } catch (const std::exception& ex) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela changeDictionary):\n" << ex.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&ex) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
