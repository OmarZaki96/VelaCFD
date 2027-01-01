// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setExprBoundaryFields`: OpenFOAM v1912's setExprBoundaryFields.
// For every selected time (all times including 0 unless -time, -latestTime
// or -noZero say otherwise) and every dictionary entry of
// system/setExprBoundaryFieldsDict (or -dict), the field file named by
// `field` is read as a plain dictionary and, for each dictionary of its
// `expressions` list, `expression` is evaluated on the faces of `patch`
// (patch expressions, see vol_expr.hpp) and written as the entry `target`
// of boundaryField/<patch>: "uniform X" when every face has exactly the
// same value, else a nonuniform list, at writePrecision. An existing entry
// is replaced where it stands, a new one is appended to the patch
// dictionary. -backup first renames the entry to <target>.backup. The file
// is then written back in OpenFOAM's dictionary layout.
//
// Field names inside expressions are not found, as in OpenFOAM v1912.
// Logical results are written as 1/0 (List<bool>).
//
// Refused: -region, rand(), point fields, geometry of empty patches,
// stored/delayed variables and global scopes, regex-only patch entries,
// -backup over an existing <target>.backup (OpenFOAM's rename then
// corrupts the dictionary order), compressed field files, writeFormat binary
// (v1912), polyMesh in time
// directories.
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/set_expr_fields.hpp"
#include "vol_expr.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "setExprBoundaryFields";

std::string absPath(const fs::path& p) { return fs::absolute(p).lexically_normal().string(); }

std::string textOf(const io::Dictionary& d, const std::string& key) {
    if (!d.found(key)) throw std::runtime_error("Entry '" + key + "' not found in dictionary " + d.path());
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1 || !(t[0].isWord() || t[0].isString() || t[0].type == io::Token::Type::Verbatim))
        throw std::runtime_error(d.path() + ": " + key + " is not a string");
    return t[0].text;
}

// The anonymous dictionaries of a List<dictionary> entry: ( { ... } ... ).
std::vector<io::Dictionary> dictList(const io::Dictionary& d, const std::string& key, const std::string& path,
                                     const io::ParseOptions& opts) {
    if (!d.found(key)) throw std::runtime_error("Entry '" + key + "' not found in dictionary " + d.path());
    const io::TokenList& t = d.lookupStream(key);
    std::vector<io::Dictionary> out;
    std::size_t i = 0;
    if (i < t.size() && t[i].isLabel()) ++i;
    if (i >= t.size() || !t[i].isPunct('('))
        throw std::runtime_error(path + ": " + d.path() + "/" + key + " must be a list of dictionaries");
    for (++i; i < t.size() && !t[i].isPunct(')');) {
        if (!t[i].isPunct('{'))
            throw std::runtime_error(path + ": " + d.path() + "/" + key + " must be a list of dictionaries");
        std::string body;
        int depth = 0;
        for (; i < t.size(); ++i) {
            if (t[i].isPunct('{') && depth++ == 0) continue;
            if (t[i].isPunct('}') && --depth == 0) break;
            body += t[i].toString() + " ";
        }
        ++i;
        io::Dictionary e = io::parseDictionary(body, path, opts);
        e.setName(key);
        out.push_back(std::move(e));
    }
    return out;
}

// dictionary::changeKeyword: the entry keeps its place.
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

// Field::writeEntry of the result: "uniform X" if all faces are exactly
// equal, else "nonuniform List<T> N(...)".
std::string resultText(const expr::VolValue& r, const io::WriteOptions& wo) {
    const int nc = r.nc();
    const char* type = r.kind == expr::Kind::logical ? "bool" : nc == 1 ? "scalar" : "vector";
    if (r.cells.empty()) return std::string("nonuniform List<") + type + "> 0()";
    const std::size_t n = r.cells.size() / static_cast<std::size_t>(nc);
    if (allSame(r.cells, nc)) return entryText(r.cells, nc, type, wo);
    // UList::writeList: up to 10 entries on one line, else one per line.
    const bool shortList = n <= 10;
    std::string s = std::string("nonuniform List<") + type + "> " + (shortList ? "" : "\n") + std::to_string(n) +
                    (shortList ? "(" : "\n(\n");
    for (std::size_t i = 0; i < n; ++i) {
        if (i && shortList) s += ' ';
        if (nc > 1) s += '(';
        for (int k = 0; k < nc; ++k) {
            if (k) s += ' ';
            io::appendScalar(s, r.cells[i * static_cast<std::size_t>(nc) + static_cast<std::size_t>(k)], wo.precision);
        }
        if (nc > 1) s += ')';
        if (!shortList) s += '\n';
    }
    return s + (shortList ? ")" : ")\n");
}

}  // namespace

int runSetExprBoundaryFields(const std::vector<std::string>& argv) {
    std::string caseDir = ".", ranges, dictArg;
    bool dryRun = false, latest = false, noZero = false, haveTime = false, backup = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictArg = argv[++i];
            } else if (s == "-dry-run") {
                dryRun = true;
            } else if (s == "-backup") {
                backup = true;
            } else if (s == "-cache-fields") {
                // Only caches field reads, and fields are not read here.
                std::cerr << "Warning: The current cache-fields behaviour (caching disk reads) may lead to "
                             "unexpected behaviour as previous modifications will not be visible.\n";
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                ranges = argv[++i];
                haveTime = true;
            } else if (s == "-region") {
                io::refuse(kTool, "-region");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setExprBoundaryFields [-case <dir>] [-dict <file>] [-dry-run] [-backup]\n"
                             "                                  [-time <ranges>] [-latestTime] [-noZero]\n";
                return 0;
            } else {
                throw std::runtime_error("setExprBoundaryFields: unknown argument " + s);
            }
        }
        io::Case c(caseDir);
        const io::WriteOptions wo = c.control().writeOptions();
        const int precision = wo.precision > 0 ? wo.precision : 6;
        // (controlDict libs: the field files are edited as dictionaries.)
        std::cout.precision(precision);

        const std::vector<io::TimeDir> all = io::listTimes(caseDir);
        std::vector<io::TimeDir> times;
        if (latest || haveTime) {
            if (haveTime) times = selectTimeRanges(all, ranges);
            if (latest && !all.empty() && std::none_of(times.begin(), times.end(), [&](const io::TimeDir& t) {
                    return t.name == all.back().name;
                }))
                times.push_back(all.back());
            std::sort(times.begin(), times.end(),
                      [](const io::TimeDir& a, const io::TimeDir& b) { return a.value < b.value; });
        } else {
            times = all;
        }
        if (noZero)
            times.erase(std::remove_if(times.begin(), times.end(), [](const io::TimeDir& t) { return t.value == 0; }),
                        times.end());
        if (times.empty()) throw std::runtime_error("setExprBoundaryFields: No times selected.");
        for (const io::TimeDir& t : times)
            if (fs::exists(fs::path(caseDir) / t.name / "polyMesh"))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");

        std::cout << "Create time\n\nCreate mesh for time = " << times.front().name << "\n\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        const MeshGeometry geom = computeGeometry(mesh);

        const std::string dictPath = dictArg.empty() ? caseDir + "/system/setExprBoundaryFieldsDict" : dictArg;
        const io::Dictionary top = io::readDictionary(dictPath, c.parseOptions());

        // From ESI v2106: readFields preloads fields (reported once), the
        // patch expressions find fields in the time's files, and the field is
        // written in the controlDict's format.
        const bool v24 = io::esiSince(2106);
        if (wo.binary && !v24) io::refuse(kTool, "writeFormat binary");
        std::vector<std::string> readNames;
        if (top.found("readFields")) {
            if (!v24) io::refuse(kTool, dictPath + ": readFields (OpenFOAM v2106 and later)");
            readNames = top.get<std::vector<std::string>>("readFields");
        }
        const bool libs = hasControlDictLibs(caseDir, c.parseOptions());
        std::vector<std::array<double, 3>> meshPts;
        std::map<std::string, VolFieldValues> fileFields;  // this time's, by name
        std::set<std::string> reported;
        std::string fieldsTime;
        const auto fileField = [&](const std::string& timeName, const std::string& n) -> const VolFieldValues* {
            if (fieldsTime != timeName) fileFields.clear(), fieldsTime = timeName;
            if (const auto it = fileFields.find(n); it != fileFields.end()) return &it->second;
            const std::string path = caseDir + "/" + timeName + "/" + n;
            if (!fs::is_regular_file(path)) return nullptr;
            if (meshPts.empty()) meshPts = readMeshPointsDouble(io::polyMeshDir(caseDir));
            VolFieldValues v;
            if (!readVolFieldValues(path, mesh, extras.patches, meshPts, libs, wo, c.parseOptions(), kTool, v))
                return nullptr;
            return &fileFields.emplace(n, std::move(v)).first->second;
        };

        for (const io::TimeDir& t : times) {
            std::cout << "\nTime = " << t.name << "\n";
            for (const std::string& n : readNames) {
                if (reported.count(n)) continue;
                if (const VolFieldValues* v = fileField(t.name, n)) {
                    std::cout << "    Reading " << n << " (" << v->cls << ")\n";
                    reported.insert(n);
                }
            }
            for (const io::Entry* de : top.entries()) {
                if (de->keyword() == "FoamFile") continue;
                if (!de->isDict()) {
                    if (!(v24 && de->keyword() == "readFields"))
                        std::cout << "Ignoring non-dictionary entry " << de->keyword() << "\n";
                    continue;
                }
                const io::Dictionary& dict = de->dict();
                const std::string fieldName = textOf(dict, "field");
                const std::vector<io::Dictionary> exprDicts = dictList(dict, "expressions", dictPath, c.parseOptions());
                if (exprDicts.empty()) {
                    std::cout << "No expressions for " << fieldName << "\n";
                    continue;
                }
                const fs::path file = fs::path(caseDir) / t.name / fieldName;
                if (fs::exists(file.string() + ".gz")) io::refuse(kTool, file.string() + ".gz: compressed field files");
                if (!fs::is_regular_file(file)) {
                    std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file "
                                 "setExprBoundaryFields.C at line 176\n    Requested field to change "
                              << fieldName << " does not exist in \"" << absPath(file.parent_path()) << "\"\n";
                    continue;
                }
                const std::string cls = fieldClass(file.string());
                io::Dictionary fieldDict = io::readDictionary(file.string(), c.parseOptions());
                fieldDict.remove("FoamFile");
                std::cout << "Processing field " << fieldName << "\n";
                if (!fieldDict.isDict("boundaryField"))
                    throw std::runtime_error(file.string() + ": Entry 'boundaryField' not found");
                io::Dictionary bf = fieldDict.subDict("boundaryField");

                for (const io::Dictionary& currDict : exprDicts) {
                    for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "aliases"})
                        if (currDict.found(k)) io::refuse(kTool, std::string(k) + " in " + dictPath);
                    const std::string targetName = textOf(currDict, "target");
                    const std::string patchName = textOf(currDict, "patch");
                    const io::Entry* pe = bf.findEntry(patchName, false, true);
                    if (!pe)
                        throw std::runtime_error("Entry '" + patchName + "' not found in dictionary " + file.string() +
                                                 "/boundaryField");
                    if (pe->isPattern())
                        io::refuse(kTool, file.string() + ": patch " + patchName +
                                              " matched only through a regular expression");
                    if (!pe->isDict())
                        throw std::runtime_error(file.string() + ": boundaryField/" + patchName +
                                                 " is not a dictionary");
                    const std::string expression =
                        expr::expandExpression(textOf(currDict, "expression"), currDict, nullptr, precision, kTool);
                    std::cout << "Set boundaryField/" << patchName << '/' << targetName << "\nwith expression\n<<<<\n"
                              << expression << "\n>>>>\n";

                    int patchId = -1;
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        if (mesh.patches[p].name == patchName) patchId = static_cast<int>(p);
                    if (patchId < 0) throw std::runtime_error("No patch " + patchName + " found");

                    expr::VolContext ctx;
                    ctx.mesh = &mesh;
                    ctx.geom = &geom;
                    ctx.time = t.value;
                    ctx.precision = precision;
                    ctx.tool = kTool;
                    ctx.patch = patchId;
                    if (v24)
                        ctx.field = [&](const std::string& n, int patch, expr::VolValue& out) {
                            const VolFieldValues* v = patch >= 0 ? fileField(t.name, n) : nullptr;
                            if (!v) return false;
                            out.kind = v->nc == 3 ? expr::Kind::vector : expr::Kind::scalar;
                            out.cells = v->patches[static_cast<std::size_t>(patch)];
                            return true;
                        };
                    expr::VolDriver driver(ctx);
                    driver.addVariables(expr::variableStrings(currDict, nullptr, precision, kTool));
                    const expr::VolValue result = driver.parse(expression);
                    const std::string text = resultText(result, wo);

                    io::Dictionary patchDict = pe->dict();
                    if (backup && !dryRun && patchDict.findEntry(targetName, false, false)) {
                        if (patchDict.findEntry(targetName + ".backup", false, false))
                            io::refuse(kTool, "-backup with an existing " + targetName + ".backup entry");
                        patchDict = renamed(patchDict, targetName, targetName + ".backup");
                    }
                    patchDict.setText(targetName, text);
                    bf.set(patchName, patchDict);
                    if (dryRun) std::cout << "Evaluated:\n<<<<\n" << text << ";\n>>>>\n";
                }
                fieldDict.set("boundaryField", bf);
                if (!dryRun) {
                    std::cout << "Write \"" << absPath(file) << "\"\n";
                    const std::string out = io::fileHeader(cls, t.name, fieldName, wo) +
                                            openfoamDictionaryText(fieldDict, precision, wo.binary) + io::fileFooter();
                    io::writeFileContents(file.string(), out, false);
                }
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setExprBoundaryFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
