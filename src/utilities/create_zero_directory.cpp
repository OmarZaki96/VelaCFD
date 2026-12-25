// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZeroDirectory`: OpenFOAM v1912's createZeroDirectory. Writes
// 0/[<region>/]<field> for every field the solver needs, from the
// case-set-up templates of an OpenFOAM installation
// ($WM_PROJECT_DIR/etc/caseDicts/createZeroDirectoryTemplates, or
// -templateDir) and the case's system/[<region>/]caseProperties:
//  - solvers/<application>: solverType, multiRegion, fluidFields and the
//    turbulence model's fields (models/turbulence/<RAS or LES model>, or
//    laminar), solidFields for solid regions of constant/regionProperties;
//  - boundaryConditions/<fluid|solid>/<category> (+ the solver type's
//    version and the *Options files) give each field's entries per
//    condition type; OPTIONS selects option sub-dictionaries from the
//    condition's `options`, VALUE stands for the condition's `values`;
//  - a patch takes the last condition whose `patches` names it (or a
//    pattern matching it, or one of its groups); constraint patches get
//    their own type and the internal field's value;
//  - the boundary file is rewritten as OpenFOAM does: zero-face patches
//    dropped, non-constraint, non-mapped patches typed wall (category wall)
//    or patch.
// The field file is OpenFOAM's: the generated dictionary re-read with the
// case properties #included and every ${...} expanded, then written
// without initialConditions/boundaryConditions (other caseProperties
// entries stay, first).
#include "vela/utilities/create_zero_directory.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/per_processor.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createZeroDirectory";

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

std::string ctx(const io::Dictionary& d, const std::string& key) {
    const std::string p = d.path();
    return d.sourceName() + ": " + (p.empty() ? key : p + "/" + key);
}

// Template and case-set-up files are read with function entries disabled
// (variables kept as written).
io::Dictionary readKeep(const fs::path& file, const std::string& caseDir) {
    if (!io::fileExists(file.string())) fatal("cannot find file \"" + file.string() + "\"");
    io::ParseOptions po;
    po.caseDir = caseDir;
    po.keepVariables = true;
    return io::readDictionary(file.string(), po);
}

// The templates: files below a template directory, or VelaCFD's built-in
// ones (keys relative to gTemplateBase).
const std::map<std::string, std::string>* gBuiltinTemplates = nullptr;
fs::path gTemplateBase;

const std::string* builtinTemplate(const fs::path& file) {
    if (!gBuiltinTemplates) return nullptr;
    const auto it = gBuiltinTemplates->find(file.lexically_relative(gTemplateBase).generic_string());
    return it == gBuiltinTemplates->end() ? nullptr : &it->second;
}

bool templateExists(const fs::path& file) {
    if (gBuiltinTemplates) return builtinTemplate(file) != nullptr;
    return fs::is_regular_file(file);
}

io::Dictionary readTemplate(const fs::path& file, const std::string& caseDir) {
    if (gBuiltinTemplates) {
        const std::string* text = builtinTemplate(file);
        if (!text) fatal("cannot find file \"" + file.string() + "\"");
        io::ParseOptions po;
        po.caseDir = caseDir;
        po.keepVariables = true;
        return io::parseDictionary(*text, file.string(), po);
    }
    return readKeep(file, caseDir);
}

std::string word(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1 || !t[0].isStringOrWord()) fatal(ctx(d, key) + ": expected a word");
    return t[0].text;
}

std::vector<std::string> words(const io::TokenList& t, const std::string& where) {
    std::vector<std::string> out;
    std::size_t i = 0;
    if (i < t.size() && t[i].isLabel()) ++i;
    if (i >= t.size() || !t[i].isPunct('(')) fatal(where + ": expected a list of words");
    for (++i; i < t.size() && !t[i].isPunct(')'); ++i) {
        if (!t[i].isStringOrWord()) fatal(where + ": expected a list of words");
        out.push_back(t[i].text);
    }
    return out;
}

// A patch-name selector of caseProperties `patches` (quoted = pattern).
struct Selector {
    std::string text;
    bool pattern;
};

std::vector<Selector> selectors(const io::TokenList& t, const std::string& where) {
    std::vector<Selector> out;
    std::size_t i = 0;
    if (i < t.size() && t[i].isLabel()) ++i;
    if (i >= t.size() || !t[i].isPunct('(')) fatal(where + ": expected a list of patch names");
    for (++i; i < t.size() && !t[i].isPunct(')'); ++i) {
        if (!t[i].isStringOrWord()) fatal(where + ": expected a list of patch names");
        out.push_back({t[i].text, t[i].type == io::Token::Type::String});
    }
    return out;
}

// polyPatch::constraintType: the patch types OpenFOAM's point patch fields
// implement.
bool constraintPatchType(const std::string& t) {
    static const std::set<std::string> c = {
        "cyclic",    "cyclicACMI",      "cyclicAMI", "cyclicSlip",    "empty", "nonuniformTransformCyclic",
        "processor", "processorCyclic", "symmetry",  "symmetryPlane", "wedge"};
    return c.count(t) > 0;
}

std::string classOf(const std::string& type) {
    if (type == "scalar") return "volScalarField";
    if (type == "vector") return "volVectorField";
    if (type == "sphericalTensor") return "volSphericalTensorField";
    if (type == "symmTensor") return "volSymmTensorField";
    if (type == "tensor") return "volTensorField";
    io::refuse(kTool, "field type '" + type + "' (OpenFOAM writes it without a class)");
}

// "[a b c d e f g]" from a template's 5- or 7-entry dimension list.
std::string dimensionsText(const io::Dictionary& d, const std::string& where) {
    const io::TokenList& t = d.lookupStream("dimensions");
    std::vector<std::string> v;
    if (t.empty() || !t.front().isPunct('[') || !t.back().isPunct(']'))
        io::refuse(kTool, where + ": dimensions other than a list of exponents");
    for (std::size_t i = 1; i + 1 < t.size(); ++i) {
        if (t[i].isLabel())
            v.push_back(std::to_string(t[i].labelValue));
        else if (t[i].isScalar()) {
            std::ostringstream os;
            os << t[i].scalarValue;
            v.push_back(os.str());
        } else
            io::refuse(kTool, where + ": dimensions other than a list of exponents");
    }
    if (v.size() != 5 && v.size() != 7) io::refuse(kTool, where + ": dimensions need 5 or 7 exponents");
    while (v.size() < 7) v.push_back("0");
    std::string s = "[";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + v[i];
    return s + "]";
}

struct FieldTemplate {
    std::string name, type;
    std::string dimensions;
};

struct Region {
    std::string name;  // "" for the default region
    std::string type;  // fluid | solid
    std::vector<FieldTemplate> fields;
};

std::vector<FieldTemplate> fieldTemplates(const io::Dictionary& fieldDict) {
    std::vector<FieldTemplate> out;
    for (const io::Entry* e : fieldDict.entries()) {
        if (!e->isDict()) fatal(ctx(fieldDict, e->keyword()) + ": expected a dictionary");
        const io::Dictionary& d = e->dict();
        out.push_back({e->keyword(), word(d, "type"), dimensionsText(d, ctx(d, "dimensions"))});
    }
    return out;
}

// One boundary file entry (IOPtrList<entry>), with what caseInfo uses.
struct BoundaryPatch {
    std::string name;
    io::Dictionary dict;
    std::string type;
    bool constraint = false;
    std::vector<std::string> groups;
};

std::vector<BoundaryPatch> readBoundaryEntries(const fs::path& file) {
    // The boundary file is a list of "name { ... }": wrap it in a
    // dictionary to read the entries in order.
    const std::string text = io::readFileContents(file.string());
    // The list's parentheses, after the header.
    const std::size_t header = text.find("FoamFile");
    const std::size_t open = text.find('(', header == std::string::npos ? 0 : text.find('}', header) + 1);
    const std::size_t close = text.rfind(')');
    if (open == std::string::npos || close == std::string::npos || close < open)
        fatal(file.string() + ": cannot read the patch list");
    io::ParseOptions po;
    po.keepVariables = true;
    const io::Dictionary d = io::parseDictionary(text.substr(open + 1, close - open - 1), file.string(), po);
    std::vector<BoundaryPatch> out;
    for (const io::Entry* e : d.entries()) {
        if (!e->isDict()) fatal(file.string() + ": patch " + e->keyword() + " is not a dictionary");
        BoundaryPatch p;
        p.name = e->keyword();
        p.dict = e->dict();
        p.type = word(p.dict, "type");
        p.constraint = constraintPatchType(p.type);
        if (p.dict.found("inGroups")) p.groups = words(p.dict.lookupStream("inGroups"), p.name + "/inGroups");
        out.push_back(std::move(p));
    }
    return out;
}

// The boundary file as OpenFOAM's IOPtrList<entry> writes it.
// The header follows the case's writeFormat (the entries are text either
// way).
std::string boundaryText(const std::vector<BoundaryPatch>& patches, const std::string& location, bool binary) {
    std::string s =
        "/*--------------------------------*- C++ -*----------------------------------*\\\n"
        "  VelaCFD (OpenFOAM-compatible case file)\n"
        "\\*---------------------------------------------------------------------------*/\n"
        "FoamFile\n{\n    version     2.0;\n" +
        // (v2412 always writes the arch line, before the class.)
        std::string(!io::foundationDialect() && io::esiVersion() >= 2412
                        ? std::string(binary ? "    format      binary;\n" : "    format      ascii;\n") +
                              "    arch        \"LSB;label=32;scalar=64\";\n    class       polyBoundaryMesh;\n"
                    : binary ? "    format      binary;\n    class       polyBoundaryMesh;\n"
                               "    arch        \"LSB;label=32;scalar=64\";\n"
                             : "    format      ascii;\n    class       polyBoundaryMesh;\n") +
        "    location    \"" + location +
        "\";\n    object      boundary;\n}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n\n";
    s += std::to_string(patches.size()) + "\n(\n";
    for (const BoundaryPatch& p : patches) {
        io::Dictionary wrap;
        wrap.set(p.name, p.dict);
        std::string e = openfoamDictionaryText(wrap);
        // Indent the entry one level, as the list writes it.
        std::string ind;
        std::size_t pos = 0;
        while (pos < e.size()) {
            const std::size_t nl = e.find('\n', pos);
            const std::string line = e.substr(pos, nl == std::string::npos ? std::string::npos : nl - pos);
            ind += (line.empty() ? "" : "    ") + line + "\n";
            if (nl == std::string::npos) break;
            pos = nl + 1;
        }
        s += ind + "\n";
    }
    s += ")\n";
    s += io::fileFooter();
    return s;
}

struct Condition {
    std::string name, category, type;
    std::vector<Selector> patches;
};

// boundaryTemplates: per region type, the category templates and options.
struct BoundaryTemplates {
    io::Dictionary templates, options;
};

BoundaryTemplates readBoundaryTemplates(const fs::path& baseDir, const std::string& solverType,
                                        const std::string& caseDir) {
    std::cout << "    Reading boundary templates\n";
    const fs::path bcDir = baseDir / "boundaryConditions";
    const io::Dictionary regionBCs = readTemplate(bcDir / "boundaries", caseDir);
    BoundaryTemplates bt;
    for (const io::Entry* e : regionBCs.entries()) {
        const std::string& regionType = e->keyword();
        const std::vector<std::string> patchTypes = words(e->stream(), "boundaries/" + regionType);
        io::Dictionary tmpl, opts;
        for (const std::string& pt : patchTypes) tmpl.set(pt, readTemplate(bcDir / regionType / pt, caseDir));
        for (const std::string& pt : patchTypes) {
            const fs::path f = bcDir / regionType / solverType / pt;
            if (templateExists(f)) tmpl.subDict(pt).merge(readTemplate(f, caseDir));
        }
        for (const std::string& pt : patchTypes) {
            const fs::path f = bcDir / regionType / (pt + "Options");
            if (templateExists(f)) opts.set(pt, readTemplate(f, caseDir));
        }
        for (const std::string& pt : patchTypes) {
            const fs::path f = bcDir / regionType / solverType / (pt + "Options");
            if (templateExists(f)) {
                if (!opts.findDict(pt)) fatal("no " + pt + "Options for region type " + regionType);
                opts.subDict(pt).merge(readTemplate(f, caseDir));
            }
        }
        bt.templates.set(regionType, tmpl);
        bt.options.set(regionType, opts);
    }
    return bt;
}

std::string toc(const io::Dictionary& d) {
    std::string s = std::to_string(d.size()) + "(";
    bool first = true;
    for (const std::string& k : d.keys()) s += (first ? "" : " ") + k, first = false;
    return s + ")";
}

// The patch's entries for one field (boundaryTemplates::generatePatchDict):
// each "key value;" line with VALUE pointing at the condition's values.
std::string patchEntries(const BoundaryTemplates& bt, const std::string& regionType, const std::string& field,
                         const Condition& c, const io::Dictionary& conditionOptions) {
    const io::Dictionary& regionTemplates = bt.templates.subDict(regionType);
    const io::Dictionary* categoryDict = regionTemplates.findDict(c.category);
    if (!categoryDict)
        fatal("Condition " + c.name + ": Invalid boundary condition type '" + c.type +
              "'.  Valid types are:" + toc(regionTemplates));
    const io::Dictionary* typeDict = categoryDict->findDict(c.type);
    if (!typeDict)
        fatal("Condition " + c.name + ": No '" + c.type + "' boundary types defined in " + c.category +
              " templates.  Available types are: " + toc(*categoryDict));
    io::Dictionary patchDict = *typeDict;
    if (patchDict.found("OPTIONS")) {
        const io::Dictionary& regionOptions = bt.options.subDict(regionType);
        const io::Dictionary* dict = regionOptions.findDict(c.category);
        if (!dict) fatal("No options available for category " + c.category);
        for (const std::string& option : words(patchDict.lookupStream("OPTIONS"), c.type + "/OPTIONS")) {
            if (!conditionOptions.found(option))
                fatal("Condition " + c.name + ": No option '" + option + "' available for category '" + c.category +
                      "' and patch type '" + c.type + "'.  Valid options are: " + toc(conditionOptions));
            const std::string selected = word(conditionOptions, option);
            const io::Dictionary* optionDict = dict->findDict(option);
            if (!optionDict)
                fatal("Condition " + c.name + ": No option '" + option + "' available for category '" + c.category +
                      "' and patch type '" + c.type + "'.  Valid options are " + toc(*dict));
            const io::Dictionary* sel = optionDict->findDict(selected);
            if (!sel)
                fatal("Condition " + c.name + ": No option '" + selected + "' available for category '" + c.category +
                      "' and patch type '" + c.type + "'.  Valid options are " + toc(*optionDict));
            patchDict.merge(*sel);
        }
    }
    const io::Dictionary* fieldDict = patchDict.findDict(field);
    if (!fieldDict)
        fatal("Condition " + c.name + ": No '" + c.type + "' condition found for field '" + field +
              "' in category type '" + c.category + "'");
    std::string out;
    for (const io::Entry* e : fieldDict->entries()) {
        if (e->isDict() || e->quoted())
            io::refuse(kTool, "template entry " + field + "/" + e->keyword() + " (a dictionary or quoted keyword)");
        std::string s = openfoamEntryText(*e);
        const std::size_t v = s.find("VALUE", e->keyword().size());
        if (v != std::string::npos) s.replace(v, 5, "boundaryConditions." + c.name + ".values");
        out += s;
    }
    return out;
}

// The last condition naming the patch (or a pattern matching it, or one of
// its groups).
const Condition& conditionOf(const std::vector<Condition>& conds, const BoundaryPatch& p) {
    for (std::size_t k = conds.size(); k-- > 0;) {
        for (const Selector& s : conds[k].patches) {
            if (s.text == p.name) return conds[k];
            if (s.pattern) {
                try {
                    if (std::regex_match(p.name, std::regex(s.text, std::regex::extended))) return conds[k];
                } catch (const std::regex_error&) {
                    io::refuse(kTool, "patch pattern \"" + s.text + "\"");
                }
            }
            for (const std::string& g : p.groups)
                if (s.text == g) return conds[k];
        }
    }
    fatal("Boundary patch " + p.name + " not defined");
}

struct CaseDir {
    fs::path dir;  // the case or processor directory
    std::vector<BoundaryPatch> patches;
    fs::path boundaryFile;
};

}  // namespace

int runCreateZeroDirectory(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", templateDir;
        bool parallel = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createZeroDirectory [-case <dir>] [-templateDir <dir>] [-parallel]\n"
                             "Create the 0/ fields the case's solver and turbulence model need from\n"
                             "system/caseProperties and OpenFOAM's case set-up templates, as OpenFOAM's\n"
                             "createZeroDirectory does.\n";
                return 0;
            } else if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-templateDir" && i + 1 < argv.size()) {
                templateDir = argv[++i];
            } else if (s == "-parallel") {
                parallel = true;
            } else {
                io::refuse(kTool, s + " is not supported");
            }
        }
        // Under an MPI launcher (runParallel) the first rank writes every
        // processor directory; the others have nothing to do.
        if (parallel && launcherRank() > 0) return 0;
        const fs::path root = fs::absolute(caseDir).lexically_normal();
        std::cout << "Create time\n\n";
        std::cout << "Reading controlDict\n\n";
        const io::Dictionary controlDict = readKeep(root / "system" / "controlDict", root.string());

        // Without -templateDir: an OpenFOAM installation's templates when
        // WM_PROJECT_DIR has them, else VelaCFD's own (the same settings).
        bool builtin = false;
        if (templateDir.empty()) {
            const char* wm = std::getenv("WM_PROJECT_DIR");
            const std::string dir = std::string(wm && *wm ? wm : "") + "/etc/caseDicts/createZeroDirectoryTemplates";
            if (wm && *wm && fs::is_directory(dir))
                templateDir = dir;
            else {
                builtin = true;
                templateDir = dir;
            }
        }
        const fs::path baseDir = fs::absolute(templateDir).lexically_normal();
        if (builtin) {
            gBuiltinTemplates = &builtinZeroDirectoryTemplates(io::esiVersion() >= 2412);
            gTemplateBase = baseDir;
            io::notices().defaulted(baseDir.string(), "templateDir",
                                    "VelaCFD's own case set-up templates (no OpenFOAM installation has them here)");
        } else if (!fs::is_directory(baseDir))
            fatal("templateDir \"" + baseDir.string() +
                  "\"\nDoes not point to a folder containing case set-up templates");

        const bool binary = controlDict.found("writeFormat") && word(controlDict, "writeFormat") == "binary";
        if (controlDict.found("writeCompression")) {
            const std::string c = word(controlDict, "writeCompression");
            if (c != "off" && c != "no" && c != "false" && c != "uncompressed")
                io::refuse(kTool, "writeCompression " + c + " (OpenFOAM writes the boundary file compressed)");
        }
        const std::string solverName = word(controlDict, "application");
        const io::Dictionary solverDict = readTemplate(baseDir / "solvers" / solverName, root.string());
        std::cout << "Selecting " << solverName << ": ";
        const std::string solverType = word(solverDict, "solverType");
        if (solverType != "compressible" && solverType != "incompressible" && solverType != "buoyant" &&
            solverType != "unknown")
            fatal(solverType + " is not a valid solverType (compressible incompressible buoyant unknown)");
        const bool multiRegion = solverDict.get<bool>("multiRegion");
        std::cout << solverType << (multiRegion ? ", multi-region" : ", single-region") << " case\n";

        auto fluidFields = [&](const std::string& region) {
            std::cout << "    Reading fluid field templates";
            if (region.empty())
                std::cout << "\n";
            else
                std::cout << " for region " << region << "\n";
            io::Dictionary fields = solverDict.subDict("fluidFields");
            const io::Dictionary& models = solverDict.subDict("fluidModels");
            std::string model = "laminar", turbulenceType = "none";
            if (models.found("turbulenceModel")) {
                turbulenceType = word(models, "turbulenceModel");
                if (turbulenceType != "turbulenceModel")
                    fatal("Unhandled turbulence model option " + turbulenceType +
                          ". Valid options are turbulenceModel");
                const fs::path tp = root / "constant" / region / "turbulenceProperties";
                const io::Dictionary turb = readKeep(tp, root.string());
                const std::string sim = word(turb, "simulationType");
                if (sim == "RAS")
                    model = word(turb.subDict("RAS"), "RASModel");
                else if (sim == "LES")
                    model = word(turb.subDict("LES"), "LESModel");
                else if (sim != "laminar")
                    fatal("Unhandled turbulence model option " + sim + ". Valid options are laminar, RAS, LES");
            }
            std::cout << "    Selecting " << turbulenceType << ": " << model << "\n";
            const io::Dictionary turbModel = readTemplate(baseDir / "models" / "turbulence" / model, root.string());
            fields.merge(turbModel.subDict("fluidFields"));
            if (solverType == "incompressible")
                fields.merge(turbModel.subDict("incompressibleFields"));
            else if (solverType == "compressible" || solverType == "buoyant")
                fields.merge(turbModel.subDict("compressibleFields"));
            return fieldTemplates(fields);
        };

        std::vector<Region> regions;
        if (multiRegion) {
            const io::Dictionary rp = readKeep(root / "constant" / "regionProperties", root.string());
            std::map<std::string, std::vector<std::string>> byType;
            const io::TokenList& t = rp.lookupStream("regions");
            std::size_t i = 0;
            auto expect = [&](char c) {
                if (i >= t.size() || !t[i].isPunct(c)) fatal("constant/regionProperties: cannot read the regions list");
                ++i;
            };
            expect('(');
            while (i < t.size() && !t[i].isPunct(')')) {
                if (!t[i].isStringOrWord()) fatal("constant/regionProperties: cannot read the regions list");
                const std::string type = t[i++].text;
                expect('(');
                std::vector<std::string>& names = byType[type];
                names.clear();
                while (i < t.size() && !t[i].isPunct(')')) names.push_back(t[i++].text);
                expect(')');
            }
            for (const std::string& n : byType["fluid"]) regions.push_back({n, "fluid", fluidFields(n)});
            for (const std::string& n : byType["solid"]) {
                std::cout << "    Reading solid field templates for region " << n << "\n";
                regions.push_back({n, "solid", fieldTemplates(solverDict.subDict("solidFields"))});
            }
        } else {
            regions.push_back({"", "fluid", fluidFields("")});
        }

        const BoundaryTemplates bt = readBoundaryTemplates(baseDir, solverType, root.string());
        std::cout << "\n";

        // The directories written: the case, or every processor directory.
        std::vector<fs::path> dirs;
        if (parallel) {
            for (int p = 0;; ++p) {
                const fs::path d = root / ("processor" + std::to_string(p));
                if (!fs::is_directory(d)) break;
                dirs.push_back(d);
            }
            if (dirs.empty()) fatal("No processor directories in " + root.string());
        } else {
            dirs.push_back(root);
        }

        for (const Region& region : regions) {
            std::cout << "Region: " << (region.name.empty() ? std::string("region0 (default)") : region.name) << "\n";
            std::cout << "    Reading mesh boundaries\n";
            const fs::path regionPath = region.name.empty() ? fs::path() : fs::path(region.name);
            std::vector<CaseDir> cases;
            for (const fs::path& d : dirs) {
                CaseDir c;
                c.dir = d;
                // The mesh is read from constant/ (findInstance): refuse
                // meshes kept in time directories.
                std::error_code ec;
                for (const auto& e : fs::directory_iterator(d, ec)) {
                    const std::string n = e.path().filename().string();
                    if (n != "constant" && e.is_directory(ec) &&
                        fs::exists(e.path() / regionPath / "polyMesh" / "boundary"))
                        io::refuse(kTool, "meshes in time directories (" + n + ") are not supported");
                }
                c.boundaryFile = d / "constant" / regionPath / "polyMesh" / "boundary";
                if (!io::fileExists(c.boundaryFile.string()))
                    fatal("cannot find file \"" + c.boundaryFile.string() + "\"");
                c.patches = readBoundaryEntries(c.boundaryFile);
                cases.push_back(std::move(c));
            }
            // Zero-face patches (summed over processors) are dropped,
            // processor patches kept.
            std::map<std::string, long long> nFaces;
            for (const CaseDir& c : cases)
                for (const BoundaryPatch& p : c.patches)
                    if (p.type != "processor") nFaces[p.name] += p.dict.get<label>("nFaces");
            for (CaseDir& c : cases)
                c.patches.erase(std::remove_if(c.patches.begin(), c.patches.end(),
                                               [&](const BoundaryPatch& p) {
                                                   return p.type != "processor" && nFaces[p.name] == 0;
                                               }),
                                c.patches.end());

            std::cout << "    Reading case properties\n";
            const fs::path propsFile = root / "system" / regionPath / "caseProperties";
            const io::Dictionary props = readKeep(propsFile, root.string());
            const io::Dictionary& bcDict = props.subDict("boundaryConditions");
            std::vector<Condition> conds;
            for (const io::Entry* e : bcDict.entries()) {
                if (!e->isDict()) fatal(ctx(bcDict, e->keyword()) + ": expected a dictionary");
                const io::Dictionary& d = e->dict();
                conds.push_back({e->keyword(), word(d, "category"), word(d, "type"),
                                 selectors(d.lookupStream("patches"), ctx(d, "patches"))});
            }
            static const std::regex mapped(".*[Mm]apped.*");
            for (CaseDir& c : cases) {
                for (BoundaryPatch& p : c.patches) {
                    if (p.constraint) continue;
                    const Condition& cond = conditionOf(conds, p);
                    if (std::regex_match(p.type, mapped)) continue;
                    p.type = cond.category == "wall" ? "wall" : "patch";
                    p.dict.setText("type", p.type);
                }
                std::string location = "constant/";
                if (!region.name.empty()) location += region.name + "/";
                if (binary)
                    for (const BoundaryPatch& p : c.patches)
                        for (const io::Entry* e : p.dict.entries())
                            if (!e->isDict())
                                for (const io::Token& t : e->stream())
                                    if (t.isScalar() || t.type == io::Token::Type::Compound)
                                        io::refuse(kTool,
                                                   "a binary-format boundary file with numbers other than "
                                                   "labels (" +
                                                       p.name + "/" + e->keyword() + ")");
                io::writeFileContents(c.boundaryFile.string(), boundaryText(c.patches, location + "polyMesh", binary),
                                      false);
            }
            // checkPatches
            const io::Dictionary* regionTemplates = bt.templates.findDict(region.type);
            if (!regionTemplates) fatal("no boundary templates for region type " + region.type);
            for (const Condition& c : conds) {
                const io::Dictionary* cat = regionTemplates->findDict(c.category);
                if (!cat)
                    fatal("Condition " + c.name + ": Unknown category '" + c.category +
                          "'.  Valid categories are: " + toc(*regionTemplates));
                if (!cat->findDict(c.type))
                    fatal("Condition " + c.name + ": Unknown type '" + c.type + "' in category '" + c.category +
                          "'.  Valid types are: " + toc(*cat));
            }

            std::cout << "    Generating field files\n\n";
            for (const FieldTemplate& f : region.fields) {
                const std::string cls = classOf(f.type);
                for (const CaseDir& c : cases) {
                    std::string text = "#include \"" + propsFile.string() + "\"\n";
                    text += "dimensions " + f.dimensions + ";\n";
                    text += "internalField ${:initialConditions." + f.name + "};\n";
                    text += "boundaryField\n{\n";
                    for (const BoundaryPatch& p : c.patches) {
                        text += p.name + "\n{\n";
                        if (p.constraint) {
                            text += "type " + p.type + ";\nvalue ${:internalField};\n";
                        } else {
                            const Condition& cond = conditionOf(conds, p);
                            const io::Dictionary& opts = bt.templates.subDict(region.type)
                                                                 .subDict(cond.category)
                                                                 .subDict(cond.type)
                                                                 .found("OPTIONS")
                                                             ? bcDict.subDict(cond.name).subDict("options")
                                                             : io::Dictionary();
                            text += patchEntries(bt, region.type, f.name, cond, opts);
                        }
                        text += "}\n";
                    }
                    text += "}\n";
                    io::ParseOptions po;
                    po.caseDir = root.string();
                    // A VALUE the condition's values do not set is undefined
                    // (OpenFOAM stops too).
                    io::Dictionary field = io::parseDictionary(text, (c.dir / "0" / regionPath / f.name).string(), po);
                    field.remove("FoamFile");
                    field.remove("initialConditions");
                    field.remove("boundaryConditions");
                    std::string location = "0";
                    if (!region.name.empty()) location += "/" + region.name;
                    std::string s =
                        "/*--------------------------------*- C++ -*----------------------------------*\\\n"
                        "  VelaCFD (OpenFOAM-compatible case file)\n"
                        "\\*---------------------------------------------------------------------------*/\n"
                        "FoamFile\n{\n    version     2.0;\n    format      ascii;\n" +
                        std::string(!io::foundationDialect() && io::esiVersion() >= 2412
                                        ? "    arch        \"LSB;label=32;scalar=64\";\n"
                                        : "") +
                        "    class       " + cls + ";\n    location    \"" + location + "\";\n    object      " +
                        f.name +
                        ";\n}\n"
                        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
                    s += openfoamDictionaryText(field);
                    s += io::fileFooter();
                    fs::create_directories(c.dir / "0" / regionPath);
                    io::writeFileContents((c.dir / "0" / regionPath / f.name).string(), s, false);
                }
            }
        }
        std::cout << "End\n\n";
        if (parallel) std::cout << "Finalising parallel run\n";
        std::cout.flush();
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela createZeroDirectory):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
