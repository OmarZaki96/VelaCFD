// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createPatch`: OpenFOAM v1912's createPatch utility (system/
// createPatchDict), matched black-box:
//  - each entry of `patches` names a patch, its patchInfo and where its
//    faces come from (constructFrom patches: the faces of a list of
//    patches, names or quoted regular expressions; constructFrom set: the
//    faces of a faceSet, which must all be boundary faces);
//  - a patch that does not exist yet is appended, in dictionary order; an
//    existing one only receives the faces and keeps its type;
//  - the boundary faces are regrouped in patch order, each patch keeping
//    the original order of its faces, and the faces of the neighbour half
//    of a cyclic (the half with the higher patch index) are reordered and
//    rotated to match the owner half face by face;
//  - patches left without faces are removed;
//  - the mesh is written to the next time (start time + deltaT), or over
//    constant/polyMesh with -overwrite (which also deletes the now invalid
//    polyMesh/sets); fields are not changed.
// The boundary entries of new patches are written as OpenFOAM's patch
// classes write them: the entries a known type does not use are dropped,
// while types that createPatch does not load (overset, ...) keep every
// patchInfo entry.
#include "vela/utilities/create_patch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "ami_log.hpp"
#include "field_files.hpp"
#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct NameMatcher {
    bool regex = false;
    std::regex re;
    std::string literal;
    std::string text;  // as wordRe prints it (a pattern quoted)
    bool matches(const std::string& s) const { return regex ? std::regex_match(s, re) : s == literal; }
};

std::vector<NameMatcher> readNames(const io::Dictionary& dict, const std::string& key) {
    const io::TokenList& toks = dict.lookupStream(key);
    std::vector<NameMatcher> out;
    auto add = [&](const io::Token& t) {
        NameMatcher m;
        if (t.type == io::Token::Type::String) {
            m.regex = true;
            m.re = std::regex(t.text);
            m.text = "\"" + t.text + "\"";
        } else if (t.isWord()) {
            m.literal = t.text;
            m.text = t.text;
        } else {
            throw std::runtime_error(dict.path() + "/" + key + ": expected a name, found '" + t.toString() + "'");
        }
        out.push_back(std::move(m));
    };
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i < toks.size() && toks[i].isPunct('(')) {
        for (++i; i < toks.size() && !toks[i].isPunct(')'); ++i) add(toks[i]);
    } else {
        for (; i < toks.size(); ++i) add(toks[i]);
    }
    return out;
}

// The entries of a list of dictionaries ("( { ... } { ... } )").
std::vector<io::Dictionary> readDictList(const io::Dictionary& dict, const std::string& key, const std::string& where) {
    const io::TokenList& toks = dict.lookupStream(key);
    std::vector<io::Dictionary> out;
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i >= toks.size() || !toks[i].isPunct('('))
        throw std::runtime_error(where + ": " + key + " must be a list of dictionaries");
    for (++i; i < toks.size() && !toks[i].isPunct(')');) {
        if (!toks[i].isPunct('{')) throw std::runtime_error(where + ": " + key + ": expected '{'");
        std::string body;
        int depth = 0;
        for (; i < toks.size(); ++i) {
            if (toks[i].isPunct('{') && depth++ == 0) continue;
            if (toks[i].isPunct('}') && --depth == 0) break;
            body += toks[i].toString() + " ";
        }
        ++i;
        out.push_back(io::parseDictionary(body, where + "/" + key));
    }
    return out;
}

// A dictionary as OpenFOAM's Ostream writes it: keywords padded to 16,
// every token of a value separated by one space ("( a b )").
void writeDictOF(std::ostream& os, const io::Dictionary& d, const std::string& indent) {
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) {
            os << indent << e->keyword() << "\n" << indent << "{\n";
            writeDictOF(os, e->dict(), indent + "    ");
            os << indent << "}\n";
            continue;
        }
        std::string k = e->keyword();
        if (k.size() < 15) k.resize(15, ' ');
        os << indent << k << ' ';
        bool first = true;
        for (const io::Token& t : e->stream()) {
            if (!first) os << ' ';
            os << t.toString();
            first = false;
        }
        os << ";\n";
    }
}

// OpenFOAM 13's createPatch: `patches` as a dictionary (or the older
// list), faces from patches, a face set, a faceZone or a zone generator;
// no point synchronisation; the mesh overwritten unless -noOverwrite.
int runCreatePatch13(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictArg, region, meshName;
    bool noOverwrite = false, overwriteOpt = false;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        if (s == "-case" && i + 1 < argv.size()) {
            caseDir = argv[++i];
        } else if (s == "-dict" && i + 1 < argv.size()) {
            dictArg = argv[++i];
        } else if (s == "-region" && i + 1 < argv.size()) {
            region = argv[++i];
        } else if (s == "-mesh" && i + 1 < argv.size()) {
            meshName = argv[++i];
        } else if (s == "-overwrite") {
            overwriteOpt = true;
        } else if (s == "-noOverwrite") {
            noOverwrite = true;
        } else if (s == "-parallel") {
            io::refuse("createPatch", "-parallel is not supported yet (run it before decomposePar)");
        } else {
            throw std::runtime_error("unknown option " + s + " (vela createPatch -help)");
        }
    }
    const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
    // systemDict: a -dict naming a directory gets the dictionary name
    // appended; a bare name is read from system/[region].
    std::string shown = "createPatchDict";
    fs::path dictPath = fs::path(caseDir) / "system" / regionPath / "createPatchDict";
    if (!dictArg.empty()) {
        fs::path dp(dictArg);
        const fs::path full = dp.is_absolute() ? dp : fs::path(caseDir) / dp;
        if (fs::is_directory(full)) dp /= "createPatchDict";
        shown = dp.string();
        if (dp.has_parent_path())
            dictPath = dp.is_absolute() ? dp : fs::path(caseDir) / dp;
        else
            dictPath = fs::path(caseDir) / "system" / regionPath / dp;
    }
    const io::ControlDict control = io::readControlDict(caseDir);
    const io::WriteOptions wo = control.writeOptions();
    const StartTime s0 = startTimeOf(control, caseDir);
    std::cout << "Create time\n\n";
    printTimeDefaults(caseDir);
    printOptimisationSwitches(control, "createPatch");
    if (overwriteOpt) std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
    // -mesh <name>: constant/meshes/<name>[/<region>]/polyMesh.
    const fs::path meshRegionPath = meshName.empty() ? regionPath : fs::path("meshes") / meshName / regionPath;
    const std::string pmDir = io::meshInstanceDir(caseDir, meshRegionPath.string(), s0.name);
    io::MeshExtras extras;
    PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
    std::cout << "Create mesh for time = " << s0.name << "\n\n";
    std::cout << "Reading \"" << shown << "\"\n\n";
    io::ParseOptions casePo;
    casePo.caseDir = caseDir;
    const io::Dictionary dict = io::readDictionary(dictPath.string(), casePo);
    if (dict.getOrDefault<bool>("writeCyclicMatch", false)) io::refuse("createPatch", "writeCyclicMatch yes");
    // name -> entry, in definition order.
    std::vector<std::pair<std::string, io::Dictionary>> entries;
    if (dict.isDict("patches")) {
        for (const io::Entry* e : dict.subDict("patches").entries())
            if (e->isDict()) entries.emplace_back(e->keyword(), e->dict());
    } else {
        for (const io::Dictionary& e : readDictList(dict, "patches", dictPath.string()))
            entries.emplace_back(e.get<std::string>("name"), e);
    }

    const label nInternal = mesh.nInternalFaces();
    const label nBoundary = mesh.nBoundaryFaces();
    if (extras.patches.size() != mesh.patches.size()) {
        extras.patches.resize(mesh.patches.size());
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            extras.patches[p].name = mesh.patches[p].name;
            extras.patches[p].type = mesh.patches[p].type;
        }
    }
    auto coupledType = [](const std::string& t) {
        return t == "cyclic" || t == "cyclicSlip" || t == "cyclicAMI" || t == "cyclicACMI" ||
               t == "nonConformalCyclic" || t == "processor" || t == "processorCyclic" ||
               t == "nonConformalProcessorCyclic" || t == "mappedPatch" || t == "nonConformalMapped";
    };
    std::vector<label> patchOf(static_cast<std::size_t>(nBoundary));
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label k = 0; k < mesh.patches[p].size; ++k)
            patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = static_cast<label>(p);
    std::vector<Patch> patches = mesh.patches;
    std::vector<io::PatchInfo> infos = extras.patches;
    for (const Patch& p : patches)
        if (p.type == "processor" || p.type == "processorCyclic")
            io::refuse("createPatch", "processor patches (decomposed meshes)");
    auto findPatch = [&](const std::string& n) -> label {
        for (std::size_t p = 0; p < patches.size(); ++p)
            if (patches[p].name == n) return static_cast<label>(p);
        return -1;
    };
    // 1. Add the new patches.
    for (const auto& [name, e] : entries) {
        if (findPatch(name) >= 0) {
            std::cout << "Patch '" << name
                      << "' already exists.  Only moving patch faces - type will remain the same\n";
            if (coupledType(patches[static_cast<std::size_t>(findPatch(name))].type))
                io::refuse("createPatch", "moving faces into coupled patch " + name);
            continue;
        }
        const io::Dictionary& info = e.subDict("patchInfo");
        Patch np;
        np.name = name;
        np.type = info.get<std::string>("type");
        if (coupledType(np.type))
            io::refuse("createPatch", "new " + np.type + " patch " + name + " (OpenFOAM 13 ordering)");
        np.start = mesh.nFaces();
        infos.push_back(patchEntry(name, info, "createPatch", false, region.empty() ? "region0" : region));
        std::cout << "Adding new patch " << name << " as patch " << patches.size() << " from \n{\n";
        writeDictOF(std::cout, info, "    ");
        std::cout << "}\n\n";
        patches.push_back(np);
    }
    if (!entries.empty()) std::cout << "\n";
    // 2. Move the faces.
    auto moveFace = [&](label f, label dest, const std::string& what) {
        if (f < nInternal || f >= mesh.nFaces())
            throw std::runtime_error("Face " + std::to_string(f) + " specified in " + what +
                                     " is not an external face of the mesh.\n"
                                     "This application can only repatch existing boundary faces.");
        patchOf[static_cast<std::size_t>(f - nInternal)] = dest;
    };
    for (const auto& [name, e] : entries) {
        const label dest = findPatch(name);
        const std::string from = e.get<std::string>("constructFrom");
        if (from == "patches") {
            const std::vector<NameMatcher> names = readNames(e, "patches");
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const std::string& pn = mesh.patches[p].name;
                bool hit = std::any_of(names.begin(), names.end(), [&](const NameMatcher& m) { return m.matches(pn); });
                for (const std::string& g : extras.patches[p].groups)
                    hit = hit ||
                          std::any_of(names.begin(), names.end(), [&](const NameMatcher& m) { return m.matches(g); });
                if (!hit) continue;
                std::cout << "Moving faces from patch " << pn << " to patch " << dest << "\n";
                for (label k = 0; k < mesh.patches[p].size; ++k)
                    patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = dest;
            }
        } else if (from == "zone") {
            std::vector<label> fz;
            if (e.isDict("zone")) {
                std::string type;
                fz = generateFaceZone(mesh, extras, e.subDict("zone"), caseDir, type);
                std::cout << "Set " << fz.size() << " faces from zoneGenerator zone of type " << type << "\n";
            } else {
                const std::string zoneName = e.get<std::string>("zone");
                const io::Zone* z = nullptr;
                for (const io::Zone& q : extras.faceZones)
                    if (q.name == zoneName) z = &q;
                if (!z) throw std::runtime_error(dictPath.string() + ": faceZone " + zoneName + " not found");
                fz = z->labels;
                std::cout << "Read " << fz.size() << " faces from faceZone " << zoneName << "\n";
            }
            std::sort(fz.begin(), fz.end());
            for (label f : fz) moveFace(f, dest, "faceZone ");
        } else if (from == "set") {
            const std::string setName = e.get<std::string>("set");
            std::vector<label> labels = io::readSetLabels((fs::path(pmDir) / "sets" / setName).string());
            std::cout << "Read " << labels.size() << " faces from faceSet " << setName << "\n";
            std::sort(labels.begin(), labels.end());
            for (label f : labels) moveFace(f, dest, "set " + setName);
        } else {
            throw std::runtime_error("Invalid source type " + from + "\nValid source types are 'patches' 'set'");
        }
    }
    std::cout << "\nDoing topology modification to order faces.\n\n";
    for (std::size_t p = 0; p < patches.size(); ++p)
        if (coupledType(patches[p].type) && p < mesh.patches.size()) {
            // Untouched coupled patches keep their order; refuse any change.
            for (label k = 0; k < mesh.patches[p].size; ++k)
                if (patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] != static_cast<label>(p))
                    io::refuse("createPatch", "moving faces out of coupled patch " + patches[p].name);
        }
    std::vector<std::vector<label>> faces(patches.size());
    for (label b = 0; b < nBoundary; ++b)
        faces[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(b)])].push_back(b + nInternal);

    // 3. Remove the patches without faces (constraint types are kept).
    std::cout << "Removing patches with no faces in them.\n\n";
    auto constraint = [&](const std::string& t) {
        return coupledType(t) || t == "empty" || t == "wedge" || t == "symmetry" || t == "symmetryPlane" ||
               t == "nonConformalError" || t == "internal";
    };
    std::set<std::string> added;
    for (const auto& [name, e] : entries) added.insert(name);
    std::vector<Patch> outPatches;
    std::vector<io::PatchInfo> outInfos;
    std::vector<std::vector<label>> outFaces;
    for (std::size_t p = 0; p < patches.size(); ++p) {
        if (faces[p].empty() && !added.count(patches[p].name) && !constraint(patches[p].type)) {
            std::cout << "Removing zero-sized patch " << patches[p].name << " type " << patches[p].type
                      << " at position " << p << "\n";
            continue;
        }
        outPatches.push_back(patches[p]);
        outInfos.push_back(infos[p]);
        outFaces.push_back(faces[p]);
    }
    std::cout << (outPatches.size() != patches.size() ? "Removing patches.\n" : "No patches removed.\n");

    // polyTopoChange: internal faces upper-triangular, boundary faces patch
    // by patch in their old order.
    PolyMesh out;
    out.points = mesh.points;
    out.nCells = mesh.nCells;
    std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
    std::vector<label> oldOf;
    oldOf.reserve(static_cast<std::size_t>(mesh.nFaces()));
    for (label f = 0; f < nInternal; ++f) oldOf.push_back(f);
    std::stable_sort(oldOf.begin(), oldOf.end(), [&](label a, label b) {
        const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
        if (mesh.owner[ua] != mesh.owner[ub]) return mesh.owner[ua] < mesh.owner[ub];
        return mesh.neighbour[ua] < mesh.neighbour[ub];
    });
    for (std::size_t p = 0; p < outPatches.size(); ++p) {
        outPatches[p].start = static_cast<label>(oldOf.size());
        outPatches[p].size = static_cast<label>(outFaces[p].size());
        for (label f : outFaces[p]) oldOf.push_back(f);
    }
    out.faceOffsets.push_back(0);
    out.owner.reserve(oldOf.size());
    for (std::size_t nf = 0; nf < oldOf.size(); ++nf) {
        const label f = oldOf[nf];
        newIndex[static_cast<std::size_t>(f)] = static_cast<label>(nf);
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) out.faceVertices.push_back(mesh.face(f)[k]);
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
        if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
    }
    out.patches = outPatches;
    extras.patches = outInfos;
    // (OpenFOAM 13 changes the mesh without mapping the zones: the face
    // zones keep their old face labels)
    extras.topoChangeNote = true;

    // Write: over the mesh read (its instance) unless -noOverwrite.
    std::string timeName;
    fs::path outDir;
    std::string location;
    const fs::path inst =
        fs::absolute(pmDir).lexically_normal().lexically_relative(fs::absolute(caseDir).lexically_normal());
    if (!noOverwrite) {
        timeName = s0.name;
        outDir = pmDir;
        location = inst.lexically_normal().string();
    } else {
        timeName = io::timeName(s0.value + control.deltaT, control);
        outDir = fs::path(caseDir) / timeName / meshRegionPath / "polyMesh";
        location = (fs::path(timeName) / meshRegionPath / "polyMesh").string();
    }
    std::cout << "Writing repatched mesh to " << timeName << "\n\n";
    io::writePolyMesh(out, outDir.string(), wo, &extras, location);
    std::cout << "End\n\n";
    return 0;
}

}  // namespace

int runCreatePatch(const std::vector<std::string>& argv) {
    if (io::foundationDialect()) {
        try {
            return runCreatePatch13(argv);
        } catch (const std::exception& e) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
            return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
        }
    }
    std::string caseDir = ".", dictPath, region, dictArg;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
                dictArg = dictPath;
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createPatch [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Create patches from the faces of other patches or of face sets\n"
                             "(system/createPatchDict), as OpenFOAM's createPatch does.\n";
                return 0;
            } else if (s == "-parallel") {
                io::refuse("createPatch", "-parallel is not supported yet (run it before decomposePar)");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela createPatch -help)");
            }
        }
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty())
            dictPath = (fs::path(caseDir) / "system" / regionPath / "createPatchDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (fs::path(caseDir) / dictPath).string();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }

        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, "createPatch");
        // The mesh instance: the latest time up to the start time holding
        // polyMesh/faces, else constant.
        const std::string pmDir = io::meshInstanceDir(caseDir, region, start.name);
        const std::string meshInstance = io::meshInstanceName(caseDir, pmDir);
        io::MeshExtras extras;
        // Not validated: meshes from extrudeMesh may not be upper-triangular
        // yet (the topology change below orders them).
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        const bool esi24 = io::esiVersion() >= 2412;
        const std::string meshName = region.empty() ? std::string("region0") : region;
        // (v2412 reads an fvMesh.)
        std::cout << (esi24 ? "Create mesh for time = " : "Create polyMesh for time = ") << start.name << "\n\n";
        // (v2412 prints the IOobject's instance and name: no region.)
        std::cout << "Reading \""
                  << (esi24 ? (dictArg.empty() ? std::string("system/createPatchDict") : dictArg)
                            : (fs::path("system") / regionPath / "createPatchDict").string())
                  << "\"\n\n";
        if (esi24)
            for (const Patch& p : mesh.patches)
                if (p.type == "cyclicACMI" && p.size > 0)
                    io::refuse("createPatch", "cyclicACMI patch " + p.name + " (v2412 logs the ACMI coverage)");
        io::ParseOptions casePo;
        casePo.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, casePo);
        const bool pointSync = dict.get<bool>("pointSync");
        const std::vector<io::Dictionary> entries = readDictList(dict, "patches", dictPath);
        const bool overset =
            oversetLoaded(io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string(), casePo));

        const label nInternal = mesh.nInternalFaces();
        const label nBoundary = mesh.nBoundaryFaces();
        if (extras.patches.size() != mesh.patches.size()) {
            extras.patches.resize(mesh.patches.size());
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                extras.patches[p].name = mesh.patches[p].name;
                extras.patches[p].type = mesh.patches[p].type;
            }
        }
        // Patch of every boundary face.
        std::vector<label> patchOf(static_cast<std::size_t>(nBoundary));
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k)
                patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = static_cast<label>(p);

        std::vector<Patch> patches = mesh.patches;
        std::vector<io::PatchInfo> infos = extras.patches;
        auto findPatch = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        // v2412 polyBoundaryMesh::patchSet: per matcher the patch names,
        // else (patterns or exact) the group names; a warning for each
        // matcher matching nothing. Ascending patch indices.
        auto patchSet24 = [&](const std::vector<NameMatcher>& names) {
            std::vector<std::vector<std::string>> groups(patches.size());
            bool anyGroups = false;
            for (std::size_t p = 0; p < patches.size(); ++p) {
                if (p >= infos.size()) continue;
                if (const io::Entry* g = infos[p].dict.findEntry("inGroups", false, false); g && g->isStream())
                    for (const io::Token& t : g->stream())
                        if (t.isWord() && t.text.rfind("List<", 0) != 0) groups[p].push_back(t.text);
                anyGroups = anyGroups || !groups[p].empty();
            }
            std::vector<char> in(patches.size(), 0);
            for (const NameMatcher& m : names) {
                bool missed = true;
                for (std::size_t p = 0; p < patches.size(); ++p)
                    if (m.matches(patches[p].name)) in[p] = 1, missed = false;
                if (missed && anyGroups)
                    for (std::size_t p = 0; p < patches.size(); ++p)
                        for (const std::string& g : groups[p])
                            if (m.matches(g)) in[p] = 1, missed = false;
                if (missed)
                    std::cout << "--> FOAM Warning : \n    From Foam::labelHashSet "
                                 "Foam::polyBoundaryMesh::patchSet(const Foam::UList<Foam::wordRe>&, bool, bool) "
                                 "const\n    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line "
                              << (anyGroups ? "1112\n    Cannot find any patch or group names"
                                            : "1118\n    Cannot find any patch names")
                              << " matching " << m.text << "\n";
            }
            std::vector<label> out;
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (in[p]) out.push_back(static_cast<label>(p));
            return out;
        };
        if (esi24) {
            for (const io::Dictionary& e : entries) {
                const io::Dictionary& info = e.subDict("patchInfo");
                if (info.found("patchFields"))
                    io::refuse("createPatch", "patchFields in patchInfo (v2412 rewrites the fields)");
                if (e.found("patches")) patchSet24(readNames(e, "patches"));
            }
            std::cout << "\n\nAdding patches to mesh " << meshName << "\n\n";
        }
        // Add the new patches.
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            if (esi24 && findPatch(name) >= 0) continue;
            if (findPatch(name) >= 0) {
                std::cout << "Patch '" << name
                          << "' already exists.  Only moving patch faces - type will remain the same\n";
                continue;
            }
            io::Dictionary info = e.subDict("patchInfo");
            // v2412: an AMIMethod switches the full match off.
            if (esi24 && info.found("AMIMethod") && !info.found("requireMatch")) info.setText("requireMatch", "false");
            Patch np;
            np.name = name;
            np.type = info.get<std::string>("type");
            np.start = mesh.nFaces();
            infos.push_back(patchEntry(name, info, "createPatch", overset));
            if (esi24)
                std::cout << "Adding new patch " << name << " from \n{\n";
            else
                std::cout << "Adding new patch " << name << " as patch " << patches.size() << " from \n"
                          << "{\n";
            if (esi24) {
                // (nFaces and startFace set to 0: in place, else appended.)
                for (const char* k : {"nFaces", "startFace"}) info.setText(k, "0");
            }
            // (Info writes the scalars at the stream precision.)
            // (and every primitive entry token by token, space separated).
            spaceDictEntries(info, wo, false);
            std::string body;
            io::writeDictionary(body, info, 0, wo);
            for (std::size_t pos = 0; pos < body.size();) {
                const std::size_t nl = body.find('\n', pos);
                const std::size_t end = nl == std::string::npos ? body.size() : nl;
                if (end > pos) std::cout << "    " << body.substr(pos, end - pos) << "\n";
                pos = end + 1;
            }
            std::cout << "}\n\n";
            patches.push_back(np);
        }
        std::cout << "\n";
        if (esi24) std::cout << "\n\nRepatching mesh " << meshName << "\n\n";
        // Move the faces.
        std::vector<label> repatched;
        // v2412 changePatchID: a face already marked for a patch is added
        // again as a duplicate face (polyAddFace, master face f) of the
        // later patch; one warning for the first.
        std::vector<char> marked(static_cast<std::size_t>(nBoundary), 0);
        std::vector<std::pair<label, label>> duplicates;  // (old face, patch)
        const MeshGeometry geo0 = esi24 ? computeGeometry(mesh) : MeshGeometry{};
        auto vecText6 = [](const Vec3& v) {
            std::ostringstream os;
            os.precision(6);
            os << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
            return os.str();
        };
        auto assign = [&](label f, label dest) {
            const std::size_t b = static_cast<std::size_t>(f - nInternal);
            if (!esi24 || !marked[b]) {
                marked[b] = 1;
                patchOf[b] = dest;
                repatched.push_back(f);
                return;
            }
            if (duplicates.empty()) {
                const label was = patchOf[b];
                std::cout << "--> FOAM Warning : \n    From void changePatchID(const Foam::fvMesh&, const "
                             "Foam::labelList&, Foam::label, Foam::bitSet&, Foam::polyTopoChange&)\n"
                             "    in file createPatch.C at line 435\n    Face "
                          << f << " at " << vecText6(geo0.faceCentres[static_cast<std::size_t>(f)])
                          << " marked for patch " << dest << " name " << patches[static_cast<std::size_t>(dest)].name
                          << " is already marked for patch " << was << " name "
                          << patches[static_cast<std::size_t>(was)].name
                          << ". Creating duplicate face. Suppressing further warnings\n";
            }
            duplicates.emplace_back(f, dest);
        };
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            const label dest = findPatch(name);
            const std::string from = e.get<std::string>("constructFrom");
            if (from == "patches") {
                const std::vector<NameMatcher> names = readNames(e, "patches");
                std::vector<label> chosen;
                if (esi24) {
                    chosen = patchSet24(names);
                } else {
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        if (std::any_of(names.begin(), names.end(),
                                        [&](const NameMatcher& m) { return m.matches(mesh.patches[p].name); }))
                            chosen.push_back(static_cast<label>(p));
                }
                for (label pl : chosen) {
                    const std::size_t p = static_cast<std::size_t>(pl);
                    std::cout << "Moving faces from patch " << patches[p].name << " to patch " << dest << "\n";
                    // (A patch added by the dictionary has no faces yet.)
                    if (p >= mesh.patches.size()) continue;
                    for (label k = 0; k < mesh.patches[p].size; ++k) assign(mesh.patches[p].start + k, dest);
                }
            } else if (from == "set") {
                const std::string setName = e.get<std::string>("set");
                const std::vector<label> labels = io::readSetLabels((fs::path(pmDir) / "sets" / setName).string());
                std::cout << "Read " << labels.size() << " faces from faceSet " << setName << "\n";
                for (label f : labels) {
                    if (f < nInternal || f >= mesh.nFaces())
                        throw std::runtime_error("Face " + std::to_string(f) + " in faceSet " + setName +
                                                 " is not an external face of the mesh.\n"
                                                 "This application can only repatch existing boundary faces.");
                    assign(f, dest);
                }
            } else {
                throw std::runtime_error(dictPath + ": patch " + name + ": constructFrom must be patches or set, not " +
                                         from);
            }
        }
        for (const auto& [f, dest] : duplicates)
            if (const std::string& t = patches[static_cast<std::size_t>(dest)].type;
                t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic")
                io::refuse("createPatch", "a duplicate face (face " + std::to_string(f) + " in two patch sources) on " +
                                              patches[static_cast<std::size_t>(dest)].type + " patch " +
                                              patches[static_cast<std::size_t>(dest)].name);
        if (esi24 && !repatched.empty()) {
            // polyModifyFace with faceZones().whichZone(face): a repatched
            // face keeps only the first zone holding it.
            std::vector<label> firstZone(static_cast<std::size_t>(mesh.nFaces()), -1);
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
                for (label f : extras.faceZones[z].labels)
                    if (firstZone[static_cast<std::size_t>(f)] < 0)
                        firstZone[static_cast<std::size_t>(f)] = static_cast<label>(z);
            std::vector<char> moved(static_cast<std::size_t>(mesh.nFaces()), 0);
            for (label f : repatched) moved[static_cast<std::size_t>(f)] = 1;
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                io::Zone& zone = extras.faceZones[z];
                std::vector<label> keep;
                std::vector<char> keepFlip;
                for (std::size_t i = 0; i < zone.labels.size(); ++i) {
                    const label f = zone.labels[i];
                    if (moved[static_cast<std::size_t>(f)] &&
                        firstZone[static_cast<std::size_t>(f)] != static_cast<label>(z))
                        continue;
                    keep.push_back(f);
                    if (i < zone.flipMap.size()) keepFlip.push_back(zone.flipMap[i]);
                }
                zone.labels = std::move(keep);
                if (!zone.flipMap.empty()) zone.flipMap.assign(keepFlip.begin(), keepFlip.end());
            }
        }

        // Group the boundary faces by patch, each keeping its original order.
        std::vector<std::vector<label>> faces(patches.size());  // per patch: old face labels
        for (label b = 0; b < nBoundary; ++b)
            faces[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(b)])].push_back(b + nInternal);
        std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);

        std::cout << (esi24 ? "" : "\n") << "Doing topology modification to order faces.\n\n";
        // Order the neighbour half of each cyclic whose faces changed.
        const MeshGeometry geo = computeGeometry(mesh);
        std::vector<char> touched(patches.size(), 0);
        for (const io::Dictionary& e : entries)
            touched[static_cast<std::size_t>(findPatch(e.get<std::string>("name")))] = 1;
        orderCyclicHalves(mesh, geo, patches, infos, faces, rotateBy, touched);
        // Added faces take labels after the mesh's: last in their patch.
        const label nOld = mesh.nFaces();
        auto srcFace = [&](label f) { return f < nOld ? f : duplicates[static_cast<std::size_t>(f - nOld)].first; };
        for (std::size_t k = 0; k < duplicates.size(); ++k)
            faces[static_cast<std::size_t>(duplicates[k].second)].push_back(nOld + static_cast<label>(k));
        rotateBy.resize(static_cast<std::size_t>(nOld) + duplicates.size(), 0);
        if (!duplicates.empty()) {
            // (polyAddFace with the master face's first zone and flip.)
            std::vector<std::pair<label, char>> zoneOf(static_cast<std::size_t>(nOld), {-1, 0});
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                const io::Zone& zone = extras.faceZones[z];
                for (std::size_t i = 0; i < zone.labels.size(); ++i)
                    if (zoneOf[static_cast<std::size_t>(zone.labels[i])].first < 0)
                        zoneOf[static_cast<std::size_t>(zone.labels[i])] = {
                            static_cast<label>(z), i < zone.flipMap.size() ? zone.flipMap[i] : char(0)};
            }
            for (std::size_t k = 0; k < duplicates.size(); ++k) {
                const auto [z, flip] = zoneOf[static_cast<std::size_t>(duplicates[k].first)];
                if (z < 0) continue;
                io::Zone& zone = extras.faceZones[static_cast<std::size_t>(z)];
                const bool hasFlips = zone.flipMap.size() == zone.labels.size();
                zone.labels.push_back(nOld + static_cast<label>(k));
                if (hasFlips) zone.flipMap.push_back(flip);
            }
        }
        // v2412 builds the AMIs of the new mesh twice (polyTopoChange
        // updateMesh, then movePoints of the inflated points) before the
        // point sync: what follows is held back until they are logged.
        std::ostringstream held;
        struct Redirect {
            std::streambuf* old = nullptr;
            ~Redirect() {
                if (old) std::cout.rdbuf(old);
            }
        } redirect;
        if (esi24) redirect.old = std::cout.rdbuf(held.rdbuf());
        if (esi24 && pointSync) {
            // syncPoints with no coupled patch moves nothing.
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (!faces[p].empty() &&
                    (patches[p].type == "cyclic" || patches[p].type == "cyclicSlip" || patches[p].type == "cyclicAMI" ||
                     patches[p].type == "cyclicACMI" || patches[p].type == "processor" ||
                     patches[p].type == "processorCyclic" || patches[p].type == "nonuniformTransformCyclic"))
                    io::refuse("createPatch", "pointSync true with coupled patches (v2412)");
            std::cout << "Synchronising points.\n\nSynchronising points.\nPoints changed by average:0 max:0\n\n";
        } else {
            std::cout << (pointSync ? "Synchronising points.\n\n" : "Not synchronising points.\n\n");
        }

        // Remove the patches without faces.
        std::cout << "Removing patches with no faces in them.\n\n";
        std::vector<Patch> outPatches;
        std::vector<io::PatchInfo> outInfos;
        std::vector<std::vector<label>> outFaces;
        // Kept: patches named in the dictionary, non-empty patches and
        // coupled patches (the other half refers to them).
        auto coupled = [](const std::string& t) {
            return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic" || t == "cyclicAMI" ||
                   t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processor" || t == "processorCyclic";
        };
        std::set<std::string> added;
        for (const io::Dictionary& e : entries) added.insert(e.get<std::string>("name"));
        for (std::size_t p = 0; p < patches.size(); ++p) {
            // (v2412 fvMeshTools::removeEmptyPatches: every empty patch.)
            if (esi24 && faces[p].empty()) {
                if (coupled(patches[p].type)) {
                    const std::string nb = infos[p].dict.getOrDefault<std::string>("neighbourPatch", "");
                    for (std::size_t q = 0; q < patches.size(); ++q)
                        if (patches[q].name == nb && !faces[q].empty())
                            io::refuse("createPatch", "an empty coupled patch " + patches[p].name +
                                                          " whose neighbour has faces (v2412 removes it)");
                }
                std::cout << "Removed zero-sized patch " << patches[p].name << " type " << patches[p].type
                          << " at position " << p << "\n";
                continue;
            }
            if (!esi24 && faces[p].empty() && !added.count(patches[p].name) && !coupled(patches[p].type)) {
                std::cout << "Removing zero-sized patch " << patches[p].name << " type " << patches[p].type
                          << " at position " << p << "\n";
                continue;
            }
            outPatches.push_back(patches[p]);
            outInfos.push_back(infos[p]);
            outFaces.push_back(faces[p]);
        }
        if (!esi24)
            std::cout << (outPatches.size() != patches.size() ? "Removing patches.\n" : "No patches removed.\n");

        // Renumber the boundary faces.
        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;

        std::vector<label> newIndex(static_cast<std::size_t>(nOld) + duplicates.size(), -1);
        std::vector<label> oldOf;
        oldOf.reserve(static_cast<std::size_t>(mesh.nFaces()));
        // Internal faces in upper-triangular order (by owner, then neighbour).
        for (label f = 0; f < nInternal; ++f) oldOf.push_back(f);
        std::stable_sort(oldOf.begin(), oldOf.end(), [&](label a, label b) {
            const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
            if (mesh.owner[ua] != mesh.owner[ub]) return mesh.owner[ua] < mesh.owner[ub];
            return mesh.neighbour[ua] < mesh.neighbour[ub];
        });
        for (std::size_t p = 0; p < outPatches.size(); ++p) {
            outPatches[p].start = static_cast<label>(oldOf.size());
            outPatches[p].size = static_cast<label>(outFaces[p].size());
            for (label f : outFaces[p]) oldOf.push_back(f);
        }
        out.faceOffsets.push_back(0);
        out.owner.reserve(oldOf.size());
        for (std::size_t nf = 0; nf < oldOf.size(); ++nf) {
            const label f = oldOf[nf];
            newIndex[static_cast<std::size_t>(f)] = static_cast<label>(nf);
            const label sf = srcFace(f);
            const label n = mesh.faceSize(sf);
            const label r = rotateBy[static_cast<std::size_t>(f)];
            for (label k = 0; k < n; ++k) out.faceVertices.push_back(mesh.face(sf)[(k + r) % n]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(sf)]);
            if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        out.patches = outPatches;
        extras.patches = outInfos;
        if (esi24) {
            std::cout.rdbuf(redirect.old);
            redirect.old = nullptr;
            PolyMesh amiMesh = out;
            for (std::size_t p = 0; p < amiMesh.patches.size(); ++p) {
                const io::Dictionary& d = outInfos[p].dict;
                PatchCoupling& c = amiMesh.patches[p].coupling;
                d.readIfPresent("neighbourPatch", c.neighbourPatch);
                d.readIfPresent("lowWeightCorrection", c.lowWeightCorrection);
                d.readIfPresent("requireMatch", c.AMIRequireMatch);
                d.readIfPresent("nonOverlapPatch", c.nonOverlapPatch);
                d.readIfPresent("periodicPatch", c.periodicPatch);
                d.readIfPresent("transform", c.transform);
                if (d.readIfPresent("separationVector", c.separation)) c.hasSeparation = true;
                d.readIfPresent("rotationAxis", c.rotationAxis);
                d.readIfPresent("rotationCentre", c.rotationCentre);
                if (d.readIfPresent("rotationAngle", c.rotationAngle)) c.hasRotationAngle = true;
            }
            const MeshGeometry amiGeo = computeGeometry(amiMesh);
            for (int pass = 0; pass < 2; ++pass) logAllAmiCreation(amiMesh, amiGeo, "createPatch");
            std::cout << held.str();
        }
        for (io::Zone& z : extras.faceZones)
            for (label& f : z.labels) f = newIndex[static_cast<std::size_t>(f)];
        // polyTopoChange::resetZones: every zone's addressing sorted (face
        // zones with their flips).
        for (auto* zones : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
            for (io::Zone& z : *zones) {
                std::vector<std::size_t> order(z.labels.size());
                for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
                std::stable_sort(order.begin(), order.end(),
                                 [&](std::size_t a, std::size_t b) { return z.labels[a] < z.labels[b]; });
                std::vector<label> l(order.size());
                for (std::size_t i = 0; i < order.size(); ++i) l[i] = z.labels[order[i]];
                if (z.flipMap.size() == order.size()) {
                    auto fm = z.flipMap;
                    for (std::size_t i = 0; i < order.size(); ++i) fm[i] = z.flipMap[order[i]];
                    z.flipMap = fm;
                }
                z.labels = std::move(l);
            }

        // Write.
        fs::path outDir;
        std::string location;
        std::string timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path(meshInstance) / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = fs::path(caseDir) / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        if (esi24)
            std::cout << "\n\nWriting repatched mesh " << meshName << " to " << timeName << "\n\n";
        else
            std::cout << "Writing repatched mesh to " << timeName << "\n";
        // (createPatch raises the stream precision to at least 10.)
        io::WriteOptions mwo = wo;
        mwo.precision = std::max(wo.precision > 0 ? wo.precision : 6, 10);
        mwo.boundaryPrecision = mwo.precision;
        io::writePolyMesh(out, outDir.string(), mwo, &extras, location);
        if (extras.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (extras.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (extras.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (overwrite) {
            std::error_code ec;
            fs::remove_all(fs::path(pmDir) / "sets", ec);
        }
        std::cout << (esi24 ? "End\n\n" : "\nEnd\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
