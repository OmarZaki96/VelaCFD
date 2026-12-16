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
#include <stdexcept>
#include <unordered_map>

#include "field_files.hpp"
#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct NameMatcher {
    bool regex = false;
    std::regex re;
    std::string literal;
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
        } else if (t.isWord()) {
            m.literal = t.text;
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

}  // namespace

int runCreatePatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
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
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        // Not validated: meshes from extrudeMesh may not be upper-triangular
        // yet (the topology change below orders them).
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        std::cout << "Create polyMesh for time = " << start.name << "\n\n";
        std::cout << "Reading \"" << (fs::path("system") / regionPath / "createPatchDict").string() << "\"\n\n";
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
        // Add the new patches.
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            if (findPatch(name) >= 0) {
                std::cout << "Patch '" << name
                          << "' already exists.  Only moving patch faces - type will remain the same\n";
                continue;
            }
            const io::Dictionary& info = e.subDict("patchInfo");
            Patch np;
            np.name = name;
            np.type = info.get<std::string>("type");
            np.start = mesh.nFaces();
            infos.push_back(patchEntry(name, info, "createPatch", overset));
            std::cout << "Adding new patch " << name << " as patch " << patches.size() << " from \n"
                      << "{\n";
            std::string body = info.toString();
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
        // Move the faces.
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            const label dest = findPatch(name);
            const std::string from = e.get<std::string>("constructFrom");
            if (from == "patches") {
                const std::vector<NameMatcher> names = readNames(e, "patches");
                for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                    const std::string& pn = mesh.patches[p].name;
                    if (std::none_of(names.begin(), names.end(), [&](const NameMatcher& m) { return m.matches(pn); }))
                        continue;
                    std::cout << "Moving faces from patch " << pn << " to patch " << dest << "\n";
                    for (label k = 0; k < mesh.patches[p].size; ++k)
                        patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = dest;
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
                    patchOf[static_cast<std::size_t>(f - nInternal)] = dest;
                }
            } else {
                throw std::runtime_error(dictPath + ": patch " + name + ": constructFrom must be patches or set, not " +
                                         from);
            }
        }

        // Group the boundary faces by patch, each keeping its original order.
        std::vector<std::vector<label>> faces(patches.size());  // per patch: old face labels
        for (label b = 0; b < nBoundary; ++b)
            faces[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(b)])].push_back(b + nInternal);
        std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);

        std::cout << "\nDoing topology modification to order faces.\n\n";
        // Order the neighbour half of each cyclic whose faces changed.
        const MeshGeometry geo = computeGeometry(mesh);
        std::vector<char> touched(patches.size(), 0);
        for (const io::Dictionary& e : entries)
            touched[static_cast<std::size_t>(findPatch(e.get<std::string>("name")))] = 1;
        orderCyclicHalves(mesh, geo, patches, infos, faces, rotateBy, touched);
        std::cout << (pointSync ? "Synchronising points.\n\n" : "Not synchronising points.\n\n");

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
            if (faces[p].empty() && !added.count(patches[p].name) && !coupled(patches[p].type)) {
                std::cout << "Removing zero-sized patch " << patches[p].name << " type " << patches[p].type
                          << " at position " << p << "\n";
                continue;
            }
            outPatches.push_back(patches[p]);
            outInfos.push_back(infos[p]);
            outFaces.push_back(faces[p]);
        }
        std::cout << (outPatches.size() != patches.size() ? "Removing patches.\n" : "No patches removed.\n");

        // Renumber the boundary faces.
        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;

        std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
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
            const label n = mesh.faceSize(f);
            const label r = rotateBy[static_cast<std::size_t>(f)];
            for (label k = 0; k < n; ++k) out.faceVertices.push_back(mesh.face(f)[(k + r) % n]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        out.patches = outPatches;
        extras.patches = outInfos;
        for (io::Zone& z : extras.faceZones)
            for (label& f : z.labels) f = newIndex[static_cast<std::size_t>(f)];

        // Write.
        fs::path outDir;
        std::string location;
        std::string timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = fs::path(caseDir) / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing repatched mesh to " << timeName << "\n";
        io::writePolyMesh(out, outDir.string(), wo, &extras, location);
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
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
