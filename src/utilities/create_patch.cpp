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
//  - constructFrom autoPatch (OpenFOAM v2412, with -allRegions or a single
//    region): every pair of the listed patches (names or groups) of two
//    meshes whose faceAreaWeightAMI overlaps (requireMatch false, the
//    patchInfo's maxDistance2/minCosAngle) becomes a pair of patches
//    <name><mesh>_to_<other mesh>, sampling each other; a face goes to it
//    if more than half covered or if it overlaps a face of the other side
//    that is. Regions come in regionProperties order (by type, sorted);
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

// The regions of constant/regionProperties, by region type in alphabetical
// order (OpenFOAM's regionProperties, a hash table read sorted).
std::vector<std::string> allRegionNames(const std::string& caseDir) {
    const fs::path file = fs::path(caseDir) / "constant" / "regionProperties";
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary d = io::readDictionary(file.string(), po);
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
    std::vector<std::string> out;
    for (const auto& [type, names] : byType) out.insert(out.end(), names.begin(), names.end());
    return out;
}

// One mesh (region) being repatched.
struct MeshJob {
    std::string region;
    std::string pmDir;
    std::string dictPath;
    PolyMesh mesh;
    io::MeshExtras extras;
    io::Dictionary dict;
    std::vector<io::Dictionary> entries;
    // Per source (entry): the matched patch indices (autoPatch), sorted.
    std::vector<std::vector<label>> sourcePatches;
};

// An interface found by autoPatch between two meshes (OpenFOAM v2412
// createPatch matchPatchFaces): side 0 is the lower numbered mesh.
struct AutoInterface {
    std::array<int, 2> mesh{};
    std::array<int, 2> source{};
    std::array<std::string, 2> name;
    std::array<std::vector<label>, 2> faces;  // mesh face labels
};

std::vector<std::vector<Vec3>> patchPolygons(const PolyMesh& m, const Patch& p) {
    std::vector<std::vector<Vec3>> out;
    for (label k = 0; k < p.size; ++k) {
        const label f = p.start + k;
        std::vector<Vec3> poly;
        for (label v = 0; v < m.faceSize(f); ++v) poly.push_back(m.points[static_cast<std::size_t>(m.face(f)[v])]);
        out.push_back(std::move(poly));
    }
    return out;
}

// Patches of a mesh whose name or group matches one of the names.
std::vector<label> matchPatchSet(const MeshJob& j, const std::vector<NameMatcher>& names) {
    std::vector<label> out;
    for (std::size_t p = 0; p < j.mesh.patches.size(); ++p) {
        std::vector<std::string> keys{j.mesh.patches[p].name};
        if (p < j.extras.patches.size())
            keys.insert(keys.end(), j.extras.patches[p].groups.begin(), j.extras.patches[p].groups.end());
        bool hit = false;
        for (const NameMatcher& m : names)
            for (const std::string& k : keys) hit = hit || m.matches(k);
        if (hit) out.push_back(static_cast<label>(p));
    }
    return out;
}

FaceAreaWeightControls amiControls(const io::Dictionary& info, const std::string& where) {
    const std::string method = info.get<std::string>("AMIMethod");
    if (method != "faceAreaWeightAMI")
        io::refuse("createPatch", where + ": autoPatch with AMIMethod " + method + " (faceAreaWeightAMI is supported)");
    for (const char* k : {"triMode", "areaNormalisationMode", "lowWeightCorrection"})
        if (info.found(k)) io::refuse("createPatch", where + ": autoPatch with " + std::string(k));
    if (info.getOrDefault<bool>("reverseTarget", info.getOrDefault<bool>("flipNormals", false)))
        io::refuse("createPatch", where + ": autoPatch with reverseTarget");
    FaceAreaWeightControls c;
    c.requireMatch = false;  // createPatch matches with requireMatch false
    c.maxDistance2 = info.getOrDefault<double>("maxDistance2", -1);
    c.minCosAngle = info.getOrDefault<double>("minCosAngle", -1);
    return c;
}

// OpenFOAM v2412 createPatch autoPatch: every pair of patches of two
// meshes' autoPatch sources whose AMI overlaps (average covered fraction
// of either side > SMALL) becomes an interface; its faces are those more
// than half covered and those overlapping a face of the other side that is.
std::vector<AutoInterface> matchAutoPatches(std::vector<MeshJob>& jobs) {
    std::vector<AutoInterface> out;
    const double small = 1e-15;
    auto sums = [](const FaceAreaWeights& w) {
        std::vector<double> s(w.offsets.size() - 1, 0.0);
        for (std::size_t f = 0; f + 1 < w.offsets.size(); ++f)
            for (label e = w.offsets[f]; e < w.offsets[f + 1]; ++e) s[f] += w.weights[static_cast<std::size_t>(e)];
        return s;
    };
    const bool includeOwn = jobs.size() == 1;
    for (std::size_t mi = 0; mi < jobs.size(); ++mi) {
        for (std::size_t mj = includeOwn ? mi : mi + 1; mj < jobs.size(); ++mj) {
            for (std::size_t si = 0; si < jobs[mi].entries.size(); ++si) {
                if (jobs[mi].entries[si].get<std::string>("constructFrom") != "autoPatch") continue;
                for (std::size_t sj = 0; sj < jobs[mj].entries.size(); ++sj) {
                    if (jobs[mj].entries[sj].get<std::string>("constructFrom") != "autoPatch") continue;
                    const io::Dictionary& info = jobs[mi].entries[si].subDict("patchInfo");
                    const std::string where = jobs[mi].dictPath + ": patches entry " + std::to_string(si);
                    if (!info.found("AMIMethod"))
                        io::refuse("createPatch", where + ": autoPatch without AMIMethod (faceAreaWeightAMI2D)");
                    const FaceAreaWeightControls ctl = amiControls(info, where);
                    const std::string entryName = jobs[mi].entries[si].getOrDefault<std::string>("name", "");
                    const std::string prefix = entryName == "none" ? std::string() : entryName;
                    for (label pi : jobs[mi].sourcePatches[si]) {
                        const Patch& ppi = jobs[mi].mesh.patches[static_cast<std::size_t>(pi)];
                        const auto polyI = patchPolygons(jobs[mi].mesh, ppi);
                        for (label pj : jobs[mj].sourcePatches[sj]) {
                            const Patch& ppj = jobs[mj].mesh.patches[static_cast<std::size_t>(pj)];
                            const auto polyJ = patchPolygons(jobs[mj].mesh, ppj);
                            const FaceAreaWeights src = faceAreaWeights(polyI, polyJ, ctl);
                            const FaceAreaWeights tgt = faceAreaWeights(polyJ, polyI, ctl);
                            const std::vector<double> sS = sums(src), sT = sums(tgt);
                            auto average = [](const std::vector<double>& v) {
                                double a = 0;
                                for (double x : v) a += x;
                                return v.empty() ? 0.0 : a / static_cast<double>(v.size());
                            };
                            if (!(average(sT) > small || average(sS) > small)) continue;
                            std::cout << "Introducing interface " << out.size() << " between mesh " << jobs[mi].region
                                      << " patch " << ppi.name << " and mesh " << jobs[mj].region << " patch "
                                      << ppj.name << "\n";
                            AutoInterface it;
                            it.mesh = {static_cast<int>(mi), static_cast<int>(mj)};
                            it.source = {static_cast<int>(si), static_cast<int>(sj)};
                            it.name = {prefix + jobs[mi].region + "_to_" + jobs[mj].region,
                                       prefix + jobs[mj].region + "_to_" + jobs[mi].region};
                            // A face is taken if more than half covered, or if
                            // it overlaps a face of the other side that is.
                            auto pick = [&](const FaceAreaWeights& w, const std::vector<double>& own,
                                            const std::vector<double>& other, label start) {
                                std::vector<label> f;
                                for (std::size_t k = 0; k < own.size(); ++k) {
                                    double mask = 0;
                                    for (label e = w.offsets[k]; e < w.offsets[k + 1]; ++e) {
                                        const double o =
                                            other[static_cast<std::size_t>(w.faces[static_cast<std::size_t>(e)])];
                                        if (o > 0.5) mask += w.weights[static_cast<std::size_t>(e)] * o;
                                    }
                                    if (own[k] > 0.5 || mask > small) f.push_back(start + static_cast<label>(k));
                                }
                                return f;
                            };
                            it.faces[0] = pick(src, sS, sT, ppi.start);
                            it.faces[1] = pick(tgt, sT, sS, ppj.start);
                            out.push_back(std::move(it));
                        }
                    }
                }
            }
        }
    }
    return out;
}

// The boundary entries v2412 writes for an autoPatch mappedPatch: the
// mapped entries, then the AMI's own (AMIInterpolation/advancingFrontAMI/
// faceAreaWeightAMI::write).
io::PatchInfo autoPatchEntry(const std::string& name, const io::Dictionary& info, const std::string& sampleRegion,
                             const std::string& samplePatch, bool overset) {
    io::Dictionary d = info;
    d.setText("sampleRegion", sampleRegion);
    d.setText("samplePatch", samplePatch);
    io::PatchInfo p = patchEntry(name, d, "createPatch", overset);
    const std::string t = info.get<std::string>("type");
    if ((t == "mappedPatch" || t == "mappedWall") &&
        info.getOrDefault<std::string>("sampleMode", "") == "nearestPatchFaceAMI" && info.found("AMIMethod")) {
        p.dict.setText("AMIMethod", info.get<std::string>("AMIMethod"));
        p.dict.setText("requireMatch", "0");
        if (info.found("maxDistance2")) p.dict.setText("maxDistance2", io::toString(info.lookupStream("maxDistance2")));
        if (info.found("minCosAngle")) p.dict.setText("minCosAngle", io::toString(info.lookupStream("minCosAngle")));
        if (info.getOrDefault<bool>("restartUncoveredSourceFace", true))
            p.dict.setText("restartUncoveredSourceFace", "1");
    }
    return p;
}

void printEntry(const std::string& name, label index, const io::Dictionary& info) {
    std::cout << "Adding new patch " << name << " as patch " << index << " from \n"
              << "{\n";
    std::string body = info.toString();
    for (std::size_t pos = 0; pos < body.size();) {
        const std::size_t nl = body.find('\n', pos);
        const std::size_t end = nl == std::string::npos ? body.size() : nl;
        if (end > pos) std::cout << "    " << body.substr(pos, end - pos) << "\n";
        pos = end + 1;
    }
    std::cout << "}\n\n";
}

}  // namespace

int runCreatePatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath0, region;
    bool overwrite = false, allRegions = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath0 = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-allRegions") {
                allRegions = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createPatch [-case <dir>] [-dict <file>] [-region <name> | -allRegions] "
                             "[-overwrite]\n"
                             "Create patches from the faces of other patches or of face sets\n"
                             "(system/createPatchDict), as OpenFOAM's createPatch does; autoPatch\n"
                             "(OpenFOAM v2412) creates the mapped walls between regions.\n";
                return 0;
            } else if (s == "-parallel") {
                io::refuse("createPatch", "-parallel is not supported yet (run it before decomposePar)");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela createPatch -help)");
            }
        }
        if (allRegions && !region.empty()) throw std::runtime_error("-region and -allRegions exclude each other");
        if (allRegions && !dictPath0.empty()) io::refuse("createPatch", "-dict with -allRegions");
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
        std::vector<std::string> regions{region};
        if (allRegions) {
            regions = allRegionNames(caseDir);
            std::cout << "Using all regions: (";
            for (std::size_t k = 0; k < regions.size(); ++k) std::cout << (k ? " " : "") << regions[k];
            std::cout << ")\n";
        }
        io::ParseOptions casePo;
        casePo.caseDir = caseDir;
        const bool overset =
            oversetLoaded(io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string(), casePo));

        // Read every mesh and its dictionary.
        std::vector<MeshJob> jobs(regions.size());
        bool anyAuto = false;
        for (std::size_t m = 0; m < regions.size(); ++m) {
            MeshJob& j = jobs[m];
            j.region = regions[m];
            const fs::path regionPath = j.region.empty() ? fs::path() : fs::path(j.region);
            j.dictPath = dictPath0;
            if (j.dictPath.empty())
                j.dictPath = (fs::path(caseDir) / "system" / regionPath / "createPatchDict").string();
            else if (fs::path(j.dictPath).is_relative())
                j.dictPath = (fs::path(caseDir) / j.dictPath).string();
            j.pmDir = io::polyMeshDir(caseDir, j.region);
            // Not validated: meshes from extrudeMesh may not be
            // upper-triangular yet (the topology change below orders them).
            j.mesh = io::readPolyMesh(j.pmDir, &j.extras, false);
            if (j.extras.patches.size() != j.mesh.patches.size()) {
                j.extras.patches.resize(j.mesh.patches.size());
                for (std::size_t p = 0; p < j.mesh.patches.size(); ++p) {
                    j.extras.patches[p].name = j.mesh.patches[p].name;
                    j.extras.patches[p].type = j.mesh.patches[p].type;
                }
            }
            if (allRegions)
                std::cout << "Create mesh " << j.region << " for time = " << start.name << "\n";
            else
                std::cout << "Create polyMesh for time = " << start.name << "\n\n";
            j.dict = io::readDictionary(j.dictPath, casePo);
            j.entries = readDictList(j.dict, "patches", j.dictPath);
            j.sourcePatches.resize(j.entries.size());
            for (std::size_t e = 0; e < j.entries.size(); ++e) {
                if (j.entries[e].get<std::string>("constructFrom") != "autoPatch") continue;
                anyAuto = true;
                j.sourcePatches[e] = matchPatchSet(j, readNames(j.entries[e], "patches"));
            }
        }
        const std::vector<AutoInterface> interfaces = anyAuto ? matchAutoPatches(jobs) : std::vector<AutoInterface>();

        for (std::size_t m = 0; m < jobs.size(); ++m) {
            MeshJob& j = jobs[m];
            const PolyMesh& mesh = j.mesh;
            io::MeshExtras& extras = j.extras;
            const std::vector<io::Dictionary>& entries = j.entries;
            const std::string& dictPath = j.dictPath;
            const std::string& pmDir = j.pmDir;
            const fs::path regionPath = j.region.empty() ? fs::path() : fs::path(j.region);
            if (allRegions) std::cout << "\nAdding patches to mesh " << j.region << "\n\n";
            std::cout << "Reading \"" << (fs::path("system") / regionPath / "createPatchDict").string() << "\"\n\n";
            const bool pointSync = j.dict.get<bool>("pointSync");

            const label nInternal = mesh.nInternalFaces();
            const label nBoundary = mesh.nBoundaryFaces();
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
            // The patches each autoPatch source makes here, in v2412's order:
            // the interfaces where this mesh is side 0, then side 1.
            struct AutoTarget {
                std::string name;
                std::string sampleRegion, samplePatch;
                const std::vector<label>* faces;
            };
            auto autoTargets = [&](std::size_t e) {
                std::vector<AutoTarget> t;
                for (int side = 0; side < 2; ++side)
                    for (const AutoInterface& it : interfaces)
                        if (it.source[side] == static_cast<int>(e) && it.mesh[side] == static_cast<int>(m))
                            t.push_back({it.name[side], jobs[static_cast<std::size_t>(it.mesh[1 - side])].region,
                                         it.name[1 - side], &it.faces[side]});
                return t;
            };
            std::set<std::string> added;
            // Add the new patches.
            for (std::size_t e = 0; e < entries.size(); ++e) {
                const io::Dictionary& en = entries[e];
                const io::Dictionary& info = en.subDict("patchInfo");
                if (en.get<std::string>("constructFrom") == "autoPatch") {
                    for (const AutoTarget& t : autoTargets(e)) {
                        added.insert(t.name);
                        if (findPatch(t.name) >= 0) continue;
                        Patch np;
                        np.name = t.name;
                        np.type = info.get<std::string>("type");
                        np.start = mesh.nFaces();
                        infos.push_back(autoPatchEntry(t.name, info, t.sampleRegion, t.samplePatch, overset));
                        printEntry(t.name, static_cast<label>(patches.size()), info);
                        patches.push_back(np);
                    }
                    continue;
                }
                const std::string name = en.get<std::string>("name");
                added.insert(name);
                if (findPatch(name) >= 0) {
                    std::cout << "Patch '" << name
                              << "' already exists.  Only moving patch faces - type will remain the same\n";
                    continue;
                }
                Patch np;
                np.name = name;
                np.type = info.get<std::string>("type");
                np.start = mesh.nFaces();
                infos.push_back(patchEntry(name, info, "createPatch", overset));
                printEntry(name, static_cast<label>(patches.size()), info);
                patches.push_back(np);
            }
            std::cout << "\n";
            // Move the faces.
            std::vector<char> repatched(static_cast<std::size_t>(nBoundary), 0);
            for (std::size_t e = 0; e < entries.size(); ++e) {
                const io::Dictionary& en = entries[e];
                const std::string from = en.get<std::string>("constructFrom");
                if (from == "autoPatch") {
                    for (const AutoTarget& t : autoTargets(e)) {
                        const label dest = findPatch(t.name);
                        for (label f : *t.faces) {
                            char& r = repatched[static_cast<std::size_t>(f - nInternal)];
                            if (r) continue;
                            r = 1;
                            patchOf[static_cast<std::size_t>(f - nInternal)] = dest;
                        }
                    }
                    continue;
                }
                const std::string name = en.get<std::string>("name");
                const label dest = findPatch(name);
                if (from == "patches") {
                    const std::vector<NameMatcher> names = readNames(en, "patches");
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                        const std::string& pn = mesh.patches[p].name;
                        if (std::none_of(names.begin(), names.end(),
                                         [&](const NameMatcher& nm) { return nm.matches(pn); }))
                            continue;
                        std::cout << "Moving faces from patch " << pn << " to patch " << dest << "\n";
                        for (label k = 0; k < mesh.patches[p].size; ++k)
                            patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = dest;
                    }
                } else if (from == "set") {
                    const std::string setName = en.get<std::string>("set");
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
                    throw std::runtime_error(dictPath + ": patch " + name +
                                             ": constructFrom must be patches, set or autoPatch, not " + from);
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
            for (const std::string& n : added) {
                const label p = findPatch(n);
                if (p >= 0) touched[static_cast<std::size_t>(p)] = 1;
            }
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
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
