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
#include "vela/utilities/per_processor.hpp"
#include "coupled_order13.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <tuple>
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
// createPatch -parallel: every processor mesh in turn, twice. The first
// (dry) pass adds up each patch's faces over the processors; the second
// removes only the patches empty on every processor, as OpenFOAM's
// decomposed createPatch does (fvMeshTools::removeEmptyPatches).
struct ParallelRun {
    bool on = false, dry = false;
    std::map<std::string, long> globalSize;
    // OpenFOAM 13: each processor patch's faces (their points) as read, by
    // (myProcNo, neighbProcNo), for the ordering of the other side.
    std::map<std::pair<label, label>, std::vector<std::vector<Vec3>>> procFaces;
};
ParallelRun& parallelRun() {
    static ParallelRun r;
    return r;
}
bool processorType(const std::string& t) { return t == "processor" || t == "processorCyclic"; }
// A patch's index as OpenFOAM prints it: new patches go before the
// processor patches (here they are added after them and moved at the end).
label shownIndex(const std::vector<Patch>& patches, label p) {
    if (!parallelRun().on || p < 0 || processorType(patches[static_cast<std::size_t>(p)].type)) return p;
    label n = p;
    for (label q = 0; q < p; ++q)
        if (processorType(patches[static_cast<std::size_t>(q)].type)) --n;
    return n;
}
// Processor patches last, the others in order.
void processorPatchesLast(std::vector<Patch>& patches, std::vector<io::PatchInfo>& infos,
                          std::vector<std::vector<label>>& faces) {
    std::vector<std::size_t> order;
    for (int pass = 0; pass < 2; ++pass)
        for (std::size_t p = 0; p < patches.size(); ++p)
            if (processorType(patches[p].type) == (pass == 1)) order.push_back(p);
    std::vector<Patch> np;
    std::vector<io::PatchInfo> ni;
    std::vector<std::vector<label>> nf;
    for (std::size_t p : order) {
        np.push_back(patches[p]);
        ni.push_back(infos[p]);
        nf.push_back(faces[p]);
    }
    patches = std::move(np);
    infos = std::move(ni);
    faces = std::move(nf);
}
// Dry pass: each patch's faces on this processor added up. Real pass:
// whether a patch has faces on any processor.
bool recordOrHasFaces(const std::vector<Patch>& patches, const std::vector<std::vector<label>>& faces,
                      std::size_t p) {
    ParallelRun& r = parallelRun();
    if (!r.on || processorType(patches[p].type)) return !faces[p].empty();
    if (r.dry) return !faces[p].empty();
    const auto it = r.globalSize.find(patches[p].name);
    return it != r.globalSize.end() ? it->second > 0 : !faces[p].empty();
}
// A decomposed mesh changed in place: OpenFOAM's mesh write deletes the
// processor's addressing files (they no longer fit).
void dropProcAddressing(const fs::path& outDir, const fs::path& readDir) {
    if (!parallelRun().on) return;
    std::error_code ec;
    if (!fs::equivalent(outDir, readDir, ec)) return;
    for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing", "boundaryProcAddressing"}) {
        fs::remove(outDir / f, ec);
        fs::remove(outDir / (std::string(f) + ".gz"), ec);
    }
}
void recordSizes(const std::vector<Patch>& patches, const std::vector<std::vector<label>>& faces) {
    for (std::size_t p = 0; p < patches.size(); ++p)
        parallelRun().globalSize[patches[p].name] += static_cast<long>(faces[p].size());
}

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
    if (!parallelRun().on)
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
        np.type = info.get<std::string>("type");
        {
            std::vector<Patch> withNew = patches;
            withNew.push_back(np);
            std::cout << "Adding new patch " << name << " as patch "
                      << shownIndex(withNew, static_cast<label>(patches.size())) << " from \n{\n";
        }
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
                std::cout << "Moving faces from patch " << pn << " to patch " << shownIndex(patches, dest) << "\n";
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
    // Rotation (first point) of each face written.
    std::vector<label> rot13(static_cast<std::size_t>(mesh.nFaces()), 0);
    if (parallelRun().on) {
        processorPatchesLast(patches, infos, faces);
        auto procNos = [&](std::size_t q) {
            return std::make_pair(infos[q].dict.getOrDefault<label>("myProcNo", -1),
                                  infos[q].dict.getOrDefault<label>("neighbProcNo", -1));
        };
        if (parallelRun().dry) {
            recordSizes(patches, faces);
            for (std::size_t q = 0; q < patches.size(); ++q) {
                if (patches[q].type != "processor") continue;
                auto& rec = parallelRun().procFaces[procNos(q)];
                rec.clear();
                for (label f : faces[q]) {
                    std::vector<Vec3> fp;
                    for (label k = 0; k < mesh.faceSize(f); ++k)
                        fp.push_back(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])]);
                    rec.push_back(fp);
                }
            }
            return 0;
        }
        // The mesh is written through polyTopoChange, which orders each
        // processor patch by walking it from seed faces (the neighbour side
        // matching the owner's seeds), as a cyclic pair.
        for (std::size_t q = 0; q < patches.size(); ++q) {
            if (patches[q].type != "processor" || faces[q].empty()) continue;
            const auto [me, nb] = procNos(q);
            const auto it = parallelRun().procFaces.find({nb, me});
            if (it == parallelRun().procFaces.end() || it->second.size() != faces[q].size()) continue;
            std::vector<Vec3> pts = mesh.points;
            FaceVerts mine, other;
            for (label f : faces[q]) mine.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            // (the other side's points, one label per position, so that its
            // faces are connected as on that processor)
            std::map<std::tuple<double, double, double>, label> at;
            for (const auto& fp : it->second) {
                std::vector<label> v;
                for (const Vec3& x : fp) {
                    const auto key = std::make_tuple(static_cast<double>(x.x), static_cast<double>(x.y),
                                                     static_cast<double>(x.z));
                    auto [pos, isNew] = at.emplace(key, static_cast<label>(pts.size()));
                    if (isNew) pts.push_back(x);
                    v.push_back(pos->second);
                }
                other.push_back(v);
            }
            const bool owner = me < nb;
            std::vector<label> om, op, nm, np;
            if (owner)
                order13(pts, mine, other, om, op, nm, np);
            else
                order13(pts, other, mine, om, op, nm, np);
            const std::vector<label>& map = owner ? om : nm;
            const std::vector<label>& pt = owner ? op : np;
            if (map.size() != faces[q].size() ||
                std::any_of(map.begin(), map.end(),
                            [&](label m) { return m < 0 || m >= static_cast<label>(map.size()); }))
                throw std::runtime_error("processor patch " + patches[q].name + ": its faces could not be ordered");
            std::vector<label> ordered(faces[q].size());
            for (std::size_t i = 0; i < faces[q].size(); ++i) {
                ordered[static_cast<std::size_t>(map[i])] = faces[q][i];
                rot13[static_cast<std::size_t>(faces[q][i])] = pt[i];
            }
            faces[q] = std::move(ordered);
        }
    }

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
        if (!recordOrHasFaces(patches, faces, p) && !added.count(patches[p].name) && !constraint(patches[p].type)) {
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
        const label r = rot13[static_cast<std::size_t>(f)];
        for (label k = 0; k < n; ++k) out.faceVertices.push_back(mesh.face(f)[(k + r) % n]);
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
    dropProcAddressing(outDir, pmDir);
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
    std::string caseDir = ".", dictPath0, region, dictArg;
    bool overwrite = false, allRegions = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath0 = argv[++i];
                dictArg = dictPath0;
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
        const bool esi24 = io::esiVersion() >= 2412;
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
        std::vector<std::string> meshInstances(regions.size());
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
            // The mesh instance: the latest time up to the start time
            // holding polyMesh/faces, else constant.
            j.pmDir = io::meshInstanceDir(caseDir, j.region, start.name);
            meshInstances[m] = io::meshInstanceName(caseDir, j.pmDir);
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
            if (allRegions) {
                std::cout << "Create mesh " << j.region << " for time = " << start.name << "\n";
            } else {
                // (v2412 reads an fvMesh.)
                std::cout << (esi24 ? "Create mesh for time = " : "Create polyMesh for time = ") << start.name
                          << "\n\n";
                // (v2412 prints the IOobject's instance and name: no region.)
                std::cout << "Reading \""
                          << (esi24 ? (dictArg.empty() ? std::string("system/createPatchDict") : dictArg)
                                    : (fs::path("system") / regionPath / "createPatchDict").string())
                          << "\"\n\n";
            }
            if (esi24)
                for (const Patch& p : j.mesh.patches)
                    if (p.type == "cyclicACMI" && p.size > 0)
                        io::refuse("createPatch", "cyclicACMI patch " + p.name + " (v2412 logs the ACMI coverage)");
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
            const std::string& meshInstance = meshInstances[m];
            const fs::path regionPath = j.region.empty() ? fs::path() : fs::path(j.region);
            const std::string meshName = j.region.empty() ? std::string("region0") : j.region;
            if (allRegions)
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
            auto isAuto = [](const io::Dictionary& e) { return e.get<std::string>("constructFrom") == "autoPatch"; };
            // The patches the dictionary names (autoPatch: the ones it makes).
            std::set<std::string> added;
            std::set<std::string> created;  // the patches this run made (v2606 keeps them)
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
                                  << (anyGroups ? (io::esiVersion() >= 2606 ? "1152" : "1112")
                                                : (io::esiVersion() >= 2606 ? "1158" : "1118"))
                                  << (anyGroups ? "\n    Cannot find any patch or group names"
                                                : "\n    Cannot find any patch names")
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
                    // (Fields of the start time get the patchFields entries:
                    // refused; with no field files there is nothing to do.)
                    if (const io::Entry* pf = info.findEntry("patchFields")) {
                        bool anyField = false;
                        std::error_code ec;
                        for (const auto& f : fs::directory_iterator(fs::path(caseDir) / start.name / regionPath, ec))
                            anyField = anyField || f.is_regular_file();
                        if (anyField) io::refuse("createPatch", "patchFields in patchInfo (v2412 rewrites the fields)");
                        pf->markUsed();
                    }
                    if (e.found("patches") && !isAuto(e)) patchSet24(readNames(e, "patches"));
                }
                std::cout << "\n\nAdding patches to mesh " << meshName << "\n\n";
            }
            auto printNew = [&](const std::string& name, io::Dictionary info) {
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
            };
            // Add the new patches.
            for (std::size_t ei = 0; ei < entries.size(); ++ei) {
                const io::Dictionary& e = entries[ei];
                if (isAuto(e)) {
                    const io::Dictionary& info = e.subDict("patchInfo");
                    for (const AutoTarget& t : autoTargets(ei)) {
                        added.insert(t.name);
                        if (findPatch(t.name) >= 0) continue;
                        Patch np;
                        np.name = t.name;
                        np.type = info.get<std::string>("type");
                        np.start = mesh.nFaces();
                        infos.push_back(autoPatchEntry(t.name, info, t.sampleRegion, t.samplePatch, overset));
                        printNew(t.name, info);
                        created.insert(t.name);
                        patches.push_back(np);
                    }
                    continue;
                }
                const std::string name = e.get<std::string>("name");
                added.insert(name);
                if (esi24 && findPatch(name) >= 0) continue;
                if (findPatch(name) >= 0) {
                    std::cout << "Patch '" << name
                              << "' already exists.  Only moving patch faces - type will remain the same\n";
                    continue;
                }
                io::Dictionary info = e.subDict("patchInfo");
                // v2412: an AMIMethod switches the full match off.
                if (esi24 && info.found("AMIMethod") && !info.found("requireMatch"))
                    info.setText("requireMatch", "false");
                Patch np;
                np.name = name;
                np.type = info.get<std::string>("type");
                np.start = mesh.nFaces();
                infos.push_back(patchEntry(name, info, "createPatch", overset));
                printNew(name, info);
                created.insert(name);
                patches.push_back(np);
            }
            std::cout << "\n";
            // v2412 fvMeshTools::addPatch inserts each new patch before the
            // first processor patch, v2606 before the first processor or
            // empty patch: disp maps this list's indices to that order.
            const std::size_t nOldPatches = mesh.patches.size();
            std::vector<label> disp(patches.size());
            for (std::size_t p = 0; p < disp.size(); ++p) disp[p] = static_cast<label>(p);
            if (esi24) {
                std::size_t ins = nOldPatches;
                for (std::size_t p = 0; p < nOldPatches; ++p) {
                    const std::string& t = mesh.patches[p].type;
                    if (t == "processor" || t == "processorCyclic" || (io::esiVersion() >= 2606 && t == "empty")) {
                        ins = p;
                        break;
                    }
                }
                const std::size_t nNew = patches.size() - nOldPatches;
                for (std::size_t p = 0; p < patches.size(); ++p)
                    disp[p] = static_cast<label>(p < nOldPatches ? (p < ins ? p : p + nNew) : ins + (p - nOldPatches));
            }
            auto dispOf = [&](label q) { return q >= 0 ? disp[static_cast<std::size_t>(q)] : q; };
            if (esi24) std::cout << "\n\nRepatching mesh " << meshName << "\n\n";
            // Move the faces.
            std::vector<label> repatched;
            std::vector<char> autoMoved(static_cast<std::size_t>(nBoundary), 0);
            // v2412 changePatchID: a face already marked for a patch is added
            // again as a duplicate face (polyAddFace, master face f) of the
            // later patch; one warning for the first.
            std::vector<char> marked(static_cast<std::size_t>(nBoundary), 0);
            std::vector<std::pair<label, label>> duplicates;  // (old face, patch)
            const MeshGeometry geo0 = esi24 ? computeGeometry(mesh) : MeshGeometry{};
            // (Serr's precision: writePrecision, set by Time.)
            auto vecText6 = [&control](const Vec3& v) {
                std::ostringstream os;
                os.precision(control.writePrecision);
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
                              << " marked for patch " << dispOf(dest) << " name "
                              << patches[static_cast<std::size_t>(dest)].name << " is already marked for patch "
                              << dispOf(was) << " name " << patches[static_cast<std::size_t>(was)].name
                              << ". Creating duplicate face. Suppressing further warnings\n";
                }
                duplicates.emplace_back(f, dest);
            };
            for (std::size_t ei = 0; ei < entries.size(); ++ei) {
                const io::Dictionary& e = entries[ei];
                if (isAuto(e)) {
                    for (const AutoTarget& t : autoTargets(ei)) {
                        const label dest = findPatch(t.name);
                        for (label fl : *t.faces) {
                            char& r = autoMoved[static_cast<std::size_t>(fl - nInternal)];
                            if (r) continue;
                            r = 1;
                            marked[static_cast<std::size_t>(fl - nInternal)] = 1;
                            patchOf[static_cast<std::size_t>(fl - nInternal)] = dest;
                            repatched.push_back(fl);
                        }
                    }
                    continue;
                }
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
                        std::cout << "Moving faces from patch " << patches[p].name << " to patch " << dispOf(dest)
                                  << "\n";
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
                    throw std::runtime_error(dictPath + ": patch " + name +
                                             ": constructFrom must be patches, set or autoPatch, not " + from);
                }
            }
            for (const auto& [f, dest] : duplicates)
                if (const std::string& t = patches[static_cast<std::size_t>(dest)].type;
                    t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic")
                    io::refuse("createPatch", "a duplicate face (face " + std::to_string(f) +
                                                  " in two patch sources) on " +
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
            bool reordered = false;
            for (std::size_t p = 0; p < disp.size(); ++p) reordered = reordered || disp[p] != static_cast<label>(p);
            if (reordered) {
                // (the new patches in fvMeshTools::addPatch's places)
                std::vector<Patch> rp(patches.size());
                std::vector<io::PatchInfo> ri(infos.size());
                std::vector<std::vector<label>> rf(faces.size());
                for (std::size_t p = 0; p < patches.size(); ++p) {
                    const auto q = static_cast<std::size_t>(disp[p]);
                    rp[q] = std::move(patches[p]);
                    ri[q] = std::move(infos[p]);
                    rf[q] = std::move(faces[p]);
                }
                patches = std::move(rp);
                infos = std::move(ri);
                faces = std::move(rf);
                for (auto& d : duplicates) d.second = dispOf(d.second);
            }
            std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);

            std::cout << (esi24 ? "" : "\n") << "Doing topology modification to order faces.\n\n";
            // Order the neighbour half of each cyclic whose faces changed.
            const MeshGeometry geo = computeGeometry(mesh);
            std::vector<char> touched(patches.size(), 0);
            for (const std::string& n : added) {
                const label p = findPatch(n);
                if (p >= 0) touched[static_cast<std::size_t>(p)] = 1;
            }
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
                    if (!faces[p].empty() && (patches[p].type == "cyclic" || patches[p].type == "cyclicSlip" ||
                                              patches[p].type == "cyclicAMI" || patches[p].type == "cyclicACMI" ||
                                              patches[p].type == "processor" || patches[p].type == "processorCyclic" ||
                                              patches[p].type == "nonuniformTransformCyclic"))
                        io::refuse("createPatch", "pointSync true with coupled patches (v2412)");
                std::cout << "Synchronising points.\n\nSynchronising points.\nPoints changed by average:0 max:0\n\n";
            } else {
                std::cout << (pointSync ? "Synchronising points.\n\n" : "Not synchronising points.\n\n");
            }

            if (parallelRun().on) {
                processorPatchesLast(patches, infos, faces);
                if (parallelRun().dry) {
                    recordSizes(patches, faces);
                    return 0;
                }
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
            for (std::size_t p = 0; p < patches.size(); ++p) {
                // (v2412 fvMeshTools::removeEmptyPatches: every empty patch.)
                // (v2606: except the patches it added.)
                if (esi24 && !recordOrHasFaces(patches, faces, p) &&
                    !(io::esiVersion() >= 2606 && created.count(patches[p].name))) {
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
                if (!esi24 && !recordOrHasFaces(patches, faces, p) && !added.count(patches[p].name) &&
                    !coupled(patches[p].type)) {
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
                std::vector<const io::Dictionary*> dicts;
                for (const auto& info : outInfos) dicts.push_back(&info.dict);
                readPatchCouplings(amiMesh, dicts);
                const MeshGeometry amiGeo = computeGeometry(amiMesh);
                // (A cyclicAMI couple builds its AMI lazily: only when the
                // start time's fields are mapped is it built and logged; a
                // cyclicACMI couple builds it with its patch.)
                bool anyField = false;
                std::error_code fec;
                for (const auto& f : fs::directory_iterator(fs::path(caseDir) / start.name / regionPath, fec))
                    anyField = anyField || f.is_regular_file();
                for (int pass = 0; pass < 2; ++pass) logAllAmiCreation(amiMesh, amiGeo, "createPatch", !anyField);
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
            dropProcAddressing(outDir, pmDir);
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
        std::cout << (esi24 ? "End\n\n" : "\nEnd\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runCreatePatchParallel(const std::vector<std::string>& args) {
    ParallelRun& r = parallelRun();
    r = ParallelRun{};
    r.on = true;
    r.dry = true;
    int rc = 0;
    {
        // (the dry pass prints nothing and writes nothing)
        std::ostringstream quietOut, quietErr;
        std::streambuf* oldOut = std::cout.rdbuf(quietOut.rdbuf());
        std::streambuf* oldErr = std::cerr.rdbuf(quietErr.rdbuf());
        try {
            rc = runPerProcessor("createPatch", args, runCreatePatch, true);
        } catch (...) {
            std::cout.rdbuf(oldOut);
            std::cerr.rdbuf(oldErr);
            r = ParallelRun{};
            throw;
        }
        std::cout.rdbuf(oldOut);
        std::cerr.rdbuf(oldErr);
        io::notices().clear();
        if (rc != 0) {
            // (the real pass reports the failure)
            r = ParallelRun{};
            r.on = true;
        }
    }
    r.dry = false;
    try {
        rc = runPerProcessor("createPatch", args, runCreatePatch, true);
    } catch (...) {
        r = ParallelRun{};
        throw;
    }
    r = ParallelRun{};
    return rc;
}

}  // namespace vela::utilities
