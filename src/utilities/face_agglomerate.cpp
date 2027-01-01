// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela faceAgglomerate`: OpenFOAM v1912's faceAgglomerate (pairwise patch
// face agglomeration for view-factor radiation), matched black-box:
//  - every patch named by an entry of viewFactorsDict (a sub-dictionary
//    with nFacesInCoarsestLevel, featureAngle (0), mergeLevels) and not
//    coupled is agglomerated level by level until it has at most
//    nFacesInCoarsestLevel faces or a level no longer shrinks;
//  - a level: each face, in order, not yet in a cluster pairs with the free
//    neighbour of largest weight (first in faceFaces order on ties; -1
//    weights never), else joins the cluster of its best already clustered
//    neighbour (but not neighbour 0: OpenFOAM's `> 0` test), else starts
//    its own cluster; clusters are numbered as they are made;
//  - weights: the summed length of the edges two faces share; -1 between
//    faces whose unit normals differ by more than featureAngle (first level
//    only, inherited after) and across edges of more than two faces;
//  - a cluster whose outline is not one loop gets weight -1 (pairs and
//    triples) and the level is redone; the next level's faces are the
//    cluster outlines (loop order of PrimitivePatch::edgeLoops);
//  - finalAgglom (constant/<region>/finalAgglom): per patch the coarse face
//    of each face (identity for patches not agglomerated);
//    facesAgglomeration (writeFacesAgglomeration): the coarse faces
//    numbered across all non-empty patches, as a volScalarField.
#include "vela/utilities/face_agglomerate.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>

#include "pair_patch_agglomeration.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/per_processor.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "faceAgglomerate";

using Key = std::pair<label, label>;
Key key(label a, label b) { return a < b ? Key{a, b} : Key{b, a}; }

double edgeLength(const std::array<label, 2>& e, const std::vector<label>& meshPoints, const std::vector<PPoint>& pts) {
    const PPoint& a = pts[static_cast<std::size_t>(meshPoints[static_cast<std::size_t>(e[0])])];
    const PPoint& b = pts[static_cast<std::size_t>(meshPoints[static_cast<std::size_t>(e[1])])];
    const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

}  // namespace

// pairPatchAgglomeration on one patch: faces in labels of `pts`.
// OpenFOAM's pairPatchAgglomeration of one patch, a level at a time (a
// decomposed run agglomerates every processor's part of a patch in step:
// they all go on while any part is still above nFacesInCoarsestLevel and
// their total still changes).
struct PatchAgglomerator {
    static constexpr label maxLevels = 50;
    std::vector<PPoint> const& pts;
    label mergeLevels;
    std::string patchName;
    std::vector<label> top;
    std::map<Key, double> weight;
    std::vector<std::vector<label>> faces;
    label nPairLevels = 0, nCreatedLevels = 1, nCoarse = 0;

    double& at(const Key& k) {
        auto it = weight.find(k);
        if (it == weight.end())
            throw std::runtime_error("patch " + patchName + ": no weight between faces " + std::to_string(k.first) +
                                     " and " + std::to_string(k.second) + " (OpenFOAM fails here too)");
        return it->second;
    }

    PatchAgglomerator(const std::vector<std::vector<label>>& faces0, const std::vector<PPoint>& points,
                      double featureAngle, label mergeLvls, std::string name)
        : pts(points), mergeLevels(mergeLvls), patchName(std::move(name)), top(faces0.size()), faces(faces0) {
        for (std::size_t i = 0; i < top.size(); ++i) top[i] = static_cast<label>(i);
        // Level 0 weights.
        {
            PrimitivePatch pp(faces);
            const double cosFeature = std::cos(featureAngle * M_PI / 180.0);
            std::vector<PPoint> normals(faces.size());
            for (std::size_t f = 0; f < faces.size(); ++f) normals[f] = faceUnitNormal(faces[f], pts);
            for (std::size_t e = 0; e < pp.edges.size(); ++e) {
                if (!pp.isInternalEdge(e)) continue;
                const double len = edgeLength(pp.edges[e], pp.meshPoints, pts);
                const auto& ef = pp.edgeFaces[e];
                if (ef.size() == 2) {
                    const PPoint& n0 = normals[static_cast<std::size_t>(ef[0])];
                    const PPoint& n1 = normals[static_cast<std::size_t>(ef[1])];
                    const double cosI = n0[0] * n1[0] + n0[1] * n1[1] + n0[2] * n1[2];
                    const Key k = key(ef[0], ef[1]);
                    auto it = weight.find(k);
                    if (it != weight.end())
                        it->second += len;
                    else
                        weight.emplace(k, len);
                    if (std::abs(cosI) < cosFeature) weight[k] = -1.0;
                } else {
                    for (std::size_t j = 0; j < ef.size(); ++j)
                        for (std::size_t k = j + 1; k < ef.size(); ++k) weight.emplace(key(ef[j], ef[k]), -1.0);
                }
            }
        }
    }

    // One level (OpenFOAM's agglomerate() loop body before its continue test).
    void step() {
        PrimitivePatch pp(faces);
        const std::size_t nF = faces.size();
        bool created = false;
        std::vector<label> map;
        std::vector<std::vector<label>> coarseFaces;
        std::size_t retries = 0;
        while (!created) {
            // One level of pairing.
            map.assign(nF, -1);
            nCoarse = 0;
            for (std::size_t f = 0; f < nF; ++f) {
                if (map[f] >= 0) continue;
                const auto& ff = pp.faceFaces[f];
                label match = -1;
                double best = -1e300;
                for (label g : ff) {
                    const double w = at(key(static_cast<label>(f), g));
                    if (w > best && map[static_cast<std::size_t>(g)] < 0 && w != -1.0) {
                        match = g;
                        best = w;
                    }
                }
                if (match >= 0) {
                    map[f] = nCoarse;
                    map[static_cast<std::size_t>(match)] = nCoarse;
                    ++nCoarse;
                } else {
                    label cluster = -1;
                    double cbest = -1e300;
                    for (label g : ff) {
                        const double w = at(key(static_cast<label>(f), g));
                        if (w > cbest && w != -1.0 && map[static_cast<std::size_t>(g)] >= 0) {
                            cluster = g;
                            cbest = w;
                        }
                    }
                    if (cluster > 0)
                        map[f] = map[static_cast<std::size_t>(cluster)];
                    else
                        map[f] = nCoarse++;
                }
            }
            if (nCoarse == 0) break;
            // The clusters' outlines.
            std::vector<std::vector<label>> members(static_cast<std::size_t>(nCoarse));
            for (std::size_t f = 0; f < nF; ++f)
                members[static_cast<std::size_t>(map[f])].push_back(static_cast<label>(f));
            coarseFaces.assign(static_cast<std::size_t>(nCoarse), {});
            bool ok = true;
            for (std::size_t c = 0; c < members.size(); ++c) {
                const auto& fine = members[c];
                std::vector<std::vector<label>> sub;
                for (label f : fine) sub.push_back(faces[static_cast<std::size_t>(f)]);
                PrimitivePatch up(sub);
                const auto loops = up.edgeLoops();
                if (loops.size() != 1) {
                    if (fine.size() == 2) {
                        at(key(fine[0], fine[1])) = -1.0;
                    } else if (fine.size() == 3) {
                        at(key(fine[0], fine[1])) = -1.0;
                        at(key(fine[0], fine[2])) = -1.0;
                        at(key(fine[2], fine[1])) = -1.0;
                    } else if (++retries > 2) {
                        io::refuse(kTool, "patch " + patchName + ": a cluster of " + std::to_string(fine.size()) +
                                              " faces with a hole (OpenFOAM v1912 loops forever here)");
                    }
                    ok = false;
                    break;
                }
                for (label v : loops[0]) coarseFaces[c].push_back(up.meshPoints[static_cast<std::size_t>(v)]);
            }
            created = ok;
        }
        if (created) {
            for (label& t : top) t = map[static_cast<std::size_t>(t)];
            // The coarse level's weights: featured pairs carried over.
            std::vector<Key> featured;
            for (const auto& [k, w] : weight)
                if (w == -1.0)
                    featured.push_back(
                        key(map[static_cast<std::size_t>(k.first)], map[static_cast<std::size_t>(k.second)]));
            std::sort(featured.begin(), featured.end());
            weight.clear();
            faces = coarseFaces;
            PrimitivePatch cp(faces);
            for (std::size_t e = 0; e < cp.edges.size(); ++e) {
                if (!cp.isInternalEdge(e)) continue;
                const double len = edgeLength(cp.edges[e], cp.meshPoints, pts);
                const auto& ef = cp.edgeFaces[e];
                if (ef.size() == 2) {
                    const Key k = key(ef[0], ef[1]);
                    auto it = weight.find(k);
                    if (it != weight.end())
                        it->second += len;
                    else
                        weight.emplace(k, len);
                    if (std::binary_search(featured.begin(), featured.end(), k)) weight[k] = -1.0;
                } else {
                    for (std::size_t j = 0; j < ef.size(); ++j)
                        for (std::size_t k = j + 1; k < ef.size(); ++k) weight.emplace(key(ef[j], ef[k]), -1.0);
                }
            }
            if (nPairLevels % mergeLevels == 0) ++nCreatedLevels;
            ++nPairLevels;
        }
    }
};

std::vector<label> agglomeratePatch(const std::vector<std::vector<label>>& faces0, const std::vector<PPoint>& pts,
                                    label nCoarsest, double featureAngle, label mergeLevels,
                                    const std::string& patchName) {
    PatchAgglomerator ag(faces0, pts, featureAngle, mergeLevels, patchName);
    label nCoarseOld = 0;
    while (ag.nCreatedLevels < PatchAgglomerator::maxLevels) {
        ag.step();
        if (!(ag.nCoarse > nCoarsest && ag.nCoarse != nCoarseOld)) break;
        nCoarseOld = ag.nCoarse;
    }
    return ag.top;
}

int runFaceAgglomerate(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, dictPath;
    bool parallel = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-region")
                region = value();
            else if (s == "-dict")
                dictPath = value();
            else if (s == "-parallel")
                parallel = true;
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela faceAgglomerate [-case <dir>] [-region <name>] [-dict <file>] [-parallel]\n"
                             "Agglomerate boundary faces for view-factor radiation (constant/[<region>/]"
                             "viewFactorsDict),\nas OpenFOAM's faceAgglomerate does; writes finalAgglom\n(-parallel: "
                             "in every processor directory, as a decomposed run does).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela faceAgglomerate -help)");
            }
        }
        // One process does every processor directory (an MPI launch's other
        // ranks leave it to rank 0).
        if (parallel && launcherRank() != 0) return 0;
        const fs::path top(caseDir);
        std::vector<fs::path> roots;
        if (parallel) {
            for (int q = 0; fs::is_directory(top / ("processor" + std::to_string(q))); ++q)
                roots.push_back(top / ("processor" + std::to_string(q)));
            if (roots.empty()) throw std::runtime_error("-parallel: no processor directories in " + caseDir);
        } else {
            roots.push_back(top);
        }
        const fs::path root = top;
        const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);
        // The dictionary: constant/[<region>/]viewFactorsDict, or -dict (a
        // relative path is taken relative to the region: its first part is
        // the instance, e.g. constant/viewFactorsDict ->
        // constant/<region>/viewFactorsDict).
        fs::path dictFile = root / "constant" / regionDir / "viewFactorsDict";
        if (!dictPath.empty()) {
            const fs::path d(dictPath);
            if (d.is_absolute()) {
                dictFile = d;
            } else {
                auto it = d.begin();
                fs::path rest;
                for (auto jt = std::next(it); jt != d.end(); ++jt) rest /= *jt;
                dictFile = rest.empty() ? root / d : root / *it / regionDir / rest;
            }
            if (fs::is_directory(dictFile)) dictFile /= "viewFactorsDict";
        }
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictFile.string(), po);
        const bool writeAgglom = dict.get<bool>("writeFacesAgglomeration");
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();

        struct PerCase {
            PolyMesh mesh;
            io::MeshExtras extras;
            std::vector<std::vector<label>> finalAgglom;
            label nCoarse = 0;
        };
        std::vector<PerCase> cases(roots.size());
        std::vector<std::vector<PPoint>> casePts(roots.size());
        for (std::size_t k = 0; k < roots.size(); ++k) {
            const fs::path meshDir = roots[k] / "constant" / regionDir / "polyMesh";
            cases[k].mesh = io::readPolyMesh(meshDir.string(), &cases[k].extras, false);
            casePts[k] = readMeshPointsDouble(meshDir.string());
            cases[k].finalAgglom.assign(cases[k].mesh.patches.size(), {});
        }
        {
            const PolyMesh& mesh0 = cases[0].mesh;
            const io::MeshExtras& extras0 = cases[0].extras;
            const std::size_t nPatches = mesh0.patches.size();
            for (const io::Entry* e : dict.entries()) {
                for (std::size_t p = 0; p < nPatches; ++p) {
                    const Patch& pp0 = mesh0.patches[p];
                    bool hit = e->matches(pp0.name);
                    if (!hit)
                        for (const std::string& g : extras0.patches[p].groups) hit = hit || e->matches(g);
                    if (!hit || isCoupledPatchType(extras0.patches[p].type)) continue;
                    std::cout << "\nAgglomerating patch : " << pp0.name << "\n";
                    const io::Dictionary* sub = dict.findDict(pp0.name);
                    if (!sub) throw std::runtime_error("viewFactorsDict: no sub-dictionary for patch " + pp0.name);
                    const label nCoarsest = sub->get<label>("nFacesInCoarsestLevel");
                    // Every processor's part of the patch, in its local point
                    // numbering.
                    std::vector<std::vector<PPoint>> lps(cases.size());
                    std::vector<PatchAgglomerator> ags;
                    ags.reserve(cases.size());
                    // (the same patch in every processor mesh, by name: the
                    // processor patches at the end differ)
                    std::vector<std::size_t> pk(cases.size(), p);
                    for (std::size_t k = 1; k < cases.size(); ++k) {
                        const auto& pl = cases[k].mesh.patches;
                        std::size_t m = 0;
                        while (m < pl.size() && pl[m].name != pp0.name) ++m;
                        if (m == pl.size())
                            throw std::runtime_error("-parallel: no patch " + pp0.name + " in processor " +
                                                     std::to_string(k));
                        pk[k] = m;
                    }
                    for (std::size_t k = 0; k < cases.size(); ++k) {
                        const PolyMesh& mesh = cases[k].mesh;
                        const Patch& pp = mesh.patches[pk[k]];
                        std::vector<std::vector<label>> faces;
                        for (label f = pp.start; f < pp.start + pp.size; ++f) {
                            const label* v = mesh.face(f);
                            faces.emplace_back(v, v + mesh.faceSize(f));
                        }
                        PrimitivePatch local(faces);
                        lps[k].resize(local.nPoints());
                        for (std::size_t i = 0; i < lps[k].size(); ++i)
                            lps[k][i] = casePts[k][static_cast<std::size_t>(local.meshPoints[i])];
                        ags.emplace_back(local.localFaces, lps[k], sub->getOrDefault<double>("featureAngle", 0.0),
                                         sub->getOrDefault<label>("mergeLevels", 2), pp.name);
                    }
                    // In step: go on while any part is above
                    // nFacesInCoarsestLevel and the total still changes.
                    std::vector<label> nOld(cases.size(), 0);
                    for (;;) {
                        bool levelsLeft = true;
                        for (const PatchAgglomerator& ag : ags)
                            levelsLeft = levelsLeft && ag.nCreatedLevels < PatchAgglomerator::maxLevels;
                        if (!levelsLeft) break;
                        bool anyAbove = false;
                        label total = 0, totalOld = 0;
                        for (std::size_t k = 0; k < ags.size(); ++k) {
                            ags[k].step();
                            anyAbove = anyAbove || ags[k].nCoarse > nCoarsest;
                            total += ags[k].nCoarse;
                            totalOld += nOld[k];
                        }
                        if (!(anyAbove && total != totalOld)) break;
                        for (std::size_t k = 0; k < ags.size(); ++k) nOld[k] = ags[k].nCoarse;
                    }
                    for (std::size_t k = 0; k < cases.size(); ++k) cases[k].finalAgglom[pk[k]] = std::move(ags[k].top);
                }
            }
        }
        for (std::size_t k = 0; k < roots.size(); ++k) {
            PerCase& per = cases[k];
            const PolyMesh& mesh = per.mesh;
            const io::MeshExtras& extras = per.extras;
            const std::size_t nPatches = mesh.patches.size();
            std::vector<std::vector<label>>& finalAgglom = per.finalAgglom;
            // (OpenFOAM's count of coarse faces, for the global numbering of
            // facesAgglomeration: the agglomerated patches only.)
            for (const auto& a : finalAgglom)
                if (!a.empty()) per.nCoarse += *std::max_element(a.begin(), a.end()) + 1;
            for (std::size_t p = 0; p < nPatches; ++p)
                if (finalAgglom[p].empty() || isCoupledPatchType(extras.patches[p].type)) {
                    finalAgglom[p].resize(static_cast<std::size_t>(mesh.patches[p].size));
                    for (std::size_t i = 0; i < finalAgglom[p].size(); ++i) finalAgglom[p][i] = static_cast<label>(i);
                }
        }
        label globalOffset = 0;  // (globalIndex of the processors' coarse faces)
        for (std::size_t k = 0; k < roots.size(); ++k) {
            const fs::path& caseRoot = roots[k];
            const PolyMesh& mesh = cases[k].mesh;
            const io::MeshExtras& extras = cases[k].extras;
            const std::vector<std::vector<label>>& finalAgglom = cases[k].finalAgglom;
            const std::size_t nPatches = mesh.patches.size();
            // finalAgglom: labelListList.
            {
                const std::string loc = regionDir.empty() ? "constant" : (fs::path("constant") / regionDir).string();
                io::WriteOptions o = wo;
                std::string s = io::fileHeader("labelListList", loc, "finalAgglom", o);
                if (o.binary) io::refuse(kTool, "writeFormat binary");
                // (OpenFOAM's list layout: a multi-line inner list between
                // blank lines; a one-entry outer list on one line.)
                if (nPatches == 1) {
                    std::string one;
                    appendInnerList(one, finalAgglom[0], true);
                    one.pop_back();
                    s += "1(" + one + ")";
                } else {
                    s += "\n" + std::to_string(nPatches) + "\n(\n";
                    for (const auto& a : finalAgglom) appendInnerList(s, a, true);
                    s += ")\n";
                }
                s += io::fileFooter();
                io::writeFileContents((caseRoot / "constant" / regionDir / "finalAgglom").string(), s, false);
            }
            if (writeAgglom) {
                io::FieldData f;
                f.name = "facesAgglomeration";
                f.className = "volScalarField";
                f.nComponents = 1;
                f.internalUniform = true;
                f.internal = {0.0};
                label offset = globalOffset;
                for (std::size_t p = 0; p < nPatches; ++p) {
                    io::PatchFieldData pd;
                    pd.name = mesh.patches[p].name;
                    const std::string& t = extras.patches[p].type;
                    if (io::isConstraintPatchType(t)) {
                        pd.type = t;
                        pd.dict.setText("type", t);
                        // (a processor patch writes its values)
                        if (t == "processor") {
                            pd.hasValue = true;
                            pd.valueUniform = false;
                        }
                    } else {
                        pd.type = "calculated";
                        pd.dict.setText("type", "calculated");
                        pd.hasValue = true;
                        pd.valueUniform = false;
                    }
                    if (mesh.patches[p].size > 0) {
                        label mx = 0;
                        for (label a : finalAgglom[p]) {
                            pd.value.push_back(static_cast<double>(a + offset));
                            mx = std::max(mx, a);
                        }
                        offset += mx + 1;
                    }
                    if (!pd.hasValue) pd.value.clear();
                    f.patches.push_back(std::move(pd));
                }
                if (k == 0) std::cout << "\nWriting facesAgglomeration\n";
                const std::string tname = io::timeName(control.startTime, control);
                fs::create_directories(caseRoot / tname / regionDir);
                io::writeField((caseRoot / tname / regionDir / "facesAgglomeration").string(), f,
                               regionDir.empty() ? tname : (fs::path(tname) / regionDir).string(), wo);
            }
            globalOffset += cases[k].nCoarse;
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela faceAgglomerate):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
