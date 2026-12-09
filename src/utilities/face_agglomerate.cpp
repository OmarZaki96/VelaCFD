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

#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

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

// pairPatchAgglomeration on one patch: faces in labels of `pts`.
std::vector<label> agglomeratePatch(const std::vector<std::vector<label>>& faces0, const std::vector<PPoint>& pts,
                                    label nCoarsest, double featureAngle, label mergeLevels,
                                    const std::string& patchName) {
    const label maxLevels = 50;
    std::vector<label> top(faces0.size());
    for (std::size_t i = 0; i < top.size(); ++i) top[i] = static_cast<label>(i);
    std::map<Key, double> weight;
    auto at = [&](const Key& k) -> double& {
        auto it = weight.find(k);
        if (it == weight.end())
            throw std::runtime_error("patch " + patchName + ": no weight between faces " + std::to_string(k.first) +
                                     " and " + std::to_string(k.second) + " (OpenFOAM fails here too)");
        return it->second;
    };
    // Level 0 weights.
    std::vector<std::vector<label>> faces = faces0;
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
    label nPairLevels = 0, nCreatedLevels = 1, nCoarse = 0, nCoarseOld = 0;
    (void)mergeLevels;  // levels are only combined internally; the result is the same
    while (nCreatedLevels < maxLevels) {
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
        if (!(nCoarse > nCoarsest && nCoarse != nCoarseOld)) break;
        nCoarseOld = nCoarse;
    }
    return top;
}

std::vector<PPoint> readPointsDouble(const fs::path& dir) {
    std::string resolved;
    io::Lexer lx(io::readFileContents((dir / "points").string(), &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    const std::vector<double> xyz = lx.readScalarList(3);
    std::vector<PPoint> pts(xyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    return pts;
}

bool isCoupled(const std::string& t) {
    return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic" || t == "cyclicAMI" ||
           t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processor" || t == "processorCyclic";
}

}  // namespace

int runFaceAgglomerate(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, dictPath;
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
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela faceAgglomerate [-case <dir>] [-region <name>] [-dict <file>]\n"
                             "Agglomerate boundary faces for view-factor radiation (constant/[<region>/]"
                             "viewFactorsDict),\nas OpenFOAM's faceAgglomerate does; writes finalAgglom.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela faceAgglomerate -help)");
            }
        }
        const fs::path root(caseDir);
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

        const fs::path meshDir = root / "constant" / regionDir / "polyMesh";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
        const std::vector<PPoint> pts = readPointsDouble(meshDir);
        const std::size_t nPatches = mesh.patches.size();
        std::vector<std::vector<label>> finalAgglom(nPatches);
        for (const io::Entry* e : dict.entries()) {
            for (std::size_t p = 0; p < nPatches; ++p) {
                const Patch& pp = mesh.patches[p];
                bool hit = e->matches(pp.name);
                if (!hit)
                    for (const std::string& g : extras.patches[p].groups) hit = hit || e->matches(g);
                if (!hit || isCoupled(extras.patches[p].type)) continue;
                std::cout << "\nAgglomerating patch : " << pp.name << "\n";
                const io::Dictionary* sub = dict.findDict(pp.name);
                if (!sub) throw std::runtime_error("viewFactorsDict: no sub-dictionary for patch " + pp.name);
                // The patch's faces in its local point numbering, with the
                // local points.
                std::vector<std::vector<label>> faces;
                for (label f = pp.start; f < pp.start + pp.size; ++f) {
                    const label* v = mesh.face(f);
                    faces.emplace_back(v, v + mesh.faceSize(f));
                }
                PrimitivePatch local(faces);
                std::vector<PPoint> lp(local.nPoints());
                for (std::size_t i = 0; i < lp.size(); ++i) lp[i] = pts[static_cast<std::size_t>(local.meshPoints[i])];
                finalAgglom[p] = agglomeratePatch(local.localFaces, lp, sub->get<label>("nFacesInCoarsestLevel"),
                                                  sub->getOrDefault<double>("featureAngle", 0.0),
                                                  sub->getOrDefault<label>("mergeLevels", 2), pp.name);
            }
        }
        for (std::size_t p = 0; p < nPatches; ++p)
            if (finalAgglom[p].empty() || isCoupled(extras.patches[p].type)) {
                finalAgglom[p].resize(static_cast<std::size_t>(mesh.patches[p].size));
                for (std::size_t i = 0; i < finalAgglom[p].size(); ++i) finalAgglom[p][i] = static_cast<label>(i);
            }
        // finalAgglom: labelListList.
        {
            const std::string loc = (fs::path("constant") / regionDir).string();
            io::WriteOptions o = wo;
            std::string s = io::fileHeader("labelListList", loc, "finalAgglom", o);
            if (o.binary) io::refuse(kTool, "writeFormat binary");
            s += "\n" + std::to_string(nPatches) + "\n(\n";
            for (const auto& a : finalAgglom) {
                // OpenFOAM's List output: "N{x}" when all of more than one
                // entry are equal, "N(a b ..)" up to 10 entries, else one per line.
                const bool uniform =
                    a.size() > 1 && std::all_of(a.begin(), a.end(), [&](label v) { return v == a[0]; });
                if (uniform) {
                    s += std::to_string(a.size()) + "{" + std::to_string(a[0]) + "}\n";
                } else if (a.size() <= 10) {
                    s += std::to_string(a.size()) + "(";
                    for (std::size_t i = 0; i < a.size(); ++i) s += (i ? " " : "") + std::to_string(a[i]);
                    s += ")\n";
                } else {
                    std::string one;
                    io::appendLabelList(one, a.data(), a.size(), o);
                    s += one;
                }
            }
            s += ")\n";
            s += io::fileFooter();
            io::writeFileContents((root / "constant" / regionDir / "finalAgglom").string(), s, false);
        }
        if (writeAgglom) {
            io::FieldData f;
            f.name = "facesAgglomeration";
            f.className = "volScalarField";
            f.nComponents = 1;
            f.internalUniform = true;
            f.internal = {0.0};
            label offset = 0;
            for (std::size_t p = 0; p < nPatches; ++p) {
                io::PatchFieldData pd;
                pd.name = mesh.patches[p].name;
                const std::string& t = extras.patches[p].type;
                if (io::isConstraintPatchType(t)) {
                    pd.type = t;
                    pd.dict.setText("type", t);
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
            std::cout << "\nWriting facesAgglomeration\n";
            const std::string tname = io::timeName(control.startTime, control);
            fs::create_directories(root / tname / regionDir);
            io::writeField((root / tname / regionDir / "facesAgglomeration").string(), f,
                           (fs::path(tname) / regionDir).string(), wo);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela faceAgglomerate):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
