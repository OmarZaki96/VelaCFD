// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela makeFaMesh` and `vela checkFaMesh`: OpenFOAM v1912's finite-area
// mesh generator and checker.
//
// makeFaMesh reads constant/faMesh/faMeshDefinition (polyMeshPatches and a
// boundary dictionary of patches, each with a type and the owner and
// neighbour polyMesh patches of its edges), takes the faces of the listed
// polyMesh patches (in patch order) as the area mesh, and gives each
// boundary edge of the area mesh to the first faPatch whose
// (ownerPolyPatch, neighbourPolyPatch) pair, in either order, is the pair of
// polyMesh patches of the boundary faces on that edge. Unmatched edges go to
// a patch "undefined" of type patch; patches with no edges are left out.
// Writes constant/faMesh/faceLabels and faBoundary.
//
// OpenFOAM v2412 layout: system/finite-area/faMeshDefinition (no
// constant/faMesh/faMeshDefinition), written to
// constant/finite-area/faMesh; ownerPolyPatch is optional there (an edge
// matches on its neighbour polyMesh patch, the one that is not an area-mesh
// patch).
#include "vela/utilities/fa_mesh_tools.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <stdexcept>

#include "primitive_patch.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/decompose_par.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

struct FaPatchDef {
    std::string name, type;
    label own = -1, ngb = -1;
    std::vector<label> edgeLabels;
};

label findPolyPatch(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<label>(i);
    return -1;
}

std::string fmt(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

std::string fmtVec(const fa::P3& v, int precision) {
    return "(" + fmt(v[0], precision) + " " + fmt(v[1], precision) + " " + fmt(v[2], precision) + ")";
}

bool parseCaseArgs(const std::vector<std::string>& argv, const char* tool, std::string& caseDir,
                   std::string* emptyPatch) {
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        if (s == "-case" && i + 1 < argv.size()) {
            caseDir = argv[++i];
        } else if (emptyPatch && s == "-addEmptyPatch" && i + 1 < argv.size()) {
            *emptyPatch = argv[++i];
        } else if (s == "-help" || s == "--help") {
            std::cout << "Usage: vela " << tool << " [-case dir]" << (emptyPatch ? " [-addEmptyPatch name]" : "")
                      << "\n";
            return false;
        } else {
            io::refuse(tool, "option " + s);
        }
    }
    return true;
}

// OpenFOAM v2412's makeFaMesh (faMesh::createPatchList): the definition
// from system/finite-area/faMeshDefinition (or system/faMeshDefinition when
// system/faMesh/faMeshDefinition exists, or -dict); each boundary edge of the
// area mesh connects the poly patch of its area face (owner) with that of
// the other boundary face on the edge (neighbour) and goes to the first
// definition matching both, else the first matching the neighbour, else the
// default patch. Every defined patch is written (also without edges), then
// the -empty-patch / emptyPatch placeholder, then the default patch when
// used. Written to constant/finite-area/faMesh with v2412's log.
// v2412+ makeFaMesh. A named `area` (v2606 -allAreas / -area-region): the
// definition from -dict, else system/finite-area/<area>/faMeshDefinition,
// else system/finite-area/faMeshDefinition.<area>; written to
// constant/finite-area/<area>/faMesh. `header`: the time/mesh lines.
// `parallel`: -parallel over the existing processor meshes (the serial area
// mesh written in ASCII as faMeshReconstructor writes it, then decomposed
// with the start time's area fields).
int makeFaMesh2412(const std::string& caseDir, const std::string& dictArg, const std::string& emptyArg,
                   const std::string& area = "", bool header = true, bool parallel = false) {
    // v2606 (findMeshDefinitionDict, makeFaMesh.C): the canonical location
    // first, other log lines.
    const bool v2606 = io::esiVersion() >= 2606;
    const std::string polyDir = io::polyMeshDir(caseDir);
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(polyDir, &extras, false);
    const io::ControlDict control = io::readControlDict(caseDir);
    const std::string timeName = io::timeName(control.startTime, control.timeFormat, control.timePrecision);
    fs::path dictRel;
    if (!dictArg.empty()) {
        dictRel = dictArg;
        if (fs::is_directory(fs::path(caseDir) / dictRel)) dictRel /= "faMeshDefinition";
    } else if (!area.empty()) {
        dictRel = fs::path("system") / "finite-area" / area / "faMeshDefinition";
        if (!fs::exists(fs::path(caseDir) / dictRel))
            dictRel = fs::path("system") / "finite-area" / ("faMeshDefinition." + area);
    } else if (v2606) {
        dictRel = fs::path("system") / "finite-area" / "faMeshDefinition";
        if (!fs::exists(fs::path(caseDir) / dictRel) && fs::exists(fs::path(caseDir) / "system" / "faMeshDefinition"))
            dictRel = fs::path("system") / "faMeshDefinition";
    } else if (fs::exists(fs::path(caseDir) / "system" / "faMesh" / "faMeshDefinition")) {
        dictRel = fs::path("system") / "faMeshDefinition";
    } else {
        dictRel = fs::path("system") / "finite-area" / "faMeshDefinition";
    }
    const fs::path dictPath = dictRel.is_absolute() ? dictRel : fs::path(caseDir) / dictRel;
    if (!fs::exists(dictPath)) throw std::runtime_error("cannot find file " + dictPath.string());
    const std::string tag = area.empty() ? std::string() : " [" + area + "]";
    if (header) std::cout << "Create time\n\nCreate polyMesh for time = " << timeName << "\n\n";
    if (!area.empty())
        std::cout << "----------------\nUsing area-mesh definition" << tag << "\n    \"" << dictRel.generic_string()
                  << "\"\n";
    else if (v2606)
        std::cout << "----------------\nUsing area-mesh definition\n    \"" << dictRel.generic_string() << "\"\n\n";
    else
        std::cout << "Creating faMesh from definition: \"" << dictRel.generic_string() << "\"\n";
    const io::Dictionary def = io::readDictionary(dictPath.string());

    // polyMeshPatches (wordRes): names, or regular expressions, of patches
    // or of patch groups (polyBoundaryMesh::indices with groups).
    std::vector<label> patchIDs;
    for (const std::string& n : def.get<std::vector<std::string>>("polyMeshPatches")) {
        const bool rx = n.find_first_of("*[]()|+?^$\\") != std::string::npos;
        const auto matches = [&](const std::string& name) {
            return rx ? std::regex_match(name, std::regex(n)) : name == n;
        };
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            bool hit = matches(mesh.patches[i].name);
            if (!hit && i < extras.patches.size())
                for (const std::string& g : extras.patches[i].groups) hit = hit || matches(g);
            if (hit) patchIDs.push_back(static_cast<label>(i));
        }
    }
    std::sort(patchIDs.begin(), patchIDs.end());
    patchIDs.erase(std::unique(patchIDs.begin(), patchIDs.end()), patchIDs.end());
    std::vector<label> faceLabels;
    std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (label id : patchIDs) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(id)];
        for (label i = 0; i < p.size; ++i) {
            faceLabels.push_back(p.start + i);
            facePatch[static_cast<std::size_t>(p.start + i)] = id;
        }
    }

    std::vector<FaPatchDef> defs;
    const io::Dictionary& bnd = def.subDict("boundary");
    for (const std::string& name : bnd.keys()) {
        if (!bnd.isDict(name)) continue;
        const io::Dictionary& d = bnd.subDict(name);
        FaPatchDef p;
        p.name = name;
        p.type = d.get<std::string>("type");
        if (d.found("ownerPolyPatch")) {
            const auto own = d.get<std::string>("ownerPolyPatch");
            p.own = findPolyPatch(mesh, own);
            if (p.own < 0) throw std::runtime_error("ownerPolyPatch " + own + " not found");
        }
        const auto ngb = d.get<std::string>("neighbourPolyPatch");
        p.ngb = findPolyPatch(mesh, ngb);
        if (p.ngb < 0) throw std::runtime_error("neighbourPolyPatch " + ngb + " not found");
        static const char* known[] = {"patch", "empty", "symmetry", "wedge", "cyclic", "processor"};
        if (std::find_if(std::begin(known), std::end(known), [&](const char* k) { return p.type == k; }) ==
            std::end(known))
            throw std::runtime_error("Unknown faPatch type " + p.type);
        defs.push_back(std::move(p));
    }
    std::string emptyName = emptyArg.empty() && def.found("emptyPatch") ? def.get<std::string>("emptyPatch") : emptyArg;
    if (!emptyName.empty()) defs.push_back({emptyName, "empty", -1, -1, {}});
    FaPatchDef undef{"undefined", "patch", -1, -1, {}};
    bool undefNamed = false;
    if (const io::Dictionary* dp = def.findDict("defaultPatch")) {
        if (dp->found("name")) {
            undef.name = dp->get<std::string>("name");
            undefNamed = true;
        }
        if (dp->found("type")) undef.type = dp->get<std::string>("type");
    }

    if (!area.empty())
        std::cout << "Create area-mesh" << tag << " with polyMesh at time = " << timeName << "\n";
    else
        std::cout << (v2606 ? "Create area-mesh with polyMesh at time = " : "Create areaMesh for polyMesh at time = ")
                  << timeName << "\n";
    std::vector<std::vector<label>> faces;
    for (label f : faceLabels) faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    const PrimitivePatch pp(faces);
    // The boundary faces on each mesh edge of the area mesh's boundary.
    auto key = [](label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); };
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
    for (label e = pp.nInternalEdges; e < static_cast<label>(pp.edges.size()); ++e) {
        const auto& ed = pp.edges[static_cast<std::size_t>(e)];
        edgeFaces[key(pp.meshPoints[static_cast<std::size_t>(ed[0])], pp.meshPoints[static_cast<std::size_t>(ed[1])])];
    }
    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label i = 0; i < n; ++i) {
            auto it = edgeFaces.find(key(v[i], v[(i + 1) % n]));
            if (it != edgeFaces.end()) it->second.push_back(f);
        }
    }
    std::vector<label> undefEdges;
    for (label e = pp.nInternalEdges; e < static_cast<label>(pp.edges.size()); ++e) {
        const auto& ed = pp.edges[static_cast<std::size_t>(e)];
        const auto& fs2 = edgeFaces[key(pp.meshPoints[static_cast<std::size_t>(ed[0])],
                                        pp.meshPoints[static_cast<std::size_t>(ed[1])])];
        const label areaFace = faceLabels[static_cast<std::size_t>(pp.edgeFaces[static_cast<std::size_t>(e)][0])];
        std::vector<label> others;
        for (label f : fs2)
            if (f != areaFace) others.push_back(f);
        if (others.size() != 1 || facePatch[static_cast<std::size_t>(others[0])] >= 0)
            io::refuse("makeFaMesh",
                       "an area-mesh boundary edge without exactly one other boundary face "
                       "(non-manifold patch geometry)");
        const label first = facePatch[static_cast<std::size_t>(areaFace)];
        const label second = mesh.whichPatch(others[0]);
        label best = -1;
        for (std::size_t d = 0; d < defs.size(); ++d) {
            const int match =
                (first >= 0 && first == defs[d].own ? 1 : 0) | (second >= 0 && second == defs[d].ngb ? 2 : 0);
            if (match == 3) {
                best = static_cast<label>(d);
                break;
            }
            if (match == 2 && best < 0) best = static_cast<label>(d);
        }
        if (best < 0)
            undefEdges.push_back(e);
        else
            defs[static_cast<std::size_t>(best)].edgeLabels.push_back(e);
    }
    std::vector<fa::FaPatch> out;
    for (const FaPatchDef& d : defs) {
        if (!d.edgeLabels.empty() && (d.type == "processor" || d.type == "cyclic" || d.type == "wedge"))
            io::refuse("makeFaMesh", "faPatch type " + d.type + " (patch " + d.name + ")");
        out.push_back({d.name, d.type, d.edgeLabels, d.ngb, 0});
    }
    if (!undefEdges.empty()) {
        // (Unnamed, v2412 also reports the first edges and writes them as VTK.)
        if (!undefNamed)
            io::refuse("makeFaMesh",
                       "boundary edges matching no faMeshDefinition patch without a "
                       "defaultPatch name");
        std::cout << "\nHad " << undefEdges.size() << "/"
                  << (pp.edges.size() - static_cast<std::size_t>(pp.nInternalEdges))
                  << " undefined edge connections, added to defaultPatch: " << undef.name
                  << "\n\n==> Could indicate a non-manifold patch geometry\n\n";
        out.push_back({undef.name, undef.type, undefEdges, -1, 0});
    }

    // faMeshTools::printMeshChecks.
    const auto all = readMeshPointsDouble(polyDir);
    const std::vector<fa::P3> pts(all.begin(), all.end());
    std::vector<fa::FaPatch> geoPatches = out;
    const fa::FaMesh am(pts, faces, faceLabels, geoPatches, true);
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const fa::P3& q : am.points)
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], q[static_cast<std::size_t>(d)]);
            hi[d] = std::max(hi[d], q[static_cast<std::size_t>(d)]);
        }
    // -parallel: the serial mesh (master, ASCII), then the processor area
    // meshes, whose sizes printMeshChecks sums.
    AreaMeshParallelStats par;
    if (parallel) {
        io::WriteOptions ascii = control.writeOptions();
        ascii.binary = false;
        fa::writeFaMeshFiles((fs::path(caseDir) / "constant" / "finite-area" / "faMesh").string(), faceLabels, out,
                             "constant/finite-area/faMesh", true, ascii);
        par = decomposeAreaMeshParallel2412(caseDir, timeName, control.writeOptions());
    }
    // (Info at the case's writePrecision, which Time sets.)
    const int prec = control.writePrecision > 0 ? control.writePrecision : 6;
    std::cout << "----------------\nMesh Information\n----------------\n"
              << "  boundingBox: (" << fmt(lo[0], prec) << " " << fmt(lo[1], prec) << " " << fmt(lo[2], prec) << ") ("
              << fmt(hi[0], prec) << " " << fmt(hi[1], prec) << " " << fmt(hi[2], prec) << ")\n"
              << "  Number of faces: " << (parallel ? par.nFaces : am.nFaces()) << "\n"
              << "  Number of points: " << (parallel ? par.nPoints : am.nPoints()) << "\n"
              << "  Number of edges: " << (parallel ? par.nEdges : am.nEdges()) << "\n"
              << "  Number of internal edges: " << (parallel ? par.nInternalEdges : am.nInternalEdges()) << "\n"
              << "  Number of boundary edges: " << (parallel ? par.nBoundaryEdges : am.nBoundaryEdges()) << "\n";
    if (parallel) std::cout << "  Number of processor edges: " << par.nProcessorEdges << "\n";
    std::cout << "----------------\nPatches\n----------------\n";
    for (std::size_t i = 0; i < out.size(); ++i)
        std::cout << "  patch " << i << " (size: " << out[i].edgeLabels.size() << ") name: " << out[i].name << "\n";
    // (faMesh::whichPolyPatches: the patches of the area faces.)
    std::string used;
    for (label id : patchIDs)
        if (mesh.patches[static_cast<std::size_t>(id)].size > 0) used += (used.empty() ? "" : " ") + std::to_string(id);
    std::cout << "----------------\nUsed polyPatches: (" << used << ")\n\n";
    auto minMax = [](const std::vector<double>& v, std::size_t b, std::size_t e, double& mn, double& mx) {
        for (std::size_t i = b; i < e; ++i) {
            mn = std::min(mn, v[i]);
            mx = std::max(mx, v[i]);
        }
    };
    double sMin = 1e300, sMax = -1e300, eMin = 1e300, eMax = -1e300;
    minMax(am.S, 0, am.S.size(), sMin, sMax);
    minMax(am.magLe, 0, static_cast<std::size_t>(am.nInternalEdges()), eMin, eMax);
    std::cout << "Face area:\n    min = " << fmt(sMin, prec) << " max = " << fmt(sMax, prec) << "\n"
              << "Edge length (internal):\n    min = " << fmt(eMin, prec) << " max = " << fmt(eMax, prec) << "\n";
    for (const fa::FaPatch& p : am.patches) {
        if (p.type == "empty") continue;  // (an empty patch field holds no values)
        minMax(am.magLe, static_cast<std::size_t>(p.start), static_cast<std::size_t>(p.start + p.size()), eMin, eMax);
    }
    std::cout << "Edge length:\n    min = " << fmt(eMin, prec) << " max = " << fmt(eMax, prec) << "\n";
    const std::string sub = area.empty() ? std::string("faMesh") : area + "/faMesh";
    std::cout << "\nWrite finite area mesh" << (!area.empty() ? tag : v2606 ? std::string() : std::string("."))
              << "\n\n";
    if (!parallel) {
        fa::writeFaMeshFiles((fs::path(caseDir) / "constant" / "finite-area" / sub).string(), faceLabels, out,
                             "constant/finite-area/" + sub, true, control.writeOptions());
    } else {
        // (decomposeFaFields.H)
        std::cout << "Wrote proc-addressing and serial mesh\n\n";
        if (par.nFields > 0) {
            std::cout << "Decomposing " << par.nFields << " area fields\n";
            for (const auto& [type, names] : par.fields) {
                std::cout << "  " << type << "s: (";
                for (std::size_t i = 0; i < names.size(); ++i) std::cout << (i ? " " : "") << names[i];
                std::cout << ")\n";
            }
            std::cout << "\n";
        }
    }
    return 0;
}

}  // namespace

namespace {

int makeFaMeshWork(const std::vector<std::string>& argv) {
    std::string caseDir = ".", emptyPatch;
    try {
        if (io::esiVersion() >= 2412) {
            // v2412: -dict, -empty-patch; v2606 also -allAreas
            // (-all-area-regions) and -area-region(s) name(s).
            std::string dict;
            bool parallel = false;
            std::string decompDict;
            bool allAreas = false;
            std::vector<std::string> areas;
            for (std::size_t i = 0; i < argv.size(); ++i) {
                const std::string& s = argv[i];
                if (s == "-case" && i + 1 < argv.size())
                    caseDir = argv[++i];
                else if (s == "-parallel")
                    parallel = true;
                else if (s == "-decomposeParDict" && i + 1 < argv.size())
                    decompDict = argv[++i];  // (the processor directories are already there)
                else if (s == "-dict" && i + 1 < argv.size())
                    dict = argv[++i];
                else if (s == "-empty-patch" && i + 1 < argv.size())
                    emptyPatch = argv[++i];
                else if (io::esiVersion() >= 2606 && (s == "-allAreas" || s == "-all-area-regions"))
                    allAreas = true;
                else if (io::esiVersion() >= 2606 && (s == "-area-region" || s == "-area-regions") &&
                         i + 1 < argv.size())
                    areas.push_back(argv[++i]);
                else if (s == "-help" || s == "--help") {
                    std::cout << "Usage: vela makeFaMesh [-case dir] [-dict file] [-empty-patch name] [-parallel]"
                              << (io::esiVersion() >= 2606 ? " [-allAreas] [-area-region name]" : "") << "\n";
                    return 0;
                } else
                    io::refuse("makeFaMesh", "option " + s);
            }
            if (!decompDict.empty() && !parallel) io::refuse("makeFaMesh", "-decomposeParDict without -parallel");
            if (allAreas) {
                // constant/finite-area/regionProperties: regions (shell (a b) ...).
                areas.clear();
                const fs::path rp = fs::path(caseDir) / "constant" / "finite-area" / "regionProperties";
                if (fs::exists(rp)) {
                    const io::Dictionary d = io::readDictionary(rp.string());
                    const io::Entry* e = d.findEntry("regions");
                    if (e) {
                        // A list of group (names) pairs: ( shell (a b) ... ).
                        const io::TokenList& toks = e->stream();
                        bool inner = false;
                        int depth = 0;
                        for (const auto& t : toks) {
                            if (t.isPunct('(')) {
                                ++depth;
                                inner = depth == 2;
                            } else if (t.isPunct(')')) {
                                --depth;
                                inner = false;
                            } else if (inner && t.type == io::Token::Type::Word) {
                                if (std::find(areas.begin(), areas.end(), t.text) == areas.end())
                                    areas.push_back(t.text);
                            }
                        }
                    }
                }
                if (areas.empty()) areas.push_back("region0");
            }
            std::vector<std::string> named;
            for (const std::string& a : areas)
                if (a != "region0") named.push_back(a);
            if (named.empty() || named.size() != areas.size()) {
                if (!named.empty()) io::refuse("makeFaMesh", "the default area mesh together with named ones");
                const int rc = makeFaMesh2412(caseDir, dict, emptyPatch, "", true, parallel);
                std::cout << "\nEnd\n\n";
                return rc;
            }
            if (parallel) io::refuse("makeFaMesh", "-parallel with named area meshes");
            if (!dict.empty() && named.size() > 1) io::refuse("makeFaMesh", "-dict with several area meshes");
            {
                const io::ControlDict control = io::readControlDict(caseDir);
                std::cout << "Create time\n\nCreate polyMesh for time = "
                          << io::timeName(control.startTime, control.timeFormat, control.timePrecision) << "\n\n";
            }
            std::string list;
            for (const std::string& a : named) list += (list.empty() ? "" : " ") + a;
            std::cout << (allAreas ? "Using all area-regions: (" : "Using area-regions: (") << list << ")\n";
            for (const std::string& a : named) {
                const int rc = makeFaMesh2412(caseDir, dict, emptyPatch, a, false);
                if (rc) return rc;
            }
            std::cout << "\nEnd\n\n";
            return 0;
        }
        if (!parseCaseArgs(argv, "makeFaMesh", caseDir, &emptyPatch)) return 0;
        const std::string polyDir = io::polyMeshDir(caseDir);
        const PolyMesh mesh = io::readPolyMesh(polyDir, nullptr, false);
        fs::path faDir = fs::path(caseDir) / "constant" / "faMesh";
        fs::path defFile = faDir / "faMeshDefinition";
        const fs::path defV2412 = fs::path(caseDir) / "system" / "finite-area" / "faMeshDefinition";
        const bool v2412 = !fs::exists(defFile) && fs::exists(defV2412);
        if (v2412) {
            defFile = defV2412;
            faDir = fs::path(caseDir) / "constant" / "finite-area" / "faMesh";
        }
        const io::Dictionary def = io::readDictionary(defFile.string());
        const auto polyMeshPatches = def.get<std::vector<std::string>>("polyMeshPatches");
        const io::Dictionary& bnd = def.subDict("boundary");
        std::vector<FaPatchDef> defs;
        for (const std::string& name : bnd.keys()) {
            const io::Dictionary& d = bnd.subDict(name);
            FaPatchDef p;
            p.name = name;
            p.type = d.get<std::string>("type");
            if (!v2412 || d.found("ownerPolyPatch")) {
                const auto own = d.get<std::string>("ownerPolyPatch");
                p.own = findPolyPatch(mesh, own);
                if (p.own < 0) throw std::runtime_error("ownerPolyPatch " + own + " does not exist");
            }
            const auto ngb = d.get<std::string>("neighbourPolyPatch");
            p.ngb = findPolyPatch(mesh, ngb);
            if (p.ngb < 0) throw std::runtime_error("neighbourPolyPatch " + ngb + " does not exist");
            static const char* known[] = {"patch", "empty", "symmetry", "wedge", "cyclic", "processor"};
            if (std::find_if(std::begin(known), std::end(known), [&](const char* k) { return p.type == k; }) ==
                std::end(known))
                throw std::runtime_error("Unknown faPatch type " + p.type);
            defs.push_back(std::move(p));
        }
        std::vector<label> patchIDs;
        for (const std::string& n : polyMeshPatches) {
            const label id = findPolyPatch(mesh, n);
            if (id >= 0) {
                patchIDs.push_back(id);
                continue;
            }
            // v2412 reads polyMeshPatches as wordRes: a quoted entry is a
            // regular expression matched against the whole patch name.
            bool any = false;
            if (v2412) {
                const std::regex re(n);
                for (std::size_t i = 0; i < mesh.patches.size(); ++i)
                    if (std::regex_match(mesh.patches[i].name, re)) {
                        patchIDs.push_back(static_cast<label>(i));
                        any = true;
                    }
            }
            if (!any) throw std::runtime_error("Patch " + n + " does not exist");
        }
        std::sort(patchIDs.begin(), patchIDs.end());
        patchIDs.erase(std::unique(patchIDs.begin(), patchIDs.end()), patchIDs.end());
        std::vector<label> faceLabels;
        for (label id : patchIDs) {
            const Patch& p = mesh.patches[static_cast<std::size_t>(id)];
            for (label i = 0; i < p.size; ++i) faceLabels.push_back(p.start + i);
        }
        std::cout << "Create faMesh ... Done\n";

        std::vector<std::vector<label>> faces;
        for (label f : faceLabels) faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const PrimitivePatch pp(faces);
        // Polymesh patches of the boundary faces on each mesh edge.
        std::map<std::pair<label, label>, std::vector<label>> edgePatches;
        auto key = [](label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); };
        std::map<std::pair<label, label>, int> wanted;
        for (label e = pp.nInternalEdges; e < static_cast<label>(pp.edges.size()); ++e) {
            const auto& ed = pp.edges[static_cast<std::size_t>(e)];
            wanted[key(pp.meshPoints[static_cast<std::size_t>(ed[0])],
                       pp.meshPoints[static_cast<std::size_t>(ed[1])])] = 1;
        }
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
            const label n = mesh.faceSize(f);
            const label* v = mesh.face(f);
            for (label i = 0; i < n; ++i) {
                const auto k = key(v[i], v[(i + 1) % n]);
                if (wanted.count(k)) edgePatches[k].push_back(mesh.whichPatch(f));
            }
        }
        std::vector<label> bndEdgePatch;
        for (label e = pp.nInternalEdges; e < static_cast<label>(pp.edges.size()); ++e) {
            const auto& ed = pp.edges[static_cast<std::size_t>(e)];
            const auto& ids = edgePatches[key(pp.meshPoints[static_cast<std::size_t>(ed[0])],
                                              pp.meshPoints[static_cast<std::size_t>(ed[1])])];
            if (ids.size() > 2)
                io::refuse("makeFaMesh",
                           "an area-mesh boundary edge on more than two boundary faces (OpenFOAM "
                           "overruns its patch-pair list there)");
            const label a = ids.size() > 0 ? ids[0] : -1, b = ids.size() > 1 ? ids[1] : -1;
            label found = -1;
            for (std::size_t p = 0; p < defs.size(); ++p) {
                if (defs[p].own < 0) {
                    // v2412 without ownerPolyPatch: the edge's patch that is
                    // not an area-mesh patch.
                    const bool aArea = std::binary_search(patchIDs.begin(), patchIDs.end(), a);
                    const bool bArea = std::binary_search(patchIDs.begin(), patchIDs.end(), b);
                    const label other = aArea && !bArea ? b : (bArea && !aArea ? a : -1);
                    if (other >= 0 && other == defs[p].ngb) {
                        found = static_cast<label>(p);
                        break;
                    }
                    continue;
                }
                if ((a == defs[p].own && b == defs[p].ngb) || (b == defs[p].own && a == defs[p].ngb)) {
                    found = static_cast<label>(p);
                    break;
                }
            }
            bndEdgePatch.push_back(found);
        }
        std::vector<fa::FaPatch> out;
        std::vector<label> undefined;
        for (std::size_t i = 0; i < bndEdgePatch.size(); ++i) {
            const label e = pp.nInternalEdges + static_cast<label>(i);
            if (bndEdgePatch[i] < 0)
                undefined.push_back(e);
            else
                defs[static_cast<std::size_t>(bndEdgePatch[i])].edgeLabels.push_back(e);
        }
        for (const FaPatchDef& d : defs) {
            if (d.edgeLabels.empty()) continue;
            if (d.type == "processor" || d.type == "cyclic" || d.type == "wedge")
                io::refuse("makeFaMesh", "faPatch type " + d.type + " (patch " + d.name + ")");
            out.push_back({d.name, d.type, d.edgeLabels, d.ngb, 0});
        }
        if (!undefined.empty()) out.push_back({"undefined", "patch", undefined, -1, 0});
        if (!emptyPatch.empty()) out.push_back({emptyPatch, "empty", {}, -1, 0});
        std::cout << "Add faPatches ... Done\n";
        std::cout << "Write finite area mesh ... \n";
        fa::writeFaMeshFiles(faDir.string(), faceLabels, out, "constant/faMesh", false);
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela makeFaMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace

int runMakeFaMesh(const std::vector<std::string>& argv) {
    // -parallel (mpirun -np <n>): the master does the work, the other
    // processes wait for it.
    if (io::esiVersion() >= 2412 && std::find(argv.begin(), argv.end(), "-parallel") != argv.end()) {
        int argc0 = 0;
        char** argv0 = nullptr;
        if (parallel::init(argc0, argv0, true) && parallel::nRanks() > 1) {
            int rc = 0;
            if (parallel::myRank() == 0) rc = parallel::runAlone([&] { return makeFaMeshWork(argv); });
            parallel::barrier();
            return rc;
        }
    }
    return makeFaMeshWork(argv);
}

int runCheckFaMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        if (!parseCaseArgs(argv, "checkFaMesh", caseDir, nullptr)) return 0;
        const io::ControlDict control = io::readControlDict(caseDir);
        const int prec = control.writePrecision;
        const fa::FaMesh m = fa::FaMesh::read(caseDir, true);
        std::cout << "Time = " << io::timeName(control.startTime, control.timeFormat, control.timePrecision) << "\n\n";
        std::cout << "Number of points: " << m.nPoints() << "\n"
                  << "Number of internal edges: " << m.nInternalEdges() << "\n"
                  << "Number of edges: " << m.nEdges() << "\n"
                  << "Number of faces: " << m.nFaces() << "\n\n";
        auto minMax = [](const std::vector<double>& v, std::size_t b, std::size_t e, double& lo, double& hi) {
            lo = 1e300;  // OpenFOAM's min/max of an empty field: +-GREAT
            hi = -1e300;
            for (std::size_t i = b; i < e; ++i) {
                lo = std::min(lo, v[i]);
                hi = std::max(hi, v[i]);
            }
        };
        double sMin, sMax, iMin, iMax, eMin, eMax;
        minMax(m.S, 0, m.S.size(), sMin, sMax);
        minMax(m.magLe, 0, static_cast<std::size_t>(m.nInternalEdges()), iMin, iMax);
        // All edges but those of empty patches (an empty patch field holds
        // no values).
        minMax(m.magLe, 0, static_cast<std::size_t>(m.nInternalEdges()), eMin, eMax);
        for (const fa::FaPatch& p : m.patches) {
            if (p.type == "empty") continue;
            double lo, hi;
            minMax(m.magLe, static_cast<std::size_t>(p.start), static_cast<std::size_t>(p.start + p.size()), lo, hi);
            eMin = std::min(eMin, lo);
            eMax = std::max(eMax, hi);
        }
        fa::P3 nMin{1e300, 1e300, 1e300}, nMax{-1e300, -1e300, -1e300};
        for (const fa::P3& n : m.Nf)
            for (int d = 0; d < 3; ++d) {
                nMin[static_cast<std::size_t>(d)] =
                    std::min(nMin[static_cast<std::size_t>(d)], n[static_cast<std::size_t>(d)]);
                nMax[static_cast<std::size_t>(d)] =
                    std::max(nMax[static_cast<std::size_t>(d)], n[static_cast<std::size_t>(d)]);
            }
        std::cout << "Face area:  min = " << fmt(sMin, prec) << " max = " << fmt(sMax, prec) << "\n"
                  << "Internal edge length: min = min(magLe) [0 1 0 0 0 0 0] " << fmt(iMin, prec) << "\n"
                  << " max = max(magLe) [0 1 0 0 0 0 0] " << fmt(iMax, prec) << "\n"
                  << "Edge length: min = " << fmt(eMin, prec) << "\n"
                  << " max = " << fmt(eMax, prec) << "\n"
                  << "Face area normals:  min = " << fmtVec(nMin, prec) << " max = " << fmtVec(nMax, prec) << "\n\n";
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela checkFaMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
