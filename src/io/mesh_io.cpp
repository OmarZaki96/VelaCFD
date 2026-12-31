// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/mesh_io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <type_traits>

#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace fs = std::filesystem;

namespace vela::io {

namespace {

// Open a polyMesh list file and position the lexer after its header.
Lexer openListFile(const std::string& path, FileHeader& header) {
    std::string resolved;
    std::string text = readFileContents(path, &resolved);
    Lexer lx(std::move(text), resolved);
    if (!readHeader(lx, header)) lx.error("missing FoamFile header");
    return lx;
}

std::vector<label> toLabels(const std::vector<std::int64_t>& v, const Lexer& lx) {
    std::vector<label> out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (v[i] > std::numeric_limits<label>::max() || v[i] < std::numeric_limits<label>::min())
            lx.error("index " + std::to_string(v[i]) + " does not fit in a 32-bit label");
        out[i] = static_cast<label>(v[i]);
    }
    return out;
}

// Parse "N ( name { ... } name { ... } )", the layout of boundary and zone files.
std::vector<std::pair<std::string, Dictionary>> readNamedDictList(Lexer& lx) {
    std::vector<std::pair<std::string, Dictionary>> out;
    Token t;
    if (!lx.next(t)) lx.error("unexpected end of file");
    long long count = -1;
    if (t.isLabel()) {
        count = static_cast<long long>(t.labelValue);
        if (!lx.next(t)) lx.error("unexpected end of file");
    }
    if (!t.isPunct('(')) lx.error("expected '(' to start the list");
    const std::string dir = fs::path(lx.sourceName()).parent_path().string();
    for (;;) {
        if (!lx.next(t)) lx.error("unterminated list");
        if (t.isPunct(')')) break;
        if (!t.isStringOrWord()) lx.error("expected a name, found '" + t.toString() + "'");
        std::string name = t.text;
        Token open;
        if (!lx.next(open) || !open.isPunct('{')) lx.error("expected '{' after '" + name + "'");
        Dictionary d(name);
        d.setSourceName(lx.sourceName());
        parseDictionaryBody(lx, d, ParseOptions{}, dir, '}');
        out.emplace_back(std::move(name), std::move(d));
    }
    if (count >= 0 && static_cast<long long>(out.size()) != count)
        lx.error("list size mismatch: declared " + std::to_string(count) + ", found " + std::to_string(out.size()));
    return out;
}

std::vector<Zone> readZones(const std::string& path, const char* labelsKey) {
    std::vector<Zone> zones;
    if (!fileExists(path)) return zones;
    FileHeader h;
    Lexer lx = openListFile(path, h);
    for (auto& [name, d] : readNamedDictList(lx)) {
        Zone z;
        z.name = name;
        z.type = d.getOrDefault<std::string>("type", "");
        // An empty list is written "0" in binary files.
        auto emptyList = [](const Dictionary& dd, const char* k) {
            const TokenList& ts = dd.lookupStream(k);
            return ts.size() == 1 && ts[0].isLabel() && ts[0].labelValue == 0;
        };
        if (d.found(labelsKey) && !emptyList(d, labelsKey)) {
            std::vector<std::int64_t> raw;
            raw = d.get<std::vector<std::int64_t>>(labelsKey);
            z.labels = toLabels(raw, lx);
        }
        if (d.found("flipMap") && !emptyList(d, "flipMap")) {
            // OpenFOAM 14 writes a List<bool> as words (false/true);
            // earlier versions as 0/1.
            const TokenList& ft = d.lookupStream("flipMap");
            const bool words = std::any_of(ft.begin(), ft.end(), [](const Token& t) { return t.isWord(); });
            if (words) {
                for (const Token& t : ft) {
                    if (t.isWord()) {
                        if (t.text.compare(0, 5, "List<") == 0) continue;
                        bool b = false;
                        if (!parseSwitch(t.text, b))
                            throw std::runtime_error("faceZones: " + name + "/flipMap: expected a bool, found '" +
                                                     t.text + "'");
                        z.flipMap.push_back(b);
                    } else if (t.isLabel() && z.flipMap.empty() && !ft.empty() && &t == &ft[0]) {
                        continue;  // the list size
                    } else if (t.isLabel()) {
                        z.flipMap.push_back(t.labelValue != 0);
                    }
                }
            } else {
                std::vector<std::int64_t> flips = d.get<std::vector<std::int64_t>>("flipMap");
                z.flipMap.assign(flips.begin(), flips.end());
            }
        }
        // OpenFOAM 13 writes no `type`, and no flipMap for a face zone
        // without orientation.
        if (z.type.empty()) {
            const std::string k = labelsKey;
            z.type = k == "cellLabels" ? "cellZone" : k == "faceLabels" ? "faceZone" : "pointZone";
        }
        // (OpenFOAM 13 ignores a `type` entry: a zone given one keeps no
        // orientation without a flipMap either.)
        if (z.type == "faceZone") z.oriented = d.found("flipMap");
        zones.push_back(std::move(z));
    }
    return zones;
}

// setReadSplitAmiFaces.
thread_local bool tlReadSplitAmi = false;

// cyclic / cyclicAMI settings of a boundary-file entry.
void readCoupling(const Dictionary& d, PatchCoupling& c) {
    d.readIfPresent("neighbourPatch", c.neighbourPatch);
    d.readIfPresent("transform", c.transform);
    // OpenFOAM 13: transformType none|rotational|translational (none: the
    // halves coincide, which `unknown` finds from the geometry).
    if (!d.found("transform")) {
        std::string tt;
        if (d.readIfPresent("transformType", tt)) c.transform = tt == "none" ? "unknown" : tt;
    }
    if (d.readIfPresent("separationVector", c.separation)) c.hasSeparation = true;
    if (d.readIfPresent("separation", c.separation)) c.hasSeparation = true;  // OpenFOAM 13
    d.readIfPresent("rotationAxis", c.rotationAxis);
    d.readIfPresent("rotationCentre", c.rotationCentre);
    if (d.readIfPresent("rotationAngle", c.rotationAngle)) c.hasRotationAngle = true;
    d.readIfPresent("lowWeightCorrection", c.lowWeightCorrection);
    d.readIfPresent("fraction", c.fraction);
    d.readIfPresent("requireMatch", c.AMIRequireMatch);
    // v2606 AMI weight cache: Vela computes the AMI at every step instead.
    // v2606 rc2's restored steps are not conservative across the interface
    // (mixerVesselAMI2D: net owner-side flux 2e-6 per step, fields 5e-2 off
    // the uncached run after one revolution), so they are not reproduced.
    if (label n = 0; d.readIfPresent("cacheSize", n) && n > 0)
        notices().approximated(d, "cacheSize",
                               "AMI weight cache not used: Vela computes the AMI at every step, which matches "
                               "OpenFOAM v2606 with cacheSize 0. v2606's cached steps differ after the rotor "
                               "passes an angle already stored");
    d.readIfPresent("nonOverlapPatch", c.nonOverlapPatch);
    c.hasScale = d.found("scale");
    if (c.hasScale) c.scaleOwner = std::make_shared<Dictionary>(d);
    d.readIfPresent("periodicPatch", c.periodicPatch);
    d.readIfPresent("originalPatch", c.originalPatch);
    d.readIfPresent("referPatch", c.referPatch);
    if (label np = -1; d.readIfPresent("neighbProcNo", np)) c.neighbProcNo = static_cast<int>(np);
    d.readIfPresent("matchTolerance", c.matchTolerance);
    d.readIfPresent("AMIMethod", c.amiMethod);
    label v = 0;
    if (d.readIfPresent("nTransforms", v)) c.nTransforms = static_cast<int>(v);
    if (d.readIfPresent("nSectors", v)) c.nSectors = static_cast<int>(v);
    if (d.readIfPresent("maxIter", v)) c.maxIter = static_cast<int>(v);
    // v2412 createAMIFaces (a mesh written by dynamicMotionSolverFvMeshAMI):
    // the split faces are not reconstructed from the file.
    if (d.getOrDefault<bool>("createAMIFaces", false) && tlReadSplitAmi) {
        c.amiSplitRead = true;
        d.readIfPresent("srcSize", c.amiSrcSize);
        d.readIfPresent("tgtSize", c.amiTgtSize);
    } else if (d.getOrDefault<bool>("createAMIFaces", false)) {
        refuse("dynamicMesh", d.path() +
                                  ": a cyclicAMI mesh written with createAMIFaces (a restart of a "
                                  "dynamicMotionSolverFvMeshAMI run) is not supported yet");
    }
}

// mappedPatchBase::readOffsetMode: an explicit offsetMode, else the entry
// that is present (offsets, distance, offset).
void readMapping(const Dictionary& d, label nFaces, PatchMapping& m) {
    // OpenFOAM Foundation (v10+): `neighbourRegion`/`neighbourPatch` and a
    // transformType instead of v1912's sample controls: the neighbour
    // patch's face nearest each face centre, moved by the transform.
    if (!d.found("sampleMode") && (d.found("neighbourPatch") || d.found("neighbourRegion") || d.found("coupleGroup"))) {
        if (!d.found("neighbourPatch"))
            refuse("mappedSampleMode", d.sourceName() + ": " + d.path() +
                                           ": a Foundation mapped patch without neighbourPatch (coupleGroup) is not "
                                           "supported yet");
        m.sampleMode = "nearestPatchFace";
        d.readIfPresent("neighbourRegion", m.sampleRegion);
        m.samplePatch = d.get<std::string>("neighbourPatch");
        m.offsetMode = "uniform";
        const std::string tt = d.getOrDefault<std::string>("transformType", "");
        if (tt.empty()) {
            m.autoTransform = true;
        } else if (tt == "translational") {
            m.offset = -d.get<Vec3>("separation");
        } else if (tt != "none") {
            refuse("mappedSampleMode", d.sourceName() + ": " + d.path() + ": mapped transformType " + tt +
                                           " is not supported yet (none, translational, or none given)");
        }
        // OpenFOAM 13 `method`: none or nearest (the nearest face), or a
        // patchToPatch method; intersection maps by overlap area.
        if (const std::string method = d.getOrDefault<std::string>("method", ""); method == "intersection")
            m.sampleMode = "intersection";
        else if (!method.empty() && method != "nearest")
            refuse("mappedSampleMode", d.sourceName() + ": " + d.path() + ": mapped method " + method +
                                           " is not supported yet (intersection, nearest, or no method)");
        for (const char* k : {"moveUpdate", "matchTolerance", "matchTol", "isExtrudedRegion"}) (void)d.findEntry(k);
        return;
    }
    d.readIfPresent("sampleMode", m.sampleMode);
    if (m.sampleMode == "nearestPatchFaceAMI") {
        d.readIfPresent("AMIMethod", m.amiMethod);
        d.readIfPresent("requireMatch", m.amiRequireMatch);
        d.readIfPresent("lowWeightCorrection", m.amiLowWeightCorrection);
        if (!d.readIfPresent("reverseTarget", m.amiReverse)) d.readIfPresent("flipNormals", m.amiReverse);
        d.readIfPresent("maxDistance2", m.amiMaxDistance2);
        d.readIfPresent("minCosAngle", m.amiMinCosAngle);
    }
    d.readIfPresent("sampleRegion", m.sampleRegion);
    d.readIfPresent("sampleWorld", m.sampleWorld);
    d.readIfPresent("sampleDatabase", m.sampleDatabase);
    d.readIfPresent("samplePatch", m.samplePatch);
    d.readIfPresent("offset", m.offset);
    d.readIfPresent("distance", m.distance);
    // offsets: a plain list, or a field value ("uniform (x y z)",
    // "nonuniform List<vector> N(...)", as decomposePar writes it).
    if (d.found("offsets")) {
        TokenStream ts(d.lookupStream("offsets"), d.sourceName() + ": " + d.path() + "/offsets");
        if (ts.peek().isWord("uniform") || ts.peek().isWord("nonuniform")) {
            bool uniform = true;
            std::vector<double> v;
            readFieldValue(ts, 3, uniform, v);
            ts.expectEnd();
            const std::size_t n = uniform ? static_cast<std::size_t>(nFaces) : v.size() / 3;
            m.offsets.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t k = uniform ? 0 : 3 * i;
                m.offsets[i] =
                    Vec3{static_cast<scalar>(v[k]), static_cast<scalar>(v[k + 1]), static_cast<scalar>(v[k + 2])};
            }
        } else {
            m.offsets = d.get<std::vector<Vec3>>("offsets");
        }
    }
    if (!d.readIfPresent("offsetMode", m.offsetMode)) {
        m.offsetMode = d.found("offsets") ? "nonuniform" : d.found("distance") ? "normal" : "uniform";
    }
}

}  // namespace

std::vector<std::pair<std::string, Dictionary>> readNamedDictListFile(const std::string& path) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    return readNamedDictList(lx);
}

std::vector<label> readSetLabels(const std::string& path) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    if (lx.format().binary) {
        // OpenFOAM writes set labels as text even when the header says
        // binary: try text first (raw label bytes are not valid text).
        Lexer text = lx;
        StreamFormat f = lx.format();
        f.binary = false;
        text.setFormat(f);
        try {
            return toLabels(text.readLabelList(), text);
        } catch (const ParseError&) {
        }
    }
    return toLabels(lx.readLabelList(), lx);
}

bool isConstraintPatchType(const std::string& t) {
    static const char* types[] = {"empty",
                                  "cyclic",
                                  "cyclicAMI",
                                  "cyclicACMI",
                                  "cyclicPeriodicAMI",
                                  "cyclicSlip",
                                  "cyclicRepeatAMI",
                                  "nonuniformTransformCyclic",
                                  "nonConformalCyclic",
                                  "nonConformalError",
                                  "nonConformalProcessorCyclic",
                                  "processor",
                                  "processorCyclic",
                                  "symmetryPlane",
                                  "symmetry",
                                  "wedge",
                                  "overset",
                                  "internal"};
    for (const char* s : types)
        if (t == s) return true;
    return false;
}

std::string polyMeshDir(const std::string& caseDir, const std::string& region) {
    fs::path p = fs::path(caseDir) / "constant";
    if (!region.empty()) p /= region;
    return (p / "polyMesh").string();
}

std::string meshInstanceDir(const std::string& caseDir, const std::string& region, const std::string& startTime) {
    if (!startTime.empty()) {
        char* end = nullptr;
        const double t0 = std::strtod(startTime.c_str(), &end);
        std::error_code ec;
        double best = 0;
        std::string bestDir;
        for (const auto& e : fs::directory_iterator(caseDir, ec)) {
            if (!e.is_directory(ec)) continue;
            const std::string n = e.path().filename().string();
            char* ne = nullptr;
            const double t = std::strtod(n.c_str(), &ne);
            if (n.empty() || ne != n.c_str() + n.size() || t > t0) continue;
            fs::path m = e.path();
            if (!region.empty()) m /= region;
            m /= "polyMesh";
            if (!fs::exists(m / "faces", ec) && !fs::exists(m / "faces.gz", ec)) continue;
            if (bestDir.empty() || t > best) {
                best = t;
                bestDir = m.string();
            }
        }
        (void)end;
        if (!bestDir.empty()) return bestDir;
    }
    return polyMeshDir(caseDir, region);
}

namespace {
thread_local bool tlStaticMeshRead = false;
// Whether the case of polyMesh directory dir moves its mesh (a
// dynamicMeshDict with a mover, or a dynamicFvMesh other than static).
bool nonConformalMeshMoves(const std::string& dir) {
    if (tlStaticMeshRead) return false;
    const fs::path pm(dir);
    std::error_code ec;
    // constant/polyMesh, <time>/polyMesh, or OpenFOAM 13's meshToMesh meshes
    // constant/meshes/<time>/polyMesh (a processor mesh: the case's
    // dynamicMeshDict).
    const fs::path caseDir = pm.parent_path().parent_path();
    std::vector<fs::path> dicts{pm.parent_path() / "dynamicMeshDict", caseDir / "constant" / "dynamicMeshDict"};
    if (caseDir.filename().string().rfind("processor", 0) == 0)
        dicts.push_back(caseDir.parent_path() / "constant" / "dynamicMeshDict");
    if (caseDir.filename() == "meshes") dicts.insert(dicts.begin(), caseDir.parent_path() / "dynamicMeshDict");
    // A processor mesh of a region (processorN/constant/<region>/polyMesh):
    // the case's constant/<region>/dynamicMeshDict.
    {
        fs::path rel, up = pm.parent_path();
        while (!up.empty() && up != up.parent_path() && up.filename().string().rfind("processor", 0) != 0) {
            rel = up.filename() / rel;
            up = up.parent_path();
        }
        if (!up.empty() && up.filename().string().rfind("processor", 0) == 0 && rel.begin() != rel.end() &&
            rel.begin()->string() == "constant")
            dicts.push_back(up.parent_path() / rel / "dynamicMeshDict");
    }
    // A region's meshToMesh meshes: constant/meshes/<time>/<region>/polyMesh
    // move with constant/<region>/dynamicMeshDict.
    if (pm.parent_path().parent_path().parent_path().filename() == "meshes")
        dicts.insert(dicts.begin(), pm.parent_path().parent_path().parent_path().parent_path() /
                                        pm.parent_path().filename() / "dynamicMeshDict");
    for (const fs::path& f : dicts) {
        if (!fs::exists(f, ec)) continue;
        ParseOptions po;
        // $FOAM_CASE in #include paths: the directory holding constant/
        // (constant/dynamicMeshDict, constant/<region>/dynamicMeshDict).
        fs::path c = f.parent_path();
        while (!c.empty() && c.filename() != "constant" && c != c.parent_path()) c = c.parent_path();
        po.caseDir = (c.filename() == "constant" ? c.parent_path() : f.parent_path().parent_path()).string();
        const Dictionary d = readDictionary(f.string(), po);
        if (d.found("mover") || d.found("topoChanger") || d.found("distributor")) return true;
        const std::string t = d.getOrDefault<std::string>("dynamicFvMesh", "staticFvMesh");
        return t != "staticFvMesh";
    }
    return false;
}
}  // namespace

std::string meshInstanceName(const std::string& caseDir, const std::string& meshDir) {
    const fs::path rel = fs::path(meshDir).lexically_relative(fs::path(caseDir));
    return rel.empty() || rel.begin() == rel.end() ? std::string("constant") : rel.begin()->string();
}

namespace {
thread_local bool tlNonConformalAsAMI = true;
}

void setNonConformalAsAMI(bool on) { tlNonConformalAsAMI = on; }
void setReadSplitAmiFaces(bool on) { tlReadSplitAmi = on; }
void setStaticMeshRead(bool on) { tlStaticMeshRead = on; }
bool nonConformalAsAMIEnabled() { return tlNonConformalAsAMI; }

std::vector<PatchInfo> readBoundary(const std::string& dir, std::vector<Patch>* patches) {
    FileHeader h;
    Lexer lx = openListFile((fs::path(dir) / "boundary").string(), h);
    std::vector<PatchInfo> infos;
    if (patches) patches->clear();
    auto entries = readNamedDictList(lx);
    // OpenFOAM 13 non-conformal couples (createNonConformalCouples): the
    // nonConformalCyclic and nonConformalError patches hold no faces in the
    // stored mesh; OpenFOAM cuts the original patches against each other
    // when it stitches the mesh. VelaCFD does the same (vela/mesh/ncc, as
    // the geometry is computed) on static meshes, with or without a
    // transform (rotational or translational), and on moving meshes in the solvers that allow it
    // (incompressibleFluid, fluid, incompressibleVoF: stitched again at
    // every move); elsewhere it couples the original patches as a
    // cyclicAMI pair instead: an approximation of OpenFOAM 13's
    // conservative face intersection.
    std::map<std::string, std::pair<std::string, const Dictionary*>> nonConformal;  // original -> (partner, ncc)
    bool stitchable = true, hasMappedCouple = false;
    for (const auto& [name, d] : entries) {
        if (!tlNonConformalAsAMI) break;
        const std::string t = d.get<std::string>("type");
        if (t == "nonConformalProcessorCyclic" && !decomposedNonConformalStitchAllowed()) stitchable = false;
        if (t == "nonConformalMappedWall") hasMappedCouple = true;
        if (t != "nonConformalCyclic" || d.get<label>("nFaces") != 0) continue;
        const std::string orig = d.get<std::string>("originalPatch");
        const std::string nbr = d.get<std::string>("neighbourPatch");
        for (const auto& [n2, d2] : entries)
            if (n2 == nbr && d2.found("originalPatch")) nonConformal[orig] = {d2.get<std::string>("originalPatch"), &d};
    }
    // Decomposed runs: every process must take the same path (the AMI
    // fallback has collectives), so one processor holding a
    // nonConformalProcessorCyclic patch decides for all of them.
    if (tlNonConformalAsAMI && parallel::active() &&
        fs::path(dir).lexically_normal().string().find("processor" + std::to_string(parallel::myRank())) !=
            std::string::npos)
        stitchable = !parallel::any(!stitchable);
    bool stitchMoving = false;
    // Couples between regions (nonConformalMappedWall) are stitched with
    // the neighbour region's mesh. When any region of the case moves (the
    // multi-region solver allows the moving stitch), every region with such
    // couples is stitched again at each move, its own mesh moving or not.
    const bool mappedMoving = hasMappedCouple && movingRegionCouplesAllowedNow();
    if (hasMappedCouple && !mappedMoving && nonConformalMeshMoves(dir))
        refuse("dynamicMesh",
               (fs::path(dir) / "boundary").string() +
                   ": non-conformal couples between regions (nonConformalMappedWall) on moving meshes are "
                   "not supported yet");
    if (!nonConformal.empty() && stitchable && nonConformalMeshMoves(dir)) {
        stitchMoving = movingNonConformalStitchAllowed();
        stitchable = stitchMoving;
    }
    if (mappedMoving && !stitchable)
        refuse("dynamicMesh", (fs::path(dir) / "boundary").string() +
                                  ": moving non-conformal couples between regions in decomposed cases are not "
                                  "supported yet");
    if (!nonConformal.empty() && !stitchable)
        notices().approximated(
            (fs::path(dir) / "boundary").string(), "nonConformalCyclic",
            "OpenFOAM 13 non-conformal couples on moving meshes (other than in "
            "incompressibleFluid / pimpleFoam, fluid and incompressibleVoF) or across processors run as "
            "cyclicAMI pairs of their "
            "original patches (AMI weights, not "
            "OpenFOAM 13's stitched faces): results differ from OpenFOAM 13");
    if (stitchable) nonConformal.clear();
    for (auto& [name, d] : entries) {
        const std::string type0 = d.get<std::string>("type");
        if ((type0 == "nonConformalCyclic" || type0 == "nonConformalError") && d.get<label>("nFaces") == 0 &&
            !nonConformal.empty()) {
            for (const std::string& k : d.keys()) d.findEntry(k);
            continue;
        }
        PatchInfo info;
        if (const auto it = nonConformal.find(name); it != nonConformal.end()) {
            const Dictionary& ncc = *it->second.second;
            d.setText("type", "cyclicAMI");
            d.setText("neighbourPatch", it->second.first);
            for (const char* k : {"transformType", "matchTolerance", "separationVector", "rotationAxis",
                                  "rotationCentre", "rotationAngle"})
                if (const Entry* e = ncc.findEntry(k); e && e->isStream()) d.set(k, e->stream());
            // OpenFOAM 13 puts the uncovered parts of the original patches in
            // the nonConformalError patches; here faces with little overlap
            // fall back to their own values (AMI lowWeightCorrection).
            if (!d.found("lowWeightCorrection")) d.setText("lowWeightCorrection", "0.2");
            info.nonConformalAsAMI = true;
        }
        info.name = name;
        info.type = d.get<std::string>("type");
        if (d.found("inGroups")) info.groups = d.get<std::vector<std::string>>("inGroups");
        if (isConstraintPatchType(info.type) &&
            std::find(info.groups.begin(), info.groups.end(), info.type) == info.groups.end())
            info.groups.push_back(info.type);
        if (patches) {
            Patch p;
            p.name = name;
            // cyclicSlip differs from cyclic only for point motion (slip
            // of the points); its fields are cyclic (cyclicSlipFvPatch).
            p.type = info.type == "cyclicSlip" ? "cyclic" : info.type;
            p.size = d.get<label>("nFaces");
            p.start = d.get<label>("startFace");
            if (p.type == "cyclic" || info.type == "cyclicAMI" || info.type == "cyclicACMI" ||
                info.type == "cyclicPeriodicAMI" || info.type == "nonConformalCyclic" ||
                info.type == "nonConformalProcessorCyclic")
                readCoupling(d, p.coupling);
            if (p.type == "processor")
                if (label np = -1; d.readIfPresent("neighbProcNo", np)) p.coupling.neighbProcNo = static_cast<int>(np);
            // v2412 cyclicACMI `scale` (kept for fv::AcmiScales).
            if (info.type == "cyclicACMI" && d.found("scale"))
                p.coupling.acmiScale = std::make_shared<const Dictionary>(d);
            if (info.type == "nonConformalCyclic" || info.type == "nonConformalProcessorCyclic")
                p.coupling.stitchMoving = stitchMoving;
            if (info.type == "nonConformalMappedWall") {
                if (p.size != 0)
                    refuse("nonConformalMappedWall", "patch " + name +
                                                         " has faces: only meshes as createNonConformalCouples writes "
                                                         "them (before stitching) are supported");
                p.coupling.originalPatch = d.get<std::string>("originalPatch");
                p.coupling.neighbourPatch = d.get<std::string>("neighbourPatch");
                p.coupling.neighbourRegion = d.get<std::string>("neighbourRegion");
                p.coupling.nonConformalOwner = d.getOrDefault<bool>("owner", false);
                p.coupling.stitchMoving = mappedMoving;
                const std::string tt = d.getOrDefault<std::string>("transformType", "none");
                if (tt != "none")
                    refuse("nonConformalMappedWall", "patch " + name + ": transformType " + tt +
                                                         " between regions is not supported yet (none is)");
                // The coupled temperature conditions sample the neighbour
                // patch face by face (both patches hold the same stitched
                // faces, in the same order).
                p.mapping.sampleMode = "nearestPatchFace";
                p.mapping.sampleRegion = p.coupling.neighbourRegion;
                p.mapping.samplePatch = p.coupling.neighbourPatch;
                p.mapping.offsetMode = "uniform";
            }
            // A moving couple's nonConformalError patches: two faces per
            // face of their original patch (FvMesh).
            if (info.type == "nonConformalError" && (stitchMoving || mappedMoving)) {
                readCoupling(d, p.coupling);
                p.coupling.stitchMoving = true;
            }
            if (info.type == "mappedPatch" || info.type == "mappedWall" || info.type == "mappedFilmWall" ||
                info.type == "mappedFilmSurface" || info.type == "mappedExtrudedWall" || info.type == "mapped")
                readMapping(d, p.size, p.mapping);
            // OpenFOAM 13 mappedInternal: the cells containing the face
            // centres moved by the offset (mappedInternalPatchBase).
            if (info.type == "mappedInternal") {
                // (neighbourRegion: checked where the mapping is set up, which
                // knows the mesh's own region; not the mapped patches'
                // neighbourRegion/neighbourPatch form.)
                Dictionary md = d;
                md.remove("neighbourRegion");
                readMapping(md, p.size, p.mapping);
                d.readIfPresent("neighbourRegion", p.mapping.sampleRegion);
                p.mapping.sampleMode = "nearestCell";
                p.mapping.lowestCell = true;
                // offsetMode direction: face centre + offset.
                if (p.mapping.offsetMode == "direction") p.mapping.offsetMode = "uniform";
                if (p.mapping.offsetMode == "none") {
                    p.mapping.offsetMode = "uniform";
                    p.mapping.offset = Vec3{0, 0, 0};
                }
            }
            patches->push_back(std::move(p));
        }
        info.dict = std::move(d);
        infos.push_back(std::move(info));
    }
    return infos;
}

std::vector<Vec3> readPoints(const std::string& path, bool* binary) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    const std::vector<double> xyz = lx.readScalarList(3);
    const std::size_t n = xyz.size() / 3;
    std::vector<Vec3> points(n);
    for (std::size_t i = 0; i < n; ++i)
        points[i] = Vec3(static_cast<scalar>(xyz[3 * i]), static_cast<scalar>(xyz[3 * i + 1]),
                         static_cast<scalar>(xyz[3 * i + 2]));
    if (binary) *binary = h.stream.binary;
    return points;
}

void readFaces(const std::string& path, std::vector<label>& offsetsOut, std::vector<label>& verticesOut) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    std::vector<std::int64_t> offsets, verts;
    if (h.className == "faceCompactList") {
        offsets = lx.readLabelList();
        verts = lx.readLabelList();
    } else if (h.className == "faceList") {
        lx.readFaceList(offsets, verts);
    } else {
        lx.error("unsupported faces class '" + h.className + "'");
    }
    if (offsets.empty()) offsets.push_back(0);
    if (offsets.back() != static_cast<std::int64_t>(verts.size()))
        lx.error("face offsets do not match the vertex list");
    offsetsOut = toLabels(offsets, lx);
    verticesOut = toLabels(verts, lx);
}

PolyMesh readPolyMesh(const std::string& dir, MeshExtras* extras, bool validate) {
    const fs::path base(dir);
    PolyMesh mesh;

    // points
    {
        bool binary = false;
        mesh.points = readPoints((base / "points").string(), &binary);
        if (extras) extras->binary = binary;
    }

    // faces
    readFaces((base / "faces").string(), mesh.faceOffsets, mesh.faceVertices);

    // owner / neighbour
    {
        FileHeader h;
        Lexer lx = openListFile((base / "owner").string(), h);
        mesh.owner = toLabels(lx.readLabelList(), lx);
    }
    {
        FileHeader h;
        Lexer lx = openListFile((base / "neighbour").string(), h);
        mesh.neighbour = toLabels(lx.readLabelList(), lx);
    }

    // boundary
    std::vector<PatchInfo> infos = readBoundary(dir, &mesh.patches);

    // Old-format neighbour lists have one entry per face with -1 on the
    // boundary; keep only the internal part.
    label nInternal = static_cast<label>(mesh.neighbour.size());
    for (const auto& p : mesh.patches)
        if (p.size > 0) nInternal = std::min(nInternal, p.start);
    if (static_cast<std::size_t>(nInternal) < mesh.neighbour.size()) {
        for (std::size_t f = static_cast<std::size_t>(nInternal); f < mesh.neighbour.size(); ++f)
            if (mesh.neighbour[f] >= 0)
                throw ParseError(dir + "/neighbour: boundary face " + std::to_string(f) + " has a neighbour");
        mesh.neighbour.resize(static_cast<std::size_t>(nInternal));
    }

    label maxCell = -1;
    for (label c : mesh.owner) maxCell = std::max(maxCell, c);
    for (label c : mesh.neighbour) maxCell = std::max(maxCell, c);
    mesh.nCells = maxCell + 1;

    if (mesh.faceOffsets.size() != mesh.owner.size() + 1) {
        throw ParseError(dir + ": faces (" + std::to_string(mesh.faceOffsets.size() - 1) + ") and owner (" +
                         std::to_string(mesh.owner.size()) + ") sizes differ");
    }

    if (extras) {
        extras->patches = std::move(infos);
        extras->cellZones = readZones((base / "cellZones").string(), "cellLabels");
        extras->faceZones = readZones((base / "faceZones").string(), "faceLabels");
        extras->pointZones = readZones((base / "pointZones").string(), "pointLabels");
    }

    if (validate) {
        try {
            mesh.validate();
        } catch (const std::exception& e) {
            throw ParseError(dir + ": invalid mesh: " + e.what());
        }
        try {
            mesh.checkSymmetryPlanes(io::v2412Dialect());
        } catch (const std::exception& e) {
            throw ParseError(dir + ": " + e.what());
        }
    }
    return mesh;
}

// ---- writing ----------------------------------------------------------------------------

// OpenFOAM (v1912, v2412 and 13 alike) starts a list in its long form
// ("N\n(...)", the form of lists over 10 entries and of binary lists) with
// a new line (UList::writeList), one blank line more than the bodies built
// here: insert it when the body from `at` starts that way. A binary list
// ends at its ")".
void foundationListGap(std::string& s, std::size_t at, bool binary) {
    std::size_t i = at;
    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
    if (i > at && i < s.size() && s[i] == '\n') {
        s.insert(at, "\n");
        if (binary && s.size() >= 2 && s.compare(s.size() - 2, 2, ")\n") == 0) s.pop_back();
    }
}

namespace {

// OpenFOAM ends a short ASCII list written on one line ("N(a b ...)",
// "N{v}") at its last bracket.
void foundationInlineLabelEnd(std::string& s, std::size_t at, bool binary) {
    if (binary) return;
    std::size_t i = at;
    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
    if (i > at && i < s.size() && (s[i] == '(' || s[i] == '{') && s.size() >= 2 && s.back() == '\n') s.pop_back();
}

// An ASCII labelIOList as UList::writeList lays it out: two or more equal
// values as "N{v}" (else appendLabelList's forms).
void appendIOLabelList(std::string& s, const std::int32_t* v, std::size_t n, const WriteOptions& opts) {
    bool uniform = !opts.binary && n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform)
        s += std::to_string(n) + "{" + std::to_string(v[0]) + "}\n";
    else
        appendLabelList(s, v, n, opts);
}

}  // namespace

void appendLabelIOList(std::string& s, const std::int32_t* v, std::size_t n, const WriteOptions& opts) {
    const std::size_t at = s.size();
    if (n == 0)
        s += opts.binary ? "\n0\n" : "0()";
    else
        appendIOLabelList(s, v, n, opts);
    foundationListGap(s, at, opts.binary);
    foundationInlineLabelEnd(s, at, opts.binary);
}

namespace {

std::string meshNote(const PolyMesh& m, bool topoChange = false) {
    if (foundationDialect() && !topoChange)
        return "nPoints: " + std::to_string(m.nPoints()) + " nCells: " + std::to_string(m.nCells) +
               " nFaces: " + std::to_string(m.nFaces()) + " nInternalFaces: " + std::to_string(m.nInternalFaces());
    return "nPoints:" + std::to_string(m.nPoints()) + "  nCells:" + std::to_string(m.nCells) +
           "  nFaces:" + std::to_string(m.nFaces()) + "  nInternalFaces:" + std::to_string(m.nInternalFaces());
}

}  // namespace

namespace {
// An empty binary List is written "\n0\n" (no brackets) by every OpenFOAM
// release: applied to a mesh file's text before its footer.
void emptyBinaryListEnd(std::string& s, bool binary) {
    if (!binary) return;
    for (const char* tail : {"\n0\n()\n", "\n0\n()"}) {
        const std::size_t n = std::char_traits<char>::length(tail);
        if (s.size() >= n && s.compare(s.size() - n, n, tail) == 0) {
            s.resize(s.size() - n);
            s += "\n0\n";
            return;
        }
    }
}
}  // namespace

void writePoints(const std::vector<Vec3>& points, const std::string& dir, const std::string& location,
                 const WriteOptions& opts, const std::string& object) {
    std::error_code ec;
    fs::create_directories(fs::path(dir), ec);
    std::vector<double> xyz(points.size() * 3);
    for (std::size_t i = 0; i < points.size(); ++i) {
        xyz[3 * i] = points[i].x;
        xyz[3 * i + 1] = points[i].y;
        xyz[3 * i + 2] = points[i].z;
    }
    // OpenFOAM writes points with at least 10 significant digits (most
    // utilities; see WriteOptions::pointsMinPrecision).
    WriteOptions popts = opts;
    if (popts.precision > 0 && popts.precision < opts.pointsMinPrecision) popts.precision = opts.pointsMinPrecision;
    // OpenFOAM 14 writes mesh points at least at full precision
    // (log10(1/small) = 15); a higher writePrecision is kept.
    if (foundationVersion() >= 14 && opts.pointsFullPrecision14 && popts.precision > 0)
        popts.precision = std::max(popts.precision, 15);
    std::string s = fileHeader("vectorField", location, object, popts);
    const std::size_t at = s.size();
    const std::size_t n = points.size();
    bool uniform = !popts.binary && n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i)
        uniform = points[i].x == points[0].x && points[i].y == points[0].y && points[i].z == points[0].z;
    auto vec = [&](std::size_t i) {
        s += '(';
        for (int k = 0; k < 3; ++k) {
            if (k) s += ' ';
            appendScalar(s, xyz[3 * i + static_cast<std::size_t>(k)], popts.precision);
        }
        s += ')';
    };
    if (uniform || (!popts.binary && n <= 10)) {
        // UList::writeList: "N{(x y z)}" for equal points, a short list on
        // one line, ended at its bracket.
        s += std::to_string(n) + (uniform ? "{" : "(");
        for (std::size_t i = 0; i < (uniform ? 1 : n); ++i) {
            if (i) s += ' ';
            vec(i);
        }
        s += uniform ? "}" : ")";
    } else {
        appendScalarList(s, xyz.data(), n, 3, popts);
    }
    foundationListGap(s, at, popts.binary);
    emptyBinaryListEnd(s, popts.binary);
    s += fileFooter();
    writeFileContents((fs::path(dir) / object).string(), s, opts.compress);
}

// A patch's boundary entry as OpenFOAM's polyPatch::write lays it out:
// The groups of a group list held as one text word ("List<word> 2 ( a b
// )", as utilities set it); empty when it is not one.
static std::vector<std::string> groupsOfWord(const std::string& text) {
    std::vector<std::string> out;
    const auto open = text.find('('), close = text.rfind(')');
    if (text.rfind("List<word>", 0) != 0 || open == std::string::npos || close == std::string::npos || close < open)
        return {};
    std::istringstream is(text.substr(open + 1, close - open - 1));
    for (std::string w; is >> w;) out.push_back(w);
    return out;
}

// type, physicalType, inGroups, nFaces, startFace, then the type's own
// entries. Scalars are written the way an OpenFOAM stream does (6
// significant digits).
Dictionary writtenPatchDict(const Patch& p, const PatchInfo* info, int precision) {
    Dictionary d;
    // OpenFOAM's order: type, physicalType, inGroups, nFaces,
    // startFace, then the patch type's own entries. Scalars are
    // written the way an OpenFOAM stream does (6 significant digits).
    // A cyclicSlip patch is read as cyclic (same fields): written back
    // under its own type.
    const std::string type = info && info->type == "cyclicSlip" && p.type == "cyclic" ? info->type : p.type;
    d.setText("type", type);
    auto copy = [&](const Entry* e) {
        if (e->isDict()) {
            d.set(e->keyword(), e->dict());
            return;
        }
        TokenList toks = e->stream();
        for (Token& t : toks) {
            if (t.type != Token::Type::Scalar) continue;
            std::ostringstream os;
            os.precision(precision);
            os << t.scalarValue;
            t = Token::makeWord(os.str(), t.line);
        }
        d.set(e->keyword(), std::move(toks));
    };
    if (info && info->groupsCleared) {
        // (no physicalType; polyPatch's constructor puts a constraint
        // type in its own group)
        if (isConstraintPatchType(type)) d.setText("inGroups", "List<word> 1(" + type + ")");
    } else if (info) {
        if (const Entry* e = info->dict.findEntry("physicalType")) copy(e);
        const Entry* g = info->dict.findEntry("inGroups");
        // polyPatch (constraint types) and wallPolyPatch add their
        // own type to the groups read.
        std::vector<std::string> groups;
        bool plain = g && g->isStream();
        if (plain)
            for (const Token& t : g->stream()) {
                if (t.isWord() && t.text != "List<word>")
                    groups.push_back(t.text);
                else if (!t.isLabel() && !t.isPunct('(') && !t.isPunct(')'))
                    plain = false;
            }
        // (polyPatch::constraintType: the point patch constraint
        // types; not overset or cyclicPeriodicAMI.)
        static const std::set<std::string> ownGroup = {
            "wall",      "empty",          "symmetry",  "symmetryPlane", "wedge",
            "cyclic",    "cyclicSlip",     "cyclicAMI", "cyclicACMI",    "nonuniformTransformCyclic",
            "processor", "processorCyclic"};
        // (mappedPatch adds its own group, mappedWall "wall" then
        // "mappedPatch", when read: v1912 and v2412 alike.)
        std::vector<std::string> add;
        // (OpenFOAM 14's constraint patches are in no group when a utility
        // makes them, as decomposePar does processor patches and
        // extrudeMesh its empty/wedge sides; read back from a boundary file
        // they get their type's group like any constraint patch.)
        const bool proc14 = foundationVersion() >= 14 && type != "wall" &&
                            (info->constructed ||
                             ((type == "processor" || type == "processorCyclic") && !info->dict.found("nFaces")));
        if (ownGroup.count(type) && !proc14) add.push_back(type);
        // (Every ESI release from v2006 writes them sized, as v2412 does;
        // v1912 keeps the read form.)
        const bool esi24 = !foundationDialect() && esiSince(2006);
        const bool readGroups = !foundationDialect() && !(info && info->constructed);
        if (readGroups && type == "mappedWall") add = {"wall", "mappedPatch"};
        if (readGroups && type == "mappedPatch") add = {"mappedPatch"};
        bool missing = false;
        for (const std::string& a : add)
            missing = missing || std::find(groups.begin(), groups.end(), a) == groups.end();
        // (v2412 writes the groups read back as a sized word list.)
        if ((missing && (!g || plain)) || (plain && esi24)) {
            for (const std::string& a : add)
                if (std::find(groups.begin(), groups.end(), a) == groups.end()) groups.push_back(a);
            // (OpenFOAM 13 writes the word list with its type.)
            std::string text = (foundationDialect() ? "List<word> " : "") + std::to_string(groups.size()) + "(";
            for (std::size_t i = 0; i < groups.size(); ++i) text += (i ? " " : "") + groups[i];
            // (An empty group list is not written.)
            if (!groups.empty()) d.setText("inGroups", text + ")");
        } else if (g && plain && foundationDialect() && g->stream().size() == 1 && !groupsOfWord(groups[0]).empty()) {
            // OpenFOAM 13 (List::writeEntry): a word list of one on its line,
            // a longer one a word per line.
            const std::vector<std::string> names = groupsOfWord(groups[0]);
            if (names.size() == 1) {
                d.setText("inGroups", "List<word> 1(" + names[0] + ")");
            } else {
                TokenList toks{Token::makeWord("List<word>"), Token::makeLabel(static_cast<std::int64_t>(names.size())),
                               Token::makePunct('(')};
                for (const std::string& n : names) toks.push_back(Token::makeWord(n));
                toks.push_back(Token::makePunct(')'));
                d.set("inGroups", std::move(toks));
            }
        } else if (g) {
            copy(g);
        }
    } else if ((type == "wall" || isConstraintPatchType(type)) &&
               !(foundationVersion() >= 14 && (type == "processor" || type == "processorCyclic"))) {
        d.setText("inGroups", "List<word> 1(" + type + ")");
    }
    d.setText("nFaces", std::to_string(p.size));
    d.setText("startFace", std::to_string(p.start));
    // v2412 mappedPatchBase::write: sampleMode, sampleWorld,
    // sampleRegion, samplePatch, coupleGroup, then offsetMode and its entry
    // unless the patch is collocated (uniform zero offset, nearest face).
    const std::string mode = info ? info->dict.getOrDefault<std::string>("sampleMode", "") : "";
    if (info && !foundationDialect() && esiVersion() >= 2412 && (type == "mappedPatch" || type == "mappedWall") &&
        !mode.empty() && mode != "nearestPatchFaceAMI") {
        const Dictionary& in = info->dict;
        for (const char* k :
             {"sampleMode", "sampleWorld", "sampleRegion", "samplePatch", "sampleDatabase", "coupleGroup"}) {
            // (sampleDatabase: "true" when set, else not written.)
            if (std::string(k) == "sampleDatabase") {
                if (in.getOrDefault<bool>("sampleDatabase", false)) {
                    if (in.found("sampleDatabasePath")) refuse("mappedPatch", in.path() + ": sampleDatabasePath");
                    d.setText("sampleDatabase", "true");
                }
                continue;
            }
            if (const Entry* e = in.findEntry(k, false, false)) {
                if (e->isStream() && e->stream().size() == 1 && e->stream()[0].isStringOrWord() &&
                    e->stream()[0].text.empty())
                    continue;
                copy(e);
            }
        }
        std::string om;
        if (!in.readIfPresent("offsetMode", om))
            om = in.found("offsets") ? "nonuniform" : in.found("distance") ? "normal" : "uniform";
        bool zero = true;
        if (om == "uniform")
            if (const Entry* e = in.findEntry("offset", false, false); e && e->isStream())
                for (const Token& t : e->stream())
                    // (A word stands for text put in later: not zero.)
                    if ((t.isNumber() && t.number() != 0) || t.isWord()) zero = false;
        if (!(om == "uniform" && zero && mode == "nearestPatchFace")) {
            d.setText("offsetMode", om);
            const char* key = om == "nonuniform" ? "offsets" : om == "normal" ? "distance" : "offset";
            if (const Entry* e = in.findEntry(key, false, false))
                copy(e);
            else if (om == "uniform")
                d.setText("offset", "(0 0 0)");
            else
                refuse("mappedPatch", in.path() + ": offsetMode " + om + " without " + key);
        }
        return d;
    }
    // v2412: a patch type decomposePar's libraries do not define (overset,
    // ...) is a genericPolyPatch, writing its other entries as
    // primitiveEntry does: every token separated by a space.
    static const std::set<std::string> builtin = {"patch",
                                                  "wall",
                                                  "empty",
                                                  "symmetry",
                                                  "symmetryPlane",
                                                  "wedge",
                                                  "cyclic",
                                                  "cyclicSlip",
                                                  "nonuniformTransformCyclic",
                                                  "processor",
                                                  "processorCyclic",
                                                  "cyclicAMI",
                                                  "cyclicACMI",
                                                  "cyclicPeriodicAMI",
                                                  "cyclicRepeatAMI",
                                                  "mappedPatch",
                                                  "mappedWall",
                                                  "mappedVariableThicknessWall",
                                                  "regionCoupled",
                                                  "regionCoupledWall"};
    const bool generic = !foundationDialect() && esiVersion() >= 2412 && !builtin.count(type);
    if (info) {
        for (const Entry* e : info->dict.entries()) {
            const std::string& k = e->keyword();
            if (k == "type" || k == "nFaces" || k == "startFace" || k == "physicalType" || k == "inGroups") continue;
            copy(e);
            if (!generic || e->isDict()) continue;
            Entry* w = d.findEntry(k, false, false);
            if (!w || w->stream().size() < 2) continue;
            std::string text;
            for (const Token& t : w->stream()) text += (text.empty() ? "" : " ") + t.toString();
            w->stream() = TokenList{Token::makeWord(text)};
        }
    }
    // v2412 cyclicAMIPolyPatch::write with split faces (createAMIFaces).
    if (type == "cyclicAMI" &&
        (!p.coupling.amiPartner.empty() || p.coupling.amiPartnerGlobal || p.coupling.amiSplitRead)) {
        d.setText("createAMIFaces", "1");
        d.setText("srcSize", std::to_string(p.coupling.amiSrcSize));
        d.setText("tgtSize", std::to_string(p.coupling.amiTgtSize));
        d.setText("moveFaceCentres", "0");
    }
    return d;
}

namespace {

// OpenFOAM 13's cyclicTransform::write: its entries at precision 16, the
// axis normalised, the angle back from radians.
void foundationTransformEntries(Dictionary& d) {
    if (!d.found("transformType")) return;
    auto text = [](double v) {
        std::string out;
        appendScalar(out, v, 16);
        return out;
    };
    auto vectorEntry = [&](const char* k, bool normalise) {
        const Entry* e = d.findEntry(k, false, false);
        if (!e || !e->isStream()) return;
        const TokenList& t = e->stream();
        if (t.size() != 5 || !t[0].isPunct('(') || !t[4].isPunct(')')) return;
        double v[3];
        for (int i = 0; i < 3; ++i) {
            if (!t[static_cast<std::size_t>(i + 1)].isNumber()) return;
            v[i] = t[static_cast<std::size_t>(i + 1)].number();
        }
        if (normalise) {
            const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            if (m < 1e-300) return;
            for (double& c : v) c /= m;
        }
        d.set(k, TokenList{Token::makeWord("(" + text(v[0]) + " " + text(v[1]) + " " + text(v[2]) + ")")});
    };
    vectorEntry("rotationAxis", true);
    vectorEntry("rotationCentre", false);
    vectorEntry("separation", false);
    if (const Entry* e = d.findEntry("rotationAngle", false, false);
        e && e->isStream() && e->stream().size() == 1 && e->stream()[0].isNumber()) {
        const double unit = 3.14159265358979323846 / 180;  // unitDegrees
        d.set("rotationAngle", TokenList{Token::makeWord(text(e->stream()[0].number() * unit / unit))});
    }
}

}  // namespace

void writePolyMesh(const PolyMesh& mesh, const std::string& dir, const WriteOptions& opts, const MeshExtras* extras,
                   const std::string& loc) {
    const fs::path base(dir);
    std::error_code ec;
    fs::create_directories(base, ec);
    const std::string note = meshNote(mesh, extras && extras->topoChangeNote);

    writePoints(mesh.points, dir, loc, opts);
    if (opts.binary) {
        std::string s = fileHeader("faceCompactList", loc, "faces", opts);
        const std::size_t at = s.size();
        appendLabelList(s, mesh.faceOffsets.data(), mesh.faceOffsets.size(), opts);
        foundationListGap(s, at, opts.binary);
        s += "\n";
        appendLabelList(s, mesh.faceVertices.data(), mesh.faceVertices.size(), opts);
        if (s.back() == '\n') s.pop_back();  // OpenFOAM ends a binary list at ")"
        emptyBinaryListEnd(s, true);
        s += fileFooter();
        writeFileContents((base / "faces").string(), s, opts.compress);
    } else {
        // ASCII meshes use faceList, as OpenFOAM writes them; some readers
        // (e.g. ParaView's built-in one) only accept faceCompactList in binary.
        std::string s = fileHeader("faceList", loc, "faces", opts);
        s.reserve(s.size() + mesh.faceVertices.size() * 8 + mesh.owner.size() * 4);
        // UList::writeList: a list of at most one face on one line, ending
        // at its bracket (no blank line before it).
        const bool oneLine = mesh.nFaces() <= 1;
        if (!oneLine) s += "\n";
        s += std::to_string(mesh.nFaces()) + (oneLine ? "(" : "\n(\n");
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label n = mesh.faceSize(f);
            const label* v = mesh.face(f);
            if (n > 10) {
                // (a face of more than 10 points: one point per line, as
                // OpenFOAM's list writing does past its short length)
                s += '\n';
                s += std::to_string(n);
                s += "\n(\n";
                for (label k = 0; k < n; ++k) {
                    s += std::to_string(v[k]);
                    s += '\n';
                }
                s += oneLine ? ")" : ")\n\n";
                continue;
            }
            s += std::to_string(n);
            s += '(';
            for (label k = 0; k < n; ++k) {
                if (k) s += ' ';
                s += std::to_string(v[k]);
            }
            s += oneLine ? ")" : ")\n";
        }
        s += oneLine ? ")" : ")\n";
        s += fileFooter();
        writeFileContents((base / "faces").string(), s, opts.compress);
    }
    {
        std::string s = fileHeader("labelList", loc, "owner", opts, note);
        const std::size_t at = s.size();
        appendIOLabelList(s, mesh.owner.data(), mesh.owner.size(), opts);
        foundationListGap(s, at, opts.binary);
        foundationInlineLabelEnd(s, at, opts.binary);
        emptyBinaryListEnd(s, opts.binary);
        s += fileFooter();
        writeFileContents((base / "owner").string(), s, opts.compress);
    }
    {
        std::string s = fileHeader("labelList", loc, "neighbour", opts, note);
        const std::size_t at = s.size();
        if (mesh.neighbour.empty())
            s += opts.binary ? "\n0\n" : "0()";  // an empty List
        else
            appendIOLabelList(s, mesh.neighbour.data(), mesh.neighbour.size(), opts);
        foundationListGap(s, at, opts.binary);
        foundationInlineLabelEnd(s, at, opts.binary);
        s += fileFooter();
        writeFileContents((base / "neighbour").string(), s, opts.compress);
    }
    {
        // The header keeps the write format (OpenFOAM's binary boundary files
        // say "format binary"; their dictionaries are text, but list entries
        // such as mappedWall offsets are written binary).
        std::string s = fileHeader("polyBoundaryMesh", loc, "boundary", opts);
        s += std::to_string(mesh.patches.size()) + "\n(\n";
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            const PatchInfo* info = nullptr;
            if (extras && i < extras->patches.size() && extras->patches[i].name == p.name) info = &extras->patches[i];
            PatchInfo transformed;
            if (foundationDialect() && info && info->dict.found("transformType")) {
                transformed = *info;
                foundationTransformEntries(transformed.dict);
                info = &transformed;
            }
            const Dictionary d = writtenPatchDict(p, info, opts.boundaryPrecision > 0 ? opts.boundaryPrecision : 6);
            s += "    " + p.name + "\n    {\n";
            std::string body = d.toString();
            // indent body by 8
            std::size_t pos = 0;
            while (pos < body.size()) {
                const std::size_t nl = body.find('\n', pos);
                const std::size_t end = nl == std::string::npos ? body.size() : nl;
                const std::string line = body.substr(pos, end - pos);
                pos = end + 1;
                // OpenFOAM 13 writes a word list of two or more entries in
                // its long form, unindented: "List<word> \nN\n(\na\n...)\n;".
                static const std::string lw = "List<word> ";
                const std::size_t at = line.find(lw);
                if (foundationDialect() && line.rfind("inGroups", 0) == 0 && at != std::string::npos) {
                    const std::size_t open = line.find('(', at);
                    const std::string count = line.substr(at + lw.size(), open - at - lw.size());
                    if (open != std::string::npos && count != "0" && count != "1") {
                        s += "        " + line.substr(0, at + lw.size()) + "\n" + count + "\n(\n";
                        std::istringstream words(line.substr(open + 1, line.rfind(')') - open - 1));
                        for (std::string w; words >> w;) s += w + "\n";
                        s += ")\n;\n";
                        continue;
                    }
                }
                // (A line marked \x01 is written unindented: the long
                // form of a list in a patch entry, e.g. a v2412 scale table.)
                if (!line.empty() && line[0] == '\x01') {
                    s += line.substr(1) + "\n";
                    continue;
                }
                s += "        " + line + "\n";
            }
            s += "    }\n";
        }
        // (OpenFOAM ends the list without a new line.)
        s += ")";
        s += fileFooter();
        writeFileContents((base / "boundary").string(), s, false);
    }
    if (extras) {
        if (!extras->cellZones.empty())
            writeZones(extras->cellZones, (base / "cellZones").string(), "regIOobject", "cellLabels", opts, loc,
                       foundationDialect());
        if (!extras->faceZones.empty())
            writeZones(extras->faceZones, (base / "faceZones").string(), "regIOobject", "faceLabels", opts, loc,
                       foundationDialect());
        if (!extras->pointZones.empty())
            writeZones(extras->pointZones, (base / "pointZones").string(), "regIOobject", "pointLabels", opts, loc,
                       foundationDialect());
    }
}

// A zone entry's list the way OpenFOAM writes it: "0()" (ASCII) or "0"
// (binary) when empty, otherwise "List<T> " and the list: N(a b) for up to
// 10 values, N{v} when all values are equal (ASCII), else one value per
// line (ASCII) or the raw bytes (binary).
// OpenFOAM 13 (`foundation`) keeps the "List<T> " prefix on empty lists:
// "List<T> 0()" (ASCII), "List<T> \n0\n" (binary).
template <class T, class Put>
void appendZoneList(std::string& s, const char* type, const std::vector<T>& v, const WriteOptions& opts, Put put,
                    bool foundation = false) {
    const std::size_t n = v.size();
    if (n == 0) {
        if (foundation)
            s += std::string("List<") + type + "> " +
                 (!opts.binary                                     ? "0()"
                  : (!foundationDialect() && esiSince(2006)) ? "0"
                                                                   : "\n0\n");
        else
            s += opts.binary ? "0" : "0()";
        return;
    }
    s += std::string("List<") + type + "> ";
    if (opts.binary) {
        s += "\n" + std::to_string(n) + "\n(";
        for (const T& x : v) {
            if constexpr (std::is_same_v<T, bool>) {
                s += static_cast<char>(x ? 1 : 0);
            } else {
                const std::int32_t l = static_cast<std::int32_t>(x);
                s.append(reinterpret_cast<const char*>(&l), sizeof l);
            }
        }
        s += ")";
        return;
    }
    const bool uniform = n > 1 && std::all_of(v.begin(), v.end(), [&](const T& x) { return x == v[0]; });
    if (uniform) {
        s += std::to_string(n) + "{";
        put(s, v[0]);
        s += "}";
    } else if (n <= 10) {
        s += std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) {
            if (i) s += ' ';
            put(s, v[i]);
        }
        s += ")";
    } else {
        s += "\n" + std::to_string(n) + "\n(\n";
        for (const T& x : v) {
            put(s, x);
            s += '\n';
        }
        s += ")\n";
    }
}

void writeZones(const std::vector<Zone>& zones, const std::string& path, const char* className, const char* labelsKey,
                const WriteOptions& opts, const std::string& location, bool foundation) {
    // OpenFOAM 13 writes its zone lists with their own classes.
    std::string cls = className;
    if ((foundation || foundationDialect()) && cls == "regIOobject")
        cls = std::string(labelsKey) == "cellLabels"   ? "cellZoneList"
              : std::string(labelsKey) == "faceLabels" ? "faceZoneList"
                                                       : "pointZoneList";
    foundation = foundation || foundationDialect();
    std::string s = fileHeader(cls.c_str(), location, fs::path(path).filename().string(), opts);
    auto putLabel = [](std::string& o, label l) { o += std::to_string(l); };
    // OpenFOAM 13 writes bools as words.
    auto putBool = [foundation](std::string& o, bool b) {
        if (foundation)
            o += b ? "true" : "false";
        else
            o += b ? '1' : '0';
    };
    auto key = [](std::string k) {
        k.resize(std::max<std::size_t>(k.size() + 1, 16), ' ');
        return k;
    };
    // ESI ZoneMesh: the zone names as header meta data from v2106; from
    // v2112 (zone writeDict with beginBlock/writeEntry) each zone right
    // after the bracket, entries in keyword columns, empty lists typed.
    const bool esiMeta = !foundation && esiSince(2106);
    const bool esi2412 = !foundation && esiSince(2112);
    if (esiMeta && !zones.empty()) {
        // (v2606 drops the list size and starts the first zone on its own line.)
        const bool esi2606 = esiVersion() >= 2606;
        std::string meta = "    meta\n    {\n        names           " +
                           (esi2606 ? std::string() : std::to_string(zones.size()) + " ") + "(";
        for (const Zone& z : zones) meta += " " + z.name;
        meta += " );\n    }\n";
        const std::size_t at = s.find("}\n// * * ");
        if (at != std::string::npos) s.insert(at, meta);
    }
    if (zones.empty()) {
        s += "0()";
    } else if (esi2412) {
        s += std::to_string(zones.size()) + (esiVersion() >= 2606 ? "\n(\n" : "\n(");
        for (const Zone& z : zones) {
            s += z.name + "\n{\n    " + key("type") + z.type + ";\n    " + key(labelsKey);
            appendZoneList(s, "label", z.labels, opts, putLabel, true);
            s += ";\n";
            if (z.type == "faceZone") {
                std::vector<bool> flip = z.flipMap;
                flip.resize(z.labels.size(), false);
                s += "    " + key("flipMap");
                appendZoneList(s, "bool", flip, opts, putBool, true);
                s += ";\n";
            }
            s += "}\n";
        }
        s += ")";
    } else {
        s += std::to_string(zones.size()) + "\n(\n";
        for (std::size_t i = 0; i < zones.size(); ++i) {
            const Zone& z = zones[i];
            if (i) s += "\n";
            s += z.name + "\n{\n";
            if (!foundation) s += "    type " + z.type + ";\n";
            s += key(labelsKey);
            // (Empty lists typed, List<label> 0(), from v2006 as in later
            // ESI releases; v1912 writes 0().)
            appendZoneList(s, "label", z.labels, opts, putLabel, foundation || esiSince(2006));
            s += ";\n";
            if (z.type == "faceZone" && (!foundation || z.oriented)) {
                std::vector<bool> flip = z.flipMap;
                flip.resize(z.labels.size(), false);
                s += key("flipMap");
                appendZoneList(s, "bool", flip, opts, putBool, foundation || esiSince(2006));
                s += ";\n";
            }
            s += "}\n";
        }
        s += ")";
    }
    s += fileFooter();
    writeFileContents(path, s, opts.compress);
}

}  // namespace vela::io
