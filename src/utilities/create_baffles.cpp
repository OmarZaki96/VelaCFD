// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBaffles`: OpenFOAM v1912's createBaffles (system/
// createBafflesDict), matched black-box:
//  - each baffle selects internal faces with an orientation (a faceZone and
//    its flipMap, or the faces whose cell-to-cell segment crosses a plate);
//  - every selected face becomes two boundary faces: the master one, on
//    the side the orientation points away from, keeps the face, the slave
//    one is the reversed face (first vertex kept) owned by the other cell;
//  - patchPairs makes the patches <baffle>_master and <baffle>_slave
//    (coupled types get each other as neighbourPatch); `patches` names
//    them. New patches are appended, in the group of the baffle; an
//    existing patch only receives faces;
//  - boundary faces are regrouped by patch, in original face order (a
//    baffle face counts as its internal face);
//  - the selected faces leave every face zone; each baffle gets a face
//    zone of its name with its master (flip 0) and slave (flip 1) faces;
//  - fields: new patches take the baffle's patchFields entry for the field,
//    else their constraint type, else calculated 0; faces added to an
//    existing patch get 0 in its per-face entries.
#include "vela/utilities/create_baffles.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "tri_surface_io.hpp"
#endif
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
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

constexpr const char* kTool = "createBaffles";

struct NewPatch {
    std::string name;
    io::Dictionary info;         // patch dictionary (without patchFields)
    io::Dictionary patchFields;  // field name -> patch field dictionary
    std::string baffle;          // the group the patch joins (inGroups)
    bool pair = false;           // from patchPairs: in the baffle's coupleGroup
    bool fieldGroup = false;     // patchPairs with sameGroup: its patchFields get coupleGroup too
};

// OpenFOAM 13's ordering of a pair of cyclic patches
// (coupledPolyPatch::initOrder/order): each edge-connected region of the
// owner patch is walked from its face of largest size (the largest distance
// from the face centre to a point), turning at every edge shared by two
// faces numbered the same way; the neighbour patch is walked the other way
// from the face matching the owner's seed. Faces take the walk's order and
// start at the point the walk entered them from.
using FaceVerts = std::vector<std::vector<label>>;

// face::areaAndCentre (OpenFOAM 13): triangles around the point average,
// weighted by their area projected on the face normal.
Vec3 faceCentre13(const std::vector<Vec3>& pts, const std::vector<label>& f) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const Vec3& { return pts[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return (1.0 / 3.0) * (P(0) + P(1) + P(2));
    Vec3 avg{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) avg = avg + P(i);
    const double dn = static_cast<double>(n);
    avg = Vec3{static_cast<scalar>(avg.x / dn), static_cast<scalar>(avg.y / dn), static_cast<scalar>(avg.z / dn)};
    Vec3 sumA{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) sumA = sumA + cross(P((i + 1) % n) - P(i), avg - P(i));
    const double magA = std::sqrt(dot(sumA, sumA));
    const Vec3 hat = magA > 0 ? Vec3{static_cast<scalar>(sumA.x / magA), static_cast<scalar>(sumA.y / magA),
                                     static_cast<scalar>(sumA.z / magA)}
                              : Vec3{0, 0, 0};
    double sumAn = 0;
    Vec3 sumAnc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 a = cross(P((i + 1) % n) - P(i), avg - P(i));
        const Vec3 c = P(i) + P((i + 1) % n) + avg;
        const double an = dot(a, hat);
        sumAn += an;
        sumAnc = sumAnc + an * c;
    }
    if (sumAn > 1e-300) {
        const Vec3 t = (1.0 / 3.0) * sumAnc;
        return Vec3{static_cast<scalar>(t.x / sumAn), static_cast<scalar>(t.y / sumAn),
                    static_cast<scalar>(t.z / sumAn)};
    }
    return avg;
}

struct Walker {
    const FaceVerts& faces;
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
    explicit Walker(const FaceVerts& fs) : faces(fs) {
        for (std::size_t i = 0; i < fs.size(); ++i) {
            const auto& f = fs[i];
            for (std::size_t k = 0; k < f.size(); ++k) {
                auto& v = edgeFaces[key(f[k], f[(k + 1) % f.size()])];
                if (v.empty() || v.back() != static_cast<label>(i)) v.push_back(static_cast<label>(i));
            }
        }
    }
    static std::pair<label, label> key(label a, label b) { return a < b ? std::make_pair(a, b) : std::make_pair(b, a); }
    label size(label f) const { return static_cast<label>(faces[static_cast<std::size_t>(f)].size()); }
    label pt(label f, label i) const { return faces[static_cast<std::size_t>(f)][static_cast<std::size_t>(i)]; }
    label which(label f, label p) const {
        const auto& v = faces[static_cast<std::size_t>(f)];
        return static_cast<label>(std::find(v.begin(), v.end(), p) - v.begin());
    }
    void walk(bool dir, label seed, label seedPt, std::vector<label>& faceMap, std::vector<label>& facePointMap,
              label& mapFacei) const {
        label fi = seed, fp = seedPt;
        faceMap[static_cast<std::size_t>(fi)] = mapFacei++;
        facePointMap[static_cast<std::size_t>(fi)] = fp;
        do {
            const label n = size(fi);
            const label fp1 = dir ? (fp + 1) % n : (fp - 1 + n) % n;
            const label fe = dir ? fp : (fp - 1 + n) % n;
            const auto& ef = edgeFaces.at(key(pt(fi, fe), pt(fi, (fe + 1) % n)));
            if (ef.size() != 2) {
                fp = fp1;
                continue;
            }
            const label fj = ef[ef[0] == fi ? 1 : 0];
            const label nj = size(fj);
            const label fpj = which(fj, pt(fi, fp));
            const label fpj1 = dir ? (fpj - 1 + nj) % nj : (fpj + 1) % nj;
            if (pt(fi, fp1) != pt(fj, fpj1)) {
                fp = fp1;
                continue;
            }
            if (faceMap[static_cast<std::size_t>(fj)] == -1) {
                fi = fj;
                fp = fpj;
                faceMap[static_cast<std::size_t>(fi)] = mapFacei++;
                facePointMap[static_cast<std::size_t>(fi)] = fp;
            } else if (facePointMap[static_cast<std::size_t>(fi)] != fp1 || fi == seed) {
                fp = fp1;
            } else {
                fi = fj;
                fp = fpj;
            }
        } while (fi != seed || fp != seedPt);
    }
};

// faceMap (old -> new position) and the first point of each face, for the
// owner patch `own` and its neighbour `nbr`.
void order13(const std::vector<Vec3>& pts, const FaceVerts& own, const FaceVerts& nbr, std::vector<label>& ownMap,
             std::vector<label>& ownPt, std::vector<label>& nbrMap, std::vector<label>& nbrPt) {
    const Walker wo(own), wn(nbr);
    const std::size_t n = own.size();
    // initOrder: regions, and the seed of each (largest tolerance).
    std::vector<label> region(n, -1), fm(n, -1), fpm(n, -1);
    label mapFacei = 0, nRegions = 0, seed = 0;
    while (mapFacei < static_cast<label>(n)) {
        wo.walk(true, seed, 0, fm, fpm, mapFacei);
        for (std::size_t i = 0; i < n; ++i)
            if (region[i] == -1 && fm[i] != -1) region[i] = nRegions;
        ++nRegions;
        for (std::size_t i = 0; i < n; ++i)
            if (fm[i] == -1) {
                seed = static_cast<label>(i);
                break;
            }
    }
    std::vector<label> seeds(static_cast<std::size_t>(nRegions), -1);
    std::vector<double> maxTol(static_cast<std::size_t>(nRegions), -1e300);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 cc = faceCentre13(pts, own[i]);
        double maxLenSqr = -1e300, maxCmpt = -1e300;
        for (label v : own[i]) {
            const Vec3& p = pts[static_cast<std::size_t>(v)];
            const Vec3 d = p - cc;
            maxLenSqr = std::max(maxLenSqr, static_cast<double>(dot(d, d)));
            maxCmpt =
                std::max(maxCmpt, static_cast<double>(std::max(std::abs(p.x), std::max(std::abs(p.y), std::abs(p.z)))));
        }
        const double tol = std::max(1e-15, std::max(1e-15 * maxCmpt, std::sqrt(maxLenSqr)));
        const auto r = static_cast<std::size_t>(region[i]);
        if (tol > maxTol[r]) {
            seeds[r] = static_cast<label>(i);
            maxTol[r] = tol;
        }
    }
    // order: the owner walks from its seeds.
    ownMap.assign(n, -1);
    ownPt.assign(n, -1);
    mapFacei = 0;
    for (label s : seeds) wo.walk(true, s, 0, ownMap, ownPt, mapFacei);
    // The neighbour: the face and point best matching each owner seed.
    const std::size_t m = nbr.size();
    nbrMap.assign(m, -1);
    nbrPt.assign(m, -1);
    mapFacei = 0;
    for (label s : seeds) {
        const auto& of = own[static_cast<std::size_t>(s)];
        double best = 1e300;
        label bf = -1, bp = -1;
        for (std::size_t j = 0; j < m; ++j) {
            const auto& f = nbr[j];
            if (f.size() != of.size()) continue;
            const std::size_t k = f.size();
            for (std::size_t p = 0; p < k; ++p) {
                // rotateList(reverseList(f), p + 1) - owner points
                double sum = 0;
                for (std::size_t i = 0; i < k; ++i) {
                    const std::size_t src = (i + k - (p + 1) % k) % k;  // index into reversed list
                    const label v = f[k - 1 - src];
                    const Vec3 d = pts[static_cast<std::size_t>(v)] - pts[static_cast<std::size_t>(of[i])];
                    sum += dot(d, d);
                }
                if (sum < best) {
                    best = sum;
                    bf = static_cast<label>(j);
                    bp = static_cast<label>(p);
                }
            }
        }
        wn.walk(false, bf, bp, nbrMap, nbrPt, mapFacei);
    }
}

// The patch dictionary and patchFields of a patchPairs / master / slave entry.
void splitPatchDict(const io::Dictionary& d, io::Dictionary& info, io::Dictionary& fields) {
    for (const io::Entry* e : d.entries()) {
        if (e->keyword() == "patchFields" && e->isDict()) {
            fields = e->dict();
        } else if (e->keyword() == "name") {
            continue;
        } else if (e->isDict()) {
            info.set(e->keyword(), e->dict());
        } else {
            info.set(e->keyword(), e->stream());
        }
    }
}

double comp(const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }

bool coupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip";
}

}  // namespace

int runCreateBaffles(const std::vector<std::string>& argv) {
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
                std::cout << "Usage: vela createBaffles [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Turn internal faces into boundary faces on two patches (system/createBafflesDict),\n"
                             "as OpenFOAM's createBaffles does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela createBaffles -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty())
            dictPath = (root / "system" / regionPath / "createBafflesDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (root / dictPath).string();
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // createBaffles writes points at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nInternal = mesh.nInternalFaces();
        const bool overset = oversetLoaded(io::readDictionary((root / "system" / "controlDict").string()));

        std::cout << "Reading baffle criteria from createBafflesDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, po);
        // OpenFOAM 13's dictionary: owner/neighbour patches (directly in the
        // baffle or in `patches`), `type surface`, `fields` (default off).
        bool foundation = false;
        if (const io::Dictionary* bs = dict.findDict("baffles"))
            for (const io::Entry* be : bs->entries()) {
                if (!be->isDict()) continue;
                const io::Dictionary& bd = be->dict();
                const io::Dictionary* pd = bd.findDict("patches");
                if (bd.found("owner") || (pd && pd->found("owner")) ||
                    bd.getOrDefault<std::string>("type", "") == "surface")
                    foundation = true;
            }
        if (foundation) overwrite = true;  // OpenFOAM 13 always overwrites
        const bool writeFields = !foundation || dict.getOrDefault<bool>("fields", false);
        const bool internalOnly = dict.getOrDefault<bool>("internalFacesOnly", false);
        if (internalOnly) std::cout << "Not converting faces on non-coupled patches.\n\n";
        const MeshGeometry geo = computeGeometry(mesh);

        // Patches: the existing ones, then the new ones in creation order.
        std::vector<std::string> patchNames;
        for (const Patch& p : mesh.patches) patchNames.push_back(p.name);
        std::vector<NewPatch> newPatches;
        auto patchIndex = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < patchNames.size(); ++p)
                if (patchNames[p] == n) return static_cast<label>(p);
            return -1;
        };
        auto addPatch = [&](const std::string& name, const io::Dictionary& info, const io::Dictionary& fields,
                            const std::string& baffle, bool pair, bool fieldGroup = false) -> label {
            const label existing = patchIndex(name);
            if (existing >= 0) {
                std::cout << "Patch '" << name
                          << "' already exists.  Only moving patch faces - type will remain the same\n";
                return existing;
            }
            patchNames.push_back(name);
            newPatches.push_back({name, info, fields, baffle, pair, fieldGroup});
            return static_cast<label>(patchNames.size()) - 1;
        };

        // Selected faces: face -> (master patch, slave patch, flip, baffle).
        struct Baffle {
            std::vector<std::pair<label, label>> pairs;  // (master, slave) patches
            bool flip;
            std::size_t baffle;
        };
        std::map<label, Baffle> baffled;
        std::vector<std::string> baffleNames;
        const io::Dictionary& baffles = dict.subDict("baffles");
        for (const io::Entry* be : baffles.entries()) {
            if (!be->isDict()) continue;
            const std::string& bname = be->keyword();
            const io::Dictionary& bd = be->dict();
            const std::string type = bd.get<std::string>("type");
            std::vector<std::pair<label, bool>> sel;  // face, flip
            if (type == "faceZone") {
                const std::string zn = bd.get<std::string>("zoneName");
                const io::Zone* zone = nullptr;
                for (const io::Zone& z : extras.faceZones)
                    if (z.name == zn) zone = &z;
                // A missing zone selects no faces, as in OpenFOAM.
                for (std::size_t i = 0; zone && i < zone->labels.size(); ++i) {
                    const label f = zone->labels[i];
                    if (f >= nInternal && internalOnly) continue;
                    sel.emplace_back(f, i < zone->flipMap.size() && zone->flipMap[i]);
                }
            } else if ((type == "searchableSurface" || (foundation && type == "surface")) &&
                       bd.get<std::string>("surface") == "plate") {
                // The faces whose owner-to-neighbour centre segment crosses
                // the plate; the master side is the one the plate normal
                // (+ along its zero span) points away from.
                const Vec3 o = bd.get<Vec3>("origin"), span = bd.get<Vec3>("span");
                int ax = -1;
                for (int k = 0; k < 3; ++k)
                    if (comp(span, k) == 0) ax = k;
                if (ax < 0) throw std::runtime_error(dictPath + ": baffle " + bname + ": plate span has no zero");
                for (label f = 0; f < nInternal; ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const double da = comp(a, ax) - comp(o, ax), db = comp(b, ax) - comp(o, ax);
                    if ((da < 0) == (db < 0) || da == db) continue;
                    const double t = da / (da - db);
                    bool inside = true;
                    for (int k = 0; k < 3; ++k) {
                        if (k == ax) continue;
                        const double x = comp(a, k) + t * (comp(b, k) - comp(a, k));
                        const double lo = std::min(comp(o, k), comp(o, k) + comp(span, k)),
                                     hi = std::max(comp(o, k), comp(o, k) + comp(span, k));
                        if (x < lo || x > hi) inside = false;
                    }
                    if (inside) sel.emplace_back(f, db < da);
                }
            } else if (type == "searchableSurface" && bd.get<std::string>("surface") == "triSurfaceMesh") {
#ifdef VELA_SINGLE_PRECISION
                io::refuse(kTool, "triSurfaceMesh selections in single-precision builds");
#else
                // searchableSurfaceSelection on a triSurfaceMesh: the internal
                // faces whose owner-to-neighbour centre segment hits the
                // surface (triSurfaceSearch's octree findLine, nearest hit);
                // flipped when the hit triangle's normal opposes the segment.
                for (const Patch& pt : mesh.patches)
                    if (pt.size > 0 && isCoupledPatchType(pt.type))
                        io::refuse(kTool,
                                   "baffle " + bname + ": triSurfaceMesh selection on a mesh with coupled patches");
                if (!bd.found("name")) io::refuse(kTool, "baffle " + bname + ": triSurfaceMesh without a name");
                const std::string sname = bd.get<std::string>("name");
                const fs::path sp = root / "constant" / "triSurface" / sname;
                const TriSurfaceData surf = readTriSurface(sp.string(), kTool);
                std::vector<Vec3> tp;
                for (const auto& q : surf.points) tp.push_back(Vec3{q[0], q[1], q[2]});
                auto triP = [&](std::size_t t, int k) {
                    return tp[static_cast<std::size_t>(surf.faces[t][static_cast<std::size_t>(k)])];
                };
                octree::Tree tree;
                {
                    std::vector<char> used(tp.size(), 0);
                    for (const auto& tf : surf.faces)
                        for (int v : tf) used[static_cast<std::size_t>(v)] = 1;
                    std::vector<Vec3> upts;
                    for (std::size_t i = 0; i < tp.size(); ++i)
                        if (used[i]) upts.push_back(tp[i]);
                    if (!surf.faces.empty())
                        tree.build(
                            octree::searchDomain(upts), static_cast<label>(surf.faces.size()),
                            [&](label t, const octree::Box& b) {
                                return trigeom::triOverlapsBox(triP(static_cast<std::size_t>(t), 0),
                                                               triP(static_cast<std::size_t>(t), 1),
                                                               triP(static_cast<std::size_t>(t), 2), b);
                            },
                            10);
                }
                for (label f = 0; f < nInternal && !tree.empty(); ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    Vec3 hp;
                    const label idx = tree.findLine(
                        false, a, b, 1e-14,
                        [&](label ti, const Vec3& st, const Vec3& en, Vec3& pt) {
                            double t;
                            const std::size_t k = static_cast<std::size_t>(ti);
                            return trigeom::triIntersect(triP(k, 0), triP(k, 1), triP(k, 2), st, en - st, 1e-14, pt,
                                                         t) &&
                                   t <= 1;
                        },
                        hp);
                    if (idx < 0) continue;
                    // triangle::unitNormal (zero below ROOTVSMALL), dotted with
                    // the segment.
                    const std::size_t k = static_cast<std::size_t>(idx);
                    const Vec3 p0 = triP(k, 0), p1 = triP(k, 1), p2 = triP(k, 2);
                    const double e1[3] = {p1.x - p0.x, p1.y - p0.y, p1.z - p0.z};
                    const double e2[3] = {p2.x - p0.x, p2.y - p0.y, p2.z - p0.z};
                    double n[3] = {0.5 * (e1[1] * e2[2] - e1[2] * e2[1]), 0.5 * (e1[2] * e2[0] - e1[0] * e2[2]),
                                   0.5 * (e1[0] * e2[1] - e1[1] * e2[0])};
                    const double m = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                    for (double& c : n) c = m < 1e-150 ? 0.0 : c / m;
                    const double d = n[0] * (static_cast<double>(b.x) - a.x) + n[1] * (static_cast<double>(b.y) - a.y) +
                                     n[2] * (static_cast<double>(b.z) - a.z);
                    sel.emplace_back(f, d < 0);
                }
#endif
            } else {
                io::refuse(kTool, "baffle " + bname + ": selection type " + type +
                                      (type == "searchableSurface" ? " " + bd.get<std::string>("surface") : ""));
            }
            // faceSelection: `flip` turns every selected face round.
            if (bd.getOrDefault<bool>("flip", false))
                for (auto& fs_ : sel) fs_.second = !fs_.second;
            std::sort(sel.begin(), sel.end());
            std::vector<std::pair<label, label>> pairs;
            if (bd.isDict("patchPairs")) {
                io::Dictionary info, fields;
                splitPatchDict(bd.subDict("patchPairs"), info, fields);
                io::Dictionary mi = info, si = info;
                if (coupledType(info.get<std::string>("type"))) {
                    mi.setText("neighbourPatch", bname + "_slave");
                    si.setText("neighbourPatch", bname + "_master");
                }
                // The halves' coupleGroup: the baffle's name, or (sameGroup
                // off, 3D thermal baffles) <name>Group_master / _slave.
                const bool sameGroup = info.getOrDefault<bool>("sameGroup", true);
                const std::string gm = sameGroup ? bname : bname + "Group_master";
                const std::string gs = sameGroup ? bname : bname + "Group_slave";
                const std::string pt = info.get<std::string>("type");
                if (pt == "mappedWall" || pt == "mappedPatch") {
                    mi.setText("coupleGroup", gm);
                    si.setText("coupleGroup", gs);
                }
                const label m = addPatch(bname + "_master", mi, fields, gm, true, sameGroup);
                pairs.emplace_back(m, addPatch(bname + "_slave", si, fields, gs, true, sameGroup));
            } else {
                // master/slave, then master2/slave2, ... (OpenFOAM 13: owner
                // and neighbour, in `patches` or in the baffle itself).
                const io::Dictionary& pd = bd.isDict("patches") ? bd.subDict("patches") : bd;
                const bool on = pd.isDict("owner");
                for (int k = 1;; ++k) {
                    const std::string suffix = k == 1 ? "" : std::to_string(k);
                    if (on && k > 1) break;
                    if (!pd.isDict((on ? "owner" : "master") + suffix)) break;
                    const io::Dictionary& md = pd.subDict((on ? "owner" : "master") + suffix);
                    const io::Dictionary& sd = pd.subDict((on ? "neighbour" : "slave") + suffix);
                    io::Dictionary mi, mf, si, sf;
                    splitPatchDict(md, mi, mf);
                    splitPatchDict(sd, si, sf);
                    const label m = addPatch(md.get<std::string>("name"), mi, mf, bname, false);
                    pairs.emplace_back(m, addPatch(sd.get<std::string>("name"), si, sf, bname, false));
                }
            }
            for (const auto& [f, flip] : sel) {
                if (baffled.count(f)) io::refuse(kTool, "a face in more than one baffle");
                if (f < nInternal && pairs.size() > 1)
                    io::refuse(kTool, "baffle " + bname + ": internal faces with more than one master/slave pair");
                baffled[f] = {pairs, flip, baffleNames.size()};
            }
            std::cout << "Created zone " << bname << " at index " << extras.faceZones.size() + baffleNames.size()
                      << " with " << sel.size() << " faces\n";
            baffleNames.push_back(bname);
        }

        // New boundary faces: per patch, (sort key, face, owner, flipped).
        struct BFace {
            label key;     // order within the patch
            label orig;    // original face
            bool reverse;  // reversed (slave side)
            label owner;
            int baffle;  // baffle index, -1 for an original boundary face
            bool slave;
            label rot = 0;  // first vertex (OpenFOAM 13 cyclic ordering)
        };
        std::vector<std::vector<BFace>> byPatch(patchNames.size());
        // A master face keeps its face's place; slave faces and the extra
        // copies of a boundary face (master2, ...) are new faces, after all
        // the others, in face order.
        label added = mesh.nFaces();
        bool movedBoundary = false;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k) {
                const label f = mesh.patches[p].start + k;
                if (baffled.count(f)) continue;
                byPatch[p].push_back({f, f, false, mesh.owner[static_cast<std::size_t>(f)], -1, false});
            }
        for (const auto& [f, b] : baffled) {
            const label o = mesh.owner[static_cast<std::size_t>(f)];
            const int bi = static_cast<int>(b.baffle);
            if (f >= nInternal) {
                // A boundary face goes to every master patch.
                movedBoundary = true;
                for (std::size_t k = 0; k < b.pairs.size(); ++k)
                    byPatch[static_cast<std::size_t>(b.pairs[k].first)].push_back(
                        {k == 0 ? f : added++, f, false, o, bi, false});
                continue;
            }
            const label n = mesh.neighbour[static_cast<std::size_t>(f)];
            byPatch[static_cast<std::size_t>(b.pairs[0].first)].push_back({f, f, b.flip, b.flip ? n : o, bi, false});
            byPatch[static_cast<std::size_t>(b.pairs[0].second)].push_back(
                {added++, f, !b.flip, b.flip ? o : n, bi, true});
        }
        for (auto& v : byPatch)
            std::stable_sort(v.begin(), v.end(), [](const BFace& a, const BFace& b) { return a.key < b.key; });
        auto faceVerts = [&](const BFace& bf) {
            const label* v = mesh.face(bf.orig);
            const label n = mesh.faceSize(bf.orig);
            std::vector<label> f{v[0]};
            for (label k = 1; k < n; ++k) f.push_back(v[bf.reverse ? n - k : k]);
            return f;
        };
        if (foundation) {
            // OpenFOAM 13 orders the new cyclic patches by walking them.
            for (std::size_t p = mesh.patches.size(); p < patchNames.size(); ++p) {
                const NewPatch& nw = newPatches[p - mesh.patches.size()];
                if (nw.info.get<std::string>("type") != "cyclic") continue;
                const label q = patchIndex(nw.info.get<std::string>("neighbourPatch"));
                if (q < 0) throw std::runtime_error("patch " + nw.name + ": neighbourPatch not found");
                if (static_cast<std::size_t>(q) < p) continue;  // the owner half orders both
                if (static_cast<std::size_t>(q) < mesh.patches.size())
                    io::refuse(kTool, "patch " + nw.name + ": a cyclic whose neighbour patch exists already");
                auto& own = byPatch[p];
                auto& nbr = byPatch[static_cast<std::size_t>(q)];
                if (own.empty() || own.size() != nbr.size()) continue;
                FaceVerts fo, fn;
                for (const BFace& bf : own) fo.push_back(faceVerts(bf));
                for (const BFace& bf : nbr) fn.push_back(faceVerts(bf));
                std::vector<label> om, op, nm, np;
                order13(mesh.points, fo, fn, om, op, nm, np);
                auto apply = [](std::vector<BFace>& v, const std::vector<label>& map, const std::vector<label>& pt) {
                    std::vector<BFace> r(v.size());
                    for (std::size_t i = 0; i < v.size(); ++i) {
                        r[static_cast<std::size_t>(map[i])] = v[i];
                        r[static_cast<std::size_t>(map[i])].rot = pt[i];
                    }
                    v.swap(r);
                };
                apply(own, om, op);
                apply(nbr, nm, np);
            }
        }
        std::cout << "Converted " << baffled.size() << " faces into boundary faces\n";

        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;
        out.faceOffsets.push_back(0);
        std::vector<label> newInternal(static_cast<std::size_t>(nInternal), -1);
        // OpenFOAM 13 maps every zone through the topology change: each new
        // face made from a zone face joins the zone, flipped when the face
        // was reversed.
        std::vector<std::vector<std::pair<label, bool>>> newFromFace;
        if (foundation) newFromFace.resize(static_cast<std::size_t>(mesh.nFaces()));
        auto pushFace = [&](label f, bool reverse, label rot = 0) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            std::vector<label> fv{v[0]};
            for (label k = 1; k < n; ++k) fv.push_back(v[reverse ? n - k : k]);
            for (label k = 0; k < n; ++k) out.faceVertices.push_back(fv[static_cast<std::size_t>((k + rot) % n)]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        };
        for (label f = 0; f < nInternal; ++f) {
            if (baffled.count(f)) continue;
            newInternal[static_cast<std::size_t>(f)] = static_cast<label>(out.owner.size());
            pushFace(f, false);
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        std::vector<io::PatchInfo> infos = extras.patches;
        std::vector<std::vector<std::pair<label, bool>>> baffleZone(baffleNames.size());  // new face, slave
        std::vector<label> newBoundary(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (std::size_t p = 0; p < patchNames.size(); ++p) {
            Patch np;
            np.name = patchNames[p];
            if (p < mesh.patches.size()) {
                np = mesh.patches[p];
            } else {
                const NewPatch& nw = newPatches[p - mesh.patches.size()];
                np.type = nw.info.get<std::string>("type");
                io::PatchInfo info = patchEntry(nw.name, nw.info, kTool, overset);
                // Groups: the type's, then the baffle's.
                std::vector<std::string> groups;
                if (const io::Entry* g = info.dict.findEntry("inGroups", false, false))
                    for (const io::Token& t : g->stream())
                        if (t.isWord() && t.text != "List<word>") groups.push_back(t.text);
                if (std::find(groups.begin(), groups.end(), nw.baffle) == groups.end()) groups.push_back(nw.baffle);
                // (OpenFOAM 13 writes the word list with its type.)
                std::string g = (io::foundationDialect() ? "List<word> " : "") + std::to_string(groups.size()) + "(";
                for (std::size_t k = 0; k < groups.size(); ++k) g += (k ? " " : "") + groups[k];
                info.dict.setText("inGroups", g + ")");
                info.groups = groups;
                // patchPairs patches are in the baffle's coupleGroup, which
                // coupled patches write.
                if (nw.pair && coupledType(np.type)) info.dict.setText("coupleGroup", nw.baffle);
                // OpenFOAM 13: transformType (none for a new cyclic without
                // one; it has no `unknown`).
                if (foundation && np.type == "cyclic" && !nw.info.found("transform") &&
                    info.dict.findEntry("transform", false, false)) {
                    info.dict.remove("transform");
                    if (!info.dict.findEntry("transformType", false, false)) info.dict.setText("transformType", "none");
                }
                infos.push_back(info);
            }
            np.start = static_cast<label>(out.owner.size());
            for (const BFace& bf : byPatch[p]) {
                if (bf.baffle >= 0) {
                    baffleZone[static_cast<std::size_t>(bf.baffle)].emplace_back(static_cast<label>(out.owner.size()),
                                                                                 bf.slave);
                    if (foundation)
                        newFromFace[static_cast<std::size_t>(bf.orig)].emplace_back(
                            static_cast<label>(out.owner.size()), bf.reverse);
                } else
                    newBoundary[static_cast<std::size_t>(bf.orig)] = static_cast<label>(out.owner.size());
                pushFace(bf.orig, bf.reverse, bf.rot);
                out.owner.push_back(bf.owner);
            }
            np.size = static_cast<label>(out.owner.size()) - np.start;
            out.patches.push_back(np);
        }
        io::MeshExtras ox = extras;
        ox.patches = infos;
        for (io::Zone& z : ox.faceZones) {
            if (foundation) {
                std::map<label, bool> m;
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    const label f = z.labels[i];
                    const bool fl = i < z.flipMap.size() && z.flipMap[i];
                    const label nf = f < nInternal ? newInternal[static_cast<std::size_t>(f)]
                                                   : newBoundary[static_cast<std::size_t>(f)];
                    if (nf >= 0) m[nf] = fl;
                    for (const auto& [g, rev] : newFromFace[static_cast<std::size_t>(f)]) m[g] = fl != rev;
                }
                io::Zone nz{z.name, z.type, {}, {}};
                nz.oriented = z.oriented;
                for (const auto& [g, fl] : m) {
                    nz.labels.push_back(g);
                    if (z.oriented) nz.flipMap.push_back(fl);
                }
                z = nz;
                continue;
            }
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const label f = z.labels[i];
                const label nf =
                    f < nInternal ? newInternal[static_cast<std::size_t>(f)] : newBoundary[static_cast<std::size_t>(f)];
                if (nf < 0) continue;
                nz.labels.push_back(nf);
                nz.flipMap.push_back(i < z.flipMap.size() && z.flipMap[i]);
            }
            z = nz;
        }
        for (std::size_t b = 0; b < baffleNames.size(); ++b) {
            auto& v = baffleZone[b];
            std::sort(v.begin(), v.end());
            io::Zone z{baffleNames[b], "faceZone", {}, {}};
            for (const auto& [f, s] : v) {
                z.labels.push_back(f);
                z.flipMap.push_back(s);
            }
            // A zone of the baffle's name is replaced in place.
            auto it = std::find_if(ox.faceZones.begin(), ox.faceZones.end(),
                                   [&](const io::Zone& zz) { return zz.name == z.name; });
            if (it != ox.faceZones.end())
                *it = z;
            else
                ox.faceZones.push_back(z);
        }

        // Fields of the start time.
        const fs::path tdir = root / start.name / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        std::error_code ec;
        // controlDict `libs` make their patch types real classes, which
        // write their own form (e.g. wall functions' Cmu, kappa, E) or do
        // more (thermalBaffle builds a region mesh): refused.
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        auto refuseLibraryType = [&](const std::string& cls, const std::string& type, const std::string& where) {
            if (libNames.empty()) return;
            const LibraryPatchType how = libraryPatchType(cls, type, libNames);
            if (how == LibraryPatchType::library || how == LibraryPatchType::unknown)
                io::refuse(kTool, where + ": patch type " + type + " with controlDict libs (its own written form)");
        };
        if (writeFields && fs::is_directory(tdir, ec)) {
            // OpenFOAM 13 reads <field>.orig when <field> is missing (and
            // writes <field>).
            const auto present = fieldsIn(tdir, foundation);
            for (const auto& [file, cls] : present) {
                std::string name = file;
                const bool orig = name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0;
                if (orig) {
                    name.resize(name.size() - 5);
                    if (present.count(name)) continue;
                }
                if (kindOf(cls) != FieldKind::vol)
                    io::refuse(kTool, (tdir / file).string() + ": " + cls + " (only volume fields yet)");
                if (!libNames.empty()) {
                    const io::FieldData lf =
                        io::readField((tdir / file).string(), &extras.patches, &sizes, mesh.nCells);
                    for (const io::PatchFieldData& pp : lf.patches)
                        refuseLibraryType(cls, pp.type, (tdir / file).string());
                    for (const NewPatch& nw : newPatches)
                        if (nw.patchFields.isDict(name))
                            refuseLibraryType(cls, nw.patchFields.subDict(name).getOrDefault<std::string>("type", ""),
                                              (tdir / file).string());
                }
                std::cout << "Reading " << cls << ": " << name << "\n";
                const std::string path = (tdir / file).string();
                const io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells);
                const int nc = f.nComponents;
                const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                const std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                io::FieldData o = f;
                o.patches.clear();
                for (std::size_t p = 0; p < patchNames.size(); ++p) {
                    const Patch& np = out.patches[p];
                    // Cell values next to the faces, and whether a cyclic
                    // patch is the owner half.
                    std::vector<double> pi;
                    for (label i = 0; i < np.size; ++i) {
                        const label c = out.owner[static_cast<std::size_t>(np.start + i)];
                        for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                    }
                    io::PatchFieldData pd;
                    pd.name = np.name;
                    if (p < mesh.patches.size()) {
                        pd = f.patches[p];
                        // As OpenFOAM reads it (values it constructs on the
                        // original faces), before faces come or go.
                        {
                            std::vector<double> piOrig;
                            for (label i = 0; i < mesh.patches[p].size; ++i) {
                                const label c = mesh.owner[static_cast<std::size_t>(mesh.patches[p].start + i)];
                                for (int k = 0; k < nc; ++k)
                                    piOrig.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                            }
                            writtenForm(pd, piOrig, nc, mesh.patches[p].size, true, wo, path + ": patch " + np.name,
                                        kTool);
                        }
                        const io::Dictionary srcDict = pd.dict;
                        const bool grew = static_cast<label>(byPatch[p].size()) != mesh.patches[p].size ||
                                          std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                      [](const BFace& bf) { return bf.baffle >= 0; });
                        if (grew) {
                            // Faces added to an existing patch take their
                            // cell's value; other uniform entries stay as
                            // they are.
                            const bool added = std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                           [](const BFace& bf) { return bf.baffle >= 0; });
                            for (const io::Entry* e : srcDict.entries()) {
                                if (e->isDict()) continue;
                                const io::TokenList& t = e->stream();
                                const bool isValue = e->keyword() == "value";
                                if (t.empty() || !(t[0].isWord("nonuniform") || (isValue && t[0].isWord("uniform"))))
                                    continue;
                                int enc = nc;
                                if (t[0].isWord("nonuniform") && t.size() > 1) enc = listComponents(t[1]);
                                if (enc == 0 || (!isValue && added))
                                    io::refuse(kTool, path + ": patch " + np.name + ": nonuniform " + e->keyword() +
                                                          " on a patch that receives baffle faces");
                                const std::vector<double> full = io::readPatchEntry(
                                    srcDict, e->keyword(), enc, static_cast<std::size_t>(mesh.patches[p].size));
                                std::vector<double> v;
                                for (std::size_t i = 0; i < byPatch[p].size(); ++i) {
                                    const BFace& bf = byPatch[p][i];
                                    const label li = bf.baffle >= 0 ? -1 : bf.orig - mesh.patches[p].start;
                                    for (int k = 0; k < enc; ++k)
                                        v.push_back(
                                            li < 0 ? pi[i * static_cast<std::size_t>(nc) + static_cast<std::size_t>(k)]
                                                   : full[static_cast<std::size_t>(li * enc + k)]);
                                }
                                const char* et = enc == 1   ? "scalar"
                                                 : enc == 3 ? "vector"
                                                 : enc == 6 ? "symmTensor"
                                                            : "tensor";
                                pd.dict.setText(e->keyword(),
                                                v.empty() ? listText(v, enc, et, wo) : entryText(v, enc, et, wo));
                                if (isValue) {
                                    pd.value = v;
                                    pd.valueUniform = false;
                                }
                            }
                        }
                    } else {
                        const NewPatch& nw = newPatches[p - mesh.patches.size()];
                        if (nw.patchFields.isDict(name)) {
                            pd.dict = nw.patchFields.subDict(name);
                            pd.type = pd.dict.get<std::string>("type");
                            if (nw.fieldGroup && !finiteVolumeTypes().count(pd.type) &&
                                !pd.dict.findEntry("coupleGroup", false, false)) {
                                // Generic patch fields (e.g. wall functions) write the
                                // coupleGroup createBaffles gives them.
                                // (dictionary::set appends it; generic fields write
                                // their entries in order, then value.)
                                io::Dictionary dd;
                                for (const io::Entry* e : pd.dict.entries()) {
                                    if (e->keyword() == "value") continue;
                                    if (e->isDict())
                                        dd.set(e->keyword(), e->dict());
                                    else
                                        dd.set(e->keyword(), e->stream());
                                }
                                dd.setText("coupleGroup", nw.baffle);
                                if (const io::Entry* v = pd.dict.findEntry("value", false, false))
                                    dd.set("value", v->stream());
                                pd.dict = std::move(dd);
                            }
                            pd.hasValue = pd.dict.findEntry("value", false, false) != nullptr;
                            if (pd.hasValue) {
                                pd.value = io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(np.size));
                                pd.valueUniform = false;
                            }
                        } else if (io::isConstraintPatchType(np.type)) {
                            pd.type = np.type;
                            pd.dict.setText("type", np.type);
                        } else {
                            pd.type = "calculated";
                            pd.dict.setText("type", "calculated");
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value.assign(static_cast<std::size_t>(np.size * nc), 0.0);
                            pd.dict.setText("value", np.size > 0 ? entryText(pd.value, nc, ltype, wo)
                                                                 : listText(pd.value, nc, ltype, wo));
                        }
                    }
                    bool owner = true;
                    if (const io::Entry* e = infos[p].dict.findEntry("neighbourPatch", false, false))
                        if (e->isStream() && !e->stream().empty())
                            for (std::size_t q = 0; q < patchNames.size(); ++q)
                                if (patchNames[q] == e->stream()[0].text) owner = p < q;
                    writtenForm(pd, pi, nc, np.size, owner, wo, path + ": patch " + np.name, kTool);
                    o.patches.push_back(std::move(pd));
                }
                fields.emplace_back(name, std::move(o));
            }
        }

        // After converting boundary faces, patches left without faces go.
        if (movedBoundary) {
            std::cout << "\nRemoving zero-sized patches:\n";
            std::vector<char> keep;
            for (const Patch& p : out.patches) keep.push_back(p.size > 0);
            auto filter = [&](auto& v) {
                std::size_t j = 0;
                for (std::size_t i = 0; i < v.size(); ++i)
                    if (keep[i]) {
                        if (i != j) v[j] = std::move(v[i]);
                        ++j;
                    }
                v.resize(j);
            };
            for (std::size_t i = 0; i < out.patches.size(); ++i)
                if (!keep[i])
                    std::cout << "    " << out.patches[i].name << " type " << out.patches[i].type << " at position "
                              << i << "\n";
            filter(out.patches);
            filter(ox.patches);
            for (auto& [name, f] : fields) filter(f.patches);
        }

        // Write.
        fs::path outDir;
        std::string location, timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to " << timeName << "\n";
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (foundation) {
            // OpenFOAM 13's zone files; none for an empty list.
            const std::pair<std::vector<io::Zone>*, std::array<const char*, 3>> zl[] = {
                {&ox.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
                {&ox.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
                {&ox.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
            for (const auto& [zs, n] : zl)
                if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], wo, location, true);
        } else if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (!foundation && ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (!foundation && ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (overwrite) fs::remove_all(fs::path(pmDir) / "sets", ec);
        const fs::path fdir = root / timeName / regionPath;
        fs::create_directories(fdir, ec);
        for (const auto& [name, f] : fields)
            io::writeField((fdir / name).string(), f, (fs::path(timeName) / regionPath).string(), wo);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createBaffles):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
