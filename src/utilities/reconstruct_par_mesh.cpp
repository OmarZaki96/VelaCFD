// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela reconstructParMesh`: joins the processor meshes of a decomposed case
// into one mesh by geometric matching of their processor faces, and writes
// the processor addressing so that reconstructPar can join the fields, as
// OpenFOAM v1912's reconstructParMesh does. The merged mesh is numbered as
// v1912 numbers it:
//  - every processor mesh is first renumbered on its own (internal faces in
//    upper-triangular order), then the meshes are merged pairwise in a tree
//    (0+1, 2+3, ..., then 0+2, 4+6, ..., then 0+4, ...);
//  - in each merge the cells are the first mesh's, then the second's; the
//    points are those on the matched faces (in the order they first appear
//    on the first mesh's matched faces), then the other points of the first
//    mesh, then those of the second; the matched faces become internal
//    faces with the first mesh's vertex order and owner; the internal faces
//    are then put in upper-triangular order (by lower cell, then higher
//    cell);
//  - matched faces are the faces of the first mesh's processor patches to a
//    processor of the second mesh and the second mesh's patches named
//    procBoundary<added>to<merged>; with -fullMatch every boundary face of
//    the second mesh whose centre is within the matching distance of a
//    boundary face centre of the first mesh;
//  - patches are the first mesh's then the second's new ones (by name);
//    processor patches left without faces are removed; each patch holds the
//    first mesh's faces, then the second's;
//  - zones are merged by name, members sorted and without duplicates.
// The matching distance is -mergeTol (default 1e-7) times the size of the
// bounding box of all processor points.
#include "vela/utilities/reconstruct_par_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "field_files.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/utilities/decompose_par.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "reconstructParMesh";

using P3 = std::array<double, 3>;

struct MPatch {
    std::string name, type;
    label start = 0, size = 0;
    io::Dictionary dict;
};

struct Mesh {
    std::vector<P3> pts;
    std::vector<std::vector<label>> faces;
    std::vector<label> own, nei;  // nei: internal faces only
    label nCells = 0;
    std::vector<MPatch> patches;
    std::vector<io::Zone> cellZones, faceZones, pointZones;
    label nInternal() const { return static_cast<label>(nei.size()); }
    label nFaces() const { return static_cast<label>(faces.size()); }
    label whichPatch(label f) const {
        for (std::size_t p = 0; p < patches.size(); ++p)
            if (f >= patches[p].start && f < patches[p].start + patches[p].size) return static_cast<label>(p);
        return -1;
    }
};

// (OpenFOAM 13's nonConformalProcessorCyclic patches have no faces of their
// own: they go with the processor patches.)
bool isProcessorType(const std::string& t) {
    return t == "processor" || t == "processorCyclic" || t == "nonConformalProcessorCyclic";
}

P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double magSqr(const P3& a) { return a[0] * a[0] + a[1] * a[1] + a[2] * a[2]; }

// Face centre as OpenFOAM computes it (triangle fan about the point average,
// area weighted; the plain average for triangles and degenerate faces).
P3 faceCentre(const std::vector<label>& f, const std::vector<P3>& pts) {
    const std::size_t n = f.size();
    P3 avg{0, 0, 0};
    for (label v : f)
        for (int k = 0; k < 3; ++k) avg[k] += pts[static_cast<std::size_t>(v)][k];
    for (int k = 0; k < 3; ++k) avg[k] /= static_cast<double>(n);
    if (n == 3) return avg;
    P3 sumN{0, 0, 0}, sumAc{0, 0, 0};
    double sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const P3& a = pts[static_cast<std::size_t>(f[i])];
        const P3& b = pts[static_cast<std::size_t>(f[(i + 1) % n])];
        const P3 c{a[0] + b[0] + avg[0], a[1] + b[1] + avg[1], a[2] + b[2] + avg[2]};
        const P3 u = sub(b, a), w = sub(avg, a);
        const P3 nn{u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
        sumN = {sumN[0] + nn[0], sumN[1] + nn[1], sumN[2] + nn[2]};
        const double a2 = std::sqrt(magSqr(nn));
        sumA += a2;
        for (int k = 0; k < 3; ++k) sumAc[k] += a2 * c[k];
    }
    if (sumA < 1e-300) return avg;
    return {sumAc[0] / (3 * sumA), sumAc[1] / (3 * sumA), sumAc[2] / (3 * sumA)};
}

P3 pointAverage(const std::vector<label>& f, const std::vector<P3>& pts) {
    P3 avg{0, 0, 0};
    for (label v : f)
        for (int k = 0; k < 3; ++k) avg[k] += pts[static_cast<std::size_t>(v)][k];
    for (int k = 0; k < 3; ++k) avg[k] /= static_cast<double>(f.size());
    return avg;
}

// For every point of `a` the nearest point of `b` within `tol` (-1 if none).
std::vector<label> matchPoints(const std::vector<P3>& a, const std::vector<P3>& b, double tol) {
    std::vector<label> out(a.size(), -1);
    if (b.empty()) return out;
    const double h = std::max(tol, 1e-300);
    auto key = [&](const P3& p, int dx, int dy, int dz) {
        const long long i = static_cast<long long>(std::floor(p[0] / h)) + dx;
        const long long j = static_cast<long long>(std::floor(p[1] / h)) + dy;
        const long long k = static_cast<long long>(std::floor(p[2] / h)) + dz;
        return std::array<long long, 3>{i, j, k};
    };
    struct Hash {
        std::size_t operator()(const std::array<long long, 3>& k) const {
            return std::hash<long long>()(k[0] * 73856093LL ^ k[1] * 19349663LL ^ k[2] * 83492791LL);
        }
    };
    std::unordered_map<std::array<long long, 3>, std::vector<label>, Hash> grid;
    for (std::size_t j = 0; j < b.size(); ++j) grid[key(b[j], 0, 0, 0)].push_back(static_cast<label>(j));
    for (std::size_t i = 0; i < a.size(); ++i) {
        double best = tol * tol;
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz) {
                    const auto it = grid.find(key(a[i], dx, dy, dz));
                    if (it == grid.end()) continue;
                    for (label j : it->second) {
                        const double d = magSqr(sub(a[i], b[static_cast<std::size_t>(j)]));
                        if (d <= best && (out[i] < 0 || d < best)) {
                            best = d;
                            out[i] = j;
                        }
                    }
                }
    }
    return out;
}

// A set of mesh faces as a patch: local points in order of first appearance.
struct LocalPatch {
    std::vector<label> meshPoints;
    std::vector<std::vector<label>> localFaces;
    std::vector<P3> localPoints;
};

LocalPatch localPatch(const Mesh& m, const std::vector<label>& faces) {
    LocalPatch lp;
    std::unordered_map<label, label> toLocal;
    for (label f : faces) {
        std::vector<label> lf;
        for (label v : m.faces[static_cast<std::size_t>(f)]) {
            auto [it, isNew] = toLocal.emplace(v, static_cast<label>(lp.meshPoints.size()));
            if (isNew) {
                lp.meshPoints.push_back(v);
                lp.localPoints.push_back(m.pts[static_cast<std::size_t>(v)]);
            }
            lf.push_back(it->second);
        }
        lp.localFaces.push_back(std::move(lf));
    }
    return lp;
}

struct AddMaps {
    std::vector<label> from0Points, from0Faces, from0Patches;
    std::vector<label> from1Points, from1Faces, from1Patches;
    label cellOffset = 0;
};

// Merge zones of one kind by name: m0's names, then m1's new ones; members
// mapped, sorted, without duplicates (the first flip seen kept).
void mergeZones(const std::vector<io::Zone>& z0, const std::vector<io::Zone>& z1, const std::vector<label>& map0,
                const std::vector<label>& map1, bool faces, const std::vector<label>& allOwner,
                const std::vector<label>& own0, const std::vector<label>& own1, label cellOffset,
                std::vector<io::Zone>& out) {
    std::vector<std::map<label, bool>> members;
    auto zoneIndex = [&](const io::Zone& z) {
        for (std::size_t k = 0; k < out.size(); ++k)
            if (out[k].name == z.name) return k;
        out.push_back({z.name, z.type, {}, {}});
        members.emplace_back();
        return out.size() - 1;
    };
    std::vector<std::size_t> idx0, idx1;
    for (const io::Zone& z : z0) idx0.push_back(zoneIndex(z));
    for (const io::Zone& z : z1) idx1.push_back(zoneIndex(z));
    auto put = [&](const io::Zone& z, std::size_t k, const std::vector<label>& map, const std::vector<label>* own,
                   label off) {
        for (std::size_t i = 0; i < z.labels.size(); ++i) {
            const label l = z.labels[i];
            const label n = map.empty() ? l + off : map[static_cast<std::size_t>(l)];
            if (n < 0) continue;
            bool flip = i < z.flipMap.size() && z.flipMap[i];
            if (faces && (*own)[static_cast<std::size_t>(l)] + off != allOwner[static_cast<std::size_t>(n)])
                flip = !flip;
            members[k].emplace(n, flip);
        }
    };
    for (std::size_t i = 0; i < z0.size(); ++i) put(z0[i], idx0[i], map0, &own0, 0);
    for (std::size_t i = 0; i < z1.size(); ++i) put(z1[i], idx1[i], map1, &own1, faces ? cellOffset : 0);
    for (std::size_t k = 0; k < out.size(); ++k)
        for (const auto& [l, f] : members[k]) {
            out[k].labels.push_back(l);
            if (faces) out[k].flipMap.push_back(f);
        }
}

// polyMeshAdder::add for faces that match one to one: m1 is added to m0;
// masterFaces (of m0) and slaveFaces (of m1) are the faces to couple.
// paired (OpenFOAM 13 faceCoupleInfo): masterFaces[i] couples with
// slaveFaces[i], the slave face's points running backwards from the same
// first point; no geometry is compared.
AddMaps addMesh(Mesh& m0, const Mesh& m1, const std::vector<label>& masterFaces, const std::vector<label>& slaveFaces,
                double tol, bool paired = false) {
    if (masterFaces.size() != slaveFaces.size())
        throw std::runtime_error("processor faces do not match: " + std::to_string(masterFaces.size()) + " against " +
                                 std::to_string(slaveFaces.size()) + " faces");
    // Cut faces = the master faces; match the slave faces to them.
    const LocalPatch mp = localPatch(m0, masterFaces);
    const LocalPatch sp = localPatch(m1, slaveFaces);
    const std::size_t nCut = masterFaces.size();
    std::vector<label> cutToSlave;
    if (paired) {
        for (std::size_t i = 0; i < nCut; ++i) cutToSlave.push_back(static_cast<label>(i));
    } else {
        std::vector<P3> cc, sc;
        for (const auto& f : mp.localFaces) cc.push_back(faceCentre(f, mp.localPoints));
        for (const auto& f : sp.localFaces) sc.push_back(faceCentre(f, sp.localPoints));
        cutToSlave = matchPoints(cc, sc, tol);
        if (std::find(cutToSlave.begin(), cutToSlave.end(), -1) != cutToSlave.end()) {
            std::vector<P3> ca, sa;
            for (const auto& f : mp.localFaces) ca.push_back(pointAverage(f, mp.localPoints));
            for (const auto& f : sp.localFaces) sa.push_back(pointAverage(f, sp.localPoints));
            const std::vector<label> alt = matchPoints(ca, sa, tol);
            for (std::size_t i = 0; i < nCut; ++i) cutToSlave[i] = std::max(cutToSlave[i], alt[i]);
            if (std::find(cutToSlave.begin(), cutToSlave.end(), -1) != cutToSlave.end())
                throw std::runtime_error(
                    "Did not match all of the master faces to the slave faces within the matching distance; "
                    "try a larger -mergeTol");
        }
    }
    // Slave points to cut points through the matched faces (opposite
    // orientation), merging cut points that meet the same slave point.
    std::vector<label> slaveToCut(sp.localPoints.size(), -1);
    std::vector<label> cutToCompact(mp.localPoints.size(), -1), compactToCut;
    {
        std::vector<const std::vector<label>*> cutOfSlave(sp.localFaces.size(), nullptr);
        for (std::size_t i = 0; i < nCut; ++i) cutOfSlave[static_cast<std::size_t>(cutToSlave[i])] = &mp.localFaces[i];
        std::vector<label> region(mp.localPoints.size(), -1), regionMaster;
        const double tol2 = tol * tol;
        for (std::size_t j = 0; j < sp.localFaces.size(); ++j) {
            const std::vector<label>& pf = sp.localFaces[j];
            if (!cutOfSlave[j]) throw std::runtime_error("processor face without a match");
            const std::vector<label>& cf = *cutOfSlave[j];
            const std::size_t n = pf.size();
            if (cf.size() != n) throw std::runtime_error("Different sizes for supposedly matching faces");
            long start = paired ? 0 : -1;
            for (std::size_t s = 0; s < n && start < 0; ++s) {
                bool ok = true;
                std::size_t a = s, b = 0;
                for (std::size_t k = 0; k < n; ++k) {
                    if (magSqr(sub(sp.localPoints[static_cast<std::size_t>(pf[a])],
                                   mp.localPoints[static_cast<std::size_t>(cf[b])])) > tol2) {
                        ok = false;
                        break;
                    }
                    a = (a + 1) % n;
                    b = (b + n - 1) % n;
                }
                if (ok) start = static_cast<long>(s);
            }
            if (start < 0) throw std::runtime_error("No unique match between two processor faces");
            std::size_t a = static_cast<std::size_t>(start);
            for (std::size_t k = 0; k < n; ++k) {
                const label c = cf[k];
                const std::size_t pp = static_cast<std::size_t>(pf[a]);
                if (slaveToCut[pp] == -1) {
                    slaveToCut[pp] = c;
                } else if (slaveToCut[pp] != c) {
                    const label other = slaveToCut[pp];
                    if (region[static_cast<std::size_t>(other)] != -1) {
                        const label r = region[static_cast<std::size_t>(other)];
                        region[static_cast<std::size_t>(c)] = r;
                        regionMaster[static_cast<std::size_t>(r)] =
                            std::min(regionMaster[static_cast<std::size_t>(r)], c);
                    } else {
                        const label r = static_cast<label>(regionMaster.size());
                        regionMaster.push_back(std::min(c, other));
                        region[static_cast<std::size_t>(c)] = r;
                        region[static_cast<std::size_t>(other)] = r;
                    }
                }
                a = (a + n - 1) % n;
            }
        }
        for (std::size_t i = 0; i < region.size(); ++i) {
            if (region[i] == -1) {
                cutToCompact[i] = static_cast<label>(compactToCut.size());
                compactToCut.push_back(static_cast<label>(i));
            } else {
                const label m = regionMaster[static_cast<std::size_t>(region[i])];
                if (cutToCompact[static_cast<std::size_t>(m)] == -1) {
                    cutToCompact[static_cast<std::size_t>(m)] = static_cast<label>(compactToCut.size());
                    compactToCut.push_back(m);
                }
                cutToCompact[i] = cutToCompact[static_cast<std::size_t>(m)];
            }
        }
        for (label& s : slaveToCut)
            if (s >= 0) s = cutToCompact[static_cast<std::size_t>(s)];
    }

    AddMaps M;
    M.cellOffset = m0.nCells;
    // Points: cut points, then m0's other points, then m1's.
    std::vector<P3> allPts;
    M.from0Points.assign(m0.pts.size(), -1);
    M.from1Points.assign(m1.pts.size(), -1);
    for (std::size_t c = 0; c < compactToCut.size(); ++c)
        allPts.push_back(mp.localPoints[static_cast<std::size_t>(compactToCut[c])]);
    for (std::size_t i = 0; i < mp.meshPoints.size(); ++i)
        M.from0Points[static_cast<std::size_t>(mp.meshPoints[i])] = cutToCompact[i];
    for (std::size_t i = 0; i < sp.meshPoints.size(); ++i)
        if (slaveToCut[i] >= 0) M.from1Points[static_cast<std::size_t>(sp.meshPoints[i])] = slaveToCut[i];
    for (std::size_t p = 0; p < m0.pts.size(); ++p)
        if (M.from0Points[p] == -1) {
            M.from0Points[p] = static_cast<label>(allPts.size());
            allPts.push_back(m0.pts[p]);
        }
    for (std::size_t p = 0; p < m1.pts.size(); ++p)
        if (M.from1Points[p] == -1) {
            M.from1Points[p] = static_cast<label>(allPts.size());
            allPts.push_back(m1.pts[p]);
        }

    // Patches by name (m0's, then m1's new ones).
    std::vector<std::string> names, types;
    for (const MPatch& p : m0.patches) {
        names.push_back(p.name);
        types.push_back(p.type);
    }
    std::vector<label> from1ToAll(m1.patches.size());
    for (std::size_t q = 0; q < m1.patches.size(); ++q) {
        const auto it = std::find(names.begin(), names.end(), m1.patches[q].name);
        if (it == names.end()) {
            from1ToAll[q] = static_cast<label>(names.size());
            names.push_back(m1.patches[q].name);
            types.push_back(m1.patches[q].type);
        } else if (types[static_cast<std::size_t>(it - names.begin())] == m1.patches[q].type) {
            from1ToAll[q] = static_cast<label>(it - names.begin());
        } else {
            io::refuse(kTool, "patch " + m1.patches[q].name + " has another type on another processor");
        }
    }
    std::vector<label> allTo1(names.size(), -1);
    for (std::size_t q = 0; q < from1ToAll.size(); ++q)
        allTo1[static_cast<std::size_t>(from1ToAll[q])] = static_cast<label>(q);

    // Faces.
    std::vector<std::vector<label>> allFaces;
    std::vector<label> allOwn, allNei;
    M.from0Faces.assign(m0.faces.size(), -1);
    M.from1Faces.assign(m1.faces.size(), -1);
    auto renum = [](const std::vector<label>& map, const std::vector<label>& f) {
        std::vector<label> r(f.size());
        for (std::size_t k = 0; k < f.size(); ++k) r[k] = map[static_cast<std::size_t>(f[k])];
        return r;
    };
    for (label f = 0; f < m0.nInternal(); ++f) {
        M.from0Faces[static_cast<std::size_t>(f)] = static_cast<label>(allFaces.size());
        allFaces.push_back(renum(M.from0Points, m0.faces[static_cast<std::size_t>(f)]));
        allOwn.push_back(m0.own[static_cast<std::size_t>(f)]);
        allNei.push_back(m0.nei[static_cast<std::size_t>(f)]);
    }
    for (std::size_t i = 0; i < nCut; ++i) {
        const label f0 = masterFaces[i];
        const label f1 = slaveFaces[static_cast<std::size_t>(cutToSlave[i])];
        const label here = static_cast<label>(allFaces.size());
        if (M.from0Faces[static_cast<std::size_t>(f0)] == -1) M.from0Faces[static_cast<std::size_t>(f0)] = here;
        if (M.from1Faces[static_cast<std::size_t>(f1)] == -1) M.from1Faces[static_cast<std::size_t>(f1)] = here;
        std::vector<label> cf;
        for (label lv : mp.localFaces[i]) cf.push_back(cutToCompact[static_cast<std::size_t>(lv)]);
        allFaces.push_back(std::move(cf));
        allOwn.push_back(m0.own[static_cast<std::size_t>(f0)]);
        allNei.push_back(m1.own[static_cast<std::size_t>(f1)] + m0.nCells);
    }
    for (label f = 0; f < m1.nInternal(); ++f) {
        M.from1Faces[static_cast<std::size_t>(f)] = static_cast<label>(allFaces.size());
        allFaces.push_back(renum(M.from1Points, m1.faces[static_cast<std::size_t>(f)]));
        allOwn.push_back(m1.own[static_cast<std::size_t>(f)] + m0.nCells);
        allNei.push_back(m1.nei[static_cast<std::size_t>(f)] + m0.nCells);
    }
    const label nInternal = static_cast<label>(allFaces.size());
    std::vector<label> count(names.size(), 0);
    for (std::size_t a = 0; a < names.size(); ++a) {
        if (a < m0.patches.size()) {
            const MPatch& pp = m0.patches[a];
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                if (M.from0Faces[static_cast<std::size_t>(f)] == -1) {
                    M.from0Faces[static_cast<std::size_t>(f)] = static_cast<label>(allFaces.size());
                    allFaces.push_back(renum(M.from0Points, m0.faces[static_cast<std::size_t>(f)]));
                    allOwn.push_back(m0.own[static_cast<std::size_t>(f)]);
                    ++count[a];
                }
        }
        if (allTo1[a] != -1) {
            const MPatch& pp = m1.patches[static_cast<std::size_t>(allTo1[a])];
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                if (M.from1Faces[static_cast<std::size_t>(f)] == -1) {
                    M.from1Faces[static_cast<std::size_t>(f)] = static_cast<label>(allFaces.size());
                    allFaces.push_back(renum(M.from1Points, m1.faces[static_cast<std::size_t>(f)]));
                    allOwn.push_back(m1.own[static_cast<std::size_t>(f)] + m0.nCells);
                    ++count[a];
                }
        }
    }
    const label nCells = m0.nCells + m1.nCells;

    // Upper-triangular order of the internal faces: cell by cell, the faces
    // to higher cells sorted by that cell (cell faces: owned ones, then
    // neighboured ones, in face order; stable sort).
    std::vector<label> oldToNew(allFaces.size(), -1);
    {
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
        for (std::size_t f = 0; f < allOwn.size(); ++f)
            cellFaces[static_cast<std::size_t>(allOwn[f])].push_back(static_cast<label>(f));
        for (std::size_t f = 0; f < allNei.size(); ++f)
            cellFaces[static_cast<std::size_t>(allNei[f])].push_back(static_cast<label>(f));
        label next = 0;
        for (label c = 0; c < nCells; ++c) {
            std::vector<std::pair<label, label>> nb;  // (higher cell, face)
            for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                if (f >= nInternal) continue;
                label o = allNei[static_cast<std::size_t>(f)];
                if (o == c) o = allOwn[static_cast<std::size_t>(f)];
                if (c < o) nb.emplace_back(o, f);
            }
            std::stable_sort(nb.begin(), nb.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            for (const auto& [o, f] : nb) oldToNew[static_cast<std::size_t>(f)] = next++;
        }
        if (next != nInternal) throw std::runtime_error("internal face numbering failed");
        for (std::size_t f = static_cast<std::size_t>(nInternal); f < allFaces.size(); ++f)
            oldToNew[f] = static_cast<label>(f);
    }
    std::vector<std::vector<label>> faces(allFaces.size());
    std::vector<label> own(allFaces.size()), nei(static_cast<std::size_t>(nInternal));
    for (std::size_t f = 0; f < allFaces.size(); ++f) {
        const std::size_t n = static_cast<std::size_t>(oldToNew[f]);
        faces[n] = std::move(allFaces[f]);
        own[n] = allOwn[f];
        if (f < static_cast<std::size_t>(nInternal)) nei[n] = allNei[f];
    }
    for (label& f : M.from0Faces)
        if (f >= 0) f = oldToNew[static_cast<std::size_t>(f)];
    for (label& f : M.from1Faces)
        if (f >= 0) f = oldToNew[static_cast<std::size_t>(f)];

    // Zones.
    std::vector<io::Zone> cz, fz, pz;
    mergeZones(m0.pointZones, m1.pointZones, M.from0Points, M.from1Points, false, own, m0.own, m1.own, 0, pz);
    mergeZones(m0.faceZones, m1.faceZones, M.from0Faces, M.from1Faces, true, own, m0.own, m1.own, m0.nCells, fz);
    {  // cells: m0's unchanged, m1's offset
        std::vector<label> c0(static_cast<std::size_t>(m0.nCells)), c1(static_cast<std::size_t>(m1.nCells));
        for (label c = 0; c < m0.nCells; ++c) c0[static_cast<std::size_t>(c)] = c;
        for (label c = 0; c < m1.nCells; ++c) c1[static_cast<std::size_t>(c)] = c + m0.nCells;
        mergeZones(m0.cellZones, m1.cellZones, c0, c1, false, own, m0.own, m1.own, 0, cz);
    }

    // Patches: drop processor patches left without faces.
    std::vector<MPatch> patches;
    M.from0Patches.assign(m0.patches.size(), -1);
    M.from1Patches.assign(m1.patches.size(), -1);
    label start = nInternal;
    for (std::size_t a = 0; a < m0.patches.size(); ++a) {
        if (count[a] == 0 && isProcessorType(m0.patches[a].type)) continue;
        MPatch np = m0.patches[a];
        np.start = start;
        np.size = count[a];
        start += count[a];
        M.from0Patches[a] = static_cast<label>(patches.size());
        if (allTo1[a] != -1) M.from1Patches[static_cast<std::size_t>(allTo1[a])] = static_cast<label>(patches.size());
        patches.push_back(std::move(np));
    }
    for (std::size_t q = 0; q < m1.patches.size(); ++q) {
        const std::size_t a = static_cast<std::size_t>(from1ToAll[q]);
        if (a < m0.patches.size()) continue;
        if (count[a] == 0 && isProcessorType(m1.patches[q].type)) continue;
        MPatch np = m1.patches[q];
        np.start = start;
        np.size = count[a];
        start += count[a];
        M.from1Patches[q] = static_cast<label>(patches.size());
        patches.push_back(std::move(np));
    }

    m0.pts = std::move(allPts);
    m0.faces = std::move(faces);
    m0.own = std::move(own);
    m0.nei = std::move(nei);
    m0.nCells = nCells;
    m0.patches = std::move(patches);
    m0.cellZones = std::move(cz);
    m0.faceZones = std::move(fz);
    m0.pointZones = std::move(pz);
    return M;
}

// Faces of m0's processor patches whose name ends in to<p> for p in
// [addStart, addEnd), and m1's patches named procBoundary<p>to<q>, p in
// [addStart, addEnd), q in [masterStart, masterEnd); both in patch order.
void processorFaces(const Mesh& m0, int masterStart, int masterEnd, const Mesh& m1, int addStart, int addEnd,
                    std::vector<label>& masterFaces, std::vector<label>& addFaces) {
    for (const MPatch& pp : m0.patches) {
        if (!isProcessorType(pp.type)) continue;
        for (int p = addStart; p < addEnd; ++p) {
            const std::string s = "to" + std::to_string(p);
            if (pp.name.size() >= s.size() && pp.name.compare(pp.name.size() - s.size(), s.size(), s) == 0) {
                for (label f = pp.start; f < pp.start + pp.size; ++f) masterFaces.push_back(f);
                break;
            }
        }
    }
    for (const MPatch& pp : m1.patches) {
        if (!isProcessorType(pp.type)) continue;
        bool connected = false;
        for (int q = masterStart; q < masterEnd && !connected; ++q)
            for (int p = addStart; p < addEnd; ++p)
                if (pp.name == "procBoundary" + std::to_string(p) + "to" + std::to_string(q)) {
                    connected = true;
                    break;
                }
        if (connected)
            for (label f = pp.start; f < pp.start + pp.size; ++f) addFaces.push_back(f);
    }
}

// OpenFOAM 13 domainDecomposition::determineCoupledFaces: for each master
// processor, each added processor: the faces of master patch
// procBoundary<m>to<a> and of added patch procBoundary<a>to<m>.
void processorFaces13(const Mesh& m0, int masterStart, int masterEnd, const Mesh& m1, int addStart, int addEnd,
                      std::vector<label>& masterFaces, std::vector<label>& addFaces) {
    auto find = [](const Mesh& m, const std::string& name) -> const MPatch* {
        for (const MPatch& pp : m.patches)
            if (pp.name == name) return &pp;
        return nullptr;
    };
    for (int mp = masterStart; mp < masterEnd; ++mp)
        for (int ap = addStart; ap < addEnd; ++ap) {
            const std::string mName = "procBoundary" + std::to_string(mp) + "to" + std::to_string(ap);
            const std::string aName = "procBoundary" + std::to_string(ap) + "to" + std::to_string(mp);
            const MPatch* m = find(m0, mName);
            const MPatch* a = find(m1, aName);
            if (m && a) {
                for (label f = m->start; f < m->start + m->size; ++f) masterFaces.push_back(f);
                for (label f = a->start; f < a->start + a->size; ++f) addFaces.push_back(f);
            } else if (m || a) {
                throw std::runtime_error("Patch " + (m ? mName : aName) + " found on processor " +
                                         std::to_string(m ? mp : ap) + " but corresponding patch " +
                                         (m ? aName : mName) + " missing on processor " + std::to_string(m ? ap : mp));
            }
        }
}

// -fullMatch: every boundary face of m1 whose centre matches a boundary face
// centre of m0 (m0's faces in the order of m1's).
void fullMatchFaces(const Mesh& m0, const Mesh& m1, double tol, std::vector<label>& masterFaces,
                    std::vector<label>& addFaces) {
    if (m0.faces.empty() || m1.faces.empty()) return;
    std::vector<P3> c0, c1;
    for (label f = m0.nInternal(); f < m0.nFaces(); ++f)
        c0.push_back(faceCentre(m0.faces[static_cast<std::size_t>(f)], m0.pts));
    for (label f = m1.nInternal(); f < m1.nFaces(); ++f)
        c1.push_back(faceCentre(m1.faces[static_cast<std::size_t>(f)], m1.pts));
    const std::vector<label> from1To0 = matchPoints(c1, c0, tol);
    for (std::size_t i = 0; i < from1To0.size(); ++i)
        if (from1To0[i] != -1) {
            addFaces.push_back(static_cast<label>(i) + m1.nInternal());
            masterFaces.push_back(from1To0[i] + m0.nInternal());
        }
}

std::vector<P3> readPointsDouble(const fs::path& dir) {
    std::string resolved;
    io::Lexer lx(io::readFileContents((dir / "points").string(), &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    const std::vector<double> xyz = lx.readScalarList(3);
    std::vector<P3> pts(xyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    return pts;
}

Mesh readMesh(const fs::path& dir) {
    io::MeshExtras ex;
    // OpenFOAM 13 non-conformal couples keep their patches as they are (not
    // the cyclicAMI pair a solver without the stitch runs them as).
    struct StitchScope {
        StitchScope() {
            allowMovingNonConformalStitch(true);
            allowDecomposedNonConformalStitch(true);
        }
        ~StitchScope() {
            allowMovingNonConformalStitch(false);
            allowDecomposedNonConformalStitch(false);
        }
    } stitchScope;
    const PolyMesh pm = io::readPolyMesh(dir.string(), &ex, false);
    Mesh m;
    m.pts = readPointsDouble(dir);
    m.nCells = pm.nCells;
    for (label f = 0; f < pm.nFaces(); ++f) {
        const label* v = pm.face(f);
        m.faces.emplace_back(v, v + pm.faceSize(f));
    }
    m.own.assign(pm.owner.begin(), pm.owner.end());
    m.nei.assign(pm.neighbour.begin(), pm.neighbour.end());
    for (std::size_t p = 0; p < pm.patches.size(); ++p)
        m.patches.push_back(
            {pm.patches[p].name, pm.patches[p].type, pm.patches[p].start, pm.patches[p].size, ex.patches[p].dict});
    m.cellZones = ex.cellZones;
    m.faceZones = ex.faceZones;
    m.pointZones = ex.pointZones;
    return m;
}

void writeLabels(const fs::path& path, const std::string& object, const std::string& location,
                 const std::vector<label>& v, const io::WriteOptions& opts) {
    std::string s = io::fileHeader("labelList", location, object, opts);
    io::appendLabelList(s, v.data(), v.size(), opts);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, opts.compress);
}

// OpenFOAM v2412's default reconstructParMesh (no -fullMatch/-procMatch):
// every processor patch is taken as matched face for face with its
// neighbour's (vertex 0 to vertex 0, the neighbour walked backwards) and all
// meshes are added at once (polyMeshAdder in place on processor0):
//  - points: each shared point keeps its lowest global number (processor
//    offset + local), spread through matched faces until nothing changes;
//    the points that keep their own number are the merged mesh's, processor
//    by processor in local order;
//  - cells processor by processor; faces added per processor: internal
//    faces, its owner-side processor faces (lower processor), then the faces
//    of its non-processor patches; then polyTopoChange's upper-triangular
//    order;
//  - zones: processor0's, members by the processor that adds them, sorted;
//    all three zone files are written.
// Refused: processorCyclic, elements in more than one zone, -region.
void reconstruct2412(const fs::path& root, const io::ControlDict& control, int nProcs,
                     const std::vector<std::string>& times, const std::vector<std::string>& regions) {
    const io::WriteOptions wo0 = control.writeOptions();
    const std::string caseName = fs::weakly_canonical(fs::absolute(root)).filename().string();
    std::error_code ec;
    for (const std::string& t : times) {
        std::cout << "Time = " << t << "\n";
        // (the default region is "")
        auto inRegion = [](const fs::path& base, const std::string& r) { return r.empty() ? base : base / r; };
        std::vector<bool> hasMesh(regions.size(), false);
        bool anyMesh = false;
        for (std::size_t ri = 0; ri < regions.size(); ++ri) {
            hasMesh[ri] = io::fileExists((inRegion(root / "processor0" / t, regions[ri]) / "polyMesh/faces").string());
            anyMesh = anyMesh || hasMesh[ri];
        }
        if (!anyMesh) {
            std::cout << "No meshes\n\n";
            continue;
        }
        std::cout << "\n";
        for (std::size_t ri = 0; ri < regions.size(); ++ri) {
            const std::string& region = regions[ri];
            if (!hasMesh[ri]) {
                std::cout << "region=" << (region.empty() ? std::string("region0") : region) << " (no mesh)\n\n";
                continue;
            }
            if (regions.size() > 1) std::cout << "region=" << region << "\n";
            auto procDir = [&](int p) {
                return inRegion(root / ("processor" + std::to_string(p)) / t, region) / "polyMesh";
            };
            const std::size_t np = static_cast<std::size_t>(nProcs);
            std::vector<Mesh> procs(np);
            std::vector<label> nNonProc(np, 0);
            for (std::size_t p = 0; p < np; ++p) {
                procs[p] = readMesh(procDir(static_cast<int>(p)));
                const Mesh& m = procs[p];
                std::size_t k = 0;
                while (k < m.patches.size() && !isProcessorType(m.patches[k].type)) ++k;
                nNonProc[p] = static_cast<label>(k);
                for (std::size_t q = k; q < m.patches.size(); ++q) {
                    if (m.patches[q].type != "processor")
                        io::refuse(kTool, "processor patch " + m.patches[q].name + " of type " + m.patches[q].type);
                }
            }
            for (std::size_t p = 1; p < np; ++p) {
                bool same = nNonProc[p] == nNonProc[0];
                for (label k = 0; same && k < nNonProc[0]; ++k)
                    same = procs[p].patches[static_cast<std::size_t>(k)].name ==
                           procs[0].patches[static_cast<std::size_t>(k)].name;
                if (!same) throw std::runtime_error("Patch names should be identical on all processors.");
                auto names = [](const std::vector<io::Zone>& zs) {
                    std::vector<std::string> v;
                    for (const io::Zone& z : zs) v.push_back(z.name);
                    return v;
                };
                if (names(procs[p].cellZones) != names(procs[0].cellZones) ||
                    names(procs[p].faceZones) != names(procs[0].faceZones) ||
                    names(procs[p].pointZones) != names(procs[0].pointZones))
                    io::refuse(kTool, "processor meshes with different zones");
            }
            const label nGlobal = nNonProc[0];
            auto procNo = [&](const MPatch& pp, const char* key) {
                if (!pp.dict.found(key)) throw std::runtime_error("processor patch " + pp.name + " without " + key);
                return pp.dict.get<label>(key);
            };
            // procPatchPairs.
            std::vector<std::vector<std::array<label, 3>>> pairs(np);  // local patch, remote proc, remote patch
            for (std::size_t p = 0; p < np; ++p) {
                const Mesh& m = procs[p];
                std::vector<label> nNbr(np, 0);
                for (std::size_t q = static_cast<std::size_t>(nNonProc[p]); q < m.patches.size(); ++q) {
                    const MPatch& pp = m.patches[q];
                    const label nbr = procNo(pp, "neighbProcNo");
                    if (nbr < 0 || nbr >= static_cast<label>(np)) throw std::runtime_error("bad neighbProcNo");
                    if (static_cast<label>(p) >= nbr) continue;  // not the owner side
                    const Mesh& nm = procs[static_cast<std::size_t>(nbr)];
                    label index = nNbr[static_cast<std::size_t>(nbr)], nbrPatch = -1;
                    for (std::size_t r = static_cast<std::size_t>(nNonProc[static_cast<std::size_t>(nbr)]);
                         r < nm.patches.size(); ++r)
                        if (procNo(nm.patches[r], "neighbProcNo") == static_cast<label>(p)) {
                            if (index == 0) {
                                nbrPatch = static_cast<label>(r);
                                break;
                            }
                            --index;
                        }
                    if (nbrPatch < 0) throw std::runtime_error("no patch found to processor " + std::to_string(p));
                    if (nm.patches[static_cast<std::size_t>(nbrPatch)].size != pp.size)
                        throw std::runtime_error("processor patch " + pp.name +
                                                 " is not same size as its coupled patch");
                    pairs[p].push_back({static_cast<label>(q), nbr, nbrPatch});
                    pairs[static_cast<std::size_t>(nbr)].push_back(
                        {nbrPatch, static_cast<label>(p), static_cast<label>(q)});
                    ++nNbr[static_cast<std::size_t>(nbr)];
                }
            }
            // patchFacePairs: (local face, remote proc, remote face) in mesh face labels.
            std::vector<std::vector<std::array<label, 3>>> fpairs(np);
            for (std::size_t p = 0; p < np; ++p)
                for (const auto& [lp, rp, rpatch] : pairs[p]) {
                    const MPatch& a = procs[p].patches[static_cast<std::size_t>(lp)];
                    const MPatch& b = procs[static_cast<std::size_t>(rp)].patches[static_cast<std::size_t>(rpatch)];
                    for (label i = 0; i < a.size; ++i) fpairs[p].push_back({a.start + i, rp, b.start + i});
                }
            // compactPoints.
            std::vector<label> offset(np + 1, 0);
            for (std::size_t p = 0; p < np; ++p) offset[p + 1] = offset[p] + static_cast<label>(procs[p].pts.size());
            std::vector<std::vector<label>> pointAddr(np);
            for (std::size_t p = 0; p < np; ++p) {
                pointAddr[p].resize(procs[p].pts.size());
                for (std::size_t i = 0; i < pointAddr[p].size(); ++i)
                    pointAddr[p][i] = offset[p] + static_cast<label>(i);
            }
            for (;;) {
                std::size_t nChanged = 0;
                for (std::size_t p = 0; p < np; ++p)
                    for (const auto& [lf, rp, rf] : fpairs[p]) {
                        const std::vector<label>& f = procs[p].faces[static_cast<std::size_t>(lf)];
                        const std::vector<label>& nf =
                            procs[static_cast<std::size_t>(rp)].faces[static_cast<std::size_t>(rf)];
                        if (nf.size() != f.size()) throw std::runtime_error("matched processor faces differ in size");
                        std::size_t nfp = 0;
                        for (std::size_t fp = 0; fp < f.size(); ++fp) {
                            label& a = pointAddr[p][static_cast<std::size_t>(f[fp])];
                            label& b = pointAddr[static_cast<std::size_t>(rp)][static_cast<std::size_t>(nf[nfp])];
                            if (a < b) {
                                b = a;
                                ++nChanged;
                            } else if (b < a) {
                                a = b;
                                ++nChanged;
                            }
                            nfp = nfp == 0 ? nf.size() - 1 : nfp - 1;
                        }
                    }
                if (nChanged == 0) break;
            }
            std::vector<label> globalToCompact(static_cast<std::size_t>(offset[np]), -1);
            std::vector<std::vector<label>> unique(np);
            label nPoints = 0;
            for (std::size_t p = 0; p < np; ++p)
                for (std::size_t i = 0; i < pointAddr[p].size(); ++i)
                    if (pointAddr[p][i] == offset[p] + static_cast<label>(i)) {
                        globalToCompact[static_cast<std::size_t>(pointAddr[p][i])] = nPoints++;
                        unique[p].push_back(static_cast<label>(i));
                    }
            for (std::size_t p = 0; p < np; ++p)
                for (label& x : pointAddr[p]) x = globalToCompact[static_cast<std::size_t>(x)];
            // Cells.
            std::vector<label> cellOffset(np + 1, 0);
            for (std::size_t p = 0; p < np; ++p) cellOffset[p + 1] = cellOffset[p] + procs[p].nCells;
            // The adder's mesh: points and patches (processor0's, its processor
            // patches stay empty and are removed afterwards).
            PolyMesh base;
            base.nCells = cellOffset[np];
            std::vector<P3> pts(static_cast<std::size_t>(nPoints));
            for (std::size_t p = 0; p < np; ++p)
                for (label i : unique[p])
                    pts[static_cast<std::size_t>(pointAddr[p][static_cast<std::size_t>(i)])] =
                        procs[p].pts[static_cast<std::size_t>(i)];
            for (const P3& x : pts)
                base.points.emplace_back(static_cast<scalar>(x[0]), static_cast<scalar>(x[1]),
                                         static_cast<scalar>(x[2]));
            for (label k = 0; k < nGlobal; ++k) {
                Patch q;
                q.name = procs[0].patches[static_cast<std::size_t>(k)].name;
                q.type = procs[0].patches[static_cast<std::size_t>(k)].type;
                base.patches.push_back(q);
            }
            // Faces in adding order.
            std::vector<TopoFace> faces;
            std::vector<std::vector<label>> faceAdded(np);   // proc face -> added face
            std::vector<std::pair<label, label>> addedFrom;  // added face -> (proc, face)
            for (std::size_t p = 0; p < np; ++p) faceAdded[p].assign(procs[p].faces.size(), -1);
            auto mapFace = [&](std::size_t p, label f) {
                std::vector<label> v;
                for (label x : procs[p].faces[static_cast<std::size_t>(f)])
                    v.push_back(pointAddr[p][static_cast<std::size_t>(x)]);
                return v;
            };
            for (std::size_t p = 0; p < np; ++p) {
                const Mesh& m = procs[p];
                for (label f = 0; f < m.nInternal(); ++f) {
                    TopoFace tf;
                    tf.v = mapFace(p, f);
                    tf.own = cellOffset[p] + m.own[static_cast<std::size_t>(f)];
                    tf.nei = cellOffset[p] + m.nei[static_cast<std::size_t>(f)];
                    tf.master = static_cast<label>(faces.size());
                    faceAdded[p][static_cast<std::size_t>(f)] = static_cast<label>(faces.size());
                    addedFrom.emplace_back(static_cast<label>(p), f);
                    faces.push_back(std::move(tf));
                }
                for (const auto& [lf, rp, rf] : fpairs[p]) {
                    if (static_cast<label>(p) >= rp) continue;
                    TopoFace tf;
                    tf.v = mapFace(p, lf);
                    tf.own = cellOffset[p] + m.own[static_cast<std::size_t>(lf)];
                    tf.nei = cellOffset[static_cast<std::size_t>(rp)] +
                             procs[static_cast<std::size_t>(rp)].own[static_cast<std::size_t>(rf)];
                    tf.master = static_cast<label>(faces.size());
                    faceAdded[p][static_cast<std::size_t>(lf)] = static_cast<label>(faces.size());
                    faceAdded[static_cast<std::size_t>(rp)][static_cast<std::size_t>(rf)] =
                        static_cast<label>(faces.size());
                    addedFrom.emplace_back(static_cast<label>(p), lf);
                    faces.push_back(std::move(tf));
                }
                for (label k = 0; k < nGlobal; ++k) {
                    const MPatch& pp = m.patches[static_cast<std::size_t>(k)];
                    for (label i = 0; i < pp.size; ++i) {
                        const label f = pp.start + i;
                        if (faceAdded[p][static_cast<std::size_t>(f)] >= 0) continue;
                        TopoFace tf;
                        tf.v = mapFace(p, f);
                        tf.own = cellOffset[p] + m.own[static_cast<std::size_t>(f)];
                        tf.patch = k;
                        tf.master = static_cast<label>(faces.size());
                        faceAdded[p][static_cast<std::size_t>(f)] = static_cast<label>(faces.size());
                        addedFrom.emplace_back(static_cast<label>(p), f);
                        faces.push_back(std::move(tf));
                    }
                }
            }
            const TopoResult R = changeMesh(base, faces, std::vector<char>(static_cast<std::size_t>(base.nCells), 0),
                                            std::vector<char>(base.points.size(), 0));
            const PolyMesh& out = R.mesh;
            // Zones.
            io::MeshExtras ox;
            ox.cellZones = procs[0].cellZones;
            ox.faceZones = procs[0].faceZones;
            ox.pointZones = procs[0].pointZones;
            for (io::Zone& z : ox.cellZones) z.labels.clear();
            for (io::Zone& z : ox.faceZones) {
                z.labels.clear();
                z.flipMap.clear();
            }
            for (io::Zone& z : ox.pointZones) z.labels.clear();
            {
                std::vector<char> seen(static_cast<std::size_t>(out.nCells), 0);
                for (std::size_t p = 0; p < np; ++p)
                    for (std::size_t z = 0; z < procs[p].cellZones.size(); ++z)
                        for (label c : procs[p].cellZones[z].labels) {
                            const label nc = cellOffset[p] + c;
                            if (seen[static_cast<std::size_t>(nc)]++)
                                io::refuse(kTool, "a cell in more than one cellZone");
                            ox.cellZones[z].labels.push_back(nc);
                        }
                for (io::Zone& z : ox.cellZones) std::sort(z.labels.begin(), z.labels.end());
            }
            {
                std::vector<std::vector<std::pair<label, bool>>> zf(ox.faceZones.size());
                std::vector<char> seen(faces.size(), 0);
                for (std::size_t p = 0; p < np; ++p)
                    for (std::size_t z = 0; z < procs[p].faceZones.size(); ++z) {
                        const io::Zone& fz = procs[p].faceZones[z];
                        for (std::size_t i = 0; i < fz.labels.size(); ++i) {
                            const label a = faceAdded[p][static_cast<std::size_t>(fz.labels[i])];
                            if (a < 0) continue;
                            if (addedFrom[static_cast<std::size_t>(a)] !=
                                std::make_pair(static_cast<label>(p), fz.labels[i]))
                                continue;  // the other side added it
                            if (seen[static_cast<std::size_t>(a)]++)
                                io::refuse(kTool, "a face in more than one faceZone");
                            zf[z].emplace_back(R.reverseFaceMap[static_cast<std::size_t>(a)],
                                               i < fz.flipMap.size() && fz.flipMap[i]);
                        }
                    }
                for (std::size_t z = 0; z < zf.size(); ++z) {
                    std::stable_sort(zf[z].begin(), zf[z].end(),
                                     [](const auto& x, const auto& y) { return x.first < y.first; });
                    for (const auto& [f, flip] : zf[z]) {
                        ox.faceZones[z].labels.push_back(f);
                        ox.faceZones[z].flipMap.push_back(flip);
                    }
                }
            }
            {
                std::vector<char> seen(static_cast<std::size_t>(nPoints), 0);
                for (std::size_t p = 0; p < np; ++p) {
                    std::vector<char> isUnique(procs[p].pts.size(), 0);
                    for (label i : unique[p]) isUnique[static_cast<std::size_t>(i)] = 1;
                    for (std::size_t z = 0; z < procs[p].pointZones.size(); ++z)
                        for (label i : procs[p].pointZones[z].labels) {
                            if (!isUnique[static_cast<std::size_t>(i)]) continue;
                            const label n = pointAddr[p][static_cast<std::size_t>(i)];
                            if (seen[static_cast<std::size_t>(n)]++)
                                io::refuse(kTool, "a point in more than one pointZone");
                            ox.pointZones[z].labels.push_back(n);
                        }
                }
                for (io::Zone& z : ox.pointZones) std::sort(z.labels.begin(), z.labels.end());
            }
            for (label k = 0; k < nGlobal; ++k) {
                const MPatch& pp = procs[0].patches[static_cast<std::size_t>(k)];
                io::Dictionary d = pp.dict;
                d.setText("type", pp.type);
                ox.patches.push_back(patchEntry(pp.name, d, kTool));
            }
            // Write the mesh.
            io::WriteOptions wo = wo0;
            wo.pointsMinPrecision = 0;
            const fs::path meshDir = inRegion(root / t, region) / "polyMesh";
            const std::string location = (inRegion(fs::path(t), region) / "polyMesh").string();
            std::cout << "\nWriting merged mesh to \"" << location << "\"\n\n";
            fs::create_directories(meshDir, ec);
            fs::remove_all(meshDir / "sets", ec);
            io::writePolyMesh(out, meshDir.string(), wo, &ox, location);
            for (const auto& [zs, file, key] : {std::tuple{&ox.cellZones, "cellZones", "cellLabels"},
                                                std::tuple{&ox.faceZones, "faceZones", "faceLabels"},
                                                std::tuple{&ox.pointZones, "pointZones", "pointLabels"}})
                if (zs->empty()) io::writeZones({}, (meshDir / file).string(), "regIOobject", key, wo, location);

            // Addressing.
            std::cout << "Reconstructing addressing from processor meshes to the newly reconstructed mesh\n\n";
            const label masterInternal = out.nInternalFaces();
            for (std::size_t p = 0; p < np; ++p) {
                const Mesh& pm1 = procs[p];
                const std::string rel = caseName + "/processor" + std::to_string(p);
                std::cout << "Processor " << p << "\nRead processor mesh: \"" << inRegion(rel, region).string()
                          << "\"\n";
                std::cout << "Writing addressing : \"" << rel << "/" << location << "\"\n";
                std::vector<label> ca(static_cast<std::size_t>(pm1.nCells)), fa(pm1.faces.size());
                for (label c = 0; c < pm1.nCells; ++c) ca[static_cast<std::size_t>(c)] = cellOffset[p] + c;
                for (std::size_t f = 0; f < fa.size(); ++f) {
                    const label a = faceAdded[p][f];
                    const label mf = a < 0 ? -1 : R.reverseFaceMap[static_cast<std::size_t>(a)];
                    if (mf < 0) throw std::runtime_error("internal: processor face not added");
                    if (static_cast<label>(f) >= pm1.nInternal() && mf < masterInternal)
                        fa[f] = ca[static_cast<std::size_t>(pm1.own[f])] == out.owner[static_cast<std::size_t>(mf)]
                                    ? mf + 1
                                    : -1 - mf;
                    else
                        fa[f] = mf + 1;
                }
                std::vector<label> ba(pm1.patches.size(), -1);
                for (label k = 0; k < nGlobal; ++k) ba[static_cast<std::size_t>(k)] = k;
                const fs::path d = procDir(static_cast<int>(p));
                const std::string& loc = location;
                auto put = [&](const char* name, const std::vector<label>& v) {
                    std::cout << "    " << name << "\n";
                    std::string s = io::fileHeader("labelList", loc, name, wo0);
                    io::appendLabelIOList(s, v.data(), v.size(), wo0);
                    s += io::fileFooter();
                    io::writeFileContents((d / name).string(), s, wo0.compress);
                };
                put("pointProcAddressing", pointAddr[p]);
                put("faceProcAddressing", fa);
                put("cellProcAddressing", ca);
                put("boundaryProcAddressing", ba);
                std::cout << "\n";
            }
        }
    }
}

}  // namespace

ReconstructedMesh reconstructProcessorMeshes13(const std::vector<std::string>& procMeshDirs, std::ostream& log,
                                               const std::string& indent) {
    const int nProcs = static_cast<int>(procMeshDirs.size());
    std::vector<Mesh> procs(procMeshDirs.size());
    for (int p = 0; p < nProcs; ++p) {
        procs[static_cast<std::size_t>(p)] = readMesh(procMeshDirs[static_cast<std::size_t>(p)]);
        for (const MPatch& pp : procs[static_cast<std::size_t>(p)].patches)
            if (pp.type == "processorCyclic")
                io::refuse("reconstructPar", "reconstructing a mesh with processorCyclic patch " + pp.name);
    }
    std::vector<std::vector<label>> cellAddr(procs.size()), faceAddr(procs.size()), pointAddr(procs.size());
    auto renumber = [](const std::vector<label>& map, std::vector<label>& v) {
        for (label& x : v)
            if (x >= 0) x = map[static_cast<std::size_t>(x)];
    };
    auto identity = [](std::size_t n) {
        std::vector<label> v(n);
        for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<label>(i);
        return v;
    };
    std::vector<Mesh> master(procs.size());
    for (int p = 0; p < nProcs; ++p) {
        const std::size_t up = static_cast<std::size_t>(p);
        const Mesh& add = procs[up];
        cellAddr[up] = identity(static_cast<std::size_t>(add.nCells));
        faceAddr[up] = identity(add.faces.size());
        pointAddr[up] = identity(add.pts.size());
        const AddMaps M = addMesh(master[up], add, {}, {}, 0.0, true);
        std::vector<label> cm(static_cast<std::size_t>(add.nCells));
        for (std::size_t c = 0; c < cm.size(); ++c) cm[c] = static_cast<label>(c) + M.cellOffset;
        renumber(cm, cellAddr[up]);
        renumber(M.from1Faces, faceAddr[up]);
        renumber(M.from1Points, pointAddr[up]);
    }
    for (int step = 2; step < nProcs * 2; step *= 2)
        for (int p = 0; p < nProcs; p += step) {
            const int next = p + step / 2;
            if (next >= nProcs) continue;
            log << indent << "Merging mesh " << p << " with " << next << "\n";
            Mesh& m0 = master[static_cast<std::size_t>(p)];
            const Mesh& m1 = master[static_cast<std::size_t>(next)];
            std::vector<label> mf, af;
            processorFaces13(m0, p, next, m1, next, p + step, mf, af);
            const AddMaps M = addMesh(m0, m1, mf, af, 0.0, true);
            std::vector<label> cm1(static_cast<std::size_t>(m1.nCells));
            for (std::size_t c = 0; c < cm1.size(); ++c) cm1[c] = static_cast<label>(c) + M.cellOffset;
            for (int q = p; q < next; ++q) {
                const std::size_t uq = static_cast<std::size_t>(q);
                renumber(M.from0Faces, faceAddr[uq]);
                renumber(M.from0Points, pointAddr[uq]);
            }
            for (int q = next; q < std::min(p + step, nProcs); ++q) {
                const std::size_t uq = static_cast<std::size_t>(q);
                renumber(cm1, cellAddr[uq]);
                renumber(M.from1Faces, faceAddr[uq]);
                renumber(M.from1Points, pointAddr[uq]);
            }
            master[static_cast<std::size_t>(next)] = Mesh();
        }
    Mesh& out = master[0];
    // Processor patches go (they must be empty by now), OpenFOAM 13's
    // nonConformalProcessorCyclic ones too (they have no poly faces).
    {
        std::vector<MPatch> kept;
        for (const MPatch& pp : out.patches) {
            if (isProcessorType(pp.type) || pp.type == "nonConformalProcessorCyclic") {
                if (pp.size != 0)
                    throw std::runtime_error("Non-empty processor patch \"" + pp.name +
                                             "\" found in reconstructed mesh");
                continue;
            }
            kept.push_back(pp);
        }
        out.patches = kept;
    }
    // writeCompletePoints: each processor's points mapped in turn.
    for (int p = 0; p < nProcs; ++p) {
        const std::size_t up = static_cast<std::size_t>(p);
        for (std::size_t i = 0; i < pointAddr[up].size(); ++i)
            out.pts[static_cast<std::size_t>(pointAddr[up][i])] = procs[up].pts[i];
    }
    ReconstructedMesh R;
    PolyMesh& pm = R.mesh;
    pm.nCells = out.nCells;
    for (const P3& x : out.pts)
        pm.points.emplace_back(static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2]));
    pm.faceOffsets.push_back(0);
    for (const auto& f : out.faces) {
        pm.faceVertices.insert(pm.faceVertices.end(), f.begin(), f.end());
        pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
    }
    pm.owner = out.own;
    pm.neighbour = out.nei;
    for (const MPatch& pp : out.patches) {
        Patch np;
        np.name = pp.name;
        np.type = pp.type;
        np.start = pp.start;
        np.size = pp.size;
        pm.patches.push_back(np);
        io::Dictionary d = pp.dict;
        d.setText("type", pp.type);
        R.extras.patches.push_back(patchEntry(pp.name, d, "reconstructPar"));
    }
    R.extras.cellZones = out.cellZones;
    R.extras.faceZones = out.faceZones;
    R.extras.pointZones = out.pointZones;
    // Face addressing: +1, negated for a processor boundary face that
    // became internal with the other cell as owner.
    for (int p = 0; p < nProcs; ++p) {
        const std::size_t up = static_cast<std::size_t>(p);
        const Mesh& pm1 = procs[up];
        std::vector<label>& fa = faceAddr[up];
        for (std::size_t f = 0; f < fa.size(); ++f) {
            const label mf = fa[f];
            if (static_cast<label>(f) >= pm1.nInternal() && mf < out.nInternal()) {
                const label procOwn = pm1.own[f];
                fa[f] = cellAddr[up][static_cast<std::size_t>(procOwn)] == out.own[static_cast<std::size_t>(mf)]
                            ? mf + 1
                            : -1 - mf;
            } else {
                fa[f] = mf + 1;
            }
        }
    }
    R.cellAddr = std::move(cellAddr);
    R.faceAddr = std::move(faceAddr);
    R.pointAddr = std::move(pointAddr);
    return R;
}

// (par.cpp: v2412's reading of a collated case.)
int uncollateProcessors(const fs::path& root, const char* tool);
void removeUncollated();

int runReconstructParMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, timeRanges;
    bool useConstant = false, latest = false, withZero = false, noZero = false, fullMatch = false, cellDist = false,
         procMatch = false, allRegions = false;
    double mergeTol = 1e-7;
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
            else if (s == "-time")
                timeRanges = value();
            else if (s == "-constant")
                useConstant = true;
            else if (s == "-latestTime")
                latest = true;
            else if (s == "-withZero")
                withZero = true;
            else if (s == "-noZero")
                noZero = true;
            else if (s == "-fullMatch")
                fullMatch = true;
            else if (s == "-procMatch" && io::esiSince(2106))
                procMatch = true;
            else if (s == "-cellDist")
                cellDist = true;
            else if (s == "-allRegions" && io::esiSince(2106))
                allRegions = true;
            else if (s == "-mergeTol")
                mergeTol = std::stod(value());
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela reconstructParMesh [-case <dir>] [-region <name>] [-constant] [-time <ranges>]\n"
                       "                               [-latestTime] [-withZero] [-noZero] [-mergeTol <tol>]\n"
                       "                               [-fullMatch] [-cellDist]\n"
                       "Join the processor meshes into one mesh by geometric matching of their processor\n"
                       "faces and write the processor addressing, as OpenFOAM's reconstructParMesh does.\n";
                return 0;
            } else if (s == "-fileHandler" && i + 1 < argv.size() && argv[i + 1] == "uncollated") {
                ++i;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela reconstructParMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo0 = control.writeOptions();
        const double writeTol = std::pow(10.0, -static_cast<double>(wo0.precision));
        const bool esi2412 = io::esiSince(2106);  // (the v2412 form arrived in v2106)
        std::vector<std::string> regions2412 = {std::string()};
        if (esi2412) {
            if (fullMatch || procMatch || cellDist)
                io::refuse(kTool, "-fullMatch, -procMatch and -cellDist with an OpenFOAM v2412 case");
            std::cout << "Create time\n\n";
            printOptimisationSwitches(control, kTool);
            std::cout << "Merge individual processor meshes back into one master mesh.\n"
                         "Use if the original master mesh has been deleted or the processor meshes\n"
                         "have been modified (topology change).\n"
                         "This tool will write the resulting mesh to a new time step and construct\n"
                         "xxxxProcAddressing files in the processor meshes so reconstructPar can be\n"
                         "used to regenerate the fields on the master mesh.\n\n"
                         "Not well tested & use at your own risk!\n\n"
                         "Merge assuming correct, fully matched procBoundaries.\n\n";
            if (allRegions) {
                regions2412 = regionPropertiesNames(caseDir, kTool);
                std::cout << "Using all regions: (";
                for (std::size_t r = 0; r < regions2412.size(); ++r) std::cout << (r ? " " : "") << regions2412[r];
                std::cout << ")\n";
            } else if (!region.empty()) {
                regions2412 = {region};
                std::cout << "Using region: " << region << "\n\n";
            }
        } else {
            std::cout << "Merge tolerance : " << mergeTol << "\nWrite tolerance : " << writeTol << "\n";
            if (!wo0.binary && mergeTol < writeTol)
                throw std::runtime_error("Your current settings specify ASCII writing with " +
                                         std::to_string(wo0.precision) +
                                         " digits precision.\nYour merging tolerance (" + std::to_string(mergeTol) +
                                         ") is finer than this.\nPlease change your writeFormat to binary or increase "
                                         "the writePrecision\nor adjust the merge tolerance (-mergeTol).");
            std::cout << (fullMatch
                              ? "Doing geometric matching on all boundary faces.\n\n"
                              : "Doing geometric matching on correct procBoundaries only.\nThis assumes a correct "
                                "decomposition.\n");
        }
        std::error_code ec;
        int nProcs = 0;
        while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
        // v2412 -fileHandler collated: processors<N>/ read as processor
        // directories (uncollated copies, removed at the end).
        struct Uncollated {
            bool on = false;
            ~Uncollated() {
                if (on) removeUncollated();
            }
        } uncollated;
        if (nProcs == 0 && esi2412 && io::fileHandler::hasCollated(root.string())) {
            nProcs = uncollateProcessors(root, kTool);
            uncollated.on = true;
        }
        if (esi2412) {
            if (nProcs == 0) throw std::runtime_error("No processor* directories found");
            const std::string cn = fs::weakly_canonical(fs::absolute(root)).filename().string();
            std::cout << "Found " << nProcs << " processor directories\n";
            for (int p = 0; p < nProcs; ++p) {
                std::cout << "    Reading database \"" << cn << "/processor" << p << "\"\n";
                printOptimisationSwitches(control, kTool);  // (each processor Time reads the controlDict)
            }
            std::cout << "\n";
        } else {
            std::cout << "Found " << nProcs << " processor directories\n\n";
        }
        if (nProcs == 0) throw std::runtime_error("No processor directories in " + caseDir);
        const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);

        // Times of processor0 (timeSelector with -constant and -withZero).
        std::vector<std::string> times;
        {
            const fs::path p0 = root / "processor0";
            std::vector<io::TimeDir> all = io::listTimes(p0.string());
            std::vector<std::string> names;
            std::vector<bool> sel;
            const bool hasConstant = fs::is_directory(p0 / "constant", ec);
            if (hasConstant) {
                names.push_back("constant");
                sel.push_back(true);
            }
            for (const auto& t : all) {
                names.push_back(t.name);
                sel.push_back(true);
            }
            const std::size_t first = hasConstant ? 1 : 0;
            if (latest) {
                std::fill(sel.begin(), sel.end(), false);
            }
            if (!timeRanges.empty()) {
                io::ControlDict c0 = control;
                const std::vector<std::string> chosen = selectTimes(p0.string(), c0, false, false, timeRanges);
                for (std::size_t k = first; k < names.size(); ++k)
                    sel[k] = std::find(chosen.begin(), chosen.end(), names[k]) != chosen.end();
            }
            if (latest && names.size() > first) sel[names.size() - 1] = true;
            if (hasConstant) sel[0] = useConstant;
            for (std::size_t k = first; k < names.size(); ++k)
                if (all[k - first].value == 0) {
                    if (noZero)
                        sel[k] = false;
                    else
                        sel[k] = withZero;
                    break;
                }
            for (std::size_t k = 0; k < names.size(); ++k)
                if (sel[k]) times.push_back(names[k]);
        }

        if (esi2412) {
            reconstruct2412(root, control, nProcs, times, regions2412);
            std::cout << "End\n\n";
            return 0;
        }
        for (const std::string& t : times) {
            std::cout << "Time = " << t << "\n\n";
            auto procDir = [&](int p) { return root / ("processor" + std::to_string(p)) / t / regionDir / "polyMesh"; };
            if (!io::fileExists((procDir(0) / "faces").string())) {
                std::cout << "No mesh.\n\n";
                continue;
            }
            std::vector<Mesh> procs(static_cast<std::size_t>(nProcs));
            double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
            for (int p = 0; p < nProcs; ++p) {
                if (!io::fileExists((procDir(p) / "points").string()))
                    throw std::runtime_error("Your time was specified as " + t +
                                             " but there is no polyMesh/points in "
                                             "that time of processor" +
                                             std::to_string(p));
                procs[static_cast<std::size_t>(p)] = readMesh(procDir(p));
                for (const MPatch& pp : procs[static_cast<std::size_t>(p)].patches)
                    if (pp.type == "processorCyclic")
                        io::refuse(kTool, "processorCyclic patch " + pp.name +
                                              ": OpenFOAM v1912 leaves such patches in the merged mesh; keep "
                                              "cyclics on one processor (decomposeParDict preservePatches) or use "
                                              "reconstructPar");
                for (const P3& x : procs[static_cast<std::size_t>(p)].pts)
                    for (int k = 0; k < 3; ++k) {
                        lo[k] = std::min(lo[k], x[k]);
                        hi[k] = std::max(hi[k], x[k]);
                    }
            }
            const double bbMag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) +
                                           (hi[2] - lo[2]) * (hi[2] - lo[2]));
            const double mergeDist = mergeTol * bbMag;
            std::cout << "Overall mesh bounding box  : (" << lo[0] << " " << lo[1] << " " << lo[2] << ") (" << hi[0]
                      << " " << hi[1] << " " << hi[2] << ")\nRelative tolerance         : " << mergeTol
                      << "\nAbsolute matching distance : " << mergeDist << "\n\n";

            std::vector<std::vector<label>> cellAddr(static_cast<std::size_t>(nProcs)),
                faceAddr(static_cast<std::size_t>(nProcs)), pointAddr(static_cast<std::size_t>(nProcs)),
                patchAddr(static_cast<std::size_t>(nProcs));
            auto renumber = [](const std::vector<label>& map, std::vector<label>& v) {
                for (label& x : v)
                    if (x >= 0) x = map[static_cast<std::size_t>(x)];
            };
            auto identity = [](std::size_t n) {
                std::vector<label> v(n);
                for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<label>(i);
                return v;
            };
            std::vector<Mesh> master(static_cast<std::size_t>(nProcs));
            std::vector<bool> alive(static_cast<std::size_t>(nProcs), true);
            for (int p = 0; p < nProcs; ++p) {
                const Mesh& add = procs[static_cast<std::size_t>(p)];
                const std::size_t up = static_cast<std::size_t>(p);
                cellAddr[up] = identity(static_cast<std::size_t>(add.nCells));
                faceAddr[up] = identity(add.faces.size());
                pointAddr[up] = identity(add.pts.size());
                patchAddr[up] = identity(add.patches.size());
                const AddMaps M = addMesh(master[up], add, {}, {}, mergeDist);
                std::vector<label> cm(static_cast<std::size_t>(add.nCells));
                for (std::size_t c = 0; c < cm.size(); ++c) cm[c] = static_cast<label>(c) + M.cellOffset;
                renumber(cm, cellAddr[up]);
                renumber(M.from1Faces, faceAddr[up]);
                renumber(M.from1Points, pointAddr[up]);
                renumber(M.from1Patches, patchAddr[up]);
            }
            for (int step = 2; step < nProcs * 2; step *= 2)
                for (int p = 0; p < nProcs; p += step) {
                    const int next = p + step / 2;
                    if (next >= nProcs) continue;
                    std::cout << "Merging mesh " << p << " with " << next << "\n";
                    Mesh& m0 = master[static_cast<std::size_t>(p)];
                    const Mesh& m1 = master[static_cast<std::size_t>(next)];
                    std::vector<label> mf, af;
                    if (fullMatch || m0.nCells == 0)
                        fullMatchFaces(m0, m1, mergeDist, mf, af);
                    else
                        processorFaces(m0, p, next, m1, next, p + step, mf, af);
                    const AddMaps M = addMesh(m0, m1, mf, af, mergeDist);
                    std::vector<label> cm0 = identity(static_cast<std::size_t>(M.cellOffset));
                    std::vector<label> cm1(static_cast<std::size_t>(m1.nCells));
                    for (std::size_t c = 0; c < cm1.size(); ++c) cm1[c] = static_cast<label>(c) + M.cellOffset;
                    for (int q = p; q < next; ++q) {
                        const std::size_t uq = static_cast<std::size_t>(q);
                        renumber(cm0, cellAddr[uq]);
                        renumber(M.from0Faces, faceAddr[uq]);
                        renumber(M.from0Points, pointAddr[uq]);
                        renumber(M.from0Patches, patchAddr[uq]);
                    }
                    for (int q = next; q < std::min(p + step, nProcs); ++q) {
                        const std::size_t uq = static_cast<std::size_t>(q);
                        renumber(cm1, cellAddr[uq]);
                        renumber(M.from1Faces, faceAddr[uq]);
                        renumber(M.from1Points, pointAddr[uq]);
                        renumber(M.from1Patches, patchAddr[uq]);
                    }
                    master[static_cast<std::size_t>(next)] = Mesh();
                }
            const Mesh& out = master[0];
            for (const MPatch& pp : out.patches)
                if (isProcessorType(pp.type))
                    io::refuse(kTool, "processor patch " + pp.name + " has faces that match no other processor (" +
                                          std::to_string(pp.size) + " faces); try -fullMatch or a larger -mergeTol");
            std::cout << "mergeSharedPoints : detected 0 points that are to be merged.\n\n";

            // Write the mesh.
            PolyMesh pm;
            pm.nCells = out.nCells;
            for (const P3& x : out.pts)
                pm.points.emplace_back(static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2]));
            pm.faceOffsets.push_back(0);
            for (const auto& f : out.faces) {
                pm.faceVertices.insert(pm.faceVertices.end(), f.begin(), f.end());
                pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
            }
            pm.owner = out.own;
            pm.neighbour = out.nei;
            io::MeshExtras ox;
            for (const MPatch& pp : out.patches) {
                Patch np;
                np.name = pp.name;
                np.type = pp.type;
                np.start = pp.start;
                np.size = pp.size;
                pm.patches.push_back(np);
                io::Dictionary d = pp.dict;
                d.setText("type", pp.type);
                ox.patches.push_back(patchEntry(pp.name, d, kTool));
            }
            ox.cellZones = out.cellZones;
            ox.faceZones = out.faceZones;
            ox.pointZones = out.pointZones;
            io::WriteOptions wo = wo0;
            wo.pointsMinPrecision = 0;
            const fs::path meshDir = root / t / regionDir / "polyMesh";
            const std::string location = (fs::path(t) / regionDir / "polyMesh").string();
            std::cout << "\nWriting merged mesh to \"" << (root / t).string() << "\"\n\n";
            fs::create_directories(meshDir, ec);
            fs::remove_all(meshDir / "sets", ec);
            io::writePolyMesh(pm, meshDir.string(), wo, &ox, location);
            if (ox.cellZones.empty())
                io::writeZones({}, (meshDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (ox.faceZones.empty())
                io::writeZones({}, (meshDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (ox.pointZones.empty())
                io::writeZones({}, (meshDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);

            if (cellDist) {
                std::vector<label> dist(static_cast<std::size_t>(out.nCells), 0);
                for (int p = 0; p < nProcs; ++p)
                    for (label c : cellAddr[static_cast<std::size_t>(p)]) dist[static_cast<std::size_t>(c)] = p;
                const fs::path cdDir = root / t / regionDir;
                writeLabels(cdDir / "cellDecomposition", "cellDecomposition",
                            regionDir.empty() ? std::string(t) : (fs::path(t) / regionDir).string(), dist,
                            wo);
                std::cout << "\nWrote decomposition to \"" << (cdDir / "cellDecomposition").string()
                          << "\" for use in manual decomposition.\n";
                const std::string ft = t == "constant" ? "0" : t;
                io::FieldData f;
                f.name = "cellDist";
                f.className = "volScalarField";
                f.nComponents = 1;
                f.internalUniform = false;
                for (label c : dist) f.internal.push_back(static_cast<double>(c));
                for (const MPatch& pp : out.patches) {
                    io::PatchFieldData pd;
                    pd.name = pp.name;
                    if (io::isConstraintPatchType(pp.type)) {
                        pd.type = pp.type;
                        pd.dict.setText("type", pd.type);
                    } else {
                        pd.type = "extrapolatedCalculated";
                        pd.dict.setText("type", pd.type);
                        pd.hasValue = true;
                        pd.valueUniform = false;
                        for (label i = 0; i < pp.size; ++i)
                            pd.value.push_back(static_cast<double>(
                                dist[static_cast<std::size_t>(out.own[static_cast<std::size_t>(pp.start + i)])]));
                    }
                    f.patches.push_back(std::move(pd));
                }
                fs::create_directories(root / ft / regionDir, ec);
                io::writeField((root / ft / regionDir / "cellDist").string(), f, ft, wo);
                std::cout << "\nWrote decomposition as volScalarField to cellDist for use in postprocessing.\n";
            }

            // Processor addressing.
            std::cout << "Reconstructing the addressing from the processor meshes to the newly reconstructed mesh\n\n";
            for (int p = 0; p < nProcs; ++p) {
                const std::size_t up = static_cast<std::size_t>(p);
                const Mesh& pm1 = procs[up];
                const fs::path d = procDir(p);
                const std::string loc = (fs::path(t) / regionDir / "polyMesh").string();
                std::cout << "Reading processor " << p << " mesh from \"processor" << p << "\"\n";
                std::vector<label> fa = faceAddr[up];
                for (std::size_t f = 0; f < fa.size(); ++f) {
                    const label mf = fa[f];
                    if (static_cast<label>(f) >= pm1.nInternal() && mf < out.nInternal()) {
                        const label procOwn = pm1.own[f];
                        if (cellAddr[up][static_cast<std::size_t>(procOwn)] == out.own[static_cast<std::size_t>(mf)])
                            fa[f] = mf + 1;
                        else
                            fa[f] = -1 - mf;
                    } else {
                        fa[f] = mf + 1;
                    }
                }
                writeLabels(d / "pointProcAddressing", "pointProcAddressing", loc, pointAddr[up], wo0);
                writeLabels(d / "faceProcAddressing", "faceProcAddressing", loc, fa, wo0);
                writeLabels(d / "cellProcAddressing", "cellProcAddressing", loc, cellAddr[up], wo0);
                writeLabels(d / "boundaryProcAddressing", "boundaryProcAddressing", loc, patchAddr[up], wo0);
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela reconstructParMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
