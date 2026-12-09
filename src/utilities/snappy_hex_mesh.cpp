// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyHexMesh`: OpenFOAM v1912's snappyHexMesh, first stage:
// castellation driven by refinement regions (refinementRegions with
// searchable box/sphere/cylinder shapes, modes inside and outside) on a
// hexahedral background mesh, as in the compartmentFire tutorial:
//  - shell refinement iterations: cells whose centre is in a shell of a
//    higher level are refined, extended by hexRef8::consistentSlowRefinement
//    (an emulation of its FaceCellWave, nCellsBetweenLevels buffer layers);
//    refinement numbers the mesh as OpenFOAM's polyTopoChange does (the
//    HexRefinement engine);
//  - dangling-cell refinement (hexes with 5 or 6 refined faces);
//  - existing zones are carried through (a new face keeps the zone and
//    flip of the face it was split from), faceZones get the
//    <zone>/<zone>_slave patches, which are removed again with every other
//    patch that has no faces;
//  - the final mesh check (motionSmoother::checkMesh with
//    meshQualityControls) writes the faceSet wrongFaces;
//  - writes cellLevel, pointLevel, level0Edge and surfaceIndex.
// The log follows OpenFOAM's (cpu times aside).
// Refused for now: refinementSurfaces, features, snapping and layer
// addition, distance-mode and directional shells, limitRegions,
// triSurface geometry, meshes already refined, coupled patches, meshes
// with disconnected parts, faceZones other than internal ones.
#include "vela/utilities/snappy_hex_mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "hex_refinement_faces.hpp"
#include "mesh_quality.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/hex_refinement.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "snappyHexMesh";

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

// Info output at the controlDict's writePrecision.
struct Out {
    int precision = 6;
    std::string num(double v) const {
        std::ostringstream os;
        os.precision(precision);
        os << v;
        return os.str();
    }
    std::string vec(const Vec3& v) const { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; }
};

class CpuTimer {
public:
    // OpenFOAM's cpuTimeIncrement: seconds since the last call.
    std::string increment() {
        const auto now = std::chrono::steady_clock::now();
        const double s = std::chrono::duration<double>(now - last_).count();
        last_ = now;
        std::ostringstream os;
        os << std::setprecision(2) << s;
        return os.str();
    }
    std::string elapsed() const {
        std::ostringstream os;
        os << std::setprecision(3) << std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        return os.str();
    }

private:
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now(), last_ = start_;
};

// ------------------------------------------------------------ geometry

struct Shape {
    std::string name, type;  // box, sphere, cylinder
    Vec3 a{}, b{};           // box min/max, sphere origin, cylinder point1/point2
    double radius = 0;
    // searchable*::getVolumeType
    bool inside(const Vec3& p) const {
        if (type == "box") {
            const double pv[3] = {p.x, p.y, p.z}, lo[3] = {a.x, a.y, a.z}, hi[3] = {b.x, b.y, b.z};
            for (int d = 0; d < 3; ++d)
                if (pv[d] < lo[d] || pv[d] > hi[d]) return false;
            return true;
        }
        if (type == "sphere") {
            const Vec3 d = p - a;
            return d.x * d.x + d.y * d.y + d.z * d.z <= radius * radius;
        }
        // cylinder
        const Vec3 dir = b - a;
        const double magDir = std::sqrt(dir.x * dir.x + dir.y * dir.y + dir.z * dir.z);
        const Vec3 unitDir{dir.x / magDir, dir.y / magDir, dir.z / magDir};
        Vec3 v = p - a;
        const double parallel = v.x * unitDir.x + v.y * unitDir.y + v.z * unitDir.z;
        if (parallel < 0 || parallel > magDir) return false;
        v = Vec3{v.x - parallel * unitDir.x, v.y - parallel * unitDir.y, v.z - parallel * unitDir.z};
        return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z) <= radius;
    }
};

Vec3 readVec(const io::Dictionary& d, const char* key) {
    const std::vector<double> v = d.get<std::vector<double>>(key);
    if (v.size() != 3) fatal(std::string("expected a vector for ") + key + " in " + d.path());
    return {v[0], v[1], v[2]};
}

struct Shell {
    label geom = -1;
    bool inside = true;
    label level = 0;
};

// ------------------------------------------------------------ lists

// UList::writeList in ASCII: N{v} when uniform, N(a b ..) up to 10
// entries, else one entry per line.
// Iteration order of an OpenFOAM labelHashSet built with the given size and
// filled in `inserted` order: identity hash, power-of-two capacity (at least
// 8), new entries at the head of their bucket, doubled once size/capacity
// exceeds 0.8 (rehashing walks the old buckets head first).
std::vector<label> labelHashSetOrder(const std::vector<label>& inserted, label requested) {
    auto canonical = [](label n) -> std::size_t {
        if (n < 1) return 0;
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    };
    std::size_t cap = canonical(requested);
    std::vector<std::vector<label>> table(cap);  // each bucket head first
    std::size_t size = 0;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label>> nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (cap == 0) rehash(canonical(2));
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        ++size;
        if (static_cast<double>(size) / static_cast<double>(cap) > 0.8) rehash(canonical(static_cast<label>(2 * cap)));
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

std::string labelListText(const std::vector<label>& v) {
    const std::size_t n = v.size();
    if (n > 1 && std::all_of(v.begin(), v.end(), [&](label x) { return x == v[0]; }))
        return std::to_string(n) + "{" + std::to_string(v[0]) + "}";
    std::string s;
    if (n <= 10) {
        s = std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) s += (i ? " " : "") + std::to_string(v[i]);
        return s + ")";
    }
    s = "\n" + std::to_string(n) + "\n(\n";
    for (label x : v) s += std::to_string(x) + "\n";
    return s + ")\n";
}

void writeLabelList(const fs::path& path, const std::string& cls, const std::string& location,
                    const std::string& object, const std::vector<label>& v, const io::WriteOptions& wo) {
    std::string s = io::fileHeader(cls, location, object, wo);
    if (wo.binary)
        s += "\n", io::appendLabelList(s, v.data(), v.size(), wo);
    else
        s += labelListText(v);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, false);
}

// ------------------------------------------------------------ the mesh state

struct State {
    PolyMesh mesh;
    io::MeshExtras extras;
    // Zone membership (-1: none) and faceZone flips.
    std::vector<label> cellZone, faceZone, pointZone;
    std::vector<char> faceFlip;
};

void zonesToLists(State& s) {
    const PolyMesh& m = s.mesh;
    s.cellZone.assign(static_cast<std::size_t>(m.nCells), -1);
    s.faceZone.assign(static_cast<std::size_t>(m.nFaces()), -1);
    s.faceFlip.assign(static_cast<std::size_t>(m.nFaces()), 0);
    s.pointZone.assign(static_cast<std::size_t>(m.nPoints()), -1);
    for (std::size_t z = 0; z < s.extras.cellZones.size(); ++z)
        for (label c : s.extras.cellZones[z].labels) s.cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
    for (std::size_t z = 0; z < s.extras.faceZones.size(); ++z) {
        const io::Zone& zn = s.extras.faceZones[z];
        for (std::size_t i = 0; i < zn.labels.size(); ++i) {
            s.faceZone[static_cast<std::size_t>(zn.labels[i])] = static_cast<label>(z);
            s.faceFlip[static_cast<std::size_t>(zn.labels[i])] = i < zn.flipMap.size() && zn.flipMap[i];
        }
    }
    for (std::size_t z = 0; z < s.extras.pointZones.size(); ++z)
        for (label p : s.extras.pointZones[z].labels) s.pointZone[static_cast<std::size_t>(p)] = static_cast<label>(z);
}

// Zones from the membership lists, labels ascending (polyTopoChange order).
void listsToZones(State& s) {
    for (auto& z : s.extras.cellZones) z.labels.clear();
    for (auto& z : s.extras.faceZones) {
        z.labels.clear();
        z.flipMap.clear();
    }
    for (auto& z : s.extras.pointZones) z.labels.clear();
    for (std::size_t c = 0; c < s.cellZone.size(); ++c)
        if (s.cellZone[c] >= 0) s.extras.cellZones[static_cast<std::size_t>(s.cellZone[c])].labels.push_back(static_cast<label>(c));
    for (std::size_t f = 0; f < s.faceZone.size(); ++f)
        if (s.faceZone[f] >= 0) {
            auto& z = s.extras.faceZones[static_cast<std::size_t>(s.faceZone[f])];
            z.labels.push_back(static_cast<label>(f));
            z.flipMap.push_back(s.faceFlip[f] != 0);
        }
    for (std::size_t p = 0; p < s.pointZone.size(); ++p)
        if (s.pointZone[p] >= 0) s.extras.pointZones[static_cast<std::size_t>(s.pointZone[p])].labels.push_back(static_cast<label>(p));
}

// ------------------------------------------------------------ hexRef8::consistentSlowRefinement

struct RefData {
    label refCount = -1, count = -1;
    bool valid() const { return count != -1; }
    bool isRefined() const { return count >= refCount; }
    bool operator==(const RefData& o) const { return count == o.count && refCount == o.refCount; }
};

std::vector<label> consistentSlowRefinement(const PolyMesh& m, const std::vector<std::vector<label>>& cells,
                                            const std::vector<label>& cellLevel, label maxFaceDiff,
                                            const std::vector<label>& cellsToRefine,
                                            const std::vector<label>& facesToCheck, label maxPointDiff,
                                            const std::vector<label>& pointsToCheck) {
    const label nInt = m.nInternalFaces();
    std::vector<RefData> cellInfo(static_cast<std::size_t>(m.nCells)), faceInfo(static_cast<std::size_t>(m.nFaces()));
    for (label c = 0; c < m.nCells; ++c) {
        const label l = cellLevel[static_cast<std::size_t>(c)];
        cellInfo[static_cast<std::size_t>(c)] = {maxFaceDiff * (l + 1), maxFaceDiff * l};
    }
    for (label c : cellsToRefine) cellInfo[static_cast<std::size_t>(c)].count = cellInfo[static_cast<std::size_t>(c)].refCount;
    auto own = [&](label f) { return m.owner[static_cast<std::size_t>(f)]; };
    auto nei = [&](label f) { return m.neighbour[static_cast<std::size_t>(f)]; };

    std::vector<label> seedFaces;
    std::vector<RefData> seedInfo;
    for (label f : facesToCheck) {
        const RefData& o = cellInfo[static_cast<std::size_t>(own(f))];
        label faceCount;
        if (f < nInt && cellInfo[static_cast<std::size_t>(nei(f))].count > o.count)
            faceCount = cellInfo[static_cast<std::size_t>(nei(f))].count + maxFaceDiff;
        else
            faceCount = o.count + maxFaceDiff;
        const RefData d{faceCount + maxFaceDiff, faceCount};
        seedFaces.push_back(f);
        seedInfo.push_back(d);
        faceInfo[static_cast<std::size_t>(f)] = d;
    }
    for (label f = 0; f < nInt; ++f) {
        if (faceInfo[static_cast<std::size_t>(f)].valid()) continue;
        const RefData& o = cellInfo[static_cast<std::size_t>(own(f))];
        const RefData& n = cellInfo[static_cast<std::size_t>(nei(f))];
        if (o.count > n.count) {
            faceInfo[static_cast<std::size_t>(f)] = o;
            seedFaces.push_back(f);
            seedInfo.push_back(o);
        } else if (o.count < n.count) {
            faceInfo[static_cast<std::size_t>(f)] = n;
            seedFaces.push_back(f);
            seedInfo.push_back(n);
        }
    }
    for (label f = nInt; f < m.nFaces(); ++f) {
        if (faceInfo[static_cast<std::size_t>(f)].valid()) continue;
        seedFaces.push_back(f);
        seedInfo.push_back(cellInfo[static_cast<std::size_t>(own(f))]);
    }

    // FaceCellWave
    std::vector<char> changedFace(static_cast<std::size_t>(m.nFaces()), 0), changedCell(static_cast<std::size_t>(m.nCells), 0);
    std::vector<label> changedFaces, changedCells;
    auto updateCell = [&](label c, const RefData& nb) {
        RefData& ci = cellInfo[static_cast<std::size_t>(c)];
        bool changed = false;
        if (nb.isRefined() && !ci.isRefined() && nb.refCount > ci.refCount) {
            ci.count = ci.refCount;
            changed = true;
        } else {
            const label transported = nb.isRefined() ? std::max<label>(0, nb.count - 2) : std::max<label>(0, nb.count - 1);
            if (ci.count < transported) {
                ci.count = transported;
                changed = true;
            }
        }
        if (changed && !changedCell[static_cast<std::size_t>(c)]) {
            changedCell[static_cast<std::size_t>(c)] = 1;
            changedCells.push_back(c);
        }
    };
    auto updateFace = [&](label f, const RefData& nb) {
        RefData& fi = faceInfo[static_cast<std::size_t>(f)];
        if (fi.valid() && fi.count >= nb.count) return;
        fi = nb;
        if (!changedFace[static_cast<std::size_t>(f)]) {
            changedFace[static_cast<std::size_t>(f)] = 1;
            changedFaces.push_back(f);
        }
    };
    auto iterate = [&]() {
        for (;;) {
            for (label f : changedFaces) {
                const RefData info = faceInfo[static_cast<std::size_t>(f)];
                if (!(cellInfo[static_cast<std::size_t>(own(f))] == info)) updateCell(own(f), info);
                if (f < nInt && !(cellInfo[static_cast<std::size_t>(nei(f))] == info)) updateCell(nei(f), info);
                changedFace[static_cast<std::size_t>(f)] = 0;
            }
            changedFaces.clear();
            if (changedCells.empty()) break;
            for (label c : changedCells) {
                const RefData info = cellInfo[static_cast<std::size_t>(c)];
                for (label f : cells[static_cast<std::size_t>(c)])
                    if (!(faceInfo[static_cast<std::size_t>(f)] == info)) updateFace(f, info);
                changedCell[static_cast<std::size_t>(c)] = 0;
            }
            changedCells.clear();
            if (changedFaces.empty()) break;
        }
    };
    std::vector<std::vector<label>> pointCells;
    if (maxPointDiff != -1 && !pointsToCheck.empty()) {
        pointCells.resize(static_cast<std::size_t>(m.nPoints()));
        for (label c = 0; c < m.nCells; ++c) {
            std::set<label> pts;
            for (label f : cells[static_cast<std::size_t>(c)])
                for (label i = 0; i < m.faceSize(f); ++i) pts.insert(m.face(f)[i]);
            for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
        }
    }
    for (;;) {
        for (std::size_t i = 0; i < seedFaces.size(); ++i) {
            faceInfo[static_cast<std::size_t>(seedFaces[i])] = seedInfo[i];
            changedFace[static_cast<std::size_t>(seedFaces[i])] = 1;
            changedFaces.push_back(seedFaces[i]);
        }
        seedFaces.clear();
        seedInfo.clear();
        iterate();
        if (maxPointDiff == -1 || pointsToCheck.empty()) break;
        std::vector<label> maxPointCount(static_cast<std::size_t>(m.nPoints()), 0);
        for (label p = 0; p < m.nPoints(); ++p)
            for (label c : pointCells[static_cast<std::size_t>(p)])
                maxPointCount[static_cast<std::size_t>(p)] =
                    std::max(maxPointCount[static_cast<std::size_t>(p)], cellInfo[static_cast<std::size_t>(c)].count);
        std::map<label, RefData> changedInfo;
        for (label p : pointsToCheck)
            for (label c : pointCells[static_cast<std::size_t>(p)]) {
                RefData& ci = cellInfo[static_cast<std::size_t>(c)];
                if (!ci.isRefined() && maxPointCount[static_cast<std::size_t>(p)] > ci.count + maxFaceDiff * maxPointDiff) {
                    ci.count = ci.refCount;
                    for (label f : cells[static_cast<std::size_t>(c)]) {
                        RefData fd;
                        fd = ci;  // updateFace on an invalid face copies
                        if (fd.count > faceInfo[static_cast<std::size_t>(f)].count) changedInfo[f] = fd;
                    }
                }
            }
        if (changedInfo.empty()) break;
        for (const auto& [f, d] : changedInfo) {
            seedFaces.push_back(f);
            seedInfo.push_back(d);
        }
    }
    std::vector<label> out;
    for (label c = 0; c < m.nCells; ++c)
        if (cellInfo[static_cast<std::size_t>(c)].isRefined()) out.push_back(c);
    return out;
}

// ------------------------------------------------------------ helpers

// regionSplit without blocked faces: regions numbered by their lowest cell.
std::vector<label> cellRegions(const PolyMesh& m, label& nRegions) {
    std::vector<std::vector<label>> nbrs(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        nbrs[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(m.neighbour[static_cast<std::size_t>(f)]);
        nbrs[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(m.owner[static_cast<std::size_t>(f)]);
    }
    std::vector<label> region(static_cast<std::size_t>(m.nCells), -1);
    nRegions = 0;
    std::vector<label> stack;
    for (label c = 0; c < m.nCells; ++c) {
        if (region[static_cast<std::size_t>(c)] >= 0) continue;
        region[static_cast<std::size_t>(c)] = nRegions;
        stack.push_back(c);
        while (!stack.empty()) {
            const label x = stack.back();
            stack.pop_back();
            for (label y : nbrs[static_cast<std::size_t>(x)])
                if (region[static_cast<std::size_t>(y)] < 0) {
                    region[static_cast<std::size_t>(y)] = nRegions;
                    stack.push_back(y);
                }
        }
        ++nRegions;
    }
    return region;
}

// Boundary points whose cells fall apart into several face-connected
// groups (localPointRegion's non-manifold points).
label nonManifoldPoints(const PolyMesh& m, const std::vector<std::vector<label>>& cells) {
    const label nInt = m.nInternalFaces();
    std::vector<char> onBoundary(static_cast<std::size_t>(m.nPoints()), 0);
    for (label f = nInt; f < m.nFaces(); ++f)
        for (label i = 0; i < m.faceSize(f); ++i) onBoundary[static_cast<std::size_t>(m.face(f)[i])] = 1;
    std::vector<std::vector<label>> pointCells(static_cast<std::size_t>(m.nPoints()));
    std::vector<std::vector<label>> pointIntFaces(static_cast<std::size_t>(m.nPoints()));
    for (label c = 0; c < m.nCells; ++c) {
        std::set<label> pts;
        for (label f : cells[static_cast<std::size_t>(c)])
            for (label i = 0; i < m.faceSize(f); ++i)
                if (onBoundary[static_cast<std::size_t>(m.face(f)[i])]) pts.insert(m.face(f)[i]);
        for (label p : pts) pointCells[static_cast<std::size_t>(p)].push_back(c);
    }
    for (label f = 0; f < nInt; ++f)
        for (label i = 0; i < m.faceSize(f); ++i)
            if (onBoundary[static_cast<std::size_t>(m.face(f)[i])]) pointIntFaces[static_cast<std::size_t>(m.face(f)[i])].push_back(f);
    label n = 0;
    for (label p = 0; p < m.nPoints(); ++p) {
        const auto& pc = pointCells[static_cast<std::size_t>(p)];
        if (pc.size() <= 1) continue;
        std::map<label, label> parent;
        for (label c : pc) parent[c] = c;
        std::function<label(label)> find = [&](label x) { return parent[x] == x ? x : parent[x] = find(parent[x]); };
        for (label f : pointIntFaces[static_cast<std::size_t>(p)])
            parent[find(m.owner[static_cast<std::size_t>(f)])] = find(m.neighbour[static_cast<std::size_t>(f)]);
        std::set<label> roots;
        for (label c : pc) roots.insert(find(c));
        if (roots.size() > 1) ++n;
    }
    return n;
}

// Pairs of boundary faces with the same points (baffles).
label duplicateFacePairs(const PolyMesh& m) {
    std::map<std::vector<label>, label> seen;
    label n = 0;
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
        std::vector<label> k(m.face(f), m.face(f) + m.faceSize(f));
        std::sort(k.begin(), k.end());
        if (seen.count(k))
            ++n;
        else
            seen[k] = f;
    }
    return n;
}

// removePoints::countPointUsage: points on exactly two (nearly) aligned
// edges, or on none.
label straightEdgePoints(const PolyMesh& m, double minCos) {
    std::set<std::pair<label, label>> edgeSet;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = m.face(f)[i], b = m.face(f)[(i + 1) % n];
            if (a > b) std::swap(a, b);
            edgeSet.insert({a, b});
        }
    }
    std::vector<std::vector<label>> pointNbrs(static_cast<std::size_t>(m.nPoints()));
    for (const auto& [a, b] : edgeSet) {
        pointNbrs[static_cast<std::size_t>(a)].push_back(b);
        pointNbrs[static_cast<std::size_t>(b)].push_back(a);
    }
    std::vector<char> canDelete(static_cast<std::size_t>(m.nPoints()), 0);
    for (label p = 0; p < m.nPoints(); ++p) {
        const auto& nb = pointNbrs[static_cast<std::size_t>(p)];
        if (nb.empty()) {
            canDelete[static_cast<std::size_t>(p)] = 1;
        } else if (nb.size() == 2) {
            const Vec3 c = m.points[static_cast<std::size_t>(p)];
            Vec3 e0 = c - m.points[static_cast<std::size_t>(nb[0])], e1 = m.points[static_cast<std::size_t>(nb[1])] - c;
            const double m0 = std::sqrt(e0.x * e0.x + e0.y * e0.y + e0.z * e0.z), m1 = std::sqrt(e1.x * e1.x + e1.y * e1.y + e1.z * e1.z);
            if (m0 > 1e-150 && m1 > 1e-150 && (e0.x * e1.x + e0.y * e1.y + e0.z * e1.z) / (m0 * m1) > minCos)
                canDelete[static_cast<std::size_t>(p)] = 1;
        }
    }
    for (label f = 0; f < m.nFaces(); ++f) {
        label nCollapse = 0;
        for (label i = 0; i < m.faceSize(f); ++i) nCollapse += canDelete[static_cast<std::size_t>(m.face(f)[i])];
        if (m.faceSize(f) - nCollapse < 3)
            for (label i = 0; i < m.faceSize(f) && nCollapse > 0; ++i)
                if (canDelete[static_cast<std::size_t>(m.face(f)[i])]) {
                    canDelete[static_cast<std::size_t>(m.face(f)[i])] = 0;
                    --nCollapse;
                }
    }
    return static_cast<label>(std::count(canDelete.begin(), canDelete.end(), 1));
}

}  // namespace

int runSnappyHexMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-dict")
                dictPath = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela snappyHexMesh [-case <dir>] [-dict <file>] [-overwrite]\n"
                             "Castellate a hexahedral mesh (refinement regions) as OpenFOAM's snappyHexMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        Out out;
        out.precision = control.writePrecision;
        CpuTimer timer;
        std::cout << "Create time\n\n";
        const std::string startName = io::timeName(control.startTime, control);
        std::cout << "Create mesh for time = " << startName << "\n\n";
        const fs::path meshDir = io::polyMeshDir(caseDir);
        State st;
        st.mesh = io::readPolyMesh(meshDir.string(), &st.extras, false);
        std::cout << "Read mesh in = " << timer.increment() << " s\n";
        if (fs::exists(meshDir / "cellLevel") || fs::exists(meshDir / "pointLevel"))
            io::refuse(kTool, "meshes that are already refined (cellLevel/pointLevel)");
        for (const auto& p : st.mesh.patches)
            if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processor" || p.type == "cyclicSlip" ||
                p.type == "processorCyclic" || p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI")
                io::refuse(kTool, "coupled patches (" + p.name + ")");

        const fs::path dictFile = dictPath.empty() ? root / "system" / "snappyHexMeshDict" : fs::path(dictPath);
        const io::Dictionary dict = io::readDictionary(dictFile.string());
        auto sub = [&](const io::Dictionary& d, const char* k) -> const io::Dictionary& {
            if (!d.isDict(k)) fatal(std::string("Entry '") + k + "' not found in dictionary " + dictFile.string());
            return d.subDict(k);
        };
        const io::Dictionary& geometryDict = sub(dict, "geometry");
        const io::Dictionary& refineDict = sub(dict, "castellatedMeshControls");
        const io::Dictionary& motionDict = sub(dict, "meshQualityControls");
        sub(dict, "snapControls");
        sub(dict, "addLayersControls");

        // Merge distance.
        Vec3 bbMin = st.mesh.points.empty() ? Vec3{} : st.mesh.points[0], bbMax = bbMin;
        for (const Vec3& p : st.mesh.points) {
            bbMin = Vec3{std::min(bbMin.x, p.x), std::min(bbMin.y, p.y), std::min(bbMin.z, p.z)};
            bbMax = Vec3{std::max(bbMax.x, p.x), std::max(bbMax.y, p.y), std::max(bbMax.z, p.z)};
        }
        const double mergeTol = dict.get<double>("mergeTolerance");
        const Vec3 span = bbMax - bbMin;
        const double mergeDist = mergeTol * std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
        std::cout << "\nOverall mesh bounding box  : " << out.vec(bbMin) << " " << out.vec(bbMax)
                  << "\nRelative tolerance         : " << out.num(mergeTol)
                  << "\nAbsolute matching distance : " << out.num(mergeDist) << "\n\n";
        if (control.writeFormat == "ascii" && mergeTol < std::pow(10.0, -control.writePrecision))
            fatal("Your current settings specify ASCII writing with " + std::to_string(control.writePrecision) +
                  " digits precision.\nYour merging tolerance (" + out.num(mergeTol) +
                  ") is finer than this.\nChange to binary writeFormat, or increase the writePrecision\n"
                  "or adjust the merge tolerance (mergeTol).");
        const bool keepPatches = dict.getOrDefault<bool>("keepPatches", false);
        if (dict.getOrDefault<label>("debug", 0) != 0 || dict.found("debugFlags") || dict.found("writeFlags"))
            io::refuse(kTool, "debug and write flags");

        // Geometry.
        std::vector<Shape> shapes;
        for (const io::Entry* e : geometryDict.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& g = e->dict();
            std::string type = g.get<std::string>("type");
            if (type.rfind("searchable", 0) == 0) {
                type = type.substr(10);
                if (!type.empty()) type[0] = static_cast<char>(std::tolower(type[0]));
            }
            Shape s;
            s.name = g.found("name") ? g.get<std::string>("name") : e->keyword();
            s.type = type;
            if (type == "box") {
                s.a = readVec(g, "min");
                s.b = readVec(g, "max");
            } else if (type == "sphere") {
                s.a = g.found("origin") ? readVec(g, "origin") : readVec(g, "centre");
                s.radius = g.get<double>("radius");
            } else if (type == "cylinder") {
                s.a = readVec(g, "point1");
                s.b = readVec(g, "point2");
                s.radius = g.get<double>("radius");
            } else {
                io::refuse(kTool, "geometry of type " + g.get<std::string>("type") + " (" + e->keyword() + ")");
            }
            shapes.push_back(s);
        }

        // Refinement surfaces and features.
        std::cout << "Reading refinement surfaces.\n";
        if (refineDict.isDict("refinementSurfaces") && !refineDict.subDict("refinementSurfaces").empty())
            io::refuse(kTool, "refinementSurfaces");
        std::cout << "Read refinement surfaces in = " << timer.increment() << " s\n\n";

        // Shells.
        std::cout << "Reading refinement shells.\n";
        std::vector<Shell> shells;
        const io::Dictionary& regions = sub(refineDict, "refinementRegions");
        std::set<std::string> unmatched;
        for (const io::Entry* e : regions.entries()) unmatched.insert(e->keyword());
        for (std::size_t g = 0; g < shapes.size(); ++g) {
            const io::Entry* e = regions.findEntry(shapes[g].name);
            if (!e) continue;
            unmatched.erase(e->keyword());
            const io::Dictionary& d = e->dict();
            const std::string mode = d.get<std::string>("mode");
            if (mode == "distance") io::refuse(kTool, "refinement regions of mode distance");
            if (mode != "inside" && mode != "outside") fatal("Unknown refinement mode " + mode);
            for (const char* k : {"levelIncrement", "smoothDirection", "gapLevel", "regions"})
                if (d.found(k)) io::refuse(kTool, std::string("refinement regions with ") + k);
            // levels ((distance level) ...): one pair for inside/outside.
            const io::TokenList& toks = d.lookupStream("levels");
            std::vector<double> nums;
            for (const auto& t : toks)
                if (t.isNumber()) nums.push_back(t.number());
            if (nums.size() != 2)
                fatal("For refinement mode " + mode + " specify only one distance+level. (its distance gets discarded)");
            Shell sh;
            sh.geom = static_cast<label>(g);
            sh.inside = mode == "inside";
            sh.level = static_cast<label>(nums[1]);
            if (sh.level < -1) fatal("Shell " + shapes[g].name + " has illegal refinement level " + std::to_string(sh.level));
            if (sh.level == -1) io::refuse(kTool, "refinement level -1 (cell removal)");
            shells.push_back(sh);
            std::cout << "Refinement level " << sh.level << " for all cells " << mode << " " << shapes[g].name << "\n";
        }
        if (!unmatched.empty()) io::refuse(kTool, "refinementRegions entries that name no geometry");
        std::cout << "Read refinement shells in = " << timer.increment() << " s\n\n";
        std::cout << "Setting refinement level of surface to be consistent with shells.\n";
        std::cout << "Checked shell refinement in = " << timer.increment() << " s\n\n";
        if (refineDict.isDict("limitRegions") && !refineDict.subDict("limitRegions").empty())
            io::refuse(kTool, "limitRegions");

        std::cout << "Reading features.\n";
        if (refineDict.found("features")) {
            const io::TokenList& t = refineDict.lookupStream("features");
            bool any = false;
            for (const auto& tok : t)
                if (!tok.isPunct()) any = true;
            if (any) io::refuse(kTool, "features");
        }
        std::cout << "Read features in = " << timer.increment() << " s\n\n";

        // Refinement parameters.
        refineDict.get<label>("maxGlobalCells");
        const label maxLocalCells = refineDict.get<label>("maxLocalCells");
        const label minRefineCells = refineDict.get<label>("minRefinementCells");
        const label nBufferLayers = refineDict.get<label>("nCellsBetweenLevels");
        const label maxGlobalCells = refineDict.get<label>("maxGlobalCells");
        refineDict.get<bool>("allowFreeStandingZoneFaces");
        refineDict.get<double>("resolveFeatureAngle");
        if (!refineDict.getOrDefault<bool>("useTopologicalSnapDetection", true))
            io::refuse(kTool, "useTopologicalSnapDetection false");
        const bool handleSnapProblems = refineDict.getOrDefault<bool>("handleSnapProblems", true);
        const bool interfaceRefine = refineDict.getOrDefault<bool>("interfaceRefine", true);
        if (refineDict.getOrDefault<label>("nCellZoneErodeIter", 0) != 0) io::refuse(kTool, "nCellZoneErodeIter");
        if (minRefineCells == -1) io::refuse(kTool, "minRefinementCells -1");
        if (nBufferLayers < 1) fatal("Illegal maxFaceDiff " + std::to_string(nBufferLayers) + "\nValue should be >= 1");
        if (nBufferLayers > 2) io::refuse(kTool, "nCellsBetweenLevels above 2");
        if (refineDict.found("locationsOutsideMesh")) io::refuse(kTool, "locationsOutsideMesh");
        if (refineDict.found("locationsInMesh")) io::refuse(kTool, "locationsInMesh");
        if (!refineDict.found("locationInMesh")) io::refuse(kTool, "a case without locationInMesh");
        const Vec3 location = readVec(refineDict, "locationInMesh");
        const io::Dictionary* fzControls = refineDict.findDict("faceZoneControls");

        const bool wantRefine = dict.get<bool>("castellatedMesh");
        const bool wantSnap = dict.get<bool>("snap");
        const bool wantLayers = dict.get<bool>("addLayers");
        if (!wantRefine) io::refuse(kTool, "castellatedMesh false");
        if (wantSnap) io::refuse(kTool, "snapping (snap true)");
        if (wantLayers) io::refuse(kTool, "layer addition (addLayers true)");
        if (!dict.getOrDefault<bool>("mergePatchFaces", true) || dict.getOrDefault<bool>("mergeAcrossPatches", false))
            io::refuse(kTool, "mergePatchFaces false / mergeAcrossPatches");
        const quality::Controls qc = quality::readControls(motionDict);
        if (nonManifoldPoints(st.mesh, quality::cellFaces(st.mesh)) > 0)
            io::refuse(kTool, "meshes with non-manifold boundary points");
        if (duplicateFacePairs(st.mesh) > 0) io::refuse(kTool, "meshes with baffles");

        zonesToLists(st);
        PolyMesh& mesh = st.mesh;
        auto hexPtr = std::make_unique<HexRefinement>(mesh);
        if (hexPtr->nProtected() > 0) io::refuse(kTool, "background meshes with cells that are not hexahedra");

        auto edgeTest = [&](label nRetest) {
            std::cout << "Edge intersection testing:\n    Number of edges             : " << mesh.nFaces()
                      << "\n    Number of edges to retest   : " << nRetest
                      << "\n    Number of intersected edges : 0\n";
        };
        auto printMeshInfo = [&](const std::string& msg) {
            std::cout << msg << " : cells:" << mesh.nCells << "  faces:" << mesh.nFaces() << "  points:" << mesh.nPoints()
                      << "\nCells per refinement level:\n";
            const auto& lv = hexPtr->cellLevel();
            const label maxL = lv.empty() ? 0 : *std::max_element(lv.begin(), lv.end());
            std::vector<label> n(static_cast<std::size_t>(maxL + 1), 0);
            for (label l : lv) ++n[static_cast<std::size_t>(l)];
            for (std::size_t l = 0; l < n.size(); ++l) std::cout << "    " << l << '\t' << n[l] << "\n";
        };

        std::cout << "\nDetermining initial surface intersections\n-----------------------------------------\n\n";
        edgeTest(0);
        edgeTest(mesh.nFaces());
        std::cout << "Calculated surface intersections in = " << timer.increment() << " s\n\n";
        printMeshInfo("Initial mesh");

        std::cout << "\nAdding patches for surface regions\n----------------------------------\n\n";
        std::cout << std::left << std::setw(6) << "Patch" << std::setw(20) << "Type" << std::setw(30) << "Region"
                  << "\n" << std::setw(6) << "-----" << std::setw(20) << "----" << std::setw(30) << "------" << "\n";
        std::cout << "Added patches in = " << timer.increment() << " s\n\n";

        // Patches for faceZones (in hash order), removed again at the end
        // when they get no faces.
        std::vector<std::string> meshedPatches;
        {
            FoamHashOrder order(128);
            for (const auto& z : st.extras.faceZones) order.insert(z.name);
            const std::vector<std::string> names = order.keys();
            if (!names.empty()) {
                std::cout << "\nAdding patches for face zones\n-----------------------------\n\n";
                std::cout << std::setw(6) << "Patch" << std::setw(20) << "Type" << std::setw(30) << "Name"
                          << std::setw(30) << "FaceZone" << std::setw(10) << "FaceType" << "\n"
                          << std::setw(6) << "-----" << std::setw(20) << "----" << std::setw(30) << "----"
                          << std::setw(30) << "--------" << std::setw(10) << "--------" << "\n";
            }
            for (const std::string& fz : names) {
                std::string type = "wall";
                std::string faceType = "internal";
                if (fzControls && fzControls->isDict(fz)) {
                    const io::Dictionary& d = fzControls->subDict(fz);
                    if (d.isDict("patchInfo")) type = d.subDict("patchInfo").get<std::string>("type");
                    faceType = d.getOrDefault<std::string>("faceType", "internal");
                }
                if (faceType != "internal") io::refuse(kTool, "faceZones of faceType " + faceType);
                std::string slave = fz + "_slave";
                if (const auto i = fz.find("_to_"); i != std::string::npos)
                    slave = fz.substr(i + 4) + "_to_" + fz.substr(0, i);
                for (const std::string& pn : {fz, slave}) {
                    label idx = -1;
                    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                        if (mesh.patches[p].name == pn) idx = static_cast<label>(p);
                    if (idx >= 0) io::refuse(kTool, "faceZone patches that already exist (" + pn + ")");
                    Patch np;
                    np.name = pn;
                    np.type = type;
                    np.start = mesh.nFaces();
                    np.size = 0;
                    mesh.patches.push_back(np);
                    io::Dictionary pd;
                    pd.setText("type", type);
                    st.extras.patches.push_back(patchEntry(pn, pd, kTool));
                    meshedPatches.push_back(pn);
                    std::cout << std::setw(6) << mesh.patches.size() - 1 << std::setw(20) << type << std::setw(30) << pn
                              << std::setw(30) << fz << std::setw(10) << faceType << "\n";
                }
            }
            if (!names.empty()) std::cout << "\n";
        }
        edgeTest(0);
        std::cout << "Selecting decompositionMethod none [1]\n";
        // The engine works on the mesh with the added patches.
        hexPtr = std::make_unique<HexRefinement>(mesh);
        HexRefinement& hex = *hexPtr;

        // ------------------------------------------------------------ refinement
        std::cout << "\nRefinement phase\n----------------\n\n";
        auto findLocation = [&]() {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            const label c = quality::findCell(mesh, g, cells, quality::faceBasePoints(mesh, g), location);
            if (c < 0)
                fatal("Point " + out.vec(location) + " is not inside the mesh or on a face or edge.\nBounding box of the mesh:" +
                      out.vec(bbMin) + " " + out.vec(bbMax));
            return c;
        };
        std::cout << "Found point " << out.vec(location) << " in cell " << findLocation() << " on processor 0\n";

        auto refineCells = [&](const std::vector<label>& cellsToRefine, const std::string& msg) {
            const MeshGeometry g = computeGeometry(mesh);
            const label nOldCells = mesh.nCells;
            const std::vector<label> oldPointLevel = hex.pointLevel(), oldCellLevel = hex.cellLevel();
            const HexRefinementMap map = hex.refine(cellsToRefine, g.cellCentres, g.faceCentres);
            PolyMesh nm = hex.mesh();
            orderHexRefinementFaces(mesh, oldPointLevel, oldCellLevel, cellsToRefine, nm);
            hex.adoptFaceStarts(nm);
            // Zones.
            std::vector<label> cz(static_cast<std::size_t>(nm.nCells), -1), fz(static_cast<std::size_t>(nm.nFaces()), -1),
                pz(static_cast<std::size_t>(nm.nPoints()), -1);
            std::vector<char> ff(static_cast<std::size_t>(nm.nFaces()), 0);
            for (label c = 0; c < nm.nCells; ++c) {
                const label o = map.cellMap[static_cast<std::size_t>(c)];
                if (o >= 0) cz[static_cast<std::size_t>(c)] = st.cellZone[static_cast<std::size_t>(o)];
            }
            for (label f = 0; f < nm.nFaces(); ++f)
                if (map.faceKind[static_cast<std::size_t>(f)] == HexRefinementMap::FaceKind::copy) {
                    const label o = map.faceMap[static_cast<std::size_t>(f)];
                    if (o >= 0) {
                        fz[static_cast<std::size_t>(f)] = st.faceZone[static_cast<std::size_t>(o)];
                        ff[static_cast<std::size_t>(f)] = st.faceFlip[static_cast<std::size_t>(o)];
                    }
                }
            for (label p = 0; p < nm.nPoints(); ++p) {
                const label o = map.pointMap[static_cast<std::size_t>(p)];
                if (o >= 0) pz[static_cast<std::size_t>(p)] = st.pointZone[static_cast<std::size_t>(o)];
            }
            // Changed faces (meshRefinement::getChangedFaces).
            std::vector<char> oldRefine(static_cast<std::size_t>(nOldCells), 0);
            for (label c : cellsToRefine) oldRefine[static_cast<std::size_t>(c)] = 1;
            auto touched = [&](label newCell) {
                const label o = map.cellMap[static_cast<std::size_t>(newCell)];
                return !(o >= 0 && !oldRefine[static_cast<std::size_t>(o)]);
            };
            const auto nCells = quality::cellFaces(nm);
            std::vector<char> changed(static_cast<std::size_t>(nm.nFaces()), 0);
            auto markCell = [&](label c) {
                for (label f : nCells[static_cast<std::size_t>(c)]) changed[static_cast<std::size_t>(f)] = 1;
            };
            for (label f = 0; f < nm.nInternalFaces(); ++f)
                if (touched(nm.owner[static_cast<std::size_t>(f)]) || touched(nm.neighbour[static_cast<std::size_t>(f)])) {
                    markCell(nm.owner[static_cast<std::size_t>(f)]);
                    markCell(nm.neighbour[static_cast<std::size_t>(f)]);
                }
            for (label f = nm.nInternalFaces(); f < nm.nFaces(); ++f)
                if (touched(nm.owner[static_cast<std::size_t>(f)])) markCell(nm.owner[static_cast<std::size_t>(f)]);
            mesh = nm;
            st.cellZone = std::move(cz);
            st.faceZone = std::move(fz);
            st.faceFlip = std::move(ff);
            st.pointZone = std::move(pz);
            edgeTest(static_cast<label>(std::count(changed.begin(), changed.end(), 1)));
            std::cout << "Refined mesh in = " << timer.increment() << " s\n";
            printMeshInfo("After refinement " + msg);
        };
        auto refineStop = [&](label n, bool stop, const char* what) {
            std::cout << "Determined cells to refine in = " << timer.increment() << " s\n";
            std::cout << "Selected for " << what << " : " << n << " cells (out of " << mesh.nCells << ")\n";
            if (stop) {
                std::cout << "Stopping refining since too few cells selected.\n\n";
                return true;
            }
            if (mesh.nCells >= maxLocalCells) io::refuse(kTool, "meshes reaching maxLocalCells (load balancing)");
            return false;
        };

        // Surface refinement (no surfaces: nothing marked).
        std::cout << "\nSurface refinement iteration 0\n------------------------------\n\n";
        std::cout << "Marked for refinement due to surface intersection          : 0 cells.\n";
        refineStop(0, true, "refinement");

        // Remove cells beyond the surfaces (one buffer layer; nothing to
        // remove without surfaces when the mesh is in one piece).
        label nRegions = 0;
        auto regionReport = [&]() {
            const std::vector<label> region = cellRegions(mesh, nRegions);
            const label c = findLocation();
            std::cout << "Setting cellZones according to locationsInMesh:\nLocation : " << out.vec(location)
                      << "\n    cellZone : none\n\n";
            std::cout << "For cellZone none found point " << out.vec(location) << " in global region "
                      << region[static_cast<std::size_t>(c)] << " out of " << nRegions << " regions.\n";
            if (nRegions > 1) io::refuse(kTool, "meshes in more than one piece (cells unreachable from locationInMesh)");
        };
        std::cout << "\nRemoving mesh beyond surface intersections\n------------------------------------------\n\n";
        for (int pass = 0; pass < 2; ++pass) {
            regionReport();
            std::cout << "Keeping all cells containing inside points\nSelected for keeping : " << mesh.nCells << " cells.\n";
            edgeTest(0);
        }

        // Shell refinement.
        label overallMaxShellLevel = 0;
        for (const Shell& s : shells) overallMaxShellLevel = std::max(overallMaxShellLevel, s.level);
        if (maxGlobalCells <= 0) fatal("maxGlobalCells must be positive");
        for (label iter = 0; iter < 100; ++iter) {
            std::cout << "\nShell refinement iteration " << iter << "\n----------------------------\n\n";
            std::vector<label> candidates;
            if (mesh.nCells >= maxGlobalCells) {
                std::cout << "No cells marked for refinement since reached limit " << maxGlobalCells << ".\n";
            } else {
                std::cout << "Marked for refinement due to distance to explicit features : 0 cells.\n";
                const MeshGeometry g = computeGeometry(mesh);
                const auto& lv = hex.cellLevel();
                std::vector<label> maxLevel(lv.begin(), lv.end());
                for (const Shell& s : shells)
                    for (label c = 0; c < mesh.nCells; ++c)
                        if (s.level > maxLevel[static_cast<std::size_t>(c)] &&
                            shapes[static_cast<std::size_t>(s.geom)].inside(g.cellCentres[static_cast<std::size_t>(c)]) == s.inside)
                            maxLevel[static_cast<std::size_t>(c)] = s.level;
                for (label c = 0; c < mesh.nCells; ++c)
                    if (maxLevel[static_cast<std::size_t>(c)] > lv[static_cast<std::size_t>(c)]) candidates.push_back(c);
                std::cout << "Marked for refinement due to refinement shells             : " << candidates.size()
                          << " cells.\n";
            }
            const auto cells = quality::cellFaces(mesh);
            const std::vector<label> toRefine = consistentSlowRefinement(mesh, cells, hex.cellLevel(), nBufferLayers,
                                                                         candidates, {}, 1, {});
            const label n = static_cast<label>(toRefine.size());
            if (refineStop(n, n == 0 || (iter >= overallMaxShellLevel && n <= minRefineCells), "internal refinement"))
                break;
            refineCells(toRefine, "shell refinement iteration " + std::to_string(iter));
        }

        // Dangling coarse cells (21: 1 coarse + 5 refined faces, 24: 6
        // refined faces).
        for (label nFaces : {21, 24}) {
            for (label iter = 0; iter < 100; ++iter) {
                std::cout << "\nDangling coarse cells refinement iteration " << iter
                          << "\n--------------------------------------------\n\n";
                const auto cells = quality::cellFaces(mesh);
                std::vector<char> flags(static_cast<std::size_t>(mesh.nCells), 0);
                for (label c = 0; c < mesh.nCells; ++c) {
                    label nInt = 0;
                    for (label f : cells[static_cast<std::size_t>(c)])
                        if (f < mesh.nInternalFaces()) ++nInt;
                    if (nInt == nFaces) flags[static_cast<std::size_t>(c)] = 1;
                }
                hex.consistentRefinement(flags);
                std::vector<label> toRefine;
                for (label c = 0; c < mesh.nCells; ++c)
                    if (flags[static_cast<std::size_t>(c)]) toRefine.push_back(c);
                const label n = static_cast<label>(toRefine.size());
                if (refineStop(n, n == 0 || (iter >= 1 && n <= minRefineCells), "refinement")) break;
                refineCells(toRefine, "coarse cell refinement iteration " + std::to_string(iter));
            }
        }
        if (interfaceRefine) {
            // Only faces hit by a surface start transition refinement.
            std::cout << "\nRefinement transition refinement iteration 0\n--------------------------------------------\n\n";
            refineStop(0, true, "refinement");
        }

        // ------------------------------------------------------------ baffles and zones
        const label masterPatch = meshedPatches.empty() ? -1 : static_cast<label>(mesh.patches.size() - meshedPatches.size());
        auto problemCells = [&]() {
            std::cout << "\nIntroducing baffles to block off problem cells\n"
                         "----------------------------------------------\n\n";
            if (masterPatch >= 0 && mesh.nFaces() > 0) {
                const MeshGeometry g = computeGeometry(mesh);
                std::cerr << "--> FOAM Warning : \n";
                std::cout << "    Did not visit some faces, e.g. face 0 at " << out.vec(g.faceCentres[0])
                          << "\nAssigning these faces to patch " << masterPatch << "\n";
            }
            std::cout << "markFacesOnProblemCells : marked 0 additional internal faces to be converted into baffles.\n";
            std::cout << "Analyzed problem cells in = " << timer.increment() << " s\n\n";
            std::cout << "\nIntroducing baffles to delete problem cells.\n\n";
            std::cout << "Created baffles in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After introducing baffles");
        };
        auto baffleAndSplit = [&](bool handle) {
            std::cout << "Introducing baffles for 0 faces that are intersected by the surface.\n\n";
            regionReport();
            std::cout << "Created baffles in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After introducing baffles");
            if (handle) problemCells();
            regionReport();
            std::cout << "\nRemove unreachable sections of mesh\n-----------------------------------\n\n";
            std::cout << "Split mesh in = " << timer.increment() << " s\n\n\n";
            printMeshInfo("After subsetting");
        };
        auto mergeFreeStanding = [&]() {
            std::cout << "\nMerge free-standing baffles\n---------------------------\n\n";
            std::cout << "freeStandingBaffles : detected 0 free-standing baffles out of 0\n\n";
            std::cout << "Detected free-standing baffles : 0\n";
            std::cout << "Merged free-standing baffles in = " << timer.increment() << " s\n\n\n";
        };
        std::cout << "\nSplitting mesh at surface intersections\n---------------------------------------\n\n";
        baffleAndSplit(handleSnapProblems);
        if (!handleSnapProblems) mergeFreeStanding();

        // zonify: no named surfaces; every location is zone "none".
        {
            std::cout << "\nIntroducing zones for interfaces\n--------------------------------\n\n";
            std::cout << "Setting cellZones according to locationsInMesh:\nLocation : " << out.vec(location)
                      << "\n    cellZone : none\n\n";
            const std::vector<label> region = cellRegions(mesh, nRegions);
            std::cout << "For cellZone none found point " << out.vec(location) << " in global region "
                      << region[static_cast<std::size_t>(findLocation())] << " out of " << nRegions << " regions.\n";
            std::cout << "Setting faceZones according to neighbouring cellZones:\n\n";
            if (!st.extras.cellZones.empty()) {
                std::cout << "CellZones:\n";
                for (std::size_t z = 0; z < st.extras.cellZones.size(); ++z)
                    std::cout << "    " << st.extras.cellZones[z].name << "\tsize:"
                              << std::count(st.cellZone.begin(), st.cellZone.end(), static_cast<label>(z)) << "\n";
                std::cout << "\n";
            }
            if (!st.extras.faceZones.empty()) {
                std::cout << "FaceZones:\n";
                for (std::size_t z = 0; z < st.extras.faceZones.size(); ++z)
                    std::cout << "    " << st.extras.faceZones[z].name << "\tsize:"
                              << std::count(st.faceZone.begin(), st.faceZone.end(), static_cast<label>(z)) << "\n";
                std::cout << "\n";
            }
            edgeTest(0);
        }

        std::cout << "\nHandling cells with snap problems\n---------------------------------\n\n";
        baffleAndSplit(handleSnapProblems);
        mergeFreeStanding();
        std::cout << "dupNonManifoldPoints : Found : " << nonManifoldPoints(mesh, quality::cellFaces(mesh))
                  << " non-manifold points (out of " << mesh.nPoints() << ")\n";
        std::cout << "Detected unsplittable baffles : 0\n";

        std::cout << "\nMerge refined boundary faces\n----------------------------\n\n";
        std::cout << "Merging 0 sets of faces.\n\nNo faces merged ...\n";
        const double minCos = std::cos(45.0 * 3.14159265358979323846 / 180.0);
        std::cout << "\nMerging all points on surface that\n- are used by only two boundary faces and\n"
                     "- make an angle with a cosine of more than "
                  << out.num(minCos) << ".\n\n";
        if (straightEdgePoints(mesh, minCos) > 0) io::refuse(kTool, "meshes with straight-edge points to remove");
        std::cout << "No straight edges simplified and no points removed ...\n";

        // Remove patches without faces.
        if (!keepPatches) {
            std::vector<Patch> keptPatches;
            std::vector<io::PatchInfo> keptInfo;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].size > 0) {
                    keptPatches.push_back(mesh.patches[p]);
                    keptInfo.push_back(st.extras.patches[p]);
                }
            mesh.patches = keptPatches;
            st.extras.patches = keptInfo;
        }

        // ------------------------------------------------------------ write
        printMeshInfo("Refined mesh");
        const std::string tname = overwrite ? "constant" : io::timeName(control.startTime + control.deltaT, control);
        std::cout << "Writing mesh to time " << tname << "\n";
        const fs::path outDir = overwrite ? meshDir : root / tname / "polyMesh";
        const std::string location0 = (fs::path(tname) / "polyMesh").string();
        listsToZones(st);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        fs::remove_all(outDir / "sets");
        fs::create_directories(outDir);
        io::writePolyMesh(mesh, outDir.string(), wo, &st.extras, location0);
        for (const char* z : {"cellZones", "faceZones", "pointZones"})
            if (!fs::exists(outDir / z)) {
                const std::string key = std::string(z) == "cellZones"   ? "cellLabels"
                                        : std::string(z) == "faceZones" ? "faceLabels"
                                                                        : "pointLabels";
                io::writeZones({}, (outDir / z).string(), "regIOobject", key.c_str(), wo, location0);
            }
        writeLabelList(outDir / "cellLevel", "labelList", location0, "cellLevel", hex.cellLevel(), wo);
        writeLabelList(outDir / "pointLevel", "labelList", location0, "pointLevel", hex.pointLevel(), wo);
        writeLabelList(outDir / "surfaceIndex", "labelList", location0, "surfaceIndex",
                       std::vector<label>(static_cast<std::size_t>(mesh.nFaces()), -1), wo);
        {
            io::WriteOptions ascii = wo;
            ascii.binary = false;
            std::ostringstream ls;
            ls << io::fileHeader("uniformDimensionedScalarField", location0, "level0Edge", ascii);
            ls.precision(control.writePrecision);
            ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n\n"
               << io::fileFooter();
            io::writeFileContents((outDir / "level0Edge").string(), ls.str(), false);
        }
        std::cout << "Wrote mesh in = " << timer.increment() << " s.\n";
        std::cout << "Mesh refined in = " << timer.increment() << " s.\n";

        // Final check.
        std::cout << "Checking final mesh ...\n";
        {
            const MeshGeometry g = computeGeometry(mesh);
            const auto cells = quality::cellFaces(mesh);
            std::vector<label> all(static_cast<std::size_t>(mesh.nFaces()));
            std::iota(all.begin(), all.end(), 0);
            std::vector<char> wrong;
            std::vector<label> order;
            std::string log;
            const label nErrors = quality::checkMesh(mesh, g, cells, qc, all, {}, wrong, log, &order);
            std::cout << log;
            if (nErrors > 0) {
                std::cout << "Finished meshing with " << nErrors
                          << " illegal faces (concave, zero area or negative cell pyramid volume)\n";
                // faceSet(mesh, "wrongFaces", nFaces/100) is written in hash order.
                const std::vector<label> labels = labelHashSetOrder(order, mesh.nFaces() / 100);
                io::WriteOptions o = wo;
                o.binary = false;
                fs::create_directories(outDir / "sets");
                std::string s = io::fileHeader("faceSet", location0 + "/sets", "wrongFaces", o);
                s += labelListText(labels);
                s += io::fileFooter();
                io::writeFileContents((outDir / "sets" / "wrongFaces").string(), s, false);
            } else {
                std::cout << "Finished meshing without any errors\n";
            }
        }
        std::cout << "Finished meshing in = " << timer.elapsed() << " s.\nEnd\n\n";
    } catch (const io::UnsupportedError& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\n" << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMesh):\n" << e.what() << "\n";
        return 1;
    }
    return 0;
}

}  // namespace vela::utilities
