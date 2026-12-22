// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela collapseEdges`: OpenFOAM v1912's collapseEdges without face
// collapsing (polyMeshFilter::filterEdges with controlMeshQuality off).
// Edges shorter than collapseEdgesCoeffs/minimumEdgeLength are collapsed
// to one of their points, and points used by exactly two edges that are in
// line to within maximumMergeAngle are merged away; collapses that would
// collapse a cell or pinch a face are undone (edgeCollapser's
// consistentCollapse), the points of each string of collapsed edges merge
// into the lowest-numbered one, at the location of the string's
// highest-priority (then lowest-numbered) master. This repeats on the new
// mesh while it collapses fewer edges than the time before.
//
// Behaviour reproduced (v1912, black-box checked on the biconic25-55Run35
// tutorial and synthetic meshes):
//  - the edge filter factor printed is the per-edge minimum length (all
//    minimumEdgeLength without mesh-quality control); "Face collapsing is
//    on" is printed always (polyMeshFilterSettings adds
//    initialFaceLengthFactor to the coefficients it then tests for
//    emptiness);
//  - point priorities come from <time>/pointPriority (labelMin when
//    absent) and are written there with the mesh;
//  - the faceSet indirectPatchFaces is read when present and written with
//    the mesh in constant/polyMesh/sets; other sets in constant/polyMesh/sets
//    are renumbered and rewritten in place after every change.
// Refused: -collapseFaces, -collapseFaceSet, controlMeshQuality, time
// options, meshes in time directories, zones, coupled patches, and changes
// that OpenFOAM would print warnings for (pinched faces, collapsed cells).

#include "vela/utilities/collapse_edges.hpp"

#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "edge_collapse.hpp"
#include "field_files.hpp"
#include "mesh_cutter.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "collapseEdges";
constexpr label kLabelMin = INT32_MIN;
constexpr label kLabelMax = INT32_MAX;

double magOf(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }

// pointEdgeCollapse: collapse location, index (master point; -2 none) and
// priority.
struct PointInfo {
    Vec3 point{1e15, 1e15, 1e15};
    label index = -2;
    label priority = -2;
};

// Mesh connectivity as OpenFOAM's primitiveMesh holds it.
struct Topo {
    std::vector<std::pair<label, label>> edges;  // start < end
    std::vector<std::vector<label>> pointEdges;  // ascending
    std::vector<std::vector<label>> faceEdges;   // per face vertex
    std::vector<std::vector<label>> cellFaces;   // owned then neighboured, ascending
    std::vector<std::vector<label>> pointFaces;

    explicit Topo(const PolyMesh& m) {
        const auto idx = cutter::foamEdgeNumbers(m);
        edges.resize(idx.size());
        for (const auto& [k, e] : idx)
            edges[static_cast<std::size_t>(e)] = {static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu)};
        pointEdges.resize(static_cast<std::size_t>(m.nPoints()));
        for (std::size_t e = 0; e < edges.size(); ++e) {
            pointEdges[static_cast<std::size_t>(edges[e].first)].push_back(static_cast<label>(e));
            pointEdges[static_cast<std::size_t>(edges[e].second)].push_back(static_cast<label>(e));
        }
        faceEdges.resize(static_cast<std::size_t>(m.nFaces()));
        pointFaces.resize(static_cast<std::size_t>(m.nPoints()));
        for (label f = 0; f < m.nFaces(); ++f) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            for (label i = 0; i < n; ++i) {
                faceEdges[static_cast<std::size_t>(f)].push_back(idx.at(cutter::edgeKey(v[i], v[(i + 1) % n])));
                pointFaces[static_cast<std::size_t>(v[i])].push_back(f);
            }
        }
        cellFaces.resize(static_cast<std::size_t>(m.nCells));
        for (label f = 0; f < m.nFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < m.nInternalFaces(); ++f)
            cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    }
};

std::string num(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

std::string spaces(int level) { return std::string(static_cast<std::size_t>(4 * level), ' '); }

// The boundary patch of face f (-1: internal).
label patchOf(const PolyMesh& m, label f) {
    if (f < m.nInternalFaces()) return -1;
    for (std::size_t p = 0; p < m.patches.size(); ++p)
        if (f >= m.patches[p].start && f < m.patches[p].start + m.patches[p].size) return static_cast<label>(p);
    throw std::runtime_error("internal: face " + std::to_string(f) + " in no patch");
}

std::vector<TopoFace> facesOf(const PolyMesh& m) {
    std::vector<TopoFace> tf(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) {
        TopoFace& t = tf[static_cast<std::size_t>(f)];
        t.v.assign(m.face(f), m.face(f) + m.faceSize(f));
        t.own = m.owner[static_cast<std::size_t>(f)];
        t.nei = f < m.nInternalFaces() ? m.neighbour[static_cast<std::size_t>(f)] : -1;
        t.patch = patchOf(m, f);
        t.master = f;
    }
    return tf;
}

// A set file of constant/polyMesh/sets, as topoSet keeps it.
struct SetFile {
    std::string name, cls;
    std::vector<label> labels;  // ascending
};

void writeSet(const fs::path& dir, const SetFile& s, const io::WriteOptions& wo) {
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::WriteOptions so = wo;
    so.binary = false;  // OpenFOAM writes set labels as text
    std::string text = io::fileHeader(s.cls.c_str(), "constant/polyMesh/sets", s.name, wo);
    const std::size_t at = text.size();
    io::appendLabelList(text, s.labels.data(), s.labels.size(), so);
    // (v2412 HashSet::writeList: a long list after a blank line, a short one
    // ended at its bracket.)
    if (!io::foundationDialect() && io::esiVersion() >= 2412) {
        io::foundationListGap(text, at, false);
        if (s.labels.size() <= 10 && text.back() == '\n') text.pop_back();
    }
    text += io::fileFooter();
    io::writeFileContents((dir / s.name).string(), text, wo.compress);
}

void mapSet(SetFile& s, const std::vector<label>& reverseMap) {
    std::vector<label> out;
    for (label x : s.labels) {
        if (x < 0 || x >= static_cast<label>(reverseMap.size())) continue;
        const label n = reverseMap[static_cast<std::size_t>(x)];
        if (n >= 0) out.push_back(n);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    s.labels = std::move(out);
}

struct Settings {
    double minLen = 0, maxCos = 1;
};

class Filter {
public:
    Filter(PolyMesh mesh, std::vector<label> priority, const Settings& s, std::vector<SetFile>& fileSets,
           SetFile& indirect, const fs::path& setsDir, const io::WriteOptions& wo, io::MeshExtras& zones)
        : m_(std::move(mesh)),
          zones_(zones),
          prio_(std::move(priority)),
          s_(s),
          fileSets_(fileSets),
          indirect_(indirect),
          setsDir_(setsDir),
          wo_(wo) {}

    PolyMesh& mesh() { return m_; }

    // edgeCollapser::consistentCollapse + setRefinement of given edges and
    // collapse locations (modifyMesh), logged at the given indent level.
    void collapseGiven(const std::map<label, Vec3>& loc, std::vector<char> collapse, int indent, const char* tool) {
        indent_ = indent;
        tool_ = tool;
        filterMode_ = false;
        const Topo t(m_);
        std::vector<PointInfo> info;
        consistentCollapse(t, loc, collapse, info);
        apply(t, info);
    }
    const std::vector<label>& priority() const { return prio_; }

    // One filterEdges pass; returns the number of edges collapsed.
    label pass() {
        const Topo t(m_);
        const std::size_t nE = t.edges.size();
        const std::size_t nP = static_cast<std::size_t>(m_.nPoints());
        std::vector<char> collapse(nE, 0);
        std::map<label, Vec3> loc;  // collapsePointToLocation

        // markSmallEdges
        label nSmall = 0;
        for (std::size_t e = 0; e < nE; ++e) {
            if (collapse[e]) continue;
            const auto [a, b] = t.edges[e];
            if (magOf(pt(b) - pt(a)) < s_.minLen) {
                collapse[e] = 1;
                const label pa = prio_[static_cast<std::size_t>(a)], pb = prio_[static_cast<std::size_t>(b)];
                const label master = pa >= pb ? a : b;
                loc[master] = pt(master);
                ++nSmall;
            }
        }
        std::cout << spaces(2) << "Collapsing " << nSmall << " small edges\n";

        // markMergeEdges (removePoints::countPointUsage)
        label nMerged = 0;
        {
            std::vector<label> e0(nP, -1), e1(nP, -1);
            for (std::size_t e = 0; e < nE; ++e)
                for (label p : {t.edges[e].first, t.edges[e].second}) {
                    const std::size_t q = static_cast<std::size_t>(p);
                    if (e0[q] == -2) continue;
                    if (e0[q] == -1) {
                        e0[q] = static_cast<label>(e);
                    } else if (e1[q] == -1) {
                        e1[q] = static_cast<label>(e);
                    } else {
                        e0[q] = e1[q] = -2;
                    }
                }
            std::vector<char> canDelete(nP, 0);
            for (std::size_t p = 0; p < nP; ++p) {
                if (e0[p] >= 0 && e1[p] >= 0) {
                    const auto& ea = t.edges[static_cast<std::size_t>(e0[p])];
                    const auto& eb = t.edges[static_cast<std::size_t>(e1[p])];
                    label common = -1;
                    if (ea.first == eb.first || ea.first == eb.second)
                        common = ea.first;
                    else if (ea.second == eb.first || ea.second == eb.second)
                        common = ea.second;
                    const label vl = ea.first == common ? ea.second : ea.first;
                    const label vr = eb.first == common ? eb.second : eb.first;
                    const Vec3 a = normalised(pt(common) - pt(vl));
                    const Vec3 b = normalised(pt(vr) - pt(common));
                    if (a.x * b.x + a.y * b.y + a.z * b.z > s_.maxCos) canDelete[p] = 1;
                } else if (e0[p] == -1) {
                    canDelete[p] = 1;
                }
            }
            for (label f = 0; f < m_.nFaces(); ++f) {
                const label n = m_.faceSize(f);
                const label* v = m_.face(f);
                label nc = 0;
                for (label i = 0; i < n; ++i) nc += canDelete[static_cast<std::size_t>(v[i])] ? 1 : 0;
                if (n - nc < 3)
                    for (label i = 0; i < n && nc > 0; ++i)
                        if (canDelete[static_cast<std::size_t>(v[i])]) {
                            canDelete[static_cast<std::size_t>(v[i])] = 0;
                            --nc;
                        }
            }
            for (std::size_t p = 0; p < nP; ++p) {
                if (!canDelete[p]) continue;
                const auto& pe = t.pointEdges[p];
                if (pe.size() != 2) continue;
                const std::size_t a = static_cast<std::size_t>(pe[0]), b = static_cast<std::size_t>(pe[1]);
                if (collapse[a] || collapse[b]) continue;
                const double la = magOf(pt(t.edges[a].first) - pt(t.edges[a].second));
                const double lb = magOf(pt(t.edges[b].first) - pt(t.edges[b].second));
                const std::size_t e = la <= lb ? a : b;
                collapse[e] = 1;
                const label other = t.edges[e].first == static_cast<label>(p) ? t.edges[e].second : t.edges[e].first;
                const label pp = prio_[p], po = prio_[static_cast<std::size_t>(other)];
                if (pp > po)
                    loc[other] = pt(static_cast<label>(p));
                else
                    loc[static_cast<label>(p)] = pt(other);
                ++nMerged;
            }
        }
        std::cout << spaces(2) << "Collapsing " << nMerged << " in line edges\n";
        if (nSmall + nMerged == 0) return 0;

        std::vector<PointInfo> info;
        consistentCollapse(t, loc, collapse, info);
        label nCollapse = 0;
        for (char c : collapse) nCollapse += c ? 1 : 0;
        std::cout << "\n"
                  << spaces(2) << "Collapsing " << nCollapse << " edges after synchronisation and PointEdgeWave\n";
        if (nCollapse == 0) return 0;

        apply(t, info);
        return nCollapse;
    }

private:
    const Vec3& pt(label p) const { return m_.points[static_cast<std::size_t>(p)]; }

    static Vec3 normalised(const Vec3& v) {
        const double s = magOf(v);
        if (s < 1e-150) return Vec3{0, 0, 0};
        return Vec3{static_cast<scalar>(v.x / s), static_cast<scalar>(v.y / s), static_cast<scalar>(v.z / s)};
    }

    // syncCollapse + PointEdgeWave<pointEdgeCollapse>.
    void syncCollapse(const Topo& t, const std::map<label, Vec3>& loc, const std::vector<char>& collapse,
                      std::vector<PointInfo>& info) const {
        const std::size_t nP = static_cast<std::size_t>(m_.nPoints());
        info.assign(nP, PointInfo{});
        // Seeds: assigned in edge order (later seeds overwrite earlier ones).
        for (std::size_t e = 0; e < t.edges.size(); ++e) {
            if (!collapse[e]) continue;
            const auto [a, b] = t.edges[e];
            label master = a;
            if (prio_[static_cast<std::size_t>(b)] > prio_[static_cast<std::size_t>(a)]) master = b;
            auto it = loc.find(master);
            if (it == loc.end()) {
                master = master == a ? b : a;
                it = loc.find(master);
                if (it == loc.end())
                    throw std::runtime_error("internal: edge " + std::to_string(e) + " has no collapse location");
            }
            PointInfo pec{it->second, master, prio_[static_cast<std::size_t>(master)]};
            info[static_cast<std::size_t>(a)] = pec;
            info[static_cast<std::size_t>(b)] = pec;
        }
        // The wave settles on the best seed of each string of collapsed
        // edges: highest priority, then lowest index.
        std::vector<label> parent(nP);
        std::iota(parent.begin(), parent.end(), 0);
        auto find = [&](label x) {
            while (parent[static_cast<std::size_t>(x)] != x) {
                parent[static_cast<std::size_t>(x)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                x = parent[static_cast<std::size_t>(x)];
            }
            return x;
        };
        for (std::size_t e = 0; e < t.edges.size(); ++e) {
            if (!collapse[e]) continue;
            const label ra = find(t.edges[e].first), rb = find(t.edges[e].second);
            if (ra != rb) parent[static_cast<std::size_t>(std::max(ra, rb))] = std::min(ra, rb);
        }
        std::unordered_map<label, PointInfo> best;
        auto better = [](const PointInfo& a, const PointInfo& b) {
            if (a.priority != b.priority) return a.priority > b.priority;
            return a.index < b.index;
        };
        for (std::size_t p = 0; p < nP; ++p) {
            if (info[p].index == -2) continue;
            const label r = find(static_cast<label>(p));
            auto it = best.find(r);
            if (it == best.end()) {
                best.emplace(r, info[p]);
            } else if (better(info[p], it->second)) {
                it->second = info[p];
            } else if (info[p].index == it->second.index && info[p].priority == it->second.priority) {
                const Vec3 d = info[p].point - it->second.point;
                if (d.x != 0 || d.y != 0 || d.z != 0)
                    io::refuse(tool_, "collapse strings with one master and two locations");
            }
        }
        for (std::size_t p = 0; p < nP; ++p)
            if (info[p].index != -2) info[p] = best.at(find(static_cast<label>(p)));
    }

    void consistentCollapse(const Topo& t, const std::map<label, Vec3>& loc, std::vector<char>& collapse,
                            std::vector<PointInfo>& info) const {
        const std::size_t nP = static_cast<std::size_t>(m_.nPoints());
        const label nF = m_.nFaces();
        while (true) {
            label nUncollapsed = 0;
            syncCollapse(t, loc, collapse, info);
            auto idx = [&](label p) { return info[static_cast<std::size_t>(p)].index; };

            std::vector<char> collapsedFace(static_cast<std::size_t>(nF), 0), marked(nP, 0);
            for (label f = 0; f < nF; ++f) {
                const label n = m_.faceSize(f);
                const label* v = m_.face(f);
                // countEdgesOnFace
                label nEdges = 0;
                for (label i = 0; i < n; ++i) {
                    const label k = idx(v[i]);
                    if (k == -2 || k != idx(v[(i + 1) % n])) ++nEdges;
                }
                collapsedFace[static_cast<std::size_t>(f)] = nEdges < 3;
                if (nEdges < 3) continue;
                // determineDuplicatePointsOnFace
                std::set<label> unique, dup;
                for (label i = 0; i < n; ++i) {
                    const label k = idx(v[i]);
                    if (k != idx(v[(i + n - 1) % n]) && !unique.insert(k).second) dup.insert(k);
                }
                for (label i = 0; i < n; ++i)
                    if (dup.count(idx(v[i]))) marked[static_cast<std::size_t>(v[i])] = 1;
            }
            for (std::size_t p = 0; p < nP; ++p) {
                if (!marked[p]) continue;
                const label k = info[p].index;
                for (label e : t.pointEdges[p]) {
                    const auto& ed = t.edges[static_cast<std::size_t>(e)];
                    const label nb = ed.first == static_cast<label>(p) ? ed.second : ed.first;
                    if (idx(nb) == k && collapse[static_cast<std::size_t>(e)]) {
                        collapse[static_cast<std::size_t>(e)] = 0;
                        ++nUncollapsed;
                    }
                }
            }
            std::vector<char> markedEdges(t.edges.size(), 0);
            for (label c = 0; c < m_.nCells; ++c) {
                const auto& cf = t.cellFaces[static_cast<std::size_t>(c)];
                label nFaces = static_cast<label>(cf.size());
                for (label f : cf)
                    if (collapsedFace[static_cast<std::size_t>(f)]) --nFaces;
                if (nFaces < 4) {
                    for (label f : cf) {
                        for (label e : t.faceEdges[static_cast<std::size_t>(f)]) {
                            if (collapse[static_cast<std::size_t>(e)]) {
                                collapse[static_cast<std::size_t>(e)] = 0;
                                ++nUncollapsed;
                            }
                            markedEdges[static_cast<std::size_t>(e)] = 1;
                        }
                        collapsedFace[static_cast<std::size_t>(f)] = 0;
                    }
                }
            }
            // breakStringsAtEdges
            for (std::size_t e = 0; e < t.edges.size(); ++e) {
                if (!markedEdges[e]) continue;
                const auto [a, b] = t.edges[e];
                const label si = idx(a);
                if (si == -1 || si == -2) continue;
                if (collapse[e] || si != idx(b)) continue;
                for (label e2 : t.pointEdges[static_cast<std::size_t>(a)]) {
                    const auto& ed = t.edges[static_cast<std::size_t>(e2)];
                    const label nb = ed.first == a ? ed.second : ed.first;
                    if (idx(nb) == si && collapse[static_cast<std::size_t>(e2)]) {
                        collapse[static_cast<std::size_t>(e2)] = 0;
                        ++nUncollapsed;
                    }
                }
            }
            std::cout << "            Uncollapsed edges = " << nUncollapsed << " / " << t.edges.size() << "\n";
            if (nUncollapsed == 0) break;
        }
    }

    // edgeCollapser::setRefinement, then polyTopoChange::changeMesh.
    void apply(const Topo& t, const std::vector<PointInfo>& info) {
        const std::size_t nP = static_cast<std::size_t>(m_.nPoints());
        const label nF = m_.nFaces();
        std::map<label, std::vector<label>> strings;  // index -> points ascending
        label nUncollapsed = 0, nCollapsed = 0;
        for (std::size_t p = 0; p < nP; ++p) {
            const label k = info[p].index;
            if (k == -2) {
                ++nUncollapsed;
            } else {
                ++nCollapsed;
                strings[k].push_back(static_cast<label>(p));
            }
        }
        std::cout << spaces(indent_ + 1) << "Number of points : " << nP << "\n"
                  << spaces(indent_ + 1) << "Not visited      : 0\n"
                  << spaces(indent_ + 1) << "Not collapsed    : " << nUncollapsed << "\n"
                  << spaces(indent_ + 1) << "Collapsed        : " << nCollapsed << "\n\n";

        std::vector<TopoFace> tf = facesOf(m_);
        std::vector<std::vector<label>> newFaces(static_cast<std::size_t>(nF));
        for (label f = 0; f < nF; ++f) {
            const label n = m_.faceSize(f);
            const label* v = m_.face(f);
            std::vector<label> g;
            for (label i = 0; i < n; ++i) {
                const label k = info[static_cast<std::size_t>(v[i])].index;
                if (k == -2) {
                    g.push_back(v[i]);
                } else {
                    const label lp = strings.at(k)[0];
                    if (std::find(g.begin(), g.end(), lp) == g.end()) g.push_back(lp);
                }
            }
            // The pinch checks of filterFace: OpenFOAM warns for these.
            for (std::size_t i = 2; i < g.size(); ++i)
                for (std::size_t j = 0; j < i; ++j)
                    if (g[j] == g[i])
                        io::refuse(tool_, "collapses that pinch face " + std::to_string(f) +
                                              " (OpenFOAM warns and repairs it)");
            newFaces[static_cast<std::size_t>(f)] = std::move(g);
        }
        for (label c = 0; c < m_.nCells; ++c) {
            const auto& cf = t.cellFaces[static_cast<std::size_t>(c)];
            label nFaces = static_cast<label>(cf.size());
            for (label f : cf)
                if (newFaces[static_cast<std::size_t>(f)].size() < 3) --nFaces;
            if (nFaces < 4)
                io::refuse(tool_,
                           "collapses that remove cell " + std::to_string(c) + " (OpenFOAM reports and removes it)");
        }
        std::cout << spaces(indent_) << "Collapsing 0 cells\n";

        std::vector<char> usedPoint(nP, 0), removedPoint(nP, 0), doneFace(static_cast<std::size_t>(nF), 0);
        for (label f = 0; f < nF; ++f) {
            const auto& g = newFaces[static_cast<std::size_t>(f)];
            if (g.size() < 3) {
                tf[static_cast<std::size_t>(f)].removed = true;
                doneFace[static_cast<std::size_t>(f)] = 1;
            } else {
                for (label p : g) usedPoint[static_cast<std::size_t>(p)] = 1;
            }
        }
        for (std::size_t p = 0; p < nP; ++p)
            if (!usedPoint[p]) removedPoint[p] = 1;
        PolyMesh ext = m_;
        for (std::size_t p = 0; p < nP; ++p)
            if (!removedPoint[p] && info[p].index != -2) ext.points[p] = info[p].point;
        for (std::size_t p = 0; p < nP; ++p) {
            if (!removedPoint[p]) continue;
            for (label f : t.pointFaces[p]) {
                if (doneFace[static_cast<std::size_t>(f)]) continue;
                doneFace[static_cast<std::size_t>(f)] = 1;
                tf[static_cast<std::size_t>(f)].v = newFaces[static_cast<std::size_t>(f)];
            }
        }
        if (filterMode_) std::cout << spaces(2) << "Apply changes to the current mesh\n";
        TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0), removedPoint);
        // modifyPoint(..., inCell = false) retires the moved points:
        // polyTopoChange puts them after the others, in the iteration
        // order of its retiredPoints_ labelHashSet.
        {
            std::vector<label> retired;
            for (std::size_t p = 0; p < nP; ++p)
                if (!removedPoint[p] && info[p].index != -2) retired.push_back(static_cast<label>(p));
            if (!retired.empty()) {
                const std::vector<label> hashOrder = labelHashSetOrder(retired, 0);
                std::vector<label> oldToCompact(nP, -1);
                for (std::size_t q = 0; q < r.pointMap.size(); ++q)
                    oldToCompact[static_cast<std::size_t>(r.pointMap[q])] = static_cast<label>(q);
                std::vector<char> isRetired(nP, 0);
                for (label p : retired) isRetired[static_cast<std::size_t>(p)] = 1;
                std::vector<label> order;  // new -> old
                for (label p : r.pointMap)
                    if (!isRetired[static_cast<std::size_t>(p)]) order.push_back(p);
                for (label p : hashOrder) order.push_back(p);
                std::vector<label> compactToNew(r.pointMap.size(), -1);
                std::vector<Vec3> pts(order.size());
                for (std::size_t q = 0; q < order.size(); ++q) {
                    const label c = oldToCompact[static_cast<std::size_t>(order[q])];
                    compactToNew[static_cast<std::size_t>(c)] = static_cast<label>(q);
                    pts[q] = r.mesh.points[static_cast<std::size_t>(c)];
                }
                r.mesh.points = std::move(pts);
                for (label& v : r.mesh.faceVertices) v = compactToNew[static_cast<std::size_t>(v)];
                r.pointMap = order;
            }
        }

        // Point priorities and sets follow the change.
        std::vector<label> newPrio(r.pointMap.size());
        for (std::size_t p = 0; p < r.pointMap.size(); ++p) newPrio[p] = prio_[static_cast<std::size_t>(r.pointMap[p])];
        std::vector<label> reversePointMap(nP, -1), reverseCellMap(static_cast<std::size_t>(m_.nCells), -1);
        for (std::size_t p = 0; p < r.pointMap.size(); ++p)
            reversePointMap[static_cast<std::size_t>(r.pointMap[p])] = static_cast<label>(p);
        for (std::size_t c = 0; c < r.cellMap.size(); ++c)
            reverseCellMap[static_cast<std::size_t>(r.cellMap[c])] = static_cast<label>(c);
        // mapOldMeshEdgeFieldToNewMesh reads the edge field at point labels.
        if (filterMode_)
            for (label p : r.pointMap)
                if (p >= static_cast<label>(t.edges.size()))
                    io::refuse(tool_, "a mesh with more points than edges (OpenFOAM reads past its edge list)");
        auto mapOne = [&](SetFile& s) {
            if (s.cls == "faceSet")
                mapSet(s, r.reverseFaceMap);
            else if (s.cls == "cellSet")
                mapSet(s, reverseCellMap);
            else
                mapSet(s, reversePointMap);
        };
        mapOne(indirect_);
        // Zones: polyTopoChange keeps each element's zone (and face flip)
        // and rebuilds every zone in new label order.
        auto mapZones = [](std::vector<io::Zone>& zl, const std::vector<label>& rev) {
            for (io::Zone& z : zl) {
                std::vector<std::pair<label, bool>> v;
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    const label n = rev[static_cast<std::size_t>(z.labels[i])];
                    if (n >= 0) v.emplace_back(n, i < z.flipMap.size() && z.flipMap[i]);
                }
                std::sort(v.begin(), v.end());
                const bool hasFlip = !z.flipMap.empty();
                z.labels.clear();
                z.flipMap.clear();
                for (const auto& [l, fl] : v) {
                    z.labels.push_back(l);
                    if (hasFlip) z.flipMap.push_back(fl);
                }
            }
        };
        mapZones(zones_.cellZones, reverseCellMap);
        mapZones(zones_.faceZones, r.reverseFaceMap);
        mapZones(zones_.pointZones, reversePointMap);
        // (v2412 leaves the set files as they are.)
        if (io::foundationDialect() || io::esiVersion() < 2412)
            for (SetFile& s : fileSets_) {
                mapOne(s);
                writeSet(setsDir_, s, wo_);
            }
        m_ = r.mesh;
        prio_ = std::move(newPrio);
    }

    const char* tool_ = kTool;
    int indent_ = 2;
    bool filterMode_ = true;
    PolyMesh m_;
    io::MeshExtras& zones_;
    std::vector<label> prio_;
    Settings s_;
    std::vector<SetFile>& fileSets_;
    SetFile& indirect_;
    fs::path setsDir_;
    io::WriteOptions wo_;
};

}  // namespace

PolyMesh collapseGivenEdges(const PolyMesh& mesh, const std::map<label, Vec3>& collapsePointToLocation,
                            const std::vector<char>& collapseEdge, int indent, const char* tool) {
    std::vector<SetFile> noSets;
    SetFile noIndirect;
    io::MeshExtras noZones;  // the callers keep their own zones
    Filter flt(mesh, std::vector<label>(static_cast<std::size_t>(mesh.nPoints()), 0), Settings{}, noSets, noIndirect,
               fs::path(), io::WriteOptions{}, noZones);
    flt.collapseGiven(collapsePointToLocation, collapseEdge, indent, tool);
    return flt.mesh();
}

namespace {

double lookupScalar(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) throw std::runtime_error("Entry '" + key + "' not found in dictionary " + d.path());
    if (!e->isStream() || e->stream().size() != 1 || !e->stream()[0].isNumber())
        io::refuse(kTool, d.path() + "/" + key + " that is not a plain number");
    return e->stream()[0].number();
}

}  // namespace

int runCollapseEdges(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictFile;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictFile = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela collapseEdges [-case <dir>] [-overwrite] [-dict <file>]\n"
                             "Collapses small edges to a point, as OpenFOAM's collapseEdges does.\n";
                return 0;
            } else if (s == "-collapseFaces" || s == "-collapseFaceSet") {
                io::refuse(kTool, s + " (face collapsing)");
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // polyMesh::write at writePrecision
        const StartTime start = startTimeOf(control, caseDir);
        const std::string startName = start.name;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh" / "points", ec) || fs::exists(e.path() / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout.precision(wo.precision);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "cyclicPeriodicAMI" ||
                p.type == "nonConformalCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);
        // polyTopoChange keeps one zone per element (whichZone): elements in
        // two zones of a kind would lose one.
        {
            const std::size_t sizes[3] = {static_cast<std::size_t>(mesh.nCells),
                                          static_cast<std::size_t>(mesh.nFaces()), mesh.points.size()};
            const std::vector<io::Zone>* lists[3] = {&extras.cellZones, &extras.faceZones, &extras.pointZones};
            for (int k = 0; k < 3; ++k) {
                std::vector<char> in(sizes[k], 0);
                for (const io::Zone& z : *lists[k])
                    for (label l : z.labels) {
                        if (l < 0 || static_cast<std::size_t>(l) >= sizes[k])
                            throw std::runtime_error("zone " + z.name + ": label " + std::to_string(l) +
                                                     " out of range");
                        if (in[static_cast<std::size_t>(l)]++)
                            io::refuse(kTool, "an element in more than one zone (zone " + z.name + ")");
                    }
            }
        }

        const fs::path dictPath = dictFile.empty()                   ? root / "system" / "collapseDict"
                                  : fs::path(dictFile).is_absolute() ? fs::path(dictFile)
                                                                     : root / dictFile;
        std::cout << "Reading collapseDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath.string(), po);
        if (const io::Entry* e = dict.findEntry("controlMeshQuality", false, false)) {
            const std::string v = e->isStream() && !e->stream().empty() ? e->stream()[0].text : "";
            const bool on =
                v == "true" || v == "on" || v == "yes" || v == "y" || v == "t" ||
                (e->isStream() && !e->stream().empty() && e->stream()[0].isNumber() && e->stream()[0].number() != 0);
            if (on) io::refuse(kTool, "controlMeshQuality (mesh-quality controlled collapsing)");
        }
        const io::Dictionary* ce = dict.findDict("collapseEdgesCoeffs");
        if (!ce)
            throw std::runtime_error("keyword collapseEdgesCoeffs is undefined in dictionary " + dictPath.string());
        Settings st;
        st.minLen = lookupScalar(*ce, "minimumEdgeLength");
        const double pi = 3.14159265358979323846;
        st.maxCos = std::cos(lookupScalar(*ce, "maximumMergeAngle") * pi / 180.0);
        double initialFace = -1, edgeReduction = -1;
        if (const io::Dictionary* cf = dict.findDict("collapseFacesCoeffs"))
            if (cf->findEntry("initialFaceLengthFactor", false, false))
                initialFace = lookupScalar(*cf, "initialFaceLengthFactor");
        if (const io::Dictionary* mq = dict.findDict("controlMeshQualityCoeffs"))
            if (mq->findEntry("edgeReductionFactor", false, false))
                edgeReduction = lookupScalar(*mq, "edgeReductionFactor");

        const label nPoints = mesh.nPoints();
        std::vector<label> priority(static_cast<std::size_t>(nPoints), kLabelMin);
        const fs::path prioPath = root / startName / "pointPriority";
        if (fs::exists(prioPath, ec) || fs::exists(prioPath.string() + ".gz", ec)) {
            priority = io::readSetLabels(prioPath.string());
            if (static_cast<label>(priority.size()) != nPoints)
                throw std::runtime_error(prioPath.string() + ": " + std::to_string(priority.size()) + " values for " +
                                         std::to_string(nPoints) + " points");
        }

        // Sets of constant/polyMesh/sets.
        const fs::path setsDir = fs::path(pmDir) / "sets";
        SetFile indirect{"indirectPatchFaces", "faceSet", {}};
        std::vector<SetFile> fileSets;
        if (fs::is_directory(setsDir, ec)) {
            std::vector<std::string> names;
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                if (name.empty() || name.back() == '~') continue;
                const std::size_t dot = name.rfind('.');
                if (dot != std::string::npos) {
                    const std::string ext = name.substr(dot + 1);
                    if (ext == "bak" || ext == "BAK" || ext == "old" || ext == "save") continue;
                }
                names.push_back(name);
            }
            std::sort(names.begin(), names.end());
            names.erase(std::unique(names.begin(), names.end()), names.end());
            for (const std::string& n : names) {
                const std::string cls = fieldClass((setsDir / n).string());
                if (cls != "faceSet" && cls != "cellSet" && cls != "pointSet") continue;
                SetFile s{n, cls, io::readSetLabels((setsDir / n).string())};
                std::sort(s.labels.begin(), s.labels.end());
                s.labels.erase(std::unique(s.labels.begin(), s.labels.end()), s.labels.end());
                if (n == "indirectPatchFaces") {
                    if (cls != "faceSet") io::refuse(kTool, "a set indirectPatchFaces that is not a faceSet");
                    indirect = s;
                } else {
                    fileSets.push_back(std::move(s));
                }
            }
        }

        std::cout << "Time = " << startName << "\n";
        std::cout << "Read faceSet indirectPatchFaces with " << indirect.labels.size() << " faces\n";
        std::cout << "Merging:\n    edges with length less than " << num(st.minLen, wo.precision)
                  << " metres\n    edges split by a point with edges in line to within "
                  << num(std::acos(st.maxCos) * 180.0 / pi, wo.precision)
                  << " degrees\n    Minimum edge length reduction factor = " << num(edgeReduction, wo.precision)
                  << "\n\nFace collapsing is on\n    Initial face length factor = " << num(initialFace, wo.precision)
                  << "\nControl mesh quality = false\nSelectively disabling wanted collapses until resulting quality "
                     "satisfies constraints in system/meshQualityDict\n\n";

        // copyMesh: polyTopoChange of the unchanged mesh.
        {
            const TopoResult r =
                changeMesh(mesh, facesOf(mesh), std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0),
                           std::vector<char>(mesh.points.size(), 0));
            bool same = r.mesh.points.size() == mesh.points.size() && r.mesh.nFaces() == mesh.nFaces();
            for (label f = 0; same && f < mesh.nFaces(); ++f) same = r.faceMap[static_cast<std::size_t>(f)] == f;
            if (!same) io::refuse(kTool, "a mesh whose faces are not in OpenFOAM's order (polyTopoChange reorders it)");
        }

        const std::size_t nEdges0 = Topo(mesh).edges.size();
        {
            double sum = 0;
            for (std::size_t e = 0; e < nEdges0; ++e) sum += st.minLen;
            const double n = static_cast<double>(nEdges0);
            std::cout << "\nOuter Iteration = 0\n\n"
                      << spaces(1) << "\"Edge Filter Factor\": min = " << num(nEdges0 ? st.minLen : 1e15, wo.precision)
                      << " av = " << num(sum / (n + 1e-15), wo.precision)
                      << " max = " << num(nEdges0 ? st.minLen : -1e15, wo.precision) << "\n"
                      << spaces(1) << "    " << num(n, wo.precision) << " / " << nEdges0 << " elements used\n";
            if (st.minLen < 0) io::refuse(kTool, "a negative minimumEdgeLength");
        }

        io::MeshExtras ox = extras;
        Filter filter(mesh, priority, st, fileSets, indirect, setsDir, wo, ox);
        label prev = kLabelMax;
        for (int it = 0;; ++it) {
            std::cout << "\n" << spaces(1) << "Inner iteration = " << it << "\n\n";
            const label n = filter.pass();
            if (n >= prev || n == 0) break;
            prev = n;
        }

        const std::string outTime = overwrite ? startName : io::timeName(start.value + control.deltaT, control);
        std::cout << "\nWriting collapsed mesh to time " << outTime << "\n\n";
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = "constant/polyMesh";
        } else {
            outDir = root / outTime / "polyMesh";
            location = outTime + "/polyMesh";
        }
        io::writePolyMesh(filter.mesh(), outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        writeSet(setsDir, indirect, wo);
        {
            const std::vector<label>& pr = filter.priority();
            std::string text = io::fileHeader("labelList", outTime, "pointPriority", wo);
            if (!wo.binary && pr.size() > 1 && std::all_of(pr.begin(), pr.end(), [&](label x) { return x == pr[0]; }))
                // uniform list (v2412: ended at its bracket)
                text += std::to_string(pr.size()) + "{" + std::to_string(pr[0]) + "}" +
                        (!io::foundationDialect() && io::esiVersion() >= 2412 ? "" : "\n");
            else if (!io::foundationDialect() && io::esiVersion() >= 2412)
                io::appendLabelIOList(text, pr.data(), pr.size(), wo);  // (a blank line before the size)
            else
                io::appendLabelList(text, pr.data(), pr.size(), wo);
            text += io::fileFooter();
            fs::create_directories(root / outTime, ec);
            io::writeFileContents((root / outTime / "pointPriority").string(), text, wo.compress);
        }
        std::cout << "\nExecutionTime = 0 s  ClockTime = 0 s\n\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela collapseEdges):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
