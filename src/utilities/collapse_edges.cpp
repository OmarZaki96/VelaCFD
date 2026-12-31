// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela collapseEdges`: OpenFOAM v1912's collapseEdges (polyMeshFilter
// with edgeCollapser). Edges shorter than collapseEdgesCoeffs/
// minimumEdgeLength are collapsed to one of their points, and points used
// by exactly two edges that are in line to within maximumMergeAngle are
// merged away; with -collapseFaces (or -collapseFaceSet <set>) small faces
// collapse to a point and sliver faces to an edge along the minor axis of
// their inertia tensor (collapseFacesCoeffs). Collapses that would collapse
// a cell or pinch a face are undone (edgeCollapser's consistentCollapse),
// the points of each string of collapsed edges merge into the lowest-
// numbered one, at the location of the string's highest-priority (then
// lowest-numbered) master. This repeats on the new mesh while it collapses
// fewer edges than the time before. With controlMeshQuality on, the result
// is checked with the meshQualityDict checks and the collapse lengths and
// face factors around bad faces are reduced (and smoothed) for another
// attempt from the original mesh, up to maximumIterations.
//
// Behaviour reproduced (v1912, black-box checked on the biconic25-55Run35
// tutorial, synthetic meshes and the foamyHexMesh tutorials' collapse
// steps on Vela's own foamy meshes):
//  - the edge filter field is mapped to a new mesh by reading it at the old
//    POINT labels of each new edge's ends, and the face filter loop starts
//    its edge passes from the original mesh's edge field (as OpenFOAM);
//  - "Face collapsing is on" is printed always (polyMeshFilterSettings adds
//    initialFaceLengthFactor to the coefficients it then tests for
//    emptiness); complex eigenvalues of a face's inertia tensor print
//    OpenFOAM's warning on the log;
//  - point priorities come from <time>/pointPriority (labelMin when
//    absent) and are written there with the mesh;
//  - the faceSet indirectPatchFaces (or the -collapseFaceSet set) is read
//    when present and written with the mesh (constant/polyMesh/sets for a
//    mesh in constant); other sets of the mesh's sets directory are
//    renumbered and rewritten in place after every change; zones follow.
// Refused: several selected times, coupled patches, and changes that
// OpenFOAM would print warnings for (pinched faces, collapsed cells).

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
#include "mesh_quality.hpp"
#include "time_selector.hpp"
#include "topo_change.hpp"
#include "vela/core/foam_eigen.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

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

void writeSet(const fs::path& dir, const SetFile& s, const io::WriteOptions& wo,
              const std::string& location = "constant/polyMesh/sets") {
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::WriteOptions so = wo;
    so.binary = false;  // OpenFOAM writes set labels as text
    std::string text = io::fileHeader(s.cls.c_str(), location, s.name, wo);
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

// Plain double vectors for the face geometry of OpenFOAM's face class.
struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 d3(const Vec3& v) { return D3{static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)}; }
D3 operator+(const D3& a, const D3& b) { return D3{a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(const D3& a, const D3& b) { return D3{a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, const D3& a) { return D3{s * a.x, s * a.y, s * a.z}; }
D3 operator/(const D3& a, double s) { return D3{a.x / s, a.y / s, a.z / s}; }
double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(const D3& a, const D3& b) { return D3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(const D3& a) { return std::sqrt(dot(a, a)); }

constexpr double kSmall = 1e-15, kVSmall = 1e-300, kRootVSmall = 1e-150, kGreat = 1e15;

// face::centre.
D3 faceCentre(const PolyMesh& m, label f) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    auto p = [&](label i) { return d3(m.points[static_cast<std::size_t>(v[i])]); };
    if (n == 3) return (1.0 / 3.0) * (p(0) + p(1) + p(2));
    D3 c;
    for (label i = 0; i < n; ++i) c = c + p(i);
    c = c / static_cast<double>(n);
    double sumA = 0;
    D3 sumAc;
    for (label i = 0; i < n; ++i) {
        const D3 next = p((i + 1) % n);
        const D3 ttc = p(i) + next + c;
        const double ta = mag(cross(p(i) - c, next - c));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    return sumA > kVSmall ? sumAc / (3.0 * sumA) : c;
}

// face::areaNormal.
D3 faceAreaNormal(const PolyMesh& m, label f) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    auto p = [&](label i) { return d3(m.points[static_cast<std::size_t>(v[i])]); };
    auto tri = [](const D3& a, const D3& b, const D3& c) { return 0.5 * cross(b - a, c - a); };
    if (n == 3) return tri(p(0), p(1), p(2));
    D3 c;
    for (label i = 0; i < n; ++i) c = c + p(i);
    c = c / static_cast<double>(n);
    D3 a;
    for (label i = 0; i < n; ++i) a = a + tri(p(i), p((i + 1) % n), c);
    return a;
}

// triangle::inertia (density 1), added to J.
void triInertia(const D3& a, const D3& b, const D3& c, const D3& ref, double J[3][3], bool add) {
    const D3 ar = a - ref, br = b - ref, cr = c - ref;
    const double V[3][3] = {{ar.x, ar.y, ar.z}, {br.x, br.y, br.z}, {cr.x, cr.y, cr.z}};
    const double area = mag(cross(b - a, c - a));
    double S[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) S[i][j] = (1 / 24.0) * (i == j ? 2.0 : 1.0);
    double A[3][3], B[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) A[i][j] = V[0][i] * S[0][j] + V[1][i] * S[1][j] + V[2][i] * S[2][j];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) B[i][j] = A[i][0] * V[0][j] + A[i][1] * V[1][j] + A[i][2] * V[2][j];
    const D3 sum = ar + br + cr;
    const double sph = area / 24.0 * (dot(ar, ar) + dot(br, br) + dot(cr, cr) + dot(sum, sum));
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double t = i == j ? sph - area * B[i][j] : -(area * B[i][j]);
            J[i][j] = add ? J[i][j] + t : t;
        }
}

// The collapse settings of polyMeshFilterSettings and edgeCollapser.
struct Settings {
    double minLen = 0, maxCos = 1;
    // collapseFacesCoeffs
    double guardFraction = 0, maxCollapseFaceToPointSideLengthCoeff = 0, allowEarlyCollapseCoeff = 0;
    bool allowEarlyCollapseToPoint = true;
};

class Filter {
public:
    Filter(PolyMesh mesh, std::vector<label> priority, const Settings& s, std::vector<SetFile>& fileSets,
           SetFile& indirect, const fs::path& setsDir, const io::WriteOptions& wo,
           const std::string& setsLocation = "constant/polyMesh/sets")
        : setsLocation_(setsLocation),
          m_(std::move(mesh)),
          prio_(std::move(priority)),
          s_(s),
          fileSets_(fileSets),
          indirect_(indirect),
          setsDir_(setsDir),
          wo_(wo) {
        origToCurrent_.resize(m_.points.size());
        std::iota(origToCurrent_.begin(), origToCurrent_.end(), 0);
    }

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
    // Zones, renumbered with every change (polyTopoChange keeps them in
    // ascending new order, faceZone flips with their faces).
    io::MeshExtras zones;
    // Original point -> current point (-1: removed).
    std::vector<label>& origToCurrent() { return origToCurrent_; }

    // One polyMeshFilter::filterEdges pass with the per-edge minimum
    // lengths (mapped to the new mesh as OpenFOAM does); returns the number
    // of edges collapsed.
    label edgePass(std::vector<double>& minLen) {
        const Topo t(m_);
        const std::size_t nE = t.edges.size();
        const std::size_t nP = static_cast<std::size_t>(m_.nPoints());
        if (minLen.size() < nE) io::refuse(tool_, "an edge filter field shorter than the edge list");
        std::vector<char> collapse(nE, 0);
        std::map<label, Vec3> loc;  // collapsePointToLocation

        // markSmallEdges
        label nSmall = 0;
        for (std::size_t e = 0; e < nE; ++e) {
            if (collapse[e]) continue;
            const auto [a, b] = t.edges[e];
            if (magOf(pt(b) - pt(a)) < minLen[e]) {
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
        // mapOldMeshEdgeFieldToNewMesh: the old edge field is read at the
        // old POINT labels of each new edge's ends.
        {
            const Topo nt(m_);
            std::vector<double> tmp(nt.edges.size());
            for (std::size_t e = 0; e < nt.edges.size(); ++e) {
                const std::size_t a =
                    static_cast<std::size_t>(lastPointMap_[static_cast<std::size_t>(nt.edges[e].first)]);
                const std::size_t b =
                    static_cast<std::size_t>(lastPointMap_[static_cast<std::size_t>(nt.edges[e].second)]);
                if (a >= minLen.size() || b >= minLen.size())
                    io::refuse(tool_, "a mesh with more points than edges (OpenFOAM reads past its edge list)");
                tmp[e] = std::min(minLen[a], minLen[b]);
            }
            minLen.swap(tmp);
        }
        updateOrigToCurrent();
        return nCollapse;
    }

    // One polyMeshFilter::filterFaces pass (markSmallSliverFaces with the
    // per-face filter factors); returns the number of edges collapsed.
    label facePass(std::vector<double>& factor) {
        const Topo t(m_);
        const std::size_t nE = t.edges.size();
        const label nF = m_.nFaces();
        if (static_cast<label>(factor.size()) < nF) io::refuse(tool_, "a face filter field shorter than the face list");
        std::vector<char> collapse(nE, 0);
        std::map<label, Vec3> loc;
        // calcTargetFaceSizes
        const MeshGeometry g = computeGeometry(m_);
        std::vector<double> target(static_cast<std::size_t>(nF));
        for (label f = 0; f < nF; ++f) {
            const double vo = std::cbrt(std::max(
                0.0,
                static_cast<double>(g.cellVolumes[static_cast<std::size_t>(m_.owner[static_cast<std::size_t>(f)])])));
            if (f < m_.nInternalFaces()) {
                const double vn = std::cbrt(std::max(
                    0.0, static_cast<double>(
                             g.cellVolumes[static_cast<std::size_t>(m_.neighbour[static_cast<std::size_t>(f)])])));
                target[static_cast<std::size_t>(f)] = 0.5 * (vo + vn);
            } else {
                target[static_cast<std::size_t>(f)] = vo;
            }
        }
        label nToPoint = 0, nToEdge = 0;
        for (label f = 0; f < nF; ++f) {
            if (factor[static_cast<std::size_t>(f)] <= 0) continue;
            const int type = collapseFace(t, f, target[static_cast<std::size_t>(f)],
                                          factor[static_cast<std::size_t>(f)], collapse, loc);
            if (type == 1) ++nToPoint;
            if (type == 2) ++nToEdge;
        }
        std::cout << spaces(2) << "Collapsing " << nToPoint + nToEdge << " faces (to point = " << nToPoint
                  << ", to edge = " << nToEdge << ")\n";
        if (nToPoint + nToEdge == 0) return 0;

        std::vector<PointInfo> info;
        consistentCollapse(t, loc, collapse, info);
        label nCollapse = 0;
        for (char c : collapse) nCollapse += c ? 1 : 0;
        std::cout << "\n"
                  << spaces(2) << "Collapsing " << nCollapse << " edges after synchronisation and PointEdgeWave\n";
        if (nCollapse == 0) return 0;

        apply(t, info);
        // mapOldMeshFaceFieldToNewMesh
        std::vector<double> tmp(lastFaceMap_.size());
        for (std::size_t f = 0; f < lastFaceMap_.size(); ++f)
            tmp[f] = factor[static_cast<std::size_t>(lastFaceMap_[f])];
        factor.swap(tmp);
        updateOrigToCurrent();
        return nCollapse;
    }

private:
    const Vec3& pt(label p) const { return m_.points[static_cast<std::size_t>(p)]; }

    void updateOrigToCurrent() {
        for (label& o : origToCurrent_)
            if (o != -1) o = lastReversePointMap_[static_cast<std::size_t>(o)];
    }

    // edgeCollapser::collapseFace: 0 no collapse, 1 to a point, 2 to an edge.
    int collapseFace(const Topo& t, label f, double targetFaceSize, double collapseSizeLimitCoeff,
                     std::vector<char>& collapse, std::map<label, Vec3>& loc) const {
        const label n = m_.faceSize(f);
        const label* v = m_.face(f);
        std::vector<label> facePts(v, v + n);
        const D3 fC = faceCentre(m_, f);
        const double fA = mag(faceAreaNormal(m_, f));
        // faceCollapseAxisAndAspectRatio
        D3 axis;
        double aspectRatio = 1.0;
        {
            double J[3][3];
            if (n == 3) {
                triInertia(d3(pt(v[0])), d3(pt(v[1])), d3(pt(v[2])), fC, J, false);
            } else {
                // J = Zero, then J += each triangle's (so -0 becomes +0).
                const D3 ctr = faceCentre(m_, f);
                for (auto& row : J)
                    for (double& x : row) x = 0;
                for (label i = 0; i < n; ++i) triInertia(d3(pt(v[i])), d3(pt(v[(i + 1) % n])), ctr, fC, J, true);
            }
            double ms = 0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) ms += J[i][j] * J[i][j];
            const double magJ = std::sqrt(ms);
            double detJ = kSmall;
            if (magJ > kVSmall) {
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) J[i][j] /= magJ;
                const double det = J[0][0] * J[1][1] * J[2][2] + J[0][1] * J[1][2] * J[2][0] +
                                   J[0][2] * J[1][0] * J[2][1] - J[0][0] * J[1][2] * J[2][1] -
                                   J[0][1] * J[1][0] * J[2][2] - J[0][2] * J[1][1] * J[2][0];
                detJ = std::max(det, kSmall);
            }
            auto longestEdgeDir = [&]() {
                label best = -1;
                double bestLen = -kSmall;
                for (label i = 0; i < n; ++i) {
                    const double l = mag(d3(pt(v[(i + 1) % n])) - d3(pt(v[i])));
                    if (l > bestLen) {
                        best = i;
                        bestLen = l;
                    }
                }
                const D3 e = d3(pt(v[(best + 1) % n])) - d3(pt(v[best]));
                const double s = mag(e);
                return s < kRootVSmall ? D3{} : e / s;
            };
            if (detJ < 1e-5) {
                axis = longestEdgeDir();
                aspectRatio = std::sqrt(0.35 / detJ);
            } else {
                scalar Js[3][3], l[3];
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) Js[i][j] = static_cast<scalar>(J[i][j]);
                const int nComplex = foamEigen::eigenValues(Js, l);
                for (int k = 0; k < nComplex; ++k) {
                    // OpenFOAM's warning (on Info's stream, at its precision).
                    std::cout << "--> FOAM Warning : \n    From function Foam::vector Foam::eigenValues(const "
                                 "tensor&)\n    in file primitives/Tensor/tensor/tensor.C at line 102\n    Complex "
                                 "eigenvalues detected for tensor: (";
                    for (int i = 0; i < 9; ++i)
                        std::cout << (i ? " " : "") << num(J[i / 3][i % 3], static_cast<int>(std::cout.precision()));
                    std::cout << ")\n";
                }
                if (std::abs(l[1] - l[0]) < 100 * kSmall) {
                    axis = longestEdgeDir();
                    aspectRatio = 1.0;
                } else {
                    scalar E[3][3];
                    foamEigen::eigenVectors(Js, l, E);
                    axis = D3{E[0][0], E[0][1], E[0][2]};
                    aspectRatio = std::sqrt(static_cast<double>(l[1]) / std::max(static_cast<double>(l[0]), kSmall));
                }
            }
        }
        std::vector<double> d(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) d[static_cast<std::size_t>(i)] = dot(axis, d3(pt(v[i])) - fC);
        {
            std::vector<label> order(static_cast<std::size_t>(n));
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
                return d[static_cast<std::size_t>(a)] < d[static_cast<std::size_t>(b)];
            });
            std::vector<double> ds(d.size());
            std::vector<label> ps(d.size());
            for (std::size_t k = 0; k < order.size(); ++k) {
                ds[k] = d[static_cast<std::size_t>(order[k])];
                ps[k] = facePts[static_cast<std::size_t>(order[k])];
            }
            d.swap(ds);
            facePts.swap(ps);
        }
        const double dShift = -0.5 * (d.front() + d.back());
        for (double& x : d) x += dShift;
        std::size_t middle = d.size();
        for (std::size_t k = 0; k < d.size(); ++k)
            if (d[k] > 0) {
                middle = k;
                break;
            }
        if (middle == d.size()) return 0;
        if (middle == 0) io::refuse(tool_, "a face with all points on one side of its centre (OpenFOAM warns)");
        int type = 0;
        if (dot(axis, axis) < kVSmall) {
            type = 1;
        } else if (fA < aspectRatio *
                            ((targetFaceSize * collapseSizeLimitCoeff) * (targetFaceSize * collapseSizeLimitCoeff))) {
            const double span = d.back() - d.front();
            if (s_.allowEarlyCollapseToPoint &&
                span < targetFaceSize * s_.allowEarlyCollapseCoeff * s_.maxCollapseFaceToPointSideLengthCoeff) {
                type = 1;
            } else if (d[middle - 1] < s_.guardFraction * d[0] && d[middle] > s_.guardFraction * d.back()) {
                type = 2;
            } else if (span < targetFaceSize * s_.maxCollapseFaceToPointSideLengthCoeff) {
                type = 1;
            }
        }
        // The average of the highest-priority points of a list.
        auto average = [&](std::size_t from, std::size_t to, const D3& fallback) {
            label maxPrio = kLabelMin;
            std::vector<label> best;
            for (std::size_t k = from; k < to; ++k) {
                const label p = facePts[k];
                const label pr = prio_[static_cast<std::size_t>(p)];
                if (pr > maxPrio) {
                    maxPrio = pr;
                    best.assign(1, p);
                } else if (pr == maxPrio) {
                    best.push_back(p);
                }
            }
            if (best.empty()) return fallback;
            D3 sum;
            for (label p : best) sum = sum + d3(pt(p));
            return sum / static_cast<double>(best.size());
        };
        auto toVec = [](const D3& a) {
            return Vec3{static_cast<scalar>(a.x), static_cast<scalar>(a.y), static_cast<scalar>(a.z)};
        };
        const auto& fe = t.faceEdges[static_cast<std::size_t>(f)];
        if (type == 1) {
            const Vec3 c = toVec(average(0, facePts.size(), fC));
            for (label e : fe) collapse[static_cast<std::size_t>(e)] = 1;
            for (label i = 0; i < n; ++i) loc[v[i]] = c;
        } else if (type == 2) {
            for (int half = 0; half < 2; ++half) {
                const std::size_t from = half == 0 ? 0 : middle, to = half == 0 ? middle : facePts.size();
                const Vec3 c = toVec(average(from, to, D3{kGreat, kGreat, kGreat}));
                // edgesFromPoints: face edges with both ends in the half.
                for (label e : fe) {
                    const auto& ed = t.edges[static_cast<std::size_t>(e)];
                    int match = 0;
                    for (std::size_t k = from; k < to; ++k) {
                        if (ed.first == facePts[k]) ++match;
                        if (ed.second == facePts[k]) ++match;
                    }
                    if (match == 2) collapse[static_cast<std::size_t>(e)] = 1;
                }
                for (std::size_t k = from; k < to; ++k) loc[facePts[k]] = c;
            }
        }
        return type;
    }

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
        lastPointMap_ = r.pointMap;
        lastFaceMap_ = r.faceMap;
        lastReversePointMap_ = reversePointMap;
        auto mapZone = [](io::Zone& z, const std::vector<label>& rev) {
            std::vector<std::pair<label, bool>> nz;
            for (std::size_t k = 0; k < z.labels.size(); ++k) {
                const label o = z.labels[k];
                const label n = o >= 0 && o < static_cast<label>(rev.size()) ? rev[static_cast<std::size_t>(o)] : -1;
                if (n >= 0) nz.push_back({n, k < z.flipMap.size() && z.flipMap[k]});
            }
            std::sort(nz.begin(), nz.end());
            z.labels.clear();
            const bool flips = !z.flipMap.empty() || z.type == "faceZone";
            z.flipMap.clear();
            for (const auto& [n, fl] : nz) {
                z.labels.push_back(n);
                if (flips) z.flipMap.push_back(fl);
            }
        };
        for (io::Zone& z : zones.faceZones) mapZone(z, r.reverseFaceMap);
        for (io::Zone& z : zones.cellZones) mapZone(z, reverseCellMap);
        for (io::Zone& z : zones.pointZones) mapZone(z, reversePointMap);
        auto mapOne = [&](SetFile& s) {
            if (s.cls == "faceSet")
                mapSet(s, r.reverseFaceMap);
            else if (s.cls == "cellSet")
                mapSet(s, reverseCellMap);
            else
                mapSet(s, reversePointMap);
        };
        mapOne(indirect_);
        // (v2412 leaves the set files as they are.)
        if (io::foundationDialect() || io::esiVersion() < 2412)
            for (SetFile& s : fileSets_) {
                mapOne(s);
                writeSet(setsDir_, s, wo_, setsLocation_);
            }
        m_ = r.mesh;
        prio_ = std::move(newPrio);
    }

    std::string setsLocation_;
    const char* tool_ = kTool;
    std::vector<label> origToCurrent_, lastPointMap_, lastFaceMap_, lastReversePointMap_;
    int indent_ = 2;
    bool filterMode_ = true;
    PolyMesh m_;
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
    Filter flt(mesh, std::vector<label>(static_cast<std::size_t>(mesh.nPoints()), 0), Settings{}, noSets, noIndirect,
               fs::path(), io::WriteOptions{});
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

// The mesh-quality side of polyMeshFilterSettings.
struct Control {
    bool controlMeshQuality = false;
    std::string controlWord = "false";  // Switch::c_str()
    double edgeReduction = -1, faceReduction = -1, initialFace = -1;
    label maxIterations = 1, maxSmoothIters = 0, maxPointErrorCount = 0;
    const io::Dictionary* qualityDict = nullptr;
};

// polyMeshFilter: the outer loops of filterEdges and filterFacesLoop on the
// current mesh, with OpenFOAM's mesh-quality controlled relaxation.
class MeshFilter {
public:
    MeshFilter(const Settings& s, const Control& c, std::vector<SetFile>& fileSets, const fs::path& setsDir,
               const std::string& setsLocation, const io::WriteOptions& wo)
        : s_(s), c_(c), fileSets_(fileSets), setsDir_(setsDir), setsLocation_(setsLocation), wo_(wo) {}

    PolyMesh mesh;
    std::vector<label> prio;
    SetFile indirect;
    io::MeshExtras zones;

    void writeSettings() const {
        const int pr = wo_.precision;
        std::cout << "Merging:\n    edges with length less than " << num(s_.minLen, pr)
                  << " metres\n    edges split by a point with edges in line to within "
                  << num(std::acos(s_.maxCos) * 180.0 / kPi, pr)
                  << " degrees\n    Minimum edge length reduction factor = " << num(c_.edgeReduction, pr)
                  << "\n\nFace collapsing is on\n    Initial face length factor = " << num(c_.initialFace, pr)
                  << "\nControl mesh quality = " << c_.controlWord << "\n";
        if (c_.controlMeshQuality)
            std::cout << "    Minimum edge length reduction factor = " << num(c_.edgeReduction, pr)
                      << "\n    Minimum face area reduction factor = " << num(c_.faceReduction, pr)
                      << "\n    Maximum number of collapse iterations = " << c_.maxIterations
                      << "\n    Maximum number of edge/face reduction factor smoothing iterations = "
                      << c_.maxSmoothIters
                      << "\n    Maximum number of times a point can contribute to bad faces across \n"
                         "    collapse iterations = "
                      << c_.maxPointErrorCount << "\n";
        std::cout << "Selectively disabling wanted collapses until resulting quality satisfies constraints in "
                     "system/meshQualityDict\n\n";
    }

    // polyMeshFilter::filterEdges(nOriginalBadFaces).
    label filterEdges(label nOriginalBadFaces) {
        label nBadFaces = kLabelMax / 2, nPrevious = kLabelMax;
        label nOuter = 0;
        std::vector<double> minEdgeLen(Topo(mesh).edges.size(), s_.minLen);
        const Topo t0(mesh);
        std::vector<label> pointErrorCount(mesh.points.size(), 0);
        PolyMesh result = mesh;
        std::vector<label> resultPrio = prio;
        SetFile resultSet = indirect;
        io::MeshExtras resultZones = zones;
        while (nOuter < c_.maxIterations && nBadFaces > nOriginalBadFaces && nBadFaces < nPrevious) {
            std::cout << "\nOuter Iteration = " << nOuter++ << "\n\n";
            printStats("Edge Filter Factor", minEdgeLen);
            nPrevious = nBadFaces;
            SetFile set = indirect;
            Filter flt(mesh, prio, s_, fileSets_, set, setsDir_, wo_, setsLocation_);
            flt.zones = zones;
            std::vector<double> len = minEdgeLen;
            innerLoop([&]() { return flt.edgePass(len); });
            result = flt.mesh();
            resultPrio = flt.priority();
            resultSet = set;
            resultZones = flt.zones;
            if (!c_.controlMeshQuality) {
                nBadFaces = -1;
                break;
            }
            std::vector<char> isErrorPoint;
            nBadFaces = checkQuality(flt.mesh(), isErrorPoint);
            label nMarked = 0;
            for (char x : isErrorPoint) nMarked += x ? 1 : 0;
            std::cout << "\n    Number of bad faces     : " << nBadFaces
                      << "\n    Number of marked points : " << nMarked << "\n";
            updatePointErrorCount(isErrorPoint, flt.origToCurrent(), pointErrorCount);
            relaxEdges(t0, flt.origToCurrent(), isErrorPoint, pointErrorCount, minEdgeLen);
        }
        mesh = std::move(result);
        prio = std::move(resultPrio);
        indirect = std::move(resultSet);
        zones = std::move(resultZones);
        return nBadFaces;
    }

    // polyMeshFilter::filter(nOriginalBadFaces) / filter(faceSet):
    // filterFacesLoop. `inSet` (when given) limits the faces collapsed.
    label filterFaces(label nOriginalBadFaces, const std::vector<label>* inSet) {
        (void)nOriginalBadFaces;
        const Topo t0(mesh);
        std::vector<double> minEdgeLen(t0.edges.size(), s_.minLen);
        std::vector<double> faceFilter(static_cast<std::size_t>(mesh.nFaces()), c_.initialFace);
        if (inSet) {
            std::vector<char> in(faceFilter.size(), 0);
            for (label f : *inSet)
                if (f >= 0 && f < static_cast<label>(in.size())) in[static_cast<std::size_t>(f)] = 1;
            for (std::size_t f = 0; f < faceFilter.size(); ++f)
                if (!in[f]) faceFilter[f] = -1;
        }
        std::vector<std::vector<label>> edgeFaces(t0.edges.size());
        for (label f = 0; f < mesh.nFaces(); ++f)
            for (label e : t0.faceEdges[static_cast<std::size_t>(f)])
                edgeFaces[static_cast<std::size_t>(e)].push_back(f);
        std::vector<label> pointErrorCount(mesh.points.size(), 0);
        std::vector<char> newErrorPoint;
        checkQuality(mesh, newErrorPoint);
        label nBadFaces = kLabelMax, nOuter = 0;
        bool newBadFaces = true;
        PolyMesh result = mesh;
        std::vector<label> resultPrio = prio;
        SetFile resultSet = indirect;
        io::MeshExtras resultZones = zones;
        while (nOuter < c_.maxIterations && newBadFaces) {
            std::cout << "\nOuter Iteration = " << nOuter++ << "\n\n";
            printStats("Edge Filter Factor", minEdgeLen);
            printStats("Face Filter Factor", faceFilter);
            SetFile set = indirect;
            Filter flt(mesh, prio, s_, fileSets_, set, setsDir_, wo_, setsLocation_);
            flt.zones = zones;
            std::vector<double> ff = faceFilter;
            innerLoop([&]() { return flt.facePass(ff); });
            std::vector<double> len = minEdgeLen;
            innerLoop([&]() { return flt.edgePass(len); });
            result = flt.mesh();
            resultPrio = flt.priority();
            resultSet = set;
            resultZones = flt.zones;
            if (!c_.controlMeshQuality) {
                nBadFaces = -1;
                break;
            }
            std::vector<char> isErrorPoint;
            nBadFaces = checkQuality(flt.mesh(), isErrorPoint);
            label nMarked = 0;
            for (char x : isErrorPoint) nMarked += x ? 1 : 0;
            std::cout << "\n    Number of bad faces     : " << nBadFaces
                      << "\n    Number of marked points : " << nMarked << "\n";
            const std::vector<label>& o2c = flt.origToCurrent();
            updatePointErrorCount(isErrorPoint, o2c, pointErrorCount);
            relaxEdges(t0, o2c, isErrorPoint, pointErrorCount, minEdgeLen);
            relaxFaces(t0, edgeFaces, o2c, isErrorPoint, pointErrorCount, faceFilter);
            newBadFaces = false;
            for (std::size_t p = 0; p < o2c.size() && !newBadFaces; ++p) {
                const label q = o2c[p];
                if (q >= 0 && isErrorPoint[static_cast<std::size_t>(q)] && !newErrorPoint[p]) newBadFaces = true;
            }
        }
        mesh = std::move(result);
        prio = std::move(resultPrio);
        indirect = std::move(resultSet);
        zones = std::move(resultZones);
        return nBadFaces;
    }

private:
    static constexpr double kPi = 3.14159265358979323846;

    template <class Pass>
    static void innerLoop(Pass pass) {
        label prev = kLabelMax;
        for (int it = 0;; ++it) {
            std::cout << "\n" << spaces(1) << "Inner iteration = " << it << "\n\n";
            const label n = pass();
            if (n >= prev || n == 0) break;
            prev = n;
        }
    }

    void printStats(const std::string& desc, const std::vector<double>& fld) const {
        double sum = 0, mn = kGreat, mx = -kGreat, valid = 0;
        for (double x : fld)
            if (x >= 0) {
                sum += x;
                if (x < mn) mn = x;
                if (x > mx) mx = x;
                valid++;
            }
        const int pr = wo_.precision;
        std::cout << spaces(1) << "\"" << desc << "\": min = " << num(mn, pr)
                  << " av = " << num(sum / (valid + kSmall), pr) << " max = " << num(mx, pr) << "\n"
                  << spaces(1) << "    " << num(valid, pr) << " / " << fld.size() << " elements used\n";
    }

    // edgeCollapser::checkMeshQuality: the bad faces of motionSmoother's
    // checks (faces with area above SMALL), their points marked.
    label checkQuality(const PolyMesh& m, std::vector<char>& isErrorPoint) const {
        if (!c_.qualityDict)
            throw std::runtime_error("Entry 'maxNonOrtho' not found in dictionary controlMeshQualityCoeffs");
        const quality::Controls qc = quality::readControls(*c_.qualityDict, io::foundationDialect());
        const MeshGeometry g = computeGeometry(m);
        std::vector<label> checkFaces;
        for (label f = 0; f < m.nFaces(); ++f)
            if (magOf(g.faceAreas[static_cast<std::size_t>(f)]) > kSmall) checkFaces.push_back(f);
        std::cout << "\n";
        std::vector<char> wrong;
        std::string log;
        const label nBad =
            quality::checkMesh(m, g, quality::cellFaces(m), qc, checkFaces, {}, wrong, log, nullptr, false);
        std::cout << log;
        isErrorPoint.assign(m.points.size(), 0);
        for (label f = 0; f < m.nFaces(); ++f)
            if (wrong[static_cast<std::size_t>(f)])
                for (label i = 0; i < m.faceSize(f); ++i) isErrorPoint[static_cast<std::size_t>(m.face(f)[i])] = 1;
        return nBad;
    }

    static bool errorAt(const std::vector<char>& isErrorPoint, label q) {
        return q >= 0 && q < static_cast<label>(isErrorPoint.size()) && isErrorPoint[static_cast<std::size_t>(q)];
    }

    static void updatePointErrorCount(const std::vector<char>& isErrorPoint, const std::vector<label>& o2c,
                                      std::vector<label>& count) {
        for (std::size_t p = 0; p < count.size(); ++p)
            if (errorAt(isErrorPoint, o2c[p])) ++count[p];
    }

    // checkMeshEdgesAndRelaxEdges (on the original mesh's edges).
    void relaxEdges(const Topo& t0, const std::vector<label>& o2c, const std::vector<char>& isErrorPoint,
                    const std::vector<label>& count, std::vector<double>& minEdgeLen) const {
        for (std::size_t e = 0; e < t0.edges.size(); ++e) {
            const label a = t0.edges[e].first, b = t0.edges[e].second;
            if (count[static_cast<std::size_t>(a)] >= c_.maxPointErrorCount ||
                count[static_cast<std::size_t>(b)] >= c_.maxPointErrorCount)
                minEdgeLen[e] = -1;
            if (errorAt(isErrorPoint, o2c[static_cast<std::size_t>(a)]) ||
                errorAt(isErrorPoint, o2c[static_cast<std::size_t>(b)]))
                minEdgeLen[e] *= c_.edgeReduction;
        }
        for (label it = 0; it < c_.maxSmoothIters; ++it)
            for (std::size_t e = 0; e < t0.edges.size(); ++e) {
                double sum = 0;
                label n = 0;
                for (label p : {t0.edges[e].first, t0.edges[e].second})
                    for (label pe : t0.pointEdges[static_cast<std::size_t>(p)]) {
                        sum += minEdgeLen[static_cast<std::size_t>(pe)];
                        n++;
                    }
                minEdgeLen[e] = std::min(minEdgeLen[e], sum / static_cast<double>(n));
            }
    }

    // checkMeshFacesAndRelaxEdges (on the original mesh's faces).
    void relaxFaces(const Topo& t0, const std::vector<std::vector<label>>& edgeFaces, const std::vector<label>& o2c,
                    const std::vector<char>& isErrorPoint, const std::vector<label>& count,
                    std::vector<double>& faceFilter) const {
        const label nF = mesh.nFaces();
        for (label f = 0; f < nF; ++f) {
            const label* v = mesh.face(f);
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                if (count[static_cast<std::size_t>(v[i])] >= c_.maxPointErrorCount)
                    faceFilter[static_cast<std::size_t>(f)] = -1;
                if (errorAt(isErrorPoint, o2c[static_cast<std::size_t>(v[i])])) {
                    faceFilter[static_cast<std::size_t>(f)] *= c_.faceReduction;
                    break;
                }
            }
        }
        for (label it = 0; it < c_.maxSmoothIters; ++it)
            for (label f = 0; f < nF; ++f) {
                double sum = 0;
                label n = 0;
                bool skip = true;
                for (label e : t0.faceEdges[static_cast<std::size_t>(f)])
                    for (label ef : edgeFaces[static_cast<std::size_t>(e)]) {
                        const label* v = mesh.face(ef);
                        for (label i = 0; i < mesh.faceSize(ef); ++i)
                            if (errorAt(isErrorPoint, o2c[static_cast<std::size_t>(v[i])])) {
                                skip = false;
                                break;
                            }
                        if (ef != f) {
                            sum += faceFilter[static_cast<std::size_t>(ef)];
                            n++;
                        }
                    }
                if (skip) continue;
                faceFilter[static_cast<std::size_t>(f)] =
                    std::min(faceFilter[static_cast<std::size_t>(f)], sum / static_cast<double>(n));
            }
    }

    Settings s_;
    Control c_;
    std::vector<SetFile>& fileSets_;
    fs::path setsDir_;
    std::string setsLocation_;
    io::WriteOptions wo_;
};

bool switchValue(const io::Entry* e, std::string& word) {
    if (!e) return false;
    if (!e->isStream() || e->stream().size() != 1) throw std::runtime_error("bad Switch entry " + e->keyword());
    const io::Token& t = e->stream()[0];
    if (t.isNumber()) {
        word = t.number() != 0 ? "true" : "false";
        return t.number() != 0;
    }
    static const char* names[][2] = {{"false", "0"}, {"true", "1"}, {"off", "0"},  {"on", "1"},
                                     {"no", "0"},    {"yes", "1"},  {"n", "0"},    {"y", "1"},
                                     {"f", "0"},     {"t", "1"},    {"none", "0"}, {"any", "1"}};
    for (const auto& nm : names)
        if (t.text == nm[0]) {
            word = t.text;
            return nm[1][0] == '1';
        }
    throw std::runtime_error("Bad bool specification " + t.text);
}

}  // namespace

int runCollapseEdges(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictFile, faceSetName = "indirectPatchFaces";
    bool overwrite = false, noOverwrite = false, collapseFaces = false, collapseFaceSet = false;
    TimeOptions topt;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictFile = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-collapseFaces") {
                collapseFaces = true;
            } else if (s == "-collapseFaceSet" && i + 1 < argv.size()) {
                collapseFaceSet = true;
                faceSetName = argv[++i];
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                topt.time = true;
                topt.ranges = argv[++i];
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela collapseEdges [-case <dir>] [-overwrite] [-noOverwrite] [-dict <file>] "
                             "[-collapseFaces]\n"
                             "       [-collapseFaceSet <faceSet>] [-latestTime] [-time <ranges>] [-noZero]\n"
                             "Collapses small edges (and small or sliver faces) as OpenFOAM's collapseEdges does.\n";
                return 0;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        if (collapseFaces && collapseFaceSet)
            throw std::runtime_error(
                "Both face zone collapsing and face collapsing have beenselected. Choose only one "
                "of:\n    -collapseFaces\n    -collapseFaceSet <faceSet>");
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        // OpenFOAM 13/14 write over the mesh unless -noOverwrite is given.
        if (io::foundationDialect()) overwrite = !noOverwrite;
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // polyMesh::write at writePrecision
        // timeSelector::selectIfPresent: the mesh is read at the first
        // selected time (the start time without time options).
        const StartTime start = startTimeOf(control, caseDir);
        std::string timeName = start.name;
        double timeValue = start.value;
        if (topt.latest || topt.time || topt.noZero) {
            const std::vector<io::TimeDir> sel = selectTimeDirs(caseDir, topt, &std::cout);
            if (sel.empty()) io::refuse(kTool, "a time selection that selects no time directory (constant)");
            if (sel.size() > 1) io::refuse(kTool, "several selected times (OpenFOAM keeps the first time's mesh)");
            timeName = sel.front().name;
            timeValue = sel.front().value;
        }
        std::cout.precision(wo.precision);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << timeName << "\n\n";
        const std::string pmDir = io::meshInstanceDir(caseDir, "", timeName);
        const std::string instance = fs::path(pmDir).parent_path().filename().string();
        const bool inConstant = instance == "constant";
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "cyclicPeriodicAMI" ||
                p.type == "nonConformalCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);

        const fs::path dictPath = dictFile.empty()                   ? root / "system" / "collapseDict"
                                  : fs::path(dictFile).is_absolute() ? fs::path(dictFile)
                                                                     : root / dictFile;
        std::cout << "Reading collapseDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath.string(), po);
        Control ctl;
        ctl.controlMeshQuality = switchValue(dict.findEntry("controlMeshQuality", false, false), ctl.controlWord);
        const io::Dictionary* ce = dict.findDict("collapseEdgesCoeffs");
        if (!ce)
            throw std::runtime_error("keyword collapseEdgesCoeffs is undefined in dictionary " + dictPath.string());
        Settings st;
        st.minLen = lookupScalar(*ce, "minimumEdgeLength");
        const double pi = 3.14159265358979323846;
        st.maxCos = std::cos(lookupScalar(*ce, "maximumMergeAngle") * pi / 180.0);
        const io::Dictionary* cf = dict.findDict("collapseFacesCoeffs");
        const io::Dictionary* mq = dict.findDict("controlMeshQualityCoeffs");
        auto opt = [](const io::Dictionary* d, const char* key, double def) {
            return d && d->findEntry(key, false, false) ? lookupScalar(*d, key) : def;
        };
        ctl.initialFace = opt(cf, "initialFaceLengthFactor", -1);
        ctl.edgeReduction = opt(mq, "edgeReductionFactor", -1);
        ctl.faceReduction = opt(mq, "faceReductionFactor", -1);
        ctl.maxIterations = static_cast<label>(opt(mq, "maximumIterations", 1));
        ctl.maxSmoothIters = static_cast<label>(opt(mq, "maximumSmoothingIterations", 0));
        ctl.maxPointErrorCount = static_cast<label>(opt(mq, "maxPointErrorCount", 0));
        ctl.qualityDict = mq;
        st.guardFraction = opt(cf, "guardFraction", 0);
        st.maxCollapseFaceToPointSideLengthCoeff = opt(cf, "maxCollapseFaceToPointSideLengthCoeff", 0);
        st.allowEarlyCollapseCoeff = opt(cf, "allowEarlyCollapseCoeff", 0);
        if (cf) {
            std::string w;
            if (const io::Entry* e = cf->findEntry("allowEarlyCollapseToPoint", false, false))
                st.allowEarlyCollapseToPoint = switchValue(e, w);
        }

        const label nPoints = mesh.nPoints();
        std::vector<label> priority(static_cast<std::size_t>(nPoints), kLabelMin);
        std::error_code ec;
        const fs::path prioPath = root / timeName / "pointPriority";
        if (fs::exists(prioPath, ec) || fs::exists(prioPath.string() + ".gz", ec)) {
            priority = io::readSetLabels(prioPath.string());
            if (static_cast<label>(priority.size()) != nPoints)
                throw std::runtime_error(prioPath.string() + ": " + std::to_string(priority.size()) + " values for " +
                                         std::to_string(nPoints) + " points");
        }

        // Sets of <instance>/polyMesh/sets.
        const fs::path setsDir = fs::path(pmDir) / "sets";
        const std::string setsLocation = instance + "/polyMesh/sets";
        SetFile indirect{faceSetName, "faceSet", {}};
        bool indirectFound = false;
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
                if (n == faceSetName) {
                    if (cls != "faceSet") io::refuse(kTool, "a set " + n + " that is not a faceSet");
                    indirect = s;
                    indirectFound = true;
                } else {
                    fileSets.push_back(std::move(s));
                }
            }
        }
        if (collapseFaceSet && !indirectFound)
            throw std::runtime_error("cannot find file \"" + (setsDir / faceSetName).string() + "\"");

        std::cout << "Time = " << timeName << "\n";
        std::cout << "Read faceSet " << faceSetName << " with " << indirect.labels.size() << " faces\n";

        // copyMesh: polyTopoChange of the unchanged mesh.
        {
            const TopoResult r =
                changeMesh(mesh, facesOf(mesh), std::vector<char>(static_cast<std::size_t>(mesh.nCells), 0),
                           std::vector<char>(mesh.points.size(), 0));
            bool same = r.mesh.points.size() == mesh.points.size() && r.mesh.nFaces() == mesh.nFaces();
            for (label f = 0; same && f < mesh.nFaces(); ++f) same = r.faceMap[static_cast<std::size_t>(f)] == f;
            for (std::size_t p = 0; same && p < r.pointMap.size(); ++p) same = r.pointMap[p] == static_cast<label>(p);
            if (!same) io::refuse(kTool, "a mesh whose faces are not in OpenFOAM's order (polyTopoChange reorders it)");
        }
        if (st.minLen < 0) io::refuse(kTool, "a negative minimumEdgeLength");

        MeshFilter mf(st, ctl, fileSets, setsDir, setsLocation, wo);
        mf.mesh = std::move(mesh);
        mf.prio = priority;
        mf.indirect = indirect;
        mf.zones = extras;
        mf.writeSettings();
        const label nBadFaces = mf.filterEdges(0);
        if (collapseFaceSet) {
            mf.writeSettings();
            const std::vector<label> in = mf.indirect.labels;
            mf.filterFaces(0, &in);
        }
        if (collapseFaces) {
            mf.writeSettings();
            mf.filterFaces(nBadFaces, nullptr);
        }

        const std::string outTime = overwrite ? timeName : io::timeName(timeValue + control.deltaT, control);
        std::cout << "\nWriting collapsed mesh to time " << outTime << "\n\n";
        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = instance + "/polyMesh";
        } else {
            outDir = root / outTime / "polyMesh";
            location = outTime + "/polyMesh";
        }
        io::MeshExtras ox = extras;
        ox.cellZones = mf.zones.cellZones;
        ox.faceZones = mf.zones.faceZones;
        ox.pointZones = mf.zones.pointZones;
        ox.topoChangeNote = io::foundationDialect();  // (OpenFOAM 13's compact note)
        io::writePolyMesh(mf.mesh, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty() && !io::foundationDialect())  // (OpenFOAM 13/14 write no empty zones)
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty() && !io::foundationDialect())  // (OpenFOAM 13/14 write no empty zones)
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (ox.pointZones.empty() && !io::foundationDialect())  // (OpenFOAM 13/14 write no empty zones)
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        // The set held in memory goes with the mesh (constant meshes keep
        // it in constant/polyMesh/sets).
        if (inConstant)
            writeSet(setsDir, mf.indirect, wo);
        else
            writeSet(outDir / "sets", mf.indirect, wo, location + "/sets");
        {
            const std::vector<label>& pr = mf.prio;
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
