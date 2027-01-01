// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela polyDualMesh <featureAngle>`: the polyhedral dual of a mesh, as
// OpenFOAM v1912's polyDualMesh builds it (same points, faces, cells and
// numbering), so a tetrahedral or mixed mesh becomes a polyhedral one with
// a cell per mesh point:
//  - features: boundary edges between patches, non-manifold boundary
//    points and edges, and boundary edges whose faces' normals differ by
//    more than the feature angle; every boundary face is a feature face
//    (-splitAllFaces: every face and edge);
//  - cells: the feature points (a single cell each, or with
//    -concaveMultiCells one per point cell on concave edges), then every
//    other point;
//  - points: feature points, cell centres, feature face centres, centres
//    of internal faces between different dual cells, feature edge
//    centres, centres of edges between different dual cells, then the
//    centres of boundary edges at feature points;
//  - faces: one walk around every edge (split where the dual cells on
//    either side change), the faces through feature faces, then per patch
//    the boundary faces around each patch point;
//  - written with polyTopoChange's ordering (upper-triangular internal
//    faces, then patch by patch in the order they were made).
// Zones carry over as polyTopoChange keeps them (feature-point cells keep
// their original cell's cellZone; faceZone faces, edges and points become
// features unless -doNotPreserveFaceZones). Not yet supported (refused):
// fields in the start time, coupled patches.
#include "vela/utilities/poly_dual_mesh.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "polyDualMesh";

using Face = std::vector<label>;
using LList = std::vector<label>;

PPoint add(const PPoint& a, const PPoint& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
PPoint sub(const PPoint& a, const PPoint& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
PPoint scale(double s, const PPoint& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const PPoint& a, const PPoint& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

label find(const LList& l, label v) {
    const auto it = std::find(l.begin(), l.end(), v);
    return it == l.end() ? -1 : static_cast<label>(it - l.begin());
}

// OpenFOAM's labelHashSet: identity hash, power-of-two buckets (at least
// 8), new keys at the head of their bucket, doubled when more than 80%
// full; toc() runs the buckets in order. Only the iteration order matters
// here.
class FoamLabelSet {
public:
    explicit FoamLabelSet(label requested) : buckets_(static_cast<std::size_t>(canonical(requested))) {}
    bool found(label k) const {
        const auto& b = buckets_[slot(k)];
        return std::find(b.begin(), b.end(), k) != b.end();
    }
    void insert(label k) {
        if (found(k)) return;
        auto& b = buckets_[slot(k)];
        b.insert(b.begin(), k);
        ++size_;
        if (static_cast<double>(size_) / static_cast<double>(buckets_.size()) > 0.8) resize(2 * buckets_.size());
    }
    void erase(label k) {
        auto& b = buckets_[slot(k)];
        const auto it = std::find(b.begin(), b.end(), k);
        if (it == b.end()) return;
        b.erase(it);
        --size_;
    }
    LList toc() const {
        LList out;
        out.reserve(static_cast<std::size_t>(size_));
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    static label canonical(label n) {
        label p = 8;
        while (p < n) p <<= 1;
        return p;
    }
    std::size_t slot(label k) const {
        return static_cast<std::size_t>(static_cast<unsigned>(k)) & (buckets_.size() - 1);
    }
    void resize(std::size_t n) {
        std::vector<LList> old(n);
        old.swap(buckets_);
        for (const auto& b : old)
            for (label k : b) {
                auto& nb = buckets_[slot(k)];
                nb.insert(nb.begin(), k);
            }
    }
    std::vector<LList> buckets_;
    label size_ = 0;
};

// The mesh with OpenFOAM's primitiveMesh addressing.
struct Mesh {
    std::vector<PPoint> pts;
    std::vector<Face> faces;
    LList own, nei;  // nei: internal faces only
    label nInternal = 0, nCells = 0;
    std::vector<Patch> patches;
    std::vector<LList> cells;  // owned faces, then neighboured faces (ascending)
    std::vector<std::array<label, 2>> edges;
    std::vector<LList> faceEdges, pointEdges, edgeFaces, edgeCells, pointCells;
    std::vector<PPoint> faceCentres, cellCentres;
    // Zone of each point / cell / face (-1: none; the first zone holding
    // it, as ZoneMesh::whichZone) and the face's flipMap entry.
    LList pointZone, cellZone, faceZone;
    std::vector<char> faceFlip;
    std::vector<io::Zone> faceZones;  // as read

    void setZones(const io::MeshExtras& x) {
        pointZone.assign(pts.size(), -1);
        cellZone.assign(static_cast<std::size_t>(nCells), -1);
        faceZone.assign(faces.size(), -1);
        faceFlip.assign(faces.size(), 0);
        auto fill = [](LList& to, const std::vector<io::Zone>& zs) {
            for (std::size_t z = zs.size(); z-- > 0;)
                for (label i : zs[z].labels) to.at(static_cast<std::size_t>(i)) = static_cast<label>(z);
        };
        fill(pointZone, x.pointZones);
        fill(cellZone, x.cellZones);
        for (std::size_t z = x.faceZones.size(); z-- > 0;)
            for (std::size_t i = 0; i < x.faceZones[z].labels.size(); ++i) {
                const auto f = static_cast<std::size_t>(x.faceZones[z].labels[i]);
                faceZone.at(f) = static_cast<label>(z);
                faceFlip[f] = i < x.faceZones[z].flipMap.size() && x.faceZones[z].flipMap[i];
            }
        faceZones = x.faceZones;
    }

    bool isInternal(label f) const { return f < nInternal; }
    label nFaces() const { return static_cast<label>(faces.size()); }
    label nPoints() const { return static_cast<label>(pts.size()); }

    label findEdge(label a, label b) const {
        for (label e : pointEdges[static_cast<std::size_t>(a)]) {
            const auto& ed = edges[static_cast<std::size_t>(e)];
            if (ed[0] == b || ed[1] == b) return e;
        }
        return -1;
    }

    void build() {
        const std::size_t nF = faces.size(), nP = pts.size();
        cells.assign(static_cast<std::size_t>(nCells), {});
        for (std::size_t f = 0; f < nF; ++f) cells[static_cast<std::size_t>(own[f])].push_back(static_cast<label>(f));
        for (std::size_t f = 0; f < static_cast<std::size_t>(nInternal); ++f)
            cells[static_cast<std::size_t>(nei[f])].push_back(static_cast<label>(f));

        // primitiveMesh::calcEdges: edges (low, high). Unless the points are
        // ordered (internal points first), numbered by low point then high
        // point; ordered meshes number the edges in groups (both points
        // internal, one internal, both boundary but internal edge, boundary
        // edges), each by low then high point.
        LList bOrder(nP, -1);
        label nBoundaryPoints = 0;
        for (std::size_t f = static_cast<std::size_t>(nInternal); f < nF; ++f)
            for (label v : faces[f])
                if (bOrder[static_cast<std::size_t>(v)] == -1) bOrder[static_cast<std::size_t>(v)] = nBoundaryPoints++;
        const label nIntPts = static_cast<label>(nP) - nBoundaryPoints;
        bool ordered = true;
        for (std::size_t f = 0; f < static_cast<std::size_t>(nInternal) && ordered; ++f)
            for (label v : faces[f])
                if (bOrder[static_cast<std::size_t>(v)] == -1 && v >= nIntPts) ordered = false;
        std::set<std::pair<label, label>> all, boundary;
        for (std::size_t f = 0; f < nF; ++f) {
            const Face& fc = faces[f];
            for (std::size_t i = 0; i < fc.size(); ++i) {
                const label a = fc[i], b = fc[(i + 1) % fc.size()];
                const std::pair<label, label> k{std::min(a, b), std::max(a, b)};
                all.insert(k);
                if (static_cast<label>(f) >= nInternal) boundary.insert(k);
            }
        }
        std::vector<std::pair<label, label>> order(all.begin(), all.end());
        if (ordered) {
            auto group = [&](const std::pair<label, label>& k) {
                if (boundary.count(k)) return 3;
                const bool i0 = k.first < nIntPts, i1 = k.second < nIntPts;
                if (i0 && i1) return 0;
                if (i0 || i1) return 1;
                return 2;
            };
            std::stable_sort(order.begin(), order.end(),
                             [&](const auto& x, const auto& y) { return group(x) < group(y); });
        }
        edges.clear();
        std::map<std::pair<label, label>, label> index;
        for (const auto& k : order) {
            index[k] = static_cast<label>(edges.size());
            edges.push_back({k.first, k.second});
        }
        faceEdges.assign(nF, {});
        for (std::size_t f = 0; f < nF; ++f) {
            const Face& fc = faces[f];
            for (std::size_t i = 0; i < fc.size(); ++i) {
                const label a = fc[i], b = fc[(i + 1) % fc.size()];
                faceEdges[f].push_back(index.at({std::min(a, b), std::max(a, b)}));
            }
        }
        pointEdges.assign(nP, {});
        for (std::size_t e = 0; e < edges.size(); ++e) {
            pointEdges[static_cast<std::size_t>(edges[e][0])].push_back(static_cast<label>(e));
            pointEdges[static_cast<std::size_t>(edges[e][1])].push_back(static_cast<label>(e));
        }
        for (auto& l : pointEdges) std::sort(l.begin(), l.end());
        edgeFaces.assign(edges.size(), {});
        for (std::size_t f = 0; f < nF; ++f)
            for (label e : faceEdges[f]) edgeFaces[static_cast<std::size_t>(e)].push_back(static_cast<label>(f));
        edgeCells.assign(edges.size(), {});
        pointCells.assign(nP, {});
        for (std::size_t c = 0; c < cells.size(); ++c) {
            std::set<label> ce, cp;
            for (label f : cells[c]) {
                for (label e : faceEdges[static_cast<std::size_t>(f)]) ce.insert(e);
                for (label v : faces[static_cast<std::size_t>(f)]) cp.insert(v);
            }
            for (label e : ce) edgeCells[static_cast<std::size_t>(e)].push_back(static_cast<label>(c));
            for (label v : cp) pointCells[static_cast<std::size_t>(v)].push_back(static_cast<label>(c));
        }

        // primitiveMesh face centres and cell centres, op for op.
        faceCentres.resize(nF);
        std::vector<PPoint> areas(nF);
        for (std::size_t f = 0; f < nF; ++f) meshFaceCentreArea(faces[f], pts, faceCentres[f], areas[f]);
        std::vector<PPoint> est(static_cast<std::size_t>(nCells), PPoint{0, 0, 0});
        LList nCf(static_cast<std::size_t>(nCells), 0);
        for (std::size_t f = 0; f < nF; ++f) {
            est[static_cast<std::size_t>(own[f])] = add(est[static_cast<std::size_t>(own[f])], faceCentres[f]);
            ++nCf[static_cast<std::size_t>(own[f])];
        }
        for (std::size_t f = 0; f < static_cast<std::size_t>(nInternal); ++f) {
            est[static_cast<std::size_t>(nei[f])] = add(est[static_cast<std::size_t>(nei[f])], faceCentres[f]);
            ++nCf[static_cast<std::size_t>(nei[f])];
        }
        for (std::size_t c = 0; c < est.size(); ++c) {
            const double n = static_cast<double>(nCf[c]);
            est[c] = {est[c][0] / n, est[c][1] / n, est[c][2] / n};
        }
        cellCentres.assign(static_cast<std::size_t>(nCells), PPoint{0, 0, 0});
        std::vector<double> vol(static_cast<std::size_t>(nCells), 0);
        auto pyramid = [&](std::size_t f, std::size_t c, bool owner) {
            const PPoint& fc = faceCentres[f];
            const double v3 = owner ? dot(areas[f], sub(fc, est[c])) : dot(areas[f], sub(est[c], fc));
            const PPoint pc = add(scale(3.0 / 4.0, fc), scale(1.0 / 4.0, est[c]));
            cellCentres[c] = add(cellCentres[c], scale(v3, pc));
            vol[c] += v3;
        };
        for (std::size_t f = 0; f < nF; ++f) pyramid(f, static_cast<std::size_t>(own[f]), true);
        for (std::size_t f = 0; f < static_cast<std::size_t>(nInternal); ++f)
            pyramid(f, static_cast<std::size_t>(nei[f]), false);
        for (std::size_t c = 0; c < cellCentres.size(); ++c) {
            if (std::fabs(vol[c]) > 1e-300)
                cellCentres[c] = {cellCentres[c][0] / vol[c], cellCentres[c][1] / vol[c], cellCentres[c][2] / vol[c]};
            else
                cellCentres[c] = est[c];
        }
    }
};

// OpenFOAM's edgeFaceCirculator: walks the faces around an edge, through
// the cells, starting at a face on its owner side.
struct Circulator {
    const Mesh* m;
    label face, index;
    bool ownerSide, boundaryEdge;
    label startFace;

    static label minIndex(const Face& f, label v0, label v1) {
        label fp = find(f, v0);
        if (fp == -1) return -1;
        const label n = static_cast<label>(f.size());
        const label prev = (fp + n - 1) % n;
        if (f[static_cast<std::size_t>(prev)] == v1) return prev;
        if (f[static_cast<std::size_t>((fp + 1) % n)] != v1) return -1;
        return fp;
    }
    label cell() const {
        if (ownerSide) return m->own[static_cast<std::size_t>(face)];
        if (m->isInternal(face)) return m->nei[static_cast<std::size_t>(face)];
        return -1;
    }
    bool atEnd() const { return face == -1 && index == -1; }
    void setEnd() { face = index = -1; }
    void otherFace(label c) {
        const Face& f = m->faces[static_cast<std::size_t>(face)];
        const label v0 = f[static_cast<std::size_t>(index)];
        const label v1 = f[static_cast<std::size_t>((index + 1) % static_cast<label>(f.size()))];
        for (label fb : m->cells[static_cast<std::size_t>(c)]) {
            if (fb == face) continue;
            const label fp = minIndex(m->faces[static_cast<std::size_t>(fb)], v0, v1);
            if (fp >= 0) {
                index = fp;
                if (!boundaryEdge && !m->isInternal(fb))
                    throw std::runtime_error("edge walk reached a boundary face on an internal edge");
                face = fb;
                return;
            }
        }
        throw std::runtime_error("could not find the next face around an edge");
    }
    void next() {
        if (face == -1) throw std::runtime_error("edge walk past its end");
        if (ownerSide) {
            const label c = m->own[static_cast<std::size_t>(face)];
            otherFace(c);
            ownerSide = m->own[static_cast<std::size_t>(face)] != c;
            if (!boundaryEdge && face == startFace) setEnd();
        } else if (m->isInternal(face)) {
            const label c = m->nei[static_cast<std::size_t>(face)];
            otherFace(c);
            ownerSide = m->own[static_cast<std::size_t>(face)] != c;
            if (!boundaryEdge && face == startFace) setEnd();
        } else {
            setEnd();
        }
    }
    bool sameOrder(label v0, label v1) const {
        const Face& f = m->faces[static_cast<std::size_t>(face)];
        if (minIndex(f, v0, v1) != index) throw std::runtime_error("edge points not at the walk position");
        return ownerSide != (f[static_cast<std::size_t>(index)] == v0);
    }
    void setCanonical() {
        if (boundaryEdge) {
            for (int i = 0;; ++i) {
                if (m->isInternal(face)) {
                    const label c =
                        ownerSide ? m->nei[static_cast<std::size_t>(face)] : m->own[static_cast<std::size_t>(face)];
                    otherFace(c);
                    ownerSide = m->own[static_cast<std::size_t>(face)] == c;
                } else if (ownerSide) {
                    break;
                } else {
                    const label c = m->own[static_cast<std::size_t>(face)];
                    otherFace(c);
                    ownerSide = m->own[static_cast<std::size_t>(face)] == c;
                }
                if (i >= 1000) throw std::runtime_error("walked 1000 cells around a boundary edge");
            }
            ownerSide = true;
            startFace = face;
        } else {
            label minF = face, minI = index;
            bool minOwn = ownerSide;
            while (true) {
                next();
                if (atEnd()) break;
                if (face < minF) {
                    minF = face;
                    minOwn = ownerSide;
                    minI = index;
                }
            }
            face = minF;
            ownerSide = minOwn;
            index = minI;
            startFace = face;
        }
    }
};

struct DualFace {
    Face v;
    label own, nei, patch;
    label zone = -1;
    bool flip = false;
    label master = -1;  // original face it is made from (-1: from an edge)
};

// meshDualiser: the dual points, cells and faces in the order polyTopoChange
// receives them.
class Dualiser {
public:
    explicit Dualiser(const Mesh& m)
        : m_(m),
          pointToDualCells_(static_cast<std::size_t>(m.nPoints())),
          pointToDualPoint_(static_cast<std::size_t>(m.nPoints()), -1),
          cellToDualPoint_(static_cast<std::size_t>(m.nCells), -1),
          faceToDualPoint_(static_cast<std::size_t>(m.nFaces()), -1),
          edgeToDualPoint_(m.edges.size(), -1) {}

    std::vector<PPoint> points;
    LList pointZone, cellZone;  // polyTopoChange zone ids (-1: none)
    LList cellPoint;            // the original point of each dual cell
    std::vector<DualFace> faces;
    label nCells = 0;

    void run(bool splitFace, const LList& featureFaces, const LList& featureEdges, const LList& singlePts,
             const LList& multiPts) {
        isBoundaryEdge_.assign(m_.edges.size(), 0);
        for (label f = m_.nInternal; f < m_.nFaces(); ++f)
            for (label e : m_.faceEdges[static_cast<std::size_t>(f)]) isBoundaryEdge_[static_cast<std::size_t>(e)] = 1;
        {
            std::vector<char> ff(static_cast<std::size_t>(m_.nFaces()), 0);
            for (label f : featureFaces) ff[static_cast<std::size_t>(f)] = 1;
            if (splitFace) {
                std::vector<char> fe(m_.edges.size(), 0);
                for (label e : featureEdges) fe[static_cast<std::size_t>(e)] = 1;
                if (std::find(ff.begin(), ff.end(), 0) != ff.end() || std::find(fe.begin(), fe.end(), 0) != fe.end())
                    throw std::runtime_error("split-face mode needs every face and edge as a feature");
            } else {
                for (label f = m_.nInternal; f < m_.nFaces(); ++f)
                    if (!ff[static_cast<std::size_t>(f)])
                        throw std::runtime_error("Not all boundary faces marked as feature faces.");
            }
        }
        // Dual cells.
        for (label p : singlePts) {
            pointToDualPoint_[static_cast<std::size_t>(p)] =
                addPoint(m_.pts[static_cast<std::size_t>(p)], m_.pointZone[static_cast<std::size_t>(p)]);
            pointToDualCells_[static_cast<std::size_t>(p)] = {addCell(-1, p)};
        }
        for (label p : multiPts) {
            if (!pointToDualCells_[static_cast<std::size_t>(p)].empty())
                throw std::runtime_error("Point " + std::to_string(p) +
                                         " is both in singleCellFeaturePoints and multiCellFeaturePoints.");
            pointToDualPoint_[static_cast<std::size_t>(p)] =
                addPoint(m_.pts[static_cast<std::size_t>(p)], m_.pointZone[static_cast<std::size_t>(p)]);
            LList& dc = pointToDualCells_[static_cast<std::size_t>(p)];
            for (label c : m_.pointCells[static_cast<std::size_t>(p)])
                dc.push_back(addCell(m_.cellZone[static_cast<std::size_t>(c)], p));
        }
        for (label p = 0; p < m_.nPoints(); ++p)
            if (pointToDualCells_[static_cast<std::size_t>(p)].empty())
                pointToDualCells_[static_cast<std::size_t>(p)] = {addCell(-1, p)};

        // Dual points: cell centres, feature faces, faces between different
        // dual cells, feature edges, edges between different dual cells.
        for (label c = 0; c < m_.nCells; ++c)
            cellToDualPoint_[static_cast<std::size_t>(c)] = addPoint(m_.cellCentres[static_cast<std::size_t>(c)]);
        for (label f : featureFaces)
            faceToDualPoint_[static_cast<std::size_t>(f)] = addPoint(m_.faceCentres[static_cast<std::size_t>(f)]);
        for (label f = 0; f < m_.nInternal; ++f) {
            if (faceToDualPoint_[static_cast<std::size_t>(f)] != -1) continue;
            for (label v : m_.faces[static_cast<std::size_t>(f)])
                if (dualCell(m_.own[static_cast<std::size_t>(f)], v) !=
                    dualCell(m_.nei[static_cast<std::size_t>(f)], v)) {
                    faceToDualPoint_[static_cast<std::size_t>(f)] =
                        addPoint(m_.faceCentres[static_cast<std::size_t>(f)]);
                    break;
                }
        }
        for (label e : featureEdges) edgeToDualPoint_[static_cast<std::size_t>(e)] = addPoint(edgeCentre(e));
        for (std::size_t e = 0; e < m_.edges.size(); ++e) {
            if (edgeToDualPoint_[e] != -1) continue;
            const auto& ed = m_.edges[e];
            const LList& ec = m_.edgeCells[e];
            const label d0 = dualCell(ec[0], ed[0]), d1 = dualCell(ec[0], ed[1]);
            for (std::size_t i = 1; i < ec.size(); ++i) {
                // The point's zone is that of the end whose dual cell differs
                // first (end 0 checked before end 1).
                if (d0 != dualCell(ec[i], ed[0])) {
                    edgeToDualPoint_[e] =
                        addPoint(edgeCentre(static_cast<label>(e)), m_.pointZone[static_cast<std::size_t>(ed[0])]);
                    break;
                }
                if (d1 != dualCell(ec[i], ed[1])) {
                    edgeToDualPoint_[e] =
                        addPoint(edgeCentre(static_cast<label>(e)), m_.pointZone[static_cast<std::size_t>(ed[1])]);
                    break;
                }
            }
        }
        for (label p : singlePts) boundaryEdgePoints(p);
        for (label p : multiPts) boundaryEdgePoints(p);

        // Faces around every edge.
        for (std::size_t e = 0; e < m_.edges.size(); ++e) {
            const LList& ef = m_.edgeFaces[e];
            std::vector<char> done(ef.size(), 0);
            for (std::size_t i = 0; i < ef.size(); ++i)
                if (!done[i]) facesAroundEdge(splitFace, static_cast<label>(e), ef[i], done);
        }
        // Faces through internal feature faces.
        for (label f = 0; f < m_.nInternal; ++f) {
            if (faceToDualPoint_[static_cast<std::size_t>(f)] == -1) continue;
            const Face& fc = m_.faces[static_cast<std::size_t>(f)];
            const LList& fe = m_.faceEdges[static_cast<std::size_t>(f)];
            const label n = static_cast<label>(fc.size());
            label fp = 0;
            do {
                bool found = false;
                do {
                    if (edgeToDualPoint_[static_cast<std::size_t>(fe[static_cast<std::size_t>(fp)])] != -1 &&
                        !sameDualCell(f, fc[static_cast<std::size_t>((fp + 1) % n)])) {
                        found = true;
                        break;
                    }
                    fp = (fp + 1) % n;
                } while (fp != 0);
                if (!found) break;
                faceFromInternalFace(f, fp);
            } while (fp != 0);
        }
        // Boundary faces around each patch point.
        for (std::size_t pi = 0; pi < m_.patches.size(); ++pi) {
            const Patch& pp = m_.patches[pi];
            std::vector<Face> pf;
            for (label f = pp.start; f < pp.start + pp.size; ++f) pf.push_back(m_.faces[static_cast<std::size_t>(f)]);
            const PrimitivePatch patch(pf);
            std::vector<LList> pointFaces(patch.nPoints());
            for (std::size_t f = 0; f < patch.localFaces.size(); ++f)
                for (label v : patch.localFaces[f])
                    pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
            for (std::size_t lp = 0; lp < pointFaces.size(); ++lp) {
                const LList& pFaces = pointFaces[lp];
                std::vector<char> done(pFaces.size(), 0);
                for (std::size_t i = 0; i < pFaces.size(); ++i)
                    if (!done[i])
                        facesAroundBoundaryPoint(static_cast<label>(pi), patch.meshPoints[lp], pFaces,
                                                 pp.start + pFaces[i], done);
            }
        }
    }

private:
    label addPoint(const PPoint& p, label zone = -1) {
        points.push_back(p);
        pointZone.push_back(zone);
        return static_cast<label>(points.size()) - 1;
    }
    label addCell(label zone, label point) {
        cellZone.push_back(zone);
        cellPoint.push_back(point);
        return nCells++;
    }
    // The zone of a face made from original face `master` (-1: none).
    void setFaceZone(label master) {
        if (master < 0) return;
        DualFace& df = faces.back();
        df.master = master;
        df.zone = m_.faceZone[static_cast<std::size_t>(master)];
        df.flip = df.zone != -1 && m_.faceFlip[static_cast<std::size_t>(master)];
    }
    PPoint edgeCentre(label e) const {
        const auto& ed = m_.edges[static_cast<std::size_t>(e)];
        return scale(0.5, add(m_.pts[static_cast<std::size_t>(ed[0])], m_.pts[static_cast<std::size_t>(ed[1])]));
    }
    label dualCell(label c, label p) const {
        const LList& d = pointToDualCells_[static_cast<std::size_t>(p)];
        if (d.size() == 1) return d[0];
        return d[static_cast<std::size_t>(find(m_.pointCells[static_cast<std::size_t>(p)], c))];
    }
    bool sameDualCell(label f, label p) const {
        return dualCell(m_.own[static_cast<std::size_t>(f)], p) == dualCell(m_.nei[static_cast<std::size_t>(f)], p);
    }
    void boundaryEdgePoints(label p) {
        for (label e : m_.pointEdges[static_cast<std::size_t>(p)])
            if (edgeToDualPoint_[static_cast<std::size_t>(e)] == -1 && isBoundaryEdge_[static_cast<std::size_t>(e)])
                edgeToDualPoint_[static_cast<std::size_t>(e)] = addPoint(edgeCentre(e));
    }
    void addInternalFace(bool edgeOrder, label d0, label d1, const LList& verts) {
        Face f(verts);
        if (edgeOrder != (d0 < d1)) std::reverse(f.begin(), f.end());
        faces.push_back({f, std::min(d0, d1), std::max(d0, d1), -1});
    }
    void addBoundaryFace(label cell, label patch, const LList& verts) { faces.push_back({verts, cell, -1, patch}); }

    void facesAroundEdge(bool splitFace, label e, label startFace, std::vector<char>& done) {
        const auto& ed = m_.edges[static_cast<std::size_t>(e)];
        const LList& ef = m_.edgeFaces[static_cast<std::size_t>(e)];
        const bool bEdge = isBoundaryEdge_[static_cast<std::size_t>(e)] != 0;
        Circulator ie{
            &m_,  startFace, Circulator::minIndex(m_.faces[static_cast<std::size_t>(startFace)], ed[0], ed[1]),
            true, bEdge,     startFace};
        ie.setCanonical();
        const bool edgeOrder = ie.sameOrder(ed[0], ed[1]);
        const label startLabel = ie.face;
        const label eDual = edgeToDualPoint_[static_cast<std::size_t>(e)];
        LList verts;
        if (eDual != -1) verts.push_back(eDual);
        if (faceToDualPoint_[static_cast<std::size_t>(ie.face)] != -1) {
            done[static_cast<std::size_t>(find(ef, ie.face))] = 1;
            verts.push_back(faceToDualPoint_[static_cast<std::size_t>(ie.face)]);
        }
        if (cellToDualPoint_[static_cast<std::size_t>(ie.cell())] != -1)
            verts.push_back(cellToDualPoint_[static_cast<std::size_t>(ie.cell())]);
        label cur0 = dualCell(ie.cell(), ed[0]), cur1 = dualCell(ie.cell(), ed[1]);
        ie.next();
        while (true) {
            const label f = ie.face;
            done[static_cast<std::size_t>(find(ef, f))] = 1;
            if (faceToDualPoint_[static_cast<std::size_t>(f)] != -1)
                verts.push_back(faceToDualPoint_[static_cast<std::size_t>(f)]);
            const label c = ie.cell();
            if (c == -1) break;
            const label d0 = dualCell(c, ed[0]), d1 = dualCell(c, ed[1]);
            if (splitFace || d0 != cur0 || d1 != cur1) {
                addInternalFace(edgeOrder, cur0, cur1, verts);
                cur0 = d0;
                cur1 = d1;
                verts.clear();
                if (eDual != -1) verts.push_back(eDual);
                if (faceToDualPoint_[static_cast<std::size_t>(f)] != -1)
                    verts.push_back(faceToDualPoint_[static_cast<std::size_t>(f)]);
            }
            if (cellToDualPoint_[static_cast<std::size_t>(c)] != -1)
                verts.push_back(cellToDualPoint_[static_cast<std::size_t>(c)]);
            ie.next();
            if (ie.atEnd()) {
                if (!bEdge) {
                    const label sd = faceToDualPoint_[static_cast<std::size_t>(startLabel)];
                    if (sd != -1 && find(verts, sd) == -1) verts.push_back(sd);
                }
                break;
            }
        }
        addInternalFace(edgeOrder, cur0, cur1, verts);
    }

    void faceFromInternalFace(label f, label& fp) {
        const Face& fc = m_.faces[static_cast<std::size_t>(f)];
        const LList& fe = m_.faceEdges[static_cast<std::size_t>(f)];
        const label own = m_.own[static_cast<std::size_t>(f)], nei = m_.nei[static_cast<std::size_t>(f)];
        const label n = static_cast<label>(fc.size());
        LList verts{faceToDualPoint_[static_cast<std::size_t>(f)],
                    edgeToDualPoint_[static_cast<std::size_t>(fe[static_cast<std::size_t>(fp)])]};
        fp = (fp + 1) % n;
        const label cur0 = dualCell(own, fc[static_cast<std::size_t>(fp)]),
                    cur1 = dualCell(nei, fc[static_cast<std::size_t>(fp)]);
        for (label i = 0; i < n; ++i) {
            const label pd = pointToDualPoint_[static_cast<std::size_t>(fc[static_cast<std::size_t>(fp)])];
            if (pd != -1) verts.push_back(pd);
            const label e = fe[static_cast<std::size_t>(fp)];
            if (edgeToDualPoint_[static_cast<std::size_t>(e)] != -1)
                verts.push_back(edgeToDualPoint_[static_cast<std::size_t>(e)]);
            const label nfp = (fp + 1) % n;
            const label d0 = dualCell(own, fc[static_cast<std::size_t>(nfp)]),
                        d1 = dualCell(nei, fc[static_cast<std::size_t>(nfp)]);
            if (d0 != cur0 || d1 != cur1) {
                if (edgeToDualPoint_[static_cast<std::size_t>(e)] == -1)
                    throw std::runtime_error("face " + std::to_string(f) +
                                             ": no feature edge between points with different dual cells");
                addInternalFace(true, cur0, cur1, verts);
                setFaceZone(f);
                break;
            }
            fp = nfp;
        }
    }

    void facesAroundBoundaryPoint(label patchi, label p, const LList& pFaces, label startFace,
                                  std::vector<char>& done) {
        const Patch& pp = m_.patches[static_cast<std::size_t>(patchi)];
        auto prevEdge = [&](label f, label& prevFp) {
            const Face& fc = m_.faces[static_cast<std::size_t>(f)];
            const label n = static_cast<label>(fc.size());
            prevFp = (find(fc, p) + n - 1) % n;
            return m_.faceEdges[static_cast<std::size_t>(f)][static_cast<std::size_t>(prevFp)];
        };
        auto nextBoundaryFace = [&](label f, label prevFp) {
            Circulator c{&m_, f, prevFp, true, true, f};
            do c.next();
            while (m_.isInternal(c.face));
            return c.face;
        };
        if (pointToDualPoint_[static_cast<std::size_t>(p)] == -1) {
            label f = startFace;
            LList verts;
            while (true) {
                const label idx = find(pFaces, f - pp.start);
                if (done[static_cast<std::size_t>(idx)]) break;
                done[static_cast<std::size_t>(idx)] = 1;
                verts.push_back(faceToDualPoint_[static_cast<std::size_t>(f)]);
                const label dc = dualCell(m_.own[static_cast<std::size_t>(f)], p);
                label prevFp;
                const label e = prevEdge(f, prevFp);
                if (edgeToDualPoint_[static_cast<std::size_t>(e)] != -1)
                    verts.push_back(edgeToDualPoint_[static_cast<std::size_t>(e)]);
                f = nextBoundaryFace(f, prevFp);
                if (f < pp.start || f >= pp.start + pp.size)
                    throw std::runtime_error("walked off patch " + pp.name + " around point " + std::to_string(p));
                if (dc != dualCell(m_.own[static_cast<std::size_t>(f)], p))
                    throw std::runtime_error("Different dual cells but no feature edge in between point " +
                                             std::to_string(p));
            }
            // The face takes the zone of the face the walk ended on.
            addBoundaryFace(dualCell(m_.own[static_cast<std::size_t>(f)], p), patchi, verts);
            setFaceZone(f);
        } else {
            label f = startFace;
            const label pd = pointToDualPoint_[static_cast<std::size_t>(p)];
            LList verts{pd};
            {
                const Face& fc = m_.faces[static_cast<std::size_t>(f)];
                const label nextE = m_.faceEdges[static_cast<std::size_t>(f)][static_cast<std::size_t>(find(fc, p))];
                if (edgeToDualPoint_[static_cast<std::size_t>(nextE)] != -1)
                    verts.push_back(edgeToDualPoint_[static_cast<std::size_t>(nextE)]);
            }
            do {
                const label idx = find(pFaces, f - pp.start);
                if (done[static_cast<std::size_t>(idx)]) break;
                done[static_cast<std::size_t>(idx)] = 1;
                verts.push_back(faceToDualPoint_[static_cast<std::size_t>(f)]);
                label prevFp;
                const label e = prevEdge(f, prevFp);
                if (edgeToDualPoint_[static_cast<std::size_t>(e)] != -1) {
                    verts.push_back(edgeToDualPoint_[static_cast<std::size_t>(e)]);
                    addBoundaryFace(dualCell(m_.own[static_cast<std::size_t>(f)], p), patchi, verts);
                    setFaceZone(f);
                    verts.clear();
                    verts.push_back(pd);
                    verts.push_back(edgeToDualPoint_[static_cast<std::size_t>(e)]);
                }
                f = nextBoundaryFace(f, prevFp);
            } while (f != startFace && f >= pp.start && f < pp.start + pp.size);
            if (verts.size() > 2) {
                addBoundaryFace(dualCell(m_.own[static_cast<std::size_t>(f)], p), patchi, verts);
                setFaceZone(startFace);
            }
        }
    }

    const Mesh& m_;
    std::vector<LList> pointToDualCells_;
    LList pointToDualPoint_, cellToDualPoint_, faceToDualPoint_, edgeToDualPoint_;
    std::vector<char> isBoundaryEdge_;
};

// polyDualMesh's simpleMarkFeatures.
void markFeatures(const Mesh& m, double featureAngle, bool concaveMultiCells, bool preserveFaceZones,
                  LList& featureFaces, LList& featureEdges, LList& singlePts, LList& multiPts) {
    const double minCos = std::cos(featureAngle * M_PI / 180.0);
    FoamLabelSet edgeSet(128), singleSet(128), multiSet(128);
    // 1. Edges between patches.
    for (const Patch& pp : m.patches) {
        std::vector<Face> pf;
        for (label f = pp.start; f < pp.start + pp.size; ++f) pf.push_back(m.faces[static_cast<std::size_t>(f)]);
        const PrimitivePatch patch(pf);
        for (std::size_t e = static_cast<std::size_t>(patch.nInternalEdges); e < patch.edges.size(); ++e) {
            const label me = m.findEdge(patch.meshPoints[static_cast<std::size_t>(patch.edges[e][0])],
                                        patch.meshPoints[static_cast<std::size_t>(patch.edges[e][1])]);
            edgeSet.insert(me);
            singleSet.insert(m.edges[static_cast<std::size_t>(me)][0]);
            singleSet.insert(m.edges[static_cast<std::size_t>(me)][1]);
        }
    }
    // 2. Geometric features of the whole boundary.
    std::vector<Face> bf(m.faces.begin() + m.nInternal, m.faces.end());
    const PrimitivePatch all(bf);
    const std::size_t nLP = all.nPoints();
    {
        // checkPointManifold: points whose faces are not all connected
        // through edges using the point.
        std::vector<LList> pointFaces(nLP);
        for (std::size_t f = 0; f < all.localFaces.size(); ++f)
            for (label v : all.localFaces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
        for (std::size_t p = 0; p < nLP; ++p) {
            const LList& pFaces = pointFaces[p];
            std::vector<char> had(pFaces.size(), 0);
            const label startEdge = all.pointEdges[p][0];
            // Recursive walk (visitPointRegion), as an explicit stack in the
            // same visiting order.
            std::function<void(label, label)> visit = [&](label face, label fromEdge) {
                const label idx = find(pFaces, face);
                if (had[static_cast<std::size_t>(idx)]) return;
                had[static_cast<std::size_t>(idx)] = 1;
                label nextEdge = -1;
                for (label e : all.faceEdges[static_cast<std::size_t>(face)]) {
                    const auto& ed = all.edges[static_cast<std::size_t>(e)];
                    if (e != fromEdge && (ed[0] == static_cast<label>(p) || ed[1] == static_cast<label>(p))) {
                        nextEdge = e;
                        break;
                    }
                }
                if (nextEdge == -1) throw std::runtime_error("boundary point walk: no next edge");
                for (label ff : all.edgeFaces[static_cast<std::size_t>(nextEdge)])
                    if (ff != face) visit(ff, nextEdge);
            };
            for (label f : all.edgeFaces[static_cast<std::size_t>(startEdge)]) visit(f, startEdge);
            if (std::find(had.begin(), had.end(), 0) != had.end()) singleSet.insert(all.meshPoints[p]);
        }
    }
    for (std::size_t e = 0; e < all.edges.size(); ++e)
        if (all.edgeFaces[e].size() > 2) {
            singleSet.insert(all.meshPoints[static_cast<std::size_t>(all.edges[e][0])]);
            singleSet.insert(all.meshPoints[static_cast<std::size_t>(all.edges[e][1])]);
        }
    std::vector<PPoint> normals(bf.size());
    for (std::size_t f = 0; f < bf.size(); ++f) normals[f] = faceUnitNormal(bf[f], m.pts);
    for (std::size_t e = 0; e < all.edges.size(); ++e) {
        const LList& ef = all.edgeFaces[e];
        if (ef.size() != 2) continue;
        const PPoint& n0 = normals[static_cast<std::size_t>(ef[0])];
        const PPoint& n1 = normals[static_cast<std::size_t>(ef[1])];
        if (!(dot(n0, n1) < minCos)) continue;
        const label v0 = all.meshPoints[static_cast<std::size_t>(all.edges[e][0])];
        const label v1 = all.meshPoints[static_cast<std::size_t>(all.edges[e][1])];
        edgeSet.insert(m.findEdge(v0, v1));
        const PPoint c1c0 = sub(faceCentreOf(bf[static_cast<std::size_t>(ef[1])], m.pts),
                                faceCentreOf(bf[static_cast<std::size_t>(ef[0])], m.pts));
        if (concaveMultiCells && dot(c1c0, n0) > 1e-15) {
            const PPoint& p0 = m.pts[static_cast<std::size_t>(v0)];
            const PPoint& p1 = m.pts[static_cast<std::size_t>(v1)];
            std::cout << "Detected concave feature edge:" << e << " cos:" << dot(c1c0, n0) << " coords:(" << p0[0]
                      << ' ' << p0[1] << ' ' << p0[2] << ")(" << p1[0] << ' ' << p1[1] << ' ' << p1[2] << ")\n";
            singleSet.erase(v0);
            multiSet.insert(v0);
            singleSet.erase(v1);
            multiSet.insert(v1);
        } else {
            if (!multiSet.found(v0)) singleSet.insert(v0);
            if (!multiSet.found(v1)) singleSet.insert(v1);
        }
    }
    // 3. Every boundary face.
    FoamLabelSet faceSet(m.nFaces() - m.nInternal);
    for (label f = m.nInternal; f < m.nFaces(); ++f) faceSet.insert(f);
    // 4. Face zones: their faces, edges and points become features, the
    // points multi-cell ones (a cell on each side).
    if (!preserveFaceZones) {
        if (!m.faceZones.empty())
            std::cout << "--> FOAM Warning : \n"
                         "    From function void simpleMarkFeatures(const Foam::polyMesh&, const Foam::bitSet&, "
                         "Foam::scalar, bool, bool, Foam::labelList&, Foam::labelList&, Foam::labelList&, "
                         "Foam::labelList&)\n"
                         "    in file polyDualMeshApp.C at line 257\n"
                      << "    Detected " << m.faceZones.size() << " faceZones. These will not be preserved.\n";
    } else {
        if (!m.faceZones.empty())
            std::cout << "Detected " << m.faceZones.size()
                      << " faceZones. Preserving these by marking their points, edges and faces as features.\n";
        for (const io::Zone& z : m.faceZones) {
            std::cout << "Inserting all faces in faceZone " << z.name << " as features.\n";
            for (label f : z.labels) {
                const Face& fc = m.faces[static_cast<std::size_t>(f)];
                const LList& fe = m.faceEdges[static_cast<std::size_t>(f)];
                faceSet.insert(f);
                for (std::size_t fp = 0; fp < fc.size(); ++fp) {
                    singleSet.erase(fc[fp]);
                    multiSet.insert(fc[fp]);
                    edgeSet.insert(fe[fp]);
                }
            }
        }
    }
    featureFaces = faceSet.toc();
    featureEdges = edgeSet.toc();
    singlePts = singleSet.toc();
    multiPts = multiSet.toc();
}

// Maps a patch field's per-face entries (value and the type's list entries)
// to new faces: new face j takes old face src[j]. Uniform entries stay.
// `read`: the entry as read (exact values).
void mapPatchEntries(io::PatchFieldData& pd, const io::Dictionary& read, const LList& src, int nc, label oldSize,
                     const char* ltype, const io::WriteOptions& wo, const std::string& where) {
    std::vector<std::string> keys;
    for (const ListEntry& le : listEntries(pd.dict, kTool)) keys.push_back(le.key);
    if (pd.dict.found("value")) keys.insert(keys.begin(), "value");
    for (const std::string& key : keys) {
        const io::Entry* e = pd.dict.findEntry(key, false, false);
        if (!e || e->isDict()) continue;
        const io::TokenList& t = e->stream();
        if (t.empty() || t[0].isWord("uniform")) continue;
        if (!t[0].isWord("nonuniform"))
            io::refuse(kTool, where + ": entry " + key + " is not a uniform/nonuniform list");
        const std::size_t n = static_cast<std::size_t>(oldSize) * static_cast<std::size_t>(nc);
        std::vector<double> full;
        if (key == "value" && pd.value.size() == n)
            full = pd.value;
        else
            full = io::readPatchEntry(read.found(key) ? read : pd.dict, key, nc, static_cast<std::size_t>(oldSize));
        if (full.size() != n) io::refuse(kTool, where + ": entry " + key + " has the wrong size");
        std::vector<double> v;
        for (label k : src)
            // fvPatchMapper interpolates (sum from zero, weight 1): -0 becomes 0.
            for (int c = 0; c < nc; ++c) v.push_back(0.0 + 1.0 * full.at(static_cast<std::size_t>(k * nc + c)));
        // Dictionary text is ASCII (exact digits); the field writer writes it
        // in the case's format.
        io::WriteOptions to = wo;
        if (to.binary) {
            to.binary = false;
            to.precision = 0;
        }
        pd.dict.setText(
            key, v.empty() ? std::string(wo.binary ? "nonuniform 0" : "nonuniform 0()") : entryText(v, nc, ltype, to));
        if (key == "value") {
            pd.value = v;
            pd.valueUniform = allSame(v, nc) && !v.empty();
            if (pd.valueUniform) pd.value.resize(static_cast<std::size_t>(nc));
            if (v.empty() && wo.binary) pd.valueInPlace = true;
        }
    }
}

void writeObjPoint(std::ostream& os, const PPoint& p) { os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n'; }

}  // namespace

int runPolyDualMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool noOverwrite = false;
    bool overwrite = false, splitAllFaces = false, concaveMultiCells = false, doNotPreserveFaceZones = false;
    std::vector<std::string> positional;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case") {
                if (i + 1 >= argv.size()) throw std::runtime_error("-case needs a value");
                caseDir = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-splitAllFaces") {
                splitAllFaces = true;
            } else if (s == "-concaveMultiCells") {
                concaveMultiCells = true;
            } else if (s == "-doNotPreserveFaceZones") {
                doNotPreserveFaceZones = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela polyDualMesh [-case <dir>] [-overwrite] [-noOverwrite] [-splitAllFaces] "
                             "[-concaveMultiCells] [-doNotPreserveFaceZones] <featureAngle>\n"
                             "Creates the dual of a polyMesh, adhering to all the feature and patch edges, as "
                             "OpenFOAM's polyDualMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-' &&
                       !(s.size() > 1 && (std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.'))) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                positional.push_back(s);
            }
        }
        if (positional.size() != 1)
            throw std::runtime_error("expected one argument: <featureAngle> (vela polyDualMesh -help)");
        const double featureAngle = std::stod(positional[0]);
        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        const std::string meshDir = io::polyMeshDir(caseDir, "");
        io::MeshExtras extras;
        const PolyMesh pm = io::readPolyMesh(meshDir, &extras, false);
        for (const Patch& pp : pm.patches)
            if (isCoupledPatchType(pp.type)) io::refuse(kTool, "coupled patch " + pp.name + " (" + pp.type + ")");
        // Volume fields of the start time (ReadFields: by type, then name).
        const std::string startName = io::timeName(control.startTime, control);
        std::vector<std::pair<std::string, std::string>> fieldFiles;
        {
            const fs::path t = root / startName;
            std::error_code ec;
            if (fs::is_directory(t, ec)) {
                const auto files = fieldsIn(t);
                for (const auto& [name, cls] : files)
                    if (kindOf(cls) != FieldKind::vol && kindOf(cls) != FieldKind::other)
                        io::refuse(kTool, (t / name).string() + ": " + cls + " (only volume fields yet)");
                for (const char* type : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"})
                    for (const auto& [name, cls] : files)
                        if (cls == std::string("vol") + type + "Field") fieldFiles.emplace_back(name, cls);
            }
        }

        Mesh m;
        m.pts = readMeshPointsDouble(meshDir);
        m.nCells = pm.nCells;
        m.nInternal = pm.nInternalFaces();
        m.patches = pm.patches;
        for (label f = 0; f < pm.nFaces(); ++f) {
            const label* v = pm.face(f);
            m.faces.emplace_back(v, v + pm.faceSize(f));
            m.own.push_back(pm.owner[static_cast<std::size_t>(f)]);
            if (f < m.nInternal) m.nei.push_back(pm.neighbour[static_cast<std::size_t>(f)]);
        }
        m.build();
        m.setZones(extras);

        std::cout << "Create time\n\nCreate mesh for time = " << startName << "\n\n";
        std::cout.precision(control.writePrecision);
        std::cout << "Feature:" << featureAngle << "\nminCos :" << std::cos(featureAngle * M_PI / 180.0) << "\n\n";
        if (splitAllFaces) std::cout << "Splitting all internal faces to create multiple faces between two cells.\n\n";
        if (concaveMultiCells) std::cout << "Generating multiple cells for points on concave feature edges.\n\n";

        LList featureFaces, featureEdges, singlePts, multiPts;
        markFeatures(m, featureAngle, concaveMultiCells, !doNotPreserveFaceZones, featureFaces, featureEdges, singlePts,
                     multiPts);
        if (splitAllFaces) {
            featureEdges.resize(m.edges.size());
            for (std::size_t e = 0; e < featureEdges.size(); ++e) featureEdges[e] = static_cast<label>(e);
            featureFaces.resize(static_cast<std::size_t>(m.nFaces()));
            for (label f = 0; f < m.nFaces(); ++f) featureFaces[static_cast<std::size_t>(f)] = f;
        }
        // The .obj dumps polyDualMesh writes for debugging.
        {
            std::ofstream os((root / "featureFaces.obj").string());
            os.precision(control.writePrecision);
            for (label f : featureFaces) writeObjPoint(os, m.faceCentres[static_cast<std::size_t>(f)]);
            std::cout << "Dumping centres of featureFaces to obj file \"featureFaces.obj\"\n";
        }
        {
            std::ofstream os((root / "featureEdges.obj").string());
            os.precision(control.writePrecision);
            label v = 0;
            for (label e : featureEdges) {
                writeObjPoint(os, m.pts[static_cast<std::size_t>(m.edges[static_cast<std::size_t>(e)][0])]);
                writeObjPoint(os, m.pts[static_cast<std::size_t>(m.edges[static_cast<std::size_t>(e)][1])]);
                v += 2;
                os << "l " << v - 1 << ' ' << v << '\n';
            }
            std::cout << "Dumping featureEdges to obj file \"featureEdges.obj\"\n";
        }
        {
            std::ofstream os((root / "singleCellFeaturePoints.obj").string());
            os.precision(control.writePrecision);
            for (label p : singlePts) writeObjPoint(os, m.pts[static_cast<std::size_t>(p)]);
            std::cout
                << "Dumping featurePoints that become a single cell to obj file \"singleCellFeaturePoints.obj\"\n";
        }
        {
            std::ofstream os((root / "multiCellFeaturePoints.obj").string());
            os.precision(control.writePrecision);
            for (label p : multiPts) writeObjPoint(os, m.pts[static_cast<std::size_t>(p)]);
            std::cout
                << "Dumping featurePoints that become multiple cells to obj file \"multiCellFeaturePoints.obj\"\n";
        }

        std::vector<io::FieldData> fields;
        {
            std::vector<label> sizes;
            for (const Patch& pp : pm.patches) sizes.push_back(pp.size);
            for (std::size_t i = 0; i < fieldFiles.size(); ++i) {
                const auto& [name, cls] = fieldFiles[i];
                if (i == 0 || fieldFiles[i - 1].second != cls) std::cout << "Reading " << cls << ":";
                std::cout << ' ' << name;
                if (i + 1 == fieldFiles.size() || fieldFiles[i + 1].second != cls) std::cout << '\n';
                fields.push_back(io::readField((root / startName / name).string(), &extras.patches, &sizes, m.nCells));
            }
        }

        Dualiser d(m);
        d.run(splitAllFaces, featureFaces, featureEdges, singlePts, multiPts);

        // polyTopoChange::changeMesh: internal faces upper-triangular (per
        // cell, its faces in order of their neighbour cell, the cell's faces
        // being those it owns then those it neighbours, each in the order
        // made), then per patch in the order made.
        const std::size_t nF = d.faces.size();
        std::vector<LList> cellFaces(static_cast<std::size_t>(d.nCells));
        for (std::size_t f = 0; f < nF; ++f)
            cellFaces[static_cast<std::size_t>(d.faces[f].own)].push_back(static_cast<label>(f));
        for (std::size_t f = 0; f < nF; ++f)
            if (d.faces[f].nei >= 0)
                cellFaces[static_cast<std::size_t>(d.faces[f].nei)].push_back(static_cast<label>(f));
        LList newOrder;
        newOrder.reserve(nF);
        for (label c = 0; c < d.nCells; ++c) {
            const LList& cf = cellFaces[static_cast<std::size_t>(c)];
            std::vector<std::pair<label, std::size_t>> nb;
            for (std::size_t i = 0; i < cf.size(); ++i) {
                const DualFace& df = d.faces[static_cast<std::size_t>(cf[i])];
                label other = -1;
                if (df.nei != -1) {
                    other = df.nei == c ? df.own : df.nei;
                    if (!(c < other)) other = -1;
                }
                nb.push_back({other, i});
            }
            std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            for (const auto& [o, i] : nb)
                if (o != -1) newOrder.push_back(cf[i]);
        }
        const label nInternalNew = static_cast<label>(newOrder.size());
        std::vector<Patch> outPatches = m.patches;
        for (std::size_t p = 0; p < outPatches.size(); ++p) {
            outPatches[p].start = static_cast<label>(newOrder.size());
            for (std::size_t f = 0; f < nF; ++f)
                if (d.faces[f].patch == static_cast<label>(p)) newOrder.push_back(static_cast<label>(f));
            outPatches[p].size = static_cast<label>(newOrder.size()) - outPatches[p].start;
        }
        if (newOrder.size() != nF) throw std::runtime_error("dual mesh: faces without a patch");

        PolyMesh out;
        out.nCells = d.nCells;
        out.points.reserve(d.points.size());
        for (const PPoint& q : d.points)
            out.points.push_back(Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
        out.faceOffsets.push_back(0);
        for (label f : newOrder) {
            const DualFace& df = d.faces[static_cast<std::size_t>(f)];
            for (label v : df.v) out.faceVertices.push_back(v);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(df.own);
            if (out.owner.size() <= static_cast<std::size_t>(nInternalNew)) out.neighbour.push_back(df.nei);
        }
        out.patches = outPatches;

        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // polyDualMesh writes points at writePrecision
        std::string location;
        fs::path outDir;
        if (overwrite) {
            outDir = meshDir;
            location = "constant/polyMesh";
        } else {
            const std::string tname = io::timeName(control.startTime + control.deltaT, control);
            outDir = root / tname / "polyMesh";
            location = tname + "/polyMesh";
        }
        std::cout << "Writing dual mesh to "
                  << (overwrite ? io::timeName(control.startTime, control)
                                : io::timeName(control.startTime + control.deltaT, control))
                  << "\n";
        fs::create_directories(outDir);
        io::MeshExtras ox;
        // Written as OpenFOAM's patch classes write themselves (a wall
        // patch gains inGroups (wall), ...).
        for (const io::PatchInfo& pi : extras.patches) ox.patches.push_back(patchEntry(pi.name, pi.dict, kTool));
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        // polyTopoChange::resetZones: each zone's new members in ascending
        // order (faces with their flipMap entries).
        std::vector<io::Zone> cz = extras.cellZones, fz = extras.faceZones, pz = extras.pointZones;
        for (auto* zs : {&cz, &fz, &pz})
            for (io::Zone& z : *zs) {
                z.labels.clear();
                z.flipMap.clear();
            }
        for (label c = 0; c < d.nCells; ++c)
            if (const label z = d.cellZone[static_cast<std::size_t>(c)]; z >= 0)
                cz[static_cast<std::size_t>(z)].labels.push_back(c);
        for (std::size_t p = 0; p < d.points.size(); ++p)
            if (const label z = d.pointZone[p]; z >= 0)
                pz[static_cast<std::size_t>(z)].labels.push_back(static_cast<label>(p));
        for (std::size_t nf = 0; nf < newOrder.size(); ++nf) {
            const DualFace& df = d.faces[static_cast<std::size_t>(newOrder[nf])];
            if (df.zone < 0) continue;
            fz[static_cast<std::size_t>(df.zone)].labels.push_back(static_cast<label>(nf));
            fz[static_cast<std::size_t>(df.zone)].flipMap.push_back(df.flip);
        }
        io::writeZones(cz, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones(fz, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones(pz, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);

        // Fields, mapped as fvMesh::updateMesh does: a dual cell takes the
        // average of the cells around its point (weights 1/n, summed in
        // pointCells order), a patch face the value of the face it was made
        // from.
        if (!fields.empty()) {
            const std::string tname = overwrite ? startName : io::timeName(control.startTime + control.deltaT, control);
            const fs::path fdir = root / tname;
            fs::create_directories(fdir);
            for (io::FieldData& f : fields) {
                const int nc = f.nComponents;
                const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                const std::vector<double> oldCells = f.internalValues(static_cast<std::size_t>(m.nCells));
                std::vector<double> cells(static_cast<std::size_t>(d.nCells) * static_cast<std::size_t>(nc), 0.0);
                for (label c = 0; c < d.nCells; ++c) {
                    const LList& pc = m.pointCells[static_cast<std::size_t>(d.cellPoint[static_cast<std::size_t>(c)])];
                    const double w = 1.0 / static_cast<double>(pc.size());
                    for (int k = 0; k < nc; ++k) {
                        double acc = 0.0;
                        for (label oc : pc) acc += w * oldCells[static_cast<std::size_t>(oc * nc + k)];
                        cells[static_cast<std::size_t>(c * nc + k)] = acc;
                    }
                }
                io::FieldData o = f;
                o.internalUniform = allSame(cells, nc);
                o.internal = o.internalUniform ? std::vector<double>(cells.begin(), cells.begin() + nc) : cells;
                const std::string path = (root / startName / f.name).string();
                for (std::size_t p = 0; p < m.patches.size(); ++p) {
                    const Patch& op = m.patches[p];
                    io::PatchFieldData& pd = o.patches[p];
                    // As OpenFOAM reads it on the original faces.
                    std::vector<double> pi;
                    for (label i = 0; i < op.size; ++i) {
                        const label c = m.own[static_cast<std::size_t>(op.start + i)];
                        for (int k = 0; k < nc; ++k) pi.push_back(oldCells[static_cast<std::size_t>(c * nc + k)]);
                    }
                    writtenForm(pd, pi, nc, op.size, true, wo, path + ": patch " + op.name, kTool, f.name);
                    spaceIfGeneric(pd, f.className, {}, wo);
                    // Then mapped face by face.
                    LList src;
                    for (label i = 0; i < outPatches[p].size; ++i) {
                        const DualFace& df = d.faces[static_cast<std::size_t>(
                            newOrder[static_cast<std::size_t>(outPatches[p].start + i)])];
                        src.push_back(df.master - op.start);
                    }
                    mapPatchEntries(pd, f.patches[p].dict, src, nc, op.size, ltype, wo, path + ": patch " + op.name);
                }
                io::writeField((fdir / f.name).string(), o, tname, wo);
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela polyDualMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
