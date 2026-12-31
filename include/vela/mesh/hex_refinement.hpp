// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Octree refinement of hexahedral meshes (OpenFOAM's hexRef8, as used by
// dynamicRefineFvMesh): a refined cell is split into 8 children at its
// edge midpoints, face centres and cell centre; neighbouring cells keep
// their shape and get the new points as hanging nodes on their faces.
// Unrefinement merges the 8 children of a split cell back.
//
// The mesh is held as leaf hexahedra: every cell has 8 anchor points
// (ordered by the binary index i + 2j + 4k of a right-handed hex) and a
// level. The polyMesh is regenerated from the leaves after every change,
// with each face's corner points plus the hanging points on its edges.
// A face is identified by the (sorted) point labels of its 4 corners,
// which also identifies it across changes for field mapping.
//
// Cells that are not hexahedra (prisms, pyramids, tetrahedra: faces of 3
// or 4 corners) are protected, as in dynamicRefineFvMesh: they are never
// refined, and keep their faces, which get the hanging points of refined
// neighbours.

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <unordered_map>
#include <vector>

#include "vela/mesh/flat_key_map.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela {

// How the cells and faces of the changed mesh take the values of the old
// mesh (OpenFOAM's mapPolyMesh as dynamicRefineFvMesh v1912 uses it).
struct HexRefinementMap {
    // New cell -> old cell whose value it copies (a refined parent for its
    // children), or -1 for a merged cell (the mean of cellSources).
    std::vector<label> cellMap;
    std::vector<std::vector<label>> cellSources;  // merged cells: the old cells
    enum class FaceKind : char {
        copy,         // the value of old face faceMap[f] (a split face: of its parent)
        newInternal,  // a new face inside a refined cell (faceSources: new faces)
        merged        // a merged face: the mean of the old faces in faceSources
    };
    std::vector<FaceKind> faceKind;
    std::vector<label> faceMap;
    // Per new face (empty: none): a copy that negates the source's flux
    // (scalar surface fields; layer addition's v1912 mapping).
    std::vector<char> faceFlip;
    std::vector<std::vector<label>> faceSources;
    // Per merged face (empty: none): sources whose flux enters negated (a
    // processor's part of a change, where its faces' orientation differs
    // from the undecomposed mesh's).
    std::vector<std::vector<char>> faceSourceFlip;
    // Old -> new cell (the cell that keeps an old cell's index; -1 removed).
    std::vector<label> reverseCellMap;
    // New cells of a refinement: the parent's index survives for one child;
    // `addedCell[c]` marks the other 7 (OpenFOAM's reverseCellMap test).
    std::vector<char> addedCell;
    // New point -> old point (-1 for a new point).
    std::vector<label> pointMap;
    // A refinement's new points: the old point OpenFOAM's hexRef8 names as
    // their master (whose point-field values they copy): an edge's lower
    // point, a face's first point, the first point of a cell's first face.
    std::vector<label> pointMaster;
    // An unrefinement: the split points removed (old labels).
    std::vector<label> splitPoints;
    // A refinement: the old internal faces OpenFOAM's hexRef8 names as the
    // master of a new face inside a refined cell (sorted).
    std::vector<label> masterFaces;
    // A refinement, per new face: for a new face inside a refined cell, the
    // old face hexRef8 makes it from (its master when that face is
    // internal, as OpenFOAM 13's faceMap has it), else -1.
    std::vector<label> newFaceMaster;
};

class HexRefinement {
public:
    // Starts from a mesh at level 0. Cells that are not hexahedra are
    // protected; throws std::runtime_error if one has a face of more than 4
    // corners, unless `polyFaces` (refineMesh's hexRef8 path, which takes a
    // refined mesh as level 0 everywhere): then protected cells may have
    // faces of any number of points.
    explicit HexRefinement(const PolyMesh& mesh, bool polyFaces = false);
    // Starts from an already refined mesh without a refinement history
    // (snappyHexMesh writes cellLevel and pointLevel, no
    // refinementHistory): as OpenFOAM's hexRef8 then, every cell is a root
    // of the split tree at its own level, so later refinement can be undone
    // but the starting cells are never merged. A cell's anchors are its
    // points of level <= its level; the hanging points on its edges and
    // faces become the engine's edge midpoints and face centres. Throws
    // std::runtime_error for cells dynamicRefineFvMesh would protect (not 8
    // anchors, a face of more than 4 anchors) and for coupled patches.
    HexRefinement(const PolyMesh& mesh, const std::vector<label>& cellLevel, const std::vector<label>& pointLevel);

    const PolyMesh& mesh() const { return mesh_; }
    // A moving mesh: the current positions of mesh().points (the next
    // refinement places its new points from them).
    void setPoints(std::vector<Vec3> points);
    // Moves the mesh out (the engine is unusable afterwards).
    PolyMesh takeMesh() { return std::move(mesh_); }
    // One-shot mode, for a single refinement that maps no fields and is
    // never undone: refine() leaves HexRefinementMap::cellSources and
    // faceSources empty and keeps no split history (splitPoints and
    // unrefinement are unavailable afterwards).
    void setOneShot(bool on) { oneShot_ = on; }
    const std::vector<label>& cellLevel() const { return cellLevel_; }
    const std::vector<label>& pointLevel() const { return pointLevel_; }
    // The shortest edge of the starting (level-0) cells.
    scalar level0Edge() const { return level0Edge_; }
    // OpenFOAM reads it from polyMesh/level0Edge when present.
    void setLevel0Edge(scalar e) { level0Edge_ = e; }
    // Per cell: protected from refinement (not a hexahedron).
    bool isProtected(label cell) const { return frozen_[static_cast<std::size_t>(cell)] >= 0; }
    label nProtected() const { return static_cast<label>(frozenFaces_.size()); }

    // hexRef8::consistentRefinement with maxSet: adds cells to `refine`
    // (one flag per cell) until no face separates cells whose levels after
    // refinement differ by more than one.
    void consistentRefinement(std::vector<char>& refine) const;
    // Strict: a protected cell that would have to be refined (flagged, or
    // needed by the 2:1 rule) throws std::runtime_error instead of being
    // left out (OpenFOAM 13 snappyHexMesh's hexRef8 stops there).
    void setStrictProtected(bool on) { strictProtected_ = on; }
    // snappyHexMesh: OpenFOAM's hexRef8 has no protected cells there and
    // aborts when it has to split a cell without 8 anchors, so
    // consistentRefinement throws std::runtime_error instead of keeping
    // such a cell (and its neighbour) unrefined.
    void setRefuseProtected(bool on) { refuseProtected_ = on; }
    // Refines the given cells (with consistentRefinement already applied).
    // cellCentres/faceCentres: the geometry of the current mesh.
    HexRefinementMap refine(const std::vector<label>& cells, const std::vector<Vec3>& cellCentres,
                            const std::vector<Vec3>& faceCentres);

    // The centre points of split cells whose 8 children are all leaves
    // (hexRef8::getSplitPoints), in increasing point order.
    std::vector<label> splitPoints() const;
    // hexRef8::consistentUnrefinement without maxSet: removes split points
    // from `unrefine` (one flag per point) whose merge would leave a face
    // between cells whose levels differ by more than one.
    void consistentUnrefinement(std::vector<char>& unrefine) const;
    // Merges the children around the given split points.
    HexRefinementMap unrefine(const std::vector<label>& splitPoints);

    // Restarts from `target`, a mesh this engine's starting (level-0) mesh
    // was refined into (OpenFOAM writes it to <time>/polyMesh with its
    // pointLevel): replays the refinement (a cell was split if `target` has
    // a point of the next level at its centre), then takes over target's
    // cell, face and point numbering and its point positions. Throws
    // std::runtime_error if the meshes do not match.
    void restore(const PolyMesh& target, const std::vector<label>& targetPointLevel);
    // The same on a processor mesh of a decomposed run: every level of the
    // replay is refined on all processors together (`any`: whether any
    // processor has cells left), with the other side's splits of the
    // processor faces (`before`) and the owner side's face order (`after`),
    // as RefinementParallel's hooks.
    struct ReplaySync {
        std::function<bool(bool)> any;
        std::function<void(HexRefinement&, const std::vector<char>&, std::vector<Vec3>&)> before;
        std::function<void(HexRefinement&, HexRefinementMap&)> after;
    };
    void restore(const PolyMesh& target, const std::vector<label>& targetPointLevel, const ReplaySync& sync);
    // How far (a fraction of the smallest edge) a replayed point may lie
    // from target's: 0.01; a mover's initial points of points added while
    // it moved come from its weighted motion and are not exactly where the
    // refinement of the initial mesh puts them.
    void setReplayTolerance(scalar f) { replayTolerance_ = f; }
    // Takes over the vertex order (start point) of each face of `m`, the
    // current mesh with its faces rotated, so later refinements keep it.
    // Throws std::runtime_error if `m` has other faces.
    void adoptFaceStarts(const PolyMesh& m);
    // Removes cells (OpenFOAM's removeCells): `m` is the mesh left, as
    // OpenFOAM numbers it, with cellMap/pointMap/faceMap (new -> old) into
    // the current mesh; the faces the removed cells exposed are boundary
    // faces of m. Throws std::runtime_error when the engine cannot hold the
    // result (a kept cell exposed against the finer cells of a removed one).
    void removeCells(const PolyMesh& m, const std::vector<label>& cellMap, const std::vector<label>& pointMap,
                     const std::vector<label>& faceMap);

    // The split tree in OpenFOAM's refinementHistory form: per split entry
    // its parent entry (-1: a level-0 cell) and its 8 children (none for a
    // leaf); per cell its entry (-1: an unrefined level-0 cell).
    // anchorLabelOrder: a split's children in the increasing label order of
    // their anchors (hexRef8's cellAnchorPoints, as OpenFOAM's refineMesh
    // stores them), instead of the engine's i + 2j + 4k order.
    void refinementHistory(std::vector<std::pair<label, std::vector<label>>>& splitCells,
                           std::vector<label>& visibleCells, bool anchorLabelOrder = false) const;

    // Coupled (cyclic) refinement, as hexRef8 does it: the new edge
    // midpoints of a coupled edge pair and the new centres of a coupled
    // face pair are made consistent by the caller (OpenFOAM's
    // syncEdgePositions / syncBoundaryFacePositions with maxEqOp). The
    // edge callback gets the two edges (p q, partner p partner q) and both
    // midpoints; the face callback the two old face labels and both
    // centres. Without callbacks each side keeps its own value.
    using EdgeSync = std::function<void(label, label, label, label, Vec3&, Vec3&)>;
    using FaceSync = std::function<void(label, label, Vec3&, Vec3&)>;
    void setCoupledPositionSync(EdgeSync e, FaceSync f) {
        edgeSync_ = std::move(e);
        faceSync_ = std::move(f);
    }

    // Processor patches (snappyHexMesh -parallel): the other side of a
    // face is on another rank. Before a refine(), the caller names the
    // boundary faces and the edges (point pairs) of the current mesh that
    // the other side splits (hexRef8 syncs them across coupled patches);
    // they are split as well, the faces of unrefined cells emitted in
    // their parts. Used by the next refine() only.
    void setExternalPatches(std::vector<char> isExternal) { externalPatch_ = std::move(isExternal); }
    void setExternalSplits(std::vector<label> faces, std::vector<std::pair<label, label>> edges) {
        extFaces_ = std::move(faces);
        extEdges_ = std::move(edges);
    }
    // Before an unrefine(): the points of processor faces the other side
    // still uses (it keeps those faces split), so that they stay and the
    // merged cells keep those faces in their parts. Used by the next
    // unrefine() only.
    void setExternalKeep(std::vector<label> points) { extKeep_ = std::move(points); }
    // A processor mesh refined as the undecomposed (serial) mesh is: per
    // cell its label in the undecomposed mesh, per boundary face (face -
    // nInternalFaces) the undecomposed label of the cell across a
    // processor face (-1 elsewhere). The next refine() then visits a cell's
    // faces, takes master faces and numbers the face centres in the serial
    // mesh's face order, where a processor face is an internal face (owned
    // by the lower-labelled cell, its points reversed on the other side).
    // Used by the next refine() only.
    void setSerialOrder(std::vector<label> cellLabel, std::vector<label> acrossLabel) {
        serialCell_ = std::move(cellLabel);
        serialAcross_ = std::move(acrossLabel);
    }
    // Takes over the face order of `m`, the current mesh with boundary
    // faces permuted within their patches (oldOfNew: per face of m its
    // face here) and rotated (processorPolyPatch::order on the neighbour
    // side), so later refinements number from it.
    void adoptFaceOrder(const PolyMesh& m, const std::vector<label>& oldOfNew);

    // Cells on the two sides of each coupled (cyclic) face pair of the
    // current mesh.
    void forCoupledCells(const std::function<void(label, label)>& f) const;

    // Points of each cell (the face points, sorted) and cells of each point.
    std::vector<std::vector<label>> cellPoints() const;
    std::vector<std::vector<label>> pointCells() const;

private:
    bool strictProtected_ = false;
    using Key = std::array<label, 4>;  // sorted corner labels of a face (-1 first for a triangle)
    struct KeyHash {
        std::size_t operator()(const Key& k) const;
    };
    struct EdgeHash {
        std::size_t operator()(std::uint64_t k) const;
    };
    template <class V>
    using KeyMap = FlatKeyMap<Key, V, KeyHash>;
    using EdgeMap = FlatKeyMap<std::uint64_t, label, EdgeHash>;
    struct Split {
        label parent = -1;                // -1: a level-0 cell
        std::array<label, 8> anchors{};   // the split cell's anchors
        std::array<label, 8> children{};  // split entries of the children
        bool split = false;               // children exist
        label level = 0;
        label centre = -1;  // the cell-centre point (split)
    };

    static std::uint64_t edgeKey(label a, label b);
    static Key faceKey(const std::array<label, 8>& anchors, int localFace);
    static Key sortedKey(label a, label b, label c, label d);
    // A face of 3 or 4 corners is keyed by its corners; a face of more
    // corners (a protected cell of a mesh with hanging points) by a
    // negative id registered in polyFaces_.
    Key polyKey(const std::vector<label>& corners) const;
    mutable std::map<std::vector<label>, label> polyFaces_;  // sorted corners -> id
    // Corners of a cell's local face, outward (hex: kFaceCorners).
    void faceCorners(label cell, int localFace, std::vector<label>& out) const;
    int nLocalFaces(label cell) const;
    // The point between corners a and b at the given lattice position.
    void appendEdge(label a, label b, std::vector<label>& out) const;
    // Rebuilds mesh_ (and the face lookups) from the leaves; returns per
    // new face its key.
    std::vector<Key> buildMesh();
    // Removes unused points and renumbers everything.
    // Drops unused points; returns old -> new point (-1 removed).
    std::vector<label> compactPoints();
    void markUsedPoints(std::vector<char>& used) const;
    // Renumbers the points (newIndex[old], -1: removed) in every lookup.
    void remapPoints(const std::vector<label>& newIndex, std::vector<Vec3> points, std::vector<label> levels);

    PolyMesh mesh_;
    std::vector<std::array<label, 8>> anchors_;                 // per cell (unused for protected cells)
    std::vector<label> frozen_;                                 // per cell: index in frozenFaces_, -1 for a hex
    std::vector<std::vector<std::vector<label>>> frozenFaces_;  // protected cells: corners of each face, outward
    // The first point OpenFOAM gives a new face inside a refined cell: per
    // face, the cell, its parent edge (two anchors, or an existing middle
    // and -1) and that point (an existing point, or -(old face + 2) for a
    // face middle added now).
    struct InternalFaceStart {
        label cell;
        std::pair<label, label> edge;
        label start, other;  // the face middles: where the face starts, the other one
        label master;        // the old face of the cell that makes it (OpenFOAM's meshFacei)
    };
    std::vector<label> internalFaceMasters(const std::vector<label>& cells,
                                           std::vector<InternalFaceStart>* starts = nullptr) const;

    std::vector<label> serialCell_, serialAcross_;  // setSerialOrder
    // Serial order of face f (setSerialOrder): (owner, neighbour) labels of
    // the undecomposed mesh, a non-processor boundary face after them.
    std::pair<label, label> serialFaceKey(label f) const;
    std::vector<label> cellLevel_;
    std::vector<label> pointLevel_;
    scalar replayTolerance_ = scalar(0.01);
    bool replayRetrying_ = false;   // restore: inside one of its tolerance tries
    std::vector<label> cellSplit_;  // per cell: its split entry (leaf node)
    std::vector<Split> splits_;
    std::vector<label> freeSplits_;
    EdgeMap edgeMid_;
    KeyMap<label> faceMid_;
    KeyMap<Key> faceParent_;                   // sub-face -> split face
    KeyMap<std::array<Key, 4>> faceChildren_;  // split face -> sub-faces
    KeyMap<label> boundaryPatch_;              // boundary hex faces
    // Order of the boundary faces within their patch (OpenFOAM's face
    // labels: a face keeps its place, the parts added by a split follow).
    KeyMap<label> boundaryRank_;
    // The first corner of each face's point list (OpenFOAM keeps a face's
    // start; a part of a split face starts at its corner of the old face).
    KeyMap<label> firstCorner_;
    // merged: faces of an unrefinement (split faces whose parts were faces
    // of the old mesh become faces again).
    void rankBoundaryFaces(const KeyMap<label>& oldFace, label nOldInternal, label nOldFaces, bool merged = true);
    KeyMap<label> meshFace_;  // current mesh face of a key
    // The (cell, local face) users of each face key, kept between
    // buildMesh calls: refine() updates only the refined cells' entries
    // (other cells keep their labels and anchors); anything else that
    // renumbers cells, changes anchors or points clears usersValid_.
    struct FaceUsers {
        std::array<std::pair<label, int>, 2> u{};
        int n = 0;  // n > 2 flags a face shared by more cells; 0 = no users left
        std::size_t size() const { return static_cast<std::size_t>(n); }
        const std::pair<label, int>& operator[](std::size_t i) const { return u[i]; }
        void emplace_back(label c, int lf) {
            if (n < 2) u[static_cast<std::size_t>(n)] = {c, lf};
            ++n;
        }
        void erase(label c, int lf);
    };
    KeyMap<FaceUsers> users_;
    bool usersValid_ = false;
    std::size_t usersEmpty_ = 0;  // entries left with no users
    void addCellUsers(label c);
    std::vector<std::string> patchNames_;
    bool refuseProtected_ = false;
    scalar level0Edge_ = 0;
    bool oneShot_ = false;

    // Translational cyclic patches: face k of the first patch couples to
    // face k of the second. A split coupled face splits its partner too
    // (the partner cell keeps its level and its face is emitted in parts), and 2:1 consistency holds across the
    // coupling.
    EdgeSync edgeSync_;
    FaceSync faceSync_;
    std::vector<char> externalPatch_;
    std::vector<label> extFaces_;
    std::vector<std::pair<label, label>> extEdges_;
    std::vector<label> extKeep_;
    // During unrefine(): the points that stay (a processor face of a merged
    // cell stays split only where its face middle does).
    std::vector<char> unrefineUsed_;
    std::vector<std::pair<label, label>> couples_;
    std::vector<label> couplePartnerPatch_;          // per patch: its partner (-1)
    std::unordered_map<label, label> pointPartner_;  // coupled points, both ways
    bool partnerKey(const Key& k, Key& out) const;
    void linkPoints(label a, label b);
};

}  // namespace vela
