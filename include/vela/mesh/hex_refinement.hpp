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

#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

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
    std::vector<std::vector<label>> faceSources;
    // Old -> new cell (the cell that keeps an old cell's index; -1 removed).
    std::vector<label> reverseCellMap;
    // New cells of a refinement: the parent's index survives for one child;
    // `addedCell[c]` marks the other 7 (OpenFOAM's reverseCellMap test).
    std::vector<char> addedCell;
};

class HexRefinement {
public:
    // Starts from a mesh of hexahedra, all at level 0. Throws
    // std::runtime_error if a cell is not a hexahedron.
    explicit HexRefinement(const PolyMesh& mesh);

    const PolyMesh& mesh() const { return mesh_; }
    const std::vector<label>& cellLevel() const { return cellLevel_; }
    const std::vector<label>& pointLevel() const { return pointLevel_; }
    // The shortest edge of the starting (level-0) cells.
    scalar level0Edge() const { return level0Edge_; }

    // hexRef8::consistentRefinement with maxSet: adds cells to `refine`
    // (one flag per cell) until no face separates cells whose levels after
    // refinement differ by more than one.
    void consistentRefinement(std::vector<char>& refine) const;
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

    // The split tree in OpenFOAM's refinementHistory form: per split entry
    // its parent entry (-1: a level-0 cell) and its 8 children (none for a
    // leaf); per cell its entry (-1: an unrefined level-0 cell).
    void refinementHistory(std::vector<std::pair<label, std::vector<label>>>& splitCells,
                           std::vector<label>& visibleCells) const;

    // Points of each cell (the face points, sorted) and cells of each point.
    std::vector<std::vector<label>> cellPoints() const;
    std::vector<std::vector<label>> pointCells() const;

private:
    using Key = std::array<label, 4>;  // sorted corner labels of a hex face
    struct KeyHash {
        std::size_t operator()(const Key& k) const;
    };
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
    // The point between corners a and b at the given lattice position.
    void appendEdge(label a, label b, std::vector<label>& out) const;
    // Rebuilds mesh_ (and the face lookups) from the leaves; returns per
    // new face its key.
    std::vector<Key> buildMesh();
    // Removes unused points and renumbers everything.
    void compactPoints();
    // Renumbers the points (newIndex[old], -1: removed) in every lookup.
    void remapPoints(const std::vector<label>& newIndex, std::vector<Vec3> points, std::vector<label> levels);

    PolyMesh mesh_;
    std::vector<std::array<label, 8>> anchors_;  // per cell
    std::vector<label> cellLevel_;
    std::vector<label> pointLevel_;
    std::vector<label> cellSplit_;  // per cell: its split entry (leaf node)
    std::vector<Split> splits_;
    std::vector<label> freeSplits_;
    std::unordered_map<std::uint64_t, label> edgeMid_;
    std::unordered_map<Key, label, KeyHash> faceMid_;
    std::unordered_map<Key, Key, KeyHash> faceParent_;                   // sub-face -> split face
    std::unordered_map<Key, std::array<Key, 4>, KeyHash> faceChildren_;  // split face -> sub-faces
    std::unordered_map<Key, label, KeyHash> boundaryPatch_;              // boundary hex faces
    std::unordered_map<Key, label, KeyHash> meshFace_;                   // current mesh face of a key
    std::vector<std::string> patchNames_;
    scalar level0Edge_ = 0;
};

}  // namespace vela
