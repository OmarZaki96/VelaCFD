// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The octree of cubes behind `vela polyHexcoreMesh` (docs/meshing.md): a
// box cut into level-0 cubes, refined by splitting cubes into 8, with at
// most one level between face neighbours. Cells are leaf cubes addressed by
// (level, i, j, k); points live on an integer lattice (kMaxLevel levels
// below level 0), so a point is shared by every cube touching it without
// any geometric merging.
//
// toPolyMesh writes the kept leaves as a conformal polyMesh: a face between
// a cube and a coarser neighbour is the finer cube's face, and every face
// lists the points of finer cubes on its edges (hanging points), so each
// face is shared by exactly two cells.
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::mesher {

using Lattice = std::array<std::int64_t, 3>;

class Octree {
public:
    static constexpr int kMaxLevel = 12;

    struct Leaf {
        int level;
        std::array<std::int64_t, 3> ijk;  // index at its level
    };

    // n0 level-0 cubes of edge h0 from `origin`; each n0 component at most
    // 2^(20 - kMaxLevel).
    Octree(const std::array<double, 3>& origin, double h0, const std::array<int, 3>& n0);

    const std::vector<Leaf>& leaves() const { return leaves_; }
    std::size_t size() const { return leaves_.size(); }
    double cellSize(int level) const { return h0_ / static_cast<double>(1 << level); }
    std::array<double, 3> lower(std::size_t leaf) const;
    std::array<double, 3> upper(std::size_t leaf) const;
    std::array<double, 3> centre(std::size_t leaf) const;
    std::array<double, 3> point(const Lattice& p) const;

    // The leaf holding the point (the lowest-index leaf when it is on a
    // shared face), -1 outside the box.
    long findLeaf(const std::array<double, 3>& x) const;

    // Face neighbours in direction d (0..5: -x +x -y +y -z +z): the same or
    // coarser leaf, or the finer leaves touching that face; empty on the
    // box boundary.
    void neighbours(std::size_t leaf, int d, std::vector<std::size_t>& out) const;

    // Splits the flagged leaves (flags per leaf) after adding the leaves
    // needed for at most one level between face neighbours, plus `buffer`
    // layers of face neighbours around each split leaf at its level.
    // Children replace their parent in place (first child) and at the end.
    // Returns the number of leaves split.
    std::size_t refine(std::vector<char> flags, int buffer = 0);

    // The corner lattice points of all leaves, needed by facePieces and
    // toPolyMesh (call again after refining).
    void indexCorners();

    // A face piece of a leaf: the part of one of its faces shared with one
    // neighbour leaf (nbr, boxFace -1) or on the box (nbr -1, boxFace 0..5),
    // as lattice points outward from the leaf, hanging points included.
    // A piece is shared by its two leaves, listed reversed by the other.
    struct Piece {
        long nbr;
        int boxFace;
        int dir;
        std::vector<Lattice> v;
    };
    void facePieces(std::size_t leaf, std::vector<Piece>& out) const;

    // Patch of a boundary face: `boxFace` 0..5 for a face on the box, or -1
    // for a face exposed by a removed neighbour (then `cell` and `nbr` give
    // the kept leaf and the removed one).
    using PatchOf = std::function<label(std::size_t cell, int dir, int boxFace, long nbr)>;

    // The kept leaves (keep[leaf] != 0) as a polyMesh with `patchNames`
    // patches (faces sorted upper-triangular, then by patch). `cellOfLeaf`
    // receives each leaf's cell (-1: removed).
    PolyMesh toPolyMesh(const std::vector<char>& keep, const std::vector<std::string>& patchNames,
                        const PatchOf& patchOf, std::vector<long>* cellOfLeaf = nullptr) const;

private:
    std::uint64_t key(int level, const std::array<std::int64_t, 3>& ijk) const;
    long find(int level, const std::array<std::int64_t, 3>& ijk) const;
    // The leaf at `level` or coarser holding the cube (level, ijk); -1 if
    // the cube is outside the box or split finer.
    long findAtOrAbove(int level, std::array<std::int64_t, 3> ijk) const;

    std::array<double, 3> origin_;
    double h0_;
    std::array<int, 3> n0_;
    std::vector<Leaf> leaves_;
    // Open-addressing table from a packed key to a leaf (linear probing,
    // deletion by backward shift): the octree's lookups dominate the
    // mesher's serial stages, and a node-based map spends them on cache
    // misses.
    class FlatIndex {
    public:
        static constexpr std::uint64_t kEmpty = ~std::uint64_t{0};
        void clear();
        void reserve(std::size_t n);
        bool empty() const { return size_ == 0; }
        long find(std::uint64_t key) const;
        void set(std::uint64_t key, std::size_t value);
        void erase(std::uint64_t key);

    private:
        std::size_t slot(std::uint64_t key) const;
        void grow();
        std::vector<std::uint64_t> keys_;
        std::vector<std::size_t> values_;
        std::size_t size_ = 0;
        std::size_t mask_ = 0;
    };
    FlatIndex index_;
    struct LatticeHash {
        std::size_t operator()(const Lattice& p) const;
    };
    // Corner lattice points, packed 21 bits a direction (coordinates are at
    // most 2^20).
    static std::uint64_t packLattice(const Lattice& p) {
        return (static_cast<std::uint64_t>(p[0]) << 42) | (static_cast<std::uint64_t>(p[1]) << 21) |
               static_cast<std::uint64_t>(p[2]);
    }
    FlatIndex corners_;
    void collectFiner(int level, std::array<std::int64_t, 3> ijk, int a, std::int64_t s,
                      std::vector<std::size_t>& out) const;
    // Lattice points strictly between a and b on a leaf edge, in order.
    void edgePoints(const Lattice& a, const Lattice& b, std::vector<Lattice>& out) const;
    std::vector<Lattice> faceLattice(const Leaf& c, int d) const;
};

}  // namespace vela::mesher
