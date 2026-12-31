// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/hexcore_octree.hpp"

#include <algorithm>
#include <stdexcept>
#include <tuple>

namespace vela::mesher {

namespace {

constexpr std::int64_t kIndexLimit = std::int64_t{1} << 20;

}  // namespace

Octree::Octree(const std::array<double, 3>& origin, double h0, const std::array<int, 3>& n0)
    : origin_(origin), h0_(h0), n0_(n0) {
    for (int a = 0; a < 3; ++a)
        if (n0[a] < 1 || static_cast<std::int64_t>(n0[a]) > kIndexLimit)
            throw std::runtime_error("octree: level-0 cube count out of range");
    if (!(h0 > 0)) throw std::runtime_error("octree: the cube size must be positive");
    for (std::int64_t k = 0; k < n0[2]; ++k)
        for (std::int64_t j = 0; j < n0[1]; ++j)
            for (std::int64_t i = 0; i < n0[0]; ++i) {
                index_.set(key(0, {i, j, k}), leaves_.size());
                leaves_.push_back({0, {i, j, k}});
            }
}

void Octree::FlatIndex::clear() {
    keys_.clear();
    values_.clear();
    size_ = 0;
    mask_ = 0;
}

void Octree::FlatIndex::reserve(std::size_t n) {
    std::size_t cap = 16;
    while (cap < 2 * n) cap <<= 1;
    if (cap <= keys_.size()) return;
    std::vector<std::uint64_t> oldKeys(cap, kEmpty);
    std::vector<std::size_t> oldValues(cap);
    oldKeys.swap(keys_);
    oldValues.swap(values_);
    mask_ = cap - 1;
    size_ = 0;
    for (std::size_t i = 0; i < oldKeys.size(); ++i)
        if (oldKeys[i] != kEmpty) set(oldKeys[i], oldValues[i]);
}

void Octree::FlatIndex::grow() { reserve(keys_.empty() ? 8 : keys_.size()); }

std::size_t Octree::FlatIndex::slot(std::uint64_t key) const {
    std::uint64_t x = key + 0x9e3779b97f4a7c15ULL;  // splitmix64 finaliser
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return static_cast<std::size_t>(x ^ (x >> 31)) & mask_;
}

long Octree::FlatIndex::find(std::uint64_t key) const {
    if (size_ == 0) return -1;
    for (std::size_t i = slot(key);; i = (i + 1) & mask_) {
        if (keys_[i] == key) return static_cast<long>(values_[i]);
        if (keys_[i] == kEmpty) return -1;
    }
}

void Octree::FlatIndex::set(std::uint64_t key, std::size_t value) {
    if (2 * (size_ + 1) > keys_.size()) grow();
    for (std::size_t i = slot(key);; i = (i + 1) & mask_) {
        if (keys_[i] == key) {
            values_[i] = value;
            return;
        }
        if (keys_[i] == kEmpty) {
            keys_[i] = key;
            values_[i] = value;
            ++size_;
            return;
        }
    }
}

void Octree::FlatIndex::erase(std::uint64_t key) {
    if (size_ == 0) return;
    std::size_t i = slot(key);
    while (keys_[i] != key) {
        if (keys_[i] == kEmpty) return;
        i = (i + 1) & mask_;
    }
    // Backward shift: move later entries of the probe run into the hole
    // when their home slot is not between the hole and them.
    for (std::size_t j = (i + 1) & mask_; keys_[j] != kEmpty; j = (j + 1) & mask_) {
        const std::size_t home = slot(keys_[j]);
        if (((j - home) & mask_) >= ((j - i) & mask_)) {
            keys_[i] = keys_[j];
            values_[i] = values_[j];
            i = j;
        }
    }
    keys_[i] = kEmpty;
    --size_;
}

std::size_t Octree::LatticeHash::operator()(const Lattice& p) const {
    return static_cast<std::size_t>((static_cast<std::uint64_t>(p[0]) << 42) ^
                                    (static_cast<std::uint64_t>(p[1]) << 21) ^ static_cast<std::uint64_t>(p[2]));
}

void Octree::indexCorners() {
    corners_.clear();
    corners_.reserve(leaves_.size() * 2);
    for (const Leaf& c : leaves_) {
        const std::int64_t s = std::int64_t{1} << (kMaxLevel - c.level);
        for (int q = 0; q < 8; ++q)
            corners_.set(packLattice(Lattice{(c.ijk[0] + (q & 1)) * s, (c.ijk[1] + ((q >> 1) & 1)) * s,
                                             (c.ijk[2] + (q >> 2)) * s}),
                         1);
    }
}

// A point strictly inside a leaf edge is a corner of some leaf only if the
// edge's midpoint is (the corner of a split cube is a corner of the leaf in
// that corner of its subtree), so the subdivisions are found by bisection.
void Octree::edgePoints(const Lattice& a, const Lattice& b, std::vector<Lattice>& out) const {
    Lattice m;
    for (int k = 0; k < 3; ++k) {
        if ((a[k] + b[k]) % 2 != 0) return;
        m[k] = (a[k] + b[k]) / 2;
    }
    if (m == a || m == b || corners_.find(packLattice(m)) < 0) return;
    edgePoints(a, m, out);
    out.push_back(m);
    edgePoints(m, b, out);
}

std::vector<Lattice> Octree::faceLattice(const Leaf& c, int d) const {
    const int a = d / 2, b = (a + 1) % 3, e = (a + 2) % 3;
    const std::int64_t s = std::int64_t{1} << (kMaxLevel - c.level);
    Lattice base{c.ijk[0] * s, c.ijk[1] * s, c.ijk[2] * s};
    if (d % 2) base[a] += s;
    std::array<Lattice, 4> q{base, base, base, base};
    q[1][b] += s;
    q[2][b] += s;
    q[2][e] += s;
    q[3][e] += s;
    if (d % 2 == 0) std::swap(q[1], q[3]);  // normal -a
    std::vector<Lattice> f;
    for (int k = 0; k < 4; ++k) {
        f.push_back(q[k]);
        edgePoints(q[k], q[(k + 1) % 4], f);
    }
    return f;
}

void Octree::facePieces(std::size_t leaf, std::vector<Piece>& out) const {
    out.clear();
    std::vector<std::size_t> nb;
    const Leaf& c = leaves_[leaf];
    for (int d = 0; d < 6; ++d) {
        neighbours(leaf, d, nb);
        if (nb.empty()) {
            out.push_back({-1, d, d, faceLattice(c, d)});
        } else if (nb.size() == 1 && leaves_[nb[0]].level <= c.level) {
            out.push_back({static_cast<long>(nb[0]), -1, d, faceLattice(c, d)});
        } else {
            for (std::size_t n : nb) {
                std::vector<Lattice> f = faceLattice(leaves_[n], d ^ 1);
                std::reverse(f.begin() + 1, f.end());
                out.push_back({static_cast<long>(n), -1, d, std::move(f)});
            }
        }
    }
}

std::uint64_t Octree::key(int level, const std::array<std::int64_t, 3>& ijk) const {
    return (static_cast<std::uint64_t>(level) << 60) | (static_cast<std::uint64_t>(ijk[0]) << 40) |
           (static_cast<std::uint64_t>(ijk[1]) << 20) | static_cast<std::uint64_t>(ijk[2]);
}

long Octree::find(int level, const std::array<std::int64_t, 3>& ijk) const { return index_.find(key(level, ijk)); }

long Octree::findAtOrAbove(int level, std::array<std::int64_t, 3> ijk) const {
    for (int a = 0; a < 3; ++a)
        if (ijk[a] < 0 || ijk[a] >= (static_cast<std::int64_t>(n0_[a]) << level)) return -1;
    for (int l = level; l >= 0; --l) {
        const long r = find(l, ijk);
        if (r >= 0) return r;
        for (auto& v : ijk) v >>= 1;
    }
    return -1;
}

std::array<double, 3> Octree::lower(std::size_t leaf) const {
    const Leaf& c = leaves_[leaf];
    const double h = cellSize(c.level);
    return {origin_[0] + static_cast<double>(c.ijk[0]) * h, origin_[1] + static_cast<double>(c.ijk[1]) * h,
            origin_[2] + static_cast<double>(c.ijk[2]) * h};
}

std::array<double, 3> Octree::upper(std::size_t leaf) const {
    const Leaf& c = leaves_[leaf];
    const double h = cellSize(c.level);
    return {origin_[0] + static_cast<double>(c.ijk[0] + 1) * h, origin_[1] + static_cast<double>(c.ijk[1] + 1) * h,
            origin_[2] + static_cast<double>(c.ijk[2] + 1) * h};
}

std::array<double, 3> Octree::centre(std::size_t leaf) const {
    const Leaf& c = leaves_[leaf];
    const double h = cellSize(c.level);
    return {origin_[0] + (static_cast<double>(c.ijk[0]) + 0.5) * h,
            origin_[1] + (static_cast<double>(c.ijk[1]) + 0.5) * h,
            origin_[2] + (static_cast<double>(c.ijk[2]) + 0.5) * h};
}

std::array<double, 3> Octree::point(const Lattice& p) const {
    const double h = cellSize(kMaxLevel);
    return {origin_[0] + static_cast<double>(p[0]) * h, origin_[1] + static_cast<double>(p[1]) * h,
            origin_[2] + static_cast<double>(p[2]) * h};
}

long Octree::findLeaf(const std::array<double, 3>& x) const {
    std::array<std::int64_t, 3> ijk{};
    for (int a = 0; a < 3; ++a) {
        const double t = (x[a] - origin_[a]) / cellSize(kMaxLevel);
        if (!(t >= 0) || t > static_cast<double>(static_cast<std::int64_t>(n0_[a]) << kMaxLevel)) return -1;
        ijk[a] = std::min(static_cast<std::int64_t>(t), (static_cast<std::int64_t>(n0_[a]) << kMaxLevel) - 1);
    }
    return findAtOrAbove(kMaxLevel, ijk);
}

void Octree::neighbours(std::size_t leaf, int d, std::vector<std::size_t>& out) const {
    out.clear();
    const Leaf& c = leaves_[leaf];
    const int a = d / 2;
    const std::int64_t s = (d % 2) ? 1 : -1;
    std::array<std::int64_t, 3> nb = c.ijk;
    nb[a] += s;
    if (nb[a] < 0 || nb[a] >= (static_cast<std::int64_t>(n0_[a]) << c.level)) return;
    const long r = findAtOrAbove(c.level, nb);
    if (r >= 0) {
        out.push_back(static_cast<std::size_t>(r));
        return;
    }
    // Finer leaves: the children of the neighbour cube on the side facing
    // this leaf, recursively.
    collectFiner(c.level, nb, a, s, out);
}

void Octree::collectFiner(int level, std::array<std::int64_t, 3> ijk, int a, std::int64_t s,
                          std::vector<std::size_t>& out) const {
    const long f = find(level, ijk);
    if (f >= 0) {
        out.push_back(static_cast<std::size_t>(f));
        return;
    }
    if (level >= kMaxLevel) throw std::runtime_error("octree: missing leaf");
    const int b = (a + 1) % 3, e = (a + 2) % 3;
    for (int q = 0; q < 4; ++q) {
        std::array<std::int64_t, 3> ch{2 * ijk[0], 2 * ijk[1], 2 * ijk[2]};
        ch[a] += s > 0 ? 0 : 1;
        ch[b] += q & 1;
        ch[e] += (q >> 1) & 1;
        collectFiner(level + 1, ch, a, s, out);
    }
}

std::size_t Octree::refine(std::vector<char> flags, int buffer) {
    flags.resize(leaves_.size(), 0);
    std::vector<std::size_t> nb;
    // Buffer layers at the same level.
    for (int b = 0; b < buffer; ++b) {
        std::vector<char> grown = flags;
        for (std::size_t l = 0; l < leaves_.size(); ++l) {
            if (!flags[l]) continue;
            for (int d = 0; d < 6; ++d) {
                neighbours(l, d, nb);
                for (std::size_t n : nb)
                    if (leaves_[n].level == leaves_[l].level) grown[n] = 1;
            }
        }
        flags.swap(grown);
    }
    // At most one level between face neighbours after the split.
    for (bool changed = true; changed;) {
        changed = false;
        for (std::size_t l = 0; l < leaves_.size(); ++l) {
            if (!flags[l]) continue;
            for (int d = 0; d < 6; ++d) {
                neighbours(l, d, nb);
                for (std::size_t n : nb)
                    if (!flags[n] && leaves_[n].level < leaves_[l].level) {
                        flags[n] = 1;
                        changed = true;
                    }
            }
        }
    }
    std::size_t nSplit = 0;
    const std::size_t n = leaves_.size();
    for (std::size_t l = 0; l < n; ++l) {
        if (!flags[l]) continue;
        const Leaf c = leaves_[l];
        if (c.level >= kMaxLevel) throw std::runtime_error("octree: refinement beyond the maximum level");
        // Cube indices are packed 20 bits a direction.
        for (int a = 0; a < 3; ++a)
            if (static_cast<std::int64_t>(n0_[a]) << (c.level + 1) > kIndexLimit)
                throw std::runtime_error("octree: too many cubes across the domain at refinement level " +
                                         std::to_string(c.level + 1));
        index_.erase(key(c.level, c.ijk));
        for (int q = 0; q < 8; ++q) {
            const Leaf ch{c.level + 1,
                          {2 * c.ijk[0] + (q & 1), 2 * c.ijk[1] + ((q >> 1) & 1), 2 * c.ijk[2] + (q >> 2)}};
            std::size_t at = q == 0 ? l : leaves_.size();
            if (q == 0)
                leaves_[l] = ch;
            else
                leaves_.push_back(ch);
            index_.set(key(ch.level, ch.ijk), at);
        }
        ++nSplit;
    }
    return nSplit;
}

PolyMesh Octree::toPolyMesh(const std::vector<char>& keep, const std::vector<std::string>& patchNames,
                            const PatchOf& patchOf, std::vector<long>* cellOfLeaf) const {
    if (corners_.empty()) throw std::logic_error("octree: indexCorners() not called");
    const std::size_t nLeaves = leaves_.size();
    std::vector<long> cell(nLeaves, -1);
    label nCells = 0;
    for (std::size_t l = 0; l < nLeaves; ++l)
        if (keep[l]) cell[l] = nCells++;
    std::unordered_map<Lattice, label, LatticeHash> pointId;
    std::vector<Lattice> pointLattice;
    auto ids = [&](const std::vector<Lattice>& v) {
        std::vector<label> f;
        for (const Lattice& p : v) {
            const auto [it, added] = pointId.emplace(p, static_cast<label>(pointLattice.size()));
            if (added) pointLattice.push_back(p);
            f.push_back(it->second);
        }
        return f;
    };
    auto faceOf = [&](const Leaf& c, int d) { return ids(faceLattice(c, d)); };

    struct OutFace {
        std::vector<label> v;
        label own, nei, patch;
    };
    std::vector<OutFace> faces;
    std::vector<std::size_t> nb;
    for (std::size_t l = 0; l < nLeaves; ++l) {
        if (!keep[l]) continue;
        const Leaf& c = leaves_[l];
        for (int d = 0; d < 6; ++d) {
            neighbours(l, d, nb);
            if (nb.empty()) {
                faces.push_back({faceOf(c, d), static_cast<label>(cell[l]), -1, patchOf(l, d, d, -1)});
                continue;
            }
            if (nb.size() == 1 && leaves_[nb[0]].level <= c.level) {
                const std::size_t n = nb[0];
                if (!keep[n]) {
                    faces.push_back(
                        {faceOf(c, d), static_cast<label>(cell[l]), -1, patchOf(l, d, -1, static_cast<long>(n))});
                    continue;
                }
                if (leaves_[n].level == c.level && cell[n] < cell[l]) continue;  // emitted by n
                std::vector<label> f = faceOf(c, d);
                label own = static_cast<label>(cell[l]), nei = static_cast<label>(cell[n]);
                if (nei < own) {
                    std::swap(own, nei);
                    std::reverse(f.begin() + 1, f.end());
                }
                faces.push_back({f, own, nei, -1});
                continue;
            }
            // Finer neighbours emit the internal faces; removed ones leave
            // their face as a boundary face of this leaf.
            for (std::size_t n : nb) {
                if (keep[n]) continue;
                std::vector<label> f = faceOf(leaves_[n], d ^ 1);
                std::reverse(f.begin() + 1, f.end());
                faces.push_back({f, static_cast<label>(cell[l]), -1, patchOf(l, d, -1, static_cast<long>(n))});
            }
        }
    }
    std::vector<std::size_t> order(faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
        const OutFace& p = faces[x];
        const OutFace& q = faces[y];
        const bool pi = p.nei >= 0, qi = q.nei >= 0;
        if (pi != qi) return pi;
        if (pi) return std::tie(p.own, p.nei) < std::tie(q.own, q.nei);
        return std::tie(p.patch, p.own, x) < std::tie(q.patch, q.own, y);
    });
    PolyMesh m;
    m.nCells = nCells;
    m.faceOffsets.push_back(0);
    for (std::size_t i : order) {
        const OutFace& f = faces[i];
        for (label v : f.v) m.faceVertices.push_back(v);
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(f.own);
        if (f.nei >= 0) m.neighbour.push_back(f.nei);
    }
    label start = static_cast<label>(m.neighbour.size());
    for (std::size_t p = 0; p < patchNames.size(); ++p) {
        Patch pp;
        pp.name = patchNames[p];
        pp.type = "patch";
        pp.start = start;
        pp.size = 0;
        for (const OutFace& f : faces)
            if (f.nei < 0 && f.patch == static_cast<label>(p)) ++pp.size;
        start += pp.size;
        m.patches.push_back(pp);
    }
    if (start != m.nFaces()) throw std::runtime_error("octree: boundary face without a valid patch");
    m.points.reserve(pointLattice.size());
    for (const Lattice& p : pointLattice) {
        const auto x = point(p);
        m.points.push_back(Vec3{static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2])});
    }
    if (cellOfLeaf) *cellOfLeaf = cell;
    return m;
}

}  // namespace vela::mesher
