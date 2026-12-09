// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// An octree over a set of shapes that splits and searches as OpenFOAM's
// indexedOctree does (level-by-level splitting of leaves above the leaf
// size until the duplicity limit, octants visited nearest-first), so that
// nearest-shape queries break ties between equally near shapes the same
// way. Used by snappyHexMesh's feature snapping.
#pragma once

#include <array>
#include <cmath>
#include <vector>

#include "vela/lagrangian/random.hpp"
#include "vela/core/vector.hpp"

namespace vela::utilities::octree {

struct Box {
    Vec3 min{}, max{};
    Vec3 centre() const { return 0.5 * (min + max); }
    // treeBoundBox::subBbox (bit 0 right, 1 top, 2 front)
    Box sub(int octant) const {
        const Vec3 mid = centre();
        Box b = *this;
        if (octant & 1) b.min.x = mid.x; else b.max.x = mid.x;
        if (octant & 2) b.min.y = mid.y; else b.max.y = mid.y;
        if (octant & 4) b.min.z = mid.z; else b.max.z = mid.z;
        return b;
    }
    bool contains(const Vec3& p) const {
        return min.x <= p.x && p.x <= max.x && min.y <= p.y && p.y <= max.y && min.z <= p.z && p.z <= max.z;
    }
    // boundBox::overlaps(centre, radiusSqr)
    bool overlapsSphere(const Vec3& c, double radiusSqr) const {
        const double mn[3] = {min.x, min.y, min.z}, mx[3] = {max.x, max.y, max.z}, cc[3] = {c.x, c.y, c.z};
        double distSqr = 0;
        for (int d = 0; d < 3; ++d) {
            const double d0 = mn[d] - cc[d], d1 = mx[d] - cc[d];
            if ((d0 > 0) != (d1 > 0)) {
            } else if (std::abs(d0) < std::abs(d1)) {
                distSqr += d0 * d0;
            } else {
                distSqr += d1 * d1;
            }
            if (distSqr > radiusSqr) return false;
        }
        return true;
    }
    int posBits(const Vec3& p) const {
        int b = 0;
        if (p.x < min.x) b |= 1; else if (p.x > max.x) b |= 2;
        if (p.y < min.y) b |= 4; else if (p.y > max.y) b |= 8;
        if (p.z < min.z) b |= 16; else if (p.z > max.z) b |= 32;
        return b;
    }
    // treeBoundBox::intersects(start, end, pt) (segment clipping, including
    // its x-for-y slip on a zero y direction).
    bool intersectsSegment(const Vec3& start, const Vec3& end) const {
        const Vec3 vec = end - start;
        const int endBits = posBits(end);
        Vec3 pt = start;
        for (int i = 0; i < 4; ++i) {
            const int ptBits = posBits(pt);
            if (ptBits == 0) return true;
            if ((ptBits & endBits) != 0) return false;
            constexpr double vSmall = 1e-300;
            if (ptBits & 1) {
                if (std::abs(vec.x) > vSmall) {
                    const double s = (min.x - start.x) / vec.x;
                    pt = Vec3{min.x, start.y + vec.y * s, start.z + vec.z * s};
                } else pt.x = min.x;
            } else if (ptBits & 2) {
                if (std::abs(vec.x) > vSmall) {
                    const double s = (max.x - start.x) / vec.x;
                    pt = Vec3{max.x, start.y + vec.y * s, start.z + vec.z * s};
                } else pt.x = max.x;
            } else if (ptBits & 4) {
                if (std::abs(vec.y) > vSmall) {
                    const double s = (min.y - start.y) / vec.y;
                    pt = Vec3{start.x + vec.x * s, min.y, start.z + vec.z * s};
                } else pt.x = min.y;
            } else if (ptBits & 8) {
                if (std::abs(vec.y) > vSmall) {
                    const double s = (max.y - start.y) / vec.y;
                    pt = Vec3{start.x + vec.x * s, max.y, start.z + vec.z * s};
                } else pt.y = max.y;
            } else if (ptBits & 16) {
                if (std::abs(vec.z) > vSmall) {
                    const double s = (min.z - start.z) / vec.z;
                    pt = Vec3{start.x + vec.x * s, start.y + vec.y * s, min.z};
                } else pt.z = min.z;
            } else if (ptBits & 32) {
                if (std::abs(vec.z) > vSmall) {
                    const double s = (max.z - start.z) / vec.z;
                    pt = Vec3{start.x + vec.x * s, start.y + vec.y * s, max.z};
                } else pt.z = max.z;
            }
        }
        return true;
    }
    // treeBoundBox::searchOrder
    std::array<int, 8> searchOrder(const Vec3& pt) const {
        Vec3 dist = centre() - pt;
        int octant = 0;
        if (dist.x < 0) { octant |= 1; dist.x *= -1; }
        if (dist.y < 0) { octant |= 2; dist.y *= -1; }
        if (dist.z < 0) { octant |= 4; dist.z *= -1; }
        int mn, md, mx;
        if (dist.x < dist.y) {
            if (dist.y < dist.z) mn = 1, md = 2, mx = 4;
            else if (dist.z < dist.x) mn = 4, md = 1, mx = 2;
            else mn = 1, md = 4, mx = 2;
        } else {
            if (dist.z < dist.y) mn = 4, md = 2, mx = 1;
            else if (dist.x < dist.z) mn = 2, md = 1, mx = 4;
            else mn = 2, md = 4, mx = 1;
        }
        std::array<int, 8> o{};
        o[0] = octant;
        o[1] = octant ^ mn;
        o[2] = octant ^ md;
        o[3] = octant ^ mx;
        o[4] = o[1] ^ md;
        o[5] = o[1] ^ mx;
        o[6] = o[2] ^ mx;
        o[7] = o[4] ^ mx;
        return o;
    }
};

// treeBoundBox(points).extend(Random(65431), 1e-4) widened by ROOTVSMALL.
inline Box searchDomain(const std::vector<Vec3>& pts) {
    Box bb{{1e300, 1e300, 1e300}, {-1e300, -1e300, -1e300}};
    for (const Vec3& p : pts) {
        bb.min = Vec3{std::min(bb.min.x, p.x), std::min(bb.min.y, p.y), std::min(bb.min.z, p.z)};
        bb.max = Vec3{std::max(bb.max.x, p.x), std::max(bb.max.y, p.y), std::max(bb.max.z, p.z)};
    }
    lagrangian::CloudRandom rnd(65431);
    const double s = 1e-4;
    Vec3 span = bb.max - bb.min;
    const double minSpan = s * std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
    span = Vec3{std::max(span.x, minSpan), std::max(span.y, minSpan), std::max(span.z, minSpan)};
    Vec3 r1;
    r1.x = rnd.sample01();
    r1.y = rnd.sample01();
    r1.z = rnd.sample01();
    r1 = s * r1;
    bb.min = bb.min - Vec3{r1.x * span.x, r1.y * span.y, r1.z * span.z};
    Vec3 r2;
    r2.x = rnd.sample01();
    r2.y = rnd.sample01();
    r2.z = rnd.sample01();
    r2 = s * r2;
    bb.max = bb.max + Vec3{r2.x * span.x, r2.y * span.y, r2.z * span.z};
    const double rootVSmall = 1e-150;
    bb.min = bb.min - Vec3{rootVSmall, rootVSmall, rootVSmall};
    bb.max = bb.max + Vec3{rootVSmall, rootVSmall, rootVSmall};
    return bb;
}

class Tree {
public:
    // overlaps(shape, box): does the shape go into the box.
    template <class Overlaps>
    void build(const Box& bb, label nShapes, Overlaps overlaps, label maxLevels = 8, double leafRatio = 10,
               double duplicity = 3.0) {
        nodes_.clear();
        contents_.clear();
        if (nShapes == 0) return;
        std::vector<label> all(static_cast<std::size_t>(nShapes));
        for (label i = 0; i < nShapes; ++i) all[static_cast<std::size_t>(i)] = i;
        contents_.push_back(std::move(all));
        nodes_.push_back(divide(bb, 0, overlaps));
        for (label nLevels = 1; nLevels < maxLevels; ++nLevels) {
            std::size_t nEntries = 0;
            for (const auto& c : contents_) nEntries += c.size();
            if (static_cast<double>(nEntries) > duplicity * static_cast<double>(nShapes)) break;
            const std::size_t nOld = nodes_.size();
            for (std::size_t n = 0; n < nOld; ++n)
                for (int oct = 0; oct < 8; ++oct) {
                    const Sub s = nodes_[n].sub[static_cast<std::size_t>(oct)];
                    if (s.kind != kContent) continue;
                    if (contents_[static_cast<std::size_t>(s.index)].size() > static_cast<std::size_t>(leafRatio)) {
                        const Box sb = nodes_[n].bb.sub(oct);
                        Node child = divide(sb, s.index, overlaps);
                        nodes_.push_back(child);
                        nodes_[n].sub[static_cast<std::size_t>(oct)] = Sub{kNode, static_cast<label>(nodes_.size() - 1)};
                    }
                }
            if (nodes_.size() == nOld) break;
        }
    }
    bool empty() const { return nodes_.empty(); }

    // findNearest(sample, startDistSqr): op(indices, sample, distSqr&,
    // index&) tests the shapes of a leaf in order (strictly nearer wins).
    template <class NearestOp>
    label findNearest(const Vec3& sample, double distSqr, NearestOp op) const {
        label idx = -1;
        if (!nodes_.empty()) nearest(0, sample, distSqr, idx, op);
        return idx;
    }

private:
    enum { kEmpty = 0, kNode = 1, kContent = 2 };
    struct Sub {
        int kind = kEmpty;
        label index = -1;
    };
    struct Node {
        Box bb;
        std::array<Sub, 8> sub{};
    };
    template <class Overlaps>
    Node divide(const Box& bb, label contentI, Overlaps& overlaps) {
        Node nod;
        nod.bb = bb;
        std::array<std::vector<label>, 8> parts;
        std::array<Box, 8> subs;
        for (int o = 0; o < 8; ++o) subs[static_cast<std::size_t>(o)] = bb.sub(o);
        for (label s : contents_[static_cast<std::size_t>(contentI)])
            for (int o = 0; o < 8; ++o)
                if (overlaps(s, subs[static_cast<std::size_t>(o)])) parts[static_cast<std::size_t>(o)].push_back(s);
        bool replaced = false;
        for (int o = 0; o < 8; ++o) {
            auto& part = parts[static_cast<std::size_t>(o)];
            if (part.empty()) continue;
            if (!replaced) {
                contents_[static_cast<std::size_t>(contentI)] = std::move(part);
                nod.sub[static_cast<std::size_t>(o)] = Sub{kContent, contentI};
                replaced = true;
            } else {
                contents_.push_back(std::move(part));
                nod.sub[static_cast<std::size_t>(o)] = Sub{kContent, static_cast<label>(contents_.size() - 1)};
            }
        }
        return nod;
    }
    template <class NearestOp>
    void nearest(label nodeI, const Vec3& sample, double& distSqr, label& idx, NearestOp& op) const {
        const Node& nod = nodes_[static_cast<std::size_t>(nodeI)];
        const std::array<int, 8> order = nod.bb.searchOrder(sample);
        for (int i = 0; i < 8; ++i) {
            const int oct = order[static_cast<std::size_t>(i)];
            const Sub s = nod.sub[static_cast<std::size_t>(oct)];
            if (s.kind == kNode) {
                if (nodes_[static_cast<std::size_t>(s.index)].bb.overlapsSphere(sample, distSqr))
                    nearest(s.index, sample, distSqr, idx, op);
            } else if (s.kind == kContent) {
                // overlaps(parentBb, octant): the box between the parent
                // centre and the octant's far corner.
                const Vec3 mid = 0.5 * (nod.bb.min + nod.bb.max);
                Vec3 other{(oct & 1) ? nod.bb.max.x : nod.bb.min.x, (oct & 2) ? nod.bb.max.y : nod.bb.min.y,
                           (oct & 4) ? nod.bb.max.z : nod.bb.min.z};
                Box b{Vec3{std::min(mid.x, other.x), std::min(mid.y, other.y), std::min(mid.z, other.z)},
                      Vec3{std::max(mid.x, other.x), std::max(mid.y, other.y), std::max(mid.z, other.z)}};
                if (b.overlapsSphere(sample, distSqr)) op(contents_[static_cast<std::size_t>(s.index)], sample, distSqr, idx);
            }
        }
    }
    std::vector<Node> nodes_;
    std::vector<std::vector<label>> contents_;
};

}  // namespace vela::utilities::octree
