// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// An octree over a set of shapes that splits and searches as OpenFOAM's
// indexedOctree does (level-by-level splitting of leaves above the leaf
// size until the duplicity limit, octants visited nearest-first), so that
// nearest-shape queries break ties between equally near shapes the same
// way, and segment queries walk the leaves along the segment as its
// findLine does. Used by snappyHexMesh's surface and feature searches.
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include "foam_constants.hpp"
#include "vela/core/vector.hpp"
#include "vela/lagrangian/random.hpp"

namespace vela::utilities::octree {

// A Vec3 from double components (narrowed in single-precision builds).
inline Vec3 v3(double x, double y, double z) {
    return Vec3{static_cast<scalar>(x), static_cast<scalar>(y), static_cast<scalar>(z)};
}

struct Box {
    Vec3 min{}, max{};
    Vec3 centre() const { return 0.5 * (min + max); }
    // treeBoundBox::subBbox (bit 0 right, 1 top, 2 front)
    Box sub(int octant) const {
        const Vec3 mid = centre();
        Box b = *this;
        if (octant & 1)
            b.min.x = mid.x;
        else
            b.max.x = mid.x;
        if (octant & 2)
            b.min.y = mid.y;
        else
            b.max.y = mid.y;
        if (octant & 4)
            b.min.z = mid.z;
        else
            b.max.z = mid.z;
        return b;
    }
    // boundBox::overlaps (closed boxes)
    bool overlaps(const Box& b) const {
        return b.max.x >= min.x && b.min.x <= max.x && b.max.y >= min.y && b.min.y <= max.y && b.max.z >= min.z &&
               b.min.z <= max.z;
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
        if (p.x < min.x)
            b |= 1;
        else if (p.x > max.x)
            b |= 2;
        if (p.y < min.y)
            b |= 4;
        else if (p.y > max.y)
            b |= 8;
        if (p.z < min.z)
            b |= 16;
        else if (p.z > max.z)
            b |= 32;
        return b;
    }
    int faceBits(const Vec3& p) const {
        int b = 0;
        if (p.x == min.x)
            b |= 1;
        else if (p.x == max.x)
            b |= 2;
        if (p.y == min.y)
            b |= 4;
        else if (p.y == max.y)
            b |= 8;
        if (p.z == min.z)
            b |= 16;
        else if (p.z == max.z)
            b |= 32;
        return b;
    }
    // treeBoundBox::intersects(overallStart, overallVec, start, end, pt,
    // ptOnFaces): clip a line against the box planes (at most 4 clips,
    // including its x-for-y slip on a zero y direction). ptOnFaces is left
    // untouched when the clips run out.
    bool clip(const Vec3& oStart, const Vec3& oVec, const Vec3& start, const Vec3& end, Vec3& pt,
              int& ptOnFaces) const {
        const int endBits = posBits(end);
        pt = start;
        for (int i = 0; i < 4; ++i) {
            const int ptBits = posBits(pt);
            if (ptBits == 0) {
                ptOnFaces = faceBits(pt);
                return true;
            }
            if ((ptBits & endBits) != 0) {
                ptOnFaces = faceBits(pt);
                return false;
            }
            const double vSmall = fk::vSmall();
            if (ptBits & 1) {
                if (std::abs(oVec.x) > vSmall) {
                    const double s = (min.x - oStart.x) / oVec.x;
                    pt = v3(min.x, oStart.y + oVec.y * s, oStart.z + oVec.z * s);
                } else
                    pt.x = min.x;
            } else if (ptBits & 2) {
                if (std::abs(oVec.x) > vSmall) {
                    const double s = (max.x - oStart.x) / oVec.x;
                    pt = v3(max.x, oStart.y + oVec.y * s, oStart.z + oVec.z * s);
                } else
                    pt.x = max.x;
            } else if (ptBits & 4) {
                if (std::abs(oVec.y) > vSmall) {
                    const double s = (min.y - oStart.y) / oVec.y;
                    pt = v3(oStart.x + oVec.x * s, min.y, oStart.z + oVec.z * s);
                } else
                    pt.x = min.y;
            } else if (ptBits & 8) {
                if (std::abs(oVec.y) > vSmall) {
                    const double s = (max.y - oStart.y) / oVec.y;
                    pt = v3(oStart.x + oVec.x * s, max.y, oStart.z + oVec.z * s);
                } else
                    pt.y = max.y;
            } else if (ptBits & 16) {
                if (std::abs(oVec.z) > vSmall) {
                    const double s = (min.z - oStart.z) / oVec.z;
                    pt = v3(oStart.x + oVec.x * s, oStart.y + oVec.y * s, min.z);
                } else
                    pt.z = min.z;
            } else if (ptBits & 32) {
                if (std::abs(oVec.z) > vSmall) {
                    const double s = (max.z - oStart.z) / oVec.z;
                    pt = v3(oStart.x + oVec.x * s, oStart.y + oVec.y * s, max.z);
                } else
                    pt.z = max.z;
            }
        }
        return true;
    }
    // treeBoundBox::intersects(start, end, pt)
    bool intersectsSegment(const Vec3& start, const Vec3& end) const {
        Vec3 pt;
        int faces = 0;
        return clip(start, end - start, start, end, pt, faces);
    }
    // indexedOctree::pushPoint(bb, pt, pushInside)
    Vec3 pushPoint(const Vec3& pt, bool inside, double tol) const {
        const double rootVSmall = fk::rootVSmall();
        const double mn[3] = {min.x, min.y, min.z}, mx[3] = {max.x, max.y, max.z};
        const double pv[3] = {tol * (max.x - min.x), tol * (max.y - min.y), tol * (max.z - min.z)};
        double p[3] = {pt.x, pt.y, pt.z};
        const double q[3] = {pt.x, pt.y, pt.z};
        for (int d = 0; d < 3; ++d) {
            if (std::abs(q[d] - mn[d]) < std::abs(pv[d]))
                p[d] = inside ? mn[d] + (pv[d] + rootVSmall) : mn[d] - (pv[d] + rootVSmall);
            else if (std::abs(q[d] - mx[d]) < std::abs(pv[d]))
                p[d] = inside ? mx[d] - (pv[d] + rootVSmall) : mx[d] + (pv[d] + rootVSmall);
        }
        return v3(p[0], p[1], p[2]);
    }
    // indexedOctree::pushPoint(bb, faceID, pt, pushInside)
    Vec3 pushPointFace(int faceID, const Vec3& pt, bool inside, double tol) const {
        const double rootVSmall = fk::rootVSmall();
        const double mn[3] = {min.x, min.y, min.z}, mx[3] = {max.x, max.y, max.z};
        const double pv[3] = {tol * (max.x - min.x), tol * (max.y - min.y), tol * (max.z - min.z)};
        double p[3] = {pt.x, pt.y, pt.z};
        for (int d = 0; d < 3; ++d) {
            const int lo = 1 << (2 * d), hi = 1 << (2 * d + 1);
            if (faceID & lo)
                p[d] = inside ? mn[d] + (pv[d] + rootVSmall) : mn[d] - (pv[d] + rootVSmall);
            else if (faceID & hi)
                p[d] = inside ? mx[d] - (pv[d] + rootVSmall) : mx[d] + (pv[d] + rootVSmall);
        }
        return v3(p[0], p[1], p[2]);
    }
    // indexedOctree::pushPointIntoFace(bb, dir, pt): a point on several
    // faces is moved onto the one the direction is most normal to.
    Vec3 pushPointIntoFace(const Vec3& dir, const Vec3& pt, double tol) const {
        const int ptFaces = faceBits(pt);
        int faces[3], n = 0;
        if (ptFaces & 1)
            faces[n++] = 0;
        else if (ptFaces & 2)
            faces[n++] = 1;
        if (ptFaces & 4)
            faces[n++] = 2;
        else if (ptFaces & 8)
            faces[n++] = 3;
        if (ptFaces & 16)
            faces[n++] = 4;
        else if (ptFaces & 32)
            faces[n++] = 5;
        if (n == 0) return pt;
        const double dv[3] = {dir.x, dir.y, dir.z};
        int keep = faces[0];
        if (n > 1) {
            double maxIn = std::abs(dv[keep / 2]);
            for (int i = 1; i < n; ++i) {
                const double v = std::abs(dv[faces[i] / 2]);
                if (v > maxIn) {
                    maxIn = v;
                    keep = faces[i];
                }
            }
        }
        Vec3 fp = pushPoint(pt, true, tol);
        switch (keep) {
            case 0:
                fp.x = min.x;
                break;
            case 1:
                fp.x = max.x;
                break;
            case 2:
                fp.y = min.y;
                break;
            case 3:
                fp.y = max.y;
                break;
            case 4:
                fp.z = min.z;
                break;
            default:
                fp.z = max.z;
                break;
        }
        return fp;
    }
    // treeBoundBox::subOctant
    int subOctant(const Vec3& p) const {
        const Vec3 mid = centre();
        int o = 0;
        if (p.x > mid.x) o |= 1;
        if (p.y > mid.y) o |= 2;
        if (p.z > mid.z) o |= 4;
        return o;
    }
    // treeBoundBox::searchOrder
    std::array<int, 8> searchOrder(const Vec3& pt) const {
        Vec3 dist = centre() - pt;
        int octant = 0;
        if (dist.x < 0) {
            octant |= 1;
            dist.x *= -1;
        }
        if (dist.y < 0) {
            octant |= 2;
            dist.y *= -1;
        }
        if (dist.z < 0) {
            octant |= 4;
            dist.z *= -1;
        }
        int mn, md, mx;
        if (dist.x < dist.y) {
            if (dist.y < dist.z)
                mn = 1, md = 2, mx = 4;
            else if (dist.z < dist.x)
                mn = 4, md = 1, mx = 2;
            else
                mn = 1, md = 4, mx = 2;
        } else {
            if (dist.z < dist.y)
                mn = 4, md = 2, mx = 1;
            else if (dist.x < dist.z)
                mn = 2, md = 1, mx = 4;
            else
                mn = 2, md = 4, mx = 1;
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

// treeBoundBox(points).extend(Random(seed), 1e-4) widened by ROOTVSMALL
// (seed 65431 for triSurfaceSearch).
inline Box searchDomain(const std::vector<Vec3>& pts, std::uint32_t seed = 65431) {
    Box bb{v3(1e300, 1e300, 1e300), v3(-1e300, -1e300, -1e300)};
    for (const Vec3& p : pts) {
        bb.min = v3(std::min(bb.min.x, p.x), std::min(bb.min.y, p.y), std::min(bb.min.z, p.z));
        bb.max = v3(std::max(bb.max.x, p.x), std::max(bb.max.y, p.y), std::max(bb.max.z, p.z));
    }
    lagrangian::CloudRandom rnd(seed);
    const double s = 1e-4;
    Vec3 span = bb.max - bb.min;
    const scalar minSpan = static_cast<scalar>(s) * std::sqrt(span.x * span.x + span.y * span.y + span.z * span.z);
    span = v3(std::max(span.x, minSpan), std::max(span.y, minSpan), std::max(span.z, minSpan));
    Vec3 r1;
    r1.x = rnd.sample01();
    r1.y = rnd.sample01();
    r1.z = rnd.sample01();
    r1 = s * r1;
    bb.min = bb.min - v3(r1.x * span.x, r1.y * span.y, r1.z * span.z);
    Vec3 r2;
    r2.x = rnd.sample01();
    r2.y = rnd.sample01();
    r2.z = rnd.sample01();
    r2 = s * r2;
    bb.max = bb.max + v3(r2.x * span.x, r2.y * span.y, r2.z * span.z);
    const double rootVSmall = 1e-150;
    bb.min = bb.min - v3(rootVSmall, rootVSmall, rootVSmall);
    bb.max = bb.max + v3(rootVSmall, rootVSmall, rootVSmall);
    return bb;
}

// OpenFOAM 13: treeBoundBox(points).extend(1e-4), the asymmetric growth by
// s*|span| (no random numbers).
inline Box searchDomain13(const std::vector<Vec3>& pts) {
    const scalar big = std::numeric_limits<scalar>::max();
    Box bb{{big, big, big}, {-big, -big, -big}};
    for (const Vec3& p : pts) {
        bb.min = Vec3{std::min(bb.min.x, p.x), std::min(bb.min.y, p.y), std::min(bb.min.z, p.z)};
        bb.max = Vec3{std::max(bb.max.x, p.x), std::max(bb.max.y, p.y), std::max(bb.max.z, p.z)};
    }
    const double a[3] = {(std::sqrt(5.0) + 1) / 2, std::sqrt(2.0), (std::sqrt(13.0) - 1) / 2};
    const double b[3] = {a[1], a[2], a[0]};
    const Vec3 sp = bb.max - bb.min;
    const double delta = 1e-4 * std::sqrt(double(sp.x) * sp.x + double(sp.y) * sp.y + double(sp.z) * sp.z);
    const double rvs = fk::rootVSmall();
    const auto grow = [&](double x, double k, double s) { return static_cast<scalar>(x + s * std::max(delta * k, rvs)); };
    bb.min = Vec3{grow(bb.min.x, a[0], -1), grow(bb.min.y, a[1], -1), grow(bb.min.z, a[2], -1)};
    bb.max = Vec3{grow(bb.max.x, b[0], 1), grow(bb.max.y, b[1], 1), grow(bb.max.z, b[2], 1)};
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
                        child.parent = static_cast<label>(n);
                        nodes_.push_back(child);
                        nodes_[n].sub[static_cast<std::size_t>(oct)] =
                            Sub{kNode, static_cast<label>(nodes_.size() - 1)};
                    }
                }
            if (nodes_.size() == nOld) break;
        }
    }
    bool empty() const { return nodes_.empty(); }

    // indexedOctree::findInside: the first shape of the leaf holding p (in
    // content order) that contains it; -1 if none.
    template <class Contains>
    label findInside(const Vec3& p, Contains contains) const {
        if (nodes_.empty()) return -1;
        label nodeI = 0;
        int octant = 0;
        findNode(0, p, nodeI, octant);
        const Sub s = nodes_[static_cast<std::size_t>(nodeI)].sub[static_cast<std::size_t>(octant)];
        if (s.kind != kContent) return -1;
        for (label shapeI : contents_[static_cast<std::size_t>(s.index)])
            if (contains(shapeI)) return shapeI;
        return -1;
    }

    // findNearest(sample, startDistSqr): op(indices, sample, distSqr&,
    // index&) tests the shapes of a leaf in order (strictly nearer wins).
    template <class NearestOp>
    label findNearest(const Vec3& sample, double distSqr, NearestOp op) const {
        label idx = -1;
        if (!nodes_.empty()) nearest(0, sample, distSqr, idx, op);
        return idx;
    }

    // indexedOctree::findLine / findLineAny: walk the leaves along
    // start-end; op(shape, start, end, pt&) intersects one shape with the
    // segment start-end. findLine takes, per leaf, the shapes in order with
    // the segment shortened to each hit inside the leaf box; findAny the
    // first hit. tol is indexedOctree::perturbTol.
    template <class IntersectOp>
    label findLine(bool findAny, const Vec3& start, const Vec3& end, double tol, IntersectOp op, Vec3& hitPt) const {
        if (nodes_.empty()) return -1;
        const Box& treeBb = nodes_[0].bb;
        const int startBit = treeBb.posBits(start), endBit = treeBb.posBits(end);
        if ((startBit & endBit) != 0) return -1;
        Vec3 trackStart = start, trackEnd = end;
        int faces = 0;
        if (startBit != 0 && !treeBb.clip(start, end - start, start, end, trackStart, faces)) return -1;
        if (endBit != 0 && !treeBb.clip(end, trackStart - end, end, trackStart, trackEnd, faces)) return -1;
        label nodeI;
        int octant;
        findNode(0, trackStart, nodeI, octant);
        const Vec3 treeVec = trackEnd - trackStart;
        Vec3 raw = trackStart;
        label index = -1;
        for (int i = 0; i < 100000; ++i) {
            const Box octBb = subBbox(nodeI, octant);
            const Vec3 sp = octBb.pushPointIntoFace(treeVec, raw, tol);
            int hitFace = 0;
            traverseNode(findAny, sp, trackEnd, nodeI, octant, index, raw, hitFace, tol, op);
            if (index >= 0) break;
            if (hitFace == 0 || (raw.x == trackEnd.x && raw.y == trackEnd.y && raw.z == trackEnd.z)) break;
            const Vec3 pert = octBb.pushPointFace(hitFace, raw, false, tol);
            if (!walkToNeighbour(pert, hitFace, nodeI, octant)) break;
        }
        if (index >= 0) hitPt = raw;
        return index;
    }

    // indexedOctree::findBox: the shapes overlapping the box, each once, in
    // the order the search meets them (overlaps(shape, box) as for build).
    template <class Overlaps>
    void findBox(const Box& searchBox, Overlaps overlaps, std::vector<label>& found) const {
        found.clear();
        if (nodes_.empty()) return;
        std::vector<char> seen;
        findBoxIn(0, searchBox, overlaps, found, seen);
    }

private:
    enum { kEmpty = 0, kNode = 1, kContent = 2 };
    template <class Overlaps>
    void findBoxIn(label nodeI, const Box& searchBox, Overlaps& overlaps, std::vector<label>& found,
                   std::vector<char>& seen) const {
        const Node& nod = nodes_[static_cast<std::size_t>(nodeI)];
        for (int oct = 0; oct < 8; ++oct) {
            const Sub s = nod.sub[static_cast<std::size_t>(oct)];
            if (s.kind == kNode) {
                if (nodes_[static_cast<std::size_t>(s.index)].bb.overlaps(searchBox))
                    findBoxIn(s.index, searchBox, overlaps, found, seen);
            } else if (s.kind == kContent) {
                if (!nod.bb.sub(oct).overlaps(searchBox)) continue;
                for (label shape : contents_[static_cast<std::size_t>(s.index)]) {
                    if (!overlaps(shape, searchBox)) continue;
                    if (static_cast<std::size_t>(shape) >= seen.size())
                        seen.resize(static_cast<std::size_t>(shape) + 1, 0);
                    if (seen[static_cast<std::size_t>(shape)]) continue;
                    seen[static_cast<std::size_t>(shape)] = 1;
                    found.push_back(shape);
                }
            }
        }
    }
    Box subBbox(label nodeI, int octant) const {
        const Node& nod = nodes_[static_cast<std::size_t>(nodeI)];
        const Sub s = nod.sub[static_cast<std::size_t>(octant)];
        if (s.kind == kNode) return nodes_[static_cast<std::size_t>(s.index)].bb;
        return nod.bb.sub(octant);
    }
    void findNode(label nodeI, const Vec3& p, label& outNode, int& outOct) const {
        for (;;) {
            const Node& nod = nodes_[static_cast<std::size_t>(nodeI)];
            const int o = nod.bb.subOctant(p);
            const Sub s = nod.sub[static_cast<std::size_t>(o)];
            if (s.kind == kNode) {
                nodeI = s.index;
                continue;
            }
            outNode = nodeI;
            outOct = o;
            return;
        }
    }
    bool walkToNeighbour(const Vec3& facePoint, int faceID, label& nodeI, int& octant) const {
        constexpr int X = 1, Y = 2, Z = 4;
        int mask = 0, wanted = 0;
        if (faceID & 1) {
            mask |= X;
            wanted |= X;
        } else if (faceID & 2)
            mask |= X;
        if (faceID & 4) {
            mask |= Y;
            wanted |= Y;
        } else if (faceID & 8)
            mask |= Y;
        if (faceID & 16) {
            mask |= Z;
            wanted |= Z;
        } else if (faceID & 32)
            mask |= Z;
        while (wanted != (octant & mask)) {
            for (int bit : {X, Y, Z}) {
                if (wanted & bit) {
                    if (octant & bit) {
                        mask &= ~bit;
                        wanted &= ~bit;
                    }
                } else {
                    if (!(octant & bit)) {
                        mask &= ~bit;
                        wanted &= ~bit;
                    }
                }
            }
            const label parentI = nodes_[static_cast<std::size_t>(nodeI)].parent;
            if (parentI == -1) return false;
            const Node& pn = nodes_[static_cast<std::size_t>(parentI)];
            int parentOct = -1;
            for (int o = 0; o < 8; ++o)
                if (pn.sub[static_cast<std::size_t>(o)].kind == kNode &&
                    pn.sub[static_cast<std::size_t>(o)].index == nodeI) {
                    parentOct = o;
                    break;
                }
            nodeI = parentI;
            octant = parentOct;
        }
        octant ^= mask;
        const Sub s = nodes_[static_cast<std::size_t>(nodeI)].sub[static_cast<std::size_t>(octant)];
        if (s.kind == kNode) findNode(s.index, facePoint, nodeI, octant);
        return true;
    }
    template <class IntersectOp>
    void traverseNode(bool findAny, const Vec3& start, const Vec3& end, label nodeI, int octant, label& index,
                      Vec3& raw, int& hitBits, double tol, IntersectOp& op) const {
        const Sub s = nodes_[static_cast<std::size_t>(nodeI)].sub[static_cast<std::size_t>(octant)];
        const Box octBb = subBbox(nodeI, octant);
        // A missed exit retries (shape tests included) with the end pushed
        // out of the box, as the recursion in indexedOctree::traverseNode.
        Vec3 e = end;
        for (;;) {
            if (s.kind == kContent) {
                const auto& indices = contents_[static_cast<std::size_t>(s.index)];
                if (findAny) {
                    for (label shapeI : indices) {
                        Vec3 pt;
                        if (op(shapeI, start, e, pt)) {
                            index = shapeI;
                            raw = pt;
                            return;
                        }
                    }
                } else {
                    Vec3 nearestPoint = e;
                    for (label shapeI : indices) {
                        Vec3 pt;
                        if (op(shapeI, start, nearestPoint, pt) && octBb.contains(pt)) {
                            nearestPoint = pt;
                            index = shapeI;
                            raw = pt;
                        }
                    }
                    if (index >= 0) return;
                }
            }
            Vec3 pt;
            if (octBb.clip(e, start - e, e, start, pt, hitBits)) {
                raw = pt;
                return;
            }
            e = octBb.pushPoint(e, false, tol);
        }
    }
    struct Sub {
        int kind = kEmpty;
        label index = -1;
    };
    struct Node {
        Box bb;
        label parent = -1;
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
                Box b{v3(std::min(mid.x, other.x), std::min(mid.y, other.y), std::min(mid.z, other.z)),
                      v3(std::max(mid.x, other.x), std::max(mid.y, other.y), std::max(mid.z, other.z))};
                if (b.overlapsSphere(sample, distSqr))
                    op(contents_[static_cast<std::size_t>(s.index)], sample, distSqr, idx);
            }
        }
    }
    std::vector<Node> nodes_;
    std::vector<std::vector<label>> contents_;
};

}  // namespace vela::utilities::octree
