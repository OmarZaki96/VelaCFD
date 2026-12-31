// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "patch_intersection.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace vela::ncc {

namespace {

const double kRootVSmall = std::sqrt(kVSmall);
const double kRootSmall = std::sqrt(kSmall);

struct BBox {
    D3 min{}, max{};
};

BBox boxOf(const std::vector<D3>& ps, const std::vector<int>& f) {
    BBox b{ps[static_cast<std::size_t>(f[0])], ps[static_cast<std::size_t>(f[0])]};
    for (std::size_t i = 1; i < f.size(); ++i) {
        const D3& p = ps[static_cast<std::size_t>(f[i])];
        b.min = {mn(b.min.x, p.x), mn(b.min.y, p.y), mn(b.min.z, p.z)};
        b.max = {mx(b.max.x, p.x), mx(b.max.y, p.y), mx(b.max.z, p.z)};
    }
    return b;
}

BBox boxOf(const std::vector<D3>& ps) {
    BBox b{ps[0], ps[0]};
    for (std::size_t i = 1; i < ps.size(); ++i) {
        const D3& p = ps[i];
        b.min = {mn(b.min.x, p.x), mn(b.min.y, p.y), mn(b.min.z, p.z)};
        b.max = {mx(b.max.x, p.x), mx(b.max.y, p.y), mx(b.max.z, p.z)};
    }
    return b;
}

bool overlaps(const BBox& a, const BBox& b) {
    return b.max.x >= a.min.x && b.min.x <= a.max.x && b.max.y >= a.min.y && b.min.y <= a.max.y && b.max.z >= a.min.z &&
           b.min.z <= a.max.z;
}

bool contains(const BBox& b, const D3& p) {
    return p.x >= b.min.x && p.x <= b.max.x && p.y >= b.min.y && p.y <= b.max.y && p.z >= b.min.z && p.z <= b.max.z;
}

// boundBox::inflate
void inflate(BBox& b, double s) {
    const double e = s * mag(b.max - b.min);
    b.min = b.min - D3{e, e, e};
    b.max = b.max + D3{e, e, e};
}

// treeBoundBox::extend: asymmetric growth
BBox extend(const BBox& bb, double s) {
    static const D3 a{(std::sqrt(5.0) + 1) / 2, std::sqrt(2.0), (std::sqrt(13.0) - 1) / 2};
    static const D3 b{a.y, a.z, a.x};
    BBox r = bb;
    const double delta = s * mag(r.max - r.min);
    const D3 da = delta * a, db = delta * b;
    r.min = r.min - D3{mx(da.x, kRootVSmall), mx(da.y, kRootVSmall), mx(da.z, kRootVSmall)};
    r.max = r.max + D3{mx(db.x, kRootVSmall), mx(db.y, kRootVSmall), mx(db.z, kRootVSmall)};
    return r;
}

// treeBoundBox::subBbox
BBox subBox(const BBox& bb, int octant) {
    const D3 mid = 0.5 * (bb.max + bb.min);
    BBox s = bb;
    if (octant & 1)
        s.min.x = mid.x;
    else
        s.max.x = mid.x;
    if (octant & 2)
        s.min.y = mid.y;
    else
        s.max.y = mid.y;
    if (octant & 4)
        s.min.z = mid.z;
    else
        s.max.z = mid.z;
    return s;
}

// treeBoundBox::posBits
int posBits(const BBox& b, const D3& p) {
    int bits = 0;
    if (p.x < b.min.x)
        bits |= 1;
    else if (p.x > b.max.x)
        bits |= 2;
    if (p.y < b.min.y)
        bits |= 4;
    else if (p.y > b.max.y)
        bits |= 8;
    if (p.z < b.min.z)
        bits |= 16;
    else if (p.z > b.max.z)
        bits |= 32;
    return bits;
}

// treeBoundBox::intersects(start, end, pt): clips the segment to the box
// face by face (at most four times), as OpenFOAM does, including its use of
// min().y() for x in the degenerate bottom case.
bool segmentHitsBox(const BBox& b, const D3& start, const D3& end) {
    const D3 vec = end - start;
    const int endBits = posBits(b, end);
    D3 pt = start;
    for (int i = 0; i < 4; ++i) {
        const int ptBits = posBits(b, pt);
        if (ptBits == 0) return true;
        if ((ptBits & endBits) != 0) return false;
        if (ptBits & 1) {
            if (std::fabs(vec.x) > kVSmall) {
                const double s = (b.min.x - start.x) / vec.x;
                pt = {b.min.x, start.y + vec.y * s, start.z + vec.z * s};
            } else {
                pt.x = b.min.x;
            }
        } else if (ptBits & 2) {
            if (std::fabs(vec.x) > kVSmall) {
                const double s = (b.max.x - start.x) / vec.x;
                pt = {b.max.x, start.y + vec.y * s, start.z + vec.z * s};
            } else {
                pt.x = b.max.x;
            }
        } else if (ptBits & 4) {
            if (std::fabs(vec.y) > kVSmall) {
                const double s = (b.min.y - start.y) / vec.y;
                pt = {start.x + vec.x * s, b.min.y, start.z + vec.z * s};
            } else {
                pt.x = b.min.y;
            }
        } else if (ptBits & 8) {
            if (std::fabs(vec.y) > kVSmall) {
                const double s = (b.max.y - start.y) / vec.y;
                pt = {start.x + vec.x * s, b.max.y, start.z + vec.z * s};
            } else {
                pt.y = b.max.y;
            }
        } else if (ptBits & 16) {
            if (std::fabs(vec.z) > kVSmall) {
                const double s = (b.min.z - start.z) / vec.z;
                pt = {start.x + vec.x * s, start.y + vec.y * s, b.min.z};
            } else {
                pt.z = b.min.z;
            }
        } else if (ptBits & 32) {
            if (std::fabs(vec.z) > kVSmall) {
                const double s = (b.max.z - start.z) / vec.z;
                pt = {start.x + vec.x * s, start.y + vec.y * s, b.max.z};
            } else {
                pt.z = b.max.z;
            }
        }
    }
    return true;
}

// triangleFuncs::intersectAxesBundle: do any of the axis-aligned box edges
// (from origins, along axis i0, of length maxLength) cross the triangle.
bool intersectAxesBundle(const D3& v0, const D3& v10, const D3& v20, int i0, const std::array<D3, 4>& origin,
                         double maxLength) {
    const int i1 = (i0 + 1) % 3, i2 = (i1 + 1) % 3;
    const double u1 = v10[i1], v1 = v10[i2], u2 = v20[i1], v2 = v20[i2];
    const double localScale = std::fabs(u1) + std::fabs(v1) + std::fabs(u2) + std::fabs(v2);
    const double det = v2 * u1 - u2 * v1;
    if (localScale < kVSmall || std::fabs(det) / localScale < kSmall) return false;
    for (const D3& p : origin) {
        const double u0 = p[i1] - v0[i1];
        const double w0 = p[i2] - v0[i2];
        double alpha = 0, beta = 0;
        bool inter = false;
        if (std::fabs(u1) < kRootVSmall) {
            beta = u0 / u2;
            if (beta >= 0 && beta <= 1) {
                alpha = (w0 - beta * v2) / v1;
                inter = alpha >= 0 && (alpha + beta) <= 1;
            }
        } else {
            beta = (w0 * u1 - u0 * v1) / det;
            if (beta >= 0 && beta <= 1) {
                alpha = (u0 - beta * u2) / u1;
                inter = alpha >= 0 && (alpha + beta) <= 1;
            }
        }
        if (inter) {
            const D3 pInter = v0 + alpha * v10 + beta * v20;
            const double s = pInter[i0] - p[i0];
            if (s >= 0 && s <= maxLength) return true;
        }
    }
    return false;
}

// triangleFuncs::intersectBb
bool triHitsBox(const D3& p0, const D3& p1, const D3& p2, const BBox& b) {
    const D3 p10 = p1 - p0, p20 = p2 - p0;
    const D3& mi = b.min;
    const D3& ma = b.max;
    const D3 c0 = mi, c1{mi.x, mi.y, ma.z}, c2{ma.x, mi.y, ma.z}, c3{ma.x, mi.y, mi.z};
    const D3 c4{mi.x, ma.y, mi.z}, c5{mi.x, ma.y, ma.z}, c7{ma.x, ma.y, mi.z};
    if (intersectAxesBundle(p0, p10, p20, 0, {c0, c1, c5, c4}, ma.x - mi.x)) return true;
    if (intersectAxesBundle(p0, p10, p20, 1, {c0, c1, c2, c3}, ma.y - mi.y)) return true;
    if (intersectAxesBundle(p0, p10, p20, 2, {c0, c3, c7, c4}, ma.z - mi.z)) return true;
    if (segmentHitsBox(b, p0, p1)) return true;
    if (segmentHitsBox(b, p1, p2)) return true;
    if (segmentHitsBox(b, p2, p0)) return true;
    return false;
}

// treeDataPrimitivePatch::overlaps(face, cube) without cached face boxes
bool faceOverlapsBox(const std::vector<D3>& ps, const std::vector<int>& f, const BBox& cube) {
    if (!overlaps(cube, boxOf(ps, f))) return false;
    for (int pi : f)
        if (contains(cube, ps[static_cast<std::size_t>(pi)])) return true;
    std::vector<D3> fps;
    fps.reserve(f.size());
    for (int pi : f) fps.push_back(ps[static_cast<std::size_t>(pi)]);
    const D3 fc = polygonCentre(fps);
    if (f.size() == 3) return triHitsBox(fps[0], fps[1], fps[2], cube);
    for (std::size_t i = 0; i < f.size(); ++i)
        if (triHitsBox(fps[i], fps[(i + 1) % f.size()], fc, cube)) return true;
    return false;
}

// HashTableCore::canonicalSize
long canonicalSize(long size) {
    if (size < 1) return 0;
    unsigned long good = static_cast<unsigned long>(size);
    if (good & (good - 1)) {
        good = 1;
        while (good < static_cast<unsigned long>(size)) good <<= 1;
    }
    return static_cast<long>(good);
}

// A labelHashSet, kept only to give its toc() order: buckets indexed by
// label & (size - 1), each a chain with new entries at its head, doubled
// when more than 0.8 full (re-inserting in iteration order).
class LabelHashOrder {
public:
    explicit LabelHashOrder(long size) { buckets_.resize(static_cast<std::size_t>(canonicalSize(size))); }
    void insert(int key) {
        if (buckets_.empty()) resize(2);
        auto& chain = buckets_[index(key)];
        for (int k : chain)
            if (k == key) return;
        chain.insert(chain.begin(), key);
        ++n_;
        if (static_cast<double>(n_) / static_cast<double>(buckets_.size()) > 0.8)
            resize(2 * static_cast<long>(buckets_.size()));
    }
    std::vector<int> toc() const {
        std::vector<int> r;
        r.reserve(static_cast<std::size_t>(n_));
        for (const auto& c : buckets_) r.insert(r.end(), c.begin(), c.end());
        return r;
    }

private:
    std::size_t index(int key) const {
        return static_cast<std::size_t>(static_cast<unsigned>(key) & static_cast<unsigned>(buckets_.size() - 1));
    }
    void resize(long sz) {
        const long newSize = canonicalSize(sz);
        if (newSize == static_cast<long>(buckets_.size())) return;
        const std::vector<int> keys = toc();
        buckets_.assign(static_cast<std::size_t>(newSize), {});
        for (int k : keys) {
            auto& chain = buckets_[index(k)];
            chain.insert(chain.begin(), k);
        }
    }
    std::vector<std::vector<int>> buckets_;
    long n_ = 0;
};

// indexedOctree over the faces of a patch (built as OpenFOAM builds it:
// level-by-level splitting of leaves holding more than leafRatio faces
// while the duplicity stays below the limit), for findBox's visiting order.
class FaceTree {
public:
    FaceTree(const NccPatch& p, const BBox& bb) : p_(p) {
        const int n = p.size();
        if (n == 0) return;
        std::vector<int> all(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) all[static_cast<std::size_t>(i)] = i;
        contents_.push_back(std::move(all));
        nodes_.push_back(divide(bb, 0));
        for (int nLevels = 1; nLevels < 8; ++nLevels) {
            std::size_t nEntries = 0;
            for (const auto& c : contents_) nEntries += c.size();
            if (static_cast<double>(nEntries) > 3.0 * n) break;
            const std::size_t nOld = nodes_.size();
            for (std::size_t ni = 0; ni < nOld; ++ni)
                for (int o = 0; o < 8; ++o) {
                    const Sub s = nodes_[ni].sub[static_cast<std::size_t>(o)];
                    if (s.kind != kContent || contents_[static_cast<std::size_t>(s.index)].size() <= 10) continue;
                    Node child = divide(subBox(nodes_[ni].bb, o), s.index);
                    nodes_.push_back(child);
                    nodes_[ni].sub[static_cast<std::size_t>(o)] = Sub{kNode, static_cast<int>(nodes_.size() - 1)};
                }
            if (nodes_.size() == nOld) break;
        }
    }
    // The faces overlapping box, in labelHashSet::toc order.
    std::vector<int> findBox(const BBox& box) const {
        LabelHashOrder set(p_.size() / 100);
        if (!nodes_.empty()) findBox(0, box, set);
        return set.toc();
    }

private:
    enum { kEmpty = 0, kNode = 1, kContent = 2 };
    struct Sub {
        int kind = kEmpty, index = -1;
    };
    struct Node {
        BBox bb;
        std::array<Sub, 8> sub{};
    };
    bool shapeOverlaps(int facei, const BBox& b) const {
        return faceOverlapsBox(p_.points, p_.faces[static_cast<std::size_t>(facei)], b);
    }
    Node divide(const BBox& bb, int contentI) {
        if (bb.min.x >= bb.max.x || bb.min.y >= bb.max.y || bb.min.z >= bb.max.z)
            throw std::runtime_error("non-conformal intersection: badly formed octree box");
        Node nod;
        nod.bb = bb;
        std::array<std::vector<int>, 8> parts;
        std::array<BBox, 8> subs;
        for (int o = 0; o < 8; ++o) subs[static_cast<std::size_t>(o)] = subBox(bb, o);
        for (int s : contents_[static_cast<std::size_t>(contentI)])
            for (int o = 0; o < 8; ++o)
                if (shapeOverlaps(s, subs[static_cast<std::size_t>(o)]))
                    parts[static_cast<std::size_t>(o)].push_back(s);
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
                nod.sub[static_cast<std::size_t>(o)] = Sub{kContent, static_cast<int>(contents_.size() - 1)};
            }
        }
        return nod;
    }
    void findBox(int nodeI, const BBox& box, LabelHashOrder& set) const {
        const Node& nod = nodes_[static_cast<std::size_t>(nodeI)];
        for (int o = 0; o < 8; ++o) {
            const Sub s = nod.sub[static_cast<std::size_t>(o)];
            if (s.kind == kNode) {
                if (overlaps(nodes_[static_cast<std::size_t>(s.index)].bb, box)) findBox(s.index, box, set);
            } else if (s.kind == kContent) {
                if (!overlaps(subBox(nod.bb, o), box)) continue;
                for (int f : contents_[static_cast<std::size_t>(s.index)])
                    if (shapeOverlaps(f, box)) set.insert(f);
            }
        }
    }
    const NccPatch& p_;
    std::vector<Node> nodes_;
    std::vector<std::vector<int>> contents_;
};

std::array<int, 2> faceEdge(const std::vector<int>& f, std::size_t i) { return {f[i], f[(i + 1) % f.size()]}; }

// edge::compare: 1 same direction, -1 opposite, 0 different edges
int edgeCompare(const std::array<int, 2>& a, const std::array<int, 2>& b) {
    if (a[0] == b[0] && a[1] == b[1]) return 1;
    if (a[0] == b[1] && a[1] == b[0]) return -1;
    return 0;
}

bool sameEdge(const std::array<int, 2>& a, const std::array<int, 2>& b) { return edgeCompare(a, b) != 0; }

}  // namespace

NccPatch NccPatch::build(const std::vector<std::vector<int>>& meshFaces, const std::vector<D3>& allPoints) {
    NccPatch p;
    std::unordered_map<int, int> marked;
    p.faces.resize(meshFaces.size());
    for (std::size_t f = 0; f < meshFaces.size(); ++f) {
        for (int mp : meshFaces[f]) {
            auto it = marked.find(mp);
            if (it == marked.end()) {
                it = marked.emplace(mp, static_cast<int>(p.meshPoints.size())).first;
                p.meshPoints.push_back(mp);
            }
            p.faces[f].push_back(it->second);
        }
    }
    for (int mp : p.meshPoints) p.points.push_back(allPoints[static_cast<std::size_t>(mp)]);
    const std::size_t nf = p.faces.size();
    p.pointFaces.assign(p.points.size(), {});
    for (std::size_t f = 0; f < nf; ++f)
        for (int pi : p.faces[f]) p.pointFaces[static_cast<std::size_t>(pi)].push_back(static_cast<int>(f));

    // PrimitivePatch::calcAddressing
    p.faceEdges.assign(nf, {});
    std::vector<std::vector<std::array<int, 2>>> faceIntoEdges(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        for (std::size_t i = 0; i < p.faces[f].size(); ++i) faceIntoEdges[f].push_back(faceEdge(p.faces[f], i));
        p.faceEdges[f].assign(p.faces[f].size(), -1);
    }
    for (std::size_t f = 0; f < nf; ++f) {
        const auto& curEdges = faceIntoEdges[f];
        const std::size_t n = curEdges.size();
        std::vector<std::vector<int>> neiFaces(n), edgeOfNeiFace(n);
        int nNeighbours = 0;
        for (std::size_t ei = 0; ei < n; ++ei) {
            if (p.faceEdges[f][ei] >= 0) continue;
            bool found = false;
            const auto& e = curEdges[ei];
            for (int nei : p.pointFaces[static_cast<std::size_t>(e[0])]) {
                if (nei <= static_cast<int>(f)) continue;
                const auto& search = faceIntoEdges[static_cast<std::size_t>(nei)];
                for (std::size_t nj = 0; nj < search.size(); ++nj)
                    if (sameEdge(search[nj], e)) {
                        found = true;
                        neiFaces[ei].push_back(nei);
                        edgeOfNeiFace[ei].push_back(static_cast<int>(nj));
                    }
            }
            if (found) ++nNeighbours;
        }
        for (int s = 0; s < nNeighbours; ++s) {
            int nextNei = -1;
            int minNei = static_cast<int>(nf);
            for (std::size_t k = 0; k < n; ++k)
                if (!neiFaces[k].empty() && neiFaces[k][0] < minNei) {
                    nextNei = static_cast<int>(k);
                    minNei = neiFaces[k][0];
                }
            if (nextNei < 0) throw std::runtime_error("non-conformal patch: error in internal edge insertion");
            const int ne = static_cast<int>(p.edges.size());
            p.edges.push_back(curEdges[static_cast<std::size_t>(nextNei)]);
            p.faceEdges[f][static_cast<std::size_t>(nextNei)] = ne;
            std::vector<int> ef{static_cast<int>(f)};
            auto& cnf = neiFaces[static_cast<std::size_t>(nextNei)];
            auto& eonf = edgeOfNeiFace[static_cast<std::size_t>(nextNei)];
            for (std::size_t k = 0; k < cnf.size(); ++k) {
                p.faceEdges[static_cast<std::size_t>(cnf[k])][static_cast<std::size_t>(eonf[k])] = ne;
                ef.push_back(cnf[k]);
            }
            p.edgeFaces.push_back(std::move(ef));
            cnf.clear();
            eonf.clear();
        }
    }
    p.nInternalEdges = static_cast<int>(p.edges.size());
    for (std::size_t f = 0; f < nf; ++f)
        for (std::size_t ei = 0; ei < p.faceEdges[f].size(); ++ei)
            if (p.faceEdges[f][ei] < 0) {
                p.faceEdges[f][ei] = static_cast<int>(p.edges.size());
                p.edges.push_back(faceIntoEdges[f][ei]);
                p.edgeFaces.push_back({static_cast<int>(f)});
            }

    for (std::size_t f = 0; f < nf; ++f) {
        std::vector<D3> fps;
        for (int pi : p.faces[f]) fps.push_back(p.points[static_cast<std::size_t>(pi)]);
        p.faceAreas.push_back(polygonArea(fps));
        p.faceCentres.push_back(polygonCentre(fps));
        p.faceNormals.push_back(normalised(p.faceAreas.back()));
    }
    return p;
}

// intersection::srcBoxStatic: the face swept half a face length either
// way along the point normals.
PatchIntersection::Box PatchIntersection::srcFaceBox(const std::vector<int>& f, const std::vector<D3>& ps,
                                                     const std::vector<D3>& ns) {
    thread_local std::vector<D3> fps, sw;
    fps.clear();
    for (int pi : f) fps.push_back(ps[static_cast<std::size_t>(pi)]);
    const double l = std::sqrt(mag(polygonArea(fps)));
    sw.clear();
    for (int pi : f) {
        const D3& p = ps[static_cast<std::size_t>(pi)];
        const D3& n = ns[static_cast<std::size_t>(pi)];
        sw.push_back(p - l / 2 * n);
        sw.push_back(p + l / 2 * n);
    }
    const BBox b = boxOf(sw);
    return {b.min, b.max};
}

void PatchIntersection::update(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt) {
    nCouples_ = 0;
    srcLocalTgtFaces_.assign(static_cast<std::size_t>(src.size()), {});
    tgtLocalSrcFaces_.assign(static_cast<std::size_t>(tgt.size()), {});
    srcCouples_.assign(static_cast<std::size_t>(src.size()), {});
    tgtCouples_.assign(static_cast<std::size_t>(tgt.size()), {});
    srcEdgeParts_.clear();
    for (const auto& e : src.edges)
        srcEdgeParts_.push_back(
            Part{{}, 0.5 * (src.points[static_cast<std::size_t>(e[0])] + src.points[static_cast<std::size_t>(e[1])])});
    srcErrorParts_.clear();
    for (const D3& c : src.faceCentres) srcErrorParts_.push_back(Part{{}, c});
    srcTriPoints_.assign(static_cast<std::size_t>(src.size()), {});
    srcTriFaceEdges_.assign(static_cast<std::size_t>(src.size()), {});
    tgtTriPoints_.assign(static_cast<std::size_t>(tgt.size()), {});
    tgtTriFaceEdges_.assign(static_cast<std::size_t>(tgt.size()), {});
    srcFaceEdgeParts_.assign(static_cast<std::size_t>(src.size()), {});
    for (int f = 0; f < src.size(); ++f)
        for (int e : src.faceEdges[static_cast<std::size_t>(f)])
            srcFaceEdgeParts_[static_cast<std::size_t>(f)].push_back(srcEdgeParts_[static_cast<std::size_t>(e)]);
    if (src.size() == 0 || tgt.size() == 0) {
        finalise(src, tgt);
        return;
    }

    // srcBox / tgtBox of the whole patches, inflated by rootSmall
    BBox sb{}, tb{};
    {
        bool first = true;
        srcFaceBoxes_.resize(static_cast<std::size_t>(src.size()));
        for (int f = 0; f < src.size(); ++f) {
            const Box b = srcFaceBoxes_[static_cast<std::size_t>(f)] =
                srcFaceBox(src.faces[static_cast<std::size_t>(f)], src.points, ns);
            if (first) {
                sb = {b.min, b.max};
                first = false;
            } else {
                sb.min = {mn(sb.min.x, b.min.x), mn(sb.min.y, b.min.y), mn(sb.min.z, b.min.z)};
                sb.max = {mx(sb.max.x, b.max.x), mx(sb.max.y, b.max.y), mx(sb.max.z, b.max.z)};
            }
        }
        first = true;
        for (int f = 0; f < tgt.size(); ++f) {
            const BBox b = boxOf(tgt.points, tgt.faces[static_cast<std::size_t>(f)]);
            if (first) {
                tb = b;
                first = false;
            } else {
                tb.min = {mn(tb.min.x, b.min.x), mn(tb.min.y, b.min.y), mn(tb.min.z, b.min.z)};
                tb.max = {mx(tb.max.x, b.max.x), mx(tb.max.y, b.max.y), mx(tb.max.z, b.max.z)};
            }
        }
        inflate(sb, kRootSmall);
        inflate(tb, kRootSmall);
    }
    if (overlaps(sb, tb)) intersectPatches(src, ns, tgt);
    finalise(src, tgt);
}

void PatchIntersection::intersectPatches(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt) {
    const FaceTree tgtTree(tgt, extend(boxOf(tgt.points), 1e-4));
    const std::size_t nSrc = static_cast<std::size_t>(src.size()), nTgt = static_cast<std::size_t>(tgt.size());
    std::vector<int> srcFaceComplete(nSrc, 0), tgtFaceComplete(nTgt, 0);
    std::vector<char> srcFaceQueued(nSrc, 0), tgtFaceQueued(nTgt, 0);
    std::vector<char> srcFaceVisited(nSrc, 0), tgtFaceVisited(nTgt, 0);
    int srcFacei = 0;
    while (srcFacei < src.size() && srcFacei != -1) {
        srcFaceComplete[static_cast<std::size_t>(srcFacei)] = 2;
        const Box& b = srcFaceBoxes_[static_cast<std::size_t>(srcFacei)];
        const std::vector<int> seeds = tgtTree.findBox(BBox{b.min, b.max});
        if (!seeds.empty()) {
            std::vector<std::array<int, 2>> srcQueue, tgtQueue;
            for (int t : seeds) {
                srcQueue.push_back({srcFacei, t});
                tgtQueue.push_back({t, srcFacei});
            }
            while (true) {
                tgtQueue.clear();
                intersectPatchQueue(src, ns, tgt, true, srcQueue, srcFaceComplete, tgtQueue, tgtFaceComplete,
                                    tgtFaceQueued, tgtFaceVisited);
                if (tgtQueue.empty()) break;
                srcQueue.clear();
                intersectPatchQueue(src, ns, tgt, false, tgtQueue, tgtFaceComplete, srcQueue, srcFaceComplete,
                                    srcFaceQueued, srcFaceVisited);
                if (srcQueue.empty()) break;
            }
        }
        // findNotIndex(srcFaceComplete, 2, srcFacei)
        int next = -1;
        for (int i = srcFacei; i < src.size(); ++i)
            if (srcFaceComplete[static_cast<std::size_t>(i)] != 2) {
                next = i;
                break;
            }
        srcFacei = next;
    }
}

int PatchIntersection::intersectPatchQueue(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt,
                                           bool isSrc, const std::vector<std::array<int, 2>>& queue,
                                           std::vector<int>& faceComplete, std::vector<std::array<int, 2>>& otherQueue,
                                           const std::vector<int>& otherFaceComplete,
                                           std::vector<char>& otherFaceQueued, std::vector<char>& otherFaceVisited) {
    const NccPatch& other = isSrc ? tgt : src;
    std::vector<int> otherQueuedFaces;
    int nFaceComplete = 0;
    for (const auto& q : queue) {
        const int facei = q[0], otherFacei = q[1];
        std::vector<int>& current = frontCurrent_;
        std::vector<int>& visited = frontVisited_;
        std::vector<int>& next = frontNext_;
        current.assign(1, otherFacei);
        visited.assign(1, otherFacei);
        otherFaceVisited[static_cast<std::size_t>(otherFacei)] = 1;
        bool perimeterReached = false;
        while (!current.empty()) {
            next.clear();
            for (int otherFacej : current) {
                if (!findOrIntersectFaces(src, ns, tgt, isSrc ? facei : otherFacej, isSrc ? otherFacej : facei))
                    continue;
                for (int pj : other.faces[static_cast<std::size_t>(otherFacej)])
                    for (int fk : other.pointFaces[static_cast<std::size_t>(pj)])
                        if (!otherFaceVisited[static_cast<std::size_t>(fk)]) {
                            otherFaceVisited[static_cast<std::size_t>(fk)] = 1;
                            visited.push_back(fk);
                            next.push_back(fk);
                        }
                for (int e : other.faceEdges[static_cast<std::size_t>(otherFacej)])
                    if (other.edgeFaces[static_cast<std::size_t>(e)].size() != 2) perimeterReached = true;
                if (otherFaceComplete[static_cast<std::size_t>(otherFacej)] == 0 &&
                    !otherFaceQueued[static_cast<std::size_t>(otherFacej)]) {
                    otherFaceQueued[static_cast<std::size_t>(otherFacej)] = 1;
                    otherQueuedFaces.push_back(otherFacej);
                    otherQueue.push_back({otherFacej, facei});
                }
            }
            current.swap(next);
        }
        for (int v : visited) otherFaceVisited[static_cast<std::size_t>(v)] = 0;
        int& fc = faceComplete[static_cast<std::size_t>(facei)];
        nFaceComplete -= fc == 2;
        fc = std::max(fc, perimeterReached ? 1 : 2);
        nFaceComplete += fc == 2;
    }
    for (int f : otherQueuedFaces) otherFaceQueued[static_cast<std::size_t>(f)] = 0;
    return nFaceComplete;
}

bool PatchIntersection::findOrIntersectFaces(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt,
                                             int srcFacei, int tgtFacei) {
    for (int t : srcLocalTgtFaces_[static_cast<std::size_t>(srcFacei)])
        if (t == tgtFacei) return true;
    for (int s : tgtLocalSrcFaces_[static_cast<std::size_t>(tgtFacei)])
        if (s == srcFacei) return true;
    return intersectFaces(src, ns, tgt, srcFacei, tgtFacei);
}

bool PatchIntersection::intersectFaces(const NccPatch& src, const std::vector<D3>& ns, const NccPatch& tgt,
                                       int srcFacei, int tgtFacei) {
    const auto& srcFace = src.faces[static_cast<std::size_t>(srcFacei)];
    const auto& tgtFace = tgt.faces[static_cast<std::size_t>(tgtFacei)];
    const Box& sbox = srcFaceBoxes_[static_cast<std::size_t>(srcFacei)];
    if (!overlaps(BBox{sbox.min, sbox.max}, boxOf(tgt.points, tgtFace))) return false;
    if (rays_) {
        // rays::intersectFaces: the boxes' overlap is the pair.
        srcLocalTgtFaces_[static_cast<std::size_t>(srcFacei)].push_back(tgtFacei);
        tgtLocalSrcFaces_[static_cast<std::size_t>(tgtFacei)].push_back(srcFacei);
        return true;
    }

    auto triangulate = [&](const NccPatch& p, const std::vector<int>& f, std::vector<std::array<int, 3>>& tps,
                           std::vector<std::array<int, 3>>& tes) {
        std::vector<D3> fps;
        for (int pi : f) fps.push_back(p.points[static_cast<std::size_t>(pi)]);
        triEngine_.triangulate(fps);
        tps.clear();
        for (const auto& t : triEngine_.triPoints())
            tps.push_back({f[static_cast<std::size_t>(t[0])], f[static_cast<std::size_t>(t[1])],
                           f[static_cast<std::size_t>(t[2])]});
        tes = triEngine_.triEdges();
    };
    auto& srcTris = srcTriPoints_[static_cast<std::size_t>(srcFacei)];
    auto& srcTriEdges = srcTriFaceEdges_[static_cast<std::size_t>(srcFacei)];
    if (srcTris.empty()) triangulate(src, srcFace, srcTris, srcTriEdges);
    auto& tgtTris = tgtTriPoints_[static_cast<std::size_t>(tgtFacei)];
    auto& tgtTriEdges = tgtTriFaceEdges_[static_cast<std::size_t>(tgtFacei)];
    if (tgtTris.empty()) triangulate(tgt, tgtFace, tgtTris, tgtTriEdges);

    const int nSrcFaceEdges = static_cast<int>(srcFace.size());
    const int nTgtFaceEdges = static_cast<int>(tgtFace.size());
    bool srcCouples = false, tgtCouples = false;
    Couple srcCouple, tgtCouple;
    srcFaceEdgePart_.assign(srcFace.size(), Part{});
    for (std::size_t i = 0; i < srcFace.size(); ++i) {
        const auto e = faceEdge(srcFace, i);
        srcFaceEdgePart_[i] =
            Part{{}, 0.5 * (src.points[static_cast<std::size_t>(e[0])] + src.points[static_cast<std::size_t>(e[1])])};
    }
    tgtFaceEdgePart_.assign(tgtFace.size(), Part{});
    for (std::size_t i = 0; i < tgtFace.size(); ++i) {
        const auto e = faceEdge(tgtFace, i);
        tgtFaceEdgePart_[i] =
            Part{{}, 0.5 * (tgt.points[static_cast<std::size_t>(e[0])] + tgt.points[static_cast<std::size_t>(e[1])])};
    }
    Part errorPart{{}, src.faceCentres[static_cast<std::size_t>(srcFacei)]};
    const double srcMagA = mag(src.faceAreas[static_cast<std::size_t>(srcFacei)]);
    const double tgtMagA = mag(tgt.faceAreas[static_cast<std::size_t>(tgtFacei)]);

    bool anyCouples = false;
    for (std::size_t si = 0; si < srcTris.size(); ++si) {
        const auto& sT = srcTris[si];
        const Tri srcPs{src.points[static_cast<std::size_t>(sT[0])], src.points[static_cast<std::size_t>(sT[1])],
                        src.points[static_cast<std::size_t>(sT[2])]};
        const Tri srcNs{ns[static_cast<std::size_t>(sT[0])], ns[static_cast<std::size_t>(sT[1])],
                        ns[static_cast<std::size_t>(sT[2])]};
        for (std::size_t ti = 0; ti < tgtTris.size(); ++ti) {
            std::array<int, 3> tT = tgtTris[ti];
            if (reverse_) tT = {tT[0], tT[2], tT[1]};  // face::reverseFace keeps the first point
            const Tri tgtPs{tgt.points[static_cast<std::size_t>(tT[0])], tgt.points[static_cast<std::size_t>(tT[1])],
                            tgt.points[static_cast<std::size_t>(tT[2])]};
            intersectTris(srcPs, srcNs, {-1, -1, -1}, tgtPs, {-1, -1, -1}, ictSrcPoints_, ictSrcPointNormals_,
                          ictTgtPoints_, ictPointLocations_);
            if (ictPointLocations_.empty()) continue;
            anyCouples = true;
            const Part ictSrcPart = polygonPart(ictSrcPoints_);
            const Part ictTgtPart = polygonPart(ictTgtPoints_);
            if (mag(ictSrcPart.area) < kSmall * srcMagA || mag(ictTgtPart.area) < kSmall * tgtMagA) continue;
            srcCouples = tgtCouples = true;
            srcCouple += ictSrcPart;
            srcCouple.nbr += ictTgtPart;
            if (reverse_) {
                tgtCouple += ictTgtPart;
                tgtCouple.nbr += ictSrcPart;
            } else {
                tgtCouple -= ictTgtPart;
                tgtCouple.nbr -= ictSrcPart;
            }
            const std::size_t n = ictPointLocations_.size();
            for (std::size_t i0 = 0; i0 < n; ++i0) {
                const std::size_t i1 = (i0 + 1) % n;
                const TriLocation l0 = ictPointLocations_[i0], l1 = ictPointLocations_[i1];
                const std::array<D3, 4> quad{ictSrcPoints_[i0], ictSrcPoints_[i1], ictTgtPoints_[i1],
                                             ictTgtPoints_[i0]};
                const Part ictEdgePart = polygonPart(quad);
                if (l0.isSrcNotTgtPoint() || l1.isSrcNotTgtPoint() ||
                    (l0.isIntersection() && l1.isIntersection() && l0.srcEdgei() == l1.srcEdgei())) {
                    const int srcEi = l0.isSrcPoint()   ? l0.srcPointi()
                                      : l1.isSrcPoint() ? (l1.srcPointi() + 2) % 3
                                                        : l0.srcEdgei();
                    const int fe = srcTriEdges[si][static_cast<std::size_t>(srcEi)];
                    if (fe < nSrcFaceEdges)
                        srcFaceEdgePart_[static_cast<std::size_t>(fe)] += ictEdgePart;
                    else
                        errorPart += ictEdgePart;
                } else if (l0.isTgtNotSrcPoint() || l1.isTgtNotSrcPoint() ||
                           (l0.isIntersection() && l1.isIntersection() && l0.tgtEdgei() == l1.tgtEdgei())) {
                    const int tgtEi = l0.isTgtPoint()   ? (l0.tgtPointi() + 2) % 3
                                      : l1.isTgtPoint() ? l1.tgtPointi()
                                                        : l0.tgtEdgei();
                    const int fe = tgtTriEdges[ti][static_cast<std::size_t>(reverse_ ? 2 - tgtEi : tgtEi)];
                    if (fe < nTgtFaceEdges)
                        tgtFaceEdgePart_[static_cast<std::size_t>(fe)] += reverse_ ? ictEdgePart : -ictEdgePart;
                    else
                        errorPart += ictEdgePart;
                } else {
                    throw std::runtime_error(
                        "non-conformal intersection: unrecognised intersection topology between "
                        "source face " +
                        std::to_string(srcFacei) + " and target face " + std::to_string(tgtFacei));
                }
            }
        }
    }
    if (srcCouples) {
        srcLocalTgtFaces_[static_cast<std::size_t>(srcFacei)].push_back(tgtFacei);
        srcCouples_[static_cast<std::size_t>(srcFacei)].push_back(srcCouple);
    }
    if (anyCouples) {
        auto& fep = srcFaceEdgeParts_[static_cast<std::size_t>(srcFacei)];
        for (std::size_t i = 0; i < fep.size(); ++i) fep[i] += srcFaceEdgePart_[i];
        Part tgtSum;  // sum(tgtFaceEdgePart_) from Zero
        for (const Part& p : tgtFaceEdgePart_) tgtSum += p;
        srcErrorParts_[static_cast<std::size_t>(srcFacei)] += reverse_ ? tgtSum : -tgtSum;
        srcErrorParts_[static_cast<std::size_t>(srcFacei)] += errorPart;
    }
    if (tgtCouples) {
        tgtLocalSrcFaces_[static_cast<std::size_t>(tgtFacei)].push_back(srcFacei);
        tgtCouples_[static_cast<std::size_t>(tgtFacei)].push_back(tgtCouple);
    }
    return anyCouples;
}

void PatchIntersection::finalise(const NccPatch& src, const NccPatch& tgt) {
    nCouples_ = 0;
    for (const auto& l : srcLocalTgtFaces_) nCouples_ += static_cast<int>(l.size());
    for (const auto& l : tgtLocalSrcFaces_) nCouples_ += static_cast<int>(l.size());

    const std::size_t nEdges = src.edges.size();
    std::vector<int> nParts(nEdges, 0);
    auto faceEdgeSign = [&](std::size_t e, int f, std::size_t& fei) {
        const auto& fes = src.faceEdges[static_cast<std::size_t>(f)];
        fei = static_cast<std::size_t>(std::find(fes.begin(), fes.end(), static_cast<int>(e)) - fes.begin());
        return edgeCompare(src.edges[e], faceEdge(src.faces[static_cast<std::size_t>(f)], fei));
    };
    for (std::size_t e = 0; e < nEdges; ++e) {
        srcEdgeParts_[e] = Part{};
        for (int f : src.edgeFaces[e]) {
            std::size_t fei = 0;
            const int sign = faceEdgeSign(e, f, fei);
            if (sign > 0)
                srcEdgeParts_[e] += srcFaceEdgeParts_[static_cast<std::size_t>(f)][fei];
            else
                srcEdgeParts_[e] -= srcFaceEdgeParts_[static_cast<std::size_t>(f)][fei];
            ++nParts[e];
        }
    }
    for (std::size_t e = 0; e < nEdges; ++e) srcEdgeParts_[e].area = srcEdgeParts_[e].area / double(nParts[e]);
    for (std::size_t e = 0; e < nEdges; ++e) {
        for (int f : src.edgeFaces[e]) {
            std::size_t fei = 0;
            const int sign = faceEdgeSign(e, f, fei);
            Part& err = srcErrorParts_[static_cast<std::size_t>(f)];
            if (sign > 0)
                err -= srcEdgeParts_[e];
            else
                err += srcEdgeParts_[e];
            err += srcFaceEdgeParts_[static_cast<std::size_t>(f)][fei];
        }
    }

    auto coverage = [](const NccPatch& p, const std::vector<std::vector<Couple>>& couples, std::vector<double>& cov) {
        cov.assign(static_cast<std::size_t>(p.size()), 0.0);
        for (std::size_t f = 0; f < cov.size(); ++f) {
            D3 a{};
            for (const Couple& c : couples[f]) a += c.area;
            cov[f] = mag(a) / mag(p.faceAreas[f]);
        }
    };
    coverage(src, srcCouples_, srcCoverage_);
    coverage(tgt, tgtCouples_, tgtCoverage_);

    srcTriPoints_.clear();
    srcTriFaceEdges_.clear();
    tgtTriPoints_.clear();
    tgtTriFaceEdges_.clear();
    srcFaceEdgeParts_.clear();
}

}  // namespace vela::ncc
