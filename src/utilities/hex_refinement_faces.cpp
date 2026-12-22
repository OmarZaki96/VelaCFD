// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "hex_refinement_faces.hpp"

#include <algorithm>
#include <iterator>
#include <map>
#include <stdexcept>

namespace vela::utilities {

// OpenFOAM's vertex order for the 12 new internal faces of each refined
// cell (hexRef8::createInternalFaces / storeMidPointInfo): the cell's faces
// in cells() order (owned, then neighbour faces, each ascending); on each
// face every anchor (point of level <= the cell's) walks forward and back
// to its edge mid point (the new point splitting the edge to the next
// anchor, or the existing point of the next level). A face is made when
// its edge mid has both anchors and both face mids: (faceMid, edgeMid,
// otherFaceMid, cellMid), or from otherFaceMid when the walk direction does
// not match the face's owner, each edge between them that is split now
// getting its mid point; flipped (first vertex kept) when the second
// anchor's child is the lower cell. Children are numbered by ascending
// anchor label.
std::vector<label> orderHexRefinementFaces(const PolyMesh& oldMesh, const std::vector<label>& oldPointLevel,
                                           const std::vector<label>& oldCellLevel, const std::vector<label>& refinedIn,
                                           PolyMesh& m) {
    std::vector<label> refined = refinedIn;
    std::sort(refined.begin(), refined.end());
    const label nOldPoints = oldMesh.nPoints();
    auto level = [&](label p) { return oldPointLevel[static_cast<std::size_t>(p)]; };
    // Point neighbours in the new mesh (sorted, compressed rows).
    const std::size_t nPts = static_cast<std::size_t>(m.nPoints());
    std::vector<std::size_t> nbrStart(nPts + 1, 0);
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        for (label i = 0; i < n; ++i) {
            ++nbrStart[static_cast<std::size_t>(v[i]) + 1];
            ++nbrStart[static_cast<std::size_t>(v[(i + 1) % n]) + 1];
        }
    }
    for (std::size_t p = 0; p < nPts; ++p) nbrStart[p + 1] += nbrStart[p];
    std::vector<label> nbrList(nbrStart[nPts]);
    {
        std::vector<std::size_t> fill(nbrStart.begin(), nbrStart.end() - 1);
        for (label f = 0; f < m.nFaces(); ++f) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            for (label i = 0; i < n; ++i) {
                const label a = v[i], b = v[(i + 1) % n];
                nbrList[fill[static_cast<std::size_t>(a)]++] = b;
                nbrList[fill[static_cast<std::size_t>(b)]++] = a;
            }
        }
    }
    {
        std::size_t out = 0;
        for (std::size_t p = 0; p < nPts; ++p) {
            const auto b = nbrList.begin() + static_cast<std::ptrdiff_t>(nbrStart[p]);
            const auto e = nbrList.begin() + static_cast<std::ptrdiff_t>(nbrStart[p + 1]);
            std::sort(b, e);
            const auto u = std::unique(b, e);
            nbrStart[p] = out;
            out = static_cast<std::size_t>(std::copy(b, u, nbrList.begin() + static_cast<std::ptrdiff_t>(out)) -
                                           nbrList.begin());
        }
        nbrStart[nPts] = out;
        nbrList.resize(out);
        nbrList.shrink_to_fit();
    }
    const auto nbrBegin = [&](label p) {
        return nbrList.begin() + static_cast<std::ptrdiff_t>(nbrStart[static_cast<std::size_t>(p)]);
    };
    const auto nbrEnd = [&](label p) {
        return nbrList.begin() + static_cast<std::ptrdiff_t>(nbrStart[static_cast<std::size_t>(p) + 1]);
    };
    auto common = [&](label a, label b) {
        std::vector<label> out;
        std::set_intersection(nbrBegin(a), nbrEnd(a), nbrBegin(b), nbrEnd(b), std::back_inserter(out));
        return out;
    };
    // The new point splitting old edge (a, b), or -1.
    auto edgeSplit = [&](label a, label b) {
        if (std::binary_search(nbrBegin(a), nbrEnd(a), b)) return label(-1);
        for (label p : common(a, b))
            if (p >= nOldPoints) return p;
        return label(-1);
    };
    // Old cells() order.
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(oldMesh.nCells));
    for (label f = 0; f < oldMesh.nFaces(); ++f) cellFaces[static_cast<std::size_t>(oldMesh.owner[f])].push_back(f);
    for (label f = 0; f < oldMesh.nInternalFaces(); ++f)
        cellFaces[static_cast<std::size_t>(oldMesh.neighbour[f])].push_back(f);
    // The new internal faces of each refined cell: the internal faces
    // through its centre (the first new points, by cell).
    const label nRefined = static_cast<label>(refined.size());
    std::vector<std::size_t> midStart(refined.size() + 1, 0);
    const auto centreOf = [&](label f) {
        const label* v = m.face(f);
        for (label i = 0; i < m.faceSize(f); ++i)
            if (v[i] >= nOldPoints && v[i] < nOldPoints + nRefined) return v[i] - nOldPoints;
        return label(-1);
    };
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label r = centreOf(f);
        if (r >= 0) ++midStart[static_cast<std::size_t>(r) + 1];
    }
    for (std::size_t r = 0; r < refined.size(); ++r) midStart[r + 1] += midStart[r];
    std::vector<label> midFaces(midStart.back());
    {
        std::vector<std::size_t> fill(midStart.begin(), midStart.end() - 1);
        for (label f = 0; f < m.nInternalFaces(); ++f) {
            const label r = centreOf(f);
            if (r >= 0) midFaces[fill[static_cast<std::size_t>(r)]++] = f;
        }
    }
    // The internal face of refined cell r with these (sorted) vertices.
    std::vector<label> sortedVerts;
    const auto findFace = [&](std::size_t r, const std::vector<label>& k) {
        label found = -1;
        for (std::size_t i = midStart[r]; i < midStart[r + 1]; ++i) {
            const label g = midFaces[i];
            sortedVerts.assign(m.face(g), m.face(g) + m.faceSize(g));
            std::sort(sortedVerts.begin(), sortedVerts.end());
            if (sortedVerts == k) found = g;
        }
        return found;
    };
    std::vector<label> cellMids;
    for (std::size_t r = 0; r < refined.size(); ++r) {
        const label c = refined[r];
        const label cLevel = oldCellLevel[static_cast<std::size_t>(c)];
        // Cell centres are the first new points, by cell.
        const label cellMid = nOldPoints + static_cast<label>(r);
        cellMids.push_back(cellMid);
        const auto& cf = cellFaces[static_cast<std::size_t>(c)];
        auto faceVerts = [&](label f) {
            return std::vector<label>(oldMesh.face(f), oldMesh.face(f) + oldMesh.faceSize(f));
        };
        // Walks from fp in the given direction to the first point of `want`.
        auto findLevel = [&](const std::vector<label>& fv, label fp, bool forward, label want) {
            const label n = static_cast<label>(fv.size());
            for (label i = 0; i < n; ++i) {
                if (level(fv[static_cast<std::size_t>(fp)]) == want) return fp;
                fp = forward ? (fp + 1) % n : (fp + n - 1) % n;
            }
            throw std::runtime_error("hexRef8 face order: no point of the wanted level");
        };
        // Edge mid of anchor fp0 walking forward/backward.
        auto edgeMidOf = [&](const std::vector<label>& fv, label fp0, bool forward) {
            const label n = static_cast<label>(fv.size());
            const label fp1 = forward ? (fp0 + 1) % n : (fp0 + n - 1) % n;
            const label p0 = fv[static_cast<std::size_t>(fp0)], p1 = fv[static_cast<std::size_t>(fp1)];
            if (level(p1) <= cLevel) {
                const label e = edgeSplit(p0, p1);
                if (e < 0) throw std::runtime_error("hexRef8 face order: anchor edge not split");
                return e;
            }
            return fv[static_cast<std::size_t>(findLevel(fv, fp1, forward, cLevel + 1))];
        };
        std::map<label, std::pair<label, label>> toAnchors, toFaceMids;
        int nAdded = 0;
        for (label f : cf) {
            if (nAdded == 12) break;
            const std::vector<label> fv = faceVerts(f);
            const label n = static_cast<label>(fv.size());
            label nAnchors = 0, anchorFp = -1;
            for (label i = 0; i < n; ++i)
                if (level(fv[static_cast<std::size_t>(i)]) <= cLevel) {
                    if (anchorFp < 0) anchorFp = i;
                    ++nAnchors;
                }
            label fmid = -1;
            if (nAnchors == 1) {
                const label em = findLevel(fv, (anchorFp + 1) % n, true, cLevel + 1);
                fmid = fv[static_cast<std::size_t>(findLevel(fv, (em + 1) % n, true, cLevel + 1))];
            } else if (nAnchors == 4) {
                // The new face centre: next to the cell centre and to both
                // edge mids of an anchor on this face.
                const label a = edgeMidOf(fv, anchorFp, true), b = edgeMidOf(fv, anchorFp, false);
                std::vector<label> cand = common(a, b), out;
                std::set_intersection(cand.begin(), cand.end(), nbrBegin(cellMid), nbrEnd(cellMid),
                                      std::back_inserter(out));
                if (out.size() != 1) throw std::runtime_error("hexRef8 face order: cannot find a face centre");
                fmid = out[0];
            } else {
                throw std::runtime_error("hexRef8 face order: face with " + std::to_string(nAnchors) + " anchors");
            }
            const bool owned = oldMesh.owner[f] == c;
            for (label fp0 = 0; fp0 < n && nAdded < 12; ++fp0) {
                const label p0 = fv[static_cast<std::size_t>(fp0)];
                if (level(p0) > cLevel) continue;
                for (int pass = 0; pass < 2 && nAdded < 12; ++pass) {
                    const bool faceOrder = pass == 0;
                    const label em = edgeMidOf(fv, fp0, faceOrder);
                    bool changed = false, twoAnchors = false, twoFaces = false;
                    auto ia = toAnchors.find(em);
                    if (ia == toAnchors.end()) {
                        toAnchors[em] = {p0, -1};
                    } else {
                        auto& e = ia->second;
                        if (p0 != e.first && e.second == -1) {
                            e.second = p0;
                            changed = true;
                        }
                        twoAnchors = e.first != -1 && e.second != -1;
                    }
                    auto iff = toFaceMids.find(em);
                    if (iff == toFaceMids.end()) {
                        toFaceMids[em] = {fmid, -1};
                    } else {
                        auto& e = iff->second;
                        if (fmid != e.first && e.second == -1) {
                            e.second = fmid;
                            changed = true;
                        }
                        twoFaces = e.first != -1 && e.second != -1;
                    }
                    if (!(changed && twoAnchors && twoFaces)) continue;
                    ++nAdded;
                    const auto& an = toAnchors[em];
                    const auto& fms = toFaceMids[em];
                    const label otherFm = fms.first == fmid ? fms.second : fms.first;
                    const bool fwd = faceOrder == owned;
                    const label s0 = fwd ? fmid : otherFm, s2 = fwd ? otherFm : fmid;
                    std::vector<label> nf{s0};
                    auto split = [&](label a, label b) {
                        if (a < nOldPoints && b < nOldPoints) {
                            const label e = edgeSplit(a, b);
                            if (e >= 0) nf.push_back(e);
                        }
                    };
                    split(s0, em);
                    nf.push_back(em);
                    split(em, s2);
                    nf.push_back(s2);
                    nf.push_back(cellMid);
                    const label otherAnchor = an.first == p0 ? an.second : an.first;
                    // Children are numbered by ascending anchor label.
                    if (!(p0 < otherAnchor)) std::reverse(nf.begin() + 1, nf.end());
                    std::vector<label> k = nf;
                    std::sort(k.begin(), k.end());
                    const label g = findFace(r, k);
                    if (g < 0) throw std::runtime_error("hexRef8 face order: new internal face not found");
                    label* v = m.faceVertices.data() + m.faceOffsets[static_cast<std::size_t>(g)];
                    const label sz = m.faceSize(g);
                    std::vector<label> cur(v, v + sz);
                    bool rot = false;
                    for (label i = 0; i < sz && !rot; ++i) {
                        std::rotate(cur.begin(), cur.begin() + 1, cur.end());
                        rot = cur == nf;
                    }
                    if (!rot) throw std::runtime_error("hexRef8 face order: new internal face orientation differs");
                    std::copy(nf.begin(), nf.end(), v);
                }
            }
        }
    }
    return cellMids;
}

}  // namespace vela::utilities
