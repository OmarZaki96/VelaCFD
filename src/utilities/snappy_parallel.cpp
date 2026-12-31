// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "snappy_parallel.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <unordered_map>
#include <unordered_set>

namespace vela::utilities::snappy_par {

State& state() {
    static State s;
    return s;
}

int patchNeighbour(const PolyMesh& m, std::size_t p) {
    const State& s = state();
    if (!s.on || m.patches[p].type != "processor") return -1;
    const auto it = s.neighbour.find(m.patches[p].name);
    if (it == s.neighbour.end())
        throw std::runtime_error("snappyHexMesh -parallel: unknown processor patch " + m.patches[p].name);
    return it->second;
}

void swapBoundaryBytes(const PolyMesh& m, const void* send, void* recv, std::size_t bytesPerFace) {
    if (!on()) return;
    constexpr int kTag = 9100;
    const label nInt = m.nInternalFaces();
    const auto* s = static_cast<const unsigned char*>(send);
    auto* r = static_cast<unsigned char*>(recv);
    parallel::Exchange ex;
    // One message per processor patch; the k-th patch to a neighbour pairs
    // with the neighbour's k-th patch to this rank.
    std::map<int, int> nth;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const int nb = patchNeighbour(m, p);
        if (nb < 0) continue;
        const Patch& pt = m.patches[p];
        const int tag = kTag + nth[nb]++;
        const std::size_t off = static_cast<std::size_t>(pt.start - nInt) * bytesPerFace;
        const std::size_t n = static_cast<std::size_t>(pt.size) * bytesPerFace;
        ex.receive(nb, tag, r + off, n);
        ex.send(nb, tag, s + off, n);
    }
    ex.waitAll();
}

std::vector<std::vector<double>> swapPatchData(const PolyMesh& m, const std::vector<std::vector<double>>& send) {
    std::vector<std::vector<double>> recv(m.patches.size());
    if (!on()) return recv;
    constexpr int kTag = 9200;
    std::vector<unsigned long long> nSend(m.patches.size(), 0), nRecv(m.patches.size(), 0);
    {
        parallel::Exchange ex;
        std::map<int, int> nth;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            const int nb = patchNeighbour(m, p);
            if (nb < 0) continue;
            const int tag = kTag + nth[nb]++;
            nSend[p] = send[p].size();
            ex.receive(nb, tag, &nRecv[p], sizeof(unsigned long long));
            ex.send(nb, tag, &nSend[p], sizeof(unsigned long long));
        }
        ex.waitAll();
    }
    parallel::Exchange ex;
    std::map<int, int> nth;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const int nb = patchNeighbour(m, p);
        if (nb < 0) continue;
        const int tag = kTag + 50 + nth[nb]++;
        recv[p].resize(static_cast<std::size_t>(nRecv[p]));
        if (nRecv[p] > 0) ex.receive(nb, tag, recv[p].data(), recv[p].size() * sizeof(double));
        if (!send[p].empty()) ex.send(nb, tag, send[p].data(), send[p].size() * sizeof(double));
    }
    ex.waitAll();
    return recv;
}

namespace {
std::uint64_t edgeKey(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
}
// hexRef8::getAnchorLevel.
label anchorLevel(const PolyMesh& m, label f, const std::vector<label>& cl, const std::vector<label>& pl) {
    const label n = m.faceSize(f);
    const label* v = m.face(f);
    if (n <= 4) {
        label l = -1;
        for (label k = 0; k < n; ++k) l = std::max(l, pl[static_cast<std::size_t>(v[k])]);
        return l;
    }
    const label own = cl[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])];
    auto count = [&](label lv) {
        label c = 0;
        for (label k = 0; k < n; ++k)
            if (pl[static_cast<std::size_t>(v[k])] <= lv) ++c;
        return c;
    };
    if (count(own) == 4) return own;
    if (count(own + 1) == 4) return own + 1;
    return -1;
}
}  // namespace

ProcSplits procSplits(const PolyMesh& m, const std::vector<label>& cl, const std::vector<label>& pl,
                      const std::vector<char>& refine, std::vector<Vec3>& faceCentres) {
    ProcSplits out;
    if (!on()) return out;
    const label nInt = m.nInternalFaces();
    const std::size_t nB = static_cast<std::size_t>(m.nFaces() - nInt);
    // Faces: split when either side's new level exceeds the anchor level.
    std::vector<label> newLevel(nB, 0);
    for (label f = nInt; f < m.nFaces(); ++f) {
        const label o = m.owner[static_cast<std::size_t>(f)];
        newLevel[static_cast<std::size_t>(f - nInt)] =
            cl[static_cast<std::size_t>(o)] + (refine[static_cast<std::size_t>(o)] ? 1 : 0);
    }
    std::vector<label> nbrLevel(newLevel);
    swapBoundaryFaceList(m, nbrLevel);
    std::vector<Vec3> nbrCentre(faceCentres.begin() + nInt, faceCentres.end());
    swapBoundaryFaceList(m, nbrCentre);
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (patchNeighbour(m, p) < 0) continue;
        const Patch& pt = m.patches[p];
        for (label f = pt.start; f < pt.start + pt.size; ++f) {
            const std::size_t b = static_cast<std::size_t>(f - nInt);
            const label al = anchorLevel(m, f, cl, pl);
            if (al < 0 || !(newLevel[b] > al || nbrLevel[b] > al)) continue;
            out.faces.push_back(f);
            Vec3& c = faceCentres[static_cast<std::size_t>(f)];
            const Vec3& d = nbrCentre[b];
            c = Vec3{std::max(c.x, d.x), std::max(c.y, d.y), std::max(c.z, d.z)};
        }
    }
    // Edges of processor faces: marked by a refined cell using them whose
    // level is at least both points' levels.
    std::unordered_map<std::uint64_t, char> mark;  // processor-face edges
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (patchNeighbour(m, p) < 0) continue;
        const Patch& pt = m.patches[p];
        for (label f = pt.start; f < pt.start + pt.size; ++f) {
            const label n = m.faceSize(f);
            const label* v = m.face(f);
            for (label k = 0; k < n; ++k) mark.emplace(edgeKey(v[k], v[(k + 1) % n]), 0);
        }
    }
    std::unordered_set<std::uint64_t> local;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        const label* v = m.face(f);
        const label cells[2] = {m.owner[static_cast<std::size_t>(f)],
                                f < nInt ? m.neighbour[static_cast<std::size_t>(f)] : -1};
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            const auto it = mark.find(edgeKey(a, b));
            if (it == mark.end()) continue;
            for (label c : cells) {
                if (c < 0 || !refine[static_cast<std::size_t>(c)]) continue;
                const label lc = cl[static_cast<std::size_t>(c)];
                if (pl[static_cast<std::size_t>(a)] <= lc && pl[static_cast<std::size_t>(b)] <= lc) {
                    it->second = 1;
                    local.insert(it->first);
                }
            }
        }
    }
    // Sync (transitively: an edge shared by ranks that share no face).
    // Neighbour face i is face i reversed with the same first point, so
    // its edge j is this face's edge n-1-j.
    for (bool first = true;; first = false) {
        std::vector<std::vector<double>> send(m.patches.size());
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label n = m.faceSize(f);
                const label* v = m.face(f);
                for (label k = 0; k < n; ++k) send[p].push_back(mark.at(edgeKey(v[k], v[(k + 1) % n])) ? 1.0 : 0.0);
                if (first) {
                    const Vec3& a = m.points[static_cast<std::size_t>(v[0])];
                    const Vec3& b = m.points[static_cast<std::size_t>(v[1])];
                    send[p].insert(send[p].end(), {a.x, a.y, a.z, b.x, b.y, b.z});
                }
            }
        }
        const auto recv = swapPatchData(m, send);
        bool changed = false;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            std::size_t at = 0;
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label n = m.faceSize(f);
                const label* v = m.face(f);
                if (at + static_cast<std::size_t>(n) + (first ? 6 : 0) > recv[p].size())
                    throw std::runtime_error("snappyHexMesh -parallel: processor faces of " + m.patches[p].name +
                                             " do not match");
                for (label j = 0; j < n; ++j) {
                    if (recv[p][at + static_cast<std::size_t>(j)] == 0) continue;
                    const label k = (n - 1 - j) % n;
                    char& e = mark.at(edgeKey(v[k], v[(k + 1) % n]));
                    if (!e) {
                        e = 1;
                        changed = true;
                    }
                }
                at += static_cast<std::size_t>(n);
                if (first) {
                    const Vec3& a = m.points[static_cast<std::size_t>(v[0])];
                    const Vec3& b = m.points[static_cast<std::size_t>(v[n - 1])];
                    const double* r = recv[p].data() + at;
                    if (r[0] != a.x || r[1] != a.y || r[2] != a.z || r[3] != b.x || r[4] != b.y || r[5] != b.z)
                        throw std::runtime_error("snappyHexMesh -parallel: processor face " + std::to_string(f) +
                                                 " of " + m.patches[p].name + " is not the reverse of its neighbour's");
                    at += 6;
                }
            }
        }
        if (!any(changed)) break;
    }
    for (const auto& [k, e] : mark)
        if (e && !local.count(k))
            out.edges.emplace_back(static_cast<label>(k >> 32), static_cast<label>(k & 0xffffffffu));
    std::sort(out.edges.begin(), out.edges.end());
    return out;
}

std::vector<label> orderProcessorFaces(PolyMesh& m) {
    std::vector<label> oldOfNew(static_cast<std::size_t>(m.nFaces()));
    for (label f = 0; f < m.nFaces(); ++f) oldOfNew[static_cast<std::size_t>(f)] = f;
    if (!on()) return oldOfNew;
    const int me = state().rank;
    std::vector<std::vector<double>> send(m.patches.size());
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const int nb = patchNeighbour(m, p);
        if (nb < 0 || me > nb) continue;
        const Patch& pt = m.patches[p];
        for (label f = pt.start; f < pt.start + pt.size; ++f) {
            const label n = m.faceSize(f);
            send[p].push_back(static_cast<double>(n));
            for (label k = 0; k < n; ++k) {
                const Vec3& x = m.points[static_cast<std::size_t>(m.face(f)[k])];
                send[p].insert(send[p].end(), {x.x, x.y, x.z});
            }
        }
    }
    const auto recv = swapPatchData(m, send);
    using Pt = std::array<double, 3>;
    std::vector<label> newVerts = m.faceVertices;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const int nb = patchNeighbour(m, p);
        if (nb < 0 || me < nb) continue;
        const Patch& pt = m.patches[p];
        // The local faces by their sorted point positions.
        std::map<std::vector<Pt>, label> byPoints;
        for (label f = pt.start; f < pt.start + pt.size; ++f) {
            std::vector<Pt> key;
            for (label k = 0; k < m.faceSize(f); ++k) {
                const Vec3& x = m.points[static_cast<std::size_t>(m.face(f)[k])];
                key.push_back({x.x, x.y, x.z});
            }
            std::sort(key.begin(), key.end());
            if (!byPoints.emplace(key, f).second)
                throw std::runtime_error("snappyHexMesh -parallel: two faces at the same points on " + pt.name);
        }
        const std::vector<double>& r = recv[p];
        std::size_t at = 0;
        label i = 0;
        std::vector<label> perm(static_cast<std::size_t>(pt.size), -1);
        std::vector<label> rot(static_cast<std::size_t>(pt.size), 0);
        while (at < r.size()) {
            const label n = static_cast<label>(r[at++]);
            std::vector<Pt> key;
            for (label k = 0; k < n; ++k, at += 3) key.push_back({r[at], r[at + 1], r[at + 2]});
            const Pt first = key[0];
            std::sort(key.begin(), key.end());
            const auto it = byPoints.find(key);
            if (it == byPoints.end() || i >= pt.size)
                throw std::runtime_error("snappyHexMesh -parallel: no match for a face of " + pt.name);
            const label f = it->second;
            label k0 = -1;
            for (label k = 0; k < n; ++k) {
                const Vec3& x = m.points[static_cast<std::size_t>(m.face(f)[k])];
                if (x.x == first[0] && x.y == first[1] && x.z == first[2]) k0 = k;
            }
            perm[static_cast<std::size_t>(i)] = f;
            rot[static_cast<std::size_t>(i)] = k0;
            ++i;
        }
        if (i != pt.size) throw std::runtime_error("snappyHexMesh -parallel: face count mismatch on " + pt.name);
        // Faces of a patch are contiguous, so the vertex block is rewritten
        // in place (the face sizes follow the new order).
        std::vector<label> verts, offs, own;
        for (label j = 0; j < pt.size; ++j) {
            const label f = perm[static_cast<std::size_t>(j)];
            const label n = m.faceSize(f);
            for (label k = 0; k < n; ++k) verts.push_back(m.face(f)[(k + rot[static_cast<std::size_t>(j)]) % n]);
            offs.push_back(n);
            own.push_back(m.owner[static_cast<std::size_t>(f)]);
        }
        label o = m.faceOffsets[static_cast<std::size_t>(pt.start)];
        for (label j = 0; j < pt.size; ++j) {
            const std::size_t g = static_cast<std::size_t>(pt.start + j);
            m.faceOffsets[g] = o;
            o += offs[static_cast<std::size_t>(j)];
            m.owner[g] = own[static_cast<std::size_t>(j)];
            oldOfNew[g] = perm[static_cast<std::size_t>(j)];
        }
        std::copy(verts.begin(), verts.end(), newVerts.begin() + m.faceOffsets[static_cast<std::size_t>(pt.start)]);
    }
    m.faceVertices = std::move(newVerts);
    return oldOfNew;
}

std::vector<label> globalRegions(const PolyMesh& m, const std::vector<label>& region, label& nRegions,
                                 const std::vector<char>& blocked) {
    const label nInt = m.nInternalFaces();
    const int me = state().rank;
    const std::vector<long long> nLocal = parallel::allGather(static_cast<long long>(nRegions));
    long long offset = 0;
    for (int r = 0; r < me; ++r) offset += nLocal[static_cast<std::size_t>(r)];
    std::vector<long long> toGlobal(static_cast<std::size_t>(nRegions));
    for (label r = 0; r < nRegions; ++r) toGlobal[static_cast<std::size_t>(r)] = offset + r;
    const auto isBlocked = [&](label f) { return !blocked.empty() && blocked[static_cast<std::size_t>(f)]; };
    for (;;) {
        std::vector<long long> nbr(static_cast<std::size_t>(m.nFaces() - nInt), -1);
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f)
                if (!isBlocked(f))
                    nbr[static_cast<std::size_t>(f - nInt)] = toGlobal[static_cast<std::size_t>(
                        region[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])])];
        }
        swapBoundaryFaceList(m, nbr);
        std::map<long long, long long> update;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                if (isBlocked(f)) continue;
                const long long sent = toGlobal[static_cast<std::size_t>(
                    region[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])])];
                const long long recv = nbr[static_cast<std::size_t>(f - nInt)];
                if (recv < 0) throw std::runtime_error("snappyHexMesh -parallel: blocked faces not synchronised");
                if (recv < sent) {
                    auto it = update.find(sent);
                    if (it == update.end())
                        update.emplace(sent, recv);
                    else if (recv < it->second)
                        it->second = recv;
                }
            }
        }
        for (long long& g : toGlobal) {
            const auto it = update.find(g);
            if (it != update.end()) g = it->second;
        }
        if (!any(!update.empty())) break;
    }
    // Compact: the local global regions in increasing local region order.
    std::map<long long, long long> compact;
    std::vector<long long> localOrder;
    for (long long g : toGlobal)
        if (g >= offset && g < offset + nRegions && !compact.count(g)) {
            compact.emplace(g, -1);
            localOrder.push_back(g);
        }
    const std::vector<long long> nCompact = parallel::allGather(static_cast<long long>(localOrder.size()));
    long long cOffset = 0, total = 0;
    for (int r = 0; r < static_cast<int>(nCompact.size()); ++r) {
        if (r < me) cOffset += nCompact[static_cast<std::size_t>(r)];
        total += nCompact[static_cast<std::size_t>(r)];
    }
    for (std::size_t i = 0; i < localOrder.size(); ++i) compact[localOrder[i]] = cOffset + static_cast<long long>(i);
    // Every rank learns every (global, compact) pair (one entry per region).
    std::vector<long long> pairs;
    for (const auto& [g, c] : compact) pairs.insert(pairs.end(), {g, c});
    const std::vector<long long> all = parallel::allGathervOf(pairs);
    std::map<long long, long long> lookup;
    for (std::size_t i = 0; i + 1 < all.size(); i += 2) lookup[all[i]] = all[i + 1];
    std::vector<label> out(region.size());
    for (std::size_t c = 0; c < region.size(); ++c)
        out[c] = static_cast<label>(lookup.at(toGlobal[static_cast<std::size_t>(region[c])]));
    nRegions = static_cast<label>(total);
    return out;
}

void syncPointMax(const PolyMesh& m, std::vector<label>& v) {
    if (!on()) return;
    for (;;) {
        std::vector<std::vector<double>> send(m.patches.size());
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f)
                for (label k = 0; k < m.faceSize(f); ++k)
                    send[p].push_back(static_cast<double>(v[static_cast<std::size_t>(m.face(f)[k])]));
        }
        const auto recv = swapPatchData(m, send);
        bool changed = false;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            std::size_t at = 0;
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label n = m.faceSize(f);
                if (at + static_cast<std::size_t>(n) > recv[p].size())
                    throw std::runtime_error("snappyHexMesh -parallel: processor faces of " + pt.name +
                                             " do not match");
                for (label j = 0; j < n; ++j) {
                    const label r = static_cast<label>(recv[p][at + static_cast<std::size_t>(j)]);
                    label& x = v[static_cast<std::size_t>(m.face(f)[(n - j) % n])];
                    if (r > x) {
                        x = r;
                        changed = true;
                    }
                }
                at += static_cast<std::size_t>(n);
            }
        }
        if (!any(changed)) break;
    }
}

void syncEdgeSum(const PolyMesh& m, std::map<std::pair<label, label>, label>& v) {
    if (!on()) return;
    using Key = std::array<double, 6>;
    auto keyOf = [&](label a, label b) {
        const Vec3& x = m.points[static_cast<std::size_t>(a)];
        const Vec3& y = m.points[static_cast<std::size_t>(b)];
        std::array<double, 3> p{x.x, x.y, x.z}, q{y.x, y.y, y.z};
        if (q < p) std::swap(p, q);
        return Key{p[0], p[1], p[2], q[0], q[1], q[2]};
    };
    std::map<std::pair<label, label>, Key> mine;
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (patchNeighbour(m, p) < 0) continue;
        const Patch& pt = m.patches[p];
        for (label f = pt.start; f < pt.start + pt.size; ++f) {
            const label n = m.faceSize(f);
            const label* fv = m.face(f);
            for (label k = 0; k < n; ++k) {
                const std::pair<label, label> e{std::min(fv[k], fv[(k + 1) % n]), std::max(fv[k], fv[(k + 1) % n])};
                if (!mine.count(e)) mine.emplace(e, keyOf(e.first, e.second));
            }
        }
    }
    std::vector<double> send;
    send.reserve(mine.size() * 7);
    for (const auto& [e, k] : mine) {
        send.insert(send.end(), k.begin(), k.end());
        const auto it = v.find(e);
        send.push_back(static_cast<double>(it == v.end() ? 0 : it->second));
    }
    const std::vector<double> all = parallel::allGathervOf(send);
    std::map<Key, label> total;
    for (std::size_t i = 0; i + 7 <= all.size(); i += 7)
        total[Key{all[i], all[i + 1], all[i + 2], all[i + 3], all[i + 4], all[i + 5]}] +=
            static_cast<label>(all[i + 6]);
    for (const auto& [e, k] : mine) v[e] = total.at(k);
}

void syncEdgeOr(const PolyMesh& m, const std::function<bool(label, label)>& has,
                const std::function<void(label, label)>& set) {
    if (!on()) return;
    for (;;) {
        std::vector<std::vector<double>> send(m.patches.size());
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label n = m.faceSize(f);
                const label* v = m.face(f);
                for (label k = 0; k < n; ++k) send[p].push_back(has(v[k], v[(k + 1) % n]) ? 1.0 : 0.0);
            }
        }
        const auto recv = swapPatchData(m, send);
        bool changed = false;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            std::size_t at = 0;
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label n = m.faceSize(f);
                const label* v = m.face(f);
                if (at + static_cast<std::size_t>(n) > recv[p].size())
                    throw std::runtime_error("snappyHexMesh -parallel: processor faces of " + pt.name +
                                             " do not match");
                for (label j = 0; j < n; ++j) {
                    if (recv[p][at + static_cast<std::size_t>(j)] == 0) continue;
                    const label k = (n - 1 - j) % n;
                    const label a = v[k], b = v[(k + 1) % n];
                    if (!has(a, b)) {
                        set(a, b);
                        changed = true;
                    }
                }
                at += static_cast<std::size_t>(n);
            }
        }
        if (!any(changed)) break;
    }
}

long long sum(long long v) { return on() ? parallel::sum(v) : v; }

long long maxOf(long long v) {
    if (!on()) return v;
    const std::vector<long long> all = parallel::allGather(v);
    return *std::max_element(all.begin(), all.end());
}

double sumD(double v) { return on() ? static_cast<double>(parallel::sum(static_cast<scalar>(v))) : v; }
double maxD(double v) { return on() ? static_cast<double>(parallel::max(static_cast<scalar>(v))) : v; }
double minD(double v) { return on() ? static_cast<double>(parallel::min(static_cast<scalar>(v))) : v; }
bool any(bool v) { return on() ? parallel::any(v) : v; }

void listMax(std::vector<label>& v) {
    if (!on()) return;
    const std::vector<label> all = parallel::allGathervOf(v);
    const std::size_t n = v.size();
    if (n == 0 || all.size() % n != 0) return;
    for (std::size_t r = 0; r < all.size() / n; ++r)
        for (std::size_t i = 0; i < n; ++i) v[i] = std::max(v[i], all[r * n + i]);
}

namespace {
class NullBuf : public std::streambuf {
protected:
    int overflow(int c) override { return c; }
    std::streamsize xsputn(const char*, std::streamsize n) override { return n; }
};
}  // namespace

// A slave's error output, kept (not printed) unless the run fails.
std::stringbuf& slaveErr() {
    static std::stringbuf b;
    return b;
}

void silenceSlaves() {
    static NullBuf nb;
    if (on() && state().rank != 0) {
        std::cout.rdbuf(&nb);
        std::cerr.rdbuf(&slaveErr());  // (OpenFOAM's warnings come from the master only)
    } else if (on()) {
        // The master's warnings in line with its log (one stream, so the
        // MPI launcher cannot interleave them).
        std::cerr.rdbuf(std::cout.rdbuf());
    }
}

[[noreturn]] void abortRun(int rc) {
    std::cout.flush();
    if (state().rank != 0) {
        // The error that stopped this rank (its warnings stay hidden).
        const std::string e = slaveErr().str();
        const std::size_t at = e.rfind("--> VelaCFD FATAL ERROR");
        if (at != std::string::npos)
            std::fprintf(stderr, "[%d] %s", state().rank, e.substr(at).c_str());
        else
            std::fprintf(stderr, "[%d] snappyHexMesh failed\n", state().rank);
        std::fflush(stderr);
    }
    parallel::abort(rc);
}

}  // namespace vela::utilities::snappy_par
