// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The decomposed form of the inverseDistance overset search: each processor
// works on its own cells (with a one-cell halo) instead of the whole mesh.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "overset_internal.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::overset {

namespace {

constexpr int kHaloTag = 7613;

// Sends, for every processor face, one T of the own cell next to it and
// returns the neighbouring processor's T for the same face (patch after
// patch). Collective among neighbours.
template <class T>
std::vector<T> swapAcrossProcessorFaces(const PolyMesh& m, const ProcessorAddressing& a, const std::vector<T>& send) {
    std::size_t nGhost = 0;
    for (const auto& pp : a.procPatches) nGhost += static_cast<std::size_t>(m.patches[pp.first].size);
    if (send.size() != nGhost) throw std::logic_error("overset: processor face values of the wrong size");
    std::vector<T> recv(nGhost);
    parallel::Exchange ex;
    std::size_t off = 0;
    for (const auto& pp : a.procPatches) {
        const std::size_t n = static_cast<std::size_t>(m.patches[pp.first].size);
        ex.receive(pp.second, kHaloTag, recv.data() + off, n * sizeof(T));
        ex.send(pp.second, kHaloTag, send.data() + off, n * sizeof(T));
        off += n;
    }
    ex.waitAll();
    return recv;
}

// Sends send[r] to rank r and returns what each rank sent here.
// Collective.
template <class T>
std::vector<std::vector<T>> exchangeLists(const std::vector<std::vector<T>>& send, int tag) {
    const int nr = parallel::nRanks(), me = parallel::myRank();
    std::vector<long long> counts(static_cast<std::size_t>(nr));
    for (int r = 0; r < nr; ++r) counts[static_cast<std::size_t>(r)] = static_cast<long long>(send[r].size());
    const std::vector<long long> all = parallel::allGathervOf(counts);
    std::vector<std::vector<T>> recv(static_cast<std::size_t>(nr));
    parallel::Exchange ex;
    for (int r = 0; r < nr; ++r) {
        if (r == me) {
            recv[r] = send[r];
            continue;
        }
        const auto n = static_cast<std::size_t>(all[static_cast<std::size_t>(r) * nr + me]);
        recv[r].resize(n);
        if (n > 0) ex.receive(r, tag, recv[r].data(), n * sizeof(T));
    }
    for (int r = 0; r < nr; ++r)
        if (r != me && !send[r].empty()) ex.send(r, tag, send[r].data(), send[r].size() * sizeof(T));
    ex.waitAll();
    return recv;
}

// As swapAcrossProcessorFaces with a list of T per processor face.
template <class T>
std::vector<std::vector<T>> swapListsAcrossProcessorFaces(const PolyMesh& m, const ProcessorAddressing& a,
                                                          const std::vector<std::vector<T>>& send) {
    std::vector<label> n(send.size());
    for (std::size_t i = 0; i < send.size(); ++i) n[i] = static_cast<label>(send[i].size());
    const std::vector<label> rn = swapAcrossProcessorFaces(m, a, n);
    std::vector<std::vector<T>> recv(send.size());
    parallel::Exchange ex;
    std::vector<std::vector<T>> flatSend, flatRecv;
    std::size_t off = 0;
    for (const auto& pp : a.procPatches) {
        const auto np = static_cast<std::size_t>(m.patches[pp.first].size);
        std::vector<T> fs;
        std::size_t nr = 0;
        for (std::size_t i = off; i < off + np; ++i) {
            fs.insert(fs.end(), send[i].begin(), send[i].end());
            nr += static_cast<std::size_t>(rn[i]);
        }
        flatSend.push_back(std::move(fs));
        flatRecv.emplace_back(nr);
        off += np;
    }
    for (std::size_t k = 0; k < a.procPatches.size(); ++k) {
        ex.receive(a.procPatches[k].second, kHaloTag + 1, flatRecv[k].data(), flatRecv[k].size() * sizeof(T));
        ex.send(a.procPatches[k].second, kHaloTag + 1, flatSend[k].data(), flatSend[k].size() * sizeof(T));
    }
    ex.waitAll();
    off = 0;
    for (std::size_t k = 0; k < a.procPatches.size(); ++k) {
        const auto np = static_cast<std::size_t>(m.patches[a.procPatches[k].first].size);
        std::size_t j = 0;
        for (std::size_t i = off; i < off + np; ++i) {
            recv[i].assign(flatRecv[k].begin() + static_cast<std::ptrdiff_t>(j),
                           flatRecv[k].begin() + static_cast<std::ptrdiff_t>(j + static_cast<std::size_t>(rn[i])));
            j += static_cast<std::size_t>(rn[i]);
        }
        off += np;
    }
    return recv;
}

// The box of all ranks' boxes.
detail::Box reduceBox(detail::Box b) {
    scalar v[6] = {-b.min.x, -b.min.y, -b.min.z, b.max.x, b.max.y, b.max.z};
    parallel::max(v, 6);
    b.min = Vec3{-v[0], -v[1], -v[2]};
    b.max = Vec3{v[3], v[4], v[5]};
    return b;
}

struct HaloCell {
    label global;
    label local;
    label zone;
};

struct Centre {
    double x, y, z;
};

}  // namespace

SearchPart buildSearchPart(const PolyMesh& local, const ProcessorAddressing& a, const std::vector<label>& zoneID) {
    const PolyMesh& m = local;
    const label n = m.nCells, ni = m.nInternalFaces(), nf = m.nFaces();
    if (static_cast<label>(a.cellAddr.size()) != n || static_cast<label>(a.faceAddr.size()) != nf ||
        static_cast<label>(a.faceFlip.size()) != nf || static_cast<label>(zoneID.size()) != n)
        throw std::logic_error("overset: processor addressing does not match the mesh");
    std::vector<char> isProc(m.patches.size(), 0);
    for (const auto& pp : a.procPatches) isProc[static_cast<std::size_t>(pp.first)] = 1;

    // The cell across each processor face.
    std::vector<HaloCell> sendHalo;
    for (const auto& pp : a.procPatches) {
        const Patch& p = m.patches[pp.first];
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label c = m.owner[f];
            sendHalo.push_back(HaloCell{a.cellAddr[c], c, zoneID[c]});
        }
    }
    const std::vector<HaloCell> across = swapAcrossProcessorFaces(m, a, sendHalo);

    SearchPart s;
    s.nOwn = n;
    s.cellGlobal = a.cellAddr;
    s.cellProc.assign(static_cast<std::size_t>(n), parallel::myRank());
    s.cellLocal.resize(static_cast<std::size_t>(n));
    std::iota(s.cellLocal.begin(), s.cellLocal.end(), label(0));
    s.zoneID = zoneID;
    std::map<label, label> haloOf;  // undecomposed cell -> part cell
    {
        std::size_t k = 0;
        for (const auto& pp : a.procPatches) {
            const Patch& p = m.patches[pp.first];
            for (label i = 0; i < p.size; ++i, ++k) {
                const HaloCell& h = across[k];
                auto it = haloOf.find(h.global);
                if (it == haloOf.end()) {
                    it = haloOf.emplace(h.global, static_cast<label>(s.cellGlobal.size())).first;
                    s.cellGlobal.push_back(h.global);
                    s.cellProc.push_back(pp.second);
                    s.cellLocal.push_back(h.local);
                    s.zoneID.push_back(h.zone);
                }
                s.ghostCell.push_back(it->second);
            }
        }
    }

    // Faces: between two part cells, then the own cells' boundary faces,
    // each by undecomposed face.
    std::vector<label> inner, outer;
    for (label f = 0; f < nf; ++f) {
        if (f < ni) {
            inner.push_back(f);
            continue;
        }
        const label pi = m.whichPatch(f);
        (isProc[static_cast<std::size_t>(pi)] ? inner : outer).push_back(f);
    }
    auto byGlobal = [&](label x, label y) { return a.faceAddr[x] < a.faceAddr[y]; };
    std::sort(inner.begin(), inner.end(), byGlobal);
    std::sort(outer.begin(), outer.end(), byGlobal);
    // Processor face -> ghost index.
    std::vector<label> ghostOf(static_cast<std::size_t>(nf), -1);
    {
        label k = 0;
        for (const auto& pp : a.procPatches) {
            const Patch& p = m.patches[pp.first];
            for (label f = p.start; f < p.start + p.size; ++f) ghostOf[f] = k++;
        }
    }
    PolyMesh& sm = s.mesh;
    sm.points = m.points;
    sm.nCells = static_cast<label>(s.cellGlobal.size());
    sm.faceOffsets.push_back(0);
    auto addFace = [&](label f, bool flip) {
        const label* fv = m.face(f);
        const label k = m.faceSize(f);
        sm.faceVertices.push_back(fv[0]);
        for (label i = 1; i < k; ++i) sm.faceVertices.push_back(flip ? fv[k - i] : fv[i]);
        sm.faceOffsets.push_back(static_cast<label>(sm.faceVertices.size()));
        s.faceGlobal.push_back(a.faceAddr[f]);
        s.faceLocal.push_back(f);
    };
    for (label f : inner) {
        const bool flip = a.faceFlip[f] != 0;
        label own = m.owner[f], nei = f < ni ? m.neighbour[f] : s.ghostCell[static_cast<std::size_t>(ghostOf[f])];
        if (flip) std::swap(own, nei);
        addFace(f, flip);
        sm.owner.push_back(own);
        sm.neighbour.push_back(nei);
    }
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        if (isProc[i]) continue;
        Patch p = m.patches[i];
        const label start = static_cast<label>(sm.owner.size());
        label cnt = 0;
        for (label f : outer) {
            if (m.whichPatch(f) != static_cast<label>(i)) continue;
            if (a.faceFlip[f]) throw std::logic_error("overset: a reversed boundary face in the processor addressing");
            addFace(f, false);
            sm.owner.push_back(m.owner[f]);
            ++cnt;
        }
        p.start = start;
        p.size = cnt;
        sm.patches.push_back(p);
    }

    // Geometry; the halo cells' centres as their processors compute them.
    s.geometry = computeGeometry(sm);
    std::vector<Centre> sendC;
    for (const HaloCell& h : sendHalo) {
        const Vec3& c = s.geometry.cellCentres[h.local];
        sendC.push_back(Centre{double(c.x), double(c.y), double(c.z)});
    }
    const std::vector<Centre> recvC = swapAcrossProcessorFaces(m, a, sendC);
    for (std::size_t k = 0; k < recvC.size(); ++k) {
        const label c = s.ghostCell[k];
        s.geometry.cellCentres[c] = Vec3{scalar(recvC[k].x), scalar(recvC[k].y), scalar(recvC[k].z)};
    }
    return s;
}

namespace {

// A donor candidate: a cell of the donor zone holding an acceptor centre.
struct Candidate {
    label global;
    label local;
    int proc;
    label type;  // after the hole marking
};

struct Query {
    double x, y, z;
    label cell;  // asker's own cell
};

struct Answer {
    label cell;  // asker's own cell
    Candidate c;
};

// The face-cell walk of OpenFOAM's waveMethod replayed from a summary of
// the cells with donor candidates (see inverseDistanceDistributed).
struct WalkCell {
    label global;
    label nC;
    label firstFace;  // undecomposed face of the first subset face, -1: none to follow
};
struct WalkHalf {
    label face;      // undecomposed face
    label cell;      // the cell this half is for (undecomposed)
    label other;     // the cell across
    int isOwner;     // cell is the face's owner
    label nTab;      // entries in the table (= candidates of other)
    label tabStart;  // into the table list
};

}  // namespace

DistributedStencil inverseDistanceDistributed(const PolyMesh& local, const ProcessorAddressing& addr,
                                              const std::vector<label>& zoneIDLocal,
                                              const std::vector<label>& previousCellTypes,
                                              const InverseDistanceSettings& s) {
    using namespace detail;
    const int me = parallel::myRank(), nr = parallel::nRanks();
    SearchPart part = buildSearchPart(local, addr, zoneIDLocal);
    const PolyMesh& m = part.mesh;
    const MeshGeometry& g = part.geometry;
    const label nOwn = part.nOwn, nc = m.nCells, ni = m.nInternalFaces();
    const Topology t = buildTopology(m);
    const std::vector<label>& zoneID = part.zoneID;
    auto isOwn = [&](label c) { return c < nOwn; };

    DistributedStencil out;
    label nZones = 0;
    for (label c = 0; c < nOwn; ++c) nZones = std::max(nZones, zoneID[c] + 1);
    nZones = static_cast<label>(-parallel::min(-scalar(nZones)));
    out.nZones = nZones;
    {
        std::vector<scalar> cnt(static_cast<std::size_t>(nZones), 0);
        for (label c = 0; c < nOwn; ++c) cnt[zoneID[c]] += 1;
        parallel::sum(cnt.data(), static_cast<int>(nZones));
        for (scalar x : cnt) out.nCellsPerZone.push_back(static_cast<label>(std::llround(x)));
    }
    std::vector<ZoneMesh> zones;
    for (label z = 0; z < nZones; ++z) zones.push_back(buildZone(m, zoneID, z));
    std::vector<Box> cellBoxes(static_cast<std::size_t>(nOwn));
    for (label c = 0; c < nOwn; ++c) cellBoxes[c] = cellBox(m, t, c);

    Box allBb;
    for (const Vec3& p : m.points) allBb.add(p);
    allBb = reduceBox(allBb);
    const Vec3 smallVec = s.tracking ? Vec3{} : s.tolerance * allBb.span();

    // Voxel boxes and divisions.
    std::vector<Box> patchBb(static_cast<std::size_t>(nZones));
    for (label z = 0; z < nZones; ++z) {
        Box b;
        if (s.hasSearchBox) {
            b.min = s.searchBoxMin;
            b.max = s.searchBoxMax;
        } else if (out.nCellsPerZone[z] > 0) {
            for (label c = 0; c < nOwn; ++c) {
                if (zoneID[c] != z) continue;
                b.add(cellBoxes[c].min);
                b.add(cellBoxes[c].max);
            }
            b = reduceBox(b);
            const scalar ext = scalar(1e-6) * mag(b.span());
            b.min = b.min - Vec3{ext, ext, ext};
            b.max = b.max + Vec3{ext, ext, ext};
        } else {
            b.min = allBb.min - scalar(2) * allBb.span();
            b.max = allBb.min - allBb.span();
            const scalar ext = scalar(1e-6) * mag(b.span());
            b.min = b.min - Vec3{ext, ext, ext};
            b.max = b.max + Vec3{ext, ext, ext};
        }
        patchBb[z] = b;
    }
    Divs divs{1, 1, 1};
    if (s.hasSearchBoxDivisions) {
        divs = s.searchBoxDivisions;
    } else {
        scalar e[3] = {0, 0, 0};
        for (const Patch& p : m.patches) {
            if (p.type != "empty") continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const Vec3 a = g.faceAreas[f];
                e[0] += std::abs(a.x);
                e[1] += std::abs(a.y);
                e[2] += std::abs(a.z);
            }
        }
        parallel::sum(e, 3);
        const Vec3 emptyDir{e[0], e[1], e[2]};
        const scalar mE = mag(emptyDir);
        std::array<bool, 3> solved{true, true, true};
        if (mE > 0) {
            for (int c = 0; c < 3; ++c) solved[c] = !(cmpt(emptyDir, c) / mE > 1e-6);
        }
        const int nD = int(solved[0]) + int(solved[1]) + int(solved[2]);
        const label ncAll = static_cast<label>(parallel::sum(static_cast<long long>(nOwn)));
        label nDivs = nD == 1 ? ncAll : (nD == 2 ? label(std::sqrt(scalar(ncAll))) : label(std::cbrt(scalar(ncAll))));
        for (int c = 0; c < 3; ++c) divs[c] = solved[c] ? nDivs : 1;
    }
    out.voxels = divs;
    const std::size_t nVox =
        static_cast<std::size_t>(divs[0]) * static_cast<std::size_t>(divs[1]) * static_cast<std::size_t>(divs[2]);

    // 1. markBoundaries (the voxels of every processor's faces).
    std::vector<std::vector<unsigned char>> patchParts(static_cast<std::size_t>(nZones));
    std::vector<unsigned char> allPatchTypes(static_cast<std::size_t>(nOwn), kOther);
    for (label z = 0; z < nZones; ++z) {
        auto& vox = patchParts[z];
        vox.assign(nVox, kOther);
        for (int pass = 0; pass < 2; ++pass) {
            for (const Patch& p : m.patches) {
                const bool overset = p.type == "overset";
                if (pass == 0 ? constraintPatchType(p.type) : !overset) continue;
                const unsigned char val = pass == 0 ? kPatch : kOverset;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    if (zoneID[m.owner[f]] != z) continue;
                    allPatchTypes[m.owner[f]] = val;
                    Box fb = faceBox(m, f);
                    fb.min = fb.min - smallVec;
                    fb.max = fb.max + smallVec;
                    if (patchBb[z].overlaps(fb)) fillVoxels(vox, patchBb[z], divs, fb, val, s.tracking);
                }
            }
        }
        parallel::maxBytes(vox.data(), vox.size());
    }

    // 2. markPatchesAsHoles.
    std::vector<label> cellTypes(static_cast<std::size_t>(nOwn), calculated);
    auto markHoles = [&](label srcI, label tgtI) {
        if (!patchBb[srcI].overlaps(patchBb[tgtI])) return;
        for (label c = 0; c < nOwn; ++c) {
            if (zoneID[c] != tgtI) continue;
            Box cb = cellBoxes[c];
            cb.min = cb.min - smallVec;
            cb.max = cb.max + smallVec;
            if (overlapsPatchVoxel(patchParts[srcI], patchBb[srcI], divs, cb, s.tracking)) cellTypes[c] = hole;
        }
    };
    for (label a = 0; a < nZones - 1; ++a) {
        for (label b = a + 1; b < nZones; ++b) {
            markHoles(a, b);
            markHoles(b, a);
        }
    }
    patchParts.clear();
    patchParts.shrink_to_fit();

    // 3. markDonors.
    std::vector<Candidate> donor(static_cast<std::size_t>(nOwn), Candidate{-1, -1, -1, 0});
    std::vector<label> donorZone(static_cast<std::size_t>(nOwn), -1);
    auto markDonors = [&](label dI, label aI) {
        // Donor zone dI, acceptor zone aI.
        const ZoneMesh& dz = zones[dI];
        const ZoneMesh& az = zones[aI];
        // The donor zone's tree box (as waveDonors: cell boxes and centres,
        // slightly wider), over all processors.
        Box tbb;
        std::vector<Box> boxes(static_cast<std::size_t>(nOwn));
        Box mine;
        for (label c = 0; c < nOwn; ++c) {
            if (zoneID[c] != dI) continue;
            Box b = cellBoxes[c];
            b.add(g.cellCentres[c]);
            boxes[c] = b;
            tbb.add(b.min);
            tbb.add(b.max);
        }
        tbb = reduceBox(tbb);
        if (out.nCellsPerZone[dI] == 0) return;
        {
            const scalar ext = scalar(1e-4) * mag(tbb.span()) + scalar(kRootVSmall);
            tbb.min = tbb.min - Vec3{ext, ext, ext};
            tbb.max = tbb.max + Vec3{ext, ext, ext};
        }
        const Vec3 span = tbb.span();
        const scalar big = std::max(span.x, std::max(span.y, span.z));
        const scalar tol = scalar(1e-9) * big + scalar(1e-12);
        for (label c = 0; c < nOwn; ++c) {
            if (zoneID[c] != dI) continue;
            mine.add(boxes[c].min - Vec3{tol, tol, tol});
            mine.add(boxes[c].max + Vec3{tol, tol, tol});
        }
        std::vector<double> mb{double(mine.min.x), double(mine.min.y), double(mine.min.z),
                               double(mine.max.x), double(mine.max.y), double(mine.max.z)};
        const std::vector<double> allMb = parallel::allGathervOf(mb);
        auto inBox = [](const double* b, const Vec3& p) {
            return double(p.x) >= b[0] && double(p.x) <= b[3] && double(p.y) >= b[1] && double(p.y) <= b[4] &&
                   double(p.z) >= b[2] && double(p.z) <= b[5];
        };
        // Queries: the acceptor centres inside the tree box, to every
        // processor whose donor cells may hold them.
        std::vector<std::vector<Query>> qs(static_cast<std::size_t>(nr));
        for (label c = 0; c < nOwn; ++c) {
            if (zoneID[c] != aI) continue;
            const Vec3 cc = g.cellCentres[c];
            const bool inBb = cc.x >= tbb.min.x && cc.x <= tbb.max.x && cc.y >= tbb.min.y && cc.y <= tbb.max.y &&
                              cc.z >= tbb.min.z && cc.z <= tbb.max.z;
            if (!inBb) continue;
            for (int r = 0; r < nr; ++r)
                if (inBox(&allMb[static_cast<std::size_t>(6 * r)], cc))
                    qs[r].push_back(Query{double(cc.x), double(cc.y), double(cc.z), c});
        }
        const std::vector<std::vector<Query>> rq = exchangeLists(qs, 7620);
        // Answers: every own donor cell holding the point.
        TetBasePoints basePts(m, g, dz);
        std::vector<std::vector<Answer>> as(static_cast<std::size_t>(nr));
        {
            // A uniform grid of own donor cells (boxes with the tolerance).
            label nd = 0;
            for (label c = 0; c < nOwn; ++c) nd += zoneID[c] == dI ? 1 : 0;
            const Box gb{mine.min, mine.max};
            const Vec3 gs = gb.span();
            const scalar gbig = std::max(gs.x, std::max(gs.y, gs.z));
            int ext = 0;
            for (int d = 0; d < 3; ++d)
                if (cmpt(gs, d) > scalar(1e-3) * gbig) ++ext;
            const double per = std::pow(std::max(1.0, nd / 2.0), 1.0 / std::max(1, ext));
            std::array<label, 3> nb{1, 1, 1};
            for (int d = 0; d < 3; ++d)
                if (cmpt(gs, d) > scalar(1e-3) * gbig)
                    nb[d] = std::max<label>(1, std::min<label>(1024, static_cast<label>(per)));
            auto binOf = [&](scalar x, int d) {
                const scalar w = cmpt(gs, d) / nb[d];
                if (!(w > 0)) return label(0);
                const scalar r = (x - cmpt(gb.min, d)) / w;
                const label i = r > 0 ? static_cast<label>(r) : 0;
                return i < nb[d] ? i : nb[d] - 1;
            };
            const label nBins = nb[0] * nb[1] * nb[2];
            // The bins (CSR, cells ascending in each) depend only on the
            // donor cells, their boxes and the tolerance: kept per zone and
            // reused while all three are equal bit for bit (a zone that does
            // not move).
            struct BinCache {
                label zone = -1;
                std::vector<label> zoneID;
                std::vector<Box> boxes;
                scalar tol = 0;
                Box mine;
                std::vector<label> off, cells;
            };
            thread_local std::vector<BinCache> binCaches;
            const auto sameBytes = [](const auto& x, const auto& y) {
                return x.size() == y.size() &&
                       (x.empty() || std::memcmp(x.data(), y.data(), x.size() * sizeof(x[0])) == 0);
            };
            BinCache* hit = nullptr;
            for (BinCache& bc : binCaches)
                if (bc.zone == dI && bc.tol == tol && std::memcmp(&bc.mine, &mine, sizeof(Box)) == 0 &&
                    sameBytes(bc.zoneID, zoneID) && sameBytes(bc.boxes, boxes))
                    hit = &bc;
            if (!hit) {
                std::vector<label> off(static_cast<std::size_t>(nBins) + 1, 0);
                std::vector<std::array<label, 6>> rng;
                std::vector<label> zc;
                for (label c = 0; c < nOwn; ++c) {
                    if (zoneID[c] != dI) continue;
                    const Box& b = boxes[c];
                    std::array<label, 6> r{};
                    for (int d = 0; d < 3; ++d) {
                        r[d] = binOf(cmpt(b.min, d) - tol, d);
                        r[3 + d] = binOf(cmpt(b.max, d) + tol, d);
                    }
                    for (label z = r[2]; z <= r[5]; ++z)
                        for (label y = r[1]; y <= r[4]; ++y)
                            for (label x = r[0]; x <= r[3]; ++x)
                                ++off[static_cast<std::size_t>((z * nb[1] + y) * nb[0] + x) + 1];
                    rng.push_back(r);
                    zc.push_back(c);
                }
                for (label k = 0; k < nBins; ++k)
                    off[static_cast<std::size_t>(k) + 1] += off[static_cast<std::size_t>(k)];
                std::vector<label> cells(static_cast<std::size_t>(off.back()));
                std::vector<label> fill(off.begin(), off.end() - 1);
                for (std::size_t i = 0; i < zc.size(); ++i) {
                    const auto& r = rng[i];
                    for (label z = r[2]; z <= r[5]; ++z)
                        for (label y = r[1]; y <= r[4]; ++y)
                            for (label x = r[0]; x <= r[3]; ++x)
                                cells[static_cast<std::size_t>(
                                    fill[static_cast<std::size_t>((z * nb[1] + y) * nb[0] + x)]++)] = zc[i];
                }
                for (BinCache& bc : binCaches)
                    if (bc.zone == dI) hit = &bc;
                if (!hit) {
                    if (binCaches.size() >= 8) binCaches.erase(binCaches.begin());
                    binCaches.emplace_back();
                    hit = &binCaches.back();
                    hit->zone = dI;
                }
                hit->zoneID = zoneID;
                hit->boxes = boxes;
                hit->tol = tol;
                hit->mine = mine;
                hit->off = std::move(off);
                hit->cells = std::move(cells);
            }
            const std::vector<label>& binOff = hit->off;
            const std::vector<label>& binCells = hit->cells;
            for (int r = 0; r < nr; ++r) {
                for (const Query& q : rq[r]) {
                    const Vec3 p{scalar(q.x), scalar(q.y), scalar(q.z)};
                    const label k = (binOf(p.z, 2) * nb[1] + binOf(p.y, 1)) * nb[0] + binOf(p.x, 0);
                    for (label j = binOff[static_cast<std::size_t>(k)]; j < binOff[static_cast<std::size_t>(k) + 1];
                         ++j) {
                        const label c = binCells[static_cast<std::size_t>(j)];
                        const Box& b = boxes[c];
                        if (p.x < b.min.x - tol || p.x > b.max.x + tol || p.y < b.min.y - tol || p.y > b.max.y + tol ||
                            p.z < b.min.z - tol || p.z > b.max.z + tol)
                            continue;
                        if (pointInCell(m, t, g, basePts, c, p))
                            as[r].push_back(Answer{q.cell, Candidate{part.cellGlobal[c], c, me, cellTypes[c]}});
                    }
                }
            }
        }
        const std::vector<std::vector<Answer>> ra = exchangeLists(as, 7621);
        // C(y): the candidates of each own acceptor cell, by undecomposed cell.
        std::vector<std::vector<Candidate>> cand(static_cast<std::size_t>(nc));
        for (int r = 0; r < nr; ++r)
            for (const Answer& x : ra[r]) cand[x.cell].push_back(x.c);
        for (label c = 0; c < nOwn; ++c) {
            auto& v = cand[c];
            std::sort(v.begin(), v.end(), [](const Candidate& x, const Candidate& y) { return x.global < y.global; });
        }
        // ... and of the halo cells.
        {
            std::vector<std::vector<Candidate>> sendC;
            for (const auto& pp : addr.procPatches) {
                const Patch& p = local.patches[pp.first];
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const label c = local.owner[f];
                    sendC.push_back(zoneID[c] == aI ? cand[c] : std::vector<Candidate>{});
                }
            }
            const auto recvC = swapListsAcrossProcessorFaces(local, addr, sendC);
            for (std::size_t k = 0; k < recvC.size(); ++k) cand[part.ghostCell[k]] = recvC[k];
        }

        // The walk's tables: for each own acceptor y with candidates, each
        // subset-internal face to a cell x with candidates, and each
        // candidate gx of x, the candidate of y that the walk's updateCell
        // gives from gx (gx itself, else the first of gx's donor-zone
        // neighbours that holds y's centre), or none.
        struct Ask {
            label donorLocal;  // gx on the asked processor
            label yCell;       // asker's own cell
            label slot;        // position in the asker's table list
        };
        std::vector<label> table;  // entries: candidate index of y, -1: none
        std::vector<WalkHalf> halves;
        std::vector<std::vector<Ask>> asks(static_cast<std::size_t>(nr));
        for (label y = 0; y < nOwn; ++y) {
            if (zoneID[y] != aI || cand[y].empty()) continue;
            const label ly = az.local[y];
            for (label k = az.faceOffsets[ly]; k < az.faceOffsets[ly + 1]; ++k) {
                const label f = az.faces[k];
                if (az.faceNeighbour[f] < 0) continue;  // boundary or exposed
                const label x = az.faceOwner[f] == y ? az.faceNeighbour[f] : az.faceOwner[f];
                if (cand[x].empty()) continue;
                WalkHalf h{part.faceGlobal[f],
                           part.cellGlobal[y],
                           part.cellGlobal[x],
                           m.owner[f] == y ? 1 : 0,
                           static_cast<label>(cand[x].size()),
                           static_cast<label>(table.size())};
                for (const Candidate& gx : cand[x]) {
                    label r = -1;
                    for (std::size_t i = 0; i < cand[y].size(); ++i)
                        if (cand[y][i].global == gx.global) r = static_cast<label>(i);
                    if (r < 0) asks[gx.proc].push_back(Ask{gx.local, y, static_cast<label>(table.size())});
                    table.push_back(r);
                }
                halves.push_back(h);
            }
        }
        {
            // Ask the donors' processors: gx's subset neighbours in order;
            // the asker picks the first that is one of y's candidates.
            const auto ra2 = exchangeLists(asks, 7622);
            std::vector<std::vector<label>> nbLists(static_cast<std::size_t>(nr));
            for (int r = 0; r < nr; ++r) {
                for (const Ask& q : ra2[r]) {
                    const label ld = dz.local[q.donorLocal];
                    std::vector<label>& v = nbLists[r];
                    v.push_back(dz.cellCellOffsets[ld + 1] - dz.cellCellOffsets[ld]);
                    for (label j = dz.cellCellOffsets[ld]; j < dz.cellCellOffsets[ld + 1]; ++j)
                        v.push_back(part.cellGlobal[dz.cellCells[j]]);
                }
            }
            const auto rn = exchangeLists(nbLists, 7623);
            for (int r = 0; r < nr; ++r) {
                std::size_t pos = 0;
                for (const Ask& q : asks[r]) {
                    const label cnt = rn[r][pos++];
                    label res = -1;
                    for (label j = 0; j < cnt; ++j, ++pos) {
                        if (res >= 0) continue;
                        const label nbg = rn[r][pos];
                        for (std::size_t i = 0; i < cand[q.yCell].size(); ++i)
                            if (cand[q.yCell][i].global == nbg) res = static_cast<label>(i);
                    }
                    table[q.slot] = res;
                }
            }
        }
        // Cells of the summary.
        std::vector<WalkCell> wcells;
        for (label y = 0; y < nOwn; ++y) {
            if (zoneID[y] != aI || cand[y].empty()) continue;
            const label ly = az.local[y];
            WalkCell w{part.cellGlobal[y], static_cast<label>(cand[y].size()), -1};
            const label f0 = az.faces[az.faceOffsets[ly]];
            if (az.faceNeighbour[f0] >= 0) {
                const label x = az.faceOwner[f0] == y ? az.faceNeighbour[f0] : az.faceOwner[f0];
                w.firstFace = part.faceGlobal[f0];
                if (cand[x].empty()) w.firstFace = -1;
            }
            wcells.push_back(w);
        }

        // Every processor replays the walk on the whole summary.
        const std::vector<WalkCell> AW = parallel::allGathervOf(wcells);
        std::vector<int> hcounts, tabCounts;
        std::vector<WalkHalf> AH = parallel::allGathervOf(halves, &hcounts);
        const std::vector<label> AT = parallel::allGathervOf(table, &tabCounts);
        {
            // Table starts: per processor offset.
            std::size_t k = 0, toff = 0;
            for (std::size_t r = 0; r < hcounts.size(); ++r) {
                for (int i = 0; i < hcounts[r]; ++i, ++k) AH[k].tabStart += static_cast<label>(toff);
                toff += static_cast<std::size_t>(tabCounts[r]);
            }
        }
        std::vector<label> order(AW.size());
        std::iota(order.begin(), order.end(), label(0));
        std::sort(order.begin(), order.end(), [&](label x, label y) { return AW[x].global < AW[y].global; });
        std::vector<label> sortedGlobal(AW.size());
        for (std::size_t i = 0; i < order.size(); ++i) sortedGlobal[i] = AW[order[i]].global;
        auto idxOf = [&](label gc) {
            const auto it = std::lower_bound(sortedGlobal.begin(), sortedGlobal.end(), gc);
            return static_cast<label>(it - sortedGlobal.begin());
        };
        const label nW = static_cast<label>(AW.size());
        // Faces: pairs of halves, by undecomposed face.
        std::vector<label> hOrder(AH.size());
        std::iota(hOrder.begin(), hOrder.end(), label(0));
        std::sort(hOrder.begin(), hOrder.end(), [&](label x, label y) {
            return AH[x].face != AH[y].face ? AH[x].face < AH[y].face : AH[x].isOwner > AH[y].isOwner;
        });
        // Per face: owner half, neighbour half.
        struct WFace {
            label face, own, nei;  // walk cell indices
            label hOwn, hNei;      // halves (table for the owner / for the neighbour)
        };
        std::vector<WFace> wf;
        for (std::size_t i = 0; i + 1 < hOrder.size();) {
            const WalkHalf& a = AH[hOrder[i]];
            const WalkHalf& b = AH[hOrder[i + 1]];
            if (a.face != b.face) throw std::logic_error("overset: unpaired face in the walk summary");
            const WalkHalf& o = a.isOwner ? a : b;
            const WalkHalf& n = a.isOwner ? b : a;
            wf.push_back(WFace{a.face, idxOf(o.cell), idxOf(n.cell), a.isOwner ? hOrder[i] : hOrder[i + 1],
                               a.isOwner ? hOrder[i + 1] : hOrder[i]});
            i += 2;
        }
        if (hOrder.size() % 2 != 0) throw std::logic_error("overset: unpaired face in the walk summary");
        // Per cell: its faces as in the subset (owned by face, then
        // neighboured by face).
        std::vector<label> cfOff(static_cast<std::size_t>(nW) + 1, 0), cf;
        for (const WFace& x : wf) {
            ++cfOff[x.own + 1];
            ++cfOff[x.nei + 1];
        }
        for (label i = 0; i < nW; ++i) cfOff[i + 1] += cfOff[i];
        cf.assign(static_cast<std::size_t>(cfOff[nW]), -1);
        {
            std::vector<label> fill(cfOff.begin(), cfOff.end() - 1);
            for (std::size_t k = 0; k < wf.size(); ++k) cf[fill[wf[k].own]++] = static_cast<label>(k);
            for (std::size_t k = 0; k < wf.size(); ++k) cf[fill[wf[k].nei]++] = static_cast<label>(k);
        }
        auto faceIndex = [&](label gface) {
            const auto it =
                std::lower_bound(wf.begin(), wf.end(), gface, [](const WFace& x, label v) { return x.face < v; });
            return it != wf.end() && it->face == gface ? static_cast<label>(it - wf.begin()) : label(-1);
        };
        // The walk. Info on a face: (cell that set it, its candidate index).
        constexpr label unset = -2;
        std::vector<label> cellData(static_cast<std::size_t>(nW), unset);
        std::vector<label> faceFrom(wf.size(), -1), faceK(wf.size(), -1);
        std::vector<char> faceChanged(wf.size(), 0), cellChanged(static_cast<std::size_t>(nW), 0);
        // updateCell(x, info from cell `from` across face k).
        auto updateCell = [&](label x, label fi, label from, label kk) -> bool {
            if (cellData[x] != unset) return false;
            if (from == x) {
                cellData[x] = kk;
                return true;
            }
            const WFace& w = wf[fi];
            const WalkHalf& h = AH[x == w.own ? w.hOwn : w.hNei];
            const label r = AT[static_cast<std::size_t>(h.tabStart + kk)];
            if (r < 0) return false;
            cellData[x] = r;
            return true;
        };
        for (label start = 0; start < nW;) {
            std::vector<label> changedFaces;
            label seed = -1;
            for (; start < nW; ++start) {
                if (cellData[start] != unset) continue;
                const WalkCell& wc = AW[order[start]];
                const label fi = wc.firstFace >= 0 ? faceIndex(wc.firstFace) : -1;
                seed = start;
                if (fi < 0) {
                    // The first face leads nowhere: the seed alone.
                    cellData[start] = 0;
                    break;
                }
                faceFrom[fi] = start;
                faceK[fi] = 0;
                changedFaces.push_back(fi);
                faceChanged[fi] = 1;
                break;
            }
            if (seed < 0) break;
            std::vector<label> changedCells;
            if (changedFaces.empty()) {
                cellChanged[seed] = 1;
                changedCells.push_back(seed);
            }
            while (true) {
                for (label fi : changedFaces) {
                    const label from = faceFrom[fi], kk = faceK[fi];
                    for (label x : {wf[fi].own, wf[fi].nei}) {
                        if (updateCell(x, fi, from, kk) && !cellChanged[x]) {
                            cellChanged[x] = 1;
                            changedCells.push_back(x);
                        }
                    }
                    faceChanged[fi] = 0;
                }
                changedFaces.clear();
                if (changedCells.empty()) break;
                for (label c : changedCells) {
                    for (label j = cfOff[c]; j < cfOff[c + 1]; ++j) {
                        const label fi = cf[j];
                        if (faceFrom[fi] == -1) {
                            faceFrom[fi] = c;
                            faceK[fi] = cellData[c];
                            if (!faceChanged[fi]) {
                                faceChanged[fi] = 1;
                                changedFaces.push_back(fi);
                            }
                        }
                    }
                    cellChanged[c] = 0;
                }
                changedCells.clear();
                if (changedFaces.empty()) break;
            }
            if (cellData[seed] == unset) cellData[seed] = -1;
        }
        // The own cells' donors from this pair. Control
        // VELA_OVERSET_WALK_LOWEST=1: the lowest candidate, without the
        // walk (as a plain search; differs where the walk order decides).
        const char* lowestEnv = std::getenv("VELA_OVERSET_WALK_LOWEST");
        const bool lowest = lowestEnv && std::string(lowestEnv) == "1";
        // VELA_OVERSET_WALK_REPORT=1: the number of acceptors whose donor
        // only the walk order gives (not the lowest candidate), on stderr.
        if (const char* rep = std::getenv("VELA_OVERSET_WALK_REPORT"); rep && std::string(rep) == "1") {
            long long nWalk = 0;
            for (label i = 0; i < nW; ++i)
                if (cellData[i] > 0) ++nWalk;
            if (me == 0)
                std::fprintf(
                    stderr,
                    "overset walk: zone %ld from zone %ld: %lld acceptors take a donor only the walk order gives\n",
                    long(aI), long(dI), nWalk);
        }
        for (label y = 0; y < nOwn; ++y) {
            if (zoneID[y] != aI || cand[y].empty()) continue;
            const label r = lowest ? 0 : cellData[idxOf(part.cellGlobal[y])];
            if (r < 0) continue;
            const Candidate& d = cand[y][static_cast<std::size_t>(r)];
            // v1912 skips hole donors; v2412 skips hole acceptors instead.
            if ((s.porousDonors ? cellTypes[y] : d.type) == hole) continue;
            if (betterDonor(aI, donorZone[y], dI)) {
                donor[y] = d;
                donorZone[y] = dI;
            }
        }
    };
    for (label a = 0; a < nZones - 1; ++a) {
        for (label b = a + 1; b < nZones; ++b) {
            markDonors(b, a);
            markDonors(a, b);
        }
    }

    // Cell values of the halo cells (one per processor face, then
    // scattered to the part's halo cells).
    auto haloOf = [&](const std::vector<label>& own) {
        std::vector<label> send;
        for (const auto& pp : addr.procPatches) {
            const Patch& p = local.patches[pp.first];
            for (label f = p.start; f < p.start + p.size; ++f) send.push_back(own[local.owner[f]]);
        }
        const std::vector<label> recv = swapAcrossProcessorFaces(local, addr, send);
        std::vector<label> all(own.begin(), own.end());
        all.resize(static_cast<std::size_t>(nc), 0);
        for (std::size_t k = 0; k < recv.size(); ++k) all[part.ghostCell[k]] = recv[k];
        return all;
    };
    // Values of cells on any processor (by processor and cell there).
    auto fetch = [&](const std::vector<std::pair<int, label>>& want, const std::vector<label>& own, int tag) {
        std::vector<std::vector<label>> q(static_cast<std::size_t>(nr));
        for (const auto& w : want) q[w.first].push_back(w.second);
        const auto rq = exchangeLists(q, tag);
        std::vector<std::vector<label>> ans(static_cast<std::size_t>(nr));
        for (int r = 0; r < nr; ++r)
            for (label c : rq[r]) ans[r].push_back(own[c]);
        const auto ra = exchangeLists(ans, tag + 1);
        std::vector<std::size_t> pos(static_cast<std::size_t>(nr), 0);
        std::vector<label> res;
        for (const auto& w : want) res.push_back(ra[w.first][pos[w.first]++]);
        return res;
    };

    // 4. Overset patch cells; holes that became calculated.
    for (label c = 0; c < nOwn; ++c) {
        if (cellTypes[c] != hole && allPatchTypes[c] == kOverset)
            cellTypes[c] = donor[c].global >= 0 ? interpolated : hole;
    }
    auto holesBecomingCalculated = [&] {
        if (static_cast<label>(previousCellTypes.size()) != nOwn) return;
        for (label c = 0; c < nOwn; ++c) {
            if (cellTypes[c] == calculated && previousCellTypes[c] == hole)
                cellTypes[c] = donor[c].global < 0 ? hole : interpolated;
        }
    };
    if (!s.porousDonors) holesBecomingCalculated();

    // 5. findHoles: regions split by faces between holes and non-holes,
    // joined across processors.
    {
        const std::vector<label> types = haloOf(cellTypes);
        auto blockedFace = [&](label f) { return (types[m.owner[f]] == hole) != (types[m.neighbour[f]] == hole); };
        std::vector<label> region(static_cast<std::size_t>(nOwn), -1);
        label nRegions = 0;
        {
            std::vector<label> stack;
            for (label c0 = 0; c0 < nOwn; ++c0) {
                if (region[c0] >= 0) continue;
                region[c0] = nRegions;
                stack.push_back(c0);
                while (!stack.empty()) {
                    const label c = stack.back();
                    stack.pop_back();
                    for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
                        const label f = t.cellFaces[k];
                        if (f >= ni || blockedFace(f)) continue;
                        const label o = m.owner[f] == c ? m.neighbour[f] : m.owner[f];
                        if (isOwn(o) && region[o] < 0) {
                            region[o] = nRegions;
                            stack.push_back(o);
                        }
                    }
                }
                ++nRegions;
            }
        }
        // Global region numbers: this processor's regions after the
        // regions of the processors before it; joined across open
        // processor faces (union-find over all processors' links).
        const std::vector<long long> nAll = parallel::allGather(static_cast<long long>(nRegions));
        std::vector<long long> first(nAll.size() + 1, 0);
        for (std::size_t r = 0; r < nAll.size(); ++r) first[r + 1] = first[r] + nAll[r];
        const long long myFirst = first[static_cast<std::size_t>(me)];
        std::vector<label> gReg(static_cast<std::size_t>(nOwn));
        for (label c = 0; c < nOwn; ++c) gReg[c] = static_cast<label>(myFirst + region[c]);
        const std::vector<label> gRegAll = haloOf(gReg);
        std::vector<long long> links;
        for (label f = 0; f < ni; ++f) {
            const label o = m.owner[f], n = m.neighbour[f];
            if (isOwn(o) && isOwn(n)) continue;
            if (blockedFace(f)) continue;
            links.push_back(gRegAll[o]);
            links.push_back(gRegAll[n]);
        }
        const std::vector<long long> allLinks = parallel::allGathervOf(links);
        const std::size_t nG = static_cast<std::size_t>(first.back());
        std::vector<long long> parent(nG);
        std::iota(parent.begin(), parent.end(), 0LL);
        std::function<long long(long long)> findRoot = [&](long long x) {
            while (parent[static_cast<std::size_t>(x)] != x) {
                parent[static_cast<std::size_t>(x)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
                x = parent[static_cast<std::size_t>(x)];
            }
            return x;
        };
        for (std::size_t i = 0; i + 1 < allLinks.size(); i += 2) {
            const long long a = findRoot(allLinks[i]), b = findRoot(allLinks[i + 1]);
            if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        }
        // Region types (0, 1: bounded by holes, 2: reaches a wall-like
        // patch): the maximum over the joined region.
        std::vector<scalar> rtype(nG, 0);
        for (label f = 0; f < ni; ++f) {
            if (!blockedFace(f)) continue;
            for (label c : {m.owner[f], m.neighbour[f]}) {
                if (!isOwn(c) || types[c] == hole) continue;
                auto& v = rtype[static_cast<std::size_t>(findRoot(gReg[c]))];
                v = std::max(v, scalar(1));
            }
        }
        for (const Patch& p : m.patches) {
            if (p.type == "overset" || constraintPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                if (cellTypes[c] != hole) rtype[static_cast<std::size_t>(findRoot(gReg[c]))] = 2;
            }
        }
        parallel::max(rtype.data(), static_cast<int>(nG));
        // Overset patch cells whose donor is in a region reaching a wall.
        std::vector<std::pair<int, label>> want;
        std::vector<label> wantCell;
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                if (donor[c].global < 0) continue;
                want.push_back({donor[c].proc, donor[c].local});
                wantCell.push_back(c);
            }
        }
        while (true) {
            std::vector<label> cellRt(static_cast<std::size_t>(nOwn));
            for (label c = 0; c < nOwn; ++c)
                cellRt[c] = static_cast<label>(rtype[static_cast<std::size_t>(findRoot(gReg[c]))]);
            const std::vector<label> donorRt = fetch(want, cellRt, 7630);
            std::vector<scalar> raise(nG, 0);
            long long nChanged = 0;
            for (std::size_t i = 0; i < wantCell.size(); ++i) {
                const auto r = static_cast<std::size_t>(findRoot(gReg[wantCell[i]]));
                if (rtype[r] != 2 && donorRt[i] == 2) {
                    raise[r] = 2;
                    ++nChanged;
                }
            }
            if (parallel::sum(nChanged) == 0) break;
            parallel::max(raise.data(), static_cast<int>(nG));
            for (std::size_t r = 0; r < nG; ++r) rtype[r] = std::max(rtype[r], raise[r]);
        }
        for (label c = 0; c < nOwn; ++c)
            if (rtype[static_cast<std::size_t>(findRoot(gReg[c]))] == 1 && cellTypes[c] != hole) cellTypes[c] = hole;
    }

    // 5b. v2412 holeLayers/useLayer.
    for (label layer = 1; layer < s.useLayer; ++layer) {
        const std::vector<label> types = haloOf(cellTypes);
        std::vector<char> grow(static_cast<std::size_t>(nOwn), 0);
        for (label f = 0; f < ni; ++f) {
            const label o = m.owner[f], n = m.neighbour[f];
            if ((types[o] == hole) != (types[n] == hole)) {
                const label c = types[o] == hole ? n : o;
                if (isOwn(c)) grow[c] = 1;
            }
        }
        for (label c = 0; c < nOwn; ++c)
            if (grow[c]) cellTypes[c] = hole;
    }
    if (s.porousDonors) {
        for (label c = 0; c < nOwn; ++c)
            if (cellTypes[c] == hole) donor[c] = Candidate{-1, -1, -1, 0};
    }

    // 6. walkFront, one front step at a time on all processors.
    std::vector<scalar> weight(static_cast<std::size_t>(nOwn), 0);
    {
        const label nf = m.nFaces();
        const std::vector<label> types0 = haloOf(cellTypes);
        std::vector<char> isFront(static_cast<std::size_t>(nf), 0);
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f)
                if (cellTypes[m.owner[f]] == interpolated) isFront[f] = 1;
        }
        for (label f = 0; f < ni; ++f)
            if ((types0[m.owner[f]] == hole) != (types0[m.neighbour[f]] == hole)) isFront[f] = 1;
        std::vector<scalar> fraction(static_cast<std::size_t>(nf), 0);
        for (label f = 0; f < nf; ++f)
            if (isFront[f]) fraction[f] = 1;
        // Part faces across processor faces, by processor face (ghost) order.
        std::vector<label> procFace;
        for (const auto& pp : addr.procPatches) {
            const Patch& p = local.patches[pp.first];
            for (label f = p.start; f < p.start + p.size; ++f) procFace.push_back(-1);
        }
        for (label f = 0; f < nf; ++f) {
            const label lf = part.faceLocal[static_cast<std::size_t>(f)];
            if (lf < local.nInternalFaces()) continue;
            label k = 0;
            for (const auto& pp : addr.procPatches) {
                const Patch& p = local.patches[pp.first];
                if (lf >= p.start && lf < p.start + p.size) {
                    procFace[static_cast<std::size_t>(k + lf - p.start)] = f;
                    break;
                }
                k += p.size;
            }
        }
        auto anyFront = [&] {
            const bool mine = std::any_of(isFront.begin(), isFront.end(), [](char x) { return x != 0; });
            return parallel::any(mine);
        };
        while (anyFront()) {
            std::vector<scalar> newFraction(fraction);
            auto seedCell = [&](label c, scalar wanted) {
                for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
                    const label f = t.cellFaces[k];
                    if (newFraction[f] < wanted) newFraction[f] = wanted;
                }
            };
            auto visit = [&](label c, scalar fr) {
                if (!isOwn(c) || cellTypes[c] == hole || !(weight[c] < fr)) return;
                if (donor[c].global >= 0) {
                    weight[c] = fr;
                    cellTypes[c] = interpolated;
                    seedCell(c, fr - s.layerRelax);
                } else {
                    weight[c] = 0;
                    cellTypes[c] = hole;
                    seedCell(c, 1);
                }
            };
            for (label f = 0; f < nf; ++f) {
                if (!isFront[f]) continue;
                visit(m.owner[f], fraction[f]);
                if (f < ni) visit(m.neighbour[f], fraction[f]);
            }
            // Processor faces: the larger of both sides' fractions.
            std::vector<scalar> sendF;
            for (label f : procFace) sendF.push_back(newFraction[f]);
            const std::vector<scalar> recvF = swapAcrossProcessorFaces(local, addr, sendF);
            for (std::size_t k = 0; k < procFace.size(); ++k)
                newFraction[procFace[k]] = std::max(newFraction[procFace[k]], recvF[k]);
            for (label f = 0; f < nf; ++f) isFront[f] = newFraction[f] > fraction[f] ? 1 : 0;
            fraction.swap(newFraction);
        }
    }

    if (s.porousDonors) holesBecomingCalculated();

    // 6b. v2412 porous acceptors (donor types after the front walk).
    if (s.porousDonors) {
        std::vector<std::pair<int, label>> want;
        std::vector<label> wantCell;
        for (label c = 0; c < nOwn; ++c) {
            if (cellTypes[c] != interpolated || donor[c].global < 0) continue;
            want.push_back({donor[c].proc, donor[c].local});
            wantCell.push_back(c);
        }
        const std::vector<label> walked = cellTypes;
        const std::vector<label> dt = fetch(want, walked, 7640);
        for (std::size_t i = 0; i < wantCell.size(); ++i)
            if (dt[i] == hole || (!s.allowInterpolatedDonors && dt[i] == interpolated)) cellTypes[wantCell[i]] = porous;
    }

    // 7. createStencil, by the donors' processors.
    {
        const std::vector<label> types = haloOf(cellTypes);
        struct StencilAsk {
            double x, y, z;
            label donorLocal;
        };
        struct StencilEntry {
            int proc;
            label local;
            double w;
        };
        std::vector<std::vector<StencilAsk>> asks(static_cast<std::size_t>(nr));
        std::vector<label> askCells;
        for (label c = 0; c < nOwn; ++c) {
            if (cellTypes[c] != interpolated) continue;
            if (donor[c].global < 0) throw std::logic_error("overset: interpolated cell without a donor");
            const Vec3 sc = g.cellCentres[c];
            asks[donor[c].proc].push_back(StencilAsk{double(sc.x), double(sc.y), double(sc.z), donor[c].local});
            askCells.push_back(c);
        }
        const auto ra = exchangeLists(asks, 7650);
        std::vector<std::vector<StencilEntry>> ans(static_cast<std::size_t>(nr));
        for (int r = 0; r < nr; ++r) {
            for (const StencilAsk& q : ra[r]) {
                const label d = q.donorLocal;
                std::vector<label> st;
                std::vector<Vec3> pts;
                if (types[d] != hole) {
                    st.push_back(d);
                    pts.push_back(g.cellCentres[d]);
                }
                for (label k = t.cellFaceOffsets[d]; k < t.cellFaceOffsets[d + 1]; ++k) {
                    const label f = t.cellFaces[k];
                    if (f >= ni) continue;
                    const label nb = m.owner[f] == d ? m.neighbour[f] : m.owner[f];
                    if (types[nb] == hole) continue;
                    if (std::find(st.begin(), st.end(), nb) != st.end()) continue;
                    st.push_back(nb);
                    pts.push_back(g.cellCentres[nb]);
                }
                const Vec3 sample{scalar(q.x), scalar(q.y), scalar(q.z)};
                std::vector<scalar> w(st.size(), 0);
                if (s.method == "leastSquares") {
                    const std::vector<double> lw = leastSquaresWeights(sample, pts);
                    for (std::size_t i = 0; i < st.size(); ++i) w[i] = static_cast<scalar>(lw[i]);
                } else {
                    scalar sum = 0;
                    bool exact = false;
                    for (std::size_t i = 0; i < st.size(); ++i) {
                        const scalar dd = mag(sample - pts[i]);
                        if (dd > kRootVSmall) {
                            w[i] = 1 / dd;
                            sum += w[i];
                        } else {
                            std::fill(w.begin(), w.end(), scalar(0));
                            w[i] = 1;
                            exact = true;
                            break;
                        }
                    }
                    if (!exact)
                        for (scalar& x : w) x /= sum;
                }
                // Count first, then the entries.
                ans[r].push_back(StencilEntry{-1, static_cast<label>(st.size()), 0});
                for (std::size_t i = 0; i < st.size(); ++i)
                    ans[r].push_back(StencilEntry{part.cellProc[st[i]], part.cellLocal[st[i]], double(w[i])});
            }
        }
        const auto rans = exchangeLists(ans, 7651);
        std::vector<std::size_t> pos(static_cast<std::size_t>(nr), 0);
        std::vector<std::vector<StencilEntry>> per(static_cast<std::size_t>(nOwn));
        for (label c : askCells) {
            const int r = donor[c].proc;
            const label cnt = rans[r][pos[r]++].local;
            for (label i = 0; i < cnt; ++i) per[c].push_back(rans[r][pos[r]++]);
        }
        out.stencilOffsets.assign(static_cast<std::size_t>(nOwn) + 1, 0);
        for (label c = 0; c < nOwn; ++c) {
            if (cellTypes[c] == interpolated) out.interpolationCells.push_back(c);
            for (const StencilEntry& e : per[c]) {
                out.stencilProc.push_back(e.proc);
                out.stencilLocal.push_back(e.local);
                out.stencilWeights.push_back(static_cast<scalar>(e.w));
            }
            out.stencilOffsets[c + 1] = static_cast<label>(out.stencilProc.size());
        }
        std::vector<label> gt;
        for (label c : part.ghostCell) gt.push_back(types[c]);
        out.ghostTypes = std::move(gt);
    }
    // Remote donors: slots, and what every processor needs from this one.
    {
        for (std::size_t i = 0; i < out.stencilProc.size(); ++i)
            if (out.stencilProc[i] != me) out.remoteSlots.push_back({out.stencilProc[i], out.stencilLocal[i]});
        std::sort(out.remoteSlots.begin(), out.remoteSlots.end());
        out.remoteSlots.erase(std::unique(out.remoteSlots.begin(), out.remoteSlots.end()), out.remoteSlots.end());
        std::vector<std::vector<label>> want(static_cast<std::size_t>(nr));
        for (const auto& sl : out.remoteSlots) want[sl.first].push_back(sl.second);
        out.sendCells = exchangeLists(want, 7660);
        out.sendCells[me].clear();
    }
    out.cellTypes = std::move(cellTypes);
    out.interpolationWeight = std::move(weight);
    return out;
}

}  // namespace vela::overset
