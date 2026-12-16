// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/parallel/split_ami.hpp"

#include <array>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

namespace {

label findPatch(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<label>(i);
    return -1;
}

// One face of a split pair as gathered from its process.
struct FaceRecord {
    double area[3], centre[3], cellCentre[3];
    long long cell;     // owner cell on its process
    long long nPoints;  // vertices (in the gathered point list)
};

}  // namespace

std::vector<char> splitAmiPatches(const PolyMesh& mesh) {
    std::vector<char> split(mesh.patches.size(), 0);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type != "cyclicAMI" && p.type != "cyclicACMI" && p.type != "cyclicPeriodicAMI") continue;
        const label ni = findPatch(mesh, p.coupling.neighbourPatch);
        const label nbSize = ni >= 0 ? mesh.patches[static_cast<std::size_t>(ni)].size : 0;
        const long long gp = parallel::sum(static_cast<long long>(p.size));
        const long long gn = parallel::sum(static_cast<long long>(nbSize));
        // Whole on one process: that process holds every face of both halves.
        const bool whole = parallel::any(gp + gn > 0 && p.size == gp && nbSize == gn);
        if (!whole && p.type != "cyclicAMI") {
            io::refuse(p.type, "patch " + p.name + ": a " + p.type +
                                   " pair split between processors is not supported yet; keep "
                                   "it on one processor (decomposeParDict: preservePatches (" +
                                   p.name + " " + p.coupling.neighbourPatch + ");)");
        }
        split[pi] = whole ? 0 : 1;
    }
    return split;
}

GatheredAmiPair gatherAmiPair(const PolyMesh& mesh, const MeshGeometry& g, label pa, label pb) {
    const int nr = nRanks();
    const Patch& A = mesh.patches[static_cast<std::size_t>(pa)];
    const Patch& B = mesh.patches[static_cast<std::size_t>(pb)];
    GatheredAmiPair out;
    // Gather both halves.
    std::vector<FaceRecord> rec;
    std::vector<double> pts;
    for (const Patch* p : {&A, &B}) {
        for (label i = 0; i < p->size; ++i) {
            const label f = p->start + i;
            const label o = mesh.owner[f];
            FaceRecord r{};
            const Vec3 a = g.faceAreas[f], c = g.faceCentres[f], cc = g.cellCentres[o];
            r.area[0] = a.x, r.area[1] = a.y, r.area[2] = a.z;
            r.centre[0] = c.x, r.centre[1] = c.y, r.centre[2] = c.z;
            r.cellCentre[0] = cc.x, r.cellCentre[1] = cc.y, r.cellCentre[2] = cc.z;
            r.cell = o;
            r.nPoints = mesh.faceSize(f);
            rec.push_back(r);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const Vec3& x = mesh.points[mesh.face(f)[k]];
                pts.insert(pts.end(), {double(x.x), double(x.y), double(x.z)});
            }
        }
    }
    const std::vector<long long> sizes =
        allGathervOf(std::vector<long long>{static_cast<long long>(A.size), static_cast<long long>(B.size)});
    const std::vector<FaceRecord> all = allGathervOf(rec);
    const std::vector<double> allPts = allGathervOf(pts);

    // The gathered pair as a mesh of its own: one cell per face (at the
    // face's owner cell centre), patch A then patch B, each in process
    // order.
    std::vector<std::size_t> recStart(static_cast<std::size_t>(nr) + 1, 0), ptStart(recStart);
    for (int r = 0; r < nr; ++r) {
        const long long na = sizes[2 * r], nb = sizes[2 * r + 1];
        out.facesA.push_back(static_cast<label>(na));
        out.facesB.push_back(static_cast<label>(nb));
        recStart[r + 1] = recStart[r] + static_cast<std::size_t>(na + nb);
        std::size_t np = 0;
        for (std::size_t k = recStart[r]; k < recStart[r + 1]; ++k) np += static_cast<std::size_t>(all[k].nPoints);
        ptStart[r + 1] = ptStart[r] + 3 * np;
    }
    PolyMesh& pm = out.mesh;
    MeshGeometry& pg = out.geometry;
    std::vector<std::pair<int, long long>>& owner = out.owner;
    std::vector<label>& globalA = out.globalA;
    std::vector<label>& globalB = out.globalB;
    globalA.assign(static_cast<std::size_t>(nr), 0);
    globalB.assign(static_cast<std::size_t>(nr), 0);
    pm.faceOffsets.push_back(0);
    std::map<std::array<double, 3>, label> pointIndex;
    auto addFaces = [&](bool half) {
        for (int r = 0; r < nr; ++r) {
            (half ? globalB : globalA)[r] = static_cast<label>(owner.size());
            std::size_t k = recStart[r], q = ptStart[r];
            const long long na = sizes[2 * r];
            for (long long i = 0; i < na + sizes[2 * r + 1]; ++i, ++k) {
                const FaceRecord& fr = all[k];
                const bool inB = i >= na;
                if (inB == half) {
                    for (long long v = 0; v < fr.nPoints; ++v) {
                        // Points shared by faces of different processes are
                        // merged (identical coordinates), so the gathered
                        // patches keep their edge connectivity (the AMI walk
                        // follows face neighbours).
                        const std::array<double, 3> x{allPts[q + 3 * v], allPts[q + 3 * v + 1], allPts[q + 3 * v + 2]};
                        const auto [it, added] = pointIndex.emplace(x, static_cast<label>(pm.points.size()));
                        if (added) pm.points.push_back(Vec3{scalar(x[0]), scalar(x[1]), scalar(x[2])});
                        pm.faceVertices.push_back(it->second);
                    }
                    pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
                    pm.owner.push_back(static_cast<label>(owner.size()));
                    pg.faceAreas.push_back(Vec3{scalar(fr.area[0]), scalar(fr.area[1]), scalar(fr.area[2])});
                    pg.faceCentres.push_back(Vec3{scalar(fr.centre[0]), scalar(fr.centre[1]), scalar(fr.centre[2])});
                    pg.cellCentres.push_back(
                        Vec3{scalar(fr.cellCentre[0]), scalar(fr.cellCentre[1]), scalar(fr.cellCentre[2])});
                    pg.cellVolumes.push_back(1);
                    owner.emplace_back(r, fr.cell);
                }
                q += static_cast<std::size_t>(3 * fr.nPoints);
            }
        }
    };
    addFaces(false);
    const label nA = static_cast<label>(owner.size());
    out.nA = nA;
    addFaces(true);
    pm.nCells = static_cast<label>(owner.size());
    Patch a = A, b = B;
    a.start = 0;
    a.size = nA;
    b.start = nA;
    b.size = pm.nCells - nA;
    pm.patches = {a, b};
    return out;
}

AmiHaloPlan addSplitAmiCouplings(Couplings& cp, const PolyMesh& mesh, const MeshGeometry& g,
                                 const std::vector<char>& split) {
    AmiHaloPlan plan;
    const int me = myRank(), nr = nRanks();
    if (cp.patchGhostStart.empty()) cp.patchGhostStart.assign(mesh.patches.size(), -1);
    if (cp.donorOffsets.empty()) cp.donorOffsets.push_back(0);
    // Donors of the local ghosts: (process, cell, weight) per slot.
    struct Donor {
        int rank;
        long long cell;
        scalar w;
    };
    std::vector<std::vector<Donor>> slotDonors;
    // Donors of other processes' ghosts on this process, by receiving
    // process, in the receiver's order (both sides build the same lists).
    std::vector<std::vector<long long>> sendTo(static_cast<std::size_t>(nr));
    std::vector<std::map<long long, label>> sendSeen(static_cast<std::size_t>(nr));
    std::vector<std::vector<long long>> recvFrom(static_cast<std::size_t>(nr));
    std::vector<std::map<long long, label>> recvSeen(static_cast<std::size_t>(nr));

    for (std::size_t pa = 0; pa < mesh.patches.size(); ++pa) {
        if (!split[pa]) continue;
        const Patch& A = mesh.patches[pa];
        const label pb = findPatch(mesh, A.coupling.neighbourPatch);
        if (pb < 0) throw std::runtime_error("cyclicAMI patch " + A.name + ": neighbourPatch not found");
        if (static_cast<std::size_t>(pb) < pa) continue;  // pair handled from its lower patch
        const Patch& B = mesh.patches[static_cast<std::size_t>(pb)];

        GatheredAmiPair gathered = gatherAmiPair(mesh, g, static_cast<label>(pa), pb);
        Couplings::SplitAmi info;
        info.patchA = static_cast<label>(pa);
        info.patchB = pb;
        info.facesA = gathered.facesA;
        info.facesB = gathered.facesB;
        const PolyMesh& pm = gathered.mesh;
        const MeshGeometry& pg = gathered.geometry;
        const std::vector<std::pair<int, long long>>& owner = gathered.owner;
        const std::vector<label>& globalA = gathered.globalA;
        const std::vector<label>& globalB = gathered.globalB;
        const label nA = gathered.nA;
        const Couplings pc = buildCouplings(pm, pg);
        std::map<label, label> transformIndex;  // pair's transform -> couplings'

        // Ghosts of this process's faces, and the donor lists of every
        // process's faces (for the send/receive lists).
        for (int half = 0; half < 2; ++half) {
            const Patch& P = half ? B : A;
            const label gp = half ? pb : static_cast<label>(pa);
            const label g0 = pc.patchGhostStart[half];
            cp.patchGhostStart[static_cast<std::size_t>(gp)] = cp.nGhosts;
            if (!pc.patchPointShift.empty()) {
                if (cp.patchPointShift.empty()) cp.patchPointShift.assign(mesh.patches.size(), Vec3{0, 0, 0});
                cp.patchPointShift[static_cast<std::size_t>(gp)] = pc.patchPointShift[static_cast<std::size_t>(half)];
            }
            for (int r = 0; r < nr; ++r) {
                const label first = (half ? globalB : globalA)[r] - (half ? nA : 0);
                const label n = half ? info.facesB[r] : info.facesA[r];
                for (label i = 0; i < n; ++i) {
                    const label gm = g0 + first + i;  // ghost of the gathered pair
                    const label k0 = pc.donorOffsets[gm], k1 = pc.donorOffsets[gm + 1];
                    if (r == me) {
                        const label t = pc.ghostTransform[gm];
                        label tIndex = -1;
                        if (t >= 0) {
                            auto it = transformIndex.find(t);
                            if (it == transformIndex.end()) {
                                it = transformIndex.emplace(t, static_cast<label>(cp.transforms.size())).first;
                                cp.transforms.push_back(pc.transforms[t]);
                            }
                            tIndex = it->second;
                        }
                        cp.weight.push_back(pc.weight[gm]);
                        cp.delta.push_back(pc.delta[gm]);
                        cp.ghostFace.push_back(P.start + i);
                        cp.ghostTransform.push_back(tIndex);
                        cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
                        std::vector<Donor> d;
                        for (label k = k0; k < k1; ++k) {
                            const auto& [rank, cell] = owner[static_cast<std::size_t>(pc.donorCells[k])];
                            d.push_back({rank, cell, pc.donorWeights[k]});
                            info.donorFaces.push_back(pc.donorFaces[k]);
                            if (rank != me) {
                                auto [it, added] =
                                    recvSeen[rank].emplace(cell, static_cast<label>(recvFrom[rank].size()));
                                if (added) recvFrom[rank].push_back(cell);
                            }
                        }
                        info.ownCell.push_back(k1 - k0 == 1 && pc.donorFaces[k0] < 0 ? 1 : 0);
                        info.donorOffsets.push_back(static_cast<label>(info.donorFaces.size()));
                        plan.slots.push_back(cp.nGhosts);
                        slotDonors.push_back(std::move(d));
                        ++cp.nGhosts;
                    } else {
                        for (label k = k0; k < k1; ++k) {
                            const auto& [rank, cell] = owner[static_cast<std::size_t>(pc.donorCells[k])];
                            if (rank != me) continue;
                            auto [it, added] = sendSeen[r].emplace(cell, static_cast<label>(sendTo[r].size()));
                            if (added) sendTo[r].push_back(cell);
                        }
                    }
                }
            }
        }
        cp.splitAmi.push_back(std::move(info));
    }

    // Send and receive lists, and the slots' donor indices.
    std::map<long long, label> localIndex;
    for (int r = 0; r < nr; ++r) {
        if (!sendTo[r].empty()) {
            plan.sendProcs.push_back(r);
            for (long long c : sendTo[r]) plan.sendCells.push_back(static_cast<label>(c));
            plan.sendOffsets.push_back(static_cast<label>(plan.sendCells.size()));
        }
    }
    std::vector<label> recvBase(static_cast<std::size_t>(nr), 0);
    label nRecv = 0;
    for (int r = 0; r < nr; ++r) {
        if (recvFrom[r].empty()) continue;
        plan.recvProcs.push_back(r);
        recvBase[r] = nRecv;
        nRecv += static_cast<label>(recvFrom[r].size());
        plan.recvOffsets.push_back(nRecv);
    }
    std::vector<std::pair<std::size_t, label>> remote;  // (donor position, receive index)
    for (const auto& d : slotDonors) {
        for (const Donor& x : d) {
            if (x.rank == me) {
                auto [it, added] = localIndex.emplace(x.cell, static_cast<label>(plan.localCells.size()));
                if (added) plan.localCells.push_back(static_cast<label>(x.cell));
                plan.donors.push_back(it->second);
            } else {
                remote.emplace_back(plan.donors.size(), recvBase[x.rank] + recvSeen[x.rank].at(x.cell));
                plan.donors.push_back(-1);
            }
            plan.weights.push_back(x.w);
        }
        plan.slotOffsets.push_back(static_cast<label>(plan.donors.size()));
    }
    const label nLocal = static_cast<label>(plan.localCells.size());
    for (const auto& [pos, ri] : remote) plan.donors[pos] = nLocal + ri;
    return plan;
}

}  // namespace vela::parallel
