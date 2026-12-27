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

// The faces of a cyclic half on this process: its own faces and those of
// the processorCyclic patches that refer to it.
std::vector<label> cyclicHalfFaces(const PolyMesh& mesh, label patchi, const std::vector<ProcessorPatch>* procPatches) {
    std::vector<label> out;
    const Patch& p = mesh.patches[static_cast<std::size_t>(patchi)];
    for (label i = 0; i < p.size; ++i) out.push_back(p.start + i);
    if (procPatches)
        for (const ProcessorPatch& pp : *procPatches)
            if (pp.referPatch == patchi)
                for (label i = 0; i < pp.size; ++i) out.push_back(pp.start + i);
    return out;
}

// One face of a split pair as gathered from its process.
struct FaceRecord {
    double area[3], centre[3], cellCentre[3];
    long long cell;     // owner cell on its process
    long long nPoints;  // vertices (in the gathered point list)
};

}  // namespace

std::vector<char> splitAmiPatches(const PolyMesh& mesh, const std::vector<ProcessorPatch>* procPatches) {
    std::vector<char> split(mesh.patches.size(), 0);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type != "cyclicAMI" && p.type != "cyclicACMI" && p.type != "cyclicPeriodicAMI") continue;
        const label ni = findPatch(mesh, p.coupling.neighbourPatch);
        const label nbSize = ni >= 0 ? mesh.patches[static_cast<std::size_t>(ni)].size : 0;
        const long long gp = parallel::sum(static_cast<long long>(p.size));
        const long long gn = parallel::sum(static_cast<long long>(nbSize));
        // Whole on one process: that process holds every face of both halves
        // (and, for cyclicPeriodicAMI, of both halves of the periodic cyclic,
        // whose transform comes from all its faces).
        bool here = gp + gn > 0 && p.size == gp && nbSize == gn;
        if (p.type == "cyclicPeriodicAMI") {
            const label qi = findPatch(mesh, p.coupling.periodicPatch);
            const Patch* q = qi >= 0 ? &mesh.patches[static_cast<std::size_t>(qi)] : nullptr;
            const label qn = q ? findPatch(mesh, q->coupling.neighbourPatch) : -1;
            const long long s0 = qi >= 0 ? static_cast<long long>(cyclicHalfFaces(mesh, qi, procPatches).size()) : 0;
            const long long s1 = qn >= 0 ? static_cast<long long>(cyclicHalfFaces(mesh, qn, procPatches).size()) : 0;
            const long long g0 = parallel::sum(s0), g1 = parallel::sum(s1);
            here = here && s0 == g0 && s1 == g1;
        }
        const bool whole = parallel::any(here);
        if (!whole && p.type == "cyclicACMI") {
            io::refuse(p.type, "patch " + p.name + ": a " + p.type +
                                   " pair split between processors is not supported yet; keep "
                                   "it on one processor (decomposeParDict: preservePatches (" +
                                   p.name + " " + p.coupling.neighbourPatch + ");)");
        }
        split[pi] = whole ? 0 : 1;
    }
    return split;
}

GatheredAmiPair gatherAmiPair(const PolyMesh& mesh, const MeshGeometry& g, label pa, label pb,
                              const std::vector<ProcessorPatch>* procPatches) {
    const int nr = nRanks();
    const Patch& A = mesh.patches[static_cast<std::size_t>(pa)];
    const Patch& B = mesh.patches[static_cast<std::size_t>(pb)];
    GatheredAmiPair out;
    // Gather both halves (and those of a cyclicPeriodicAMI's periodic
    // cyclic, as patches 2 and 3 of the gathered mesh).
    std::vector<const Patch*> halves{&A, &B};
    std::vector<std::vector<label>> halfFaces{cyclicHalfFaces(mesh, pa, nullptr), cyclicHalfFaces(mesh, pb, nullptr)};
    if (A.type == "cyclicPeriodicAMI") {
        const label qi = findPatch(mesh, A.coupling.periodicPatch);
        const label qn =
            qi >= 0 ? findPatch(mesh, mesh.patches[static_cast<std::size_t>(qi)].coupling.neighbourPatch) : -1;
        if (qi < 0 || qn < 0)
            throw std::runtime_error("cyclicPeriodicAMI patch " + A.name + ": periodicPatch '" +
                                     A.coupling.periodicPatch + "' or its neighbour not found");
        halves.push_back(&mesh.patches[static_cast<std::size_t>(qi)]);
        halves.push_back(&mesh.patches[static_cast<std::size_t>(qn)]);
        halfFaces.push_back(cyclicHalfFaces(mesh, qi, procPatches));
        halfFaces.push_back(cyclicHalfFaces(mesh, qn, procPatches));
    }
    const std::size_t nh = halves.size();
    std::vector<FaceRecord> rec;
    std::vector<double> pts;
    for (const std::vector<label>& faces : halfFaces) {
        for (const label f : faces) {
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
    std::vector<long long> mySizes;
    for (const std::vector<label>& faces : halfFaces) mySizes.push_back(static_cast<long long>(faces.size()));
    const std::vector<long long> sizes = allGathervOf(mySizes);
    const std::vector<FaceRecord> all = allGathervOf(rec);
    const std::vector<double> allPts = allGathervOf(pts);

    // The gathered pair as a mesh of its own: one cell per face (at the
    // face's owner cell centre), patch A then patch B, each in process
    // order.
    std::vector<std::size_t> recStart(static_cast<std::size_t>(nr) + 1, 0), ptStart(recStart);
    for (int r = 0; r < nr; ++r) {
        long long nAll = 0;
        for (std::size_t h = 0; h < nh; ++h) nAll += sizes[nh * r + h];
        out.facesA.push_back(static_cast<label>(sizes[nh * r]));
        out.facesB.push_back(static_cast<label>(sizes[nh * r + 1]));
        recStart[r + 1] = recStart[r] + static_cast<std::size_t>(nAll);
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
    auto addFaces = [&](std::size_t half) {
        for (int r = 0; r < nr; ++r) {
            if (half < 2) (half ? globalB : globalA)[r] = static_cast<label>(owner.size());
            std::size_t k = recStart[r], q = ptStart[r];
            std::size_t h = 0;
            long long end = sizes[nh * r];
            for (long long i = 0; i < static_cast<long long>(recStart[r + 1] - recStart[r]); ++i, ++k) {
                while (i >= end) end += sizes[nh * r + (++h)];
                const FaceRecord& fr = all[k];
                if (h == half) {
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
    std::vector<label> starts;
    for (std::size_t h = 0; h < nh; ++h) {
        starts.push_back(static_cast<label>(owner.size()));
        addFaces(h);
    }
    starts.push_back(static_cast<label>(owner.size()));
    out.nA = starts[1];
    pm.nCells = static_cast<label>(owner.size());
    for (std::size_t h = 0; h < nh; ++h) {
        Patch q = *halves[h];
        q.start = starts[h];
        q.size = starts[h + 1] - starts[h];
        if (h < 2) q.coupling.gatheredProcFaces = h ? out.facesB : out.facesA;
        if (h < 2 && q.coupling.amiPartnerGlobal) {
            // Split faces (v2412 createAMIFaces): the partners are already
            // numbered in the gathered neighbour half; the gathered
            // geometry holds the split areas.
            q.coupling.amiPartner = allGathervOf(halves[h]->coupling.amiPartner);
            q.coupling.amiPartnerGlobal = false;
            q.coupling.amiFaceAreas.clear();
            if (static_cast<label>(q.coupling.amiPartner.size()) != q.size)
                throw std::logic_error("cyclicAMI patch " + q.name + ": gathered split faces do not match");
        }
        pm.patches.push_back(q);
    }
    return out;
}

AmiHaloPlan addSplitAmiCouplings(Couplings& cp, const PolyMesh& mesh, const MeshGeometry& g,
                                 const std::vector<char>& split, const std::vector<ProcessorPatch>* procPatches) {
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

        GatheredAmiPair gathered = gatherAmiPair(mesh, g, static_cast<label>(pa), pb, procPatches);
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
        // The periodic cyclic's halves (patches 2 and 3) only give the
        // transform: no couplings of their own.
        const Couplings pc = buildCouplings(pm, pg, std::vector<char>{0, 0, 1, 1});
        if (!pc.donorTransform.empty())
            io::refuse("cyclicPeriodicAMI",
                       "a v2412 cyclicPeriodicAMI with a rotational periodic patch split between processors");
        if (!pc.rawWeightGhosts.empty())
            io::refuse("cyclicPeriodicAMI",
                       "a v2412 cyclicPeriodicAMI (weights not normalised) split between processors");
        // The stored number of periodic transforms, as on the whole pair.
        for (int h = 0; h < 2; ++h) {
            const PatchCoupling& from = pm.patches[static_cast<std::size_t>(h)].coupling;
            const PatchCoupling& to = (h ? B : A).coupling;
            to.nTransforms = from.nTransforms;
            to.nTransformsIn = from.nTransformsIn;
            to.geometryHash = from.geometryHash;
            to.hasGeometryHash = from.hasGeometryHash;
        }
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
                            if (!pc.donorPointShift.empty())
                                info.donorPointShift.push_back(pc.donorPointShift[static_cast<std::size_t>(k)]);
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
