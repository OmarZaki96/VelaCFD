// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/parallel/shared_points.hpp"

#include <algorithm>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::parallel {

namespace {
using sz = std::size_t;
constexpr int kTag = 7411;
}  // namespace

SharedPoints::SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches)
    : SharedPoints(mesh, patches, false) {}

namespace {
std::vector<ProcessorPatch> withoutCyclics(const std::vector<ProcessorPatch>& patches) {
    std::vector<ProcessorPatch> out;
    for (const ProcessorPatch& pp : patches)
        if (pp.tag == 0) out.push_back(pp);
    return out;
}
}  // namespace

SharedPoints::SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches, Cyclics cyclics)
    : SharedPoints(mesh, cyclics == Cyclics::skip ? withoutCyclics(patches) : patches, cyclics == Cyclics::join) {}

SharedPoints::SharedPoints(const PolyMesh& mesh, const std::vector<ProcessorPatch>& patches,
                           bool translationalCyclics) {
    const label np = mesh.nPoints();
    isShared_.assign(static_cast<sz>(np), 0);
    // Without translational cyclics, processorCyclic patches of baffles whose
    // halves coincide (createBaffles) share their points like processor
    // patches: the neighbour's face is the other half's, listed in the same
    // reversed order. Checked here from the point positions; other cyclics
    // (moved or turned halves) are refused.
    if (!translationalCyclics) {
        std::vector<std::vector<Vec3>> out(patches.size()), in(patches.size());
        for (sz i = 0; i < patches.size(); ++i) {
            const ProcessorPatch& pp = patches[i];
            if (pp.tag == 0) continue;
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                    out[i].push_back(mesh.points[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])]);
            in[i].resize(out[i].size());
        }
        Exchange ex;
        for (sz i = 0; i < patches.size(); ++i)
            if (patches[i].tag != 0)
                ex.receive(patches[i].neighbProcNo, kTag + 2 * patches[i].tag + 1, in[i].data(),
                           in[i].size() * sizeof(Vec3));
        for (sz i = 0; i < patches.size(); ++i)
            if (patches[i].tag != 0)
                ex.send(patches[i].neighbProcNo, kTag + 2 * patches[i].tag + 1, out[i].data(),
                        out[i].size() * sizeof(Vec3));
        ex.waitAll();
        for (sz i = 0; i < patches.size(); ++i) {
            const ProcessorPatch& pp = patches[i];
            if (pp.tag == 0) continue;
            bool same = true;
            sz at = 0;
            for (label f = pp.start; f < pp.start + pp.size && same; ++f) {
                const label k0 = mesh.faceOffsets[static_cast<sz>(f)];
                const label n = mesh.faceOffsets[static_cast<sz>(f) + 1] - k0;
                scalar len = 0;
                for (label j = 0; j < n; ++j) len = std::max(len, mag(out[i][at + static_cast<sz>(j)] - out[i][at]));
                for (label j = 0; j < n && same; ++j) {
                    const label mine = j == 0 ? 0 : n - j;
                    same = mag(in[i][at + static_cast<sz>(j)] - out[i][at + static_cast<sz>(mine)]) <= 1e-6 * len;
                }
                at += static_cast<sz>(n);
            }
            if (!same)
                io::refuse("processorCyclic", "patch " + mesh.patches[static_cast<sz>(pp.patchi)].name +
                                                  ": point data across processorCyclic patches whose halves do not "
                                                  "coincide is not supported yet");
        }
    }
    for (const ProcessorPatch& pp : patches) {
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                isShared_[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])] = 1;
    }
    // Global identity: the smallest (rank, local index) over the copies,
    // spread across the processor faces until nothing changes (points
    // shared only through an edge or a corner get it in later sweeps).
    const long long base = static_cast<long long>(myRank()) << 32;
    std::vector<long long> id(static_cast<sz>(np), -1);
    for (label p = 0; p < np; ++p)
        if (isShared_[static_cast<sz>(p)]) id[static_cast<sz>(p)] = base + p;
    for (int sweep = 0; sweep < 1000; ++sweep) {
        std::vector<std::vector<long long>> out(patches.size()), in(patches.size());
        for (sz i = 0; i < patches.size(); ++i) {
            const ProcessorPatch& pp = patches[i];
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                    out[i].push_back(id[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])]);
            in[i].resize(out[i].size());
        }
        {
            Exchange ex;
            for (sz i = 0; i < patches.size(); ++i)
                ex.receive(patches[i].neighbProcNo, kTag + 2 * patches[i].tag, in[i].data(),
                           in[i].size() * sizeof(long long));
            for (sz i = 0; i < patches.size(); ++i)
                ex.send(patches[i].neighbProcNo, kTag + 2 * patches[i].tag, out[i].data(),
                        out[i].size() * sizeof(long long));
            ex.waitAll();
        }
        bool changed = false;
        for (sz i = 0; i < patches.size(); ++i) {
            const ProcessorPatch& pp = patches[i];
            sz at = 0;
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label k0 = mesh.faceOffsets[static_cast<sz>(f)];
                const label n = mesh.faceOffsets[static_cast<sz>(f) + 1] - k0;
                // The neighbour lists the face reversed (same first point).
                for (label j = 0; j < n; ++j) {
                    const label mine = j == 0 ? 0 : n - j;
                    const label p = mesh.faceVertices[static_cast<sz>(k0 + mine)];
                    const long long v = in[i][at + static_cast<sz>(j)];
                    if (v < id[static_cast<sz>(p)]) {
                        id[static_cast<sz>(p)] = v;
                        changed = true;
                    }
                }
                at += static_cast<sz>(n);
            }
        }
        if (!any(changed)) break;
    }
    for (label p = 0; p < np; ++p)
        if (isShared_[static_cast<sz>(p)]) {
            points_.push_back(p);
            gid_.push_back(id[static_cast<sz>(p)]);
        }
}

bool SharedPoints::shared(label point) const {
    return point >= 0 && static_cast<sz>(point) < isShared_.size() && isShared_[static_cast<sz>(point)];
}

void SharedPoints::sum(std::vector<double>& values, int nComp) const { combine(values, nComp, 0); }

void SharedPoints::maxMagSqr(std::vector<double>& values, int nComp) const { combine(values, nComp, 1); }

void SharedPoints::first(std::vector<double>& values, int nComp) const { combine(values, nComp, 2); }

void SharedPoints::combine(std::vector<double>& values, int nComp, int mode) const {
    if (!active()) return;
    const sz nc = static_cast<sz>(nComp);
    std::vector<long long> ids(gid_);
    std::vector<double> mine(points_.size() * nc);
    for (sz k = 0; k < points_.size(); ++k)
        for (sz c = 0; c < nc; ++c) mine[k * nc + c] = values[static_cast<sz>(points_[k]) * nc + c];
    const std::vector<long long> allIds = allGathervOf(ids);
    const std::vector<double> allVals = allGathervOf(mine);
    // Totals per global id, the copies added in rank order.
    std::vector<sz> order(allIds.size());
    for (sz e = 0; e < order.size(); ++e) order[e] = e;
    std::stable_sort(order.begin(), order.end(), [&](sz a, sz b) { return allIds[a] < allIds[b]; });
    std::vector<long long> sortedIds(order.size());
    for (sz e = 0; e < order.size(); ++e) sortedIds[e] = allIds[order[e]];
    for (sz k = 0; k < points_.size(); ++k) {
        const auto lo = std::lower_bound(sortedIds.begin(), sortedIds.end(), gid_[k]) - sortedIds.begin();
        const auto hi = std::upper_bound(sortedIds.begin(), sortedIds.end(), gid_[k]) - sortedIds.begin();
        if (mode == 2) {
            const sz src = order[static_cast<sz>(lo)];
            for (sz c = 0; c < nc; ++c) values[static_cast<sz>(points_[k]) * nc + c] = allVals[src * nc + c];
            continue;
        }
        if (mode == 1) {
            // The copy of largest magnitude, the first in rank order on ties
            // (OpenFOAM's maxMagSqrEqOp keeps the value it has unless the
            // other is strictly larger).
            sz best = order[static_cast<sz>(lo)];
            double bestMag = -1;
            for (auto e = lo; e < hi; ++e) {
                const sz src = order[static_cast<sz>(e)];
                double m = 0;
                for (sz c = 0; c < nc; ++c) m += allVals[src * nc + c] * allVals[src * nc + c];
                if (m > bestMag) {
                    bestMag = m;
                    best = src;
                }
            }
            for (sz c = 0; c < nc; ++c) values[static_cast<sz>(points_[k]) * nc + c] = allVals[best * nc + c];
            continue;
        }
        for (sz c = 0; c < nc; ++c) {
            double s = 0;
            for (auto e = lo; e < hi; ++e) {
                const double v = allVals[order[static_cast<sz>(e)] * nc + c];
                s = e == lo ? v : s + v;
            }
            values[static_cast<sz>(points_[k]) * nc + c] = s;
        }
    }
}

void SharedPoints::orFlags(std::vector<char>& flags) const {
    if (!active()) return;
    std::vector<double> v(flags.size());
    for (sz p = 0; p < flags.size(); ++p) v[p] = flags[p] ? 1.0 : 0.0;
    sum(v, 1);
    for (label p : points_) flags[static_cast<sz>(p)] = v[static_cast<sz>(p)] > 0 ? 1 : 0;
}

}  // namespace vela::parallel
