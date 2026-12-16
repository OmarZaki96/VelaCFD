// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "duplicate_points.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "vela/io/notices.hpp"

namespace vela::utilities {

std::vector<label> foamLabelHashOrder(const std::vector<label>& keys, label requested) {
    std::size_t cap = 8;
    while (cap < static_cast<std::size_t>(std::max<label>(requested, 0))) cap *= 2;
    std::vector<std::vector<label>> buckets(cap);
    std::unordered_set<label> seen;
    for (label k : keys) {
        if (!seen.insert(k).second) continue;
        auto& b = buckets[static_cast<std::size_t>(k) & (buckets.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen.size()) / static_cast<double>(buckets.size()) > 0.8) {
            std::vector<std::vector<label>> nb(2 * buckets.size());
            for (const auto& ob : buckets)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets = std::move(nb);
        }
    }
    std::vector<label> out;
    out.reserve(seen.size());
    for (const auto& b : buckets) out.insert(out.end(), b.begin(), b.end());
    return out;
}

std::vector<std::pair<label, label>> cyclicFacePairs(const PolyMesh& mesh, const std::vector<char>& candidatePoint,
                                                     const char* tool) {
    std::vector<std::pair<label, label>> pairs;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const Patch& pp = mesh.patches[p];
        const std::string& t = pp.type;
        // (OpenFOAM syncs boundary faces over cyclic and processor
        // patches only: AMI patches are left alone.)
        const bool synced = t == "cyclic" || t.rfind("processor", 0) == 0 || t.rfind("nonConformal", 0) == 0 ||
                            t == "nonuniformTransformCyclic";
        if (!synced) continue;
        if (t == "cyclic") {
            std::size_t q = 0;
            while (q < mesh.patches.size() && mesh.patches[q].name != pp.coupling.neighbourPatch) ++q;
            if (q == mesh.patches.size() || mesh.patches[q].size != pp.size)
                io::refuse(tool, "cyclic patch " + pp.name + " without a matching neighbour patch");
            if (q > p)
                for (label i = 0; i < pp.size; ++i) pairs.emplace_back(pp.start + i, mesh.patches[q].start + i);
            continue;
        }
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label i = 0; i < mesh.faceSize(f); ++i)
                if (candidatePoint[static_cast<std::size_t>(mesh.face(f)[i])])
                    io::refuse(tool, "baffle points on the " + t + " patch " + pp.name);
    }
    return pairs;
}

PolyMesh duplicateBafflePoints(const PolyMesh& mesh, const std::vector<char>& candidatePoint,
                               std::vector<label>& pointMap, const std::vector<std::pair<label, label>>& coupledFaces) {
    const label nF = mesh.nFaces(), nIF = mesh.nInternalFaces(), nP = mesh.nPoints();
    const label nBnd = nF - nIF;
    // Candidate faces (ascending) and cells.
    std::vector<label> candFaces;
    std::vector<char> isCandFace(static_cast<std::size_t>(nF), 0);
    for (label f = 0; f < nF; ++f)
        for (label i = 0; i < mesh.faceSize(f); ++i)
            if (candidatePoint[static_cast<std::size_t>(mesh.face(f)[i])]) {
                candFaces.push_back(f);
                isCandFace[static_cast<std::size_t>(f)] = 1;
                break;
            }
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < nF; ++f)
        cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < nIF; ++f)
        cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    std::vector<char> isCandCell(static_cast<std::size_t>(mesh.nCells), 0);
    for (label f : candFaces) {
        isCandCell[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] = 1;
        if (f < nIF) isCandCell[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])] = 1;
    }
    // minRegion per candidate face corner; the minimum spreads through the
    // cells to a fixed point (independent of the visiting order).
    std::vector<std::vector<label>> minRegion(static_cast<std::size_t>(nF));
    for (label f : candFaces) {
        const label o = mesh.owner[static_cast<std::size_t>(f)];
        const label r = f < nIF ? std::min(o, mesh.neighbour[static_cast<std::size_t>(f)]) : o;
        minRegion[static_cast<std::size_t>(f)].assign(static_cast<std::size_t>(mesh.faceSize(f)), r);
    }
    for (;;) {
        label nChanged = 0;
        std::unordered_map<label, label> minVal;
        for (label c = 0; c < mesh.nCells; ++c) {
            if (!isCandCell[static_cast<std::size_t>(c)]) continue;
            minVal.clear();
            for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                const auto& mr = minRegion[static_cast<std::size_t>(f)];
                if (mr.empty()) continue;
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    const label p = mesh.face(f)[i];
                    auto it = minVal.find(p);
                    if (it == minVal.end())
                        minVal.emplace(p, mr[static_cast<std::size_t>(i)]);
                    else
                        it->second = std::min(it->second, mr[static_cast<std::size_t>(i)]);
                }
            }
            for (label f : cellFaces[static_cast<std::size_t>(c)]) {
                auto& mr = minRegion[static_cast<std::size_t>(f)];
                if (mr.empty()) continue;
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    const label v = minVal.at(mesh.face(f)[i]);
                    if (v != mr[static_cast<std::size_t>(i)]) {
                        mr[static_cast<std::size_t>(i)] = v;
                        ++nChanged;
                    }
                }
            }
        }
        if (nChanged == 0) break;
        // Least region across coupled faces (from the values before the
        // exchange).
        std::vector<std::pair<label, std::vector<label>>> updates;
        for (const auto& [a, b] : coupledFaces) {
            const auto& ra = minRegion[static_cast<std::size_t>(a)];
            const auto& rb = minRegion[static_cast<std::size_t>(b)];
            if (ra.empty() && rb.empty()) continue;
            if (ra.empty() || rb.empty() || ra.size() != rb.size())
                io::refuse("duplicatePoints", "coupled faces " + std::to_string(a) + " and " + std::to_string(b) +
                                                  " with candidate points on one side only");
            const std::size_t n = ra.size();
            std::vector<label> na(ra), nb(rb);
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t j = (n - i) % n;
                na[i] = std::min(ra[i], rb[j]);
                nb[j] = std::min(rb[j], ra[i]);
            }
            updates.emplace_back(a, std::move(na));
            updates.emplace_back(b, std::move(nb));
        }
        for (auto& [f, v] : updates) minRegion[static_cast<std::size_t>(f)] = std::move(v);
    }
    // countPointRegions: candidate faces in the hash order of a map sized
    // 2*nBoundaryFaces.
    const std::vector<label> faceOrder = foamLabelHashOrder(candFaces, 2 * nBnd);
    std::vector<label> minPointRegion(static_cast<std::size_t>(nP), -1);
    std::map<label, std::vector<label>> pointRegions;  // point -> regions in the order met
    std::vector<label> metOrder;                       // duplicated points in the order met
    std::vector<char> faceChanged(static_cast<std::size_t>(nF), 0);
    for (label f : faceOrder) {
        if (f < nIF) continue;
        const auto& mr = minRegion[static_cast<std::size_t>(f)];
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            const label p = mesh.face(f)[i];
            if (!candidatePoint[static_cast<std::size_t>(p)]) continue;
            const label r = mr[static_cast<std::size_t>(i)];
            if (minPointRegion[static_cast<std::size_t>(p)] == -1) {
                minPointRegion[static_cast<std::size_t>(p)] = r;
            } else if (minPointRegion[static_cast<std::size_t>(p)] != r) {
                auto it = pointRegions.find(p);
                if (it != pointRegions.end()) {
                    if (std::find(it->second.begin(), it->second.end(), r) == it->second.end()) it->second.push_back(r);
                } else {
                    pointRegions[p] = {minPointRegion[static_cast<std::size_t>(p)], r};
                    metOrder.push_back(p);
                }
                faceChanged[static_cast<std::size_t>(f)] = 1;
            }
        }
    }
    for (label f : candFaces) {
        if (f >= nIF) continue;
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            const label p = mesh.face(f)[i];
            if (candidatePoint[static_cast<std::size_t>(p)] && pointRegions.count(p))
                faceChanged[static_cast<std::size_t>(f)] = 1;
        }
    }
    // duplicatePoints: new points in the hash order of the point map.
    std::map<label, std::vector<label>> dup;  // point -> point per region
    PolyMesh out = mesh;
    pointMap.resize(static_cast<std::size_t>(nP));
    for (label p = 0; p < nP; ++p) pointMap[static_cast<std::size_t>(p)] = p;
    for (label p : foamLabelHashOrder(metOrder, static_cast<label>(faceOrder.size()) / 100)) {
        std::vector<label>& d = dup[p];
        d.push_back(p);
        for (std::size_t i = 1; i < pointRegions.at(p).size(); ++i) {
            d.push_back(static_cast<label>(out.points.size()));
            out.points.push_back(mesh.points[static_cast<std::size_t>(p)]);
            pointMap.push_back(p);
        }
    }
    for (label f = 0; f < nF; ++f) {
        if (!faceChanged[static_cast<std::size_t>(f)]) continue;
        const auto& mr = minRegion[static_cast<std::size_t>(f)];
        label* v = out.faceVertices.data() + out.faceOffsets[static_cast<std::size_t>(f)];
        for (label i = 0; i < mesh.faceSize(f); ++i) {
            const label p = mesh.face(f)[i];
            auto it = dup.find(p);
            if (it == dup.end()) continue;
            const auto& regions = pointRegions.at(p);
            const auto k = std::find(regions.begin(), regions.end(), mr[static_cast<std::size_t>(i)]);
            if (k == regions.end())
                throw std::runtime_error("duplicatePoints: face " + std::to_string(f) + " point " + std::to_string(p) +
                                         ": region not found");
            v[i] = it->second[static_cast<std::size_t>(k - regions.begin())];
        }
    }
    return out;
}

}  // namespace vela::utilities
