// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "primitive_patch.hpp"

#include <cmath>
#include <unordered_map>

namespace vela::utilities {

namespace {

PPoint add(const PPoint& a, const PPoint& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
PPoint sub(const PPoint& a, const PPoint& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
PPoint scale(double s, const PPoint& a) { return {s * a[0], s * a[1], s * a[2]}; }
PPoint divide(const PPoint& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
PPoint cross(const PPoint& a, const PPoint& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const PPoint& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }

}  // namespace

PrimitivePatch::PrimitivePatch(const std::vector<std::vector<label>>& faces) {
    const std::size_t nF = faces.size();
    std::unordered_map<label, label> toLocal;
    localFaces.resize(nF);
    for (std::size_t f = 0; f < nF; ++f)
        for (label v : faces[f]) {
            auto [it, isNew] = toLocal.emplace(v, static_cast<label>(meshPoints.size()));
            if (isNew) meshPoints.push_back(v);
            localFaces[f].push_back(it->second);
        }
    const std::size_t nP = meshPoints.size();
    std::vector<std::vector<label>> pointFaces(nP);
    for (std::size_t f = 0; f < nF; ++f)
        for (label v : localFaces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
    auto faceEdge = [&](std::size_t f, std::size_t i) {
        const auto& F = localFaces[f];
        return std::array<label, 2>{F[i], F[(i + 1) % F.size()]};
    };
    auto same = [](const std::array<label, 2>& a, const std::array<label, 2>& b) {
        return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0]);
    };
    faceEdges.resize(nF);
    faceFaces.resize(nF);
    for (std::size_t f = 0; f < nF; ++f) faceEdges[f].assign(localFaces[f].size(), -1);
    for (std::size_t f = 0; f < nF; ++f) {
        const std::size_t ne = localFaces[f].size();
        std::vector<std::vector<label>> nei(ne), neiEdge(ne);
        std::size_t nNeighbours = 0;
        for (std::size_t i = 0; i < ne; ++i) {
            if (faceEdges[f][i] >= 0) continue;
            const auto e = faceEdge(f, i);
            bool found = false;
            for (label g : pointFaces[static_cast<std::size_t>(e[0])]) {
                if (g <= static_cast<label>(f)) continue;
                const std::size_t ug = static_cast<std::size_t>(g);
                for (std::size_t j = 0; j < localFaces[ug].size(); ++j)
                    if (same(faceEdge(ug, j), e)) {
                        found = true;
                        nei[i].push_back(g);
                        neiEdge[i].push_back(static_cast<label>(j));
                        faceFaces[f].push_back(g);
                        faceFaces[ug].push_back(static_cast<label>(f));
                    }
            }
            if (found) ++nNeighbours;
        }
        for (std::size_t n = 0; n < nNeighbours; ++n) {
            std::size_t best = ne;
            label minNei = static_cast<label>(nF);
            for (std::size_t i = 0; i < ne; ++i)
                if (!nei[i].empty() && nei[i][0] < minNei) {
                    best = i;
                    minNei = nei[i][0];
                }
            if (best == ne) break;
            const label e = static_cast<label>(edges.size());
            edges.push_back(faceEdge(f, best));
            faceEdges[f][best] = e;
            std::vector<label> ef{static_cast<label>(f)};
            for (std::size_t k = 0; k < nei[best].size(); ++k) {
                faceEdges[static_cast<std::size_t>(nei[best][k])][static_cast<std::size_t>(neiEdge[best][k])] = e;
                ef.push_back(nei[best][k]);
            }
            edgeFaces.push_back(std::move(ef));
            nei[best].clear();
            neiEdge[best].clear();
        }
    }
    nInternalEdges = static_cast<label>(edges.size());
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t i = 0; i < localFaces[f].size(); ++i)
            if (faceEdges[f][i] < 0) {
                faceEdges[f][i] = static_cast<label>(edges.size());
                edges.push_back(faceEdge(f, i));
                edgeFaces.push_back({static_cast<label>(f)});
            }
    pointEdges.resize(nP);
    for (std::size_t e = 0; e < edges.size(); ++e)
        for (label v : edges[e]) pointEdges[static_cast<std::size_t>(v)].push_back(static_cast<label>(e));
}

std::vector<std::vector<label>> PrimitivePatch::edgeLoops() const {
    std::vector<std::vector<label>> loops;
    const std::size_t nE = edges.size(), nI = static_cast<std::size_t>(nInternalEdges);
    if (nE == nI) return loops;
    std::vector<label> loopNumber(nE - nI, -1);
    while (true) {
        label cur = -1;
        for (std::size_t e = nI; e < nE; ++e)
            if (loopNumber[e - nI] == -1) {
                cur = static_cast<label>(e);
                break;
            }
        if (cur < 0) break;
        std::vector<label> loop;
        label v = edges[static_cast<std::size_t>(cur)][0];
        do {
            loop.push_back(v);
            loopNumber[static_cast<std::size_t>(cur) - nI] = static_cast<label>(loops.size());
            const auto& ed = edges[static_cast<std::size_t>(cur)];
            v = ed[0] == v ? ed[1] : ed[0];
            cur = -1;
            for (label e : pointEdges[static_cast<std::size_t>(v)])
                if (static_cast<std::size_t>(e) >= nI && loopNumber[static_cast<std::size_t>(e) - nI] == -1) {
                    cur = e;
                    break;
                }
        } while (cur != -1);
        loops.push_back(std::move(loop));
    }
    return loops;
}

PPoint faceAreaNormal(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(0.5, cross(sub(P(1), P(0)), sub(P(2), P(0))));
    PPoint c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    PPoint s{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        s = add(s, scale(0.5, cross(sub(b, a), sub(c, a))));
    }
    return s;
}

PPoint faceUnitNormal(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const PPoint n = faceAreaNormal(f, p);
    const double s = mag(n);
    return s < 1e-150 ? PPoint{0, 0, 0} : divide(n, s);
}

PPoint faceCentreOf(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
    PPoint c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    double sumA = 0;
    PPoint sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        const PPoint ttc = add(add(a, b), c);
        const double ta = mag(cross(sub(a, c), sub(b, c)));
        sumA += ta;
        sumAc = add(sumAc, scale(ta, ttc));
    }
    if (sumA > 1e-300) return divide(sumAc, 3.0 * sumA);
    return c;
}

void meshFaceCentreArea(const std::vector<label>& f, const std::vector<PPoint>& p, PPoint& centre, PPoint& area) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) {
        centre = scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
        area = scale(0.5, cross(sub(P(1), P(0)), sub(P(2), P(0))));
        return;
    }
    PPoint c = P(0);
    for (std::size_t i = 1; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    PPoint sumN{0, 0, 0}, sumAc{0, 0, 0};
    double sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        const PPoint cc = add(add(a, b), c);
        const PPoint nn = cross(sub(b, a), sub(c, a));
        const double ar = mag(nn);
        sumN = add(sumN, nn);
        sumA += ar;
        sumAc = add(sumAc, scale(ar, cc));
    }
    if (sumA < 1e-150) {
        centre = c;
        area = {0, 0, 0};
        return;
    }
    centre = divide(scale(1.0 / 3.0, sumAc), sumA);
    area = scale(0.5, sumN);
}

}  // namespace vela::utilities
