// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "../utilities/primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace fs = std::filesystem;

namespace vela::fa {

namespace {

[[noreturn]] void unsupported(const std::string& what) { throw std::runtime_error("finiteArea: unsupported: " + what); }

T33 frame(const P3& E, const P3& from, const P3& n, bool fromE) {
    P3 il = fromE ? E - from : from - E;
    il -= n * dot(n, il);
    il = il / mag(il);
    const P3 kl = n;
    const P3 jl = cross(kl, il);
    return tensorRows(il, jl, kl);
}

}  // namespace

FaMesh::FaMesh(const std::vector<P3>& meshPointCoords, const std::vector<std::vector<label>>& areaFaces,
               std::vector<label> labels, std::vector<FaPatch> bnd, bool emptyEdges,
               const std::vector<char>* polySharedPoints)
    : faceLabels(std::move(labels)), patches(std::move(bnd)) {
    const utilities::PrimitivePatch pp(areaFaces);
    meshPoints = pp.meshPoints;
    points.resize(meshPoints.size());
    for (std::size_t i = 0; i < meshPoints.size(); ++i)
        points[i] = meshPointCoords[static_cast<std::size_t>(meshPoints[i])];
    faces = pp.localFaces;
    ppEdges = pp.edges;
    nPpInternalEdges = pp.nInternalEdges;
    nInternalEdges_ = pp.nInternalEdges;

    for (const FaPatch& p : patches) {
        if (p.processor()) {
            if (!parallel::active())
                unsupported("processor faPatch " + p.name + " outside a decomposed (-parallel) run");
            if (p.myProcNo != parallel::myRank())
                throw std::runtime_error("faBoundary: processor patch " + p.name + " has myProcNo " +
                                         std::to_string(p.myProcNo) + " on processor " +
                                         std::to_string(parallel::myRank()));
            hasProc_ = true;
            continue;
        }
        if (p.type != "patch" && p.type != "symmetry" && p.type != "empty")
            unsupported("faPatch type " + p.type + " (patch " + p.name + ")");
        if (p.type == "empty" && p.size() > 0 && !emptyEdges) unsupported("empty faPatch " + p.name + " with edges");
    }
    // Edges: internal PrimitivePatch edges, then each patch's edges.
    const label nPp = static_cast<label>(ppEdges.size());
    std::vector<int> used(static_cast<std::size_t>(nPp), 0);
    for (label e = 0; e < nInternalEdges_; ++e) {
        edges.push_back(ppEdges[static_cast<std::size_t>(e)]);
        owner.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][0]);
        neighbour.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][1]);
    }
    for (FaPatch& p : patches) {
        p.start = static_cast<label>(edges.size());
        for (label e : p.edgeLabels) {
            if (e < nInternalEdges_ || e >= nPp)
                throw std::runtime_error("faBoundary: patch " + p.name + " lists edge " + std::to_string(e) +
                                         ", not a boundary edge of the area mesh");
            if (used[static_cast<std::size_t>(e)]++)
                throw std::runtime_error("faBoundary: edge " + std::to_string(e) + " is in more than one patch");
            edges.push_back(ppEdges[static_cast<std::size_t>(e)]);
            owner.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][0]);
        }
    }
    if (static_cast<label>(edges.size()) != nPp)
        throw std::runtime_error("faBoundary: " + std::to_string(nPp - static_cast<label>(edges.size())) +
                                 " boundary edges of the area mesh are in no patch");
    for (const auto& ef : pp.edgeFaces)
        if (ef.size() > 2) unsupported("area mesh edges shared by more than two faces");

    procEdge.assign(edges.size(), 0);
    for (const FaPatch& p : patches)
        if (p.processor())
            for (label i = 0; i < p.size(); ++i) procEdge[static_cast<std::size_t>(p.start + i)] = 1;
    sharedPoint_.assign(points.size(), 0);
    if (polySharedPoints)
        for (std::size_t i = 0; i < points.size(); ++i)
            sharedPoint_[i] = (*polySharedPoints)[static_cast<std::size_t>(meshPoints[i])];

    pointFaces.assign(points.size(), {});
    for (std::size_t f = 0; f < faces.size(); ++f)
        for (label p : faces[f]) pointFaces[static_cast<std::size_t>(p)].push_back(static_cast<label>(f));

    calcPointNormals();
    calcGeometry();
}

label FaMesh::findPatch(const std::string& name) const {
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == name) return static_cast<label>(i);
    return -1;
}

void FaMesh::calcPointNormals() {
    const std::size_t np = points.size();
    pointNormals.assign(np, P3{0, 0, 0});
    if (io::esiSince(2112)) {
        // ESI since v2112 faMesh::calcPointAreaNormals ("face dual method"): every
        // face adds, at each of its points, the normals of the two
        // triangles (point, half of each adjacent edge, the face's point
        // average), each divided by twice the product of its squared sides.
        auto weighted = [](const P3& a, const P3& b) {
            const double s = 2 * dot(a, a) * dot(b, b);
            return s < kRootVSmall ? P3{0, 0, 0} : cross(a, b) / s;
        };
        for (const std::vector<label>& f : faces) {
            const std::size_t n = f.size();
            P3 c{0, 0, 0};
            for (label q : f) c += points[static_cast<std::size_t>(q)];
            c = c / static_cast<double>(n);
            for (std::size_t i = 0; i < n; ++i) {
                const P3& base = points[static_cast<std::size_t>(f[i])];
                const P3& right = points[static_cast<std::size_t>(f[(i + 1) % n])];
                const P3& left = points[static_cast<std::size_t>(f[(i + n - 1) % n])];
                const P3 mid = c - base;
                pointNormals[static_cast<std::size_t>(f[i])] +=
                    weighted(0.5 * (right - base), mid) + weighted(mid, 0.5 * (left - base));
            }
        }
        if (parallel::active()) syncPointNormals();
        for (P3& n : pointNormals) n = n / mag(n);
        return;
    }
    std::vector<char> internal(np, 1);
    for (std::size_t e = static_cast<std::size_t>(nPpInternalEdges); e < ppEdges.size(); ++e) {
        internal[static_cast<std::size_t>(ppEdges[e][0])] = 0;
        internal[static_cast<std::size_t>(ppEdges[e][1])] = 0;
    }
    auto contribution = [&](std::size_t p, const P3& a, const P3& b) {
        const P3 d1 = a - points[p];
        const P3 d2 = b - points[p];
        const P3 c = cross(d1, d2);
        const P3 n = c / (mag(c) + kSmall);
        const double sinAlpha = mag(cross(d1, d2)) / (mag(d1) * mag(d2));
        const double w = sinAlpha / (mag(d1) * mag(d2));
        pointNormals[p] += w * n;
    };
    // Internal points first, then boundary points (independent sums).
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t p = 0; p < np; ++p) {
            if ((pass == 0) != (internal[p] != 0)) continue;
            std::vector<std::vector<label>> ring;
            for (label f : pointFaces[p]) ring.push_back(faces[static_cast<std::size_t>(f)]);
            const utilities::PrimitivePatch cur(ring);
            const auto loops = cur.edgeLoops();
            if (loops.empty()) unsupported("area mesh point without a boundary loop around it");
            const std::vector<label>& loop = loops[0];
            if (pass == 0) {
                const std::size_t n = loop.size();
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t j = i + 1 == n ? 0 : i + 1;
                    contribution(p, points[static_cast<std::size_t>(cur.meshPoints[static_cast<std::size_t>(loop[i])])],
                                 points[static_cast<std::size_t>(cur.meshPoints[static_cast<std::size_t>(loop[j])])]);
                }
            } else {
                std::vector<label> seq;
                long curLabel = -1;
                for (std::size_t i = 0; i < loop.size(); ++i) {
                    const label mp = cur.meshPoints[static_cast<std::size_t>(loop[i])];
                    if (mp == static_cast<label>(p))
                        curLabel = static_cast<long>(i);
                    else if (curLabel != -1)
                        seq.push_back(mp);
                }
                for (long i = 0; i < curLabel; ++i)
                    seq.push_back(cur.meshPoints[static_cast<std::size_t>(loop[static_cast<std::size_t>(i)])]);
                for (std::size_t i = 0; i + 1 < seq.size(); ++i)
                    contribution(p, points[static_cast<std::size_t>(seq[i])],
                                 points[static_cast<std::size_t>(seq[i + 1])]);
            }
        }
    }
    if (parallel::active()) syncPointNormals();
    for (P3& n : pointNormals) n = n / mag(n);
}

// v1912 faMesh::calcPointAreaNormals in a decomposed run: each processor's
// sums over its own faces (processor points are boundary points of its
// part) plus the neighbour's sums across each processor patch, except for
// points shared by more than two processors, which get the sum over all
// processors (faGlobalMeshData). Patch points are matched by position
// (decomposePar copies the points, so shared points coincide exactly).
void FaMesh::syncPointNormals() {
    const std::vector<P3> partial = pointNormals;
    std::vector<char> onProcPatch(points.size(), 0);
    for (const FaPatch& p : patches) {
        if (!p.processor()) continue;
        // faPatch::pointLabels: first appearance along the patch edges.
        std::vector<label> pl;
        std::vector<char> seen(points.size(), 0);
        for (label i = 0; i < p.size(); ++i)
            for (label q : edges[static_cast<std::size_t>(p.start + i)])
                if (!seen[static_cast<std::size_t>(q)]++) pl.push_back(q);
        std::vector<double> send;
        for (label q : pl) {
            onProcPatch[static_cast<std::size_t>(q)] = 1;
            const P3& x = points[static_cast<std::size_t>(q)];
            const P3& n = partial[static_cast<std::size_t>(q)];
            send.insert(send.end(), {x[0], x[1], x[2], n[0], n[1], n[2]});
        }
        const std::vector<long long> cnt =
            parallel::swap<long long>(p.neighbProcNo, 7301, {static_cast<long long>(send.size())}, 1);
        const std::vector<double> recv =
            parallel::swap<double>(p.neighbProcNo, 7302, send, static_cast<std::size_t>(cnt[0]));
        for (std::size_t k = 0; k + 5 < recv.size(); k += 6) {
            const P3 x{recv[k], recv[k + 1], recv[k + 2]};
            for (label q : pl) {
                if (points[static_cast<std::size_t>(q)] != x) continue;
                if (!sharedPoint_[static_cast<std::size_t>(q)])
                    pointNormals[static_cast<std::size_t>(q)] += P3{recv[k + 3], recv[k + 4], recv[k + 5]};
                break;
            }
        }
    }
    // Global (shared) points: the sum of every processor's own sums.
    std::vector<double> mine;
    std::vector<label> sharedLocal;
    for (std::size_t q = 0; q < points.size(); ++q) {
        if (!onProcPatch[q] || !sharedPoint_[q]) continue;
        sharedLocal.push_back(static_cast<label>(q));
        mine.insert(mine.end(),
                    {points[q][0], points[q][1], points[q][2], partial[q][0], partial[q][1], partial[q][2]});
    }
    const std::vector<double> all = parallel::allGathervOf(mine);
    for (label q : sharedLocal) {
        P3 sum{0, 0, 0};
        for (std::size_t k = 0; k + 5 < all.size(); k += 6)
            if (P3{all[k], all[k + 1], all[k + 2]} == points[static_cast<std::size_t>(q)])
                sum += P3{all[k + 3], all[k + 4], all[k + 5]};
        pointNormals[static_cast<std::size_t>(q)] = sum;
    }
}

void FaMesh::exchangeBytes(const void* send, void* recv, std::size_t bpe) const {
    const auto* s = static_cast<const unsigned char*>(send);
    auto* r = static_cast<unsigned char*>(recv);
    for (const FaPatch& p : patches) {
        if (!p.processor()) continue;
        const std::size_t off = static_cast<std::size_t>(p.start) * bpe;
        const std::size_t n = static_cast<std::size_t>(p.size()) * bpe;
        std::vector<unsigned char> out(s + off, s + off + n);
        const std::vector<unsigned char> in = parallel::swap<unsigned char>(p.neighbProcNo, 7303, out, n);
        std::copy(in.begin(), in.end(), r + off);
    }
}

std::vector<double> FaMesh::neighbourValues(const std::vector<double>& faceValues) const {
    std::vector<double> send(edges.size(), 0.0), recv(edges.size(), 0.0);
    if (!hasProc_) return recv;
    for (std::size_t e = static_cast<std::size_t>(nInternalEdges_); e < edges.size(); ++e)
        if (procEdge[e]) send[e] = faceValues[static_cast<std::size_t>(owner[e])];
    exchangeBytes(send.data(), recv.data(), sizeof(double));
    return recv;
}

std::vector<P3> FaMesh::neighbourValues(const std::vector<P3>& faceValues) const {
    std::vector<P3> send(edges.size(), P3{0, 0, 0}), recv(edges.size(), P3{0, 0, 0});
    if (!hasProc_) return recv;
    for (std::size_t e = static_cast<std::size_t>(nInternalEdges_); e < edges.size(); ++e)
        if (procEdge[e]) send[e] = faceValues[static_cast<std::size_t>(owner[e])];
    exchangeBytes(send.data(), recv.data(), sizeof(P3));
    return recv;
}

std::vector<P3> FaMesh::neighbourEdgeValues(const std::vector<P3>& edgeValues) const {
    std::vector<P3> recv(edges.size(), P3{0, 0, 0});
    if (!hasProc_) return recv;
    exchangeBytes(edgeValues.data(), recv.data(), sizeof(P3));
    return recv;
}

void FaMesh::calcGeometry() {
    const std::size_t nf = faces.size(), ne = edges.size(), ni = static_cast<std::size_t>(nInternalEdges_);
    std::vector<utilities::PPoint> pts(points.begin(), points.end());
    S.resize(nf);
    Cf.resize(nf);
    Nf.resize(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const utilities::PPoint a = utilities::faceAreaNormal(faces[f], pts);
        S[f] = mag(P3(a));
        Cf[f] = utilities::faceCentreOf(faces[f], pts);
        Nf[f] = utilities::faceUnitNormal(faces[f], pts);
    }
    auto vec = [&](std::size_t e) {
        return points[static_cast<std::size_t>(edges[e][1])] - points[static_cast<std::size_t>(edges[e][0])];
    };
    Ce.resize(ne);
    magLe.resize(ne);
    Ne.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const P3& a = points[static_cast<std::size_t>(edges[e][0])];
        const P3& b = points[static_cast<std::size_t>(edges[e][1])];
        Ce[e] = 0.5 * (a + b);
        magLe[e] = mag(vec(e));
        const P3 v = vec(e);
        const double s = mag(v);
        const P3 u = s < kRootVSmall ? P3{0, 0, 0} : v / s;
        P3 n =
            pointNormals[static_cast<std::size_t>(edges[e][0])] + pointNormals[static_cast<std::size_t>(edges[e][1])];
        n -= u * dot(u, n);
        Ne[e] = n;
    }
    const bool v2412 = io::v2412Dialect();
    // v2412 imposeMinVectorLength: vectors shorter than SMALL become
    // (1 1 1) 0.57735 SMALL.
    const auto minLength = [&](P3& v) {
        if (v2412 && magSqr(v) < kSmall * kSmall) v = P3{0.57735 * kSmall, 0.57735 * kSmall, 0.57735 * kSmall};
    };
    for (std::size_t e = 0; e < ne; ++e) {
        if (v2412) {
            const double m = mag(Ne[e]);
            Ne[e] = m < kRootVSmall ? P3{0, 0, 0} : Ne[e] / m;
            minLength(Ne[e]);
        } else {
            Ne[e] = Ne[e] / mag(Ne[e]);
        }
    }
    Le.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        P3 l = cross(vec(e), Ne[e]);
        if (v2412) {
            // calcLeVector: one scale factor, and the centre-to-edge
            // direction when the cross product degenerates.
            const P3 centreToEdge = Ce[e] - Cf[static_cast<std::size_t>(owner[e])];
            const double s = mag(l);
            if (s < kRootVSmall) {
                const P3 v = vec(e);
                const double sv = mag(v);
                const P3 u = sv < kRootVSmall ? P3{0, 0, 0} : v / sv;
                l = centreToEdge - u * dot(u, centreToEdge);
                const double sl = mag(l);
                l = sl < kRootVSmall ? P3{0, 0, 0} : l * (magLe[e] / sl);
            } else {
                l = l * (magLe[e] / s * signOf(dot(l, centreToEdge)));
            }
            minLength(l);
        } else {
            l = l * -signOf(dot(l, Cf[static_cast<std::size_t>(owner[e])] - Ce[e]));
            l = l * (magLe[e] / mag(l));
        }
        Le[e] = l;
    }

    // Processor edges: the neighbour's edge centre, length vector and edge
    // face centre and normal (processorFaPatch::initGeometry, and the
    // processor values of the area centres and face normals).
    std::vector<P3> nbrCe, nbrLe;
    if (hasProc_) {
        nbrCe = neighbourEdgeValues(Ce);
        nbrLe = neighbourEdgeValues(Le);
        nbrCf = neighbourValues(Cf);
        nbrNf = neighbourValues(Nf);
    }

    // Skew correction vectors (v1912 edgeInterpolation; kept only when the
    // largest |skewCorr|/lPN of this processor's internal edges reaches 0.1,
    // a per-processor decision in v1912). ESI since v2212 always keeps them
    // (its threshold is compiled out), leaving zero where |d x e|^2 < SMALL.
    if (io::esiSince(2212)) {
        std::vector<P3> sc(ne, P3{0, 0, 0});
        auto corr = [&](std::size_t e, const P3& P, const P3& N) {
            const P3& Sp = points[static_cast<std::size_t>(edges[e][0])];
            const P3 d = N - P, ev = vec(e), de = cross(d, ev);
            const double alpha = dot(de, de);
            if (alpha < kSmall) return;
            const double beta = -dot(cross(d, Sp - P), de) / alpha;
            sc[e] = Ce[e] - (Sp + beta * ev);
        };
        for (std::size_t e = 0; e < ni; ++e)
            corr(e, Cf[static_cast<std::size_t>(owner[e])], Cf[static_cast<std::size_t>(neighbour[e])]);
        for (std::size_t e = ni; e < ne; ++e)
            if (coupled(e)) corr(e, Cf[static_cast<std::size_t>(owner[e])], nbrCf[e]);
        skewCorr = std::move(sc);
    } else {
        std::vector<P3> sc(ne, P3{0, 0, 0});
        double skewCoeff = 0;
        for (std::size_t e = 0; e < ni; ++e) {
            const P3& P = Cf[static_cast<std::size_t>(owner[e])];
            const P3& N = Cf[static_cast<std::size_t>(neighbour[e])];
            const P3& Sp = points[static_cast<std::size_t>(edges[e][0])];
            const P3 ev = vec(e);
            if (v2412 && dot(cross(N - P, ev), cross(N - P, ev)) < kSmall) continue;
            const double alpha =
                -(dot(cross(N - P, Sp - P), cross(N - P, ev))) / dot(cross(N - P, ev), cross(N - P, ev));
            const P3 E = Sp + alpha * ev;
            sc[e] = Ce[e] - E;
        }
        for (std::size_t e = 0; e < ni; ++e) {
            const double dPN = mag(Ce[e] - sc[e] - Cf[static_cast<std::size_t>(owner[e])]) +
                               mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sc[e]);
            const double r = mag(sc[e]) / mag(dPN);
            if (e == 0 || r > skewCoeff) skewCoeff = r;
        }
        if (ni > 0 && (v2412 || skewCoeff >= 0.1)) {
            for (std::size_t e = ni; e < ne; ++e) {
                if (!coupled(e)) continue;
                const P3& P = Cf[static_cast<std::size_t>(owner[e])];
                const P3& N = nbrCf[e];
                const P3& Sp = points[static_cast<std::size_t>(edges[e][0])];
                const P3 ev = vec(e);
                if (v2412 && dot(cross(N - P, ev), cross(N - P, ev)) < kSmall) continue;
                const double alpha =
                    -(dot(cross(N - P, Sp - P), cross(N - P, ev))) / dot(cross(N - P, ev), cross(N - P, ev));
                sc[e] = Ce[e] - (Sp + alpha * ev);
            }
            skewCorr = std::move(sc);
        }
    }
    auto skewVec = [&](std::size_t e) { return skew() ? skewCorr[e] : P3{0, 0, 0}; };

    weights.assign(ne, 1.0);
    lPN.assign(ni, 0.0);
    deltaCoeffs.assign(ne, 0.0);
    for (std::size_t e = 0; e < ni; ++e) {
        const P3 sv = skewVec(e);
        const double lPE = mag(Ce[e] - sv - Cf[static_cast<std::size_t>(owner[e])]);
        const double lEN = mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sv);
        weights[e] = lEN / (lPE + lEN);
        lPN[e] = lPE + lEN;
    }
    for (std::size_t e = 0; e < ni; ++e) {
        P3 edgeNormal = normalised(cross(Le[e], vec(e)));
        P3 unitDelta = Cf[static_cast<std::size_t>(neighbour[e])] - Cf[static_cast<std::size_t>(owner[e])];
        unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
        unitDelta = normalised(unitDelta);
        const P3 sv = skewVec(e);
        const double lPE = mag(Ce[e] - sv - Cf[static_cast<std::size_t>(owner[e])]);
        const double lEN = mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sv);
        const double dPN = lPE + lEN;
        edgeNormal = normalised(Le[e]);
        deltaCoeffs[e] = 1.0 / std::max(dPN * dot(unitDelta, edgeNormal), 0.05 * dPN);
    }
    if (hasProc_) procLPN.assign(ne, 0.0);
    for (std::size_t e = ni; e < ne; ++e) {
        const P3 eN = Le[e] / magLe[e];
        const P3 delta = eN * dot(eN, Ce[e] - Cf[static_cast<std::size_t>(owner[e])]);
        if (coupled(e) && v2412) {
            // v2412 processorFaPatch::makeLPN/makeWeights/makeDeltaCoeffs:
            // the skew-corrected distances to the neighbour's centre, and
            // the unit delta (own centre-to-edge minus the neighbour's) in
            // the area's tangent plane.
            const P3 sv = skewVec(e);
            const double lEN = mag(nbrCf[e] - Ce[e] + sv);
            double pn = mag(Ce[e] - sv - Cf[static_cast<std::size_t>(owner[e])]) + lEN;
            if (std::abs(pn) < kSmall) pn = kSmall;
            procLPN[e] = pn;
            weights[e] = std::abs(pn) > kSmall ? lEN / pn : 1.0;
            P3 edgeNormal = normalised(cross(Le[e], vec(e)));
            P3 unitDelta = (Ce[e] - Cf[static_cast<std::size_t>(owner[e])]) - (nbrCe[e] - nbrCf[e]);
            unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
            unitDelta = normalised(unitDelta);
            edgeNormal = normalised(Le[e]);
            const double alpha = pn * dot(edgeNormal, unitDelta);
            deltaCoeffs[e] = std::abs(alpha) > kSmall ? 1.0 / std::max(alpha, 0.05 * pn) : kSmall;
            continue;
        }
        if (coupled(e)) {
            // processorFaPatch::makeWeights/makeDeltaCoeffs (both with the
            // plain faPatch::delta()); lPN = 1/deltaCoeffs.
            const double nCn = dot(nbrLe[e] / mag(nbrLe[e]), nbrCe[e] - nbrCf[e]);
            weights[e] = nCn / (dot(eN, delta) + nCn);
            deltaCoeffs[e] = (1.0 - weights[e]) / dot(eN, delta);
            procLPN[e] = 1.0 / deltaCoeffs[e];
            continue;
        }
        deltaCoeffs[e] = 1.0 / dot(eN, delta);
    }

    // Non-orthogonal correction vectors (v1912 drops them when the largest
    // non-orthogonality is below 0.1 degree).
    {
        std::vector<P3> cv(ne, P3{0, 0, 0});
        double nonOrth = 0;
        for (std::size_t e = 0; e < ni; ++e) {
            P3 edgeNormal = normalised(cross(Le[e], vec(e)));
            P3 unitDelta = Cf[static_cast<std::size_t>(neighbour[e])] - Cf[static_cast<std::size_t>(owner[e])];
            unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
            unitDelta = normalised(unitDelta);
            edgeNormal = normalised(Le[e]);
            const double dc = 1.0 / dot(unitDelta, edgeNormal);
            cv[e] = edgeNormal - dc * unitDelta;
            double sinAlpha = dc * mag(cv[e]);
            sinAlpha = std::max(-1.0, std::min(sinAlpha, 1.0));
            const double a = std::asin(sinAlpha) * 180.0 / M_PI;
            if (e == 0 || a > nonOrth) nonOrth = a;
        }
        // The coefficient is reduced over the processors (corrVecs stay zero
        // on processor edges in v1912, as on every boundary edge).
        nonOrth = reduceMax(nonOrth);
        if (v2412 && hasProc_) {
            // v2412 processorFaPatch::makeCorrectionVectors, per patch: its
            // loop normalises the whole unit-delta field at every edge, so
            // edge i's delta is normalised i times before its tangent-plane
            // projection (the last normalise is the one it keeps).
            for (const FaPatch& p : patches) {
                if (!p.processor()) continue;
                for (label i = 0; i < p.size(); ++i) {
                    const std::size_t e = static_cast<std::size_t>(p.start + i);
                    P3 unitDelta = (Ce[e] - Cf[static_cast<std::size_t>(owner[e])]) - (nbrCe[e] - nbrCf[e]);
                    for (label k = 0; k < i; ++k) unitDelta = normalised(unitDelta);
                    P3 edgeNormal = normalised(cross(Le[e], vec(e)));
                    unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
                    unitDelta = normalised(unitDelta);
                    edgeNormal = normalised(Le[e]);
                    const double alpha = dot(unitDelta, edgeNormal);
                    const double dc = std::abs(alpha) > kSmall ? 1.0 / alpha : kSmall;
                    cv[e] = edgeNormal - dc * unitDelta;
                }
            }
        }
        // v2412 (edgeInterpolation::orthogonal; v2406 still tests 0.1) never
        // calls a mesh orthogonal: the correction is applied however small it is.
        if ((ni > 0 || parallel::active()) && (io::esiSince(2412) || !(nonOrth < 0.1))) corrVecs = std::move(cv);
    }

    transforms.assign(ne, {identity(), identity(), identity()});
    for (std::size_t e = 0; e < ne; ++e) {
        const P3 E = Ce[e] - skewVec(e);
        const std::size_t P = static_cast<std::size_t>(owner[e]);
        transforms[e][0] = frame(E, Cf[P], Ne[e], true);
        transforms[e][1] = frame(E, Cf[P], Nf[P], true);
        if (e < ni) {
            const std::size_t N = static_cast<std::size_t>(neighbour[e]);
            transforms[e][2] = frame(E, Cf[N], Nf[N], false);
        } else if (coupled(e)) {
            transforms[e][2] = frame(E, nbrCf[e], nbrNf[e], false);
        }
    }
}

std::vector<label> readFaceLabels(const std::string& path) { return io::readSetLabels(path); }

std::vector<FaPatch> readFaBoundary(const std::string& path) {
    std::vector<FaPatch> out;
    for (auto& [name, d] : io::readNamedDictListFile(path)) {
        FaPatch p;
        p.name = name;
        p.type = d.get<std::string>("type");
        p.edgeLabels = d.get<std::vector<label>>("edgeLabels");
        p.ngbPolyPatchIndex = d.get<label>("ngbPolyPatchIndex");
        if (p.processor()) {
            p.myProcNo = d.get<int>("myProcNo");
            p.neighbProcNo = d.get<int>("neighbProcNo");
        }
        out.push_back(std::move(p));
    }
    return out;
}

namespace {

// OpenFOAM's ASCII List<label> layout: "N(a b ..)" up to 10 entries, else
// "\nN\n(\na\nb\n)\n".
void appendLabels(std::string& out, const std::vector<label>& v) {
    if (v.size() <= 10) {
        out += std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
        out += ")";
        return;
    }
    out += "\n" + std::to_string(v.size()) + "\n(\n";
    for (label x : v) out += std::to_string(x) + "\n";
    out += ")\n";
}

}  // namespace

void writeFaMeshFiles(const std::string& faMeshDir, const std::vector<label>& faceLabels,
                      const std::vector<FaPatch>& patches, const std::string& location, bool v2412,
                      const io::WriteOptions& opts) {
    fs::create_directories(faMeshDir);
    // A binary list: "\nN\n(bytes)" ("\n0\n" when empty).
    auto binaryLabels = [](std::string& out, const std::vector<label>& v) {
        out += "\n" + std::to_string(v.size()) + "\n";
        if (v.empty()) return;
        std::vector<std::int32_t> l(v.begin(), v.end());
        out += "(";
        out.append(reinterpret_cast<const char*>(l.data()), l.size() * sizeof(std::int32_t));
        out += ")";
    };
    std::string fl = io::fileHeader("labelList", location, "faceLabels", opts);
    if (opts.binary) {
        binaryLabels(fl, faceLabels);
    } else {
        appendLabels(fl, faceLabels);
    }
    fl += "\n\n// ************************************************************************* //\n";
    io::writeFileContents((fs::path(faMeshDir) / "faceLabels").string(), fl, false);

    std::string fb = io::fileHeader("faBoundaryMesh", location, "faBoundary", opts);
    // (v2412 writes an empty list on one line.)
    fb += v2412 && patches.empty() ? "0(" : std::to_string(patches.size()) + "\n(\n";
    for (const FaPatch& p : patches) {
        fb += "    " + p.name + "\n    {\n";
        fb += "        type            " + p.type + ";\n";
        if (v2412) {
            // Constraint types are in their type's group.
            if (p.type == "empty" || p.type == "symmetry" || p.type == "wedge" || p.type == "cyclic" ||
                p.type == "processor")
                fb += "        inGroups        1(" + p.type + ");\n";
            fb += "        ngbPolyPatchIndex " + std::to_string(p.ngbPolyPatchIndex) + ";\n";
        }
        fb += "        edgeLabels      List<label> ";
        if (opts.binary && p.edgeLabels.empty())
            fb += "0";  // (an empty binary entry: its size alone)
        else if (opts.binary)
            binaryLabels(fb, p.edgeLabels);
        else
            appendLabels(fb, p.edgeLabels);
        fb += ";\n";
        if (!v2412) fb += "        ngbPolyPatchIndex " + std::to_string(p.ngbPolyPatchIndex) + ";\n";
        if (p.processor())
            fb += "        myProcNo        " + std::to_string(p.myProcNo) + ";\n        neighbProcNo    " +
                  std::to_string(p.neighbProcNo) + ";\n";
        fb += "    }\n";
    }
    fb += ")\n\n// ************************************************************************* //\n";
    io::writeFileContents((fs::path(faMeshDir) / "faBoundary").string(), fb, false);
}

std::string caseRoot(const std::string& dataDir) {
    const std::filesystem::path d(dataDir);
    const std::string b = d.filename().string();
    if (parallel::active() && b.rfind("processor", 0) == 0) {
        // (collated files: the staging copy <case>/.velaCollated/processor<N>)
        const std::filesystem::path up = d.parent_path();
        return up.filename() == ".velaCollated" ? up.parent_path().string() : up.string();
    }
    return dataDir;
}

FaMesh FaMesh::read(const std::string& caseDir, bool emptyEdges, const std::string& area) {
    const std::string polyDir = io::polyMeshDir(caseDir);
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(polyDir, &extras, false);
    // Decomposed runs: volume mesh points on processor patches towards two
    // or more other processors (globalMeshData's shared points).
    std::vector<char> shared;
    if (parallel::active()) {
        std::vector<int> firstNbr(static_cast<std::size_t>(mesh.nPoints()), -1);
        shared.assign(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            const Patch& pp = mesh.patches[pi];
            if (pp.type != "processor" && pp.type != "processorCyclic") continue;
            const int nbr = extras.patches[pi].dict.get<int>("neighbProcNo");
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                for (const label* q = mesh.face(f); q != mesh.face(f) + mesh.faceSize(f); ++q) {
                    int& fn = firstNbr[static_cast<std::size_t>(*q)];
                    if (fn == -1)
                        fn = nbr;
                    else if (fn != nbr)
                        shared[static_cast<std::size_t>(*q)] = 1;
                }
            }
        }
    }
    const auto pts = utilities::readMeshPointsDouble(polyDir);
    fs::path faDir = fs::path(caseDir) / "constant" / "faMesh";
    // v2412's layout: constant/finite-area/faMesh (chosen by the files
    // present, as a case of the system/finite-area layout has no banner
    // to tell; constant/faMesh wins when both exist with v1912 banners).
    if (!area.empty() && area != "region0") {
        faDir = fs::path(caseDir) / "constant" / "finite-area" / area / "faMesh";
    } else {
        const fs::path v2412Dir = fs::path(caseDir) / "constant" / "finite-area" / "faMesh";
        if (fs::exists(v2412Dir / "faceLabels") && (io::esiVersion() >= 2412 || !fs::exists(faDir / "faceLabels")))
            faDir = v2412Dir;
    }
    if (!fs::exists(faDir / "faceLabels"))
        throw std::runtime_error("finiteArea: " + (faDir / "faceLabels").string() + " not found (run makeFaMesh)");
    std::vector<label> labels = readFaceLabels((faDir / "faceLabels").string());
    std::vector<FaPatch> patches = readFaBoundary((faDir / "faBoundary").string());
    std::vector<std::vector<label>> faces;
    faces.reserve(labels.size());
    for (label f : labels) {
        if (f < mesh.nInternalFaces() || f >= mesh.nFaces())
            throw std::runtime_error("faceLabels: face " + std::to_string(f) + " is not a boundary face");
        faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    }
    std::vector<P3> p3(pts.begin(), pts.end());
    return FaMesh(p3, faces, std::move(labels), std::move(patches), emptyEdges, shared.empty() ? nullptr : &shared);
}

double reduceSum(double local) {
    if (!parallel::active()) return local;
    double sum = 0;
    for (double v : parallel::allGathervOf(std::vector<double>{local})) sum += v;
    return sum;
}

double reduceMax(double local) {
    if (!parallel::active()) return local;
    const std::vector<double> all = parallel::allGathervOf(std::vector<double>{local});
    return *std::max_element(all.begin(), all.end());
}

double reduceMin(double local) {
    if (!parallel::active()) return local;
    const std::vector<double> all = parallel::allGathervOf(std::vector<double>{local});
    return *std::min_element(all.begin(), all.end());
}

}  // namespace vela::fa
