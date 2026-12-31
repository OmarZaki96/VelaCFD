// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/lagrangian/track_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "vela/io/case.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::lagrangian {

namespace {

constexpr double kGreat = 1e15, kRootVSmall = 1e-150;

double tetMag(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    return (1.0 / 6.0) * dotOF(crossOF(b - a, c - a), d - a);
}

double tetCircumRadius(const Vec3& a0, const Vec3& b0, const Vec3& c0, const Vec3& d0) {
    const Vec3 a = b0 - a0, b = c0 - a0, c = d0 - a0;
    const double lambda = dotOF(c, c) - dotOF(a, c);
    const double mu = dotOF(b, b) - dotOF(a, b);
    const Vec3 ba = crossOF(b, a), ca = crossOF(c, a);
    const Vec3 num = static_cast<scalar>(lambda) * ba - static_cast<scalar>(mu) * ca;
    const double denom = dotOF(c, ba);
    if (std::abs(denom) < kRootVSmall) return kGreat;
    const Vec3 r = scalar(0.5) * (a + num / static_cast<scalar>(denom));
    return std::sqrt(dotOF(r, r));
}

double tetQuality(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    const double r = std::min(tetCircumRadius(a, b, c, d), kGreat);
    return tetMag(a, b, c, d) / (8.0 / (9.0 * std::sqrt(3.0)) * r * r * r + kRootVSmall);
}

// polyMeshTetDecomposition::minQuality
double minQuality(const PolyMesh& m, const Vec3& cC, label fI, bool isOwner, label faceBasePt) {
    const label* f = m.face(fI);
    const label n = m.faceSize(fI);
    const Vec3& base = m.points[static_cast<std::size_t>(f[faceBasePt])];
    double q = 1e300;
    for (label t = 1; t < n - 1; ++t) {
        const label fp = (t + faceBasePt) % n;
        const label op = fp == n - 1 ? 0 : fp + 1;
        const label pa = isOwner ? f[fp] : f[op];
        const label pb = isOwner ? f[op] : f[fp];
        q = std::min(
            q, tetQuality(cC, base, m.points[static_cast<std::size_t>(pa)], m.points[static_cast<std::size_t>(pb)]));
    }
    return q;
}

}  // namespace

TrackMesh::TrackMesh(const PolyMesh& mesh, const MeshGeometry& geometry, const std::vector<label>* tetBasePtIs,
                     const io::MeshExtras* extras)
    : mesh_(mesh), geometry_(geometry) {
    if (foundationGeometry()) prevCentres_ = geometry.cellCentres;
    const bool par = parallel::active() && extras;
    parallel_ = par;
    const label nc = mesh.nCells, nf = mesh.nFaces(), ni = mesh.nInternalFaces();
    // primitiveMesh::cells: owned faces, then neighbour faces.
    std::vector<label> count(static_cast<std::size_t>(nc), 0);
    for (label f = 0; f < nf; ++f) ++count[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
    for (label f = 0; f < ni; ++f) ++count[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
    cellOffsetsHost_.assign(static_cast<std::size_t>(nc) + 1, 0);
    for (label c = 0; c < nc; ++c)
        cellOffsetsHost_[static_cast<std::size_t>(c) + 1] =
            cellOffsetsHost_[static_cast<std::size_t>(c)] + count[static_cast<std::size_t>(c)];
    cellFacesHost_.assign(static_cast<std::size_t>(cellOffsetsHost_.back()), 0);
    std::vector<label> fill(cellOffsetsHost_.begin(), cellOffsetsHost_.end() - 1);
    for (label f = 0; f < nf; ++f)
        cellFacesHost_[static_cast<std::size_t>(
            fill[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])]++)] = f;
    for (label f = 0; f < ni; ++f)
        cellFacesHost_[static_cast<std::size_t>(
            fill[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]++)] = f;

    // Tet base points (polyMeshTetDecomposition::findFaceBasePts with
    // tol = minTetQuality = SMALL^2).
    if (tetBasePtIs && static_cast<label>(tetBasePtIs->size()) == nf) {
        tetBaseHost_ = *tetBasePtIs;
    } else {
        const double tol = 1e-30;
        tetBaseHost_.assign(static_cast<std::size_t>(nf), -1);
        for (label f = 0; f < nf; ++f) {
            const Vec3& oC = geometry.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const bool internal = f < ni;
            const Vec3& nC =
                internal ? geometry.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])]
                         : oC;
            for (label b = 0; b < mesh.faceSize(f); ++b) {
                double q = minQuality(mesh, oC, f, true, b);
                if (internal) q = std::min(q, minQuality(mesh, nC, f, false, b));
                if (q > tol) {
                    tetBaseHost_[static_cast<std::size_t>(f)] = b;
                    break;
                }
            }
        }
        if (par) {
            // Processor faces: the lower rank finds the base point with its
            // own and the neighbour's cell centre (as an internal face);
            // the higher rank, whose face lists the points the other way
            // round, takes n - b (b >= 1).
            const std::vector<parallel::ProcessorPatch> pps = parallel::processorPatches(mesh, *extras);
            const int me = parallel::myRank();
            std::vector<std::vector<double>> sendC(pps.size()), recvC(pps.size());
            for (std::size_t i = 0; i < pps.size(); ++i) {
                for (label k = 0; k < pps[i].size; ++k) {
                    const Vec3& c = geometry.cellCentres[static_cast<std::size_t>(
                        mesh.owner[static_cast<std::size_t>(pps[i].start + k)])];
                    sendC[i].insert(sendC[i].end(), {double(c.x), double(c.y), double(c.z)});
                }
                recvC[i].resize(sendC[i].size());
            }
            {
                parallel::Exchange ex;
                for (std::size_t i = 0; i < pps.size(); ++i)
                    ex.receive(pps[i].neighbProcNo, 7421 + pps[i].tag, recvC[i].data(),
                               recvC[i].size() * sizeof(double));
                for (std::size_t i = 0; i < pps.size(); ++i)
                    ex.send(pps[i].neighbProcNo, 7421 + pps[i].tag, sendC[i].data(), sendC[i].size() * sizeof(double));
                ex.waitAll();
            }
            std::vector<std::vector<label>> sendB(pps.size()), recvB(pps.size());
            for (std::size_t i = 0; i < pps.size(); ++i) {
                const bool owner = me < pps[i].neighbProcNo;
                for (label k = 0; k < pps[i].size; ++k) {
                    const label f = pps[i].start + k;
                    label best = -2;
                    if (owner) {
                        best = -1;
                        const Vec3& oC =
                            geometry.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                        const double* r = recvC[i].data() + 3 * k;
                        const Vec3 nC{scalar(r[0]), scalar(r[1]), scalar(r[2])};
                        for (label b = 0; b < mesh.faceSize(f); ++b) {
                            const double q =
                                std::min(minQuality(mesh, oC, f, true, b), minQuality(mesh, nC, f, false, b));
                            if (q > tol) {
                                best = b;
                                break;
                            }
                        }
                        tetBaseHost_[static_cast<std::size_t>(f)] = best;
                    }
                    sendB[i].push_back(best);
                }
                recvB[i].resize(sendB[i].size());
            }
            {
                parallel::Exchange ex;
                for (std::size_t i = 0; i < pps.size(); ++i)
                    ex.receive(pps[i].neighbProcNo, 7431 + pps[i].tag, recvB[i].data(),
                               recvB[i].size() * sizeof(label));
                for (std::size_t i = 0; i < pps.size(); ++i)
                    ex.send(pps[i].neighbProcNo, 7431 + pps[i].tag, sendB[i].data(), sendB[i].size() * sizeof(label));
                ex.waitAll();
            }
            for (std::size_t i = 0; i < pps.size(); ++i) {
                if (me < pps[i].neighbProcNo) continue;
                for (label k = 0; k < pps[i].size; ++k) {
                    const label f = pps[i].start + k;
                    const label b = recvB[i][static_cast<std::size_t>(k)];
                    tetBaseHost_[static_cast<std::size_t>(f)] = b < 1 ? b : mesh.faceSize(f) - b;
                }
            }
        }
    }
    facePatchHost_.assign(static_cast<std::size_t>(nf - ni), -1);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const Patch& pp = mesh.patches[p];
        for (label k = 0; k < pp.size; ++k)
            facePatchHost_[static_cast<std::size_t>(pp.start + k - ni)] = static_cast<label>(p);
    }

    points_.assign(mesh.points);
    cellCentres_.assign(geometry.cellCentres);
    faceOffsets_.assign(mesh.faceOffsets);
    faceVertices_.assign(mesh.faceVertices);
    owner_.assign(mesh.owner);
    neighbour_.assign(mesh.neighbour.empty() ? std::vector<label>{0} : mesh.neighbour);
    cellOffsets_.assign(cellOffsetsHost_);
    cellFaces_.assign(cellFacesHost_);
    tetBase_.assign(tetBaseHost_);
    facePatch_.assign(facePatchHost_.empty() ? std::vector<label>{-1} : facePatchHost_);
    {
        std::vector<scalar> l(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c)
            l[static_cast<std::size_t>(c)] = std::cbrt(geometry.cellVolumes[static_cast<std::size_t>(c)]);
        cellLength_.assign(l);
    }

    // Geometric directions (polyMesh::calcDirections): directions normal to
    // empty patches, and to the wedge patches, are not geometric.
    {
        double emptyDir[3] = {0, 0, 0}, wedgeDir[3] = {0, 0, 0};
        bool anyEmpty = false, anyWedge = false;
        for (const Patch& pp : mesh.patches) {
            const bool empty = pp.type == "empty", wedge = pp.type == "wedge";
            if (!empty && !wedge) continue;
            if (pp.size == 0) continue;
            double* dir = empty ? emptyDir : wedgeDir;
            (empty ? anyEmpty : anyWedge) = true;
            if (wedge) {
                // the wedge's centre normal: the first face's unit normal
                const Vec3 a = geometry.faceAreas[static_cast<std::size_t>(pp.start)];
                const double m = std::sqrt(dotOF(a, a));
                dir[0] += std::abs(a.x) / m;
                dir[1] += std::abs(a.y) / m;
                dir[2] += std::abs(a.z) / m;
                continue;
            }
            for (label k = 0; k < pp.size; ++k) {
                const Vec3 a = geometry.faceAreas[static_cast<std::size_t>(pp.start + k)];
                const double m = std::sqrt(dotOF(a, a));
                dir[0] += std::abs(a.x) / m;
                dir[1] += std::abs(a.y) / m;
                dir[2] += std::abs(a.z) / m;
            }
        }
        if (par) {
            // calcDirections over the whole mesh.
            scalar v[6] = {scalar(emptyDir[0]), scalar(emptyDir[1]), scalar(emptyDir[2]),
                           scalar(wedgeDir[0]), scalar(wedgeDir[1]), scalar(wedgeDir[2])};
            parallel::sum(v, 6);
            for (int d = 0; d < 3; ++d) {
                emptyDir[d] = v[d];
                wedgeDir[d] = v[3 + d];
            }
            anyEmpty = parallel::any(anyEmpty);
            anyWedge = parallel::any(anyWedge);
        }
        for (int d = 0; d < 3; ++d) {
            double e = 0, w = 0;
            {
                double se = emptyDir[0] + emptyDir[1] + emptyDir[2];
                double sw = wedgeDir[0] + wedgeDir[1] + wedgeDir[2];
                e = anyEmpty && se > 0 ? emptyDir[d] / se : 0;
                w = anyWedge && sw > 0 ? wedgeDir[d] / sw : 0;
            }
            if (e > 1e-6 || w > 1e-6) geometricD_[d] = -1;
            if (e > 1e-6) --nSolutionD_;
        }
        nGeometricD_ = (geometricD_[0] > 0) + (geometricD_[1] > 0) + (geometricD_[2] > 0);
    }
    buildSearch();
}

void TrackMesh::buildSearch() {
    const PolyMesh& mesh = mesh_;
    const MeshGeometry& geometry = geometry_;
    const label nc = mesh.nCells;
    {
        const scalar big = std::numeric_limits<scalar>::max();
        Vec3 lo{big, big, big}, hi{-big, -big, -big};
        for (const Vec3& p : mesh.points) {
            lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        if (parallel_) {
            // polyMesh::bounds() is the bounding box of the whole mesh.
            scalar l3[3] = {-lo.x, -lo.y, -lo.z}, h3[3] = {hi.x, hi.y, hi.z};
            parallel::max(l3, 3);
            parallel::max(h3, 3);
            mid_ = scalar(0.5) * (Vec3{-l3[0], -l3[1], -l3[2]} + Vec3{h3[0], h3[1], h3[2]});
        } else {
            mid_ = scalar(0.5) * (lo + hi);
        }
        // Bins for the nearest-centre search (about 4 cells per bin).
        const double nPerDir = std::max(1.0, std::cbrt(static_cast<double>(nc) / 4.0));
        const Vec3 span = hi - lo;
        binMin_ = lo;
        const double sp[3] = {span.x, span.y, span.z};
        const double maxSpan = std::max({sp[0], sp[1], sp[2], 1e-300});
        double bs[3];
        for (int d = 0; d < 3; ++d) {
            nBins_[d] = std::max(1, static_cast<int>(std::ceil(nPerDir * sp[d] / maxSpan)));
            bs[d] = std::max(sp[d], 1e-300) / nBins_[d];
        }
        binSize_ = {static_cast<scalar>(bs[0]), static_cast<scalar>(bs[1]), static_cast<scalar>(bs[2])};
        const std::size_t nb = static_cast<std::size_t>(nBins_[0]) * nBins_[1] * nBins_[2];
        std::vector<label> cnt(nb + 1, 0);
        auto binOf = [&](const Vec3& p) {
            int i[3];
            const double x[3] = {p.x - binMin_.x, p.y - binMin_.y, p.z - binMin_.z};
            const double s[3] = {binSize_.x, binSize_.y, binSize_.z};
            for (int d = 0; d < 3; ++d) i[d] = std::clamp(static_cast<int>(x[d] / s[d]), 0, nBins_[d] - 1);
            return static_cast<std::size_t>((i[2] * nBins_[1] + i[1]) * nBins_[0] + i[0]);
        };
        for (label c = 0; c < nc; ++c) ++cnt[binOf(geometry.cellCentres[static_cast<std::size_t>(c)]) + 1];
        for (std::size_t b = 0; b < nb; ++b) cnt[b + 1] += cnt[b];
        binOffsets_ = cnt;
        binCells_.assign(static_cast<std::size_t>(nc), 0);
        std::vector<label> pos(cnt.begin(), cnt.end() - 1);
        for (label c = 0; c < nc; ++c)
            binCells_[static_cast<std::size_t>(pos[binOf(geometry.cellCentres[static_cast<std::size_t>(c)])]++)] = c;
    }
}

namespace {

// OpenFOAM's face::areaNormal, face::centre, pyramid and cell::centre (the
// cell centre a moving-mesh particle uses), in its evaluation order.
Vec3 faceAreaNormalOF(const label* f, label n, const std::vector<Vec3>& p) {
    if (n == 3) {
        const Vec3 &a = p[static_cast<std::size_t>(f[0])], &b = p[static_cast<std::size_t>(f[1])],
                   &c = p[static_cast<std::size_t>(f[2])];
        return scalar(0.5) * crossOF(b - a, c - a);
    }
    Vec3 cp{};
    for (label i = 0; i < n; ++i) cp = cp + p[static_cast<std::size_t>(f[i])];
    cp = cp / static_cast<scalar>(n);
    Vec3 a{};
    for (label i = 0; i < n; ++i) {
        const Vec3& pi = p[static_cast<std::size_t>(f[i])];
        const Vec3& next = p[static_cast<std::size_t>(f[i < n - 1 ? i + 1 : 0])];
        a = a + scalar(0.5) * crossOF(next - pi, cp - pi);
    }
    return a;
}

Vec3 faceCentreOF(const label* f, label n, const std::vector<Vec3>& p) {
    if (n == 3) {
        return scalar(1.0 / 3.0) * ((p[static_cast<std::size_t>(f[0])] + p[static_cast<std::size_t>(f[1])]) +
                                    p[static_cast<std::size_t>(f[2])]);
    }
    Vec3 cp{};
    for (label i = 0; i < n; ++i) cp = cp + p[static_cast<std::size_t>(f[i])];
    cp = cp / static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{};
    for (label i = 0; i < n; ++i) {
        const Vec3& pi = p[static_cast<std::size_t>(f[i])];
        const Vec3& next = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const Vec3 ttc = (pi + next) + cp;
        const Vec3 x = crossOF(pi - cp, next - cp);
        const scalar ta = std::sqrt(dotOF(x, x));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3.0) * sumA) : cp;
}

}  // namespace

Vec3 TrackMesh::cellCentreOF(label c, const std::vector<Vec3>& p) const {
    const label k0 = cellOffsetsHost_[static_cast<std::size_t>(c)],
                k1 = cellOffsetsHost_[static_cast<std::size_t>(c) + 1];
    Vec3 cEst{};
    scalar sumArea = 0;
    for (label k = k0; k < k1; ++k) {
        const label fi = cellFacesHost_[static_cast<std::size_t>(k)];
        const label* f = mesh_.face(fi);
        const label n = mesh_.faceSize(fi);
        const Vec3 an = faceAreaNormalOF(f, n, p);
        const scalar a = std::sqrt(dotOF(an, an));
        cEst = cEst + faceCentreOF(f, n, p) * a;
        sumArea += a;
    }
    cEst = cEst / (sumArea + scalar(1e-300));
    Vec3 sumVc{};
    scalar sumV = 0;
    for (label k = k0; k < k1; ++k) {
        const label fi = cellFacesHost_[static_cast<std::size_t>(k)];
        const label* f = mesh_.face(fi);
        const label n = mesh_.faceSize(fi);
        const Vec3 fc = faceCentreOF(f, n, p);
        scalar pyrVol = scalar(1.0 / 3.0) * dotOF(faceAreaNormalOF(f, n, p), cEst - fc);
        const Vec3 pyrCentre = scalar(3.0 / 4.0) * fc + scalar(1.0 / 4.0) * cEst;
        if (pyrVol < 0) pyrVol = -pyrVol;
        sumVc = sumVc + pyrVol * pyrCentre;
        sumV += pyrVol;
    }
    return sumVc / (sumV + scalar(1e-300));
}

void TrackMesh::movePoints(const std::vector<Vec3>& oldPoints) {
    const label nc = mesh_.nCells;
    moving_ = true;
    oldPointsHost_ = oldPoints;
    ccOldHost_.resize(static_cast<std::size_t>(nc));
    ccNewHost_.resize(static_cast<std::size_t>(nc));
    if (foundationGeometry()) {
        ccOldHost_ = prevCentres_;
        ccNewHost_ = geometry_.cellCentres;
        prevCentres_ = geometry_.cellCentres;
    } else {
        for (label c = 0; c < nc; ++c) {
            ccOldHost_[static_cast<std::size_t>(c)] = cellCentreOF(c, oldPointsHost_);
            ccNewHost_[static_cast<std::size_t>(c)] = cellCentreOF(c, mesh_.points);
        }
    }
    // The old points and old centres are the last move's new ones, which
    // are on the device already (when the points are those of that move).
    const bool reuse =
        foundationGeometry() && lastMoved_ && points_.size() == label(oldPointsHost_.size()) &&
        lastPointsHost_.size() == oldPointsHost_.size() && ccNew_.size() == nc &&
        std::memcmp(lastPointsHost_.data(), oldPointsHost_.data(), sizeof(Vec3) * oldPointsHost_.size()) == 0;
    if (reuse) {
        oldPoints_ = points_.clone();
        ccOld_ = ccNew_.clone();
    } else {
        oldPoints_.assign(oldPointsHost_);
        ccOld_.assign(ccOldHost_);
    }
    points_.assign(mesh_.points);
    cellCentres_.assign(geometry_.cellCentres);
    if (foundationGeometry())
        ccNew_ = cellCentres_.clone();  // ccNewHost_ = geometry_.cellCentres
    else
        ccNew_.assign(ccNewHost_);
    lastPointsHost_ = mesh_.points;
    lastMoved_ = foundationGeometry();
    buildSearch();
}

void TrackMesh::setAmiReceive(const std::vector<label>& receive) {
    amiReceiveHost_ = receive;
    amiReceive_ = Array<label>(static_cast<label>(receive.size()));
    if (!receive.empty()) amiReceive_.assign(receive);
}

void TrackMesh::setCyclicReceive(const std::vector<label>& receive, const std::vector<label>& transform,
                                 const std::vector<Tensor>& tensors) {
    cycReceiveHost_ = receive;
    cycTransformHost_ = receive.empty() ? std::vector<label>{} : transform;
    cycTHost_ = receive.empty() ? std::vector<Tensor>{} : tensors;
    cycReceive_ = Array<label>(static_cast<label>(cycReceiveHost_.size()));
    cycTransform_ = Array<label>(static_cast<label>(cycTransformHost_.size()));
    cycT_ = Array<Tensor>(static_cast<label>(cycTHost_.size()));
    if (!cycReceiveHost_.empty()) {
        cycReceive_.assign(cycReceiveHost_);
        cycTransform_.assign(cycTransformHost_);
    }
    if (!cycTHost_.empty()) cycT_.assign(cycTHost_);
}

void TrackMesh::setAmiCandidates(const std::vector<label>& offsets, const std::vector<label>& faces,
                                 const std::vector<label>& owner, const std::vector<scalar>& fraction) {
    amiFractionHost_ = fraction;
    amiFraction_ = Array<scalar>(static_cast<label>(fraction.size()));
    if (!fraction.empty()) amiFraction_.assign(fraction);
    amiCandOffsetsHost_ = offsets;
    amiCandFacesHost_ = faces;
    amiOwnerHost_ = owner;
    amiCandOffsets_ = Array<label>(static_cast<label>(offsets.size()));
    amiCandFaces_ = Array<label>(static_cast<label>(faces.size()));
    amiOwner_ = Array<label>(static_cast<label>(owner.size()));
    if (!offsets.empty()) amiCandOffsets_.assign(offsets);
    if (!faces.empty()) amiCandFaces_.assign(faces);
    if (!owner.empty()) amiOwner_.assign(owner);
}

void TrackMesh::setNonConformalRays(const NonConformalRays& r) {
    nccHost_ = r;
    auto up = [](auto& dev, const auto& host) {
        using T = typename std::decay_t<decltype(host)>::value_type;
        dev = Array<T>(static_cast<label>(host.size()));
        if (!host.empty()) dev.assign(host);
    };
    up(nccOffsets_, r.offsets);
    up(nccTargets_, r.targets);
    up(nccTargetOffsets_, r.targetOffsets);
    up(nccTargetOld_, r.targetOld);
    up(nccTargetNew_, r.targetNew);
    up(nccTargetCell_, r.targetCell);
    up(nccTargetFace_, r.targetFace);
}

TrackMeshView TrackMesh::view() const {
    TrackMeshView v;
    v.points = points_.data();
    v.faceOffsets = faceOffsets_.data();
    v.faceVertices = faceVertices_.data();
    v.owner = owner_.data();
    v.neighbour = neighbour_.data();
    v.cellOffsets = cellOffsets_.data();
    v.cellFaces = cellFaces_.data();
    v.tetBasePt = tetBase_.data();
    v.cellCentres = cellCentres_.data();
    v.facePatch = facePatch_.data();
    v.of13 = foundationGeometry();
    v.nInternalFaces = mesh_.nInternalFaces();
    v.nFaces = mesh_.nFaces();
    if (moving_) {
        v.moving = true;
        v.oldPoints = oldPoints_.data();
        v.cellCentresOld = ccOld_.data();
        v.cellCentresNew = ccNew_.data();
    }
    if (!amiReceiveHost_.empty()) v.amiReceive = amiReceive_.data();
    if (!cycReceiveHost_.empty()) {
        v.cycReceive = cycReceive_.data();
        v.cycTransform = cycTransform_.data();
        v.cycT = cycTHost_.empty() ? nullptr : cycT_.data();
    }
    if (!amiCandOffsetsHost_.empty()) {
        v.amiCandOffsets = amiCandOffsets_.data();
        v.amiCandFaces = amiCandFaces_.data();
        v.amiOwner = amiOwner_.data();
        v.amiFraction = amiFraction_.data();
    }
    if (!nccHost_.offsets.empty()) {
        v.nccOffsets = nccOffsets_.data();
        v.nccTargets = nccTargets_.data();
        v.nccTargetOffsets = nccTargetOffsets_.data();
        v.nccTargetOld = nccTargetOld_.data();
        v.nccTargetNew = nccTargetNew_.data();
        v.nccTargetCell = nccTargetCell_.data();
        v.nccTargetFace = nccTargetFace_.data();
    }
    v.spanStart = spanStart_;
    v.spanScale = spanScale_;
    // ESI's tracking since v2012 (behind/nBehind, no negative-space
    // factor); locate perturbs its displacement by VSMALL since v2106.
    v.v2412 = io::esiSince(2012);
    v.locateVSmall = io::esiSince(2106);
    return v;
}

TrackMeshView TrackMesh::hostView() const {
    TrackMeshView v;
    v.points = mesh_.points.data();
    v.faceOffsets = mesh_.faceOffsets.data();
    v.faceVertices = mesh_.faceVertices.data();
    v.owner = mesh_.owner.data();
    v.neighbour = mesh_.neighbour.data();
    v.cellOffsets = cellOffsetsHost_.data();
    v.cellFaces = cellFacesHost_.data();
    v.tetBasePt = tetBaseHost_.data();
    v.cellCentres = geometry_.cellCentres.data();
    v.facePatch = facePatchHost_.data();
    v.of13 = foundationGeometry();
    v.nInternalFaces = mesh_.nInternalFaces();
    v.nFaces = mesh_.nFaces();
    if (moving_) {
        v.moving = true;
        v.oldPoints = oldPointsHost_.data();
        v.cellCentresOld = ccOldHost_.data();
        v.cellCentresNew = ccNewHost_.data();
    }
    if (!amiReceiveHost_.empty()) v.amiReceive = amiReceiveHost_.data();
    if (!cycReceiveHost_.empty()) {
        v.cycReceive = cycReceiveHost_.data();
        v.cycTransform = cycTransformHost_.data();
        v.cycT = cycTHost_.empty() ? nullptr : cycTHost_.data();
    }
    if (!amiCandOffsetsHost_.empty()) {
        v.amiCandOffsets = amiCandOffsetsHost_.data();
        v.amiCandFaces = amiCandFacesHost_.data();
        v.amiOwner = amiOwnerHost_.data();
        v.amiFraction = amiFractionHost_.data();
    }
    if (!nccHost_.offsets.empty()) {
        v.nccOffsets = nccHost_.offsets.data();
        v.nccTargets = nccHost_.targets.data();
        v.nccTargetOffsets = nccHost_.targetOffsets.data();
        v.nccTargetOld = nccHost_.targetOld.data();
        v.nccTargetNew = nccHost_.targetNew.data();
        v.nccTargetCell = nccHost_.targetCell.data();
        v.nccTargetFace = nccHost_.targetFace.data();
    }
    v.spanStart = spanStart_;
    v.spanScale = spanScale_;
    // ESI's tracking since v2012 (behind/nBehind, no negative-space
    // factor); locate perturbs its displacement by VSMALL since v2106.
    v.v2412 = io::esiSince(2012);
    v.locateVSmall = io::esiSince(2106);
    return v;
}

label TrackMesh::findNearestCell(const Vec3& p) const {
    // Search rings of bins outwards until the best distance is certain.
    label best = -1;
    double bestD = std::numeric_limits<double>::max();
    int c0[3];
    {
        const double x[3] = {p.x - binMin_.x, p.y - binMin_.y, p.z - binMin_.z};
        const double s[3] = {binSize_.x, binSize_.y, binSize_.z};
        for (int d = 0; d < 3; ++d) c0[d] = std::clamp(static_cast<int>(std::floor(x[d] / s[d])), 0, nBins_[d] - 1);
    }
    const int maxR = std::max({nBins_[0], nBins_[1], nBins_[2]});
    const double minSize =
        std::min({static_cast<double>(binSize_.x), static_cast<double>(binSize_.y), static_cast<double>(binSize_.z)});
    for (int r = 0; r <= maxR; ++r) {
        for (int k = c0[2] - r; k <= c0[2] + r; ++k) {
            if (k < 0 || k >= nBins_[2]) continue;
            for (int j = c0[1] - r; j <= c0[1] + r; ++j) {
                if (j < 0 || j >= nBins_[1]) continue;
                for (int i = c0[0] - r; i <= c0[0] + r; ++i) {
                    if (i < 0 || i >= nBins_[0]) continue;
                    if (std::max({std::abs(i - c0[0]), std::abs(j - c0[1]), std::abs(k - c0[2])}) != r) continue;
                    const std::size_t b = static_cast<std::size_t>((k * nBins_[1] + j) * nBins_[0] + i);
                    for (label q = binOffsets_[b]; q < binOffsets_[b + 1]; ++q) {
                        const label c = binCells_[static_cast<std::size_t>(q)];
                        const Vec3 d = geometry_.cellCentres[static_cast<std::size_t>(c)] - p;
                        const double dd = dotOF(d, d);
                        if (dd < bestD || (dd == bestD && c < best)) {
                            bestD = dd;
                            best = c;
                        }
                    }
                }
            }
        }
        // Every bin within distance r*minSize has been searched.
        if (best >= 0 && std::sqrt(bestD) <= r * minSize) break;
    }
    return best;
}

bool TrackMesh::insideCellTets(label c, const Vec3& p) const {
    const Vec3 cc = geometry_.cellCentres[static_cast<std::size_t>(c)];
    for (label k = cellOffsetsHost_[static_cast<std::size_t>(c)]; k < cellOffsetsHost_[static_cast<std::size_t>(c) + 1];
         ++k) {
        const label f = cellFacesHost_[static_cast<std::size_t>(k)];
        const label* fv = mesh_.face(f);
        const label n = mesh_.faceSize(f);
        label base = tetBaseHost_[static_cast<std::size_t>(f)];
        if (base < 0) base = 0;
        for (label t = 1; t < n - 1; ++t) {
            label fp = (t + base) % n, op = fp == n - 1 ? 0 : fp + 1;
            if (mesh_.owner[static_cast<std::size_t>(f)] != c) std::swap(fp, op);
            const Vec3 a = cc, b = mesh_.points[static_cast<std::size_t>(fv[base])],
                       c1 = mesh_.points[static_cast<std::size_t>(fv[fp])],
                       d = mesh_.points[static_cast<std::size_t>(fv[op])];
            // OpenFOAM's tetrahedron::inside: outside only if p is more than
            // SMALL beyond one of the four face planes (unit normals), so
            // points on a face between two cells are inside both.
            const auto outside = [&p](const Vec3& base, const Vec3& u, const Vec3& v) {
                Vec3 n = scalar(0.5) * crossOF(u, v);
                n /= static_cast<scalar>(std::sqrt(dotOF(n, n)) + 1e-300);
                return dotOF(p - base, n) > 1e-15;
            };
            if (outside(b, c1 - b, d - b) || outside(c1, d - a, c1 - a) || outside(b, b - a, d - a) ||
                outside(b, c1 - a, b - a))
                continue;
            return true;
        }
    }
    return false;
}

label TrackMesh::findCell(const Vec3& p, bool exhaustive) const {
    // OpenFOAM's findCellFacePt takes the first cell of the octree leaf that
    // contains p (leaf contents in cell order), i.e. the lowest-numbered cell
    // whose tets contain p: a point on a face between cells goes to the lower
    // one. Candidates: the nearest cell and the cells up to three face
    // neighbours away (edge and corner neighbours of a point on a vertex).
    const label nearest = findNearestCell(p);
    if (nearest < 0) return -1;
    std::vector<label> ring{nearest}, seen{nearest};
    const label ni = mesh_.nInternalFaces();
    for (int hop = 0; hop < 3; ++hop) {
        std::vector<label> next;
        for (const label c : ring) {
            for (label k = cellOffsetsHost_[static_cast<std::size_t>(c)];
                 k < cellOffsetsHost_[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cellFacesHost_[static_cast<std::size_t>(k)];
                if (f >= ni) continue;
                const label o = mesh_.owner[static_cast<std::size_t>(f)];
                const label other = o == c ? mesh_.neighbour[static_cast<std::size_t>(f)] : o;
                if (std::find(seen.begin(), seen.end(), other) != seen.end()) continue;
                seen.push_back(other);
                next.push_back(other);
            }
        }
        ring = std::move(next);
    }
    std::sort(seen.begin(), seen.end());
    for (const label c : seen)
        if (insideCellTets(c, p)) return c;
    if (!exhaustive) return -1;
    // Last resort: every cell.
    for (label c = 0; c < mesh_.nCells; ++c)
        if (insideCellTets(c, p)) return c;
    return -1;
}

}  // namespace vela::lagrangian
