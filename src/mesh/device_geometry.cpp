// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Compiled for CUDA with --fmad=false: the geometry must match the host's
// bit for bit, and a fused multiply-add rounds once where the host rounds
// twice.
#include "vela/mesh/device_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "vela/core/exec.hpp"
#include "vela/mesh/geometry_kernels.hpp"

namespace vela {

DeviceGeometry::DeviceGeometry(const PolyMesh& mesh)
    : nP_(mesh.nPoints()), nF_(mesh.nFaces()), nIF_(mesh.nInternalFaces()), nC_(mesh.nCells) {
    faceOff_.assign(mesh.faceOffsets);
    faceVerts_.assign(mesh.faceVertices);
    // Per cell, the faces it owns and the faces it neighbours, each in
    // increasing order (the order of computeGeometry's loops).
    std::vector<label> ownOff(static_cast<std::size_t>(nC_) + 1, 0), neiOff(static_cast<std::size_t>(nC_) + 1, 0);
    for (label f = 0; f < nF_; ++f) ++ownOff[mesh.owner[f] + 1];
    for (label f = 0; f < nIF_; ++f) ++neiOff[mesh.neighbour[f] + 1];
    for (label c = 0; c < nC_; ++c) {
        ownOff[c + 1] += ownOff[c];
        neiOff[c + 1] += neiOff[c];
    }
    std::vector<label> ownFaces(static_cast<std::size_t>(nF_)), neiFaces(static_cast<std::size_t>(nIF_));
    {
        std::vector<label> fill(ownOff.begin(), ownOff.end() - 1);
        for (label f = 0; f < nF_; ++f) ownFaces[fill[mesh.owner[f]]++] = f;
        fill.assign(neiOff.begin(), neiOff.end() - 1);
        for (label f = 0; f < nIF_; ++f) neiFaces[fill[mesh.neighbour[f]]++] = f;
    }
    ownOff_.assign(ownOff);
    ownFaces_.assign(ownFaces);
    neiOff_.assign(neiOff);
    neiFaces_.assign(neiFaces);
    Cf_ = Array<Vec3>(nF_);
    Sf_ = Array<Vec3>(nF_);
    sv_ = Array<scalar>(nF_);
    C_ = Array<Vec3>(nC_);
    V_ = Array<scalar>(nC_);
}

bool DeviceGeometry::matches(const PolyMesh& mesh) const {
    return mesh.nPoints() == nP_ && mesh.nFaces() == nF_ && mesh.nInternalFaces() == nIF_ && mesh.nCells == nC_;
}

void DeviceGeometry::compute(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, bool foundation) {
    // The step's start points are usually those of the last call (a second
    // move in the step) or its moved points (the next step): no upload then.
    auto same = [](const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
        return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), sizeof(Vec3) * a.size()) == 0);
    };
    if (same(p0, hp1_) && p1_.size() == static_cast<label>(p0.size())) {
        std::swap(p0_, p1_);
    } else if (!same(p0, hp0_) || p0_.size() != static_cast<label>(p0.size())) {
        p0_.assign(p0);
    }
    hp0_ = p0;
    p1_.assign(p1);
    hp1_ = p1;
    const label* off = faceOff_.data();
    const label* fv = faceVerts_.data();
    const Vec3* q0 = p0_.data();
    const Vec3* q1 = p1_.data();
    Vec3* cf = Cf_.data();
    Vec3* sf = Sf_.data();
    scalar* sv = sv_.data();
    parallel_for(
        nF_, VELA_LAMBDA(label f) {
            const label* v = fv + off[f];
            const label n = off[f + 1] - off[f];
            geom::faceCentreAndArea(v, n, q1, foundation, cf[f], sf[f]);
            sv[f] = geom::faceSweptVolume(v, n, q0, q1, foundation);
        });
    // Cells: pyramids from each face to the face-centre average, summed in
    // the host's order (computeGeometry).
    const label* oo = ownOff_.data();
    const label* of = ownFaces_.data();
    const label* no = neiOff_.data();
    const label* nf = neiFaces_.data();
    Vec3* C = C_.data();
    scalar* V = V_.data();
    parallel_for(
        nC_, VELA_LAMBDA(label c) {
            Vec3 est{};
            for (label i = oo[c]; i < oo[c + 1]; ++i) est += cf[of[i]];
            for (label i = no[c]; i < no[c + 1]; ++i) est += cf[nf[i]];
            const label nCellFaces = (oo[c + 1] - oo[c]) + (no[c + 1] - no[c]);
            est /= scalar(nCellFaces > 1 ? nCellFaces : 1);
            Vec3 cc{};
            scalar vol = 0;
            for (label i = oo[c]; i < oo[c + 1]; ++i) {
                const label f = of[i];
                const Vec3& Cf = cf[f];
                const scalar pyr = dot(sf[f], Cf - est);
                const Vec3 pc = scalar(0.75) * Cf + scalar(0.25) * est;
                cc += pyr * pc;
                vol += pyr;
            }
            for (label i = no[c]; i < no[c + 1]; ++i) {
                const label f = nf[i];
                const Vec3& Cf = cf[f];
                const scalar pyr = dot(sf[f], est - Cf);
                const Vec3 pc = scalar(0.75) * Cf + scalar(0.25) * est;
                cc += pyr * pc;
                vol += pyr;
            }
            if ((vol < 0 ? -vol : vol) > geom::vSmall) {
                cc /= vol;
            } else {
                cc = est;
            }
            C[c] = cc;
            V[c] = vol * (scalar(1) / scalar(3));
        });
}

void DeviceGeometry::assemble(const FvArrays& a) const {
    const label nC = a.nCells, nIF = a.nInternalFaces, nPI = a.nInternalFaces - a.nGhosts;
    const label* pf = a.polyFace;
    const label* own = a.owner;
    const label* nei = a.neighbour;
    const scalar* cw = a.coupledWeight;
    const Vec3* cd = a.coupledDelta;
    const Vec3* pCf = Cf_.data();
    const Vec3* pSf = Sf_.data();
    const Vec3* pC = C_.data();
    const scalar* pV = V_.data();
    const scalar* psv = sv_.data();
    Vec3* Sf = a.Sf;
    Vec3* Cf = a.Cf;
    Vec3* C = a.C;
    scalar* V = a.V;
    scalar* magSf = a.magSf;
    scalar* w = a.weights;
    scalar* dc = a.deltaCoeffs;
    scalar* ndc = a.nonOrthDeltaCoeffs;
    scalar* sv = a.sweptVolumes;
    parallel_for(
        nC, VELA_LAMBDA(label c) {
            C[c] = pC[c];
            V[c] = pV[c];
        });
    if (a.nGhosts > 0) {
        const label* gvc = a.ghostVolumeCell;
        parallel_for(
            a.nGhosts, VELA_LAMBDA(label g) {
                C[nC + g] = pC[own[nPI + g]] + cd[g];
                V[nC + g] = pV[gvc[g]];
            });
    }
    parallel_for(
        a.nFaces, VELA_LAMBDA(label f) {
            const label q = pf[f];
            const label o = own[f];
            const int kind = f < nPI ? 0 : f < nIF ? 1 : 2;
            const label k = f - nPI;
            const geom::FaceCoeffs r = geom::faceCoeffs(kind, pSf[q], pCf[q], pC[o], kind == 0 ? pC[nei[f]] : Vec3{},
                                                        kind == 1 ? cw[k] : scalar(0), kind == 1 ? cd[k] : Vec3{});
            Sf[f] = pSf[q];
            Cf[f] = pCf[q];
            magSf[f] = r.magSf;
            w[f] = r.weight;
            dc[f] = r.deltaCoeff;
            ndc[f] = r.nonOrthDeltaCoeff;
            sv[f] = psv[q];
        });
}

void DeviceGeometry::setPolyFaces(const std::vector<label>& faces, const std::vector<Vec3>& Sf,
                                  const std::vector<Vec3>& Cf) {
    const label n = static_cast<label>(faces.size());
    if (n == 0) return;
    Array<label> f;
    f.assign(faces);
    Array<Vec3> a, c;
    a.assign(Sf);
    c.assign(Cf);
    const label* pf = f.data();
    const Vec3* pa = a.data();
    const Vec3* pc = c.data();
    Vec3* dSf = Sf_.data();
    Vec3* dCf = Cf_.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            dSf[pf[i]] = pa[i];
            dCf[pf[i]] = pc[i];
        });
}

void DeviceGeometry::applyOverrides(const FaceOverrides& o, const FvArrays& a) {
    const label n = static_cast<label>(o.faces.size());
    if (n == 0) return;
    Array<label> f;
    f.assign(o.faces);
    Array<int> k;
    k.assign(o.kinds);
    Array<Vec3> sa, ca;
    sa.assign(o.Sf);
    ca.assign(o.Cf);
    const label nPI = a.nInternalFaces - a.nGhosts;
    const label* pf = f.data();
    const int* pk = k.data();
    const Vec3* ps = sa.data();
    const Vec3* pc = ca.data();
    const label* own = a.owner;
    const scalar* cw = a.coupledWeight;
    const Vec3* cd = a.coupledDelta;
    const Vec3* C = a.C;
    Vec3* Sf = a.Sf;
    Vec3* Cf = a.Cf;
    scalar* magSf = a.magSf;
    scalar* w = a.weights;
    scalar* dc = a.deltaCoeffs;
    scalar* ndc = a.nonOrthDeltaCoeffs;
    scalar* sv = a.sweptVolumes;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label fi = pf[i];
            const int kind = pk[i];
            const label g = fi - nPI;
            const geom::FaceCoeffs r = geom::faceCoeffs(kind, ps[i], pc[i], C[own[fi]], Vec3{},
                                                        kind == 1 ? cw[g] : scalar(0), kind == 1 ? cd[g] : Vec3{});
            Sf[fi] = ps[i];
            Cf[fi] = pc[i];
            magSf[fi] = r.magSf;
            w[fi] = r.weight;
            dc[fi] = r.deltaCoeff;
            ndc[fi] = r.nonOrthDeltaCoeff;
            if (kind == 3) sv[fi] = 0;
        });
}

void DeviceGeometry::gatherInto(const Array<label>& faces, const Array<label>& cells, MeshGeometry& g) const {
    const label nf = faces.size(), nc = cells.size();
    g.faceAreas.resize(static_cast<std::size_t>(nF_));
    g.faceCentres.resize(static_cast<std::size_t>(nF_));
    g.cellCentres.resize(static_cast<std::size_t>(nC_));
    g.cellVolumes.resize(static_cast<std::size_t>(nC_));
    Array<Vec3> a(nf), c(nf), cc(nc);
    const label* pf = faces.data();
    const label* pc = cells.data();
    const Vec3* sSf = Sf_.data();
    const Vec3* sCf = Cf_.data();
    const Vec3* sC = C_.data();
    Vec3* pa = a.data();
    Vec3* pcf = c.data();
    Vec3* pcc = cc.data();
    if (nf > 0)
        parallel_for(
            nf, VELA_LAMBDA(label i) {
                pa[i] = sSf[pf[i]];
                pcf[i] = sCf[pf[i]];
            });
    if (nc > 0) parallel_for(nc, VELA_LAMBDA(label i) { pcc[i] = sC[pc[i]]; });
    const std::vector<label> hf = faces.toHost(), hc = cells.toHost();
    const std::vector<Vec3> ha = a.toHost(), hcf = c.toHost(), hcc = cc.toHost();
    for (label i = 0; i < nf; ++i) {
        g.faceAreas[static_cast<std::size_t>(hf[i])] = ha[i];
        g.faceCentres[static_cast<std::size_t>(hf[i])] = hcf[i];
    }
    for (label i = 0; i < nc; ++i) g.cellCentres[static_cast<std::size_t>(hc[i])] = hcc[i];
}

bool DeviceGeometry::computedAt(const std::vector<Vec3>& p) const {
    return p.size() == hp1_.size() && p1_.size() == static_cast<label>(p.size()) &&
           (p.empty() || std::memcmp(p.data(), hp1_.data(), sizeof(Vec3) * p.size()) == 0);
}

MeshGeometry DeviceGeometry::toHost() const {
    MeshGeometry g;
    g.faceCentres = Cf_.toHost();
    g.faceAreas = Sf_.toHost();
    g.cellCentres = C_.toHost();
    g.cellVolumes = V_.toHost();
    return g;
}

void scatterFaceAreas(Vec3* Sf, scalar* magSf, const std::vector<label>& faces, const std::vector<Vec3>& areas,
                      const std::vector<scalar>& mags) {
    const label n = static_cast<label>(faces.size());
    if (n == 0) return;
    Array<label> f;
    f.assign(faces);
    Array<Vec3> a;
    a.assign(areas);
    Array<scalar> m;
    m.assign(mags);
    const label* pf = f.data();
    const Vec3* pa = a.data();
    const scalar* pm = m.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            Sf[pf[i]] = pa[i];
            magSf[pf[i]] = pm[i];
        });
}

void gamgFaceAreaWeights(const Vec3* Sf, label n, scalar* weights, scalar* magnitudes) {
    parallel_for(
        n, VELA_LAMBDA(label f) {
            const Vec3 s = Sf[f];
            const scalar m = mag(s);
            const scalar r = m > 0 ? 1 / std::sqrt(m) : scalar(0);
            if (weights) weights[f] = mag(Vec3{s.x * r, s.y * r * scalar(1.01), s.z * r * scalar(1.02)});
            if (magnitudes) magnitudes[f] = m;
        });
}

void movingWallVelocity(const Vec3* Cf, const Vec3* Cf0, const Vec3* Sf, const scalar* meshPhi, label start, label n,
                        scalar dt, bool atRest, Vec3* up) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const Vec3 Uc = atRest ? Vec3{} : (Cf[f] - Cf0[k]) / dt;
            const scalar magSf = mag(Sf[f]);
            const Vec3 nf = Sf[f] / magSf;
            const scalar Un = meshPhi[f] / (magSf + scalar(1e-300));
            up[k] = Uc + nf * (Un - dot(nf, Uc));
        });
}

}  // namespace vela
