// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Barycentric tracking as OpenFOAM 13 does it (its `tracking` namespace),
// for the mesh utilities that follow particles on the host. It differs from
// the v1912 tracking in vela/lagrangian/tracking.hpp in round-off and
// thresholds, which decide the cells a track passes when it runs along a
// mesh face:
//   - a tet face counts as hit when the local displacement is below both
//     -vSmall and -|detA|*small (no negative-space displacement factor);
//   - a track through a degenerate tet with no hit advances the step
//     fraction without moving;
//   - tracks that make no progress are counted (stepFractionBehind,
//     nTracksBehind) and abandoned after 48;
//   - a position is located by tracking from the cell centre through each
//     tet of the cell, and from the furthest one across cells when none
//     holds it.
// The scalar limits are OpenFOAM 13's (foam_constants.hpp, Foundation
// values).
#pragma once

#include <cmath>
#include <vector>

#include "foam_constants.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"

namespace vela::utilities::tracking13 {

struct Particle {
    lagrangian::TrackState st;
    double stepFractionBehind = 0;
    label nTracksBehind = 0;
};

constexpr label kMaxNTracksBehind = 48;

// toStationaryTri: tracks along x1 to the first tet face hit; returns that
// face (-1: the track ended in the tet) and sets `remaining` to the part of
// the displacement still to go.
inline int toTri(const lagrangian::TrackMeshView& m, Particle& p, const Vec3& x1, double fraction, double& remaining) {
    using lagrangian::crossOF;
    using lagrangian::dotOF;
    lagrangian::TrackState& s = p.st;
    const lagrangian::Bary y0 = s.y;
    Vec3 A_a, A_b, A_c, A_d;
    lagrangian::tetGeometry(m, s, A_a, A_b, A_c, A_d);
    const Vec3 ab = A_b - A_a;
    const Vec3 ac = A_c - A_a;
    const Vec3 ad = A_d - A_a;
    const Vec3 bc = A_c - A_b;
    const Vec3 bd = A_d - A_b;
    const double detA = dotOF(ab, crossOF(ac, ad));
    const Vec3 Ta = crossOF(bd, bc), Tb = crossOF(ac, ad), Tc = crossOF(ad, ab), Td = crossOF(ab, ac);
    const double Tx1[4] = {dotOF(x1, Ta), dotOF(x1, Tb), dotOF(x1, Tc), dotOF(x1, Td)};
    const double small = fk::small(), vSmall = fk::vSmall(), vGreat = fk::vGreat();
    int iH = -1;
    double muH = detA > vSmall ? 1 / detA : vGreat;
    for (int i = 0; i < 4; ++i) {
        if (Tx1[i] < -vSmall && Tx1[i] < -std::fabs(detA) * small) {
            const double mu = -y0[i] / Tx1[i];
            if (0 <= mu && mu < muH) {
                iH = i;
                muH = mu;
            }
        }
    }
    if (iH == -1 && muH == vGreat) {
        s.stepFraction += fraction;
        remaining = 0;
        return -1;
    }
    double yH[4];
    for (int i = 0; i < 4; ++i) {
        const double v = y0[i] + muH * Tx1[i];
        yH[i] = i == iH ? 0.0 : (v > 0 ? v : 0.0);
    }
    if (iH == -1) {
        double sum = yH[0];
        sum += yH[1];
        sum += yH[2];
        sum += yH[3];
        for (double& v : yH) v /= sum;
    }
    for (int i = 0; i < 4; ++i) s.y.set(i, yH[i]);
    s.stepFraction += fraction * muH * detA;
    if (muH * detA < small || p.nTracksBehind > 0) {
        p.stepFractionBehind += (fraction != 0 ? fraction : 1) * muH * detA;
        if (p.stepFractionBehind > fk::rootSmall()) {
            p.stepFractionBehind = 0;
            p.nTracksBehind = 0;
        } else {
            ++p.nTracksBehind;
        }
    }
    remaining = iH != -1 ? 1 - muH * detA : 0;
    return iH;
}

// toFace: tracks through the tets of the cell until a mesh face is hit
// (true, `remaining` = part still to go) or the track ends (false).
// `ok` turns false when the track gets stuck or the topology breaks.
inline bool toFace(const lagrangian::TrackMeshView& m, Particle& p, const Vec3& displacement, double fraction,
                   double& remaining, bool& ok) {
    double f = 1;
    while (p.nTracksBehind < kMaxNTracksBehind) {
        double r = 0;
        const int tri = toTri(m, p, f * displacement, f * fraction, r);
        f *= r;
        if (tri == -1) {
            p.st.face = -1;
            remaining = 0;
            return false;
        }
        if (tri == 0) {
            p.st.face = p.st.tetFace;
            remaining = f;
            return true;
        }
        if (!lagrangian::changeTet(m, p.st, tri)) break;
    }
    ok = false;
    p.st.face = -1;
    remaining = 0;
    return false;
}

// toBoundary: crosses internal faces until the track ends (false) or a
// boundary face is hit (true).
inline bool toBoundary(const lagrangian::TrackMeshView& m, Particle& p, const Vec3& displacement, double fraction,
                       bool& ok) {
    double f = 1;
    while (ok) {
        double r = 0;
        const bool onF = toFace(m, p, f * displacement, f * fraction, r, ok);
        f *= r;
        if (onF && p.st.face < m.nInternalFaces) {
            lagrangian::changeCell(m, p.st);
            continue;
        }
        return onF;
    }
    return false;
}

// locate: the particle at `position` in cell `celli`; false when it ends on
// the boundary (OpenFOAM counts those as nLocateBoundaryHits).
inline bool locate(const lagrangian::TrackMesh& tm, const lagrangian::TrackMeshView& m, const Vec3& position,
                   label celli, Particle& p, bool& ok) {
    const Vec3 displacement = position - m.cellCentres[celli];
    const auto& co = tm.cellOffsets();
    const auto& cf = tm.cellFaces();
    double minF = fk::vGreat();
    label minFace = -1, minTetPt = -1;
    for (label k = co[static_cast<std::size_t>(celli)]; k < co[static_cast<std::size_t>(celli) + 1]; ++k) {
        const label face = cf[static_cast<std::size_t>(k)];
        const label n = m.faceOffsets[face + 1] - m.faceOffsets[face];
        for (label tetPt = 1; tetPt < n - 1; ++tetPt) {
            Particle q = p;
            q.st.cell = celli;
            q.st.y = lagrangian::Bary{1, 0, 0, 0};
            q.st.tetFace = face;
            q.st.tetPt = tetPt;
            q.stepFractionBehind = 0;
            q.nTracksBehind = 0;
            double r = 0;
            if (toTri(m, q, displacement, 0, r) == -1) {
                p.st = q.st;
                p.st.face = -1;
                return true;
            }
            if (r < minF) {
                minF = r;
                minFace = face;
                minTetPt = tetPt;
            }
        }
    }
    Particle q = p;
    q.st.cell = celli;
    q.st.y = lagrangian::Bary{1, 0, 0, 0};
    q.st.tetFace = minFace;
    q.st.tetPt = minTetPt;
    q.stepFractionBehind = 0;
    q.nTracksBehind = 0;
    const bool onBoundary = toBoundary(m, q, displacement, 0, ok);
    const double stepFraction = p.st.stepFraction;
    p.st = q.st;
    p.st.stepFraction = stepFraction;
    p.st.face = -1;
    return !onBoundary;
}

}  // namespace vela::utilities::tracking13
