// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The RaviPetersen unstrained laminar flame speed, shared by the v1912
// XiFoam family and OpenFOAM 14's XiFluid.
#pragma once

#include <cmath>

#include "vela/core/config.hpp"

namespace vela::solvers::detail {

// RaviPetersen: polynomials in the equivalence ratio per (equivalence-ratio
// interval, pressure point), linear in pressure between the points.
// interval(): below the first point index 0, weight 0, limit the first
// point (out of range); above the last index n - 2, weight 1, limit the
// last point; else the interval holding x and its weight.
VELA_HD inline bool rpInterval(const scalar* x, label n, scalar v, label& i, scalar& w, scalar& lim) {
    if (v < x[0]) {
        i = 0;
        w = 0;
        lim = x[0];
        return false;
    }
    if (v > x[n - 1]) {
        i = n - 2;
        w = 1;
        lim = x[n - 1];
        return false;
    }
    for (i = 0; v > x[i + 1]; ++i) {
    }
    w = (v - x[i]) / (x[i + 1] - x[i]);
    lim = v;
    return true;
}

VELA_HD inline scalar rpPoly(const scalar* c, label n, scalar x) {
    scalar xp = 1, y = 0;
    for (label i = 0; i < n; ++i) {
        y += c[i] * xp;
        xp *= x;
    }
    return y;
}

VELA_HD inline scalar rpDPoly(const scalar* c, label n, scalar x) {
    scalar xp = 1, y = 0;
    for (label i = 1; i < n; ++i) {
        y += (scalar(i) * c[i]) * xp;
        xp *= x;
    }
    return y;
}

// Su0(EqR, p, Tu): inside the equivalence-ratio range alpha(EqR) (Tu/TRef)^beta(EqR),
// outside a linear extrapolation from the range limit, clipped at 0.
VELA_HD inline scalar raviPetersenSu(const scalar* pp, label np, const scalar* eq, label neq, const scalar* A,
                                     const label* aOff, const label* aLen, const scalar* B, const label* bOff,
                                     const label* bLen, scalar TRef, scalar EqR, scalar p, scalar Tu) {
    label ie = 0, ip = 0;
    scalar we = 0, wp = 0, eLim = 0, pLim = 0;
    const bool inRange = rpInterval(eq, neq, EqR, ie, we, eLim);
    rpInterval(pp, np, p, ip, wp, pLim);
    scalar Su = 0;
    for (label k = 0; k < 2; ++k) {
        const label j = ie * np + ip + k;
        const scalar* a = A + aOff[j];
        const scalar* b = B + bOff[j];
        scalar s;
        if (inRange) {
            s = rpPoly(a, aLen[j], EqR) * std::pow(Tu / TRef, rpPoly(b, bLen[j], EqR));
        } else {
            const scalar a0 = rpPoly(a, aLen[j], eLim);
            const scalar da = rpDPoly(a, aLen[j], eLim);
            const scalar db = rpDPoly(b, bLen[j], eLim);
            const scalar tb = std::pow(Tu / TRef, rpPoly(b, bLen[j], eLim));
            const scalar v = tb * (a0 + (da + (a0 * std::log(Tu / TRef)) * db) * (EqR - eLim));
            s = v > 0 ? v : scalar(0);
        }
        Su += (1 - wp) * s;
        wp = 1 - wp;
    }
    return Su;
}

}  // namespace vela::solvers::detail
