// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The mixed coefficients of OpenFOAM.com's externalWallHeatFluxTemperature
// for one face, shared by the single-region condition and the multi-region
// solver. Two forms:
//   v1912: radiation to the surroundings from the wall temperature (or the
//     outer surface behind the layers), added to hp and hp*Ta; relaxation
//     towards the wall temperature and a value fraction of 1; refValue 0 in
//     the flux modes.
//   later ESI releases, each from the release that changed it (esi: the
//     case's release, 0 for v1912's rules):
//     v2006: h + VSMALL; relaxation between the previous and the new
//       coefficients;
//     v2212: a linearised radiative coefficient
//       hrad = e sigma (Ta^3 + Ts^3 + Ta Ts (Ta + Ts)) with the outer surface
//       temperature Ts iterated to 1% behind the layers, then
//       hp = 1/(1/(h + hrad) + sum t/k) (v1912's radiation form before);
//     v2406: refValue 293.15 in the flux modes (0 before).
#pragma once

#include "vela/core/config.hpp"

namespace vela::fv {

struct ExternalWallFace {
    scalar refValue, refGrad, valueFraction;
};

// mode: 0 power (Qflux = Q/area), 1 flux (q), 2 coefficient (h, Ta).
// qr: the (relaxed) radiative flux on the face; kdc: kappa*deltaCoeff;
// rv0/vf0: the previous coefficients (v2412 relaxation).
VELA_HD inline ExternalWallFace externalWallFace(int esi, int mode, scalar Tp, scalar kappa, scalar kdc,
                                                 scalar Qflux, scalar q, scalar h, scalar Ta, scalar solidRes,
                                                 scalar emissivity, scalar sigma, scalar qr, scalar relaxation,
                                                 scalar rv0, scalar vf0, scalar hSmall) {
    scalar rv = 0, rg = 0, vf = 0;
    if (mode == 0 || mode == 1) {
        rg = ((mode == 0 ? Qflux : q) + qr) / kappa;
        rv = esi >= 2406 ? scalar(293.15) : scalar(0);
    } else {
        scalar hp, hpTa;
        if (esi >= 2212) {
            const scalar hc = h + hSmall;
            scalar hrad = 0;
            if (emissivity > 0) {
                const scalar eSig = emissivity * sigma;
                const scalar Ta3 = Ta * Ta * Ta;
                if (solidRes > 0) {
                    const scalar lam = hc / (hc + 1 / solidRes);
                    const scalar Ts = lam * Ta + (1 - lam) * Tp;
                    const scalar h0 = eSig * ((Ta3 + Ts * Ts * Ts) + Ta * Ts * (Ta + Ts));
                    scalar TaLam = (hc + h0) / (hc + h0 + 1 / solidRes);
                    scalar TsNew = TaLam * Ta + (1 - TaLam) * Tp;
                    scalar Tsi = Ts;
                    while ((Tsi > TsNew ? Tsi - TsNew : TsNew - Tsi) / Tsi > scalar(0.01)) {
                        Tsi = TsNew;
                        const scalar hn = eSig * ((Ta3 + Tsi * Tsi * Tsi) + Ta * Tsi * (Ta + Tsi));
                        TaLam = (hc + hn) / (hc + hn + 1 / solidRes);
                        TsNew = TaLam * Ta + (1 - TaLam) * Tp;
                    }
                    hrad = eSig * ((Ta3 + Tsi * Tsi * Tsi) + Ta * Tsi * (Ta + Tsi));
                } else {
                    hrad = eSig * ((Ta3 + Tp * Tp * Tp) + Ta * Tp * (Ta + Tp));
                }
            }
            hp = 1 / (1 / (hc + hrad) + solidRes);
            hpTa = hp * Ta;
        } else {
            hp = 1 / (1 / (h + hSmall) + solidRes);
            hpTa = hp * Ta;
            if (emissivity > 0) {
                if (solidRes > 0) {
                    const scalar lam = h / (h + 1 / solidRes);
                    const scalar Ts = lam * Tp + (1 - lam) * Ta;
                    const scalar la = (1 - lam) * Ta;
                    const scalar la4 = la * la * la * la;
                    hp += emissivity * sigma * (Ts * Ts * Ts * Ts - la4) / Tp;
                    hpTa += emissivity * sigma * (la4 + Ta * Ta * Ta * Ta);
                } else {
                    hp += emissivity * sigma * Tp * Tp * Tp;
                    hpTa += emissivity * sigma * Ta * Ta * Ta * Ta;
                }
            }
        }
        if (qr < 0) {
            const scalar hpmqr = hp - qr / Tp;
            rv = hpTa / hpmqr;
            vf = hpmqr / (hpmqr + kdc);
        } else {
            rv = (hpTa + qr) / hp;
            vf = hp / (hp + kdc);
        }
    }
    if (esi >= 2006) {
        vf = (1 - relaxation) * vf0 + relaxation * vf;
        rv = (1 - relaxation) * rv0 + relaxation * rv;
    } else {
        vf = relaxation * vf + (1 - relaxation);
        rv = relaxation * rv + (1 - relaxation) * Tp;
    }
    return {rv, rg, vf};
}

}  // namespace vela::fv
