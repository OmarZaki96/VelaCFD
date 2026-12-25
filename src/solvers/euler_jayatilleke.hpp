// OpenFOAM 13/14 compressible::alphatJayatillekeWallFunction kernels, shared
// by the multiphaseEuler wall boiling and wall condensation models.
#pragma once

#include <cmath>
#include <limits>

#include "euler_kernels.hpp"

namespace vela::solvers::euler {

// compressible::alphatJayatillekeWallFunction: P(Prat), yPlusTherm and the
// convective alphat of one face.
VELA_HD inline scalar jayP13(scalar Prat) {
    return 9.24 * (std::pow(Prat, scalar(0.75)) - 1) * (1 + 0.28 * std::exp(-0.007 * Prat));
}
VELA_HD inline scalar jayAlphat13(scalar E, scalar kappa, scalar Cmu, scalar Prt, scalar rhow, scalar nuw,
                                  scalar kappaW, scalar CpW, scalar y, scalar kc) {
    const scalar alphaw = kappaW / CpW;
    const scalar Pr = rhow * nuw / alphaw;
    const scalar Prat = Pr / Prt;
    const scalar yPlus = std::sqrt(std::sqrt(Cmu)) * y * std::sqrt(kc) / nuw;
    const scalar P = jayP13(Prat);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = 1 - 1 / (ypt * kappa * Prat);
        const scalar dypt = -f / df;
        ypt += dypt;
        if (ypt < std::numeric_limits<scalar>::min()) {
            ypt = 0;
            break;
        }
        if (absS(dypt) < scalar(0.01)) break;
    }
    if (!(yPlus > ypt)) return 0;
    const scalar Tplus = Prt * (std::log(E * yPlus) / kappa + P);
    const scalar alphaByAlphaEff = Tplus / Pr / yPlus;
    return alphaw * maxS(1 / alphaByAlphaEff - 1, scalar(0));
}

// The same with y+ given (the nut wall function's own yPlus()).
VELA_HD inline scalar jayAlphatYPlus13(scalar E, scalar kappa, scalar Prt, scalar rhow, scalar nuw, scalar kappaW,
                                       scalar CpW, scalar yPlus) {
    const scalar alphaw = kappaW / CpW;
    const scalar Pr = rhow * nuw / alphaw;
    const scalar Prat = Pr / Prt;
    const scalar P = jayP13(Prat);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = 1 - 1 / (ypt * kappa * Prat);
        const scalar dypt = -f / df;
        ypt += dypt;
        if (ypt < std::numeric_limits<scalar>::min()) {
            ypt = 0;
            break;
        }
        if (absS(dypt) < scalar(0.01)) break;
    }
    if (!(yPlus > ypt)) return 0;
    const scalar Tplus = Prt * (std::log(E * yPlus) / kappa + P);
    const scalar alphaByAlphaEff = Tplus / Pr / yPlus;
    return alphaw * maxS(1 / alphaByAlphaEff - 1, scalar(0));
}

}  // namespace vela::solvers::euler
