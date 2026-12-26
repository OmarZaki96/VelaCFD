// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// The cavitation models of interPhaseChangeFoam (Kunz, Merkle,
// SchnerrSauer): condensation and vaporisation rates from the static
// pressure against pSat. Shared by interPhaseChangeFoam and
// overInterPhaseChangeDyMFoam.

#include <cmath>
#include <ostream>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::solvers::phase_change {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar limit01(scalar a) { return minS(maxS(a, scalar(0)), scalar(1)); }

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or
// "x x [dims] 1;".
inline scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// The cavitation model's constants, by value for device lambdas.
struct Rates {
    int model;
    scalar rho1, rho2, pSat, Cc, Cv, mc, mv, n, alphaNuc;

    // SchnerrSauer: pCoeff(p) for the limited alpha1.
    VELA_HD scalar pCoeff(scalar la, scalar p) const {
        const scalar pi = scalar(3.14159265358979323846);
        const scalar rho = la * rho1 + (scalar(1) - la) * rho2;
        const scalar rRb =
            std::pow(((scalar(4) * pi * n) / scalar(3)) * la / ((scalar(1) + alphaNuc) - la), scalar(1) / scalar(3));
        const scalar c = (scalar(3) * rho1 * rho2) * std::sqrt(scalar(2) / (scalar(3) * rho1));
        return c * rRb / (rho * std::sqrt(absS(p - pSat) + scalar(0.01) * pSat));
    }
    // mDotAlphal: condensation and vaporisation coefficients.
    VELA_HD void mDotAlphal(scalar a, scalar p, scalar& c, scalar& v) const {
        const scalar la = limit01(a);
        const scalar dp = p - pSat;
        if (model == 0) {  // Kunz
            c = mc * (la * la) * maxS(dp, scalar(0)) / maxS(dp, scalar(0.01) * pSat);
            v = mv * minS(dp, scalar(0));
        } else if (model == 1) {  // Merkle
            c = mc * maxS(dp, scalar(0));
            v = mv * minS(dp, scalar(0));
        } else {  // SchnerrSauer
            const scalar pc = pCoeff(la, p);
            c = Cc * la * pc * maxS(dp, scalar(0));
            v = Cv * ((scalar(1) + alphaNuc) - la) * pc * minS(dp, scalar(0));
        }
    }
    // mDotP.
    VELA_HD void mDotP(scalar a, scalar p, scalar& c, scalar& v) const {
        const scalar la = limit01(a);
        const scalar dp = p - pSat;
        const scalar pos0 = dp >= 0 ? scalar(1) : scalar(0);
        const scalar neg = dp < 0 ? scalar(1) : scalar(0);
        if (model == 0) {
            c = mc * (la * la) * (scalar(1) - la) * pos0 / maxS(dp, scalar(0.01) * pSat);
            v = (-mv) * la * neg;
        } else if (model == 1) {
            c = mc * (scalar(1) - la) * pos0;
            v = (-mv) * la * neg;
        } else {
            const scalar ap = la * pCoeff(la, p);
            c = Cc * (scalar(1) - la) * pos0 * ap;
            v = (-Cv) * ((scalar(1) + alphaNuc) - la) * neg * ap;
        }
    }
};

inline Rates makeRates(int model, scalar rho1, scalar rho2, scalar pSat, scalar Cc, scalar Cv, scalar mc, scalar mv,
                       scalar n, scalar dNuc) {
    const scalar pi = scalar(3.14159265358979323846);
    const scalar Vnuc = n * pi * (dNuc * dNuc * dNuc) / scalar(6);
    return Rates{model, rho1, rho2, pSat, Cc, Cv, mc, mv, n, Vnuc / (scalar(1) + Vnuc)};
}

// The model and its coefficients from transportProperties
// (phaseChangeTwoPhaseMixture, pSat, <model>Coeffs). model: 0 Kunz,
// 1 Merkle, 2 SchnerrSauer.
struct Params {
    int model = 2;
    scalar pSat = 0, Cc = 0, Cv = 0, mc = 0, mv = 0, n = 0, dNuc = 0;
    Rates rates(scalar rho1, scalar rho2) const { return makeRates(model, rho1, rho2, pSat, Cc, Cv, mc, mv, n, dNuc); }
};

inline Params readParams(const io::Dictionary& d, const std::string& file, scalar rho1, scalar rho2,
                         std::ostream& log) {
    Params p;
    const std::string type = d.get<std::string>("phaseChangeTwoPhaseMixture");
    if (type == "Kunz") {
        p.model = 0;
    } else if (type == "Merkle") {
        p.model = 1;
    } else if (type == "SchnerrSauer") {
        p.model = 2;
    } else {
        io::refuse("phaseChangeTwoPhaseMixture",
                   file + ": phase change model " + type + " is not implemented (Kunz, Merkle, SchnerrSauer)");
    }
    log << "Selecting phaseChange model " << type << "\n";
    p.pSat = entryValue(d, "pSat");
    // optionalSubDict(type + "Coeffs"). The other models' coefficient
    // dictionaries are ignored, as OpenFOAM does.
    for (const char* m : {"Kunz", "Merkle", "SchnerrSauer"}) {
        if (const io::Dictionary* o = d.findDict(std::string(m) + "Coeffs"))
            for (const io::Entry* e : o->entries()) e->markUsed();
    }
    const io::Dictionary* cd = d.findDict(type + "Coeffs");
    const io::Dictionary& c = cd ? *cd : d;
    p.Cc = entryValue(c, "Cc");
    p.Cv = entryValue(c, "Cv");
    if (p.model == 2) {
        p.n = entryValue(c, "n");
        p.dNuc = entryValue(c, "dNuc");
    } else {
        const scalar UInf = entryValue(c, "UInf"), tInf = entryValue(c, "tInf");
        if (p.model == 0) {
            p.mc = p.Cc * rho2 / tInf;
            p.mv = p.Cv * rho2 / (scalar(0.5) * rho1 * (UInf * UInf) * tInf);
        } else {
            p.mc = p.Cc / (scalar(0.5) * (UInf * UInf) * tInf);
            p.mv = p.Cv * rho1 / (scalar(0.5) * (UInf * UInf) * tInf * rho2);
        }
    }
    return p;
}

}  // namespace vela::solvers::phase_change
