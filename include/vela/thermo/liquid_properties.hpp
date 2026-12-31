// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Liquid properties for evaporating parcels (OpenFOAM v1912
// liquidProperties): the critical and triple-point constants of a species
// and its temperature-dependent properties as NSRDS (DIPPR) correlations.
//
// Correlation forms (T in K, p in Pa):
//   0   ((((f T + e) T + d) T + c) T + b) T + a
//   1   exp(a + b/T + c ln T + d T^e)
//   2   a T^b / (1 + c/T + d/T^2)
//   4   a + b/T + c/T^3 + d/T^8 + e/T^9
//   5   a / b^(1 + (1 - T/c)^d)
//   6   a (1 - Tr)^(b + c Tr + d Tr^2 + e Tr^3), Tr = T/Tc (Tc first)
//   7   a + b ((c/T)/sinh(c/T))^2 + d ((e/T)/cosh(e/T))^2
//   14  a^2/t + b - t (2 a c + t (a d + t (c^2/3 + t (c d/2 + d^2 t/5)))),
//       t = 1 - min(T, Tc)/Tc (Tc first)
//   API vapour diffusivity 3.6059e-3 (1.8 T)^1.75 sqrt(1/wf + 1/wa)
//       / (p (a^(1/3) + b^(1/3))^2)
//
// The species data are the NSRDS coefficient sets OpenFOAM ships; a
// `<name>Coeffs` (or a `<name> { ... }`) dictionary may override any
// constant or correlation, as in OpenFOAM.

#include <cmath>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::thermo {

struct NsrdsFunc {
    int form = 0;            // 0, 1, 2, 4, 5, 6, 7, 14
    double c[7] = {0, 0, 0, 0, 0, 0, 0};  // forms 6 and 14: c[0] = Tc; form 14: c[5] = rootVSmall

    VELA_HD double operator()(double T) const;
};

struct ApiDiffusivity {
    double a = 0, b = 0, wf = 0, wa = 0;
    double alpha = 0, beta = 0;  // sqrt(1/wf + 1/wa), (cbrt a + cbrt b)^2

    void init();
    VELA_HD double operator()(double p, double T) const;
    // Binary diffusivity in a gas of molecular weight Wa.
    VELA_HD double operator()(double p, double T, double Wa) const;
};

// One liquid species. Plain data so that device code can evaluate it.
struct LiquidProperties {
    double W = 0, Tc = 0, Pc = 0, Vc = 0, Zc = 0, Tt = 0, Pt = 0, Tb = 0, dipm = 0, omega = 0, delta = 0;
    NsrdsFunc rho, pv, hl, Cp, h, Cpg, B, mu, mug, kappa, kappag, sigma;
    ApiDiffusivity D;

    VELA_HD double rhoL(double, double T) const { return rho(T); }
    VELA_HD double pvL(double, double T) const { return pv(T); }
    VELA_HD double hlL(double, double T) const { return hl(T); }
    VELA_HD double CpL(double, double T) const { return Cp(T); }
    VELA_HD double hL(double, double T) const { return h(T); }
    VELA_HD double CpgL(double, double T) const { return Cpg(T); }
    VELA_HD double BL(double, double T) const { return B(T); }
    VELA_HD double muL(double, double T) const { return mu(T); }
    VELA_HD double mugL(double, double T) const { return mug(T); }
    VELA_HD double kappaL(double, double T) const { return kappa(T); }
    VELA_HD double kappagL(double, double T) const { return kappag(T); }
    VELA_HD double sigmaL(double, double T) const { return sigma(T); }
    VELA_HD double DL(double p, double T) const { return D(p, T); }
    VELA_HD double DL(double p, double T, double Wa) const { return D(p, T, Wa); }
    VELA_HD double alphah(double, double T) const { return kappa(T) / Cp(T); }
    // Saturation temperature at pressure p by bisection between Tt and Tc
    // (Tc at or above the critical pressure, -1 below the triple point).
    VELA_HD double pvInvert(double p) const;
};

// The built-in species (OpenFOAM liquidProperties type names).
std::vector<std::string> liquidNames();
bool isLiquid(const std::string& name);
// The species `name` with the overrides of `coeffs` (may be null).
LiquidProperties makeLiquid(const std::string& name, const io::Dictionary* coeffs = nullptr);

// liquidMixtureProperties: a `liquids` dictionary whose entries are either
// a bare species name or `name { defaultCoeffs yes; }` /
// `name { defaultCoeffs no; nameCoeffs {...} }` (or v1912's plain sub-dict
// of overrides).
struct LiquidMixture {
    std::vector<std::string> names;
    std::vector<LiquidProperties> liquids;
};

// Device view of a liquid mixture (OpenFOAM liquidMixtureProperties) with
// at most kMaxLiquids species. Per-species properties are evaluated at
// min(T, TrMax Tc_i), TrMax = 0.999; mole-fraction weights skip species
// with X_i <= SMALL (1e-15) where OpenFOAM does.
constexpr int kMaxLiquids = 8;
struct LiquidMixtureView {
    int n = 0;
    LiquidProperties p[kMaxLiquids];

    static constexpr double TrMax = 0.999;
    VELA_HD double Ti(int i, double T) const { return T < TrMax * p[i].Tc ? T : TrMax * p[i].Tc; }
    // Mole fractions from mass fractions and back.
    VELA_HD void X(const double* Y, double* X) const;
    VELA_HD void Y(const double* X, double* Y) const;
    VELA_HD double Tc(const double* X) const;   // Vc-weighted
    VELA_HD double Tpt(const double* X) const;  // X-weighted triple-point T
    VELA_HD double Tpc(const double* X) const;
    VELA_HD double W(const double* X) const;
    VELA_HD double rho(double p, double T, const double* X) const;
    VELA_HD double pv(double p, double T, const double* X) const;
    VELA_HD double hl(double p, double T, const double* X) const;
    VELA_HD double Cp(double p, double T, const double* X) const;
    VELA_HD double sigma(double p, double T, const double* X) const;
    VELA_HD double mu(double p, double T, const double* X) const;
    VELA_HD double kappa(double p, double T, const double* X) const;
    VELA_HD double D(double p, double T, const double* X) const;
    // Mixture saturation temperature: Tc(X) when p >= pv(Tc), -1 below
    // pv(Tpt), else bisection from the midpoint to 1e-4 K.
    VELA_HD double pvInvert(double p, const double* X) const;
};
LiquidMixtureView mixtureView(const LiquidMixture& m);
LiquidMixture readLiquidMixture(const io::Dictionary& liquidsDict);

// Device-callable definitions (header-only for the CUDA build).

inline VELA_HD double NsrdsFunc::operator()(double T) const {
    switch (form) {
    case 0:
        return ((((c[5] * T + c[4]) * T + c[3]) * T + c[2]) * T + c[1]) * T + c[0];
    case 1:
        return std::exp(c[0] + c[1] / T + c[2] * std::log(T) + c[3] * std::pow(T, c[4]));
    case 2:
        return c[0] * std::pow(T, c[1]) / (1.0 + c[2] / T + c[3] / (T * T));
    case 4:
        return c[0] + c[1] / T + c[2] / std::pow(T, 3) + c[3] / std::pow(T, 8) + c[4] / std::pow(T, 9);
    case 5:
        return c[0] / std::pow(c[1], 1 + std::pow(1 - T / c[2], c[3]));
    case 6: {
        const double Tr = T / c[0];
        return c[1] * std::pow(1 - Tr, ((c[5] * Tr + c[4]) * Tr + c[3]) * Tr + c[2]);
    }
    case 7: {
        const double x = (c[2] / T) / std::sinh(c[2] / T);
        const double y = (c[4] / T) / std::cosh(c[4] / T);
        return c[0] + c[1] * (x * x) + c[3] * (y * y);
    }
    case 14: {
        // c[5]: OpenFOAM's rootVSmall (0 = v1912-v2606's 1e-150).
        const double rootVSmall = c[5] != 0 ? c[5] : 1e-150;
        const double Tc = c[0], a = c[1], b = c[2], cc = c[3], d = c[4];
        const double Td = T < Tc - rootVSmall ? T : Tc - rootVSmall;
        const double t = 1.0 - Td / Tc;
        return a * a / (t + rootVSmall) + b -
               t * (2.0 * a * cc + t * (a * d + t * (cc * cc / 3.0 + t * (0.5 * cc * d + 0.2 * d * d * t))));
    }
    default:
        return 0;
    }
}

inline void ApiDiffusivity::init() {
    alpha = std::sqrt(1 / wf + 1 / wa);
    const double s = std::cbrt(a) + std::cbrt(b);
    beta = s * s;
}

inline VELA_HD double ApiDiffusivity::operator()(double p, double T) const {
    return 3.6059e-3 * std::pow(1.8 * T, 1.75) * alpha / (p * beta);
}

inline VELA_HD double ApiDiffusivity::operator()(double p, double T, double Wa) const {
    const double alphaBinary = std::sqrt(1 / wf + 1 / Wa);
    return 3.6059e-3 * std::pow(1.8 * T, 1.75) * alphaBinary / (p * beta);
}

inline VELA_HD double LiquidProperties::pvInvert(double p) const {
    if (p >= Pc) return Tc;
    if (p < Pt) return -1;
    double Thi = Tc, Tlo = Tt, T = Tb;
    while (Thi - Tlo > 1.0e-4) {
        if (pv(T) - p <= 0)
            Tlo = T;
        else
            Thi = T;
        T = (Thi + Tlo) * 0.5;
    }
    return T;
}


namespace liquid_detail {
constexpr double kSmall = 1e-15;
}

inline VELA_HD void LiquidMixtureView::X(const double* Y, double* X) const {
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        X[i] = Y[i] / p[i].W;
        sum += X[i];
    }
    for (int i = 0; i < n; ++i) X[i] /= sum;
}

inline VELA_HD void LiquidMixtureView::Y(const double* X, double* Y) const {
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        Y[i] = X[i] * p[i].W;
        sum += Y[i];
    }
    for (int i = 0; i < n; ++i) Y[i] /= sum;
}

inline VELA_HD double LiquidMixtureView::Tc(const double* X) const {
    double vTc = 0, vc = 0;
    for (int i = 0; i < n; ++i) {
        const double x1 = X[i] * p[i].Vc;
        vc += x1;
        vTc += x1 * p[i].Tc;
    }
    return vTc / vc;
}

inline VELA_HD double LiquidMixtureView::Tpt(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].Tt;
    return r;
}

inline VELA_HD double LiquidMixtureView::Tpc(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].Tc;
    return r;
}

inline VELA_HD double LiquidMixtureView::W(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].W;
    return r;
}

inline VELA_HD double LiquidMixtureView::rho(double, double T, const double* X) const {
    double sumY = 0, v = 0;
    for (int i = 0; i < n; ++i) {
        if (!(X[i] > liquid_detail::kSmall)) continue;
        const double r = p[i].rho(Ti(i, T));
        if (r > liquid_detail::kSmall) {
            const double Yi = X[i] * p[i].W;
            sumY += Yi;
            v += Yi / r;
        }
    }
    return sumY / v;
}

#define VELA_LIQ_YAVG(fn)                                      \
    double sumY = 0, r = 0;                                    \
    for (int i = 0; i < n; ++i) {                              \
        if (!(X[i] > liquid_detail::kSmall)) continue;                        \
        const double Yi = X[i] * p[i].W;                       \
        sumY += Yi;                                            \
        r += Yi * p[i].fn(Ti(i, T));                           \
    }                                                          \
    return r / sumY;

inline VELA_HD double LiquidMixtureView::pv(double, double T, const double* X) const { VELA_LIQ_YAVG(pv) }
inline VELA_HD double LiquidMixtureView::hl(double, double T, const double* X) const { VELA_LIQ_YAVG(hl) }
inline VELA_HD double LiquidMixtureView::Cp(double, double T, const double* X) const { VELA_LIQ_YAVG(Cp) }
#undef VELA_LIQ_YAVG

inline VELA_HD double LiquidMixtureView::sigma(double pc, double T, const double* X) const {
    double Xs[kMaxLiquids];
    double XsSum = 0;
    for (int i = 0; i < n; ++i) {
        Xs[i] = X[i] * p[i].pv(Ti(i, T)) / pc;
        XsSum += Xs[i];
    }
    double r = 0;
    for (int i = 0; i < n; ++i) {
        Xs[i] /= XsSum;
        if (Xs[i] > liquid_detail::kSmall) r += Xs[i] * p[i].sigma(Ti(i, T));
    }
    return r;
}

inline VELA_HD double LiquidMixtureView::mu(double, double T, const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i)
        if (X[i] > liquid_detail::kSmall) r += X[i] * std::log(p[i].mu(Ti(i, T)));
    return std::exp(r);
}

inline VELA_HD double LiquidMixtureView::kappa(double, double T, const double* X) const {
    double phi[kMaxLiquids];
    double pSum = 0;
    for (int i = 0; i < n; ++i) {
        phi[i] = X[i] * (p[i].W / p[i].rho(Ti(i, T)));
        pSum += phi[i];
    }
    for (int i = 0; i < n; ++i) phi[i] /= pSum;
    double K = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const double Kij = 2.0 / (1.0 / p[i].kappa(Ti(i, T)) + 1.0 / p[j].kappa(Ti(j, T)));
            K += phi[i] * phi[j] * Kij;
        }
    return K;
}

inline VELA_HD double LiquidMixtureView::D(double pc, double T, const double* X) const {
    double Dinv = 0;
    for (int i = 0; i < n; ++i)
        if (X[i] > liquid_detail::kSmall) Dinv += X[i] / p[i].D(pc, Ti(i, T));
    return 1.0 / Dinv;
}

inline VELA_HD double LiquidMixtureView::pvInvert(double pc, const double* X) const {
    double Thi = Tc(X), Tlo = Tpt(X);
    if (pc >= pv(pc, Thi, X)) return Thi;
    if (pc < pv(pc, Tlo, X)) return -1;
    double T = (Thi + Tlo) * 0.5;
    while (Thi - Tlo > 1.0e-4) {
        if (pv(pc, T, X) - pc <= 0.0)
            Tlo = T;
        else
            Thi = T;
        T = (Thi + Tlo) * 0.5;
    }
    return T;
}



}  // namespace vela::thermo
