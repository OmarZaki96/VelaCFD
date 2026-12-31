// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Thermophysical models of a single-component fluid (OpenFOAM's
// hePsiThermo / heRhoThermo with pureMixture), read from
// constant/thermophysicalProperties:
//
//   type             hePsiThermo | heRhoThermo | heSolidThermo | heheuPsiThermo
//   mixture          pureMixture | multiComponentMixture | reactingMixture
//                    (heheuPsiThermo: homogeneousMixture | inhomogeneousMixture)
//   transport        const | sutherland | polynomial | constIso (solids)
//   thermo           hConst | eConst | hRefConst | eRefConst | janaf | hPolynomial
//   equationOfState  perfectGas | rhoConst | incompressiblePerfectGas |
//                    perfectFluid | rPolynomial | icoPolynomial
//   specie           specie
//   energy           sensibleEnthalpy | sensibleInternalEnergy |
//                    absoluteEnthalpy (heheuPsiThermo)
//
// The thermodynamic relations are device functions of a small value type
// (ThermoProperties), so every cell and boundary face is evaluated in a
// kernel. The fields (T, he, psi, mu, alpha and, for heRhoThermo, rho) live
// on the device; temperature follows from the energy by the same Newton
// iteration as OpenFOAM's species::thermo::T (relative tolerance 1e-4).

#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::thermo {

// Physical constants as OpenFOAM's etc/controlDict (SI): RR = 1000 NA k.
inline constexpr double kAvogadro = 6.0221417930e+23;
inline constexpr double kAvogadroFoundation = 6.02214e+23;
inline constexpr double kBoltzmann = 1.38065e-23;
double universalGasConstant();  // J/(kmol K)

VELA_HD inline scalar thermoSqrt(scalar x) {
#if defined(__CUDA_ARCH__)
    return sqrt(x);
#else
    return std::sqrt(x);
#endif
}

// Properties of one specie (the pure mixture): all relations of the
// selected transport / thermo / equation of state / energy combination.
struct ThermoProperties {
    enum Energy : int { sensibleEnthalpy = 0, sensibleInternalEnergy = 1, absoluteEnthalpy = 2 };
    enum Capacity : int {
        hConst = 0,
        eConst = 1,
        janaf = 2,
        hPolynomial = 3,
        liquidCapacity = 4,
        hTabulated = 5,
        hTabulated13 = 6
    };
    enum Transport : int {
        constTransport = 0,
        sutherland = 1,
        constIso = 2,
        polynomial = 3,
        WLF = 4,
        liquidTransport = 5,
        tabulatedTransport = 6,
        tabulated13 = 7  // OpenFOAM 13 tabulated (uniform p-T tables)
    };
    enum EquationOfState : int {
        perfectGas = 0,
        rhoConst = 1,
        incompressiblePerfectGas = 2,
        perfectFluid = 3,
        rPolynomial = 4,
        icoPolynomial = 5,
        Boussinesq = 6,
        adiabaticPerfectFluid = 7,
        PengRobinsonGas = 8,
        liquid = 9,
        icoTabulated = 10,
        rhoTabulated = 11
    };
    static constexpr int kPoly = 8;               // coefficients of the <8> polynomials
    static constexpr scalar kPstd = scalar(1e5);  // standard pressure [Pa]

    int energy = sensibleEnthalpy;
    int capacity = hConst;
    int transport = constTransport;
    int eos = perfectGas;
    scalar R = 0;   // specific gas constant RR/W [J/(kg K)]
    scalar W = 0;   // molecular weight [kg/kmol] (species of a mixture)
    scalar RR = 0;  // universal gas constant [J/(kmol K)] (species of a mixture)
    scalar c = 0;   // Cp (hConst) or Cv (eConst) [J/(kg K)]
    // hRefConst / eRefConst: the energy is c (T - Tref) + heRef (Href or
    // Eref); hConst / eConst have Tref = heRef = 0.
    scalar Tref = 0;
    scalar heRef = 0;
    scalar Hf = 0;   // heat of formation [J/kg]
    scalar mu0 = 0;  // const: dynamic viscosity; WLF: mu at Tr [kg/(m s)]
    scalar rPr = 1;  // const, WLF: 1/Pr
    // WLF: mu = mu0 exp(-C1 (T - Tr)/(C2 + T - Tr)).
    scalar Tr = 0, C1 = 0, C2 = 0;
    scalar As = 0;    // sutherland coefficient
    scalar Ts = 0;    // sutherland temperature [K]
    scalar rho0 = 0;  // rhoConst density, perfectFluid reference density [kg/m^3]
    scalar pRef = 0;  // incompressiblePerfectGas reference pressure [Pa]
    // Boussinesq rho = rho0 (1 - beta (T - T0)); adiabaticPerfectFluid
    // rho = rho0 ((p + B)/(p0 + B))^(1/gammaEos).
    scalar T0 = 0, beta = 0;
    scalar p0 = 0, gammaEos = 1, Beos = 0;
    // PengRobinsonGas: critical temperature and pressure, acentric factor.
    scalar Tc = 0, Pc = 0, omega = 0;
    // OpenFOAM 13's equations of state add their enthalpy departure to H
    // (rhoConst, icoPolynomial, Boussinesq: p/rho; incompressiblePerfectGas:
    // (p - pRef)/rho; perfectFluid: p/rho(p, T) - Pstd/rho(Pstd, T)), and
    // perfectFluid's to Cp, and incompressiblePerfectGas has Cp - Cv = R;
    // v1912's add none.
    bool foundationEosH = false;
    scalar kappa0 = 0;  // constIso (solids), constTransport with constKappa: thermal conductivity [W/(m K)]
    // constTransport given a constant kappa instead of Pr (OpenFOAM 14).
    bool constKappa = false;

    // rPolynomial coefficients C0..C4.
    scalar C[5] = {0, 0, 0, 0, 0};
    // janaf: NASA 7-coefficient polynomials, times R (per unit mass, as
    // OpenFOAM stores them), below (lo) and above (hi) Tcommon, and the
    // valid range [Tlow, Thigh] the temperature is clamped to.
    scalar lo[7] = {0, 0, 0, 0, 0, 0, 0};
    scalar hi[7] = {0, 0, 0, 0, 0, 0, 0};
    scalar Tlow = 0, Thigh = 0, Tcommon = 0;

    VELA_HD const scalar* janafCoeffs(scalar T) const { return T < Tcommon ? lo : hi; }
    // janaf: Cp, absolute enthalpy and the enthalpy at standard temperature
    // (Hc, subtracted to give the sensible enthalpy).
    VELA_HD scalar janafCp(scalar T) const {
        const scalar* a = janafCoeffs(T);
        return (((a[4] * T + a[3]) * T + a[2]) * T + a[1]) * T + a[0];
    }
    VELA_HD scalar janafHa(scalar T) const {
        const scalar* a = janafCoeffs(T);
        return ((((a[4] / scalar(5) * T + a[3] / scalar(4)) * T + a[2] / scalar(3)) * T + a[1] / scalar(2)) * T +
                a[0]) *
                   T +
               a[5];
    }
    VELA_HD scalar janafHc() const {
        const scalar Ts = scalar(298.15);
        const scalar* a = lo;
        return ((((a[4] / scalar(5) * Ts + a[3] / scalar(4)) * Ts + a[2] / scalar(3)) * Ts + a[1] / scalar(2)) * Ts +
                a[0]) *
                   Ts +
               a[5];
    }
    // OpenFOAM 13's uniform (p, T) tables (Function2s::UniformTable):
    // values v[ix n + iy] on low + i delta, bilinear in p then T. Outside
    // the table OpenFOAM stops; here the end intervals extrapolate.
    struct Table2 {
        const scalar* v = nullptr;
        scalar x0 = 0, y0 = 0, dx = 1, dy = 1;
        int m = 0, n = 0;
        VELA_HD void cell(scalar x, scalar y, int& ix, int& iy) const {
            const scalar ndx = (x - x0) / dx, ndy = (y - y0) / dy;
            ix = static_cast<int>(ndx);
            iy = static_cast<int>(ndy);
            ix = ndx < 0 ? 0 : (ix > m - 2 ? m - 2 : ix);
            iy = ndy < 0 ? 0 : (iy > n - 2 ? n - 2 : iy);
        }
        VELA_HD scalar at(int i, int j) const { return v[i * n + j]; }
        VELA_HD scalar value(scalar x, scalar y) const {
            int ix, iy;
            cell(x, y, ix, iy);
            const scalar xi = x0 + ix * dx;
            const scalar lx = (x - xi) / dx;
            const scalar fxi = at(ix, iy) + lx * (at(ix + 1, iy) - at(ix, iy));
            const scalar fxi1 = at(ix, iy + 1) + lx * (at(ix + 1, iy + 1) - at(ix, iy + 1));
            const scalar yi = y0 + iy * dy;
            const scalar ly = (y - yi) / dy;
            return fxi + ly * (fxi1 - fxi);
        }
        VELA_HD scalar dfdx(scalar x, scalar y) const {
            int ix, iy;
            cell(x, y, ix, iy);
            const scalar a = (at(ix + 1, iy) - at(ix, iy)) / dx;
            const scalar b = (at(ix + 1, iy + 1) - at(ix, iy + 1)) / dx;
            const scalar yi = y0 + iy * dy;
            const scalar ly = (y - yi) / dy;
            return a + ly * (b - a);
        }
    };
    // rhoTabulated rho; hTabulated13 hs, Cp, Cv; tabulated13 transport mu, kappa.
    Table2 tRho, tHs, tCp, tCv, tMu, tKappa;

    // The temperature clamped to the valid range (janaf; others: as is).
    VELA_HD scalar limit(scalar T) const {
        if (capacity != janaf || (T >= Tlow && T <= Thigh)) return T;
        return T < Tlow ? Tlow : T > Thigh ? Thigh : T;  // (NaN stays NaN)
    }

    // Polynomials in T: icoPolynomial rho, hPolynomial Cp and its integral
    // hs (offset so that hs(Tstd) = Hf), polynomial transport mu and kappa.
    scalar rhoC[kPoly] = {};
    scalar CpC[kPoly] = {};
    scalar hC[kPoly + 1] = {};
    scalar muC[kPoly] = {};
    scalar kappaC[kPoly] = {};

    // liquidProperties (OpenFOAM Foundation `properties liquid`): NSRDS
    // functions of T, each packed as {form, c0..c5} into a coefficient
    // array the liquid does not otherwise use: rho in rhoC, Cp in CpC, h in
    // hC, mu in muC, kappa in kappaC, sigma in lo. Hf holds h(Tstd).
    VELA_HD static scalar nsrds(const scalar* a, scalar T) {
        NsrdsFunc f;
        f.form = static_cast<int>(a[0]);
        for (int i = 0; i < 6; ++i) f.c[i] = static_cast<double>(a[i + 1]);
        return static_cast<scalar>(f(static_cast<double>(T)));
    }
    VELA_HD scalar liquidSigma(scalar T) const { return nsrds(lo, T); }
    // v1912 liquidThermo (thermophysicalPropertiesSelector<liquidProperties>):
    // hs = ha = h(T) without the h(Tstd) offset (Hf 0) and es = hs - p/rho;
    // OpenFOAM Foundation (0) has es = hs.
    int liquidEsPv = 0;

    // OpenFOAM's nonUniformTable (icoTabulated rho, hTabulated Cp, tabulated
    // mu and kappa): the temperatures of table k in tabT[k] (at most kPoly
    // rows), its values in rhoC, CpC, muC or kappaC; hTabulated keeps the
    // integral of Cp at the rows in hC (zero at Tstd). tabDT: 0.9 times the
    // smallest row spacing, the step of OpenFOAM's jump table.
    enum Table : int { tabRho = 0, tabCp = 1, tabMu = 2, tabKappa = 3 };
    scalar tabT[4][kPoly] = {};
    int tabN[4] = {0, 0, 0, 0};
    scalar tabDT[4] = {0, 0, 0, 0};
    // nonUniformTable::index: the jump-table entry of T's slot (the last row
    // below the slot's start), then one row on if T is past the next one.
    VELA_HD int tabIndex(int k, scalar T) const {
        const scalar* x = tabT[k];
        const int n = tabN[k];
        const scalar Tmin = x[0], Tmax = x[n - 1], dT = tabDT[k];
        scalar nd = 0;
        if (T > Tmin && T < Tmax) {
            nd = (T - Tmin) / dT;
        } else if (T > Tmax) {
            nd = (Tmax - Tmin) / dT;
        }
        const long j = static_cast<long>(nd);
        const scalar Tj = Tmin + static_cast<scalar>(j) * dT;
        int i = 0;
        for (int m = 1; m <= n - 2; ++m)
            if (Tj > x[m]) i = m;
        if (i < n - 1 && T > x[i + 1]) ++i;
        return i < n - 2 ? i : n - 2;  // past the last row OpenFOAM reads beyond its table
    }
    // nonUniformTable::f: linear in the row's interval (extrapolated past the
    // ends).
    VELA_HD scalar tabF(int k, const scalar* y, scalar T) const {
        const int i = tabIndex(k, T);
        const scalar Ti = tabT[k][i];
        const scalar lambda = (T - Ti) / (tabT[k][i + 1] - Ti);
        return y[i] + lambda * (y[i + 1] - y[i]);
    }
    // integratedNonUniformTable::intfdT of the Cp table.
    VELA_HD scalar tabIntCp(scalar T) const {
        const int i = tabIndex(tabCp, T);
        const scalar Ti = tabT[tabCp][i];
        const scalar fi = CpC[i];
        const scalar dT = T - Ti;
        const scalar lambda = dT / (tabT[tabCp][i + 1] - Ti);
        return hC[i] + (fi + scalar(0.5) * lambda * (CpC[i + 1] - fi)) * dT;
    }

    // c0 + c1 x + c2 x^2 + ... summed in order, the powers by repeated
    // multiplication (OpenFOAM's Polynomial::value).
    template <int N>
    VELA_HD static scalar poly(const scalar (&c)[N], scalar x) {
        scalar v = c[0], px = 1;
        for (int i = 1; i < N; ++i) {
            px *= x;
            v += c[i] * px;
        }
        return v;
    }

    // perfectGas rho = p/(R T); rhoConst rho = rho0; incompressiblePerfectGas
    // rho = pRef/(R T); perfectFluid rho = rho0 + p/(R T) (R its own
    // constant); rPolynomial 1/rho = C0 + C1 T + C2 T^2 - C3 p - C4 p T.
    // Boussinesq rho = rho0 (1 - beta (T - T0)) (psi = 0); adiabaticPerfectFluid
    // rho = rho0 ((p + B)/(p0 + B))^(1/gamma), psi its derivative.
    // rhoConst, incompressiblePerfectGas, rPolynomial, Boussinesq and
    // adiabaticPerfectFluid have Cp - Cv = 0,
    // the first two psi = 0; none adds to H and E (OpenFOAM's equations of
    // state).
    // PengRobinsonGas (OpenFOAM v1912's formulas): the compressibility Z,
    // the largest real root of the cubic, and the departure functions of
    // H, Cp and Cp - Cv added to the thermo.
    VELA_HD scalar prKappa() const {
        return scalar(0.37464) + scalar(1.54226) * omega - scalar(0.26992) * (omega * omega);
    }
    VELA_HD scalar prZ(scalar p, scalar T) const {
        const scalar Tr_ = T / Tc;
        const scalar a = scalar(0.45724) * ((RR * Tc) * (RR * Tc)) / Pc;
        const scalar b = scalar(0.07780) * RR * Tc / Pc;
        const scalar kap = prKappa();
        const scalar s1 = 1 + kap * (1 - std::sqrt(Tr_));
        const scalar alpha = s1 * s1;
        const scalar A = a * alpha * p / ((RR * T) * (RR * T));
        const scalar B = b * p / (RR * T);
        const scalar a2 = B - 1;
        const scalar a1 = A - 2 * B - 3 * (B * B);
        const scalar a0 = -A * B + (B * B) + (B * B * B);
        const scalar Q = (3 * a1 - a2 * a2) / scalar(9.0);
        const scalar Rl = (9 * a2 * a1 - 27 * a0 - 2 * a2 * a2 * a2) / scalar(54.0);
        const scalar Q3 = Q * Q * Q;
        const scalar D = Q3 + Rl * Rl;
        if (D <= 0) {
            const scalar pi = scalar(3.14159265358979323846);
            const scalar th = std::acos(Rl / std::sqrt(-Q3));
            const scalar qm = 2 * std::sqrt(-Q);
            const scalar r1 = qm * std::cos(th / scalar(3.0)) - a2 / scalar(3.0);
            const scalar r2 = qm * std::cos((th + 2 * pi) / scalar(3.0)) - a2 / scalar(3.0);
            const scalar r3 = qm * std::cos((th + 4 * pi) / scalar(3.0)) - a2 / scalar(3.0);
            const scalar m23 = r2 > r3 ? r2 : r3;
            return r1 > m23 ? r1 : m23;
        }
        const scalar D05 = std::sqrt(D);
        const scalar S = std::cbrt(Rl + D05);
        const scalar d = Rl - D05;
        const scalar Tl = D05 > Rl ? -std::cbrt(d < 0 ? -d : d) : std::cbrt(d);
        return S + Tl - a2 / scalar(3.0);
    }
    // Departure of H [J/kg] (0 for the other equations of state).
    VELA_HD scalar eosH(scalar p, scalar T) const {
        if (foundationEosH) {
            if (eos == rhoConst || eos == icoPolynomial || eos == Boussinesq) return p / rho(p, T);
            if (eos == incompressiblePerfectGas) return (p - pRef) / rho(p, T);
            if (eos == perfectFluid) return p / rho(p, T) - scalar(1e5) / rho(scalar(1e5), T);
        }
        if (eos == icoTabulated) return p / rho(p, T);
        if (eos != PengRobinsonGas) return scalar(0);
        const scalar Pr_ = p / Pc;
        const scalar Tr_ = T / Tc;
        const scalar B = scalar(0.07780) * Pr_ / Tr_;
        const scalar kap = prKappa();
        const scalar s1 = 1 + kap * (1 - std::sqrt(Tr_));
        const scalar alpha = s1 * s1;
        const scalar Z = prZ(p, T);
        return R * Tc *
               (Tr_ * (Z - 1) - scalar(2.078) * (1 + kap) * std::sqrt(alpha) *
                                    std::log((Z + scalar(2.414) * B) / (Z - scalar(0.414) * B)));
    }
    // Departure of Cp [J/(kg K)].
    VELA_HD scalar eosCp(scalar p, scalar T) const {
        if (foundationEosH && eos == perfectFluid) {
            const scalar a = p / (rho(p, T) * T), b = kPstd / (rho(kPstd, T) * T);
            return (a * a) / R - (b * b) / R;
        }
        if (eos != PengRobinsonGas) return scalar(0);
        const scalar Tr_ = T / Tc;
        const scalar a = scalar(0.45724) * ((RR * Tc) * (RR * Tc)) / Pc;
        const scalar b = scalar(0.07780) * RR * Tc / Pc;
        const scalar kap = prKappa();
        const scalar s1 = 1 + kap * (1 - std::sqrt(Tr_));
        const scalar alpha = s1 * s1;
        const scalar A = a * alpha * p / ((RR * T) * (RR * T));
        const scalar B = b * p / (RR * T);
        const scalar Z = prZ(p, T);
        const scalar ap = kap * a * (kap / Tc - (1 + kap) / std::sqrt(T * Tc));
        const scalar app = kap * a * (1 + kap) / (2 * std::sqrt((T * T * T) * Tc));
        const scalar M = ((Z * Z) + 2 * B * Z - (B * B)) / (Z - B);
        const scalar N = ap * B / (b * RR);
        const scalar root2 = std::sqrt(scalar(2.0));
        return (app * (T / (2 * root2 * b)) * std::log((Z + (root2 + 1) * B) / (Z - (root2 - 1) * B)) +
                RR * ((M - N) * (M - N)) / ((M * M) - 2 * A * (Z + B)) - RR) /
               W;
    }
    VELA_HD scalar prCpMCv(scalar p, scalar T) const {
        const scalar Tr_ = T / Tc;
        const scalar a = scalar(0.45724) * ((RR * Tc) * (RR * Tc)) / Pc;
        const scalar b = scalar(0.07780) * RR * Tc / Pc;
        const scalar kap = prKappa();
        const scalar s1 = 1 + kap * (1 - std::sqrt(Tr_));
        const scalar alpha = s1 * s1;
        const scalar A = alpha * a * p / ((RR * T) * (RR * T));
        const scalar B = b * p / (RR * T);
        const scalar Z = prZ(p, T);
        const scalar ap = kap * a * (kap / Tc - (1 + kap) / std::sqrt(T * Tc));
        const scalar M = ((Z * Z) + 2 * B * Z - (B * B)) / (Z - B);
        const scalar N = ap * B / (b * RR);
        return R * ((M - N) * (M - N)) / ((M * M) - 2 * A * (Z + B));
    }

    VELA_HD scalar rho(scalar p, scalar T) const {
        if (eos == rPolynomial) return scalar(1) / (C[0] + (C[1] + C[2] * T - C[4] * p) * T - C[3] * p);
        if (eos == rhoTabulated) return tRho.value(p, T);
        if (eos == liquid) return nsrds(rhoC, T);
        if (eos == icoPolynomial) return poly(rhoC, T);
        if (eos == icoTabulated) return tabF(tabRho, rhoC, T);
        if (eos == Boussinesq) return rho0 * (scalar(1) - beta * (T - T0));
        if (eos == PengRobinsonGas) return p / (prZ(p, T) * R * T);
        if (eos == adiabaticPerfectFluid) return rho0 * std::pow((p + Beos) / (p0 + Beos), scalar(1) / gammaEos);
        return eos == perfectGas     ? p / (R * T)
               : eos == rhoConst     ? rho0
               : eos == perfectFluid ? rho0 + p / (R * T)
                                     : pRef / (R * T);
    }
    VELA_HD scalar psi(scalar p, scalar T) const {
        if (eos == rPolynomial) {
            const scalar r = rho(p, T);
            return (r * r) * (C[3] + C[4] * T);
        }
        if (eos == PengRobinsonGas) return scalar(1) / (prZ(p, T) * R * T);
        if (eos == rhoTabulated) return tRho.dfdx(p, T);
        if (eos == adiabaticPerfectFluid)
            return (rho0 / (gammaEos * (p0 + Beos))) *
                   std::pow((p + Beos) / (p0 + Beos), scalar(1) / gammaEos - scalar(1));
        return eos == perfectGas || eos == perfectFluid ? scalar(1) / (R * T) : scalar(0);
    }
    VELA_HD scalar CpMCv(scalar p, scalar T) const {
        if (capacity == hTabulated13) return tCp.value(p, T) - tCv.value(p, T);
        if (eos == PengRobinsonGas) return prCpMCv(p, T);
        if (eos == perfectFluid) {
            const scalar r = rho(p, T);
            const scalar x = p / (r * R * T);
            return R * (x * x);
        }
        return eos == perfectGas || (foundationEosH && eos == incompressiblePerfectGas) ? R : scalar(0);
    }

    // hConst (Cp given) / eConst (Cv given) / hPolynomial (Cp(T) given),
    // with OpenFOAM's H <-> E conversions through the equation of state.
    // janaf and hPolynomial (Cp polynomials) behave as hConst: E = H - p/rho.
    VELA_HD scalar Cv(scalar p, scalar T) const {
        return capacity == eConst ? c : capacity == hTabulated13 ? tCv.value(p, T) : Cp(p, T) - CpMCv(p, T);
    }
    VELA_HD scalar Cp(scalar p, scalar T) const {
        return capacity == hConst           ? c + eosCp(p, T)
               : capacity == hTabulated13   ? tCp.value(p, T)
               : capacity == liquidCapacity ? nsrds(CpC, T)
               : capacity == janaf          ? janafCp(T) + eosCp(p, T)
               : capacity == hPolynomial    ? poly(CpC, T) + eosCp(p, T)
               : capacity == hTabulated     ? tabF(tabCp, CpC, T) + eosCp(p, T)
                                            : c + CpMCv(p, T);
    }
    VELA_HD scalar Hs(scalar p, scalar T) const {
        return capacity == hConst           ? (c * (T - Tref) + heRef) + eosH(p, T)
               : capacity == hTabulated13   ? tHs.value(p, T)
               : capacity == liquidCapacity ? nsrds(hC, T) - Hf
               : capacity == janaf          ? (janafHa(T) + eosH(p, T)) - janafHc()
               : capacity == hPolynomial    ? (poly(hC, T) + eosH(p, T)) - Hf
               : capacity == hTabulated     ? tabIntCp(T) + eosH(p, T)
                                            : (c * (T - Tref) + heRef) + p / rho(p, T);
    }
    VELA_HD scalar Es(scalar p, scalar T) const {
        // OpenFOAM Foundation's liquidProperties: es = hs; v1912's: hs - p/rho.
        return capacity == eConst           ? c * (T - Tref) + heRef
               : capacity == liquidCapacity ? (liquidEsPv ? Hs(p, T) - p / rho(p, T) : Hs(p, T))
                                            : Hs(p, T) - p / rho(p, T);
    }
    // Absolute enthalpy: the sensible enthalpy plus the heat of formation
    // (eConst: (Es + Hf) + p/rho; janaf and hPolynomial: their polynomials).
    VELA_HD scalar Ha(scalar p, scalar T) const {
        return capacity == janaf            ? janafHa(T) + eosH(p, T)
               : capacity == liquidCapacity ? nsrds(hC, T)
               : capacity == hPolynomial    ? poly(hC, T) + eosH(p, T)
               : capacity == eConst         ? ((c * (T - Tref) + heRef) + Hf) + p / rho(p, T)
                                            : Hs(p, T) + Hf;
    }
    VELA_HD scalar gamma(scalar p, scalar T) const {
        if (capacity == hTabulated13) return tCp.value(p, T) / tCv.value(p, T);
        const scalar cp = Cp(p, T);
        return cp / (cp - CpMCv(p, T));
    }

    // Energy variable (sensibleEnthalpy: h = Hs, sensibleInternalEnergy: e =
    // Es, absoluteEnthalpy: ha = Ha).
    VELA_HD scalar HE(scalar p, scalar T) const {
        return energy == sensibleEnthalpy ? Hs(p, T) : energy == absoluteEnthalpy ? Ha(p, T) : Es(p, T);
    }
    // Heat capacity of the energy variable (Cp for h and ha, Cv for e).
    VELA_HD scalar Cpv(scalar p, scalar T) const { return energy == sensibleInternalEnergy ? Cv(p, T) : Cp(p, T); }
    VELA_HD scalar CpByCpv(scalar p, scalar T) const {
        return energy == sensibleInternalEnergy ? gamma(p, T) : scalar(1);
    }

    // Transport.
    VELA_HD scalar mu(scalar p, scalar T) const {
        if (transport == constIso) return scalar(0);
        if (transport == polynomial) return poly(muC, T);
        if (transport == tabulatedTransport) return tabF(tabMu, muC, T);
        if (transport == liquidTransport) return nsrds(muC, T);
        if (transport == tabulated13) return tMu.value(p, T);
        if (transport == WLF) return mu0 * std::exp(-C1 * (T - Tr) / (C2 + T - Tr));
        return transport == constTransport ? mu0 : As * thermoSqrt(T) / (scalar(1) + Ts / T);
    }
    VELA_HD scalar kappa(scalar p, scalar T) const {
        if (transport == constIso) return kappa0;
        if (transport == polynomial) return poly(kappaC, T);
        if (transport == tabulatedTransport) return tabF(tabKappa, kappaC, T);
        if (transport == liquidTransport) return nsrds(kappaC, T);
        if (transport == tabulated13) return tKappa.value(p, T);
        if (transport == constTransport && constKappa) return kappa0;
        if (transport == constTransport || transport == WLF) return Cp(p, T) * mu(p, T) * rPr;
        const scalar cv = Cv(p, T);
        return mu(p, T) * cv * (scalar(1.32) + scalar(1.77) * R / cv);
    }
    // Thermal diffusivity of enthalpy kappa/Cp [kg/(m s)].
    VELA_HD scalar alphah(scalar p, scalar T) const {
        return (transport == constTransport && !constKappa) || transport == WLF ? mu(p, T) * rPr
                                                                                : kappa(p, T) / Cp(p, T);
    }

    // Temperature from the energy, Newton iteration from T0 (OpenFOAM
    // species::thermo::T with tol 1e-4 and at most 100 iterations). Returns
    // a negative value if the iteration does not converge or gives NaN.
    VELA_HD scalar THE(scalar he, scalar p, scalar T0) const {
        if (T0 < 0) return scalar(-1);
        scalar Test = T0, Tnew = T0;
        const scalar Ttol = T0 * scalar(1e-4);
        int iter = 0;
        do {
            Test = Tnew;
            Tnew = limit(Test - (HE(p, Test) - he) / Cpv(p, Test));
            if (iter++ > 100) return scalar(-1);
        } while ((Tnew - Test > 0 ? Tnew - Test : Test - Tnew) > Ttol);
        if (!(Tnew - Tnew == 0)) return scalar(-1);
        return Tnew;
    }
};

// OpenFOAM's += of two weighted species (the mixture m with mass fraction
// Ym, and s with Ys): specie (molecular weight), janaf (coefficients and
// range), hPolynomial (Hf, Cp and h polynomials), hConst / eConst (Cp or
// Cv, Hf), the equation of state (icoPolynomial rho polynomial, rhoConst
// rho, incompressiblePerfectGas pRef, Boussinesq rho0, T0, beta) and the
// transport (sutherland As, Ts; const mu, 1/Pr;
// polynomial mu, kappa), each weighted with the accumulated mass fraction.
VELA_HD inline void mixAdd(ThermoProperties& m, scalar& Ym, const ThermoProperties& s, scalar Ys) {
    constexpr scalar small = scalar(1e-15);
    const scalar Y1 = Ym;
    // specie::operator+=
    const scalar sumY = Ym + Ys;
    if ((sumY < 0 ? -sumY : sumY) > small) m.W = sumY / (Ym / m.W + Ys / s.W);
    Ym = sumY;
    if ((Ym < 0 ? -Ym : Ym) > small) {
        const scalar a = Y1 / Ym, b = Ys / Ym;
        // The equations of state: perfectFluid (R, rho0), rhoConst (rho),
        // incompressiblePerfectGas (pRef); icoPolynomial and Boussinesq
        // below; perfectGas has nothing to mix.
        if (m.eos == ThermoProperties::perfectFluid) {
            m.R = scalar(1) / (a / m.R + b / s.R);
            m.rho0 = a * m.rho0 + b * s.rho0;
        } else if (m.eos == ThermoProperties::rhoConst) {
            // OpenFOAM 13 mixes the densities harmonically (v1912 by mass).
            m.rho0 = m.foundationEosH ? scalar(1) / (a / m.rho0 + b / s.rho0) : a * m.rho0 + b * s.rho0;
        } else if (m.eos == ThermoProperties::incompressiblePerfectGas) {
            m.pRef = a * m.pRef + b * s.pRef;
        } else if (m.eos == ThermoProperties::rPolynomial) {
            // rPolynomial::operator+= (OpenFOAM 13 coefficient mixture)
            for (int j = 0; j < 5; ++j) m.C[j] = a * m.C[j] + b * s.C[j];
        } else if (m.eos == ThermoProperties::Boussinesq) {
            m.rho0 = a * m.rho0 + b * s.rho0;
            m.T0 = a * m.T0 + b * s.T0;
            m.beta = a * m.beta + b * s.beta;
        }
        if (m.capacity == ThermoProperties::janaf) {
            // janafThermo::operator+=
            m.Tlow = m.Tlow > s.Tlow ? m.Tlow : s.Tlow;
            m.Thigh = m.Thigh < s.Thigh ? m.Thigh : s.Thigh;
            for (int j = 0; j < 7; ++j) {
                m.hi[j] = a * m.hi[j] + b * s.hi[j];
                m.lo[j] = a * m.lo[j] + b * s.lo[j];
            }
        } else if (m.capacity != ThermoProperties::hPolynomial) {
            // hConstThermo / eConstThermo::operator+= (hPolynomial's Hf is
            // mixed below, once)
            m.c = a * m.c + b * s.c;
            m.Hf = a * m.Hf + b * s.Hf;
        }
        if (m.capacity == ThermoProperties::hPolynomial) {
            // hPolynomialThermo::operator+=
            m.Hf = a * m.Hf + b * s.Hf;
            for (int j = 0; j < ThermoProperties::kPoly; ++j) m.CpC[j] = a * m.CpC[j] + b * s.CpC[j];
            for (int j = 0; j <= ThermoProperties::kPoly; ++j) m.hC[j] = a * m.hC[j] + b * s.hC[j];
        }
        if (m.eos == ThermoProperties::icoPolynomial) {
            // icoPolynomial::operator+=
            for (int j = 0; j < ThermoProperties::kPoly; ++j) m.rhoC[j] = a * m.rhoC[j] + b * s.rhoC[j];
        } else if (m.eos == ThermoProperties::Boussinesq) {
            m.rho0 = a * m.rho0 + b * s.rho0;
            m.T0 = a * m.T0 + b * s.T0;
            m.beta = a * m.beta + b * s.beta;
        }
        if (m.transport == ThermoProperties::constTransport) {
            // constTransport::operator+=
            m.mu0 = a * m.mu0 + b * s.mu0;
            if (m.constKappa)
                m.kappa0 = a * m.kappa0 + b * s.kappa0;
            else
                m.rPr = scalar(1) / (a / m.rPr + b / s.rPr);
        } else if (m.transport == ThermoProperties::polynomial) {
            // polynomialTransport::operator+=
            for (int j = 0; j < ThermoProperties::kPoly; ++j) {
                m.muC[j] = a * m.muC[j] + b * s.muC[j];
                m.kappaC[j] = a * m.kappaC[j] + b * s.kappaC[j];
            }
        } else {
            // sutherlandTransport::operator+=
            m.As = a * m.As + b * s.As;
            m.Ts = a * m.Ts + b * s.Ts;
        }
    }
}

// A specie scaled by a mass fraction (OpenFOAM scalar*thermo): only the
// mass fraction changes, but constTransport is rebuilt from Pr = 1/rPr.
VELA_HD inline ThermoProperties scaledSpecie(const ThermoProperties& s) {
    ThermoProperties m = s;
    if (m.transport == ThermoProperties::constTransport && !m.constKappa) m.rPr = scalar(1) / (scalar(1) / m.rPr);
    return m;
}

// The mixture of a cell or face (OpenFOAM multiComponentMixture::cellMixture
// and patchFaceMixture): Y[0]*species[0], then += Y[k]*species[k] for each
// further specie (mixAdd). Y[k] points to specie k's values; i is the cell
// or boundary face.
VELA_HD inline ThermoProperties mixSpecies(const ThermoProperties* sp, int n, const scalar* const* Y, label i) {
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = Y[0][i];
    for (int k = 1; k < n; ++k) mixAdd(m, Ym, scaledSpecie(sp[k]), Y[k][i]);
    // The specie's gas constant, except perfectFluid's own (mixed above).
    if (m.eos != ThermoProperties::perfectFluid) m.R = m.RR / m.W;
    return m;
}

// Wilke's mixing of the species' viscosities and conductivities (Wilke
// 1950; OpenFOAM 13 coefficientWilkeMulticomponentMixture): mole fractions
// X_i = (Y_i/W_i)/sum, weights w_i = X_i/sum_j X_j phi_ij with phi_ii = 1
// and phi_ij = (1 + sqrt(mu_i/mu_j sqrt(W_j/W_i)))^2/(4/sqrt(2) sqrt(1 +
// W_i/W_j)); mu = sum w_i mu_i, kappa = sum w_i kappa_i.
constexpr int kWilkeMaxSpecies = 64;
VELA_HD inline void wilkeTransport(const ThermoProperties* sp, int n, const scalar* const* Y, label i, scalar p,
                                   scalar T, scalar& mu, scalar& kappa) {
    scalar X[kWilkeMaxSpecies], mus[kWilkeMaxSpecies];
    scalar sumX = 0;
    for (int k = 0; k < n; ++k) {
        X[k] = Y[k][i] / sp[k].W;
        sumX += X[k];
    }
    for (int k = 0; k < n; ++k) X[k] /= sumX;
    for (int k = 0; k < n; ++k) mus[k] = sp[k].mu(p, T);
    mu = 0;
    kappa = 0;
    for (int k = 0; k < n; ++k) {
        scalar sumXphi = 0;
        for (int j = 0; j < n; ++j) {
            if (j != k) {
                const scalar A = (scalar(4) / std::sqrt(scalar(2))) * std::sqrt(1 + sp[k].W / sp[j].W);
                const scalar B = std::sqrt(sp[j].W / sp[k].W);
                const scalar r = 1 + std::sqrt((mus[k] / mus[j]) * B);
                sumXphi += X[j] * (r * r / A);
            } else {
                sumXphi += X[j];
            }
        }
        const scalar w = X[k] / sumXphi;
        mu += w * mus[k];
        kappa += w * sp[k].kappa(p, T);
    }
}

// Premixed combustion mixtures of heheuPsiThermo (OpenFOAM
// homogeneousMixture / inhomogeneousMixture). sp: reactants, products
// (homogeneous) or fuel, oxidant, burnt products (inhomogeneous).
// inhomogeneousFuMixture: OpenFOAM 13's inhomogeneousMixture, species
// {ft, fu, b} with the fuel fraction fu transported.
// inhomogeneousEGRMixture: OpenFOAM 13's, species {ft, fu, b, egr} with the
// exhaust gas recirculation fraction egr.
enum PremixedKind : int {
    notPremixed = 0,
    homogeneousMixture = 1,
    inhomogeneousMixture = 2,
    inhomogeneousFuMixture = 3,
    inhomogeneousEGRMixture = 4,
    // OpenFOAM 14 XiFluid's unburnt uInhomogeneous gas (species {fu}; sp
    // fuel, oxidant) and burnt bInhomogeneous gas (species {ft}; sp fuel,
    // oxidant, products).
    uInhomogeneous14 = 5,
    bInhomogeneous14 = 6,
    // OpenFOAM 14's unburnt uInhomogeneousEGR gas (species {fu, egr}; sp
    // fuel, oxidant, products).
    uInhomogeneousEGR14 = 7
};

// homogeneousMixture::mixture(b): the reactants above b = 0.999, the
// products below 0.001, else b*reactants + (1 - b)*products.
VELA_HD inline ThermoProperties homogeneousMix(const ThermoProperties* sp, scalar b) {
    if (b > scalar(0.999)) return sp[0];
    if (b < scalar(0.001)) return sp[1];
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = b;
    mixAdd(m, Ym, scaledSpecie(sp[1]), 1 - b);
    m.R = m.RR / m.W;
    return m;
}

// inhomogeneousMixture::mixture(ft, b): the oxidant below ft = 1e-4, else
// fu*fuel + ox*oxidant + pr*products with fu = b ft + (1 - b) fres(ft),
// ox = 1 - ft - (ft - fu) stoic, pr = 1 - fu - ox.
VELA_HD inline ThermoProperties inhomogeneousMixFu(const ThermoProperties* sp, scalar stoic, scalar ft, scalar fu);
VELA_HD inline ThermoProperties inhomogeneousMix(const ThermoProperties* sp, scalar stoic, scalar ft, scalar b) {
    if (ft < scalar(0.0001)) return sp[1];
    scalar fres = ft - (scalar(1) - ft) / stoic;
    fres = fres > 0 ? fres : scalar(0);
    return inhomogeneousMixFu(sp, stoic, ft, b * ft + (scalar(1) - b) * fres);
}

// The same mixture from the fuel fraction fu (OpenFOAM 13 mixture(ft, fu)).
VELA_HD inline ThermoProperties inhomogeneousMixFu(const ThermoProperties* sp, scalar stoic, scalar ft, scalar fu) {
    if (ft < scalar(0.0001)) return sp[1];
    const scalar ox = 1 - ft - (ft - fu) * stoic;
    const scalar pr = 1 - fu - ox;
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = fu;
    mixAdd(m, Ym, scaledSpecie(sp[1]), ox);
    mixAdd(m, Ym, scaledSpecie(sp[2]), pr);
    m.R = m.RR / m.W;
    return m;
}

// OpenFOAM 14 UInhomogeneousMixture::mixture(fu): the oxidant below fu =
// 1e-4, else fu*fuel + (1 - fu)*oxidant.
VELA_HD inline ThermoProperties uInhomogeneousMix14(const ThermoProperties* sp, scalar fu) {
    if (fu < scalar(0.0001)) return sp[1];
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = fu;
    mixAdd(m, Ym, scaledSpecie(sp[1]), 1 - fu);
    m.R = m.RR / m.W;
    return m;
}

// OpenFOAM 14 UInhomogeneousEGRMixture::mixture(fu, egr): the oxidant below
// fu = 1e-4 and egr = 1e-4, else fu*fuel + (1 - fu - egr)*oxidant +
// egr*products.
VELA_HD inline ThermoProperties uInhomogeneousEGRMix14(const ThermoProperties* sp, scalar fu, scalar egr) {
    if (fu < scalar(0.0001) && egr < scalar(0.0001)) return sp[1];
    const scalar ox = 1 - fu - egr;
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = fu;
    mixAdd(m, Ym, scaledSpecie(sp[1]), ox);
    mixAdd(m, Ym, scaledSpecie(sp[2]), egr);
    m.R = m.RR / m.W;
    return m;
}

// OpenFOAM 13 inhomogeneousEGRMixture::mixture(ft, fu, egr): the oxidant
// below ft = 1e-4 and egr = 1e-4, else fu*fuel + ox*oxidant + pr*products
// with ox = 1 - ft - egr - (ft - fu) stoic, pr = 1 - fu - ox.
VELA_HD inline ThermoProperties inhomogeneousMixEGR(const ThermoProperties* sp, scalar stoic, scalar ft, scalar fu,
                                                    scalar egr) {
    if (ft < scalar(0.0001) && egr < scalar(0.0001)) return sp[1];
    const scalar ox = 1 - ft - egr - (ft - fu) * stoic;
    const scalar pr = 1 - fu - ox;
    ThermoProperties m = scaledSpecie(sp[0]);
    scalar Ym = fu;
    mixAdd(m, Ym, scaledSpecie(sp[1]), ox);
    mixAdd(m, Ym, scaledSpecie(sp[2]), pr);
    m.R = m.RR / m.W;
    return m;
}

// constant/thermophysicalProperties.
struct ThermoSettings {
    std::string type;  // hePsiThermo | heRhoThermo
    // pureMixture | multiComponentMixture | reactingMixture |
    // singleStepReactingMixture
    std::string mixture;
    // The pure mixture's properties (multi-component: the first specie's).
    ThermoProperties props;
    // Multi-component mixtures: species names and properties (janaf,
    // sutherland, perfectGas), the inert specie and, for reactingMixture,
    // the foamChemistryFile (elements, species, reactions).
    std::vector<std::string> species;
    std::vector<ThermoProperties> speciesProps;
    // Per specie, when its dictionary has `elements`: the C, H, O, N atoms.
    std::vector<std::array<scalar, 4>> speciesAtoms;
    std::string inertSpecie;
    // OpenFOAM 13 coefficientWilkeMulticomponentMixture: thermodynamics
    // mixed by mass fraction, viscosity and conductivity by Wilke's
    // equation (wilkeTransport).
    bool wilke = false;
    // singleStepReactingMixture: the fuel specie (its one reaction is in
    // `reactions`).
    std::string fuel;
    io::Dictionary reactions;
    bool multiComponent() const { return !species.empty(); }
    // heheuPsiThermo: the premixed mixture kind (species {b}, {ft, b},
    // {ft, fu, b} or {ft, fu, b, egr},
    // speciesProps the mixture's components) and inhomogeneousMixture's
    // stoichiometricAirFuelMassRatio.
    int premixed = notPremixed;
    scalar stoicRatio = 0;
    bool dpdt = true;     // include dp/dt in the enthalpy equation
    bool updateT = true;  // OpenFOAM updateT (T owned by the thermo)
    // heSolidThermo with transport constAnIso: the conductivity tensor in
    // global axes, R diag(kappa) R^T with R the coordinateSystem's axes;
    // props.kappa0 then holds |kappa| (the scalar kappa of the boundary
    // conditions, as v1912).
    bool anisotropic = false;
    SymmTensor kappaTensor;
    // OpenFOAM v2606 pureZoneMixture (heSolidThermo): one set of properties
    // per cellZone (the mixture's sub-dictionary of the zone's name; cells
    // in no zone take "none"). zoneOfCell holds each cell's index into
    // zoneProps (a cell in several zones: the last of them in the mesh's
    // zone order), filled from the case's cellZones.
    bool zoneMixture = false;
    // OpenFOAM 14 zonalMixture rules (zones listed, no overlap, spanning).
    bool zonalZones = false;
    std::vector<std::string> zoneNames;
    std::vector<ThermoProperties> zoneProps;
    std::vector<SymmTensor> zoneKappaTensor;  // constAnIso
    std::vector<int> zoneOfCell;
    std::string file;
    io::Dictionary dict;
};

// Reads and checks constant/thermophysicalProperties (or, with a phase
// name, constant/thermophysicalProperties.<phase>); refuses (named refusal)
// model combinations that are not implemented.
// constMultiComponent also admits multi-component mixtures of species with
// const or polynomial transport, hConst or hPolynomial thermo and the
// incompressible equations of state (icoReactingMultiphaseInterFoam's
// phases).
ThermoSettings readThermophysicalProperties(const io::Case& c, const std::string& phase = "",
                                            bool constMultiComponent = false);
// The same from a dictionary holding thermoType and mixture (and the
// optional dpdt/updateT); `source` names it in messages.
ThermoSettings parseThermoSettings(io::Dictionary dict, const std::string& source, const io::Case* c = nullptr,
                                   bool constMultiComponent = false);

// Name of the energy variable: "h" or "e".
inline std::string energyName(const ThermoProperties& p) {
    return p.energy == ThermoProperties::sensibleEnthalpy   ? "h"
           : p.energy == ThermoProperties::absoluteEnthalpy ? "ha"
                                                            : "e";
}

// The thermophysical state of the fluid (OpenFOAM fluidThermo): owns T, the
// energy he, psi, mu and alpha (kappa/Cp), and for heRhoThermo the
// thermodynamic density. p is the solver's pressure field.
class FluidThermo {
public:
    // T is read from <startTime>/T. The energy field gets the boundary
    // conditions derived from T's (fixedEnergy, gradientEnergy,
    // mixedEnergy), as OpenFOAM's heBoundaryTypes.
    FluidThermo(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime, fv::volScalarField& p);
    // The thermo of one phase of a multiphase mixture: the given settings
    // and initial temperature field (OpenFOAM's T.<phase>, a copy of T).
    // Multi-component mixtures take the mass fraction fields, one per
    // specie in settings.species order.
    // heheuPsiThermo also takes the unburnt-gas temperature Tu.
    FluidThermo(const fv::FvContext& ctx, ThermoSettings settings, io::FieldData Tdata, fv::volScalarField& p,
                std::vector<io::FieldData> Ydata = {}, io::FieldData TuData = {});
    ~FluidThermo();

    const ThermoSettings& settings() const { return settings_; }
    const ThermoProperties& properties() const { return settings_.props; }
    // pureZoneMixture: the zone (index into settings().zoneProps) of each
    // cell and boundary face, and the zones' constAnIso tensors.
    bool zoneMixture() const { return settings_.zoneMixture; }
    const Array<int>& zoneOfCells() const { return zoneCell_; }
    const Array<int>& zoneOfBoundaryFaces() const { return zoneFace_; }
    const Array<SymmTensor>& zoneKappaTensors() const { return zoneKappaDev_; }
    bool psiThermo() const { return settings_.type == "hePsiThermo" || unburnt(); }
    // heheuPsiThermo (XiFoam): also the unburnt-gas state Tu, heu.
    bool unburnt() const { return settings_.type == "heheuPsiThermo"; }
    // heSolidThermo (constIso, hConst, rhoConst, sensibleEnthalpy): a solid
    // region of a multi-region case.
    bool solidThermo() const { return settings_.type == "heSolidThermo"; }
    bool dpdt() const { return settings_.dpdt; }

    fv::volScalarField& p() { return p_; }
    const fv::volScalarField& p() const { return p_; }
    fv::volScalarField& T() { return *T_; }
    const fv::volScalarField& T() const { return *T_; }
    fv::volScalarField& he() { return *he_; }
    const fv::volScalarField& he() const { return *he_; }
    const fv::volScalarField& psi() const { return *psi_; }
    const fv::volScalarField& mu() const { return *mu_; }
    const fv::volScalarField& alpha() const { return *alpha_; }
    // The thermo fields a mesh change maps (OpenFOAM maps every registered
    // field; they are recomputed at the next correct()): he, psi, mu, alpha,
    // the thermodynamic density and the unburnt heu, by name.
    fv::volScalarField* mappedField(const std::string& name) {
        if (name == "he") return he_.get();
        if (name == "psi") return psi_.get();
        if (name == "mu") return mu_.get();
        if (name == "alpha") return alpha_.get();
        if (name == "rho") return rho_.get();
        if (name == "heu") return heu_.get();  // heheuPsiThermo only
        return nullptr;
    }
    const io::FieldData& Tdata() const { return Tdata_; }
    // The T file's patch entries, for solvers that write extra entries
    // (OpenFOAM 14 coupledTemperature qrPrevious).
    io::FieldData& TdataMutable() { return Tdata_; }

    // Multi-component mixtures (OpenFOAM basicSpecieMixture): mass
    // fractions, one per specie; empty for a pure mixture.
    bool multiComponent() const { return !Y_.empty(); }
    label nSpecies() const { return static_cast<label>(Y_.size()); }
    // The mixture molecular weight at n cells (OpenFOAM thermo.W()) and
    // specie k's sensible enthalpy Hs(p, T) at n points (device arrays).
    void cellW(label n, const label* cells, scalar* W) const;
    void specieHs(label k, label n, const scalar* p, const scalar* T, scalar* Hs) const;
    fv::volScalarField& Y(label i) { return *Y_[static_cast<std::size_t>(i)]; }
    const fv::volScalarField& Y(label i) const { return *Y_[static_cast<std::size_t>(i)]; }
    const io::FieldData& Ydata(label i) const { return Ydata_[static_cast<std::size_t>(i)]; }
    // Index of the inert specie, or -1.
    label inertIndex() const;
    // The properties at each cell or boundary face: the pure mixture's, or
    // the mixture of the species at the local composition.
    struct MixtureView {
        ThermoProperties pure;
        const ThermoProperties* species = nullptr;
        int n = 0;
        const scalar* const* Yc = nullptr;  // per specie: cell values
        const scalar* const* Yb = nullptr;  // per specie: boundary-face values
        int premixed = notPremixed;
        scalar stoic = 0;
        bool wilke = false;
        // A pure mixture's properties in device memory, read in place by
        // forThermoCells/forThermoFaces (thermo/thermo_kernels.hpp); null
        // for mixtures.
        const ThermoProperties* pureDev = nullptr;
        // pureZoneMixture: per-zone properties and each cell's and boundary
        // face's (its cell's) zone.
        const ThermoProperties* zones = nullptr;
        const int* zoneC = nullptr;
        const int* zoneB = nullptr;
        VELA_HD ThermoProperties at(const scalar* const* Y, label i) const {
            if (premixed == homogeneousMixture) return homogeneousMix(species, Y[0][i]);
            if (premixed == inhomogeneousMixture) return inhomogeneousMix(species, stoic, Y[0][i], Y[1][i]);
            if (premixed == inhomogeneousFuMixture) return inhomogeneousMixFu(species, stoic, Y[0][i], Y[1][i]);
            if (premixed == inhomogeneousEGRMixture)
                return inhomogeneousMixEGR(species, stoic, Y[0][i], Y[1][i], Y[3][i]);
            // OpenFOAM 14 BInhomogeneousMixture::mixture(ft) is v1912's
            // inhomogeneous mixture of fully burnt gas (b = 0).
            if (premixed == uInhomogeneous14) return uInhomogeneousMix14(species, Y[0][i]);
            if (premixed == uInhomogeneousEGR14) return uInhomogeneousEGRMix14(species, Y[0][i], Y[1][i]);
            if (premixed == bInhomogeneous14) return inhomogeneousMix(species, stoic, Y[0][i], scalar(0));
            return n ? mixSpecies(species, n, Y, i) : pure;
        }
        VELA_HD ThermoProperties cell(label c) const { return zones ? zones[zoneC[c]] : at(Yc, c); }
        VELA_HD ThermoProperties face(label b) const { return zones ? zones[zoneB[b]] : at(Yb, b); }
        // The unburnt gas (OpenFOAM cellReactants / patchFaceReactants):
        // homogeneous the reactants, inhomogeneous mixture(ft, 1), EGR
        // mixture(ft, ft, egr).
        VELA_HD ThermoProperties reactantsAt(const scalar* const* Y, label i) const {
            if (premixed == inhomogeneousEGRMixture)
                return inhomogeneousMixEGR(species, stoic, Y[0][i], Y[0][i], Y[3][i]);
            if (premixed == inhomogeneousMixture || premixed == inhomogeneousFuMixture)
                return inhomogeneousMix(species, stoic, Y[0][i], scalar(1));
            return species[0];
        }
        VELA_HD ThermoProperties reactantsCell(label c) const { return reactantsAt(Yc, c); }
        VELA_HD ThermoProperties reactantsFace(label b) const { return reactantsAt(Yb, b); }
    };
    MixtureView mixtureView() const;
    // Cp or gamma on a patch's faces at the boundary p and T (host values).
    std::vector<double> patchProperty(label patchi, const std::string& what) const;

    // Updates T (from he), psi, mu, alpha (and rho for heRhoThermo) on cells
    // and boundary faces (OpenFOAM thermo.correct()).
    void correct();
    // he = HE(p, T) on cells and boundary faces from another temperature
    // field (twoPhaseMixtureThermo::correctThermo: he = he(p, T_mixture),
    // then correct()).
    void setEnergyFrom(const fv::volScalarField& T);
    // Cv(p, T) on cells and boundary faces.
    void Cv(Array<scalar>& cells, Array<scalar>& boundary) const;
    // Cp(p, T) on cells and boundary faces.
    void Cp(Array<scalar>& cells, Array<scalar>& boundary) const;
    // heRhoThermo's density (null for hePsiThermo).
    const fv::volScalarField* rhoField() const { return rho_.get(); }
    fv::volScalarField* rhoField() { return rho_.get(); }

    // Thermodynamic density: psi*p (hePsiThermo) or the stored rho
    // (heRhoThermo), cells and boundary faces, written into `rho`.
    void rho(fv::volScalarField& rho) const;
    // The density at pressures pCells/pBoundary and the current T, or the
    // temperatures TCells/TBoundary (cells and boundary faces):
    // heRhoThermo's rho(p, T), hePsiThermo's psi*p. A restart's old density
    // (OpenFOAM computes the thermo's old levels from p_0 when it is read).
    void rhoAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, Array<scalar>& rhoCells,
               Array<scalar>& rhoBoundary) const;
    void rhoAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, const Array<scalar>& TCells,
               const Array<scalar>& TBoundary, Array<scalar>& rhoCells, Array<scalar>& rhoBoundary) const;
    // The energy at these pressures and temperatures.
    void heAt(const Array<scalar>& pCells, const Array<scalar>& pBoundary, const Array<scalar>& TCells,
              const Array<scalar>& TBoundary, Array<scalar>& heCells, Array<scalar>& heBoundary) const;
    // heRhoThermo: rho += deltaRho, clipped to [rhoMin, rhoMax] (cells and
    // boundary faces). Nothing for hePsiThermo (OpenFOAM correctRho).
    void correctRho(const Array<scalar>& deltaRhoCells, const Array<scalar>& deltaRhoBoundary, scalar rhoMin,
                    scalar rhoMax);
    // OpenFOAM 14 XiFluid's ubRhoThermo: this thermo holds the mixture of an
    // unburnt (u) and a burnt (b) gas thermo, mixed by the regress variable
    // b: rho = 1/(b/rho_u + c/rho_b), psi likewise, mu and alpha = b x_u +
    // c x_b (c = 1 - b). correct() corrects both gases, then the mixture;
    // correctRho(dp) (the pressure change itself, not psi dp) corrects
    // each gas by its own psi dp. This thermo's T is a copy of T.u; its he
    // is not used.
    void setUbMixture(FluidThermo& u, FluidThermo& b, const fv::volScalarField& bField);
    bool ubMixture() const { return ubU_ != nullptr; }
    void mixUb();

    // Updates the energy boundary coefficients from T (OpenFOAM's
    // fixedEnergy / gradientEnergy / mixedEnergy updateCoeffs): called
    // when the energy equation is assembled.
    void updateEnergyBoundaries();
    // he(pw, Tw) on every boundary face from the current T boundary values
    // (the face values Tw.evaluate() gives, which he's own face values only
    // take at its next evaluation).
    Array<scalar> heFromBoundaryT() const;

    // Effective thermal diffusivity of the energy variable for a laminar
    // flow (OpenFOAM thermo.alphahe() = CpByCpv*alpha), cells and faces.
    fv::volScalarField alphahe() const;
    // Turbulent flow: CpByCpv*(alpha + alphat) (OpenFOAM v1912
    // thermo.alphaEff); OpenFOAM 13's thermophysical transport models use
    // kappa/Cpv + alphat (alphat not scaled) when setUnscaledAlphat(true).
    fv::volScalarField alphaEff(const fv::volScalarField& alphat) const;
    void setUnscaledAlphat(bool on) { unscaledAlphat_ = on; }

    // Cp and Cpv on cells (for diagnostics and models).
    Array<scalar> CpCells() const;
    // Cp/Cpv on cells (OpenFOAM CpByCpv()).
    Array<scalar> CpByCpvCells() const;
    // OpenFOAM 13's Cpv(): the cells' Cpv as of the last correct() (the
    // Foundation thermo stores Cp_ and Cv_ there); empty outside the
    // Foundation dialect, where Cpv follows the current mass fractions.
    const Array<scalar>& storedCpv() const { return storedCpv_; }
    // OpenFOAM 13: Cp/Cpv as correct() last left Cp_ and Cv_ (internal
    // energy only).
    Array<scalar> storedCpByCpvCells_, storedCpByCpvBoundary_;
    void storeCpByCpv();
    // Multi-component Foundation mixtures (and any Foundation thermo with
    // setStoreCpKappa(true)): Cp and kappa (= Cp alpha) of the last
    // correct(), cells and boundary faces (empty otherwise).
    // Turning it on stores them from the current state (storeCpKappa()).
    void setStoreCpKappa(bool on);
    void storeCpKappa();
    const Array<scalar>& storedCpCells() const { return storedCpCells_; }
    const Array<scalar>& storedCpBoundary() const { return storedCpBoundary_; }
    const Array<scalar>& storedKappaCells() const { return storedKappaCells_; }
    const Array<scalar>& storedKappaBoundary() const { return storedKappaBoundary_; }
    // Cp at the boundary faces' p and T (all boundary faces).
    Array<scalar> CpBoundary() const;
    // The thermal conductivity kappa(p, T) on cells and boundary faces
    // (OpenFOAM 13's stored thermo kappa; the stored values of the last
    // correct() where the thermo keeps them), into k.
    void kappaInto(fv::volScalarField& k) const;
    // Cp (alpha + alphat) at the boundary faces (OpenFOAM kappaEff(patchi));
    // alphat may be null (laminar).
    Array<scalar> kappaEffBoundary(const fv::volScalarField* alphat) const;

    // heheuPsiThermo: the unburnt-gas temperature Tu and energy heu
    // ("hau"), with heu's boundary conditions derived from Tu's
    // (fixedUnburntEnthalpy, gradientUnburntEnthalpy, mixedUnburntEnthalpy).
    fv::volScalarField& Tu() { return *Tu_; }
    const fv::volScalarField& Tu() const { return *Tu_; }
    fv::volScalarField& heu() { return *heu_; }
    const fv::volScalarField& heu() const { return *heu_; }
    io::FieldData TuWriteData() const;
    // The unburnt-energy boundary coefficients from Tu (called when the
    // heu equation is assembled).
    void updateUnburntBoundaries();
    // psiu = reactants psi(p, Tu); rhou = p psiu; muu = reactants mu(p, Tu)
    // (cells and boundary faces).
    fv::volScalarField rhou() const;
    fv::volScalarField muu() const;
    // heu = he on cells and all boundary faces (XiFoam before ignition).
    void setUnburntToEnergy();
    // Tu from heu with the unburnt gas (cells, and the boundary faces where
    // T is not fixed), as correct() does: OpenFOAM 13's XiFluid sets heu = he
    // before it corrects the thermo.
    void correctUnburnt();

    // Records old-time levels of the energy (start of a time step).
    void storeOldTimes();

    // Fields written at output times: T.
    io::FieldData TwriteData() const;

    // Building blocks; public because nvcc does not allow device lambdas
    // in private member functions.
    void calculate(bool updateCellT);
    void initEnergy();
    void initUnburnt();
    void normaliseMassFractions();
    // energyJump patches: he at the jump temperature.
    void updateEnergyJumps();

private:
    FluidThermo(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime, fv::volScalarField& p,
                const ThermoSettings& s);
    static std::vector<io::FieldData> readMassFractions(const io::Case& c, const std::string& startTime,
                                                        const ThermoSettings& s);

    ThermoSettings settings_;
    const fv::FvContext& ctx_;
    fv::volScalarField& p_;
    io::FieldData Tdata_;
    std::unique_ptr<fv::volScalarField> T_, he_, psi_, mu_, alpha_, rho_;
    bool unscaledAlphat_ = false;
    bool storeCpKappa_ = false;
    Array<scalar> storedCpv_;
    Array<scalar> storedCpCells_, storedCpBoundary_, storedKappaCells_, storedKappaBoundary_;
    // Multi-component mixtures: mass fractions, their file data, the
    // species properties and the device arrays of the Y value pointers.
    std::vector<std::unique_ptr<fv::volScalarField>> Y_;
    std::vector<io::FieldData> Ydata_;
    Array<ThermoProperties> speciesDev_;
    Array<ThermoProperties> pureDev_;  // settings_.props (pure mixtures)
    // pureZoneMixture: settings_.zoneProps and the zone of each cell and
    // boundary face, and the zones' constAnIso conductivities.
    Array<ThermoProperties> zonesDev_;
    Array<int> zoneCell_, zoneFace_;
    Array<SymmTensor> zoneKappaDev_;
    Array<const scalar*> YcPtr_, YbPtr_;
    // Energy patch kinds, per patch: 0 = other, 1 = fixedEnergy,
    // 2 = gradientEnergy, 3 = mixedEnergy.
    std::vector<int> heKind_;
    // heheuPsiThermo: Tu (and its file data), heu and heu's patch kinds.
    io::FieldData TuData_;
    std::unique_ptr<fv::volScalarField> Tu_, heu_;
    std::vector<int> heuKind_;
    // ubRhoThermo (setUbMixture).
    FluidThermo* ubU_ = nullptr;
    FluidThermo* ubB_ = nullptr;
    const fv::volScalarField* ubb_ = nullptr;
};

}  // namespace vela::thermo
