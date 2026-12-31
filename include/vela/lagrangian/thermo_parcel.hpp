// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Heat and mass transfer of thermo / reacting parcels (OpenFOAM v1912
// ThermoParcel, ReactingParcel and their sub-models), as device functions
// of plain data so that the cloud's move kernel and host tests share them.
//
//   surface values   Ts = (2T + Tc)/3, carrier rho, mu and kappa scaled by
//                    Tc/Ts, Pr = Cpc mus/kappas
//   RanzMarshall     Nu = 2 + 0.6 Re^1/2 Pr^1/3, htc = Nu kappa/d, with
//                    the optional Bird correction phi/(exp(phi) - 1)
//   heat transfer    dT/dt = (htc As/(m Cp)) (Tc - T) + Sh/(m Cp),
//                    integrated as the velocity (Euler or analytical)
//   evaporation      liquidEvaporation (mass transfer coefficient from
//                    Sh = 2 + 0.6 Re^1/2 Sc^1/3) and liquidEvaporationBoil
//                    (adds the boiling regime)

#include "vela/core/config.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/thermo/liquid_properties.hpp"

namespace vela::lagrangian {

constexpr int kMaxCarrierSpecies = 64;
// OpenFOAM's RR = 1e3*NA*k [J/(kmol K)] (thermodynamicConstants).
constexpr double kThermoRR = 1e3 * (thermo::kAvogadro * thermo::kBoltzmann);
constexpr double kThermoSmall = 1e-15, kThermoRootVSmall = 1e-150, kThermoGreat = 1e15;

// The absolute enthalpy of one carrier specie (per unit mass).
VELA_HD inline double carrierHa(const thermo::ThermoProperties& s, double p, double T) {
    const double hc = s.capacity == thermo::ThermoProperties::janaf ? double(s.janafHc()) : double(s.Hf);
    return double(s.Hs(scalar(p), scalar(T))) + hc;
}

struct SurfaceValues {
    double Ts, rhos, mus, kappas, Pr;
};

// ThermoParcel::calcSurfaceValues.
VELA_HD inline SurfaceValues surfaceValues(double T, double Tc, double rhoc, double muc, double kappac, double Cpc,
                                           double TMin) {
    SurfaceValues s;
    s.Ts = (2.0 * T + Tc) / 3.0;
    if (s.Ts < TMin) s.Ts = TMin;
    const double TRatio = Tc / s.Ts;
    s.rhos = rhoc * TRatio;
    s.mus = muc / TRatio;
    s.kappas = kappac / TRatio;
    s.Pr = Cpc * s.mus / s.kappas;
    if (s.Pr < kThermoRootVSmall) s.Pr = kThermoRootVSmall;
    return s;
}

// RanzMarshall's coefficients: OpenFOAM v2412 reads Nu = a + b Re^m Pr^n
// (defaults 2, 0.6, 1/2, 1/3, with pow); v1912 and OpenFOAM 13/14 use
// 2 + 0.6 sqrt(Re) cbrt(Pr).
struct RanzMarshallNu {
    bool general = false;
    double a = 2.0, b = 0.6, m = 0.5, n = 1.0 / 3.0;
    VELA_HD double operator()(double Re, double Pr) const {
        return general ? a + b * std::pow(Re, m) * std::pow(Pr, n) : 2.0 + 0.6 * std::sqrt(Re) * std::cbrt(Pr);
    }
};

// HeatTransferModel::htc with RanzMarshall's Nusselt number.
VELA_HD inline double htcRanzMarshall(double d, double Re, double Pr, double kappa, double NCpW, bool bird,
                                      const RanzMarshallNu& rm = RanzMarshallNu{}) {
    const double Nu = rm(Re, Pr);
    double htc = Nu * kappa / d;
    const double ah = htc < 0 ? -htc : htc, an = NCpW < 0 ? -NCpW : NCpW;
    if (bird && ah > kThermoRootVSmall && an > kThermoRootVSmall) {
        double phit = NCpW / htc;
        if (phit > 50) phit = 50;
        if (phit > 0.001) htc *= phit / (std::exp(phit) - 1.0);
    }
    return htc;
}

// The integration schemes' effective time step for dphi/dt = Alpha - Beta phi
// (integ 0 Euler, 1 analytical).
// small: OpenFOAM's small, 1e-15 in OpenFOAM v1912-v2606, the machine
// epsilon in OpenFOAM 13/14 (it decides when the exponential is used).
VELA_HD inline double integrationDtEff(double dt, double Beta, int integ, double small = kThermoSmall) {
    if (integ == 0) return dt / (1 + Beta * dt);
    const double bdt = Beta * dt;
    return (bdt < 0 ? -bdt : bdt) > small ? (1 - std::exp(-Beta * dt)) / Beta : dt;
}

struct HeatTransferResult {
    double T, dhsTrans, Sph;
};

// ThermoParcel::calcHeatTransfer. Returns the parcel's unchanged
// temperature when the heat transfer model is off (htcOn false). Cloud
// radiation (rad): the parcel absorbs As eps G/4 and emits As eps sigma T^4
// (G: the incident radiation in its cell).
VELA_HD inline HeatTransferResult heatTransfer(double T, double Cp, double d, double rho, double Tc, double dt,
                                               double htc, double Sh, double TMin, double TMax, int integ, bool htcOn,
                                               bool rad = false, double eps = 0, double Gc = 0, double sigma = 0,
                                               double small = kThermoSmall) {
    HeatTransferResult r{T, 0, 0};
    if (!htcOn) return r;
    const double pi = 3.14159265358979323846;
    const double As = pi * d * d;
    const double V = pi / 6.0 * d * d * d;
    const double m = rho * V;
    const double bcp = htc * As / (m * Cp);
    const double acp = bcp * Tc;
    double ancp = Sh;
    if (rad) {
        const double T2 = T * T;
        ancp += As * eps * (Gc / 4.0 - sigma * (T2 * T2));
    }
    ancp /= m * Cp;
    const double deltaT = ((acp + ancp) - bcp * T) * integrationDtEff(dt, bcp, integ, small);
    const double deltaTncp = ancp * dt;
    const double deltaTcp = deltaT - deltaTncp;
    double Tnew = T + deltaT;
    Tnew = Tnew > TMin ? Tnew : TMin;
    Tnew = Tnew < TMax ? Tnew : TMax;
    r.T = Tnew;
    r.dhsTrans = -(m * Cp * deltaTcp);
    r.Sph = dt * m * Cp * bcp;
    return r;
}

// The carrier gas in the parcel's cell, as the phase-change models see it.
struct CarrierCell {
    int n = 0;                                  // carrier species
    const thermo::ThermoProperties* sp = nullptr;  // per specie
    const scalar* const* Y = nullptr;           // per specie: cell values
    label cell = 0;
    VELA_HD double Yi(int i) const { return double(Y[i][cell]); }
};

// Evaporation settings: model (1 liquidEvaporation, 2 liquidEvaporationBoil),
// enthalpy transfer (0 latentHeat, 1 enthalpyDifference), and the active
// liquids (local liquid index and carrier specie index).
struct PhaseChangeSettings {
    int model = 0;
    int enthalpyTransfer = 1;
    int nActive = 0;
    int liqId[thermo::kMaxLiquids] = {};
    int carrierId[thermo::kMaxLiquids] = {};
    // The universal gas constant (OpenFOAM Foundation: its own NA).
    double RR = kThermoRR;
    // OpenFOAM's small (OpenFOAM 13/14: the machine epsilon).
    double small = kThermoSmall;
    // liquidEvapFuchsKnudsen (model 3, OpenFOAM v2412): the solution's
    // liquid (liqId[0], carrierId[0]) and solid (local solid index), mean
    // gas free path, mass accommodation and the Hoff activity's ic.
    int solId = -1;
    double gamma = 0, alpham = 1, ic = 0;
    // liquidEvaporation in OpenFOAM 13/14: the surface concentration is
    // X_i pSat (Raoult; v1912/v2412: pSat), and `condensation yes` lets the
    // flux go negative.
    bool raoult = false, condensation = false;
};

// LiquidEvapFuchsKnudsen::calculate (OpenFOAM v2412): evaporation and
// condensation (negative) of the liquid of a (liquid solid) solution, with a
// Hoff activity coefficient, the Kelvin effect and a Fuchs-Knudsen
// correction. rhog is the carrier density of the cell, rho the parcel's.
VELA_HD inline void phaseChangeFuchsKnudsen(const PhaseChangeSettings& pc, const thermo::LiquidProperties& l,
                                            double Wsol, const CarrierCell& gas, double rhog, double dt, double Re,
                                            double nu, double rho, double d, double T, double Ts, double p,
                                            double liqMass, double solMass, double* dMass) {
    const double pi = 3.14159265358979323846;
    const int lid = pc.liqId[0];
    const double W = l.W;
    const double YeInf = gas.Yi(pc.carrierId[0]);
    const double sigma = l.sigma(Ts);
    const double Ke = std::exp(4 * sigma * W / (pc.RR * rho * d * T));
    const double Dab = l.D(p, Ts);
    const double pSat = l.pv(T);
    // calcXcSolution
    const double Yliq = liqMass / (liqMass + solMass);
    const double Ysol = 1 - Yliq;
    double Xliq = Yliq / W;
    double Xsol = Ysol / Wsol;
    Xliq /= (Xliq + Xsol);
    Xsol = 1 - Xliq;
    const double gamma = 1.0 / (1 + pc.ic * Xsol / (Xliq + kThermoRootVSmall));
    const double Rliq = pc.RR / W;
    double YeSurf = gamma * Ke * pSat / (Rliq * T * rhog);
    if (YeSurf < 0) YeSurf = 0;
    const double Kn = 2 * pc.gamma / d;
    const double Cm = (1 + Kn) / (1 + (4 / (3 * pc.alpham) + 0.377) * Kn + (Kn * Kn) * 4 / (3 * pc.alpham));
    const double Sc = nu / (Dab + kThermoRootVSmall);
    const double ReP = std::pow(Re, 0.077);
    const double Sherwood = std::cbrt(1 + Sc * Re) * (ReP > 1 ? ReP : 1.0);
    const double Ni = (rhog * Sherwood * Dab * Cm / d) * std::log((1 - YeInf) / (1 - YeSurf));
    const double As = pi * d * d;
    dMass[lid] += Ni * As * dt;
}

// PhaseChangeModel::calculate: adds the mass transferred in dt to dMass
// (per liquid).
VELA_HD inline void phaseChangeCalculate(const PhaseChangeSettings& pc, const thermo::LiquidMixtureView& liq,
                                         const CarrierCell& gas, double dt, double Re, double nu, double d,
                                         double T, double Ts, double p, double Tc, const double* X, double* dMass) {
    const double pi = 3.14159265358979323846;
    if (liq.Tc(X) - T < pc.small) {
        for (int k = 0; k < pc.nActive; ++k) dMass[pc.liqId[k]] = kThermoGreat;
        return;
    }
    // Carrier mole fractions in the cell.
    double Xc[kMaxCarrierSpecies];
    double sumXc = 0;
    for (int i = 0; i < gas.n; ++i) {
        Xc[i] = gas.Yi(i) / double(gas.sp[i].W);
        sumXc += Xc[i];
    }
    for (int i = 0; i < gas.n; ++i) Xc[i] /= sumXc;
    if (pc.model == 1) {
        for (int k = 0; k < pc.nActive; ++k) {
            const int lid = pc.liqId[k], gid = pc.carrierId[k];
            const thermo::LiquidProperties& l = liq.p[lid];
            const double Dab = l.D(p, Ts);
            const double pSat = l.pv(T);
            const double Sc = nu / (Dab + kThermoRootVSmall);
            const double Shw = 2.0 + 0.6 * std::sqrt(Re) * std::cbrt(Sc);
            const double kc = Shw * Dab / (d + kThermoRootVSmall);
            const double Cs = (pc.raoult ? X[lid] * pSat : pSat) / (pc.RR * Ts);
            const double Cinf = Xc[gid] * p / (pc.RR * Ts);
            double Ni = kc * (Cs - Cinf);
            if (Ni < 0 && !pc.condensation) Ni = 0;
            dMass[lid] += Ni * pi * (d * d) * l.W * dt;
        }
        return;
    }
    const double ps = liq.pv(p, Ts, X);
    const double rhos = ps * liq.W(X) / (pc.RR * Ts);
    double Hsc = 0, Hc = 0, Cpc = 0, kappac = 0;
    for (int i = 0; i < gas.n; ++i) {
        const double Yc = gas.Yi(i);
        Hc += Yc * carrierHa(gas.sp[i], p, Tc);
        Hsc += Yc * carrierHa(gas.sp[i], ps, Ts);
        Cpc += Yc * double(gas.sp[i].Cp(scalar(ps), scalar(Ts)));
        kappac += Yc * double(gas.sp[i].kappa(scalar(ps), scalar(Ts)));
    }
    for (int k = 0; k < pc.nActive; ++k) {
        const int lid = pc.liqId[k], gid = pc.carrierId[k];
        const thermo::LiquidProperties& l = liq.p[lid];
        const double TBoil = l.pvInvert(p);
        const double Td = T < 0.999 * TBoil ? T : 0.999 * TBoil;
        const double pSat = l.pv(Td);
        const double Xcg = Xc[gid];
        if (Xcg * p > pSat) continue;  // condensation: not modelled (v1912)
        const double Dab = l.D(ps, Ts);
        const double Sc = nu / (Dab + kThermoRootVSmall);
        const double Shw = 2.0 + 0.6 * std::sqrt(Re) * std::cbrt(Sc);
        if (pSat > 0.999 * p) {
            const double deltaT = T - TBoil > 0.5 ? T - TBoil : 0.5;
            const double hv = l.hl(Td);
            double alphaS;
            if (deltaT < 5.0)
                alphaS = 760.0 * std::pow(deltaT, 0.26);
            else if (deltaT < 25.0)
                alphaS = 27.0 * std::pow(deltaT, 2.33);
            else
                alphaS = 13800.0 * std::pow(deltaT, 0.39);
            const double Gf = alphaS * deltaT * pi * (d * d) / hv;
            const double A = (Hc - Hsc) / hv;
            const double B = pi * kappac / Cpc * d * Shw;
            double G = 0;
            if (A > 0.0) {
                double Gr = 1e-5;
                for (int it = 0; it < 50; ++it) {
                    const double GrDash = Gr;
                    G = B / (1.0 + Gr) * std::log(1.0 + A * (1.0 + Gr));
                    Gr = Gf / G;
                    const double rel = (Gr - GrDash) / GrDash;
                    if ((rel < 0 ? -rel : rel) < 1e-3) break;
                }
            }
            dMass[lid] += (G + Gf) * dt;
        } else {
            const double Xs = X[lid] * pSat / p;
            const double den = 1.0 - Xs > kThermoSmall ? 1.0 - Xs : kThermoSmall;
            const double Xr = (Xs - Xcg) / den;
            if (Xr > 0) dMass[lid] += pi * d * Shw * Dab * rhos * std::log(1.0 + Xr) * dt;
        }
    }
}

// PhaseChangeModel::dh: the enthalpy taken from the parcel per unit mass
// evaporated.
VELA_HD inline double phaseChangeDh(const PhaseChangeSettings& pc, const thermo::LiquidProperties& l,
                                    const thermo::ThermoProperties& gasSpecie, double p, double T) {
    double TDash = T;
    if (pc.model == 2 && l.pv(T) >= 0.999 * p) TDash = l.pvInvert(p);
    if (pc.enthalpyTransfer == 0) return l.hl(TDash);
    return carrierHa(gasSpecie, p, TDash) - l.h(TDash);
}

}  // namespace vela::lagrangian
