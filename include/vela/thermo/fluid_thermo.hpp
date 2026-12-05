// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Thermophysical models of a single-component fluid (OpenFOAM's
// hePsiThermo / heRhoThermo with pureMixture), read from
// constant/thermophysicalProperties:
//
//   type             hePsiThermo | heRhoThermo | heSolidThermo
//   mixture          pureMixture
//   transport        const | sutherland | constIso (solids)
//   thermo           hConst | eConst | janaf
//   equationOfState  perfectGas
//   specie           specie
//   energy           sensibleEnthalpy | sensibleInternalEnergy
//
// The thermodynamic relations are device functions of a small value type
// (ThermoProperties), so every cell and boundary face is evaluated in a
// kernel. The fields (T, he, psi, mu, alpha and, for heRhoThermo, rho) live
// on the device; temperature follows from the energy by the same Newton
// iteration as OpenFOAM's species::thermo::T (relative tolerance 1e-4).

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"

namespace vela::thermo {

// Physical constants as OpenFOAM's etc/controlDict (SI): RR = 1000 NA k.
inline constexpr double kAvogadro = 6.0221417930e+23;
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
    enum Energy : int { sensibleEnthalpy = 0, sensibleInternalEnergy = 1 };
    enum Capacity : int { hConst = 0, eConst = 1, janaf = 2 };
    enum Transport : int { constTransport = 0, sutherland = 1, constIso = 2 };
    enum EquationOfState : int {
        perfectGas = 0,
        rhoConst = 1,
        incompressiblePerfectGas = 2,
        perfectFluid = 3,
        rPolynomial = 4
    };

    int energy = sensibleEnthalpy;
    int capacity = hConst;
    int transport = constTransport;
    int eos = perfectGas;
    scalar R = 0;       // specific gas constant RR/W [J/(kg K)]
    scalar c = 0;       // Cp (hConst) or Cv (eConst) [J/(kg K)]
    // janaf: NASA 7-coefficient polynomials, mass basis (OpenFOAM multiplies
    // the file's molar coefficients by R), below / above Tcommon.
    scalar lowCp[7] = {0, 0, 0, 0, 0, 0, 0};
    scalar highCp[7] = {0, 0, 0, 0, 0, 0, 0};
    scalar Tlow = 0, Thigh = 0, Tcommon = 0;
    scalar Hf = 0;      // heat of formation [J/kg]
    scalar mu0 = 0;     // const: dynamic viscosity [kg/(m s)]
    scalar rPr = 1;     // const: 1/Pr
    scalar As = 0;      // sutherland coefficient
    scalar Ts = 0;      // sutherland temperature [K]
    scalar rho0 = 0;    // rhoConst density, perfectFluid reference density [kg/m^3]
    scalar pRef = 0;    // incompressiblePerfectGas reference pressure [Pa]
    scalar kappa0 = 0;  // constIso (solids): thermal conductivity [W/(m K)]

    // rPolynomial coefficients C0..C4.
    scalar C[5] = {0, 0, 0, 0, 0};

    // perfectGas rho = p/(R T); rhoConst rho = rho0; incompressiblePerfectGas
    // rho = pRef/(R T); perfectFluid rho = rho0 + p/(R T) (R its own
    // constant); rPolynomial 1/rho = C0 + C1 T + C2 T^2 - C3 p - C4 p T.
    // rhoConst, incompressiblePerfectGas and rPolynomial have Cp - Cv = 0,
    // the first two psi = 0; none adds to H and E (OpenFOAM's equations of
    // state).
    VELA_HD scalar rho(scalar p, scalar T) const {
        if (eos == rPolynomial) return scalar(1) / (C[0] + (C[1] + C[2] * T - C[4] * p) * T - C[3] * p);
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
        return eos == perfectGas || eos == perfectFluid ? scalar(1) / (R * T) : scalar(0);
    }
    VELA_HD scalar CpMCv(scalar p, scalar T) const {
        if (eos == perfectFluid) {
            const scalar r = rho(p, T);
            const scalar x = p / (r * R * T);
            return R * (x * x);
        }
        return eos == perfectGas ? R : scalar(0);
    }

    // hConst (Cp given) / eConst (Cv given), with OpenFOAM's H <-> E
    // conversions through the equation of state.
    // janaf (OpenFOAM janafThermo): Cp = a0 + a1 T + ... + a4 T^4, the
    // sensible enthalpy Ha(T) - Ha(Tstd) with the low coefficients at Tstd.
    VELA_HD const scalar* janafCoeffs(scalar T) const { return T < Tcommon ? lowCp : highCp; }
    VELA_HD static scalar janafHa(const scalar* a, scalar T) {
        return ((((a[4] / scalar(5) * T + a[3] / scalar(4)) * T + a[2] / scalar(3)) * T + a[1] / scalar(2)) * T +
                a[0]) *
                   T +
               a[5];
    }
    VELA_HD scalar Cv(scalar p, scalar T) const { return capacity == eConst ? c : Cp(p, T) - CpMCv(p, T); }
    VELA_HD scalar Cp(scalar p, scalar T) const {
        if (capacity == janaf) {
            const scalar* a = janafCoeffs(T);
            return (((a[4] * T + a[3]) * T + a[2]) * T + a[1]) * T + a[0];
        }
        return capacity == hConst ? c : c + CpMCv(p, T);
    }
    VELA_HD scalar Es(scalar p, scalar T) const {
        if (capacity == janaf) return Hs(p, T) - p / rho(p, T);
        return capacity == hConst ? c * T - p / rho(p, T) : c * T;
    }
    VELA_HD scalar Hs(scalar p, scalar T) const {
        if (capacity == janaf) return janafHa(janafCoeffs(T), T) - janafHa(lowCp, scalar(298.15));
        return capacity == hConst ? c * T : c * T + p / rho(p, T);
    }
    // OpenFOAM's limit(T): janaf clamps to [Tlow, Thigh] (with a warning).
    VELA_HD scalar limitT(scalar T) const {
        if (capacity != janaf) return T;
        return T < Tlow ? Tlow : (T > Thigh ? Thigh : T);
    }
    VELA_HD scalar gamma(scalar p, scalar T) const {
        const scalar cp = Cp(p, T);
        return cp / (cp - CpMCv(p, T));
    }

    // Energy variable (sensibleEnthalpy: h = Hs, sensibleInternalEnergy: e = Es).
    VELA_HD scalar HE(scalar p, scalar T) const { return energy == sensibleEnthalpy ? Hs(p, T) : Es(p, T); }
    // Heat capacity of the energy variable (Cp for h, Cv for e).
    VELA_HD scalar Cpv(scalar p, scalar T) const { return energy == sensibleEnthalpy ? Cp(p, T) : Cv(p, T); }
    VELA_HD scalar CpByCpv(scalar p, scalar T) const { return energy == sensibleEnthalpy ? scalar(1) : gamma(p, T); }

    // Transport.
    VELA_HD scalar mu(scalar /*p*/, scalar T) const {
        if (transport == constIso) return scalar(0);
        return transport == constTransport ? mu0 : As * thermoSqrt(T) / (scalar(1) + Ts / T);
    }
    VELA_HD scalar kappa(scalar p, scalar T) const {
        if (transport == constIso) return kappa0;
        if (transport == constTransport) return Cp(p, T) * mu(p, T) * rPr;
        const scalar cv = Cv(p, T);
        return mu(p, T) * cv * (scalar(1.32) + scalar(1.77) * R / cv);
    }
    // Thermal diffusivity of enthalpy kappa/Cp [kg/(m s)].
    VELA_HD scalar alphah(scalar p, scalar T) const {
        return transport == constTransport ? mu(p, T) * rPr : kappa(p, T) / Cp(p, T);
    }

    // Temperature from the energy, Newton iteration from T0 (OpenFOAM
    // species::thermo::T with tol 1e-4 and at most 100 iterations). Returns
    // a negative value if the iteration does not converge.
    VELA_HD scalar THE(scalar he, scalar p, scalar T0) const {
        if (T0 < 0) return scalar(-1);
        scalar Test = T0, Tnew = T0;
        const scalar Ttol = T0 * scalar(1e-4);
        int iter = 0;
        do {
            Test = Tnew;
            Tnew = limitT(Test - (HE(p, Test) - he) / Cpv(p, Test));
            if (iter++ > 100) return scalar(-1);
        } while ((Tnew - Test > 0 ? Tnew - Test : Test - Tnew) > Ttol);
        return Tnew;
    }
};

// constant/thermophysicalProperties.
struct ThermoSettings {
    std::string type;  // hePsiThermo | heRhoThermo
    ThermoProperties props;
    bool dpdt = true;     // include dp/dt in the enthalpy equation
    bool updateT = true;  // OpenFOAM updateT (T owned by the thermo)
    // heSolidThermo with transport constAnIso: the conductivity tensor in
    // global axes, R diag(kappa) R^T with R the coordinateSystem's axes;
    // props.kappa0 then holds |kappa| (the scalar kappa of the boundary
    // conditions, as v1912).
    bool anisotropic = false;
    SymmTensor kappaTensor;
    std::string file;
    io::Dictionary dict;
};

// Reads and checks constant/thermophysicalProperties (or, with a phase
// name, constant/thermophysicalProperties.<phase>); refuses (named refusal)
// model combinations that are not implemented.
ThermoSettings readThermophysicalProperties(const io::Case& c, const std::string& phase = "");

// Name of the energy variable: "h" or "e".
inline std::string energyName(const ThermoProperties& p) {
    return p.energy == ThermoProperties::sensibleEnthalpy ? "h" : "e";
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
    FluidThermo(const fv::FvContext& ctx, ThermoSettings settings, io::FieldData Tdata, fv::volScalarField& p);
    ~FluidThermo();

    const ThermoSettings& settings() const { return settings_; }
    const ThermoProperties& properties() const { return settings_.props; }
    bool psiThermo() const { return settings_.type == "hePsiThermo"; }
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
    const io::FieldData& Tdata() const { return Tdata_; }

    // Updates T (from he), psi, mu, alpha (and rho for heRhoThermo) on cells
    // and boundary faces (OpenFOAM thermo.correct()).
    void correct();
    // he = HE(p, T) on cells and boundary faces from another temperature
    // field (twoPhaseMixtureThermo::correctThermo: he = he(p, T_mixture),
    // then correct()).
    void setEnergyFrom(const fv::volScalarField& T);
    // Cv(p, T) on cells and boundary faces.
    void Cv(Array<scalar>& cells, Array<scalar>& boundary) const;
    // heRhoThermo's density (null for hePsiThermo).
    const fv::volScalarField* rhoField() const { return rho_.get(); }

    // Thermodynamic density: psi*p (hePsiThermo) or the stored rho
    // (heRhoThermo), cells and boundary faces, written into `rho`.
    void rho(fv::volScalarField& rho) const;
    // heRhoThermo: rho += deltaRho, clipped to [rhoMin, rhoMax] (cells and
    // boundary faces). Nothing for hePsiThermo (OpenFOAM correctRho).
    void correctRho(const Array<scalar>& deltaRhoCells, const Array<scalar>& deltaRhoBoundary, scalar rhoMin,
                    scalar rhoMax);

    // Updates the energy boundary coefficients from T (OpenFOAM's
    // fixedEnergy / gradientEnergy / mixedEnergy updateCoeffs): called
    // when the energy equation is assembled.
    void updateEnergyBoundaries();

    // Effective thermal diffusivity of the energy variable for a laminar
    // flow (OpenFOAM thermo.alphahe() = CpByCpv*alpha), cells and faces.
    fv::volScalarField alphahe() const;
    // Turbulent flow: CpByCpv*(alpha + alphat) (OpenFOAM thermo.alphaEff).
    fv::volScalarField alphaEff(const fv::volScalarField& alphat) const;

    // Cp and Cpv on cells (for diagnostics and models).
    Array<scalar> CpCells() const;

    // Records old-time levels of the energy (start of a time step).
    void storeOldTimes();

    // Fields written at output times: T.
    io::FieldData TwriteData() const;

    // Building blocks; public because nvcc does not allow device lambdas
    // in private member functions.
    void calculate(bool updateCellT);
    void initEnergy();

private:
    ThermoSettings settings_;
    const fv::FvContext& ctx_;
    fv::volScalarField& p_;
    io::FieldData Tdata_;
    std::unique_ptr<fv::volScalarField> T_, he_, psi_, mu_, alpha_, rho_;
    // Energy patch kinds, per patch: 0 = other, 1 = fixedEnergy,
    // 2 = gradientEnergy, 3 = mixedEnergy.
    std::vector<int> heKind_;
};

}  // namespace vela::thermo
