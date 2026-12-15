// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's thermophysical utilities on janaf / perfectGas species:
//   adiabaticFlameT <controlFile>         flame temperature over 300
//                                         equivalence ratios
//   mixtureAdiabaticFlameT <controlFile>  flame temperature of a mixture
//   equilibriumFlameT <controlFile>       equilibrium flame temperature with
//                                         CO2 and H2O dissociation
//   equilibriumCO [-case <dir>]           Kc of four dissociation reactions
//                                         from constant/thermoData
// The first three read OpenFOAM's etc/thermoData/thermoData ($FOAM_ETC or
// $WM_PROJECT_DIR/etc; VelaCFD also takes -thermoData <file>).
//
// Species arithmetic follows OpenFOAM's specie / janafThermo operators
// exactly (mass-weighted coefficient mixing, molecular weight from mole
// sums, `==` for reaction thermo) and the output is OpenFOAM's Info text.
#include "vela/utilities/thermo_tools.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::utilities {

namespace {

constexpr double kSmall = 1e-15;  // OpenFOAM SMALL (double)
constexpr double kVSmall = 1e-300;
constexpr double kGreat = 1e15;
constexpr double kVGreat = 1e300;
constexpr double kPstd = 1e5;

double RR() { return thermo::universalGasConstant(); }

// species::thermo<janafThermo<perfectGas<specie>>, absoluteEnthalpy>.
struct Thermo {
    double Y = 1, W = 0;
    double Tlow = 0, Thigh = 0, Tcommon = 0;
    std::array<double, 7> hi{}, lo{};  // times R, as OpenFOAM stores them

    double R() const { return RR() / W; }
    const std::array<double, 7>& coeffs(double T) const { return T < Tcommon ? lo : hi; }
    double Cp(double /*p*/, double T) const {
        const auto& a = coeffs(T);
        return ((((a[4] * T + a[3]) * T + a[2]) * T + a[1]) * T + a[0]) + 0.0;
    }
    double Ha(double /*p*/, double T) const {
        const auto& a = coeffs(T);
        return (((((a[4] / 5.0 * T + a[3] / 4.0) * T + a[2] / 3.0) * T + a[1] / 2.0) * T + a[0]) * T + a[5]) + 0.0;
    }
    double S(double p, double T) const {
        const auto& a = coeffs(T);
        return ((((a[4] / 4.0 * T + a[3] / 3.0) * T + a[2] / 2.0) * T + a[1]) * T + a[0] * std::log(T) + a[6]) +
               (-R() * std::log(p / kPstd));
    }
    double G(double p, double T) const { return Ha(p, T) - T * S(p, T); }
    double limit(double T) const {
        if (T < Tlow || T > Thigh) {
            std::cerr << "--> VelaCFD Warning: attempt to use janafThermo out of temperature range " << Tlow << " -> "
                      << Thigh << ";  T = " << T << "\n";
            return std::min(std::max(T, Tlow), Thigh);
        }
        return T;
    }
    double THa(double ha, double p, double T0) const {
        if (T0 < 0) throw std::runtime_error("Negative initial temperature T0");
        double Test = T0, Tnew = T0;
        const double Ttol = T0 * 1e-4;
        int iter = 0;
        do {
            Test = Tnew;
            Tnew = limit(Test - (Ha(p, Test) - ha) / Cp(p, Test));
            if (iter++ > 100) throw std::runtime_error("Maximum number of iterations exceeded: 100");
        } while (std::abs(Tnew - Test) > Ttol);
        return Tnew;
    }
    double Kp(double /*p*/, double T) const {
        const double arg = -Y * G(kPstd, T) / (RR() * T);
        return arg < 600 ? std::exp(arg) : kVGreat;
    }
    double Kc(double p, double T) const {
        const double nm = Y / W;
        if (std::abs(nm - kSmall) <= kVSmall) return Kp(p, T);
        return Kp(p, T) * std::pow(kPstd / (RR() * T), nm);
    }
    double Kn(double p, double T, double n) const {
        const double nm = Y / W;
        if (std::abs(nm - kSmall) <= kVSmall) return Kp(p, T);
        return Kp(p, T) * std::pow(n * kPstd / p, nm);
    }
};

Thermo readThermo(const io::Dictionary& d) {
    Thermo t;
    const io::Dictionary& sp = d.subDict("specie");
    t.Y = sp.getOrDefault<double>("massFraction", 1.0);
    t.W = sp.get<double>("molWeight");
    const io::Dictionary& th = d.subDict("thermodynamics");
    t.Tlow = th.get<double>("Tlow");
    t.Thigh = th.get<double>("Thigh");
    t.Tcommon = th.get<double>("Tcommon");
    const auto hi = th.get<std::vector<double>>("highCpCoeffs");
    const auto lo = th.get<std::vector<double>>("lowCpCoeffs");
    if (hi.size() != 7 || lo.size() != 7) throw std::runtime_error(th.sourceName() + ": janaf needs 7 coefficients");
    const double R = t.R();
    for (int i = 0; i < 7; ++i) {
        t.hi[i] = hi[i] * R;
        t.lo[i] = lo[i] * R;
    }
    if (t.Tlow >= t.Thigh || t.Tcommon < t.Tlow || t.Tcommon > t.Thigh)
        throw std::runtime_error(d.sourceName() + ": inconsistent Tlow, Tcommon, Thigh");
    return t;
}

// s*t: only the mass is scaled.
Thermo operator*(double s, const Thermo& t) {
    Thermo r = t;
    r.Y = s * t.Y;
    return r;
}

Thermo operator+(const Thermo& a, const Thermo& b) {
    // specie
    Thermo r;
    const double sumY = std::max(a.Y + b.Y, kSmall);
    if (std::abs(sumY) > kSmall) {
        r.Y = sumY;
        r.W = sumY / (a.Y / a.W + b.Y / b.W);
    } else {
        r.Y = a.Y;
        r.W = a.W;
    }
    // janafThermo
    if (std::abs(r.Y) < kSmall) {
        r.Tlow = a.Tlow, r.Thigh = a.Thigh, r.Tcommon = a.Tcommon, r.hi = a.hi, r.lo = a.lo;
        return r;
    }
    // OpenFOAM checks Tcommon only in debug mode and keeps the first one.
    const double Y1 = a.Y / r.Y, Y2 = b.Y / r.Y;
    for (int i = 0; i < 7; ++i) {
        r.hi[i] = Y1 * a.hi[i] + Y2 * b.hi[i];
        r.lo[i] = Y1 * a.lo[i] + Y2 * b.lo[i];
    }
    r.Tlow = std::max(a.Tlow, b.Tlow);
    r.Thigh = std::min(a.Thigh, b.Thigh);
    r.Tcommon = a.Tcommon;
    return r;
}

// Reaction thermo: products (b) minus reactants (a).
Thermo operator==(const Thermo& a, const Thermo& b) {
    Thermo r;
    double diffY = b.Y - a.Y;
    if (std::abs(diffY) < kSmall) diffY = kSmall;
    const double diffRW = b.Y / b.W - a.Y / a.W;
    r.Y = diffY;
    r.W = std::abs(diffRW) > kSmall ? diffY / diffRW : kGreat;
    const double Y1 = b.Y / r.Y, Y2 = a.Y / r.Y;
    for (int i = 0; i < 7; ++i) {
        r.hi[i] = Y1 * b.hi[i] - Y2 * a.hi[i];
        r.lo[i] = Y1 * b.lo[i] - Y2 * a.lo[i];
    }
    r.Tlow = std::max(b.Tlow, a.Tlow);
    r.Thigh = std::min(b.Thigh, a.Thigh);
    r.Tcommon = b.Tcommon;
    return r;
}

// OpenFOAM's dictionary-style write of the thermo (Info << thermo).
void writeEntry(std::ostream& os, const std::string& indent, const std::string& key) {
    os << indent << key;
    for (std::size_t n = key.size(); n < 16; ++n) os << ' ';
    if (key.size() >= 16) os << ' ';
}
void writeThermo(std::ostream& os, const Thermo& t) {
    os << "specie\n{\n";
    if (t.Y != 1.0) {
        writeEntry(os, "    ", "massFraction");
        os << t.Y << ";\n";
    }
    writeEntry(os, "    ", "molWeight");
    os << t.W << ";\n}\n";
    os << "thermodynamics\n{\n";
    writeEntry(os, "    ", "Tlow");
    os << t.Tlow << ";\n";
    writeEntry(os, "    ", "Thigh");
    os << t.Thigh << ";\n";
    writeEntry(os, "    ", "Tcommon");
    os << t.Tcommon << ";\n";
    const double R = t.R();
    for (int k = 0; k < 2; ++k) {
        const auto& c = k == 0 ? t.hi : t.lo;
        std::array<double, 7> v;
        for (int i = 0; i < 7; ++i) v[i] = c[i] / R;
        writeEntry(os, "    ", k == 0 ? "highCpCoeffs" : "lowCpCoeffs");
        if (std::all_of(v.begin(), v.end(), [&](double x) { return x == v[0]; })) {
            os << "7{" << v[0] << "}";
        } else {
            os << '(';
            for (int i = 0; i < 7; ++i) os << (i ? " " : "") << v[i];
            os << ')';
        }
        os << ";\n";
    }
    os << "}\n";
}

std::string findThermoData(const std::string& given) {
    if (!given.empty()) return given;
    std::vector<std::string> dirs;
    if (const char* e = std::getenv("FOAM_ETC")) dirs.emplace_back(e);
    if (const char* w = std::getenv("WM_PROJECT_DIR")) dirs.push_back(std::string(w) + "/etc");
    for (const auto& d : dirs) {
        const std::string f = d + "/thermoData/thermoData";
        if (std::filesystem::is_regular_file(f)) return f;
    }
    throw std::runtime_error(
        "cannot find thermoData/thermoData (OpenFOAM's etc file): set FOAM_ETC or WM_PROJECT_DIR, or give "
        "-thermoData <file>");
}

struct Args {
    std::string controlFile, thermoData, caseDir = ".";
};

// <controlFile> [-thermoData <file>]; returns false after printing usage.
bool parseArgs(const std::vector<std::string>& args, const std::string& name, bool needControl, Args& out) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-thermoData" && needControl && i + 1 < args.size()) {
            out.thermoData = args[++i];
        } else if (a == "-case" && !needControl && i + 1 < args.size()) {
            out.caseDir = args[++i];
        } else if (needControl && out.controlFile.empty() && !a.empty() && a[0] != '-') {
            out.controlFile = a;
        } else {
            if (a != "-help" && a != "-h" && a != "--help")
                std::cerr << "--> VelaCFD FATAL ERROR (vela " << name << "):\nunknown option " << a << "\n";
            std::cout << "Usage: vela " << name
                      << (needControl ? " <controlFile> [-thermoData <file>]\n" : " [-case <dir>]\n");
            return false;
        }
    }
    if (needControl && out.controlFile.empty()) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << name << "):\nmissing controlFile\n";
        return false;
    }
    return true;
}

io::Dictionary readThermoData(const std::string& path) {
    std::cout << "\nReading thermodynamic data dictionary\n";
    if (!std::filesystem::is_regular_file(path)) throw std::runtime_error("Cannot read file " + path);
    return io::readDictionary(path);
}

template <class F>
int guarded(const std::string& name, F&& f) {
    try {
        f();
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << name << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace

int runAdiabaticFlameT(const std::vector<std::string>& args) {
    Args a;
    if (!parseArgs(args, "adiabaticFlameT", true, a)) return 1;
    return guarded("adiabaticFlameT", [&] {
        const io::Dictionary control = io::readDictionary(a.controlFile);
        const double P = control.get<double>("P");
        const double T0 = control.get<double>("T0");
        const std::string fuelName = control.get<std::string>("fuel");
        const double n = control.get<double>("n");
        const double m = control.get<double>("m");
        const io::Dictionary data = readThermoData(findThermoData(a.thermoData));
        std::ostream& os = std::cout;

        const double stoicO2 = n + m / 4.0;
        const double stoicN2 = (0.79 / 0.21) * stoicO2;
        const double stoicCO2 = n;
        const double stoicH2O = m / 2.0;
        auto molar = [&](const std::string& s) {
            Thermo t = readThermo(data.subDict(s));
            t.Y *= t.W;
            return t;
        };
        Thermo FUEL = readThermo(data.subDict(fuelName));
        os << "fuel ";
        writeThermo(os, FUEL);
        os << ";\n";
        FUEL.Y *= FUEL.W;
        const Thermo O2 = molar("O2"), N2 = molar("N2"), CO2 = molar("CO2"), H2O = molar("H2O");
        const Thermo oxidant = stoicO2 * O2 + stoicN2 * N2;
        os << "oxidant ";
        writeThermo(os, (1 / oxidant.Y) * oxidant);
        os << ";\n";
        const double afr = oxidant.Y / FUEL.W;
        os << "stoichiometricAirFuelMassRatio stoichiometricAirFuelMassRatio [0 0 0 0 0 0 0] " << afr << ";\n";
        for (int i = 0; i < 300; i++) {
            const double equiv = (i + 1) * 0.01;
            const double ft = 1 / (1 + afr / equiv);
            os << "phi = " << equiv << "\nft = " << ft << "\n";
            const double o2 = (1.0 / equiv) * stoicO2;
            const double n2 = (0.79 / 0.21) * o2;
            const double fres = std::max(1.0 - 1.0 / equiv, 0.0);
            const double ores = std::max(1.0 / equiv - 1.0, 0.0);
            const double fburnt = 1.0 - fres;
            const Thermo reactants = FUEL + (1.0 / equiv) * oxidant;
            os << "reactants ";
            writeThermo(os, (1 / reactants.Y) * reactants);
            os << ";\n";
            const Thermo burnt =
                (n2 - (0.79 / 0.21) * ores * stoicO2) * N2 + fburnt * stoicCO2 * CO2 + fburnt * stoicH2O * H2O;
            os << "burntProducts ";
            writeThermo(os, (1 / burnt.Y) * burnt);
            os << ";\n";
            const Thermo products =
                fres * FUEL + n2 * N2 + fburnt * stoicCO2 * CO2 + fburnt * stoicH2O * H2O + ores * stoicO2 * O2;
            os << "products ";
            writeThermo(os, (1 / products.Y) * products);
            os << ";\n";
            const double Tad = products.THa(reactants.Ha(P, T0), P, 1000.0);
            os << "Tad = " << Tad << "\n\n";
        }
        os << "\nEnd\n";
    });
}

int runMixtureAdiabaticFlameT(const std::vector<std::string>& args) {
    Args a;
    if (!parseArgs(args, "mixtureAdiabaticFlameT", true, a)) return 1;
    return guarded("mixtureAdiabaticFlameT", [&] {
        const io::Dictionary control = io::readDictionary(a.controlFile);
        const double P = control.get<double>("P");
        const double T0 = control.get<double>("T0");
        // <name> ( substance volFrac ... ) <mixtureName>
        struct Mixture {
            std::vector<std::pair<std::string, double>> parts;
            std::string name;
        };
        auto readMixture = [&](const std::string& key) {
            const io::TokenList& toks = control.lookupStream(key);
            Mixture mx;
            std::size_t i = 0;
            if (i < toks.size() && toks[i].isLabel()) ++i;
            if (i >= toks.size() || !toks[i].isPunct('('))
                throw std::runtime_error(a.controlFile + ": " + key + ": expected ( name volFrac ... ) name");
            for (++i; i < toks.size() && !toks[i].isPunct(')'); i += 2) {
                if (!toks[i].isWord() || i + 1 >= toks.size() || !toks[i + 1].isNumber())
                    throw std::runtime_error(a.controlFile + ": " + key + ": expected name volFrac");
                mx.parts.emplace_back(toks[i].text, toks[i + 1].number());
            }
            if (i + 1 >= toks.size() || !toks[i + 1].isWord())
                throw std::runtime_error(a.controlFile + ": " + key + ": missing mixture name");
            mx.name = toks[i + 1].text;
            if (mx.parts.empty()) throw std::runtime_error(a.controlFile + ": " + key + ": empty mixture");
            double tot = 0;
            for (const auto& p : mx.parts) tot += p.second;
            if (tot > 1.001 || tot < 0.999) {
                std::ostringstream m;
                m << "Sum of volume fractions for Mixture " << mx.name << " = " << tot << "\nShould equal one.";
                throw std::runtime_error(m.str());
            }
            return mx;
        };
        const Mixture rMix = readMixture("reactants"), pMix = readMixture("products");
        const io::Dictionary data = readThermoData(findThermoData(a.thermoData));
        Thermo reactants = rMix.parts[0].second * readThermo(data.subDict(rMix.parts[0].first));
        for (std::size_t i = 1; i < rMix.parts.size(); ++i)
            reactants = reactants + rMix.parts[i].second * readThermo(data.subDict(rMix.parts[i].first));
        Thermo products = 2 * pMix.parts[0].second * readThermo(data.subDict(pMix.parts[0].first));
        for (std::size_t i = 1; i < pMix.parts.size(); ++i)
            products = products + 2 * pMix.parts[i].second * readThermo(data.subDict(pMix.parts[i].first));
        std::cout << "Adiabatic flame temperature of mixture " << rMix.name << " = "
                  << products.THa(reactants.Ha(P, T0), P, 1000.0) << " K\n";
    });
}

int runEquilibriumFlameT(const std::vector<std::string>& args) {
    Args a;
    if (!parseArgs(args, "equilibriumFlameT", true, a)) return 1;
    return guarded("equilibriumFlameT", [&] {
        const io::Dictionary control = io::readDictionary(a.controlFile);
        const double P = control.get<double>("P");
        const std::string fuelName = control.get<std::string>("fuel");
        const double n = control.get<double>("n");
        const double m = control.get<double>("m");
        const io::Dictionary data = readThermoData(findThermoData(a.thermoData));
        std::ostream& os = std::cout;
        os << "\nReading thermodynamic data for relevant species\n\n";
        auto molar = [&](const std::string& s) {
            Thermo t = readThermo(data.subDict(s));
            t.Y *= t.W;
            return t;
        };
        const Thermo FUEL = molar(fuelName), O2 = molar("O2"), N2 = molar("N2"), H2 = molar("H2");
        const Thermo CO2 = molar("CO2"), H2O = molar("H2O"), CO = molar("CO");
        const Thermo CO2BreakUp = (CO2 == CO + 0.5 * O2);
        const Thermo H2OBreakUp = (H2O == H2 + 0.5 * O2);
        const double stoicO2 = n + m / 4.0;
        const double stoicN2 = (0.79 / 0.21) * (n + m / 4.0);
        const double stoicCO2 = n;
        const double stoicH2O = m / 2.0;
        const Thermo oxidant = stoicO2 * O2 + stoicN2 * N2;
        const double afr = oxidant.Y / FUEL.W;
        os << "stoichiometricAirFuelMassRatio stoichiometricAirFuelMassRatio [0 0 0 0 0 0 0] " << afr << ";\n";
        os << "Equilibrium flame temperature data (" << P / 1e5 << " bar)\n\n"
           << std::setw(3) << "Phi" << std::setw(12) << "ft" << std::setw(7) << "T0" << std::setw(12) << "Tad"
           << std::setw(12) << "Teq" << std::setw(12) << "Terror" << std::setw(20) << "O2res (mole frac)" << "\n\n";
        for (int i = 0; i < 16; i++) {
            const double equiv = 0.6 + i * 0.05;
            const double ft = 1 / (1 + afr / equiv);
            for (int j = 0; j < 28; j++) {
                const double T0 = 300.0 + j * 100.0;
                const double o2 = (1.0 / equiv) * stoicO2;
                const double n2 = (0.79 / 0.21) * o2;
                const double fres = std::max(1.0 - 1.0 / equiv, 0.0);
                const double fburnt = 1.0 - fres;
                const double oresInit = std::max(1.0 / equiv - 1.0, 0.0) * stoicO2;
                const double co2Init = fburnt * stoicCO2;
                const double h2oInit = fburnt * stoicH2O;
                double ores = oresInit, co2 = co2Init, h2o = h2oInit, co = 0.0, h2 = 0.0;
                const double N = fres + n2 + co2 + h2o + ores;
                double Tad = T0 + (fburnt / (1.0 + o2 + n2)) / (1.0 / (1.0 + (1.0 + 0.79 / 0.21) * stoicO2)) * 2000.0;
                double Teq = Tad;
                for (int k = 0; k < 20; k++) {
                    if (k > 0) {
                        co = co2 * std::min(CO2BreakUp.Kn(P, Teq, N) / std::sqrt(std::max(ores, 0.001)), 1.0);
                        h2 = h2o * std::min(H2OBreakUp.Kn(P, Teq, N) / std::sqrt(std::max(ores, 0.001)), 1.0);
                        co2 = co2Init - co;
                        h2o = h2oInit - h2;
                        ores = oresInit + 0.5 * co + 0.5 * h2;
                    }
                    const Thermo reactants = FUEL + o2 * O2 + n2 * N2;
                    const Thermo products =
                        fres * FUEL + ores * O2 + n2 * N2 + co2 * CO2 + h2o * H2O + co * CO + h2 * H2;
                    const double Tnew = products.THa(reactants.Ha(P, T0), P, Tad);
                    if (k == 0)
                        Tad = Tnew;
                    else
                        Teq = 0.5 * (Teq + Tnew);
                }
                os << std::setw(3) << equiv << std::setw(12) << ft << std::setw(7) << T0 << std::setw(12) << Tad
                   << std::setw(12) << Teq << std::setw(12) << Tad - Teq << std::setw(12) << ores / N << "\n";
            }
        }
        os << "\nEnd\n\n";
    });
}

int runEquilibriumCO(const std::vector<std::string>& args) {
    Args a;
    if (!parseArgs(args, "equilibriumCO", false, a)) return 1;
    return guarded("equilibriumCO", [&] {
        io::Case c(a.caseDir);
        std::cout << "\nReading thermodynamic data IOdictionary\n";
        const io::Dictionary data = io::readDictionary(c.dir() + "/constant/thermoData", c.parseOptions());
        const double P = 1e5, T = 3000.0;
        auto molar = [&](const std::string& s) {
            Thermo t = readThermo(data.subDict(s));
            t.Y *= t.W;
            return t;
        };
        const Thermo O2 = molar("O2"), N2 = molar("N2"), H2 = molar("H2"), OH = molar("OH"), H = molar("H"),
                     O = molar("O"), CO2 = molar("CO2"), H2O = molar("H2O"), CO = molar("CO");
        (void)N2;
        const Thermo reactions[] = {(CO2 == CO + 0.5 * O2), (O2 == 2 * O), (H2O == H2 + 0.5 * O2), (H2O == H + OH)};
        for (const Thermo& r : reactions) std::cout << "Kc(EQreactions) = " << r.Kc(P, T) << "\n";
        std::cout << "\nEnd\n\n";
    });
}

}  // namespace vela::utilities
