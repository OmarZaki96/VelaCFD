// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/thermo/liquid_properties.hpp"

#include <cmath>
#include <map>
#include <stdexcept>

#include "vela/io/notices.hpp"

namespace vela::thermo {

VELA_HD double NsrdsFunc::operator()(double T) const {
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
        const double rootVSmall = 1e-150;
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

void ApiDiffusivity::init() {
    alpha = std::sqrt(1 / wf + 1 / wa);
    const double s = std::cbrt(a) + std::cbrt(b);
    beta = s * s;
}

VELA_HD double ApiDiffusivity::operator()(double p, double T) const {
    return 3.6059e-3 * std::pow(1.8 * T, 1.75) * alpha / (p * beta);
}

VELA_HD double ApiDiffusivity::operator()(double p, double T, double Wa) const {
    const double alphaBinary = std::sqrt(1 / wf + 1 / Wa);
    return 3.6059e-3 * std::pow(1.8 * T, 1.75) * alphaBinary / (p * beta);
}

VELA_HD double LiquidProperties::pvInvert(double p) const {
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

namespace {

NsrdsFunc f(int form, std::initializer_list<double> c) {
    NsrdsFunc r;
    r.form = form;
    int i = 0;
    for (double v : c) r.c[i++] = v;
    return r;
}

ApiDiffusivity api(double a, double b, double wf, double wa) {
    ApiDiffusivity d;
    d.a = a;
    d.b = b;
    d.wf = wf;
    d.wa = wa;
    d.init();
    return d;
}

// Constants in OpenFOAM's order: W, Tc, Pc, Vc, Zc, Tt, Pt, Tb, dipm, omega, delta.
void constants(LiquidProperties& l, std::initializer_list<double> c) {
    double* dst[] = {&l.W, &l.Tc, &l.Pc, &l.Vc, &l.Zc, &l.Tt, &l.Pt, &l.Tb, &l.dipm, &l.omega, &l.delta};
    int i = 0;
    for (double v : c) *dst[i++] = v;
}

LiquidProperties H2O() {
    LiquidProperties l;
    constants(l, {18.015, 647.13, 2.2055e+7, 0.05595, 0.229, 273.16, 6.113e+2, 373.15, 6.1709e-30, 0.3449, 4.7813e+4});
    l.rho = f(5, {98.343885, 0.30542, 647.13, 0.081});
    l.pv = f(1, {73.649, -7258.2, -7.3037, 4.1653e-06, 2});
    l.hl = f(6, {647.13, 2889425.47876769, 0.3199, -0.212, 0.25795, 0});
    l.Cp = f(0, {15341.1046350264, -116.019983347211, 0.451013044684985, -0.000783569247849015,
                 5.20127671384957e-07, 0});
    l.h = f(0, {-17957283.7993676, 15341.1046350264, -58.0099916736053, 0.150337681561662,
                -0.000195892311962254, 1.04025534276991e-07});
    l.Cpg = f(7, {1851.73466555648, 1487.53816264224, 2609.3, 493.366638912018, 1167.6});
    l.B = f(4, {-0.0012789342214821, 1.4909797391063, -1563696.91923397, 1.85445462114904e+19,
                -7.68082153760755e+21});
    l.mu = f(1, {-51.964, 3670.6, 5.7331, -5.3495e-29, 10});
    l.mug = f(2, {2.6986e-06, 0.498, 1257.7, -19570});
    l.kappa = f(0, {-0.4267, 0.0056903, -8.0065e-06, 1.815e-09, 0, 0});
    l.kappag = f(2, {6.977e-05, 1.1243, 844.9, -148850});
    l.sigma = f(6, {647.13, 0.18548, 2.717, -3.554, 2.047, 0});
    l.D = api(15.0, 15.0, 18.015, 28);
    return l;
}

LiquidProperties C7H16() {
    LiquidProperties l;
    constants(l, {100.204, 540.20, 2.74e+6, 0.428, 0.261, 182.57, 1.8269e-1, 371.58, 0.0, 0.3495, 1.52e+4});
    l.rho = f(5, {61.38396836, 0.26211, 540.2, 0.28141});
    l.pv = f(1, {87.829, -6996.4, -9.8802, 7.2099e-06, 2.0});
    l.hl = f(6, {540.20, 499121.791545248, 0.38795, 0.0, 0.0, 0.0});
    l.Cp = f(14, {540.20, 6.11976102401216, 3137.69909384855, 182.274175063868, -254.530511150515});
    l.h = f(0, {-3.1469964e+6, 7.3072e+3, -3.52884e+1, 1.10637e-1, -1.634831e-4, 9.64941e-8});
    l.Cpg = f(7, {1199.05392998284, 3992.85457666361, 1676.6, 2734.42177956968, 756.4});
    l.B = f(4, {0.00274040956448844, -2.90407568560137, -440900.562851782, -8.78208454752305e+17,
                1.28238393676899e+20});
    l.mu = f(1, {-24.451, 1533.1, 2.0087, 0.0, 0.0});
    l.mug = f(2, {6.672e-08, 0.82837, 85.752, 0.0});
    l.kappa = f(0, {0.215, -0.000303, 0.0, 0.0, 0.0, 0.0});
    l.kappag = f(2, {-0.070028, 0.38068, -7049.9, -2400500.0});
    l.sigma = f(6, {540.20, 0.054143, 1.2512, 0.0, 0.0, 0.0});
    l.D = api(147.18, 20.1, 100.204, 28.0);
    return l;
}

using Factory = LiquidProperties (*)();
const std::map<std::string, Factory>& table() {
    static const std::map<std::string, Factory> t = {{"H2O", &H2O}, {"C7H16", &C7H16}};
    return t;
}

// Reads a correlation override (keys a, b, ... and Tc for forms 6/14).
void readFunc(NsrdsFunc& fn, const io::Dictionary& d) {
    const char* keys[] = {"a", "b", "c", "d", "e", "f"};
    const bool hasTc = fn.form == 6 || fn.form == 14;
    int n = 0;
    switch (fn.form) {
    case 0: case 6: n = 6; break;
    case 1: case 4: case 7: n = 5; break;
    case 2: case 5: case 14: n = 4; break;
    default: break;
    }
    int o = 0;
    if (hasTc) {
        fn.c[0] = d.get<double>("Tc");
        o = 1;
        if (fn.form == 6) n = 5;  // NSRDSfunc6: Tc a b c d e
    }
    for (int i = 0; i < n; ++i) fn.c[o + i] = d.get<double>(keys[i]);
}

}  // namespace

std::vector<std::string> liquidNames() {
    std::vector<std::string> r;
    for (const auto& kv : table()) r.push_back(kv.first);
    return r;
}

bool isLiquid(const std::string& name) { return table().count(name) != 0; }

LiquidProperties makeLiquid(const std::string& name, const io::Dictionary* coeffs) {
    const auto it = table().find(name);
    if (it == table().end()) {
        std::string known;
        for (const std::string& n : liquidNames()) known += (known.empty() ? "" : ", ") + n;
        io::refuse("liquidProperties", "liquid " + name + " is not implemented (supported: " + known + ")");
    }
    LiquidProperties l = it->second();
    if (!coeffs) return l;
    const io::Dictionary& d = *coeffs;
    auto rd = [&](const char* k, double& v) {
        if (d.found(k)) v = d.get<double>(k);
    };
    rd("W", l.W);
    rd("Tc", l.Tc);
    rd("Pc", l.Pc);
    rd("Vc", l.Vc);
    rd("Zc", l.Zc);
    rd("Tt", l.Tt);
    rd("Pt", l.Pt);
    rd("Tb", l.Tb);
    rd("dipm", l.dipm);
    rd("omega", l.omega);
    rd("delta", l.delta);
    auto fn = [&](const char* k, NsrdsFunc& fnc) {
        if (d.isDict(k)) readFunc(fnc, d.subDict(k));
    };
    fn("rho", l.rho);
    fn("pv", l.pv);
    fn("hl", l.hl);
    fn("Cp", l.Cp);
    fn("h", l.h);
    fn("Cpg", l.Cpg);
    fn("B", l.B);
    fn("mu", l.mu);
    fn("mug", l.mug);
    fn("K", l.kappa);  // OpenFOAM reads the liquid conductivity as "K"
    fn("kappag", l.kappag);
    fn("sigma", l.sigma);
    if (d.isDict("D")) {
        const io::Dictionary& s = d.subDict("D");
        l.D = api(s.get<double>("a"), s.get<double>("b"), s.get<double>("wf"), s.get<double>("wa"));
    }
    return l;
}

LiquidMixture readLiquidMixture(const io::Dictionary& liquidsDict) {
    LiquidMixture m;
    for (const std::string& k : liquidsDict.keys()) {
        m.names.push_back(k);
        if (!liquidsDict.isDict(k)) {
            m.liquids.push_back(makeLiquid(k));
            continue;
        }
        const io::Dictionary& d = liquidsDict.subDict(k);
        if (d.found("defaultCoeffs")) {
            if (d.get<bool>("defaultCoeffs")) {
                m.liquids.push_back(makeLiquid(k));
            } else {
                const std::string ck = k + "Coeffs";
                m.liquids.push_back(makeLiquid(k, d.isDict(ck) ? &d.subDict(ck) : &d));
            }
        } else {
            m.liquids.push_back(makeLiquid(k, &d));
        }
    }
    return m;
}

namespace {
constexpr double kSmall = 1e-15;
}

VELA_HD void LiquidMixtureView::X(const double* Y, double* X) const {
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        X[i] = Y[i] / p[i].W;
        sum += X[i];
    }
    for (int i = 0; i < n; ++i) X[i] /= sum;
}

VELA_HD void LiquidMixtureView::Y(const double* X, double* Y) const {
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        Y[i] = X[i] * p[i].W;
        sum += Y[i];
    }
    for (int i = 0; i < n; ++i) Y[i] /= sum;
}

VELA_HD double LiquidMixtureView::Tc(const double* X) const {
    double vTc = 0, vc = 0;
    for (int i = 0; i < n; ++i) {
        const double x1 = X[i] * p[i].Vc;
        vc += x1;
        vTc += x1 * p[i].Tc;
    }
    return vTc / vc;
}

VELA_HD double LiquidMixtureView::Tpt(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].Tt;
    return r;
}

VELA_HD double LiquidMixtureView::Tpc(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].Tc;
    return r;
}

VELA_HD double LiquidMixtureView::W(const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i) r += X[i] * p[i].W;
    return r;
}

VELA_HD double LiquidMixtureView::rho(double, double T, const double* X) const {
    double sumY = 0, v = 0;
    for (int i = 0; i < n; ++i) {
        if (!(X[i] > kSmall)) continue;
        const double r = p[i].rho(Ti(i, T));
        if (r > kSmall) {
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
        if (!(X[i] > kSmall)) continue;                        \
        const double Yi = X[i] * p[i].W;                       \
        sumY += Yi;                                            \
        r += Yi * p[i].fn(Ti(i, T));                           \
    }                                                          \
    return r / sumY;

VELA_HD double LiquidMixtureView::pv(double, double T, const double* X) const { VELA_LIQ_YAVG(pv) }
VELA_HD double LiquidMixtureView::hl(double, double T, const double* X) const { VELA_LIQ_YAVG(hl) }
VELA_HD double LiquidMixtureView::Cp(double, double T, const double* X) const { VELA_LIQ_YAVG(Cp) }
#undef VELA_LIQ_YAVG

VELA_HD double LiquidMixtureView::sigma(double pc, double T, const double* X) const {
    double Xs[kMaxLiquids];
    double XsSum = 0;
    for (int i = 0; i < n; ++i) {
        Xs[i] = X[i] * p[i].pv(Ti(i, T)) / pc;
        XsSum += Xs[i];
    }
    double r = 0;
    for (int i = 0; i < n; ++i) {
        Xs[i] /= XsSum;
        if (Xs[i] > kSmall) r += Xs[i] * p[i].sigma(Ti(i, T));
    }
    return r;
}

VELA_HD double LiquidMixtureView::mu(double, double T, const double* X) const {
    double r = 0;
    for (int i = 0; i < n; ++i)
        if (X[i] > kSmall) r += X[i] * std::log(p[i].mu(Ti(i, T)));
    return std::exp(r);
}

VELA_HD double LiquidMixtureView::kappa(double, double T, const double* X) const {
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

VELA_HD double LiquidMixtureView::D(double pc, double T, const double* X) const {
    double Dinv = 0;
    for (int i = 0; i < n; ++i)
        if (X[i] > kSmall) Dinv += X[i] / p[i].D(pc, Ti(i, T));
    return 1.0 / Dinv;
}

VELA_HD double LiquidMixtureView::pvInvert(double pc, const double* X) const {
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

LiquidMixtureView mixtureView(const LiquidMixture& m) {
    if (m.liquids.size() > static_cast<std::size_t>(kMaxLiquids))
        io::refuse("liquidProperties", "more than " + std::to_string(kMaxLiquids) + " liquid species");
    LiquidMixtureView v;
    v.n = static_cast<int>(m.liquids.size());
    for (int i = 0; i < v.n; ++i) v.p[i] = m.liquids[i];
    return v;
}

}  // namespace vela::thermo
