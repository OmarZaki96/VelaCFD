// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// OpenFOAM 13's population balance (multiphaseEuler populationBalanceModel)
// with one velocity group. The phase's volume fraction is split into size
// groups f_i of volume x_i = pi/6 dSph_i^3 (spherical shape), each solved
// after the phase fractions (only on the final outer corrector with
// solveOnFinalIterOnly):
//   ddt(alpha, f_i) + div(alphaPhi, f_i)
//     + Sp(-(1 - small) dilErr, f_i) + SuSp(-small dilErr, f_i)
//   == Su_i + Sp(Sp_i, f_i) + expansionSu_i + Sp(expansionSp_i, f_i)
//      - correction(Sp(max(residualAlpha - alpha, 0)/deltaT, f_i))
// with the birth (Su) and death (Sp) rates of coalescence
// (AdachiStuartFokkink) and breakup (Kusters, Laakkonen daughters), the
// expansion terms of a changing phase density (posPart/negPart of the
// phase's expansion rate moving volume between neighbouring groups), and
// the dilatation error ddt(alpha) + div(alphaPhi) - sum of the sources.
// The velocity group's correct then clips the groups at zero, scales them
// to add to one and sets the Sauter mean diameter 6 sum f/sum(f a/x).
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

constexpr double kPi = 3.14159265358979323846;

// The named-dictionary list entries of key (word { ... } ...), their names.
std::vector<std::pair<std::string, const io::Dictionary*>> modelList(const io::Dictionary& d, const std::string& key,
                                                                     std::vector<io::Dictionary>& store) {
    std::vector<std::pair<std::string, const io::Dictionary*>> out;
    const io::Entry* e = d.findEntry(key);
    if (!e) return out;
    e->markUsed();
    const auto bad = [&] { throw std::runtime_error(d.sourceName() + ": cannot read the list " + key); };
    if (!e->isStream()) bad();
    const io::TokenList& t = e->stream();
    std::size_t i = 0;
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    ++i;
    store.reserve(t.size());
    while (i < t.size() && !t[i].isPunct(')')) {
        if (i + 1 >= t.size() || !t[i].isWord() || !t[i + 1].isPunct('{')) bad();
        const std::string name = t[i].text;
        ++i;
        std::size_t depth = 0, j = i;
        std::string text;
        for (; j < t.size(); ++j) {
            if (t[j].isPunct('{')) ++depth;
            if (t[j].isPunct('}') && --depth == 0) break;
            if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
        }
        if (j >= t.size()) bad();
        store.push_back(io::parseDictionary(text, d.sourceName() + ": " + key + " " + name));
        out.emplace_back(name, nullptr);
        i = j + 1;
    }
    for (std::size_t k = 0; k < out.size(); ++k) out[k].second = &store[store.size() - out.size() + k];
    return out;
}

scalar entryScalar(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    e->markUsed();
    const io::TokenList& t = e->stream();
    // a plain number, or a dimensioned one (name [dims] value / [dims] value)
    for (std::size_t i = t.size(); i-- > 0;)
        if (t[i].isNumber()) return static_cast<scalar>(t[i].number());
    throw std::runtime_error(d.sourceName() + ": " + key + ": no value");
}

scalar entryScalarOr(const io::Dictionary& d, const std::string& key, scalar def) {
    return d.found(key) ? entryScalar(d, key) : def;
}

// LaakkonenDaughterSizeDistribution's antiderivative (OpenFOAM 13, in its
// operation order).
double laakkonenAntiderivative(double C4, double xk, double v, double bndr, double range) {
    return (4.0 / 3.0 + C4 / 3) *
           (std::pow(xk, -C4 - 3) * std::pow(xk - v, C4) * (v - xk) *
            ((C4 + 1) * (C4 + 2) * (C4 + 3) * (v * v * v) - (C4 + 1) * (C4 + 2) * (bndr * (C4 + 4) - 3 * xk) * (v * v) -
             2 * v * xk * (C4 + 1) * (bndr * (C4 + 4) - 3 * xk) - 2 * bndr * C4 * (xk * xk) + 6 * (xk * xk * xk) -
             8 * bndr * (xk * xk))) /
           (2 * range * (C4 + 4));
}

double laakkonenNik(double C4, const std::vector<scalar>& x, std::size_t i, std::size_t k) {
    const double x0 = x[0];
    const double xi = x[i] - x0;
    const double xk = x[k] - x0;
    const auto A = [&](double v, double b, double r) { return laakkonenAntiderivative(C4, xk, v, b, r); };
    if (i == 0) {
        const double xii = x[i + 1] - x0;
        if (k == 0) return 1;
        return A(xi, xii, xii - xi) - A(xii, xii, xii - xi);
    }
    if (i == k) {
        const double xm = x[i - 1] - x0;
        return A(xi, xm, xi - xm) - A(xm, xm, xi - xm);
    }
    const double xm = x[i - 1] - x0;
    const double xii = x[i + 1] - x0;
    return A(xi, xii, xii - xi) - A(xii, xii, xii - xi) + A(xi, xm, xi - xm) - A(xm, xm, xi - xm);
}

// populationBalanceModel::eta(i, v): the share of a new size v that goes
// to group i (linear between the neighbouring groups).
double popBalEta(const std::vector<scalar>& x, std::size_t i, double v) {
    const std::size_t n = x.size();
    const double xi = x[i];
    double a0 = 0, b0 = 1 / xi, a1 = 0, b1 = 1 / xi;
    if (i != 0) {
        const double xm = x[i - 1];
        a0 = -xm / (xi - xm);
        b0 = 1 / (xi - xm);
    }
    if (i != n - 1) {
        const double xp = x[i + 1];
        a1 = xp / (xp - xi);
        b1 = -1 / (xp - xi);
    }
    return std::max(std::min(a0 + b0 * v, a1 + b1 * v), 0.0);
}

VELA_HD inline scalar posPartS(scalar s) { return s > 0 ? s : scalar(0); }
VELA_HD inline scalar negPartS(scalar s) { return s < 0 ? s : scalar(0); }

}  // namespace

void TwoPhaseEulerSolver::readPopBal13(const io::Dictionary& pp) {
    PopBal13& pb = pb13_;
    const std::string src = pp.sourceName();
    const auto names = pp.get<std::vector<std::string>>("populationBalances");
    if (names.size() != 1)
        io::refuse("populationBalance", src + ": exactly one population balance is implemented (populationBalances "
                                              "names " +
                                              std::to_string(names.size()) + ")");
    if (pb.phase < 0) throw std::runtime_error(src + ": population balance " + names[0] + " has no velocityGroup phase");
    if (pb.name != names[0])
        throw std::runtime_error(src + ": velocityGroup of phase " + phases_[static_cast<std::size_t>(pb.phase)].name +
                                 " names population balance " + pb.name + ", not " + names[0]);
    const io::Dictionary* all = pp.findDict("populationBalanceCoeffs");
    const io::Dictionary* c = all ? all->findDict(pb.name) : nullptr;
    if (!c) throw std::runtime_error(src + ": populationBalanceCoeffs/" + pb.name + " not found");
    const std::string cont = c->get<std::string>("continuousPhase");
    for (std::size_t i = 0; i < phases_.size(); ++i)
        if (phases_[i].name == cont) pb.cont = static_cast<int>(i);
    if (pb.cont < 0) throw std::runtime_error(c->sourceName() + ": continuousPhase " + cont + " is not a phase");
    std::vector<io::Dictionary> store;
    for (const auto& m : modelList(*c, "coalescenceModels", store)) {
        PopBal13::Coalescence cm;
        const io::Dictionary& d = *m.second;
        if (m.first == "AdachiStuartFokkink") {
            cm.type = 0;
        } else if (m.first == "LehrMilliesMewes") {
            cm.type = 1;
            cm.uCrit = entryScalarOr(d, "uCrit", cm.uCrit);
            cm.alphaMax = entryScalarOr(d, "alphaMax", cm.alphaMax);
        } else if (m.first == "PrinceBlanch") {
            cm.type = 2;
            cm.C1 = entryScalarOr(d, "C1", cm.C1);
            cm.h0 = entryScalarOr(d, "h0", cm.h0);
            cm.hf = entryScalarOr(d, "hf", cm.hf);
            cm.turbulence = d.get<bool>("turbulence");
            cm.buoyancy = d.get<bool>("buoyancy");
            cm.laminarShear = d.get<bool>("laminarShear");
        } else {
            io::refuse("coalescenceModel", c->sourceName() + ": coalescence model " + m.first +
                                               " is not implemented on OpenFOAM 13's population balance "
                                               "(AdachiStuartFokkink, LehrMilliesMewes, PrinceBlanch)");
        }
        pb.coalescence.push_back(cm);
    }
    for (const auto& m : modelList(*c, "binaryBreakupModels", store)) {
        if (m.first != "LehrMilliesMewes")
            io::refuse("binaryBreakupModel", c->sourceName() + ": binary breakup model " + m.first +
                                                 " is not implemented on OpenFOAM 13's population balance "
                                                 "(LehrMilliesMewes)");
        ++pb.lehrBinary;
    }
    for (const auto& m : modelList(*c, "breakupModels", store)) {
        if (m.first != "Kusters")
            io::refuse("breakupModel", c->sourceName() + ": breakup model " + m.first +
                                           " is not implemented on OpenFOAM 13's population balance (Kusters)");
        const io::Dictionary& d = *m.second;
        const std::string dsd = d.get<std::string>("daughterSizeDistributionModel");
        if (dsd != "Laakkonen")
            io::refuse("daughterSizeDistributionModel", c->sourceName() + ": daughter size distribution " + dsd +
                                                            " is not implemented on OpenFOAM 13's population "
                                                            "balance (Laakkonen)");
        PopBal13::Kusters k;
        k.B = entryScalar(d, "B");
        k.dP = entryScalar(d, "dP");
        k.kc = entryScalarOr(d, "kc", 1);
        k.Df = entryScalar(d, "Df");
        k.C4 = entryScalarOr(d, "C4", scalar(18.25));
        pb.kusters.push_back(k);
    }
    for (const char* k : {"coalescenceModels", "binaryBreakupModels", "breakupModels", "continuousPhase"})
        if (const io::Entry* e = c->findEntry(k)) e->markUsed();
    for (const char* k : {"nucleationModels", "driftModels"})
        if (c->found(k))
            io::refuse("populationBalance", c->sourceName() + ": " + k +
                                                " are not implemented on OpenFOAM 13's population balance");
}

void TwoPhaseEulerSolver::initPopBal13() {
    PopBal13& pb = pb13_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const std::size_t n = pb.x.size();
    // f<i>.<phase>, else fDefault.<phase> (MUST_READ when a group's own
    // file is missing).
    pb.f.clear();
    pb.fData.clear();
    for (std::size_t i = 0; i < n; ++i) {
        const std::string name = "f" + std::to_string(i) + "." + ph.name;
        io::FieldData data;
        if (case_.hasField(name, startTimeName_)) {
            log_ << "Reading field " << name << "\n\n";
            data = case_.readField(name, startTimeName_);
        } else {
            data = case_.readField("fDefault." + ph.name, startTimeName_);
            data.name = name;
        }
        pb.fData.push_back(std::move(data));
        pb.f.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pb.fData.back())));
        ctx_->registry().add(*pb.f.back());
    }
    pb.Su.clear();
    pb.Sp.clear();
    for (std::size_t i = 0; i < n; ++i) {
        Array<scalar> a, b;
        zeroedArrayS(a, nc);
        zeroedArrayS(b, nc);
        pb.Su.push_back(std::move(a));
        pb.Sp.push_back(std::move(b));
    }
    zeroedArrayS(pb.expansion, nc);
    zeroedArrayS(pb.dilErr, nc);
    // Section boundaries v and the binary breakup widths delta[i][j]
    // (populationBalanceModel's constructor), then its pairs: for each
    // parent i, daughters j = 0, 1, ... while delta[j][i] != 0.
    pb.delta.clear();
    pb.binaryPairs.clear();
    if (pb.lehrBinary > 0) {
        std::vector<double> vb(n + 1);
        vb[0] = pb.x[0];
        for (std::size_t i = 1; i < n; ++i) vb[i] = (static_cast<double>(pb.x[i - 1]) + pb.x[i]) / 2;
        vb[n] = pb.x[n - 1];
        pb.delta.assign(n, std::vector<double>(n, 0));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                const double h = 0.5 * static_cast<double>(pb.x[j]);
                double d = vb[i + 1] - vb[i];
                if (vb[i] < h && h < vb[i + 1])
                    d = std::abs(h - vb[i]);
                else if (h <= vb[i])
                    d = 0;
                pb.delta[i][j] = d;
            }
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n && pb.delta[j][i] != 0; ++j) pb.binaryPairs.emplace_back(i, j);
    }
    for (PopBal13::Kusters& k : pb.kusters) {
        k.nik.assign(n, {});
        for (std::size_t kk = 0; kk < n; ++kk)
            for (std::size_t i = 0; i <= kk; ++i)
                k.nik[kk].push_back(static_cast<scalar>(laakkonenNik(static_cast<double>(k.C4), pb.x, i, kk)));
    }
    ph.dIate = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + ph.name));
    popBal13Diameter();
}

void TwoPhaseEulerSolver::popBal13Diameter() {
    // velocityGroup::dsm(): 6 sum max(f, rootVSmall) / sum(max(f,
    // rootVSmall) a/x), a = 6/dSph x (spherical).
    const PopBal13& pb = pb13_;
    Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField sumF = calculated(ctx, "sumFi");
    fv::volScalarField sumA = calculated(ctx, "sumFiAbyV");
    {
        const SW a = wr(sumF);
        const SW b = wr(sumA);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                a(k, bf) = 0;
                b(k, bf) = 0;
            });
    }
    const scalar rvs = std::sqrt(std::numeric_limits<scalar>::min());
    for (std::size_t i = 0; i < pb.f.size(); ++i) {
        const SP f = rd(*pb.f[i]);
        const SW a = wr(sumF);
        const SW b = wr(sumA);
        const scalar xi = pb.x[i];
        const scalar ai = (scalar(6) / pb.dSph[i]) * xi;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                const scalar m = f(k, bf) > rvs ? f(k, bf) : rvs;
                a(k, bf) = a(k, bf) + m;
                b(k, bf) = b(k, bf) + (m * ai) / xi;
            });
    }
    const SP a = rd(sumF);
    const SP b = rd(sumA);
    const SW o = wr(*ph.dIate);
    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = (scalar(6) * a(k, bf)) / b(k, bf); });
}

void TwoPhaseEulerSolver::popBal13Sources() {
    PopBal13& pb = pb13_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const std::size_t n = pb.x.size();
    const Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const Phase& pc = phases_[static_cast<std::size_t>(pb.cont)];
    for (std::size_t i = 0; i < n; ++i) {
        scalar* su = pb.Su[i].data();
        scalar* sp = pb.Sp[i].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                su[c] = 0;
                sp[c] = 0;
            });
    }
    if (pb.coalescence.empty() && pb.kusters.empty() && pb.lehrBinary == 0) return;
    const fv::volScalarField* epsF = pc.turbulence ? pc.turbulence->findField("epsilon") : nullptr;
    if (!epsF)
        io::refuse("populationBalance", "the coalescence and breakup models need the continuous phase " + pc.name +
                                            "'s turbulence epsilon");
    const scalar* eps = epsF->internal().data();
    fv::volScalarField nucF = calculated(ctx, "nu");
    phaseNu(pb.cont, nucF);
    const scalar* nu = nucF.internal().data();
    const scalar* al = ph.alpha->internal().data();
    Array<scalar> rateA(nc);
    scalar* rate = rateA.data();
    // popBal_.alphas(): the velocity groups' fraction (one phase here).
    const scalar resA = ph.residualAlpha;
    // popBal_.sigmaWithContinuousPhase(phase).
    const auto sigmaOf = [&](const std::string& what) {
        scalar sigma = sigma_;
        if (multiphaseSystem_) {
            bool found = false;
            for (const MPair& pr : mpairs_)
                if ((pr.a == pb.phase && pr.b == pb.cont) || (pr.b == pb.phase && pr.a == pb.cont)) {
                    sigma = pr.sigma;
                    found = true;
                }
            if (!found)
                io::refuse("populationBalance", what + ": no surface tension of " + ph.name + " and " + pc.name);
        }
        return sigma;
    };
    const scalar* rc = pc.thermo->rhoField()->internal().data();
    if (!pb.coalescence.empty()) {
        bool needShear = false, needSigma = false;
        for (const PopBal13::Coalescence& cm : pb.coalescence) {
            needShear = needShear || (cm.type == 2 && cm.laminarShear);
            needSigma = needSigma || cm.type == 2;
        }
        const scalar sigma = needSigma ? sigmaOf("PrinceBlanch coalescence") : scalar(0);
        // PrinceBlanch::precompute: sqrt(2) |symm(grad(U_c))|.
        Array<scalar> shearA(needShear ? nc : 0);
        if (needShear) {
            const auto gU = fv::fvc::grad(*pc.U, schemes_.grad("grad(" + pc.U->name() + ")"));
            const Tensor* g = gU.internal().data();
            scalar* o = shearA.data();
            const scalar s2 = static_cast<scalar>(std::sqrt(2.0));
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Tensor& G = g[c];
                    const scalar xy = scalar(0.5) * (G.xy + G.yx), xz = scalar(0.5) * (G.xz + G.zx),
                                 yz = scalar(0.5) * (G.yz + G.zy);
                    const scalar m2 =
                        ((((((((G.xx * G.xx + xy * xy) + xz * xz) + xy * xy) + G.yy * G.yy) + yz * yz) + xz * xz) +
                          yz * yz) +
                         G.zz * G.zz);
                    o[c] = s2 * std::sqrt(m2);
                });
        }
        const scalar* shear = shearA.data();
        const scalar magG = magV(g_);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const scalar dij = pb.dSph[i] + pb.dSph[j];
                parallel_for(nc, VELA_LAMBDA(label c) { rate[c] = 0; });
                for (const PopBal13::Coalescence& cm : pb.coalescence) {
                    if (cm.type == 0) {
                        // AdachiStuartFokkink: (4/3) sqrt(0.3 pi epsilon/nu) (d_i + d_j)^3
                        const scalar c03pi = static_cast<scalar>(0.3 * kPi);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                rate[c] = rate[c] +
                                          (scalar(4.0 / 3.0) * std::sqrt(c03pi * eps[c] / nu[c])) * (dij * dij * dij);
                            });
                    } else if (cm.type == 1) {
                        // LehrMilliesMewes: pi/4 (d_i + d_j)^2 min(uChar, uCrit)
                        // exp(-(cbrt(alphaMax)/cbrt(max(alphas, ra_i)) - 1)^2),
                        // uChar = max(sqrt(2) cbrt(eps) sqrt(cbrt(d_i^2) +
                        // cbrt(d_j^2)), |U_i - U_j|) (one phase: 0).
                        const scalar sq = static_cast<scalar>(
                            std::sqrt(std::cbrt(static_cast<double>(pb.dSph[i]) * pb.dSph[i]) +
                                      std::cbrt(static_cast<double>(pb.dSph[j]) * pb.dSph[j])));
                        const scalar s2 = static_cast<scalar>(std::sqrt(2.0));
                        const scalar pi4 = static_cast<scalar>(kPi / 4);
                        const scalar uCrit = cm.uCrit;
                        const scalar cbrtMax = std::cbrt(cm.alphaMax);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar uChar = maxS((s2 * std::cbrt(eps[c])) * sq, scalar(0));
                                const scalar e = cbrtMax / std::cbrt(maxS(al[c], resA)) - scalar(1);
                                rate[c] = rate[c] + ((pi4 * (dij * dij)) * minS(uChar, uCrit)) * std::exp(-(e * e));
                            });
                    } else {
                        // PrinceBlanch: collision efficiency exp(-sqrt(rij^3
                        // rho_c/(16 sigma)) log(h0/hf) cbrt(eps)/rij^(2/3)),
                        // rij = 1/(1/d_i + 1/d_j); turbulence C1 pi (d_i +
                        // d_j)^2 cbrt(eps) sqrt(d_i^(2/3) + d_j^(2/3)),
                        // buoyancy pi/4 (d_i + d_j)^2 |u_i - u_j|, u =
                        // sqrt(2.14 sigma/(rho_c d) + 0.505 |g| d), laminar
                        // shear (d_i + d_j)^3/6 shear.
                        const scalar di = pb.dSph[i], dj = pb.dSph[j];
                        const scalar rij = scalar(1) / (scalar(1) / di + scalar(1) / dj);
                        const scalar rij3 = rij * (rij * rij);
                        const scalar lhh = std::log(cm.h0 / cm.hf);
                        const scalar rij23 = std::pow(rij, scalar(2.0 / 3.0));
                        const scalar turb = (cm.C1 * static_cast<scalar>(kPi)) * (dij * dij);
                        const scalar sq23 =
                            std::sqrt(std::pow(di, scalar(2.0 / 3.0)) + std::pow(dj, scalar(2.0 / 3.0)));
                        const scalar Sij = static_cast<scalar>(kPi / 4) * (dij * dij);
                        const scalar lam = (dij * (dij * dij)) / scalar(6);
                        const bool tOn = cm.turbulence, bOn = cm.buoyancy, lOn = cm.laminarShear;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar ce = std::exp(((-std::sqrt(rij3 * rc[c] / (scalar(16) * sigma))) * lhh) *
                                                           std::cbrt(eps[c]) / rij23);
                                scalar r = rate[c];
                                if (tOn) r = r + ((turb * std::cbrt(eps[c])) * sq23) * ce;
                                if (bOn) {
                                    const scalar ui =
                                        std::sqrt(scalar(2.14) * sigma / (rc[c] * di) + (scalar(0.505) * magG) * di);
                                    const scalar uj =
                                        std::sqrt(scalar(2.14) * sigma / (rc[c] * dj) + (scalar(0.505) * magG) * dj);
                                    r = r + (Sij * std::abs(ui - uj)) * ce;
                                }
                                if (lOn) r = r + (lam * shear[c]) * ce;
                                rate[c] = r;
                            });
                    }
                }
                const scalar* fi = pb.f[i]->internal().data();
                const scalar* fj = pb.f[j]->internal().data();
                // birthByCoalescence(i, j)
                const double v = static_cast<double>(pb.x[i]) + static_cast<double>(pb.x[j]);
                for (std::size_t k = i; k < n; ++k) {
                    const double eta = popBalEta(pb.x, k, v);
                    if (eta == 0) continue;
                    const double xk = pb.x[k];
                    const scalar s = static_cast<scalar>(
                        (i == j ? (0.5 * xk) / (static_cast<double>(pb.x[i]) * pb.x[j]) : xk / (static_cast<double>(pb.x[i]) * pb.x[j])) * eta);
                    scalar* su = pb.Su[k].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) { su[c] = su[c] + ((((s * rate[c]) * fi[c]) * al[c]) * fj[c]) * al[c]; });
                }
                // deathByCoalescence(i, j)
                const scalar xi = pb.x[i], xj = pb.x[j];
                scalar* spi = pb.Sp[i].data();
                scalar* spj = pb.Sp[j].data();
                const bool same = i == j;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        spi[c] = spi[c] - (((rate[c] * al[c]) * fj[c]) * al[c]) / xj;
                        if (!same) spj[c] = spj[c] - (((rate[c] * al[c]) * fi[c]) * al[c]) / xi;
                    });
            }
    }
    for (std::size_t k = 0; k < n; ++k)
        for (const PopBal13::Kusters& m : pb.kusters) {
            // Kusters: sqrt(4 epsilon/(15 pi nu)) exp(-B/(dP 0.5 ((d/dP)^Df/kc)^(1/Df))/epsilon)
            const scalar inner = static_cast<scalar>(
                std::pow(std::pow(static_cast<double>(pb.dSph[k]) / m.dP, static_cast<double>(m.Df)) / m.kc,
                         1 / static_cast<double>(m.Df)));
            const scalar denom = (m.dP * scalar(0.5)) * inner;
            const scalar c15pi = static_cast<scalar>(15 * kPi);
            const scalar B = m.B;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    rate[c] = std::sqrt(scalar(4) * eps[c] / (c15pi * nu[c])) * std::exp(-B / denom / eps[c]);
                });
            const scalar* fk = pb.f[k]->internal().data();
            for (std::size_t i = 0; i <= k; ++i) {
                const scalar s = static_cast<scalar>((static_cast<double>(pb.x[i]) * m.nik[k][i]) / pb.x[k]);
                scalar* su = pb.Su[i].data();
                parallel_for(nc, VELA_LAMBDA(label c) { su[c] = su[c] + ((s * rate[c]) * fk[c]) * al[c]; });
            }
            scalar* sp = pb.Sp[k].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] - rate[c] * al[c]; });
        }
    if (pb.lehrBinary > 0) {
        // LehrMilliesMewes binary breakup of parent p into daughter d:
        // L = (sigma/rho_c)^0.6/eps^0.4, T = (sigma/rho_c)^0.4/eps^0.6.
        const scalar sigma = sigmaOf("LehrMilliesMewes binary breakup");
        for (const auto& pr : pb.binaryPairs) {
            const std::size_t p = pr.first, d = pr.second;
            const scalar dp = pb.dSph[p], dd = pb.dSph[d];
            const scalar s2 = static_cast<scalar>(std::sqrt(2.0));
            const scalar pi15 = static_cast<scalar>(std::pow(kPi, 1.5));
            const scalar p04 = static_cast<scalar>(std::pow(2.0, 0.4));
            const scalar p115 = static_cast<scalar>(std::pow(2.0, 1.0 / 15.0));
            const scalar small = std::numeric_limits<scalar>::epsilon();
            const int nm = pb.lehrBinary;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar sr = sigma / rc[c];
                    const scalar L = std::pow(sr, scalar(3.0 / 5.0)) / std::pow(eps[c], scalar(2.0 / 5.0));
                    const scalar T = std::pow(sr, scalar(2.0 / 5.0)) / std::pow(eps[c], scalar(3.0 / 5.0));
                    const scalar a = dp / L, b = dd / L;
                    const scalar lb = std::log(p04 * dd / L);
                    const scalar r = (((((scalar(0.5) * std::pow(a, scalar(5.0 / 3.0))) * std::exp(-s2 / (a * (a * a)))) *
                                        scalar(6)) /
                                       pi15) /
                                      (b * (b * b))) *
                                     std::exp(scalar(-9.0 / 4.0) * (lb * lb)) /
                                     maxS(scalar(1) + std::erf(scalar(1.5) * std::log(p115 * dp / L)), small) /
                                     (T * (L * (L * L)));
                    rate[c] = scalar(0);
                    for (int m = 0; m < nm; ++m) rate[c] = rate[c] + r;
                });
            const scalar* fp = pb.f[p]->internal().data();
            // birthByBinaryBreakup(d, p): Su = rate f_p alpha; the daughter
            // gets x_d delta[d][p]/x_p Su, and the rest v = x_p - x_d goes
            // to groups k <= p by eta(k, v).
            const scalar del = static_cast<scalar>(pb.delta[d][p]);
            {
                const scalar s = static_cast<scalar>((static_cast<double>(pb.x[d]) * pb.delta[d][p]) / pb.x[p]);
                scalar* su = pb.Su[d].data();
                parallel_for(nc, VELA_LAMBDA(label c) { su[c] = su[c] + s * ((rate[c] * fp[c]) * al[c]); });
            }
            const double v = static_cast<double>(pb.x[p]) - pb.x[d];
            for (std::size_t k = 0; k <= p; ++k) {
                const double eta = popBalEta(pb.x, k, v);
                if (eta == 0) continue;
                const scalar s = static_cast<scalar>(((static_cast<double>(pb.x[k]) * pb.delta[d][p]) * eta) / pb.x[p]);
                scalar* su = pb.Su[k].data();
                parallel_for(nc, VELA_LAMBDA(label c) { su[c] = su[c] + s * ((rate[c] * fp[c]) * al[c]); });
            }
            // deathByBinaryBreakup(d, p): Sp_p -= alpha rate delta[d][p].
            scalar* sp = pb.Sp[p].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] - (al[c] * rate[c]) * del; });
        }
    }
}

void TwoPhaseEulerSolver::solvePopBal13(bool finalIter) {
    PopBal13& pb = pb13_;
    const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
    const bool finalOnly = sd.getOrDefault<bool>("solveOnFinalIterOnly", false);
    if (finalOnly && !finalIter) return;
    if (cn_) io::refuse("populationBalance", "OpenFOAM 13's population balance with CrankNicolson ddt");
    const label nCorr = sd.found("nCorrectors") ? sd.get<label>("nCorrectors") : sd.get<label>("nCorr");
    const double tol = sd.get<double>("tolerance");
    const long interval = sd.getOrDefault<long>("sourceUpdateInterval", 1);
    const bool updateSrc = pb.counter % interval == 0;
    ++pb.counter;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const std::size_t n = pb.x.size();
    Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    // fvModels on the phase: mass sources only (their size-group values
    // from the fields' `sources`); the continuity part S/V enters the
    // dilatation error.
    Array<scalar> massS;
    bool hasMass = false;
    if (fvOptions_ && !fvOptions_->options().empty())
        for (const auto& o : fvOptions_->options()) {
            if (!o->isActive()) continue;
            const bool onPhase =
                o->applyToField(ph.alpha->name()) >= 0 || o->applyToField("thermo:rho." + ph.name) >= 0;
            if (!onPhase) continue;
            if (o->type() != "foundationMassSource")
                io::refuse("populationBalance", "fvModels " + o->type() + " on the velocity group phase " + ph.name +
                                                    " (OpenFOAM 13's population balance model sources)");
            if (!hasMass) zeroedArrayS(massS, nc);
            hasMass = true;
            o->addMassSource(massS.data());
        }
    if (!ph.hasAlpha0) {
        ph.alpha0 = ph.alpha->internal().clone();
        ph.alpha0B = ph.alpha->boundary().clone();
        ph.hasAlpha0 = true;
    }
    const RDt rt = rdt();
    const scalar* a = ph.alpha->internal().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* r = ph.thermo->rhoField()->internal().data();
    const scalar* r0 = ph.rho0.data();
    // precomputeExpansion: -(ddt(alpha, rho) + div(alphaRhoPhi))/rho +
    // ddt(alpha) + div(alphaPhi); computeDilatationErrors' first part.
    Array<scalar> ddtDiv(nc);
    scalar* dd = ddtDiv.data();
    {
        const auto dARP = fv::fvc::div(*ph.alphaRhoPhi);
        const auto dAP = fv::fvc::div(*ph.alphaPhi);
        const scalar* d1 = dARP.internal().data();
        const scalar* d2 = dAP.internal().data();
        scalar* e = pb.expansion.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar A = rt[c] * (a[c] * r[c] - a0[c] * r0[c]);
                const scalar C = rt[c] * (a[c] - a0[c]);
                e[c] = ((-(A + d1[c])) / r[c] + C) + d2[c];
                dd[c] = C + d2[c];
            });
        if (hasMass) {
            const scalar* ms = massS.data();
            const scalar* V = v.m.V;
            parallel_for(nc, VELA_LAMBDA(label c) { dd[c] = dd[c] - (ms[c] / V[c]) / r[c]; });
        }
    }
    const scalar* er = pb.expansion.data();
    const std::vector<scalar>& x = pb.x;
    // expansionSu(i), expansionSp(i)
    const auto expansionSu = [&](std::size_t i, Array<scalar>& out) {
        scalar* o = out.data();
        const bool lo = i != 0, hi = i != n - 1;
        const scalar* fm = lo ? pb.f[i - 1]->internal().data() : nullptr;
        const scalar* fp = hi ? pb.f[i + 1]->internal().data() : nullptr;
        const scalar xi = x[i], dm = lo ? x[i] - x[i - 1] : scalar(1), dp = hi ? x[i + 1] - x[i] : scalar(1);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar s = 0;
                if (lo) s = ((posPartS(er[c]) * xi) / dm) * fm[c];
                if (hi) {
                    const scalar t = ((-negPartS(er[c]) * xi) / dp) * fp[c];
                    s = lo ? s + t : t;
                }
                o[c] = s;
            });
    };
    const auto expansionSp = [&](std::size_t i, Array<scalar>& out) {
        scalar* o = out.data();
        const bool lo = i != 0, hi = i != n - 1;
        const scalar xi = x[i], dm = lo ? x[i] - x[i - 1] : scalar(1), dp = hi ? x[i + 1] - x[i] : scalar(1);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar s = lo ? (negPartS(er[c]) * xi) / dm : negPartS(er[c]);
                if (hi)
                    s = s - (posPartS(er[c]) * xi) / dp;
                else
                    s = s + posPartS(er[c]);
                o[c] = s;
            });
    };
    std::vector<Array<scalar>> eSu(n), eSp(n);
    const Phase& pc = phases_[static_cast<std::size_t>(pb.cont)];
    (void)pc;
    label iCorr = 0;
    double maxRes = 1;
    while (++iCorr <= nCorr && maxRes > tol) {
        log_ << "populationBalance " << pb.name << ": Iteration " << iCorr << "\n";
        if (updateSrc) popBal13Sources();
        for (std::size_t i = 0; i < n; ++i) {
            eSu[i] = Array<scalar>(nc);
            eSp[i] = Array<scalar>(nc);
            expansionSu(i, eSu[i]);
            expansionSp(i, eSp[i]);
        }
        // computeDilatationErrors
        {
            scalar* de = pb.dilErr.data();
            parallel_for(nc, VELA_LAMBDA(label c) { de[c] = dd[c]; });
            for (std::size_t i = 0; i < n; ++i) {
                const scalar* su = pb.Su[i].data();
                const scalar* sp = pb.Sp[i].data();
                const scalar* esu = eSu[i].data();
                const scalar* esp = eSp[i].data();
                const scalar* f = pb.f[i]->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) { de[c] = de[c] - ((su[c] + esu[c]) + (sp[c] + esp[c]) * f[c]); });
            }
        }
        maxRes = 0;
        const scalar small = std::numeric_limits<scalar>::epsilon();
        const scalar resA = ph.residualAlpha;
        const scalar* de = pb.dilErr.data();
        for (std::size_t i = 0; i < n; ++i) {
            fv::volScalarField& f = *pb.f[i];
            if (f.nOldTimes() == 0) f.storeOldTime();
            const std::string fn = f.name();
            const fv::GradScheme gs = schemes_.grad("grad(" + fn + ")");
            if (schemes_.ddt("ddt(" + ph.alpha->name() + "," + fn + ")").kind != fv::DdtScheme::Kind::Euler)
                io::refuse("populationBalance", "OpenFOAM 13's size-group equations need the Euler ddt scheme");
            // expansionSu(i) reads the neighbouring groups as they stand when
            // this group's equation is built: f_{i-1} already solved.
            expansionSu(i, eSu[i]);
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaPhi, f, schemes_.div("div(" + ph.alphaPhi->name() + "," + fn + ")"), gs);
            Array<scalar> spA(nc), suspA(nc), su(nc), rhsSp(nc);
            {
                scalar* sp1 = spA.data();
                scalar* sp2 = suspA.data();
                scalar* s = su.data();
                scalar* rs = rhsSp.data();
                const scalar* su0 = pb.Su[i].data();
                const scalar* esu = eSu[i].data();
                const scalar* sp0 = pb.Sp[i].data();
                const scalar* esp = eSp[i].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        sp1[c] = -(scalar(1) - small) * de[c];
                        sp2[c] = -small * de[c];
                        s[c] = su0[c] + esu[c];
                        rs[c] = -(sp0[c] + esp[c]);
                    });
            }
            // fvm::ddt(alpha, f) (Euler) and correction(fvm::Sp(max(ra -
            // alpha, 0)/deltaT, f)).
            {
                scalar* md = M.ldu().diag().data();
                scalar* ms = M.source().data();
                const scalar* fo = f.oldTime().data();
                const scalar* fc = f.internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        md[c] += (rt[c] * a[c]) * v.m.V[c];
                        ms[c] += ((rt[c] * a0[c]) * fo[c]) * v.m.V[c];
                        const scalar cr = rt.byDt(resA - a[c] > 0 ? resA - a[c] : scalar(0), c);
                        md[c] += v.m.V[c] * cr;
                        ms[c] += (v.m.V[c] * cr) * fc[c];
                    });
            }
            M.addSp(spA);
            M.addSuSp(suspA);
            M.addSource(su, 1);
            M.addSp(rhsSp);
            if (hasMass) {
                // fvModels.source(alpha, rho, f)/rho.
                fv::fvScalarMatrix Mo(f);
                fvOptions_->addSup(Mo);
                scalar* md = M.ldu().diag().data();
                scalar* ms = M.source().data();
                const scalar* od = Mo.ldu().diag().data();
                const scalar* os = Mo.source().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        md[c] += od[c] / r[c];
                        ms[c] += os[c] / r[c];
                    });
            }
            const double relax = fv::relaxFactor(case_.fvSolution(), "equations", fn, finalIter);
            if (relax > 0) M.relax(static_cast<scalar>(relax));
            const auto res = M.solve(linearSolver(finalIter ? fn + "Final" : fn));
            logSolve(res);
            for (const auto& r : res) maxRes = std::max(maxRes, static_cast<double>(r.initialResidual));
        }
    }
}

void TwoPhaseEulerSolver::correctPopBal13(bool finalIter) {
    PopBal13& pb = pb13_;
    const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
    if (sd.getOrDefault<bool>("solveOnFinalIterOnly", false) && !finalIter) return;
    const fv::FvContext& ctx = *ctx_;
    if (sd.getOrDefault<bool>("scale", true)) {
        // velocityGroup::scale(): f = max(f, 0), f /= sum f; fixed-value
        // patches keep their values.
        const auto keepFixed = [&](fv::volScalarField& f, const Array<scalar>& keep) {
            for (label p = 0; p < f.nPatches(); ++p) {
                const fv::PatchField<scalar>& pf = f.patchField(p);
                if (!pf.fixesValue()) continue;
                const label s0 = pf.boundaryStart(), sz = pf.size();
                scalar* fb = f.boundary().data();
                const scalar* kb = keep.data();
                parallel_for(sz, VELA_LAMBDA(label k) { fb[s0 + k] = kb[s0 + k]; });
            }
        };
        for (auto& fp : pb.f) {
            fv::volScalarField& f = *fp;
            Array<scalar> keep = f.boundary().clone();
            const SW o = wr(f);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) > 0 ? o(k, bf) : scalar(0); });
            keepFixed(f, keep);
        }
        fv::volScalarField fs = calculated(ctx, "sumSizeGroups");
        {
            const SW o = wr(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = 0; });
        }
        for (auto& fp : pb.f) {
            const SP x = rd(*fp);
            const SW o = wr(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) + x(k, bf); });
        }
        for (auto& fp : pb.f) {
            fv::volScalarField& f = *fp;
            Array<scalar> keep = f.boundary().clone();
            const SW o = wr(f);
            const SP s = rd(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) / s(k, bf); });
            keepFixed(f, keep);
            f.correctBoundaryConditions();
        }
    }
    popBal13Diameter();
}

}  // namespace vela::solvers
