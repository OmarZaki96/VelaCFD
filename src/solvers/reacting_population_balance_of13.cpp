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
#include <cstdlib>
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
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

namespace {
// OpenFOAM 14 renamed the population balance's field sources (same
// arithmetic): the OpenFOAM 13 name of a source type.
std::string of13SourceType(const std::string& t) {
    if (io::foundationVersion() < 14) return t;
    static const std::pair<const char*, const char*> names[] = {
        {"distributionGroupFraction", "distributionSizeGroup"},
        {"interfacialGrowthGroupFraction", "interfacialGrowthSizeGroup"},
        {"singleGroupFraction", "singleSizeGroup"},
        {"growthGroupFraction", "growthSizeGroup"},
        {"nucleationGroupFraction", "nucleationSizeGroup"},
        {"ParkRogakGroupSurfaceAreaVolumeRatio", "ParkRogakSurfaceAreaVolumeRatio"},
        {"hardSphereGroupSurfaceAreaVolumeRatio", "hardSphereSurfaceAreaVolumeRatio"},
        {"uniformFixedValueGroupSurfaceAreaVolumeRatio", "uniformFixedValueSurfaceAreaVolumeRatio"},
        {"interfacialGrowthGroupSurfaceAreaVolumeRatio", "interfacialGrowthSurfaceAreaVolumeRatio"}};
    for (const auto& [a, b] : names)
        if (t == a) return b;
    return t;
}
}  // namespace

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
        io::refuse("populationBalance", src +
                                            ": exactly one population balance is implemented (populationBalances "
                                            "names " +
                                            std::to_string(names.size()) + ")");
    if (pb.phase < 0)
        throw std::runtime_error(src + ": population balance " + names[0] + " has no velocityGroup phase");
    pb.vgBegin.push_back(pb.x.size());
    if (pb.x.size() < 3)
        throw std::runtime_error(src + ": population balance " + pb.name +
                                 " requires a minimum number of three sizeGroups to be specified.");
    if (pb.vgs.size() > 1)
        for (int p : pb.vgs) {
            const Phase& ph = phases_[static_cast<std::size_t>(p)];
            if (ph.multiComponent || ph.stationary)
                io::refuse("populationBalance", src + ": " + ph.name +
                                                    ": several velocity groups with species transfer, or a "
                                                    "stationary group phase, are not implemented (OpenFOAM 13; "
                                                    "pure moving phases)");
        }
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
        } else if (m.first == "DahnekeInterpolation") {
            cm.type = 3;
            cm.sigma = entryScalar(d, "sigma");
            cm.A1 = entryScalarOr(d, "A1", cm.A1);
            cm.A2 = entryScalarOr(d, "A2", cm.A2);
            cm.A3 = entryScalarOr(d, "A3", cm.A3);
        } else {
            io::refuse("coalescenceModel", c->sourceName() + ": coalescence model " + m.first +
                                               " is not implemented on OpenFOAM 13's population balance "
                                               "(AdachiStuartFokkink, LehrMilliesMewes, PrinceBlanch, "
                                               "DahnekeInterpolation)");
        }
        if (pb.fractal && cm.type != 3)
            io::refuse("coalescenceModel", c->sourceName() + ": coalescence model " + m.first +
                                               " with the fractal shape model is not implemented "
                                               "(DahnekeInterpolation)");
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
    if (pb.fractal && (pb.lehrBinary > 0 || !pb.kusters.empty()))
        io::refuse("breakupModel", c->sourceName() + ": breakup with the fractal shape model is not implemented");
    // fvModels KochFriedlanderSintering of this population balance (the
    // fractal groups' kappa equations).
    pb.sintering.clear();
    for (const auto& o : fvOptions_->options()) {
        if (o->type() != "foundationPopulationBalanceSource") continue;
        const io::Dictionary& od = o->optionDict();
        const std::string model = od.get<std::string>("model");
        if (model != "KochFriedlanderSintering")
            io::refuse("fvModel", "fvModels/" + o->name() + ": " + model + " is not implemented");
        if (od.get<std::string>("populationBalance") != pb.name)
            throw std::runtime_error("fvModels/" + o->name() + ": unknown population balance " +
                                     od.get<std::string>("populationBalance"));
        if (!pb.fractal)
            io::refuse("fvModel", "fvModels/" + o->name() + ": KochFriedlanderSintering without fractal size groups");
        PopBal13::Sintering sm;
        sm.name = o->name();
        sm.Cs = entryScalar(od, "Cs");
        sm.n = entryScalar(od, "n");
        sm.m = entryScalar(od, "m");
        sm.Ta = entryScalar(od, "Ta");
        sm.dpMin = entryScalarOr(od, "dpMin", 0);
        pb.sintering.push_back(sm);
    }
    for (const char* k : {"coalescenceModels", "binaryBreakupModels", "breakupModels", "continuousPhase"})
        if (const io::Entry* e = c->findEntry(k)) e->markUsed();
    for (const char* k : {"nucleationModels", "driftModels"})
        if (c->found(k))
            io::refuse("populationBalance",
                       c->sourceName() + ": " + k + " are not implemented on OpenFOAM 13's population balance");
}

int TwoPhaseEulerSolver::popBal13Group(int phase) const {
    for (std::size_t g = 0; g < pb13_.vgs.size(); ++g)
        if (pb13_.vgs[g] == phase) return static_cast<int>(g);
    return -1;
}

void TwoPhaseEulerSolver::initPopBal13() {
    PopBal13& pb = pb13_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const std::size_t n = pb.x.size();
    // f<i>.<phase> (i counts the size groups of the whole population
    // balance), else fDefault.<phase> (MUST_READ when a group's own file is
    // missing).
    pb.f.clear();
    pb.fData.clear();
    for (std::size_t i = 0; i < n; ++i) {
        const Phase& ph = phases_[static_cast<std::size_t>(pb.gph[i])];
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
    // fractal: kappa<i>.<phase>, else kappaDefault.<phase> (MUST_READ).
    pb.kappa.clear();
    pb.kappaData.clear();
    pb.kappaSu.clear();
    pb.dColl.clear();
    if (pb.fractal) {
        for (std::size_t i = 0; i < n; ++i) {
            const Phase& ph = phases_[static_cast<std::size_t>(pb.gph[i])];
            const std::string name = "kappa" + std::to_string(i) + "." + ph.name;
            io::FieldData data;
            if (case_.hasField(name, startTimeName_)) {
                log_ << "Reading field " << name << "\n\n";
                data = case_.readField(name, startTimeName_);
            } else {
                data = case_.readField("kappaDefault." + ph.name, startTimeName_);
                data.name = name;
            }
            pb.kappaData.push_back(std::move(data));
            pb.kappa.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pb.kappaData.back())));
            ctx_->registry().add(*pb.kappa.back());
            Array<scalar> a, b;
            zeroedArrayS(a, nc);
            zeroedArrayS(b, nc);
            pb.kappaSu.push_back(std::move(a));
            pb.dColl.push_back(std::move(b));
        }
        popBal13CollisionDiameters();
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
    pb.expansion.clear();
    pb.expansion.resize(phases_.size());
    pb.dilErr.clear();
    pb.dilErr.resize(phases_.size());
    for (int p : pb.vgs) {
        zeroedArrayS(pb.expansion[static_cast<std::size_t>(p)], nc);
        zeroedArrayS(pb.dilErr[static_cast<std::size_t>(p)], nc);
    }
    // The interfacial mass transfer rates of every pair of velocity groups.
    pb.ifaces.clear();
    pb.dmdt.clear();
    pb.dmdt.resize(phases_.size());
    for (std::size_t g = 0; g < pb.vgs.size(); ++g)
        for (std::size_t h = g + 1; h < pb.vgs.size(); ++h) {
            PopBal13::Iface f;
            f.a = std::min(pb.vgs[g], pb.vgs[h]);
            f.b = std::max(pb.vgs[g], pb.vgs[h]);
            zeroedArrayS(f.dmdtf, nc);
            zeroedArrayS(f.expansion, nc);
            pb.ifaces.push_back(std::move(f));
        }
    if (!pb.ifaces.empty())
        for (int p : pb.vgs) zeroedArrayS(pb.dmdt[static_cast<std::size_t>(p)], nc);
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
    for (int p : pb.vgs) {
        Phase& ph = phases_[static_cast<std::size_t>(p)];
        ph.dIate = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + ph.name));
    }
    popBal13Diameter();
    if (pb.vgs.size() > 1) {
        pb.alphas = std::make_unique<fv::volScalarField>(calculated(ctx, "alpha." + pb.name));
        pb.dsm = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + pb.name));
        pb.U = std::make_unique<fv::volVectorField>(calculatedV(ctx, "U." + pb.name));
    }
}

void TwoPhaseEulerSolver::popBal13Diameter() {
    // velocityGroup::dsm() of each velocity group: 6 sum max(f, rootVSmall)
    // / sum(max(f, rootVSmall) a/x), a = 6/dSph x (spherical).
    const PopBal13& pb = pb13_;
    const fv::FvContext& ctx = *ctx_;
    const scalar rvs = std::sqrt(std::numeric_limits<scalar>::min());
    for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
        Phase& ph = phases_[static_cast<std::size_t>(pb.vgs[g])];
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
        for (std::size_t i = pb.vgBegin[g]; i < pb.vgBegin[g + 1]; ++i) {
            const SP f = rd(*pb.f[i]);
            const SW a = wr(sumF);
            const SW b = wr(sumA);
            const scalar xi = pb.x[i];
            if (pb.fractal) {
                // a = kappa x
                const SP kap = rd(*pb.kappa[i]);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label k, bool bf) {
                        const scalar m = f(k, bf) > rvs ? f(k, bf) : rvs;
                        a(k, bf) = a(k, bf) + m;
                        b(k, bf) = b(k, bf) + (m * (kap(k, bf) * xi)) / xi;
                    });
                continue;
            }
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
}

void TwoPhaseEulerSolver::popBal13CollisionDiameters(std::size_t only) {
    // fractal::dColl(): 6/kappa (x kappa^3/(36 pi alphaC))^(1/Df), of every
    // group or of group `only`.
    PopBal13& pb = pb13_;
    const label nc = ctx_->nCells();
    const scalar pi36 = static_cast<scalar>(36 * kPi);
    for (std::size_t i = 0; i < pb.x.size(); ++i) {
        if (only != static_cast<std::size_t>(-1) && i != only) continue;
        const scalar* k = pb.kappa[i]->internal().data();
        scalar* o = pb.dColl[i].data();
        const scalar xi = pb.x[i], aC = pb.alphaC[i], rDf = scalar(1) / pb.Df[i];
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar k3 = k[c] * (k[c] * k[c]);
                o[c] = (scalar(6) / k[c]) * std::pow((xi * k3) / (pi36 * aC), rDf);
            });
    }
}

void TwoPhaseEulerSolver::popBal13Mixture() {
    // populationBalanceModel::correct() with more than one velocity group:
    // alphas = sum max(alpha, ra), d = 1/sum(max(alpha, ra)/(d alphas)),
    // U = sum max(alpha, ra) U/alphas (phase order).
    PopBal13& pb = pb13_;
    if (pb.vgs.size() <= 1) return;
    const fv::FvContext& ctx = *ctx_;
    {
        const SW o = wr(*pb.alphas);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = 0; });
    }
    for (int p : pb.vgs) {
        const Phase& ph = phases_[static_cast<std::size_t>(p)];
        const SP a = rd(*ph.alpha);
        const SW o = wr(*pb.alphas);
        const scalar ra = ph.residualAlpha;
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) + (a(k, bf) > ra ? a(k, bf) : ra); });
    }
    fv::volScalarField inv = calculated(ctx, "invDsm");
    {
        const SW o = wr(inv);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = 0; });
    }
    for (int p : pb.vgs) {
        const Phase& ph = phases_[static_cast<std::size_t>(p)];
        const SP a = rd(*ph.alpha);
        const SP d = rd(*ph.dIate);
        const SP s = rd(*pb.alphas);
        const SW o = wr(inv);
        const scalar ra = ph.residualAlpha;
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool bf) {
                o(k, bf) = o(k, bf) + (a(k, bf) > ra ? a(k, bf) : ra) / (d(k, bf) * s(k, bf));
            });
    }
    {
        const SP i = rd(inv);
        const SW o = wr(*pb.dsm);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = scalar(1) / i(k, bf); });
    }
    {
        Vec3* u = pb.U->internal().data();
        Vec3* ub = pb.U->boundary().data();
        const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = Vec3{}; });
        parallel_for(nb, VELA_LAMBDA(label f) { ub[f] = Vec3{}; });
        for (int p : pb.vgs) {
            const Phase& ph = phases_[static_cast<std::size_t>(p)];
            const scalar ra = ph.residualAlpha;
            const scalar* a = ph.alpha->internal().data();
            const scalar* ab = ph.alpha->boundary().data();
            const Vec3* U = ph.U->internal().data();
            const Vec3* Ub = ph.U->boundary().data();
            const scalar* s = pb.alphas->internal().data();
            const scalar* sb = pb.alphas->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = u[c] + ((a[c] > ra ? a[c] : ra) * U[c]) / s[c]; });
            parallel_for(nb, VELA_LAMBDA(label f) { ub[f] = ub[f] + ((ab[f] > ra ? ab[f] : ra) * Ub[f]) / sb[f]; });
        }
    }
}

void TwoPhaseEulerSolver::popBal13Sources() {
    PopBal13& pb = pb13_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const std::size_t n = pb.x.size();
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
    for (PopBal13::Iface& f : pb.ifaces) {
        scalar* d = f.dmdtf.data();
        parallel_for(nc, VELA_LAMBDA(label c) { d[c] = 0; });
    }
    // The shape models' reset(): src = 0.
    for (Array<scalar>& a : pb.kappaSu) {
        scalar* d = a.data();
        parallel_for(nc, VELA_LAMBDA(label c) { d[c] = 0; });
    }
    if (pb.coalescence.empty() && pb.kusters.empty() && pb.lehrBinary == 0) return;
    bool needEps = !pb.kusters.empty() || pb.lehrBinary > 0;
    for (const PopBal13::Coalescence& cm : pb.coalescence) needEps = needEps || cm.type != 3;
    // continuousTurbulence().epsilon(): the k-epsilon models' field, or
    // kOmegaSST's betaStar k omega.
    const fv::volScalarField* epsF = pc.turbulence ? pc.turbulence->findField("epsilon") : nullptr;
    Array<scalar> epsSST;
    const auto* sst = pc.turbulence ? dynamic_cast<const models::KOmegaSST*>(pc.turbulence.get()) : nullptr;
    if (!epsF && sst) {
        epsSST = Array<scalar>(nc);
        scalar* o = epsSST.data();
        const scalar* k = sst->findField("k")->internal().data();
        const scalar* w = sst->findField("omega")->internal().data();
        const scalar bs = sst->betaStar();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (bs * k[c]) * w[c]; });
    }
    if (needEps && !epsF && !sst)
        io::refuse("populationBalance", "the coalescence and breakup models need the continuous phase " + pc.name +
                                            "'s turbulence epsilon (k-epsilon or kOmegaSST models)");
    const scalar* eps = epsF ? epsF->internal().data() : sst ? epsSST.data() : nullptr;
    if (std::getenv("VELA_OF13_DEBUG")) {
        const auto dbg = [&](const std::string& k, const scalar* x) {
            Array<scalar> t(nc);
            scalar* o = t.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = x[c]; });
            const std::vector<scalar> h = t.toHost();
            long double q = 0;
            for (scalar y : h) q += std::fabs(static_cast<long double>(y));
            char buf[64];
            std::snprintf(buf, sizeof buf, "%.17g", static_cast<double>(q));
            log_ << "DBG " << k << " " << buf << "\n";
        };
        if (pb.alphas) dbg("pbAlphas", pb.alphas->internal().data());
        for (std::size_t i = 0; i < n; ++i) dbg("pbF" + std::to_string(i), pb.f[i]->internal().data());
        if (eps) dbg("pbEps", eps);
        for (std::size_t i = 0; i < pb.kappa.size(); ++i) {
            dbg("pbKappa" + std::to_string(i), pb.kappa[i]->internal().data());
            dbg("pbDColl" + std::to_string(i), pb.dColl[i].data());
        }
    }
    fv::volScalarField nucF = calculated(ctx, "nu");
    phaseNu(pb.cont, nucF);
    const scalar* nu = nucF.internal().data();
    // Each size group's phase: its fraction, density, velocity, residual.
    const auto alphaOf = [&](std::size_t i) {
        return phases_[static_cast<std::size_t>(pb.gph[i])].alpha->internal().data();
    };
    const auto rhoOf = [&](std::size_t i) {
        return phases_[static_cast<std::size_t>(pb.gph[i])].thermo->rhoField()->internal().data();
    };
    // The mass transfer rate into the phase of group i from that of group
    // j (dmdtf of their interface, signed for phase1): null in one phase.
    const auto ifaceOf = [&](std::size_t i, std::size_t j, scalar& sign) -> scalar* {
        const int a = pb.gph[i], b = pb.gph[j];
        if (a == b) return nullptr;
        for (PopBal13::Iface& f : pb.ifaces)
            if (f.a == std::min(a, b) && f.b == std::max(a, b)) {
                sign = a < b ? scalar(1) : scalar(-1);
                return f.dmdtf.data();
            }
        return nullptr;
    };
    Array<scalar> rateA(nc);
    scalar* rate = rateA.data();
    // popBal_.sigmaWithContinuousPhase(phase).
    const auto sigmaOf = [&](int phase, const std::string& what) {
        scalar sigma = sigma_;
        if (multiphaseSystem_) {
            bool found = false;
            for (const MPair& pr : mpairs_)
                if ((pr.a == phase && pr.b == pb.cont) || (pr.b == phase && pr.a == pb.cont)) {
                    sigma = pr.sigma;
                    found = true;
                }
            if (!found)
                io::refuse("populationBalance", what + ": no surface tension of " +
                                                    phases_[static_cast<std::size_t>(phase)].name + " and " + pc.name);
        }
        return sigma;
    };
    const scalar* rc = pc.thermo->rhoField()->internal().data();
    if (!pb.coalescence.empty()) {
        bool needShear = false;
        for (const PopBal13::Coalescence& cm : pb.coalescence)
            needShear = needShear || (cm.type == 2 && cm.laminarShear);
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
        // DahnekeInterpolation: BrownianCollisions::precompute, the mean free
        // path lambda = k T_c/(sqrt(2) pi p sigma^2); the groups' diameters
        // d() (fractal: dColl; spherical: dSph).
        bool dahneke = false;
        for (const PopBal13::Coalescence& cm : pb.coalescence) dahneke = dahneke || cm.type == 3;
        std::vector<Array<scalar>> lambdaA;
        std::vector<Array<scalar>> dSphA;
        Array<scalar> brA(dahneke ? nc : 0), baA(dahneke ? nc : 0);
        const scalar kB = scalar(1.38065e-23);
        const scalar* Tc = pc.thermo->T().internal().data();
        const scalar* muc = pc.thermo->mu().internal().data();
        if (dahneke) {
            const scalar* pp = pc.thermo->p().internal().data();
            const scalar s2pi = static_cast<scalar>(std::sqrt(2.0) * kPi);
            for (const PopBal13::Coalescence& cm : pb.coalescence) {
                Array<scalar> l(cm.type == 3 ? nc : 0);
                if (cm.type == 3) {
                    scalar* o = l.data();
                    const scalar sig2 = cm.sigma * cm.sigma;
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (kB * Tc[c]) / ((s2pi * pp[c]) * sig2); });
                }
                lambdaA.push_back(std::move(l));
            }
            if (!pb.fractal)
                for (std::size_t i = 0; i < n; ++i) {
                    Array<scalar> a(nc);
                    scalar* o = a.data();
                    const scalar d = pb.dSph[i];
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = d; });
                    dSphA.push_back(std::move(a));
                }
        }
        const auto dOf = [&](std::size_t i) -> const scalar* {
            return pb.fractal ? pb.dColl[i].data() : dSphA[i].data();
        };
        // popBal_.alphas(): the velocity groups' fraction (with one group,
        // its phase's current fraction; with more, as of the last correct).
        const scalar* alphas = pb.vgs.size() > 1
                                   ? pb.alphas->internal().data()
                                   : phases_[static_cast<std::size_t>(pb.vgs[0])].alpha->internal().data();
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const Phase& phi = phases_[static_cast<std::size_t>(pb.gph[i])];
                const Phase& phj = phases_[static_cast<std::size_t>(pb.gph[j])];
                const scalar* ai = alphaOf(i);
                const scalar* aj = alphaOf(j);
                const scalar dij = pb.dSph[i] + pb.dSph[j];
                parallel_for(nc, VELA_LAMBDA(label c) { rate[c] = 0; });
                for (std::size_t q = 0; q < pb.coalescence.size(); ++q) {
                    const PopBal13::Coalescence& cm = pb.coalescence[q];
                    if (cm.type == 3) {
                        // BrownianCollisions: 8 k T_c/(3 mu_c) (d_i + d_j)
                        // (Cc_i/d_i + Cc_j/d_j), Cc = 1 + lambda/d (A1 + A2
                        // exp(-A3 d/lambda)); ballisticCollisions: sqrt(3 k
                        // T_c/rho_i) (d_i + d_j)^2 sqrt(1/d_i^3 + 1/d_j^3);
                        // rate += Br (1 + Kn)/(1 + 2 Kn + 2 Kn^2), Kn = Br/(2
                        // ba).
                        const scalar* lam = lambdaA[q].data();
                        const scalar* di = dOf(i);
                        const scalar* dj = dOf(j);
                        const scalar* rhoI = phi.thermo->rhoField()->internal().data();
                        const scalar A1 = cm.A1, A2 = cm.A2, mA3 = -cm.A3;
                        const scalar k8 = scalar(8) * kB, k3 = scalar(3) * kB;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar l = lam[c], a = di[c], b = dj[c];
                                const scalar Cci = scalar(1) + (l / a) * (A1 + A2 * std::exp((mA3 * a) / l));
                                const scalar Ccj = scalar(1) + (l / b) * (A1 + A2 * std::exp((mA3 * b) / l));
                                const scalar br =
                                    ((((k8 * Tc[c]) / (scalar(3) * muc[c])) * (a + b)) * (Cci / a + Ccj / b));
                                const scalar ab = a + b;
                                const scalar ba = (std::sqrt((k3 * Tc[c]) / rhoI[c]) * (ab * ab)) *
                                                  std::sqrt(scalar(1) / (a * (a * a)) + scalar(1) / (b * (b * b)));
                                const scalar kn = br / (scalar(2) * ba);
                                rate[c] = rate[c] + (br * (scalar(1) + kn)) /
                                                        ((scalar(1) + scalar(2) * kn) + scalar(2) * (kn * kn));
                            });
                    } else if (cm.type == 0) {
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
                        // cbrt(d_j^2)), |U_i - U_j|).
                        const scalar sq =
                            static_cast<scalar>(std::sqrt(std::cbrt(static_cast<double>(pb.dSph[i]) * pb.dSph[i]) +
                                                          std::cbrt(static_cast<double>(pb.dSph[j]) * pb.dSph[j])));
                        const scalar s2 = static_cast<scalar>(std::sqrt(2.0));
                        const scalar pi4 = static_cast<scalar>(kPi / 4);
                        const scalar uCrit = cm.uCrit;
                        const scalar cbrtMax = std::cbrt(cm.alphaMax);
                        const scalar resA = phi.residualAlpha;
                        const Vec3* Ui = phi.U->internal().data();
                        const Vec3* Uj = phj.U->internal().data();
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar uChar = maxS((s2 * std::cbrt(eps[c])) * sq, magV(Ui[c] - Uj[c]));
                                const scalar e = cbrtMax / std::cbrt(maxS(alphas[c], resA)) - scalar(1);
                                rate[c] = rate[c] + ((pi4 * (dij * dij)) * minS(uChar, uCrit)) * std::exp(-(e * e));
                            });
                    } else {
                        // PrinceBlanch: collision efficiency exp(-sqrt(rij^3
                        // rho_c/(16 sigma)) log(h0/hf) cbrt(eps)/rij^(2/3)),
                        // rij = 1/(1/d_i + 1/d_j); turbulence C1 pi (d_i +
                        // d_j)^2 cbrt(eps) sqrt(d_i^(2/3) + d_j^(2/3)),
                        // buoyancy pi/4 (d_i + d_j)^2 |u_i - u_j|, u =
                        // sqrt(2.14 sigma/(rho_c d) + 0.505 |g| d), laminar
                        // shear (d_i + d_j)^3/6 shear; sigma of group i's
                        // phase.
                        const scalar sigma = sigmaOf(pb.gph[i], "PrinceBlanch coalescence");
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
                const scalar* ri = rhoOf(i);
                const scalar* rj = rhoOf(j);
                // birthByCoalescence(i, j): Su_k, and the mass the new
                // group-k volume takes from the phases of i and j.
                const double v = static_cast<double>(pb.x[i]) + static_cast<double>(pb.x[j]);
                for (std::size_t k = i; k < n; ++k) {
                    const double eta = popBalEta(pb.x, k, v);
                    if (eta == 0) continue;
                    const double xk = pb.x[k];
                    const scalar s = static_cast<scalar>((i == j ? (0.5 * xk) / (static_cast<double>(pb.x[i]) * pb.x[j])
                                                                 : xk / (static_cast<double>(pb.x[i]) * pb.x[j])) *
                                                         eta);
                    scalar* su = pb.Su[k].data();
                    scalar si = 0, sj = 0;
                    scalar* di = ifaceOf(k, i, si);
                    scalar* dj = ifaceOf(k, j, sj);
                    const scalar ci = static_cast<scalar>((si * static_cast<double>(pb.x[i])) / v);
                    const scalar cj = static_cast<scalar>((sj * static_cast<double>(pb.x[j])) / v);
                    // fractal (SecondaryPropertyModel::addCoalescence):
                    // src_k += (kappa_i x_i + kappa_j x_j)/(x_i + x_j) Sui.
                    scalar* ks = pb.fractal ? pb.kappaSu[k].data() : nullptr;
                    const scalar* ki = pb.fractal ? pb.kappa[i]->internal().data() : nullptr;
                    const scalar* kj = pb.fractal ? pb.kappa[j]->internal().data() : nullptr;
                    const scalar xI = pb.x[i], xJ = pb.x[j], xIJ = pb.x[i] + pb.x[j];
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar sui = ((((s * rate[c]) * fi[c]) * ai[c]) * fj[c]) * aj[c];
                            su[c] = su[c] + sui;
                            if (di) di[c] = di[c] + (ci * sui) * ri[c];
                            if (dj) dj[c] = dj[c] + (cj * sui) * rj[c];
                            if (ks) ks[c] = ks[c] + ((ki[c] * xI + kj[c] * xJ) / xIJ) * sui;
                        });
                }
                // deathByCoalescence(i, j)
                const scalar xi = pb.x[i], xj = pb.x[j];
                scalar* spi = pb.Sp[i].data();
                scalar* spj = pb.Sp[j].data();
                const bool same = i == j;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        spi[c] = spi[c] - (((rate[c] * ai[c]) * fj[c]) * aj[c]) / xj;
                        if (!same) spj[c] = spj[c] - (((rate[c] * aj[c]) * fi[c]) * ai[c]) / xi;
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
            const scalar* ak = alphaOf(k);
            const scalar* rk = rhoOf(k);
            for (std::size_t i = 0; i <= k; ++i) {
                const scalar s = static_cast<scalar>((static_cast<double>(pb.x[i]) * m.nik[k][i]) / pb.x[k]);
                scalar* su = pb.Su[i].data();
                scalar sg = 0;
                scalar* dm = ifaceOf(i, k, sg);
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar sui = ((s * rate[c]) * fk[c]) * ak[c];
                        su[c] = su[c] + sui;
                        if (dm) dm[c] = dm[c] + (sg * sui) * rk[c];
                    });
            }
            scalar* sp = pb.Sp[k].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] - rate[c] * ak[c]; });
        }
    if (pb.lehrBinary > 0) {
        // LehrMilliesMewes binary breakup of parent p into daughter d:
        // L = (sigma/rho_c)^0.6/eps^0.4, T = (sigma/rho_c)^0.4/eps^0.6, sigma
        // of the parent's phase.
        for (const auto& pr : pb.binaryPairs) {
            const std::size_t p = pr.first, d = pr.second;
            const scalar sigma = sigmaOf(pb.gph[p], "LehrMilliesMewes binary breakup");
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
                    const scalar r =
                        (((((scalar(0.5) * std::pow(a, scalar(5.0 / 3.0))) * std::exp(-s2 / (a * (a * a)))) *
                           scalar(6)) /
                          pi15) /
                         (b * (b * b))) *
                        std::exp(scalar(-9.0 / 4.0) * (lb * lb)) /
                        maxS(scalar(1) + std::erf(scalar(1.5) * std::log(p115 * dp / L)), small) / (T * (L * (L * L)));
                    rate[c] = scalar(0);
                    for (int m = 0; m < nm; ++m) rate[c] = rate[c] + r;
                });
            const scalar* fp = pb.f[p]->internal().data();
            const scalar* ap = alphaOf(p);
            const scalar* rp = rhoOf(p);
            // birthByBinaryBreakup(d, p): Su = rate f_p alpha_p; the daughter
            // gets x_d delta[d][p]/x_p Su, and the rest v = x_p - x_d goes
            // to groups k <= p by eta(k, v); each takes its mass from the
            // parent's phase.
            const scalar del = static_cast<scalar>(pb.delta[d][p]);
            {
                const scalar s = static_cast<scalar>((static_cast<double>(pb.x[d]) * pb.delta[d][p]) / pb.x[p]);
                scalar* su = pb.Su[d].data();
                scalar sg = 0;
                scalar* dm = ifaceOf(d, p, sg);
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar sui = s * ((rate[c] * fp[c]) * ap[c]);
                        su[c] = su[c] + sui;
                        if (dm) dm[c] = dm[c] + (sg * sui) * rp[c];
                    });
            }
            const double v = static_cast<double>(pb.x[p]) - pb.x[d];
            for (std::size_t k = 0; k <= p; ++k) {
                const double eta = popBalEta(pb.x, k, v);
                if (eta == 0) continue;
                const scalar s = static_cast<scalar>(((static_cast<double>(pb.x[k]) * pb.delta[d][p]) * eta) / pb.x[p]);
                scalar* su = pb.Su[k].data();
                scalar sg = 0;
                scalar* dm = ifaceOf(k, p, sg);
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar suk = s * ((rate[c] * fp[c]) * ap[c]);
                        su[c] = su[c] + suk;
                        if (dm) dm[c] = dm[c] + (sg * suk) * rp[c];
                    });
            }
            // deathByBinaryBreakup(d, p): Sp_p -= alpha_p rate delta[d][p].
            scalar* sp = pb.Sp[p].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] - (ap[c] * rate[c]) * del; });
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
    const std::size_t np = phases_.size();
    const RDt rt = rdt();
    // Per velocity group phase: the fvModels mass sources (their size-group
    // values from the fields' `sources`; the continuity part S/V enters the
    // dilatation error), the expansion rate (precomputeExpansion: -(ddt(alpha,
    // rho) + div(alphaRhoPhi))/rho + ddt(alpha) + div(alphaPhi)) and
    // computeDilatationErrors' first part ddt(alpha) + div(alphaPhi) - S/rho.
    popBal13PhaseChangeSources();
    std::vector<Array<scalar>> massS(np), ddDiv(np);
    std::vector<char> hasMass(np, 0);
    for (int p : pb.vgs) {
        const std::size_t pu = static_cast<std::size_t>(p);
        Phase& ph = phases_[pu];
        if (fvOptions_ && !fvOptions_->options().empty())
            for (const auto& o : fvOptions_->options()) {
                if (!o->isActive()) continue;
                // phase change: the size groups' sources, below.
                if (o->type() == "foundationPhaseChange" || o->type() == "foundationPopulationBalanceSource") continue;
                const bool onPhase =
                    o->applyToField(ph.alpha->name()) >= 0 || o->applyToField("thermo:rho." + ph.name) >= 0;
                if (!onPhase) continue;
                if (o->type() != "foundationMassSource")
                    io::refuse("populationBalance", "fvModels " + o->type() + " on the velocity group phase " +
                                                        ph.name + " (OpenFOAM 13's population balance model sources)");
                if (!hasMass[pu]) zeroedArrayS(massS[pu], nc);
                hasMass[pu] = 1;
                o->addMassSource(massS[pu].data());
            }
        if (!ph.hasAlpha0) {
            ph.alpha0 = ph.alpha->internal().clone();
            ph.alpha0B = ph.alpha->boundary().clone();
            ph.hasAlpha0 = true;
        }
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar* r0 = ph.rho0.data();
        ddDiv[pu] = Array<scalar>(nc);
        scalar* dd = ddDiv[pu].data();
        const auto dARP = fv::fvc::div(*ph.alphaRhoPhi);
        const auto dAP = fv::fvc::div(*ph.alphaPhi);
        const scalar* d1 = dARP.internal().data();
        const scalar* d2 = dAP.internal().data();
        scalar* e = pb.expansion[pu].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar A = rt[c] * (a[c] * r[c] - a0[c] * r0[c]);
                const scalar C = rt[c] * (a[c] - a0[c]);
                e[c] = ((-(A + d1[c])) / r[c] + C) + d2[c];
                dd[c] = C + d2[c];
            });
        if (std::getenv("VELA_OF13_DEBUG")) {
            const std::vector<scalar> h = pb.expansion[pu].toHost();
            long double t = 0;
            long np = 0;
            for (scalar y : h) {
                t += std::fabs(static_cast<long double>(y));
                if (y > 0) ++np;
            }
            char buf[64];
            std::snprintf(buf, sizeof buf, "%.17g", static_cast<double>(t));
            log_ << "DBG pbER " << buf << " npos " << np << "\n";
        }
        if (hasMass[pu]) {
            const scalar* ms = massS[pu].data();
            const scalar* V = v.m.V;
            parallel_for(nc, VELA_LAMBDA(label c) { dd[c] = dd[c] - (ms[c] / V[c]) / r[c]; });
        }
        for (const PopBal13::PcSource& q : pb.pcSources) {
            Array<scalar> S;
            if (!popBal13PcRate(q, p, S)) continue;
            const scalar* sc = S.data();
            parallel_for(nc, VELA_LAMBDA(label c) { dd[c] = dd[c] - sc[c] / r[c]; });
        }
    }
    const std::vector<scalar>& x = pb.x;
    const auto erOf = [&](std::size_t i) { return pb.expansion[static_cast<std::size_t>(pb.gph[i])].data(); };
    // expansionSus(i): the volume group i gets from its neighbours as their
    // phases expand (i - 1) or contract (i + 1); first and second parts.
    const auto expansionSuLo = [&](std::size_t i, Array<scalar>& out) {
        scalar* o = out.data();
        const scalar* er = erOf(i - 1);
        const scalar* fm = pb.f[i - 1]->internal().data();
        const scalar xi = x[i], dm = x[i] - x[i - 1];
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = ((posPartS(er[c]) * xi) / dm) * fm[c]; });
    };
    const auto expansionSuHi = [&](std::size_t i, Array<scalar>& out) {
        scalar* o = out.data();
        const scalar* er = erOf(i + 1);
        const scalar* fp = pb.f[i + 1]->internal().data();
        const scalar xi = x[i], dp = x[i + 1] - x[i];
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = ((-negPartS(er[c]) * xi) / dp) * fp[c]; });
    };
    const auto expansionSu = [&](std::size_t i, Array<scalar>& out) {
        const bool lo = i != 0, hi = i != n - 1;
        if (lo) expansionSuLo(i, out);
        if (!hi) return;
        if (!lo) {
            expansionSuHi(i, out);
            return;
        }
        Array<scalar> t(nc);
        expansionSuHi(i, t);
        scalar* o = out.data();
        const scalar* tt = t.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + tt[c]; });
    };
    const auto expansionSp = [&](std::size_t i, Array<scalar>& out) {
        scalar* o = out.data();
        const scalar* er = erOf(i);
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
    label iCorr = 0;
    double maxRes = 1;
    while (++iCorr <= nCorr && maxRes > tol) {
        log_ << "populationBalance " << pb.name << ": Iteration " << iCorr << "\n";
        if (updateSrc) popBal13Sources();
        // computeExpansion: across each velocity group's last boundary,
        // sign (-tSus0.second rho_0 + tSus1.first rho_1), sign -1 for phase1.
        for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
            const std::size_t i1 = pb.vgBegin[g + 1];
            if (i1 >= n) continue;
            const std::size_t i0 = i1 - 1;
            const int p0 = pb.gph[i0], p1 = pb.gph[i1];
            PopBal13::Iface* f = nullptr;
            for (PopBal13::Iface& q : pb.ifaces)
                if (q.a == std::min(p0, p1) && q.b == std::max(p0, p1)) f = &q;
            if (!f) continue;
            const scalar sign = p0 < p1 ? scalar(-1) : scalar(1);
            Array<scalar> s0(nc), s1(nc);
            expansionSuHi(i0, s0);
            expansionSuLo(i1, s1);
            const scalar* a = s0.data();
            const scalar* b = s1.data();
            const scalar* r0 = phases_[static_cast<std::size_t>(p0)].thermo->rhoField()->internal().data();
            const scalar* r1 = phases_[static_cast<std::size_t>(p1)].thermo->rhoField()->internal().data();
            scalar* o = f->expansion.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = sign * ((-a[c]) * r0[c] + b[c] * r1[c]); });
        }
        // computeModelSources: across each velocity group's last boundary,
        // dmdtf -= sign tRhoSus0.second and -= sign tRhoSus1.first.
        for (PopBal13::Iface& q : pb.ifaces) q.hasModelSource = false;
        for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
            const std::size_t i1 = pb.vgBegin[g + 1];
            if (i1 >= n) continue;
            const std::size_t i0 = i1 - 1;
            const int p0 = pb.gph[i0], p1 = pb.gph[i1];
            PopBal13::Iface* f = nullptr;
            for (PopBal13::Iface& q : pb.ifaces)
                if (q.a == std::min(p0, p1) && q.b == std::max(p0, p1)) f = &q;
            if (!f) continue;
            Array<scalar> a1, a2, b1, b2;
            bool ha1 = false, ha2 = false, hb1 = false, hb2 = false;
            popBal13ModelSourceRhoSus(i0, a1, ha1, a2, ha2);
            popBal13ModelSourceRhoSus(i1, b1, hb1, b2, hb2);
            if (!f->hasModelSource) zeroedArrayS(f->modelSource, nc);
            f->hasModelSource = true;
            const scalar sign = p0 < p1 ? scalar(-1) : scalar(1);
            scalar* o = f->modelSource.data();
            if (ha2) {
                const scalar* x = a2.data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] - sign * x[c]; });
            }
            if (hb1) {
                const scalar* x = b1.data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] - sign * x[c]; });
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            eSu[i] = Array<scalar>(nc);
            eSp[i] = Array<scalar>(nc);
            expansionSu(i, eSu[i]);
            expansionSp(i, eSp[i]);
        }
        // computeDilatationErrors, per velocity group over its size groups.
        for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
            const std::size_t pu = static_cast<std::size_t>(pb.vgs[g]);
            scalar* de = pb.dilErr[pu].data();
            const scalar* dd = ddDiv[pu].data();
            parallel_for(nc, VELA_LAMBDA(label c) { de[c] = dd[c]; });
            for (std::size_t i = pb.vgBegin[g]; i < pb.vgBegin[g + 1]; ++i) {
                const scalar* su = pb.Su[i].data();
                const scalar* sp = pb.Sp[i].data();
                const scalar* esu = eSu[i].data();
                const scalar* esp = eSp[i].data();
                const scalar* f = pb.f[i]->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) { de[c] = de[c] - ((su[c] + esu[c]) + (sp[c] + esp[c]) * f[c]); });
            }
            // - modelSourceDmdts/rho (phase1 + dmdtf, phase2 - dmdtf).
            const scalar* rho = phases_[pu].thermo->rhoField()->internal().data();
            for (const PopBal13::Iface& q : pb.ifaces) {
                if (!q.hasModelSource || (q.a != pb.vgs[g] && q.b != pb.vgs[g])) continue;
                const scalar sg = q.a == pb.vgs[g] ? scalar(1) : scalar(-1);
                const scalar* m = q.modelSource.data();
                parallel_for(nc, VELA_LAMBDA(label c) { de[c] = de[c] - (sg * m[c]) / rho[c]; });
            }
        }
        if (std::getenv("VELA_OF13_DEBUG")) {
            const auto dbg = [&](const std::string& k, const Array<scalar>& x) {
                const std::vector<scalar> h = x.toHost();
                long double t = 0;
                for (std::size_t q = 0; q < static_cast<std::size_t>(nc); ++q)
                    t += std::fabs(static_cast<long double>(h[q]));
                char buf[64];
                std::snprintf(buf, sizeof buf, "%.17g", static_cast<double>(t));
                log_ << "DBG " << k << " " << buf << "\n";
            };
            for (const PopBal13::Iface& q : pb.ifaces) dbg("pbDmdtf", q.dmdtf);
            for (const PopBal13::Iface& q : pb.ifaces) dbg("pbExp", q.expansion);
            for (std::size_t i = 0; i < n; ++i) {
                dbg("pbSu" + std::to_string(i), pb.Su[i]);
                dbg("pbSp" + std::to_string(i), pb.Sp[i]);
            }
            for (int p : pb.vgs) dbg("pbDil" + std::to_string(p), pb.dilErr[static_cast<std::size_t>(p)]);
        }
        maxRes = 0;
        const scalar small = std::numeric_limits<scalar>::epsilon();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t pu = static_cast<std::size_t>(pb.gph[i]);
            Phase& ph = phases_[pu];
            const scalar* a = ph.alpha->internal().data();
            const scalar* a0 = ph.alpha0.data();
            const scalar* r = ph.thermo->rhoField()->internal().data();
            const scalar resA = ph.residualAlpha;
            const scalar* de = pb.dilErr[pu].data();
            fv::volScalarField& f = *pb.f[i];
            if (f.nOldTimes() == 0) f.storeOldTime();
            const std::string fn = f.name();
            const fv::GradScheme gs = schemes_.grad("grad(" + fn + ")");
            if (schemes_.ddt("ddt(" + ph.alpha->name() + "," + fn + ")").kind != fv::DdtScheme::Kind::Euler)
                io::refuse("populationBalance", "OpenFOAM 13's size-group equations need the Euler ddt scheme");
            // expansionSu(i) reads the neighbouring groups as they stand when
            // this group's equation is built: f_{i-1} already solved.
            expansionSu(i, eSu[i]);
            // linearUpwind names its own gradient (e.g. "linearUpwind limited").
            const fv::DivScheme fds = schemes_.div("div(" + ph.alphaPhi->name() + "," + fn + ")");
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaPhi, f, fds,
                                                fds.interp.gradName.empty() ? gs : schemes_.grad(fds.interp.gradName));
            Array<scalar> spA(nc), suspA(nc), su(nc), rhsSp(nc);
            // modelSourceSu(i): (tRhoSus.first + tRhoSus.second)/rho.
            Array<scalar> msF, msS;
            bool hasMsF = false, hasMsS = false;
            popBal13ModelSourceRhoSus(i, msF, hasMsF, msS, hasMsS);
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
                if (hasMsF || hasMsS) {
                    const scalar* a1 = hasMsF ? msF.data() : nullptr;
                    const scalar* a2 = hasMsS ? msS.data() : nullptr;
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar m = a1 && a2 ? a1[c] + a2[c] : a1 ? a1[c] : a2[c];
                            s[c] = s[c] + m / r[c];
                        });
                }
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
            for (const PopBal13::PcSource& q : pb.pcSources) {
                // fvSpecificSource: S eta_i (distributionSizeGroup, internal
                // coefficient 0), divided by rho.
                Array<scalar> S;
                if (!popBal13PcRate(q, pb.gph[i], S)) continue;
                if (q.growth) {
                    // S sourceCoeff + Sp(S internalCoeff, f_i), over rho.
                    Array<scalar> gsc, gic;
                    popBal13GrowthCoeffs(q, i, S, false, gsc, gic);
                    const scalar* Sd = S.data();
                    const scalar* a1 = gsc.data();
                    const scalar* a2 = gic.data();
                    scalar* md = M.ldu().diag().data();
                    scalar* ms = M.source().data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            ms[c] += (v.m.V[c] * (Sd[c] * a1[c])) / r[c];
                            md[c] -= (v.m.V[c] * (Sd[c] * a2[c])) / r[c];
                        });
                    continue;
                }
                const scalar* sc = S.data();
                scalar* ms = M.source().data();
                if (q.nucleation) {
                    Array<scalar> etaC;
                    popBal13NucleationEta(q, i, etaC);
                    const scalar* ec = etaC.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { ms[c] += ((sc[c] * ec[c]) * v.m.V[c]) / r[c]; });
                    continue;
                }
                const scalar eta = q.eta[i];
                parallel_for(nc, VELA_LAMBDA(label c) { ms[c] += ((sc[c] * eta) * v.m.V[c]) / r[c]; });
            }
            if (hasMass[pu]) {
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
            for (const auto& rr : res) maxRes = std::max(maxRes, static_cast<double>(rr.initialResidual));
        }
    }
    // populationBalanceSystem::dmdts(): phase1 += dmdtf, phase2 -= dmdtf, for
    // the coalescence/breakup rates and then the expansion rates.
    if (!pb.ifaces.empty()) {
        for (int p : pb.vgs) {
            scalar* d = pb.dmdt[static_cast<std::size_t>(p)].data();
            parallel_for(nc, VELA_LAMBDA(label c) { d[c] = 0; });
        }
        for (int pass = 0; pass < 3; ++pass)
            for (PopBal13::Iface& q : pb.ifaces) {
                if (pass == 2 && !q.hasModelSource) continue;
                const scalar* s = pass == 0 ? q.dmdtf.data() : pass == 1 ? q.expansion.data() : q.modelSource.data();
                scalar* da = pb.dmdt[static_cast<std::size_t>(q.a)].data();
                scalar* db = pb.dmdt[static_cast<std::size_t>(q.b)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        da[c] = da[c] + s[c];
                        db[c] = db[c] + (-s[c]);
                    });
            }
    }
}

void TwoPhaseEulerSolver::addPopBal13Momentum(int i, fv::fvVectorMatrix& M) const {
    // populationBalanceSystem::momentumTransfer(), for each table (dmdtfs,
    // then the expansion): phase1 += dmdtf21 U2 + Sp(dmdtf12, U1), phase2
    // -= dmdtf12 U1 + Sp(dmdtf21, U2), dmdtf21 = posPart, dmdtf12 =
    // negPart; UEqn == that matrix.
    const PopBal13& pb = pb13_;
    if (pb.ifaces.empty()) return;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    Array<scalar> pd(nc);
    Array<Vec3> ps(nc);
    scalar* PD = pd.data();
    Vec3* PS = ps.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            PD[c] = 0;
            PS[c] = Vec3{};
        });
    bool any = false;
    for (int pass = 0; pass < 3; ++pass)
        for (const PopBal13::Iface& q : pb.ifaces) {
            if (q.a != i && q.b != i) continue;
            if (pass == 2 && !q.hasModelSource) continue;
            any = true;
            const bool first = q.a == i;
            const scalar* s = pass == 0 ? q.dmdtf.data() : pass == 1 ? q.expansion.data() : q.modelSource.data();
            const Vec3* Uo = phases_[static_cast<std::size_t>(first ? q.b : q.a)].U->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar d21 = posPartS(s[c]), d12 = negPartS(s[c]);
                    if (first) {
                        PD[c] = PD[c] + V * d12;
                        PS[c] = PS[c] - V * (d21 * Uo[c]);
                    } else {
                        PD[c] = PD[c] - V * d21;
                        PS[c] = PS[c] - (-(V * (d12 * Uo[c])));
                    }
                });
        }
    if (!any) return;
    scalar* D = M.ldu().diag().data();
    Vec3* S = M.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            D[c] = D[c] - PD[c];
            S[c] = S[c] - PS[c];
        });
}

void TwoPhaseEulerSolver::addPopBal13Energy(int i, fv::fvScalarMatrix& M) const {
    // populationBalanceSystem::addDmdtHefs, for each table (dmdtfs, the
    // expansion, the model sources), d21 = posPart(dmdtf), d12 =
    // negPart(dmdtf):
    //   phase1 += dmdtf hs1 + Sp(d12, he1) - d12 he1 + d21 (hs2 - hs1)
    //             + d21 K2 + d12 K1
    //   phase2 -= dmdtf hs2 + Sp(d21, he2) - d21 he2 + d12 (hs1 - hs2)
    //             + d12 K1 + d21 K2
    // and heEqn == that matrix (its diagonal ED and source ES as OpenFOAM
    // accumulates them).
    const PopBal13& pb = pb13_;
    if (pb.ifaces.empty()) return;
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    Array<scalar> ed(nc), es(nc);
    scalar* ED = ed.data();
    scalar* ES = es.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            ED[c] = 0;
            ES[c] = 0;
        });
    bool any = false;
    const scalar* p = pStatic_->internal().data();
    for (int pass = 0; pass < 3; ++pass)
        for (const PopBal13::Iface& q : pb.ifaces) {
            if (q.a != i && q.b != i) continue;
            if (pass == 2 && !q.hasModelSource) continue;
            any = true;
            const bool first = q.a == i;
            const scalar* s = pass == 0 ? q.dmdtf.data() : pass == 1 ? q.expansion.data() : q.modelSource.data();
            const Phase& p1 = phases_[static_cast<std::size_t>(q.a)];
            const Phase& p2 = phases_[static_cast<std::size_t>(q.b)];
            const thermo::FluidThermo::MixtureView m1 = p1.thermo->mixtureView();
            const thermo::FluidThermo::MixtureView m2 = p2.thermo->mixtureView();
            const scalar* T1 = p1.thermo->T().internal().data();
            const scalar* T2 = p2.thermo->T().internal().data();
            const scalar* he = phases_[static_cast<std::size_t>(i)].thermo->he().internal().data();
            const scalar* K1 = p1.K->internal().data();
            const scalar* K2 = p2.K->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    const scalar d = s[c], d21 = posPartS(d), d12 = negPartS(d);
                    const scalar hs1 = m1.cell(c).Hs(p[c], T1[c]), hs2 = m2.cell(c).Hs(p[c], T2[c]);
                    if (first) {
                        const scalar aS = -(V * (d * hs1)) + V * (d12 * he[c]);
                        ED[c] = ED[c] + V * d12;
                        ES[c] = ES[c] + aS;
                        ES[c] = ES[c] - V * (d21 * (hs2 - hs1));
                        ES[c] = ES[c] - V * (d21 * K2[c] + d12 * K1[c]);
                    } else {
                        const scalar bS = -(V * (d * hs2)) + V * (d21 * he[c]);
                        ED[c] = ED[c] - V * d21;
                        ES[c] = ES[c] - bS;
                        ES[c] = ES[c] + V * (d12 * (hs1 - hs2));
                        ES[c] = ES[c] + V * (d12 * K1[c] + d21 * K2[c]);
                    }
                });
        }
    if (!any) return;
    scalar* D = M.ldu().diag().data();
    scalar* S = M.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            D[c] = D[c] - ED[c];
            S[c] = S[c] - ES[c];
        });
}

void TwoPhaseEulerSolver::popBal13Shape(std::size_t b, std::size_t e, bool finalIter) {
    // fractal::correct() of size groups [b, e) (sizeGroup::correct, before
    // the velocity group's scale): with alphaFi = alpha f_i and alphaFiPhi =
    // max(interpolate(f_i, "fi"), small) alphaPhi,
    //   ddt(alpha, f_i, kappa) + div(alphaFiPhi, kappa)
    //   == src + Sp(Sp_i f_i, kappa) + expansionSu(i, f kappa)
    //    + Sp(expansionSp_i f_i, kappa) + fvModels.source(alphaFi, rho,
    //    kappa)/rho - correction(Sp(max(ra - alpha f_i, 0)/deltaT, kappa)),
    // then kappa = min(max(kappa, 6/dSph_i), 6/dSph_0) and dColl.
    PopBal13& pb = pb13_;
    if (!pb.fractal) return;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nif = ctx.nInternalFaces(), nf = ctx.mesh().nFaces();
    const std::size_t n = pb.x.size();
    const RDt rt = rdt();
    const scalar small = std::numeric_limits<scalar>::epsilon();
    // interpolationSchemes fi: upwind on a phase flux.
    std::string fiFlux;
    if (const io::Dictionary* is = case_.fvSchemes().findDict("interpolationSchemes"))
        if (const io::Entry* en = is->findEntry("fi")) {
            en->markUsed();
            const io::TokenList& t = en->stream();
            if (t.size() == 2 && t[0].isWord() && t[0].text == "upwind" && t[1].isWord())
                fiFlux = t[1].text;
            else
                io::refuse("populationBalance", case_.fvSchemes().sourceName() +
                                                    ": interpolationSchemes fi: only upwind <phase flux> is "
                                                    "implemented for the fractal kappa fluxes");
        }
    if (fiFlux.empty())
        io::refuse("populationBalance", case_.fvSchemes().sourceName() +
                                            ": interpolationSchemes fi: the default (linear) interpolation of the "
                                            "fractal kappa fluxes is not implemented (upwind <phase flux>)");
    for (std::size_t i = b; i < e; ++i) {
        const std::size_t pu = static_cast<std::size_t>(pb.gph[i]);
        Phase& ph = phases_[pu];
        const fv::surfaceScalarField* up = nullptr;
        for (const Phase& q : phases_)
            if (q.alphaRhoPhi && q.alphaRhoPhi->name() == fiFlux)
                up = q.alphaRhoPhi.get();
            else if (q.alphaPhi && q.alphaPhi->name() == fiFlux)
                up = q.alphaPhi.get();
            else if (q.phi && q.phi->name() == fiFlux)
                up = q.phi.get();
        if (!up)
            io::refuse("populationBalance", case_.fvSchemes().sourceName() + ": interpolationSchemes fi: flux " +
                                                fiFlux + " is not a phase flux");
        fv::volScalarField& f = *pb.f[i];
        fv::volScalarField& kap = *pb.kappa[i];
        if (kap.nOldTimes() == 0) kap.storeOldTime();
        // alphaFiPhi
        const std::string phiName = "alphaF" + std::to_string(i) + "Phi." + ph.name;
        fv::surfaceScalarField aFP(ctx, phiName, scalar(0));
        {
            scalar* o = aFP.values().data();
            const scalar* w = up->values().data();
            const scalar* ap = ph.alphaPhi->values().data();
            const scalar* fc = f.internal().data();
            const scalar* fb = f.boundary().data();
            const label* own = v.m.owner;
            const label* nei = v.m.neighbour;
            parallel_for(
                nf, VELA_LAMBDA(label k) {
                    const scalar ff = k < nif ? (w[k] >= 0 ? fc[own[k]] : fc[nei[k]]) : fb[k - nif];
                    o[k] = (ff > small ? ff : small) * ap[k];
                });
        }
        const std::string kn = kap.name();
        const fv::DivScheme ds = schemes_.div("div(" + phiName + "," + kn + ")");
        const fv::GradScheme gk = schemes_.grad("grad(" + kn + ")");
        const fv::GradScheme dg = ds.interp.gradName.empty() ? gk : schemes_.grad(ds.interp.gradName);
        if (schemes_.ddt("ddt(" + ph.alpha->name() + "," + f.name() + "," + kn + ")").kind !=
            fv::DdtScheme::Kind::Euler)
            io::refuse("populationBalance", "OpenFOAM 13's fractal kappa equations need the Euler ddt scheme");
        fv::fvScalarMatrix M = fv::fvm::div(aFP, kap, ds, dg);
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alpha0.data();
        const scalar* fc = f.internal().data();
        const scalar* fo = f.oldTime().data();
        const scalar* r = ph.thermo->rhoField()->internal().data();
        const scalar resA = ph.residualAlpha;
        {
            scalar* md = M.ldu().diag().data();
            scalar* ms = M.source().data();
            const scalar* ko = kap.oldTime().data();
            const scalar* kc = kap.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    md[c] += ((rt[c] * a[c]) * fc[c]) * V;
                    ms[c] += (((rt[c] * a0[c]) * fo[c]) * ko[c]) * V;
                    const scalar af = a[c] * fc[c];
                    const scalar cr = rt.byDt(resA - af > 0 ? resA - af : scalar(0), c);
                    md[c] += V * cr;
                    ms[c] += (V * cr) * kc[c];
                });
        }
        // expansionSu(i, flds): the neighbours' f kappa.
        const auto erOf = [&](std::size_t j) { return pb.expansion[static_cast<std::size_t>(pb.gph[j])].data(); };
        Array<scalar> su(nc), sp1(nc), sp2(nc);
        {
            scalar* o = su.data();
            const scalar* ks = pb.kappaSu[i].data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = ks[c]; });
            const scalar xi = pb.x[i];
            if (i != 0) {
                const scalar* er = erOf(i - 1);
                const scalar* fm = pb.f[i - 1]->internal().data();
                const scalar* km = pb.kappa[i - 1]->internal().data();
                const scalar dm = pb.x[i] - pb.x[i - 1];
                parallel_for(
                    nc, VELA_LAMBDA(label c) { o[c] = o[c] + ((posPartS(er[c]) * xi) / dm) * (fm[c] * km[c]); });
            }
            if (i != n - 1) {
                const scalar* er = erOf(i + 1);
                const scalar* fp = pb.f[i + 1]->internal().data();
                const scalar* kp = pb.kappa[i + 1]->internal().data();
                const scalar dp = pb.x[i + 1] - pb.x[i];
                parallel_for(
                    nc, VELA_LAMBDA(label c) { o[c] = o[c] + ((-negPartS(er[c]) * xi) / dp) * (fp[c] * kp[c]); });
            }
            // Sp(Sp_i f_i) and Sp(expansionSp(i) f_i), on the right-hand side.
            scalar* s1 = sp1.data();
            scalar* s2 = sp2.data();
            const scalar* spi = pb.Sp[i].data();
            const scalar* er = erOf(i);
            const bool lo = i != 0, hi = i != n - 1;
            const scalar dm = lo ? pb.x[i] - pb.x[i - 1] : scalar(1), dp = hi ? pb.x[i + 1] - pb.x[i] : scalar(1);
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar es = lo ? (negPartS(er[c]) * xi) / dm : negPartS(er[c]);
                    if (hi)
                        es = es - (posPartS(er[c]) * xi) / dp;
                    else
                        es = es + posPartS(er[c]);
                    s1[c] = -(spi[c] * fc[c]);
                    s2[c] = -(es * fc[c]);
                });
        }
        M.addSource(su, 1);
        M.addSp(sp1);
        M.addSp(sp2);
        // Phase change: S eta_i uniformValue
        // (uniformFixedValueSurfaceAreaVolumeRatio), divided by rho.
        for (const PopBal13::PcSource& q : pb.pcSources) {
            Array<scalar> S;
            if (!popBal13PcRate(q, pb.gph[i], S)) continue;
            if (q.growth) {
                Array<scalar> gsc, gic;
                popBal13GrowthCoeffs(q, i, S, true, gsc, gic);
                const scalar* Sd = S.data();
                const scalar* a1 = gsc.data();
                const scalar* a2 = gic.data();
                scalar* md = M.ldu().diag().data();
                scalar* ms = M.source().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        ms[c] += (v.m.V[c] * (Sd[c] * a1[c])) / r[c];
                        md[c] -= (v.m.V[c] * (Sd[c] * a2[c])) / r[c];
                    });
                continue;
            }
            const scalar* sc = S.data();
            const scalar val = q.eta[i] * static_cast<scalar>(q.kappaValue[i]->value(time_->value()));
            scalar* ms = M.source().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ms[c] += ((sc[c] * val) * v.m.V[c]) / r[c]; });
        }
        // KochFriedlanderSintering: R = alphaFi rho/tau; source R 6/dSph -
        // Sp(R, kappa), divided by rho.
        for (const PopBal13::Sintering& sm : pb.sintering) {
            const scalar* T = ph.thermo->T().internal().data();
            const scalar* kc = kap.internal().data();
            const scalar dS = pb.dSph[i], r6 = scalar(6) / dS;
            const scalar Cs = sm.Cs, en = sm.n, em = sm.m, Ta = sm.Ta, dpMin = sm.dpMin;
            scalar* md = M.ldu().diag().data();
            scalar* ms = M.source().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar dpc = scalar(6) / (r6 > kc[c] ? r6 : kc[c]);
                    const scalar tau = ((Cs * std::pow(dpc, en)) * std::pow(T[c], em)) *
                                       std::exp((Ta / T[c]) * (scalar(1) - dpMin / dpc));
                    const scalar R = ((a[c] * fc[c]) * r[c]) / tau;
                    const scalar V = v.m.V[c];
                    ms[c] += (V * ((R * scalar(6)) / dS)) / r[c];
                    md[c] += (V * R) / r[c];
                });
        }
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", kn, finalIter);
        if (relax > 0) M.relax(static_cast<scalar>(relax));
        const auto res = M.solve(linearSolver(finalIter ? kn + "Final" : kn));
        logSolve(res);
        // kappa = min(max(kappa, 6/dSph_i), 6/dSph_0), cells and patches.
        {
            const scalar lo = scalar(6) / pb.dSph[i], hi = scalar(6) / pb.dSph[0];
            const SW o = wr(kap);
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool bf) {
                    const scalar x = o(k, bf) > lo ? o(k, bf) : lo;
                    o(k, bf) = x < hi ? x : hi;
                });
            kap.correctBoundaryConditions();
        }
        // Then the collisional diameter of this group (the next groups'
        // sources, ParkRogak's, see it updated).
        popBal13CollisionDiameters(i);
    }
}

void TwoPhaseEulerSolver::correctPopBal13(bool finalIter) {
    PopBal13& pb = pb13_;
    const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
    const fv::FvContext& ctx = *ctx_;
    if (!sd.getOrDefault<bool>("solveOnFinalIterOnly", false) || finalIter) {
        if (!sd.getOrDefault<bool>("scale", true))
            for (std::size_t g = 0; g < pb.vgs.size(); ++g) popBal13Shape(pb.vgBegin[g], pb.vgBegin[g + 1], finalIter);
        if (sd.getOrDefault<bool>("scale", true)) {
            // velocityGroup::scale() of each group: f = max(f, 0), f /= sum
            // f over its size groups; fixed-value patches keep their values.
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
            for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
                const std::size_t b = pb.vgBegin[g], e = pb.vgBegin[g + 1];
                popBal13Shape(b, e, finalIter);
                for (std::size_t i = b; i < e; ++i) {
                    fv::volScalarField& f = *pb.f[i];
                    Array<scalar> keep = f.boundary().clone();
                    const SW o = wr(f);
                    cellsAndFaces(
                        ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) > 0 ? o(k, bf) : scalar(0); });
                    keepFixed(f, keep);
                }
                fv::volScalarField fs = calculated(ctx, "sumSizeGroups");
                {
                    const SW o = wr(fs);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = 0; });
                }
                for (std::size_t i = b; i < e; ++i) {
                    const SP xf = rd(*pb.f[i]);
                    const SW o = wr(fs);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) + xf(k, bf); });
                }
                for (std::size_t i = b; i < e; ++i) {
                    fv::volScalarField& f = *pb.f[i];
                    Array<scalar> keep = f.boundary().clone();
                    const SW o = wr(f);
                    const SP s = rd(fs);
                    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool bf) { o(k, bf) = o(k, bf) / s(k, bf); });
                    keepFixed(f, keep);
                    f.correctBoundaryConditions();
                }
            }
        }
        popBal13Diameter();
    }
    // populationBalanceModel::correct(): every outer corrector.
    popBal13Mixture();
}

void TwoPhaseEulerSolver::popBal13GrowthCoeffs(const PopBal13::PcSource& q, std::size_t i, const Array<scalar>& S,
                                               bool kappa, Array<scalar>& sc, Array<scalar>& ic) const {
    // growthSizeGroupFvScalarFieldSource with q = 2: w_j = x_j^(q/3)/W,
    // W = sum_k f_k x_k^(q/3 - 1) over the velocity group of j. The source
    // coefficient takes the neighbours within the velocity group (its
    // first group only the one above, its last the one below); the
    // internal coefficient the neighbours of the whole balance.
    const PopBal13& pb = pb13_;
    const label nc = ctx_->nCells();
    const std::size_t n = pb.x.size();
    const scalar e1 = scalar(2) / 3;
    const std::size_t g = popBal13Vg(i);
    const scalar* Wd = popBal13GrowthW(q, g);
    const scalar* Sd = S.data();
    const scalar xi = pb.x[i];
    const bool lo = i != 0, hi = i != n - 1;
    const bool vgFirst = i == pb.vgBegin[g], vgLast = i + 1 == pb.vgBegin[g + 1];
    const scalar xm = lo ? pb.x[i - 1] : scalar(1), xp = hi ? pb.x[i + 1] : scalar(1);
    const scalar pi = std::pow(xi, e1), pm = std::pow(xm, e1), pp = std::pow(xp, e1);
    const scalar* fm = lo ? pb.f[i - 1]->internal().data() : nullptr;
    const scalar* fp = hi ? pb.f[i + 1]->internal().data() : nullptr;
    const scalar* fi = pb.f[i]->internal().data();
    const scalar rm = xi / xm, rp = xi / xp, dm = xi - xm, dp = xp - xi;
    // ParkRogakSurfaceAreaVolumeRatio value(deltai) of kappa_i from group j.
    Array<scalar> vm, vp;
    if (kappa) {
        const auto value = [&](std::size_t j, Array<scalar>& out) {
            out = Array<scalar>(nc);
            scalar* o = out.data();
            const scalar* kj = pb.kappa[j]->internal().data();
            const scalar* dj = pb.dColl[j].data();
            const scalar xj = pb.x[j], dv = xi - xj, Dfj = pb.Df[j], Dfi = pb.Df[i], aCi = pb.alphaC[i];
            const scalar c23dv = (scalar(2) / scalar(3)) * dv;
            const scalar np0 = (6 * xi) / scalar(M_PI);
            const scalar rDfi = 1 / Dfi, c2Df3 = (2 * Dfi) / 3;
            if (!q.parkRogak) {
                // interfacialGrowthSurfaceAreaVolumeRatio: kappa_j itself.
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = kj[c]; });
                return;
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar a = kj[c] * xj;
                    const scalar da1 = c23dv * (kj[c] + Dfj * (1 / dj[c] - kj[c] / 6));
                    const scalar dpp = 6 / kj[c] + (6 * (dv * a - xj * da1)) / (a * a);
                    const scalar npp = np0 / (dpp * dpp * dpp);
                    const scalar dc = dpp * std::pow(npp / aCi, rDfi);
                    const scalar da2 = dv * (4 / dpp + c2Df3 * (1 / dc - 1 / dpp));
                    o[c] = (a + scalar(0.5) * da1 + scalar(0.5) * da2) / xi;
                });
        };
        if (lo) value(i - 1, vm);
        if (hi) value(i + 1, vp);
    }
    const scalar* vmd = kappa && lo ? vm.data() : nullptr;
    const scalar* vpd = kappa && hi ? vp.data() : nullptr;
    sc = Array<scalar>(nc);
    ic = Array<scalar>(nc);
    scalar* o1 = sc.data();
    scalar* o2 = ic.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar ps = Sd[c] >= 0 ? scalar(1) : scalar(0), ng = Sd[c] < 0 ? scalar(1) : scalar(0);
            const scalar wi = pi / Wd[c];
            scalar inC = lo ? (ng * wi) / dm : (ng * wi) / xi;
            if (hi)
                inC = inC - (ps * wi) / dp;
            else
                inC = inC + (ps * wi) / xi;
            scalar first = 0, second = 0;
            if (lo) first = ((fm[c] * (pm / Wd[c])) * rm) / dm;
            if (hi) second = (((-fp[c]) * (pp / Wd[c])) * rp) / dp;
            if (kappa) {
                inC = inC * fi[c];
                if (lo) first = first * vmd[c];
                if (hi) second = second * vpd[c];
            }
            o1[c] = vgFirst ? ng * second : vgLast ? ps * first : ps * first + ng * second;
            o2[c] = inC;
        });
}

std::size_t TwoPhaseEulerSolver::popBal13Vg(std::size_t i) const {
    const PopBal13& pb = pb13_;
    std::size_t g = 0;
    while (g + 1 < pb.vgs.size() && i >= pb.vgBegin[g + 1]) ++g;
    return g;
}

const scalar* TwoPhaseEulerSolver::popBal13GrowthW(const PopBal13::PcSource& q, std::size_t g) const {
    // OpenFOAM's stored <phase>:<model>:w: computed from the f of its first
    // use in the time step.
    const PopBal13& pb = pb13_;
    const label nc = ctx_->nCells();
    if (q.W.size() != pb.vgs.size()) {
        q.W.resize(pb.vgs.size());
        q.wTimeIndex.assign(pb.vgs.size(), -1);
    }
    Array<scalar>& W = q.W[g];
    if (q.wTimeIndex[g] != time_->timeIndex() || W.size() != nc) {
        q.wTimeIndex[g] = time_->timeIndex();
        W = Array<scalar>(nc);
        scalar* w = W.data();
        parallel_for(nc, VELA_LAMBDA(label c) { w[c] = 0; });
        const scalar e0 = scalar(2) / 3 - 1;
        for (std::size_t k = pb.vgBegin[g]; k < pb.vgBegin[g + 1]; ++k) {
            const scalar* f = pb.f[k]->internal().data();
            const scalar xp = std::pow(pb.x[k], e0);
            parallel_for(nc, VELA_LAMBDA(label c) { w[c] = w[c] + f[c] * xp; });
        }
    }
    return W.data();
}

bool TwoPhaseEulerSolver::popBal13ModelSourceRhoSus(std::size_t i, Array<scalar>& first, bool& hasFirst,
                                                    Array<scalar>& second, bool& hasSecond) const {
    const PopBal13& pb = pb13_;
    const label nc = ctx_->nCells();
    const std::size_t n = pb.x.size();
    const std::size_t g = popBal13Vg(i);
    hasFirst = hasSecond = false;
    const scalar e1 = scalar(2) / 3;
    for (int side = 0; side < 2; ++side) {
        if (side == 0 ? i == 0 : i == n - 1) continue;
        if (side == 0 ? i != pb.vgBegin[g] : i + 1 != pb.vgBegin[g + 1]) continue;
        const std::size_t o = side == 0 ? i - 1 : i + 1;
        const int po = pb.gph[o];
        const PopBal13::PcSource* use = nullptr;
        for (const PopBal13::PcSource& q : pb.pcSources) {
            const Of13PhaseChange& pc = of13Pc_[q.pc];
            if (pc.p1 != po && pc.p2 != po) continue;
            const io::Dictionary* src = pb.fData[i].extra.findDict("sources");
            const io::Entry* e = src ? src->findEntry(pc.name) : nullptr;
            if (!e || !e->isDict()) continue;
            const std::string t = e->dict().getOrDefault<std::string>("type", "");
            if (t == "interfacialGrowthSizeGroup" || t == "interfacialGrowthGroupFraction") use = &q;
        }
        if (!use) continue;
        Array<scalar> S;
        popBal13PcRate(*use, po, S);
        const scalar* Wo = popBal13GrowthW(*use, popBal13Vg(o));
        const scalar* Sd = S.data();
        const scalar* fo = pb.f[o]->internal().data();
        const scalar xi = pb.x[i], xo = pb.x[o];
        const scalar po3 = std::pow(xo, e1), r = xi / xo;
        Array<scalar>& out = side == 0 ? first : second;
        out = Array<scalar>(nc);
        scalar* od = out.data();
        if (side == 0) {
            const scalar d = xi - xo;
            parallel_for(nc, VELA_LAMBDA(label c) { od[c] = posPartS(Sd[c]) * (((fo[c] * (po3 / Wo[c])) * r) / d); });
            hasFirst = true;
        } else {
            const scalar d = xo - xi;
            parallel_for(
                nc, VELA_LAMBDA(label c) { od[c] = negPartS(Sd[c]) * ((((-fo[c]) * (po3 / Wo[c])) * r) / d); });
            hasSecond = true;
        }
    }
    return hasFirst || hasSecond;
}

bool TwoPhaseEulerSolver::popBal13PcRate(const PopBal13::PcSource& q, int p, Array<scalar>& S) const {
    const Of13PhaseChange& pc = of13Pc_[q.pc];
    if (pc.p1 != p && pc.p2 != p) return false;
    const label nc = ctx_->nCells();
    Array<scalar> scratch;
    const scalar* d = of13PhaseChangeRate(pc, scratch);
    const scalar s = pc.p1 == p ? scalar(-1) : scalar(1);
    S = Array<scalar>(nc);
    scalar* o = S.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = s * d[c]; });
    return true;
}

void TwoPhaseEulerSolver::popBal13NucleationEta(const PopBal13::PcSource& q, std::size_t i, Array<scalar>& eta) const {
    const PopBal13& pb = pb13_;
    const Of13PhaseChange& pc = of13Pc_[q.pc];
    const Of13WallBoiling& wb = *pc.wb;
    const label nc = ctx_->nCells();
    const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
    // d = mask dVapour, mask = (|mDot| < rootVSmall); then each boiling
    // wall face adds dDeparture mDot_face/mDot_cell to its unmasked cell
    // (patches and faces in order).
    Array<scalar> d(nc);
    scalar* dd = d.data();
    const scalar* m = pc.mDot.data();
    // The vapour (the one velocity group) diameter: its d.<phase>.
    const scalar* dv = phases_[static_cast<std::size_t>(pc.p2)].dIate->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { dd[c] = (m[c] < 0 ? -m[c] : m[c]) - rootVSmall < 0 ? dv[c] : 0; });
    for (const Of13WallBoiling::WallPatch& w : wb.patches) {
        const label* sc = w.sumCells.data();
        const label* so = w.sumOffsets.data();
        const label* sf = w.sumFaces.data();
        const scalar* fd = w.dDep.data();
        const scalar* fm = w.mDot.data();
        parallel_for(
            w.nSumCells, VELA_LAMBDA(label k) {
                const label c = sc[k];
                if ((m[c] < 0 ? -m[c] : m[c]) - rootVSmall < 0) return;
                scalar acc = dd[c];
                for (label j = so[k]; j < so[k + 1]; ++j) acc += (fd[sf[j]] * fm[sf[j]]) / m[c];
                dd[c] = acc;
            });
    }
    // etaV(i, v): max(min(c0a + c0b/v, c1a + c1b/v), 0), v = pi/6 d^3.
    const std::size_t n = pb.x.size();
    scalar c0a = 1, c0b = 0, c1a = 1, c1b = 0;
    if (i != 0) {
        const scalar x0 = 1 / pb.x[i - 1], xi = 1 / pb.x[i];
        c0a = -x0 / (xi - x0);
        c0b = 1 / (xi - x0);
    }
    if (i != n - 1) {
        const scalar xi = 1 / pb.x[i], x1 = 1 / pb.x[i + 1];
        c1a = x1 / (x1 - xi);
        c1b = -1 / (x1 - xi);
    }
    eta = Array<scalar>(nc);
    scalar* e = eta.data();
    const scalar sixth = scalar(M_PI) / 6;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar v = sixth * (dd[c] * dd[c] * dd[c]);
            const scalar a = c0a + c0b / v, b = c1a + c1b / v;
            const scalar mn = a < b ? a : b;
            e[c] = mn > 0 ? mn : scalar(0);
        });
}

void TwoPhaseEulerSolver::popBal13PhaseChangeSources() {
    // The size groups' `sources` entries of each phase change into or out
    // of a velocity group phase (read once).
    PopBal13& pb = pb13_;
    if (pb.pcBuilt) return;
    pb.pcBuilt = true;
    pb.pcSources.clear();
    const std::size_t n = pb.x.size();
    const double small = std::numeric_limits<double>::epsilon();
    const double rootVSmall = std::sqrt(std::numeric_limits<double>::min());
    for (std::size_t m = 0; m < of13Pc_.size(); ++m) {
        const Of13PhaseChange& pc = of13Pc_[m];
        bool touches = false;
        for (int g : pb.vgs) touches = touches || g == pc.p1 || g == pc.p2;
        if (!touches) continue;
        PopBal13::PcSource q;
        q.pc = m;
        q.eta.assign(n, scalar(0));
        q.kappaValue.resize(n);
        for (std::size_t vg = 0; vg < pb.vgs.size(); ++vg) {
            const int ph = pb.vgs[vg];
            if (ph != pc.p1 && ph != pc.p2) continue;
            const std::size_t gb = pb.vgBegin[vg], ge = pb.vgBegin[vg + 1];
            for (std::size_t i = gb; i < ge; ++i) {
                const io::FieldData& fd = pb.fData[i];
                const std::string where = startTimeName_ + "/" + fd.name + ": sources/" + pc.name;
                const io::Dictionary* src = fd.extra.findDict("sources");
                const io::Entry* e = src ? src->findEntry(pc.name) : nullptr;
                if (!e || !e->isDict())
                    throw std::runtime_error(where + ": no source condition for fvModel " + pc.name);
                const io::Dictionary& sd = e->dict();
                const std::string type = of13SourceType(sd.get<std::string>("type"));
                if (type != "distributionSizeGroup" && type != "interfacialGrowthSizeGroup" &&
                    type != "nucleationSizeGroup")
                    io::refuse("populationBalance", where + ": type " + type +
                                                        " is not implemented (distributionSizeGroup, "
                                                        "interfacialGrowthSizeGroup, nucleationSizeGroup)");
                const bool growth = type == "interfacialGrowthSizeGroup";
                const bool nucleation = type == "nucleationSizeGroup";
                if (i != gb && (growth != q.growth || nucleation != q.nucleation))
                    io::refuse("populationBalance", where +
                                                        ": size groups of one velocity group with different "
                                                        "source types");
                q.growth = growth;
                q.nucleation = nucleation;
                if (nucleation) {
                    if (pc.kind != 2 || !pc.wb)
                        io::refuse("populationBalance", where +
                                                            ": nucleationSizeGroup of a phase change other "
                                                            "than wallBoiling");
                    if (pb.fractal)
                        io::refuse("populationBalance", where + ": nucleationSizeGroup with fractal groups");
                    if (ph != pc.p2)
                        io::refuse("populationBalance", where +
                                                            ": nucleationSizeGroup other than into the "
                                                            "wallBoiling model's vapour");
                    for (const io::Entry* x : sd.entries()) x->markUsed();
                    continue;
                }
                if (growth) {
                    if (pb.vgs.size() != 1 && pb.fractal)
                        io::refuse("populationBalance", where +
                                                            ": interfacialGrowthSizeGroup with more than one "
                                                            "velocity group and fractal groups");
                    for (const io::Entry* x : sd.entries()) x->markUsed();
                    if (pb.fractal) {
                        const io::FieldData& kd = pb.kappaData[i];
                        const std::string kw = startTimeName_ + "/" + kd.name + ": sources/" + pc.name;
                        const io::Dictionary* ks = kd.extra.findDict("sources");
                        const io::Entry* ke = ks ? ks->findEntry(pc.name) : nullptr;
                        if (!ke || !ke->isDict())
                            throw std::runtime_error(kw + ": no source condition for fvModel " + pc.name);
                        const std::string kt = of13SourceType(ke->dict().get<std::string>("type"));
                        if (kt != "ParkRogakSurfaceAreaVolumeRatio" && kt != "interfacialGrowthSurfaceAreaVolumeRatio")
                            io::refuse("populationBalance", kw + ": type " + kt +
                                                                " with interfacialGrowthSizeGroup is not implemented "
                                                                "(ParkRogakSurfaceAreaVolumeRatio, "
                                                                "interfacialGrowthSurfaceAreaVolumeRatio)");
                        for (const io::Entry* x : ke->dict().entries()) x->markUsed();
                        q.parkRogak = kt == "ParkRogakSurfaceAreaVolumeRatio";
                    }
                    continue;
                }
                const io::Dictionary& dd = sd.subDict("distribution");
                const std::string dt = dd.get<std::string>("type");
                if (dt != "fixedValue")
                    io::refuse("populationBalance",
                               where + ": distribution " + dt + " is not implemented (fixedValue)");
                const double val = dd.get<double>("value");
                // etaV over groups [a, b] of the whole balance: the basis
                // function's integral against a delta at val (fixedValue
                // integralPDFxPow = pos(x - value) value^e).
                const auto etaV = [&](std::size_t a, std::size_t b) {
                    const bool first = a == 0, last = b == n - 1;
                    const double ds[4] = {first ? val * (1 - small) : double(pb.dSph[a - 1]), double(pb.dSph[a]),
                                          double(pb.dSph[b]), last ? val * (1 + small) : double(pb.dSph[b + 1])};
                    const double vm3 = 1 / (val * val * val);
                    double I0[4], Iv[4];
                    for (int k = 0; k < 4; ++k) {
                        const double ps = ds[k] - val >= 0 ? 1.0 : 0.0;
                        I0[k] = ps * 1.0;
                        Iv[k] = ps * vm3 * 6 / M_PI;
                    }
                    double c0a = 1, c0b = 0, c1a = 1, c1b = 0;
                    if (a != 0) {
                        const double x0 = 1 / double(pb.x[a - 1]), xi = 1 / double(pb.x[a]);
                        c0a = -x0 / (xi - x0);
                        c0b = 1 / (xi - x0);
                    }
                    if (b != n - 1) {
                        const double xi = 1 / double(pb.x[b]), x1 = 1 / double(pb.x[b + 1]);
                        c1a = x1 / (x1 - xi);
                        c1b = -1 / (x1 - xi);
                    }
                    return c0a * (I0[1] - I0[0]) + c0b * (Iv[1] - Iv[0]) + I0[2] - I0[1] + c1a * (I0[3] - I0[2]) +
                           c1b * (Iv[3] - Iv[2]);
                };
                const double sg = etaV(i, i), vgI = etaV(gb, ge - 1);
                const double sgSmall = rootVSmall / double(ge - gb);
                q.eta[i] = static_cast<scalar>(std::max(sg, sgSmall) / std::max(vgI, rootVSmall));
                if (pb.fractal) {
                    const io::FieldData& kd = pb.kappaData[i];
                    const std::string kw = startTimeName_ + "/" + kd.name + ": sources/" + pc.name;
                    const io::Dictionary* ks = kd.extra.findDict("sources");
                    const io::Entry* ke = ks ? ks->findEntry(pc.name) : nullptr;
                    if (!ke || !ke->isDict())
                        throw std::runtime_error(kw + ": no source condition for fvModel " + pc.name);
                    const std::string kt = of13SourceType(ke->dict().get<std::string>("type"));
                    if (kt != "uniformFixedValueSurfaceAreaVolumeRatio")
                        io::refuse(
                            "populationBalance",
                            kw + ": type " + kt + " is not implemented (uniformFixedValueSurfaceAreaVolumeRatio)");
                    q.kappaValue[i] = fv::Function1<scalar>::New("uniformValue", ke->dict());
                }
            }
        }
        pb.pcSources.push_back(std::move(q));
    }
}

}  // namespace vela::solvers
