// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's population balance (populationBalanceTwoPhaseSystem
// with one velocityGroup phase). The phase's volume fraction is split into
// size groups f_i of representative volume x_i = formFactor d_i^3, each
// transported with the phase:
//   ddt(alpha, rho, f_i) + div(alphaRhoPhi, f_i)
//     - Sp(ddt(alpha, rho) + div(alphaRhoPhi) - dmdt, f_i)
//   == Su_i rho - SuSp(SuSp_i rho, f_i)
//      + fvc::ddt(residualAlpha rho, f_i) - fvm::ddt(residualAlpha rho, f_i)
// (one multivariate convection scheme for all the groups), after the
// phase fractions of an outer corrector (only the final one when
// solveOnFinalIterOnly is set). The birth (Su) and death (SuSp) rates
// come from coalescence (CoulaloglouTavlarides: turbulent collisions in
// the continuous phase), breakup (exponential with uniformBinary
// daughters) and drift (densityChange: growth as the phase density
// falls), with a new size shared between the two groups around it. The
// phase's diameter is the Sauter mean 1/sum(f_i/d_i).
#include <cmath>
#include <cstdio>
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

std::string exactText(scalar v) {
    char b[64];
    std::snprintf(b, sizeof b, "uniform %.17g", static_cast<double>(v));
    return b;
}

// OpenFOAM pos() and neg(): pos(0) = neg(0) = 0.
VELA_HD inline scalar posS(scalar s) { return s > 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar negS(scalar s) { return s < 0 ? scalar(1) : scalar(0); }

// A clamped table lookup (OpenFOAM interpolationTable, CLAMP bounding).
VELA_HD inline scalar popBalTable(const scalar* z, const scalar* v, label n, scalar q) {
    if (q < z[0]) return v[0];
    if (q >= z[n - 1]) return v[n - 1];
    label lo = 0, hi = 0;
    for (label i = 0; i < n; ++i) {
        if (q >= z[i]) {
            lo = hi = i;
        } else {
            hi = i;
            break;
        }
    }
    if (lo == hi) return v[hi];
    return v[lo] + (v[hi] - v[lo]) * (q - z[lo]) / (z[hi] - z[lo]);
}

// The regularised upper incomplete gamma function Q(a, x): the series of
// P = 1 - Q below x = a + 1, a continued fraction (modified Lentz) above.
double upperGammaQ(double a, double x) {
    if (x <= 0) return 1.0;
    const double lg = std::lgamma(a);
    if (x < a + 1) {
        double ap = a, del = 1.0 / a, sum = del;
        for (int n = 0; n < 10000; ++n) {
            ap += 1;
            del *= x / ap;
            sum += del;
            if (std::abs(del) < std::abs(sum) * 1e-17) break;
        }
        return 1.0 - sum * std::exp(-x + a * std::log(x) - lg);
    }
    const double tiny = 1e-300;
    double b = x + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
    for (int i = 1; i < 10000; ++i) {
        const double an = -i * (i - a);
        b += 2;
        d = an * d + b;
        if (std::abs(d) < tiny) d = tiny;
        c = b + an / c;
        if (std::abs(c) < tiny) c = tiny;
        d = 1 / d;
        const double del = d * c;
        h *= del;
        if (std::abs(del - 1) < 1e-17) break;
    }
    return std::exp(-x + a * std::log(x) - lg) * h;
}

}  // namespace

void TwoPhaseEulerSolver::initPopulationBalance(int vgi) {
    PopulationBalance& pb = popBal_;
    PopulationBalance::VelocityGroup& vg = pb.vgs[static_cast<std::size_t>(vgi)];
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(vg.phase)];
    const std::string suffix = "." + ph.name + "." + pb.name;
    // f.<phase>.<balance> (MUST_READ): the size groups take its patch types,
    // constructed without its entries (inletOutlet on the mixture flux phi),
    // every value the group's own; a start-time file of a group wins.
    log_ << "Reading field f" << suffix << "\n\n";
    vg.fData = case_.readField("f" + suffix, startTimeName_);
    vg.fField = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, vg.fData));
    for (PopulationBalance::Group& g : pb.groups) {
        if (g.vg != vgi) continue;
        const std::string n = g.name + suffix;
        if (case_.hasField(n, startTimeName_)) {
            g.data = case_.readField(n, startTimeName_);
        } else {
            g.data = vg.fData;
            g.data.name = n;
            g.data.internalUniform = true;
            g.data.internal = {static_cast<double>(g.value)};
            for (io::PatchFieldData& pt : g.data.patches) {
                const std::string& t = pt.type;
                if (t != "fixedValue" && t != "zeroGradient" && t != "inletOutlet" && t != "calculated" &&
                    t != "empty" && t != "symmetry" && t != "symmetryPlane" && t != "wedge" && t != "cyclic" &&
                    t != "processor")
                    io::refuse("sizeGroup", vg.fData.name + ": patch " + pt.name + ": boundary condition " + t +
                                                " is not implemented for the size groups (fixedValue, zeroGradient, "
                                                "inletOutlet, calculated, constraint types)");
                io::Dictionary d;
                d.setText("type", t);
                if (t == "inletOutlet") d.setText("inletValue", exactText(g.value));
                if (t != "empty" && t != "zeroGradient" && t != "symmetry" && t != "symmetryPlane" && t != "wedge" &&
                    t != "cyclic") {
                    d.setText("value", exactText(g.value));
                    pt.hasValue = true;
                    pt.valueUniform = true;
                    pt.value = {static_cast<double>(g.value)};
                } else {
                    pt.hasValue = false;
                    pt.value.clear();
                }
                pt.dict = std::move(d);
            }
        }
        g.f = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, g.data));
        ctx_->registry().add(*g.f);
        g.f0 = g.f->internal().clone();
    }
    const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
    if (sd.getOrDefault<bool>("renormalizeAtRestart", false) || sd.getOrDefault<bool>("renormalize", false)) {
        // f *= pos(f), then f /= fSum (cells and the assignable patches).
        const label n = static_cast<label>(pb.groups.size());
        fv::volScalarField fs = calculated(ctx, "fSum");
        {
            const SW o = wr(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
        }
        for (label i = 0; i < n; ++i) {
            if (pb.groups[static_cast<std::size_t>(i)].vg != vgi) continue;
            const SP x = rd(*pb.groups[static_cast<std::size_t>(i)].f);
            const SW o = wr(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + x(k, b); });
        }
        for (label i = 0; i < n; ++i) {
            if (pb.groups[static_cast<std::size_t>(i)].vg != vgi) continue;
            fv::volScalarField& f = *pb.groups[static_cast<std::size_t>(i)].f;
            const SW o = wr(f);
            const SP s = rd(fs);
            Array<scalar> keep = f.boundary().clone();
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = (o(k, b) * posS(o(k, b))) / s(k, b); });
            // Fixed-value patches keep their values.
            for (label p = 0; p < f.nPatches(); ++p) {
                const fv::PatchField<scalar>& pf = f.patchField(p);
                if (!pf.fixesValue()) continue;
                const label s0 = pf.boundaryStart(), sz = pf.size();
                scalar* fb = f.boundary().data();
                const scalar* kb = keep.data();
                parallel_for(sz, VELA_LAMBDA(label k) { fb[s0 + k] = kb[s0 + k]; });
            }
        }
    }
    // The size groups must add to one, checked after the start-time
    // renormalisation: OpenFOAM's velocityGroup divides by the sum taken
    // before negative values are zeroed, so a renormalised field with
    // negative entries can still fail this check, and OpenFOAM stops.
    {
        Array<scalar> sumA, volA(nc);
        zeroedArrayS(sumA, nc);
        {
            scalar* sa = sumA.data();
            scalar* va = volA.data();
            const fv::FvView fvw = ctx.view();
            parallel_for(nc, VELA_LAMBDA(label c) { va[c] = fvw.m.V[c]; });
            for (const PopulationBalance::Group& g : pb.groups) {
                if (g.vg != vgi) continue;
                const scalar* fg = g.f->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { sa[c] = sa[c] + fg[c]; });
            }
        }
        const std::vector<scalar> sum = sumA.toHost();
        const std::vector<scalar> V = volA.toHost();
        double sv = 0, s = 0, mn = 1e300, mx = -1e300;
        for (label c = 0; c < nc; ++c) {
            const double x = sum[static_cast<std::size_t>(c)];
            s += x * V[static_cast<std::size_t>(c)];
            sv += V[static_cast<std::size_t>(c)];
            mn = std::min(mn, x);
            mx = std::max(mx, x);
        }
        // OpenFOAM's min/max of the sum field include its boundary values
        // (the weighted average does not): an inletOutlet outlet whose
        // inflow faces hold inletValue 0 for every group makes the sum 0
        // there, so such a restart stops in OpenFOAM too.
        {
            std::vector<double> bsum;
            const fv::volScalarField* first = nullptr;
            for (const PopulationBalance::Group& g : pb.groups) {
                if (g.vg != vgi) continue;
                const std::vector<scalar> fb = g.f->boundary().toHost();
                if (!first) {
                    first = g.f.get();
                    bsum.assign(fb.size(), 0.0);
                }
                for (std::size_t k = 0; k < fb.size() && k < bsum.size(); ++k) bsum[k] += fb[k];
            }
            if (first)
                for (label p = 0; p < first->nPatches(); ++p) {
                    const fv::PatchField<scalar>& pf = first->patchField(p);
                    if (pf.type() == "empty") continue;
                    for (label k = 0; k < pf.size(); ++k) {
                        const double x = bsum[static_cast<std::size_t>(pf.boundaryStart() + k)];
                        mn = std::min(mn, x);
                        mx = std::max(mx, x);
                    }
                }
        }
        if ((std::abs(1 - s / sv) >= 1e-5 || std::abs(1 - mx) >= 1e-5 || std::abs(1 - mn) >= 1e-5))
            throw std::runtime_error("Initial values of the sizeGroups belonging to velocityGroup " + ph.name +
                                     " must add to unity (set renormalize or renormalizeAtRestart in the " + pb.name +
                                     " solver dictionary)");
    }
    zeroedArrayS(vg.dmdt, nc);
    ph.dIate = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + ph.name));
    popBalSauterDiameter(vgi);
    vg.initialised = true;
    for (const PopulationBalance::VelocityGroup& v : pb.vgs)
        if (!v.initialised) return;
    initPopulationBalanceGlobals();
}

void TwoPhaseEulerSolver::initPopulationBalanceGlobals() {
    PopulationBalance& pb = popBal_;
    const label nc = ctx_->nCells();
    // The sourceUpdateInterval counter starts at the time index times nCorr.
    {
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), pb.name);
        const label nCorr = d.get<label>("nCorr");
        const label interval = d.getOrDefault<label>("sourceUpdateInterval", 1);
        pb.sourceUpdateCounter = (static_cast<label>(time_->timeIndex()) * nCorr) % interval;
    }
    // The daughter size distributions nik[k][i] (i <= k) of each breakup
    // model: uniformBinary or LaakkonenAlopaeusAittamaa.
    {
        const std::size_t N = pb.groups.size();
        const auto X = [&](std::size_t i) { return pb.groups[i].x; };
        const auto p2 = [](scalar s) { return s * s; };
        const auto p3 = [&](scalar s) { return s * p2(s); };
        const auto p4 = [&](scalar s) { return p2(p2(s)); };
        const auto p5 = [&](scalar s) { return s * p4(s); };
        const auto p6 = [&](scalar s) { return p3(p2(s)); };
        // LaakkonenAlopaeusAittamaa: the part from the group above (up) and
        // from the group below (down).
        const auto up = [&](scalar xi, scalar xii, scalar xk) {
            return (scalar(5.0) * p4(xii) * p2(xk) - scalar(12.0) * p5(xi) * xii + scalar(10.0) * p6(xi) -
                    (scalar(20.0) * p3(xi) * xii - scalar(15.0) * p4(xi)) * p2(xk) - scalar(6.0) * p5(xii) * xk -
                    (24 * p5(xi) - 30 * p4(xi) * xii) * xk + 2 * p6(xii)) /
                   ((xii - xi) * p5(xk));
        };
        const auto down = [&](scalar xi, scalar x, scalar xk) {
            return ((scalar(15.0) * p4(xi) - scalar(20.0) * x * p3(xi)) * p2(xk) + scalar(5.0) * p4(x) * p2(xk) +
                    (scalar(30.0) * x * p4(xi) - scalar(24.0) * p5(xi)) * xk - scalar(6.0) * p5(x) * xk +
                    scalar(10.0) * p6(xi) - scalar(12.0) * x * p5(xi) + scalar(2.0) * p6(x)) /
                   ((xi - x) * p5(xk));
        };
        for (auto& m : pb.breakup) {
            m.nik.assign(N, {});
            for (std::size_t k = 0; k < N; ++k)
                for (std::size_t i = 0; i <= k; ++i) {
                    const scalar xi = X(i), xk = X(k);
                    scalar v;
                    if (m.dsd == 0) {
                        if (i == 0)
                            v = (X(i + 1) - xi) / xk;
                        else if (i == k)
                            v = (xi - X(i - 1)) / xk;
                        else
                            v = (X(i + 1) - xi) / xk + (xi - X(i - 1)) / xk;
                    } else {
                        if (i == 0)
                            v = up(xi, X(i + 1), xk);
                        else if (i == k)
                            v = down(xi, X(i - 1), xk);
                        else
                            v = up(xi, X(i + 1), xk) + down(xi, X(i - 1), xk);
                    }
                    m.nik[k].push_back(v);
                }
        }
        // Binary breakup: the class boundaries v (x_0, the midpoints, x_N-1)
        // and delta[i][j], the part of class i below half of x_j.
        if (!pb.binaryBreakup.empty()) {
            std::vector<scalar> vb{X(0)};
            for (std::size_t i = 1; i < N; ++i) vb.push_back(scalar(0.5) * (X(i - 1) + X(i)));
            vb.push_back(X(N - 1));
            pb.delta.assign(N, std::vector<scalar>(N, 0));
            for (std::size_t i = 0; i < N; ++i)
                for (std::size_t j = 0; j < N; ++j) {
                    scalar dl = vb[i + 1] - vb[i];
                    const scalar h = scalar(0.5) * X(j);
                    if (vb[i] < h && h < vb[i + 1])
                        dl = std::abs(h - vb[i]);
                    else if (h <= vb[i])
                        dl = 0;
                    pb.delta[i][j] = dl;
                }
        }
        // LuoSvendsen: Q(5/11, z) tabulated at z = 0 and every 0.01 up to 10.
        bool luo = false;
        for (const auto& m : pb.binaryBreakup) luo = luo || m.type == 0;
        if (luo) {
            std::vector<scalar> z{0}, q{1};
            for (scalar zz = 1e-2; zz <= 10.0; zz = zz + 1e-2) {
                z.push_back(zz);
                q.push_back(static_cast<scalar>(upperGammaQ(5.0 / 11.0, zz)));
            }
            pb.gammaQz = Array<scalar>(z);
            pb.gammaQ5by11 = Array<scalar>(q);
        }
    }
    pb.Su.clear();
    pb.SuSp.clear();
    pb.Su.resize(pb.groups.size());
    pb.SuSp.resize(pb.groups.size());
    for (std::size_t i = 0; i < pb.groups.size(); ++i) {
        zeroedArrayS(pb.Su[i], nc);
        zeroedArrayS(pb.SuSp[i], nc);
    }
    for (PopulationBalance::MassPair& m : pb.pDmdt) zeroedArrayS(m.m, nc);
    if (pb.vgs.size() > 1) {
        pb.alphas = std::make_unique<fv::volScalarField>(calculated(*ctx_, "alpha." + pb.name));
        pb.dsm = std::make_unique<fv::volScalarField>(calculated(*ctx_, "d." + pb.name));
        pb.U = std::make_unique<fv::volVectorField>(calculatedV(*ctx_, "U." + pb.name));
    }
}

void TwoPhaseEulerSolver::popBalSauterDiameter(int vgi) {
    // d = 1/sum(f_i/d_i) over the velocity group's size groups, cells and
    // boundary faces.
    PopulationBalance& pb = popBal_;
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField& d = *phases_[static_cast<std::size_t>(pb.vgs[static_cast<std::size_t>(vgi)].phase)].dIate;
    fv::volScalarField inv = calculated(ctx, "invDsm");
    {
        const SW o = wr(inv);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    for (const PopulationBalance::Group& g : pb.groups) {
        if (g.vg != vgi) continue;
        const SP x = rd(*g.f);
        const SW o = wr(inv);
        const scalar di = g.d;
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + x(k, b) / di; });
    }
    const SP s = rd(inv);
    const SW o = wr(d);
    cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1.0) / s(k, b); });
}

void TwoPhaseEulerSolver::popBalSources() {
    // populationBalanceModel::sources(): per size group i, coalescence with
    // every smaller-or-equal group j (while x_i + x_j fits), breakup, binary
    // breakup, drift and nucleation; a birth at a size between two groups
    // is shared between them (gamma).
    PopulationBalance& pb = popBal_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const label N = static_cast<label>(pb.groups.size());
    const Phase& pc = phases_[static_cast<std::size_t>(pb.cont)];
    const bool multiVg = pb.vgs.size() > 1;
    for (PopulationBalance::MassPair& m : pb.pDmdt) {
        scalar* o = m.m.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
    }
    for (label i = 0; i < N; ++i) {
        scalar* su = pb.Su[static_cast<std::size_t>(i)].data();
        scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                su[c] = 0;
                sp[c] = 0;
            });
    }
    const auto x = [&](label i) { return pb.groups[static_cast<std::size_t>(i)].x; };
    const auto dg = [&](label i) { return pb.groups[static_cast<std::size_t>(i)].d; };
    // gamma(i, v): the share of a new size v taken by group i.
    const auto popBalGamma = [&](label i, scalar vv) -> scalar {
        const scalar xi = x(i);
        const scalar lower = i == 0 ? xi : x(i - 1);
        const scalar upper = i == N - 1 ? xi : x(i + 1);
        if (vv < lower || vv > upper) return 0;
        if (vv <= xi) return (vv - lower) / (xi - lower);
        return (upper - vv) / (upper - xi);
    };
    // Per size group: its velocity group's phase, fraction, density,
    // velocity, residual fraction and surface tension with the continuous
    // phase.
    const auto P = [&](label i) {
        return pb.vgs[static_cast<std::size_t>(pb.groups[static_cast<std::size_t>(i)].vg)].phase;
    };
    const auto A = [&](label i) { return phases_[static_cast<std::size_t>(P(i))].alpha->internal().data(); };
    const auto RHO = [&](label i) {
        return phases_[static_cast<std::size_t>(P(i))].thermo->rhoField()->internal().data();
    };
    const auto SIG = [&](label i) { return popBalSigma(P(i)); };
    // populationBalanceModel::alphas(): the sum of the velocity groups'
    // fractions with more than one (zero before the first solution), else
    // the velocity group's fraction.
    const scalar* al = multiVg ? pb.alphas->internal().data()
                               : phases_[static_cast<std::size_t>(pb.vgs[0].phase)].alpha->internal().data();
    Array<scalar> rate(nc), sui(nc);
    scalar* r = rate.data();
    scalar* si = sui.data();
    // pDmdt of the pair (phase p1, phase p2) += coef S rho.
    const auto addP = [&](int p1, int p2, scalar coef, const scalar* S, const scalar* rr, bool minus) {
        if (p1 == p2) return;
        for (PopulationBalance::MassPair& m : pb.pDmdt) {
            scalar sgn;
            if (m.a == p1 && m.b == p2)
                sgn = 1;
            else if (m.a == p2 && m.b == p1)
                sgn = -1;
            else
                continue;
            scalar* o = m.m.data();
            const scalar k = sgn * coef;
            if (minus)
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] - (k * S[c]) * rr[c]; });
            else
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + (k * S[c]) * rr[c]; });
            return;
        }
    };

    // Continuous-phase inputs: epsilon (when a model needs it), mu, rho.
    bool needEps = false;
    for (const auto& m : pb.coalescence) needEps = needEps || m.type == 0 || m.type == 3 || m.type == 4 || m.type == 5;
    for (const auto& m : pb.breakup) needEps = needEps || m.type == 2;
    for (const auto& m : pb.binaryBreakup) needEps = needEps || m.type == 0 || m.type == 1;
    const scalar* eps = nullptr;
    if (needEps) {
        const fv::volScalarField* e = pc.turbulence ? pc.turbulence->findField("epsilon") : nullptr;
        if (!e)
            io::refuse("populationBalance", "the population balance submodels need the " + pc.name +
                                                " phase's turbulence epsilon (kEpsilon family)");
        eps = e->internal().data();
    }
    const Array<scalar> muC = pc.thermo->mu().internal().clone();
    const scalar* mu = muC.data();
    const scalar* rhoC = pc.thermo->rhoField()->internal().data();
    for (const PopulationBalance::VelocityGroup& vg : pb.vgs)
        if (popBalVmLamb(vg.phase))
            throw std::runtime_error("population balance with Lamb virtual mass is not implemented");
    const scalar magG = magV(g_);
    const scalar pi = scalar(3.14159265358979323846);

    // Drift inputs: ddt(rho) + (grad(rho) & U) of the phase (densityChange)
    // and the phase's option mass source (constantDrift, constant
    // nucleation).
    bool needDRho = false, needMass = false;
    for (const auto& m : pb.drift) {
        needDRho = needDRho || m.type == 0;
        needMass = needMass || m.type == 1;
    }
    needMass = needMass || !pb.nucleation.empty();
    // Per velocity group: ddt(rho) + (grad(rho) & popBal U) (densityChange;
    // the population balance's U is the phase's with one velocity group,
    // else U.<balance>, zero before the first solution) and the phase's
    // option mass source.
    std::vector<Array<scalar>> dRhoV(pb.vgs.size()), massV(pb.vgs.size());
    for (std::size_t g = 0; g < pb.vgs.size(); ++g) {
        Phase& ph = phases_[static_cast<std::size_t>(pb.vgs[g].phase)];
        if (needDRho) {
            const fv::volScalarField& rho = *ph.thermo->rhoField();
            const auto gr = fv::fvc::grad(rho, schemes_.grad("grad(" + rho.name() + ")"));
            dRhoV[g] = Array<scalar>(nc);
            scalar* o = dRhoV[g].data();
            const Vec3* gv = gr.internal().data();
            const Vec3* U = multiVg ? pb.U->internal().data() : ph.U->internal().data();
            const scalar* r0 = ph.rho0.data();
            const scalar* rp = rho.internal().data();
            const RDt rt = rdt();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rt[c] * (rp[c] - r0[c]) + dot(gv[c], U[c]); });
        }
        if (needMass && !phaseOptionMass(pb.vgs[g].phase, massV[g])) zeroedArrayS(massV[g], nc);
    }
    const auto MS = [&](label i) {
        return massV[static_cast<std::size_t>(pb.groups[static_cast<std::size_t>(i)].vg)].data();
    };
    const scalar* nd = pb.numberDensity.empty() ? nullptr : pb.numberDensity.data();
    const scalar* lk = pb.kolmogorov.empty() ? nullptr : pb.kolmogorov.data();
    Array<scalar> rx(nc), rdx(nc);
    scalar* rxa = rx.data();
    scalar* rdxa = rdx.data();

    // Su_k += s0 (((r G) f_i alpha)/x_i (f_j alpha)/x_j), the coalescence
    // birth kernels written per term below.
    for (label i = 0; i < N; ++i) {
        const scalar* fi = pb.groups[static_cast<std::size_t>(i)].f->internal().data();
        const scalar xi = x(i), di = dg(i);
        const scalar* ai = A(i);
        const scalar* rhoP = RHO(i);
        const scalar sigma = SIG(i);
        const int pI = P(i);
        const scalar resA = phases_[static_cast<std::size_t>(pI)].residualAlpha;
        const Vec3* Ui = phases_[static_cast<std::size_t>(pI)].U->internal().data();
        const scalar* ms = needMass ? MS(i) : nullptr;
        if (!pb.coalescence.empty()) {
            for (label j = 0; j <= i; ++j) {
                const scalar xj = x(j), dj = dg(j);
                if (xi + xj > x(N - 1)) break;
                const scalar* fj = pb.groups[static_cast<std::size_t>(j)].f->internal().data();
                const scalar* aj = A(j);
                const int pJ = P(j);
                const Vec3* Uj = phases_[static_cast<std::size_t>(pJ)].U->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
                for (const auto& m : pb.coalescence) {
                    const scalar c1 = m.c[0], c2 = m.c[1], c3 = m.c[2];
                    if (m.type == 0) {
                        // CoulaloglouTavlarides
                        const scalar k1 = c1 * (std::pow(xi, scalar(2.0 / 3.0)) + std::pow(xj, scalar(2.0 / 3.0))) *
                                          std::sqrt(std::pow(xi, scalar(2.0 / 9.0)) + std::pow(xj, scalar(2.0 / 9.0)));
                        const scalar ci = std::cbrt(xi), cj = std::cbrt(xj);
                        const scalar q = ci * cj / (ci + cj);
                        const scalar q4 = (q * q) * (q * q);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar oa = scalar(1) + al[c];
                                const scalar oa3 = oa * (oa * oa);
                                const scalar ex = ((((-c2) * mu[c]) * rhoC[c]) * eps[c]) / (sigma * sigma) / oa3 * q4;
                                r[c] = r[c] + k1 * std::cbrt(eps[c]) / oa * std::exp(ex);
                            });
                    } else if (m.type == 1) {
                        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] + c1; });
                    } else if (m.type == 2) {
                        const scalar s = di + dj;
                        const scalar k = s * (s * s);
                        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] + k; });
                    } else if (m.type == 3) {
                        // Luo
                        const scalar xr = di / dj;
                        const scalar sb = std::sqrt(c1);
                        const scalar s1 = std::sqrt(scalar(1.0) + std::pow(xr, scalar(-2.0 / 3.0)));
                        const scalar k0 = pi / scalar(4.0) * ((di + dj) * (di + dj));
                        const scalar kc =
                            (-c2) * std::sqrt(scalar(0.75) * (scalar(1.0) + xr * xr) * (scalar(1.0) + xr * (xr * xr)));
                        const scalar ox = scalar(1.0) + xr;
                        const scalar ox3 = ox * (ox * ox);
                        const scalar Cvm = popBalCvm(pI);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar uij = sb * std::cbrt(eps[c] * di) * s1;
                                const scalar den = std::sqrt(rhoP[c] / rhoC[c] + Cvm) * ox3;
                                const scalar ex = kc / den * std::sqrt(rhoC[c] * di * (uij * uij) / sigma);
                                r[c] = r[c] + k0 * uij * std::exp(ex);
                            });
                    } else if (m.type == 4) {
                        // PrinceBlanch
                        const scalar rij = scalar(1.0) / (scalar(1.0) / di + scalar(1.0) / dj);
                        const scalar rij3 = rij * (rij * rij);
                        const scalar lh = std::log(c2 / c3);
                        const scalar r23 = std::pow(rij, scalar(2.0 / 3.0));
                        const bool turb = m.flag1, buoy = m.flag2;
                        const scalar kt = c1 * pi * ((di + dj) * (di + dj));
                        const scalar st = std::sqrt(std::pow(di, scalar(2.0 / 3.0)) + std::pow(dj, scalar(2.0 / 3.0)));
                        const scalar Sij = pi / scalar(4.0) * ((di + dj) * (di + dj));
                        const scalar gi = scalar(0.505) * magG * di, gj = scalar(0.505) * magG * dj;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar ce = std::exp((-std::sqrt(rij3 * rhoC[c] / (scalar(16.0) * sigma))) * lh *
                                                           std::cbrt(eps[c]) / r23);
                                if (turb) r[c] = r[c] + kt * std::cbrt(eps[c]) * st * ce;
                                if (buoy) {
                                    const scalar u = absS(std::sqrt(scalar(2.14) * sigma / (rhoC[c] * di) + gi) -
                                                          std::sqrt(scalar(2.14) * sigma / (rhoC[c] * dj) + gj));
                                    r[c] = r[c] + Sij * u * ce;
                                }
                            });
                    } else {
                        // LehrMilliesMewes
                        const scalar k0 = pi / scalar(4.0) * ((di + dj) * (di + dj));
                        const scalar s2 = std::sqrt(scalar(2.0));
                        const scalar sd = std::sqrt(std::cbrt(di * di) + std::cbrt(dj * dj));
                        const scalar cam = std::cbrt(c2);
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar uChar = maxS(s2 * std::cbrt(eps[c]) * sd, magV(Ui[c] - Uj[c]));
                                const scalar y = cam / std::cbrt(maxS(al[c], resA)) - scalar(1.0);
                                r[c] = r[c] + k0 * minS(uChar, c1) * std::exp(-(y * y));
                            });
                    }
                }
                // birthByCoalescence(i, j)
                const scalar vv = xi + xj;
                for (label k = i; k < N; ++k) {
                    const scalar G = popBalGamma(k, vv);
                    if (G == 0) continue;
                    const scalar c0 = i == j ? scalar(0.5) * x(k) : x(k);
                    scalar* su = pb.Su[static_cast<std::size_t>(k)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            si[c] = ((((((c0 * r[c]) * G) * fi[c]) * ai[c]) / xi) * fj[c]) * aj[c] / xj;
                            su[c] = su[c] + si[c];
                        });
                    if (multiVg) {
                        // The target's phase gains x_i/v and x_j/v of it
                        // from the colliding groups' phases.
                        const int pK = P(k);
                        addP(pK, pI, xi / vv, si, RHO(k), false);
                        addP(pK, pJ, xj / vv, si, RHO(k), false);
                    }
                }
                // deathByCoalescence(i, j)
                scalar* spi = pb.SuSp[static_cast<std::size_t>(i)].data();
                scalar* spj = pb.SuSp[static_cast<std::size_t>(j)].data();
                const bool same = i == j;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        spi[c] = spi[c] + (((r[c] * ai[c]) * fj[c]) * aj[c]) / xj;
                        if (!same) spj[c] = spj[c] + (((r[c] * aj[c]) * fi[c]) * ai[c]) / xi;
                    });
            }
        }
        for (const auto& m : pb.breakup) {
            // setBreakupRate(i)
            const scalar c1 = m.c[0], c2 = m.c[1], c3 = m.c[2];
            if (m.type == 0 || m.type == 1) {
                const scalar br = m.type == 0 ? c1 * std::exp(c2 * xi) : std::pow(xi, c1);
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = br; });
            } else {
                const scalar d53 = std::pow(di, scalar(5.0 / 3.0)), d43 = std::pow(di, scalar(4.0 / 3.0));
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar e = eps[c];
                        const scalar t1 = c2 * sigma / (rhoC[c] * d53 * std::pow(e, scalar(2.0 / 3.0)));
                        const scalar t2 = c3 * mu[c] / (std::sqrt(rhoC[c] * rhoP[c]) * std::cbrt(e) * d43);
                        r[c] = c1 * std::cbrt(e) * std::erfc(std::sqrt(t1 + t2));
                    });
            }
            // birthByBreakup(i): daughters in every group up to i.
            for (label k = 0; k <= i; ++k) {
                const scalar nik = m.nik[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                const scalar xk = x(k);
                scalar* su = pb.Su[static_cast<std::size_t>(k)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        si[c] = ((((xk * r[c]) * nik) * fi[c]) * ai[c]) / xi;
                        su[c] = su[c] + si[c];
                    });
                if (multiVg) addP(P(k), pI, scalar(1), si, RHO(k), false);
            }
            // deathByBreakup(i)
            scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] + r[c] * ai[c]; });
        }
        if (!pb.binaryBreakup.empty()) {
            // Parent i into daughters j while delta[j][i] != 0.
            for (label j = 0; j < N && pb.delta[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] != 0; ++j) {
                const scalar xj = x(j), dj = dg(j);  // the daughter (OpenFOAM's fi)
                const int pJ = P(j);
                const scalar sigmaJ = SIG(j);
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
                for (const auto& m : pb.binaryBreakup) {
                    const scalar c1 = m.c[0], c2 = m.c[1], c3 = m.c[2];
                    if (m.type == 2) {
                        const scalar k = std::pow(xi, c1) * scalar(2.0) / xi;
                        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] + k; });
                    } else if (m.type == 1) {
                        // LehrMilliesMewes (daughter d_j, parent d_i)
                        const scalar p2 = std::pow(scalar(2.0), scalar(0.4)) * dj;
                        const scalar p15 = std::pow(scalar(2.0), scalar(1.0 / 15.0)) * di;
                        const scalar pipow = std::pow(pi, scalar(1.5));
                        const scalar s2 = std::sqrt(scalar(2.0));
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar sr = sigma / rhoC[c];
                                const scalar L = std::pow(sr, scalar(3.0 / 5.0)) / std::pow(eps[c], scalar(2.0 / 5.0));
                                const scalar T = std::pow(sr, scalar(2.0 / 5.0)) / std::pow(eps[c], scalar(3.0 / 5.0));
                                const scalar pl = di / L, dl = dj / L;
                                const scalar lg = std::log(p2 / L);
                                scalar t = scalar(0.5) * std::pow(pl, scalar(5.0 / 3.0));
                                t = t * std::exp((-s2) / (pl * (pl * pl)));
                                t = t * scalar(6.0);
                                t = t / pipow;
                                t = t / (dl * (dl * dl));
                                t = t * std::exp((-scalar(9.0)) / scalar(4.0) * (lg * lg));
                                t = t / maxS(scalar(1.0) + std::erf(scalar(1.5) * std::log(p15 / L)), scalar(1e-15));
                                t = t / (T * (L * (L * L)));
                                r[c] = r[c] + t;
                            });
                    } else {
                        // LuoSvendsen (daughter x_j, parent x_i)
                        const scalar xr = xj / xi;
                        const scalar cf = std::pow(xr, scalar(2.0 / 3.0)) + std::pow((1 - xr), scalar(2.0 / 3.0)) - 1;
                        const scalar d53 = std::pow(di, scalar(5.0 / 3.0));
                        const scalar tg = std::tgamma(scalar(5.0 / 11.0));
                        const scalar* qzd = pb.gammaQz.data();
                        const scalar* qv = pb.gammaQ5by11.data();
                        const label nq = pb.gammaQz.size();
                        const scalar ddi = di * di;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                const scalar b = scalar(12.0) * cf * sigmaJ /
                                                 (c2 * rhoC[c] * d53 * std::pow(eps[c], scalar(2.0 / 3.0)));
                                const scalar xiMin = c3 * lk[c] / di;
                                const scalar tMin = b / std::pow(xiMin, scalar(11.0 / 3.0));
                                scalar integral = scalar(3.0) / (scalar(11.0) * std::pow(b, scalar(8.0 / 11.0)));
                                integral = integral * (scalar(2.0) * std::pow(b, scalar(3.0 / 11.0)) * tg *
                                                       (popBalTable(qzd, qv, nq, b) - popBalTable(qzd, qv, nq, tMin)));
                                r[c] = r[c] + c1 * (1 - al[c]) / xi * std::cbrt(eps[c] / ddi) * integral;
                            });
                    }
                }
                const scalar delta = pb.delta[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
                // birthByBinaryBreakup(j, i): the daughter j, and the
                // remainder x_i - x_j shared between its groups.
                {
                    scalar* su = pb.Su[static_cast<std::size_t>(j)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            si[c] = ((((xj * r[c]) * delta) * fi[c]) * ai[c]) / xi;
                            su[c] = su[c] + si[c];
                        });
                    if (multiVg) addP(pJ, pI, scalar(1), si, RHO(j), false);
                }
                const scalar vv = xi - xj;
                for (label k = 0; k <= i; ++k) {
                    const scalar G = popBalGamma(k, vv);
                    if (G == 0) continue;
                    const scalar xk = x(k);
                    scalar* su = pb.Su[static_cast<std::size_t>(k)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            si[c] = (((((xk * r[c]) * delta) * G) * fi[c]) * ai[c]) / xi;
                            su[c] = su[c] + si[c];
                        });
                    // v1912 takes the daughter's density here.
                    if (multiVg) addP(P(k), pI, scalar(1), si, RHO(j), false);
                }
                // deathByBinaryBreakup(j, i)
                scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
                parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] + (ai[c] * r[c]) * delta; });
            }
        }
        if (!pb.drift.empty()) {
            parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
            for (const auto& m : pb.drift) {
                if (m.type == 0) {
                    // densityChange: -(ddt(rho) + (grad(rho) & U)) x_i/rho
                    const scalar* dr0 =
                        dRhoV[static_cast<std::size_t>(pb.groups[static_cast<std::size_t>(i)].vg)].data();
                    parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] - dr0[c] * xi / rhoP[c]; });
                } else if (m.type == 1) {
                    // constant: (fvOptions(alpha, rho) & rho)/(N rho)
                    parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] + ms[c] / (nd[c] * rhoP[c]); });
                } else {
                    // phaseChange: per listed pair with the group's phase,
                    // (+-iDmdt)/(rho W) (times x_i/d_i unless number
                    // weighted); + when the phase is the pair's phase1.
                    for (std::size_t k = 0; k < m.pairs.size(); ++k) {
                        const int q = popBalPcPair(m.pairs[k]);
                        if (q < 0) continue;
                        const PcPair& pr = pcPairs_[static_cast<std::size_t>(q)];
                        if (pr.a != pI && pr.b != pI) continue;
                        const scalar sgn = pr.a == pI ? scalar(1) : scalar(-1);
                        const scalar* iD = pr.iDmdt.data();
                        const scalar* W = m.W[k].data();
                        const bool nw = m.flag1;
                        const scalar xd = xi / di;
                        parallel_for(
                            nc, VELA_LAMBDA(label c) {
                                scalar t = (sgn * iD[c]) / (rhoP[c] * W[c]);
                                if (!nw) t = t * xd;
                                r[c] = r[c] + t;
                            });
                    }
                }
            }
            // drift(i)
            const scalar xu = i < N - 1 ? x(i + 1) : 0, xl = i > 0 ? x(i - 1) : 0;
            const bool first = i == 0, last = i == N - 1;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar dr = r[c];
                    if (first)
                        rxa[c] = posS(dr) * xu / xi;
                    else if (last)
                        rxa[c] = negS(dr) * xl / xi;
                    else
                        rxa[c] = posS(dr) * xu / xi + negS(dr) * xl / xi;
                });
            scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar q = rxa[c];
                    sp[c] = sp[c] + (negS(1 - q) + negS(q - q / (1 - q))) * r[c] * ai[c] / ((q - 1) * xi);
                });
            // The neighbours' ratios.
            scalar c1 = 0, c2 = 0, c3 = 0, c4 = 0;
            bool hasPos = false, hasNeg = false;
            if (i == N - 2) {
                hasPos = true;
                c1 = x(i + 1) / x(i);
                c2 = (x(i + 1) - x(i)) / (x(i) - x(i - 1));
            } else if (i < N - 2) {
                hasPos = true;
                c1 = x(i + 2) / x(i + 1);
                c2 = (x(i + 2) - x(i + 1)) / (x(i + 1) - x(i));
            }
            if (i == 1) {
                hasNeg = true;
                c3 = x(i - 1) / x(i);
                c4 = (x(i) - x(i - 1)) / (x(i + 1) - x(i));
            } else if (i > 1) {
                hasNeg = true;
                c3 = x(i - 2) / x(i - 1);
                c4 = (x(i - 1) - x(i - 2)) / (x(i) - x(i - 1));
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar dr = r[c];
                    scalar q = scalar(0) * rxa[c], qd = scalar(0) * rdxa[c];
                    if (hasPos) {
                        q = posS(dr) * c1;
                        qd = posS(dr) * c2;
                    }
                    if (hasNeg) {
                        q = q + negS(dr) * c3;
                        qd = qd + negS(dr) * c4;
                    }
                    rxa[c] = q;
                    rdxa[c] = qd;
                });
            if (i != N - 1) {
                scalar* su = pb.Su[static_cast<std::size_t>(i + 1)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar dr = r[c];
                        si[c] = ((((posS(dr) * dr) * rdxa[c]) * fi[c]) * ai[c]) / xi / (rxa[c] - 1);
                        su[c] = su[c] + si[c];
                    });
                if (multiVg) addP(pI, P(i + 1), scalar(1), si, rhoP, true);
            }
            if (i != 0) {
                scalar* su = pb.Su[static_cast<std::size_t>(i - 1)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar dr = r[c];
                        si[c] = ((((negS(dr) * dr) * rdxa[c]) * fi[c]) * ai[c]) / xi / (rxa[c] - 1);
                        su[c] = su[c] + si[c];
                    });
                if (multiVg) addP(pI, P(i - 1), scalar(1), si, rhoP, true);
            }
        }
        if (!pb.nucleation.empty()) {
            // constant: gamma(i, formFactor d^3) (fvOptions(alpha, rho) & rho)/rho/x_i
            parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
            for (const auto& m : pb.nucleation) {
                if (m.type == 1) {
                    // wallBoiling: on each face of the continuous phase's
                    // boiling walls with dmdt > SMALL, the face cell gains
                    // gamma(i, formFactor dDep^3) dmdt/rho/x_i (faces in
                    // order: one thread).
                    const scalar xl = i == 0 ? xi : x(i - 1);
                    const scalar xu = i == N - 1 ? xi : x(i + 1);
                    const scalar ff = pb.formFactor;
                    const label* own = ctx_->view().m.owner;
                    for (const auto& wp : phases_[static_cast<std::size_t>(pb.cont)].pcWalls) {
                        const PhaseChangeWall& w = *wp;
                        if (!w.boiling || !w.liquid) continue;
                        const label n = static_cast<label>(w.dmdt.size());
                        if (n == 0) continue;
                        const label f0 = ctx_->patches()[w.patch].start;
                        const scalar* md = w.dmdt.data();
                        const scalar* dd = w.dDep.data();
                        parallel_for(
                            1, VELA_LAMBDA(label) {
                                for (label k = 0; k < n; ++k) {
                                    if (!(md[k] > scalar(1e-15))) continue;
                                    const scalar vv = ff * (dd[k] * (dd[k] * dd[k]));
                                    scalar G = 0;
                                    if (vv >= xl && vv <= xu)
                                        G = vv <= xi ? (vv - xl) / (xi - xl) : (xu - vv) / (xu - xi);
                                    const label c = own[f0 + k];
                                    r[c] = r[c] + G * md[k] / rhoP[c] / xi;
                                }
                            });
                    }
                    continue;
                }
                const scalar dd = m.c[0];
                const scalar G = popBalGamma(i, pb.formFactor * (dd * (dd * dd)));
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] + G * ms[c] / rhoP[c] / xi; });
            }
            scalar* su = pb.Su[static_cast<std::size_t>(i)].data();
            parallel_for(nc, VELA_LAMBDA(label c) { su[c] = su[c] + xi * r[c]; });
        }
    }
}

void TwoPhaseEulerSolver::solvePopulationBalance(bool finalIter) {
    if (!popBal_.on) return;
    PopulationBalance& pb = popBal_;
    const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
    if (sd.getOrDefault<bool>("solveOnFinalIterOnly", false) && !finalIter) return;
    const label nCorr = sd.get<label>("nCorr");
    const scalar tolerance = entryValue(sd, "tolerance");
    const label interval = sd.getOrDefault<label>("sourceUpdateInterval", 1);
    const bool renorm = sd.getOrDefault<bool>("renormalize", false);
    (void)sd.getOrDefault<bool>("renormalizeAtRestart", false);
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const label N = static_cast<label>(pb.groups.size());
    const std::size_t nVg = pb.vgs.size();
    const RDt rt = rdt();

    // correct(): each velocity group's multivariate convection scheme of its
    // groups, from the fields as they are now.
    std::vector<fv::DivScheme> ds;
    std::vector<Array<scalar>> weights(nVg);
    for (std::size_t g = 0; g < nVg; ++g) {
        const Phase& ph = phases_[static_cast<std::size_t>(pb.vgs[g].phase)];
        ds.push_back(schemes_.div("div(" + ph.alphaRhoPhi->name() + ",f)"));
        if (nCorr > 0) {
            std::vector<const fv::volScalarField*> fields;
            std::vector<fv::GradScheme> grads;
            for (const PopulationBalance::Group& gr : pb.groups) {
                if (gr.vg != static_cast<int>(g)) continue;
                fields.push_back(gr.f.get());
                grads.push_back(schemes_.grad(ds[g].interp.gradName.empty() ? "grad(" + gr.f->name() + ")"
                                                                            : ds[g].interp.gradName));
            }
            weights[g] = fv::fvm::multivariateWeights(*ph.alphaRhoPhi, fields, ds[g].interp, grads);
        }
    }
    if (nCorr > 0) {
        // correct(): LuoSvendsen's Kolmogorov length pow025(nu^3/epsilon)
        // and constantDrift's number density sum f alpha/x.
        const Phase& pc = phases_[static_cast<std::size_t>(pb.cont)];
        bool luo = false, cdrift = false;
        for (const auto& m : pb.binaryBreakup) luo = luo || m.type == 0;
        for (const auto& m : pb.drift) cdrift = cdrift || m.type == 1;
        if (luo) {
            const fv::volScalarField* e = pc.turbulence ? pc.turbulence->findField("epsilon") : nullptr;
            if (!e)
                io::refuse("binaryBreakupModel", "LuoSvendsen binary breakup needs the " + pc.name +
                                                     " phase's turbulence epsilon (kEpsilon family)");
            const Array<scalar> muC = pc.thermo->mu().internal().clone();
            const scalar* mu = muC.data();
            const scalar* rc = pc.thermo->rhoField()->internal().data();
            const scalar* ep = e->internal().data();
            pb.kolmogorov = Array<scalar>(nc);
            scalar* o = pb.kolmogorov.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar nu = mu[c] / rc[c];
                    o[c] = std::sqrt(std::sqrt(nu * (nu * nu) / ep[c]));
                });
        }
        // phaseChange drift: W_k = sum over the pair's velocity groups'
        // size groups of f max(alpha, SMALL)/(x or d).
        for (auto& m : pb.drift) {
            if (m.type != 2) continue;
            m.W.resize(m.pairs.size());
            for (std::size_t k = 0; k < m.pairs.size(); ++k) {
                zeroedArrayS(m.W[k], nc);
                const int q = popBalPcPair(m.pairs[k]);
                if (q < 0) continue;
                const PcPair& pr = pcPairs_[static_cast<std::size_t>(q)];
                scalar* o = m.W[k].data();
                for (const PopulationBalance::Group& g : pb.groups) {
                    const int ph = pb.vgs[static_cast<std::size_t>(g.vg)].phase;
                    if (ph != pr.a && ph != pr.b) continue;
                    const scalar* al = phases_[static_cast<std::size_t>(ph)].alpha->internal().data();
                    const scalar* fg = g.f->internal().data();
                    const scalar den = m.flag1 ? g.x : g.d;
                    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + fg[c] * maxS(al[c], scalar(1e-15)) / den; });
                }
            }
        }
        if (cdrift) {
            zeroedArrayS(pb.numberDensity, nc);
            scalar* o = pb.numberDensity.data();
            for (const PopulationBalance::Group& g : pb.groups) {
                const scalar* al = phases_[static_cast<std::size_t>(pb.vgs[static_cast<std::size_t>(g.vg)].phase)]
                                       .alpha->internal()
                                       .data();
                const scalar* fg = g.f->internal().data();
                const scalar xg = g.x;
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + fg[c] * al[c] / xg; });
            }
        }
    }
    // ddt(alpha, rho) + div(alphaRhoPhi) of each velocity group's phase (the
    // dmdt part is subtracted per iteration).
    std::vector<fv::volScalarField> divARP;
    for (std::size_t g = 0; g < nVg; ++g)
        divARP.push_back(fv::fvc::div(*phases_[static_cast<std::size_t>(pb.vgs[g].phase)].alphaRhoPhi));
    scalar maxInitialResidual = 1;
    for (label iCorr = 1; iCorr <= nCorr && maxInitialResidual > tolerance; ++iCorr) {
        log_ << "populationBalance " << pb.name << ": Iteration " << iCorr << "\n";
        const bool update = pb.sourceUpdateCounter % interval == 0;
        ++pb.sourceUpdateCounter;
        if (update) popBalSources();
        // dmdt(): each velocity group's sum rho (Su_i - SuSp_i f_i).
        for (std::size_t g = 0; g < nVg; ++g) {
            const scalar* rho =
                phases_[static_cast<std::size_t>(pb.vgs[g].phase)].thermo->rhoField()->internal().data();
            scalar* dm = pb.vgs[g].dmdt.data();
            parallel_for(nc, VELA_LAMBDA(label c) { dm[c] = 0; });
            for (label i = 0; i < N; ++i) {
                if (pb.groups[static_cast<std::size_t>(i)].vg != static_cast<int>(g)) continue;
                const scalar* su = pb.Su[static_cast<std::size_t>(i)].data();
                const scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
                const scalar* f = pb.groups[static_cast<std::size_t>(i)].f->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { dm[c] = dm[c] + rho[c] * (su[c] - sp[c] * f[c]); });
            }
        }
        maxInitialResidual = 0;
        for (label i = 0; i < N; ++i) {
            PopulationBalance::Group& g = pb.groups[static_cast<std::size_t>(i)];
            const std::size_t gv = static_cast<std::size_t>(g.vg);
            Phase& ph = phases_[static_cast<std::size_t>(pb.vgs[gv].phase)];
            const scalar* dap = divARP[gv].internal().data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* a0 = ph.alpha0.data();
            const scalar* rho = ph.thermo->rhoField()->internal().data();
            const scalar* rho0 = ph.rho0.data();
            const scalar rA = ph.residualAlpha;
            const scalar* dm = pb.vgs[gv].dmdt.data();
            fv::volScalarField& f = *g.f;
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaRhoPhi, f, weights[gv], ds[gv].bounded);
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* fc = f.internal().data();
            const scalar* f0 = g.f0.data();
            const scalar* su = pb.Su[static_cast<std::size_t>(i)].data();
            const scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    // fvm::ddt(alpha, rho, f) + div
                    D[c] = rt[c] * a[c] * rho[c] * V + D[c];
                    S[c] = rt[c] * a0[c] * rho0[c] * f0[c] * V + S[c];
                    // - fvm::Sp(ddt(alpha, rho) + div(alphaRhoPhi) - dmdt, f)
                    const scalar X = (rt[c] * (a[c] * rho[c] - a0[c] * rho0[c]) + dap[c]) - dm[c];
                    D[c] = D[c] - V * X;
                    // == Su rho - SuSp(SuSp rho, f) + fvc::ddt(rA rho, f) - fvm::ddt(rA rho, f)
                    const scalar y = sp[c] * rho[c];
                    const scalar ar = rA * rho[c];
                    scalar dC = -(V * (y > 0 ? y : scalar(0)));
                    scalar sC = (V * (y < 0 ? y : scalar(0))) * fc[c];
                    sC = sC - V * (su[c] * rho[c]);
                    sC = sC - V * (rt[c] * (ar * fc[c] - ar * f0[c]));
                    dC = dC - rt[c] * ar * V;
                    sC = sC - rt[c] * ar * f0[c] * V;
                    D[c] = D[c] - dC;
                    S[c] = S[c] - sC;
                });
            const std::string n = f.name();
            const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
            if (relax > 0) M.relax(static_cast<scalar>(relax));
            const auto perf = M.solve(linearSolver(finalIter ? n + "Final" : n));
            logSolve(perf);
            for (const auto& p : perf) maxInitialResidual = std::max(maxInitialResidual, p.initialResidual);
        }
    }
    if (nCorr > 0) {
        // velocityGroup::postSolve(): the Sauter diameter, then (renormalize)
        // f *= pos(f), f /= fSum, per velocity group.
        for (std::size_t gv = 0; gv < nVg; ++gv) {
            popBalSauterDiameter(static_cast<int>(gv));
            if (!renorm) continue;
            fv::volScalarField fs = calculated(ctx, "fSum");
            {
                const SW o = wr(fs);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
            }
            for (const PopulationBalance::Group& g : pb.groups) {
                if (g.vg != static_cast<int>(gv)) continue;
                const SP x = rd(*g.f);
                const SW o = wr(fs);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + x(k, b); });
            }
            for (PopulationBalance::Group& g : pb.groups) {
                if (g.vg != static_cast<int>(gv)) continue;
                fv::volScalarField& f = *g.f;
                Array<scalar> keep = f.boundary().clone();
                const SW o = wr(f);
                const SP s = rd(fs);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = (o(k, b) * posS(o(k, b))) / s(k, b); });
                for (label p = 0; p < f.nPatches(); ++p) {
                    const fv::PatchField<scalar>& pf = f.patchField(p);
                    if (!pf.fixesValue()) continue;
                    const label s0 = pf.boundaryStart(), sz = pf.size();
                    scalar* fb = f.boundary().data();
                    const scalar* kb = keep.data();
                    parallel_for(sz, VELA_LAMBDA(label k) { fb[s0 + k] = kb[s0 + k]; });
                }
            }
        }
    }
    if (nVg > 1) {
        // calcAlphas(), calcDsm(), calcVelocity(): sum max(alpha,
        // residualAlpha); 1/sum(max(alpha, ra)/(d alphas)); sum max(alpha,
        // ra) U/alphas (cells and boundary faces).
        {
            const SW o = wr(*pb.alphas);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
        }
        for (const PopulationBalance::VelocityGroup& vg : pb.vgs) {
            const Phase& ph = phases_[static_cast<std::size_t>(vg.phase)];
            const SP a = rd(*ph.alpha);
            const SW o = wr(*pb.alphas);
            const scalar ra = ph.residualAlpha;
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + maxS(a(k, b), ra); });
        }
        fv::volScalarField inv = calculated(ctx, "invDsm");
        {
            const SW o = wr(inv);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
        }
        for (const PopulationBalance::VelocityGroup& vg : pb.vgs) {
            const Phase& ph = phases_[static_cast<std::size_t>(vg.phase)];
            const SP a = rd(*ph.alpha);
            const SP d = rd(*ph.dIate);
            const SP s = rd(*pb.alphas);
            const SW o = wr(inv);
            const scalar ra = ph.residualAlpha;
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + maxS(a(k, b), ra) / (d(k, b) * s(k, b)); });
        }
        {
            const SP s = rd(inv);
            const SW o = wr(*pb.dsm);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = scalar(1.0) / s(k, b); });
        }
        Vec3* ui = pb.U->internal().data();
        Vec3* ub = pb.U->boundary().data();
        const label nb = ctx.nBoundaryFaces();
        parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = Vec3{}; });
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label f) { ub[f] = Vec3{}; });
        for (const PopulationBalance::VelocityGroup& vg : pb.vgs) {
            const Phase& ph = phases_[static_cast<std::size_t>(vg.phase)];
            const scalar ra = ph.residualAlpha;
            const scalar* a = ph.alpha->internal().data();
            const scalar* abd = ph.alpha->boundary().data();
            const Vec3* U = ph.U->internal().data();
            const Vec3* Ub = ph.U->boundary().data();
            const scalar* s = pb.alphas->internal().data();
            const scalar* sb = pb.alphas->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = ui[c] + maxS(a[c], ra) * U[c] / s[c]; });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label f) { ub[f] = ub[f] + maxS(abd[f], ra) * Ub[f] / sb[f]; });
        }
        pb.alphas->updateGhosts();
        pb.dsm->updateGhosts();
        pb.U->updateGhosts();
    }
    profileMark("populationBalance");
}

bool TwoPhaseEulerSolver::popBalPhaseDmdt(int i, Array<scalar>& dmdt) const {
    // PopulationBalancePhaseSystem::dmdts(): + pDmdt into each pair's first
    // phase, - into its second.
    if (!popBal_.on || popBal_.vgs.size() < 2) return false;
    const label nc = ctx_->nCells();
    zeroedArrayS(dmdt, nc);
    bool any = false;
    scalar* o = dmdt.data();
    for (const PopulationBalance::MassPair& m : popBal_.pDmdt) {
        if ((m.a != i && m.b != i) || m.m.empty()) continue;
        any = true;
        const scalar* x = m.m.data();
        if (m.a == i)
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + x[c]; });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + (-x[c]); });
    }
    return any;
}

bool TwoPhaseEulerSolver::popBalHasVm(int i) const {
    if (!multiphaseSystem_) return vmPresent_[static_cast<std::size_t>(i)];
    for (const MPair& pr : mpairs_) {
        if ((pr.a == i && pr.b == popBal_.cont)) return pr.vm[0];
        if ((pr.b == i && pr.a == popBal_.cont)) return pr.vm[1];
    }
    return false;
}

scalar TwoPhaseEulerSolver::popBalCvm(int i) const {
    if (!multiphaseSystem_) return Cvm_[static_cast<std::size_t>(i)];
    for (const MPair& pr : mpairs_) {
        if ((pr.a == i && pr.b == popBal_.cont)) return pr.Cvm[0];
        if ((pr.b == i && pr.a == popBal_.cont)) return pr.Cvm[1];
    }
    return 0;
}

bool TwoPhaseEulerSolver::popBalVmLamb(int i) const {
    if (!multiphaseSystem_) return vmLamb_[static_cast<std::size_t>(i)];
    for (const MPair& pr : mpairs_) {
        if ((pr.a == i && pr.b == popBal_.cont)) return pr.vmLamb[0];
        if ((pr.b == i && pr.a == popBal_.cont)) return pr.vmLamb[1];
    }
    return false;
}

scalar TwoPhaseEulerSolver::popBalSigma(int i) const {
    if (!multiphaseSystem_) return sigma_;
    for (const MPair& pr : mpairs_)
        if ((pr.a == i && pr.b == popBal_.cont) || (pr.b == i && pr.a == popBal_.cont)) return pr.sigma;
    throw std::runtime_error("population balance: no surface tension model for " +
                             phases_[static_cast<std::size_t>(i)].name + " and " +
                             phases_[static_cast<std::size_t>(popBal_.cont)].name);
}

}  // namespace vela::solvers

namespace vela::solvers {

int TwoPhaseEulerSolver::popBalPcPair(const std::pair<std::string, std::string>& names) const {
    // The phase-change pair of two phases (either order), -1 if none.
    for (std::size_t q = 0; q < pcPairs_.size(); ++q) {
        const std::string& a = phases_[static_cast<std::size_t>(pcPairs_[q].a)].name;
        const std::string& b = phases_[static_cast<std::size_t>(pcPairs_[q].b)].name;
        if ((a == names.first && b == names.second) || (a == names.second && b == names.first))
            return static_cast<int>(q);
    }
    return -1;
}

bool TwoPhaseEulerSolver::populationBalanceView(const std::string& name,
                                                functionObjects::PopulationBalanceView& out) const {
    if (pb13_.on && pb13_.name == name) {
        // OpenFOAM 13: a = 6/dSph x and d = dSph (spherical), a = kappa x and
        // d = dColl (fractal); the class boundaries are not used.
        const PopBal13& q = pb13_;
        out = {};
        out.of13 = true;
        const std::size_t nc = static_cast<std::size_t>(ctx_->nCells());
        for (std::size_t i = 0; i < q.x.size(); ++i) {
            functionObjects::PopulationBalanceView::SizeGroup s;
            s.f = q.f[i].get();
            s.alpha = phases_[static_cast<std::size_t>(q.gph[i])].alpha.get();
            s.x = q.x[i];
            s.d = q.dSph[i];
            if (q.fractal) {
                const std::vector<scalar> k = q.kappa[i]->internal().toHost();
                s.a.resize(nc);
                for (std::size_t c = 0; c < nc; ++c) s.a[c] = k[c] * q.x[i];
                s.dCell = q.dColl[i].toHost();
            } else {
                s.a.assign(nc, 6 / q.dSph[i] * q.x[i]);
                s.dCell.assign(nc, q.dSph[i]);
            }
            out.groups.push_back(std::move(s));
        }
        return true;
    }
    const PopulationBalance& pb = popBal_;
    if (!pb.on || pb.name != name || pb.groups.empty()) return false;
    out = {};
    for (const PopulationBalance::Group& g : pb.groups) {
        functionObjects::PopulationBalanceView::SizeGroup s;
        s.f = g.f.get();
        const int ph = pb.vgs[static_cast<std::size_t>(g.vg)].phase;
        s.alpha = phases_[static_cast<std::size_t>(ph)].alpha.get();
        s.x = g.x;
        s.d = g.d;
        s.formFactor = pb.formFactor;
        out.groups.push_back(s);
    }
    // populationBalanceModel::add: v_0 = x_0, v_i = (x_i-1 + x_i)/2, v_N = x_N-1.
    const std::size_t N = pb.groups.size();
    out.v.push_back(pb.groups[0].x);
    for (std::size_t i = 1; i < N; ++i) out.v.push_back(scalar(0.5) * (pb.groups[i - 1].x + pb.groups[i].x));
    out.v.push_back(pb.groups[N - 1].x);
    return true;
}

}  // namespace vela::solvers
