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

}  // namespace

void TwoPhaseEulerSolver::initPopulationBalance() {
    PopulationBalance& pb = popBal_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const std::string suffix = "." + ph.name + "." + pb.name;
    // f.<phase>.<balance> (MUST_READ): the size groups take its patch types,
    // constructed without its entries (inletOutlet on the mixture flux phi),
    // every value the group's own; a start-time file of a group wins.
    log_ << "Reading field f" << suffix << "\n\n";
    pb.fData = case_.readField("f" + suffix, startTimeName_);
    pb.fField = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pb.fData));
    for (PopulationBalance::Group& g : pb.groups) {
        const std::string n = g.name + suffix;
        if (case_.hasField(n, startTimeName_)) {
            g.data = case_.readField(n, startTimeName_);
        } else {
            g.data = pb.fData;
            g.data.name = n;
            g.data.internalUniform = true;
            g.data.internal = {static_cast<double>(g.value)};
            for (io::PatchFieldData& pt : g.data.patches) {
                const std::string& t = pt.type;
                if (t != "fixedValue" && t != "zeroGradient" && t != "inletOutlet" && t != "calculated" &&
                    t != "empty" && t != "symmetry" && t != "symmetryPlane" && t != "wedge" && t != "cyclic" &&
                    t != "processor")
                    io::refuse("sizeGroup", pb.fData.name + ": patch " + pt.name + ": boundary condition " + t +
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
    // The size groups of the start time must add to one.
    {
        Array<scalar> sumA, volA(nc);
        zeroedArrayS(sumA, nc);
        {
            scalar* sa = sumA.data();
            scalar* va = volA.data();
            const fv::FvView fvw = ctx.view();
            parallel_for(nc, VELA_LAMBDA(label c) { va[c] = fvw.m.V[c]; });
            for (const PopulationBalance::Group& g : pb.groups) {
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
        const io::Dictionary& sd = io::solverDict(case_.fvSolution(), pb.name);
        const bool renorm =
            sd.getOrDefault<bool>("renormalizeAtRestart", false) || sd.getOrDefault<bool>("renormalize", false);
        if (!renorm && (std::abs(1 - s / sv) >= 1e-5 || std::abs(1 - mx) >= 1e-5 || std::abs(1 - mn) >= 1e-5))
            throw std::runtime_error("Initial values of the sizeGroups belonging to velocityGroup " + ph.name +
                                     " must add to unity (set renormalize or renormalizeAtRestart in the " + pb.name +
                                     " solver dictionary)");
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
            const SP x = rd(*pb.groups[static_cast<std::size_t>(i)].f);
            const SW o = wr(fs);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + x(k, b); });
        }
        for (label i = 0; i < n; ++i) {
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
    // The sourceUpdateInterval counter starts at the time index times nCorr.
    {
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), pb.name);
        const label nCorr = d.get<label>("nCorr");
        const label interval = d.getOrDefault<label>("sourceUpdateInterval", 1);
        pb.sourceUpdateCounter = (static_cast<label>(time_->timeIndex()) * nCorr) % interval;
    }
    // uniformBinary daughter sizes nik[k][i], i <= k.
    {
        const std::size_t N = pb.groups.size();
        pb.nik.assign(N, {});
        for (std::size_t k = 0; k < N; ++k)
            for (std::size_t i = 0; i <= k; ++i) {
                const scalar xi = pb.groups[i].x, xk = pb.groups[k].x;
                scalar v;
                if (i == 0)
                    v = (pb.groups[i + 1].x - xi) / xk;
                else if (i == k)
                    v = (xi - pb.groups[i - 1].x) / xk;
                else
                    v = (pb.groups[i + 1].x - xi) / xk + (xi - pb.groups[i - 1].x) / xk;
                pb.nik[k].push_back(v);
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
    zeroedArrayS(pb.dmdt, nc);
    ph.dIate = std::make_unique<fv::volScalarField>(calculated(ctx, "d." + ph.name));
    popBalSauterDiameter();
}

void TwoPhaseEulerSolver::popBalSauterDiameter() {
    // d = 1/sum(f_i/d_i), cells and boundary faces.
    PopulationBalance& pb = popBal_;
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField& d = *phases_[static_cast<std::size_t>(pb.phase)].dIate;
    fv::volScalarField inv = calculated(ctx, "invDsm");
    {
        const SW o = wr(inv);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    }
    for (const PopulationBalance::Group& g : pb.groups) {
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
    // every smaller-or-equal group j (while x_i + x_j fits), breakup and
    // drift; each birth is shared between the two groups around the new
    // size (gamma).
    PopulationBalance& pb = popBal_;
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const label N = static_cast<label>(pb.groups.size());
    const Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const Phase& pc = phases_[static_cast<std::size_t>(pb.cont)];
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
    const auto gamma = [&](label i, scalar vv) -> scalar {
        const scalar xi = x(i);
        const scalar lower = i == 0 ? xi : x(i - 1);
        const scalar upper = i == N - 1 ? xi : x(i + 1);
        if (vv < lower || vv > upper) return 0;
        if (vv <= xi) return (vv - lower) / (xi - lower);
        return (upper - vv) / (upper - xi);
    };
    const scalar* a = ph.alpha->internal().data();
    Array<scalar> rate(nc), sui(nc);
    scalar* r = rate.data();
    scalar* si = sui.data();

    // Coalescence inputs: the continuous phase's epsilon, mu and rho.
    const scalar* eps = nullptr;
    Array<scalar> muC;
    if (!pb.coalescence.empty()) {
        const fv::volScalarField* e = pc.turbulence ? pc.turbulence->findField("epsilon") : nullptr;
        if (!e)
            io::refuse("coalescenceModel", "CoulaloglouTavlarides coalescence needs the " + pc.name +
                                               " phase's turbulence epsilon (kEpsilon family)");
        eps = e->internal().data();
        muC = pc.thermo->mu().internal().clone();
    }
    const scalar* mu = muC.empty() ? nullptr : muC.data();
    const scalar* rhoC = pc.thermo->rhoField()->internal().data();
    const scalar sigma = sigma_;

    // Drift inputs: ddt(rho) + (grad(rho) & U) of the phase.
    Array<scalar> dRho;
    if (pb.nDrift > 0) {
        const fv::volScalarField& rho = *ph.thermo->rhoField();
        const auto gr = fv::fvc::grad(rho, schemes_.grad("grad(" + rho.name() + ")"));
        dRho = Array<scalar>(nc);
        scalar* o = dRho.data();
        const Vec3* g = gr.internal().data();
        const Vec3* U = ph.U->internal().data();
        const scalar* rr = rho.internal().data();
        const scalar* r0 = ph.rho0.data();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (rr[c] - r0[c]) + dot(g[c], U[c]); });
    }
    const scalar* rhoP = ph.thermo->rhoField()->internal().data();
    Array<scalar> rx(nc), rdx(nc);
    scalar* rxa = rx.data();
    scalar* rdxa = rdx.data();

    for (label i = 0; i < N; ++i) {
        const scalar* fi = pb.groups[static_cast<std::size_t>(i)].f->internal().data();
        const scalar xi = x(i);
        if (!pb.coalescence.empty()) {
            for (label j = 0; j <= i; ++j) {
                const scalar xj = x(j);
                if (xi + xj > x(N - 1)) break;
                const scalar* fj = pb.groups[static_cast<std::size_t>(j)].f->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
                for (const auto& m : pb.coalescence) {
                    const scalar C1 = m[0], C2 = m[1];
                    const scalar k1 = C1 * (std::pow(xi, scalar(2.0 / 3.0)) + std::pow(xj, scalar(2.0 / 3.0))) *
                                      std::sqrt(std::pow(xi, scalar(2.0 / 9.0)) + std::pow(xj, scalar(2.0 / 9.0)));
                    const scalar ci = std::cbrt(xi), cj = std::cbrt(xj);
                    const scalar q = ci * cj / (ci + cj);
                    const scalar q4 = (q * q) * (q * q);
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            const scalar oa = scalar(1) + a[c];
                            const scalar oa3 = oa * (oa * oa);
                            const scalar ex = ((((-C2) * mu[c]) * rhoC[c]) * eps[c]) / (sigma * sigma) / oa3 * q4;
                            r[c] = r[c] + k1 * std::cbrt(eps[c]) / oa * std::exp(ex);
                        });
                }
                // birthByCoalescence(i, j)
                const scalar vv = xi + xj;
                for (label k = i; k < N; ++k) {
                    const scalar G = gamma(k, vv);
                    if (G == 0) continue;
                    const scalar c0 = i == j ? scalar(0.5) * x(k) : x(k);
                    scalar* su = pb.Su[static_cast<std::size_t>(k)].data();
                    parallel_for(
                        nc, VELA_LAMBDA(label c) {
                            si[c] = (((((((c0 * r[c]) * G) * fi[c]) * a[c]) / xi) * fj[c]) * a[c]) / xj;
                            su[c] = su[c] + si[c];
                        });
                }
                // deathByCoalescence(i, j)
                scalar* spi = pb.SuSp[static_cast<std::size_t>(i)].data();
                scalar* spj = pb.SuSp[static_cast<std::size_t>(j)].data();
                const bool same = i == j;
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        spi[c] = spi[c] + (((r[c] * a[c]) * fj[c]) * a[c]) / xj;
                        if (!same) spj[c] = spj[c] + (((r[c] * a[c]) * fi[c]) * a[c]) / xi;
                    });
            }
        }
        for (const auto& m : pb.breakup) {
            const scalar br = m[0] * std::exp(m[1] * xi);
            // birthByBreakup(i): daughters in every group up to i.
            for (label k = 0; k <= i; ++k) {
                const scalar nik = pb.nik[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                const scalar c0 = (x(k) * br) * nik;
                scalar* su = pb.Su[static_cast<std::size_t>(k)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        si[c] = ((c0 * fi[c]) * a[c]) / xi;
                        su[c] = su[c] + si[c];
                    });
            }
            // deathByBreakup(i)
            scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
            parallel_for(nc, VELA_LAMBDA(label c) { sp[c] = sp[c] + br * a[c]; });
        }
        if (pb.nDrift > 0) {
            // driftRate = -sum (ddt(rho) + (grad(rho) & U)) x_i/rho
            const scalar* dr0 = dRho.data();
            parallel_for(nc, VELA_LAMBDA(label c) { r[c] = 0; });
            for (int m = 0; m < pb.nDrift; ++m)
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = r[c] - dr0[c] * xi / rhoP[c]; });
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
                    sp[c] = sp[c] + (negS(1 - q) + negS(q - q / (1 - q))) * r[c] * a[c] / ((q - 1) * xi);
                });
            // The neighbours' ratios.
            scalar c1 = 0, c2 = 0, c3 = 0, c4 = 0;  // pos: rx, rdx; neg: rx, rdx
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
                        su[c] = su[c] + ((((posS(dr) * dr) * rdxa[c]) * fi[c]) * a[c]) / xi / (rxa[c] - 1);
                    });
            }
            if (i != 0) {
                scalar* su = pb.Su[static_cast<std::size_t>(i - 1)].data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar dr = r[c];
                        su[c] = su[c] + ((((negS(dr) * dr) * rdxa[c]) * fi[c]) * a[c]) / xi / (rxa[c] - 1);
                    });
            }
        }
    }
    (void)v;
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
    Phase& ph = phases_[static_cast<std::size_t>(pb.phase)];
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // correct(): the multivariate convection scheme of all the groups, from
    // the fields as they are now.
    const std::string divName = "div(" + ph.alphaRhoPhi->name() + ",f)";
    const fv::DivScheme ds = schemes_.div(divName);
    Array<scalar> weights;
    if (nCorr > 0) {
        std::vector<const fv::volScalarField*> fields;
        std::vector<fv::GradScheme> grads;
        for (const PopulationBalance::Group& g : pb.groups) {
            fields.push_back(g.f.get());
            grads.push_back(
                schemes_.grad(ds.interp.gradName.empty() ? "grad(" + g.f->name() + ")" : ds.interp.gradName));
        }
        weights = fv::fvm::multivariateWeights(*ph.alphaRhoPhi, fields, ds.interp, grads);
    }
    // ddt(alpha, rho) + div(alphaRhoPhi) of the phase (the dmdt part is
    // subtracted per iteration).
    const auto divARP = fv::fvc::div(*ph.alphaRhoPhi);
    const scalar* dap = divARP.internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* rho = ph.thermo->rhoField()->internal().data();
    const scalar* rho0 = ph.rho0.data();
    const scalar rA = ph.residualAlpha;
    scalar maxInitialResidual = 1;
    for (label iCorr = 1; iCorr <= nCorr && maxInitialResidual > tolerance; ++iCorr) {
        log_ << "populationBalance " << pb.name << ": Iteration " << iCorr << "\n";
        const bool update = pb.sourceUpdateCounter % interval == 0;
        ++pb.sourceUpdateCounter;
        if (update) popBalSources();
        // dmdt(): the velocity group's sum rho (Su_i - SuSp_i f_i).
        {
            scalar* dm = pb.dmdt.data();
            parallel_for(nc, VELA_LAMBDA(label c) { dm[c] = 0; });
            for (label i = 0; i < N; ++i) {
                const scalar* su = pb.Su[static_cast<std::size_t>(i)].data();
                const scalar* sp = pb.SuSp[static_cast<std::size_t>(i)].data();
                const scalar* f = pb.groups[static_cast<std::size_t>(i)].f->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { dm[c] = dm[c] + rho[c] * (su[c] - sp[c] * f[c]); });
            }
        }
        maxInitialResidual = 0;
        const scalar* dm = pb.dmdt.data();
        for (label i = 0; i < N; ++i) {
            PopulationBalance::Group& g = pb.groups[static_cast<std::size_t>(i)];
            fv::volScalarField& f = *g.f;
            fv::fvScalarMatrix M = fv::fvm::div(*ph.alphaRhoPhi, f, weights, ds.bounded);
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
                    D[c] = rDt * a[c] * rho[c] * V + D[c];
                    S[c] = rDt * a0[c] * rho0[c] * f0[c] * V + S[c];
                    // - fvm::Sp(ddt(alpha, rho) + div(alphaRhoPhi) - dmdt, f)
                    const scalar X = (rDt * (a[c] * rho[c] - a0[c] * rho0[c]) + dap[c]) - dm[c];
                    D[c] = D[c] - V * X;
                    // == Su rho - SuSp(SuSp rho, f) + fvc::ddt(rA rho, f) - fvm::ddt(rA rho, f)
                    const scalar y = sp[c] * rho[c];
                    const scalar ar = rA * rho[c];
                    scalar dC = -(V * (y > 0 ? y : scalar(0)));
                    scalar sC = (V * (y < 0 ? y : scalar(0))) * fc[c];
                    sC = sC - V * (su[c] * rho[c]);
                    sC = sC - V * (rDt * (ar * fc[c] - ar * f0[c]));
                    dC = dC - rDt * ar * V;
                    sC = sC - rDt * ar * f0[c] * V;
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
        // f *= pos(f), f /= fSum.
        popBalSauterDiameter();
        if (renorm) {
            fv::volScalarField fs = calculated(ctx, "fSum");
            {
                const SW o = wr(fs);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
            }
            for (const PopulationBalance::Group& g : pb.groups) {
                const SP x = rd(*g.f);
                const SW o = wr(fs);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = o(k, b) + x(k, b); });
            }
            for (PopulationBalance::Group& g : pb.groups) {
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
    profileMark("populationBalance");
}

}  // namespace vela::solvers
