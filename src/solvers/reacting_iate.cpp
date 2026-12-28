// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingTwoPhaseEulerFoam's IATE diameter model: the interfacial area
// concentration kappai of a dispersed phase is transported with the
// dilatation of the phase (including its continuity error) and the
// run-time selected sources, in list order:
//   wakeEntrainmentCoalescence  -SuSp(12 phi Cwe cbrt(CD) alpha kappai Ur)
//   randomCoalescence           -Sp(R) where alpha < alphaMax
//   turbulentBreakUp            Su(2 Cti Ut sqrt(1 - WeCr/We) exp(-WeCr/We))
//                               where We > WeCr
//   phaseChange                 -SuSp((1/3) iDmdt/(alphaAv rho))
//   wallBoiling                 Rdk - Sp(R) in the wall cells of the other
//                               phase's boiling walls (R = dmdt/(alphaAv
//                               rho), Rdk = 6 R/dDeparture)
// with phi = 1/(36 pi), Ut = sqrt(2 k_other) and Ur, CD, We from the drift
// velocity estimate. Unlike twoPhaseEulerFoam's copy of the model, the
// random coalescence and turbulent break-up sources act here.
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

constexpr scalar kSmallIate = scalar(1e-15);  // OpenFOAM SMALL

// The diagonal and source of the accumulated source matrix R, built with
// the arithmetic of OpenFOAM's fvMatrix operators (one matrix per term,
// then added).
VELA_HD inline void iateAddSuSp(scalar V, scalar x, scalar psi, scalar sign, scalar& rd, scalar& rs) {
    // sign * fvm::SuSp(x, psi)
    const scalar d = V * (x > 0 ? x : scalar(0));
    const scalar s = -((V * (x < 0 ? x : scalar(0))) * psi);
    rd += sign * d;
    rs += sign * s;
}

}  // namespace

void TwoPhaseEulerSolver::correctIATEReacting(int i, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    fv::volScalarField& k = *ph.kappai;

    // The sources' inputs.
    bool needUr = false, needK = false, needPc = false;
    for (const auto& e : ph.iateSrc) {
        const int t = static_cast<int>(e[0]);
        needUr = needUr || t == 1 || t == 3;
        needK = needK || t == 2 || t == 3;
        needPc = needPc || t == 4;
    }
    if (needPc && (!thermalPhaseChange_ || ph.iatePairName != pcp().name))
        io::refuse("IATEsource",
                   ph.name + ": the IATE phaseChange source needs the thermal phase change of pair " + ph.iatePairName);
    Array<scalar> zero;
    zeroedArrayS(zero, nc);
    const scalar* kOther = zero.data();
    if (needK && po.turbulence) {
        if (const fv::volScalarField* kf = po.turbulence->findField("k")) kOther = kf->internal().data();
    }
    fv::volScalarField nuc = calculated(ctx, "nu");
    if (needUr) phaseNu(1 - i, nuc);
    const scalar* nu = nuc.internal().data();
    const scalar* pcd = needPc ? pcp().iDmdt.data() : zero.data();

    const auto divAP = fv::fvc::div(*ph.alphaPhi);
    const scalar* dap = divAP.internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* ab = ph.alpha->boundary().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* a0b = ph.alpha0B.data();
    const scalar* ce = ph.contErr.data();
    const scalar* rho = ph.thermo->rhoField()->internal().data();
    const scalar* rhoc = po.thermo->rhoField()->internal().data();
    const scalar* d = ph.dIate->internal().data();
    const scalar* kap = k.internal().data();
    const RDt rt = rdt();
    const scalar resA = ph.iateResidualAlpha;
    const scalar magG = magV(g_), sigma = sigma_;
    const scalar phiC = scalar(1.0 / (36 * 3.14159265358979323846));

    // alphaAv = max(0.5 average(alpha + alpha0), residualAlpha)
    Array<scalar> alphaAv(nc);
    scalar* aav = alphaAv.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0, m = 0;
            for (label f2 = v.m.cellFaceOffsets[c]; f2 < v.m.cellFaceOffsets[c + 1]; ++f2) {
                const label f = v.m.cellFaces[f2];
                scalar val;
                if (f < v.m.nInternalFaces) {
                    const label o = v.m.owner[f], n = v.m.neighbour[f];
                    const scalar w = v.m.weights[f];
                    val = w * ((a[o] + a0[o]) - (a[n] + a0[n])) + (a[n] + a0[n]);
                } else {
                    const label b = f - v.m.nInternalFaces;
                    if (v.boundaryActive[b] == 0) continue;
                    val = ab[b] + a0b[b];
                }
                s += v.m.magSf[f] * val;
                m += v.m.magSf[f];
            }
            aav[c] = maxS(scalar(0.5) * (s / m), resA);
        });

    // The accumulated source matrix R: the dilatation, then the sources.
    Array<scalar> Rd(nc), Rs(nc);
    scalar* rdA = Rd.data();
    scalar* rsA = Rs.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar x = (scalar(1.0 / 3.0) / aav[c]) * ((rt[c] * (a[c] - a0[c]) + dap[c]) - ce[c] / rho[c]);
            scalar rd = 0, rs = 0;
            iateAddSuSp(v.m.V[c], x, kap[c], scalar(-1), rd, rs);
            rdA[c] = rd;
            rsA[c] = rs;
        });
    for (const auto& e : ph.iateSrc) {
        const int t = static_cast<int>(e[0]);
        const scalar c1 = e[1], c2 = e[2], c3 = e[3];
        if (t == 1 || t == 3) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar x = sigma * magG * (rhoc[c] - rho[c]) / (rhoc[c] * rhoc[c]);
                    const scalar Ur = std::sqrt(scalar(2.0)) * std::sqrt(std::sqrt(x)) *
                                      powS(maxS(scalar(1) - a[c], scalar(0)), scalar(1.75));
                    if (t == 1) {
                        const scalar Re = maxS(Ur * d[c] / nu[c], scalar(1.0e-3));
                        const scalar Eo = magG * (d[c] * d[c]) * (rhoc[c] - rho[c]) / sigma;
                        const scalar CD =
                            maxS(minS((scalar(16) / Re) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))),
                                      scalar(48) / Re),
                                 scalar(8) * Eo / (scalar(3) * (Eo + scalar(4))));
                        const scalar y = scalar(12) * phiC * c1 * std::cbrt(CD) * (a[c] * kap[c]) * Ur;
                        iateAddSuSp(v.m.V[c], y, kap[c], scalar(-1), rdA[c], rsA[c]);
                    } else {
                        const scalar We = rhoc[c] * (Ur * Ur) * d[c] / sigma;
                        scalar R = 0;
                        if (We > c2) {
                            const scalar Ut = std::sqrt(scalar(2) * kOther[c]);
                            R = scalar(2) * c1 * Ut * std::sqrt(scalar(1) - c2 / We) * std::exp(-c2 / We);
                        }
                        rsA[c] += -(v.m.V[c] * R);  // fvm::Su
                    }
                });
        } else if (t == 2) {
            const scalar cbrtAM = std::cbrt(c3);
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar R = 0;
                    if (a[c] < c3 - kSmallIate) {
                        const scalar Ut = std::sqrt(scalar(2) * kOther[c]);
                        const scalar cm = cbrtAM - std::cbrt(a[c]);
                        R = scalar(12) * phiC * kap[c] * a[c] * c1 * Ut *
                            (scalar(1) - std::exp(-c2 * std::cbrt(a[c] * c3) / cm)) / (cbrtAM * cm);
                    }
                    rdA[c] += -(v.m.V[c] * R);  // -fvm::Sp
                });
        } else if (t == 4) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar y = scalar(1.0 / 3.0) * pcd[c] / (aav[c] * rho[c]);
                    iateAddSuSp(v.m.V[c], y, kap[c], scalar(-1), rdA[c], rsA[c]);
                });
        } else if (t == 5) {
            // R and Rdk are assigned per wall face of the other phase's
            // boiling walls (the last face of a cell wins).
            Array<scalar> Rw, Rk;
            zeroedArrayS(Rw, nc);
            zeroedArrayS(Rk, nc);
            scalar* rw = Rw.data();
            scalar* rk = Rk.data();
            for (const auto& w : po.pcWalls) {
                if (!w->boiling) continue;
                const label n = w->dmdt.size(), s0 = ctx.patches()[w->patch].start;
                const scalar* dm = w->dmdt.data();
                const scalar* dd = w->dDep.empty() ? dm : w->dDep.data();
                parallel_for(
                    1, VELA_LAMBDA(label) {
                        for (label f = 0; f < n; ++f) {
                            if (!(dm[f] > kSmallIate)) continue;
                            const label c = v.m.owner[s0 + f];
                            rw[c] = dm[f] / (aav[c] * rho[c]);
                            rk[c] = rw[c] * (scalar(6.0) / dd[f]);
                        }
                    });
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    rdA[c] += -(v.m.V[c] * rw[c]);
                    rsA[c] += -(v.m.V[c] * rk[c]);
                });
        }
    }

    // ddt(kappai) + div(phi, kappai) - Sp(div(phi), kappai) == R
    const std::string n = k.name();
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    fv::fvScalarMatrix M = fv::fvm::ddt(k, static_cast<scalar>(time_->deltaT()), schemes_.ddt("ddt(" + n + ")"),
                                        static_cast<scalar>(time_->deltaT0()));
    M += fv::fvm::div(*ph.phi, k, schemes_.div("div(" + ph.phi->name() + "," + n + ")"), gs);
    {
        const auto dp = fv::fvc::div(*ph.phi);
        Array<scalar> sp = dp.internal().clone();
        scalar* s = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { s[c] = -s[c]; });
        M.addSp(sp);
    }
    {
        scalar* md = M.ldu().diag().data();
        scalar* ms = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                md[c] -= rdA[c];
                ms[c] -= rsA[c];
            });
    }
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
    if (relax > 0) M.relax(static_cast<scalar>(relax));
    logSolve(M.solve(linearSolver(finalIter ? n + "Final" : n)));
    iateDsm(i, *ph.dIate);
}

void TwoPhaseEulerSolver::correctIATEOf13(int i, bool finalIter) {
    // OpenFOAM 13 IATE::correct(): R = -SuSp((1/3)/alphaAv ((ddt(alpha) +
    // div(alphaPhi)) - (ddt(alpha, rho) + div(alphaRhoPhi))/rho), kappai)
    // + the sources:
    //   wakeEntrainmentCoalescence  -SuSp(12 phi Cwe cbrt(CD) alpha kappai Ur)
    //   randomCoalescence           -Sp(R) where kappai > 0 and alpha < alphaMax - small
    //   turbulentBreakUp            Su((Cti/18) Ut kappai^2 sqrt(1 - WeCr/We) exp(-WeCr/We))
    //                               where We = rho_c Ut^2 d/sigma > WeCr
    // with Ut = sqrt(2 k_c) (0 for a laminar continuous phase).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const Phase& po = phases_[static_cast<std::size_t>(1 - i)];
    fv::volScalarField& k = *ph.kappai;
    bool needK = false;
    for (const auto& e : ph.iateSrc) {
        const int t = static_cast<int>(e[0]);
        if (t != 1 && t != 2 && t != 3)
            io::refuse("IATEsource", ph.name +
                                         ": OpenFOAM 13 IATE sources other than wakeEntrainmentCoalescence, "
                                         "randomCoalescence and turbulentBreakUp are not implemented");
        needK = needK || t == 2 || t == 3;
    }
    Array<scalar> zero;
    zeroedArrayS(zero, nc);
    const scalar* kOther = zero.data();
    if (needK && po.turbulence)
        if (const fv::volScalarField* kf = po.turbulence->findField("k")) kOther = kf->internal().data();
    fv::volScalarField nuc = calculated(ctx, "nu");
    phaseNu(1 - i, nuc);
    const scalar* nu = nuc.internal().data();
    const auto divAP = fv::fvc::div(*ph.alphaPhi);
    const auto divARP = fv::fvc::div(*ph.alphaRhoPhi);
    const scalar* dap = divAP.internal().data();
    const scalar* darp = divARP.internal().data();
    const scalar* a = ph.alpha->internal().data();
    const scalar* ab = ph.alpha->boundary().data();
    const scalar* a0 = ph.alpha0.data();
    const scalar* a0b = ph.alpha0B.data();
    const scalar* rho = ph.thermo->rhoField()->internal().data();
    const scalar* rho0 = ph.rho0.data();
    const scalar* rhoc = po.thermo->rhoField()->internal().data();
    const scalar* d = ph.dIate->internal().data();
    const scalar* kap = k.internal().data();
    const RDt rt = rdt();
    const scalar resA = ph.iateResidualAlpha;
    scalar sigma = sigma_;
    for (const MPair& pr : mpairs_)
        if ((pr.a == i && pr.b == 1 - i) || (pr.b == i && pr.a == 1 - i)) sigma = pr.sigma;
    const scalar magG = magV(g_);
    const scalar phiC = scalar(1.0 / (36 * 3.14159265358979323846));
    const scalar small = std::numeric_limits<scalar>::epsilon();

    Array<scalar> alphaAv(nc);
    scalar* aav = alphaAv.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar s = 0, m = 0;
            for (label f2 = v.m.cellFaceOffsets[c]; f2 < v.m.cellFaceOffsets[c + 1]; ++f2) {
                const label f = v.m.cellFaces[f2];
                scalar val;
                if (f < v.m.nInternalFaces) {
                    const label o = v.m.owner[f], n = v.m.neighbour[f];
                    const scalar w = v.m.weights[f];
                    val = w * ((a[o] + a0[o]) - (a[n] + a0[n])) + (a[n] + a0[n]);
                } else {
                    const label b = f - v.m.nInternalFaces;
                    if (v.boundaryActive[b] == 0) continue;
                    val = ab[b] + a0b[b];
                }
                s += v.m.magSf[f] * val;
                m += v.m.magSf[f];
            }
            aav[c] = maxS(scalar(0.5) * (s / m), resA);
        });

    Array<scalar> Rd(nc), Rs(nc);
    scalar* rdA = Rd.data();
    scalar* rsA = Rs.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar r = rt[c];
            const scalar x =
                (scalar(1.0 / 3.0) / aav[c]) *
                ((r * (a[c] - a0[c]) + dap[c]) - (r * (a[c] * rho[c] - a0[c] * rho0[c]) + darp[c]) / rho[c]);
            scalar rd = 0, rs = 0;
            iateAddSuSp(v.m.V[c], x, kap[c], scalar(-1), rd, rs);
            rdA[c] = rd;
            rsA[c] = rs;
        });
    for (const auto& e : ph.iateSrc) {
        const int t = static_cast<int>(e[0]);
        const scalar c1 = e[1], c2 = e[2], c3 = e[3];
        if (t == 1) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar x = sigma * magG * (rhoc[c] - rho[c]) / (rhoc[c] * rhoc[c]);
                    const scalar Ur = std::sqrt(scalar(2.0)) * powS(x, scalar(0.25)) *
                                      powS(maxS(scalar(1) - a[c], scalar(0)), scalar(1.75));
                    const scalar Re = maxS(Ur * d[c] / nu[c], scalar(1e-3));
                    const scalar Eo = magG * (d[c] * d[c]) * (rhoc[c] - rho[c]) / sigma;
                    const scalar CD = maxS(
                        minS((scalar(16) / Re) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))), scalar(48) / Re),
                        scalar(8) * Eo / (scalar(3) * (Eo + scalar(4))));
                    const scalar y = scalar(12) * phiC * c1 * std::cbrt(CD) * (a[c] * kap[c]) * Ur;
                    iateAddSuSp(v.m.V[c], y, kap[c], scalar(-1), rdA[c], rsA[c]);
                });
        } else if (t == 2) {
            const scalar cbrtAM = std::cbrt(c3);
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar R = 0;
                    if (kap[c] > 0 && a[c] < c3 - small) {
                        const scalar Ut = std::sqrt(scalar(2) * kOther[c]);
                        const scalar cm = cbrtAM - std::cbrt(a[c]);
                        R = scalar(12) * phiC * kap[c] * a[c] * c1 * Ut *
                            (scalar(1) - std::exp(-c2 * std::cbrt(a[c] * c3) / cm)) / (cbrtAM * cm);
                    }
                    rdA[c] += -(v.m.V[c] * R);
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar Ut = std::sqrt(scalar(2) * kOther[c]);
                    const scalar We = rhoc[c] * (Ut * Ut) * d[c] / sigma;
                    scalar R = 0;
                    if (We > c2)
                        R = (c1 / scalar(18)) * Ut * (kap[c] * kap[c]) * std::sqrt(scalar(1) - c2 / We) *
                            std::exp(-c2 / We);
                    rsA[c] += -(v.m.V[c] * R);  // fvm::Su
                });
        }
    }
    const std::string n = k.name();
    // linearUpwind takes its gradient by the name it gives (linearUpwind
    // limited -> gradSchemes limited), else grad(kappai).
    const fv::DivScheme ds = schemes_.div("div(" + ph.phi->name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
    fv::fvScalarMatrix M = fv::fvm::ddt(k, static_cast<scalar>(time_->deltaT()), schemes_.ddt("ddt(" + n + ")"),
                                        static_cast<scalar>(time_->deltaT0()));
    M += fv::fvm::div(*ph.phi, k, ds, gs);
    {
        const auto dp = fv::fvc::div(*ph.phi);
        Array<scalar> sp = dp.internal().clone();
        scalar* s = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { s[c] = -s[c]; });
        M.addSp(sp);
    }
    {
        scalar* md = M.ldu().diag().data();
        scalar* ms = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                md[c] -= rdA[c];
                ms[c] -= rsA[c];
            });
    }
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
    if (relax > 0) M.relax(static_cast<scalar>(relax));
    logSolve(M.solve(linearSolver(finalIter ? n + "Final" : n)));
    iateDsm(i, *ph.dIate);
}

}  // namespace vela::solvers
