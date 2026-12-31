// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// reactingEulerFoam's phase-change wall functions for alphat:
// compressible::alphatPhaseChangeJayatillekeWallFunction (the Jayatilleke
// thermal wall law for the convective turbulent diffusivity) and
// compressible::alphatWallBoilingWallFunction (the RPI wall boiling model:
// Lavieville partitioning, LemmertChawla nucleation sites,
// TolubinskiKostanchuk or KocamustafaogullariIshii departure diameter, Cole
// departure frequency). The
// liquid's patches carry an evaporation rate dmdt and latent heat flux
// mDotL per face, which the thermal phase change system adds to the pair's
// mass transfer as wDmdt and to the liquid's energy as wMDotL.
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

constexpr scalar kVSmallWb = scalar(1e-300);  // OpenFOAM VSMALL
constexpr scalar kVGreatWb = scalar(1e300);   // OpenFOAM VGREAT
constexpr scalar kPiWb = scalar(3.14159265358979323846);
// OpenFOAM v1912's Stefan-Boltzmann constant (from its etc/controlDict k, h, c).
constexpr scalar kSigmaSB = scalar(5.670408558060824e-08);

struct JayCoeffs {
    scalar Prt, kappa, E, Cmu25;
};

// alphatPhaseChangeJayatillekeWallFunction::Psmooth.
VELA_HD inline scalar jayPsmooth(scalar Prat) {
    return scalar(9.24) * (std::pow(Prat, scalar(0.75)) - 1) * (1 + scalar(0.28) * std::exp(scalar(-0.007) * Prat));
}

// yPlusTherm: Newton from 11, at most 10 iterations, stopping once a step
// is below 0.01 or would go below VSMALL (the last accepted iterate).
VELA_HD inline scalar jayYPlusTherm(const JayCoeffs& c, scalar P, scalar Prat) {
    scalar ypt = 11.0;
    for (int it = 0; it < 10; ++it) {
        const scalar f = ypt - (std::log(c.E * ypt) / c.kappa + P) / Prat;
        const scalar df = 1 - 1.0 / (ypt * c.kappa * Prat);
        const scalar yptNew = ypt - f / df;
        if (yptNew < kVSmallWb || absS(yptNew - ypt) < scalar(0.01)) break;
        ypt = yptNew;
    }
    return ypt;
}

// calcAlphat(prev): the convective alphat of one face.
VELA_HD inline scalar jayAlphat(const JayCoeffs& c, scalar prev, scalar alphaw, scalar heSn, scalar rhow, scalar kw,
                                scalar y, scalar muw, scalar magUp, scalar magUw) {
    const scalar qDot = (prev + alphaw) * heSn;
    const scalar uTau = c.Cmu25 * sqrtS(kw);
    const scalar yPlus = uTau * y / (muw / rhow);
    const scalar Pr = muw / alphaw;
    const scalar Prat = Pr / c.Prt;
    const scalar P = jayPsmooth(Prat);
    const scalar ypt = jayYPlusTherm(c, P, Prat);
    scalar alphaEff;
    if (yPlus < ypt) {
        const scalar A = qDot * rhow * uTau * y;
        const scalar B = qDot * Pr * yPlus;
        const scalar C = Pr * 0.5 * rhow * uTau * (magUp * magUp);
        alphaEff = A / (B + C + kVSmallWb);
    } else {
        const scalar A = qDot * rhow * uTau * y;
        const scalar B = qDot * c.Prt * (1.0 / c.kappa * std::log(c.E * yPlus) + P);
        const scalar magUc = uTau / c.kappa * std::log(c.E * ypt) - magUw;
        const scalar C = 0.5 * rhow * uTau * (c.Prt * (magUp * magUp) + (Pr - c.Prt) * (magUc * magUc));
        alphaEff = A / (B + C + kVSmallWb);
    }
    return maxS(scalar(0.0), alphaEff - alphaw);
}

struct Partition {
    int type;
    scalar alphaCrit, a1, a0;
};

// partitioningModel::fLiquid.
VELA_HD inline scalar fLiquid(const Partition& m, scalar a) {
    switch (m.type) {
        case 0: {  // Lavieville
            const scalar x = a - m.alphaCrit;
            const scalar p0 = x >= 0 ? scalar(1) : scalar(0);
            const scalar n = x < 0 ? scalar(1) : scalar(0);
            return p0 * (1 - 0.5 * std::exp(-20 * x)) + n * (0.5 * std::pow(a / m.alphaCrit, 20 * m.alphaCrit));
        }
        case 1:  // phaseFraction
            return a;
        case 2:  // linear
            return maxS(scalar(0), minS(scalar(1) - (m.a1 - a) / (m.a1 - m.a0), scalar(1)));
        default: {  // cosine
            const scalar p0 = m.a1 - a >= 0 ? scalar(1) : scalar(0);
            const scalar n0 = m.a0 - a < 0 ? scalar(1) : scalar(0);
            const scalar n1 = m.a1 - a < 0 ? scalar(1) : scalar(0);
            return p0 * (n0 * (0.5 * (1 - std::cos(kPiWb * (a - m.a0) / (m.a1 - m.a0))))) + n1;
        }
    }
}

std::string scalarListText(const std::vector<scalar>& v) {
    char buf[64];
    bool same = true;
    for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
    if (v.empty() || same) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : static_cast<double>(v[0]));
        return buf;
    }
    std::string t = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(v[k]));
        t += buf;
    }
    return t + ")";
}

void fillPatch(Array<scalar>& dst, const io::Dictionary& d, const std::string& key, label n, scalar deflt) {
    std::vector<scalar> v(static_cast<std::size_t>(n), deflt);
    if (d.found(key)) {
        const std::vector<scalar> r = fv::readPatchValues<scalar>(d, key, n);
        if (r.size() == 1)
            v.assign(static_cast<std::size_t>(n), r[0]);
        else
            v = r;
    }
    dst.assign(v);
}

}  // namespace

void TwoPhaseEulerSolver::readPhaseChangeWall(int i, label patch, const io::Dictionary& d, bool boiling) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const fv::FvContext& ctx = *ctx_;
    const Patch& pt = ctx.patches()[patch];
    const std::string where = "alphat." + ph.name + " patch " + pt.name;
    if (!isWallPatchType(pt.type))
        throw std::runtime_error(where + ": the phase-change alphat wall functions need a wall patch");
    if (!ph.turbulence->findField("k"))
        io::refuse("bc", where + ": the phase-change alphat wall functions need a k-epsilon type phase model");
    auto w = std::make_unique<PhaseChangeWall>();
    w->patch = patch;
    w->boiling = boiling;
    w->Prt = static_cast<scalar>(d.getOrDefault<double>("Prt", 0.85));
    w->Cmu = static_cast<scalar>(d.getOrDefault<double>("Cmu", 0.09));
    w->kappa = static_cast<scalar>(d.getOrDefault<double>("kappa", 0.41));
    w->E = static_cast<scalar>(d.getOrDefault<double>("E", 9.8));
    const label n = pt.size;
    // alphatPhaseChangeWallFunction reads dmdt, and (a v1912 bug) mDotL
    // into dmdt as well; mDotL starts at zero.
    fillPatch(w->dmdt, d, d.found("mDotL") ? "mDotL" : "dmdt", n, 0);
    fillPatch(w->mDotL, d, "\x01none", n, 0);
    if (boiling) {
        if (!thermalPhaseChange_ || interfaceComposition_)
            io::refuse("bc", where +
                                 ": alphatWallBoilingWallFunction needs a thermal phase change system "
                                 "(thermalPhaseChangeTwoPhaseSystem) in Vela");
        const std::string other = d.get<std::string>("otherPhase");
        w->other = -1;
        for (int j = 0; j < nPhases(); ++j)
            if (phases_[static_cast<std::size_t>(j)].name == other) w->other = j;
        if (w->other < 0 || w->other == i)
            throw std::runtime_error(where + ": otherPhase '" + other +
                                     "' should name the other phase of the boiling pair");
        const std::string type = d.get<std::string>("phaseType");
        if (type != "liquid" && type != "vapor")
            throw std::runtime_error(where + ": phaseType '" + type + "' is not liquid or vapor");
        w->liquid = type == "liquid";
        w->relax = fv::Function1<scalar>::New("relax", d);
        const io::Dictionary& pd = d.subDict("partitioningModel");
        const std::string pm = pd.get<std::string>("type");
        if (pm == "Lavieville") {
            w->partitioning = 0;
            w->alphaCrit = static_cast<scalar>(pd.get<double>("alphaCrit"));
        } else if (pm == "phaseFraction") {
            w->partitioning = 1;
        } else if (pm == "linear" || pm == "cosine") {
            w->partitioning = pm == "linear" ? 2 : 3;
            w->alphaLiquid1 = static_cast<scalar>(pd.get<double>("alphaLiquid1"));
            w->alphaLiquid0 = static_cast<scalar>(pd.get<double>("alphaLiquid0"));
        } else {
            io::refuse("bc", where + ": partitioningModel " + pm +
                                 " (Lavieville, phaseFraction, linear and cosine are implemented)");
        }
        if (w->liquid) {
            const auto model = [&](const char* key, const char* name) -> const io::Dictionary& {
                const io::Dictionary& md = d.subDict(key);
                const std::string t = md.get<std::string>("type");
                if (t != name) io::refuse("bc", where + ": " + key + " " + t + " (" + name + " is implemented)");
                return md;
            };
            w->Cn = static_cast<scalar>(model("nucleationSiteModel", "LemmertChawla").getOrDefault<double>("Cn", 1));
            const io::Dictionary& dd = d.subDict("departureDiamModel");
            const std::string dt = dd.get<std::string>("type");
            if (dt == "TolubinskiKostanchuk") {
                w->dRef = static_cast<scalar>(dd.getOrDefault<double>("dRef", 6e-4));
                w->dMax = static_cast<scalar>(dd.getOrDefault<double>("dMax", 0.0014));
                w->dMin = static_cast<scalar>(dd.getOrDefault<double>("dMin", 1e-6));
            } else if (dt == "KocamustafaogullariIshii") {
                w->departureKI = true;
                w->kiPhi = static_cast<scalar>(dd.get<double>("phi"));
                // phaseSystem::sigma(liquid, vapour): the pair's constant
                // surface tension (zero without one, which v1912 divides by).
                if (multiphaseSystem_) {
                    for (const MPair& pr : mpairs_)
                        if ((pr.a == i && pr.b == w->other) || (pr.b == i && pr.a == w->other)) w->kiSigma = pr.sigma;
                } else {
                    w->kiSigma = sigma_;
                }
                if (!(w->kiSigma > 0))
                    io::refuse("bc", where +
                                         ": departureDiamModel KocamustafaogullariIshii needs a surfaceTension "
                                         "model for the liquid-vapour pair");
            } else {
                io::refuse("bc", where + ": departureDiamModel " + dt +
                                     " (TolubinskiKostanchuk and KocamustafaogullariIshii are implemented)");
            }
            model("departureFreqModel", "Cole");
            // The transition and film boiling models: v1912 uses them only
            // when all six are given.
            int nFilm = 0;
            const auto filmModel = [&](const char* key, const char* name) -> const io::Dictionary* {
                if (!d.found(key)) return nullptr;
                ++nFilm;
                return &model(key, name);
            };
            if (const io::Dictionary* m = filmModel("LeidenfrostModel", "Spiegler"))
                w->Tcrit = static_cast<scalar>(m->getOrDefault<double>("Tcrit", 374));
            if (const io::Dictionary* m = filmModel("CHFModel", "Zuber"))
                w->chfCn = static_cast<scalar>(m->getOrDefault<double>("Cn", 0.131));
            if (const io::Dictionary* m = filmModel("CHFSubCoolModel", "HuaXu"))
                w->Kburn = static_cast<scalar>(m->getOrDefault<double>("Kburn", 1.5));
            if (const io::Dictionary* m = filmModel("MHFModel", "Jeschar"))
                w->Kmhf = static_cast<scalar>(m->getOrDefault<double>("Kmhf", io::esiSince(2112) ? 0.16 : 1));
            if (const io::Dictionary* m = filmModel("TDNBModel", "Schroeder"))
                w->kg = static_cast<scalar>(m->getOrDefault<double>("kg", 1.666));
            if (const io::Dictionary* m = filmModel("filmBoilingModel", "Bromley")) {
                w->filmCn = static_cast<scalar>(m->getOrDefault<double>("Cn", 0.62));
                w->emissivity = static_cast<scalar>(m->getOrDefault<double>("emissivity", 1));
                w->filmL = static_cast<scalar>(m->get<double>("L"));
            }
            w->film = nFilm == 6;
            if (nFilm > 0 && !w->film)
                io::notices().ignored(d, "LeidenfrostModel",
                                      where +
                                          ": the transition and film boiling regimes need all six models "
                                          "(LeidenfrostModel, CHFModel, CHFSubCoolModel, MHFModel, TDNBModel, "
                                          "filmBoilingModel); as in OpenFOAM they are not used");
            w->wp = static_cast<scalar>(d.getOrDefault<double>("wp", 1));
            d.findEntry("K");  // read by v1912 and never used
            fillPatch(w->dDep, d, "dDep", n, scalar(1e-5));
            fillPatch(w->qq, d, "qQuenching", n, 0);
        } else {
            // The vapour side keeps the constructor's dmdt = 0, dDep = 1e-5
            // and qQuenching = 0 (written, never read).
            fillPatch(w->dmdt, d, "\x01none", n, 0);
            fillPatch(w->dDep, d, "\x01none", n, scalar(1e-5));
            fillPatch(w->qq, d, "\x01none", n, 0);
        }
        fillPatch(w->alphatConv, d, "alphatConv", n, 0);
        // AbyV = |Sf|/V of the face's cell.
        const fv::FvView v = ctx.view();
        w->AbyV = Array<scalar>(n);
        scalar* o = w->AbyV.data();
        const label s0 = pt.start;
        parallel_for(n, VELA_LAMBDA(label k) { o[k] = v.m.magSf[s0 + k] / v.m.V[v.m.owner[s0 + k]]; });
        if (w->liquid) wallPhaseChange_ = true;
    }
    if (wallY_.empty()) wallY_.assign(models::nearWallDistance(*polyMesh_, ctx.mesh().hostGeometry().cellCentres));
    ph.pcWalls.push_back(std::move(w));
}

void TwoPhaseEulerSolver::phaseChangeWallAlphat(int i, PhaseChangeWall& w) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const thermo::FluidThermo& th = *ph.thermo;
    const fv::PatchField<scalar>& apf = ph.alphat->patchField(w.patch);
    const label n = apf.size(), b0 = apf.boundaryStart(), s0 = apf.start();
    if (n == 0) {
        // Decomposed runs: the liquid's alphahe below is a field (a halo
        // exchange that every process takes part in).
        if (w.boiling && w.liquid) (void)th.alphahe();
        return;
    }
    const JayCoeffs jc{w.Prt, w.kappa, w.E, sqrtS(sqrtS(w.Cmu))};
    // he snGrad on the patch (the patch's own for fixed-gradient energy).
    const fv::volScalarField& he = th.he();
    const fv::PatchField<scalar>& hpf = he.patchField(w.patch);
    Array<scalar> heSn(n);
    {
        scalar* o = heSn.data();
        const scalar* hb = he.boundary().data();
        const scalar* hc = he.internal().data();
        if (hpf.snGradFromValue()) {
            parallel_for(
                n, VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    o[k] = v.m.deltaCoeffs[f] * (hb[b0 + k] - hc[v.m.owner[f]]);
                });
        } else {
            Array<scalar> full(ctx.nBoundaryFaces());
            hpf.snGrad(hc, full.data());
            const scalar* x = full.data();
            parallel_for(n, VELA_LAMBDA(label k) { o[k] = x[b0 + k]; });
        }
    }
    const fv::volScalarField& alphaTh = th.alpha();
    const scalar* aw = alphaTh.boundary().data();
    const scalar* hs = heSn.data();
    const scalar* rb = th.rhoField()->boundary().data();
    const scalar* kb = ph.turbulence->findField("k")->boundary().data();
    const scalar* yb = wallY_.data();
    const scalar* mub = th.mu().boundary().data();
    const Vec3* uc = ph.U->internal().data();
    const Vec3* ub = ph.U->boundary().data();
    scalar* ab = ph.alphat->boundary().data();
    if (!w.boiling) {
        parallel_for(
            n, VELA_LAMBDA(label k) {
                const label b = b0 + k, f = s0 + k;
                ab[b] = jayAlphat(jc, ab[b], aw[b], hs[k], rb[b], kb[b], yb[b], mub[b], magV(uc[v.m.owner[f]] - ub[b]),
                                  magV(ub[b]));
            });
        return;
    }
    const scalar relax = static_cast<scalar>(w.relax->value(time_->value()));
    const Partition part{w.partitioning, w.alphaCrit, w.alphaLiquid1, w.alphaLiquid0};
    // OpenFOAM v2112's rewrite of the wall function (see the liquid below).
    const bool v24 = io::esiSince(2112);
    if (!w.liquid) {
        // Vapour: alphat = (1 - fLiquid(1 - alpha_v)) calcAlphat(alphat)/max(alpha_v, 1e-8);
        // since v2112: (1 - fLiquid(1 - av)) (calcAlphat + alpha)/max(av, 1e-8)
        // with av = max(alpha_v, 1e-16).
        const scalar* av = ph.alpha->boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label k) {
                const label b = b0 + k, f = s0 + k;
                const scalar avw = v24 ? maxS(av[b], scalar(1e-16)) : av[b];
                const scalar fl = fLiquid(part, 1 - avw);
                const scalar at = jayAlphat(jc, ab[b], aw[b], hs[k], rb[b], kb[b], yb[b], mub[b],
                                            magV(uc[v.m.owner[f]] - ub[b]), magV(ub[b]));
                ab[b] = (1 - fl) * (v24 ? at + aw[b] : at) / maxS(avw, scalar(1e-8));
            });
        return;
    }
    // Liquid: the RPI heat flux partitioning. OpenFOAM v2112 and later
    // differ from v1912 in: the latent heat L from the liquid's enthalpy at Tsat (not
    // the cell's); the liquid temperature Tl = the cell's (their
    // liquidTatYplus has no effect: its y+ = 250 estimate is a shadowed
    // local); the quenching flux restarting from zero each update; the
    // CHF, MHF and film models taking both densities (and the vapour Cp)
    // from the equations of state at (p_wall, Tsat); and Jeschar's MHF
    // without its 0.09 factor (default Kmhf 0.16).
    const Phase& pv = phases_[static_cast<std::size_t>(w.other)];
    const thermo::FluidThermo& tv = *pv.thermo;
    const thermo::FluidThermo::MixtureView ml = th.mixtureView();
    const thermo::FluidThermo::MixtureView mvv = tv.mixtureView();
    const bool eL = th.properties().energy == thermo::ThermoProperties::sensibleInternalEnergy;
    const bool eV = tv.properties().energy == thermo::ThermoProperties::sensibleInternalEnergy;
    const fv::volScalarField alphaHe = th.alphahe();
    const scalar* ahe = alphaHe.boundary().data();
    const scalar* pb = pStatic_->boundary().data();
    const scalar* pc = pStatic_->internal().data();
    const scalar* Tb = th.T().boundary().data();
    const scalar* Tc = th.T().internal().data();
    const scalar* hb = he.internal().data();
    const scalar* rc = th.rhoField()->internal().data();
    const scalar* rvb = tv.rhoField()->boundary().data();
    const scalar* alb = ph.alpha->boundary().data();
    // Tsat on the faces and at the face cells.
    Array<scalar> Tsw(n), pCell(n), Tsc(n);
    {
        scalar* o = pCell.data();
        parallel_for(n, VELA_LAMBDA(label k) { o[k] = pc[v.m.owner[s0 + k]]; });
    }
    saturationTemperature(pb + b0, n, Tsw.data());
    saturationTemperature(pCell.data(), n, Tsc.data());
    const scalar* tsw = Tsw.data();
    const scalar* tsc = Tsc.data();
    scalar* dm = w.dmdt.data();
    scalar* mL = w.mDotL.data();
    scalar* ac = w.alphatConv.data();
    scalar* dd = w.dDep.data();
    scalar* qq = w.qq.data();
    const scalar* abv = w.AbyV.data();
    const scalar Cn = w.Cn, dRef = w.dRef, dMax = w.dMax, dMin = w.dMin, Prt = w.Prt;
    const bool ki = w.departureKI;
    const scalar kiPhi = w.kiPhi, kiSigma = w.kiSigma;
    const scalar magG = magV(g_);
    // Transition and film boiling.
    const bool film = w.film;
    const scalar TLeidenfrost = 27 * w.Tcrit / 32, chfCn = w.chfCn, Kburn = w.Kburn, Kmhf = w.Kmhf, kg = w.kg,
                 filmCn = w.filmCn, emissivity = w.emissivity, filmL = w.filmL, wp = w.wp;
    const scalar sigmaPair = sigma_;
    const scalar Rgas = static_cast<scalar>(thermo::kAvogadro * thermo::kBoltzmann);  // J/(mol K)
    const scalar* atl = th.alpha().boundary().data();
    const scalar* atv = tv.alpha().boundary().data();
    const scalar* muv = tv.mu().boundary().data();
    const scalar* Tvb = tv.T().boundary().data();
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k, f = s0 + k, c = v.m.owner[f];
            const scalar uTau = jc.Cmu25 * sqrtS(kb[b]);
            const scalar yPlus = uTau * yb[b] / (mub[b] / rb[b]);
            const scalar Pr = mub[b] / ahe[b];
            const scalar Prat = Pr / Prt;
            const scalar P = jayPsmooth(Prat);
            const scalar Tw = Tb[b], Tcc = Tc[c];
            const scalar hlc = v24 ? ml.face(b).HE(pb[b], tsc[k]) : hb[c];
            const scalar hw = eL ? hlc + pb[b] / rc[c] : hlc;
            const scalar hv = mvv.face(b).HE(pb[b], tsc[k]);
            const scalar L = eV ? hv + pb[b] / rvb[b] - hw : hv - hw;
            const scalar liq = alb[b];
            const scalar fl = fLiquid(part, liq);
            const scalar TplusY250 = Prt * (std::log(jc.E * 250) / jc.kappa + P);
            const scalar Tplus = Prt * (std::log(jc.E * yPlus) / jc.kappa + P);
            const scalar Tl = v24 ? Tcc : maxS(Tcc - 40, Tw - (TplusY250 / Tplus) * (Tw - Tcc));
            const scalar Tsat = tsw[k];
            const scalar N = Cn * 9.922e5 * std::pow(maxS((Tw - Tsat) / 10, scalar(0)), scalar(1.805));
            const scalar rhoL = rb[b], rhoV = rvb[b];
            // KocamustafaogullariIshii: 0.0012 ((rhoL - rhoV)/rhoV)^0.9 0.0208
            // phi sqrt(sigma/(|g| (rhoL - rhoV))).
            const scalar dDep = ki ? scalar(0.0012) * powS((rhoL - rhoV) / rhoV, scalar(0.9)) * scalar(0.0208) * kiPhi *
                                         sqrtS(kiSigma / (magG * (rhoL - rhoV)))
                                   : maxS(minS(dRef * std::exp(-(Tsat - Tl) / 45), dMax), dMin);
            dd[k] = dDep;
            const scalar fDep = sqrtS(4 * magG * maxS(rhoL - rhoV, scalar(0.1)) / (3 * dDep * rhoL));
            const scalar conv =
                jayAlphat(jc, ac[k], aw[b], hs[k], rb[b], kb[b], yb[b], mub[b], magV(uc[c] - ub[b]), magV(ub[b]));
            ac[k] = conv;
            // The transition and film boiling quantities (v1912 GREAT
            // temperatures without the models).
            scalar Qtb = 0, tDNB = scalar(1e15), TLeid = scalar(1e15), htcFilm = 0;
            if (film) {
                const scalar Cpw = ml.face(b).Cp(pb[b], Tw);
                // The CHF/MHF/film densities: the walls' (v1912), the
                // equations of state at (p_wall, Tsat) (v2412).
                const scalar rhoLs = v24 ? ml.face(b).rho(pb[b], Tsat) : rhoL;
                const scalar rhoVs = v24 ? mvv.face(b).rho(pb[b], Tsat) : rhoV;
                const scalar CHF =
                    chfCn * rhoVs * L *
                    std::pow(sigmaPair * magG * (maxS(rhoLs - rhoVs, scalar(0)) / (rhoVs * rhoVs)), scalar(0.25));
                const scalar Pe = std::pow(sigmaPair, scalar(0.75)) /
                                  (atl[b] * std::pow(magG * (rhoLs - rhoVs), scalar(0.25)) * sqrtS(rhoVs));
                const scalar JaSub = rhoLs * Cpw * maxS(Tsat - Tl, scalar(0)) / (rhoVs * L);
                const scalar CHFSubCool = Kburn * (1 + 0.345 * JaSub / std::pow(Pe, scalar(0.25)));
                const scalar CHFtotal = CHF * CHFSubCool;
                const scalar W = scalar(1e-3) * ml.face(b).W;
                tDNB = Tsat / (1 - std::log(2 * kg + 1) * (Rgas * Tsat) / (W * L));
                const scalar MHF = Kmhf * (v24 ? scalar(1) : scalar(0.09)) * rhoVs * L *
                                   (std::pow(sigmaPair / (magG * (rhoLs - rhoVs)), scalar(0.25)) *
                                    sqrtS(magG * (rhoLs - rhoVs) / (rhoLs + rhoVs + (v24 ? kVSmallWb : scalar(0)))));
                TLeid = TLeidenfrost;
                // Bromley: the vapour's conductivity Cp alpha, viscosity and
                // heat capacity on the face, and radiation.
                const scalar CpVw = mvv.face(b).Cp(pb[b], Tvb[b]);
                const scalar kappaV = CpVw * atv[b];
                const scalar CpV = v24 ? mvv.face(b).Cp(pb[b], Tsat) : CpVw;
                const scalar dT = Tw - Tsat;
                const scalar Tw2 = Tw * Tw, Ts2 = Tsat * Tsat;
                const scalar htcRad = emissivity * kSigmaSB * (Tw2 * Tw2 - Ts2 * Ts2) / maxS(dT, scalar(1e-4));
                htcFilm = filmCn * std::pow(kappaV * (kappaV * kappaV) * rhoVs * (rhoLs - rhoVs) * magG *
                                                (L + 0.4 * CpV * maxS(dT, scalar(0))) /
                                                (filmL * muv[b] * maxS(dT, scalar(1e-4))),
                                            scalar(0.25)) +
                          0.75 * htcRad;
                const scalar phi = minS(maxS(wp * (Tw - tDNB) / (TLeid - tDNB), scalar(0)), scalar(1));
                Qtb = CHFtotal * (1 - phi) + phi * MHF;
            }
            if (Tw > Tsat && !(Tw < tDNB)) {
                if (Tw > tDNB && Tw < TLeid) {
                    // Transition boiling: no convection, no quenching.
                    ac[k] = 0.0;
                    dm[k] = fl * (relax * Qtb * abv[k] / L + (1 - relax) * dm[k]);
                    mL[k] = dm[k] * L;
                    qq[k] = 0.0;
                    ab[b] = maxS((mL[k] / abv[k] / maxS(hs[k], scalar(1e-16))) / maxS(liq, scalar(1e-8)), scalar(1e-8));
                } else if (Tw > TLeid) {
                    // Film boiling: the coupled wall adds the liquid's alpha
                    // back and weights by its fraction.
                    ac[k] = 0.0;
                    dm[k] = fl * (relax * htcFilm * maxS(Tw - Tsat, scalar(0)) * abv[k] / L + (1 - relax) * dm[k]);
                    mL[k] = dm[k] * L;
                    qq[k] = 0.0;
                    const scalar alphaFilm = mL[k] / abv[k] / maxS(hs[k], scalar(1e-16));
                    ab[b] = alphaFilm / maxS(liq, scalar(1e-8)) - ahe[b];
                }
                // Tw equal to tDNB or TLeid: v1912 leaves the face as it was.
            } else if (Tw > Tsat) {
                const scalar Cpw = ml.face(b).Cp(pb[b], Tw);
                const scalar Ja = rb[b] * Cpw * (Tsat - Tl) / (rhoV * L);
                const scalar Al = fl * 4.8 * std::exp(minS(-Ja / 80, std::log(kVGreatWb)));
                const scalar a2 = kPiWb * (dDep * dDep) * N * Al / 4;
                const scalar A2 = minS(a2, scalar(1));
                const scalar A1 = maxS(1 - A2, scalar(1e-4));
                const scalar A2E = minS(a2, scalar(5));
                dm[k] = (1 - relax) * dm[k] + relax * (1.0 / 6.0) * A2E * dDep * rhoV * fDep * abv[k];
                mL[k] = dm[k] * L;
                const scalar aw2 = ahe[b];
                const scalar hQ =
                    2 * (aw2 * Cpw) * fDep * sqrtS((0.8 / maxS(fDep, kSmallValue)) / (kPiWb * aw2 / rb[b]));
                // v2412 zeroes the quenching flux before relaxing it.
                qq[k] = (v24 ? scalar(0) : (1 - relax) * qq[k]) + relax * A2 * hQ * maxS(Tw - Tl, scalar(0));
                ab[b] =
                    maxS(A1 * conv + ((qq[k] + mL[k] / abv[k]) / maxS(hs[k], scalar(1e-16))) / maxS(liq, scalar(1e-8)),
                         scalar(1e-8));
            } else {
                qq[k] = 0.0;
                mL[k] = 0.0;
                dm[k] = 0.0;
                ab[b] = maxS(fl * conv / maxS(liq, scalar(1e-8)), scalar(1e-8));
            }
        });
}

void TwoPhaseEulerSolver::correctWallPhaseChange() {
    // ThermalPhaseChangePhaseSystem::correctInterfaceThermo: wDmdt and
    // wMDotL from zero, -= sign dmdt over the face cells of each active
    // wall-boiling patch of the pair's phases (sign +1 when the patch's phase
    // is the pair's first), phase by phase and face by face.
    if (!pcp().wall) return;
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    if (pcp().wDmdt.size() != nc) zeroedArrayS(pcp().wDmdt, nc);
    if (pcp().wMDotL.size() != nc) zeroedArrayS(pcp().wMDotL, nc);
    scalar* wd = pcp().wDmdt.data();
    scalar* wl = pcp().wMDotL.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            wd[c] = wd[c] * 0.0;
            wl[c] = wl[c] * 0.0;
        });
    for (int i : {pcp().a, pcp().b}) {
        for (const auto& w : phases_[static_cast<std::size_t>(i)].pcWalls) {
            if (!w->boiling || w->other != (i == pcp().a ? pcp().b : pcp().a)) continue;
            const scalar sign = i == pcp().a ? scalar(1) : scalar(-1);
            const label n = w->dmdt.size(), s0 = ctx_->patches()[w->patch].start;
            const scalar* dm = w->dmdt.data();
            const scalar* mL = w->mDotL.data();
            parallel_for(
                1, VELA_LAMBDA(label) {
                    for (label k = 0; k < n; ++k) {
                        const label c = v.m.owner[s0 + k];
                        wd[c] -= sign * dm[k];
                        wl[c] -= sign * mL[k];
                    }
                });
        }
    }
    zeroedArrayS(pcp().dmdt, nc);
    scalar* o = pcp().dmdt.data();
    const scalar* m = pcp().iDmdt.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = m[c] + wd[c]; });
}

void TwoPhaseEulerSolver::initWallPhaseChange() {
    // A pair takes wall phase change when a boiling liquid wall of one of
    // its phases names the other.
    for (PcPair& pr : pcPairs_) {
        pr.wall = false;
        for (int i : {pr.a, pr.b})
            for (const auto& w : phases_[static_cast<std::size_t>(i)].pcWalls)
                if (w->boiling && w->liquid && w->other == (i == pr.a ? pr.b : pr.a)) pr.wall = true;
    }
    for (pcCur_ = 0; pcCur_ < pcPairs_.size(); ++pcCur_) initPairWallPhaseChange();
    pcCur_ = 0;
}

void TwoPhaseEulerSolver::initPairWallPhaseChange() {
    // wDmdt.<pair> and wMDotL.<pair> are READ_IF_PRESENT (zero otherwise);
    // the first momentum equation sees them before any energy corrector.
    if (!pcp().wall) return;
    const label nc = ctx_->nCells();
    zeroedArrayS(pcp().wDmdt, nc);
    zeroedArrayS(pcp().wMDotL, nc);
    for (Array<scalar>* a : {&pcp().wDmdt, &pcp().wMDotL}) {
        const std::string name = (a == &pcp().wDmdt ? "wDmdt." : "wMDotL.") + pcp().name;
        if (!case_.hasField(name, startTimeName_)) continue;
        fv::volScalarField f = makeVolField<scalar>(*ctx_, case_.readField(name, startTimeName_));
        *a = f.internal().clone();
    }
    zeroedArrayS(pcp().dmdt, nc);
    scalar* o = pcp().dmdt.data();
    const scalar* m = pcp().iDmdt.data();
    const scalar* wd = pcp().wDmdt.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = m[c] + wd[c]; });
}

io::FieldData TwoPhaseEulerSolver::alphatWriteData(int i) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    io::FieldData d = ph.alphatData;
    for (const auto& w : ph.pcWalls) {
        io::Dictionary& pd = d.patches[static_cast<std::size_t>(w->patch)].dict;
        // As v1912 writes them: dmdt (not mDotL, which restarts from zero),
        // and for wall boiling dDep, qQuenching and alphatConv.
        pd.setText("dmdt", scalarListText(w->dmdt.toHost()));
        if (!w->boiling) continue;
        pd.setText("dDep", scalarListText(w->dDep.toHost()));
        pd.setText("qQuenching", scalarListText(w->qq.toHost()));
        pd.setText("alphatConv", scalarListText(w->alphatConv.toHost()));
    }
    return d;
}

}  // namespace vela::solvers
