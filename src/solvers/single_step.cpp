// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// See single_step.hpp.
#include "vela/solvers/single_step.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/les.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL
#endif

void setTo(Array<scalar>& a, scalar v) {
    scalar* d = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label i) { d[i] = v; });
}

void maskKernel(label nc, const scalar* mask, scalar* q) {
    parallel_for(nc, VELA_LAMBDA(label c) { q[c] *= mask[c]; });
}

// EDM: wFuel = rho min(YF, YO2/s) max(CEDC eps/max(k, SMALL), Cd nuEff/delta^2),
// nuEff = nut + mu/rho, delta = cbrt(V).
void edmKernel(label nc, const FvMeshView m, const scalar* rho, const scalar* YF, const scalar* YO2, scalar s,
               const scalar* k, const scalar* eps, const scalar* nut, const scalar* mu, scalar CEDC, scalar Cd,
               scalar* w) {
    const scalar small = kSmall;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar kc = k[c] > small ? k[c] : small;
            const scalar rtTurb = CEDC * eps[c] / kc;
            const scalar nuEff = (nut ? nut[c] : scalar(0)) + mu[c] / rho[c];
            const scalar delta = std::cbrt(m.V[c]);
            const scalar rtDiff = Cd * nuEff / (delta * delta);
            const scalar ts = rtTurb > rtDiff ? rtTurb : rtDiff;
            const scalar yo = YO2[c] / s;
            const scalar y = YF[c] < yo ? YF[c] : yo;
            w[c] = rho[c] * y * ts;
        });
}

// diffusion: wFuel = C muEff |grad(YF) & grad(YO)| pos0(YF) pos0(YO), muEff
// = mu + rho nut.
void diffusionKernel(label nc, const scalar* rho, const scalar* mu, const scalar* nut, const Vec3* gF, const Vec3* gO,
                     const scalar* YF, const scalar* YO, scalar C, scalar* w) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar muEff = (nut ? rho[c] * nut[c] : scalar(0)) + mu[c];
            const scalar d = dot(gF[c], gO[c]);
            const scalar pos = (YF[c] >= 0 && YO[c] >= 0) ? scalar(1) : scalar(0);
            w[c] = C * muEff * (d < 0 ? -d : d) * pos;
        });
}

// infinitelyFastChemistry: wFuel = rho/(deltaT C) min(YF, YO2/s).
void ifcKernel(label nc, const scalar* rho, const scalar* YF, const scalar* YO2, scalar s, scalar dtC, scalar* w) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar yo = YO2[c] / s;
            const scalar y = YF[c] < yo ? YF[c] : yo;
            w[c] = rho[c] / dtC * y;
        });
}

// singleStepReactingMixture::fresCorrect for the fuel and O2.
void fresReactantKernel(label nc, const scalar* YF, const scalar* YO2, scalar s, bool fuel, scalar* out) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar v = fuel ? YF[c] - YO2[c] / s : YO2[c] - YF[c] * s;
            out[c] = v > 0 ? v : scalar(0);
        });
}

// ... and for a product.
void fresProductKernel(label nc, const scalar* fresF, const scalar* YF, const scalar* YO2, scalar s, scalar stoic,
                       scalar Yprod0, scalar* out) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            out[c] = fresF[c] > 0 ? Yprod0 * (scalar(1) + YO2[c] / s - YF[c])
                                  : Yprod0 * (scalar(1) - YO2[c] / s * stoic + YF[c] * stoic);
        });
}

// == R(Yi): explicit wSpecie = wFuel stoich (source += V wSpecie), or the
// semi-implicit form -fNorm w fres + fNorm Sp(w, Y) with
// w = wSpecie/max(fNorm (Y - fres), 1e-2).
void speciesRateKernel(label nc, const FvMeshView m, const scalar* wFuel, scalar stoich, bool semi, scalar fNorm,
                       const scalar* Y, const scalar* fres, scalar* diag, scalar* src, const scalar* zone) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            if (zone && zone[c] == 0) return;  // zoneCombustion: R(Y) zero outside the zones
            scalar w = wFuel[c] * stoich;
            if (!semi) {
                src[c] += m.V[c] * w;
                return;
            }
            const scalar d = fNorm * (Y[c] - fres[c]);
            w = w / (d > scalar(1e-2) ? d : scalar(1e-2));
            src[c] += m.V[c] * (-fNorm * w * fres[c]);
            diag[c] -= m.V[c] * (fNorm * w);
        });
}

// Qdot = -qFuel (R(YFuel) & YFuel): the matrix residual per volume.
void qdotKernel(label nc, const FvMeshView m, const scalar* wFuel, scalar stoich, bool semi, scalar fNorm,
                const scalar* Y, const scalar* fres, scalar qFuel, scalar* q) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            scalar w = wFuel[c] * stoich;
            scalar r;
            if (!semi) {
                // R = w + Sp(0, Y): source -V w, no diagonal.
                r = (V * w) / V;
            } else {
                const scalar d = fNorm * (Y[c] - fres[c]);
                w = w / (d > scalar(1e-2) ? d : scalar(1e-2));
                // R = -fNorm w fres + fNorm Sp(w, Y): diag fNorm V w,
                // source V fNorm w fres; R & Y = (diag Y - source)/V.
                const scalar diag = fNorm * (V * w);
                const scalar source = -(V * (-fNorm * w * fres[c]));
                r = (-diag * Y[c] + source) / (-V);
            }
            q[c] = -qFuel * r;
        });
}

// singleStepReactingMixture: the reaction data from its one reaction.
SingleStepReaction readSingleStepReaction(const thermo::ThermoSettings& ts) {
    const thermo::Mechanism mech = thermo::readReactions(ts.reactions, ts.species, ts.speciesProps);
    if (mech.reactions.size() != 1)
        throw std::runtime_error(ts.file +
                                 ": singleStepReactingMixture: only one reaction required for single "
                                 "step reaction");
    const thermo::ReactionData& r = mech.reactions.front();
    const auto index = [&](const std::string& name, const char* what) {
        const auto it = std::find(ts.species.begin(), ts.species.end(), name);
        if (it == ts.species.end())
            throw std::runtime_error(ts.file + ": " + what + " " + name + " is not one of the species");
        return static_cast<label>(it - ts.species.begin());
    };
    SingleStepReaction s;
    const std::size_t n = ts.species.size();
    s.fuel = index(ts.fuel, "fuel");
    s.inert = index(ts.inertSpecie, "inertSpecie");
    const auto O2 = std::find(ts.species.begin(), ts.species.end(), "O2");
    if (O2 == ts.species.end()) throw std::runtime_error(ts.file + ": singleStepReactingMixture needs the specie O2");
    s.O2 = static_cast<label>(O2 - ts.species.begin());
    s.stoich.assign(n, 0);
    s.Yprod0.assign(n, 0);
    s.specieProd.assign(n, 1);
    const auto W = [&](label i) { return static_cast<double>(ts.speciesProps[static_cast<std::size_t>(i)].W); };
    // hc = Hc W (the chemical enthalpy per kmol).
    const auto hc = [&](label i) {
        const thermo::ThermoProperties& p = ts.speciesProps[static_cast<std::size_t>(i)];
        return static_cast<double>(p.janafHc()) * static_cast<double>(p.W);
    };
    // calculateqFuel.
    std::vector<double> nu(n, 0);
    const double Wu = W(s.fuel);
    double qFuel = 0;
    for (int i = 0; i < r.nl; ++i) {
        const label k = r.lhs[i].index;
        nu[static_cast<std::size_t>(k)] = -static_cast<double>(r.lhs[i].stoich);
        qFuel += hc(k) * static_cast<double>(r.lhs[i].stoich) / Wu;
        s.lhs.push_back(k);
    }
    for (int i = 0; i < r.nr; ++i) {
        const label k = r.rhs[i].index;
        nu[static_cast<std::size_t>(k)] = static_cast<double>(r.rhs[i].stoich);
        qFuel -= hc(k) * static_cast<double>(r.rhs[i].stoich) / Wu;
        s.specieProd[static_cast<std::size_t>(k)] = -1;
        s.rhs.push_back(k);
        s.rhsMolar.push_back(static_cast<double>(r.rhs[i].stoich));
    }
    // massAndAirStoichRatios.
    const auto F = static_cast<std::size_t>(s.fuel);
    const double stoicRatio =
        (W(s.inert) * nu[static_cast<std::size_t>(s.inert)] + W(s.O2) * std::abs(nu[static_cast<std::size_t>(s.O2)])) /
        (Wu * std::abs(nu[F]));
    const double sO2 = (W(s.O2) * std::abs(nu[static_cast<std::size_t>(s.O2)])) / (Wu * std::abs(nu[F]));
    // calculateMaxProducts.
    double Wm = 0, totalMol = 0;
    for (int i = 0; i < r.nr; ++i) totalMol += std::abs(nu[static_cast<std::size_t>(r.rhs[i].index)]);
    std::vector<double> X(static_cast<std::size_t>(r.nr));
    for (int i = 0; i < r.nr; ++i) {
        const label k = r.rhs[i].index;
        X[static_cast<std::size_t>(i)] = std::abs(nu[static_cast<std::size_t>(k)]) / totalMol;
        Wm += X[static_cast<std::size_t>(i)] * W(k);
    }
    for (int i = 0; i < r.nr; ++i) {
        const label k = r.rhs[i].index;
        s.Yprod0[static_cast<std::size_t>(k)] = static_cast<scalar>(W(k) / Wm * X[static_cast<std::size_t>(i)]);
    }
    for (std::size_t i = 0; i < n; ++i)
        s.stoich[i] = static_cast<scalar>(nu[i] * W(static_cast<label>(i)) / (Wu * std::abs(nu[F])));
    for (std::size_t i = 0; i < n; ++i) s.W.push_back(W(static_cast<label>(i)));
    s.s = static_cast<scalar>(sO2);
    s.stoicRatio = static_cast<scalar>(stoicRatio);
    s.qFuel = static_cast<scalar>(qFuel);
    return s;
}

void ownerToBoundaryKernel(label nb, const FvMeshView m, const scalar* c, scalar* b) {
    const label* own = m.owner + m.nInternalFaces;
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = c[own[i]]; });
}

}  // namespace

SingleStepCombustion::SingleStepCombustion(const fv::FvContext& ctx, const thermo::FluidThermo& thermo)
    : ctx_(ctx), thermo_(thermo) {
    const thermo::ThermoSettings& ts = thermo.settings();
    for (const thermo::ThermoProperties& p : ts.speciesProps)
        if (p.capacity != thermo::ThermoProperties::janaf)
            io::refuse("thermophysicalProperties", ts.file + ": singleStepReactingMixture needs janaf thermo");
    reaction = readSingleStepReaction(ts);
    wFuel = Array<scalar>(ctx.nCells());
    setTo(wFuel, 0);
}

const io::Dictionary* SingleStepCombustion::read(const io::Dictionary& d, const std::string& name,
                                                 const models::IncompressibleMomentumTransport* turbulence) {
    model = name == "EDM"                       ? Model::EDM
            : name == "infinitelyFastChemistry" ? Model::infinitelyFast
            : name == "diffusion"               ? Model::diffusion
                                                : Model::FSD;
    // OpenFOAM 13 and 14 have no `active` switch.
    active = io::foundationDialect() || d.getOrDefault<bool>("active", true);
    const io::Dictionary* c = &io::modelTypeDict(d, name);
    semiImplicit = c->get<bool>("semiImplicit");
    if (model == Model::EDM) {
        CEDC_ = static_cast<scalar>(c->get<double>("CEDC"));
        Cd_ = static_cast<scalar>(c->get<double>("Cd"));
        const bool rasKEpsilon = turbulence && turbulence->findField("k") && turbulence->findField("epsilon");
        if (!rasKEpsilon && !(turbulence && turbulence->derivesEpsilon()))
            io::refuse("combustionModel",
                       "EDM needs a turbulence model with k and epsilon (kEpsilon, kOmega and Reynolds-stress "
                       "families, Smagorinsky, WALE, kEqn, dynamicKEqn)");
    } else if (model != Model::FSD) {
        C_ = static_cast<scalar>(c->get<double>("C"));
        if (model == Model::diffusion) {
            // wFuel = C muEff |grad(YFuel) & grad(Yoxidant)| where both are
            // >= 0 (nothing burns without the oxidant specie).
            const std::string ox = c->getOrDefault<std::string>("oxidant", "O2");
            const auto& sp = thermo_.settings().species;
            const auto it = std::find(sp.begin(), sp.end(), ox);
            oxidant_ = it == sp.end() ? -1 : static_cast<label>(it - sp.begin());
        }
    }
    if (semiImplicit)
        for (label i = 0; i < thermo_.nSpecies(); ++i) {
            fres_.emplace_back(ctx_.nCells());
            setTo(fres_.back(), 0);
        }
    return c;
}

void SingleStepCombustion::fresCorrect() {
    const label nc = ctx_.nCells();
    const SingleStepReaction& r = reaction;
    const scalar* YF = thermo_.Y(r.fuel).internal().data();
    const scalar* YO = thermo_.Y(r.O2).internal().data();
    for (label k : r.lhs) {
        if (k == r.fuel) fresReactantKernel(nc, YF, YO, r.s, true, fres_[static_cast<std::size_t>(k)].data());
        if (k == r.O2) fresReactantKernel(nc, YF, YO, r.s, false, fres_[static_cast<std::size_t>(k)].data());
    }
    const scalar* fF = fres_[static_cast<std::size_t>(r.fuel)].data();
    for (label k : r.rhs) {
        if (k == r.inert) continue;
        fresProductKernel(nc, fF, YF, YO, r.s, r.stoicRatio, r.Yprod0[static_cast<std::size_t>(k)],
                          fres_[static_cast<std::size_t>(k)].data());
    }
}

void SingleStepCombustion::correct(const fv::volScalarField& rhoField, const fv::volScalarField& rhoMu,
                                   models::IncompressibleMomentumTransport* turbulence, const fv::FvSchemes& schemes,
                                   scalar deltaT) {
    const label nc = ctx_.nCells();
    const SingleStepReaction& r = reaction;
    setTo(wFuel, 0);
    if (!active) return;
    if (semiImplicit) fresCorrect();
    const scalar* rho = rhoField.internal().data();
    const scalar* mu = thermo_.mu().internal().data();
    const scalar* YF = thermo_.Y(r.fuel).internal().data();
    const scalar* YO = thermo_.Y(r.O2).internal().data();
    const fv::volScalarField* nut = turbulence ? turbulence->findField("nut") : nullptr;
    if (model == Model::EDM) {
        const models::KAndEpsilon ke(*turbulence);
        edmKernel(nc, ctx_.mesh().view(), rho, YF, YO, r.s, ke.k, ke.epsilon, nut ? nut->internal().data() : nullptr,
                  mu, CEDC_, Cd_, wFuel.data());
    } else if (model == Model::diffusion) {
        if (oxidant_ < 0) return;
        const fv::volScalarField& Yf = thermo_.Y(r.fuel);
        const fv::volScalarField& Yo = thermo_.Y(oxidant_);
        const auto gF = fv::fvc::grad(Yf, schemes.grad("grad(" + Yf.name() + ")"));
        const auto gO = fv::fvc::grad(Yo, schemes.grad("grad(" + Yo.name() + ")"));
        diffusionKernel(nc, rhoMu.internal().data(), mu, nut ? nut->internal().data() : nullptr, gF.internal().data(),
                        gO.internal().data(), Yf.internal().data(), Yo.internal().data(), C_, wFuel.data());
    } else {
        ifcKernel(nc, rho, YF, YO, r.s, deltaT * C_, wFuel.data());
    }
}

void SingleStepCombustion::addRate(fv::fvScalarMatrix& eqn, label specie) const {
    const auto i = static_cast<std::size_t>(specie);
    speciesRateKernel(ctx_.nCells(), ctx_.mesh().view(), wFuel.data(), reaction.stoich[i], semiImplicit,
                      static_cast<scalar>(reaction.specieProd[i]), thermo_.Y(specie).internal().data(),
                      semiImplicit ? fres_[i].data() : nullptr, eqn.ldu().diag().data(), eqn.source().data(),
                      zoneMask.size() ? zoneMask.data() : nullptr);
}

void SingleStepCombustion::Qdot(scalar* q) const {
    const auto F = static_cast<std::size_t>(reaction.fuel);
    qdotKernel(ctx_.nCells(), ctx_.mesh().view(), wFuel.data(), reaction.stoich[F], semiImplicit,
               static_cast<scalar>(reaction.specieProd[F]), thermo_.Y(reaction.fuel).internal().data(),
               semiImplicit ? fres_[F].data() : nullptr, reaction.qFuel, q);
    if (zoneMask.size()) maskKernel(ctx_.nCells(), zoneMask.data(), q);  // zero outside the zones
}

void SingleStepCombustion::Qdot(fv::volScalarField& q) const {
    Qdot(q.internal().data());
    if (zoneMask.size()) {
        setTo(q.boundary(), 0);
        return;
    }
    q.updateGhosts();
    ownerToBoundaryKernel(ctx_.nBoundaryFaces(), ctx_.mesh().view(), q.internal().data(), q.boundary().data());
    q.evaluateCoupled();
}

}  // namespace vela::solvers
