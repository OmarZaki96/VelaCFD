// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fireFoam (vela/solvers/fire.hpp), written from OpenFOAM v1912's
// fireFoam.C, UEqn.H, YEEqn.H, pEqn.H, rhoEqn.H, phrghEqn.H and
// setMultiRegionDeltaT.H, singleStepReactingMixture and the
// singleStepCombustion models EDM (eddyDissipationDiffusionModel) and
// infinitelyFastChemistry.
#include "vela/solvers/fire.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <optional>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/les.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/pyrolysis.hpp"
#include "vela/solvers/radiation.hpp"
#include "vela/thermo/chemistry.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL
#endif

fv::volScalarField scalarTemp(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// out = a*b on cells and boundary faces.
void product(fv::volScalarField& out, const fv::volScalarField& a, const fv::volScalarField& b) {
    const label nc = out.context().nCells(), nb = out.context().nBoundaryFaces();
    const scalar* ac = a.internal().data();
    const scalar* bc = b.internal().data();
    const scalar* ab = a.boundary().data();
    const scalar* bb = b.boundary().data();
    scalar* oc = out.internal().data();
    scalar* ob = out.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = ac[c] * bc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * bb[b]; });
}

void fill(Array<scalar>& a, scalar v) {
    scalar* d = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label i) { d[i] = v; });
}

// p = (p_rgh + rho gh) + pRef on n values.
void staticPressureKernel(label n, const scalar* prgh, const scalar* rho, const scalar* gh, scalar pRef, scalar* p) {
    parallel_for(n, VELA_LAMBDA(label i) { p[i] = prgh[i] + rho[i] * gh[i] + pRef; });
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

void addCellSource(fv::fvScalarMatrix& E, const scalar* rate) {
    const FvMeshView m = E.context().mesh().view();
    scalar* S = E.source().data();
    parallel_for(E.context().nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * rate[c]; });
}

const io::Dictionary* readConstantDict(const io::Case& c, const std::string& name,
                                       std::vector<std::unique_ptr<io::Dictionary>>& keep) {
    const std::string f = c.constantDir() + "/" + name;
    if (!io::fileExists(f)) return nullptr;
    keep.push_back(std::make_unique<io::Dictionary>(io::readDictionary(f, c.parseOptions())));
    return keep.back().get();
}

// singleStepReactingMixture: the reaction data from its one reaction.
SingleStepReaction singleStepReaction(const thermo::ThermoSettings& ts) {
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

}  // namespace

namespace {
// The pyrolysis region's coupled temperature condition sits on the gas's T
// too: allowed while a fire solver exists.
const std::string& allowRegionCoupling(const std::string& caseDir) {
    fv::setRegionCouplingActive(true, false);
    fv::setFilmPyrolysisCouplingActive(true);
    return caseDir;
}
}  // namespace

FireSolver::FireSolver(const std::string& caseDir, std::ostream& log)
    : ReactingSolver(allowRegionCoupling(caseDir), log, false, true) {
    const fv::FvContext& ctx = *ctx_;
    const thermo::ThermoSettings& ts = thermo_->settings();
    if (ts.mixture != "singleStepReactingMixture")
        io::refuse("thermophysicalProperties",
                   ts.file + ": fireFoam supports the mixture singleStepReactingMixture yet (not " + ts.mixture + ")");
    for (const thermo::ThermoProperties& p : ts.speciesProps)
        if (p.capacity != thermo::ThermoProperties::janaf)
            io::refuse("thermophysicalProperties", ts.file + ": singleStepReactingMixture needs janaf thermo");
    if (thermo_->he().name() != "h")
        io::refuse("thermophysicalProperties", "fireFoam with sensibleInternalEnergy is not supported yet");
    reaction_ = singleStepReaction(ts);
    log_ << "Fuel heat of combustion :" << num(reaction_.qFuel) << "\n";
    log_ << "stoichiometric air-fuel ratio :" << num(reaction_.stoicRatio) << "\n";
    log_ << "stoichiometric oxygen-fuel ratio :" << num(reaction_.s) << "\n";

    // Region models: only inactive ones.
    static thread_local std::vector<std::unique_ptr<io::Dictionary>> keep;
    if (const io::Dictionary* d = readConstantDict(case_, "reactingCloud1Properties", keep)) {
        const io::Dictionary* sol = d->findDict("solution");
        if (sol && sol->getOrDefault<bool>("active", true))
            io::refuse("fireFoam",
                       "reactingCloud1Properties: active Lagrangian clouds in fireFoam are not supported yet");
    }
    // createPyrolysisModel.H
    // (The panel sets its own external walls.)
    fv::setRegionCouplingActive(true);
    pyrolysis_ = Pyrolysis::New(case_, startTimeName_, log_);
    fv::setRegionCouplingActive(true, false);
    if (const io::Dictionary* d = readConstantDict(case_, "additionalControls", keep)) {
        solvePrimary_ = d->getOrDefault<bool>("solvePrimaryRegion", true);
        solvePyrolysis_ = d->getOrDefault<bool>("solvePyrolysisRegion", true);
    }
    if (!solvePrimary_) {
        // The gas is not solved: its solution controls stay unused.
        const std::function<void(const io::Dictionary&)> mark = [&](const io::Dictionary& dd) {
            for (const io::Entry* e : dd.entries()) {
                e->markUsed();
                if (e->isDict()) mark(e->dict());
            }
        };
        mark(case_.fvSolution());
    }
    if (pyrolysis_ && solvePrimary_) coupleToPyrolysis();
    if (!pyrolysis_ || !solvePrimary_) {
        const fv::volScalarField& T = thermo_->T();
        for (label i = 0; i < T.nPatches(); ++i)
            if (fv::isCoupledTemperatureType(T.patchField(i).type()) ||
                T.patchField(i).type() == fv::filmPyrolysisTemperatureType())
                io::refuse("coupledTemperature", "patch " + ctx.patches()[static_cast<std::size_t>(i)].name + ": " +
                                                     T.patchField(i).type() +
                                                     " in fireFoam needs an active pyrolysis region coupled to the "
                                                     "solved gas");
    }

    // The combustion model (constant/combustionProperties).
    {
        // (OpenFOAM 14: constant/reactionProperties and reactionModel)
        const std::string file = io::combustionPropertiesFile(case_.constantDir());
        const io::Dictionary* d = file.empty()
                                      ? nullptr
                                      : readConstantDict(case_, std::filesystem::path(file).filename().string(), keep);
        if (!d) throw std::runtime_error(case_.constantDir() + "/combustionProperties not found");
        std::string model = io::combustionModelName(*d, "");
        if (model.empty()) throw std::runtime_error(file + ": keyword combustionModel is undefined");
        // zoneCombustion: the model of constant/zoneCombustionProperties,
        // its rates kept in the listed cell zones only.
        if (model == "zoneCombustion") {
            const io::Dictionary* zc = d->findDict("zoneCombustionCoeffs");
            const std::vector<std::string> zones = (zc ? *zc : *d).get<std::vector<std::string>>("zones");
            std::vector<scalar> mask(static_cast<std::size_t>(ctx.nCells()), 0);
            for (const std::string& z : zones) {
                bool found = false;
                for (const auto& cz : case_.meshExtras().cellZones) {
                    if (cz.name != z) continue;
                    found = true;
                    for (label c : cz.labels) mask[static_cast<std::size_t>(c)] = 1;
                }
                if (!found) throw std::runtime_error("zoneCombustion: cell zone " + z + " not found");
            }
            zoneMask_.assign(mask);
            // v1912's singleStepCombustion drops the dictionary name: the
            // inner model takes its type from zoneCombustionProperties but
            // `active` and <model>Coeffs from combustionProperties (the
            // other entries of zoneCombustionProperties are unused).
            const io::Dictionary* z = readConstantDict(case_, "zoneCombustionProperties", keep);
            if (!z) throw std::runtime_error(case_.constantDir() + "/zoneCombustionProperties not found");
            model = z->get<std::string>("combustionModel");
        }
        if (model == "EDM") {
            model_ = Model::EDM;
        } else if (model == "infinitelyFastChemistry") {
            model_ = Model::infinitelyFast;
        } else if (model == "diffusion") {
            model_ = Model::diffusion;
        } else if (model == "FSD") {
            model_ = Model::FSD;
        } else {
            io::refuse("combustionModel", "fireFoam: combustionModel " + model +
                                              " is not supported yet (EDM, infinitelyFastChemistry, diffusion, "
                                              "FSD, zoneCombustion)");
        }
        // OpenFOAM 13 and 14 have no `active` switch.
        active_ = io::foundationDialect() || d->getOrDefault<bool>("active", true);
        const io::Dictionary* c = &io::modelTypeDict(*d, model);
        semiImplicit_ = c->get<bool>("semiImplicit");
        if (model_ == Model::EDM) {
            CEDC_ = static_cast<scalar>(c->get<double>("CEDC"));
            Cd_ = static_cast<scalar>(c->get<double>("Cd"));
            const bool rasKEpsilon = turbulence_ && turbulence_->findField("k") && turbulence_->findField("epsilon");
            if (!rasKEpsilon && !dynamic_cast<const models::KEqn*>(turbulence_.get()))
                io::refuse("combustionModel",
                           "EDM needs a turbulence model with k and epsilon (kEpsilon family) or the LES model kEqn");
        } else if (model_ == Model::diffusion) {
            // wFuel = C muEff |grad(YFuel) & grad(Yoxidant)| where both are
            // >= 0 (nothing burns without the oxidant specie).
            C_ = static_cast<scalar>(c->get<double>("C"));
            const std::string ox = c->getOrDefault<std::string>("oxidant", "O2");
            const auto& sp = ts.species;
            const auto it = std::find(sp.begin(), sp.end(), ox);
            oxidant_ = it == sp.end() ? -1 : static_cast<label>(it - sp.begin());
        } else if (model_ == Model::FSD) {
            // FSD (flame surface density; LES): reactionRateFlameArea
            // relaxation, FSDomega transported, wFuel from a beta pdf of the
            // mixture fraction ft.
            if (!dynamic_cast<const models::KEqn*>(turbulence_.get()))
                io::refuse("combustionModel", "FSD needs the LES model kEqn (other LES models are not supported yet)");
            fsd_.Cv = static_cast<scalar>(c->get<double>("Cv"));
            fsd_.ftVarMin = static_cast<scalar>(c->get<double>("ftVarMin"));
            const std::string rr = c->get<std::string>("reactionRateFlameArea");
            if (rr != "relaxation")
                io::refuse("combustionModel", "FSD: reactionRateFlameArea " + rr + " is not supported (relaxation)");
            const std::string fuel = c->get<std::string>("fuel");
            const io::Dictionary* rc = c->findDict("relaxationCoeffs");
            const io::Dictionary& rd = rc ? *rc : *c;
            fsd_.C = static_cast<scalar>(rd.get<double>("C"));
            fsd_.alpha = static_cast<scalar>(rd.get<double>("alpha"));
            const io::Dictionary* fd = rd.findDict(fuel);
            if (!fd)
                throw std::runtime_error("combustionProperties: FSD relaxation coefficients of " + fuel + " not found");
            fsd_.omega0 = static_cast<scalar>(fd->get<double>("omega0"));
            fsd_.eta = static_cast<scalar>(fd->get<double>("eta"));
            fsd_.sigmaExt = static_cast<scalar>(fd->get<double>("sigmaExt"));
            fsd_.omegaMin = static_cast<scalar>(fd->get<double>("omegaMin"));
            const fv::DivScheme du = schemes_.div("div(U)");
            if (du.bounded || du.interp.kind != fv::Interp::linear || du.interp.skewCorrected)
                io::refuse("divSchemes", "FSD: div(U) must be Gauss linear");
            if (reaction_.O2 < 0) throw std::runtime_error("FSD: specie O2 not found");
            fsdOmegaData_ = case_.readField("FSDomega", time_->timeName());
            fsdOmega_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, fsdOmegaData_));
            ft_ = std::make_unique<fv::volScalarField>(ctx, "ft", scalar(0), "calculated");
            ctx_->registry().add(*fsdOmega_);
            ctx_->registry().add(*ft_);
        } else {
            C_ = static_cast<scalar>(c->get<double>("C"));
        }
        log_ << "Combustion mode: " << (semiImplicit_ ? "semi-implicit" : "explicit") << "\n";
    }
    wFuel_ = Array<scalar>(ctx.nCells());
    fill(wFuel_, 0);
    if (semiImplicit_) {
        for (label i = 0; i < thermo_->nSpecies(); ++i) {
            fres_.emplace_back(ctx.nCells());
            fill(fres_.back(), 0);
        }
    }

    const io::Dictionary& d = algorithmDict();
    if (d.getOrDefault<bool>("consistent", false)) io::refuse("PIMPLE", "fireFoam: consistent is not supported");
    if (lts_) io::refuse("ddtSchemes", "fireFoam: local time stepping (localEuler) is not supported");
    if (!mrf_->empty()) io::refuse("MRFProperties", "fireFoam with MRF zones is not supported yet");

    // createRadiationModel.H (corrected before the energy equation).
    radiation_ = Radiation::New(ctx, case_, schemes_, startTimeName_, *thermo_, log_);
    if (radiation_) {
        radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
        radiation_->setHeatRelease(&Qdot());
        if (const Radiation::SootSettings* soot = radiation_->soot()) {
            // mixtureFractionSoot: the soot's share of the maximum products
            // with nuSoot added to the reaction's right side. As v1912 the
            // products' coefficients are the mixture's specieStoichCoeffs,
            // which are mass-normalised (per kg of fuel) by then, while
            // nuSoot is used as given. OpenFOAM 13 takes the reaction's own
            // (molar) coefficients.
            const SingleStepReaction& r = reaction_;
            const bool molar = io::foundationDialect();
            const auto nuOf = [&](std::size_t i) {
                return std::abs(molar ? r.rhsMolar[i]
                                      : static_cast<double>(r.stoich[static_cast<std::size_t>(r.rhs[i])]));
            };
            double totalMol = 0;
            for (std::size_t i = 0; i < r.rhs.size(); ++i) totalMol += nuOf(i);
            totalMol += soot->nuSoot;
            double Wm = 0;
            for (std::size_t i = 0; i < r.rhs.size(); ++i) {
                const double X = nuOf(i) / totalMol;
                Wm += X * r.W[static_cast<std::size_t>(r.rhs[i])];
            }
            const double Xsoot = soot->nuSoot / totalMol;
            Wm += Xsoot * soot->Wsoot;
            const double sootMax = Xsoot * soot->Wsoot / Wm;
            log_ << "Maximum soot mass concentrations: " << sootMax << "\n";
            label map = r.rhs.front();
            if (!soot->mappingField.empty()) {
                const auto& sp = thermo_->settings().species;
                const auto it = std::find(sp.begin(), sp.end(), soot->mappingField);
                if (it == sp.end())
                    throw std::runtime_error("mixtureFractionSootCoeffs: mappingField " + soot->mappingField +
                                             " is not one of the species");
                map = static_cast<label>(it - sp.begin());
            }
            radiation_->setSootSource(thermo_->Y(map), sootMax,
                                      static_cast<double>(r.Yprod0[static_cast<std::size_t>(map)]));
        }
    }
    // OpenFOAM 13: the radiation fvModel corrects inside the energy
    // equation, after the energy conditions are updated.
    radiationInEnergy_ = io::foundationDialect();
    radiationBeforeEnergy_ = !radiationInEnergy_;
    if (radiation_ && pyrolysis_ && solvePrimary_)
        radiation_->setWallEmissivity([this](label patchi) { return pyrolysis_->sampledEmissivity(patchi); });
    readGravity();
    makeGh();
    // readpRef.H
    {
        const std::string f = case_.constantDir() + "/pRef";
        if (io::fileExists(f)) {
            const io::Dictionary* pd = readConstantDict(case_, "pRef", keep);
            io::notices().watch(*pd, f, {{"dimensions", io::UnreadLevel::silent}});
            pRef_ = static_cast<scalar>(pd->get<double>("value"));
            foundationPRef_ = pRef_;  // OpenFOAM 13's buoyant corrector (correctPressurePRgh)
        }
    }
    hydrostaticInitialisation();
    // createSurfaceFilmModel.H (after the hydrostatic initialisation); a Tf
    // mappedField on its wall samples the pyrolysis region's T.
    {
        SurfaceFilm::Primary pf;
        pf.U = U_.get();
        pf.p = pt_;
        pf.rho = rho_.get();
        pf.T = &thermo_->T();
        pf.thermo = thermo_.get();
        if (pyrolysis_ && solvePrimary_) {
            pf.mappedRegion = pyrolysis_->regionName();
            pf.wallT = [this] { return pyrolysis_->boundaryTemperature(film_->primaryPatch()); };
        }
        film_ = SurfaceFilm::New(case_, ctx, g_, pf, startTimeName_, log_);
        if (film_) {
            // SLGThermo: the film reads the liquids and solids of the gas's
            // thermophysicalProperties (its own copy of the file).
            for (const char* k : {"liquids", "solids"})
                if (const io::Entry* e = thermo_->settings().dict.findEntry(k)) {
                    e->markUsed();
                    if (e->isDict())
                        for (const std::string& key : e->dict().keys())
                            if (const io::Entry* c = e->dict().findEntry(key)) c->markUsed();
                }
        }
        if (film_ && !solvePrimary_)
            io::refuse("surfaceFilmProperties", "fireFoam: a surface film with solvePrimaryRegion false");
        if (pyrolysis_ && solvePrimary_) {
            const std::string fr = pyrolysis_->filmRegionName();
            if (!fr.empty()) {
                if (!film_)
                    io::refuse("surfaceFilmProperties",
                               "fireFoam: filmPyrolysisRadiativeCoupledMixed needs an active "
                               "surface film (filmRegion " +
                                   fr + ")");
                pyrolysis_->coupleFilm([this](label gp) { return filmPatchData(gp); });
            }
        }
        coupleFilmVelocity();
    }
    // turbulence->validate() runs after createFields (and so after the
    // hydrostatic initialisation changed rho): alphat = rho nut/Prt.
    if (alphat_) updateAlphat();
    // createDpdt.H: fvc::ddt(p) creates p's old level.
    // (OpenFOAM 13's fluid module: created by the first fvc::ddt(p), in the
    // first pressure corrector, so dpdt starts at zero.)
    if (!io::foundationDialect()) pt0_.ensure0(pt_->internal(), pt_->boundary());
    // OpenFOAM 13 isothermalFluid: netForce from the initial fields (lagged
    // in the momentum predictor, updated by the pressure corrector).
    if (io::foundationCompressibleForms()) netForce_ = std::make_unique<fv::volVectorField>(pRghForce());
    reportNotices(false);
    mem::synchronize();
}

FireSolver::~FireSolver() {
    fv::setRegionCouplingActive(false);
    fv::setFilmPyrolysisCouplingActive(false);
}

namespace {
// Host copy of a face array of the device mesh on a patch's faces.
template <class T>
std::vector<T> patchHost(const T* faces, const Patch& p) {
    std::vector<T> v(static_cast<std::size_t>(p.size));
    if (p.size > 0) mem::copyBackendToHost(v.data(), faces + p.start, v.size() * sizeof(T));
    return v;
}
}  // namespace

// The gas side of the pyrolysis coupling: the coupled temperature condition
// on the gas's T (updated whenever the energy equation is assembled, from
// the region's face-cell T and kappa*deltaCoeffs, the gas's own kappaEff and
// radiative flux), the region's flux for mappedFlowRate, thermo:alpha and
// alphat for totalFlowRateAdvectiveDiffusive.
void FireSolver::coupleToPyrolysis() {
    fv::FvContext& ctx = *ctx_;
    pyrolysis_->coupleGas(ctx, [this](label gp) { return gasPatchData(gp); });
    const fv::volScalarField& T = thermo_->T();
    const std::vector<label> linked = pyrolysis_->coupledGasPatches();
    for (label i = 0; i < T.nPatches(); ++i) {
        const std::string& type = T.patchField(i).type();
        const bool filmType = type == fv::filmPyrolysisTemperatureType();
        if (!fv::isCoupledTemperatureType(type) && !filmType) continue;
        const std::string& name = ctx.patches()[static_cast<std::size_t>(i)].name;
        const std::string where = "patch " + name + ": " + type + ": ";
        if (std::find(linked.begin(), linked.end(), i) == linked.end())
            io::refuse("coupledTemperature", where + "the gas patch is not coupled to the pyrolysis region's "
                                                     "coupled temperature condition");
        const io::Dictionary& d = thermo_->Tdata().patches[static_cast<std::size_t>(i)].dict;
        if (d.getOrDefault<std::string>("Tnbr", "T") != "T")
            io::refuse("coupledTemperature", where + "Tnbr " + d.get<std::string>("Tnbr") + " (T is supported)");
        const std::string km = d.getOrDefault<std::string>("kappaMethod", "fluidThermo");
        if (km != "fluidThermo") io::refuse("coupledTemperature", where + "kappaMethod " + km + " (fluidThermo is supported)");
        GasCoupling g;
        g.patch = i;
        if (filmType) {
            // A restart's written coefficients: the gas side's condition is
            // updated before any term reads them.
            for (const char* k : {"refValue", "refGradient", "valueFraction"})
                if (const io::Entry* e = d.findEntry(k)) e->markUsed();
            // qr: the gas's own radiative flux on the dry part; qrNbr is not
            // read by this condition.
            const std::string q = d.get<std::string>("qr");
            if (q != "none" && q != "qr")
                io::refuse("coupledTemperature", where + "qr " + q + " (qr or none is supported)");
            g.qr = q != "none";
            g.film = true;
            g.dry = d.get<double>("filmDeltaDry");
            g.wet = d.get<double>("filmDeltaWet");
            g.scaling = d.getOrDefault<double>("convectiveScaling", 1.0);
            const std::size_t n = static_cast<std::size_t>(ctx.patches()[static_cast<std::size_t>(i)].size);
            g.refGrad = d.found("refValue") ? io::readPatchEntry(d, "refGradient", 1, n) : std::vector<double>(n, 0.0);
            const std::string pr = d.getOrDefault<std::string>("pyrolysisRegion", "pyrolysisProperties");
            if (pr != pyrolysis_->regionName())
                io::refuse("coupledTemperature", where + "pyrolysisRegion " + pr + " is not the pyrolysis region " +
                                                     pyrolysis_->regionName());
            const std::string fr = d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties");
            if (fr != pyrolysis_->filmRegionName())
                io::refuse("coupledTemperature",
                           where + "filmRegion " + fr + " differs from the pyrolysis region's film region");
            for (const char* k : {"qrNbr", "pyrolysisRegion", "filmRegion"})
                if (const io::Entry* e = d.findEntry(k)) e->markUsed();
        } else if (type == fv::radCoupledTemperatureType()) {
            const std::string q = d.getOrDefault<std::string>("qr", "none");
            if (q != "none" && q != "qr") io::refuse("coupledTemperature", where + "qr " + q + " (qr or none is supported)");
            g.qr = q != "none";
            if (d.getOrDefault<std::string>("qrNbr", "none") != "none")
                io::refuse("coupledTemperature", where + "qrNbr " + d.get<std::string>("qrNbr") +
                                                     " (the pyrolysis region has no radiative flux of its own: none)");
            if (d.getOrDefault<bool>("thermalInertia", false))
                io::refuse("coupledTemperature", where + "thermalInertia true is not supported in fireFoam");
        }
        if (d.found("thicknessLayers") || d.found("kappaLayers"))
            io::refuse("coupledTemperature", where + "thicknessLayers/kappaLayers are not supported in fireFoam");
        for (const char* k : {"kappa", "alphaAni", "alpha"})
            if (const io::Entry* e = d.findEntry(k)) e->markUsed();
        gasCouplings_.push_back(g);
    }
    setBeforeEnergy([this] { updateGasCoupling(); });
    ctx.registry().setMappedFlux(
        [this](label patchi, const std::string& name) { return pyrolysis_->sampledFlux(patchi, name); });
    if (!ctx.registry().scalarField("thermo:alpha")) ctx.registry().add("thermo:alpha", thermo_->alpha());
    if (alphat_ && !ctx.registry().scalarField("alphat")) ctx.registry().add(*alphat_);
}

// kappaEff = Cp(p, T)*(alpha + alphat) on a gas patch (the compressible
// turbulence model's kappaEff(patchi)).
std::vector<double> FireSolver::gasKappaEff(label patchi) const {
    const Patch& p = ctx_->patches()[static_cast<std::size_t>(patchi)];
    const auto& cpFn = ctx_->registry().thermoPatchCp();
    if (!cpFn) throw std::runtime_error("fireFoam: the thermo gives no patch Cp");
    const std::vector<double> Cp = cpFn(patchi, "Cp");
    const label b0 = p.start - ctx_->nInternalFaces();
    const std::vector<scalar> a = thermo_->alpha().boundaryToHost();
    std::vector<scalar> at;
    if (alphat_) at = alphat_->boundaryToHost();
    std::vector<double> k(static_cast<std::size_t>(p.size));
    for (label j = 0; j < p.size; ++j) {
        const std::size_t b = static_cast<std::size_t>(b0 + j);
        k[static_cast<std::size_t>(j)] = Cp[static_cast<std::size_t>(j)] * (a[b] + (at.empty() ? scalar(0) : at[b]));
    }
    return k;
}

Pyrolysis::GasPatchData FireSolver::gasPatchData(label patchi) const {
    const Patch& p = ctx_->patches()[static_cast<std::size_t>(patchi)];
    const std::vector<scalar> Tc = thermo_->T().internalToHost();
    const std::vector<label> own = patchHost(ctx_->mesh().view().owner, p);
    const std::vector<scalar> dc = patchHost(ctx_->mesh().view().deltaCoeffs, p);
    Pyrolysis::GasPatchData d;
    d.KDelta = gasKappaEff(patchi);
    d.Tc.resize(static_cast<std::size_t>(p.size));
    for (std::size_t j = 0; j < static_cast<std::size_t>(p.size); ++j) {
        d.Tc[j] = Tc[static_cast<std::size_t>(own[j])];
        d.KDelta[j] *= dc[j];
    }
    if (radiation_) {
        const std::vector<scalar> q = radiation_->qr().boundaryToHost();
        const label b0 = p.start - ctx_->nInternalFaces();
        d.qr.assign(q.begin() + b0, q.begin() + b0 + p.size);
    }
    return d;
}

// The gas's coupled temperature conditions (OpenFOAM updateCoeffs when the
// energy equation is assembled): valueFraction = KDeltaNbr/(KDeltaNbr +
// KDelta), refValue = the region's face-cell T, refGrad = qr/kappa.
void FireSolver::updateGasCoupling() {
    if (gasCouplings_.empty()) return;
    fv::volScalarField& T = thermo_->T();
    std::vector<scalar> qb, Tb;
    for (const GasCoupling& g : gasCouplings_) {
        const Patch& p = ctx_->patches()[static_cast<std::size_t>(g.patch)];
        // (collective in a decomposed run: the region's faces of every
        // processor are sampled)
        const Pyrolysis::GasPatchData nbr = pyrolysis_->regionSide(g.patch);
        if (p.size == 0) continue;
        const std::vector<double> kappa = gasKappaEff(g.patch);
        if (g.qr && !radiation_)
            throw std::runtime_error("patch " + p.name + ": the coupled temperature condition's qr needs radiation");
        if (g.qr && qb.empty()) qb = radiation_->qr().boundaryToHost();
        const std::vector<scalar> dc = patchHost(ctx_->mesh().view().deltaCoeffs, p);
        const label b0 = p.start - ctx_->nInternalFaces();
        const std::size_t n = static_cast<std::size_t>(p.size);
        std::vector<scalar> vf(n), rv(n), rg(n);
        if (g.film) {
            // filmPyrolysisRadiativeCoupledMixed: the film's convection on the
            // wet part, the gas's radiative flux on the dry part.
            if (Tb.empty()) Tb = T.boundaryToHost();
            const Pyrolysis::FilmPatchData f = filmPatchData(g.patch);
            for (std::size_t j = 0; j < n; ++j) {
                const double Tp = Tb[static_cast<std::size_t>(b0) + j];
                const double myKDelta = kappa[j] * dc[j];
                const double KDeltaNbr = nbr.KDelta[j];
                const double ratio = std::min(std::max((f.delta[j] - g.dry) / (g.wet - g.dry), 0.0), 1.0);
                const double qConv = ratio * f.htcw[j] * (f.Ts[j] - Tp) * g.scaling;
                const double qRad =
                    (1.0 - ratio) * (g.qr ? static_cast<double>(qb[static_cast<std::size_t>(b0) + j]) : 0.0);
                const double alpha = KDeltaNbr - (qRad + qConv) / Tp;
                vf[j] = static_cast<scalar>(alpha / (alpha + (1.0 - ratio) * myKDelta));
                rv[j] = static_cast<scalar>(ratio * f.Ts[j] + (1.0 - ratio) * (KDeltaNbr * nbr.Tc[j]) / alpha);
                rg[j] = static_cast<scalar>(g.refGrad[j]);
            }
        }
        for (std::size_t j = 0; j < n && !g.film; ++j) {
            const double KDelta = kappa[j] * dc[j];
            vf[j] = static_cast<scalar>(nbr.KDelta[j] / (nbr.KDelta[j] + KDelta));
            rv[j] = static_cast<scalar>(nbr.Tc[j]);
            rg[j] = static_cast<scalar>((g.qr ? static_cast<double>(qb[static_cast<std::size_t>(b0) + j]) : 0.0) / kappa[j]);
        }
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(g.patch));
        mp.valueFraction().assign(vf);
        mp.refValue().assign(rv);
        mp.refGrad().assign(rg);
    }
}

// filmPyrolysisVelocityCoupled on the gas's U: the film's alpha and Us on
// the patch the film covers, the pyrolysis region's phiGas there.
void FireSolver::coupleFilmVelocity() {
    fv::FvContext& ctx = *ctx_;
    bool any = false;
    for (label i = 0; i < U_->nPatches(); ++i) {
        if (U_->patchField(i).type() != "filmPyrolysisVelocityCoupled") continue;
        const std::string where =
            "patch " + ctx.patches()[static_cast<std::size_t>(i)].name + ": filmPyrolysisVelocityCoupled: ";
        if (!film_ || !pyrolysis_ || !solvePrimary_)
            io::refuse("filmPyrolysisVelocityCoupled",
                       where + "needs an active surface film and pyrolysis region coupled to the solved gas");
        if (i != film_->primaryPatch())
            io::refuse("filmPyrolysisVelocityCoupled", where + "the surface film does not cover this patch");
        const std::vector<label> linked = pyrolysis_->coupledGasPatches();
        if (std::find(linked.begin(), linked.end(), i) == linked.end())
            io::refuse("filmPyrolysisVelocityCoupled", where + "the patch is not coupled to the pyrolysis region");
        const io::Dictionary& d = Udata_.patches[static_cast<std::size_t>(i)].dict;
        const std::string fr = d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties");
        if (fr != "surfaceFilmProperties")
            io::refuse("filmPyrolysisVelocityCoupled",
                       where + "filmRegion " + fr + " (the film model surfaceFilmProperties is supported)");
        // v1912 finds the models by their dictionaries' names; with other
        // names the condition never updates.
        const std::string pr = d.getOrDefault<std::string>("pyrolysisRegion", "pyrolysisProperties");
        if (pr != "pyrolysisProperties")
            io::refuse("filmPyrolysisVelocityCoupled",
                       where + "pyrolysisRegion " + pr + " (the pyrolysis model pyrolysisProperties is supported)");
        any = true;
    }
    if (!any) return;
    ctx.registry().setFilmPatchData([this](label, const std::string& what) {
        return what == "alpha" ? film_->primaryPatchAlpha() : film_->primaryPatchUs();
    });
}

Pyrolysis::FilmPatchData FireSolver::filmPatchData(label gasPatch) const {
    if (!film_ || gasPatch != film_->primaryPatch())
        throw std::runtime_error("patch " + ctx_->patches()[static_cast<std::size_t>(gasPatch)].name +
                                 ": filmPyrolysisRadiativeCoupledMixed needs the surface film on this patch");
    if (!film_->thermal())
        io::refuse("surfaceFilmProperties",
                   "filmPyrolysisRadiativeCoupledMixed needs a thermal film (thermoSingleLayer)");
    const SurfaceFilm::WallData w = film_->wallData();
    return Pyrolysis::FilmPatchData{w.Ts, w.htcw, w.delta};
}

// thermoSingleLayer::Srho() and Sh() of the film's last step (cells, per
// unit volume and time); V Srho for rhoEqn.
void FireSolver::updateFilmSources() {
    continuitySource_ = nullptr;
    if (!film_->phaseChange()) return;
    const label nc = ctx_->nCells();
    std::vector<double> sr(static_cast<std::size_t>(nc), 0.0), sh(static_cast<std::size_t>(nc), 0.0);
    film_->addPrimarySources(time_->deltaT(), sr, sh);
    std::vector<scalar> a(sr.begin(), sr.end()), b(sh.begin(), sh.end());
    filmSrho_.assign(a);
    filmSh_.assign(b);
    if (filmSrcV_.size() != nc) filmSrcV_ = Array<scalar>(nc);
    const FvMeshView m = ctx_->mesh().view();
    const scalar* fs = filmSrho_.data();
    scalar* v = filmSrcV_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { v[c] = m.V[c] * fs[c]; });
    continuitySource_ = filmSrcV_.data();
}

void FireSolver::addFilmSource(fv::fvScalarMatrix& eqn, const Array<scalar>& src) const {
    addCellSource(eqn, src.data());
}

void FireSolver::thermoPressureFromPRgh(const fv::volScalarField& pRgh) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    staticPressureKernel(nc, pRgh.internal().data(), rho_->internal().data(), gh_->internal().data(), pRef_,
                         pt_->internal().data());
    staticPressureKernel(nb, pRgh.boundary().data(), rho_->boundary().data(), gh_->boundary().data(), pRef_,
                         pt_->boundary().data());
    pt_->updateGhosts();
}

void FireSolver::hydrostaticInitialisation() {
    const fv::FvContext& ctx = *ctx_;
    const io::Dictionary& d = algorithmDict();
    // OpenFOAM 13's fluid modules spell it hydrostaticInitialisation.
    const char* key = io::foundationDialect() ? "hydrostaticInitialisation" : "hydrostaticInitialization";
    if (!d.getOrDefault<bool>(key, false)) {
        // OpenFOAM 13/14: p_rgh = p - rho gh - pRef; v1912 to v2606 keep it.
        if (io::foundationDialect()) pRghFromP();
        return;
    }
    const label nCorr = d.getOrDefault<label>("nHydrostaticCorrectors", 5);
    // ph_rgh from the time directory "0".
    phRghData_ = case_.readField("ph_rgh", "0");
    phRgh_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, phRghData_));
    ctx_->registry().add(*phRgh_);
    if (std::abs(time_->value()) > 1e-15) return;
    fv::volScalarField& ph = *phRgh_;
    const FvMeshView mv = ctx.mesh().view();
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    thermoPressureFromPRgh(ph);
    thermo_->correct();
    rhoFromThermo();
    for (label i = 0; i < nCorr; ++i) {
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        // phig = -rhof ghf snGrad(rho) magSf
        fv::surfaceScalarField phig(ctx, "phig", scalar(0));
        {
            const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(" + rho_->name() + ")"),
                                             schemes_.grad("grad(" + rho_->name() + ")"));
            const scalar* sr = snR.values().data();
            const scalar* rr = rhof.values().data();
            const scalar* gf = ghf_->values().data();
            scalar* pg = phig.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    pg[f] = v.active(f) > 0 ? ((-rr[f] * gf[f]) * sr[f]) * mv.magSf[f] : scalar(0);
                });
        }
        constrainPressureRho(ph, phig, rhof.values().data() + ni);
        const fv::volScalarField divPhig = fv::fvc::div(phig);
        fv::fvScalarMatrix eqn = fv::fvm::laplacian(rhof, ph, schemes_.laplacian("laplacian(rhof," + ph.name() + ")"),
                                                    schemes_.grad("grad(" + ph.name() + ")")) == divPhig.internal();
        logSolve(eqn.solve(linearSolver(ph.name())));
        thermoPressureFromPRgh(ph);
        thermo_->correct();
        rhoFromThermo();
        // Hydrostatic pressure variation max(ph_rgh) - min(ph_rgh)
        // (cells and boundary faces).
        std::vector<scalar> hc = ph.internal().toHost(), hb = ph.boundary().toHost();
        scalar mx = -1e300, mn = 1e300;
        for (scalar x : hc) mx = std::max(mx, x), mn = std::min(mn, x);
        for (scalar x : hb) mx = std::max(mx, x), mn = std::min(mn, x);
        mx = parallel::max(mx);
        mn = parallel::min(mn);
        log_ << "Hydrostatic pressure variation " << num(mx - mn) << "\n";
    }
    // ph_rgh.write() into "0", then p_rgh = ph_rgh: the cells and the
    // boundary values of assignable conditions (OpenFOAM's fixedValue- and
    // mixed-derived ones, such as prghTotalHydrostaticPressure, ignore the
    // assignment and keep the file's value until they are next updated).
    {
        const io::FieldData out = toFieldData(ph, phRghData_);
        io::writeField(case_.dataDir() + "/0/ph_rgh", out, "0", case_.control().writeOptions());
    }
    mem::copyBackendToBackend(p_->internal().data(), ph.internal().data(), ph.internal().size() * sizeof(scalar));
    for (label i = 0; i < p_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p_->patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(ph.boundary().data(), p_->boundary().data());
    }
    p_->updateGhosts();
}

void FireSolver::fresCorrect() {
    const label nc = ctx_->nCells();
    const SingleStepReaction& r = reaction_;
    const scalar* YF = thermo_->Y(r.fuel).internal().data();
    const scalar* YO = thermo_->Y(r.O2).internal().data();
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

void FireSolver::correctCombustion() {
    const label nc = ctx_->nCells();
    const SingleStepReaction& r = reaction_;
    fill(wFuel_, 0);
    if (active_) {
        if (semiImplicit_) fresCorrect();
        const scalar* rho = rho_->internal().data();  // combustionModel::rho(): the solver's
        const scalar* YF = thermo_->Y(r.fuel).internal().data();
        const scalar* YO = thermo_->Y(r.O2).internal().data();
        if (model_ == Model::EDM) {
            const fv::volScalarField& kF = *turbulence_->findField("k");
            const auto* kEqn = dynamic_cast<const models::KEqn*>(turbulence_.get());
            std::optional<fv::volScalarField> epsLes;
            if (kEqn) epsLes.emplace(kEqn->epsilon());
            const fv::volScalarField& epsF = kEqn ? *epsLes : *turbulence_->findField("epsilon");
            const fv::volScalarField* nut = turbulence_->findField("nut");
            edmKernel(nc, ctx_->mesh().view(), rho, YF, YO, r.s, kF.internal().data(), epsF.internal().data(),
                      nut ? nut->internal().data() : nullptr, thermo_->mu().internal().data(), CEDC_, Cd_,
                      wFuel_.data());
        } else if (model_ == Model::FSD) {
            correctFSD();
        } else if (model_ == Model::diffusion) {
            if (oxidant_ >= 0) {
                const fv::volScalarField& Yf = thermo_->Y(r.fuel);
                const fv::volScalarField& Yo = thermo_->Y(oxidant_);
                const auto gF = fv::fvc::grad(Yf, schemes_.grad("grad(" + Yf.name() + ")"));
                const auto gO = fv::fvc::grad(Yo, schemes_.grad("grad(" + Yo.name() + ")"));
                const fv::volScalarField* nut = turbulence_->findField("nut");
                // OpenFOAM 13/14: the thermo's density times nuEff.
                fv::volScalarField rhoThermo = scalarTemp(*ctx_, "thermo:rho");
                if (io::foundationDialect()) {
                    thermo_->rho(rhoThermo);
                    rho = rhoThermo.internal().data();
                }
                diffusionKernel(nc, rho, thermo_->mu().internal().data(), nut ? nut->internal().data() : nullptr,
                                gF.internal().data(), gO.internal().data(), Yf.internal().data(), Yo.internal().data(),
                                C_, wFuel_.data());
            }
        } else {
            ifcKernel(nc, rho, YF, YO, r.s, static_cast<scalar>(time_->deltaT()) * C_, wFuel_.data());
        }
    }
    updateQdot();
    profileMark("combustion");
}

void FireSolver::updateQdot() {
    const label nc = ctx_->nCells();
    const SingleStepReaction& r = reaction_;
    // Qdot = -qFuel (R(YFuel) & YFuel).
    const auto F = static_cast<std::size_t>(r.fuel);
    qdotKernel(nc, ctx_->mesh().view(), wFuel_.data(), r.stoich[F], semiImplicit_, static_cast<scalar>(r.specieProd[F]),
               thermo_->Y(r.fuel).internal().data(), semiImplicit_ ? fres_[F].data() : nullptr, r.qFuel,
               Qdot().internal().data());
    if (zoneMask_.size()) {
        // zoneCombustion: Qdot zero outside the zones.
        scalar* q = Qdot().internal().data();
        const scalar* zm = zoneMask_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { q[c] *= zm[c]; });
    }
}

void FireSolver::correctFSD() {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.mesh().view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const SingleStepReaction& r = reaction_;
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    const scalar YFuelStream = 1, YO2OxiStream = scalar(0.23), s = r.s;
    // ft = (s YFuel - (YO2 - YO2OxiStream))/(s YFuelFuelStream + YO2OxiStream).
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const fv::volScalarField& YF = thermo_->Y(r.fuel);
        const fv::volScalarField& YO = thermo_->Y(r.O2);
        const scalar* yf = cells ? YF.internal().data() : YF.boundary().data();
        const scalar* yo = cells ? YO.internal().data() : YO.boundary().data();
        scalar* o = cells ? ft_->internal().data() : ft_->boundary().data();
        parallel_for(
            cells ? nc : nb,
            VELA_LAMBDA(label i) { o[i] = (s * yf[i] - (yo[i] - YO2OxiStream)) / (s * YFuelStream + YO2OxiStream); });
    }
    const auto nft = fv::fvc::grad(*ft_, schemes_.grad("grad(ft)"));
    Array<scalar> mgft(nc), w1(nc), w2(nc), w3(nc);
    {
        const Vec3* g = nft.internal().data();
        const scalar* f = ft_->internal().data();
        scalar* mg = mgft.data();
        scalar* a = w1.data();
        scalar* b = w2.data();
        scalar* v = w3.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                mg[c] = mag(g[c]);
                const scalar fc = f[c] * (scalar(1) - f[c]);
                a[c] = m.V[c] * (fc * mg[c]);
                b[c] = m.V[c] * fc;
                v[c] = m.V[c];
            });
    }
    // dMgft = 1e-3 weightedAverage(ft (1-ft) mgft)/(weightedAverage(ft (1-ft)) + SMALL) + SMALL.
    scalar dMgft;
    {
        const std::vector<scalar> a = w1.toHost(), b = w2.toHost(), vol = w3.toHost();
        double sa = 0, sb = 0, sv = 0;
        for (label c = 0; c < nc; ++c) sa += a[c], sb += b[c], sv += vol[c];
        sa = parallel::sum(static_cast<scalar>(sa)), sb = parallel::sum(static_cast<scalar>(sb)),
        sv = parallel::sum(static_cast<scalar>(sv));
        const double wa = sv > small ? sa / sv : 0, wb = sv > small ? sb / sv : 0;
        dMgft = static_cast<scalar>(1.0e-3 * wa / (wb + small) + small);
    }
    // sigma = (nft & nft) div(U) - (nft & grad(U) & nft), nft = grad(ft)/mgft.
    const fv::volVectorField& U = *U_;
    const fv::volScalarField divU = fv::fvc::div(fv::fvc::flux(U));
    const auto gradU = fv::fvc::grad(U, schemes_.grad("grad(U)"));
    const auto* les = dynamic_cast<const models::KEqn*>(turbulence_.get());
    const fv::volScalarField eps = les->epsilon();
    const fv::volScalarField& kF = *turbulence_->findField("k");
    // relaxation::correct: omega0Sigma, tau and Rc of the total strain.
    Array<scalar> su(nc), sp(nc);
    {
        const Vec3* g = nft.internal().data();
        const Tensor* gu = gradU.internal().data();
        const scalar* dU = divU.internal().data();
        const scalar* ep = eps.internal().data();
        const scalar* k = kF.internal().data();
        const scalar* rho = rho_->internal().data();
        scalar* mg = mgft.data();
        scalar* pu = su.data();
        scalar* pp = sp.data();
        const FsdCoeffs f = fsd_;
        const scalar omegaMin = scalar(1e-4);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                mg[c] += dMgft;
                const Vec3 n = g[c] / mg[c];
                const scalar sigma = dot(n, n) * dU[c] - dot(dot(n, gu[c]), n);
                const scalar sigmaTotal = sigma + (f.alpha * ep[c]) / (k[c] + small);
                scalar omegaInf = 0;
                if (sigmaTotal < f.sigmaExt) {
                    const scalar sg = sigmaTotal > 0 ? sigmaTotal : scalar(0);
                    const scalar v = (scalar(1.0) * f.omega0) * (scalar(1.0) - std::exp(f.eta * sg));
                    omegaInf = v > f.omegaMin ? v : f.omegaMin;
                }
                const scalar tau = f.C * (sigmaTotal < 0 ? -sigmaTotal : sigmaTotal);
                const scalar d = f.omega0 - omegaInf;
                const scalar Rc =
                    (tau * omegaInf * d + (omegaMin * omegaMin) * f.sigmaExt) / (d * d + omegaMin * omegaMin);
                pu[c] = rho[c] * Rc * f.omega0;
                pp[c] = rho[c] * (tau + Rc);
            });
    }
    // ddt(rho, omega) + div(phi, omega) == rho Rc omega0 - SuSp(rho (tau + Rc), omega)
    fv::volScalarField& omega = *fsdOmega_;
    if (fsdTimeIndex_ != time_->timeIndex()) {
        omega.storeOldTime();
        fsdTimeIndex_ = time_->timeIndex();
    }
    {
        fv::fvScalarMatrix eqn =
            fv::fvm::div(*phi_, omega, schemes_.div("div(phi,FSDomega)"), schemes_.grad("grad(FSDomega)"));
        addRhoDdt(eqn, omega);
        eqn += fv::fvm::SuSp(sp, omega);
        addCellSource(eqn, su.data());
        logSolve(eqn.solve(linearSolver(fsdFinal_ ? "FSDomegaFinal" : "FSDomega")));
        const scalar o0 = fsd_.omega0;
        for (int pass = 0; pass < 2; ++pass) {
            scalar* o = pass == 0 ? omega.internal().data() : omega.boundary().data();
            parallel_for(
                pass == 0 ? nc : nb, VELA_LAMBDA(label i) {
                    scalar v = o[i] < o0 ? o[i] : o0;
                    o[i] = v > 0 ? v : scalar(0);
                });
        }
    }
    // omegaFuelBar: the flame-area rate over a beta pdf of ft (variance
    // Cv delta^2 mgft^2, flame thickening from the filter width), then the
    // flamelet progress c of the products and wFuel = mgft pc omegaFuelBar.
    const scalar ftStoich = YO2OxiStream / (s * YFuelStream + YO2OxiStream);
    // productsIndex: v1912 keeps room for two products and takes the first
    // two species marked as products (in specie order; an inert specie on
    // both sides, e.g. N2, counts), writing any further ones past the list.
    label prod[2] = {-1, -1};
    {
        int i = 0;
        for (std::size_t k = 0; k < r.specieProd.size(); ++k)
            if (r.specieProd[k] < 0 && i < 2) prod[i++] = static_cast<label>(k);
    }
    scalar YprodTotal = 0;
    for (label k : prod)
        if (k >= 0) YprodTotal += r.Yprod0[static_cast<std::size_t>(k)];
    {
        const scalar* f = ft_->internal().data();
        const scalar* mg = mgft.data();
        const scalar* om = omega.internal().data();
        const scalar* delta = les->delta().data();
        const scalar* y1 = prod[0] >= 0 ? thermo_->Y(prod[0]).internal().data() : nullptr;
        const scalar* y2 = prod[1] >= 0 ? thermo_->Y(prod[1]).internal().data() : nullptr;
        scalar* w = wFuel_.data();
        const scalar Cv = fsd_.Cv, ftVarMin = fsd_.ftVarMin;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ftVar = Cv * (delta[c] * delta[c]) * (mg[c] * mg[c]);
                const scalar deltaF = delta[c] / scalar(1.5e-3);
                scalar omegaF = deltaF * (scalar(4.0) / scalar(3.0)) + (scalar(2.0) / scalar(3.0));
                omegaF = omegaF > 1 ? omegaF : scalar(1);
                const scalar ftCell = f[c];
                const scalar wid = 2.0 * ((scalar(0.01) * omegaF) * (scalar(0.01) * omegaF));
                scalar ofb = 0;
                if (ftCell > 0 && ftCell < 1) {
                    if (ftVar > ftVarMin) {
                        const scalar deltaFt = scalar(1.0) / scalar(300);
                        scalar a = ftCell * (ftCell * (scalar(1.0) - ftCell) / ftVar - scalar(1.0));
                        a = a > 0 ? a : scalar(0);
                        scalar b = a / ftCell - a;
                        b = b > 0 ? b : scalar(0);
                        scalar pc = 0;
                        for (int i = 1; i < 300; ++i) {
                            const scalar ft = i * deltaFt;
                            pc += std::pow(ft, a - scalar(1.0)) * std::pow(scalar(1.0) - ft, b - scalar(1.0)) * deltaFt;
                        }
                        for (int i = 1; i < 300; ++i) {
                            const scalar ft = i * deltaFt;
                            const scalar dft = ft - ftStoich;
                            ofb += om[c] / omegaF * std::exp(-(dft * dft) / wid) * std::pow(ft, a - scalar(1.0)) *
                                   std::pow(scalar(1.0) - ft, b - scalar(1.0)) * deltaFt;
                        }
                        ofb /= pc > scalar(1e-4) ? pc : scalar(1e-4);
                    } else {
                        const scalar dft = ftCell - ftStoich;
                        ofb = om[c] / omegaF * std::exp(-(dft * dft) / wid);
                    }
                }
                const scalar pc = ftCell < ftStoich ? ftCell * (YprodTotal / ftStoich)
                                                    : (scalar(1.0) - ftCell) * (YprodTotal / (scalar(1.0) - ftStoich));
                scalar products = 0;
                if (y1) products += y1[c];
                if (y2) products += y2[c];
                const scalar pcm = pc > scalar(1e-5) ? pc : scalar(1e-5);
                scalar cc = scalar(1) - products / pcm;
                cc = cc > 0 ? cc : scalar(0);
                scalar pc2 = scalar(5.0) * cc;
                pc2 = pc2 < 1 ? pc2 : scalar(1);
                w[c] = mg[c] * pc2 * ofb;
            });
    }
}

void FireSolver::addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) {
    // == surfaceFilm.Srho(i) + combustion->R(Yi)
    if (film_ && filmSrho_.size() && specie == film_->vapourSpecie()) addFilmSource(eqn, filmSrho_);
    const auto i = static_cast<std::size_t>(specie);
    speciesRateKernel(ctx_->nCells(), ctx_->mesh().view(), wFuel_.data(), reaction_.stoich[i], semiImplicit_,
                      static_cast<scalar>(reaction_.specieProd[i]), thermo_->Y(specie).internal().data(),
                      semiImplicit_ ? fres_[i].data() : nullptr, eqn.ldu().diag().data(), eqn.source().data(),
                      zoneMask_.size() ? zoneMask_.data() : nullptr);
}

void FireSolver::addEnergySource(fv::fvScalarMatrix& E) {
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 evaluate Qdot here, with the new fuel mass fraction;
        // its matrix R(YFuel) updates the fuel's conditions, so the next fuel
        // equation keeps the inflow faces of the flux as it is now.
        if (semiImplicit_) updateQdot();
        thermo_->Y(reaction_.fuel).updateCoeffs();
    }
    // == Qdot (+ surfaceFilm.Sh())
    addCellSource(E, Qdot().internal().data());
    if (filmSh_.size()) addFilmSource(E, filmSh_);
    // OpenFOAM 13's multicomponentFluid with buoyancy: + rho*(U & g).
    if (io::foundationDialect()) addBuoyancyEnergySource(E);
}

void FireSolver::correctPressureFire(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& pRgh = *p_;
    const std::string pName = pRgh.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField& psi = thermo_->psi();

    rhoFromThermo();
    // rAU = 1/A (extrapolated to the boundary), rhorAUf = interpolate(rho*rAU).
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    fv::volScalarField rhorAU = scalarTemp(ctx, "(rho*rAU)");
    product(rhorAU, *rho_, rAU);
    const fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);
    // HbyA = constrainHbyA(rAU*H, U, p_rgh).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }
    // phig = -rhorAUf ghf snGrad(rho) magSf.
    fv::surfaceScalarField phig(ctx, "phig", scalar(0));
    {
        const auto snR = fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(" + rho_->name() + ")"),
                                         schemes_.grad("grad(" + rho_->name() + ")"));
        const scalar* sr = snR.values().data();
        const scalar* rr = rhorAUf.values().data();
        const scalar* gf = ghf_->values().data();
        scalar* pg = phig.values().data();
        parallel_for(
            nf,
            VELA_LAMBDA(label f) { pg[f] = v.active(f) > 0 ? ((-rr[f] * gf[f]) * sr[f]) * mv.magSf[f] : scalar(0); });
    }
    // phiHbyA = (flux(rho*HbyA) + rhorAUf*ddtCorr(rho, U, phi)) + phig.
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        fv::volVectorField rhoHbyA(ctx, "(rho*HbyA)", Vec3{}, "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Vec3* hc = HbyA.internal().data();
        const Vec3* hb = HbyA.boundary().data();
        Vec3* oc = rhoHbyA.internal().data();
        Vec3* ob = rhoHbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * hc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * hb[b]; });
        rhoHbyA.updateGhosts();
        const fv::surfaceScalarField fl = fv::fvc::flux(rhoHbyA);
        const scalar* a = fl.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? a[f] : scalar(0); });
    }
    addRhoDdtCorr(rhorAUf, phiHbyA);
    {
        const scalar* pg = phig.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] += pg[f]; });
    }
    // Update the pressure BCs to ensure flux consistency.
    constrainPressureRho(pRgh, phiHbyA, rhorAUf.values().data() + ni);

    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
    // fvm::ddt(psi, p_rgh) (diag, source), fvc::ddt(psi, rho)*gh and
    // fvc::ddt(psi)*pRef.
    Array<scalar> unused, ddtDiag, ddtSource;
    legacyPressureDdt(unused, ddtDiag, ddtSource);
    // fvc::ddt(psi, rho) and fvc::ddt(psi): Euler, or backward
    // rDt*(c*x - c0*x0 + c00*x00) with x00 the levels' old-old values.
    const DdtCoeffs kPr = ddtCoeffs("ddt(psi,rho)");
    const DdtCoeffs kP = ddtCoeffs("ddt(psi)");
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    if (kPr.backward || kP.backward) {
        psi0_.ensure00();
        rho0_.ensure00();
    }
    const bool bwPr = kPr.backward, bwP = kP.backward;

    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn(pRgh);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* cd = ddtDiag.data();
            const scalar* cs = ddtSource.data();
            const scalar* ps = psi.internal().data();
            const scalar* ps0 = psi0_.c0.data();
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.c0.data();
            const scalar* ps00 = bwPr || bwP ? psi0_.c00.data() : ps0;
            const scalar* r00 = bwPr ? rho0_.c00.data() : r0;
            const scalar* gh = gh_->internal().data();
            const scalar* dv = divPhiHbyA.internal().data();
            const scalar pRef = pRef_;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    const scalar ddtPsiRho =
                        bwPr ? kPr.rDt * (kPr.c * ps[c] * r[c] - kPr.c0 * ps0[c] * r0[c] + kPr.c00 * ps00[c] * r00[c])
                             : kPr.rDt * (ps[c] * r[c] - ps0[c] * r0[c]);
                    const scalar ddtPsi = bwP ? kP.rDt * (kP.c * ps[c] - kP.c0 * ps0[c] + kP.c00 * ps00[c])
                                              : kP.rDt * (ps[c] - ps0[c]);
                    scalar s = cs[c] - V * (ddtPsiRho * gh[c]);
                    s = s - V * (ddtPsi * pRef);
                    s = s - V * dv[c];
                    D[c] = cd[c];
                    S[c] = s;
                });
        }
        pEqn -= fv::fvm::laplacian(rhorAUf, pRgh, lapS, gradP);
        if (filmSrho_.size()) addFilmSource(pEqn, filmSrho_);  // == surfaceFilm.Srho()
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner = o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
        }
        // U = HbyA + rAU*reconstruct((flux + phig)/rhorAUf)
        fv::surfaceScalarField q(ctx, "(flux+phig)/rhorAUf");
        {
            scalar* qo = q.values().data();
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* ra = rhorAUf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) > 0 ? (b[f] + pg[f]) / ra[f] : scalar(0); });
        }
        const auto rec = fv::fvc::reconstruct(q);
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAU.internal().data();
            const Vec3* rc = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    // p = p_rgh + rho gh + pRef
    thermoPressureFromPRgh(pRgh);
    solveContinuity();  // rhoEqn.H
    compressibleContinuityErrors();
    updateK();
    updateDpdt();
}

void FireSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // OpenFOAM 13 stores the previous iterate at the top of the PIMPLE loop,
    // before prePredictor solves rhoEqn (not with SIMPLErho).
    const bool foundationPrev = io::foundationCompressibleForms();
    if (foundationPrev) storePrevIterRho();
    if (!foundationSimpleRho()) solveContinuity();  // rhoEqn.H
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        if (alphatAtPredict_ && alphat_ && (outer == 1 || !d.getOrDefault<bool>("transportPredictionFirst", true)))
            updateAlphat();
        if (!foundationPrev || outer > 1) storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
            updateK();
        }
        fsdFinal_ = final;
        solveSpecies(true, final);                             // YEEqn.H: combustion, species ...
        solveEnergy(final);                                    // ... radiation and the energy
        {
            const std::vector<scalar> T = thermo_->T().internal().toHost();
            scalar mn = 1e300, mx = -1e300;
            for (scalar t : T) mn = std::min(mn, t), mx = std::max(mx, t);
            log_ << "min/max(T) = " << num(parallel::min(mn)) << ", " << num(parallel::max(mx)) << "\n";
        }
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            // OpenFOAM 13's multicomponentFluid: the fluid module's buoyant
            // pressure corrector.
            if (io::foundationDialect())
                correctPressurePRgh(*UEqn, o);
            else
                correctPressureFire(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

void FireSolver::addWriteData(std::vector<io::FieldData>& data) const {
    ReactingSolver::addWriteData(data);
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));  // rho is AUTO_WRITE in fireFoam
    if (fsdOmega_) {                                           // FSD: FSDomega and ft are AUTO_WRITE
        data.push_back(toFieldData(*fsdOmega_, fsdOmegaData_));
        data.push_back(toFieldData(*ft_, dimensions(0, 0, 0)));
    }
}

int FireSolver::run() {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        // (OpenFOAM 13/14: foamRun's adjustDeltaT below is the only limit.)
        if (adjust && !io::foundationDialect()) {
            // setMultiRegionDeltaT.H, then setDeltaT.H.
            const double dt0 = time_->deltaT();
            double diNum = pyrolysis_ ? pyrolysis_->solidRegionDiffNo(dt0) : -1e300;
            if (diNum == -1e300) diNum = 1e-15;
            const double fluid = maxCo / (static_cast<double>(co) + 1e-15);
            // maxDi: the pyrolysis region's (read from controlDict), else
            // controlDict's own (TFactorSolid is then huge: no limit).
            const double maxDi = pyrolysis_ ? pyrolysis_->maxDiff() : c.dict.getOrDefault<double>("maxDi", 10.0);
            const double solid = maxDi / (diNum + 1e-15);
            const double filmF = maxCo / ((film_ ? film_->courantNumber(dt0) : 0.0) + 1e-15);
            time_->setDeltaT(std::min(dt0 * std::min(std::min(fluid, std::min(filmF, solid)), 1.2), maxDeltaT));
        }
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        if (film_) {
            film_->evolve(time_->deltaT(), time_->writeTime());
            updateFilmSources();
        }
        if (pyrolysis_ && solvePyrolysis_) {
            pyrolysis_->setTime(time_->value());
            pyrolysis_->evolve(time_->deltaT());
        }
        if (solvePrimary_) step();
        ++nIterations_;
        if (time_->writeTime()) {
            writeFieldsRho();
            if (pyrolysis_) pyrolysis_->write(time_->value(), time_->timeIndex(), time_->deltaT());
            if (film_) film_->write(time_->value(), time_->timeIndex(), time_->deltaT());
        }
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] {
                writeFieldsRho();
                if (pyrolysis_) pyrolysis_->write(time_->value(), time_->timeIndex(), time_->deltaT());
                if (film_) film_->write(time_->value(), time_->timeIndex(), time_->deltaT());
            }))
            break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
