// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N compressible phases with VOF interfaces (vela/solvers/
// compressible_multiphase_inter.hpp), OpenFOAM compressibleMultiphaseInterFoam
// on a static mesh. The term order follows OpenFOAM's expressions so that
// the round-off of the two codes stays comparable.
#include "vela/solvers/compressible_multiphase_inter.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

fv::volScalarField calculated(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// A value or a dimensioned entry (name dimensions value).
scalar plainValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": missing entry " + key);
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": entry " + key + " has no value");
}

// 1 on the boundary faces where an assignment takes the value, 0 on
// patches that fix it (OpenFOAM's fixedValue ignores assignment).
Array<scalar> assignableFaces(const fv::volScalarField& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.fixesValue() || pf.assignable()) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

}  // namespace

// ============================================================== set-up

CompressibleMultiphaseInterSolver::CompressibleMultiphaseInterSolver(const std::string& caseDir, std::ostream& log)
    : MultiphaseInterSolver(caseDir, log, DeferSetup{}) {
    if (lts_)
        io::refuse("compressibleMultiphaseInterFoamLTS",
                   "local time stepping (localEuler) is not available in compressibleMultiphaseInterFoam");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(rho,T)", "ddt(rho,K)", "ddt(rho)", "ddt(p_rgh)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("compressibleMultiphaseInterFoamDdt",
                       case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                           " must be Euler in compressibleMultiphaseInterFoam cases (others are not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse("compressibleMultiphaseInterFoamFvOptions",
                   "fvOptions: OpenFOAM v1912 compressibleMultiphaseInterFoam does not apply them");
    if (!mrf_->empty())
        io::refuse("compressibleMultiphaseInterFoamMRF",
                   "MRF: OpenFOAM v1912 compressibleMultiphaseInterFoam does not apply it");
    if (turbulenceProps_->simulationType == "twoPhaseTransport")
        io::refuse("compressibleMultiphaseInterFoamTurbulence",
                   "simulationType twoPhaseTransport is not available in compressibleMultiphaseInterFoam");
    readThermo();
    readGravity();
    readMultiphaseControls();
    readPhaseFractions();
    initCompressibleFields();
    updateViscosity();
    // OpenFOAM 13's compressibleMultiphaseVoF does not validate its momentum
    // transport model (the first step uses nut as read).
    createTurbulence(nullptr, !of13_);
    createAlphat();
    if (of13_) momentumSp_ = &contErr_;
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

CompressibleMultiphaseInterSolver::~CompressibleMultiphaseInterSolver() = default;

void CompressibleMultiphaseInterSolver::readThermo() {
    log_ << "Constructing multiphaseMixtureThermo\n\n";
    // OpenFOAM 13 (compressibleMultiphaseVoF) keeps phases and sigmas in
    // constant/phaseProperties and has no pMin.
    const bool foundationLayout = io::foundationDialect() &&
                                  !io::fileExists(case_.constantDir() + "/thermophysicalProperties") &&
                                  io::fileExists(case_.constantDir() + "/phaseProperties");
    const std::string file =
        case_.constantDir() + (foundationLayout ? "/phaseProperties" : "/thermophysicalProperties");
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(tp, file, {});
    const auto names = tp.get<std::vector<std::string>>("phases");
    if (names.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");
    for (const std::string& n : names) {
        Phase ph;
        ph.name = n;
        phases_.push_back(std::move(ph));
    }
    of13_ = foundationLayout;
    pMin_ = foundationLayout ? std::numeric_limits<scalar>::lowest() : plainValue(tp, "pMin");
    readSigmas(tp, file);

    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, Tdata_));
    log_ << "Reading field p\n\n";
    pData_ = case_.readField("p", startTimeName_);
    pStatic_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, pData_));
    ctx_->registry().add(*pStatic_);
    ctx_->registry().add(*T_);
    if (of13_) {
        // OpenFOAM 13 and 14 build each phase's thermo from the case's
        // T.<phase> (its first density comes from it) and only then set it
        // to T; v2412 and v1912 write T.<phase> from T. VelaCFD starts each
        // phase from T, so a T.<phase> that differs is refused.
        for (const Phase& phase : phases_) {
            const std::string& ph = phase.name;
            if (!case_.hasField("T." + ph, startTimeName_)) continue;
            const io::FieldData tp = case_.readField("T." + ph, startTimeName_);
            if (!io::sameValues(tp, Tdata_, static_cast<std::size_t>(ctx_->nCells())))
                io::refuse("compressibleMultiphaseVoF", startTimeName_ + "/T." + ph +
                                         " differs from T: OpenFOAM 13 and 14 start the phase's density from "
                                         "T." + ph + ", VelaCFD starts it from T");
        }
    }
    // Each phase's thermo starts from a copy of T (OpenFOAM writes
    // T.<phase> from T and reads it back), then phaseModel::correct().
    for (const Phase& ph : phases_) {
        thermo::ThermoSettings s = thermo::readThermophysicalProperties(case_, ph.name);
        if (s.type != "heRhoThermo")
            io::refuse("thermophysicalProperties", s.file + ": type " + s.type +
                                                       " is not available for compressibleMultiphaseInterFoam "
                                                       "phases (heRhoThermo)");
        if (s.props.energy != thermo::ThermoProperties::sensibleInternalEnergy)
            io::refuse("thermophysicalProperties",
                       s.file + ": compressibleMultiphaseInterFoam phases need energy sensibleInternalEnergy");
        if (s.multiComponent())
            io::refuse("thermophysicalProperties",
                       s.file + ": multi-component phases are not available in compressibleMultiphaseInterFoam");
        io::FieldData td = Tdata_;
        td.name = "T." + ph.name;
        auto th = std::make_unique<thermo::FluidThermo>(*ctx_, std::move(s), std::move(td), *pStatic_);
        th->setEnergyFrom(*T_);
        th->correct();
        thermos_.push_back(std::move(th));
        // dgdt.<phase> (OpenFOAM 13: vDot.<phase>, cell values only): read
        // if present, else zero.
        const std::string dn = (of13_ ? "vDot." : "dgdt.") + ph.name;
        if (of13_ && case_.hasField(dn, startTimeName_)) {
            const io::FieldData fd = case_.readField(dn, startTimeName_);
            const std::size_t nc = static_cast<std::size_t>(ctx_->nCells());
            std::vector<scalar> h(nc, fd.internal.empty() ? scalar(0) : scalar(fd.internal[0]));
            if (!fd.internalUniform)
                for (std::size_t c = 0; c < nc; ++c) h[c] = static_cast<scalar>(fd.internal[c]);
            auto g = std::make_unique<fv::volScalarField>(calculated(*ctx_, dn));
            g->setInternal(Array<scalar>(h));
            dgdt_.push_back(std::move(g));
        } else if (case_.hasField(dn, startTimeName_)) {
            dgdt_.push_back(
                std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, case_.readField(dn, startTimeName_))));
        } else {
            dgdt_.push_back(std::make_unique<fv::volScalarField>(calculated(*ctx_, dn)));
        }
    }
}

void CompressibleMultiphaseInterSolver::initCompressibleFields() {
    const fv::FvContext& ctx = *ctx_;
    mu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "mu"));
    nu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "(rho*nuEff)"));
    // multiphaseMixtureThermo's constructor: correct().
    correctThermo();

    // rho: read if present, else the mixture's.
    if (case_.hasField("rho", startTimeName_)) {
        rho_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, case_.readField("rho", startTimeName_)));
    } else {
        rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
        updateRho();
    }
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
    ctx_->registry().add(*rhoPhi_);

    makeGh();

    KE_ = std::make_unique<fv::volScalarField>(calculated(ctx, "K"));
    updateKineticEnergy();
    rhoOld_.resize(phases_.size());
}

const fv::volScalarField* CompressibleMultiphaseInterSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == "T") return T_.get();
    if (alphat_ && name == alphat_->name()) return alphat_.get();
    for (const auto& th : thermos_)
        if (name == th->T().name()) return &th->T();
    for (const auto& g : dgdt_)
        if (name == g->name()) return g.get();
    return MultiphaseInterSolver::findExtraScalarField(name);
}

void CompressibleMultiphaseInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    for (const Phase& ph : phases_) data.push_back(toFieldData(*ph.alpha, ph.data));
    data.push_back(toFieldData(*alphas_, dimensions(0, 0, 0), "calculated"));
    data.push_back(toFieldData(*pStatic_, pData_));
    data.push_back(toFieldData(*T_, Tdata_));
    if (alphat_) data.push_back(toFieldData(*alphat_, alphatData_));
    for (const auto& th : thermos_) data.push_back(th->TwriteData());
    for (const auto& g : dgdt_) {
        io::FieldData d = toFieldData(*g, dimensions(0, 0, -1), "calculated");
        if (of13_) {
            // OpenFOAM 13 keeps vDot as a DimensionedField: no boundary.
            d.className = "volScalarField::Internal";
            d.patches.clear();
        }
        data.push_back(std::move(d));
    }
}

// ============================================================== mixture

void CompressibleMultiphaseInterSolver::mixtureRho(Array<scalar>& cells, Array<scalar>& boundary) const {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    cells = Array<scalar>(nc);
    boundary = Array<scalar>(nb);
    scalar* ri = cells.data();
    scalar* rb = boundary.data();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        const fv::volScalarField& r = *thermos_[k]->rhoField();
        const scalar* ai = phases_[k].alpha->internal().data();
        const scalar* ab = phases_[k].alpha->boundary().data();
        const scalar* qi = r.internal().data();
        const scalar* qb = r.boundary().data();
        if (k == 0) {
            parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = ai[i] * qi[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = ab[i] * qb[i]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { ri[i] += ai[i] * qi[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { rb[i] += ab[i] * qb[i]; });
        }
    }
}

void CompressibleMultiphaseInterSolver::updateRho() {
    Array<scalar> c, b;
    mixtureRho(c, b);
    rho_->setInternal(c);  // keeps the ghost slots (coupled patches)
    rho_->boundary() = std::move(b);
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void CompressibleMultiphaseInterSolver::correctThermo() {
    for (auto& th : thermos_) {
        th->setEnergyFrom(*T_);
        th->correct();
    }
    mixtureMu();
}

void CompressibleMultiphaseInterSolver::mixtureMu() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* mi = mu_->internal().data();
    scalar* mb = mu_->boundary().data();
    for (std::size_t k = 0; k < phases_.size(); ++k) {
        const scalar* ai = phases_[k].alpha->internal().data();
        const scalar* ab = phases_[k].alpha->boundary().data();
        const scalar* qi = thermos_[k]->mu().internal().data();
        const scalar* qb = thermos_[k]->mu().boundary().data();
        if (k == 0) {
            parallel_for(nc, VELA_LAMBDA(label i) { mi[i] = ai[i] * qi[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = ab[i] * qb[i]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { mi[i] += ai[i] * qi[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { mb[i] += ab[i] * qb[i]; });
        }
    }
    if (ctx_->nGhosts() > 0) mu_->updateGhosts();
}

void CompressibleMultiphaseInterSolver::updateViscosity() {
    // CompressibleTurbulenceModel::nu() = mixture mu/rho.
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* mi = mu_->internal().data();
    const scalar* mb = mu_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ni[i] = mi[i] / ri[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { nbv[i] = mb[i] / rb[i]; });
    if (ctx_->nGhosts() > 0) nu_->updateGhosts();
}

void CompressibleMultiphaseInterSolver::updateKineticEnergy() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const Vec3* ui = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    scalar* ki = KE_->internal().data();
    scalar* kb = KE_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { ki[i] = scalar(0.5) * dot(ui[i], ui[i]); });
    parallel_for(nb, VELA_LAMBDA(label i) { kb[i] = scalar(0.5) * dot(ub[i], ub[i]); });
    if (ctx_->nGhosts() > 0) KE_->updateGhosts();
}

void CompressibleMultiphaseInterSolver::solveContinuity() {
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)), diagonal: rho = source/diag.
    const fv::FvView v = ctx_->view();
    const auto d = fv::fvc::div(*rhoPhi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* di = d.internal().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar diag = rDt * V;
            scalar src = rDt * r0[c] * V;
            src -= V * di[c];
            r[c] = src / diag;
        });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
    log_ << "diagonal:  Solving for rho, Initial residual = 0, Final residual = 0, No Iterations 0\n";
}

void CompressibleMultiphaseInterSolver::continuityError() {
    const label nc = ctx_->nCells();
    const auto d = fv::fvc::div(*rhoPhi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    contErr_ = Array<scalar>(nc);
    scalar* o = contErr_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* di = d.internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (r[c] - r0[c]) + di[c]; });
}

// ============================================================== alpha

void CompressibleMultiphaseInterSolver::phaseAlphaSources(label i, const Array<scalar>& divU, Array<scalar>& Sp,
                                                          Array<scalar>& Su) const {
    const label nc = ctx_->nCells();
    Sp = Array<scalar>(nc);
    Su = Array<scalar>(nc);
    scalar* sp = Sp.data();
    scalar* su = Su.data();
    const scalar* du = divU.data();
    const scalar* a = phases_[static_cast<std::size_t>(i)].alpha->internal().data();
    const scalar* g = dgdt_[static_cast<std::size_t>(i)]->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar p = 0;
            scalar u = du[c] * minS(a[c], scalar(1));
            if (g[c] < 0 && a[c] > 0) {
                p += g[c] * a[c];
                u -= g[c] * a[c];
            } else if (g[c] > 0 && a[c] < 1) {
                p -= g[c] * (scalar(1) - a[c]);
            }
            sp[c] = p;
            su[c] = u;
        });
    for (std::size_t j = 0; j < phases_.size(); ++j) {
        if (static_cast<label>(j) == i) continue;
        const scalar* a2 = phases_[j].alpha->internal().data();
        const scalar* g2 = dgdt_[j]->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (g2[c] > 0 && a2[c] < 1) {
                    sp[c] -= g2[c] * (scalar(1) - a2[c]);
                    su[c] += g2[c] * a[c];
                } else if (g2[c] < 0 && a2[c] > 0) {
                    sp[c] += g2[c] * a2[c];
                }
            });
    }
}

void CompressibleMultiphaseInterSolver::solveAlphas(scalar dt) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const label n = nPhases();
    const scalar rDt = scalar(1) / dt;
    std::vector<fv::surfaceScalarField> corrs = limitedCorrections(dt);

    Array<scalar> sumI(nc);
    scalar* si = sumI.data();
    parallel_for(nc, VELA_LAMBDA(label c) { si[c] = 0; });
    scalar* rp = rhoPhi_->values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { rp[f] = 0; });
    const Array<scalar> divU = fv::fvc::div(*phi_).internal().clone();
    for (label i = 0; i < n; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        fv::surfaceScalarField& ap = corrs[static_cast<std::size_t>(i)];
        addUpwindFlux(i, ap);
        Array<scalar> Sp, Su;
        phaseAlphaSources(i, divU, Sp, Su);
        fv::mules::explicitUpdate(ai, pi.old, rDt, ap, Sp.data(), Su.data());
        // rhoPhi += interpolate(rho_i) alphaPhi_i
        const auto rf = fv::fvc::interpolate(*thermos_[static_cast<std::size_t>(i)]->rhoField());
        const scalar* r = rf.values().data();
        const scalar* a = ap.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) rp[f] += r[f] * a[f];
            });
        const scalar* x = ai.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { si[c] += x[c]; });
    }
    logPhaseFractions(sumI);
    if (of13_) {
        // OpenFOAM 13: alpha += alpha (1 - sumAlpha) against drift (boundary
        // faces too, except where a fixed value ignores the assignment).
        const label nb = ctx.nBoundaryFaces();
        Array<scalar> sumB(nb);
        scalar* sb = sumB.data();
        parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
        for (const Phase& ph : phases_) {
            const scalar* xb = ph.alpha->boundary().data();
            parallel_for(nb, VELA_LAMBDA(label b) { sb[b] += xb[b]; });
        }
        for (Phase& ph : phases_) {
            fv::volScalarField& ai = *ph.alpha;
            if (ph.updatable.size() != nb) ph.updatable = assignableFaces(ai);
            const scalar* u = ph.updatable.data();
            scalar* x = ai.internal().data();
            scalar* xb = ai.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { x[c] += x[c] * (scalar(1) - si[c]); });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] += xb[b] * (scalar(1) - sb[b]);
                });
            if (ctx.nGhosts() > 0) ai.updateGhosts();
        }
    }
    calcAlphas();
}

// ============================================================== energy

void CompressibleMultiphaseInterSolver::solveTemperature(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& T = *T_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // mixture.alphaEff(mut) = sum_i alpha_i alphaEff_i(mut), mut = rho nut
    // (laminar: no mut).
    const fv::volScalarField* nut = turbulence_->findField("nut");
    std::unique_ptr<fv::volScalarField> mut;
    if (nut) {
        mut = std::make_unique<fv::volScalarField>(calculated(ctx, "mut"));
        scalar* oi = mut->internal().data();
        scalar* ob = mut->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* ti = nut->internal().data();
        const scalar* tb = nut->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = ri[i] * ti[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rb[i] * tb[i]; });
        if (ctx.nGhosts() > 0) mut->updateGhosts();
    }
    fv::volScalarField alphaEff = calculated(ctx, "alphaEff");
    Array<scalar> rCv(nc);
    {
        scalar* oi = alphaEff.internal().data();
        scalar* ob = alphaEff.boundary().data();
        scalar* rc = rCv.data();
        for (std::size_t k = 0; k < phases_.size(); ++k) {
            const fv::volScalarField e = mut ? thermos_[k]->alphaEff(*mut) : thermos_[k]->alphahe();
            Array<scalar> cv, cvb;
            thermos_[k]->Cv(cv, cvb);
            const scalar* a = phases_[k].alpha->internal().data();
            const scalar* ab = phases_[k].alpha->boundary().data();
            const scalar* ei = e.internal().data();
            const scalar* eb = e.boundary().data();
            const scalar* c = cv.data();
            if (k == 0) {
                parallel_for(
                    nc, VELA_LAMBDA(label i) {
                        oi[i] = a[i] * ei[i];
                        rc[i] = a[i] / c[i];
                    });
                parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = ab[i] * eb[i]; });
            } else {
                parallel_for(
                    nc, VELA_LAMBDA(label i) {
                        oi[i] += a[i] * ei[i];
                        rc[i] += a[i] / c[i];
                    });
                parallel_for(nb, VELA_LAMBDA(label i) { ob[i] += ab[i] * eb[i]; });
            }
        }
        if (ctx.nGhosts() > 0) alphaEff.updateGhosts();
    }
    // div(phi, p) and div(rhoPhi, K).
    const auto divUp = fv::fvc::div(*phi_, *pStatic_, schemes_.div("div(phi,p)"));
    const auto divK = fv::fvc::div(*rhoPhi_, *KE_, schemes_.div("div(rhoPhi,K)"));

    const fv::GradScheme gs = schemes_.grad("grad(T)");
    fv::fvScalarMatrix M = fv::fvm::div(*rhoPhi_, T, schemes_.div("div(rhoPhi,T)"), gs);
    {
        // fvm::ddt(rho, T)
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* t0 = Told_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] += rDt * r[c] * V;
                S[c] += rDt * r0[c] * t0[c] * V;
            });
    }
    if (of13_) {
        // OpenFOAM 13: - fvm::Sp(contErr, T)
        scalar* D = M.ldu().diag().data();
        const scalar* ce = contErr_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] -= v.m.V[c] * ce[c]; });
    }
    {
        fv::fvScalarMatrix L = fv::fvm::laplacian(alphaEff, T, schemes_.laplacian("laplacian(alphaEff,T)"), gs);
        M -= L;
    }
    {
        // + (div(phi, p) + ddt(rho, K) + div(rhoPhi, K)) rCv
        scalar* S = M.source().data();
        const scalar* du = divUp.internal().data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* k = KE_->internal().data();
        const scalar* k0 = KEold_.data();
        const scalar* dk = divK.internal().data();
        const scalar* rc = rCv.data();
        const scalar* ce = of13_ ? contErr_.data() : nullptr;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ddtK = rDt * (r[c] * k[c] - r0[c] * k0[c]);
                scalar x;
                if (ce) {
                    // OpenFOAM 13: div(phi, p) + (ddt(rho, K) + div(rhoPhi, K)) - contErr K
                    x = du[c] + (ddtK + dk[c]);
                    x = x - ce[c] * k[c];
                } else {
                    x = (du[c] + ddtK) + dk[c];
                }
                S[c] -= v.m.V[c] * (x * rc[c]);
            });
    }
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", T.name(), finalIter);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    logSolve(M.solve(linearSolver(finalIter ? "TFinal" : "T")));
    T.correctBoundaryConditions();
    correctThermo();
    // OpenFOAM 13: mixture.correct() follows, so the pressure corrector
    // sees rho = sum_i alpha_i rho_i at the new temperature.
    if (of13_) updateRho();
    profileMark("energy");
}

// ============================================================== pressure

void CompressibleMultiphaseInterSolver::phaseCompressibility(label i, Array<scalar>& diag, Array<scalar>& source) {
    // fvc::ddt(rho_i) + psi_i correction(fvm::ddt(p_rgh)) + fvc::div(phi, rho_i)
    //   - fvc::Sp(fvc::div(phi), rho_i)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const std::size_t k = static_cast<std::size_t>(i);
    const thermo::FluidThermo& th = *thermos_[k];
    const fv::volScalarField& rho = *th.rhoField();
    const auto divPhiRho = fv::fvc::div(
        *phi_, rho, schemes_.div("div(phi," + std::string(of13_ ? "rho." : "thermo:rho.") + phases_[k].name + ")"));
    const auto divPhi = fv::fvc::div(*phi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    scalar* D = diag.data();
    scalar* S = source.data();
    const scalar* r = rho.internal().data();
    const scalar* r0 = rhoOld_[k].data();
    const scalar* ps = th.psi().internal().data();
    const scalar* p = p_->internal().data();
    const scalar* p0 = pRghOld_.data();
    const scalar* dpr = divPhiRho.internal().data();
    const scalar* dp = divPhi.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            // correction(fvm::ddt(p_rgh)) = M - (M & p_rgh).
            const scalar d0 = rDt * V;
            const scalar s0 = rDt * p0[c] * V;
            const scalar Mphi = (-d0 * p[c] + s0) / (-V);
            const scalar s1 = s0 + V * Mphi;
            const scalar ddtR = rDt * (r[c] - r0[c]);
            scalar s = ps[c] * s1;
            s -= V * ddtR;
            s -= V * dpr[c];
            s += V * (dp[c] * r[c]);
            D[c] = ps[c] * d0;
            S[c] = s;
        });
}

void CompressibleMultiphaseInterSolver::correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const label nIntF = v.m.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const std::size_t n = phases_.size();

    PRghFluxes fx = pRghFluxes(UEqn, o);
    const fv::volScalarField& rAU = *fx.rAU;
    const fv::surfaceScalarField& rAUf = *fx.rAUf;
    const fv::volVectorField& HbyA = *fx.HbyA;
    const fv::surfaceScalarField& phiHbyA = *fx.phiHbyA;
    const fv::surfaceScalarField& phig = *fx.phig;

    std::vector<Array<scalar>> dc(n), sc(n);
    for (std::size_t k = 0; k < n; ++k) phaseCompressibility(static_cast<label>(k), dc[k], sc[k]);

    // OpenFOAM 13 builds the compressibility matrices (fvm::ddt(p_rgh))
    // before it stores p_rgh_0, and that updates the conditions that set
    // their value from U, phi or rho (prghTotalPressure). In the first
    // corrector of a run the conditions still count as updated from their
    // construction.
    if (of13_) {
        if (of13PrghStarted_) p.correctBoundaryConditions();
        of13PrghStarted_ = true;
    }
    // p_rgh as it stands (OpenFOAM's p_rgh_0).
    const Array<scalar> pRgh0 = p.internal().clone();
    const Array<scalar> pRgh0B = p.boundary().clone();

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
        M.negate();
        {
            scalar* S = M.source().data();
            const scalar* dv = divPhiHbyA.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * dv[c]; });
        }
        // p_rghEqnComp = sum_i (max(alpha_i, 0)/rho_i) comps_i, added in
        // front of the incompressible part.
        Array<scalar> cd(nc), cs(nc);
        for (std::size_t k = 0; k < n; ++k) {
            scalar* od = cd.data();
            scalar* os = cs.data();
            const scalar* a = phases_[k].alpha->internal().data();
            const scalar* r = thermos_[k]->rhoField()->internal().data();
            const scalar* d = dc[k].data();
            const scalar* s = sc[k].data();
            const bool first = k == 0;
            if (first) {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar f = maxS(a[c], scalar(0)) / r[c];
                        od[c] = f * d[c];
                        os[c] = f * s[c];
                    });
            } else {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar f = maxS(a[c], scalar(0)) / r[c];
                        od[c] += f * d[c];
                        os[c] += f * s[c];
                    });
            }
        }
        {
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* a = cd.data();
            const scalar* b = cs.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    D[c] = a[c] + D[c];
                    S[c] = b[c] + S[c];
                });
        }
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner = o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;

        // dgdt_i = pos0(alpha_i) (comps_i & p_rgh)/rho_i; the boundary takes
        // the owner cell's (comps_i & p_rgh) (extrapolatedCalculated).
        for (std::size_t k = 0; k < n; ++k) {
            fv::volScalarField& g = *dgdt_[k];
            Array<scalar> m(nc);
            scalar* mo = m.data();
            const scalar* d = dc[k].data();
            const scalar* s = sc[k].data();
            const scalar* pp = p.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { mo[c] = (-d[c] * pp[c] + s[c]) / (-v.m.V[c]); });
            const scalar* a = phases_[k].alpha->internal().data();
            const scalar* ab = phases_[k].alpha->boundary().data();
            const scalar* r = thermos_[k]->rhoField()->internal().data();
            const scalar* rb = thermos_[k]->rhoField()->boundary().data();
            scalar* gi = g.internal().data();
            scalar* gb = g.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = (a[c] >= 0 ? scalar(1) : scalar(0)) * mo[c] / r[c]; });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const label f = nIntF + b;
                    gb[b] =
                        v.active(f) != 0 ? (ab[b] >= 0 ? scalar(1) : scalar(0)) * mo[v.m.owner[f]] / rb[b] : scalar(0);
                });
        }
        // phi = phiHbyA + flux; U = HbyA + rAU reconstruct((phig + flux)/rAUf)
        const auto fl = M.flux();
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0); });
        }
        fv::surfaceScalarField q(ctx, "(phig+flux)/rAUf");
        {
            scalar* qo = q.values().data();
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* ra = rAUf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) != 0 ? (pg[f] + b[f]) / ra[f] : scalar(0); });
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
    }

    // p = max(p_rgh + mixture.rho() gh, pMin)
    if (pAssignable_.empty()) pAssignable_ = assignableFaces(p);
    if (pStaticAssignable_.empty()) pStaticAssignable_ = assignableFaces(*pStatic_);
    {
        Array<scalar> mr, mrb;
        mixtureRho(mr, mrb);
        const scalar pMin = pMin_;
        const scalar* ri = mr.data();
        const scalar* rb = mrb.data();
        const scalar* gi = gh_->internal().data();
        const scalar* gb = gh_->boundary().data();
        const scalar* pi = p.internal().data();
        const scalar* pb = p.boundary().data();
        scalar* si = pStatic_->internal().data();
        scalar* sb = pStatic_->boundary().data();
        const scalar* am = pStaticAssignable_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { si[c] = maxS(pi[c] + ri[c] * gi[c], pMin); });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (am[b] != 0) sb[b] = maxS(pb[b] + rb[b] * gb[b], pMin);
            });
        if (ctx.nGhosts() > 0) pStatic_->updateGhosts();
    }
    // mixture.correctRho(p_rgh - p_rgh_0): rho_i += psi_i dp.
    for (auto& th : thermos_) {
        Array<scalar> di(nc), db(nb);
        scalar* oc = di.data();
        scalar* ob = db.data();
        const scalar* psc = th->psi().internal().data();
        const scalar* psb = th->psi().boundary().data();
        const scalar* pi = p.internal().data();
        const scalar* pb = p.boundary().data();
        const scalar* qi = pRgh0.data();
        const scalar* qb = pRgh0B.data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
        th->correctRho(di, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
    }
    updateRho();
    // p_rgh = p - rho gh
    {
        scalar* pi = p.internal().data();
        scalar* pb = p.boundary().data();
        const scalar* si = pStatic_->internal().data();
        const scalar* sb = pStatic_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* gi = gh_->internal().data();
        const scalar* gb = gh_->boundary().data();
        const scalar* am = pAssignable_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = si[c] - ri[c] * gi[c]; });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                if (am[b] != 0) pb[b] = sb[b] - rb[b] * gb[b];
            });
        p.correctBoundaryConditions();
    }
    updateKineticEnergy();
}

void CompressibleMultiphaseInterSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    const fv::FvView v = ctx_->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            D[c] += rDt * r[c] * V;
            S[c] += rDt * r0[c] * f0[c] * V;
        });
}

void CompressibleMultiphaseInterSolver::createAlphat() {
    const fv::FvContext& ctx = *ctx_;
    if (!turbulence_->findField("nut")) return;
    log_ << "Reading field alphat\n\n";
    alphatData_ = case_.readField("alphat", startTimeName_);
    alphat_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alphatData_));
    double prt = 1.0;
    turbulenceProps_->coeffs.readIfPresent("Prt", prt);
    Prt_ = static_cast<scalar>(prt);
    std::vector<scalar> wallPrt(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
    for (label i = 0; i < alphat_->nPatches(); ++i) {
        const io::PatchFieldData& pd = alphatData_.patches[static_cast<std::size_t>(i)];
        if (pd.type == "compressible::alphatWallFunction") {
            const scalar prtw = static_cast<scalar>(pd.dict.getOrDefault<double>("Prt", 0.85));
            const fv::PatchField<scalar>& pf = alphat_->patchField(i);
            for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = prtw;
        } else if (pd.type.find("alphat") != std::string::npos) {
            io::refuse("bc", "alphat patch " + ctx.patches()[i].name + ": " + pd.type +
                                 " is not implemented in compressibleMultiphaseInterFoam cases "
                                 "(compressible::alphatWallFunction is)");
        }
    }
    alphatWallPrt_.assign(wallPrt);
    updateAlphat();
}

void CompressibleMultiphaseInterSolver::updateAlphat() {
    const fv::volScalarField& nut = *turbulence_->findField("nut");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar Prt = Prt_;
    const scalar* rc = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* tc = nut.internal().data();
    const scalar* tb = nut.boundary().data();
    const scalar* wp = alphatWallPrt_.data();
    scalar* ac = alphat_->internal().data();
    scalar* ab = alphat_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = rc[c] * tc[c] / Prt; });
    parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = rb[b] * tb[b] / (wp[b] > 0 ? wp[b] : Prt); });
    for (label i = 0; i < alphat_->nPatches(); ++i) models::EddyViscosity::fixAlphatPatchValues(*alphat_, i);
    alphat_->correctBoundaryConditions();
}

// ============================================================== time step

void CompressibleMultiphaseInterSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    ++stepCount_;
    const bool first = stepCount_ == 1;
    rho0_ = rho_->internal().clone();
    Told_ = T_->internal().clone();
    KEold_ = KE_->internal().clone();
    pRghOld_ = p_->internal().clone();
    if (!first)
        for (std::size_t k = 0; k < thermos_.size(); ++k) rhoOld_[k] = thermos_[k]->rhoField()->internal().clone();
    for (auto& th : thermos_) th->storeOldTimes();

    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.adjustPhi = false;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    std::vector<Array<scalar>> stepOld;
    for (const Phase& ph : phases_) stepOld.push_back(ph.alpha->internal().clone());
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        for (std::size_t k = 0; k < phases_.size(); ++k) phases_[k].old = stepOld[k].clone();
        solveMixture();
        if (of13_) {
            // OpenFOAM 13: rho = sum alpha_i rho_i (mixture.correct), its old
            // level made when first asked for (contErr, the run's first
            // step), contErr = ddt(rho) + div(rhoPhi).
            updateRho();
            mixtureMu();
            if (first && outer == 1) rho0_ = rho_->internal().clone();
            continuityError();
        } else {
            solveContinuity();
        }
        updateViscosity();
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
            updateKineticEnergy();
        }
        // OpenFOAM stores the old K and the phases' old densities where they
        // are first asked for: in the first time step after the momentum
        // predictor (K) and the temperature equation (rho_i).
        if (first && outer == 1) KEold_ = KE_->internal().clone();
        solveTemperature(final);
        if (first && outer == 1)
            for (std::size_t k = 0; k < thermos_.size(); ++k) rhoOld_[k] = thermos_[k]->rhoField()->internal().clone();
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressure(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            updateViscosity();
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            if (alphat_) updateAlphat();
            profileMark("turbulence");
        }
    }
}

}  // namespace vela::solvers
