// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Condensation and evaporation in a VOF two-phase flow
// (vela/solvers/inter_condensating_evaporating.hpp), OpenFOAM
// interCondensatingEvaporatingFoam on a static mesh. The term order follows
// OpenFOAM's expressions so that the round-off of the two codes stays
// comparable.
#include "vela/solvers/inter_condensating_evaporating.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "../fv/iso_cell_cut.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar limit01(scalar a) { return minS(maxS(a, scalar(0)), scalar(1)); }

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or
// "x x [dims] 1;".
scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

void readCaseDict(const std::string& file, const std::string& caseDir, io::Dictionary& d) {
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    d = io::readDictionary(file, po);
    io::notices().watch(d, file, {});
}

}  // namespace

// ============================================================== set-up

InterCondensatingEvaporatingSolver::InterCondensatingEvaporatingSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, DeferSetup{}) {
    const std::string app = "interCondensatingEvaporatingFoam";
    if (lts_) io::refuse(app + "LTS", "local time stepping (localEuler) is not available in " + app + " cases");
    for (const char* term : {"ddt(alpha)", "ddt(rho,U)", "ddt(U)", "ddt(rho)", "ddt(rhoCp,T)", "ddt(rhoCp)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse(app + "Ddt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term + " must be Euler in " +
                                        app + " cases (the other schemes are not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse(app + "FvOptions", "fvOptions in " + app +
                                          " cases are not implemented yet (OpenFOAM applies only their velocity "
                                          "corrections there)");
    readProperties();
    readThermo();
    // interPhaseChangeFoam's alpha equation.
    alphaApplyPrevCorr_ = false;
    scAlpha_ = 0;
    alphaSourceForm_ = AlphaSourceForm::phaseChange;
    zeroBoundaryPhic_ = false;
    // v1912 limits the time step by the Courant number only; v2412 also by
    // the interface Courant number (alphaCourantNo.H, maxAlphaCo, which its
    // tutorial adds and v1912's lacks).
    alphaCourantControl_ = case_.control().dict.found("maxAlphaCo");
    initFields();
    // Neither the mixture viscosity nor the interface (normal, curvature)
    // is corrected after the start-up: v1912 calls neither
    // incompressibleTwoPhaseMixture::correct() nor interface.correct().
    mixtureEnabled_ = false;
    // The solver's v2006 rewrite (interCondensatingEvaporatingFoam.C, TEqn.H,
    // twoPhaseMixtureEThermo and constant are unchanged in their maths up to
    // v2412).
    v2412_ = io::esiSince(2006);
    const fv::FvContext& ctx = *ctx_;

    // rho: read if present, else alpha1 rho1 + alpha2 rho2 (initFields).
    if (case_.hasField("rho", startTimeName_)) {
        rhoData_ = case_.readField("rho", startTimeName_);
        const auto r = makeVolField<scalar>(ctx, rhoData_);
        rho_->setInternal(r.internalToHost());
        rho_->boundary().assign(r.boundaryToHost());
        rho0_ = rho_->internal().clone();
    }

    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
    ctx_->registry().add(*T_);
    T0_ = T_->internal().clone();

    // A p_rgh without a fixed level (a closed vessel): v1912 shifts the p
    // read from the case to pRefValue, but with phase change the pressure
    // equation of a closed domain has no solution (the phases are
    // incompressible), so such cases are refused.
    if (p_->needReference())
        io::refuse(app + "Closed", "p_rgh has no fixed value on any patch: " + app +
                                       " needs an open boundary (incompressible phases cannot change volume in a "
                                       "closed vessel)");

    momentumSp_ = &contErr_;
    startTimeIndex_ = time_->timeIndex();
    createTurbulence();

    // kappaEff = kappa (the start value, replaced in TEqn) and rhoCp =
    // rho cp, whose old level the first TEqn uses.
    rhoCp_ = std::make_unique<fv::volScalarField>(ctx, "rhoCp", scalar(0), "calculated");
    kappaEff_ = std::make_unique<fv::volScalarField>(ctx, "kappaEff", scalar(0), "calculated");
    initRhoCp();
    rhoCp0_ = rhoCp_->internal().clone();

    if (heatResistance_) {
        // The model's constructor calls correct().
        const PolyMesh& pm = polyMeshRef();
        pointInterp_ = std::make_unique<functionObjects::CellPointInterpolation>(pm);
        cellFaces_.assign(static_cast<std::size_t>(pm.nCells), {});
        for (label f = 0; f < pm.nFaces(); ++f)
            cellFaces_[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < pm.nInternalFaces(); ++f)
            cellFaces_[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        // D = spread / sqr(gAverage(nonOrthDeltaCoeffs)) over the internal
        // faces.
        const MeshGeometry& geo = pointInterp_->geometry();
        scalar sum = 0;
        const label ni = pm.nInternalFaces();
        for (label f = 0; f < ni; ++f) {
            const std::size_t fi = static_cast<std::size_t>(f);
            const Vec3 n = geo.faceAreas[fi] / mag(geo.faceAreas[fi]);
            const Vec3 d = geo.cellCentres[static_cast<std::size_t>(pm.neighbour[fi])] -
                           geo.cellCentres[static_cast<std::size_t>(pm.owner[fi])];
            sum += scalar(1) / std::max(dot(n, d), scalar(0.05) * mag(d));
        }
        const scalar avg = ni > 0 ? sum / static_cast<scalar>(ni) : scalar(0);
        spreadD_ = spread_ / (avg * avg);
        const label nc = ctx.nCells();
        for (Array<scalar>* a : {&interfaceArea_, &mDotc_, &mDote_, &mDotcSpread_, &mDoteSpread_})
            *a = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)));
        correctHeatResistance(false);
    }
    // v2412 builds this solver on a dynamic mesh and runs initCorrectPhi.H:
    // on a static mesh (correctPhi off) the read flux is made divergence
    // free once (CorrectPhi with rAUf = 1). It matters on a restart, whose
    // phi carries the phase-change divergence. v1912 has no such step.
    if (v2412_) correctPhiInitial();

    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

InterCondensatingEvaporatingSolver::~InterCondensatingEvaporatingSolver() = default;

void InterCondensatingEvaporatingSolver::readThermo() {
    const io::Dictionary& tp = *transportDict_;
    const std::string tpFile = case_.dir() + "/constant/transportProperties";
    // thermoIncompressibleTwoPhaseMixture: kappa, Cp, Cv and hf per phase.
    scalar hf1 = 0, hf2 = 0;
    const auto readPhase = [&](const std::string& name, scalar& kappa, scalar& Cp, scalar& hf) {
        const io::Dictionary* d = tp.findDict(name);
        if (!d) throw std::runtime_error(tpFile + ": no dictionary for phase " + name);
        kappa = entryValue(*d, "kappa");
        Cp = entryValue(*d, "Cp");
        (void)entryValue(*d, "Cv");  // read by OpenFOAM, used only by e (never solved)
        hf = entryValue(*d, "hf");
    };
    readPhase(phase1_, kappa1_, Cp1_, hf1);
    readPhase(phase2_, kappa2_, Cp2_, hf2);
    hc_ = hf2 - hf1;
    Prt_ = entryValue(tp, "Prt");

    log_ << "Reading thermophysicalProperties\n\n";
    static thread_local io::Dictionary thermo;  // kept alive for the unread-keyword scan
    readCaseDict(case_.constantDir() + "/thermophysicalProperties", case_.dir(), thermo);
    const io::Dictionary& th = thermo;
    TSat_ = entryValue(th, "TSat");
    // basicThermo's switches; neither changes this solver.
    for (const char* k : {"pDivU", "dpdt"})
        if (const io::Entry* e = th.findEntry(k)) e->markUsed();

    log_ << "Creating temperaturePhaseChangeTwoPhaseMixture\n";
    static thread_local io::Dictionary pc;
    const std::string pcFile = case_.constantDir() + "/phaseChangeProperties";
    readCaseDict(pcFile, case_.dir(), pc);
    const io::Dictionary& pcd = pc;
    const std::string type = pcd.get<std::string>("phaseChangeTwoPhaseModel");
    const bool v2412 = io::esiSince(2006);
    // interfaceHeatResistance (from v2006) changed its mass rates in v2112
    // (max(T - TSat, T0), no wall interface area) and v2206 (|L|, no
    // condensation limit): Vela has v2206's form.
    if (type == "interfaceHeatResistance" && v2412 && !io::esiSince(2206))
        io::refuse("phaseChangeTwoPhaseModel",
                   pcFile +
                       ": interfaceHeatResistance of OpenFOAM releases before v2206 (other mass-rate limits) "
                       "is not implemented; Vela has the form of v2206 and later");
    if (type == "interfaceHeatResistance" && v2412) {
        // v2412: R and spread from interfaceHeatResistanceCoeffs if present,
        // else from the top level (optionalSubDict).
        log_ << "Selecting phaseChange model " << type << "\n";
        const io::Dictionary* cd = pcd.findDict(type + "Coeffs");
        const io::Dictionary& c = cd ? *cd : pcd;
        R_ = entryValue(c, "R");
        spread_ = entryValue(c, "spread");
        heatResistance_ = true;
        if (parallel::nRanks() > 1)
            io::refuse("phaseChangeTwoPhaseModel",
                       pcFile + ": " + type + " in decomposed runs is not implemented yet (serial only)");
        return;
    }
    if (type != "constant")
        io::refuse("phaseChangeTwoPhaseModel",
                   pcFile + ": phase change model " + type + " is not implemented (constant" +
                       (v2412 ? std::string(" and interfaceHeatResistance") : std::string(" only, as v1912")) + ")");
    log_ << "Selecting phaseChange model " << type << "\n";
    const io::Dictionary* cd = pcd.findDict(type + "Coeffs");
    if (!cd) throw std::runtime_error(pcFile + ": " + type + "Coeffs not found");
    coeffC_ = entryValue(*cd, "coeffC");
    coeffE_ = entryValue(*cd, "coeffE");
}

const fv::volScalarField* InterCondensatingEvaporatingSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == T_->name()) return T_.get();
    return InterSolver::findExtraScalarField(name);
}

void InterCondensatingEvaporatingSolver::mDotFields(fv::volScalarField& c, fv::volScalarField& e) const {
    // mDotC = coeffC rho2 clamp(alpha2) max(TSat - T, 0), mDotE = coeffE rho1
    // clamp(alpha1) max(T - TSat, 0), boundary values from the boundary
    // fields.
    const scalar kc = coeffC_ * rho2_, ke = coeffE_ * rho1_, Ts = TSat_;
    for (int part = 0; part < 2; ++part) {
        const bool cells = part == 0;
        const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
        const scalar* a1 = cells ? alpha1_->internal().data() : alpha1_->boundary().data();
        const scalar* a2 = cells ? alpha2_->internal().data() : alpha2_->boundary().data();
        const scalar* Tc = cells ? T_->internal().data() : T_->boundary().data();
        scalar* co = cells ? c.internal().data() : c.boundary().data();
        scalar* eo = cells ? e.internal().data() : e.boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                co[i] = (kc * limit01(a2[i])) * maxS(Ts - Tc[i], scalar(0));
                eo[i] = (ke * limit01(a1[i])) * maxS(Tc[i] - Ts, scalar(0));
            });
    }
}

void InterCondensatingEvaporatingSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    if (heatResistance_) {
        // interfaceHeatResistance writes interfaceArea, mDotc and mDote.
        const std::pair<const char*, const Array<scalar>*> fs[] = {
            {"interfaceArea", &interfaceArea_}, {"mDotc", &mDotc_}, {"mDote", &mDote_}};
        for (const auto& [name, a] : fs) {
            fv::volScalarField f(*ctx_, name, scalar(0), "calculated");
            f.internal().assign(a->toHost());
            const bool area = std::string(name) == "interfaceArea";
            data.push_back(toFieldData(f, area ? dimensions(0, -1, 0) : dimensions(1, -3, -1), "calculated"));
        }
    } else if (v2412_) {
        // v2412's constant model writes mDotC and mDotE at write times.
        fv::volScalarField c(*ctx_, "mDotC", scalar(0), "calculated");
        fv::volScalarField e(*ctx_, "mDotE", scalar(0), "calculated");
        mDotFields(c, e);
        data.push_back(toFieldData(c, dimensions(1, -3, -1), "calculated"));
        data.push_back(toFieldData(e, dimensions(1, -3, -1), "calculated"));
    }
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
    data.push_back(toFieldData(*T_, Tdata_));
    if (!rhoData_.name.empty())
        data.push_back(toFieldData(*rho_, rhoData_));
    else
        data.push_back(toFieldData(*rho_, dimensions(1, -3, 0), "calculated"));
}

// ============================================================== mixture

void InterCondensatingEvaporatingSolver::correctMixture() {
    // v2412 corrects the interface once, after alphaEqnSubCycle (step()),
    // not after each alpha corrector.
    if (mixtureEnabled_) InterSolver::correctMixture();
}

// ============================================================== phase change

void InterCondensatingEvaporatingSolver::mDotAlphal(Array<scalar>& c, Array<scalar>& v) const {
    // (coeffC rho2 max(TSat - T.oldTime(), 0), -coeffE rho1 max(T.oldTime()
    // - TSat, 0))
    const label nc = ctx_->nCells();
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    const scalar* T0 = v2412_ ? T_->internal().data() : T0_.data();
    const scalar kc = coeffC_ * rho2_, kv = (-coeffE_) * rho1_, Ts = TSat_;
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            co[i] = kc * maxS(Ts - T0[i], scalar(0));
            vo[i] = kv * maxS(T0[i] - Ts, scalar(0));
        });
}

void InterCondensatingEvaporatingSolver::mDot(Array<scalar>& c, Array<scalar>& v) const {
    // (coeffC rho2 limitedAlpha2 max(TSat - T.oldTime(), 0),
    //  coeffE rho1 limitedAlpha1 max(T.oldTime() - TSat, 0))
    const label nc = ctx_->nCells();
    c = Array<scalar>(nc);
    v = Array<scalar>(nc);
    scalar* co = c.data();
    scalar* vo = v.data();
    const scalar* T0 = v2412_ ? T_->internal().data() : T0_.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar kc = coeffC_ * rho2_, kv = coeffE_ * rho1_, Ts = TSat_;
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            co[i] = (kc * limit01(a2[i])) * maxS(Ts - T0[i], scalar(0));
            vo[i] = (kv * limit01(a1[i])) * maxS(T0[i] - Ts, scalar(0));
        });
}

void InterCondensatingEvaporatingSolver::alphaEqnStart(const fv::surfaceScalarField& /*phiCN*/) {
    // alphaEqn.H (interPhaseChangeFoam's): vDotAlphal = alphalCoeff
    // mDotAlphal with alphalCoeff = 1/rho1 - alpha1 (1/rho1 - 1/rho2).
    const auto d = fv::fvc::div(*phi_);
    divU_ = d.internal().clone();
    const label nc = ctx_->nCells();
    if (heatResistance_) {
        // interfaceHeatResistance::vDotAlphal: (mDotc/rho1)/(alpha2 +
        // SMALL), -(mDote/rho1)/(alpha1 + SMALL).
        SpAlpha_ = Array<scalar>(nc);
        SuAlpha_ = Array<scalar>(nc);
        scalar* sp = SpAlpha_.data();
        scalar* su = SuAlpha_.data();
        const scalar* mc = mDotc_.data();
        const scalar* me = mDote_.data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar r1 = scalar(1) / rho1_, small = fv::isocut::kSmall;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar vc = (r1 * mc[i]) / (a2[i] + small);
                const scalar vv = -((r1 * me[i]) / (a1[i] + small));
                sp[i] = vv - vc;
                su[i] = vc;
            });
        return;
    }
    Array<scalar> c, v;
    mDotAlphal(c, v);
    SpAlpha_ = Array<scalar>(nc);
    scalar* sp = SpAlpha_.data();
    scalar* cc = c.data();
    const scalar* vv = v.data();
    const scalar* a = alpha1_->internal().data();
    const scalar r1 = scalar(1) / rho1_, d12 = scalar(1) / rho1_ - scalar(1) / rho2_;
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar k = r1 - a[i] * d12;
            const scalar vc = k * cc[i];
            sp[i] = k * vv[i] - vc;
            cc[i] = vc;
        });
    SuAlpha_ = std::move(c);
}

bool InterCondensatingEvaporatingSolver::alphaSources(const fv::surfaceScalarField& /*phiCN*/, Array<scalar>& Sp,
                                                      Array<scalar>& Su, Array<scalar>& divU) {
    Sp = SpAlpha_.clone();
    Su = SuAlpha_.clone();
    divU = divU_.clone();
    return true;
}

void InterCondensatingEvaporatingSolver::addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) {
    // - (vDotc - vDotv) on OpenFOAM's div(phiHbyA) - laplacian(rAUf, p_rgh),
    // vDot = (1/rho1 - 1/rho2) mDot; this matrix is its negative.
    const label nc = ctx_->nCells();
    if (firstNonOrth) {
        Array<scalar> c, v;
        if (heatResistance_) {
            // interfaceHeatResistance::vDot: the spread rates.
            c = mDotcSpread_.clone();
            v = mDoteSpread_.clone();
        } else {
            mDot(c, v);
        }
        pSrc_ = Array<scalar>(nc);
        scalar* sr = pSrc_.data();
        const scalar* cc = c.data();
        const scalar* vv = v.data();
        const scalar k = scalar(1) / rho1_ - scalar(1) / rho2_;
        parallel_for(nc, VELA_LAMBDA(label i) { sr[i] = k * cc[i] - k * vv[i]; });
    }
    const fv::FvView v = ctx_->view();
    scalar* S = pEqn.source().data();
    const scalar* sr = pSrc_.data();
    parallel_for(nc, VELA_LAMBDA(label i) { S[i] -= v.m.V[i] * sr[i]; });
}

// ============================================================== interfaceHeatResistance

void InterCondensatingEvaporatingSolver::correctHeatResistance(bool finalIter) {
    // updateInterface(): |isoface area| / V of the cells cut by the 0.5
    // isosurface of volPointInterpolation(alpha1) (cutCellIso), else 0.
    const PolyMesh& pm = polyMeshRef();
    const MeshGeometry& geo = pointInterp_->geometry();
    const std::vector<scalar> ap = pointInterp_->pointValues(*alpha1_);
    fv::isocut::IsoCutter cutter(pm, geo, ap);
    const std::size_t nc = static_cast<std::size_t>(ctx_->nCells());
    std::vector<scalar> area(nc, scalar(0));
    for (std::size_t c = 0; c < nc; ++c)
        if (cutter.cutCell(cellFaces_[c], scalar(0.5)) == 0) area[c] = mag(cutter.faceArea()) / geo.cellVolumes[c];
    // mDotc = interfaceArea R max(TSat - T, 0)/L, mDote = interfaceArea R
    // max(T - TSat, 0)/L, L = |Hf2 - Hf1|.
    const std::vector<scalar> T = T_->internalToHost();
    const scalar L = std::abs(hc_), Ts = TSat_;
    std::vector<scalar> c(nc), e(nc);
    scalar cMax = 0, eMax = 0;
    for (std::size_t i = 0; i < nc; ++i) {
        const scalar aR = area[i] * R_;
        c[i] = aR * std::max(Ts - T[i], scalar(0)) / L;
        e[i] = aR * std::max(T[i] - Ts, scalar(0)) / L;
        cMax = std::max(cMax, c[i]);
        eMax = std::max(eMax, e[i]);
    }
    interfaceArea_.assign(area);
    mDotc_.assign(c);
    mDote_.assign(e);
    // The spread rates (kept from before when no rate exceeds 1e-3).
    const scalar mDotMin = scalar(1e-3);
    if (cMax > mDotMin) spreadSource(c, mDotcSpread_, finalIter);
    if (eMax > mDotMin) spreadSource(e, mDoteSpread_, finalIter);
}

void InterCondensatingEvaporatingSolver::spreadSource(const std::vector<scalar>& mDotIn, Array<scalar>& out,
                                                      bool finalIter) {
    // fvc::spreadSource: solve fvm::Sp(1, s) - fvm::laplacian(D, s) == mDotIn
    // (s zeroGradient, from 0), then the rates rescaled to the integral of
    // mDotIn in the cells with alpha1 < 1e-3 (vapour) and > 1 - 1e-3
    // (liquid), with opposite signs, and 0 in the interface cells.
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField smear(ctx, "mDotSmear", scalar(0), "zeroGradient");
    fv::fvScalarMatrix M = fv::fvm::Sp(scalar(1), smear);
    M -= fv::fvm::laplacian(spreadD_, smear, schemes_.laplacian("laplacian(D,mDotSmear)"),
                            schemes_.grad("grad(mDotSmear)"));
    M.addSource(Array<scalar>(mDotIn), scalar(1));
    logSolve(M.solve(linearSolver(finalIter ? "mDotSmearFinal" : "mDotSmear")));

    const std::vector<scalar> sm = smear.internalToHost();
    const std::vector<scalar> a1 = alpha1_->internalToHost();
    const std::vector<scalar> a2 = alpha2_->internalToHost();
    const std::vector<scalar>& V = pointInterp_->geometry().cellVolumes;
    const std::size_t nc = sm.size();
    const scalar cutoff = scalar(1e-3);
    scalar intV = 0, intL = 0, int0 = 0;
    for (std::size_t i = 0; i < nc; ++i) {
        if (a1[i] < cutoff)
            intV += a2[i] * sm[i] * V[i];
        else if (a1[i] > scalar(1) - cutoff)
            intL += a1[i] * sm[i] * V[i];
    }
    for (std::size_t i = 0; i < nc; ++i) int0 += V[i] * mDotIn[i];
#ifdef VELA_SINGLE_PRECISION
    const scalar vSmall = scalar(1e-37);
#else
    const scalar vSmall = scalar(1e-300);
#endif
    const scalar Nv = intV > vSmall ? int0 / intV : scalar(0);
    const scalar Nl = intL > vSmall ? int0 / intL : scalar(0);
    std::vector<scalar> o(nc);
    for (std::size_t i = 0; i < nc; ++i) {
        if (a1[i] < cutoff)
            o[i] = Nv * (scalar(1) - a1[i]) * sm[i];
        else if (a1[i] > scalar(1) - cutoff)
            o[i] = -Nl * a1[i] * sm[i];
        else
            o[i] = 0;
    }
    out.assign(o);
}

// ============================================================== density

void InterCondensatingEvaporatingSolver::solveRho() {
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)) with the diagonal solver:
    // rho = (rDeltaT rho0 V - V div(rhoPhi)) / (rDeltaT V); the boundary
    // keeps alpha1 rho1 + alpha2 rho2.
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    const auto dv = fv::fvc::div(*rhoPhi_);
    scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* d = dv.internal().data();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar V = v.m.V[i];
            r[i] = (rDt * r0[i] * V - V * d[i]) / (rDt * V);
        });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void InterCondensatingEvaporatingSolver::continuityError() {
    const label nc = ctx_->nCells();
    const auto dv = fv::fvc::div(*rhoPhi_);
    contErr_ = Array<scalar>(nc);
    scalar* o = contErr_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* d = dv.internal().data();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = rDt * (r[i] - r0[i]) + d[i]; });
}

// ============================================================== temperature

void InterCondensatingEvaporatingSolver::solveT(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    fv::volScalarField& T = *T_;

    // cp = limitedAlpha1 Cp1 + (1 - limitedAlpha1) Cp2; rhoCp = rho cp;
    // kappaEff = kappa + rho cp nut/Prt (kappa from the limited alpha1).
    fv::volScalarField cp(ctx, "cp", scalar(0), "calculated");
    const fv::volScalarField* nut = turbulence_->findField("nut");
    for (int part = 0; part < 2; ++part) {
        const bool cells = part == 0;
        const label n = cells ? nc : nb;
        const scalar* a = cells ? alpha1_->internal().data() : alpha1_->boundary().data();
        const scalar* r = cells ? rho_->internal().data() : rho_->boundary().data();
        const scalar* nt = !nut ? nullptr : cells ? nut->internal().data() : nut->boundary().data();
        scalar* cpo = cells ? cp.internal().data() : cp.boundary().data();
        scalar* rc = cells ? rhoCp_->internal().data() : rhoCp_->boundary().data();
        scalar* ke = cells ? kappaEff_->internal().data() : kappaEff_->boundary().data();
        const scalar Cp1 = Cp1_, Cp2 = Cp2_, k1 = kappa1_, k2 = kappa2_, Prt = Prt_;
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar la = limit01(a[i]);
                const scalar c = la * Cp1 + (scalar(1) - la) * Cp2;
                cpo[i] = c;
                rc[i] = r[i] * c;
                const scalar kappa = la * k1 + (scalar(1) - la) * k2;
                ke[i] = nt ? kappa + r[i] * c * nt[i] / Prt : kappa;
            });
    }
    if (ctx.nGhosts() > 0) {
        cp.updateGhosts();
        kappaEff_->updateGhosts();
    }

    // rhoCpPhi = interpolate(cp) rhoPhi (v2412: rhoPhi (Cp1 - Cp2) + phi
    // rho2 Cp2).
    fv::surfaceScalarField rhoCpPhi(ctx, v2412_ ? "rhoCpPhi" : "(interpolate(cp)*rhoPhi)", scalar(0));
    if (v2412_) {
        scalar* o = rhoCpPhi.values().data();
        const scalar* rp = rhoPhi_->values().data();
        const scalar* ph = phi_->values().data();
        const scalar dCp = Cp1_ - Cp2_, r2 = rho2_, Cp2 = Cp2_;
        parallel_for(
            nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? rp[f] * dCp + ph[f] * r2 * Cp2 : scalar(0); });
    } else {
        const auto cpf = fv::fvc::interpolate(cp);
        scalar* o = rhoCpPhi.values().data();
        const scalar* c = cpf.values().data();
        const scalar* rp = rhoPhi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? c[f] * rp[f] : scalar(0); });
    }

    // fvc::ddt(rhoCp) + fvc::div(rhoCpPhi).
    Array<scalar> negContErr(nc);
    {
        const auto dv = fv::fvc::div(rhoCpPhi);
        scalar* o = negContErr.data();
        const scalar* rc = rhoCp_->internal().data();
        const scalar* rc0 = rhoCp0_.data();
        const scalar* d = dv.internal().data();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = -(rDt * (rc[i] - rc0[i]) + d[i]); });
    }

    // hc (mDotv - mDotc): the latent heat of the phase change (v1912).
    Array<scalar> hcS(nc);
    if (!v2412_) {
        Array<scalar> c, vv;
        mDot(c, vv);
        scalar* o = hcS.data();
        const scalar* cc = c.data();
        const scalar* ve = vv.data();
        const scalar hc = hc_;
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = hc * (ve[i] - cc[i]); });
    }

    const std::string n = T.name();
    // fvm::ddt(rhoCp, T), Euler: diag rDeltaT rhoCp V, source rDeltaT rhoCp0
    // T0 V.
    Array<scalar> ddtDiag(nc), ddtSrc(nc);
    {
        scalar* D = ddtDiag.data();
        scalar* S = ddtSrc.data();
        const scalar* rc = rhoCp_->internal().data();
        const scalar* rc0 = rhoCp0_.data();
        const scalar* T0 = T0_.data();
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                D[i] = rDt * rc[i];
                S[i] = rDt * rc0[i] * T0[i];
            });
    }
    fv::fvScalarMatrix M = fv::fvm::Sp(ddtDiag, T);
    M.addSource(ddtSrc, scalar(1));
    const fv::DivScheme ds = schemes_.div("div(" + rhoCpPhi.name() + "," + n + ")");
    const fv::GradScheme gs = schemes_.grad("grad(" + n + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gs : schemes_.grad(ds.interp.gradName);
    M += fv::fvm::div(rhoCpPhi, T, ds, dg);
    M.addSp(negContErr);
    M -= fv::fvm::laplacian(*kappaEff_, T, schemes_.laplacian("laplacian(" + kappaEff_->name() + "," + n + ")"), gs);
    if (heatResistance_) {
        // interfaceHeatResistance::TSource(): fvm::Sp(IHR, T) - IHR TSat,
        // IHR = interfaceArea R.
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* ia = interfaceArea_.data();
        const scalar R = R_, Ts = TSat_;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar V = v.m.V[i];
                const scalar k = ia[i] * R;
                D[i] += V * k;
                S[i] += V * (k * Ts);
            });
    } else if (v2412_) {
        // mixture->TSource(): fvm::Sp(Vcoeff, T) - Vcoeff TSat + fvm::Sp(Ccoeff,
        // T) - Ccoeff TSat, Vcoeff = coeffE rho1 alpha1 L pos(T - TSat),
        // Ccoeff = coeffC rho2 alpha2 L pos(TSat - T), L = Hf2 - Hf1, from
        // the temperature before this solve.
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* Tc = T.internal().data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar ke = coeffE_ * rho1_, kc = coeffC_ * rho2_, L = hc_, Ts = TSat_;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar V = v.m.V[i];
                const scalar vc = ((ke * limit01(a1[i])) * L) * (Tc[i] - Ts > 0 ? scalar(1) : scalar(0));
                const scalar cc = ((kc * limit01(a2[i])) * L) * (Ts - Tc[i] > 0 ? scalar(1) : scalar(0));
                D[i] += V * vc + V * cc;
                S[i] += V * (vc * Ts) + V * (cc * Ts);
            });
    } else {
        M.addSource(hcS, scalar(-1));
    }
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", n, finalIter);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    logSolve(M.solve(linearSolver(finalIter ? n + "Final" : n)));
    if (ctx.nGhosts() > 0) T.updateGhosts();
    profileMark("temperature");
}

// ============================================================== time step

void InterCondensatingEvaporatingSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    rho0_ = rho_->internal().clone();
    T0_ = T_->internal().clone();
    rhoCp0_ = rhoCp_->internal().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        // mixture->correct() (empty for the constant model).
        if (heatResistance_) correctHeatResistance(final);
        solveAlpha(final);
        if (v2412_) correctInterface();  // interface.correct()
        if (!v2412_) solveRho();  // v2412 keeps rho = alpha1 rho1 + alpha2 rho2
        continuityError();
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
        solveT(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
    // rho = alpha1 rho1 + alpha2 rho2.
    updateRho();
}

void InterCondensatingEvaporatingSolver::initRhoCp() {
    // rhoCp = rho (alpha1 Cp1 + (1 - alpha1) Cp2), alpha1 limited to [0, 1].
    const label nc = ctx_->nCells();
    const scalar Cp1 = Cp1_, Cp2 = Cp2_;
    const scalar* a = alpha1_->internal().data();
    const scalar* r = rho_->internal().data();
    scalar* o = rhoCp_->internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            const scalar la = limit01(a[i]);
            o[i] = r[i] * (la * Cp1 + (scalar(1) - la) * Cp2);
        });
}

}  // namespace vela::solvers
