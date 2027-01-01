// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Buoyant compressible solvers (vela/solvers/buoyant.hpp), OpenFOAM
// buoyantSimpleFoam / buoyantPimpleFoam: the rho solvers' momentum, energy,
// continuity and turbulence with the p_rgh pressure equation.
#include "vela/solvers/buoyant.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <memory>
#include <ostream>

#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/external_coupled.hpp"
#include "vela/solvers/steady_residual_notice.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

namespace {
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif
constexpr scalar kGreat = 1e15;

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

// sum_c V_c f_c (fvc::domainIntegrate), all ranks.
scalar domainIntegrate(const fv::FvContext& ctx, const scalar* f) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return f[c] * m.V[c]; }));
}

}  // namespace

namespace {
// OpenFOAM 13 externalTemperature is accepted on a single-region fluid
// while its fields are read (the solver sets the coefficients).
const std::string& allowSingleRegionExternalTemperature(const std::string& caseDir, const std::string& region) {
    fv::setSingleRegionExternalTemperatureActive(region.empty() && io::foundationDialect());
    return caseDir;
}
}  // namespace

bool BuoyantSolver::foundationNonBuoyantRegion(const std::string& caseDir, const std::string& region) {
    // OpenFOAM 13's fluid module is buoyant only when the region has a
    // p_rgh field (buoyancy::New): without one it solves p and ignores g.
    if (region.empty() || !io::foundationDialect()) return false;
    namespace fs = std::filesystem;
    for (const auto& e : fs::directory_iterator(caseDir)) {
        if (!e.is_directory()) continue;
        const std::string t = e.path().filename().string();
        char* end = nullptr;
        std::strtod(t.c_str(), &end);
        if (t.empty() || *end != '\0') continue;
        const fs::path d = e.path() / region;
        if (fs::exists(d / "p_rgh") || fs::exists(d / "p_rgh.orig") || fs::exists(d / "p_rgh.gz")) return false;
    }
    return true;
}

BuoyantSolver::BuoyantSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                             const std::string& region, bool movingMesh, bool overset, bool reacting)
    // Crank-Nicolson: validated for buoyantPimpleFoam itself (a static
    // single-region mesh, no reactions).
    : CompressibleSolver(
          allowSingleRegionExternalTemperature(caseDir, region), log, algorithm,
          !foundationNonBuoyantRegion(caseDir, region), region, !overset, movingMesh, false, overset, false,
          algorithm == "PIMPLE" && region.empty() && !movingMesh && !overset && !reacting,
          reacting || (io::foundationDialect() && algorithm == "PIMPLE" && region.empty() && !movingMesh && !overset)),
      reacting_(reacting),
      nonBuoyant_(!buoyant_) {
    fv::setSingleRegionExternalTemperatureActive(false);
    // Steady regions run OpenFOAM 13's PIMPLE loop in SIMPLE mode
    // (ChtMultiRegionSolver::runFoamMultiRun), as the buoyant ones.
    if (nonBuoyant_ && reacting)
        io::refuse("foundationDialect", "region " + region +
                                            ": a reacting fluid region without p_rgh (OpenFOAM 13 solves p "
                                            "without buoyancy)");
    if (region.empty() && io::foundationDialect()) {
        externalTemperatures_ = std::make_unique<FoundationExternalTemperatures>(*this);
        if (externalTemperatures_->empty()) externalTemperatures_.reset();
        setupConditionCouplings();
        if (externalTemperatures_ || !conditionCouplings_.empty())
            setBeforeEnergy([this] {
                if (externalTemperatures_) externalTemperatures_->update(time_->value());
                if (!conditionCouplings_.empty() && time_->timeIndex() != lastConditionCoupling_) {
                    lastConditionCoupling_ = time_->timeIndex();
                    for (auto& c : conditionCouplings_) c->performCoupling(time_->timeIndex());
                }
            });
    }
    // createRadiationModel.H (v1912 to v2606's rhoReactingBuoyantFoam has
    // none: radiation comes with an fvOption, see below).
    const bool radiationOptionOnly = reacting_ && !io::foundationDialect();
    if (!radiationOptionOnly) radiation_ = Radiation::New(*ctx_, case_, schemes_, startTimeName_, *thermo_, log_);
    if (radiation_) {
        radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
        // qr for wall conditions that read it (thermalShell).
        if (!ctx_->registry().scalarField("qr")) {
            ctx_->registry().add("qr", radiation_->qr());
            qrRegistered_ = true;
        }
    }
    // OpenFOAM 13's radiation fvModel corrects the model while the energy
    // equation is assembled (v1912: after the energy is solved).
    if (radiation_ && io::foundationDialect() && io::foundationFvOptions(caseDir, region).radiation)
        radiationInEnergy_ = true;
    // A fluid region of chtMultiRegionFoam (transient) carries the
    // species of a multi-component mixture and a combustion model
    // (YEqn.H); buoyantPimpleFoam and chtMultiRegionSimpleFoam keep the
    // composition frozen.
    if (reacting_) {
        if (!thermo_->multiComponent())
            io::refuse("thermophysicalProperties",
                       "rhoReactingBuoyantFoam needs a multi-component mixture (multiComponentMixture or "
                       "reactingMixture)");
        if (thermo_->psiThermo() && !io::foundationDialect())
            io::refuse("thermophysicalProperties", "rhoReactingBuoyantFoam uses heRhoThermo");
        setupSpecies(true, false);
        // OpenFOAM 13 multicomponentFluid: unityLewisFourier /
        // unityLewisEddyDiffusivity, kappa/Cp (+ alphat); v1912 with muEff.
        if (io::foundationCompressibleForms()) alphaEffDiffusion_ = true;
        // pEqn.H: thermo.correctRho(psi*p - psip0) without rho bounds.
        rhoMin_ = std::numeric_limits<scalar>::lowest();
        rhoMax_ = std::numeric_limits<scalar>::max();
    } else if (!region.empty() && transient_) {
        // An OpenFOAM 13 multicomponentFluid region of foamMultiRun.
        if (io::foundationDialect())
            if (const io::Dictionary* rs = case_.control().dict.findDict("regionSolvers"))
                foundationMulticomponent_ = rs->getOrDefault<std::string>(region, "") == "multicomponentFluid";
        if (foundationMulticomponent_ && !thermo_->multiComponent())
            io::refuse("thermophysicalProperties",
                       "region " + region + ": multicomponentFluid needs a multi-component mixture");
        // unityLewisFourier / unityLewisEddyDiffusivity: the species diffuse
        // with kappa/Cp (+ alphat).
        if (foundationMulticomponent_) alphaEffDiffusion_ = true;
        if (thermo_->multiComponent())
            setupSpecies(true, false);
        else
            setupQdot();  // zero, written as v1912 does
    }
    // OpenFOAM 13/14 read `transonic` with buoyancy too (v1912 to v2606 do not).
    if (io::foundationDialect() && !nonBuoyant_ && algorithmDict().getOrDefault<bool>("transonic", false))
        io::refuse(algorithm, "transonic with buoyancy (p_rgh) is not supported yet");
    // OpenFOAM 13 keeps Cp as a thermo field: the walls' kappaEff has the Cp
    // of the last thermo correct, not of the species just solved.
    if (io::foundationDialect() && hasSpecies()) keepThermoCp();
    if (radiationOptionOnly) setupRadiationOption();
    // The combustion's heat release (EhrrCoeff), as in reactingFoam.
    if (radiation_ && Qdot_) radiation_->setHeatRelease(Qdot_.get());
    // Without buoyancy OpenFOAM 13 ignores g, and needs no g file (gh = 0
    // here: rho (U.g) and the buoyancy terms vanish).
    if (nonBuoyant_)
        g_ = Vec3{};
    else
        readGravity();
    makeGh();
    // OpenFOAM Foundation: p = p_rgh + rho gh + pRef, pRef from constant/pRef.
    if (io::foundationDialect()) {
        const std::string f = case_.constantDir() + "/pRef";
        if (io::fileExists(f)) {
            const io::Dictionary d = io::readDictionary(f, case_.parseOptions());
            io::notices().watch(d, f, {{"dimensions", io::UnreadLevel::silent}});
            foundationPRef_ = static_cast<scalar>(d.get<double>("value"));
        }
    }
    // OpenFOAM 13 fluid: hydrostaticInitialisation, else force p_rgh to be
    // consistent with p.
    // (A solver rebuilt after a refinement keeps the mapped p_rgh: a refined
    // child takes its parent's p_rgh, not p - rho gh at its own centre.)
    const bool rebuiltRefined = io::caseOverlay() && refinement_ && io::foundationDialect();
    if (!nonBuoyant_ && !rebuiltRefined && !foundationHydrostaticInitialisation()) pRghFromP();
    // buoyantPimpleFoam: p takes the reference level when p_rgh has no
    // fixed level (p_rgh keeps its values). A fluid region of v1912/v2412
    // chtMultiRegionFoam does not (createFluidFields.H only sets the
    // reference cell): a restart keeps the file's p.
    // (Not OpenFOAM 13/14: the fluid modules only set the reference cell,
    // and keep the file's p. A restart with flow takes p's level into the
    // first step's energy equation, e's pressure work div(phi, p/rho).)
    const bool foundationNoRef = io::foundationCompressibleForms();
    const bool chtRegion = !region.empty() && !io::foundationDialect();
    if (transient_ && !reacting_ && p_->needReference() && !foundationNoRef && !chtRegion)
        shiftThermoPressure(pRefValue_ - cellValue(*pt_, pRefCell_));
    // createDpdt.H: fvc::ddt(p) creates p's old level. A fluid region of
    // chtMultiRegionFoam has no createDpdt.H: the level is created by the
    // first fvc::ddt(p), in the first pressure corrector; so does OpenFOAM
    // 13's fluid module (dpdt starts at zero).
    // OpenFOAM 13's chemistry integrates from the old-time p, which makes
    // p's old level in the first step's reaction correction (before dpdt).
    if (transient_ &&
        ((region.empty() && !io::foundationCompressibleForms()) || (io::foundationCompressibleForms() && chemistry_)))
        pt0_.ensure0(pt_->internal(), pt_->boundary());
    // OpenFOAM 13 isothermalFluid: netForce from the initial fields (steady
    // runs too).
    if (io::foundationCompressibleForms() && !nonBuoyant_) {
        netForce_ = std::make_unique<fv::volVectorField>(pRghForce());
        // (Rebuilt after a refinement: the mapped netForce.)
        // Control: VELA_FLUID_REFINER_NETFORCE=recomputed forms it again.
        if (io::caseOverlay() && refinement_ && case_.hasField("netForce", startTimeName_) &&
            std::getenv("VELA_FLUID_REFINER_NETFORCE") == nullptr) {
            const auto m = makeVolField<Vec3>(*ctx_, case_.readField("netForce", startTimeName_));
            netForce_->internal().assign(m.internalToHost());
            netForce_->boundary().assign(m.boundaryToHost());
        }
    }
    setUpWaveZeta();
    reportNotices(false);
    mem::synchronize();
}

BuoyantSolver::~BuoyantSolver() {
    for (auto& c : conditionCouplings_) c->end();
    if (qrRegistered_) ctx_->registry().remove("qr");
    if (waveZeta_) ctx_->registry().remove("zeta");
}

void BuoyantSolver::setUpWaveZeta() {
    std::vector<fv::WaveSurfacePressurePatchField*> wave;
    for (label i = 0; i < p_->nPatches(); ++i)
        if (auto* w = dynamic_cast<fv::WaveSurfacePressurePatchField*>(&p_->patchField(i))) wave.push_back(w);
    if (wave.empty()) return;
    const fv::FvContext& ctx = *ctx_;
    waveZetaFromFile_ = case_.hasField("zeta", startTimeName_);
    if (waveZetaFromFile_) {
        waveZetaData_ = case_.readField("zeta", startTimeName_);
        waveZeta_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, waveZetaData_));
    } else {
        waveZeta_ = std::make_unique<fv::volVectorField>(ctx, "zeta", Vec3{0, 0, 0}, "calculated");
    }
    const std::vector<Vec3> zb = waveZeta_->boundary().toHost();
    for (fv::WaveSurfacePressurePatchField* w : wave) {
        if (w->zetaName() != "zeta")
            io::refuse("waveSurfacePressureZeta", "waveSurfacePressure on patch " +
                                                      ctx.patches()[w->patchIndex()].name + " names the field " +
                                                      w->zetaName() + "; only zeta is supported");
        const label b0 = w->boundaryStart();
        w->setZeta(std::vector<Vec3>(zb.begin() + b0, zb.begin() + b0 + w->size()));
    }
    ctx_->registry().add(*waveZeta_);
}

void BuoyantSolver::syncWaveZeta() {
    if (!waveZeta_) return;
    Array<Vec3>& zb = waveZeta_->boundary();
    for (label i = 0; i < p_->nPatches(); ++i) {
        if (const auto* w = dynamic_cast<const fv::WaveSurfacePressurePatchField*>(&p_->patchField(i))) {
            const Vec3* src = w->zeta().data();
            Vec3* dst = zb.data() + w->boundaryStart();
            parallel_for(w->size(), VELA_LAMBDA(label k) { dst[k] = src[k]; });
        }
    }
}

void BuoyantSolver::addWriteData(std::vector<io::FieldData>& data) const {
    addSpeciesWriteData(data);
    if (waveZeta_)
        data.push_back(waveZetaFromFile_ ? toFieldData(*waveZeta_, waveZetaData_)
                                         : toFieldData(*waveZeta_, dimensions(0, 1, 0), "calculated"));
}

namespace {
void wallHeatFluxKernel(const fv::FvView v, label start, label b0, label n, int mode, const scalar* heI,
                        const scalar* heB, const scalar* rv, const scalar* rg, const scalar* vf,
                        const scalar* alphaEffB, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = b0 + k;
            const scalar hc = heI[v.m.owner[f]];
            const scalar dc = v.m.deltaCoeffs[f];
            const scalar sg = mode == 1   ? vf[k] * (rv[k] - hc) * dc + (1 - vf[k]) * rg[k]
                              : mode == 2 ? rg[k]
                                          : (heB[b] - hc) * dc;
            out[k] = alphaEffB[b] * sg;
        });
}
}  // namespace

void BuoyantSolver::wallHeatFlux(label patchi, std::vector<scalar>& q) const {
    const Patch& p = ctx_->patches()[static_cast<std::size_t>(patchi)];
    const fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
    Array<scalar> out(p.size);
    const fv::PatchField<scalar>& hp = thermo_->he().patchField(patchi);
    const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&hp);
    using K = fv::MixedPatchField<scalar>::Kind;
    const int mode = !mp ? 0 : mp->kind() == K::mixed ? 1 : mp->kind() == K::fixedGradient ? 2 : 0;
    wallHeatFluxKernel(ctx_->view(), p.start, p.start - ctx_->nInternalFaces(), p.size, mode,
                       thermo_->he().internal().data(), thermo_->he().boundary().data(),
                       mode ? mp->refValue().data() : nullptr, mode ? mp->refGrad().data() : nullptr,
                       mode ? mp->valueFraction().data() : nullptr, alphaEff.boundary().data(), out.data());
    q = out.toHost();
}

void BuoyantSolver::setupConditionCouplings() {
    fv::volScalarField& T = thermo_->T();
    struct Key {
        std::string comms, file;
        bool init = false, log = false;
        std::vector<label> patches;
    };
    std::vector<Key> keys;
    for (label pi = 0; pi < static_cast<label>(ctx_->patches().size()); ++pi) {
        const auto* ep = dynamic_cast<const fv::ExternalCoupledMixedPatchField*>(&T.patchField(pi));
        if (!ep || !ep->temperature() || ep->commsDir().empty()) continue;
        auto it = std::find_if(keys.begin(), keys.end(),
                               [&](const Key& k) { return k.comms == ep->commsDir() && k.file == ep->file(); });
        if (it == keys.end()) {
            keys.push_back({ep->commsDir(), ep->file(), ep->initByExternal(), ep->logExchange(), {}});
            it = keys.end() - 1;
        }
        it->patches.push_back(pi);
    }
    for (const Key& k : keys) {
        ExternalCoupled::RegionAccess a;
        a.name = "region0";
        a.ctx = ctx_.get();
        a.polyMeshDir = case_.meshDir();
        a.owner = this;
        a.field = [](void* owner, const std::string& n) -> fv::volScalarField* {
            auto* s = static_cast<BuoyantSolver*>(owner);
            return n == s->thermo().T().name() ? &s->thermo().T() : nullptr;
        };
        a.heatFlux = [](void* owner, label patchi, std::vector<scalar>& q) {
            static_cast<BuoyantSolver*>(owner)->wallHeatFlux(patchi, q);
        };
        conditionCouplings_.push_back(std::make_unique<ExternalCoupled>(case_, k.comms, k.file, k.init, k.log, T.name(),
                                                                        k.patches, a, log_,
                                                                        std::max(1, case_.control().writePrecision)));
    }
}

void CompressibleSolver::pRghFromP() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* pi = pt_->internal().data();
    const scalar* pb = pt_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* gi = gh_->internal().data();
    const scalar* gb = gh_->boundary().data();
    scalar* wi = p_->internal().data();
    scalar* wb = p_->boundary().data();
    const scalar pRef = foundationPRef_;
    parallel_for(nc, VELA_LAMBDA(label i) { wi[i] = pi[i] - ri[i] * gi[i] - pRef; });
    // As OpenFOAM's assignment, fixed-value patches keep their values.
    for (label k = 0; k < p_->nPatches(); ++k) {
        const fv::PatchField<scalar>& pf = p_->patchField(k);
        if (pf.size() == 0 || pf.isEmpty() || (pf.fixesValue() && !pf.assignable())) continue;
        const label b0 = pf.boundaryStart();
        parallel_for(pf.size(), VELA_LAMBDA(label j) { wb[b0 + j] = pb[b0 + j] - rb[b0 + j] * gb[b0 + j] - pRef; });
    }
    (void)nb;
    evaluateTransformPatches(*p_);
    p_->updateGhosts();
}

void CompressibleSolver::shiftThermoPressure(scalar shift) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* pi = pt_->internal().data();
    scalar* pb = pt_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { pi[i] += shift; });
    parallel_for(nb, VELA_LAMBDA(label i) { pb[i] += shift; });
    pt_->updateGhosts();
}

void CompressibleSolver::thermoPressureFrom(const fv::volScalarField& pRgh, scalar pRef) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* hi = pRgh.internal().data();
    const scalar* hb = pRgh.boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* gi = gh_->internal().data();
    const scalar* gb = gh_->boundary().data();
    scalar* pi = pt_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = (hi[c] + ri[c] * gi[c]) + pRef; });
    // OpenFOAM's GeometricField assignment: the patches that accept it.
    Array<scalar> rhs(nb);
    scalar* r = rhs.data();
    parallel_for(nb, VELA_LAMBDA(label b) { r[b] = (hb[b] + rb[b] * gb[b]) + pRef; });
    for (label i = 0; i < pt_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = pt_->patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(r, pt_->boundary().data());
    }
    evaluateTransformPatches(*pt_);
    pt_->updateGhosts();
}

bool BuoyantSolver::foundationHydrostaticInitialisation() {
    const io::Dictionary& d = algorithmDict();
    if (!d.getOrDefault<bool>("hydrostaticInitialisation", false)) return false;
    if (!io::foundationDialect())
        io::refuse("fvSolution", "hydrostaticInitialisation is OpenFOAM 13's fluid initialisation");
    if (meshDynamic()) io::refuse("fvSolution", "hydrostaticInitialisation on a moving mesh is not supported yet");
    const fv::FvContext& ctx = *ctx_;
    const label nCorr = d.getOrDefault<label>("nHydrostaticCorrectors", 5);
    // ph_rgh (MUST_READ) from the time directory "0", registered for
    // prghTotalHydrostaticPressure.
    phRghData_ = case_.readField("ph_rgh", "0");
    phRgh_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, phRghData_));
    ctx_->registry().add(*phRgh_);
    // A restart (start time other than 0) keeps the fields as read: p_rgh
    // too (OpenFOAM 13 does not make it consistent with p then).
    if (std::abs(time_->value()) > 1e-15) return true;
    fv::volScalarField& ph = *phRgh_;
    const FvMeshView mv = ctx.mesh().view();
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const scalar pRef = foundationPRef_;
    thermoPressureFrom(ph, pRef);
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
        logSolve(eqn.solve(linearSolver(ph.name())), false);
        thermoPressureFrom(ph, pRef);
        thermo_->correct();
        rhoFromThermo();
        // max(ph_rgh) - min(ph_rgh) over the cells and boundary faces.
        const std::vector<scalar> hc = ph.internal().toHost(), hb = ph.boundary().toHost();
        scalar mx = std::numeric_limits<scalar>::lowest(), mn = std::numeric_limits<scalar>::max();
        for (scalar x : hc) mx = std::max(mx, x), mn = std::min(mn, x);
        for (scalar x : hb) mx = std::max(mx, x), mn = std::min(mn, x);
        mx = parallel::max(mx);
        mn = parallel::min(mn);
        log_ << "Hydrostatic pressure variation " << num(mx - mn) << "\n";
    }
    {
        const io::FieldData out = toFieldData(ph, phRghData_);
        const std::string dir = case_.dataDir() + "/0/" + (case_.region().empty() ? "" : case_.region() + "/");
        io::writeField(dir + "ph_rgh", out, "0", case_.control().writeOptions());
    }
    // p_rgh = ph_rgh: the cells and the patches that accept assignment
    // (fixedValue- and mixed-derived ones ignore it).
    fv::volScalarField& pRgh = *p_;
    mem::copyBackendToBackend(pRgh.internal().data(), ph.internal().data(), ph.internal().size() * sizeof(scalar));
    for (label i = 0; i < pRgh.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = pRgh.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(ph.boundary().data(), pRgh.boundary().data());
    }
    pRgh.updateGhosts();
    return true;
}

// v1912 functionObjects::hydrostaticPressure::calculateAndWrite.
std::string CompressibleSolver::hydrostaticPressure(const functionObjects::HydrostaticPressureRequest& r) {
    if (!buoyant_ || !gh_ || !ghf_ || !pt_) return IncompressibleSolver::hydrostaticPressure(r);
    if (r.pRgh != p_->name()) return "p_rgh " + r.pRgh + ": the solver's p_rgh is " + p_->name();
    if (r.rho != "rho") return "rho " + r.rho + ": the solver's density is rho";
    if (r.U != U_->name()) return "U " + r.U + ": the solver's velocity is " + U_->name();
    if (r.gh != "gh" || r.ghf != "ghf") return "gh/ghf: the solver's fields are gh and ghf";
    if (meshDynamic()) return "moving meshes are not supported";
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField& ph = *r.phRgh;
    const std::string tn = time_->timeName();
    const std::string dir = case_.dataDir() + "/" + tn + "/";
    const io::WriteOptions wo = case_.control().writeOptions();
    const int eos = thermo_->properties().eos;
    const bool incompressible = eos == thermo::ThermoProperties::rhoConst ||
                                eos == thermo::ThermoProperties::incompressiblePerfectGas ||
                                eos == thermo::ThermoProperties::icoPolynomial;
    log_ << "Performing hydrostatic pressure initialisation";
    if (incompressible) {
        log_ << ": incompressible\n";
        thermo_->correct();
        rhoFromThermo();
        thermoPressureFrom(ph, r.pRef);
    } else {
        log_ << ": compressible\n";
        thermoPressureFrom(ph, r.pRef);
        thermo_->correct();
        rhoFromThermo();
        const FvMeshView mv = ctx.mesh().view();
        const fv::FvView v = ctx.view();
        const label nf = ctx.nFaces(), ni = ctx.nInternalFaces();
        const double relax = fv::relaxFactor(case_.fvSolution(), "equations", ph.name(), false);
        for (label i = 0; i < r.nCorrectors; ++i) {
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
            fv::fvScalarMatrix eqn =
                fv::fvm::laplacian(rhof, ph, schemes_.laplacian("laplacian(rhof," + ph.name() + ")"),
                                   schemes_.grad("grad(" + ph.name() + ")")) == divPhig.internal();
            if (relax > 0) eqn.relax(static_cast<scalar>(relax));
            logSolve(eqn.solve(linearSolver(ph.name())), false);
            thermoPressureFrom(ph, r.pRef);
            thermo_->correct();
            rhoFromThermo();
            // max(ph_rgh) - min(ph_rgh) over the cells and boundary faces.
            const std::vector<scalar> hc = ph.internal().toHost(), hb = ph.boundary().toHost();
            scalar mx = std::numeric_limits<scalar>::lowest(), mn = std::numeric_limits<scalar>::max();
            for (scalar x : hc) mx = std::max(mx, x), mn = std::min(mn, x);
            for (scalar x : hb) mx = std::max(mx, x), mn = std::min(mn, x);
            mx = parallel::max(mx);
            mn = parallel::min(mn);
            log_ << "Hydrostatic pressure variation " << num(mx - mn) << "\n";
        }
    }
    // p_rgh = ph_rgh: the cells and the patches that accept assignment.
    fv::volScalarField& pRgh = *p_;
    mem::copyBackendToBackend(pRgh.internal().data(), ph.internal().data(), ph.internal().size() * sizeof(scalar));
    for (label i = 0; i < pRgh.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = pRgh.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(ph.boundary().data(), pRgh.boundary().data());
    }
    pRgh.updateGhosts();
    if (!incompressible) {
        if (r.log) log_ << "    writing field " << ph.name() << "\n";
        io::writeField(dir + ph.name(), toFieldData(ph, *r.phRghData), tn, wo);
    }
    if (r.log) log_ << "    writing field " << rho_->name() << "\n";
    io::writeField(dir + rho_->name(), toFieldData(*rho_, dimensions(1, -3, 0)), tn, wo);
    if (r.log) log_ << "    writing field " << pRgh.name() << "\n";
    io::writeField(dir + pRgh.name(), toFieldData(pRgh, pdata_), tn, wo);
    if (r.log) log_ << "    writing field " << pt_->name() << "\n";
    io::writeField(dir + pt_->name(), toFieldData(*pt_, ptData_), tn, wo);
    mem::synchronize();
    return {};
}

void BuoyantSolver::addEnergySource(fv::fvScalarMatrix& E) {
    if (reacting_) {  // reactingFoam's EEqn.H: == Qdot
        // OpenFOAM 13 multicomponentFluid with buoyancy: + rho*(U & g).
        if (foundationCloudCoupled())
            addFoundationCloudEnergy(E);  // rho (U.g) + the cloud's Sh(he)
        else if (io::foundationCompressibleForms())
            addBuoyancyEnergySource(E);
        addQdot(E);
        return;
    }
    if (foundationCloudCoupled())
        addFoundationCloudEnergy(E);  // rho (U.g) + the cloud's Sh(he)
    else
        addBuoyancyEnergySource(E);
    addQdot(E);  // == Qdot (fluid regions with a combustion model)
}

void CompressibleSolver::addBuoyancyEnergySource(fv::fvScalarMatrix& E) {
    // == rho*(U & g)
    const label nc = ctx_->nCells();
    Array<scalar> s(nc);
    const scalar* r = rho_->internal().data();
    const Vec3* u = U_->internal().data();
    const Vec3 g = g_;
    scalar* o = s.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = r[c] * dot(u[c], g); });
    E.addSource(s, 1);
}

void CompressibleSolver::correctPressurePRgh(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& pRgh = *p_;
    const std::string pName = pRgh.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField& psi = thermo_->psi();
    const bool tr = transient_;

    const scalar compressibility = domainIntegrate(ctx, psi.internal().data());
    const bool compressible = compressibility > kSmall;

    // OpenFOAM 13 runs a steady fluid case through its PIMPLE loop:
    // isothermalFluid::correctBuoyantPressure takes rho from the thermo
    // (relaxed) before the solution, steady or not.
    // Transient: rho = thermo.rho(); psip0 = psi*p before the solution.
    std::unique_ptr<fv::volScalarField> psip0;
    if (tr) {
        if (!o.simpleRho) rhoFromThermo();
        // OpenFOAM 13 isothermalFluid::correctBuoyantPressure: rho =
        // thermo.rho(); rho.relax(), transient too.
        if (io::foundationCompressibleForms()) relaxRhoField(relaxFinal(o));
        psip0 = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "psip0"));
        product(*psip0, psi, *pt_);
    } else if (io::foundationCompressibleForms()) {
        // OpenFOAM 13 runs a steady fluid case through its PIMPLE loop:
        // rho = thermo.rho(); rho.relax() before the corrector (once).
        rhoFromThermo();
        relaxRhoField(relaxFinal(o));
    }

    // rAU = 1/A, extrapolated to the boundary.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // rhorAUf = interpolate(rho*rAU).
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

    // phig = -rhorAUf*ghf*snGrad(rho)*magSf.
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

    // phiHbyA = flux(rho*HbyA) (+ rhorAUf*ddtCorr(rho, U, phi)).
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    if (io::foundationCompressibleForms()) {
        // OpenFOAM 13's fluid module: interpolate(rho)*flux(HbyA).
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        const fv::surfaceScalarField fl = fv::fvc::flux(HbyA);
        const scalar* r = rhof.values().data();
        const scalar* a = fl.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? r[f] * a[f] : scalar(0); });
    } else {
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
    bool closedVolume = false;
    const auto addPhig = [&]() {
        const scalar* pg = phig.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] += pg[f]; });
    };
    if (tr) {
        addRhoDdtCorr(rhorAUf, phiHbyA);
        addPhig();
        if (!mrf_->empty()) mrf_->makeRelative(fv::fvc::interpolate(*rho_), phiHbyA);
    } else {
        if (!mrf_->empty()) mrf_->makeRelative(fv::fvc::interpolate(*rho_), phiHbyA);
        closedVolume = adjustMassFlux(phiHbyA);
        addPhig();
    }

    // OpenFOAM 13/14 `consistent`: rAtU = 1/(1/rAU - H1) takes the place of
    // rAU for the pressure, with the matching changes of phiHbyA and HbyA
    // (+ (rhorAtUf - rhorAUf) gradpf, + (rAtU - rAU) reconstruct(gradpf - ghGradRhof)).
    std::unique_ptr<fv::volScalarField> rAtU;
    std::unique_ptr<fv::surfaceScalarField> rhorAtUf;
    if (o.consistent) {
        rAtU = std::make_unique<fv::volScalarField>(ctx, "rAtU", scalar(0), "zeroGradient");
        {
            const Array<scalar> H1 = UEqn.H1();
            const scalar* h1 = H1.data();
            const scalar* r = rAU.internal().data();
            scalar* rt = rAtU->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { rt[c] = scalar(1) / (scalar(1) / r[c] - h1[c]); });
            rAtU->correctBoundaryConditions();
        }
        fv::volScalarField rhorAtU = scalarTemp(ctx, "(rho*rAtU)");
        product(rhorAtU, *rho_, *rAtU);
        rhorAtUf = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(rhorAtU));
        const auto sg = fv::fvc::snGrad(pRgh, schemes_.snGrad("snGrad(" + pName + ")"), gradP);
        fv::surfaceScalarField dq(ctx, "(gradpf-ghGradRhof)", scalar(0));
        {
            const scalar* s = sg.values().data();
            const scalar* rt = rhorAtUf->values().data();
            const scalar* ra = rhorAUf.values().data();
            const scalar* pg = phig.values().data();
            scalar* ph = phiHbyA.values().data();
            scalar* o1 = dq.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (!(v.active(f) > 0)) return;
                    const scalar gf = s[f] * mv.magSf[f];
                    ph[f] += (rt[f] - ra[f]) * gf;
                    o1[f] = gf - pg[f] / ra[f];
                });
        }
        const auto rq = fv::fvc::reconstruct(dq);
        const scalar* r = rAU.internal().data();
        const scalar* rt = rAtU->internal().data();
        const Vec3* q = rq.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] += (rt[c] - r[c]) * q[c]; });
    }
    const fv::volScalarField& rAAtU = o.consistent ? *rAtU : rAU;
    const fv::surfaceScalarField& rhorAAtUf = o.consistent ? *rhorAtUf : rhorAUf;

    // Update the pressure BCs to ensure flux consistency.
    constrainPressureRho(pRgh, phiHbyA, rhorAAtUf.values().data() + ni);
    // OpenFOAM 13 correctBuoyantPressure: fvc::makeRelative(phiHbyA, rho, U)
    // after the fixedFluxPressure gradients (set from the absolute flux).
    if (io::foundationDialect() && meshMoving() && !ctx.overset()) makeFluxRelative(phiHbyA);

    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    const fv::LaplacianScheme lapS =
        schemes_.laplacian((o.consistent ? "laplacian(rhoRAtUf," : "laplacian(rhorAUf,") + pName + ")");
    // Transient part: fvc::ddt(rho) + psi*correction(fvm::ddt(p_rgh)).
    Array<scalar> ddtRho, corrDiag, corrSource;
    if (tr) pressureDdtTerms(ddtRho, corrDiag, corrSource);

    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        std::unique_ptr<fv::fvScalarMatrix> pEqn;
        if (tr) {
            // (ddt(rho) + psi*correction(ddt(p_rgh)) + div(phiHbyA)) - laplacian(rhorAUf, p_rgh)
            pEqn = std::make_unique<fv::fvScalarMatrix>(pRgh);
            scalar* D = pEqn->ldu().diag().data();
            scalar* S = pEqn->source().data();
            const scalar* cd = corrDiag.data();
            const scalar* cs = corrSource.data();
            const scalar* dr = ddtRho.data();
            const scalar* dv = divPhiHbyA.internal().data();
            const scalar* sr = o.Srho;  // == parcels.Srho()
            // == fvModels.source(psi, p_rgh, rho): OpenFOAM 13 clouds'
            // explicit Srho matrix, V-integrated (sum rhoTrans/dt).
            const scalar* sm = o.Smass;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    scalar s = cs[c] - V * dr[c];
                    s = s - V * dv[c];
                    if (sr) s += V * sr[c];
                    if (sm) s += sm[c];
                    D[c] = cd[c];
                    S[c] = s;
                });
            if (o.rhoOptions) fvOptions_->addSupNamed(*pEqn, rho_->name());
            *pEqn -= fv::fvm::laplacian(rhorAAtUf, pRgh, lapS, gradP);
        } else {
            // laplacian(rhorAUf, p_rgh) == div(phiHbyA)
            pEqn = std::make_unique<fv::fvScalarMatrix>(fv::fvm::laplacian(rhorAAtUf, pRgh, lapS, gradP) ==
                                                        divPhiHbyA.internal());
        }
        // reactingParcelFoam and rhoReactingBuoyantFoam set no reference level.
        // OpenFOAM 13 sets a reference level only for an incompressible
        // thermo (pressureReference's pRefRequired).
        const bool foundationNoRef = io::foundationCompressibleForms() && compressible;
        if (pRgh.needReference() && !o.reactingBuoyant && !o.parcelPRgh && !foundationNoRef) {
            // OpenFOAM 13 (steady too): p_rgh's reference value is pRefValue.
            const scalar ref =
                ((tr || io::foundationCompressibleForms()) && !compressible) ? pRefValue_ : cellValue(pRgh, pRefCell_);
            if (pRefCell_ >= 0) pEqn->setReference(pRefCell_, ref);
        }
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner =
            tr && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn->solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        // The conservative fluxes (the flux of the transient equation has
        // the opposite sign).
        const scalar sgn = tr ? scalar(1) : scalar(-1);
        auto fl = pEqn->flux();
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(
                nf,
                VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? (sgn > 0 ? a[f] + b[f] : a[f] - b[f]) : scalar(0); });
        }
        // Explicitly relax p_rgh for the momentum corrector, which uses the
        // flux of the relaxed pressure.
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, relaxFinal(o));
        if (!netForce_ && alpha >= 0 && pPrevIter_.size() == pRgh.internal().size() &&
            pPrevB_.size() == pRgh.boundary().size()) {
            relaxField(pRgh, pPrevIter_, pPrevB_, static_cast<scalar>(alpha));
            const std::vector<scalar> jumpValues = fv::saveJumpCyclicValues(pRgh);
            pRgh.evaluateCoupled();
            fv::restoreJumpCyclicValues(pRgh, jumpValues, io::v2412Dialect() && !io::foundationDialect());
            fl = pEqn->flux();
        }
        // U = HbyA + rAU*reconstruct((phig -+ flux)/rhorAUf)
        fv::surfaceScalarField q(ctx, "(phig-flux)/rhorAUf");
        {
            scalar* qo = q.values().data();
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* ra = rhorAUf.values().data();
            const scalar* rt = rhorAAtUf.values().data();
            if (o.consistent)
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        qo[f] = v.active(f) > 0 ? pg[f] / ra[f] + (sgn > 0 ? b[f] : -b[f]) / rt[f] : scalar(0);
                    });
            else
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        qo[f] = v.active(f) > 0 ? (sgn > 0 ? pg[f] + b[f] : pg[f] - b[f]) / ra[f] : scalar(0);
                    });
        }
        auto rec = fv::fvc::reconstruct(q);
        if (netForce_) {
            // OpenFOAM 13: netForce.relax(reconstruct(...), p_rgh's field
            // factor); U = HbyA + rAU*netForce; p_rgh itself is not relaxed.
            // OpenFOAM 13's GeometricField::relaxationFactor: on the final
            // iteration a missing "<name>Final" falls back to "<name>".
            const double an = alpha >= 0 ? alpha : fv::relaxFactor(case_.fvSolution(), "fields", pName, false);
            const scalar a = an >= 0 ? static_cast<scalar>(an) : scalar(1);
            Vec3* nf0 = netForce_->internal().data();
            const Vec3* rn = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { nf0[c] = a < 1 ? nf0[c] + a * (rn[c] - nf0[c]) : rn[c]; });
            // U takes the relaxed force.
            mem::copyBackendToBackend(rec.internal().data(), netForce_->internal().data(), nc * sizeof(Vec3));
        }
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAAtU.internal().data();
            const Vec3* rc = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
        }
        refreshMovingWallsCN(true);
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
        if (tr || io::foundationCompressibleForms()) updateK();
    }

    // p = p_rgh + rho*gh
    updateStaticPressure(false);
    evaluateTransformPatches(*pt_);
    fv::volScalarField& p = *pt_;
    const auto massShift = [&]() {
        fv::volScalarField psiP = scalarTemp(ctx, "(psi*p)");
        // OpenFOAM 13: the thermo's density (set at its last correct).
        if (io::foundationCompressibleForms())
            thermo_->rho(psiP);
        else
            product(psiP, psi, p);
        return (initialMass_ - domainIntegrate(ctx, psiP.internal().data())) / compressibility;
    };

    if (!tr) {
        continuityErrors();
        // OpenFOAM 13/14 steady: fvConstraints().constrain(p), and p_rgh
        // from p when it clipped.
        if (io::foundationCompressibleForms()) {
            // (p is calculated there: its correctBoundaryConditions() keeps
            // the clipped face values.)
            bool clipped = false;
            limitPressure(&clipped);
            if (clipped) {
                pRghFromP();
                pRgh.correctBoundaryConditions();
            }
        }
        // Closed volume: the pressure level from the reference value
        // (incompressible) or the initial mass.
        // (OpenFOAM 13: only a compressible thermo's level is corrected.)
        if (closedVolume && (compressible || !io::foundationCompressibleForms())) {
            shiftThermoPressure(compressible ? massShift() : pRefValue_ - cellValue(p, pRefCell_));
            pRghFromP();
        }
        // OpenFOAM 13: p.relax() (the thermodynamic pressure's own factor).
        if (io::foundationCompressibleForms()) relaxThermoPressure(relaxFinal(o));
        rhoFromThermo();
        // chtMultiRegionSimpleFoam limits rho to rhoMin and rhoMax;
        // buoyantSimpleFoam only does since v2606.
        if (!io::foundationDialect() && (!case_.region().empty() || io::esiVersion() >= 2606)) {
            const scalar lo = rhoMin_, hi = rhoMax_;
            scalar* r = rho_->internal().data();
            scalar* rb = rho_->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { r[c] = minS(maxS(r[c], lo), hi); });
            parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = minS(maxS(rb[b], lo), hi); });
            rho_->updateGhosts();
        }
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), relaxFinal(o));
        if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
            relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
        // rho min/max (cells and boundary faces).
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar mx = parallel::max(
            std::max(parallel_max<scalar>(
                         nc, VELA_LAMBDA(label c) { return rc[c]; }, -kGreat),
                     parallel_max<scalar>(
                         nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? rb[b] : -kGreat; }, -kGreat)));
        const scalar mn = parallel::min(
            std::min(-parallel_max<scalar>(
                         nc, VELA_LAMBDA(label c) { return -rc[c]; }, -kGreat),
                     -parallel_max<scalar>(
                         nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? -rb[b] : -kGreat; }, -kGreat)));
        log_ << "rho min/max : " << num(mn) << " " << num(mx) << "\n";
        return;
    }

    if (o.reactingBuoyant) {
        // rhoReactingBuoyantFoam: correctRho, dpdt, rhoEqn (rho itself is
        // reset from the thermo at the next corrector and the step's end).
        correctThermoRho(*psip0);
        updateDpdt();
        solveContinuity();
        compressibleContinuityErrors();
        return;
    }
    if (o.parcelPRgh) {
        // reactingParcelFoam: thermo.correctRho(psi*p - psip0), rhoEqn,
        // then the pressure limits (rho and p_rgh follow a limited p).
        correctThermoRho(*psip0);
        solveContinuity();
        compressibleContinuityErrors();
        if (limitPressure()) {
            p.correctBoundaryConditions();
            rhoFromThermo();
            pRghFromP();
        } else if (o.simpleRho) {
            rhoFromThermo();
        }
        updateDpdt();
        return;
    }
    if (io::foundationCompressibleForms()) {
        // OpenFOAM 13 isothermalFluid::correctBuoyantPressure: correctRho,
        // rhoEqn (rho kept until the step's end), then p from p_rgh with
        // that density; no closed-volume level correction in transient runs.
        // fvConstraints().constrain(p) is true only when limitPressure
        // clipped p.
        bool constrained = false;
        limitPressure(&constrained);
        correctThermoRho(*psip0);
        if (constrained) rhoFromThermo();
        solveContinuity();
        compressibleContinuityErrors();
        updateStaticPressure(false);
        evaluateTransformPatches(*pt_);
        // p.relax(): the thermodynamic pressure only (p_rgh keeps its value).
        relaxThermoPressure(relaxFinal(o));
        if (foundationSimpleRho()) {
            rhoFromThermo();
            relaxRhoField(relaxFinal(o));
        }
        // fvc::correctRhoUf(rhoUf, rho, U, phi): the face momentum on a
        // moving mesh.
        if (meshDynamic() && !ctx.overset()) correctRhoUf();
        updateDpdt();
        return;
    }
    limitPressure();
    if (pRgh.needReference()) {
        if (!compressible) {
            shiftThermoPressure(pRefValue_ - cellValue(p, pRefCell_));
        } else {
            shiftThermoPressure(massShift());
            correctThermoRho(*psip0);
            rhoFromThermo();
            pRghFromP();
            pRgh.correctBoundaryConditions();
        }
    } else {
        correctThermoRho(*psip0);
    }
    solveContinuity();
    compressibleContinuityErrors();
    rhoFromThermo();
    updateDpdt();
}

bool CompressibleSolver::foundationSimpleRho() const {
    if (!transient_ || !io::foundationCompressibleForms()) return false;
    return algorithmDict().getOrDefault<bool>("SIMPLErho", false);  // (io::Case maps simpleRho to it)
}

void CompressibleSolver::relaxRhoField(bool final) {
    const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), final);
    if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
        relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
}

void CompressibleSolver::relaxThermoPressure(bool final) {
    if (!pt_) return;
    const double a = fv::relaxFactor(case_.fvSolution(), "fields", pt_->name(), final);
    if (a >= 0 && ptPrevC_.size() == pt_->internal().size() && ptPrevB_.size() == pt_->boundary().size())
        relaxField(*pt_, ptPrevC_, ptPrevB_, static_cast<scalar>(a));
}

// ------------------------------------------------------------- SIMPLE

BuoyantSimpleSolver::BuoyantSimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region)
    : BuoyantSolver(caseDir, log, "SIMPLE", region) {
    // OpenFOAM 13 runs a steady case through its PIMPLE loop in SIMPLE
    // mode: alphat is set from nut at the start of each iteration.
    alphatAtPredict_ = io::foundationSteadyCorrectors() && foundationStress_;
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

void BuoyantSimpleSolver::iterate() {
    if (io::foundationSteadyCorrectors()) {
        // OpenFOAM 13's fluid module in SIMPLE mode: its stages (alphat
        // from nut, momentum, energy, nCorrectors pressure correctors,
        // turbulence).
        clearSolverRecords();
        foundationTransportPredict(true);
        foundationMomentum(false);
        foundationEnergy(false);
        foundationPressure(false, true);
        profileMark("pressure correction");
        return;
    }
    iterateBeforePressure();
    iteratePressure();
}

void BuoyantSimpleSolver::iterateBeforePressure() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    stageUEqn_ = assembleMomentumRho(false);
    if (d.getOrDefault<bool>("momentumPredictor", true)) solveMomentumPRgh(*stageUEqn_, false);
    solveEnergy(false);
}

void BuoyantSimpleSolver::iteratePressure() {
    const io::Dictionary& d = algorithmDict();
    PressureCorrectorOptions o;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    correctPressureBuoyant(*stageUEqn_, o);
    profileMark("pressure correction");
    correctTurbulence(false);
    profileMark("turbulence");
    stageUEqn_.reset();
}

int BuoyantSimpleSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    SteadyResidualHistory residualHistory;
    bool met = false, stopped = false;
    while (time_->running()) {
        storePrevIterRho();
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        iterate();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        const bool done = converged();
        residualHistory.record(algorithmDict().findDict("residualControl"), residuals_);
        met = done;
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFieldsRho();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFieldsRho(); })) {
            stopped = !done;
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    if (!met && !stopped) residualHistory.report(log_, "system/fvSolution SIMPLE");
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ------------------------------------------------------------- PIMPLE

namespace {
// OpenFOAM 13 fluid and isothermalFluid move meshes (a dynamicMeshDict mover).
bool foundationMover(const std::string& caseDir, const std::string& region) {
    if (!region.empty() || !io::foundationDialect()) return false;
    const std::string dm = caseDir + "/constant/dynamicMeshDict";
    try {
        if (!io::fileExists(dm)) return false;
        const io::Dictionary d = io::readDictionary(dm);
        if (d.found("mover")) return true;
        // (The refiner topology changer: fluid refines meshes too.)
        std::string topo;
        if (const io::Dictionary* t = d.findDict("topoChanger")) t->readIfPresent("type", topo);
        return topo == "refiner";
    } catch (const std::exception&) {
        return false;
    }
}
}  // namespace

BuoyantPimpleSolver::BuoyantPimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region,
                                         bool movingMesh, bool overset, bool reacting)
    : BuoyantSolver(caseDir, log, "PIMPLE", region, movingMesh || foundationMover(caseDir, region), overset, reacting) {
    if (meshMoving() && !ctx_->overset()) {
        const io::Dictionary& d = algorithmDict();
        if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false))
            io::refuse("dynamicMesh", "OpenFOAM 13 fluid on a moving mesh: moveMeshOuterCorrectors is not supported");
        if (reacting_ || hasSpecies())
            io::refuse("dynamicMesh", "OpenFOAM 13 multicomponentFluid on a moving mesh is not supported yet");
    }
    // OpenFOAM 13: the thermophysical transport's predict() sets alphat at
    // the start of the PIMPLE iteration (from the previous nut).
    alphatAtPredict_ = foundationStress_;
    singleRegionMotion_ = movingMesh && !overset && region.empty() && io::foundationDialect();
    if (io::foundationDialect())
        for (const std::string& name : io::foundationFvOptions(caseDir, region).parcelClouds) setUpParcelCloud(name);
    // The clouds fvModel (a foamMultiRun region's is set up by its solver).
    if (region.empty() && transient_ && hasSpecies()) setUpFoundationCloudModel();
}

bool BuoyantSolver::foundationFlow() const {
    if (!io::foundationDialect()) return true;
    const io::Entry* e = algorithmDict().findEntry("flow");
    if (!e) return true;
    e->markUsed();
    return algorithmDict().get<bool>("flow");
}

void BuoyantSolver::foundationTransportPredict(bool firstOuter) {
    // pimple.predictTransport(): the first outer iteration only, unless
    // transportPredictionFirst is off.
    const bool predictFirst = algorithmDict().getOrDefault<bool>("transportPredictionFirst", true);
    if (alphatAtPredict_ && alphat_ && (firstOuter || !predictFirst)) updateAlphat();
}

void BuoyantPimpleSolver::beginStep() {
    clearSolverRecords();
    storeOldTimesRho();
    if (hasSpecies())
        for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
}

void BuoyantPimpleSolver::outerCorrector(bool final, bool turbulence) {
    if (nonBuoyant_)
        io::refuse("foundationDialect", "a fluid region without p_rgh runs with OpenFOAM 13's foamMultiRun forms only");
    outerCorrectorBeforePressure(final);
    outerCorrectorPressure(final, turbulence);
}

void BuoyantPimpleSolver::outerCorrectorBeforePressure(bool final) {
    const io::Dictionary& d = algorithmDict();
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    if (!prevIterStored_) storePrevIterRho();
    prevIterStored_ = false;
    stageUEqn_ = assembleMomentumRho(final);
    if (momentumPredictor) {
        solveMomentumPRgh(*stageUEqn_, final);
        updateK();
    }
    // YEqn.H; the energy keeps its own div(phi,he) scheme (reactingFoam's
    // YEqn.H: one multivariate scheme for the species and the energy, and
    // the species solver settings "Yi" in every outer corrector).
    if (reacting_)
        solveSpecies(true, final);
    else if (hasSpecies())
        // OpenFOAM 13 multicomponentFluid: one multivariate scheme
        // (div(phi,Yi_h)) for the species and the energy.
        solveSpecies(foundationMulticomponent_, final);
    solveEnergy(final);
    heConvectionWeights_ = nullptr;
    heConvectionScheme_ = nullptr;
}

void BuoyantPimpleSolver::outerCorrectorPressure(bool final, bool turbulence) {
    const io::Dictionary& d = algorithmDict();
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    PressureCorrectorOptions o;
    o.transient = true;
    // OpenFOAM 13 multicomponentFluid runs isothermalFluid::correctBuoyantPressure.
    o.reactingBuoyant = reacting_ && !io::foundationCompressibleForms();
    if (io::foundationCompressibleForms()) o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    o.Smass = foundationCloudRhoSource();  // fvModels.source(psi, p_rgh, rho)
    o.finalOuter = final;
    for (label corr = 1; corr <= nCorr; ++corr) {
        o.finalCorrector = corr == nCorr;
        correctPressureBuoyant(*stageUEqn_, o);
        profileMark("pressure correction");
    }
    if (turbulence) correctTurbulence(final);
    profileMark("turbulence");
    stageUEqn_.reset();
}

void BuoyantPimpleSolver::foundationMoveMesh(bool final) {
    if (!meshMoving()) return;
    const io::Dictionary& d = algorithmDict();
    if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false))
        io::refuse("dynamicMesh", "moveMeshOuterCorrectors in a foamMultiRun region");
    // fluid::preSolve: divrhoU = div(absolute(phi)) on the mesh before the
    // move, for correctPhi.
    // (After a meshToMesh swap the rebuilt solver has the divrhoU of the
    // old mesh, mapped.)
    // OpenFOAM 13/14: divrhoU when correctPhi is on or the mesh has a topology
    // changer; the flux correction when correctPhi is on or the topology
    // changed (motionCorrector: correctPhi || topoChanged()).
    const bool correctPhiOn = d.getOrDefault<bool>("correctPhi", true);
    if ((correctPhiOn || foundationTopoChanging()) && !(topoChanged_ && divRhoUMapped_)) storeDivRhoU();
    moveMesh(correctPhiOn || topoChanged_, final);
    // buoyancy::moveMesh: gh and ghf on the moved mesh.
    if (gh_ && ghf_) makeGh(false);
    topoChanged_ = false;
}

void BuoyantSolver::foundationMomentum(bool final) {
    const io::Dictionary& d = algorithmDict();
    storePrevIterRho();
    stageUEqn_ = assembleMomentumRho(final);
    if (d.getOrDefault<bool>("momentumPredictor", true)) {
        // No buoyancy: UEqn == -grad(p), as the single-region fluid.
        if (nonBuoyant_)
            solveMomentum(*stageUEqn_, final);
        else
            solveMomentumPRgh(*stageUEqn_, final);
        updateK();
    }
}

void BuoyantSolver::foundationEnergy(bool final) {
    if (reacting_)
        solveSpecies(true, final);
    else if (hasSpecies())
        // OpenFOAM 13 multicomponentFluid: one multivariate scheme
        // (div(phi,Yi_h)) for the species and the energy.
        solveSpecies(foundationMulticomponent_, final);
    solveEnergy(final);
    heConvectionWeights_ = nullptr;
    heConvectionScheme_ = nullptr;
}

void BuoyantSolver::foundationPressure(bool final, bool turbulence) {
    const io::Dictionary& d = algorithmDict();
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    PressureCorrectorOptions o;
    o.transient = transient_;
    o.reactingBuoyant = reacting_;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    o.Smass = foundationCloudRhoSource();  // fvModels.source(psi, p_rgh, rho)
    o.finalOuter = final;
    if (nonBuoyant_ || io::foundationCompressibleForms()) o.consistent = d.getOrDefault<bool>("consistent", false);
    // Steady: OpenFOAM 13's SIMPLE mode runs the nCorrectors correctors
    // too (v1912's SIMPLE applications one).
    const label n = transient_ || io::foundationSteadyCorrectors() ? nCorr : 1;
    for (label corr = 1; corr <= n; ++corr) {
        o.finalCorrector = corr == n;
        if (nonBuoyant_)
            correctPressureRho(*stageUEqn_, o);
        else
            correctPressureBuoyant(*stageUEqn_, o);
    }
    if (turbulence) correctTurbulence(final);
    stageUEqn_.reset();
}

void BuoyantPimpleSolver::step() {
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    // OpenFOAM 13 (isothermalFluid::preSolve): divrhoU of the mesh before
    // the move; then, in the first outer iteration, mesh.move(),
    // buoyancy.moveMesh() (gh, ghf), correctPhi from rhoUf, the relative
    // flux, and correctDensity (the rhoEqn).
    const bool moving = meshMoving() && !ctx_->overset();
    const bool correctPhi = moving && d.getOrDefault<bool>("correctPhi", true);
    // OpenFOAM 13 (fluidSolver::readControls) reads correctPhi on static meshes too.
    if (io::foundationDialect()) d.findEntry("correctPhi");
    // (A mover the solver was started with moves in foundationMoveMesh.)
    const bool ownMove = moving && !singleRegionMotion_;
    if (moving) d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    if (ownMove && correctPhi) storeDivRhoU();
    beginStep();
    if (ownMove) {
        log_ << "PIMPLE: iteration 1\n";
        moveMesh(correctPhi, nOuter == 1);
        makeGh(false);
        profileMark("mesh motion");
    }
    // OpenFOAM 13 fluid: fvModels().correct() at the start of the first
    // PIMPLE iteration, before rhoEqn (a parcel cloud with outerCorrectors
    // off moves once per time step).
    // OpenFOAM 13 moveMesh() on the first PIMPLE iteration, before
    // fvModels().correct() and the predictors.
    // (The predictors after a flux correction: foundationPredictorsFinal.)
    bool predictorsNonFinal = false;
    if (singleRegionMotion_) {
        if (moving) log_ << "PIMPLE: iteration 1\n";
        predictorsNonFinal = meshMoving() && (d.getOrDefault<bool>("correctPhi", true) || topoChanged_);
        foundationMoveMesh(nOuter == 1);
        profileMark("mesh motion");
    }
    // The refiner changed the mesh before this step (a solver rebuilt on it):
    // motionCorrector's buoyancy.moveMesh() and, as mesh.topoChanged(), phi
    // from the mapped rhoUf made to the mapped divrhoU (CorrectPhi).
    const bool topoStep = topoChanged_ && !moving && refinement_;
    if (topoStep) {
        log_ << "PIMPLE: iteration 1\n";
        makeGh(false);
        correctPhiTopoChange();
        predictorsNonFinal = true;
        profileMark("mesh motion");
    }
    predictorsNonFinal = !foundationPredictorsFinal(predictorsNonFinal);
    evolveParcelCloud();
    if (case_.region().empty()) evolveFoundationCloud();
    // OpenFOAM 13 stores the previous iterates at the top of the PIMPLE
    // loop, before prePredictor's rhoEqn: rho's is the thermo's density.
    prevIterStored_ = io::foundationCompressibleForms();
    if (prevIterStored_) storePrevIterRho();
    // (buoyantPimpleFoam skips it with SIMPLErho from v2112.)
    const bool skipRhoEqn =
        foundationSimpleRho() || (io::esiSince(2112) && !reacting_ && d.getOrDefault<bool>("SIMPLErho", false));
    if (!skipRhoEqn) solveContinuity();  // rhoEqn.H
    OuterLoop loop(*this, d, nOuter, !moving && !topoStep);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        // OpenFOAM 13 parcel::solve clears the carrier equations before
        // cloud::solve, which returns at once after the first iteration
        // (outerCorrectors off): the later iterations have no cloud source.
        // OpenFOAM 14's cloud fvModel does not call solve after the first
        // iteration, so the first iteration's source stays for all of them.
        if (outer == 2 && io::foundationVersion() < 14) clearParcelCloudSource();
        foundationTransportPredict(outer == 1);
        if (outer == 1 && predictorsNonFinal) {
            outerCorrectorBeforePressure(false);
            outerCorrectorPressure(final, !turbFinalOnly || final);
        } else {
            outerCorrector(final, !turbFinalOnly || final);
        }
    }
    if (topoStep) topoChanged_ = false;
    rhoFromThermo();
    // postSolve: rhoUf from the updated density (whenever rhoUf exists: a
    // mesh that moves or changes topology).
    if (moving || (refinement_ && momentumUf_ && io::foundationDialect())) correctRhoUf();
    syncWaveZeta();
}

int BuoyantPimpleSolver::run() {
    scalar mean = 0, co = 0;
    // rhoReactingBuoyantFoam with local time stepping: reactingFoam's
    // setRDeltaT.H each iteration, no Courant number or time-step control.
    if (!resuming_) {
        if (!lts_) {
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            adjustDeltaT(true, co);
        }
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // A solver rebuilt on a refined mesh continues this time step.
            resuming_ = false;
        } else {
            if (lts_) {
                // (OpenFOAM 13 and 14's fluid module: rhoPimpleFoam's)
                if (reacting_)
                    setRDeltaTReacting(false, nullptr);
                else
                    setRDeltaT();
            } else {
                courantNumberRho(mean, co);
                log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
                adjustDeltaT(false, co);
            }
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            // OpenFOAM 13/14 fluid: the refiner changes the mesh before the
            // step (isothermalFluid::preSolve).
            if (refinement_ && refineMesh()) return 0;  // rebuilt on the new mesh
        }
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        step();
        ++nIterations_;
        if (time_->writeTime()) {
            writeFieldsRho();
            writeParcelCloud();
            writeFoundationCloud(case_.dataDir() + "/" + time_->timeName());
        }
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] {
                writeFieldsRho();
                writeFoundationCloud(case_.dataDir() + "/" + time_->timeName());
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
