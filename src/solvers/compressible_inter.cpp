// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two compressible phases with a VOF interface (vela/solvers/
// compressible_inter.hpp), OpenFOAM compressibleInterFoam on a static mesh.
// The term order follows OpenFOAM's expressions so that the round-off of the
// two codes stays comparable.
#include "vela/solvers/compressible_inter.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/inter_iso.hpp"
#include "vela/thermo/thermo_kernels.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// Laminar mixture wall conductivity on every boundary face: sum over the
// phases of alpha_i kappa_i(p, T_i) (v2412 kappaMethod fluidThermo). A free
// function: nvcc refuses device lambdas inside a constructor's lambda.
Array<scalar> phaseBoundaryKappa(const thermo::FluidThermo& th, label nb) {
    Array<scalar> k(nb);
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const scalar* pb = th.p().boundary().data();
    const scalar* Tb = th.T().boundary().data();
    scalar* ko = k.data();
    thermo::forThermoFaces(
        mv, 0, nb, VELA_LAMBDA(label b, const thermo::ThermoProperties& tp) { ko[b] = tp.kappa(pb[b], Tb[b]); });
    return k;
}

Array<scalar> mixtureBoundaryKappa(const thermo::FluidThermo& t1, const thermo::FluidThermo& t2,
                                   const fv::volScalarField& alpha1, const fv::volScalarField& alpha2, label nb) {
    Array<scalar> out = phaseBoundaryKappa(t1, nb);
    const Array<scalar> k2 = phaseBoundaryKappa(t2, nb);
    scalar* o = out.data();
    const scalar* kb = k2.data();
    const scalar* a1 = alpha1.boundary().data();
    const scalar* a2 = alpha2.boundary().data();
    parallel_for(nb, VELA_LAMBDA(label b) { o[b] = a1[b] * o[b] + a2[b] * kb[b]; });
    return out;
}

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

// 1 on the boundary faces where an assignment to p_rgh takes the value, 0
// on patches that fix it (fixedValue and the like keep their values, as
// OpenFOAM's assignment leaves them).
Array<scalar> assignableFaces(const fv::volScalarField& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.fixesValue() || pf.assignable()) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

template <class T>
void zeroedArray(Array<T>& a, label n) {
    a = Array<T>(n);
    T* d = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { d[i] = T{}; });
}

// Face values interpolated linearly (boundary faces: the boundary values),
// zero on inactive faces.
// thermo.T() = T (cells and boundary faces), so that the thermo's Newton
// iteration for T starts from the solved temperature (correctThermo).
void copyTemperature(const fv::volScalarField& from, fv::volScalarField& to) {
    const scalar* fi = from.internal().data();
    const scalar* fb = from.boundary().data();
    scalar* ti = to.internal().data();
    scalar* tb = to.boundary().data();
    parallel_for(from.internal().size(), VELA_LAMBDA(label c) { ti[c] = fi[c]; });
    parallel_for(from.boundary().size(), VELA_LAMBDA(label b) { tb[b] = fb[b]; });
}

Array<scalar> faceValues(const fv::volScalarField& f) {
    auto fi = fv::fvc::interpolate(f);
    return std::move(fi.values());
}

// dst = src on the active faces, zero elsewhere (a free function: CUDA
// cannot take a device lambda inside a constructor).
void copyActiveFaces(const fv::FvView v, const Vec3* src, Vec3* dst) {
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { dst[f] = v.active(f) != 0 ? src[f] : Vec3{}; });
}

}  // namespace

// ============================================================== set-up

CompressibleInterSolver::CompressibleInterSolver(const std::string& caseDir, std::ostream& log, bool movingMesh,
                                                 bool isoAdvector, const std::string& region, bool overset)
    : InterSolver(caseDir, log,
                  [&] {
                      DeferSetup d;
                      d.movingMesh = movingMesh;
                      d.region = region;
                      d.overset = overset;
                      // compressibleInterFoam's UEqn has no MRF.correctBoundaryVelocity.
                      d.mrf = MRFUse::noBoundaryVelocity;
                      d.layerChanges = movingMesh;
                      // OpenFOAM 13/14 compressibleVoF with the refiner
                      // (v1912/v2412 dynamicRefineFvMesh is not validated).
                      d.refiningMesh = !overset && (io::foundationDialect() || (movingMesh && io::v2412Dialect()));
                      // OpenFOAM 13 compressibleVoF: fvMeshStitcher at each move.
                      d.stitchMovingCouples = movingMesh;
                      return d;
                  }()),
      dym_(movingMesh) {
    if (lts_)
        io::refuse("compressibleInterFoamLTS",
                   "local time stepping (localEuler) in compressibleInterFoam cases is not implemented yet");
    for (const char* term :
         {"ddt(alpha)", "ddt(rho,U)", "ddt(U)", "ddt(rho,T)", "ddt(p_rgh)", "ddt(rho,K)", "ddt(rho)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("compressibleInterFoamDdt",
                       case_.fvSolution().sourceName() + ": ddtSchemes " + term +
                           " must be Euler in compressibleInterFoam cases (CrankNicolson is not implemented yet)");
    }
    const bool twoPhaseTransport = turbulenceProps_->simulationType == "twoPhaseTransport";
    const bool filmApp = case_.control().application == "compressibleInterFilmFoam";
    // Options: VoFSolidificationMeltingSource (compressibleInterFilmFoam
    // only, as in v1912), and with twoPhaseTransport the phase-limit
    // stabilisation of a Maxwell phase (checked there).
    for (const auto& o : fvOptions_->options()) {
        if (o->type() == "foundationVoFTurbulenceDamping" && io::foundationDialect()) {
            vofDamping_ = true;
        } else if (o->type() == "foundationMassSource" && io::foundationDialect()) {
            // OpenFOAM 14 massSource of one phase.
            const auto* ps = dynamic_cast<const fv::VoFPhaseSource*>(o.get());
            if (!ps || ps->phaseFraction().empty())
                io::refuse("compressibleVoF", o->name() +
                                                  ": a massSource in compressibleVoF needs a `phase` (the mixture "
                                                  "source is not supported)");
            phaseMass_ = true;
        } else if (o->type() == "explicitPorositySource" && io::foundationDialect()) {
            // OpenFOAM 13 porosityForce (fvModels.source(rho, U)): the
            // mixture rho and rho nu = alpha1 mu1 + alpha2 mu2.
            porosity_ = true;
        } else if (o->type() == "VoFSolidificationMeltingSource") {
            if (!filmApp)
                io::refuse("compressibleInterFoamFvOptions",
                           o->name() +
                               ": VoFSolidificationMeltingSource is an option of compressibleInterFilmFoam "
                               "only (OpenFOAM v1912 does not know it elsewhere)");
            vofMelting_ = true;
        } else if (!twoPhaseTransport) {
            io::refuse("compressibleInterFoamFvOptions",
                       "fvOptions in compressibleInterFoam cases are not implemented yet (except "
                       "VoFSolidificationMeltingSource in compressibleInterFilmFoam): " +
                           o->name() + " (" + o->type() + ")");
        }
    }
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        if (d->getOrDefault<bool>("transonic", false))
            io::refuse("compressibleInterFoamTransonic",
                       "PIMPLE transonic yes in compressibleInterFoam cases is not implemented yet");
    }
    if (isoAdvector) {
        if (movingMesh || meshDynamic())
            io::refuse("compressibleInterIsoFoamDynamic",
                       "compressibleInterIsoFoam on a moving or refining mesh is not implemented yet");
        for (const Patch& p : polyMeshRef().patches) {
            if (p.type != "processor" && functionObjects::isCoupledPatchType(p.type))
                io::refuse("compressibleInterIsoFoamCoupled",
                           "compressibleInterIsoFoam with " + p.type + " patches is not implemented yet");
        }
    }
    readThermo();
    if (foundation_ && (filmApp || vofMelting_))
        io::refuse("compressibleVoF",
                   "OpenFOAM Foundation compressibleVoF cases are supported without surface films or melting sources");
    if (foundation_ && twoPhaseTransport && (dym_ || movingMesh))
        io::refuse("compressibleVoF",
                   "OpenFOAM Foundation compressibleVoF with simulationType twoPhaseTransport "
                   "on a moving mesh is not implemented yet");
    // With twoPhaseTransport readPhaseTransport takes the phase-limit
    // stabilisation and refuses any other fvModel.
    bool otherModels = false;
    for (const auto& o : fvOptions_->options())
        otherModels =
            otherModels || (o->type() != "explicitPorositySource" && o->type() != "foundationVoFTurbulenceDamping" &&
                            o->type() != "foundationMassSource");
    if (foundation_ && !twoPhaseTransport && otherModels)
        io::refuse("compressibleVoF",
                   "fvModels in OpenFOAM Foundation compressibleVoF cases are not implemented yet "
                   "(except VoFTurbulenceDamping, porosityForce and a phase massSource)");
    if (phaseMass_ && (porosity_ || twoPhaseTransport || dym_ || movingMesh || isoAdvector))
        io::refuse("compressibleVoF",
                   "a phase massSource together with porosityForce, twoPhaseTransport, a moving mesh or "
                   "isoAdvector is not supported yet");
    readGravity();
    foundationVoF_ = foundation_;
    // OpenFOAM Foundation compressibleVoF keeps its static-mesh forms on a
    // moving mesh (with the mesh's old volumes and fluxes); the v1912
    // compressibleInterDyMFoam formulation is its own.
    fdym_ = dym_ && foundation_;
    dym_ = dym_ && !foundation_;
    if (isoAdvector)
        readIsoAlphaControls();
    else
        readAlphaControls();
    trackAlphaPhiMean_ = true;
    initCompressibleFields();
    if (foundation_) storeFoundationThermoFields();
    // Wall conductivity for temperature conditions coupled to another world
    // (v2412 kappaMethod fluidThermo: the mixture turbulence's kappaEff,
    // laminar sum over the phases of alpha_i kappa_i(p, T_i)).
    ctx_->registry().setBoundaryKappaEff([this, phaseModels = twoPhaseTransport] {
        if (turbulenceProps_->simulationType != "laminar" || phaseModels)
            io::refuse("coupledTemperature",
                       "kappaMethod fluidThermo of compressibleInterFoam with a turbulence "
                       "model (laminar is supported)");
        return mixtureBoundaryKappa(*thermo1_, *thermo2_, *alpha1_, *alpha2_, ctx_->nBoundaryFaces());
    });
    momentumSp_ = &contErr_;
    // The model's laminar viscosity mu/rho needs the mixture mu.
    updateViscosity();
    if (overset && (twoPhaseTransport || foundation_ || isoAdvector))
        io::refuse("overset", "overCompressibleInterDyMFoam: one mixture turbulence model, OpenFOAM v2412 cases");
    if (twoPhaseTransport) {
        // A model per phase; the mixture model is a placeholder (laminar,
        // never used for the stress).
        turbulenceProps_->simulationType = "laminar";
        turbulenceProps_->model.clear();
        createTurbulence();
        readPhaseTransport();
        correctPhasePhi();
    } else if (overset) {
        setupOverset();
        // Validated against v2412 only (v1912 has no such solver).
        if (!v24_)
            io::refuse("overset",
                       "overCompressibleInterDyMFoam: only OpenFOAM v2412 cases (a v2412 controlDict banner or "
                       "the v2412 holeLayers/useLayer keys)");
        createTurbulence(nullptr, false);
        detail::refuseOversetTurbulence("overCompressibleInterDyMFoam", turbulence_->type());
        if (turbulence_->type() != "Stokes") {
            // The stencil is computed here, but v2412's validate() runs
            // on an unbuilt one (see validateOnUnbuiltStencil).
            overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
            detail::validateOnUnbuiltStencil(*ctx_, overset_, [&] { turbulence_->validate(); });
        }
    } else {
        createTurbulence();
    }
    createAlphat();
    if (case_.control().application == "compressibleInterFilmFoam") {
        // createSurfaceFilmModel.H: SLGThermo of the first phase's thermo.
        SurfaceFilm::Primary pf;
        pf.U = U_.get();
        pf.p = pStatic_.get();
        pf.rho = rho_.get();
        pf.T = T_.get();
        pf.thermoFile = case_.constantDir() + "/thermophysicalProperties." + phase1_;
        pf.alpha1 = alpha1_.get();
        pf.rho1 = thermo1_->rhoField();
        pf.he1 = &thermo1_->he();
        film_ = SurfaceFilm::New(case_, *ctx_, g_, pf, startTimeName_, log_);
        // SLGThermo reads the phase's liquids (the film liquid's source).
        if (film_)
            if (const io::Entry* e = thermo1_->settings().dict.findEntry("liquids"))
                if (e->isDict())
                    for (const io::Entry* x : e->dict().entries()) x->markUsed();
        if (film_ && !film_->transfersMass() && film_->phaseChange())
            io::refuse("compressibleInterFilmFoam", "surface film phase change is not supported");
    }
    if (porosity_ || phaseMass_) fvOptions_->setDensity(rho_.get(), mu_.get());
    if (phaseMass_ && (film_ || filmTransfer_.active || cavitation_.model >= 0 || vofCloud_))
        io::refuse("compressibleVoF",
                   "a phase massSource together with a film, VoFCavitation or clouds is not supported yet");
    if (vofDamping_) {
        // OpenFOAM 13 compressible::VoFTurbulenceDamping: the density-weighted
        // turbulence equations take alpha_i rho_i nu_i^2 of the phases.
        fvOptions_->setDensity(rho_.get(), mu_.get());
        fvOptions_->setVoFMixture([this] {
            fv::OptionsHost::VoFMixture m;
            m.alpha1 = alpha1_.get();
            m.alpha2 = alpha2_.get();
            m.rho1 = thermo1_->rhoField();
            m.rho2 = thermo2_->rhoField();
            m.mu1 = &thermo1_->mu();
            m.mu2 = &thermo2_->mu();
            return m;
        });
    }
    if (vofMelting_) {
        // fvOptions(rho, U) and fvOptions(rho, T): the mixture density.
        fvOptions_->setDensity(rho_.get(), mu_.get());
        fv::VoFMeltingBinding b;
        b.alpha1 = alpha1_.get();
        b.thermo1 = thermo1_.get();
        b.T = T_.get();
        b.rhoOld = [this]() -> const scalar* { return rho0_.data(); };
        b.schemes = &schemes_;
        for (const auto& o : fvOptions_->options()) fv::bindVoFSolidificationMelting(*o, b);
    }
    if (isoAdvector) {
        refuseIsoContactAngle(isoControls_, *alpha1_);
        isoAdv_ = std::make_unique<fv::IsoAdvection>(polyMeshRef(), isoControls_);
        // Before the first reconstruction: the v2412 stencil reaches across
        // the processor patches.
        if (parallel::nRanks() > 1)
            isoAdv_->setProcessorPatches(parallel::processorPatches(polyMeshRef(), case_.meshExtras()));
        // The `interface` sampled surface (v2412 reconstructionScheme).
        if (isoControls_.v2412)
            functionObjectHost().reconstructedInterface = [this](std::vector<label>& cells,
                                                                 std::vector<std::vector<Vec3>>& faces) {
                // v2412 reconstructs again, once per time step, from the alpha of
                // the end of the step (reconstructionSchemes::alreadyReconstructed).
                if (interfaceSurfaceStep_ != time_->timeIndex()) {
                    interfaceSurfaceStep_ = time_->timeIndex();
                    mem::synchronize();
                    std::vector<scalar> a = alpha1_->internalToHost();
                    a.resize(static_cast<std::size_t>(ctx_->nCells()));
                    std::vector<Vec3> u = U_->internalToHost();
                    u.resize(static_cast<std::size_t>(ctx_->nCells()));
                    isoAdv_->reconstructV2412(a, alpha1_->boundaryToHost(), u, time_->deltaT());
                }
                isoAdv_->interfaceSurface(cells, faces);
            };
        // createUf.H: Uf (read if present, else interpolate(U)), kept and
        // written on the static mesh for ddtCorr(U, Uf).
        staticUf_ = true;
        Uf_ = Array<Vec3>(ctx_->nFaces());
        if (case_.hasField("Uf", startTimeName_)) {
            Uf_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf", startTimeName_)));
        } else {
            const auto Ui = fv::fvc::interpolate(*U_);
            copyActiveFaces(ctx_->view(), Ui.values().data(), Uf_.data());
        }
        UfOld_ = Uf_.clone();
        // The mixture mu of the start (twoPhaseMixtureThermo constructor).
        updateViscosity();
    }
    if (overset) {
        // createUf.H (no correctPhi in the time loop).
        setupMeshMotion();
        restartMovingWalls();
    }
    if (dym_ || fdym_) {
        if (!meshDynamic())
            io::refuse("dynamicMesh", "compressibleInterDyMFoam needs a moving mesh (constant/dynamicMeshDict with a "
                                      "motion solver)");
        if (fdym_ && refinement_) {
            const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
            // Without correctPhi OpenFOAM 13/14 form divU0 on the refined
            // mesh from the mapped flux, whose values on the new faces
            // follow hexRef8's master faces (not reproduced yet).
            if (pd && !pd->getOrDefault<bool>("correctPhi", true))
                io::refuse("dynamicMesh",
                           "compressibleVoF with the refiner and correctPhi no is not supported yet (use correctPhi "
                           "yes, the default)");
        }
        // createUf.H.
        setupMeshMotion();
        correctPhiDivU_ = &divU0_;
        if (dym_ && io::caseOverlay() && case_.hasField("divU0", startTimeName_) &&
            case_.hasField("divUp", startTimeName_)) {
            std::vector<scalar> cells, boundary;
            readCellFieldValues(*ctx_, case_.readField("divU0", startTimeName_), cells, boundary);
            divU0_ = Array<scalar>(cells);
            readCellFieldValues(*ctx_, case_.readField("divUp", startTimeName_), cells, boundary);
            divUp0_ = Array<scalar>(cells);
            mappedDivergences_ = true;
        } else if (fdym_ && refinement_ && io::caseOverlay() && case_.hasField("divU0", startTimeName_)) {
            // OpenFOAM 13 VoFSolver::preSolve forms divU0 (with correctPhi)
            // before the refiner changes the mesh, which maps it.
            std::vector<scalar> cells, boundary;
            readCellFieldValues(*ctx_, case_.readField("divU0", startTimeName_), cells, boundary);
            divU0_ = Array<scalar>(cells);
            mappedDivergences_ = true;
        }
        if (dym_) {
            // CorrectPhi(U, phi, p, rAUf = 1, divU): pcorr is fixed where p
            // (not p_rgh) is.
            correctPhiPressure_ = pStatic_.get();
        } else {
            // OpenFOAM 13 VoFSolver: rAU of the last pressure corrector,
            // 1 before the first.
            if (refinement_ && io::caseOverlay() && case_.hasField("rAU", startTimeName_))
                // A solver rebuilt on a refined mesh: the mapped rAU.
                motionRAU_ = std::make_unique<fv::volScalarField>(
                    makeVolField<scalar>(*ctx_, case_.readField("rAU", startTimeName_)));
            else
                motionRAU_ = std::make_unique<fv::volScalarField>(*ctx_, "rAU", scalar(1), "calculated");
        }
    }
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

void CompressibleInterSolver::readThermo() {
    log_ << "Constructing twoPhaseMixtureThermo\n\n";
    std::string file = case_.constantDir() + "/thermophysicalProperties";
    // OpenFOAM Foundation compressibleVoF: constant/phaseProperties (phases,
    // sigma, totalInternalEnergy) and physicalProperties.<phase>.
    foundation_ = io::foundationDialect() && !io::fileExists(file) &&
                  io::fileExists(case_.constantDir() + "/phaseProperties");
    if (foundation_) file = case_.constantDir() + "/phaseProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(tp, file, {});
    const auto phases = tp.get<std::vector<std::string>>("phases");
    if (phases.size() != 2) throw std::runtime_error(file + ": phases must name two phases");
    phase1_ = phases[0];
    phase2_ = phases[1];
    if (foundation_) {
        pMin_ = -std::numeric_limits<scalar>::max();
        totalInternalEnergy_ = tp.getOrDefault<bool>("totalInternalEnergy", true);
        const std::string alphaName = "alpha." + phase1_;
        const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
        vDotResidualAlpha_ = ad.getOrDefault<scalar>("vDotResidualAlpha", 1e-4);
        const io::FoundationOptions fo = io::foundationFvOptions(case_.dir(), case_.region());
        for (const auto& [field, min] : fo.bounds) {
            hasPBound_ = true;
            pBound_ = static_cast<scalar>(min);
        }
        readCavitation(fo.vofCavitation);
        readFilmTransfer(fo.vofFilmTransfer);
        readVoFClouds(fo.vofClouds);
        const std::string pRefFile = case_.constantDir() + "/pRef";
        if (io::fileExists(pRefFile)) {
            static thread_local io::Dictionary pr;
            pr = io::readDictionary(pRefFile, case_.parseOptions());
            pRef_ = plainValue(pr, "value");
        }
    } else {
        pMin_ = plainValue(tp, "pMin");
    }
    readSigma(tp, file, foundation_);

    // T and p of the mixture; each phase's thermo starts from a copy of T
    // (OpenFOAM writes T.<phase> from T and reads it back).
    log_ << "Reading field T\n\n";
    Tdata_ = case_.readField("T", startTimeName_);
    T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, Tdata_));
    log_ << "Reading field p\n\n";
    pData_ = case_.readField("p", startTimeName_);
    pStatic_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, pData_));
    ctx_->registry().add(*pStatic_);
    ctx_->registry().add(*T_);
    if (foundation_) {
        // OpenFOAM 13 and 14 build each phase's thermo from the case's
        // T.<phase> (its first density comes from it) and only then set it
        // to T; v2412 and v1912 write T.<phase> from T. VelaCFD starts each
        // phase from T, so a T.<phase> that differs is refused.
        for (const std::string& ph : {phase1_, phase2_}) {
            if (!case_.hasField("T." + ph, startTimeName_)) continue;
            const io::FieldData tp = case_.readField("T." + ph, startTimeName_);
            if (!io::sameValues(tp, Tdata_, static_cast<std::size_t>(ctx_->nCells())))
                io::refuse("compressibleVoF", startTimeName_ + "/T." + ph +
                                                  " differs from T: OpenFOAM 13 and 14 start the phase's density from "
                                                  "T." +
                                                  ph + ", VelaCFD starts it from T");
        }
    }
    const auto makeThermo = [&](const std::string& phase) {
        thermo::ThermoSettings s = thermo::readThermophysicalProperties(case_, phase);
        if (s.type != "heRhoThermo")
            io::refuse("thermophysicalProperties", s.file + ": type " + s.type +
                                                       " is not implemented for compressibleInterFoam phases "
                                                       "(heRhoThermo)");
        // OpenFOAM 13's eConst/hConst sensible energy is Cv (T - Tref) +
        // esRef with Tref = Tstd by default (v1912: Cv T). The level matters
        // where phases exchange mass (VoFCavitation: contErr_i e_i).
        if (foundation_ && (s.props.capacity == thermo::ThermoProperties::eConst ||
                            s.props.capacity == thermo::ThermoProperties::hConst) &&
            s.props.Tref == 0 && s.props.heRef == 0)
            s.props.Tref = static_cast<scalar>(298.15);
        io::FieldData td = Tdata_;
        td.name = "T." + phase;
        return std::make_unique<thermo::FluidThermo>(*ctx_, std::move(s), std::move(td), *pStatic_);
    };
    thermo1_ = makeThermo(phase1_);
    thermo2_ = makeThermo(phase2_);
    if (!sigmaLiquidPhase_.empty()) {
        const thermo::FluidThermo* t = sigmaLiquidPhase_ == phase1_   ? thermo1_.get()
                                       : sigmaLiquidPhase_ == phase2_ ? thermo2_.get()
                                                                      : nullptr;
        if (!t || t->properties().capacity != thermo::ThermoProperties::liquidCapacity)
            io::refuse("surfaceTension", file + ": sigma liquidProperties needs phase " + sigmaLiquidPhase_ +
                                             " to be one of the phases with a liquid thermo (properties liquid)");
    }
}

void CompressibleInterSolver::sigmaValues(Array<scalar>& cells, Array<scalar>& boundary) const {
    // OpenFOAM's liquidThermo::sigma(): sigma(p, T) of the liquid on cells
    // and boundary faces, at the current temperature.
    const thermo::FluidThermo& t = sigmaLiquidPhase_ == phase1_ ? *thermo1_ : *thermo2_;
    const thermo::ThermoProperties tp = t.properties();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    cells = Array<scalar>(nc);
    boundary = Array<scalar>(nb);
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    const scalar* Ti = t.T().internal().data();
    const scalar* Tb = t.T().boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tp.liquidSigma(Ti[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = tp.liquidSigma(Tb[b]); });
}

void CompressibleInterSolver::initCompressibleFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();

    const std::string a1 = "alpha." + phase1_;
    log_ << "Reading field " << a1 << "\n\n";
    alpha1data_ = case_.readField(a1, startTimeName_);
    alpha1_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alpha1data_));
    alpha2_ = std::make_unique<fv::volScalarField>(calculated(ctx, "alpha." + phase2_));
    {
        scalar* oi = alpha2_->internal().data();
        scalar* ob = alpha2_->boundary().data();
        const scalar* ai = alpha1_->internal().data();
        const scalar* ab = alpha1_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = scalar(1) - ai[i]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label i) { ob[i] = scalar(1) - ab[i]; });
        if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    }
    alphaOld_ = alpha1_->internal().clone();
    ctx_->registry().add(*alpha1_);

    {
        scalar s[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(s, 2);
        deltaN_ = startValue("deltaN", scalar(1e-8) / std::cbrt(s[0] / s[1]));
    }
    K_ = std::make_unique<fv::volScalarField>(calculated(ctx, "interfaceProperties:K"));
    nHatf_ = std::make_unique<fv::surfaceScalarField>(ctx, "nHatf", scalar(0));
    correctInterface();

    // Rebuilt on a changed mesh: the phases' densities as mapped. v1912 and
    // v2412 update them by psi (p_rgh - p_rgh_0) in the pressure corrector,
    // so they are not rho(p, T) of the mapped p and T. OpenFOAM 13/14's
    // refiner maps them too.
    // Control (gate): VELA_CVOF_REFINER_RHO=recomputed forms the phases'
    // densities from the mapped p and T after a refinement.
    const bool keepMappedRho = !foundation_ || std::getenv("VELA_CVOF_REFINER_RHO") == nullptr;
    if ((!foundation_ || refinement_) && keepMappedRho && io::caseOverlay()) {
        for (const auto& [t, phase] :
             {std::make_pair(thermo1_.get(), phase1_), std::make_pair(thermo2_.get(), phase2_)}) {
            fv::volScalarField* r = t->rhoField();
            const std::string name = "thermo:rho." + phase;
            if (!r || !case_.hasField(name, startTimeName_)) continue;
            std::vector<scalar> cells, boundary;
            readCellFieldValues(ctx, case_.readField(name, startTimeName_), cells, boundary);
            std::vector<scalar> in = r->internal().toHost(), b = r->boundary().toHost();
            for (std::size_t i = 0; i < in.size() && i < cells.size(); ++i) in[i] = cells[i];
            // Values on plain patches; constraint patches (wedge, coupled)
            // keep the values the thermo formed.
            const label nInt = ctx.nInternalFaces();
            for (label i = 0; i < r->nPatches(); ++i) {
                const fv::PatchField<scalar>& pf = r->patchField(i);
                if (fv::isConstraintPatchType(ctx.patches()[static_cast<std::size_t>(i)].type)) continue;
                for (label k = 0; k < pf.size(); ++k) {
                    const auto j = static_cast<std::size_t>(pf.start() - nInt + k);
                    const auto q = static_cast<std::size_t>(pf.boundaryStart() + k);
                    if (q < b.size() && j < boundary.size()) b[q] = boundary[j];
                }
            }
            r->internal().assign(in);
            r->boundary().assign(b);
            if (ctx.nGhosts() > 0) r->updateGhosts();
        }
    }
    rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
    updateRho();
    // OpenFOAM's (ESI) compressibleInterFoam reads rho when the start time
    // has it (READ_IF_PRESENT), before alpha1 rho1 + alpha2 rho2 is first
    // recomputed: a restart's first step sees the written density wherever
    // the old density is taken before the phase fraction is solved (with a
    // turbulence model, for example).
    if (!foundation_ && case_.hasField("rho", startTimeName_)) {
        std::vector<scalar> cells, boundary;
        readCellFieldValues(ctx, case_.readField("rho", startTimeName_), cells, boundary);
        if (static_cast<label>(cells.size()) == nc) {
            rho_->setInternal(cells);
            if (ctx.nGhosts() > 0) rho_->updateGhosts();
        }
    }
    if (foundation_ && refinement_ && io::caseOverlay() && case_.hasField("rho", startTimeName_)) {
        // OpenFOAM 13/14's refiner maps the mixture density too (an
        // unrefined cell takes the volume average, not alpha1 rho1 +
        // alpha2 rho2 of the averaged fields).
        std::vector<scalar> cells, boundary;
        readCellFieldValues(ctx, case_.readField("rho", startTimeName_), cells, boundary);
        if (static_cast<label>(cells.size()) == nc) {
            rho_->setInternal(cells);
            if (ctx.nGhosts() > 0) rho_->updateGhosts();
        }
    }
    ctx_->registry().add(*rho_);
    rho0_ = rho_->internal().clone();
    nu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "nu"));
    rhoNu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "(rho*nuEff)"));
    mu_ = std::make_unique<fv::volScalarField>(calculated(ctx, "mu"));

    makeGh();

    // rhoPhi = interpolate(rho) phi.
    {
        auto rf = fv::fvc::interpolate(*rho_);
        rhoPhi_ = std::make_unique<fv::surfaceScalarField>(ctx, "rhoPhi", scalar(0));
        scalar* o = rhoPhi_->values().data();
        const scalar* r = rf.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? r[f] * ph[f] : scalar(0); });
    }
    // dgdt = alpha1 div(phi).
    {
        const auto d = fv::fvc::div(*phi_);
        dgdt_ = Array<scalar>(nc);
        scalar* o = dgdt_.data();
        const scalar* a = alpha1_->internal().data();
        const scalar* di = d.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] * di[c]; });
    }
    // Rebuilt on a changed mesh: dgdt (a registered field in v1912 and
    // v2412) as mapped.
    if (!foundation_ && io::caseOverlay() && case_.hasField("dgdt", startTimeName_)) {
        std::vector<scalar> cells, boundary;
        readCellFieldValues(ctx, case_.readField("dgdt", startTimeName_), cells, boundary);
        dgdt_.assign(cells);
    }
    // OpenFOAM 13 writes vDot and reads it back on a restart: the first step's
    // alpha sources then use the last pressure correction's dgdt.
    if (foundation_ && case_.hasField("vDot", startTimeName_)) {
        std::vector<scalar> c, b;
        readCellFieldValues<scalar>(ctx, case_.readField("vDot", startTimeName_), c, b);
        dgdt_.assign(c);
    }
    // alphaPhi0.<phase1>: read on a restart, else phi interpolate(alpha1).
    const std::string apName = "alphaPhi0." + phase1_;
    if (case_.hasField(apName, startTimeName_)) {
        log_ << "Restarting alpha\n";
        restartAlphaPhi_ = true;
        alphaPhi10_ =
            std::make_unique<fv::surfaceScalarField>(makeSurfaceField(ctx, case_.readField(apName, startTimeName_)));
    } else {
        auto af = fv::fvc::interpolate(*alpha1_);
        alphaPhi10_ = std::make_unique<fv::surfaceScalarField>(ctx, apName, scalar(0));
        scalar* o = alphaPhi10_->values().data();
        const scalar* a = af.values().data();
        const scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * a[f] : scalar(0); });
    }
    alphaPhiCorr0_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi1Corr0", scalar(0));
    zeroedArray(contErr_, nc);

    KE_ = std::make_unique<fv::volScalarField>(calculated(ctx, "K"));
    updateKineticEnergy();
    if (refinement_ && io::caseOverlay() && case_.hasField("K", startTimeName_) &&
        (foundation_ || !std::getenv("VELA_V2412_REFINER_K"))) {
        // OpenFOAM 13/14's refiner and v2412's dynamicRefineFvMesh map K:
        // an unrefined cell takes the mean of its parts' K, not 0.5 |U|^2 of
        // the averaged U. Control: VELA_V2412_REFINER_K=recomputed.
        std::vector<scalar> cells, boundary;
        readCellFieldValues(ctx, case_.readField("K", startTimeName_), cells, boundary);
        if (static_cast<label>(cells.size()) == nc) {
            KE_->setInternal(cells);
            if (ctx.nGhosts() > 0) KE_->updateGhosts();
        }
    }
}

const fv::volScalarField* CompressibleInterSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == "T") return T_.get();
    if (alphat_ && name == alphat_->name()) return alphat_.get();
    if (thermo1_ && name == thermo1_->T().name()) return &thermo1_->T();
    if (thermo2_ && name == thermo2_->T().name()) return &thermo2_->T();
    return InterSolver::findExtraScalarField(name);
}

void CompressibleInterSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    InterSolver::extraWriteData(data);
    if (isoAdv_) appendIsoInterfaceFields(*ctx_, *isoAdv_, phase1_, writeIsoFields_, data);
    data.push_back(toFieldData(*T_, Tdata_));
    if (alphat_) data.push_back(toFieldData(*alphat_, alphatData_));
    data.push_back(thermo1_->TwriteData());
    data.push_back(thermo2_->TwriteData());
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0), "calculated"));
    if (foundation_) {
        // OpenFOAM 13/14 keep vDot as a DimensionedField: no boundary.
        io::FieldData d = cellFieldData<scalar>(*ctx_, "vDot", dimensions(0, 0, -1), dgdt_.toHost(), {});
        d.className = "volScalarField::Internal";
        d.patches.clear();
        data.push_back(std::move(d));
    }
    if (staticUf_) data.push_back(toFieldData(*ctx_, "Uf", Uf_, dimensions(0, 1, -1)));
    phaseTransportWriteData(data);
    if (vofMelting_)
        for (auto& f : fvOptions_->writeData()) data.push_back(std::move(f));
    if (film_) film_->write(time_->value(), time_->timeIndex(), time_->deltaT());
}

// ============================================================== mixture

void CompressibleInterSolver::updateRho() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const fv::volScalarField& r1 = *thermo1_->rhoField();
    const fv::volScalarField& r2 = *thermo2_->rhoField();
    scalar* ri = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a2b = alpha2_->boundary().data();
    const scalar* r1i = r1.internal().data();
    const scalar* r1b = r1.boundary().data();
    const scalar* r2i = r2.internal().data();
    const scalar* r2b = r2.boundary().data();
    if (acceptorPasses()) {
        // v2412 overset: alpha1*rho1, alpha2*rho2 and the sum, one pass each.
        Array<scalar> t(nc);
        scalar* tp = t.data();
        parallel_for(nc, VELA_LAMBDA(label i) { tp[i] = a2[i] * r2i[i]; });
        overset_->interpolateResult(tp);
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = a1[i] * r1i[i]; });
        overset_->interpolateResult(ri);
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = ri[i] + tp[i]; });
        overset_->interpolateResult(ri);
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { ri[i] = a1[i] * r1i[i] + a2[i] * r2i[i]; });
    }
    parallel_for(nb, VELA_LAMBDA(label i) { rb[i] = a1b[i] * r1b[i] + a2b[i] * r2b[i]; });
    if (ctx_->nGhosts() > 0) rho_->updateGhosts();
}

void CompressibleInterSolver::correctMixture() { correctInterface(); }

void CompressibleInterSolver::updateViscosity() {
    // CompressibleTurbulenceModel::nu() = mu/rho with the mixture's
    // mu = alpha1 mu1 + alpha2 mu2 (cells and boundary faces).
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* m1i = thermo1_->mu().internal().data();
    const scalar* m1b = thermo1_->mu().boundary().data();
    const scalar* m2i = thermo2_->mu().internal().data();
    const scalar* m2b = thermo2_->mu().boundary().data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a2b = alpha2_->boundary().data();
    const scalar* ri = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    scalar* mi = mu_->internal().data();
    scalar* mb = mu_->boundary().data();
    scalar* ni = nu_->internal().data();
    scalar* nbv = nu_->boundary().data();
    // compressibleInterIsoFoam: alpha is advected without mixture.correct(),
    // so the mixture mu stays that of the last temperature equation (or of
    // the start) while nu = mu/rho takes the current density.
    if (isoAdv_ && muMixI_.size() == mu_->internal().size()) {  // (with the ghost slots)
        const scalar* si = muMixI_.data();
        const scalar* sb = muMixB_.data();
        parallel_for(nc, VELA_LAMBDA(label i) { mi[i] = si[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = sb[i]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { mi[i] = a1[i] * m1i[i] + a2[i] * m2i[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = a1b[i] * m1b[i] + a2b[i] * m2b[i]; });
        // (the processor neighbours' values: the lagged copy keeps them too)
        if (ctx_->nGhosts() > 0) mu_->updateGhosts();
        if (isoAdv_) {
            muMixI_ = mu_->internal().clone();
            muMixB_ = mu_->boundary().clone();
        }
    }
    parallel_for(nc, VELA_LAMBDA(label i) { ni[i] = mi[i] / ri[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { nbv[i] = mb[i] / rb[i]; });
    if (ctx_->nGhosts() > 0) nu_->updateGhosts();
}

void CompressibleInterSolver::updateKineticEnergy() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const Vec3* ui = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    scalar* ki = KE_->internal().data();
    scalar* kb = KE_->boundary().data();
    if (acceptorPasses()) {
        // magSqr(U) and 0.5*that: one pass each.
        parallel_for(nc, VELA_LAMBDA(label i) { ki[i] = dot(ui[i], ui[i]); });
        overset_->interpolateResult(ki);
        parallel_for(nc, VELA_LAMBDA(label i) { ki[i] = scalar(0.5) * ki[i]; });
        overset_->interpolateResult(ki);
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { ki[i] = scalar(0.5) * dot(ui[i], ui[i]); });
    }
    parallel_for(nb, VELA_LAMBDA(label i) { kb[i] = scalar(0.5) * dot(ub[i], ub[i]); });
    if (ctx_->nGhosts() > 0) KE_->updateGhosts();
}

// ============================================================== alpha

bool CompressibleInterSolver::alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                                           Array<scalar>& divU) {
    // OpenFOAM 13 compressibleVoF::divergent(): without a compressible
    // phase (or an fvModel adding to a phase density) the phase-fraction
    // equation has no sources and no divergence term at all.
    if (foundation_ && cavitation_.model < 0 && !filmTransfer_.active && !vofCloud_ && !phaseMass_) {
        const auto incompressible = [](const thermo::FluidThermo& t) {
            using P = thermo::ThermoProperties;
            const int e = t.properties().eos;
            return e == P::rhoConst || e == P::incompressiblePerfectGas || e == P::icoPolynomial ||
                   e == P::Boussinesq || e == P::liquid;
        };
        if (incompressible(*thermo1_) && incompressible(*thermo2_)) return false;
    }
    const label nc = ctx_->nCells();
    Sp = Array<scalar>(nc);
    Su = Array<scalar>(nc);
    {
        scalar* sp = Sp.data();
        scalar* su = Su.data();
        const scalar* g = dgdt_.data();
        const scalar* a = alpha1_->internal().data();
        if (dym_) {
            // compressibleInterDyMFoam/alphaSuSp.H.
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    scalar p = 0, u = 0;
                    const scalar d = g[c];
                    if (d > scalar(0) && a[c] > scalar(0)) {
                        p -= d * a[c];
                        u += d * a[c];
                    } else if (d < scalar(0) && a[c] < scalar(1)) {
                        p += d * (scalar(1) - a[c]);
                    }
                    sp[c] = p;
                    su[c] = u;
                });
        } else {
        // OpenFOAM 13 alphaSuSp: Su and Sp start from the fvModels' terms.
        const bool cav = cavitation_.model >= 0 || filmTransfer_.active || phaseMass_;
        if (cavitation_.model >= 0) cavitationAlphaSuSp(Su, Sp);
        if (filmTransfer_.active) filmTransferAlphaSuSp(Su, Sp);
        if (phaseMass_) phaseMassAlphaSuSp(Su, Sp, false);
        const scalar res = vDotResidualAlpha_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar p = cav ? sp[c] : scalar(0), u = cav ? su[c] : scalar(0);
                const scalar d = g[c];
                if (d > 0) {
                    p -= d / maxS(scalar(1) - a[c], res);
                    u += d / maxS(scalar(1) - a[c], res);
                } else if (d < 0) {
                    p += d / maxS(a[c], res);
                }
                sp[c] = p;
                su[c] = u;
            });
        }
    }
    if (meshMoving()) {
        // div(phiCN + mesh.phi()), over the sub-cycle volumes.
        fv::surfaceScalarField abs(*ctx_, "phiCN+meshPhi", scalar(0));
        {
            scalar* o = abs.values().data();
            const scalar* a = phiCN.values().data();
            const scalar* m = meshPhi_.data();
            parallel_for(ctx_->nFaces(), VELA_LAMBDA(label f) { o[f] = a[f] + m[f]; });
        }
        divSubCycle(abs, divU);
    } else {
        const auto d = fv::fvc::div(phiCN);
        divU = d.internal().clone();
    }
    return true;
}

void CompressibleInterSolver::divSubCycle(const fv::surfaceScalarField& phi, Array<scalar>& out) const {
    out = fv::fvc::surfaceIntegrate(phi);
    scalar* o = out.data();
    const scalar* V = fv::mules::Vsc(*ctx_);
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { o[c] /= V[c]; });
}

void CompressibleInterSolver::correctPhiAfterMotion() {
    if (!fdym_) {
        InterSolver::correctPhiAfterMotion();
        return;
    }
    // OpenFOAM 13 VoFSolver::motionCorrector, compressible branch:
    // correctUphiBCs(U, phi), then fvm::ddt(psiByRho, pcorr) + div(phi)
    //   - laplacian(rAU, pcorr) == divU, phi += flux
    // with pcorr fixed where p_rgh fixes its value (old value zero) and divU
    // the divergence of the step's start.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    fv::volVectorField& U = *U_;
    const fv::volScalarField& p = *p_;
    {
        const Vec3* ub = U.boundary().data();
        scalar* ph = phi_->values().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            const label s0 = pf.start(), b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { ph[s0 + k] = dot(v.m.Sf[s0 + k], ub[b0 + k]); });
        }
    }
    std::vector<fv::PatchFieldSpec<scalar>> specs(static_cast<std::size_t>(p.nPatches()));
    for (label i = 0; i < p.nPatches(); ++i) {
        specs[i].fieldName = "pcorr";
        if (p.patchField(i).fixesValue()) {
            specs[i].type = "fixedValue";
            specs[i].value = {scalar(0)};
        } else {
            specs[i].type = "zeroGradient";
        }
    }
    fv::volScalarField pcorr(ctx, "pcorr", std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)), specs);
    // psiByRho = alpha1 psi1/rho1 + alpha2 psi2/rho2.
    Array<scalar> psiByRho(nc);
    {
        scalar* o = psiByRho.data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* p1 = thermo1_->psi().internal().data();
        const scalar* p2 = thermo2_->psi().internal().data();
        const scalar* r1 = thermo1_->rhoField()->internal().data();
        const scalar* r2 = thermo2_->rhoField()->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a1[c] * p1[c] / r1[c] + a2[c] * p2[c] / r2[c]; });
    }
    const fv::surfaceScalarField rAUf = fv::fvc::interpolate(*motionRAU_);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAU,pcorr)");
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    (void)schemes_.ddt("ddt(psiByRho,pcorr)");
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    const label nNonOrth = d ? d->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* pr = psiByRho.data();
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        fv::fvScalarMatrix E = -fv::fvm::laplacian(rAUf, pcorr, lapS, gradS);
        {
            scalar* D = E.ldu().diag().data();
            parallel_for(nc, VELA_LAMBDA(label c) { D[c] += rDt * pr[c] * v.m.V[c]; });
        }
        const fv::volScalarField divPhi = fv::fvc::div(*phi_);
        E.addSource(divPhi.internal(), -1);
        E.addSource(divU0_, 1);
        // pcorrFinal on the last non-orthogonal pass (CorrectPhi's
        // pcorr.select(finalNonOrthogonalIter()) in v1912/v2412/v2606;
        // OpenFOAM 13 and 14 keep pcorr), as IncompressibleSolver.
        const bool finalName = nonOrth == nNonOrth &&
                               (!io::foundationDialect() || !case_.fvSolution().subDict("solvers").findEntry("pcorr"));
        logSolve(E.solve(linearSolver(finalName ? "pcorrFinal" : "pcorr")), false);
        if (nonOrth == nNonOrth) {
            const auto fl = E.flux();
            const scalar* b = fl.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] += b[f]; });
        }
    }
}

void CompressibleInterSolver::storeDyMDivergences() {
    if (mappedDivergences_) {
        mappedDivergences_ = false;
        return;
    }
    dyMDivergences(divU0_, divUp0_);
}

void CompressibleInterSolver::dyMDivergences(Array<scalar>& divU, Array<scalar>& divUp) const {
    // fvc::absolute(phi, U): phi + mesh.phi() once the mesh has moved (a
    // mesh that only refines, v2412's dynamicRefineFvMesh, never moves).
    const bool moved = (stepCount_ > 1 || (!foundation_ && nIterations_ > 0)) && (foundation_ || meshMoving());
    fv::surfaceScalarField abs(*ctx_, moved ? "(phi+meshPhi)" : "phi", scalar(0));
    {
        scalar* o = abs.values().data();
        const scalar* a = phi_->values().data();
        const scalar* m = meshPhi_.data();
        const bool hasMeshPhi = meshPhi_.size() == ctx_->nFaces();
        parallel_for(ctx_->nFaces(), VELA_LAMBDA(label f) { o[f] = a[f] + (hasMeshPhi ? m[f] : scalar(0)); });
    }
    divU = fv::fvc::div(abs).internal().clone();
    if (!dym_) return;
    const auto dp = fv::fvc::div(abs, *pStatic_, schemes_.div(moved ? "div((phi+meshPhi),p)" : "div(phi,p)"));
    divUp = dp.internal().clone();
}

void CompressibleInterSolver::snapshotExtraData(std::vector<io::FieldData>& data) const {
    InterSolver::snapshotExtraData(data);
    if (!foundation_ && dgdt_.size() > 0)
        data.push_back(cellFieldData<scalar>(*ctx_, "dgdt", dimensions(0, 0, -1), dgdt_.toHost(), {}));
    if (!foundation_ || refinement_)
        for (const auto& [t, phase] :
             {std::make_pair(thermo1_.get(), phase1_), std::make_pair(thermo2_.get(), phase2_)})
            if (const fv::volScalarField* r = t->rhoField()) {
                std::vector<scalar> in = r->internal().toHost();
                const std::vector<scalar> rb = r->boundary().toHost();
                in.resize(static_cast<std::size_t>(ctx_->nCells()));
                std::vector<scalar> b(static_cast<std::size_t>(ctx_->nBoundaryFaces()), scalar(0));
                const label nInt = ctx_->nInternalFaces();
                for (label i = 0; i < r->nPatches(); ++i) {
                    const fv::PatchField<scalar>& pf = r->patchField(i);
                    for (label k = 0; k < pf.size(); ++k)
                        b[static_cast<std::size_t>(pf.start() - nInt + k)] =
                            rb[static_cast<std::size_t>(pf.boundaryStart() + k)];
                }
                data.push_back(cellFieldData<scalar>(*ctx_, "thermo:rho." + phase, dimensions(1, -3, 0), in, b));
            }
    if (refinement_)
        data.push_back(cellFieldData<scalar>(*ctx_, "K", dimensions(0, 2, -2), KE_->internal().toHost(), {}));
    if (fdym_ && refinement_) {
        // OpenFOAM 13 VoFSolver::preSolve: with correctPhi (which the
        // refiner requires here), divU0 of the step's start flux, formed
        // before the refiner changes the mesh, then mapped.
        Array<scalar> du, dup;
        dyMDivergences(du, dup);
        data.push_back(cellFieldData<scalar>(*ctx_, "divU0", dimensions(0, 0, -1), du.toHost(), {}));
    }
    if (!dym_) return;
    // compressibleInterDyMFoam forms divU0 and divUp at the top of the time
    // loop, before mesh.update(): a topology change maps them (new cells
    // take their master cell's values) rather than forming them again on
    // the new mesh, where the added faces carry mapped fluxes.
    Array<scalar> du, dup;
    dyMDivergences(du, dup);
    data.push_back(cellFieldData<scalar>(*ctx_, "divU0", dimensions(0, 0, -1), du.toHost(), {}));
    data.push_back(cellFieldData<scalar>(*ctx_, "divUp", dimensions(1, -1, -3), dup.toHost(), {}));
}

void CompressibleInterSolver::rhoPhiFromAlphaFlux(const fv::surfaceScalarField& phiRho) {
    const fv::FvView v = ctx_->view();
    const Array<scalar> r1f = faceValues(*thermo1_->rhoField());
    const Array<scalar> r2f = faceValues(*thermo2_->rhoField());
    scalar* o = rhoPhi_->values().data();
    const scalar* ap = alphaPhi10_->values().data();
    const scalar* ph = phiRho.values().data();
    const scalar* f1 = r1f.data();
    const scalar* f2 = r2f.data();
    parallel_for(
        ctx_->nFaces(),
        VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ap[f] * (f1[f] - f2[f]) + ph[f] * f2[f] : scalar(0); });
}

void CompressibleInterSolver::continuityError() {
    // contErr = ddt(rho) + div(rhoPhi).
    const label nc = ctx_->nCells();
    const auto d = fv::fvc::div(*rhoPhi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    contErr_ = Array<scalar>(nc);
    scalar* o = contErr_.data();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.data();
    const scalar* di = d.internal().data();
    if (meshMoving()) {
        const fv::FvView v = ctx_->view();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (r[c] - r0[c] * v.m.V0[c] / v.m.V[c]) + di[c]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * (r[c] - r0[c]) + di[c]; });
    }
}

// ============================================================== energy

void CompressibleInterSolver::solveTemperature(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& T = *T_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());

    // divUp = div(phi, p) (compressibleInterDyMFoam: of the start of the
    // step).
    Array<scalar> divUp;
    if (overset_) {
        // overCompressibleInterDyMFoam: divUp = div(absolute(phi), p).
        fv::surfaceScalarField abs(ctx, "(phi+meshPhi)", scalar(0));
        scalar* ab = abs.values().data();
        const scalar* ph = phi_->values().data();
        const scalar* m = meshPhi_.data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ab[f] = ph[f] + m[f]; });
        divUp = fv::fvc::div(abs, *pStatic_, schemes_.div("div((phi+meshPhi),p)")).internal().clone();
    } else {
        divUp = dym_ ? divUp0_.clone() : fv::fvc::div(*phi_, *pStatic_, schemes_.div("div(phi,p)")).internal().clone();
    }
    // ddt(rho, K) + div(rhoPhi, K).
    const auto divK = fv::fvc::div(*rhoPhi_, *KE_, schemes_.div("div(rhoPhi,K)"));
    // alphaEff = alpha1 CpByCpv1 (alpha1_thermo + alphat) + alpha2 (...)
    // (laminar: no alphat).
    fv::volScalarField alphaEff = calculated(ctx, "alphaEff");
    {
        const fv::volScalarField e1 = alphat_ ? thermo1_->alphaEff(*alphat_) : thermo1_->alphahe();
        const fv::volScalarField e2 = alphat_ ? thermo2_->alphaEff(*alphat_) : thermo2_->alphahe();
        scalar* oi = alphaEff.internal().data();
        scalar* ob = alphaEff.boundary().data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a1b = alpha1_->boundary().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* a2b = alpha2_->boundary().data();
        const scalar* e1i = e1.internal().data();
        const scalar* e1b = e1.boundary().data();
        const scalar* e2i = e2.internal().data();
        const scalar* e2b = e2.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = a1[i] * e1i[i] + a2[i] * e2i[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = a1b[i] * e1b[i] + a2b[i] * e2b[i]; });
        if (acceptorPasses()) {
            // v2412 overset: each phase's CpByCpv*(alpha + alphat) (the sum
            // and the product), alpha_i times it and the mixture sum are
            // field results, interpolated at the acceptors (the boundary
            // values are unchanged).
            Array<scalar> m1(nc), m2(nc);
            phaseAlphaEffV24(*thermo1_, a1, m1);
            phaseAlphaEffV24(*thermo2_, a2, m2);
            const scalar* p1 = m1.data();
            const scalar* p2 = m2.data();
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = p1[i] + p2[i]; });
            acceptorPass(oi);
        }
        if (ctx.nGhosts() > 0) alphaEff.updateGhosts();
    }
    Array<scalar> cv1, cv1b, cv2, cv2b;
    thermo1_->Cv(cv1, cv1b);
    thermo2_->Cv(cv2, cv2b);

    const fv::GradScheme gs = schemes_.grad("grad(T)");
    fv::fvScalarMatrix M = fv::fvm::div(*rhoPhi_, T, schemes_.div("div(rhoPhi,T)"), gs);
    {
        // fvm::ddt(rho, T) - fvm::Sp(contErr, T)
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* t0 = Told_.data();
        const scalar* ce = contErr_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                D[c] += rDt * r[c] * V;
                S[c] += rDt * r0[c] * t0[c] * v.m.V0[c];  // V0 is V on a static mesh
                D[c] -= V * ce[c];
            });
    }
    {
        fv::fvScalarMatrix L = fv::fvm::laplacian(alphaEff, T, schemes_.laplacian("laplacian(alphaEff,T)"), gs);
        M -= L;
    }
    {
        // + (divUp - contErr/rho p + (ddt(rho, K) + div(rhoPhi, K)) - contErr K)
        //   (alpha1/Cv1 + alpha2/Cv2)
        scalar* S = M.source().data();
        const scalar* du = divUp.data();
        const bool moving = meshMoving();
        // From v2012 compressibleInterFoam's TEqn.H drops - contErr/rho p
        // (every compressibleInterFoam variant shares it).
        const bool noContErrP = isoAdv_ != nullptr || overset_ != nullptr || io::esiSince(2012);
        const scalar* ce = contErr_.data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.data();
        const scalar* p = pStatic_->internal().data();
        const scalar* k = KE_->internal().data();
        const scalar* k0 = KEold_.data();
        const scalar* dk = divK.internal().data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* c1 = cv1.data();
        const scalar* c2 = cv2.data();
        if (!film_) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar ddtK = moving ? rDt * (r[c] * k[c] - r0[c] * k0[c] * v.m.V0[c] / v.m.V[c])
                                               : rDt * (r[c] * k[c] - r0[c] * k0[c]);
                    // v2412 drops - contErr/rho p.
                    const scalar x = noContErrP ? (du[c] + (ddtK + dk[c])) - ce[c] * k[c]
                                                : ((du[c] - ce[c] / r[c] * p[c]) + (ddtK + dk[c])) - ce[c] * k[c];
                    S[c] -= v.m.V[c] * (x * (a1[c] / c1[c] + a2[c] / c2[c]));
                });
        } else {
            // compressibleInterFilmFoam's TEqn: no contErr/rho p term, and
            // == pos(Srho) (Sh/Cp1 + Tref Srho), Tref = 298.15.
            Array<scalar> cp1, cp1b;
            thermo1_->Cp(cp1, cp1b);
            const scalar* cp = cp1.data();
            const scalar* sr = filmSrho_.data();
            const scalar* sh = filmSh_.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar ddtK = rDt * (r[c] * k[c] - r0[c] * k0[c]);
                    const scalar x = ((du[c] + ddtK) + dk[c]) - ce[c] * k[c];
                    S[c] -= v.m.V[c] * (x * (a1[c] / c1[c] + a2[c] / c2[c]));
                    const scalar pos = sr[c] >= 0 ? scalar(1) : scalar(0);
                    S[c] += v.m.V[c] * (pos * (sh[c] / cp[c] + scalar(298.15) * sr[c]));
                });
            (void)p;
        }
    }
    if (vofMelting_) fvOptions_->addSup(M);  // == fvOptions(rho, T)
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", T.name(), finalIter);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    if (vofMelting_) fvOptions_->constrain(M);
    logSolve(M.solve(linearSolver(finalIter ? "TFinal" : "T")));
    T.correctBoundaryConditions();
    if (vofMelting_) fvOptions_->correct(T);

    // mixture.correctThermo(): each phase's energy from the new T, then its
    // thermo (T.<phase>, psi, rho, mu, alpha). v1912 leaves T.<phase> as it
    // was, so the thermo's Newton iteration starts from the previous T.
    thermo1_->setEnergyFrom(T);
    thermo1_->correct();
    thermo2_->setEnergyFrom(T);
    thermo2_->correct();
    profileMark("energy");
}

// ============================================================== pressure

void CompressibleInterSolver::diagonalAction(const Array<scalar>& diag, const Array<scalar>& source,
                                             Array<scalar>& out) const {
    // (M & psi) = (-diag psi + source)/(-V)
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    out = Array<scalar>(nc);
    scalar* o = out.data();
    const scalar* d = diag.data();
    const scalar* s = source.data();
    const scalar* p = p_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (-d[c] * p[c] + s[c]) / (-v.m.V[c]); });
}

void CompressibleInterSolver::phaseCompressibility(int phase, Array<scalar>& diag, Array<scalar>& source) {
    // pos(alpha) ( (ddt(alpha, rho) + div(alphaPhi rhof))/rho - ddt(alpha)
    //   - div(alphaPhi) + (alpha psi/rho) correction(fvm::ddt(p_rgh)) )
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const thermo::FluidThermo& th = phase == 1 ? *thermo1_ : *thermo2_;
    const fv::volScalarField& rho = *th.rhoField();
    const fv::volScalarField& alpha = phase == 1 ? *alpha1_ : *alpha2_;
    const scalar* alpha0 = phase == 1 ? alphaOld_.data() : alpha2Old_.data();
    const scalar* rho0 = phase == 1 ? rho1Old_.data() : rho2Old_.data();
    const scalar* aphi = phase == 1 ? alphaPhiMean_.data() : alphaPhi2_.data();
    const Array<scalar> rf = faceValues(rho);
    fv::surfaceScalarField apr(ctx, "alphaPhiRhof", scalar(0));
    fv::surfaceScalarField ap(ctx, "alphaPhi", scalar(0));
    {
        scalar* o = apr.values().data();
        scalar* o2 = ap.values().data();
        const scalar* r = rf.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                o2[f] = aphi[f];
                o[f] = v.active(f) != 0 ? aphi[f] * r[f] : scalar(0);
            });
    }
    const auto divAPR = fv::fvc::div(apr);
    const auto divAP = fv::fvc::div(ap);
    // OpenFOAM 13 on a moving mesh: + div(mesh.phi()) alpha, and the old
    // values weighted by V0/V.
    const bool moving = (fdym_ || overset_) && meshMoving();
    Array<scalar> divMesh;
    if (fdym_ && moving) {
        fv::surfaceScalarField mp(ctx, "meshPhi", scalar(0));
        mp.values() = meshPhi_.clone();
        divMesh = fv::fvc::div(mp).internal().clone();
    }
    const scalar* dm = divMesh.size() > 0 ? divMesh.data() : nullptr;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    scalar* D = diag.data();
    scalar* S = source.data();
    const scalar* a = alpha.internal().data();
    const scalar* r = rho.internal().data();
    const scalar* ps = th.psi().internal().data();
    const scalar* p = p_->internal().data();
    const scalar* p0 = pRghOld_.data();
    const scalar* dapr = divAPR.internal().data();
    const scalar* dap = divAP.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar V0 = moving ? v.m.V0[c] : V;
            // correction(fvm::ddt(p_rgh)): diag rDt V, source rDt p0 V0 plus
            // V (M & p_rgh).
            const scalar d0 = rDt * V;
            const scalar s0 = rDt * p0[c] * V0;
            const scalar Mphi = (-d0 * p[c] + s0) / (-V);
            const scalar s1 = s0 + V * Mphi;
            const scalar fct = a[c] * ps[c] / r[c];
            const scalar ddtAR =
                moving ? rDt * (a[c] * r[c] - alpha0[c] * rho0[c] * V0 / V) : rDt * (a[c] * r[c] - alpha0[c] * rho0[c]);
            const scalar ddtA = moving ? rDt * (a[c] - alpha0[c] * V0 / V) : rDt * (a[c] - alpha0[c]);
            scalar e = ((ddtAR + dapr[c]) / r[c] - ddtA) - dap[c];
            if (dm) e += dm[c] * a[c];
            const scalar pos = a[c] > 0 ? scalar(1) : scalar(0);  // v1912 and OpenFOAM 13: pos(0) = 0
            D[c] = d0 * fct * pos;
            S[c] = (s1 * fct - V * e) * pos;
        });
    // compressibleInterFilmFoam: p_rghEqnComp1 - Srho/rho1.
    if (film_ && phase == 1) {
        const scalar* sr = filmSrho_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * (sr[c] / r[c]); });
    }
}

void CompressibleInterSolver::phaseCompressibilityDyM(int phase, Array<scalar>& diag, Array<scalar>& source) {
    // fvc::ddt(rho) + psi correction(fvm::ddt(p_rgh)) + fvc::div(phi, rho)
    //   - fvc::Sp(fvc::div(phi), rho)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const thermo::FluidThermo& th = phase == 1 ? *thermo1_ : *thermo2_;
    const fv::volScalarField& rho = *th.rhoField();
    const scalar* rho0 = phase == 1 ? rho1Old_.data() : rho2Old_.data();
    const std::string& phaseName = phase == 1 ? phase1_ : phase2_;
    const auto divPR =
        fv::fvc::div(*phi_, rho, schemes_.div("div(phi,thermo:rho." + phaseName + ")"));
    const auto divPhi = fv::fvc::div(*phi_);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const bool moving = meshMoving();
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    scalar* D = diag.data();
    scalar* S = source.data();
    const scalar* r = rho.internal().data();
    const scalar* ps = th.psi().internal().data();
    const scalar* p = p_->internal().data();
    const scalar* p0 = pRghOld_.data();
    const scalar* dpr = divPR.internal().data();
    const scalar* dp = divPhi.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c], V0 = v.m.V0[c];
            // correction(fvm::ddt(p_rgh)): diag rDt V, source rDt p0 V0 plus
            // V (M & p_rgh).
            const scalar d0 = rDt * V;
            const scalar s0 = rDt * p0[c] * V0;
            const scalar Mphi = (-d0 * p[c] + s0) / (-V);
            const scalar s1 = s0 + V * Mphi;
            const scalar ddtR = moving ? rDt * (r[c] - rho0[c] * V0 / V) : rDt * (r[c] - rho0[c]);
            scalar sc = s1 * ps[c];
            sc -= V * ddtR;
            sc -= V * dpr[c];
            sc += V * (dp[c] * r[c]);
            D[c] = d0 * ps[c];
            S[c] = sc;
        });
}

void CompressibleInterSolver::correctPressure(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();

    // OpenFOAM 13 builds the compressibility matrices (fvm::ddt(p_rgh))
    // before it stores p_rgh_0, and the fvMatrix constructor updates the
    // conditions that set their value from U, phi or rho (prghTotalPressure):
    // p_rgh_0 holds the updated values, in the first corrector of a run too
    // (a condition read without a value entry starts from p0, so the
    // phases' patch density would otherwise take that whole difference).
    if (foundation_) p.correctBoundaryConditions();
    // p_rgh as it stands (OpenFOAM's p_rgh_0, taken before the solve; the
    // boundary values before the fixedFluxPressure gradients change).
    const Array<scalar> pRgh0 = p.internal().clone();
    const Array<scalar> pRgh0B = p.boundary().clone();

    PRghFluxes fx = overset_ ? oversetPRghFluxes(UEqn) : pRghFluxes(UEqn, o);
    // compressibleInterDyMFoam: the fluxes relative to the mesh motion.
    if ((dym_ || fdym_) && meshMoving()) makeRelative(*fx.phiHbyA);
    const fv::volScalarField& rAU = *fx.rAU;
    const fv::surfaceScalarField& rAUf = *fx.rAUf;
    const fv::volVectorField& HbyA = *fx.HbyA;
    const fv::surfaceScalarField& phiHbyA = *fx.phiHbyA;
    const fv::surfaceScalarField& phig = *fx.phig;

    Array<scalar> d1, s1, d2, s2;
    if (dym_) {
        phaseCompressibilityDyM(1, d1, s1);
        phaseCompressibilityDyM(2, d2, s2);
    } else {
        phaseCompressibility(1, d1, s1);
        phaseCompressibility(2, d2, s2);
    }
    // compressibleInterDyMFoam scales the phases' parts in the equation by
    // max(alpha, 0)/rho (1 for compressibleInterFoam, whose parts carry it).
    Array<scalar> w1, w2;
    if (dym_) {
        w1 = Array<scalar>(nc);
        w2 = Array<scalar>(nc);
        scalar* o1 = w1.data();
        scalar* o2 = w2.data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* r1 = thermo1_->rhoField()->internal().data();
        const scalar* r2 = thermo2_->rhoField()->internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o1[c] = maxS(a1[c], scalar(0)) / r1[c];
                o2[c] = maxS(a2[c], scalar(0)) / r2[c];
            });
    }

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    // OpenFOAM 13: p_rghEqnIncomp == sum_i sourceProxy(alpha_i, rho_i, p_rgh)/rho_i.
    Array<scalar> srcD, srcS;
    const bool cavP = foundation_ && (cavitation_.model >= 0 || filmTransfer_.active || phaseMass_);
    if (foundation_ && cavitation_.model >= 0) cavitationPressureSource(srcD, srcS);
    if (foundation_ && filmTransfer_.active) filmTransferPressureSource(srcD, srcS);
    if (foundation_ && phaseMass_) phaseMassPressureSource(srcD, srcS, false);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        // p_rghEqnIncomp = div(phiHbyA) - laplacian(rAUf, p_rgh), then the
        // phases' compressibility added in front.
        fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
        M.negate();
        {
            scalar* D = M.ldu().diag().data();
            scalar* S = M.source().data();
            const scalar* dv = divPhiHbyA.internal().data();
            const scalar* a = d1.data();
            const scalar* b = d2.data();
            const scalar* sa = s1.data();
            const scalar* sb = s2.data();
            if (dym_) {
                const scalar* f1 = w1.data();
                const scalar* f2 = w2.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        S[c] -= v.m.V[c] * dv[c];
                        D[c] = (a[c] * f1[c] + b[c] * f2[c]) + D[c];
                        S[c] = (sa[c] * f1[c] + sb[c] * f2[c]) + S[c];
                    });
            } else {
                const scalar* bd = srcD.data();
                const scalar* bs = srcS.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        S[c] -= v.m.V[c] * dv[c];
                        if (cavP) {
                            D[c] -= bd[c];
                            S[c] -= bs[c];
                        }
                        D[c] = (a[c] + b[c]) + D[c];
                        S[c] = (sa[c] + sb[c]) + S[c];
                    });
            }
        }
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner = o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;

        // dgdt = alpha1 (comp2 & p_rgh) - alpha2 (comp1 & p_rgh): v1912 after
        // the pressure limit, OpenFOAM 13 (vDot) before it.
        const auto computeDgdt = [&] {
            Array<scalar> m1, m2;
            diagonalAction(d1, s1, m1);
            diagonalAction(d2, s2, m2);
            scalar* g = dgdt_.data();
            const scalar* a1 = alpha1_->internal().data();
            const scalar* a2 = alpha2_->internal().data();
            const scalar* x1 = m1.data();
            const scalar* x2 = m2.data();
            if (dym_) {
                // pos(alpha2) (comp2 & p_rgh)/rho2 - pos(alpha1) (comp1 & p_rgh)/rho1
                const scalar* r1 = thermo1_->rhoField()->internal().data();
                const scalar* r2 = thermo2_->rhoField()->internal().data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        // pos(x) is x > 0 in v1912 (pos0 is x >= 0).
                        const scalar q1 = a1[c] > 0 ? scalar(1) : scalar(0);
                        const scalar q2 = a2[c] > 0 ? scalar(1) : scalar(0);
                        g[c] = (q2 * x2[c]) / r2[c] - (q1 * x1[c]) / r1[c];
                    });
            } else {
                if (acceptorPasses()) {
                    // M&p_rgh, the products and the difference: one pass each.
                    const fv::Overset& ov = *overset_;
                    ov.interpolateResult(m1.data());
                    ov.interpolateResult(m2.data());
                    Array<scalar> t(nc);
                    scalar* tp = t.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = a2[c] * x1[c]; });
                    ov.interpolateResult(tp);
                    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = a1[c] * x2[c]; });
                    ov.interpolateResult(g);
                    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = g[c] - tp[c]; });
                    ov.interpolateResult(g);
                } else {
                    parallel_for(nc, VELA_LAMBDA(label c) { g[c] = a1[c] * x2[c] - a2[c] * x1[c]; });
                }
            }
        };
        // phi = phiHbyA + flux: OpenFOAM 13 takes the flux before the
        // pressure bound, U (below) the one after it; v1912 both after.
        const auto setPhi = [&](const fv::surfaceScalarField& flux) {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = flux.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] + b[f] : scalar(0); });
        };
        if (foundation_) {
            computeDgdt();
            setPhi(M.flux());
        }
        // OpenFOAM Foundation: p = p_rgh + rho gh + pRef, bounded by the
        // `bound` constraint, p_rgh = p - rho gh - pRef.
        if (foundation_) {
            const scalar pRef = pRef_;
            const scalar* ri = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const scalar* gi = gh_->internal().data();
            const scalar* gb = gh_->boundary().data();
            scalar* pi = p.internal().data();
            scalar* pb = p.boundary().data();
            scalar* si = pStatic_->internal().data();
            scalar* sb = pStatic_->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { si[c] = (pi[c] + ri[c] * gi[c]) + pRef; });
            parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = (pb[b] + rb[b] * gb[b]) + pRef; });
            if (hasPBound_) boundPressure();
            if (pAssignable_.empty()) pAssignable_ = assignableFaces(p);
            const scalar* am = pAssignable_.data();
            parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = (si[c] - ri[c] * gi[c]) - pRef; });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (am[b] != 0) pb[b] = (sb[b] - rb[b] * gb[b]) - pRef;
                });
            p.correctBoundaryConditions();
            if (ctx.nGhosts() > 0) pStatic_->updateGhosts();
        } else {
        // p = max(p_rgh + (alpha1 rho1 + alpha2 rho2) gh, pMin);
        // p_rgh = p - (alpha1 rho1 + alpha2 rho2) gh.
            const scalar pMin = pMin_;
            const scalar* r1i = thermo1_->rhoField()->internal().data();
            const scalar* r1b = thermo1_->rhoField()->boundary().data();
            const scalar* r2i = thermo2_->rhoField()->internal().data();
            const scalar* r2b = thermo2_->rhoField()->boundary().data();
            const scalar* a1 = alpha1_->internal().data();
            const scalar* a1b = alpha1_->boundary().data();
            const scalar* a2 = alpha2_->internal().data();
            const scalar* a2b = alpha2_->boundary().data();
            const scalar* gi = gh_->internal().data();
            const scalar* gb = gh_->boundary().data();
            scalar* pi = p.internal().data();
            scalar* pb = p.boundary().data();
            scalar* si = pStatic_->internal().data();
            scalar* sb = pStatic_->boundary().data();
            if (acceptorPasses()) {
                mixtureStaticPressureV24();
            } else {
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar r = a1[c] * r1i[c] + a2[c] * r2i[c];
                        si[c] = maxS(pi[c] + r * gi[c], pMin);
                        pi[c] = si[c] - r * gi[c];
                    });
            }
            if (pAssignable_.empty()) pAssignable_ = assignableFaces(p);  // the patch types stay
            const scalar* am = pAssignable_.data();
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const scalar r = a1b[b] * r1b[b] + a2b[b] * r2b[b];
                    sb[b] = maxS(pb[b] + r * gb[b], pMin);
                    if (am[b] != 0) pb[b] = sb[b] - r * gb[b];
                });
            if (ctx.nGhosts() > 0) {
                p.updateGhosts();
                pStatic_->updateGhosts();
            }
        }
        if (!foundation_) computeDgdt();
        // phi = phiHbyA + flux; U = HbyA + rAU reconstruct((phig + flux)/rAUf)
        const auto fl = M.flux();
        if (!foundation_) setPhi(fl);
        fv::surfaceScalarField q(ctx, "(phig+flux)/rAUf");
        {
            scalar* qo = q.values().data();
            const scalar* pg = phig.values().data();
            const scalar* b = fl.values().data();
            const scalar* ra = rAUf.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) != 0 ? (pg[f] + b[f]) / ra[f] : scalar(0); });
        }
        const auto rec = fv::fvc::reconstruct(q);
        if (overset_) {
            correctVelocityOverset(HbyA, rAU, rec);
        } else {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAU.internal().data();
            const Vec3* rc = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
        }
        U.correctBoundaryConditions();
    }
    if (fdym_ && motionRAU_) {
        motionRAU_->internal() = rAU.internal().clone();
        motionRAU_->boundary() = rAU.boundary().clone();
        if (ctx.nGhosts() > 0) motionRAU_->updateGhosts();
    }
    if (dym_ || fdym_ || overset_) {
        // Uf = interpolate(U) with the normal part of absolute(phi).
        fv::surfaceScalarField abs(ctx, "absolute(phi)", scalar(0));
        scalar* ab = abs.values().data();
        const scalar* ph = phi_->values().data();
        const scalar* m = meshPhi_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { ab[f] = ph[f] + m[f]; });
        correctUf(&abs);
        if (overset_) {
            // phi relative, then phi *= faceMask.
            makeRelative(*phi_);
            const Array<scalar> fm = faceMask(cellMask_);
            scalar* ph2 = phi_->values().data();
            const scalar* m2 = fm.data();
            parallel_for(nf, VELA_LAMBDA(label f) { ph2[f] *= m2[f]; });
        }
    } else if (staticUf_) {
        correctUf(nullptr);
    }

    // The phases' density follows the pressure change: rho += psi (p_rgh -
    // p_rgh_0) (heRhoThermo::correctRho, no limits).
    const auto correctPhaseRho = [&](thermo::FluidThermo& th) {
        Array<scalar> dc(nc), db(nb);
        scalar* oc = dc.data();
        scalar* ob = db.data();
        const scalar* psc = th.psi().internal().data();
        const scalar* psb = th.psi().boundary().data();
        const scalar* pi = p.internal().data();
        const scalar* pb = p.boundary().data();
        const scalar* qi = pRgh0.data();
        const scalar* qb = pRgh0B.data();
        if (acceptorPasses()) {
            // (p_rgh - p_rgh_0) and psi*that: one pass each.
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = pi[c] - qi[c]; });
            overset_->interpolateResult(oc);
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * oc[c]; });
            overset_->interpolateResult(oc);
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = psc[c] * (pi[c] - qi[c]); });
        }
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = psb[b] * (pb[b] - qb[b]); });
        th.correctRho(dc, db, -std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max());
    };
    correctPhaseRho(*thermo1_);
    correctPhaseRho(*thermo2_);
    updateRho();
    if (foundation_) updateViscosity();  // mixture.correct()
    // compressibleInterDyMFoam: p = max(p_rgh + rho gh, pMin) first.
    if (dym_) {
        const scalar pMin = pMin_;
        const scalar* pi = p.internal().data();
        const scalar* pb = p.boundary().data();
        scalar* si = pStatic_->internal().data();
        scalar* sb = pStatic_->boundary().data();
        const scalar* ri = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* gi = gh_->internal().data();
        const scalar* gb = gh_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { si[c] = maxS(pi[c] + ri[c] * gi[c], pMin); });
        parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = maxS(pb[b] + rb[b] * gb[b], pMin); });
        if (ctx.nGhosts() > 0) pStatic_->updateGhosts();
    }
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
        const scalar pRef = pRef_;
        if (pAssignable_.empty()) pAssignable_ = assignableFaces(p);
        const scalar* am = pAssignable_.data();
        if (foundation_) {
            parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = (si[c] - ri[c] * gi[c]) - pRef; });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (am[b] != 0) pb[b] = (sb[b] - rb[b] * gb[b]) - pRef;
                });
        } else if (acceptorPasses()) {
            // rho*gh and p - that: one pass each (correctBoundaryConditions
            // below a third).
            Array<scalar> t(nc);
            scalar* tp = t.data();
            parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = ri[c] * gi[c]; });
            overset_->interpolateResult(tp);
            parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = si[c] - tp[c]; });
            overset_->interpolateResult(pi);
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (am[b] != 0) pb[b] = sb[b] - rb[b] * gb[b];
                });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = si[c] - ri[c] * gi[c]; });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (am[b] != 0) pb[b] = sb[b] - rb[b] * gb[b];
                });
        }
        p.correctBoundaryConditions();
    }
    updateKineticEnergy();
}

void CompressibleInterSolver::mixtureRhoGhV24(Array<scalar>& out) const {
    // (alpha1*rho1 + alpha2*rho2)*gh: one acceptor pass per operation.
    const label nc = ctx_->nCells();
    const fv::Overset& ov = *overset_;
    out = Array<scalar>(nc);
    Array<scalar> t(nc);
    scalar* o = out.data();
    scalar* tp = t.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* r1 = thermo1_->rhoField()->internal().data();
    const scalar* r2 = thermo2_->rhoField()->internal().data();
    const scalar* gi = gh_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a1[c] * r1[c]; });
    ov.interpolateResult(o);
    parallel_for(nc, VELA_LAMBDA(label c) { tp[c] = a2[c] * r2[c]; });
    ov.interpolateResult(tp);
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + tp[c]; });
    ov.interpolateResult(o);
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] * gi[c]; });
    ov.interpolateResult(o);
}

void CompressibleInterSolver::mixtureStaticPressureV24() {
    // p = max(p_rgh + (alpha1*rho1 + alpha2*rho2)*gh, pMin);
    // p_rgh = p - (alpha1*rho1 + alpha2*rho2)*gh: cells, one pass per
    // operation.
    const label nc = ctx_->nCells();
    const fv::Overset& ov = *overset_;
    const scalar pMin = pMin_;
    scalar* pi = p_->internal().data();
    scalar* si = pStatic_->internal().data();
    Array<scalar> rgh;
    mixtureRhoGhV24(rgh);
    const scalar* g = rgh.data();
    parallel_for(nc, VELA_LAMBDA(label c) { si[c] = pi[c] + g[c]; });
    ov.interpolateResult(si);
    parallel_for(nc, VELA_LAMBDA(label c) { si[c] = maxS(si[c], pMin); });
    ov.interpolateResult(si);
    mixtureRhoGhV24(rgh);
    const scalar* g2 = rgh.data();
    parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = si[c] - g2[c]; });
    ov.interpolateResult(pi);
}

void CompressibleInterSolver::correctVelocityOverset(const fv::volVectorField& HbyA, const fv::volScalarField& rAU,
                                                     const fv::volVectorField& rec) {
    const label nc = ctx_->nCells();
    Vec3* u = U_->internal().data();
    const Vec3* hb = HbyA.internal().data();
    const scalar* ra = rAU.internal().data();
    const Vec3* rc = rec.internal().data();
    const scalar* cm = cellMask_.data();
    if (!acceptorPasses()) {
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = cm[c] * (hb[c] + ra[c] * rc[c]); });
        return;
    }
    // rAU*rec, HbyA + that, cellMask*that: one pass each.
    Array<Vec3> z(nc);
    Vec3* zp = z.data();
    parallel_for(nc, VELA_LAMBDA(label c) { zp[c] = ra[c] * rc[c]; });
    overset_->interpolateResult(zp);
    parallel_for(nc, VELA_LAMBDA(label c) { zp[c] = hb[c] + zp[c]; });
    overset_->interpolateResult(zp);
    parallel_for(nc, VELA_LAMBDA(label c) { u[c] = cm[c] * zp[c]; });
    overset_->interpolateResult(u);
}

PRghFluxes CompressibleInterSolver::oversetPRghFluxes(fv::fvVectorMatrix& UEqn) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const bool passes = acceptorPasses();
    PRghFluxes out;
    // rAU = 1/A: A() and the reciprocal each a field result.
    out.rAU = std::make_unique<fv::volScalarField>(ctx, "rAU", scalar(0), "zeroGradient");
    fv::volScalarField& rAU = *out.rAU;
    {
        Array<scalar> A = UEqn.A();
        if (passes) overset_->interpolate(A.data());
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        if (passes) overset_->interpolateResult(r);
        rAU.evaluateBoundaries();
    }
    out.rAUf = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(rAU));
    const fv::surfaceScalarField& rAUf = *out.rAUf;
    // HbyA = constrainHbyA(rAU*H, U, p_rgh), constructed directly: H() and
    // the product each a field result; the overset patches carry the cells.
    out.HbyA = std::make_unique<fv::volVectorField>(ctx, "HbyA", Vec3{}, "zeroGradient");
    fv::volVectorField& HbyA = *out.HbyA;
    {
        Array<Vec3> H = UEqn.H();
        if (passes) overset_->interpolate(H.data());
        const Vec3* ph = H.data();
        const scalar* ri = rAU.internal().data();
        const scalar* rb = rAU.boundary().data();
        Vec3* hb = HbyA.internal().data();
        Vec3* hbb = HbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = ri[c] * ph[c]; });
        const label ni = v.m.nInternalFaces;
        parallel_for(nf - ni, VELA_LAMBDA(label b) { hbb[b] = rb[b] * ph[v.m.owner[ni + b]]; });
        if (passes) overset_->interpolateResult(hb);
        const Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.size() == 0) continue;
            const label b0 = pf.boundaryStart();
            if (pf.type() == "overset") {
                parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = hb[v.m.owner[ni + b0 + k]]; });
                continue;
            }
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(p, i)) continue;
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }
    out.phiHbyA = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(HbyA));
    fv::surfaceScalarField& phiHbyA = *out.phiHbyA;
    out.phig = std::make_unique<fv::surfaceScalarField>(pRghFaceForce());
    {
        const Array<scalar> fm = faceMask(cellMask_);
        scalar* pg = out.phig->values().data();
        scalar* ph = phiHbyA.values().data();
        const scalar* m = fm.data();
        const scalar* ra = rAUf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                pg[f] = ((pg[f] * m[f]) * ra[f]) * v.m.magSf[f];
                ph[f] += pg[f];
            });
    }
    // constrainPressure: the fixedFluxPressure gradients only (p_rgh's
    // acceptors keep their values).
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* ra = rAUf.values().data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                g[k] = (ph[f] - dot(v.m.Sf[f], ub[b0 + k])) / (v.m.magSf[f] * ra[f]);
            });
    }
    {
        const Array<scalar> keep = p.internal().clone();
        correctBoundaryKeepingFixedFluxValues(p);
        p.internal().assign(keep.toHost());
        p.updateGhosts();
    }
    return out;
}

void CompressibleInterSolver::courantNumber(scalar& meanCo, scalar& maxCo) const {
    if (overset_)
        oversetCourantNumber(meanCo, maxCo);
    else
        InterSolver::courantNumber(meanCo, maxCo);
}

void CompressibleInterSolver::alphaCourantNumber(scalar& meanCo, scalar& maxCo) const {
    if (overset_)
        oversetAlphaCourantNumber(meanCo, maxCo);
    else
        InterSolver::alphaCourantNumber(meanCo, maxCo);
}

void CompressibleInterSolver::interpolateOversetFields() {
    // dynamicOversetFvMesh::interpolateFields(): the registered volume
    // fields and their old levels (v2412).
    const label nc = ctx_->nCells();
    const fv::Overset& ov = *overset_;
    const auto both = [&](scalar* x, Array<scalar>& old) {
        ov.interpolate(x);
        if (old.size() >= nc) ov.interpolate(old.data());
    };
    ov.interpolate(U_->internal().data());
    if (U_->oldTimeRef().size() >= nc) ov.interpolate(U_->oldTimeRef().data());
    both(p_->internal().data(), pRghOld_);
    ov.interpolate(pStatic_->internal().data());
    both(alpha1_->internal().data(), alphaOld_);
    if (alphaStepOld_.size() >= nc) ov.interpolate(alphaStepOld_.data());
    both(alpha2_->internal().data(), alpha2Old_);
    both(rho_->internal().data(), rho0_);
    both(T_->internal().data(), Told_);
    both(KE_->internal().data(), KEold_);
    ov.interpolate(dgdt_.data());
    for (thermo::FluidThermo* th : {thermo1_.get(), thermo2_.get()}) {
        ov.interpolate(th->T().internal().data());
        ov.interpolate(th->he().internal().data());
    }
    both(thermo1_->rhoField()->internal().data(), rho1Old_);
    both(thermo2_->rhoField()->internal().data(), rho2Old_);
    ov.interpolate(nu_->internal().data());
    ov.interpolate(mu_->internal().data());
    detail::interpolateModelFields(ov, *turbulence_, nc);
    if (alphat_) ov.interpolate(alphat_->internal().data());
}

void CompressibleInterSolver::phaseAlphaEffV24(const thermo::FluidThermo& th, const scalar* phaseAlpha,
                                               Array<scalar>& out) const {
    // alpha_i*(CpByCpv*(alpha + alphat)), one acceptor pass per operation.
    const label nc = ctx_->nCells();
    const Array<scalar> c = th.CpByCpvCells();
    const scalar* cc = c.data();
    const scalar* al = th.alpha().internal().data();
    const scalar* at = alphat_ ? alphat_->internal().data() : nullptr;
    scalar* o = out.data();
    if (at) {
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = al[i] + at[i]; });
        acceptorPass(o);
    } else {
        parallel_for(nc, VELA_LAMBDA(label i) { o[i] = al[i]; });
    }
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = cc[i] * o[i]; });
    acceptorPass(o);
    parallel_for(nc, VELA_LAMBDA(label i) { o[i] = phaseAlpha[i] * o[i]; });
    acceptorPass(o);
}

// ============================================================== time step

void CompressibleInterSolver::step() {
    beginStepStage();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    const label nOuter = d ? std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1)) : 1;
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        prePredictorStage(outer, final);
        momentumPredictorStage(final);
        thermophysicalPredictorStage(final);
        pressureCorrectorStage(final);
        transportCorrectorStage(final);
    }
    topoChanged_ = false;
}

void CompressibleInterSolver::refuseInMultiRun(const std::string& region) const {
    const std::string where = "region " + region + ": ";
    if (!foundation_)
        io::refuse("foundationDialect", where + "compressibleVoF regions need constant/" + region + "/phaseProperties");
    if (meshMoving() || refinement_)
        io::refuse("foundationDialect",
                   where + "compressibleVoF regions on moving or refining meshes are not supported yet");
    if (isoAdv_ || film_ || lts_)
        io::refuse("foundationDialect",
                   where + "this compressibleVoF set-up is not supported in multi-region cases yet");
}

void CompressibleInterSolver::beginStepStage() {
    clearSolverRecords();
    storeOldTimes();
    ++stepCount_;
    // The run's first time step, whose old-time fields OpenFOAM creates
    // where they are first asked for. A solver rebuilt on a changed mesh
    // continues a run: v1912's and v2412's old-time fields exist and were
    // mapped (OpenFOAM Foundation rebuilds are not validated and keep the
    // run's-first-step forms).
    // OpenFOAM 13/14 after a refinement: the old-time fields exist and
    // were mapped, so the rebuilt solver does not use the first forms.
    const bool rebuiltRefined = foundation_ && refinement_ && io::caseOverlay();
    const bool first = stepCount_ == 1 && ((foundation_ && !rebuiltRefined) || nIterations_ == 0);
    stepFirst_ = first;
    if (dym_ || fdym_) storeDyMDivergences();
    alphaOld_ = alpha1_->internal().clone();
    if (nAlphaSubCycles_ > 1) alphaStepOld_ = alpha1_->internal().clone();
    alphaOldB_ = alpha1_->boundary().clone();
    alphaOcCoeff_ = 0;
    rho0_ = rho_->internal().clone();
    Told_ = T_->internal().clone();
    KEold_ = KE_->internal().clone();
    pRghOld_ = p_->internal().clone();
    if (!first || foundation_) {
        // OpenFOAM Foundation: the phases' densities are first asked for
        // before they change (the continuity errors after the phase
        // fraction), and with sub-cycles alpha2's old value is set first.
        rho1Old_ = thermo1_->rhoField()->internal().clone();
        rho2Old_ = thermo2_->rhoField()->internal().clone();
        if (!first || nAlphaSubCycles_ > 1) alpha2Old_ = alpha2_->internal().clone();
    }
    if (foundation_) {
        e1Old_ = thermo1_->he().internal().clone();
        e2Old_ = thermo2_->he().internal().clone();
    }
    thermo1_->storeOldTimes();
    thermo2_->storeOldTimes();
    if (!phaseTransport_.empty()) phaseTransportStepStart();
    if (film_) {
        // surfaceFilm.evolve() before the PIMPLE loop; Srho and Sh of this
        // step.
        film_->evolve(time_->deltaT(), time_->writeTime());
        const label nc = ctx_->nCells();
        std::vector<double> sr(static_cast<std::size_t>(nc), 0.0), sh(static_cast<std::size_t>(nc), 0.0);
        film_->addPrimarySources(time_->deltaT(), sr, sh);
        filmSrho_.assign(std::vector<scalar>(sr.begin(), sr.end()));
        filmSh_.assign(std::vector<scalar>(sh.begin(), sh.end()));
        profileMark("surface film");
    }

    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    stepNCorr_ = d->getOrDefault<label>("nCorrectors", 1);
    stepMomentumPredictor_ = d->getOrDefault<bool>("momentumPredictor", true);
    stepTurbFinalOnly_ = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    stepOpts_ = PressureCorrectorOptions();
    stepOpts_.transient = true;
    stepOpts_.adjustPhi = false;
    stepOpts_.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    stepCorrectPhi_ = meshMoving() && d->getOrDefault<bool>("correctPhi", true);
    stepMoveMeshOuter_ = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    topoCorrectPhi_ = refinement_ && d->getOrDefault<bool>("correctPhi", true);
    if (meshMoving()) d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    if (overset_ && (stepMoveMeshOuter_ || stepMomentumPredictor_))
        io::refuse("overset",
                   "overCompressibleInterDyMFoam: moveMeshOuterCorrectors and the momentum predictor are "
                   "not supported yet");
}

void CompressibleInterSolver::prePredictorStage(label outer, bool final) {
    const bool first = stepFirst_;
    stepOuter_ = outer;
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    const label nOuter = d ? std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1)) : 1;
    if (overset_) {
        if (outer == 1) {
            // mesh.update() (fields interpolated), gh, the masks, Uf and
            // phi blended with the old face mask, mixture.correct(),
            // phi *= faceMask, made relative.
            overset_->setSolving(true);
            moveMesh(false, final);
            overset_->setSolving(false);
            updateOverset();
            profileMark("mesh motion");
        }
    } else if (meshMoving() && (outer == 1 || stepMoveMeshOuter_)) {
        // mesh.update(); gh and ghf on the moved mesh; with correctPhi
        // phi = Sf & Uf, CorrectPhi (with divU of the step's start),
        // made relative, then the mixture.
        moveMesh(stepCorrectPhi_, final);
        makeGh(false);
        if (stepCorrectPhi_ || fdym_) correctMixture();
        profileMark("mesh motion");
    } else if (fdym_ && topoChanged_ && (outer == 1 || stepMoveMeshOuter_)) {
        // OpenFOAM 13 VoFSolver::motionCorrector after a refinement
        // (correctPhi || mesh.topoChanged()): phi = Sf & Uf (mapped),
        // the compressible CorrectPhi with the mapped divU0, the interface.
        makeGh(false);
        correctPhiTopoChange();
        correctMixture();
        profileMark("mesh motion");
    } else if (dym_ && !fdym_ && topoChanged_ && outer == 1) {
        // v2412 compressibleInterDyMFoam after a dynamicRefineFvMesh change
        // (mesh.changing(), the mesh does not move): gh and ghf of the new
        // mesh; with correctPhi (on by default for a dynamic mesh) phi = Sf
        // & Uf (mapped), CorrectPhi with the mapped divU0, the mixture.
        makeGh(false);
        if (topoCorrectPhi_) {
            correctPhiTopoChange();
            correctMixture();
        }
        profileMark("mesh motion");
    }
    storePrevIter();
    if (isoAdv_)
        solveIsoAlpha(outer == 1, nOuter > 1);
    else
        solveAlpha(final);
    // OpenFOAM 13 twoPhaseSolver::prePredictor: mixture.correct() after the
    // phase fraction (rho and nu = (alpha1 mu1 + alpha2 mu2)/rho; a film
    // next to the region reads them before this region's momentum).
    if (foundation_ && !isoAdv_) updateViscosity();
    if (!phaseTransport_.empty()) correctPhasePhi();
    // OpenFOAM keeps the old density, temperature, kinetic energy and
    // the phases' densities from where they are first asked for: in the
    // first time step that is after the alpha equation (rho), the
    // momentum predictor (K) and the temperature equation (rho1, rho2,
    // alpha2).
    if (first && outer == 1) rho0_ = rho_->internal().clone();
    // Without sub-cycles alpha2's old value is first stored after the
    // phase fraction (OpenFOAM Foundation's continuity error).
    if (foundation_ && first && outer == 1 && nAlphaSubCycles_ == 1) alpha2Old_ = alpha2_->internal().clone();
    if (!foundation_) continuityError();
    if (overset_) {
        // rhoPhi *= faceMask (after the alpha sub-cycle's contErr).
        const Array<scalar> fm = faceMask(cellMask_);
        scalar* rp = rhoPhi_->values().data();
        const scalar* m = fm.data();
        parallel_for(ctx_->nFaces(), VELA_LAMBDA(label f) { rp[f] *= m[f]; });
    }
    if (film_) {
        // contErr -= posPart(Srho).
        scalar* ce = contErr_.data();
        const scalar* sr = filmSrho_.data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { ce[c] -= sr[c] > 0 ? sr[c] : scalar(0); });
    }
    // alphaPhi2 = phi - alphaPhi1 (with this phi).
    {
        const label nf = ctx_->nFaces();
        alphaPhi2_ = Array<scalar>(nf);
        scalar* o2 = alphaPhi2_.data();
        const scalar* ph = phi_->values().data();
        const scalar* a1 = alphaPhiMean_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { o2[f] = ph[f] - a1[f]; });
    }
    if (foundation_) foundationPrePredictor();
}

void CompressibleInterSolver::momentumPredictorStage(bool final) {
    updateViscosity();
    stepUEqn_ = assembleUEqn(final);
    if (stepMomentumPredictor_) {
        solveMomentumPRgh(*stepUEqn_, final);
        updateKineticEnergy();
    }
    if (stepFirst_ && stepOuter_ == 1) KEold_ = KE_->internal().clone();
}

void CompressibleInterSolver::thermophysicalPredictorStage(bool final) {
    if (beforeEnergy_) beforeEnergy_();
    if (foundation_)
        solveTemperatureFoundation(final);
    else
        solveTemperature(final);
    if (isoAdv_) {
        // TEqn.H's mixture.correct(): mu and the interface from the
        // advected alpha.
        muMixI_ = Array<scalar>();
        updateViscosity();
        correctInterface();
    }
}

void CompressibleInterSolver::pressureCorrectorStage(bool final) {
    const bool first = stepFirst_;
    const label outer = stepOuter_;
    if (first && outer == 1 && !foundation_) {
        rho1Old_ = thermo1_->rhoField()->internal().clone();
        rho2Old_ = thermo2_->rhoField()->internal().clone();
    }
    // alpha2 is set inside the alpha sub-cycles, whose time indices
    // differ from the time step's: OpenFOAM then stores its old value
    // again when the pressure equation asks for it, so ddt(alpha2) sees
    // the current alpha2. Without sub-cycles that happens only in the
    // first time step.
    if (!foundation_ && ((first && outer == 1) || nAlphaSubCycles_ > 1)) alpha2Old_ = alpha2_->internal().clone();
    stepOpts_.finalOuter = final;
    for (label corr = 1; corr <= stepNCorr_; ++corr) {
        stepOpts_.finalCorrector = corr == stepNCorr_;
        correctPressure(*stepUEqn_, stepOpts_);
        profileMark("pressure correction");
    }
}

void CompressibleInterSolver::transportCorrectorStage(bool final) {
    if (!stepTurbFinalOnly_ || final) {
        correctTurbulence(final);
        profileMark("turbulence");
    }
    stepUEqn_.reset();
}

// ============================================================== Foundation compressibleVoF

namespace {

// OpenFOAM's fvSchemes lookup: the name itself, else with the phase group
// names (".<word>") filtered out ("div(alphaRhoPhi.water,e.water)" ->
// "div(alphaRhoPhi,e)"), else the default.
std::string filterGroup(const std::string& name) {
    std::string out;
    bool found = false;
    for (const char c : name) {
        if (c == '.') {
            found = true;
        } else if (!found || !std::isalnum(static_cast<unsigned char>(c))) {
            found = false;
            out += c;
        }
    }
    return out;
}

std::string groupedTerm(const fv::FvSchemes& s, const char* section, const std::string& term) {
    const io::Dictionary* d = s.dict().findDict(section);
    if (d && !d->found(term) && term.find('.') != std::string::npos && d->found(filterGroup(term)))
        return filterGroup(term);
    return term;
}

}  // namespace

void CompressibleInterSolver::storeFoundationThermoFields() {
    // heThermo::calculate of OpenFOAM Foundation stores Cv and kappa with the
    // other properties; the equations use those until the next update.
    const auto one = [&](const thermo::FluidThermo& th, Array<scalar>& cv, Array<scalar>& cvB, Array<scalar>& k,
                         Array<scalar>& kB, Array<scalar>& cp, Array<scalar>& cpB) {
        th.Cv(cv, cvB);
        th.Cp(cp, cpB);
        const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
        k = Array<scalar>(nc);
        kB = Array<scalar>(nb);
        const thermo::FluidThermo::MixtureView mv = th.mixtureView();
        const scalar* pc = th.p().internal().data();
        const scalar* pb = th.p().boundary().data();
        const scalar* Tc = th.T().internal().data();
        const scalar* Tb = th.T().boundary().data();
        scalar* ko = k.data();
        scalar* kbo = kB.data();
        thermo::forThermoCells(
            mv, nc, VELA_LAMBDA(label c, const thermo::ThermoProperties& tp) { ko[c] = tp.kappa(pc[c], Tc[c]); });
        thermo::forThermoFaces(
            mv, 0, nb, VELA_LAMBDA(label b, const thermo::ThermoProperties& tp) { kbo[b] = tp.kappa(pb[b], Tb[b]); });
    };
    one(*thermo1_, cv1_, cv1B_, kappa1_, kappa1B_, cp1_, cp1B_);
    one(*thermo2_, cv2_, cv2B_, kappa2_, kappa2B_, cp2_, cp2B_);
}

void CompressibleInterSolver::foundationPrePredictor() {
    // alphaRhoPhi_i = interpolate(rho_i) alphaPhi_i, rhoPhi = their sum,
    // contErr_i = ddt(alpha_i, rho_i) + div(alphaRhoPhi_i).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    if (!alphaRhoPhi1_) {
        alphaRhoPhi1_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaRhoPhi." + phase1_, scalar(0));
        alphaRhoPhi2_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaRhoPhi." + phase2_, scalar(0));
    }
    {
        const Array<scalar> r1f = faceValues(*thermo1_->rhoField());
        const Array<scalar> r2f = faceValues(*thermo2_->rhoField());
        scalar* o1 = alphaRhoPhi1_->values().data();
        scalar* o2 = alphaRhoPhi2_->values().data();
        scalar* r = rhoPhi_->values().data();
        const scalar* a1 = alphaPhiMean_.data();
        const scalar* a2 = alphaPhi2_.data();
        const scalar* f1 = r1f.data();
        const scalar* f2 = r2f.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o1[f] = o2[f] = r[f] = 0;
                    return;
                }
                o1[f] = f1[f] * a1[f];
                o2[f] = f2[f] * a2[f];
                r[f] = o1[f] + o2[f];
            });
    }
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const bool moving = fdym_ && meshMoving();
    const auto d1 = fv::fvc::div(*alphaRhoPhi1_);
    const auto d2 = fv::fvc::div(*alphaRhoPhi2_);
    contErr1_ = Array<scalar>(nc);
    contErr2_ = Array<scalar>(nc);
    contErr_ = Array<scalar>(nc);
    scalar* c1 = contErr1_.data();
    scalar* c2 = contErr2_.data();
    scalar* ce = contErr_.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* a10 = alphaOld_.data();
    const scalar* a20 = alpha2Old_.data();
    const scalar* r1 = thermo1_->rhoField()->internal().data();
    const scalar* r2 = thermo2_->rhoField()->internal().data();
    const scalar* r10 = rho1Old_.data();
    const scalar* r20 = rho2Old_.data();
    const scalar* d1i = d1.internal().data();
    const scalar* d2i = d2.internal().data();
    // - fvModels().source(alpha_i, rho_i) & rho_i
    Array<scalar> S1, S2;
    const bool cav = cavitation_.model >= 0 || filmTransfer_.active || phaseMass_;
    if (cavitation_.model >= 0) cavitationContinuity(S1, S2);
    if (filmTransfer_.active) filmTransferContinuity(S1, S2);
    if (phaseMass_) phaseMassRates(S1, S2);
    const scalar* s1 = S1.data();
    const scalar* s2 = S2.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar f0 = moving ? v.m.V0[c] / v.m.V[c] : scalar(1);
            c1[c] = (moving ? rDt * (a1[c] * r1[c] - a10[c] * r10[c] * f0) : rDt * (a1[c] * r1[c] - a10[c] * r10[c])) +
                    d1i[c];
            c2[c] = (moving ? rDt * (a2[c] * r2[c] - a20[c] * r20[c] * f0) : rDt * (a2[c] * r2[c] - a20[c] * r20[c])) +
                    d2i[c];
            if (cav) {
                c1[c] = c1[c] - s1[c];
                c2[c] = c2[c] - s2[c];
            }
            ce[c] = c1[c] + c2[c];
        });
}

namespace {

// fvMatrix *= cell field: rows scaled (diagonal, the owner row's upper and
// neighbour row's lower coefficients, source and the boundary coefficients
// of each face's cell).
void scaleRows(fv::fvScalarMatrix& M, const Array<scalar>& sc) {
    const fv::FvView v = M.context().view();
    const label nc = v.m.nCells, ni = v.m.nInternalFaces, nb = M.context().nBoundaryFaces();
    const scalar* s = sc.data();
    scalar* D = M.ldu().diag().data();
    scalar* S = M.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            D[c] *= s[c];
            S[c] *= s[c];
        });
    scalar* L = M.ldu().lower().data();
    scalar* Up = M.ldu().upper().data();
    parallel_for(
        ni, VELA_LAMBDA(label f) {
            Up[f] *= s[v.m.owner[f]];
            const label n = v.m.neighbour[f];
            if (n < nc) L[f] *= s[n];
        });
    scalar* ic = M.internalCoeffs().data();
    scalar* bc = M.boundaryCoeffs().data();
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            const scalar x = s[v.m.owner[ni + b]];
            ic[b] *= x;
            bc[b] *= x;
        });
}

}  // namespace

void CompressibleInterSolver::kappaEffBoundary(Array<scalar>& out) const {
    const label nb = ctx_->nBoundaryFaces();
    if (out.size() != nb) out = Array<scalar>(nb);
    scalar* ob = out.data();
    const scalar* a1b = alpha1_->boundary().data();
    const scalar* a2b = alpha2_->boundary().data();
    const scalar* k1b = kappa1B_.data();
    const scalar* k2b = kappa2B_.data();
    const fv::volScalarField* nutF = turbulence_ ? turbulence_->findField("nut") : nullptr;
    if (nutF) {
        const scalar* ntb = nutF->boundary().data();
        const scalar* r1b = thermo1_->rhoField()->boundary().data();
        const scalar* r2b = thermo2_->rhoField()->boundary().data();
        const scalar* c1b = cp1B_.data();
        const scalar* c2b = cp2B_.data();
        parallel_for(
            nb, VELA_LAMBDA(label i) {
                ob[i] = a1b[i] * (k1b[i] + r1b[i] * c1b[i] * ntb[i]) + a2b[i] * (k2b[i] + r2b[i] * c2b[i] * ntb[i]);
            });
    } else {
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = a1b[i] * k1b[i] + a2b[i] * k2b[i]; });
    }
}

void CompressibleInterSolver::solveTemperatureFoundation(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    fv::volScalarField& T = *T_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const fv::GradScheme gs = schemes_.grad("grad(T)");
    const bool moving = fdym_ && meshMoving();

    // VoFFilmTransfer: the transfer phase's energy source.
    Array<scalar> eSourceA, eSourceRhs, sourceWork;
    if (filmTransfer_.active) {
        filmTransferEnergy(eSourceA, eSourceRhs);
        filmTransferWork(sourceWork);
    }
    // massSource of one phase: explicit (no diagonal).
    if (phaseMass_) {
        phaseMassEnergy(eSourceRhs);
        phaseMassWork(sourceWork);
    }
    // Cv_i (ddt(alpha_i, rho_i, T) + div(alphaRhoPhi_i, T) - Sp(contErr_i, T))
    const auto phaseMatrix = [&](int phase) {
        const fv::surfaceScalarField& arp = phase == 1 ? *alphaRhoPhi1_ : *alphaRhoPhi2_;
        fv::fvScalarMatrix M =
            fv::fvm::div(arp, T, schemes_.div(groupedTerm(schemes_, "divSchemes", "div(" + arp.name() + ",T)")), gs);
        scalar* D = M.ldu().diag().data();
        scalar* S = M.source().data();
        const scalar* a = (phase == 1 ? alpha1_ : alpha2_)->internal().data();
        const scalar* a0 = phase == 1 ? alphaOld_.data() : alpha2Old_.data();
        const scalar* r = (phase == 1 ? thermo1_ : thermo2_)->rhoField()->internal().data();
        const scalar* r0 = phase == 1 ? rho1Old_.data() : rho2Old_.data();
        const scalar* t0 = Told_.data();
        const scalar* ce = phase == 1 ? contErr1_.data() : contErr2_.data();
        // - (Sp(contErr_i, T) + Sp(e_iSource.A(), T)) where e_iSource has a diagonal.
        const scalar* eA = filmTransfer_.active && filmTransfer_.phase == phase ? eSourceA.data() : nullptr;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                const scalar V0 = moving ? v.m.V0[c] : V;
                D[c] = rDt * a[c] * r[c] * V + D[c];
                S[c] = rDt * a0[c] * r0[c] * t0[c] * V0 + S[c];
                D[c] -= eA ? V * ce[c] + V * eA[c] : V * ce[c];
            });
        scaleRows(M, phase == 1 ? cv1_ : cv2_);
        return M;
    };
    fv::fvScalarMatrix M = phaseMatrix(1);
    {
        fv::fvScalarMatrix M2 = phaseMatrix(2);
        M += M2;
    }
    // correction(M): M - (M & T).
    {
        const Array<scalar> mt = M.applyToPsi();
        scalar* S = M.source().data();
        const scalar* m = mt.data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * m[c]; });
    }
    // + ddt(alpha_i, rho_i, e_i) + div(alphaRhoPhi_i, e_i) - contErr_i e_i
    for (int phase = 1; phase <= 2; ++phase) {
        const thermo::FluidThermo& th = phase == 1 ? *thermo1_ : *thermo2_;
        const fv::surfaceScalarField& arp = phase == 1 ? *alphaRhoPhi1_ : *alphaRhoPhi2_;
        const fv::volScalarField& e = th.he();
        const auto de =
            fv::fvc::div(arp, e,
                         schemes_.div(groupedTerm(schemes_, "divSchemes", "div(" + arp.name() + "," + e.name() + ")")),
                         schemes_.grad("grad(" + e.name() + ")"));
        scalar* S = M.source().data();
        const scalar* a = (phase == 1 ? alpha1_ : alpha2_)->internal().data();
        const scalar* a0 = phase == 1 ? alphaOld_.data() : alpha2Old_.data();
        const scalar* r = th.rhoField()->internal().data();
        const scalar* r0 = phase == 1 ? rho1Old_.data() : rho2Old_.data();
        const scalar* ei = e.internal().data();
        const scalar* e0 = phase == 1 ? e1Old_.data() : e2Old_.data();
        const scalar* dei = de.internal().data();
        const scalar* ce = phase == 1 ? contErr1_.data() : contErr2_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                const scalar f0 = moving ? v.m.V0[c] / V : scalar(1);
                S[c] -= V * (moving ? rDt * (a[c] * r[c] * ei[c] - a0[c] * r0[c] * e0[c] * f0)
                                    : rDt * (a[c] * r[c] * ei[c] - a0[c] * r0[c] * e0[c]));
                S[c] -= V * dei[c];
                S[c] += V * (ce[c] * ei[c]);
            });
    }
    // - laplacian(kappaEff, T), kappaEff = alpha1 kappa1 + alpha2 kappa2.
    {
        fv::volScalarField kappaEff = calculated(ctx, "kappaEff");
        scalar* oi = kappaEff.internal().data();
        scalar* ob = kappaEff.boundary().data();
        const scalar* a1 = alpha1_->internal().data();
        const scalar* a1b = alpha1_->boundary().data();
        const scalar* a2 = alpha2_->internal().data();
        const scalar* a2b = alpha2_->boundary().data();
        const scalar* k1 = kappa1_.data();
        const scalar* k1b = kappa1B_.data();
        const scalar* k2 = kappa2_.data();
        const scalar* k2b = kappa2B_.data();
        // With turbulence (compressibleInterPhaseThermophysicalTransport):
        // kappa_i + rho_i Cp_i nut.
        const fv::volScalarField* nutF = turbulence_ ? turbulence_->findField("nut") : nullptr;
        if (nutF) {
            const scalar* nt = nutF->internal().data();
            const scalar* ntb = nutF->boundary().data();
            const scalar* r1 = thermo1_->rhoField()->internal().data();
            const scalar* r1b = thermo1_->rhoField()->boundary().data();
            const scalar* r2 = thermo2_->rhoField()->internal().data();
            const scalar* r2b = thermo2_->rhoField()->boundary().data();
            const scalar* c1 = cp1_.data();
            const scalar* c1b = cp1B_.data();
            const scalar* c2 = cp2_.data();
            const scalar* c2b = cp2B_.data();
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    oi[i] = a1[i] * (k1[i] + r1[i] * c1[i] * nt[i]) + a2[i] * (k2[i] + r2[i] * c2[i] * nt[i]);
                });
            parallel_for(
                nb, VELA_LAMBDA(label i) {
                    ob[i] = a1b[i] * (k1b[i] + r1b[i] * c1b[i] * ntb[i]) + a2b[i] * (k2b[i] + r2b[i] * c2b[i] * ntb[i]);
                });
        } else {
            parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = a1[i] * k1[i] + a2[i] * k2[i]; });
            parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = a1b[i] * k1b[i] + a2b[i] * k2b[i]; });
        }
        if (ctx.nGhosts() > 0) kappaEff.updateGhosts();
        fv::fvScalarMatrix L = fv::fvm::laplacian(kappaEff, T, schemes_.laplacian("laplacian(kappaEff,T)"), gs);
        M -= L;
    }
    // + div(phi, p) + ddt(rho, K) + div(rhoPhi, K) - (contErr1 + contErr2) K
    //   (totalInternalEnergy), else + p div(phi).
    {
        scalar* S = M.source().data();
        const scalar* p = pStatic_->internal().data();
        if (totalInternalEnergy_) {
            // fvc::div(fvc::absolute(phi, U), p): the absolute flux keeps
            // phi's name.
            fv::surfaceScalarField absPhi(ctx, "phi", scalar(0));
            {
                scalar* o = absPhi.values().data();
                const scalar* a = phi_->values().data();
                const scalar* m = moving ? meshPhi_.data() : nullptr;
                parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = m ? a[f] + m[f] : a[f]; });
            }
            const auto divUp = fv::fvc::div(absPhi, *pStatic_, schemes_.div("div(phi,p)"));
            const auto divK = fv::fvc::div(*rhoPhi_, *KE_, schemes_.div("div(rhoPhi,K)"));
            const scalar* du = divUp.internal().data();
            const scalar* dk = divK.internal().data();
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.data();
            const scalar* k = KE_->internal().data();
            const scalar* k0 = KEold_.data();
            const scalar* c1 = contErr1_.data();
            const scalar* c2 = contErr2_.data();
            // - (U & (fvModels.source(rho, U) & U)): the work of the
            // momentum sources (porosityForce, VoFFilmTransfer). The porosity
            // adds its resistance P to the left-hand side, so the source is -P.
            if (porosity_ && filmTransfer_.active)
                io::refuse("VoFFilmTransfer", "VoFFilmTransfer together with a porosity force is not supported yet");
            Array<scalar> porosityWork;
            if (porosity_) {
                fv::fvVectorMatrix P(*U_);
                fvOptions_->addSup(P);
                const Array<Vec3> PU = P.applyToPsi();
                porosityWork = Array<scalar>(nc);
                const Vec3* pu = PU.data();
                const Vec3* u = U_->internal().data();
                scalar* w = porosityWork.data();
                parallel_for(nc, VELA_LAMBDA(label c) { w[c] = -dot(u[c], pu[c]); });
            }
            const scalar* sw = porosity_                              ? porosityWork.data()
                               : (filmTransfer_.active || phaseMass_) ? sourceWork.data()
                                                                      : nullptr;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar ddtK = moving ? rDt * (r[c] * k[c] - r0[c] * k0[c] * v.m.V0[c] / v.m.V[c])
                                               : rDt * (r[c] * k[c] - r0[c] * k0[c]);
                    scalar x = du[c] + (ddtK + dk[c]);
                    if (sw) x -= sw[c];
                    x -= (c1[c] + c2[c]) * k[c];
                    S[c] -= v.m.V[c] * x;
                });
        } else {
            fv::surfaceScalarField absPhi(ctx, "phi", scalar(0));
            {
                scalar* o = absPhi.values().data();
                const scalar* a = phi_->values().data();
                const scalar* m = moving ? meshPhi_.data() : nullptr;
                parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = m ? a[f] + m[f] : a[f]; });
            }
            const auto dphi = fv::fvc::div(absPhi);
            const scalar* d = dphi.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * (p[c] * d[c]); });
        }
    }
    // == (e1Source & e1) + (e2Source & e2)
    if (filmTransfer_.active || phaseMass_) {
        scalar* S = M.source().data();
        const scalar* m = eSourceRhs.data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * m[c]; });
    }
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", T.name(), finalIter);
    if (alpha > 0) M.relax(static_cast<scalar>(alpha));
    logSolve(M.solve(linearSolver(finalIter ? "TFinal" : "T")));
    T.correctBoundaryConditions();

    // correctThermo, then the mixture's density and viscosity.
    copyTemperature(T, thermo1_->T());
    thermo1_->setEnergyFrom(T);
    thermo1_->correct();
    copyTemperature(T, thermo2_->T());
    thermo2_->setEnergyFrom(T);
    thermo2_->correct();
    storeFoundationThermoFields();
    updateRho();
    updateViscosity();
    profileMark("energy");
}

void CompressibleInterSolver::boundPressure() {
    // Foam::bound(p, min): where p falls below min, max(p, average(max(p,
    // min)) pos0(-p), min) per cell, and max(p_b, p_P pos0(-p_b), min) on
    // the boundary faces (forced, ==).
    fv::volScalarField& p = *pStatic_;
    // The coupled faces' neighbour values (patchNeighbourField) are this
    // solve's: the ghosts are refreshed first.
    if (p.context().nGhosts() > 0) p.updateGhosts();
    const fv::FvView v = p.context().view();
    const label nc = v.m.nCells, nb = v.nActiveBoundaryFaces;
    scalar* pi = p.internal().data();
    scalar* pb = p.boundary().data();
    const scalar big = scalar(1e300);
    const scalar* act = v.boundaryActive;
    const scalar psiMin = pBound_;
    const scalar minV = parallel::min(-parallel_max<scalar>(
        nc + nb,
        VELA_LAMBDA(label i) {
            if (i < nc) return -pi[i];
            return act[i - nc] != 0 ? -pb[i - nc] : -big;
        },
        -big));
    if (!(minV < psiMin)) return;
    const scalar maxV = parallel::max(parallel_max<scalar>(
        nc + nb,
        VELA_LAMBDA(label i) {
            if (i < nc) return pi[i];
            return act[i - nc] != 0 ? pb[i - nc] : -big;
        },
        -big));
    const scalar avg = parallel::sum(parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return pi[c]; })) /
                       static_cast<scalar>(parallel::sum(static_cast<long long>(nc)));
    log_ << "bounding " << p.name() << ", min: " << minV << " max: " << maxV << " average: " << avg << "\n";
    Array<scalar> out(nc);
    scalar* o = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar x = pi[c];
            scalar r = x;
            if (x <= 0) {
                scalar sm = 0, ar = 0;
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    scalar val;
                    if (f < v.m.nInternalFaces) {
                        const scalar w = v.m.weights[f];
                        const scalar a = maxS(pi[v.m.owner[f]], psiMin), b = maxS(pi[v.m.neighbour[f]], psiMin);
                        val = w * (a - b) + b;
                    } else {
                        const label b = f - v.m.nInternalFaces;
                        if (v.boundaryActive[b] == 0) continue;
                        val = maxS(pb[b], psiMin);
                    }
                    sm += v.m.magSf[f] * val;
                    ar += v.m.magSf[f];
                }
                r = maxS(x, sm / ar);
            }
            o[c] = maxS(r, psiMin);
        });
    const scalar* oc = out.data();
    parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = oc[c]; });
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            if (act[b] == 0) return;
            const scalar x = pb[b];
            const scalar pP = pi[v.m.owner[v.m.nInternalFaces + b]];
            pb[b] = maxS(maxS(x, x <= 0 ? pP : scalar(0)), psiMin);
        });
    if (p.context().nGhosts() > 0) p.updateGhosts();
}

// ============================================================== turbulence

void CompressibleInterSolver::createAlphat() {
    const fv::FvContext& ctx = *ctx_;
    if (!turbulence_->findField("nut")) return;
    // OpenFOAM 13 compressibleVoF has no alphat: its transport model adds
    // rho_i Cp_i nut to each phase's kappa (solveTemperatureFoundation).
    if (foundation_) return;
    // EddyDiffusivity: alphat = rho nut/Prt, Prt from the model's
    // coefficients (default 1).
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
                                 " is not implemented in compressibleInterFoam cases "
                                 "(compressible::alphatWallFunction is)");
        }
    }
    alphatWallPrt_.assign(wallPrt);
    updateAlphat();
}

void CompressibleInterSolver::updateAlphat() {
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
    // Calculated and wall-function patches keep these values; the others
    // are evaluated (alphat.correctBoundaryConditions()).
    for (label i = 0; i < alphat_->nPatches(); ++i) models::EddyViscosity::fixAlphatPatchValues(*alphat_, i);
    alphat_->correctBoundaryConditions();
}

void CompressibleInterSolver::correctTurbulence(bool finalIter) {
    // CompressibleTurbulenceModel::nu() = mixture mu/rho with the current
    // density (after the pressure correctors) and the mu of the last
    // temperature equation.
    if (!phaseTransport_.empty()) {
        correctPhaseTransport(finalIter);
        return;
    }
    updateViscosity();
    turbulence_->correctViscosity();
    if (!turbulence_->frozen()) turbulence_->correct(finalIter);
    if (alphat_) updateAlphat();
}

void CompressibleInterSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    // fvm::ddt(rho, psi), Euler, with rho's and psi's old-time values.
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
            S[c] += rDt * r0[c] * f0[c] * v.m.V0[c];  // V0 is V on a static mesh
        });
}

}  // namespace vela::solvers
