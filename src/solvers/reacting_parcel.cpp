// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// reactingParcelFoam (vela/solvers/reacting_parcel.hpp).
#include "vela/solvers/reacting_parcel.hpp"

#include <algorithm>
#include <filesystem>
#include <functional>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fa/kinematic_thin_film.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/velocity_film_shell_patch_field.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

std::string& ReactingParcelSolver::cloudName() {
    static thread_local std::string name = "reactingCloud1";
    return name;
}

namespace {

// A Foundation multicomponentFluid case (solver module) without p_rgh.
bool foundationClouds(const std::string& caseDir, bool spray) {
    if (spray || !io::foundationDialect()) return false;
    namespace fs = std::filesystem;
    return !fs::exists(caseDir + "/0/p_rgh") && !fs::exists(caseDir + "/0/p_rgh.orig");
}

std::string foundationCloudType(const io::Case& c, const std::string& name) {
    io::ParseOptions po;
    po.caseDir = c.dir();
    const io::Dictionary d = io::readDictionary(c.constantDir() + "/" + name + "Properties", po);
    return d.getOrDefault<std::string>("type", "reactingMultiphaseCloud");
}

lagrangian::CloudKind foundationCloudKind(const io::Case& c, const std::string& name, bool second) {
    const std::string type = foundationCloudType(c, name);
    if (type == "reactingCloud" || type == "sprayCloud") return lagrangian::CloudKind::reacting;
    if (type == "reactingMultiphaseCloud") return lagrangian::CloudKind::reactingMultiphase;
    if (second && type == "thermoCloud") return lagrangian::CloudKind::thermo;
    io::refuse("cloudType", "constant/" + name + "Properties: cloud type " + type +
                                " is not supported yet (reactingCloud, reactingMultiphaseCloud, sprayCloud" +
                                (second ? ", thermoCloud" : "") + ")");
}

// The clouds fvModel's cloud names (OpenFOAM 13 `clouds (a b);`, default
// the single cloud "cloud").
std::vector<std::string> foundationCloudNames(const io::Case& c) {
    const std::string f = c.constantDir() + "/fvModels";
    if (!io::fileExists(f)) return {"cloud"};
    io::ParseOptions po;
    po.caseDir = c.dir();
    const io::Dictionary d = io::readDictionary(f, po);
    for (const io::Entry* e : d.entries())
        if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "clouds" && e->dict().found("clouds"))
            return e->dict().get<std::vector<std::string>>("clouds");
    return {"cloud"};
}

}  // namespace

bool& ReactingParcelSolver::heterogeneous() {
    static thread_local bool on = false;
    return on;
}

ReactingParcelSolver::ReactingParcelSolver(const std::string& caseDir, std::ostream& log, bool spray, bool simple,
                                           bool coal, bool coalModels, bool movingMesh, bool engineMesh)
    : ReactingSolver(caseDir, log, !coal && (!spray || simple), false,
                     !spray && !simple && !coal && !foundationClouds(caseDir, spray), simple,
                     coal || foundationClouds(caseDir, spray), movingMesh, engineMesh, true),
      spray_(spray),
      simple_(simple),
      coal_(coal),
      simpleCoal_(simple && coalModels),
      engine_(engineMesh),
      foundation_(!coal && !movingMesh && !engineMesh && foundationClouds(caseDir, spray)) {
    const fv::FvContext& ctx = *ctx_;
    const std::string app = spray && simple       ? "simpleSprayFoam"
                            : engineMesh          ? "engineFoam"
                            : spray && movingMesh ? "sprayDyMFoam"
                            : spray               ? "sprayFoam"
                            : simpleCoal_         ? "simpleCoalParcelFoam"
                            : simple              ? "simpleReactingParcelFoam"
                            : coal                ? "coalChemistryFoam"
                            : heterogeneous()     ? "reactingHeterogenousParcelFoam"
                                                  : "reactingParcelFoam";
    const bool parcelFoam = !spray && !simple && !coal;  // reactingParcelFoam
    if (lts_ && ((!parcelFoam && !(coal && !simple)) || heterogeneous()))
        io::refuse("ddtSchemes", app + ": local time stepping (localEuler) is not supported yet");
    if (movingMesh && refinement_)
        io::refuse("dynamicMeshDict",
                   app + ": mesh refinement (topology changes) with a spray cloud is not supported yet");
    if (thermo_->he().name() != "h" && thermo_->he().name() != "e")
        throw std::runtime_error(app + ": the energy must be h or e");
    const io::Dictionary& d = algorithmDict();
    if (parcelFoam && foundation_ && d.getOrDefault<bool>("SIMPLErho", false))
        io::refuse("PIMPLE", app + ": SIMPLErho is not supported yet");
    if (spray && !d.getOrDefault<bool>("solveFlow", true))
        io::refuse("PIMPLE", app + ": solveFlow false is not supported yet");
    if (simple) {
        // createFields.H: rhoMax (GREAT) and rhoMin (0) from the SIMPLE dict.
        rhoMax_ = static_cast<scalar>(d.getOrDefault<double>("rhoMax", 1e15));
        rhoMin_ = static_cast<scalar>(d.getOrDefault<double>("rhoMin", 0.0));
    }
    readGravity();
    std::vector<std::string> foundationNames;
    if (foundation_) {
        foundationNames = foundationCloudNames(case_);
        if (foundationNames.empty() || foundationNames.size() > 2)
            io::refuse("fvModels", "constant/fvModels: the clouds fvModel with " +
                                       std::to_string(foundationNames.size()) +
                                       " clouds is not supported yet (one or two)");
        if (cloudName() == "reactingCloud1") cloudName() = foundationNames[0];
    }
    foundationStress_ = foundation_;
    // OpenFOAM 13: thermophysicalTransport->predict() sets alphat at the
    // start of the PIMPLE iteration (from the previous nut).
    alphatAtPredict_ = foundation_;
    flowMassSources_ = false;  // foundationStep sets the mass sources itself
    if (parcelFoam && !foundation_) {
        makeGh();
        // Force p_rgh to be consistent with p.
        pRghFromP();
        // createDpdt.H: the old level of p.
        pt0_.ensure0(pt_->internal(), pt_->boundary());
    }
    // createRadiationModel.H. (The reacting solver's set-up may have made the
    // OpenFOAM 13/14 radiation fvModel already and registered its qr: point
    // the registry at the new model's qr before the old model goes.)
    const fv::volScalarField* oldQr = radiation_ ? &radiation_->qr() : nullptr;
    auto newRadiation = Radiation::New(ctx, case_, schemes_, startTimeName_, *thermo_, log_);
    if (oldQr && ctx_->registry().scalarField("qr") == oldQr) {
        if (newRadiation)
            ctx_->registry().add("qr", newRadiation->qr());
        else
            ctx_->registry().remove("qr");
    }
    radiation_ = std::move(newRadiation);
    if (radiation_) {
        radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });
        radiation_->setHeatRelease(&Qdot());
    }
    if (radiation_ && foundation_) {
        // OpenFOAM 13: the radiation fvModel corrects in the energy
        // equation's source (after the species).
        radiationInEnergy_ = true;
        radiationBeforeEnergy_ = false;
    }

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_, nullptr, &case_.meshExtras());
    // particle::hitCyclicPatch / hitCyclicAMIPatch and processorCyclic
    // rotations, as in the kinematic solvers.
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_, false);
    log_ << (spray                   ? "\nConstructing spray cloud\n"
             : (coal || simpleCoal_) ? "\nConstructing coal cloud\n"
                                     : "\nConstructing reacting cloud\n");
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(
        spray                    ? std::string(simple ? "sprayCloud1" : "sprayCloud")
        : simple && !foundation_ ? std::string("reactingCloud1")
        : coal                   ? std::string("coalCloud1")
                                 : cloudName(),
        case_, *trackMesh_, g_, log_, "", false,
        spray                           ? lagrangian::CloudKind::reacting
        : parcelFoam && heterogeneous() ? lagrangian::CloudKind::heterogeneous
        : foundation_                   ? foundationCloudKind(case_, cloudName(), false)
                                        : lagrangian::CloudKind::reactingMultiphase,
        spray || (foundation_ && foundationCloudType(case_, cloudName()) == "sprayCloud"));
    if (coal) {
        log_ << "\nConstructing limestone cloud\n";
        limestone_ = std::make_unique<lagrangian::KinematicCloud>("limestoneCloud1", case_, *trackMesh_, g_, log_, "",
                                                                  false, lagrangian::CloudKind::thermo);
        limestone_->shareParticleCounter(*cloud_);
    } else if (foundationNames.size() == 2) {
        // The clouds fvModel's second cloud (OpenFOAM 13 evolves the clouds
        // in list order; particle counters are shared).
        log_ << "\nConstructing cloud " << foundationNames[1] << "\n";
        limestone_ = std::make_unique<lagrangian::KinematicCloud>(
            foundationNames[1], case_, *trackMesh_, g_, log_, "", false,
            foundationCloudKind(case_, foundationNames[1], true),
            foundationCloudType(case_, foundationNames[1]) == "sprayCloud");
        limestone_->adoptParticleCounter(*cloud_);
    }
    for (lagrangian::KinematicCloud* c : {cloud_.get(), limestone_.get()}) {
        if (!c) continue;
        if (!simple && !lts_ && c->active() && !c->transient())
            io::refuse("solution",
                       app + ": steady-state cloud tracking (solution transient false) is not supported yet");
        if (!coal && !simpleCoal_ && !foundation_ &&
            (c->reactingSettings().radiation || c->reactingSettings().coal.devol != 0 ||
             c->reactingSettings().coal.surface != 0))
            io::refuse("subModels", app +
                                        ": cloud radiation, devolatilisation and surface reactions are supported "
                                        "in coalChemistryFoam and simpleCoalParcelFoam only (for now)");
        if (c->reactingSettings().radiation) {
            const fv::volScalarField* G = radiation_ ? radiation_->incidentRadiation() : nullptr;
            if (!G) io::refuse("radiation", "cloud " + c->name() + ": cloud radiation needs the P1 radiation model");
            c->setRadiation(&G->internal(), stefanBoltzmann());
        }
    }
    if (radiation_)
        for (const std::string& n : radiation_->cloudNames())
            if (!(n == cloud_->name() || (limestone_ && n == limestone_->name())) ||
                !(n == cloud_->name() ? cloud_ : limestone_)->reactingSettings().radiation)
                io::refuse("radiation",
                           "radiationProperties: cloud " + n + " is not a cloud of " + app + " with radiation on");
    if (cloud_->dispersion() || (limestone_ && limestone_->dispersion())) updateCloudTurbulence();
    cloud_->readRestart(case_.dataDir() + "/" + startTimeName_);
    if (limestone_) limestone_->readRestart(case_.dataDir() + "/" + startTimeName_);
    // SLGThermo: the cloud reads the liquids and solids of the carrier's
    // thermophysicalProperties (its own copy of the file).
    for (const char* k : {"liquids", "solids"})
        if (const io::Entry* e = thermo_->settings().dict.findEntry(k)) lagrangian::markEntryTreeUsed(*e);
    Cpc_ = Array<scalar>(ctx.nCells());
    kappac_ = Array<scalar>(ctx.nCells());
    bool needPoints = false, needUPoints = false;
    for (lagrangian::KinematicCloud* c : {cloud_.get(), limestone_.get()}) {
        if (!c) continue;
        c->setCarrier(&rho_->internal(), &U_->internal(), &thermo_->mu().internal(), &U_->boundary());
        std::vector<const Array<scalar>*> Y;
        for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
        c->setThermoCarrier(&thermo_->T().internal(), &Cpc_, &kappac_, &pt_->internal(), thermo_->settings().species,
                            thermo_->settings().speciesProps, Y);
        needPoints = needPoints || c->needsPointValues("rho") || c->needsPointValues("U") || c->needsPointValues("mu");
        needUPoints = needUPoints || c->needsPointValues("U");
    }
    if (coal) {
        // createFields.H: rhoEffLagrangian and pDyn (AUTO_WRITE, zero).
        rhoEffL_ = std::make_unique<fv::volScalarField>(ctx, "rhoEffLagrangian", scalar(0), "calculated");
        pDyn_ = std::make_unique<fv::volScalarField>(ctx, "pDyn", scalar(0), "calculated");
    }
    if (needPoints) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (needUPoints && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
    }
    updateCloudCarrier();
    if (!spray && !d.getOrDefault<bool>("solvePrimaryRegion", true)) {
        // Only the cloud and the film are solved: pimpleControl still reads
        // its controls, and the primary solvers are simply not needed.
        for (const char* k : {"nOuterCorrectors", "nCorrectors", "nNonOrthogonalCorrectors", "momentumPredictor",
                              "turbOnFinalIterOnly"})
            if (const io::Entry* e = d.findEntry(k)) e->markUsed();
        if (const io::Entry* e = case_.fvSolution().findEntry("solvers")) {
            e->markUsed();
            if (e->isDict())
                for (const io::Entry* s : e->dict().entries()) {
                    s->markUsed();
                    if (s->isDict())
                        for (const io::Entry* x : s->dict().entries()) x->markUsed();
                }
        }
    }
    if (parcelFoam && !heterogeneous() && !foundation_) {
        // createSurfaceFilmModel.H (after the clouds; reactingParcelFoam only).
        SurfaceFilm::Primary primary;
        primary.U = U_.get();
        primary.p = pt_;
        primary.rho = rho_.get();
        primary.T = &thermo_->T();
        primary.thermo = thermo_.get();
        primary.alphat = [this] { return alphat(); };
        film_ = SurfaceFilm::New(case_, ctx, g_, primary, startTimeName_, log_);
        if (film_ && lts_)
            io::refuse("ddtSchemes",
                       app + ": local time stepping (localEuler) with a surface film is not supported yet");
    }
    if (!film_ && cloud_ && cloud_->surfaceFilmModel()) {
        // v2412 ThermoSurfaceFilm on areaFilms: the registered film of
        // U's velocityFilmShell walls (the first patch's; one region).
        for (label p = 0; p < static_cast<label>(ctx.patches().size()) && areaFilmPatch_ < 0; ++p)
            if (dynamic_cast<fv::VelocityFilmShellPatchField*>(&U_->patchField(p))) areaFilmPatch_ = p;
        if (areaFilmPatch_ < 0)
            io::refuse("surfaceFilmModel",
                       app + ": thermoSurfaceFilm needs a surface film region or a velocityFilmShell wall");
        if (lts_)
            io::refuse("ddtSchemes",
                       app + ": local time stepping (localEuler) with a surface film is not supported yet");
        if (limestone_ && limestone_->surfaceFilmModel())
            io::refuse("surfaceFilmModel", app + ": a second cloud with a surface film model is not supported yet");
        cloud_->useAreaFilm();
        cloud_->setV2412Injection();  // velocityFilmShell exists in v2412 only
    }
    reportNotices(false);
    mem::synchronize();
}

ReactingParcelSolver::~ReactingParcelSolver() = default;

void ReactingParcelSolver::updateCloudCarrier() {
    {
        std::vector<const Array<scalar>*> Y;
        for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
        cloud_->setCarrierY(Y);
        if (limestone_) limestone_->setCarrierY(Y);
    }
    // thermo.Cp() and thermo.kappa() of the mixture at the cell state.
    const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
    const scalar* pc = pt_->internal().data();
    const scalar* Tc = thermo_->T().internal().data();
    scalar* cp = Cpc_.data();
    scalar* ka = kappac_.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const thermo::ThermoProperties m = mv.cell(c);
            cp[c] = m.Cp(pc[c], Tc[c]);
            ka[c] = m.kappa(pc[c], Tc[c]);
        });
    if (!pointInterp_) return;
    const auto needs = [&](const char* f) {
        return cloud_->needsPointValues(f) || (limestone_ && limestone_->needsPointValues(f));
    };
    if (needs("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
    if (needs("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    if (needs("mu")) pointInterp_->interpolate(thermo_->mu().internal(), thermo_->mu().boundary(), muP_);
    for (lagrangian::KinematicCloud* c : {cloud_.get(), limestone_.get()})
        if (c)
            c->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr,
                              muP_.size() ? &muP_ : nullptr);
}

const Array<Vec3>* ReactingParcelSolver::gradk(const fv::volScalarField& k) {
    // gradientDispersionRAS::cacheFields: fvc::grad(k), once per evolve.
    if (!(cloud_->gradientDispersion() || (limestone_ && limestone_->gradientDispersion()))) return nullptr;
    if (gradkStamp_ != time_->timeIndex()) {
        gradk_ = fv::fvc::grad(k, schemes_.grad("grad(" + k.name() + ")")).internal().clone();
        gradkStamp_ = time_->timeIndex();
    }
    return &gradk_;
}

void ReactingParcelSolver::updateCloudTurbulence() {
    // DispersionRASModel::cacheFields: the turbulence model's k and epsilon
    // (kOmegaSST: betaStar*k*omega).
    const models::IncompressibleMomentumTransport& t = *turbulence_;
    const fv::volScalarField* k = t.findField("k");
    const fv::volScalarField* eps = t.findField("epsilon");
    if (!k) io::refuse("dispersionModel", "the dispersion model needs a RAS turbulence model with k");
    if (!eps) {
        const auto* sst = dynamic_cast<const models::KOmegaSST*>(&t);
        if (!sst || (t.type() != "kOmegaSST"))
            io::refuse("dispersionModel",
                       "the dispersion model needs a turbulence model with epsilon (kEpsilon "
                       "family) or kOmegaSST; " +
                           t.type() + " is not supported yet");
        const label nc = ctx_->nCells();
        if (epsilonC_.size() != nc) epsilonC_ = Array<scalar>(nc);
        const scalar bs = sst->betaStar();
        const scalar* kc = sst->k().internal().data();
        const scalar* om = sst->omega().internal().data();
        scalar* e = epsilonC_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { e[c] = bs * kc[c] * om[c]; });
        cloud_->setTurbulence(&k->internal(), &epsilonC_, gradk(*k));
        if (limestone_) limestone_->setTurbulence(&k->internal(), &epsilonC_, gradk(*k));
        return;
    }
    cloud_->setTurbulence(&k->internal(), &eps->internal(), gradk(*k));
    if (limestone_) limestone_->setTurbulence(&k->internal(), &eps->internal(), gradk(*k));
}

void ReactingParcelSolver::evolveCloud() {
    updateCloudCarrier();
    if (cloud_->dispersion() || (limestone_ && limestone_->dispersion())) updateCloudTurbulence();
    const bool filmCloud = film_ && cloud_->surfaceFilmModel();
    const fv::FvContext& ctx = *ctx_;
    // The film's primary patches' faces, in the film's order.
    std::vector<label> filmFaces;
    if (filmCloud)
        for (const label pi : film_->primaryPatches()) {
            const Patch& p = ctx.patches()[static_cast<std::size_t>(pi)];
            for (label k = 0; k < p.size; ++k) filmFaces.push_back(p.start + k);
        }
    if (filmCloud) {
        // ThermoSurfaceFilm: the film thickness (SurfaceFilmModel::inject
        // caches it before the injection) and the carrier velocity on the
        // film's patches.
        if (!filmAttached_) {
            std::vector<std::string> names;
            for (const label pi : film_->primaryPatches())
                names.push_back(ctx.patches()[static_cast<std::size_t>(pi)].name);
            cloud_->attachFilm(names);
            filmAttached_ = true;
        }
        // The wall velocity of the film's faces only (gathered on the device).
        const label nf = static_cast<label>(filmFaces.size());
        if (filmFacesB_.size() != nf) {
            std::vector<label> bf(filmFaces.size());
            for (std::size_t k = 0; k < filmFaces.size(); ++k) bf[k] = filmFaces[k] - ctx.nInternalFaces();
            filmFacesB_.assign(bf);
            filmUw_ = Array<Vec3>(nf);
        }
        {
            const label* bf = filmFacesB_.data();
            const Vec3* Ub = U_->boundary().data();
            Vec3* o = filmUw_.data();
            parallel_for(nf, VELA_LAMBDA(label k) { o[k] = Ub[bf[k]]; });
        }
        cloud_->setFilmState(film_->primaryPatchDelta(), filmUw_.toHost());
        if (film_->injection()) {
            // SurfaceFilmModel::inject: the film's ejected parcels.
            const SurfaceFilm::Ejection e = film_->primaryPatchEjection();
            std::vector<lagrangian::KinematicCloud::FilmEject> fe(e.mass.size());
            for (std::size_t k = 0; k < fe.size(); ++k)
                fe[k] =
                    lagrangian::KinematicCloud::FilmEject{e.mass[k], e.diameter[k], e.rho[k], e.T[k], e.Cp[k], e.U[k]};
            cloud_->setFilmEjection(std::move(fe));
        }
    }
    if (areaFilmPatch_ >= 0) areaFilmBeforeEvolve();
    for (lagrangian::KinematicCloud* c : {cloud_.get(), limestone_.get()}) {
        // particleDose: the carrier fields it reads, as they stand.
        if (!c || c->doseFieldNames().empty()) continue;
        std::vector<std::vector<double>> G;
        for (const std::string& name : c->doseFieldNames()) {
            const fv::volScalarField* f = findExtraScalarField(name);
            if (!f) f = ctx_->registry().scalarField(name);
            if (!f) throw std::runtime_error("cloud " + c->name() + ": particleDose: no field " + name);
            const std::vector<scalar> v = f->internal().toHost();
            G.emplace_back(v.begin(), v.end());
        }
        c->setDoseFields(std::move(G));
    }
    setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
    cloud_->evolve(time_->value(), time_->deltaT(), time_->timeIndex(), time_->writeTime());
    if (areaFilmPatch_ >= 0) areaFilmAfterEvolve();
    if (filmCloud)
        for (const lagrangian::KinematicCloud::FilmHit& h : cloud_->takeFilmHits())
            film_->addSources(filmFaces[static_cast<std::size_t>(h.patchFace)], h.mass, h.momentum, h.pressure,
                              h.energy);
    if (limestone_) setCloudForceFields(*U_, schemes_, case_, *limestone_, *trackMesh_);
    if (limestone_) limestone_->evolve(time_->value(), time_->deltaT(), time_->timeIndex(), time_->writeTime());
    if (radiation_ && !radiation_->cloudNames().empty()) updateDispersedRadiation();
    profileMark("cloud");
}

// SurfaceFilmModel::inject (v2412 areaFilms): the film thickness, the
// carrier velocity and the film's separated mass on the patch faces; the
// ejected parcels take the film's Uf, rho, Tf and Cp; their mass leaves the
// film at once.
void ReactingParcelSolver::areaFilmBeforeEvolve() {
    auto& shell = dynamic_cast<fv::VelocityFilmShellPatchField&>(U_->patchField(areaFilmPatch_));
    fa::KinematicThinFilm& film = shell.film();
    const std::vector<label>& faceLabels = film.mesh().faceLabels;
    if (!filmAttached_) {
        // The cloud numbers the film's patches' faces on in patch order:
        // the area faces must come in that order.
        if (!shell.registeredFilm())
            throw std::logic_error("thermoSurfaceFilm: the first velocityFilmShell's film is not the registered one");
        // faceLabels are mesh (poly) faces; decomposed FvMesh patches can
        // start elsewhere, so each face's carrier boundary slot is mapped.
        std::vector<std::string> names;
        std::vector<label> expect;
        areaFilmBoundary_.clear();
        for (std::size_t pi = 0; pi < ctx_->patches().size(); ++pi) {
            const Patch& pp = polyMesh_->patches[pi];
            bool any = false;
            for (const label f : faceLabels) any = any || (f >= pp.start && f < pp.start + pp.size);
            if (!any) {
                if (dynamic_cast<fv::VelocityFilmShellPatchField*>(&U_->patchField(static_cast<label>(pi)))) {
                    // A decomposed film patch can have no faces on this
                    // processor: it is the film's, with nothing to number.
                    if (pp.size == 0)
                        names.push_back(pp.name);
                    else
                        io::refuse("surfaceFilmModel",
                                   "thermoSurfaceFilm with films of several regions is not supported yet");
                }
                continue;
            }
            names.push_back(pp.name);
            const Patch& fp = ctx_->patches()[pi];
            for (label f = 0; f < pp.size; ++f) {
                expect.push_back(pp.start + f);
                areaFilmBoundary_.push_back(fp.start + f - ctx_->nInternalFaces());
            }
        }
        if (expect != faceLabels)
            io::refuse("surfaceFilmModel",
                       "thermoSurfaceFilm on a film that does not cover its patches face for "
                       "face, in patch order");
        cloud_->attachFilm(names);
        filmAttached_ = true;
    }
    const std::vector<Vec3> Ub = U_->boundary().toHost();
    const std::size_t n = faceLabels.size();
    std::vector<scalar> delta(n);
    std::vector<Vec3> Uw(n);
    std::vector<lagrangian::KinematicCloud::FilmEject> fe(n);
    const std::vector<double>& h = film.h();
    const std::vector<fa::P3>& Uf = film.Uf();
    const std::vector<double>& rho = film.rho();
    const std::vector<double>& mass = film.cloudMassTrans();
    const std::vector<double>& d = film.cloudDiameterTrans();
    const std::vector<double> Tf = film.Tf(), Cp = film.Cp();
    for (std::size_t i = 0; i < n; ++i) {
        delta[i] = static_cast<scalar>(h[i]);
        Uw[i] = Ub[static_cast<std::size_t>(areaFilmBoundary_[i])];
        fe[i].mass = mass[i];
        fe[i].d = d[i];
        fe[i].rho = rho[i];
        fe[i].T = Tf[i];
        fe[i].Cp = Cp[i];
        fe[i].U = Vec3{static_cast<scalar>(Uf[i][0]), static_cast<scalar>(Uf[i][1]), static_cast<scalar>(Uf[i][2])};
    }
    cloud_->setFilmState(delta, Uw);
    cloud_->setFilmEjection(std::move(fe));
    for (std::size_t i = 0; i < n; ++i)
        if (d[i] > 0) film.addSources(i, -mass[i], fa::P3{0, 0, 0}, 0);
}

// ThermoSurfaceFilm::absorbInteraction on an areaFilm: mass, tangential
// momentum and impingement pressure (the energy source is not used by
// kinematicThinFilm).
void ReactingParcelSolver::areaFilmAfterEvolve() {
    auto& shell = dynamic_cast<fv::VelocityFilmShellPatchField&>(U_->patchField(areaFilmPatch_));
    fa::KinematicThinFilm& film = shell.film();
    for (const lagrangian::KinematicCloud::FilmHit& h : cloud_->takeFilmHits())
        film.addSources(static_cast<std::size_t>(h.patchFace), h.mass,
                        fa::P3{double(h.momentum.x), double(h.momentum.y), double(h.momentum.z)}, h.pressure);
}

void ReactingParcelSolver::updateDispersedRadiation() {
    // cloudAbsorptionEmission: aDisp = sum ap, EDisp = 4 sum Ep, with
    // ap = radAreaP eps/V/dt and Ep = radAreaPT4 eps sigma/V/dt.
    const label nc = ctx_->nCells();
    if (aDisp_.size() != nc) {
        aDisp_ = Array<scalar>(nc);
        EDisp_ = Array<scalar>(nc);
    }
    scalar* a = aDisp_.data();
    scalar* E = EDisp_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            a[c] = 0;
            E[c] = 0;
        });
    const FvMeshView m = ctx_->mesh().view();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar sigma = static_cast<scalar>(stefanBoltzmann());
    for (const std::string& n : radiation_->cloudNames()) {
        const lagrangian::KinematicCloud& cl = n == cloud_->name() ? *cloud_ : *limestone_;
        const scalar eps = static_cast<scalar>(cl.reactingSettings().epsilon0);
        if (cl.radAreaP().size() != nc) continue;  // not evolved yet: zero
        const scalar* ra = cl.radAreaP().data();
        const scalar* rat = cl.radAreaPT4().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] += ra[c] * eps / m.V[c] / dt;
                E[c] += rat[c] * eps * sigma / m.V[c] / dt;
            });
    }
    parallel_for(nc, VELA_LAMBDA(label c) { E[c] = scalar(0) + scalar(4) * E[c]; });
    radiation_->setDispersed(&aDisp_, &EDisp_);
}

void ReactingParcelSolver::updateCoalFields() {
    // rhoEffLagrangian = coalParcels.rhoEff() + limestoneParcels.rhoEff();
    // pDyn = 0.5*rho*magSqr(U).
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->mesh().view();
    Array<scalar> V(nc);
    {
        scalar* v = V.data();
        parallel_for(nc, VELA_LAMBDA(label c) { v[c] = m.V[c]; });
    }
    cloud_->rhoEff(V, rhoEffTmp_);
    scalar* r = rhoEffL_->internal().data();
    {
        const scalar* a = rhoEffTmp_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = a[c]; });
    }
    limestone_->rhoEff(V, rhoEffTmp_);
    {
        const scalar* a = rhoEffTmp_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] += a[c]; });
    }
    const label nb = ctx_->view().nActiveBoundaryFaces;
    const scalar* rc = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const Vec3* uc = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    scalar* pc = pDyn_->internal().data();
    scalar* pb = pDyn_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = scalar(0.5) * rc[c] * dot(uc[c], uc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = scalar(0.5) * rb[b] * dot(ub[b], ub[b]); });
}

void ReactingParcelSolver::addEnergySource(fv::fvScalarMatrix& E) {
    // == rho*(U & g) + parcels.Sh(he) + Qdot
    // (coalChemistryFoam: rho*(U&g) + Qdot + coalParcels.Sh(he) +
    // limestoneParcels.Sh(he)) (+ surfaceFilm.Sh())
    if (!cloud_->coupled() && !(limestone_ && limestone_->coupled())) {
        if (!foundation_) addBuoyancyEnergySource(E);
        ReactingSolver::addEnergySource(E);
        if (filmSh_.size()) addFilmSources(E, filmSh_);
        return;
    }
    // OpenFOAM sums the right-hand side first (parcels.Sh(he) is a matrix:
    // the fields are moved into its source), then subtracts it.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const FvMeshView m = ctx.mesh().view();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* hs = cloud_->hsTrans().data();
    const scalar* hc = cloud_->hsCoeff().data();
    const scalar* r = rho_->internal().data();
    const Vec3* u = U_->internal().data();
    const Vec3 g = g_;
    const scalar* qd = chemistry_ || singleStep_ ? Qdot_->internal().data() : nullptr;
    const scalar* he = thermo_->he().internal().data();
    const bool c1 = cloud_->coupled();
    const bool semi = c1 && cloud_->semiImplicitH();
    const bool coal = coal_ || simpleCoal_;
    const lagrangian::KinematicCloud* ls = limestone_ && limestone_->coupled() ? limestone_.get() : nullptr;
    const bool semi2 = ls && ls->semiImplicitH();
    const scalar* hs2 = ls ? ls->hsTrans().data() : nullptr;
    const scalar* hc2 = ls ? ls->hsCoeff().data() : nullptr;
    if (!c1) {
        hs = nullptr;
        hc = nullptr;
    }
    const bool grav = !foundation_;
    Array<scalar> cp;
    if (semi || semi2) {
        // thermo.Cp() of the mixture as it is now.
        cp = Array<scalar>(nc);
        const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
        const scalar* pc = pt_->internal().data();
        const scalar* Tc = thermo_->T().internal().data();
        scalar* o = cp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = mv.cell(c).Cp(pc[c], Tc[c]); });
    }
    const scalar* cpc = (semi || semi2) ? (foundation_ && Cp13_.size() == nc ? Cp13_.data() : cp.data()) : nullptr;
    scalar* D = E.ldu().diag().data();
    scalar* S = E.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            // One cloud's Sh(he) matrix: diagonal rd, source rs.
            const auto sh = [&](const scalar* hsT, const scalar* hcT, bool si, scalar& rd, scalar& rs) {
                rd = 0;
                if (!hsT) {
                    rs = 0;
                } else if (si) {
                    // hsTrans/Vdt - fvm::SuSp(hsCoeff/(Cp Vdt), hs) + hsCoeff/(Cp Vdt)*hs
                    const scalar Vdt = V * dt;
                    const scalar sp = hcT[c] / (cpc[c] * Vdt);
                    rd = -(V * (sp > 0 ? sp : scalar(0)));
                    rs = -(-(V * (sp < 0 ? sp : scalar(0))) * he[c]);
                    rs -= V * (hsT[c] / Vdt);
                    rs -= V * (sp * he[c]);
                } else {
                    rs = -hsT[c] / dt;
                }
            };
            scalar rd, rs;
            sh(hs, hc, semi, rd, rs);
            if (coal) {
                // (rho*(U&g) + Qdot) + coal.Sh + limestone.Sh
                rs -= V * (r[c] * dot(u[c], g) + (qd ? qd[c] : scalar(0)));
                scalar rd2, rs2;
                sh(hs2, hc2, semi2, rd2, rs2);
                rd += rd2;
                rs += rs2;
            } else {
                if (grav) rs -= V * (r[c] * dot(u[c], g));
                if (qd) rs -= V * qd[c];
                if (hs2) {
                    // the clouds fvModel's second cloud
                    scalar rd2, rs2;
                    sh(hs2, hc2, semi2, rd2, rs2);
                    rd += rd2;
                    rs += rs2;
                }
            }
            D[c] -= rd;
            S[c] -= rs;
        });
    if (filmSh_.size()) addFilmSources(E, filmSh_);
}

void ReactingParcelSolver::addMomentumSource(fv::fvVectorMatrix& UEqn) {
    // == parcels.SU(U) (sprayFoam, simpleReactingParcelFoam:
    // == rho()*g + parcels.SU(U))
    const bool grav = (spray_ || simple_ || coal_) && !foundation_;
    const bool coupled = cloud_->coupled();
    const lagrangian::KinematicCloud* ls = limestone_ && limestone_->coupled() ? limestone_.get() : nullptr;
    const Vec3* ut2 = ls ? ls->UTrans().data() : nullptr;
    const scalar* uc2 = ls ? ls->UCoeff().data() : nullptr;
    const bool semi2 = ls && ls->semiImplicitU();
    if (!coupled && !grav && !ls) return;
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->mesh().view();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const Vec3* ut = coupled ? cloud_->UTrans().data() : nullptr;
    const scalar* uc = coupled ? cloud_->UCoeff().data() : nullptr;
    const Vec3* U = U_->internal().data();
    const scalar* r = rho_->internal().data();
    const Vec3 g = g_;
    const bool semi = coupled && cloud_->semiImplicitU();
    scalar* D = UEqn.ldu().diag().data();
    Vec3* S = UEqn.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            // rs: the right-hand side matrix's source (OpenFOAM's sign).
            Vec3 rs{};
            if (semi) {
                // UTrans/Vdt - fvm::Sp(UCoeff/Vdt, U) + UCoeff/Vdt*U
                const scalar Vdt = V * dt;
                const scalar sp = uc[c] / Vdt;
                rs = Vec3{} - V * (ut[c] / Vdt);
                rs = rs - V * (sp * U[c]);
                D[c] -= -(V * sp);
            } else if (ut) {
                rs = Vec3{} - ut[c] / dt;
            }
            if (grav) rs = rs - V * (r[c] * g);
            if (ut2) {
                // + limestoneParcels.SU(U)
                if (semi2) {
                    const scalar Vdt = V * dt;
                    const scalar sp = uc2[c] / Vdt;
                    Vec3 r2 = Vec3{} - V * (ut2[c] / Vdt);
                    r2 = r2 - V * (sp * U[c]);
                    D[c] -= -(V * sp);
                    rs = rs + r2;
                } else {
                    rs = rs + (Vec3{} - ut2[c] / dt);
                }
            }
            S[c] = S[c] - rs;
        });
}

void ReactingParcelSolver::addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) {
    // == parcels.SYi(i, Yi) + surfaceFilm.Srho(i)
    if (film_ && filmSrho_.size() && specie == film_->vapourSpecie()) {
        if (cloud_->coupled()) addCloudSpecieSource(eqn, specie);
        addFilmSources(eqn, filmSrho_);
        return;
    }
    addCloudSpecieSource(eqn, specie);
}

void ReactingParcelSolver::addCloudSpecieSource(fv::fvScalarMatrix& eqn, label specie) {
    if (!cloud_->coupled()) return;
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->mesh().view();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* rt = cloud_->rhoTrans().data() + static_cast<std::size_t>(specie) * nc;
    const scalar* Y = thermo_->Y(specie).internal().data();
    const bool semi = cloud_->semiImplicitYi();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            if (semi) {
                // fvm::Sp(neg(sf)*sf/(Yi + SMALL), Yi) + pos0(sf)*sf
                const scalar sf = rt[c] / (dt * V);
                const scalar ng = sf < 0 ? scalar(1) : scalar(0);
                const scalar ps = sf >= 0 ? scalar(1) : scalar(0);
                D[c] -= V * (ng * sf / (Y[c] + scalar(1e-15)));
                S[c] += V * (ps * sf);
            } else {
                S[c] -= -rt[c] / dt;
            }
        });
}

void ReactingParcelSolver::updateFilmSources() {
    // thermoSingleLayer::Srho() and Sh() of the film's last step (cells,
    // per unit volume and time).
    if (!film_->phaseChange()) return;
    // Serial: on the device.
    if (film_->primarySourcesDevice(time_->deltaT(), filmSrho_, filmSh_, filmWallMass_)) {
        setWallMassTransfer(filmWallMass_);
        return;
    }
    {
        // primaryMassTrans on the film's primary patch for the film wall
        // functions (nutkFilmWallFunction, alphatFilmWallFunction).
        const label nIn = ctx_->nInternalFaces();
        const std::vector<scalar> pm = film_->primaryPatchMassTransfer();
        std::vector<scalar> mb(static_cast<std::size_t>(ctx_->nBoundaryFaces()), scalar(0));
        std::size_t j = 0;
        for (const label pi : film_->primaryPatches()) {
            const Patch& pp = ctx_->patches()[static_cast<std::size_t>(pi)];
            for (label k = 0; k < pp.size; ++k, ++j) mb[static_cast<std::size_t>(pp.start + k - nIn)] = pm[j];
        }
        Array<scalar> a;
        a.assign(mb);
        setWallMassTransfer(a);
    }
    const label nc = ctx_->nCells();
    std::vector<double> sr(static_cast<std::size_t>(nc), 0.0), sh(static_cast<std::size_t>(nc), 0.0);
    film_->addPrimarySources(time_->deltaT(), sr, sh);
    std::vector<scalar> a(sr.begin(), sr.end()), b(sh.begin(), sh.end());
    filmSrho_.assign(a);
    filmSh_.assign(b);
}

void ReactingParcelSolver::addFilmSources(fv::fvScalarMatrix& eqn, const Array<scalar>& src) const {
    // == surfaceFilm.Srho(i) / Sh(): V src moved into the source.
    const FvMeshView m = ctx_->mesh().view();
    const scalar* s = src.data();
    scalar* S = eqn.source().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * s[c]; });
}

void ReactingParcelSolver::updateMassSources() {
    // Sum of the specie sources of the last evolve, plus the film's
    // (explicit: surfaceFilm.Srho()).
    const bool film = filmSrho_.size() > 0;
    const label nc = ctx_->nCells();
    const FvMeshView m = ctx_->mesh().view();
    if (film && filmSrcV_.size() != nc) {
        filmSrcV_ = Array<scalar>(nc);
        SrhoAll_ = Array<scalar>(nc);
    }
    if (!cloud_->coupled()) {
        continuitySuSp_ = nullptr;
        continuitySource_ = nullptr;
        if (film) {
            const scalar* fs = filmSrho_.data();
            scalar* v = filmSrcV_.data();
            scalar* all = SrhoAll_.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    v[c] = m.V[c] * fs[c];
                    all[c] = fs[c];
                });
            continuitySource_ = filmSrcV_.data();
        }
        return;
    }
    const int ns = static_cast<int>(thermo_->nSpecies());
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (Srho_.size() != nc) {
        Srho_ = Array<scalar>(nc);
        rhoSrc_ = Array<scalar>(nc);
    }
    const scalar* rt = cloud_->rhoTrans().data();
    scalar* sr = Srho_.data();
    scalar* rs = rhoSrc_.data();
    const bool semi = cloud_->semiImplicitRho();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar sum = 0;
            for (int i = 0; i < ns; ++i) sum += rt[static_cast<std::size_t>(i) * nc + c];
            const scalar V = m.V[c];
            sr[c] = sum / (dt * V);
            rs[c] = -(-sum / dt);
        });
    continuitySource_ = semi ? nullptr : rhoSrc_.data();
    continuitySuSp_ = semi ? Srho_.data() : nullptr;
    if (film) {
        const scalar* fs = filmSrho_.data();
        scalar* v = filmSrcV_.data();
        scalar* all = SrhoAll_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                v[c] = m.V[c] * fs[c];
                all[c] = sr[c] + fs[c];
            });
        if (semi) {
            continuitySource_ = filmSrcV_.data();
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { rs[c] += v[c]; });
        }
    }
}

void ReactingParcelSolver::addWriteData(std::vector<io::FieldData>& data) const {
    ReactingSolver::addWriteData(data);
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));  // rho is AUTO_WRITE
    if (rhoEffL_) {
        data.push_back(toFieldData(*rhoEffL_, dimensions(1, -3, 0)));
        data.push_back(toFieldData(*pDyn_, dimensions(1, -1, -2)));
    }
}

void ReactingParcelSolver::step() {
    if (simple_ && foundation_) {
        foundationSimpleStep();
        return;
    }
    if (simple_) {
        simpleStep();
        return;
    }
    if (spray_) {
        sprayStep();
        return;
    }
    if (foundation_) {
        foundationStep();
        return;
    }
    if (coal_) {
        coalStep();
        return;
    }
    clearSolverRecords();
    evolveCloud();
    if (film_) {
        film_->evolve(time_->deltaT(), time_->writeTime());
        updateFilmSources();
        profileMark("surface film");
    }
    const io::Dictionary& d = algorithmDict();
    if (!d.getOrDefault<bool>("solvePrimaryRegion", true)) {
        // v2606 evolves the finite-area models when the primary region is
        // not solved (v2412: only through their boundary conditions).
        if (io::esiVersion() >= 2606)
            for (label p = 0; p < U_->nPatches(); ++p)
                if (auto* shell = dynamic_cast<fv::VelocityFilmShellPatchField*>(&U_->patchField(p)))
                    shell->evolveFilm(U_->internal().data());
        return;
    }
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.parcelPRgh = true;
    o.simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    updateMassSources();
    o.Srho = SrhoAll_.size() ? SrhoAll_.data() : (cloud_->coupled() ? Srho_.data() : nullptr);
    // rhoEqn.H and pEqn.H: fvOptions(rho), fvOptions(psi, p_rgh, rho.name())
    o.rhoOptions = true;
    continuityRhoOptions_ = true;
    if (nOuter <= 1) solveContinuity();  // rhoEqn.H
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const bool final = loop.final;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
            updateK();
        }
        solveSpecies(true, final);
        solveEnergy(final);
        logTMinMax(true);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressurePRgh(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

void ReactingParcelSolver::moveMeshAndCloudGeometry(bool correctPhi) {
    // The walls' U before the move is U.oldTime()'s (stored when CorrectPhi
    // re-evaluates the fixed-value patches); the cloud's wall velocity runs
    // from it to the moved walls' (from the moved walls' in the first step,
    // where U.oldTime() is first made by the cloud).
    const bool first = !pointConstraintsMade_;
    if (!first) setCloudWallVelocity(*U_, *cloud_, false);
    const std::vector<Vec3> oldPoints = polyMesh_->points;
    if (engine_)
        moveEngineMesh();
    else
        moveMesh(correctPhi, false);
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_->movePoints(oldPoints);
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_, false);
    if (pointInterp_) {
        // volPointInterpolation's weights follow the mesh; its patch-edge
        // constraints stay those of the first interpolation (after the
        // first move).
        auto pi = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (!first) pi->keepEdgeConstraintsOf(*pointInterp_);
        pointInterp_ = std::move(pi);
    }
    pointConstraintsMade_ = true;
    setCloudWallVelocity(*U_, *cloud_, false);
    cloud_->setMeshDeltaT(time_->deltaT());
}

void ReactingParcelSolver::sprayStep() {
    // sprayFoam.C: parcels.evolve(), rhoEqn, the PIMPLE loop, rho =
    // thermo.rho(). sprayDyMFoam: divrhoU and the mesh motion first.
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    if (engine_) {
        // engineFoam: mesh.move() (no CorrectPhi), parcels.evolve().
        storeOldTimesRho();
        for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
        moveMeshAndCloudGeometry(false);
        evolveCloud();
    } else if (meshMoving()) {
        const bool correctPhi = d.getOrDefault<bool>("correctPhi", true);
        if (correctPhi) storeDivRhoU();
        d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
        storeOldTimesRho();
        for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
        // CorrectPhi's fvm::ddt(psi, pcorr) makes psi's old level at the
        // start of the step (sprayFoam makes it later, in the first pEqn).
        if (correctPhi) psi0_.ensure0(thermo_->psi().internal(), thermo_->psi().boundary());
        moveMeshAndCloudGeometry(correctPhi);
        profileMark("mesh motion");
        evolveCloud();
    } else {
        evolveCloud();
        storeOldTimesRho();
        for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    }
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.sprayP = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    updateMassSources();
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    solveContinuity();  // rhoEqn.H
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const bool final = loop.final;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies(true, final);
        solveEnergy(final);
        logTMinMax(false);
        heConvectionWeights_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

void ReactingParcelSolver::coalStep() {
    // coalChemistryFoam.C: rhoEffLagrangian, pDyn, coalParcels.evolve(),
    // limestoneParcels.evolve(), rhoEqn, the PIMPLE loop, rho = thermo.rho().
    clearSolverRecords();
    updateCoalFields();
    evolveCloud();
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.coalP = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    updateMassSources();
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    solveContinuity();  // rhoEqn.H
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const bool final = loop.final;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies(true, final);
        solveEnergy(final);
        logTMinMax(true);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

void ReactingParcelSolver::storeCp13() {
    if (!cloud_->coupled() || !cloud_->semiImplicitH()) return;
    const label nc = ctx_->nCells();
    if (Cp13_.size() != nc) Cp13_ = Array<scalar>(nc);
    const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
    const scalar* pc = pt_->internal().data();
    const scalar* Tc = thermo_->T().internal().data();
    scalar* o = Cp13_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = mv.cell(c).Cp(pc[c], Tc[c]); });
}

void ReactingParcelSolver::foundationStep() {
    // multicomponentFluid with the clouds fvModel: fvModels.correct()
    // evolves the clouds before the PIMPLE loop; then isothermalFluid's
    // correctDensity, momentum, species, energy and p corrector, each with
    // the clouds' sources.
    clearSolverRecords();
    evolveCloud();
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
    updateMassSources();
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    // OpenFOAM 13 ReactingCloud::Srho(psi) with rho semiImplicit.
    o.SrhoSemi13 = cloud_->coupled() && cloud_->semiImplicitRho();
    continuitySemi13_ = o.SrhoSemi13;
    if (fvOptions_->hasMassSources()) {
        // massSource fvModels: rhoEqn and pEqn take their mass rates too.
        const label nc = ctx_->nCells();
        if (massSrc_.size() != nc) {
            massSrc_ = Array<scalar>(nc);
            massAll_ = Array<scalar>(nc);
        }
        {
            scalar* z = massSrc_.data();
            parallel_for(nc, VELA_LAMBDA(label c) { z[c] = 0; });
        }
        if (fvOptions_->addMassSource(massSrc_.data())) {
            o.Smass = massSrc_.data();
            if (continuitySource_) {
                const scalar* a = continuitySource_;
                const scalar* b = massSrc_.data();
                scalar* r = massAll_.data();
                parallel_for(nc, VELA_LAMBDA(label c) { r[c] = a[c] + b[c]; });
                continuitySource_ = massAll_.data();
            } else {
                continuitySource_ = massSrc_.data();
            }
        }
    }
    // OpenFOAM 13 stores the previous iterate at the top of the PIMPLE loop,
    // before prePredictor solves rhoEqn in the first iteration.
    storePrevIterRho();
    if (!foundationSimpleRho()) solveContinuity();
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const label outer = loop.outer;
        const bool final = loop.final;
        if (outer > 1) storePrevIterRho();
        if (alphatAtPredict_ && alphat_ && (outer == 1 || !d.getOrDefault<bool>("transportPredictionFirst", true)))
            updateAlphat();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        storeCp13();
        solveSpecies(true, final);
        solveEnergy(final);
        heConvectionWeights_ = nullptr;
        heConvectionScheme_ = nullptr;
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

void ReactingParcelSolver::logTMinMax(bool equals) const {
    // min(T), max(T): OpenFOAM's include the boundary values.
    const fv::FvView v = ctx_->view();
    const label nc = v.m.nCells, nb = v.nActiveBoundaryFaces;
    const scalar* tc = thermo_->T().internal().data();
    const scalar* tb = thermo_->T().boundary().data();
    const scalar* act = v.boundaryActive;
    const scalar big = scalar(1e300);
    const scalar mx = parallel::max(parallel_max<scalar>(
        nc + nb, VELA_LAMBDA(label i) { return i < nc ? tc[i] : (act[i - nc] != 0 ? tb[i - nc] : -big); }, -big));
    const scalar mn = -parallel::max(parallel_max<scalar>(
        nc + nb, VELA_LAMBDA(label i) { return i < nc ? -tc[i] : (act[i - nc] != 0 ? -tb[i - nc] : -big); }, -big));
    log_ << (equals ? "T gas min/max   = " : "T gas min/max   ") << num(mn) << ", " << num(mx) << "\n";
}

void ReactingParcelSolver::foundationSimpleStep() {
    // OpenFOAM 13 multicomponentFluid with steadyState ddt: fvModels.correct()
    // evolves the (steady) clouds, then one PIMPLE iteration without
    // correctDensity: momentum, species, energy, the steady pressure
    // corrector and the turbulence.
    clearSolverRecords();
    evolveCloud();
    const io::Dictionary& d = algorithmDict();
    updateMassSources();
    storePrevIterRho();
    if (alphatAtPredict_ && alphat_) updateAlphat();
    auto UEqn = assembleMomentumRho(true);
    if (d.getOrDefault<bool>("momentumPredictor", true)) {
        solveMomentum(*UEqn, true);
        updateK();
    }
    storeCp13();
    solveSpecies(true, true);
    solveEnergy(true);
    heConvectionWeights_ = nullptr;
    heConvectionScheme_ = nullptr;
    PressureCorrectorOptions o;
    o.foundationSteady = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    o.SrhoSemi13 = cloud_->coupled() && cloud_->semiImplicitRho();
    correctPressureRho(*UEqn, o);
    profileMark("pressure correction");
    correctTurbulence(true);
    profileMark("turbulence");
}

void ReactingParcelSolver::simpleStep() {
    // simpleReactingParcelFoam.C: parcels.evolve(), UEqn, YEqn, EEqn, pEqn,
    // turbulence->correct().
    clearSolverRecords();
    evolveCloud();
    const io::Dictionary& d = algorithmDict();
    updateMassSources();
    auto UEqn = assembleMomentumRho(false);
    solveMomentum(*UEqn, false);
    solveSpecies();
    solveEnergy(false);
    logTMinMax(true);
    heConvectionWeights_ = nullptr;
    PressureCorrectorOptions o;
    o.simpleParcel = true;
    o.simpleCoal = simpleCoal_;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    correctPressureRho(*UEqn, o);
    profileMark("pressure correction");
    correctTurbulence(false);
    profileMark("turbulence");
}

int ReactingParcelSolver::run() {
    if (simple_) {
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
        const auto write = [this] {
            writeFieldsRho();
            cloud_->write(case_.dataDir() + "/" + io::timeName(time_->value(), case_.control()),
                          case_.control().writePrecision);
        };
        while (time_->running()) {
            storePrevIterRho();
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            profileMark("other (logging, time control)");
            mem::orderFreeBlocks();
            step();
            ++nIterations_;
            if (time_->writeTime()) write();
            logExecutionTime();
            executeFunctionObjects();
            if (stopAfterFunctionObjects(false, write)) break;
            if (nIterations_ == 1) reportNotices(true);
        }
        endFunctionObjects();
        reportNotices(true);
        logTimingSummary();
        io::notices().printSummary(log_);
        log_ << "End\n\n" << std::flush;
        return 0;
    }
    scalar mean = 0, co = 0;
    if (!lts_) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(true, co);
    }
    if (engine_) openEngineSummary(false);  // startSummary.H
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    const auto write = [this] {
        writeFieldsRho();
        // The time directory: in crank-angle degrees with an engine time.
        const std::string dir = case_.dataDir() + "/" + time_->timeName();
        cloud_->write(dir, case_.control().writePrecision);
        if (limestone_) limestone_->write(dir, case_.control().writePrecision);
        if (film_) film_->write(time_->value(), time_->timeIndex(), time_->deltaT());
    };
    while (time_->running()) {
        if (lts_) {
            // reactingParcelFoam's setRDeltaT.H (the cloud's enthalpy source
            // of its last evolve); coalChemistryFoam's adds the limestone
            // cloud's.
            const label nc = ctx_->nCells();
            const Array<scalar>& hs = cloud_->hsTrans();
            const Array<scalar>* hs2 = limestone_ ? &limestone_->hsTrans() : nullptr;
            if (hs2 && hs2->size() == nc) {
                if (hsSum_.size() != nc) hsSum_ = Array<scalar>(nc);
                scalar* o = hsSum_.data();
                const scalar* a = hs.size() == nc ? hs.data() : nullptr;
                const scalar* b = hs2->data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (a ? a[c] : scalar(0)) + b[c]; });
                setRDeltaTReacting(true, hsSum_.data());
            } else if (foundation_) {
                // OpenFOAM 13 multicomponentFluid::setRDeltaT: the heat
                // release time scale only with alphaTemp < 1, from the
                // reaction's Qdot alone (no cloud source).
                setRDeltaTReacting(false, nullptr);
            } else {
                setRDeltaTReacting(true, hs.size() == nc ? hs.data() : nullptr);
            }
        } else {
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            // setMultiRegionDeltaT.H: min(maxCo/(CoNum + SMALL), maxCo/(filmCo + SMALL)).
            if (film_) co = std::max(co, static_cast<scalar>(film_->courantNumber(time_->deltaT())));
            adjustDeltaT(false, co);
        }
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        if (engine_)
            log_ << "Engine time = " << num(engineTheta()) << (time_->userTimeScale() != 1 ? " CAD" : " s") << "\n";
        else
            log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (engine_) writeEngineSummary(nullptr);  // logSummary.H
        if (time_->writeTime()) write();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, write)) break;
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

namespace vela::solvers {

// v1912 function objects with `region <film region>` (rivuletPanel's
// fieldExtents of the film alpha) read the film's mesh and fields.
functionObjects::Host* ReactingParcelSolver::regionFunctionObjectHost(functionObjects::Host& primary,
                                                                      const std::string& region) {
    if (!film_ || region != film_->regionName()) return nullptr;
    if (!filmHost_) {
        functionObjects::RegionHost::Region r;
        r.name = region;
        r.mesh = &film_->regionPolyMesh();
        r.context = &film_->regionContext();
        r.schemes = &film_->regionSchemes();
        const SurfaceFilm* film = film_.get();
        r.scalar = [film](const std::string& n) { return film->findScalarField(n); };
        r.vector = [film](const std::string& n) { return film->findVectorField(n); };
        filmHost_ = std::make_unique<functionObjects::RegionHost>(primary, std::move(r));
    }
    return filmHost_.get();
}

std::string ReactingParcelSolver::filmRegionName() const { return film_ ? film_->regionName() : std::string(); }

}  // namespace vela::solvers
