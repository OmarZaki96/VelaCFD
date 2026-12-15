// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// reactingParcelFoam (vela/solvers/reacting_parcel.hpp).
#include "vela/solvers/reacting_parcel.hpp"

#include <algorithm>
#include <filesystem>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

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

lagrangian::CloudKind foundationCloudKind(const io::Case& c, const std::string& name) {
    const std::string type = foundationCloudType(c, name);
    if (type == "reactingCloud" || type == "sprayCloud") return lagrangian::CloudKind::reacting;
    if (type == "reactingMultiphaseCloud") return lagrangian::CloudKind::reactingMultiphase;
    io::refuse("cloudType", "constant/" + name + "Properties: cloud type " + type +
                                " is not supported yet (reactingCloud, reactingMultiphaseCloud, sprayCloud)");
}

}  // namespace

ReactingParcelSolver::ReactingParcelSolver(const std::string& caseDir, std::ostream& log, bool spray)
    : ReactingSolver(caseDir, log, !spray, false, !spray && !foundationClouds(caseDir, spray)),
      spray_(spray),
      foundation_(foundationClouds(caseDir, spray)) {
    const fv::FvContext& ctx = *ctx_;
    const std::string app = spray ? "sprayFoam" : "reactingParcelFoam";
    if (parallel::active())
        io::refuse("parallel", "Lagrangian clouds in decomposed (-parallel) runs are not supported yet");
    if (thermo_->he().name() != "h" && thermo_->he().name() != "e")
        throw std::runtime_error(app + ": the energy must be h or e");
    const io::Dictionary& d = algorithmDict();
    if (!spray && d.getOrDefault<bool>("SIMPLErho", false))
        io::refuse("PIMPLE", app + ": SIMPLErho is not supported yet");
    if (spray && !d.getOrDefault<bool>("solveFlow", true))
        io::refuse("PIMPLE", app + ": solveFlow false is not supported yet");
    readGravity();
    if (foundation_ && cloudName() == "reactingCloud1") cloudName() = "cloud";
    foundationStress_ = foundation_;
    flowMassSources_ = false;  // foundationStep sets the mass sources itself
    if (!spray && !foundation_) {
        makeGh();
        // Force p_rgh to be consistent with p.
        pRghFromP();
        // createDpdt.H: the old level of p.
        pt0_.ensure0(pt_->internal(), pt_->boundary());
    }
    // createRadiationModel.H.
    if (!fvOptions_->radiationOption().empty())
        io::refuse("fvOptions", "the radiation option with a solver that has its own radiation model "
                                "(radiationProperties already applies)");
    radiation_ = Radiation::New(ctx, case_, schemes_, startTimeName_, *thermo_, log_);
    if (radiation_)
        radiation_->setSolveLogger([this](const std::vector<linalg::SolverPerformance>& p) { logSolve(p); });

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    log_ << (spray ? "\nConstructing spray cloud\n" : "\nConstructing reacting cloud\n");
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(
        spray ? std::string("sprayCloud") : cloudName(), case_, *trackMesh_, g_, log_, "", false,
        spray         ? lagrangian::CloudKind::reacting
        : foundation_ ? foundationCloudKind(case_, cloudName())
                      : lagrangian::CloudKind::reactingMultiphase,
        spray || (foundation_ && foundationCloudType(case_, cloudName()) == "sprayCloud"));
    cloud_->readRestart(case_.dir() + "/" + startTimeName_);
    // SLGThermo: the cloud reads the liquids and solids of the carrier's
    // thermophysicalProperties (its own copy of the file).
    for (const char* k : {"liquids", "solids"})
        if (const io::Entry* e = thermo_->settings().dict.findEntry(k)) {
            e->markUsed();
            if (e->isDict())
                for (const std::string& key : e->dict().keys())
                    if (const io::Entry* c = e->dict().findEntry(key)) c->markUsed();
        }
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &thermo_->mu().internal(), &U_->boundary());
    Cpc_ = Array<scalar>(ctx.nCells());
    kappac_ = Array<scalar>(ctx.nCells());
    {
        std::vector<const Array<scalar>*> Y;
        for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
        cloud_->setThermoCarrier(&thermo_->T().internal(), &Cpc_, &kappac_, &pt_->internal(),
                                 thermo_->settings().species, thermo_->settings().speciesProps, Y);
    }
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_);
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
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
    if (!spray && !foundation_) {
        // createSurfaceFilmModel.H (after the clouds).
        SurfaceFilm::Primary primary;
        primary.U = U_.get();
        primary.p = pt_;
        primary.rho = rho_.get();
        primary.T = &thermo_->T();
        primary.thermo = thermo_.get();
        film_ = SurfaceFilm::New(case_, ctx, g_, primary, startTimeName_, log_);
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
    if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
    if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    if (cloud_->needsPointValues("mu"))
        pointInterp_->interpolate(thermo_->mu().internal(), thermo_->mu().boundary(), muP_);
    cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr, muP_.size() ? &muP_ : nullptr);
}

void ReactingParcelSolver::evolveCloud() {
    updateCloudCarrier();
    log_ << "Evolving " << cloud_->name() << "\n";
    cloud_->evolve(time_->value(), time_->deltaT());
    profileMark("cloud");
}

void ReactingParcelSolver::addEnergySource(fv::fvScalarMatrix& E) {
    // == rho*(U & g) + parcels.Sh(he) + Qdot
    // (+ surfaceFilm.Sh())
    if (!cloud_->coupled()) {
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
    const scalar* qd = chemistry_ ? Qdot_->internal().data() : nullptr;
    const scalar* he = thermo_->he().internal().data();
    const bool semi = cloud_->semiImplicitH();
    const bool grav = !foundation_;
    Array<scalar> cp;
    if (semi) {
        // thermo.Cp() of the mixture as it is now.
        cp = Array<scalar>(nc);
        const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
        const scalar* pc = pt_->internal().data();
        const scalar* Tc = thermo_->T().internal().data();
        scalar* o = cp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = mv.cell(c).Cp(pc[c], Tc[c]); });
    }
    const scalar* cpc = semi ? (foundation_ && Cp13_.size() == nc ? Cp13_.data() : cp.data()) : nullptr;
    scalar* D = E.ldu().diag().data();
    scalar* S = E.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            scalar rd = 0, rs;
            if (cpc) {
                // hsTrans/Vdt - fvm::SuSp(hsCoeff/(Cp Vdt), hs) + hsCoeff/(Cp Vdt)*hs
                const scalar Vdt = V * dt;
                const scalar sp = hc[c] / (cpc[c] * Vdt);
                rd = -(V * (sp > 0 ? sp : scalar(0)));
                rs = -(-(V * (sp < 0 ? sp : scalar(0))) * he[c]);
                rs -= V * (hs[c] / Vdt);
                rs -= V * (sp * he[c]);
            } else {
                rs = -hs[c] / dt;
            }
            if (grav) rs -= V * (r[c] * dot(u[c], g));
            if (qd) rs -= V * qd[c];
            D[c] -= rd;
            S[c] -= rs;
        });
    if (filmSh_.size()) addFilmSources(E, filmSh_);
}

void ReactingParcelSolver::addMomentumSource(fv::fvVectorMatrix& UEqn) {
    // == parcels.SU(U) (sprayFoam: == rho()*g + parcels.SU(U))
    const bool grav = spray_;
    const bool coupled = cloud_->coupled();
    if (!coupled && !grav) return;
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
    {
        // primaryMassTrans on the film's primary patch for the film wall
        // functions (nutkFilmWallFunction, alphatFilmWallFunction).
        const label nIn = ctx_->nInternalFaces();
        const Patch& pp = ctx_->patches()[static_cast<std::size_t>(film_->primaryPatch())];
        const std::vector<scalar> pm = film_->primaryPatchMassTransfer();
        std::vector<scalar> mb(static_cast<std::size_t>(ctx_->nBoundaryFaces()), scalar(0));
        for (label j = 0; j < pp.size; ++j)
            mb[static_cast<std::size_t>(pp.start + j - nIn)] = pm[static_cast<std::size_t>(j)];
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
}

void ReactingParcelSolver::step() {
    if (spray_) {
        sprayStep();
        return;
    }
    if (foundation_) {
        foundationStep();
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
    if (!d.getOrDefault<bool>("solvePrimaryRegion", true)) return;
    storeOldTimesRho();
    for (label i = 0; i < thermo_->nSpecies(); ++i) thermo_->Y(i).storeOldTime();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.parcelPRgh = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    updateMassSources();
    o.Srho = SrhoAll_.size() ? SrhoAll_.data() : (cloud_->coupled() ? Srho_.data() : nullptr);
    if (nOuter <= 1) solveContinuity();  // rhoEqn.H
    for (label outer = 1; outer <= nOuter; ++outer) {
        if (nOuter > 1) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentumPRgh(*UEqn, final);
            updateK();
        }
        solveSpecies();
        solveEnergy(final);
        {
            const std::vector<scalar> T = thermo_->T().internal().toHost();
            scalar mn = 1e30f, mx = -1e30f;
            for (scalar t : T) mn = std::min(mn, t), mx = std::max(mx, t);
            log_ << "T gas min/max   = " << num(parallel::min(mn)) << ", " << num(parallel::max(mx)) << "\n";
        }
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

void ReactingParcelSolver::sprayStep() {
    // sprayFoam.C: parcels.evolve(), rhoEqn, the PIMPLE loop, rho =
    // thermo.rho().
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
    o.sprayP = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    updateMassSources();
    o.Srho = cloud_->coupled() ? Srho_.data() : nullptr;
    solveContinuity();  // rhoEqn.H
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveSpecies();
        solveEnergy(final);
        {
            const std::vector<scalar> T = thermo_->T().internal().toHost();
            scalar mn = 1e30f, mx = -1e30f;
            for (scalar t : T) mn = std::min(mn, t), mx = std::max(mx, t);
            log_ << "T gas min/max   " << num(parallel::min(mn)) << ", " << num(parallel::max(mx)) << "\n";
        }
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
    solveContinuity();
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        storeCp13();
        solveSpecies();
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

int ReactingParcelSolver::run() {
    scalar mean = 0, co = 0;
    courantNumberRho(mean, co);
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
    adjustDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    const auto write = [this] {
        writeFieldsRho();
        cloud_->write(case_.dir() + "/" + io::timeName(time_->value(), case_.control()),
                      case_.control().writePrecision);
        if (film_) film_->write(time_->value(), time_->timeIndex(), time_->deltaT());
    };
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        // setMultiRegionDeltaT.H: min(maxCo/(CoNum + SMALL), maxCo/(filmCo + SMALL)).
        if (film_) co = std::max(co, static_cast<scalar>(film_->courantNumber(time_->deltaT())));
        adjustDeltaT(false, co);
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

}  // namespace vela::solvers
