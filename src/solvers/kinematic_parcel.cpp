// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// kinematicParcelFoam (OpenFOAM v2412): pimpleFoam carrying a kinematic
// cloud. Each time step: parcels.evolve() on the carrier of the previous
// step, then the PIMPLE loop with
//   ddt(U) + div(phi, U) + turbulence->divDevReff(U) == parcels.SU(U, true)
// (v2412's `incompressible` flag only changes the source's dimensions: the
// momentum the parcels transfer, kg m/s, enters per V dt as it is).
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fa/kinematic_thin_film.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/velocity_film_shell_patch_field.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

namespace {

// lhs == parcels.SU(U): semi-implicit UTrans/Vdt - Sp(UCoeff/Vdt, U) +
// UCoeff/Vdt*U, or explicit (source -UTrans/dt), as ReactingParcelSolver.
// k scales the whole source: 1/rhoInf in OpenFOAM v2606
// (invRhoInf*parcels.SU(U)), 1 in v2412 and older (parcels.SU(U, true),
// which changes only the dimensions).
void cloudMomentumKernel(const FvMeshView m, label nc, scalar dt, const Vec3* ut, const scalar* uc, const Vec3* U,
                         bool semi, scalar k, scalar* D, Vec3* S) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            Vec3 rs{};
            if (semi) {
                const scalar Vdt = V * dt;
                const scalar sp = uc[c] / Vdt;
                rs = Vec3{} - V * (ut[c] / Vdt);
                rs = rs - V * (sp * U[c]);
                D[c] -= -(V * sp) * k;
            } else {
                rs = Vec3{} - ut[c] / dt;
            }
            S[c] = S[c] - rs * k;
        });
}

}  // namespace

std::string& KinematicParcelSolver::cloudName() {
    static thread_local std::string name = "kinematicCloud";
    return name;
}

KinematicParcelSolver::KinematicParcelSolver(const std::string& caseDir, std::ostream& log)
    : PimpleSolver(caseDir, log, [] {
          Setup s;
          s.movingMesh = true;  // refused below: the cloud does not track moving meshes yet
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    if (meshDynamic())
        io::refuse("dynamicMesh",
                   "kinematicParcelFoam on a moving mesh (constant/dynamicMeshDict) is not supported yet");
    if (io::fileExists(case_.constantDir() + "/surfaceFilmProperties"))
        io::refuse("surfaceFilm",
                   "kinematicParcelFoam with a surface film (constant/surfaceFilmProperties) is not "
                   "supported yet");
    readGravity();
    const std::string file = case_.constantDir() + "/transportProperties";
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    const std::string model = tp.getOrDefault<std::string>("transportModel", "Newtonian");
    if (model != "Newtonian")
        io::refuse("transportModel",
                   file + ": kinematicParcelFoam with transportModel " + model + " is not supported yet (Newtonian)");
    const scalar nu = fv::options_detail::readDimensionedScalar(tp, "nu");
    const scalar rhoInf = fv::options_detail::readDimensionedScalar(tp, "rhoInf");
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", rhoInf, "calculated");
    if (io::esiVersion() >= 2606) sourceScale_ = scalar(1) / rhoInf;
    // muc = rhoInf*nu (the laminar viscosity, fixed at construction).
    mu_ = std::make_unique<fv::volScalarField>(ctx, "muc", rhoInf * nu, "calculated");

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_, nullptr, &case_.meshExtras());
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_, false);
    log_ << "Constructing kinematicCloud " << cloudName() << "\n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_);
    cloud_->readRestart(case_.dataDir() + "/" + startTimeName_);
    // v2412's basicKinematicCloud has no collision model.
    if (!cloud_->collisionUName().empty())
        io::refuse("collisionModel", "constant/" + cloudName() +
                                         "Properties: kinematicParcelFoam's cloud (basicKinematicCloud) has no "
                                         "collision model");
    cloud_->setV2412BasicCloud();
    if (!cloud_->alphacName().empty())
        io::refuse("particleForces", "constant/" + cloudName() +
                                         "Properties: a drag model that reads the carrier "
                                         "volume fraction (" +
                                         cloud_->alphacName() + ") in kinematicParcelFoam");
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &mu_->internal(), &U_->boundary());
    if (cloud_->surfaceFilmModel()) {
        // KinematicSurfaceFilm::initFilmModels: the finite-area films.
        for (label p = 0; p < static_cast<label>(ctx.patches().size()); ++p) {
            if (!dynamic_cast<fv::VelocityFilmShellPatchField*>(&U_->patchField(p))) continue;
            if (filmPatch_ >= 0)
                io::refuse("surfaceFilmModel", "kinematicSurfaceFilm with more than one velocityFilmShell film");
            filmPatch_ = p;
        }
        if (filmPatch_ < 0)
            io::refuse("surfaceFilmModel",
                       "constant/" + cloudName() + "Properties: kinematicSurfaceFilm without a velocityFilmShell film");
    }
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(mu_->internal(), mu_->boundary(), muP_);
    }
    // v2412 PIMPLE solvePrimaryRegion false: only the cloud is evolved, the
    // carrier keeps its initial fields (pimpleControl still reads its
    // controls).
    {
        const io::Dictionary& d = dict();
        solvePrimary_ = d.getOrDefault<bool>("solvePrimaryRegion", true);
        if (!solvePrimary_) {
            for (const char* k : {"nOuterCorrectors", "nCorrectors", "nNonOrthogonalCorrectors", "momentumPredictor",
                                  "turbOnFinalIterOnly", "pRefCell", "pRefValue", "pRefPoint"})
                if (const io::Entry* e = d.findEntry(k)) e->markUsed();
            if (const io::Entry* e = case_.fvSolution().findEntry("solvers")) {
                e->markUsed();
                if (e->isDict())
                    for (const io::Entry* sv : e->dict().entries()) {
                        sv->markUsed();
                        if (sv->isDict())
                            for (const io::Entry* x : sv->dict().entries()) x->markUsed();
                    }
            }
        }
    }
    reportNotices(false);
}

KinematicParcelSolver::~KinematicParcelSolver() = default;

const fv::volScalarField* KinematicParcelSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho") return rho_.get();
    if (name == "muc") return mu_.get();
    return nullptr;
}

void KinematicParcelSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

void KinematicParcelSolver::step() {
    // parcels.evolve() on the carrier as the previous step left it.
    if (pointInterp_ && cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr, muP_.size() ? &muP_ : nullptr);
    log_ << "Evolving " << cloud_->name() << "\n";
    if (filmPatch_ >= 0) filmBeforeEvolve();
    setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
    cloud_->evolve(time_->value(), time_->deltaT(), -1, time_->writeTime());
    if (filmPatch_ >= 0) filmAfterEvolve();
    profileMark("cloud");
    if (solvePrimary_) {
        PimpleSolver::step();
    } else if (io::esiVersion() >= 2606) {
        // v2606 evolves the finite-area models when the primary region is
        // not solved (v2412: only through their boundary conditions, so not
        // at all).
        for (label p = 0; p < U_->nPatches(); ++p)
            if (auto* shell = dynamic_cast<fv::VelocityFilmShellPatchField*>(&U_->patchField(p)))
                shell->evolveFilm(U_->internal().data());
        profileMark("finite-area films");
    }
}

// SurfaceFilmModel::inject (cacheFilmFields of an area film): the film's
// thickness, velocity Uf, density and separated mass and diameter as its
// last step left them, and the carrier velocity on the patch for the
// parcels' interactions; the ejected mass leaves the film (addSources).
void KinematicParcelSolver::filmBeforeEvolve() {
    auto& shell = dynamic_cast<fv::VelocityFilmShellPatchField&>(U_->patchField(filmPatch_));
    fa::KinematicThinFilm& film = shell.film();
    const Patch& p = ctx_->patches()[static_cast<std::size_t>(filmPatch_)];
    const std::vector<label>& faces = shell.areaPatchFaces();
    if (!filmAttached_) {
        // The cloud numbers the film faces as the patch's.
        bool same = faces.size() == static_cast<std::size_t>(p.size);
        for (std::size_t i = 0; same && i < faces.size(); ++i) same = faces[i] == static_cast<label>(i);
        if (!same)
            io::refuse("surfaceFilmModel", "kinematicSurfaceFilm on a film that does not cover its patch " + p.name +
                                               " face for face, in patch order");
        cloud_->attachFilm({p.name});
        filmAttached_ = true;
    }
    const std::vector<Vec3> Ub = U_->boundary().toHost();
    const label b0 = p.start - ctx_->nInternalFaces();
    const std::size_t n = faces.size();
    std::vector<scalar> delta(n);
    std::vector<Vec3> Uw(n);
    std::vector<lagrangian::KinematicCloud::FilmEject> fe(n);
    const std::vector<double>& h = film.h();
    const std::vector<fa::P3>& Uf = film.Uf();
    const std::vector<double>& rho = film.rho();
    const std::vector<double>& mass = film.cloudMassTrans();
    const std::vector<double>& d = film.cloudDiameterTrans();
    for (std::size_t i = 0; i < n; ++i) {
        delta[i] = static_cast<scalar>(h[i]);
        Uw[i] = Ub[static_cast<std::size_t>(b0) + i];
        fe[i].mass = mass[i];
        fe[i].d = d[i];
        fe[i].rho = rho[i];
        fe[i].U = Vec3{static_cast<scalar>(Uf[i][0]), static_cast<scalar>(Uf[i][1]), static_cast<scalar>(Uf[i][2])};
    }
    cloud_->setFilmState(delta, Uw);
    cloud_->setFilmEjection(std::move(fe));
    for (std::size_t i = 0; i < n; ++i)
        if (d[i] > 0) film.addSources(i, -mass[i], fa::P3{0, 0, 0}, 0);
}

// KinematicSurfaceFilm::absorbInteraction: the absorbed parcels' mass,
// tangential momentum and impingement pressure, in parcel order.
void KinematicParcelSolver::filmAfterEvolve() {
    auto& shell = dynamic_cast<fv::VelocityFilmShellPatchField&>(U_->patchField(filmPatch_));
    fa::KinematicThinFilm& film = shell.film();
    for (const lagrangian::KinematicCloud::FilmHit& h : cloud_->takeFilmHits())
        film.addSources(static_cast<std::size_t>(h.patchFace), h.mass,
                        fa::P3{double(h.momentum.x), double(h.momentum.y), double(h.momentum.z)}, h.pressure);
}

fv::fvVectorMatrix KinematicParcelSolver::momentumStress(fv::volVectorField& U) {
    fv::fvVectorMatrix M = PimpleSolver::momentumStress(U);
    if (!cloud_->coupled()) return M;
    cloudMomentumKernel(ctx_->mesh().view(), ctx_->nCells(), static_cast<scalar>(time_->deltaT()),
                        cloud_->UTrans().data(), cloud_->UCoeff().data(), U.internal().data(), cloud_->semiImplicitU(),
                        sourceScale_, M.ldu().diag().data(), M.source().data());
    return M;
}

}  // namespace vela::solvers
