// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Moving meshes of the incompressible transient solver (pimpleFoam with a
// dynamicMotionSolverFvMesh), following OpenFOAM v1912's algorithm:
//
//  - each time step, at the first outer corrector, the points move to their
//    positions at the new time; the geometry, the AMI weights and the
//    matrix addressing are rebuilt, and each face's swept volume over the
//    step gives the mesh flux meshPhi = sweptVolume/deltaT;
//  - with correctPhi (the default), phi becomes the flux of the mesh-face
//    velocity Uf through the moved faces, made divergence free by a pcorr
//    Laplacian (CorrectPhi), then relative to the mesh motion;
//  - fvm::ddt uses the old cell volumes for the old values, the pressure
//    equation's flux correction uses Uf's old time level, and after each
//    pressure correction Uf takes its normal part from the new absolute
//    flux (fvc::correctUf) before phi is made relative again;
//  - movingWallVelocity walls move with the mesh;
//  - the turbulence models' near-wall distances follow the mesh.
#include <cmath>
#include <ostream>

#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/interface_tracking.hpp"
#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {

namespace {
constexpr scalar kVSmallMotion = scalar(1e-300);
}

void IncompressibleSolver::createMeshMotion(double t0) {
    motion_ = setup_.engineMesh ? fv::MeshMotion::Engine(case_.dir())
                                : fv::MeshMotion::New(case_.dir(), *polyMesh_, case_.meshExtras());
    if (!motion_) return;
    if (motion_->overset() != setup_.overset) {
        io::refuse("dynamicMesh", motion_->overset()
                                      ? "constant/dynamicMeshDict: dynamicOversetFvMesh needs an overset solver "
                                        "(overPimpleDyMFoam)"
                                      : "overPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    movedMesh_ = std::make_unique<PolyMesh>(*polyMesh_);
    meshPoints0_ = polyMesh_->points;
    if (t0 != 0) {
        // A restart: the points written at the start time (as OpenFOAM
        // reads them), else, for a solid-body motion, its points at t0.
        const std::string f = case_.dataDir() + "/" + startTimeName_ + "/polyMesh/points";
        if (io::fileExists(f)) {
            movedMesh_->points = io::readPoints(f);
            if (movedMesh_->points.size() != polyMesh_->points.size()) {
                throw std::runtime_error(f + ": " + std::to_string(movedMesh_->points.size()) +
                                         " points, the mesh has " + std::to_string(polyMesh_->points.size()));
            }
        } else if (motion_->solidBody()) {
            movedMesh_->points = motion_->points(t0);
        } else if (setup_.engineMesh) {
            // An engine case starting at a non-zero (crank-angle) time from
            // the mesh in constant/polyMesh, as OpenFOAM reads it.
        } else {
            io::refuse("dynamicMesh", "restarting a " + motion_->solver() + " mesh-motion run needs " + f);
        }
    }
    polyMesh_ = movedMesh_.get();
    if (ctx_) ctx_->registry().setPolyMesh(polyMesh_);
}

void IncompressibleSolver::setupMeshMotion() {
    if (!meshDynamic()) return;
    if (motion_) {
        if (turbulence_ && !turbulence_->supportsMeshMotion()) {
            io::refuse("dynamicMesh", "the " + turbulence_->type() + " model on a moving mesh is not supported yet");
        }
        if (motion_->list()) {
            // made at the first move (a body motion needs the solver's gravity)
            log_ << "Mesh motion: " << motion_->description() << "\n\n";
        } else if (motion_->multi()) {
            std::string d = motion_->solver() + " (";
            for (const auto& part : motion_->parts()) {
                partMotions_.push_back(part->solidBody() ? nullptr
                                                         : LaplacianMotion::New(*ctx_, *movedMesh_, meshPoints0_, case_,
                                                                                startTimeName_, *part));
                if (&part != &motion_->parts().front()) d += "; ";
                d += partMotions_.back() ? partMotions_.back()->description() + " on " +
                                               std::to_string(part->zonePoints().size()) + " points"
                                         : part->description();
            }
            log_ << "Mesh motion: " << d << ")\n\n";
        } else {
            if (motion_->bodyMotion()) {
                // made at the first move (it needs the solver's gravity)
            } else if (!motion_->solidBody()) {
                laplacianMotion_ =
                    LaplacianMotion::New(*ctx_, *movedMesh_, meshPoints0_, case_, startTimeName_, *motion_);
            }
            if (motion_->interfaceTracking()) {
                if (!laplacianMotion_ || motion_->solver() != "velocityLaplacian")
                    io::refuse("interfaceTracking",
                               "interfaceTrackingFvMesh: only the velocityLaplacian motion "
                               "solver is supported yet");
                if (turbulenceProps_ && turbulenceProps_->simulationType != "laminar")
                    io::refuse("interfaceTracking", "interfaceTrackingFvMesh: only laminar flow is supported yet");
                if (nuIsField_)
                    io::refuse("interfaceTracking", "interfaceTrackingFvMesh: only a Newtonian fluid is supported yet");
                interfaceTracking_ = std::make_unique<InterfaceTracking>(
                    *motion_, case_, transportProps_->dict, *movedMesh_, ctx_->patches(), ctx_->mesh().polyFaces(),
                    startTimeName_, nu_, log_);
                // As OpenFOAM v1912: the surface velocity condition starts
                // from a zero gradient (its value the cell value), also on a
                // restart, before the old time level is stored.
                {
                    for (label i = 0; i < U_->nPatches(); ++i) {
                        auto* up = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U_->patchField(i));
                        if (!up || up->type() != "freeSurfaceVelocity") continue;
                        up->refGrad().assign(std::vector<Vec3>(static_cast<std::size_t>(up->size()), Vec3{}));
                        up->evaluate(U_->internal().data(), U_->boundary().data());
                    }
                }
            }
            log_ << "Mesh motion: " << (laplacianMotion_ ? laplacianMotion_->description() : motion_->description())
                 << "\n\n";
        }
    }
    meshPhi_ = Array<scalar>(ctx_->nFaces());
    {
        scalar* m = meshPhi_.data();
        parallel_for(ctx_->nFaces(), VELA_LAMBDA(label f) { m[f] = 0; });
    }
    meshPhiHost_.assign(static_cast<std::size_t>(ctx_->nFaces()), scalar(0));
    // A restart: the mesh flux written at the start time.
    if (case_.hasField("meshPhi", startTimeName_)) {
        const fv::surfaceScalarField m = makeSurfaceField(*ctx_, case_.readField("meshPhi", startTimeName_));
        meshPhiHost_ = m.values().toHost();
        meshPhi_.assign(meshPhiHost_);
    }
    // createUfIfPresent.H: Uf from the file, else interpolate(U). (The
    // compressible solvers create rhoUf themselves.)
    Uf_ = Array<Vec3>(ctx_->nFaces());
    if (momentumUf_) {
        // filled by the solver
    } else if (case_.hasField("Uf", startTimeName_)) {
        Uf_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf", startTimeName_)));
    } else {
        const fv::FvView v = ctx_->view();
        const auto Ui = fv::fvc::interpolate(*U_);
        const Vec3* ui = Ui.values().data();
        Vec3* uf = Uf_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? ui[f] : Vec3{}; });
    }
    UfOld_ = Uf_.clone();
    // A Crank-Nicolson restart: Uf_0 (written once Uf keeps two old levels)
    // and the scheme's meshPhiCN_0, read as a DDt0Field (full off-centring
    // at once, advanced at every call from the first step).
    if (!momentumUf_ && case_.hasField("Uf_0", startTimeName_)) {
        UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf_0", startTimeName_)));
        hasUfOldOld_ = true;
    }
    if (case_.hasField("V0", startTimeName_)) {
        std::vector<scalar> c, b;
        readCellFieldValues<scalar>(*ctx_, case_.readField("V0", startTimeName_), c, b);
        mesh_->presetOldVolumes(c);
        mesh_->V00();  // the constructor creates V00 with the read V0 (written again)
    }
    if (crankNicolsonMeshPhi() && case_.hasField("meshPhiCN_0", startTimeName_)) {
        meshPhiCN0_ = makeSurfaceField(*ctx_, case_.readField("meshPhiCN_0", startTimeName_)).values().clone();
        meshPhiCNStart_ = -2;
        meshPhiCNIndex_ = time_->startTimeIndex();
        meshPhiCNCreated_ = true;
    }
    // A restart of a backward run: OpenFOAM writes the previous levels of
    // U and Uf (U_0, Uf_0) and the volumes before the last move (V0), which
    // become the old-old levels of the first step.
    if (ctx_->backwardOnMovingMesh() && schemes_.ddt("ddt(U)").kind == fv::DdtScheme::Kind::backward &&
        case_.hasField("U_0", startTimeName_)) {
        fv::volVectorField U0 = makeVolField<Vec3>(*ctx_, case_.readField("U_0", startTimeName_));
        U0.evaluateBoundaries();
        U_->presetOldTime(U0.internal(), U0.boundary());
        UoldB_ = U0.boundary().clone();
        if (case_.hasField("Uf_0", startTimeName_)) {
            UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf_0", startTimeName_)));
            nOldUf_ = 1;
        }
    }
}

bool IncompressibleSolver::crankNicolsonMeshPhi() const {
    return U_ && meshMoving() && schemes_.ddt("ddt(" + U_->name() + ")").kind == fv::DdtScheme::Kind::CrankNicolson;
}

const Array<scalar>& IncompressibleSolver::meshPhiForU() {
    if (!crankNicolsonMeshPhi()) return meshPhi_;
    mesh_->V00();  // created with the scheme
    // CrankNicolsonDdtScheme::meshPhi: meshPhiCN_0 is created zero at the
    // first call; from the next step on every call advances it,
    //   m0 = coef0*meshPhi.oldTime() - oc*m0,
    // and the flux is coef*meshPhi - oc*m0 (coef, coef0: 1 + oc from the
    // first and second step after the creation, 1 before).
    const scalar oc = schemes_.ddt("ddt(" + U_->name() + ")").psi;
    const long long ti = time_->timeIndex();
    const label nf = ctx_->nFaces();
    if (!meshPhiCNCreated_) {
        meshPhiCN0_ = Array<scalar>(nf);
        scalar* z = meshPhiCN0_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { z[f] = 0; });
        meshPhiCNStart_ = meshPhiCNIndex_ = ti;
        meshPhiCNCreated_ = true;
    }
    if (meshPhiOld_.size() != nf) meshPhiOld_ = meshPhi_.clone();
    if (meshPhiEff_.size() != nf) meshPhiEff_ = Array<scalar>(nf);
    scalar* m0 = meshPhiCN0_.data();
    if (ti != meshPhiCNIndex_) {
        const scalar c0 = ti > meshPhiCNStart_ + 1 ? 1 + oc : scalar(1);
        const scalar* mo = meshPhiOld_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { m0[f] = c0 * mo[f] - oc * m0[f]; });
    }
    const scalar c = ti > meshPhiCNStart_ ? 1 + oc : scalar(1);
    const scalar* m = meshPhi_.data();
    scalar* e = meshPhiEff_.data();
    parallel_for(nf, VELA_LAMBDA(label f) { e[f] = c * m[f] - oc * m0[f]; });
    return meshPhiEff_;
}

void IncompressibleSolver::movingWallsUpdateCoeffs() {
    if (!crankNicolsonMeshPhi() || uUpdated_) return;
    if (setMovingWalls({}, true)) U_->correctFixedValueBoundaries();
    uUpdated_ = true;
}

void IncompressibleSolver::movingWallsEvaluate() {
    if (!crankNicolsonMeshPhi()) return;
    if (!uUpdated_ && setMovingWalls({}, true)) U_->correctFixedValueBoundaries();
    uUpdated_ = false;
}

void IncompressibleSolver::restartMovingWalls() {
    // A restart of a moving mesh (meshPhi read, so the mesh is moving and
    // changing from the start): interFoam's initial CorrectPhi evaluates
    // the patches that fix U (correctUphiBCs). The old points are the
    // points then, so movingWallVelocity takes only the normal mesh-flux
    // velocity. Those values are what the first step's body forces see.
    if (!meshMoving() || !case_.hasField("meshPhi", startTimeName_)) return;
    if (setMovingWalls(meshPhiHost_, crankNicolsonMeshPhi(), true)) U_->correctFixedValueBoundaries();
}

bool IncompressibleSolver::setMovingWalls(const std::vector<scalar>& meshPhiIn, bool crankNicolson, bool atRest) {
    // movingWallVelocity: Up = (Cf - Cf0)/deltaT with its normal component
    // replaced by the mesh flux's, Un = meshPhi/|Sf|. True when U has such
    // a patch (of any size). With Crank-Nicolson each patch's updateCoeffs
    // calls fvc::meshPhi(U) itself, so every patch advances the scheme's
    // meshPhiCN_0 once and takes its own off-centred flux.
    const double dt = time_->deltaT();
    const MeshGeometry& g = mesh_->hostGeometry();
    const std::vector<Vec3>& cf0 = mesh_->oldFaceCentres();
    fv::volVectorField& U = *U_;
    bool any = false;
    for (label i = 0; i < U.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U.patchField(i));
        if (!mp || mp->type() != "movingWallVelocity") continue;
        any = true;
        std::vector<scalar> cnPhi;
        if (crankNicolson) cnPhi = meshPhiForU().toHost();
        const std::vector<scalar>& meshPhi = crankNicolson ? cnPhi : meshPhiIn;
        if (mp->size() == 0) continue;
        const label s0 = mp->start();
        std::vector<Vec3> up(static_cast<std::size_t>(mp->size()));
        for (label k = 0; k < mp->size(); ++k) {
            const label f = s0 + k;
            const Vec3 Uc = atRest ? Vec3{} : (g.faceCentres[f] - cf0[f]) / static_cast<scalar>(dt);
            const scalar magSf = mag(g.faceAreas[f]);
            const Vec3 n = g.faceAreas[f] / magSf;
            const scalar Un = meshPhi[f] / (magSf + kVSmallMotion);
            up[k] = Uc + n * (Un - dot(n, Uc));
        }
        mp->refValue().assign(up);
    }
    return any;
}

void IncompressibleSolver::makeRelative(fv::surfaceScalarField& phi, scalar sign) {
    const scalar* m = meshPhiBackward_ ? meshPhiDdt_.data() : meshPhiForU().data();
    scalar* ph = phi.values().data();
    parallel_for(phi.values().size(), VELA_LAMBDA(label f) { ph[f] -= sign * m[f]; });
}

void IncompressibleSolver::moveMesh(bool correctPhi, bool finalIter) {
    const double dt = time_->deltaT();
    // Moves within one time step (moveMeshOuterCorrectors) all sweep from
    // the points at its start.
    const bool newStep = motionTimeIndex_ != time_->timeIndex();
    if (newStep) {
        stepStartPoints_ = movedMesh_->points;
        motionTimeIndex_ = time_->timeIndex();
        meshPhiPrev_ = meshPhi_.clone();
    }
    const std::vector<Vec3> oldPoints = ctx_->overset() ? movedMesh_->points : std::vector<Vec3>{};
    MotionSolveServices services;
    services.solver = [this](const std::string& name) -> linalg::LinearSolver& { return linearSolver(name); };
    services.log = [this](const std::vector<linalg::SolverPerformance>& perf) { logSolve(perf, false); };
    services.host = &functionObjectHost();
    if (motion_->list()) {
        // dynamicMotionSolverListFvMesh: the parts' displacements add up, each
        // part moving the points of its cells. A drivenLinearMotion follows
        // the velocity a body published at the end of the previous step.
        const std::vector<Vec3>& old = movedMesh_->points;
        std::vector<Vec3> disp(old.size(), Vec3{});
        for (const auto& part : motion_->parts()) {
            std::vector<Vec3> q;
            if (part->bodyMotion()) {
                q = bodyPoints(*part, newStep);
            } else {
                if (auto* dl = dynamic_cast<fv::DrivenLinearMotion*>(part->function()); dl && newStep) {
                    const auto it = publishedVelocities_.find(dl->velocityName());
                    dl->advance(it == publishedVelocities_.end() ? Vec3{} : it->second, dt);
                }
                q = part->points(time_->value());
            }
            for (const label i : part->zonePoints()) {
                const std::size_t k = static_cast<std::size_t>(i);
                disp[k] = disp[k] + (q[k] - old[k]);
            }
        }
        std::vector<Vec3> p(old.size());
        for (std::size_t i = 0; i < p.size(); ++i) p[i] = old[i] + disp[i];
        movedMesh_->points = std::move(p);
        if (bodyMotion_ && !bodyMotion_->velocityName().empty())
            publishedVelocities_[bodyMotion_->velocityName()] = bodyMotion_->velocity();
    } else if (motion_->multi()) {
        // Each part moves its zone's points, in order, all from the mesh at
        // its current points.
        std::vector<Vec3> p = movedMesh_->points;
        for (std::size_t k = 0; k < partMotions_.size(); ++k) {
            const fv::MeshMotion& part = *motion_->parts()[k];
            const std::vector<Vec3> q = partMotions_[k] ? partMotions_[k]->newPoints(*movedMesh_, time_->value(), dt,
                                                                                     schemes_, finalIter, services)
                                                        : part.points(time_->value());
            for (const label i : part.zonePoints()) p[static_cast<std::size_t>(i)] = q[static_cast<std::size_t>(i)];
        }
        movedMesh_->points = std::move(p);
    } else if (motion_->bodyMotion()) {
        moveBodies(newStep);
    } else if (laplacianMotion_) {
        if (interfaceTracking_) {
            // The free-surface points follow the flux through the surface.
            const fv::DdtScheme ddtU = schemes_.ddt("ddt(U)");
            const double dt0 = time_->deltaT0();
            const double c =
                ddtU.kind == fv::DdtScheme::Kind::backward && U_->nOldTimes() >= 2 ? 1.0 + dt / (dt + dt0) : 1.0;
            interfaceTracking_->setSurfaceMotion(*movedMesh_, phi_->values().toHost(), dt, c, *laplacianMotion_);
        }
        movedMesh_->points =
            laplacianMotion_->newPoints(*movedMesh_, time_->value(), dt, schemes_, finalIter, services);
    } else {
        std::vector<Vec3> p = motion_->points(time_->value());
        movedMesh_->points.swap(p);
    }
    if (ctx_->overset()) {
        // dynamicOversetFvMesh (a dynamicMotionSolverListFvMesh) moves the
        // points by the displacement: old + (new - old), which can differ
        // from new in the last bit.
        std::vector<Vec3>& p = movedMesh_->points;
        for (std::size_t i = 0; i < p.size(); ++i) p[i] = oldPoints[i] + (p[i] - oldPoints[i]);
    }
    if (decomposedCouplings_) {
        std::shared_ptr<const parallel::AmiHalo> amiHalo;
        label haloOffset = 0;
        const Couplings cp = decomposedCouplings_(*movedMesh_, &amiHalo, &haloOffset);
        mesh_->movePoints(*movedMesh_, stepStartPoints_, newStep, &cp);
        ctx_->meshMoved(amiHalo);
    } else {
        mesh_->movePoints(*movedMesh_, stepStartPoints_, newStep);
        ctx_->meshMoved();
    }
    if (ctx_->nGhosts() > 0) U_->refreshOldTimeGhosts();
    if (turbulence_) turbulence_->meshMoved();
    if (interfaceTracking_) interfaceTracking_->meshMoved(*movedMesh_, *U_, *p_);

    // meshPhi = swept volume / deltaT (zero on empty faces).
    const fv::FvView v = ctx_->view();
    {
        const scalar rDt = scalar(1) / static_cast<scalar>(dt);
        const scalar* sv = mesh_->sweptVolumes().data();
        // fvMesh::phi().oldTime(): the mesh flux of the previous step.
        if (newStep && crankNicolsonMeshPhi()) meshPhiOld_ = meshPhi_.clone();
        scalar* m = meshPhi_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? sv[f] * rDt : scalar(0); });
        // fvc::meshPhi(U): the backward scheme combines this step's and the
        // previous step's swept volumes (the written meshPhi stays the
        // swept volume / deltaT).
        const fv::DdtScheme ddtU = schemes_.ddt("ddt(U)");
        meshPhiBackward_ = ddtU.kind == fv::DdtScheme::Kind::backward && U_->nOldTimes() >= 2 &&
                           meshPhiPrev_.size() == meshPhi_.size();
        if (meshPhiBackward_) {
            const double dt0 = time_->deltaT0();
            const scalar c = static_cast<scalar>(1.0 + dt / (dt + dt0));
            const scalar c00 = static_cast<scalar>(dt * dt / (dt0 * (dt + dt0)));
            if (meshPhiDdt_.size() != meshPhi_.size()) meshPhiDdt_ = Array<scalar>(ctx_->nFaces());
            const scalar* m0 = meshPhiPrev_.data();
            scalar* md = meshPhiDdt_.data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { md[f] = c * m[f] - c00 * m0[f]; });
            meshPhiHost_ = meshPhiDdt_.toHost();
        } else {
            meshPhiHost_ = meshPhi_.toHost();
        }
    }

    fv::volVectorField& U = *U_;
    if (crankNicolsonMeshPhi()) {
        // dynamicMotionSolverFvMesh::update: U.correctBoundaryConditions()
        // (the movingWallVelocity patches take the off-centred mesh flux);
        // with correctPhi, CorrectPhi's correctUphiBCs evaluates them again.
        uUpdated_ = false;
        movingWallsEvaluate();
        if (correctPhi) {
            const Vec3* uf = Uf_.data();
            scalar* ph = phi_->values().data();
            parallel_for(
                v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
            movingWallsEvaluate();
            correctPhiAfterMotion();
            makeFluxRelative(*phi_);
        }
        return;
    }
    setMovingWalls(meshPhiHost_);
    bool walls = false;
    for (label i = 0; i < U.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U.patchField(i));
        if (mp && mp->type() == "movingWallVelocity" && mp->size() > 0) walls = true;
    }

    // correctUphiBCs: the patches that fix U are evaluated on the moved mesh
    // (the others when U is next corrected).
    if (walls && !correctPhi) U.correctFixedValueBoundaries();

    if (correctPhi) {
        // phi = Sf & Uf: the absolute flux through the moved faces.
        const Vec3* uf = Uf_.data();
        scalar* ph = phi_->values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
        // correctUphiBCs (inside CorrectPhi): the patches that fix U are
        // evaluated with this absolute flux.
        U.correctFixedValueBoundaries();
        correctPhiAfterMotion();
        makeFluxRelative(*phi_);
    }
}

// sixDoFRigidBodyMotion, rigidBodyMotion: the bodies move under the fluid
// force and moment on their patches (from the fields at the start of the
// step), their weight and their restraints; the mesh points follow them.
void IncompressibleSolver::moveBodies(bool firstIter) { movedMesh_->points = bodyPoints(*motion_, firstIter); }

std::vector<Vec3> IncompressibleSolver::bodyPoints(const fv::MeshMotion& motion, bool firstIter) {
    if (!bodyMotion_) {
        bodyMotion_ = BodyMotion::New(motion.solver(), motion.topDict(), motion.coeffs(), *movedMesh_, meshPoints0_,
                                      case_, startTimeName_, gravityRead_ ? &g_ : nullptr);
        log_ << "Mesh motion: " << bodyMotion_->description() << "\n\n";
        if (!compressible_ && bodyMotion_->rhoName() != "rhoInf" && !forceDensityField()) {
            throw std::runtime_error(motion.coeffs().path() + "/rho: " + bodyMotion_->rhoName() +
                                     ": this solver has no density field; set \"rho rhoInf;\" and rhoInf");
        }
        const auto& pl = ctx_->patches();
        bodyForces_.clear();
        for (std::size_t b = 0; b < bodyMotion_->nForceBodies(); ++b) {
            std::vector<label> ids;
            for (const std::string& n : bodyMotion_->forcePatches(b)) {
                label id = -1;
                for (std::size_t i = 0; i < pl.size(); ++i)
                    if (pl[i].name == n) id = static_cast<label>(i);
                if (id < 0) throw std::runtime_error(motion.coeffs().path() + "/patches: no patch " + n);
                ids.push_back(id);
            }
            bodyForces_.push_back(std::make_unique<functionObjects::PatchForces>(
                functionObjectHost(), ids, bodyMotion_->rhoName(), static_cast<scalar>(bodyMotion_->rhoInf()),
                forceDensityField()));
        }
    }
    // Overset: the patch forces' grad(U) is interpolated at the acceptor
    // cells (the motion solver runs outside OpenFOAM's solving state).
    struct NotSolving {
        const fv::Overset* ov;
        bool was;
        explicit NotSolving(const fv::Overset* o) : ov(o), was(o && o->solving()) {
            if (was) ov->setSolving(false);
        }
        ~NotSolving() {
            if (was) ov->setSolving(true);
        }
    } notSolving(ctx_->overset());
    if (bodyForces_.size() == 1) {
        Vec3 F{}, M{};
        bodyForces_[0]->compute(bodyMotion_->momentPoint(), F, M);
        return bodyMotion_->newPoints(time_->deltaT(), time_->deltaT0(), F, M, firstIter);
    }
    std::vector<Vec3> F(bodyForces_.size()), M(bodyForces_.size());
    for (std::size_t b = 0; b < bodyForces_.size(); ++b)
        bodyForces_[b]->compute(bodyMotion_->forceMomentPoint(b), F[b], M[b]);
    return bodyMotion_->newPointsBodies(time_->deltaT(), time_->deltaT0(), F, M, firstIter);
}

void IncompressibleSolver::writeBodyState() const {
    if (!bodyMotion_) return;
    const std::string tn = time_->timeName();
    bodyMotion_->writeState(case_.dataDir() + "/" + tn, tn + "/uniform");
}

void IncompressibleSolver::correctPhiAfterMotion() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    fv::volVectorField& U = *U_;
    const fv::volScalarField& p = correctPhiPressure_ ? *correctPhiPressure_ : *p_;

    // correctUphiBCs: on patches where U is fixed, the flux of U's (moved)
    // boundary values.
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

    // pcorr: zero, fixed where p fixes its value, zero gradient elsewhere.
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
    fv::volScalarField pcorr(ctx, "pcorr", std::vector<scalar>(static_cast<std::size_t>(ctx.nCells()), scalar(0)),
                             specs);
    if (pcorr.needReference()) {
        makeRelative(*phi_);
        adjustPhi(*phi_);
        makeRelative(*phi_, -1);
    }
    const fv::surfaceScalarField rAUf =
        motionRAU_ ? fv::fvc::interpolate(*motionRAU_) : fv::surfaceScalarField(ctx, "rAUf", scalar(1));
    const std::string lapName = "laplacian(rAUf,pcorr)";
    const fv::LaplacianScheme lapS = schemes_.laplacian(lapName);
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    const label nNonOrth =
        case_.fvSolution().findDict(algorithm_)
            ? case_.fvSolution().subDict(algorithm_).getOrDefault<label>("nNonOrthogonalCorrectors", 0)
            : 0;
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        fv::volScalarField divPhi = fv::fvc::div(*phi_);
        if (correctPhiDivU_) {
            scalar* d = divPhi.internal().data();
            const scalar* du = correctPhiDivU_->data();
            parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { d[c] = d[c] - du[c]; });
        }
        fv::fvScalarMatrix pcorrEqn = fv::fvm::laplacian(rAUf, pcorr, lapS, gradS) == divPhi.internal();
        if (pcorr.needReference()) pcorrEqn.setReference(0, 0);
        logSolve(pcorrEqn.solve(linearSolver("pcorr")), false);
        if (nonOrth == nNonOrth) {
            const auto fl = pcorrEqn.flux();
            const scalar* b = fl.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] -= b[f]; });
        }
    }
    continuityErrors();
}

void IncompressibleSolver::appendMeshMotionData(std::vector<io::FieldData>& data) const {
    if (!meshDynamic()) return;
    if (meshMoving()) {
        fv::surfaceScalarField mp(*ctx_, "meshPhi");
        mp.values() = meshPhi_.clone();
        data.push_back(toFieldData(mp, dimensions(0, 3, -1)));
    }
    if (meshMoving() && ctx_->mesh().hasV00()) {
        // fvMesh writes V0 once V00 exists (Crank-Nicolson on a moving mesh).
        io::FieldData v0;
        v0.name = "V0";
        v0.className = "volScalarField::Internal";
        v0.nComponents = 1;
        v0.dimensions = dimensions(0, 3, 0);
        v0.internalUniform = false;
        const std::vector<scalar> h = ctx_->mesh().V0().toHost();
        v0.internal.assign(h.begin(), h.end());
        data.push_back(std::move(v0));
    }
    if (meshPhiCNCreated_ && meshPhiCN0_.size() == ctx_->nFaces()) {
        fv::surfaceScalarField m0(*ctx_, "meshPhiCN_0");
        m0.values() = meshPhiCN0_.clone();
        data.push_back(toFieldData(m0, dimensions(0, 3, -1)));
    }
    if (!writeFaceVelocity_) {
        // rhoCentralDyMFoam keeps no face velocity
    } else if (momentumUf_)
        data.push_back(toFieldData(*ctx_, "rhoUf", Uf_, dimensions(1, -2, -1)));
    else {
        data.push_back(toFieldData(*ctx_, "Uf", Uf_, dimensions(0, 1, -1)));
        // Uf_0 once Uf keeps an old-old level: Crank-Nicolson once the scheme
        // created it, backward from the first step.
        const bool ufOldOld =
            hasUfOldOld_ ||
            (schemes_.ddt("ddt(" + U_->name() + ")").kind == fv::DdtScheme::Kind::backward && nOldUf_ >= 1);
        if (ufOldOld) data.push_back(toFieldData(*ctx_, "Uf_0", UfOld_, dimensions(0, 1, -1)));
    }
    if (laplacianMotion_)
        for (auto& d : laplacianMotion_->writeData()) data.push_back(std::move(d));
    if (bodyMotion_) data.push_back(bodyMotion_->writeData());
    for (const auto& lm : partMotions_)
        if (lm)
            for (auto& d : lm->writeData()) data.push_back(std::move(d));
}

void IncompressibleSolver::writeMovedPoints() const {
    if (!meshMoving()) return;
    // The moved points, as OpenFOAM writes them: <time>/polyMesh/points.
    const std::string tdir = case_.dataDir() + "/" + time_->timeName();
    io::writePoints(movedMesh_->points, tdir + "/polyMesh", time_->timeName() + "/polyMesh",
                    case_.control().writeOptions());
    if (interfaceTracking_)
        interfaceTracking_->write(tdir, io::timeName(time_->value(), case_.control()), case_.control().writeOptions());
    writeBodyState();
}

void IncompressibleSolver::correctUf(const fv::surfaceScalarField* phiAbsolute) {
    const fv::FvView v = ctx_->view();
    const auto Ui = fv::fvc::interpolate(*U_);
    const Vec3* ui = Ui.values().data();
    const scalar* ph = (phiAbsolute ? phiAbsolute : phi_.get())->values().data();
    Vec3* uf = Uf_.data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                return;
            }
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            const Vec3 u = ui[f];
            uf[f] = u + n * (ph[f] / v.m.magSf[f] - dot(n, u));
        });
}

}  // namespace vela::solvers
