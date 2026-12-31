// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Lagrangian particle solvers (icoUncoupledKinematicParcelFoam,
// uncoupledKinematicParcelFoam).
#include "vela/solvers/lagrangian.hpp"

#include <algorithm>
#include <ostream>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

std::string& IcoUncoupledKinematicParcelSolver::cloudName() {
    static thread_local std::string name = "kinematicCloud";
    return name;
}

IcoUncoupledKinematicParcelSolver::IcoUncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log,
                                                                     bool movingMesh)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [movingMesh] {
          Setup s;
          s.passive = true;
          s.movingMesh = movingMesh;
          // OpenFOAM 13 (a clouds fvModel): non-conformal couples are
          // stitched again at each move, and particles cross them by rays.
          s.stitchMovingCouples = movingMesh && io::foundationDialect();
          s.writeUf = false;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    readGravity();
    // Nothing is solved on the mesh: fvSolution's solvers (usually empty)
    // are not used, as in OpenFOAM.
    (void)case_.fvSolution().findDict("solvers");
    // OpenFOAM 13 functions module (clouds fvModel on a frozen
    // incompressibleFluid): physicalProperties (viscosityModel constant, nu,
    // rho), the cloud "cloud".
    const bool of13 = functionsModule_;
    if (of13 && cloudName() == "kinematicCloud") cloudName() = "cloud";
    log_ << (of13 ? "Reading physicalProperties\n\n" : "Reading transportProperties\n\n");
    const std::string file = case_.constantDir() + (of13 ? "/physicalProperties" : "/transportProperties");
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary tp;
    tp = io::readDictionary(file, po);
    io::notices().watch(tp, file, {});
    const std::string model = of13 ? tp.getOrDefault<std::string>("viscosityModel", "constant")
                                   : tp.getOrDefault<std::string>("transportModel", "Newtonian");
    if (model != (of13 ? "constant" : "Newtonian"))
        io::refuse("transportModel", file + ": " + (of13 ? "viscosityModel " : "transportModel ") + model +
                                         " is not supported yet (" + (of13 ? "constant" : "Newtonian") + ")");
    const scalar nu = fv::options_detail::readDimensionedScalar(tp, "nu");
    const scalar rhoInf = fv::options_detail::readDimensionedScalar(tp, of13 ? "rho" : "rhoInf");
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", rhoInf, "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "mu", nu * rhoInf, "calculated");
    // The turbulence model of the carrier is constructed but not used by
    // the cloud (mu is the laminar viscosity).
    const std::string turb = case_.constantDir() + (of13 ? "/momentumTransport" : "/turbulenceProperties");
    if (io::fileExists(turb)) {
        static thread_local io::Dictionary td;
        td = io::readDictionary(turb, po);
        io::notices().watch(td, turb, {});
        (void)td.getOrDefault<std::string>("simulationType", "laminar");
    }

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_, nullptr, &case_.meshExtras());
    // OpenFOAM 13 clouds fvModel: the cloud type picks the cloud (`cloud`
    // has no collisions; v1912's solver always collides).
    bool colliding = true;
    if (of13) {
        const std::string cpFile = case_.constantDir() + "/" + cloudName() + "Properties";
        if (io::fileExists(cpFile)) {
            const std::string type = io::readDictionary(cpFile, po).getOrDefault<std::string>("type", "collidingCloud");
            if (type == "cloud")
                colliding = false;
            else if (type != "collidingCloud")
                io::refuse("cloudProperties", cpFile + ": cloud type " + type +
                                                  " is not supported yet in this solver (cloud, collidingCloud)");
        }
    }
    log_ << "Constructing kinematicCloud " << cloudName() << "\n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_, "", false,
                                                          lagrangian::CloudKind::kinematic, false, "", colliding);
    cloud_->readRestart(case_.dataDir() + "/" + startTimeName_);
    if (const std::string un = cloud_->collisionUName(); !un.empty() && un != "U")
        io::refuse("pairCollisionCoeffs", "constant/" + cloudName() + "Properties: pairCollisionCoeffs U " + un +
                                              " (this solver's carrier velocity is U)");
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &mu_->internal(), &U_->boundary());
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(mu_->internal(), mu_->boundary(), muP_);
        cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr,
                               muP_.size() ? &muP_ : nullptr);
    }
    if (motion_) {
        setupMeshMotion();
    }
    updateAmiCrossing();
    updateWallVelocity();
    reportNotices(false);
}

// cyclicAMIPolyPatch::pointFace: v1912's AMI tgtPointFace/srcPointFace take
// the first overlapping neighbour face that the ray (FULL_RAY) hits or
// misses eligibly, which is the first face of the AMI addressing unless all
// its triangles are degenerate.
void setAmiCrossing(const PolyMesh& pm, const FvMesh& fm, lagrangian::TrackMesh& tm, bool refuseOtherCyclics) {
    bool any = false, anyCyclic = false;
    for (const auto& pt : pm.patches) {
        if (pt.type == "cyclicAMI") {
            any = true;
        } else if (pt.type == "cyclic") {
            anyCyclic = true;
        } else if (refuseOtherCyclics && pt.type.rfind("cyclic", 0) == 0 && pt.size > 0) {
            io::refuse("patches", "particle tracking across " + pt.type + " patches (" + pt.name +
                                      ") is not supported yet (cyclic and cyclicAMI only)");
        }
    }
    const Couplings& cp = fm.couplings();
    const label nb = pm.nFaces() - pm.nInternalFaces();
    {
        // processorCyclic: the receiving patch's rotation (its ghosts'
        // transform), for parcels arriving through it.
        std::vector<label> perPatch(pm.patches.size(), -1);
        for (std::size_t i = 0; i < pm.patches.size(); ++i) {
            if (pm.patches[i].type != "processorCyclic" || i >= cp.patchGhostStart.size()) continue;
            const label g0 = cp.patchGhostStart[i];
            if (g0 >= 0 && pm.patches[i].size > 0) perPatch[i] = cp.ghostTransform[static_cast<std::size_t>(g0)];
        }
        tm.setProcessorRotations(perPatch, cp.transforms);
    }
    if (anyCyclic) {
        // particle::hitCyclicPatch: a particle hitting the neighbour-side
        // face of a ghost enters the ghost's face; its U is turned by that
        // face's patch forwardT (the ghost's transform, neighbour -> this
        // side).
        std::vector<label> recv(static_cast<std::size_t>(nb), -2), tr(static_cast<std::size_t>(nb), -1);
        for (label g = 0; g < cp.nGhosts; ++g) {
            const label f = cp.ghostFace[static_cast<std::size_t>(g)];
            const label patch = pm.whichPatch(f);
            if (pm.patches[static_cast<std::size_t>(patch)].type != "cyclic") continue;
            const label k = cp.donorOffsets[static_cast<std::size_t>(g)];
            if (k == cp.donorOffsets[static_cast<std::size_t>(g) + 1]) continue;
            const label from = cp.donorFaces[static_cast<std::size_t>(k)];
            if (from < 0) continue;
            recv[static_cast<std::size_t>(from - pm.nInternalFaces())] = f;
            tr[static_cast<std::size_t>(from - pm.nInternalFaces())] = cp.ghostTransform[static_cast<std::size_t>(g)];
        }
        tm.setCyclicReceive(recv, tr, cp.transforms);
    } else {
        tm.setCyclicReceive({}, {}, {});
    }
    if (!any) return;
    std::vector<label> recv(static_cast<std::size_t>(nb), -2);
    for (label g = 0; g < cp.nGhosts; ++g) {
        const label f = cp.ghostFace[static_cast<std::size_t>(g)];
        const label patch = pm.whichPatch(f);
        if (pm.patches[static_cast<std::size_t>(patch)].type != "cyclicAMI") continue;
        if (cp.ghostTransform[static_cast<std::size_t>(g)] >= 0 ||
            (!cp.patchPointShift.empty() && mag(cp.patchPointShift[static_cast<std::size_t>(patch)]) != 0))
            io::refuse("patches",
                       "particle tracking across transformed (rotational or translational) cyclicAMI "
                       "patches is not supported yet");
        const label k = cp.donorOffsets[static_cast<std::size_t>(g)];
        const label k1 = cp.donorOffsets[static_cast<std::size_t>(g) + 1];
        recv[static_cast<std::size_t>(f - pm.nInternalFaces())] =
            k < k1 ? cp.donorFaces[static_cast<std::size_t>(k)] : -1;
    }
    if (parallel::active()) {
        // Cloud::checkPatches (v1912 on): OpenFOAM refuses a cloud on a
        // mesh with a cyclicAMI whose two sides are not all on one processor
        // (AMI singlePatchProc -1, distributed()); before, Vela lost the
        // parcels that reached one.
        for (std::size_t i = 0; i < pm.patches.size(); ++i) {
            const Patch& pt = pm.patches[i];
            if (pt.type != "cyclicAMI") continue;
            const auto nbIt = std::find_if(pm.patches.begin(), pm.patches.end(),
                                           [&](const Patch& q) { return q.name == pt.coupling.neighbourPatch; });
            const long long nA = pt.size, nB = nbIt != pm.patches.end() ? nbIt->size : 0;
            const long long NA = parallel::sum(nA), NB = parallel::sum(nB);
            const bool single = parallel::any(NA + NB > 0 && nA == NA && nB == NB);
            if (!single)
                io::refuse("decomposePar",
                           "particle tracking across cyclicAMI patches (" + pt.name +
                               ") works only when one processor holds the whole couple, as in OpenFOAM: decompose "
                               "with the AMI patches on one processor (for example with a singleProcessorFaceSets "
                               "constraint)");
        }
    }
    tm.setAmiReceive(recv);
    // v2412: every face of the addressing (pointFace rays them in order),
    // and which side owns the couple (the lower patch index).
    if (!io::v2412Dialect()) return;
    std::vector<std::vector<label>> cand(static_cast<std::size_t>(nb));
    std::vector<label> owner(static_cast<std::size_t>(nb), 0);
    std::vector<scalar> fraction(static_cast<std::size_t>(nb), 0);
    for (label g = 0; g < cp.nGhosts; ++g) {
        const label f = cp.ghostFace[static_cast<std::size_t>(g)];
        const label patch = pm.whichPatch(f);
        const Patch& pt = pm.patches[static_cast<std::size_t>(patch)];
        if (pt.type != "cyclicAMI") continue;
        const auto nbIt = std::find_if(pm.patches.begin(), pm.patches.end(),
                                       [&](const Patch& q) { return q.name == pt.coupling.neighbourPatch; });
        const std::size_t bf = static_cast<std::size_t>(f - pm.nInternalFaces());
        fraction[bf] = pt.coupling.fraction;
        owner[bf] = nbIt != pm.patches.end() && patch < static_cast<label>(nbIt - pm.patches.begin()) ? 1 : 0;
        for (label k = cp.donorOffsets[static_cast<std::size_t>(g)];
             k < cp.donorOffsets[static_cast<std::size_t>(g) + 1]; ++k)
            if (cp.donorFaces[static_cast<std::size_t>(k)] >= 0)
                cand[bf].push_back(cp.donorFaces[static_cast<std::size_t>(k)]);
    }
    std::vector<label> off(static_cast<std::size_t>(nb) + 1, 0), faces;
    for (std::size_t b = 0; b < cand.size(); ++b) {
        faces.insert(faces.end(), cand[b].begin(), cand[b].end());
        off[b + 1] = static_cast<label>(faces.size());
    }
    tm.setAmiCandidates(off, faces, owner, fraction);
}

namespace {
// u & g (g.ij = d_i u_j) and the curl from the gradient.
VELA_HD inline Vec3 advectedBy(const Vec3& u, const Tensor& g) {
    return Vec3{u.x * g.xx + u.y * g.yx + u.z * g.zx, u.x * g.xy + u.y * g.yy + u.z * g.zy,
                u.x * g.xz + u.y * g.yz + u.z * g.zz};
}
VELA_HD inline Vec3 curlOf(const Tensor& g) { return Vec3{g.yz - g.zy, g.zx - g.xz, g.xy - g.yx}; }
}  // namespace

void setCloudForceFields(const fv::volVectorField& U, const fv::FvSchemes& schemes, const io::Case& c,
                         lagrangian::KinematicCloud& cloud, const lagrangian::TrackMesh& mesh) {
    if (cloud.forceUName().empty()) return;
    const std::string where = "constant/" + cloud.name() + "Properties";
    if (cloud.forceUName() != U.name())
        io::refuse("particleForces", where + ": particle forces on the velocity " + cloud.forceUName() +
                                         " (this solver's carrier velocity is " + U.name() + ")");
    if (mesh.moving())
        io::refuse("particleForces", where +
                                         ": pressureGradient, virtualMass and SaffmanMeiLiftForce on a moving "
                                         "mesh are not supported yet");
    std::unique_ptr<lagrangian::PointInterpolation> pi;
    if (cloud.needsPointValues("DUcDt") || cloud.needsPointValues("curlUcDt")) {
        pi = std::make_unique<lagrangian::PointInterpolation>(mesh.mesh(), mesh.geometry(), &c.meshExtras());
        if (pi->hasConstraintPatches())
            io::refuse("interpolationSchemes", where +
                                                   ": cellPoint interpolation of DUcDt and curlUcDt on a mesh with "
                                                   "wedge patches is not supported yet");
    }
    const auto G = fv::fvc::grad(U, schemes.grad("grad(" + U.name() + ")"));
    const Tensor* gc = G.internal().data();
    const Tensor* gb = G.boundary().data();
    const label nc = G.internal().size(), nb = G.boundary().size();
    Array<Vec3> cells(nc), faces(nb), points;
    Vec3* vc = cells.data();
    Vec3* vb = faces.data();
    if (cloud.needsDUcDt()) {
        // ddt(U) is taken before the step's momentum solve, where U still
        // equals its old value: zero with one old level.
        const auto kind = schemes.ddt("ddt(" + U.name() + ")").kind;
        if (kind == fv::DdtScheme::Kind::backward || kind == fv::DdtScheme::Kind::CrankNicolson)
            io::refuse("ddtSchemes", where +
                                         ": pressureGradient and virtualMass with a backward or CrankNicolson "
                                         "ddt(U) are not supported yet");
        const Vec3* uc = U.internal().data();
        const Vec3* ub = U.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { vc[i] = advectedBy(uc[i], gc[i]); });
        parallel_for(nb, VELA_LAMBDA(label i) { vb[i] = advectedBy(ub[i], gb[i]); });
        if (cloud.needsPointValues("DUcDt")) pi->interpolate(cells, faces, points);
        cloud.setDUcDt(cells.clone(), std::move(points));
        points = Array<Vec3>();
    }
    if (cloud.needsCurlUc()) {
        parallel_for(nc, VELA_LAMBDA(label i) { vc[i] = curlOf(gc[i]); });
        parallel_for(nb, VELA_LAMBDA(label i) { vb[i] = curlOf(gb[i]); });
        if (cloud.needsPointValues("curlUcDt")) pi->interpolate(cells, faces, points);
        cloud.setCurlUc(std::move(cells), std::move(points));
    }
}

// KinematicCloud::patchData: U's boundary values and fixesValue flags.
void setCloudWallVelocity(const fv::volVectorField& U, lagrangian::KinematicCloud& cloud, bool lazyOld) {
    // Per PolyMesh boundary face (the boundary arrays share its numbering).
    const Array<Vec3>& Ub = U.boundary();
    std::vector<char> fix(static_cast<std::size_t>(Ub.size()), 0);
    for (label i = 0; i < U.nPatches(); ++i) {
        const auto& pf = U.patchField(i);
        if (!pf.fixesValue()) continue;
        for (label k = 0; k < pf.size(); ++k) fix[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
    }
    cloud.setWallVelocity(Ub, fix, lazyOld);
}

void IcoUncoupledKinematicParcelSolver::updateAmiCrossing() {
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_);
    // OpenFOAM 13 non-conformal couples (stitched): the rays on the moved
    // points, onto the faces of the couple region (in the whole mesh's
    // numbering) in a decomposed run.
    const PolyMesh& local = *polyMesh_;
    const parallel::DecomposedNcc* ctx = nccDecomposed_.get();
    const PolyMesh& rm = ctx ? parallel::decomposedRegionMesh(*ctx) : local;
    std::vector<label> goff, gfaces;
    nonConformalRayFaces(rm, goff, gfaces);
    lagrangian::TrackMesh::NonConformalRays r;
    if (rayPointsPrev_.size() != rm.points.size()) rayPointsPrev_ = rm.points;
    if (!goff.empty()) {
        const label nIn = local.nInternalFaces(), nb = local.nFaces() - nIn, gIn = rm.nInternalFaces();
        std::unordered_map<label, label> targetOf;
        r.offsets.assign(static_cast<std::size_t>(nb) + 1, 0);
        r.targetOffsets.push_back(0);
        for (label b = 0; b < nb; ++b) {
            const label g =
                ctx ? parallel::decomposedRegionFace(*ctx, ctx->faceAddr[static_cast<std::size_t>(nIn + b)]) : nIn + b;
            const label gb = g < 0 ? -1 : g - gIn;
            if (gb >= 0 && gb < static_cast<label>(goff.size()) - 1) {
                for (label k = goff[static_cast<std::size_t>(gb)]; k < goff[static_cast<std::size_t>(gb) + 1]; ++k) {
                    const label tf = gfaces[static_cast<std::size_t>(k)];
                    auto [it, added] = targetOf.emplace(tf, static_cast<label>(r.targetCell.size()));
                    if (added) {
                        for (label v = rm.faceOffsets[static_cast<std::size_t>(tf)];
                             v < rm.faceOffsets[static_cast<std::size_t>(tf) + 1]; ++v) {
                            const auto pi = static_cast<std::size_t>(rm.faceVertices[static_cast<std::size_t>(v)]);
                            r.targetOld.push_back(rayPointsPrev_[pi]);
                            r.targetNew.push_back(rm.points[pi]);
                        }
                        r.targetOffsets.push_back(static_cast<label>(r.targetNew.size()));
                        // The cell a parcel entering the face is located
                        // from: the owner of the face on its processor.
                        label cell = -1, face = tf;
                        if (ctx) {
                            face = parallel::decomposedGlobalFace(*ctx, tf);
                            const label lf = ctx->localFaceOf(face);
                            cell = lf >= 0 ? local.owner[static_cast<std::size_t>(lf)] : -1;
                        } else {
                            cell = local.owner[static_cast<std::size_t>(tf)];
                        }
                        r.targetCell.push_back(cell);
                        r.targetFace.push_back(face);
                    }
                    r.targets.push_back(it->second);
                }
            }
            r.offsets[static_cast<std::size_t>(b) + 1] = static_cast<label>(r.targets.size());
        }
    }
    rayPointsPrev_ = rm.points;
    trackMesh_->setNonConformalRays(r);
    if (ctx) cloud_->setNonConformalTransfer(ctx);
}

void IcoUncoupledKinematicParcelSolver::updateWallVelocity() { setCloudWallVelocity(*U_, *cloud_); }

// mesh.update(); U.correctBoundaryConditions(): the points move to the new
// time; the particles keep their barycentric coordinates and are tracked
// through tets that move from the old to the new points across the step.
void IcoUncoupledKinematicParcelSolver::moveMeshAndCloudGeometry() {
    const std::vector<Vec3> oldPoints = polyMesh_->points;
    moveMesh(false, true);
    // OpenFOAM 13's functions module only moves the mesh: the velocity's
    // boundary values stay as read (a movingWallVelocity wall keeps its
    // file value).
    if (!functionsModule_) U_->correctBoundaryConditions();
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_->movePoints(oldPoints);
    updateAmiCrossing();
    if (pointInterp_) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (rhoP_.size()) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (UP_.size()) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
        if (muP_.size()) pointInterp_->interpolate(mu_->internal(), mu_->boundary(), muP_);
    }
}

IcoUncoupledKinematicParcelSolver::~IcoUncoupledKinematicParcelSolver() = default;

const fv::volScalarField* IcoUncoupledKinematicParcelSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho") return rho_.get();
    if (name == "mu") return mu_.get();
    return nullptr;
}

void IcoUncoupledKinematicParcelSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    data.push_back(toFieldData(*mu_, dimensions(1, -1, -1)));
}

void IcoUncoupledKinematicParcelSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

int IcoUncoupledKinematicParcelSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        clearSolverRecords();
        if (motion_) {
            moveMeshAndCloudGeometry();
            updateWallVelocity();
        }
        cloud_->setMeshDeltaT(time_->deltaT());
        // OpenFOAM 13 functions module: the time is written before the
        // function objects run, so the cloud written is the previous step's
        // (its clouds fvModel function evolves after the write).
        if (functionsModule_ && time_->writeTime()) writeFields();
        log_ << "Evolving " << cloud_->name() << "\n";
        setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
        cloud_->evolve(time_->value(), time_->deltaT(), -1, time_->writeTime());
        profileMark("cloud");
        ++nIterations_;
        if (!functionsModule_ && time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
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

// uncoupledKinematicParcelFoam: psiThermo carrier read once (rho = psi p
// and mu from the start T, never corrected), turbulence model constructed
// but never corrected (its k and epsilon feed the dispersion models), cloud
// evolved every step with a fixed time step. Nothing is solved on the mesh.

namespace {
// Marks every entry of a dictionary used (read but not used, as OpenFOAM's
// turbulence model constructor does here).
void markAllUsed(const io::Dictionary& d) {
    for (const std::string& key : d.keys())
        if (const io::Entry* e = d.findEntry(key)) {
            e->markUsed();
            if (e->isDict()) markAllUsed(e->dict());
        }
}
}  // namespace

std::string& UncoupledKinematicParcelSolver::cloudName() {
    static thread_local std::string name = "kinematicCloud";
    return name;
}

UncoupledKinematicParcelSolver::UncoupledKinematicParcelSolver(const std::string& caseDir, std::ostream& log,
                                                               bool movingMesh)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [movingMesh] {
          Setup s;
          s.passive = true;
          s.writePhi = false;
          s.movingMesh = movingMesh;
          s.writeUf = false;
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    readGravity();
    (void)case_.fvSolution().findDict("solvers");
    log_ << "Reading thermophysical properties\n\n";
    pData_ = case_.readField("p", startTimeName_);
    pThermo_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pData_));
    ctx_->registry().add(*pThermo_);
    thermo_ = std::make_unique<thermo::FluidThermo>(ctx, case_, startTimeName_, *pThermo_);
    if (!thermo_->psiThermo() || thermo_->unburnt() || thermo_->nSpecies() > 0)
        io::refuse("thermophysicalProperties",
                   "uncoupledKinematicParcelFoam needs a single-component psiThermo (type hePsiThermo, "
                   "mixture pureMixture)");
    ctx_->registry().add(thermo_->T());
    ctx_->registry().add(thermo_->mu());
    rho_ = std::make_unique<fv::volScalarField>(ctx, "rho", scalar(0), "calculated");
    massFlux_ = std::make_unique<fv::surfaceScalarField>(ctx, "phi", scalar(0));
    computeCarrier();
    ctx_->registry().add(*rho_);

    // The turbulence model is constructed (fields read) but never solved.
    const std::string turb = case_.constantDir() + "/turbulenceProperties";
    static thread_local io::Dictionary td;
    if (io::fileExists(turb)) {
        td = io::readDictionary(turb, case_.parseOptions());
        io::notices().watch(td, turb, {});
    } else {
        td = io::Dictionary{};
    }

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_);
    log_ << "Constructing kinematicCloud " << cloudName() << "\n";
    // A basicKinematicCloud (not colliding); the carrier viscosity is the
    // thermo's (thermo:mu).
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_, "", false,
                                                          lagrangian::CloudKind::kinematic, false, "thermo:mu",
                                                          /*colliding*/ false);
    if (const std::string un = cloud_->collisionUName(); !un.empty() && un != "U")
        io::refuse("pairCollisionCoeffs", "constant/" + cloudName() + "Properties: pairCollisionCoeffs U " + un +
                                              " (this solver's carrier velocity is U)");
    const fv::volScalarField& mu = thermo_->mu();
    cloud_->setCarrier(&rho_->internal(), &U_->internal(), &mu.internal(), &U_->boundary());
    if (cloud_->dispersion()) {
        readTurbulenceFields(td);
        // gradientDispersionRAS: fvc::grad(k) (cached once: k never changes).
        if (cloud_->gradientDispersion()) gradk_ = fv::fvc::grad(*k_, schemes_.grad("grad(k)")).internal().clone();
        cloud_->setTurbulence(&k_->internal(), epsilon_ ? &epsilon_->internal() : &epsilonC_,
                              cloud_->gradientDispersion() ? &gradk_ : nullptr);
    } else {
        markAllUsed(td);
    }
    cloud_->readRestart(case_.dir() + "/" + startTimeName_);
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(mu.internal(), mu.boundary(), muP_);
        cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr,
                               muP_.size() ? &muP_ : nullptr);
    }
    if (motion_) setupMeshMotion();
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_);
    setCloudWallVelocity(*U_, *cloud_);
    reportNotices(false);
}

// As icoUncoupledKinematicParcelDyMFoam: mesh.update(),
// U.correctBoundaryConditions(), then the cloud's geometry follows (and
// gradientDispersionRAS's grad(k), which OpenFOAM computes every step).
void UncoupledKinematicParcelSolver::moveMeshAndCloudGeometry() {
    const std::vector<Vec3> oldPoints = polyMesh_->points;
    moveMesh(false, true);
    U_->correctBoundaryConditions();
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_->movePoints(oldPoints);
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_);
    if (pointInterp_) {
        const fv::volScalarField& mu = thermo_->mu();
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (rhoP_.size()) pointInterp_->interpolate(rho_->internal(), rho_->boundary(), rhoP_);
        if (UP_.size()) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
        if (muP_.size()) pointInterp_->interpolate(mu.internal(), mu.boundary(), muP_);
    }
    if (cloud_->dispersion() && cloud_->gradientDispersion())
        gradk_ = fv::fvc::grad(*k_, schemes_.grad("grad(k)")).internal().clone();
    setCloudWallVelocity(*U_, *cloud_);
}

UncoupledKinematicParcelSolver::~UncoupledKinematicParcelSolver() = default;

void UncoupledKinematicParcelSolver::computeCarrier() {
    // rho = thermo.rho() = psi p (cells and boundary faces), and the mass
    // flux phi = linearInterpolate(rho U) & Sf (compressibleCreatePhi.H,
    // written only).
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* pc = pThermo_->internal().data();
    const scalar* pb = pThermo_->boundary().data();
    const scalar* sc = thermo_->psi().internal().data();
    const scalar* sb = thermo_->psi().boundary().data();
    scalar* rc = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = pc[c] * sc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = pb[b] * sb[b]; });
    fv::volVectorField rhoU(*ctx_, "rhoU", Vec3{}, "calculated");
    const Vec3* uc = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    Vec3* oc = rhoU.internal().data();
    Vec3* ob = rhoU.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
    const fv::surfaceVectorField rUf = fv::fvc::interpolate(rhoU);
    const fv::FvView v = ctx_->view();
    const Vec3* uf = rUf.values().data();
    scalar* ph = massFlux_->values().data();
    parallel_for(ctx_->nFaces(), VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? dot(uf[f], v.m.Sf[f]) : scalar(0); });
}

void UncoupledKinematicParcelSolver::readTurbulenceFields(const io::Dictionary& td) {
    // DispersionRASModel::cacheFields: the RAS model's k and epsilon.
    const std::string type = td.getOrDefault<std::string>("simulationType", "laminar");
    if (type != "RAS") io::refuse("dispersionModel", "the dispersion model needs a RAS turbulence model");
    const io::Dictionary& ras = td.subDict("RAS");
    const std::string model = ras.get<std::string>("RASModel");
    markAllUsed(td);
    static const std::set<std::string> kEps{"kEpsilon", "RNGkEpsilon", "realizableKE", "LaunderSharmaKE"};
    if (!kEps.count(model) && model != "kOmegaSST")
        io::refuse("RAS", "the dispersion model with RASModel " + model +
                              " is not supported yet (kEpsilon family or kOmegaSST)");
    const fv::FvContext& ctx = *ctx_;
    // Only the cell values are used: the wall functions' entries are read
    // by the (never corrected) model.
    auto markPatches = [](const io::FieldData& f) {
        for (const io::PatchFieldData& pf : f.patches) markAllUsed(pf.dict);
        markAllUsed(f.boundaryField);
    };
    kData_ = case_.readField("k", startTimeName_);
    markPatches(kData_);
    k_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, kData_));
    if (kEps.count(model)) {
        epsilonData_ = case_.readField("epsilon", startTimeName_);
        markPatches(epsilonData_);
        epsilon_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, epsilonData_));
        return;
    }
    // kOmegaSST::epsilon() = betaStar k omega (v2412, v2606: 0.09 k omega).
    scalar bs = scalar(0.09);
    if (io::v2412Dialect()) {
    } else if (const io::Dictionary* c = ras.findDict("kOmegaSSTCoeffs"))
        bs = static_cast<scalar>(c->getOrDefault<double>("betaStar", 0.09));
    const io::FieldData od = case_.readField("omega", startTimeName_);
    markPatches(od);
    const fv::volScalarField omega = makeVolField<scalar>(ctx, od);
    const label nc = ctx.nCells();
    epsilonC_ = Array<scalar>(nc);
    const scalar* kc = k_->internal().data();
    const scalar* om = omega.internal().data();
    scalar* e = epsilonC_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { e[c] = bs * kc[c] * om[c]; });
}

const fv::volScalarField* UncoupledKinematicParcelSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho") return rho_.get();
    if (name == "p") return pThermo_.get();
    if (name == "T") return &thermo_->T();
    if (name == "thermo:mu") return &thermo_->mu();
    return nullptr;
}

void UncoupledKinematicParcelSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*pThermo_, pData_));
    data.push_back(toFieldData(thermo_->T(), thermo_->Tdata()));
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    data.push_back(toFieldData(*massFlux_, dimensions(1, 0, -1)));
    if (k_) data.push_back(toFieldData(*k_, kData_));
    if (epsilon_) data.push_back(toFieldData(*epsilon_, epsilonData_));
}

void UncoupledKinematicParcelSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

int UncoupledKinematicParcelSolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        clearSolverRecords();
        if (motion_) moveMeshAndCloudGeometry();
        cloud_->setMeshDeltaT(time_->deltaT());
        log_ << "Evolving " << cloud_->name() << "\n";
        setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
        cloud_->evolve(time_->value(), time_->deltaT(), -1, time_->writeTime());
        profileMark("cloud");
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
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
