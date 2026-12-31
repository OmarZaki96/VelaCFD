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
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <memory>
#include <ostream>
#include <set>

#include "../mesh/ncc/stitcher.hpp"
#include "../utilities/poly_faces.hpp"
#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/device_geometry.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/geometry_kernels.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/interface_tracking.hpp"
#include "vela/solvers/laplacian_motion.hpp"
#include "vela/utilities/create_zones.hpp"

namespace vela::solvers {

namespace {
// A velocity condition whose nonConformalError faces OpenFOAM 13 sets to
// movingWallSlipVelocity (fvMeshStitcher::postUnconformVolFields).
bool movingWallVelocity(const fv::PatchField<Vec3>& pf) {
    return pf.type() == "movingWallVelocity" || pf.type() == "movingWallSlipVelocity";
}
constexpr scalar kVSmallMotion = scalar(1e-300);

// conformedFvPatchField conform/unconform of one field on the faces of a
// couple between regions: the face values and a mixed condition's
// refValue, refGrad and valueFraction (fixedFluxPressure's gradient). A
// face with nothing before takes what the condition's map assigns: zero
// for movingMappedWallVelocity and noSlip, else the cell value (gradient
// and fraction 0).
template <class T>
void remapMappedPatchField(const fv::FvContext& ctx, fv::VolField<T>& f, const NonConformalPatchFaceMap& m) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(m.patch)];
    fv::PatchField<T>& pf = f.patchField(m.patch);
    if (pf.size() != p.size || p.size == 0 || pf.coupled() || pf.isEmpty()) return;
    Array<T> nextTo(p.size);
    {
        const fv::FvView v = ctx.view();
        const T* in = f.internal().data();
        T* o = nextTo.data();
        const label s0 = p.start;
        parallel_for(p.size, VELA_LAMBDA(label i) { o[i] = in[v.m.owner[s0 + i]]; });
    }
    const std::vector<T> cell = nextTo.toHost();
    // (only this patch's part of the boundary values moves to the host)
    const auto b0 = static_cast<std::size_t>(p.start - ctx.nInternalFaces());
    const std::size_t bytes = sizeof(T) * static_cast<std::size_t>(p.size);
    std::vector<T> old(static_cast<std::size_t>(p.size));
    mem::copyBackendToHost(old.data(), f.boundary().data() + b0, bytes);
    std::vector<T> b(old);
    const bool zero = pf.type() == "movingMappedWallVelocity" || pf.type() == "noSlip";
    const auto fallback = [&](label k) { return zero ? T{} : cell[static_cast<std::size_t>(k)]; };
    for (label k = 0; k < m.nFaces; ++k) b[static_cast<std::size_t>(k)] = m(old.data(), k, fallback(k));
    mem::copyHostToBackend(f.boundary().data() + b0, b.data(), bytes);
    if (auto* mx = dynamic_cast<fv::MixedPatchField<T>*>(&pf)) {
        const auto remap = [&](auto& a, auto orElse) {
            if (a.size() != p.size) return;
            auto h = a.toHost();
            const auto o = h;
            for (label k = 0; k < m.nFaces; ++k) h[static_cast<std::size_t>(k)] = m(o.data(), k, orElse(k));
            a.assign(h);
        };
        // (the state the condition has: a fixed value's fraction stays 1)
        using K = typename fv::MixedPatchField<T>::Kind;
        const K kind = mx->kind();
        if (kind == K::mixed || kind == K::fixedValue) remap(mx->refValue(), fallback);
        if (kind == K::mixed || kind == K::fixedGradient) remap(mx->refGrad(), [](label) { return T{}; });
        if (kind == K::mixed) remap(mx->valueFraction(), [](label) { return scalar(0); });
    }
    f.touch();
}
}  // namespace

void remapNonConformalMappedPatchFields(const fv::FvContext& ctx, const NonConformalStitchLayout& before,
                                        const NonConformalStitchLayout& after,
                                        const std::vector<fv::volScalarField*>& more) {
    const std::vector<NonConformalPatchFaceMap> maps = nonConformalMappedPatchMaps(before, after);
    if (maps.empty()) return;
    // (the registry holds the solver's own, non-const fields). A field
    // registered under two names (nut is also "turbulence:nut") or passed
    // in more as well is remapped once: a second remap would move its
    // already-remapped values again.
    std::set<const void*> done;
    for (const auto& [name, f] : ctx.registry().scalarFields())
        if (done.insert(f).second)
            for (const auto& m : maps) remapMappedPatchField(ctx, const_cast<fv::VolField<scalar>&>(*f), m);
    for (const auto& [name, f] : ctx.registry().vectorFields())
        if (done.insert(f).second)
            for (const auto& m : maps) remapMappedPatchField(ctx, const_cast<fv::VolField<Vec3>&>(*f), m);
    for (fv::volScalarField* f : more)
        if (done.insert(f).second)
            for (const auto& m : maps) remapMappedPatchField(ctx, *f, m);
}

void IncompressibleSolver::createMeshMotion(double t0) {
    motion_ = setup_.engineMesh ? fv::MeshMotion::Engine(case_.dir())
                                : fv::MeshMotion::New(case_.dir(), *polyMesh_, case_.meshExtras(), setup_.region);
    if (!motion_) return;
    // foamMultiRun regions: one mover; of the topology changers only
    // meshToMesh (the multi-region solver is rebuilt at a swap).
    if (!setup_.region.empty() && (motion_->multi() || motion_->list()))
        io::refuse("dynamicMesh",
                   "region " + setup_.region + ": moving region meshes with more than one mover are not supported yet");
    if (!setup_.region.empty() && motion_->topoChanger())
        io::refuse("dynamicMesh", "region " + setup_.region +
                                      ": a topoChanger other than meshToMesh in a foamMultiRun region is not "
                                      "supported yet");
    if (motion_->overset() != setup_.overset) {
        io::refuse("dynamicMesh", motion_->overset()
                                      ? "constant/dynamicMeshDict: dynamicOversetFvMesh needs an overset solver "
                                        "(overPimpleDyMFoam)"
                                      : "overPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    movedMesh_ = std::make_unique<PolyMesh>(*polyMesh_);
    meshPoints0_ = polyMesh_->points;
    if (motion_->amiTopoChanger()) {
        createAmiTopology();
        if (io::caseOverlay() && amiTopo_) {
            // Rebuilt after the split: the overlay mesh is at the current points.
            polyMesh_ = movedMesh_.get();
            if (ctx_) ctx_->registry().setPolyMesh(polyMesh_);
            return;
        }
        if (amiTopo_ && t0 != 0)
            io::refuse("dynamicMesh", "restarting a dynamicMotionSolverFvMeshAMI run is not supported yet");
    }
    if (motion_->topoChanger()) {
        createLayerTopology();
        if (io::caseOverlay()) {
            // Rebuilt after a topology change: the overlay mesh is at the
            // current points.
            polyMesh_ = movedMesh_.get();
            if (ctx_) ctx_->registry().setPolyMesh(polyMesh_);
            return;
        }
    }
    if (io::caseOverlay() && motion_->refining()) {
        // Rebuilt after a refinement: the overlay mesh is at the current
        // points; createRefinement() sets the initial points.
        polyMesh_ = movedMesh_.get();
        if (ctx_) ctx_->registry().setPolyMesh(polyMesh_);
        return;
    }
    if (t0 != 0 && !io::caseOverlay()) {
        // A restart (not a solver rebuilt after a refinement, which starts
        // from the current points): the points written at the start time (as OpenFOAM
        // reads them), else, for a solid-body motion, constant/polyMesh's.
        const std::string f = case_.dataDir() + "/" + startTimeName_ + "/polyMesh/points";
        if (io::fileExists(f)) {
            movedMesh_->points = io::readPoints(f);
            if (movedMesh_->points.size() != polyMesh_->points.size()) {
                throw std::runtime_error(f + ": " + std::to_string(movedMesh_->points.size()) +
                                         " points, the mesh has " + std::to_string(polyMesh_->points.size()));
            }
        } else if (motion_->solidBody()) {
            // v1912 reads the mesh of constant/polyMesh: the first move
            // jumps to the motion's points at the first new time.
        } else if (setup_.engineMesh || motion_->solver() == "multiValveEngine") {
            // An engine case starting at a non-zero (crank-angle) time from
            // the mesh in constant/polyMesh, as OpenFOAM reads it (the
            // multiValveEngine mover moves the current points).
        } else {
            io::refuse("dynamicMesh", "restarting a " + motion_->solver() + " mesh-motion run needs " + f);
        }
        // OpenFOAM 13/14 (points0MotionSolver): the initial points as the
        // run wrote them at the start time (<time>/points0), else the
        // mesh's points. They differ from constant/polyMesh's once the mesh
        // changed topology (a restart from a refined mesh, read here also
        // when the refiner is no longer in dynamicMeshDict).
        // (A mover with the refiner reads them in createRefinement.)
        const std::string p0 = case_.dataDir() + "/" + startTimeName_ + "/points0";
        if (io::foundationDialect() && !motion_->refiner() && io::fileExists(p0) &&
            io::fileExists(case_.dataDir() + "/" + startTimeName_ + "/polyMesh/faces")) {
            const io::FieldData fd = io::readField(
                p0, nullptr, nullptr, static_cast<long long>(polyMesh_->points.size()), case_.parseOptions());
            const std::vector<double> v = fd.internalValues(polyMesh_->points.size());
            std::vector<Vec3> q(polyMesh_->points.size());
            for (std::size_t k = 0; k < q.size(); ++k)
                q[k] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            meshPoints0_ = q;
            motion_->setPoints0(q);
        } else if (io::foundationDialect() && !motion_->refiner() &&
                   io::fileExists(case_.dataDir() + "/" + startTimeName_ + "/polyMesh/faces") &&
                   io::fileExists(case_.dataDir() + "/constant/polyMesh/points") &&
                   io::readPoints(case_.dataDir() + "/constant/polyMesh/points").size() != polyMesh_->points.size()) {
            // OpenFOAM 13/14 then take constant/polyMesh/points, which do
            // not fit a mesh whose topology changed, and stop.
            io::refuse("dynamicMesh", "restarting a " + motion_->solver() + " mesh-motion run from " + startTimeName_ +
                                          "/polyMesh (a changed topology) needs " + p0 +
                                          " (OpenFOAM writes it after each topology change)");
        }
    }
    polyMesh_ = movedMesh_.get();
    if (ctx_) ctx_->registry().setPolyMesh(polyMesh_);
}

void IncompressibleSolver::setupMeshMotion() {
    if (!meshDynamic()) return;
    checkMovingNonConformalCouples();
    // fvMeshStitcher::postUnconformVolFields: the nonConformalError patches
    // of an original patch whose velocity is a moving wall take
    // movingWallSlipVelocity.
    for (label i = 0; i < U_->nPatches(); ++i) {
        const Patch& p = ctx_->patches()[i];
        if (p.type != "nonConformalError" || !p.coupling.stitchMoving) continue;
        for (label j = 0; j < U_->nPatches(); ++j)
            if (ctx_->patches()[j].name == p.coupling.originalPatch && movingWallVelocity(U_->patchField(j))) {
                fv::PatchFieldSpec<Vec3> spec;
                spec.type = "movingWallSlipVelocity";
                spec.fieldName = U_->name();
                U_->setPatchField(i, std::make_unique<fv::MovingWallSlipVelocityPatchField>(*ctx_, i, spec));
            }
    }
    mesh_->allowCrankNicolsonMotion(crankNicolsonOnMovingMesh());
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
                if (interfaceTracking_->solubleSurfactant()) setupBulkSurfactant();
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
    // A restart: the mesh flux written at the start time.
    if (case_.hasField("meshPhi", startTimeName_)) {
        const fv::surfaceScalarField m = makeSurfaceField(*ctx_, case_.readField("meshPhi", startTimeName_));
        meshPhi_.assign(m.values().toHost());
    }
    // fvc::meshPhi(U) follows ddt(U)'s scheme: Crank-Nicolson averages it.
    {
        // (Solvers that never solve U, uncoupledKinematicParcelDyMFoam,
        // need no ddt(U) scheme.)
        meshPhiPsi_ = -1;
        if (crankNicolsonOnMovingMesh()) {
            const fv::DdtScheme ds = schemes_.ddt("ddt(" + U_->name() + ")");
            if (ds.kind == fv::DdtScheme::Kind::CrankNicolson) meshPhiPsi_ = ds.psi;
        }
        meshPhiOld_ = meshPhi_.clone();
        meshPhiCNStart_ = meshPhiCNHold_ = -1;
        meshPhiCNExists_ = false;
        meshPhiOldSeen_ = false;
        // A restart: meshPhiCN_0 is read as a DDt0Field (full off-centring
        // at once, not advanced in the start step).
        if (crankNicolsonMeshPhi() && case_.hasField("meshPhiCN_0", startTimeName_)) {
            meshPhiCN0_ = makeSurfaceField(*ctx_, case_.readField("meshPhiCN_0", startTimeName_)).values().clone();
            meshPhiCNHold_ = time_->timeIndex();
            meshPhiCNStart_ = meshPhiCNHold_ - 2;
            meshPhiCNExists_ = true;
            // OpenFOAM 13/14 read meshPhi without an old level: the first
            // evaluation after the restart takes the moved mesh's flux as
            // the old one, as after creation.
            meshPhiOldSeen_ = !io::foundationDialect();
        }
    }
    // createUfIfPresent.H: Uf from the file, else interpolate(U). (The
    // compressible solvers create rhoUf themselves.)
    Uf_ = Array<Vec3>(ctx_->nFaces());
    if (momentumUf_) {
        // filled by the solver
    } else if (case_.hasField(setup_.ufName, startTimeName_)) {
        Uf_.assign(readSurfaceVectorValues(*ctx_, case_.readField(setup_.ufName, startTimeName_)));
    } else {
        const fv::FvView v = ctx_->view();
        const auto Ui = fv::fvc::interpolateDefault(*U_);
        const Vec3* ui = Ui.values().data();
        Vec3* uf = Uf_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? ui[f] : Vec3{}; });
    }
    UfOld_ = Uf_.clone();
    // A Crank-Nicolson restart: Uf_0 (written once Uf keeps an old-old
    // level) and V0 (fvMesh reads it and creates V00 as a copy at once).
    if (crankNicolsonMeshPhi() && case_.hasField("meshPhiCN_0", startTimeName_)) {
        if (!momentumUf_ && case_.hasField("Uf_0", startTimeName_)) {
            UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf_0", startTimeName_)));
            nOldUf_ = 1;
        }
        // (OpenFOAM 13/14: Vc0; earlier Vela writes of their cases: V0)
        std::string vf = case_.dataDir() + "/" + startTimeName_ + "/" + io::restartFileName("V0");
        if (!io::fileExists(vf)) vf = case_.dataDir() + "/" + startTimeName_ + "/V0";
        if (io::fileExists(vf)) {
            const io::Dictionary d = io::readDictionary(vf);
            const std::vector<double> v0 = io::readPatchEntry(d, "value", 1, static_cast<std::size_t>(ctx_->nCells()));
            mesh_->presetOldVolumes(std::vector<scalar>(v0.begin(), v0.end()));
            mesh_->requestV00();
        }
    }
    // A restart of a backward run: OpenFOAM writes the previous levels of
    // U and Uf (U_0, Uf_0) and the volumes before the last move (V0), which
    // become the old-old levels of the first step.
    if (ctx_->backwardOnMovingMesh() && schemes_.ddt("ddt(U)").kind == fv::DdtScheme::Kind::backward &&
        case_.hasField("U_0", startTimeName_)) {
        fv::volVectorField U0 = makeVolField<Vec3>(*ctx_, case_.readField("U_0", startTimeName_));
        // The free-surface velocity condition is read with a zero gradient
        // (v1912 freeSurfaceVelocity: value = the cell value), whatever
        // gradient U_0 holds: Vela's own U_0 holds U's (cellMotionU was
        // 9e-3 off after a restart of contactAngleCavity from Vela's files).
        for (label i = 0; i < U0.nPatches(); ++i) {
            auto* up = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U0.patchField(i));
            if (!up || up->type() != "freeSurfaceVelocity") continue;
            up->refGrad().assign(std::vector<Vec3>(static_cast<std::size_t>(up->size()), Vec3{}));
        }
        U0.evaluateBoundaries();
        U_->presetOldTime(U0.internal(), U0.boundary());
        UoldB_ = U0.boundary().clone();
        if (case_.hasField("Uf_0", startTimeName_)) {
            UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("Uf_0", startTimeName_)));
            nOldUf_ = 1;
        }
        // (OpenFOAM 13/14: Vc0; earlier Vela writes of their cases: V0)
        std::string vf = case_.dataDir() + "/" + startTimeName_ + "/" + io::restartFileName("V0");
        if (!io::fileExists(vf)) vf = case_.dataDir() + "/" + startTimeName_ + "/V0";
        if (io::fileExists(vf)) {
            const io::Dictionary d = io::readDictionary(vf);
            const std::vector<double> v0 = io::readPatchEntry(d, "value", 1, static_cast<std::size_t>(ctx_->nCells()));
            mesh_->presetOldVolumes(std::vector<scalar>(v0.begin(), v0.end()));
        }
    }
}

bool IncompressibleSolver::velocityHasOldOld() const { return U_->nOldTimes() >= 2; }

const Array<scalar>& IncompressibleSolver::ddtMeshPhi(long long timeIndex) {
    // backward: (1 + c) meshPhi - c meshPhi.oldTime() from the second step
    if (!crankNicolsonMeshPhi()) return meshPhiBackward_ ? meshPhiDdt_ : meshPhi_;
    const label nf = ctx_->nFaces();
    const long long ti = timeIndex >= 0 ? timeIndex : time_->timeIndex();
    const scalar oc = meshPhiPsi_;
    if (!meshPhiCNExists_ || meshPhiCN0_.size() != nf) {
        // Created now (zero, stamped with this time index): not evaluated
        // in this time step.
        meshPhiCNStart_ = meshPhiCNHold_ = ti;
        meshPhiCNExists_ = true;
        meshPhiCN0_ = Array<scalar>(nf);
        scalar* m0 = meshPhiCN0_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { m0[f] = 0; });
    } else if (ti != meshPhiCNHold_) {
        // meshPhiCN_0 = coef0 meshPhi.oldTime() - ocCoeff meshPhiCN_0;
        // OpenFOAM 13 and v2412 once per step (the assignment, or v2412's
        // evaluate(), updates the field's time index), v1912 at every call.
        if (io::foundationDialect() || io::esiSince(2012)) meshPhiCNHold_ = ti;
        const scalar c0 = ti > meshPhiCNStart_ + 1 ? 1 + oc : scalar(1);
        scalar* m0 = meshPhiCN0_.data();
        // OpenFOAM 13 keeps meshPhi's old level only once it has been asked
        // for: the first evaluation (the step after creation) creates it as
        // a copy of the current mesh flux. v1912 stores it at every move.
        const bool lazyOld = io::foundationDialect() && !meshPhiOldSeen_;
        meshPhiOldSeen_ = true;
        const scalar* po = lazyOld ? meshPhi_.data() : meshPhiOld_.data();
        parallel_for(nf, VELA_LAMBDA(label f) { m0[f] = c0 * po[f] - oc * m0[f]; });
    }
    // coef meshPhi - ocCoeff meshPhiCN_0
    const scalar c = ti > meshPhiCNStart_ ? 1 + oc : scalar(1);
    if (meshPhiCN_.size() != nf) meshPhiCN_ = Array<scalar>(nf);
    scalar* r = meshPhiCN_.data();
    const scalar* m = meshPhi_.data();
    const scalar* m0 = meshPhiCN0_.data();
    parallel_for(nf, VELA_LAMBDA(label f) { r[f] = c * m[f] - oc * m0[f]; });
    return meshPhiCN_;
}

void IncompressibleSolver::restartFixedValueFluxes() {
    // OpenFOAM's initial CorrectPhi on a restart of a moving mesh (meshPhi
    // read, so mesh.changing()) starts with correctUphiBCs: each patch that
    // fixes U is evaluated (a movingWallVelocity wall, with the old points
    // the current ones, takes the normal mesh-flux velocity) and its flux
    // set to U & Sf. Without correctPhi that flux is the one the first
    // alpha solve sees.
    if (!meshMoving() || !case_.hasField("meshPhi", startTimeName_)) return;
    if (std::getenv("VELA_RESTART_WALL_FLUX") != nullptr) return;
    // OpenFOAM 13/14 mark the mesh as moving only at its first motion, so
    // their initial correctUphiBCs changes nothing (control:
    // VELA_FOUNDATION_RESTART_WALL_FLUX=1 sets the fluxes as v2412 does).
    if (io::foundationDialect() && !std::getenv("VELA_FOUNDATION_RESTART_WALL_FLUX")) return;
    const fv::surfaceScalarField mp = makeSurfaceField(*ctx_, case_.readField("meshPhi", startTimeName_));
    const std::vector<scalar> mph = mp.values().toHost();
    const std::vector<Vec3> Ub = U_->boundary().toHost();
    std::vector<scalar> ph = phi_->values().toHost();
    bool any = false;
    for (label i = 0; i < U_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U_->patchField(i);
        if (pf.isEmpty() || pf.coupled() || !pf.fixesValue() || pf.size() == 0) continue;
        any = true;
        const label s0 = pf.start(), n = pf.size(), b0 = pf.boundaryStart();
        const std::vector<Vec3> Sf = mesh_->faceAreasAt(s0, n);
        const bool moving = movingWallVelocity(pf);
        for (label k = 0; k < n; ++k) {
            const Vec3& S = Sf[static_cast<std::size_t>(k)];
            const std::size_t f = static_cast<std::size_t>(s0 + k);
            if (moving) {
                const scalar magSf = mag(S);
                ph[f] = mph[f] * magSf / (magSf + kVSmallMotion);
            } else {
                ph[f] = dot(Ub[static_cast<std::size_t>(b0 + k)], S);
            }
        }
    }
    if (any) phi_->values().assign(ph);
}

void IncompressibleSolver::restartMovingWalls() {
    // A restart of a moving mesh (meshPhi read, so the mesh is moving and
    // changing from the start): interFoam's initial CorrectPhi evaluates
    // the patches that fix U (correctUphiBCs). The old points are the
    // points then, so movingWallVelocity takes only the normal mesh-flux
    // velocity. Those values are what the first step's body forces see.
    if (!meshMoving() || !case_.hasField("meshPhi", startTimeName_)) return;
    // OpenFOAM 13/14 mark the mesh as moving only at its first motion: the
    // initial correctUphiBCs changes nothing and the walls keep the values
    // read (control: VELA_FOUNDATION_RESTART_WALL_FLUX=1, as v2412).
    if (io::foundationDialect() && !std::getenv("VELA_FOUNDATION_RESTART_WALL_FLUX")) return;
    if (updateMovingWallVelocity(true)) U_->correctFixedValueBoundaries();
}

namespace {
// OpenFOAM's face::centre (v1912 and v2412): a triangle's vertex mean
// (1/3)(a+b+c); otherwise the fan triangles about the vertex average,
// weighted by twice their areas |(p - c) x (next - c)|.
Vec3 faceCentreFaceForm(const std::vector<Vec3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return (scalar(1) / scalar(3)) * (p[0] + p[1] + p[2]);
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    c /= scalar(n);
    scalar sumA = 0;
    Vec3 sumAc{0, 0, 0};
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3& a = p[k];
        const Vec3& b = p[(k + 1) % n];
        const Vec3 ttc = a + b + c;
        const scalar ta = mag(cross(a - c, b - c));
        sumA += ta;
        sumAc += ta * ttc;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3) * sumA) : c;
}
}  // namespace

// movingWallVelocity: Up = (Cf - Cf0)/deltaT with its normal component
// replaced by the mesh flux's, Un = meshPhi/|Sf| (fvc::meshPhi(U), one call
// per patch). atRest: the old face centres are the current ones (Up = Un n).
bool IncompressibleSolver::updateMovingWallVelocity(bool atRest, fv::volVectorField* field) {
    const double dt = time_->deltaT();
    fv::volVectorField& U = field ? *field : *U_;
    bool any = false;
    for (label i = 0; i < U.nPatches(); ++i) {
        // movingWallSlipVelocity (OpenFOAM Foundation): refValue = n Un.
        if (auto* ws = dynamic_cast<fv::MovingWallSlipVelocityPatchField*>(&U.patchField(i))) {
            any = true;
            // (the patch's faces alone from the device)
            const label s0 = ws->start(), n = ws->size();
            const std::vector<Vec3> Sf = mesh_->faceAreasAt(s0, n);
            std::vector<scalar> mph(static_cast<std::size_t>(n));
            if (n > 0)
                mem::copyBackendToHost(mph.data(), ddtMeshPhi().data() + s0,
                                       sizeof(scalar) * static_cast<std::size_t>(n));
            std::vector<Vec3> nUn(static_cast<std::size_t>(n));
            for (label k = 0; k < n; ++k) {
                const scalar magSf = mag(Sf[static_cast<std::size_t>(k)]);
                nUn[k] = Sf[static_cast<std::size_t>(k)] / magSf *
                         (mph[static_cast<std::size_t>(k)] / (magSf + kVSmallMotion));
            }
            ws->setNormalVelocity(nUn);
            continue;
        }
        auto* mp = dynamic_cast<fv::MixedPatchField<Vec3>*>(&U.patchField(i));
        if (mp && mp->type() == "movingMappedWallVelocity") {
            // OpenFOAM 13 movingMappedWallVelocity: the neighbour region's
            // face velocity with its normal part replaced by this mesh's
            // (Un = meshPhi/|Sf|), when the neighbour region moves.
            any = true;
            const Patch& p = ctx_->patches()[static_cast<std::size_t>(i)];
            const MeshGeometry& g = mesh_->hostGeometry();
            if (!mappedWallVelocity_ || !g.stitch || p.type != "nonConformalMappedWall")
                io::refuse("movingMappedWallVelocity", "patch " + p.name +
                                                           ": supported on nonConformalMappedWall patches of "
                                                           "foamMultiRun regions");
            std::vector<Vec3> Up;
            if (!mappedWallVelocity_(p.coupling.neighbourRegion, g.stitch->nbrPolyFaces[static_cast<std::size_t>(i)],
                                     dt, Up))
                continue;
            const std::vector<scalar> mph = ddtMeshPhi().toHost();
            std::vector<Vec3> v(static_cast<std::size_t>(mp->size()));
            for (label k = 0; k < mp->size(); ++k) {
                const label f = mp->start() + k;
                const scalar magSf = mag(g.faceAreas[f]);
                const Vec3 n = g.faceAreas[f] / std::max(magSf, scalar(1e-300));
                const scalar Un = mph[f] / (magSf + kVSmallMotion);
                const Vec3 u = k < static_cast<label>(Up.size()) ? Up[static_cast<std::size_t>(k)] : Vec3{};
                v[static_cast<std::size_t>(k)] = u + n * (Un - dot(n, u));
            }
            mp->refValue().assign(v);
            continue;
        }
        // OpenFOAM 13 noSlip on a moving mesh: n Un, the mesh-flux velocity
        // normal to the wall (v1912: zero).
        const bool noSlip = mp && io::foundationDialect() && mp->type() == "noSlip";
        if (!mp || (mp->type() != "movingWallVelocity" && !noSlip)) continue;
        any = true;
        if (mp->size() == 0) continue;
        // The old centres as OpenFOAM's face::centre of the step-start
        // points (its arithmetic differs in rounding from the mesh face
        // centres, so a mesh at rest gets a round-off wall velocity, as
        // OpenFOAM's). v1912 does the same, but there a round-off wall
        // flux on a closed domain needs OpenFOAM's round-off point motion
        // too (its rigid-body transform; adjustPhi divides by the total
        // flux), which Vela does not reproduce: v1912 runs keep the mesh
        // face centres. The rest on the device, where the moved mesh's
        // geometry is (the same arithmetic as the host's, bit for bit).
        // ESI's movingWallVelocity has had this form since v2006 (v2206 and
        // v2212 give v2412's answer).
        const label n = mp->size();
        const bool faceForm = io::esiSince(2006);
        Array<Vec3> oldFc;
        if (faceForm) oldFc = Array<Vec3>(n);
        if (faceForm && !atRest) {
            std::vector<Vec3> h(static_cast<std::size_t>(n));
            const std::vector<label>& pf = mesh_->polyFaces();
            const PolyMesh& pm = *movedMesh_;
            std::vector<Vec3> fp;
            for (label k = 0; k < n; ++k) {
                const label f = pf[static_cast<std::size_t>(mp->start() + k)];
                fp.clear();
                for (label j = pm.faceOffsets[f]; j < pm.faceOffsets[f + 1]; ++j)
                    fp.push_back(stepStartPoints_[static_cast<std::size_t>(pm.faceVertices[j])]);
                h[static_cast<std::size_t>(k)] = faceCentreFaceForm(fp);
            }
            oldFc.assign(h);
        }
        const FvMeshView v = mesh_->view();
        Array<Vec3>& up = mp->refValue();
        const Vec3* cf0 = faceForm ? oldFc.data() : mesh_->oldFaceCentresDevice().data() + mp->start();
        movingWallVelocity(v.Cf, cf0, v.Sf, ddtMeshPhi().data(), mp->start(), n, static_cast<scalar>(dt),
                           atRest || noSlip, up.data());
        if (!atRest && !noSlip && stitchedOriginalPatch(i)) stitchedWallVelocity(i, dt, up);
    }
    return any;
}

// Whether patch i is the original patch of a non-conformal couple that is
// stitched again after each move.
bool IncompressibleSolver::stitchedOriginalPatch(label i) const {
    const auto& patches = ctx_->patches();
    const std::string& name = patches[static_cast<std::size_t>(i)].name;
    for (const Patch& p : patches)
        if ((p.type == "nonConformalCyclic" || p.type == "nonConformalMappedWall") && p.coupling.stitchMoving &&
            p.coupling.originalPatch == name)
            return true;
    return false;
}

// OpenFOAM 13 movingWallVelocity on a stitched original patch: the wall
// motion Up comes from the POLY face centres (polyPatch::faceCentres() and
// face::centre(oldPoints)), not the stitched remainder's centre; only the
// normal and the mesh flux are the stitched face's.
void IncompressibleSolver::stitchedWallVelocity(label i, double dt, Array<Vec3>& up) {
    const Patch& patch = ctx_->patches()[static_cast<std::size_t>(i)];
    // (the patch's faces alone from the device)
    const std::vector<Vec3> Sf = mesh_->faceAreasAt(patch.start, patch.size);
    std::vector<scalar> mph(static_cast<std::size_t>(patch.size));
    if (patch.size > 0)
        mem::copyBackendToHost(mph.data(), ddtMeshPhi().data() + patch.start,
                               sizeof(scalar) * static_cast<std::size_t>(patch.size));
    const std::vector<label>& polyFace = mesh_->polyFaces();
    const PolyMesh& pm = *movedMesh_;
    const bool foundation = foundationGeometry();
    std::vector<Vec3> u(static_cast<std::size_t>(patch.size));
    for (label k = 0; k < patch.size; ++k) {
        const label f = patch.start + k;
        const label pf = polyFace[static_cast<std::size_t>(f)];
        Vec3 c1, c0, a;
        geom::faceCentreAndArea(pm.face(pf), pm.faceSize(pf), pm.points.data(), foundation, c1, a);
        geom::faceCentreAndArea(pm.face(pf), pm.faceSize(pf), stepStartPoints_.data(), foundation, c0, a);
        const Vec3 Uc = (c1 - c0) / static_cast<scalar>(dt);
        const scalar magSf = mag(Sf[static_cast<std::size_t>(k)]);
        const Vec3 nf = Sf[static_cast<std::size_t>(k)] / magSf;
        const scalar Un = mph[static_cast<std::size_t>(k)] / (magSf + kVSmallMotion);
        u[static_cast<std::size_t>(k)] = Uc + nf * (Un - dot(nf, Uc));
    }
    up.assign(u);
}

void IncompressibleSolver::makeRelative(fv::surfaceScalarField& phi, scalar sign) {
    // fvc::makeRelative(phi, U): the mesh flux fvc::meshPhi(U) of ddt(U)'s
    // scheme (Crank-Nicolson's running average, backward's c meshPhi - c00
    // meshPhi.oldTime(), or meshPhi itself).
    const scalar* m =
        crankNicolsonMeshPhi() ? ddtMeshPhi().data() : (meshPhiBackward_ ? meshPhiDdt_.data() : meshPhi_.data());
    scalar* ph = phi.values().data();
    parallel_for(phi.values().size(), VELA_LAMBDA(label f) { ph[f] -= sign * m[f]; });
}

namespace fs = std::filesystem;

// OpenFOAM 13 generates the zones of moveUpdate generators again after
// every mesh motion (zonesGenerator::movePoints). The zones' users here
// keep the zones they were built with, so a run stops when a moved mesh
// would change one (a zone inside a frozen part of the mesh stays the same).
void IncompressibleSolver::checkMoveUpdateZones() {
    if (!moveUpdateZonesRead_) {
        moveUpdateZonesRead_ = true;
        if (!io::foundationDialect()) return;
        fs::path zg = fs::path(case_.dataDir()) / "constant";
        if (!case_.region().empty()) zg /= case_.region();
        zg /= "zonesGenerator";
        // (a decomposed case: the case's constant directory)
        if (!fs::exists(zg) && case_.dataDir() != case_.dir()) {
            zg = fs::path(case_.dir()) / "constant";
            if (!case_.region().empty()) zg /= case_.region();
            zg /= "zonesGenerator";
        }
        if (!fs::exists(zg)) return;
        io::ParseOptions zpo;
        zpo.caseDir = case_.dataDir();
        auto d = std::make_shared<io::Dictionary>(io::readDictionary(zg.string(), zpo));
        for (const io::Entry* e : d->entries())
            if (e->isDict() && e->dict().getOrDefault<bool>("moveUpdate", false)) moveUpdateZones_ = d;
    }
    if (!moveUpdateZones_) return;
    const std::vector<std::string> changed =
        utilities::changedMoveUpdateZones(*movedMesh_, case_.meshExtras(), *moveUpdateZones_, case_.dataDir());
    if (!changed.empty())
        io::refuse("zonesGenerator", "zone " + changed.front() +
                                         " (moveUpdate yes) changes with the mesh motion: zones that follow a "
                                         "moving mesh are not supported yet");
}

// The services the motion solvers use: linear solvers, logging (off for
// a solve whose result is not the step's motion), the function-object host
// and the patch forces of sixDoFRigidBodyDisplacement conditions.
MotionSolveServices IncompressibleSolver::motionServices(bool logSolves) {
    MotionSolveServices services;
    services.solver = [this](const std::string& name) -> linalg::LinearSolver& { return linearSolver(name); };
    services.log = [this, logSolves](const std::vector<linalg::SolverPerformance>& perf) {
        if (logSolves) logSolve(perf, false);
    };
    services.host = &functionObjectHost();
    services.deltaT0 = time_->deltaT0();
    services.gravity = gravityRead_ ? &g_ : nullptr;
    services.patchForce = [this](label patch, const std::string& rhoName, double rhoInf, const Vec3& cofR, Vec3& F,
                                 Vec3& M) {
        std::unique_ptr<functionObjects::PatchForces>& pf = bcForces_[patch];
        if (!pf) {
            if (!compressible_ && rhoName != "rhoInf" && !forceDensityField()) {
                throw std::runtime_error("sixDoFRigidBodyDisplacement rho " + rhoName +
                                         ": this solver has no density field; set \"rho rhoInf;\" and rhoInf");
            }
            pf =
                std::make_unique<functionObjects::PatchForces>(functionObjectHost(), std::vector<label>{patch}, rhoName,
                                                               static_cast<scalar>(rhoInf), forceDensityField());
        }
        pf->compute(cofR, F, M);
    };
    return services;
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
        ++movesThisRun_;
    }
    const std::vector<Vec3> oldPoints = ctx_->overset() ? movedMesh_->points : std::vector<Vec3>{};
    MotionSolveServices services = motionServices(true);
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
                if (auto* dl = dynamic_cast<fv::DrivenLinearMotion*>(part->function()); dl) {
                    if (!dl->displacementName().empty()) {
                        const auto it = publishedDisplacements_.find(dl->displacementName());
                        dl->setDisplacement(it == publishedDisplacements_.end() ? Vec3{} : it->second);
                    } else if (newStep) {
                        const auto it = publishedVelocities_.find(dl->velocityName());
                        dl->advance(it == publishedVelocities_.end() ? Vec3{} : it->second, dt);
                    }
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
            interfaceTracking_->setSurfaceMotion(*movedMesh_, phi_->values().toHost(), dt, c, newStep,
                                                 *laplacianMotion_);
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
    // OpenFOAM 13 non-conformal couples are stitched again on the moved
    // points: the stitched faces' layout before the move, for the face
    // fields mapped across the new stitch.
    const NonConformalStitchLayout stitchBefore = nonConformalStitchLayout(*mesh_);
    NonConformalStitchLayout stitchMeshPhi;
    if (decomposedCouplings_) {
        std::shared_ptr<const parallel::AmiHalo> amiHalo;
        label haloOffset = 0;
        // Decomposed non-conformal couples: the whole mesh takes every
        // processor's moved points and is stitched again.
        if (nccDecomposed_) parallel::updateDecomposedNccPoints(*nccDecomposed_, *movedMesh_);
        // The processor ghosts' faces, in slot order: a new stitch that
        // changes them (couples across processors) renumbers the slots that
        // fields hold values in; one that keeps them (couples inside each
        // processor, mapped walls) does not, and the held values stay.
        const auto processorSlotFaces = [&](label offset) {
            std::vector<label> f{offset, mesh_->nGhosts()};
            const std::vector<label>& pf = mesh_->polyFaces();
            const label first = mesh_->nPolyInternalFaces();
            for (label g = offset; g < mesh_->nGhosts(); ++g)
                f.push_back(first + g < static_cast<label>(pf.size()) ? pf[first + g] : -1);
            return f;
        };
        const std::vector<label> slotsBefore = processorSlotFaces(ctx_->processorGhostStart());
        const Couplings cp = decomposedCouplings_(*movedMesh_, &amiHalo, &haloOffset);
        mesh_->movePoints(*movedMesh_, stepStartPoints_, newStep, &cp);
        stitchMeshPhi = nonConformalStitchLayout(*mesh_);
        if (!stitchMeshPhi.empty()) {
            static const bool always = [] {
                const char* e = std::getenv("VELA_STITCH_RENUMBERS_ALWAYS");
                return e && std::string(e) == "1";
            }();
            if (always || processorSlotFaces(haloOffset) != slotsBefore) ctx_->ghostsRenumbered();
            remapStitchedFields(stitchBefore, stitchMeshPhi, dt);
        }
        ctx_->meshMoved(amiHalo);
    } else {
        mesh_->movePoints(*movedMesh_, stepStartPoints_, newStep);
        // The stitch before its error faces are resized: the new mesh flux
        // is shared out on it.
        stitchMeshPhi = nonConformalStitchLayout(*mesh_);
        if (!stitchMeshPhi.empty()) remapStitchedFields(stitchBefore, stitchMeshPhi, dt);
        ctx_->meshMoved();
    }
    if (ctx_->nGhosts() > 0) U_->refreshOldTimeGhosts();
    if (turbulence_) {
        turbulence_->setMovedPolyMesh(movedMesh_.get());
        turbulence_->meshMoved();
    }
    if (interfaceTracking_) interfaceTracking_->meshMoved(*movedMesh_, *U_, *p_, dt);
    checkMoveUpdateZones();

    // meshPhi = swept volume / deltaT (zero on empty faces).
    const fv::FvView v = ctx_->view();
    {
        const scalar rDt = scalar(1) / static_cast<scalar>(dt);
        const scalar* sv = mesh_->sweptVolumes().data();
        // fvMesh::phi().oldTime(): the mesh flux of the previous step.
        if (newStep && crankNicolsonMeshPhi()) meshPhiOld_ = meshPhi_.clone();
        scalar* m = meshPhi_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? sv[f] * rDt : scalar(0); });
        // Non-conformal couples: the swept volumes of the whole original
        // faces shared out to their stitched faces by area.
        if (!stitchMeshPhi.empty()) remapNonConformalMeshFlux(nullptr, stitchMeshPhi, meshPhi_);
        // correctMeshPhi: the corrected mesh flux of the stitch (the
        // internal faces next to the couples changed too).
        if (!stitchMeshPhi.empty() && correctedMeshPhi_.size() == v.m.nFaces) {
            const scalar* cm = correctedMeshPhi_.data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? cm[f] : scalar(0); });
        }
        // fvc::meshPhi(U): the backward scheme combines this step's and the
        // previous step's swept volumes (the written meshPhi stays the
        // swept volume / deltaT).
        // Solvers without a U equation (uncoupledKinematicParcelDyMFoam)
        // may have no ddt(U) scheme: Euler then.
        if (!ddtUKnown_) {
            ddtUKnown_ = true;
            try {
                ddtUBackward_ = schemes_.ddt("ddt(U)").kind == fv::DdtScheme::Kind::backward;
            } catch (const std::runtime_error&) {
                ddtUBackward_ = false;
            }
        }
        meshPhiBackward_ = ddtUBackward_ && velocityHasOldOld() && meshPhiPrev_.size() == meshPhi_.size();
        if (meshPhiBackward_) {
            const double dt0 = time_->deltaT0();
            const scalar c = static_cast<scalar>(1.0 + dt / (dt + dt0));
            // (backwardDdtScheme::meshPhi: coefft0_00 = dt/(dt + dt0))
            const scalar c00 = static_cast<scalar>(dt / (dt + dt0));
            if (meshPhiDdt_.size() != meshPhi_.size()) meshPhiDdt_ = Array<scalar>(ctx_->nFaces());
            // OpenFOAM 13/14 keep no old level of the mesh flux across a
            // restart (fvMesh::movePoints only shifts levels that exist):
            // the first step of a run takes the moved mesh's own flux as
            // the old one. v1912 takes the old level before each move.
            const bool lazyOld = io::foundationDialect() && movesThisRun_ < 2;
            const scalar* m0 = lazyOld ? m : meshPhiPrev_.data();
            scalar* md = meshPhiDdt_.data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { md[f] = c * m[f] - c00 * m0[f]; });
        }
    }

    // dynamicMotionSolverFvMesh::update: U.correctBoundaryConditions().
    fv::volVectorField& U = *U_;
    // (OpenFOAM 13's functions module only moves the mesh: U keeps the
    // boundary values it was read with.)
    // Overset solvers end a step with U.correctBoundaryConditions() (the
    // overset interpolation), so U's coefficients are not "updated" here.
    if (ctx_->overset()) movingWallsCNUpdated_ = false;
    const bool walls = functionsModule_         ? false
                       : crankNicolsonMeshPhi() ? refreshMovingWallsCN(true)
                                                : updateMovingWallVelocity();
    if (!stitchMeshPhi.empty()) stitchedFaceVelocity(nonConformalStitchLayout(*mesh_), newStep);
    // correctUphiBCs: the patches that fix U are evaluated on the moved mesh
    // (the others when U is next corrected). The update looks up the field
    // named "U" only: a velocity named otherwise (DPMFoam's U.air) keeps
    // its boundary values until it is next corrected.
    if (walls && !correctPhi && !moveKeepsUBoundary_ && U.name() == "U") U.correctFixedValueBoundaries();
    if (amiTopo_) {
        // dynamicMotionSolverFvMeshAMI::update: U.correctBoundaryConditions(),
        // Uf = fvc::interpolate(U).
        U.correctBoundaryConditions();
        const auto Ui = fv::fvc::interpolateDefault(U);
        const Vec3* ui = Ui.values().data();
        Vec3* uf = Uf_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? ui[f] : Vec3{}; });
    }

    if (correctPhi) {
        // phi = Sf & Uf: the absolute flux through the moved faces.
        const Vec3* uf = Uf_.data();
        scalar* ph = phi_->values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
        // correctUphiBCs (inside CorrectPhi): the patches that fix U are
        // evaluated with this absolute flux (their coefficients updated
        // again).
        if (correctPhiRuns()) {
            refreshMovingWallsCN(true);
            U.correctFixedValueBoundaries();
        }
        // OpenFOAM 13/14 with MRF zones: the MRFnoSlip walls hold the zone's
        // Omega x r, and the corrected flux is made relative to the zones
        // before the mesh motion (motionCorrector).
        if (foundationDynamicMrfMotion()) mrf_->correctBoundaryVelocity(U);
        correctPhiAfterMotion();
        if (foundationDynamicMrfMotion()) mrf_->makeRelative(*phi_);
        makeFluxRelative(*phi_);
    }
}

// sixDoFRigidBodyMotion, rigidBodyMotion: the bodies move under the fluid
// force and moment on their patches (from the fields at the start of the
// step), their weight and their restraints; the mesh points follow them.
// interfaceTrackingFvMesh with a soluble surfactant (v1912
// solveBulkSurfactant.H): C is solved at each mesh update, before the
// surface concentration, with the free-surface flux of adsorption and
// desorption as the gradient of its fixedGradient condition. At the first
// step of a run that starts afresh C is set to bulkConc.
void IncompressibleSolver::setupBulkSurfactant() {
    if (!case_.hasField("C", startTimeName_))
        throw std::runtime_error(startTimeName_ + "/C not found (the bulk surfactant concentration)");
    surfactantCData_ = case_.readField("C", startTimeName_);
    surfactantC_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*ctx_, surfactantCData_));
    const label pi = interfaceTracking_->patch();
    auto* cp = dynamic_cast<fv::MixedPatchField<scalar>*>(&surfactantC_->patchField(pi));
    if (!cp || cp->kind() != fv::MixedPatchField<scalar>::Kind::fixedGradient)
        io::refuse("interfaceTracking", "C on the free-surface patch must be fixedGradient (soluble surfactant)");
    const bool fresh = !io::fileExists(case_.dataDir() + "/" + startTimeName_ + "/uniform/time");
    auto patchValues = [this, cp, fresh]() {
        fv::volScalarField& C = *surfactantC_;
        if (surfactantCIndex_ != time_->timeIndex()) {
            if (surfactantCIndex_ < 0 && fresh) {
                C.internal().assign(
                    std::vector<scalar>(static_cast<std::size_t>(C.internal().size()), interfaceTracking_->bulkConc()));
                C.correctBoundaryConditions();
            }
            C.storeOldTime();
            surfactantCIndex_ = time_->timeIndex();
        }
        const std::vector<scalar> b = C.boundary().toHost();
        const std::size_t b0 = static_cast<std::size_t>(cp->boundaryStart());
        return std::vector<scalar>(b.begin() + static_cast<std::ptrdiff_t>(b0),
                                   b.begin() + static_cast<std::ptrdiff_t>(b0 + static_cast<std::size_t>(cp->size())));
    };
    auto solve = [this, cp, patchValues](const std::vector<scalar>& gradient) {
        fv::volScalarField& C = *surfactantC_;
        cp->refGrad().assign(gradient);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        fv::fvScalarMatrix M = fv::fvm::ddt(C, dt, schemes_.ddt("ddt(C)"), static_cast<scalar>(time_->deltaT0()));
        const fv::DivScheme ds = schemes_.div("div(phi,C)");
        M += fv::fvm::div(*phi_, C, ds, schemes_.grad(ds.interp.gradName.empty() ? "grad(C)" : ds.interp.gradName));
        M -= fv::fvm::laplacian(interfaceTracking_->bulkDiffusion(), C, schemes_.laplacian("laplacian(D,C)"),
                                schemes_.grad("grad(C)"));
        logSolve(M.solve(linearSolver("C")));
        return patchValues();
    };
    interfaceTracking_->setBulkHooks(patchValues, solve);
}

void IncompressibleSolver::moveBodies(bool firstIter) { movedMesh_->points = bodyPoints(*motion_, firstIter); }

// The rigid body of a sixDoFRigidBodyMotion or rigidBodyMotion mover, made
// when first needed: the first move, or a function object writing its
// state at the start time (OpenFOAM 13/14 rigidBodyState and
// rigidBodyForces write a start-time row).
void IncompressibleSolver::ensureBodyMotion(const fv::MeshMotion& motion) {
    if (bodyMotion_) return;
    // Rebuilt after a refinement: the run's start time (pointDisplacement
    // conditions), then the body's state as it was.
    bodyMotion_ =
        BodyMotion::New(motion.solver(), motion.topDict(), motion.coeffs(), *movedMesh_, meshPoints0_, case_,
                        bodyStartTime_.empty() ? startTimeName_ : bodyStartTime_, gravityRead_ ? &g_ : nullptr);
    if (!carriedBodyWeights_.empty()) bodyMotion_->setWeights(carriedBodyWeights_);
    if (!carriedBodyDisplacement_.empty()) bodyMotion_->setHeldDisplacement(carriedBodyDisplacement_);
    if (!carriedBodyState_.empty()) bodyMotion_->setState(carriedBodyState_);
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

const BodyMotion* IncompressibleSolver::startedBodyMotion() {
    if (!bodyMotion_ && motion_) {
        if (motion_->bodyMotion()) {
            ensureBodyMotion(*motion_);
        } else if (motion_->list()) {
            for (const auto& part : motion_->parts())
                if (part->bodyMotion()) {
                    ensureBodyMotion(*part);
                    break;
                }
        }
    }
    return bodyMotion_.get();
}

std::vector<Vec3> IncompressibleSolver::bodyPoints(const fv::MeshMotion& motion, bool firstIter) {
    ensureBodyMotion(motion);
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
    // v2412 cOfGdisplacement: each solve adds the centre of rotation's move
    // to the displacement a drivenLinearMotion reads (a part listed after
    // the body sees it this step, one listed before it the next step).
    Vec3 c0{};
    const bool track = !bodyMotion_->displacementName().empty() && bodyMotion_->displacementPoint(c0);
    std::vector<Vec3> points;
    bodyMotion_->setTime(time_->value());
    if (bodyForces_.size() == 1) {
        Vec3 F{}, M{};
        bodyForces_[0]->compute(bodyMotion_->momentPoint(), F, M);
        points = bodyMotion_->newPoints(time_->deltaT(), time_->deltaT0(), F, M, firstIter);
    } else {
        std::vector<Vec3> F(bodyForces_.size()), M(bodyForces_.size());
        for (std::size_t b = 0; b < bodyForces_.size(); ++b)
            bodyForces_[b]->compute(bodyMotion_->forceMomentPoint(b), F[b], M[b]);
        points = bodyMotion_->newPointsBodies(time_->deltaT(), time_->deltaT0(), F, M, firstIter);
    }
    Vec3 c1{};
    if (track && bodyMotion_->displacementPoint(c1)) {
        Vec3& acc = publishedDisplacements_[bodyMotion_->displacementName()];
        acc = acc + (c1 - c0);
    }
    return points;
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
    const std::string lapName = io::foundationDialect() ? "laplacian(rAU,pcorr)" : "laplacian(rAUf,pcorr)";
    const fv::LaplacianScheme lapS = schemes_.laplacian(lapName);
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    const label nNonOrth =
        case_.fvSolution().findDict(algorithm_)
            ? case_.fvSolution().subDict(algorithm_).getOrDefault<label>("nNonOrthogonalCorrectors", 0)
            : 0;
    std::unique_ptr<fv::surfaceScalarField> rhof;
    if (correctPhiRho_) {
        rhof = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*correctPhiRho_));
        const scalar* r = rhof->values().data();
        scalar* ph = phi_->values().data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] *= r[f]; });
    }
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        fv::volScalarField divPhi = fv::fvc::div(*phi_);
        if (correctPhiDivU_) {
            scalar* d = divPhi.internal().data();
            const scalar* du = correctPhiDivU_->data();
            parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { d[c] = d[c] - du[c]; });
        }
        fv::fvScalarMatrix pcorrEqn = fv::fvm::laplacian(rAUf, pcorr, lapS, gradS) == divPhi.internal();
        // OpenFOAM 13 pins pcorr at the pressure reference cell (on one
        // processor of a decomposed run); v1912 at cell 0 of every processor.
        if (pcorr.needReference()) {
            const label refCell = io::foundationDialect() ? pRefCell_ : 0;
            if (refCell >= 0) pcorrEqn.setReference(refCell, 0);
        }
        // CorrectPhi solves with pcorr.select(finalNonOrthogonalIter()):
        // pcorrFinal on the last non-orthogonal pass in v1912/v2412/v2606.
        // OpenFOAM 13 and 14 step that loop with finalIter false, so they
        // keep pcorr (pcorrFinal only when the case gives no pcorr entry).
        const bool finalName = nonOrth == nNonOrth &&
                               (!io::foundationDialect() || !case_.fvSolution().subDict("solvers").findEntry("pcorr"));
        logSolve(pcorrEqn.solve(linearSolver(finalName ? "pcorrFinal" : "pcorr")), false);
        if (nonOrth == nNonOrth) {
            const auto fl = pcorrEqn.flux();
            const scalar* b = fl.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] -= b[f]; });
        }
    }
    if (rhof) {
        const scalar* r = rhof->values().data();
        scalar* ph = phi_->values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) ph[f] /= r[f];
            });
    }
    if (correctPhiContinuityErrs_) correctPhiContinuityErrors();
}

void IncompressibleSolver::appendMeshMotionData(std::vector<io::FieldData>& data) const {
    if (!meshDynamic()) return;
    if (meshMoving()) {
        fv::surfaceScalarField mp(*ctx_, "meshPhi");
        mp.values() = meshPhi_.clone();
        data.push_back(toFieldData(mp, dimensions(0, 3, -1)));
    }
    // Solvers without a U equation (uncoupledKinematicParcelDyMFoam) may
    // have no ddt(U) scheme: Euler then.
    fv::DdtScheme::Kind ddtU = fv::DdtScheme::Kind::Euler;
    try {
        ddtU = schemes_.ddt("ddt(" + U_->name() + ")").kind;
    } catch (const std::runtime_error&) {
    }
    if (meshMoving() && (ctx_->mesh().hasV00cn() || ddtU == fv::DdtScheme::Kind::backward)) {
        // fvMesh writes V0 once V00 exists (backward or Crank-Nicolson).
        io::FieldData v0;
        v0.name = "V0";
        v0.className = "volScalarField::Internal";
        v0.nComponents = 1;
        v0.dimensions = dimensions(0, 3, 0);
        v0.internalUniform = false;
        const std::vector<scalar> h = ctx_->mesh().V0().toHost();
        // (decomposed: V0 also holds the ghost cells' volumes)
        v0.internal.assign(h.begin(), h.begin() + std::min<std::size_t>(h.size(), ctx_->nCells()));
        data.push_back(std::move(v0));
    }
    if (meshPhiCNExists_ && meshPhiCN0_.size() == ctx_->nFaces()) {
        fv::surfaceScalarField m0(*ctx_, "meshPhiCN_0");
        m0.values() = meshPhiCN0_.clone();
        data.push_back(toFieldData(m0, dimensions(0, 3, -1)));
    }
    if (writeFaceVelocity_ && momentumUf_) {
        data.push_back(toFieldData(*ctx_, "rhoUf", Uf_, dimensions(1, -2, -1)));
        if (ddtU == fv::DdtScheme::Kind::backward && nOldUf_ >= 1)
            data.push_back(toFieldData(*ctx_, "rhoUf_0", UfOld_, dimensions(1, -2, -1)));
    }
    else if (writeFaceVelocity_ && setup_.writeUf) {
        data.push_back(toFieldData(*ctx_, setup_.ufName, Uf_, dimensions(0, 1, -1)));
        // Uf_0 once Uf keeps an old-old level: backward from the first
        // step, Crank-Nicolson from the second (OpenFOAM 13/14: from the
        // step after the first advance of ddtCorrDdt0(Uf), the third).
        const bool cnUf0 = io::foundationDialect()
                               ? cnCorrFirstAdvance_ >= 0 && time_->timeIndex() > cnCorrFirstAdvance_
                               : nOldUf_ >= 2;
        if ((ddtU == fv::DdtScheme::Kind::backward && nOldUf_ >= 1) || (crankNicolsonMeshPhi() && cnUf0))
            data.push_back(toFieldData(*ctx_, setup_.ufName + "_0", UfOld_, dimensions(0, 1, -1)));
    }
    if (laplacianMotion_)
        for (auto& d : laplacianMotion_->writeData()) data.push_back(std::move(d));
    if (surfactantC_) data.push_back(toFieldData(*surfactantC_, surfactantCData_));
    if (bodyMotion_)
        if (io::FieldData d = bodyMotion_->writeData(); !d.name.empty()) data.push_back(std::move(d));
    for (const auto& lm : partMotions_)
        if (lm)
            for (auto& d : lm->writeData()) data.push_back(std::move(d));
}

void IncompressibleSolver::writeMovedPoints() const {
    if (!meshMoving()) return;
    // The moved points, as OpenFOAM writes them: <time>/polyMesh/points.
    const std::string tdir = case_.dataDir() + "/" + time_->timeName();
    // (foamMultiRun regions: <time>/<region>/polyMesh)
    const std::string rel = time_->timeName() + (setup_.region.empty() ? "" : "/" + setup_.region) + "/polyMesh";
    io::writePoints(movedMesh_->points, case_.dataDir() + "/" + rel, rel, case_.control().writeOptions());
    utilities::writeStitchedPolyFaces(*mesh_, case_.dataDir(),
                                      time_->timeName() + (setup_.region.empty() ? "" : "/" + setup_.region),
                                      case_.control().writeOptions());
    if (interfaceTracking_)
        interfaceTracking_->write(tdir, io::timeName(time_->value(), case_.control()), case_.control().writeOptions());
    writeBodyState();
}

// PIMPLE correctMeshPhi (OpenFOAM 13 moving_fvMeshStitcher): the
// corrector of the new mesh flux, solving for MeshPhi (fvSolution).
std::unique_ptr<NonConformalMeshPhiCorrection> IncompressibleSolver::meshPhiCorrection(double deltaT) {
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    if (!d || !d->getOrDefault<bool>("correctMeshPhi", false)) return nullptr;
    auto c = std::make_unique<NonConformalMeshPhiCorrection>();
    c->poly = movedMesh_.get();
    c->mesh = mesh_.get();
    if (parallel::nRanks() > 1) {
        if (!nccDecomposed_)
            io::refuse("nonConformalCyclic",
                       "OpenFOAM 13 non-conformal couples on a moving mesh: correctMeshPhi yes in a decomposed run "
                       "without the whole mesh's context is not supported yet");
        c->pointAddr = &nccDecomposed_->pointAddr;
    }
    c->deltaT = deltaT;
    c->controls = fv::solverControls(io::solverDict(case_.fvSolution(), "MeshPhi"));
    c->report = [this](const linalg::SolverPerformance& p) { log_ << p.str(logPrecision()) << "\n"; };
    return c;
}

// The face fields across a new stitch of OpenFOAM 13 non-conformal couples
// (fvMeshStitcher::disconnect / connect around fvMesh::movePoints), in
// OpenFOAM 13's order: the mesh flux of the previous step (its old time);
// the new mesh flux (the swept volumes, shared out again once moveMesh
// computes it), which sizes the error faces; then, on the final stitch, the
// face velocity and the fluxes at every level.
void IncompressibleSolver::remapStitchedFields(const NonConformalStitchLayout& before,
                                               const NonConformalStitchLayout& after, double dt) {
    remapStitchedFaceFields(before, after, dt);
    // (and the eddy viscosity, which the registry does not hold)
    std::vector<fv::volScalarField*> more;
    if (turbulence_)
        if (const fv::volScalarField* nut = turbulence_->findField("nut"))
            if (!ctx_->registry().scalarField("nut")) more.push_back(const_cast<fv::volScalarField*>(nut));
    remapNonConformalMappedPatchFields(*ctx_, before, after, more);
}

void IncompressibleSolver::remapStitchedFaceFields(const NonConformalStitchLayout& before,
                                                   const NonConformalStitchLayout& after, double deltaT) {
    if (!setup_.stitchMovingCouples)
        io::refuse("nonConformalCyclic",
                   "OpenFOAM 13 non-conformal couples on moving meshes are supported in "
                   "incompressibleFluid, fluid and incompressibleVoF only");
    const label nf = ctx_->nFaces();
    if (meshPhiPrev_.size() == nf) remapNonConformalMeshFlux(&before, after, meshPhiPrev_);
    {
        Array<scalar> m(nf);
        const scalar rDt = scalar(1) / static_cast<scalar>(deltaT);
        const scalar* sv = mesh_->sweptVolumes().data();
        scalar* mp = m.data();
        parallel_for(nf, VELA_LAMBDA(label f) { mp[f] = sv[f] * rDt; });
        const auto correction = meshPhiCorrection(deltaT);
        remapNonConformalMeshFlux(nullptr, after, m, correction.get());
        mesh_->setFaceAreas(nonConformalErrorAreas(before, after, m, deltaT));
        correctedMeshPhi_ = correction ? std::move(m) : Array<scalar>();
    }
    const NonConformalStitchLayout final = nonConformalStitchLayout(*mesh_);
    for (Array<Vec3>* a : {&Uf_, &UfOld_, &UfOldOld_})
        if (a->size() == nf) remapNonConformalValues(before, final, *a);
    for (Array<scalar>* a : {&phi_->values(), &phiOld_, &phiOldOld_})
        if (a->size() == nf) remapNonConformalFlux(before, final, *a);
    remapSolverStitchedFaceFields(before, final);
    mrf_->patchStartsChanged();
}

// What the moving non-conformal couples have been validated with
// (incompressibleFluid against OpenFOAM 13): the rest is refused.
void IncompressibleSolver::checkMovingNonConformalCouples() const {
    const auto& patches = ctx_->patches();
    bool any = false;
    for (const Patch& p : patches) any = any || (p.type == "nonConformalCyclic" && p.coupling.stitchMoving);
    if (!any) return;
    const std::string what = "nonConformalCyclic";
    auto refuse = [&](const std::string& why) {
        io::refuse(what, "OpenFOAM 13 non-conformal couples on a moving mesh: " + why + " is not supported yet");
    };
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        if (d->getOrDefault<bool>("moveMeshOuterCorrectors", false)) refuse("moveMeshOuterCorrectors");
    }
    if (schemes_.ddt("ddt(" + U_->name() + ")").kind != fv::DdtScheme::Kind::Euler)
        refuse("a ddt(U) scheme other than Euler");
    // (MRF zones on the couple are refused where the zone's faces are
    // built; zones away from it are supported in every module.)
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const Patch& p = patches[i];
        if (p.type != "nonConformalCyclic" || !p.coupling.stitchMoving) continue;
        const std::string pt = p_->patchField(static_cast<label>(i)).type();
        if (pt != "nonConformalCyclic") refuse("a " + pt + " condition on " + p.name);
    }
}

// fvMeshStitcher::postUnconformVolFields: the nonConformalError patches
// of U are evaluated on the new stitch, and the face velocity of every
// stitched and error face is the interpolate of U.
// On a new time step's move OpenFOAM stores Uf's old time level after
// this (the stitcher leaves the old levels alone), so the old level takes
// these values too.
void IncompressibleSolver::stitchedFaceVelocity(const NonConformalStitchLayout& layout, bool newStep) {
    if (Uf_.size() != ctx_->nFaces()) return;
    fv::volVectorField& U = *U_;
    const label nif = ctx_->nInternalFaces();
    for (const auto& o : layout.origs) U.patchField(o.errorPatch).evaluate(U.internal().data(), U.boundary().data());
    if (ctx_->nGhosts() > 0) U.updateGhosts();
    // OpenFOAM 13 re-interpolates a face velocity only where it finds the
    // volume field of its name without the "f" (surfaceToVolVelocity):
    // `fluid`'s rhoUf has no rhoU, so it keeps its mapped values, unless a
    // topology changer (meshToMesh) runs: then preSolve stores rhoU = rho*U
    // every step and rhoUf is the interpolate of it.
    std::unique_ptr<fv::volVectorField> rhoU;
    // (compressibleVoF keeps the velocity Uf: re-interpolated from U.)
    if (momentumUf_) {
        const fv::volScalarField* rho = meshToMesh_ ? ctx_->registry().scalarField("rho") : nullptr;
        if (!rho) return;
        rhoU = std::make_unique<fv::volVectorField>(*ctx_, "rhoU", Vec3{}, "calculated");
        // On the swap's step: the mapped rhoU of the old mesh.
        const fv::volVectorField* mapped = mappedRhoU_.get();
        const scalar* rc = rho->internal().data();
        const scalar* rb = rho->boundary().data();
        const Vec3* uc = U.internal().data();
        const Vec3* ubv = U.boundary().data();
        Vec3* oc = rhoU->internal().data();
        Vec3* ob = rhoU->boundary().data();
        if (mapped) {
            const Vec3* mc = mapped->internal().data();
            const Vec3* mb = mapped->boundary().data();
            parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { oc[c] = mc[c]; });
            parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = mb[b]; });
        } else {
            parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
            parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ubv[b]; });
        }
        mappedRhoU_.reset();
        // The error patches are zero gradient: the cell's rho*U.
        for (const auto& o : layout.origs)
            rhoU->patchField(o.errorPatch).evaluate(rhoU->internal().data(), rhoU->boundary().data());
        rhoU->updateGhosts();
    }
    const fv::volVectorField& V = rhoU ? *rhoU : U;
    const auto Ui = fv::fvc::interpolate(V);
    const Vec3* ui = Ui.values().data();
    Vec3* uf = Uf_.data();
    for (const auto& s : layout.sides) {
        const label f0 = s.ghost0;
        parallel_for(s.nActive, VELA_LAMBDA(label i) { uf[f0 + i] = ui[f0 + i]; });
    }
    const Vec3* ub = V.boundary().data();
    for (const auto& o : layout.origs) {
        const label e0 = o.error0;
        parallel_for(2 * o.size, VELA_LAMBDA(label i) { uf[e0 + i] = ub[e0 - nif + i]; });
    }
    if (!newStep || UfOld_.size() != Uf_.size()) return;
    Vec3* uo = UfOld_.data();
    const Vec3* un = Uf_.data();
    for (const auto& s : layout.sides) {
        const label f0 = s.ghost0;
        parallel_for(s.nActive, VELA_LAMBDA(label i) { uo[f0 + i] = un[f0 + i]; });
    }
    for (const auto& o : layout.origs) {
        const label e0 = o.error0;
        parallel_for(2 * o.size, VELA_LAMBDA(label i) { uo[e0 + i] = un[e0 + i]; });
    }
}

void IncompressibleSolver::correctUf(const fv::surfaceScalarField* phiAbsolute) {
    const fv::FvView v = ctx_->view();
    const auto Ui = fv::fvc::interpolateDefault(*U_);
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
