// SPDX-License-Identifier: LicenseRef-VelaCFD
// OpenFOAM 13 multiphaseEuler on a moving mesh (mesh.move() of the first
// outer corrector): the phases' face velocities Uf.<phase>, the moved
// boundary velocities, phaseSystem::correctPhi and the mesh flux terms of
// the steps (the relative fluxes, fvc::absolute in the convection and the
// alpha sources, the mesh dilatation in the pressure equation).
#include <cstddef>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {
// movingWallVelocity and movingWallSlipVelocity: phaseSystem::
// correctBoundaryFlux leaves their phase fluxes alone.
bool movingWallType(const fv::PatchField<Vec3>& pf) {
    return pf.type() == "movingWallVelocity" || dynamic_cast<const fv::MovingWallSlipVelocityPatchField*>(&pf);
}
}  // namespace

// What the moving-mesh steps have been validated with (mixerVessel2D:
// isothermal or thermal phases, laminar or with phase turbulence models,
// lift and wall lubrication, MRF zones away from the couples, the fvModels
// OpenFOAM 13's steps take (a mass source checked), solid-body motion,
// non-conformal couples).
bool TwoPhaseEulerSolver::of13MovingSupported(std::string& why) const {
    auto no = [&why](const std::string& w) {
        why = "a moving mesh with " + w;
        return false;
    };
    if (faceMomentum_) return no("faceMomentum");
    if (pb13_.on || popBal_.on) return no("population balances");
    if (lts_ || cn_) return no("ddtSchemes other than Euler");
    if (const io::Dictionary* d = case_.fvSolution().findDict(algorithm_)) {
        if (d->getOrDefault<bool>("moveMeshOuterCorrectors", false)) return no("moveMeshOuterCorrectors");
        if (d->getOrDefault<bool>("transonic", false)) return no("transonic");
    }
    for (const Phase& ph : phases_) {
        if (ph.stationary) return no("stationary phases");
        if (ph.iate || ph.velocityGroup) return no("IATE or velocity-group diameters");
    }
    return true;
}

// MovingPhaseModel: Uf.<phase> read when present, else interpolate(U).
// (fvMeshStitcher: the nonConformalError patches of an original patch
// whose velocity is a moving wall take movingWallSlipVelocity.)
void TwoPhaseEulerSolver::of13InitUf() {
    const auto& patches = ctx_->patches();
    for (Phase& ph : phases_) {
        fv::volVectorField& U = *ph.U;
        // MovingPhaseModel::phi: made from flux(U) with fixedValue patches
        // where U is not assignable (a read phi keeps its file's types).
        ph.of13PhiFixedPatches.clear();
        if (!case_.hasField("phi." + ph.name, startTimeName_))
            for (label i = 0; i < U.nPatches(); ++i)
                if (U.patchField(i).size() != 0 && !U.patchField(i).assignable()) ph.of13PhiFixedPatches.push_back(i);
        for (label i = 0; i < U.nPatches(); ++i) {
            const Patch& p = patches[static_cast<std::size_t>(i)];
            if (p.type != "nonConformalError" || !p.coupling.stitchMoving) continue;
            for (label j = 0; j < U.nPatches(); ++j)
                if (patches[static_cast<std::size_t>(j)].name == p.coupling.originalPatch &&
                    movingWallType(U.patchField(j)) && !movingWallType(U.patchField(i))) {
                    fv::PatchFieldSpec<Vec3> spec;
                    spec.type = "movingWallSlipVelocity";
                    spec.fieldName = U.name();
                    U.setPatchField(i, std::make_unique<fv::MovingWallSlipVelocityPatchField>(*ctx_, i, spec));
                }
        }
    }
    for (Phase& ph : phases_) {
        const std::string n = "Uf." + ph.name;
        if (case_.hasField(n, startTimeName_)) {
            ph.of13Uf = Array<Vec3>(readSurfaceVectorValues(*ctx_, case_.readField(n, startTimeName_)));
        } else {
            ph.of13Uf = fv::fvc::interpolateDefault(*ph.U).values().clone();
        }
        ph.of13Uf0 = ph.of13Uf.clone();
    }
}

const Array<scalar>& TwoPhaseEulerSolver::of13MovingWallMask(Phase& ph) const {
    const fv::volVectorField& U = *ph.U;
    const label nb = ctx_->nBoundaryFaces();
    std::vector<int> sig;
    for (label i = 0; i < U.nPatches(); ++i) sig.push_back(movingWallType(U.patchField(i)) ? 1 : 0);
    if (ph.of13MovingWallSig != sig || ph.of13MovingWall.size() != nb) {
        ph.of13MovingWallSig = sig;
        std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(0));
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!sig[static_cast<std::size_t>(i)]) continue;
            for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
        }
        ph.of13MovingWall.assign(h);
    }
    return ph.of13MovingWall;
}

fv::surfaceScalarField TwoPhaseEulerSolver::of13Absolute(const fv::surfaceScalarField& phi) const {
    fv::surfaceScalarField out(*ctx_, phi.name(), scalar(0));
    out.values() = phi.values().clone();
    if (meshMoving()) const_cast<TwoPhaseEulerSolver&>(*this).makeRelative(out, scalar(-1));
    return out;
}

void TwoPhaseEulerSolver::remapSolverStitchedFaceFields(const NonConformalStitchLayout& before,
                                                        const NonConformalStitchLayout& after) {
    const label nf = ctx_->nFaces();
    for (Phase& ph : phases_) {
        // conformedFvsPatchField keeps the original (fixedValue) patch field,
        // so this holds at every re-stitch.
        std::vector<char> fixed(before.origs.size(), 0);
        bool anyFixed = false;
        for (std::size_t j = 0; j < before.origs.size(); ++j)
            for (const label pi : ph.of13PhiFixedPatches)
                if (before.origs[j].patch == pi) fixed[j] = 1, anyFixed = true;
        if (ph.phi && ph.phi->values().size() == nf)
            remapNonConformalFlux(before, after, ph.phi->values(), anyFixed ? &fixed : nullptr);
        for (fv::surfaceScalarField* f : {ph.alphaPhi.get(), ph.alphaRhoPhi.get()})
            if (f && f->values().size() == nf) remapNonConformalFlux(before, after, f->values());
        if (ph.phi0.size() == nf) remapNonConformalFlux(before, after, ph.phi0, anyFixed ? &fixed : nullptr);
        for (Array<Vec3>* a : {&ph.of13Uf, &ph.of13Uf0})
            if (a->size() == nf) remapNonConformalValues(before, after, *a);
    }
}

// OpenFOAM 13 with MRF zones on a static mesh: each moving phase keeps
// Uf.<phase> (read when present, as on a restart, else interpolate(U);
// written with the fields); its flux Sf . Uf is the old-time flux of
// ddtCorr.
void TwoPhaseEulerSolver::of13InitMrfUf() {
    const fv::FvView v = ctx_->view();
    for (Phase& ph : phases_) {
        if (ph.stationary) continue;
        const std::string n = "Uf." + ph.name;
        if (case_.hasField(n, startTimeName_)) {
            ph.of13Uf = Array<Vec3>(readSurfaceVectorValues(*ctx_, case_.readField(n, startTimeName_)));
            ph.of13PhiUf = Array<scalar>(ctx_->nFaces());
            const Vec3* uf = ph.of13Uf.data();
            scalar* o = ph.of13PhiUf.data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { o[f] = dot(v.m.Sf[f], uf[f]); });
        } else {
            ph.of13Uf = fv::fvc::interpolateDefault(*ph.U).values().clone();
        }
        ph.of13Uf0 = ph.of13Uf.clone();
    }
}

// MovingPhaseModel::correctUf: Uf = interpolate(U) with its normal part
// from the absolute phase flux.
void TwoPhaseEulerSolver::of13CorrectUf(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (ph.of13Uf.size() != ctx_->nFaces()) return;
    const fv::FvView v = ctx_->view();
    const auto Ui = fv::fvc::interpolateDefault(*ph.U);
    // MRF.absolute(fvc::absolute(phi, U))
    fv::surfaceScalarField phiAbs = of13Absolute(*ph.phi);
    if (!mrf_->empty()) mrf_->makeAbsolute(phiAbs.values());
    const Vec3* ui = Ui.values().data();
    const scalar* pa = phiAbs.values().data();
    Vec3* uf = ph.of13Uf.data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                return;
            }
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            uf[f] = ui[f] + n * (pa[f] / v.m.magSf[f] - dot(n, ui[f]));
        });
}

void TwoPhaseEulerSolver::of13MoveMesh(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v0 = ctx.view();
    const label nc = ctx.nCells(), nif = ctx.nInternalFaces();
    const io::Dictionary* pd = of13Pimple();
    const bool correctPhi = pd ? pd->getOrDefault<bool>("correctPhi", true) : true;
    // preSolve: divU0 = div(fvc::absolute(phi, U_0)) on the mesh before the
    // move.
    Array<scalar> divU0;
    if (correctPhi) {
        const fv::volScalarField d = fv::fvc::div(of13Absolute(*phi_));
        divU0 = d.internal().clone();
    }
    (void)v0;
    const bool newStep = motionTimeIndex_ != time_->timeIndex();
    // mesh_.move(): the points, the geometry, the mesh flux, the re-stitched
    // couples (the phases' fluxes and face velocities mapped across).
    moveMesh(false, finalIter);
    // The phases' wall distances (wallDist, nearWallDist) follow the moved
    // mesh, as the single-phase model's do.
    // (Control: VELA_EULER_STATIC_WALLDIST=1 keeps the start's distances.)
    if (std::getenv("VELA_EULER_STATIC_WALLDIST") == nullptr) {
        for (Phase& ph : phases_)
            if (ph.turbulence) {
                ph.turbulence->setMovedPolyMesh(movedMesh_.get());
                ph.turbulence->meshMoved();
            }
        // So does the wall lubrication's (wallDist::New(mesh), deleted when
        // the mesh moves).
        if (yWall_) {
            yWall_.reset();
            nWall_.reset();
            ensureWallDistance();
        }
    }
    // motionCorrector: buoyancy.moveMesh (gh, ghf from the moved centres).
    makeGh(false);
    const fv::FvView v = ctx.view();
    // fvMeshStitcher::postUnconformVolFields: each phase's error patches,
    // then its face velocity on the stitched and error faces from
    // interpolate(U) (Uf.<phase> to U.<phase>); on a new step's move the
    // old level takes these values too.
    const NonConformalStitchLayout layout = nonConformalStitchLayout(*mesh_);
    for (Phase& ph : phases_) {
        fv::volVectorField& U = *ph.U;
        // The moving walls of the phase (movingWallVelocity,
        // movingWallSlipVelocity, OpenFOAM 13 noSlip) on the moved mesh.
        updateMovingWallVelocity(false, &U);
        if (!layout.empty()) {
            for (const auto& o : layout.origs)
                U.patchField(o.errorPatch).evaluate(U.internal().data(), U.boundary().data());
            if (ctx.nGhosts() > 0) U.updateGhosts();
            const auto Ui = fv::fvc::interpolate(U);
            const Vec3* ui = Ui.values().data();
            const Vec3* ub = U.boundary().data();
            for (Array<Vec3>* a : {&ph.of13Uf, &ph.of13Uf0}) {
                if (a == &ph.of13Uf0 && !newStep) continue;
                Vec3* uf = a->data();
                for (const auto& s : layout.sides) {
                    const label f0 = s.ghost0;
                    parallel_for(s.nActive, VELA_LAMBDA(label k) { uf[f0 + k] = ui[f0 + k]; });
                }
                for (const auto& o : layout.origs) {
                    const label e0 = o.error0;
                    parallel_for(2 * o.size, VELA_LAMBDA(label k) { uf[e0 + k] = ub[e0 - nif + k]; });
                }
            }
        }
    }
    (void)nc;
    (void)v;
    if (correctPhi) of13CorrectPhi(divU0, finalIter);
}

// phaseSystem::correctPhi (compressible phases): the phase fluxes of the
// face velocities made relative, the fixed-value velocity patches
// evaluated, correctBoundaryFlux, the mixture flux of the moved faces
// corrected by fvm::ddt(psi, pcorr) + div(phi) - laplacian(pcorr) = divU0,
// made relative, and the phases' fluxes shifted to it (setMixturePhi).
void TwoPhaseEulerSolver::of13CorrectPhi(const Array<scalar>& divU0, bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    // The phase fluxes' fixedValue patch fields (where U is not assignable)
    // ignore =, += and -=: only correctBoundaryFlux's == changes them.
    std::vector<Array<scalar>> kept(phases_.size());
    const auto keepFixed = [&]() {
        for (std::size_t i = 0; i < phases_.size(); ++i) kept[i] = phases_[i].phi->values().clone();
    };
    const auto restoreFixed = [&]() {
        for (std::size_t i = 0; i < phases_.size(); ++i) {
            Phase& ph = phases_[i];
            if (ph.phiFixed.size() == 0) continue;
            scalar* o = ph.phi->values().data();
            const scalar* k0 = kept[i].data();
            const scalar* fx = ph.phiFixed.data();
            for (label pi = 0; pi < ph.U->nPatches(); ++pi) {
                const fv::PatchField<Vec3>& pf = ph.U->patchField(pi);
                if (pf.size() == 0 || pf.coupled()) continue;
                const label s0 = pf.start(), b0 = pf.boundaryStart();
                parallel_for(
                    pf.size(), VELA_LAMBDA(label k) {
                        if (fx[b0 + k] != 0) o[s0 + k] = k0[s0 + k];
                    });
            }
        }
    };
    keepFixed();
    for (Phase& ph : phases_) {
        scalar* o = ph.phi->values().data();
        const Vec3* uf = ph.of13Uf.data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
    }
    restoreFixed();
    // MRF.makeRelative writes face by face, so it also changes the fixed
    // patches; fvc::makeRelative's -= does not.
    // (Control: VELA_EULER_CORRECTPHI_MRF=absolute leaves the fluxes absolute
    // in the frame.)
    const bool mrfRel = !mrf_->empty() && std::getenv("VELA_EULER_CORRECTPHI_MRF") == nullptr;
    if (mrfRel)
        for (Phase& ph : phases_) mrf_->makeRelative(*ph.phi);
    keepFixed();
    for (Phase& ph : phases_) makeRelative(*ph.phi);
    restoreFixed();
    for (Phase& ph : phases_) {
        fv::volVectorField& U = *ph.U;
        U.correctFixedValueBoundaries();
        const Vec3* ub = U.boundary().data();
        Vec3* uf = ph.of13Uf.data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue() || pf.coupled() || pf.size() == 0) continue;
            const label s0 = pf.start(), b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { uf[s0 + k] = ub[b0 + k]; });
        }
    }
    // correctBoundaryFlux: Sf . U_b where the phase flux is fixed (not on
    // the moving walls).
    for (Phase& ph : phases_) {
        const fv::volVectorField& U = *ph.U;
        scalar* o = ph.phi->values().data();
        const scalar* fx = ph.phiFixed.data();
        const Vec3* ub = U.boundary().data();
        // MRF.relative(Sf & U_b)
        Array<scalar> rel(ctx.nBoundaryFaces());
        {
            scalar* r = rel.data();
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { r[b] = dot(v.m.Sf[ni + b], ub[b]); });
            if (mrfRel) mrf_->makeRelativeBoundary(rel);
        }
        const scalar* r = rel.data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.size() == 0 || movingWallType(pf)) continue;
            const label s0 = pf.start(), b0 = pf.boundaryStart();
            parallel_for(
                pf.size(), VELA_LAMBDA(label k) {
                    if (fx[b0 + k] != 0) o[s0 + k] = r[b0 + k];
                });
        }
    }
    keepFixed();
    // phi = sum_i interpolate(alpha_i) (Sf . Uf_i)
    std::vector<fv::surfaceScalarField> alphafs;
    alphafs.reserve(phases_.size());
    for (Phase& ph : phases_) alphafs.push_back(fv::fvc::interpolate(*ph.alpha));
    {
        scalar* o = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = 0; });
        for (std::size_t i = 0; i < phases_.size(); ++i) {
            const scalar* a = alphafs[i].values().data();
            const Vec3* uf = phases_[i].of13Uf.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] = o[f] + a[f] * dot(v.m.Sf[f], uf[f]);
                });
        }
    }
    // psi = sum_i alpha_i psi_i/rho_i
    Array<scalar> psi(nc);
    {
        scalar* o = psi.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
        for (Phase& ph : phases_) {
            const scalar* a = ph.alpha->internal().data();
            const scalar* ps = ph.thermo->psi().internal().data();
            const scalar* r = ph.thermo->rhoField()->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] + a[c] * ps[c] / r[c]; });
        }
    }
    {
        // (phaseSystem::incompressible(): the other CorrectPhi, with a
        // pressure reference, not ported)
        const std::vector<scalar> h = psi.toHost();
        bool any = false;
        for (const scalar x : h) any = any || x != 0;
        if (!any)
            io::refuse("dynamicMesh",
                       "OpenFOAM 13 multiphaseEuler on a moving mesh with only incompressible phases is not "
                       "supported yet");
    }
    // fv::CorrectPhi(phi, p_rgh, psi, rAU = 1, divU0, pimple)
    std::vector<fv::PatchFieldSpec<scalar>> specs(static_cast<std::size_t>(p.nPatches()));
    for (label i = 0; i < p.nPatches(); ++i) {
        specs[static_cast<std::size_t>(i)].fieldName = "pcorr";
        if (p.patchField(i).fixesValue()) {
            specs[static_cast<std::size_t>(i)].type = "fixedValue";
            specs[static_cast<std::size_t>(i)].value.assign(1, scalar(0));
        } else {
            specs[static_cast<std::size_t>(i)].type = "zeroGradient";
        }
    }
    fv::volScalarField pcorr(ctx, "pcorr", std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)), specs);
    const fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(1));
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAU,pcorr)");
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    (void)schemes_.ddt("ddt(psi,pcorr)");
    const io::Dictionary* pd = of13Pimple();
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* ps = psi.data();
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        fv::fvScalarMatrix E = -fv::fvm::laplacian(rAUf, pcorr, lapS, gradS);
        {
            scalar* D = E.ldu().diag().data();
            parallel_for(nc, VELA_LAMBDA(label c) { D[c] += rDt * ps[c] * v.m.V[c]; });
        }
        const fv::volScalarField divPhi = fv::fvc::div(*phi_);
        E.addSource(divPhi.internal(), -1);
        E.addSource(divU0, 1);
        // (the first outer corrector: the Final solver when it is the last)
        logSolve(E.solve(linearSolver(finalIter ? "pcorrFinal" : "pcorr")), false);
        if (nonOrth == nNonOrth) {
            const auto fl = E.flux();
            const scalar* b = fl.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { ph[f] += b[f]; });
        }
    }
    if (mrfRel) mrf_->makeRelative(*phi_);
    makeRelative(*phi_);
    // setMixturePhi: phi_i += phi - sum_j alphaf_j phi_j
    Array<scalar> dphi = phi_->values().clone();
    {
        scalar* d = dphi.data();
        for (std::size_t i = 0; i < phases_.size(); ++i) {
            const scalar* a = alphafs[i].values().data();
            const scalar* f = phases_[i].phi->values().data();
            parallel_for(nf, VELA_LAMBDA(label k) { d[k] = d[k] - a[k] * f[k]; });
        }
    }
    for (Phase& ph : phases_) {
        scalar* o = ph.phi->values().data();
        const scalar* d = dphi.data();
        parallel_for(nf, VELA_LAMBDA(label k) { o[k] = o[k] + d[k]; });
    }
    restoreFixed();
    (void)ni;
}

}  // namespace vela::solvers

namespace vela::solvers {

// OpenFOAM 13 motionCorrector after a topology change (mesh.topoChanged()):
// buoyancy.moveMesh (gh and ghf of the new mesh, made at construction),
// fluid.meshUpdate (no MRF here) and phaseSystem::correctPhi from the phases'
// face velocities, which the refiner re-interpolated from the mapped U on
// the faces it touched, to the divergence preSolve formed before the change.
void TwoPhaseEulerSolver::of13TopoCorrectPhi(bool finalIter) {
    if (of13MappedDivU0_.size() != ctx_->nCells())
        throw std::runtime_error("OpenFOAM 13 multiphaseEuler refiner: no mapped divU0 for the rebuilt mesh");
    of13CorrectPhi(of13MappedDivU0_, finalIter);
}

// preSolve (correctPhi || mesh.topoChanging()): divU0 =
// div(fvc::absolute(phi, U)) before the refiner, registered so that the
// change maps it.
void TwoPhaseEulerSolver::snapshotExtraData(std::vector<io::FieldData>& data) const {
    IncompressibleSolver::snapshotExtraData(data);
    if (!of13_ || !refinement_) return;
    const fv::volScalarField d = fv::fvc::div(of13Absolute(*phi_));
    data.push_back(cellFieldData<scalar>(*ctx_, "divU0", dimensions(0, 0, -1), d.internal().toHost(),
                                         d.boundary().toHost()));
    // The phases' divU (registered fields of OpenFOAM's phase models).
    for (const Phase& ph : phases_)
        if (ph.divU.size() == ctx_->nCells())
            data.push_back(cellFieldData<scalar>(*ctx_, "divU." + ph.name, dimensions(0, 0, -1), ph.divU.toHost(),
                                                 std::vector<scalar>(static_cast<std::size_t>(ctx_->nBoundaryFaces()),
                                                                     scalar(0))));
}

}  // namespace vela::solvers
