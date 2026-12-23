// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// interIsoFoam: interFoam with isoAdvector phase-fraction advection. Written
// from the published algorithm of OpenFOAM v1912.

#include "vela/solvers/inter_iso.hpp"

#include <chrono>
#include <ostream>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// out = a x + b y on n values.
template <class T>
void combine(label n, scalar a, const T* x, scalar b, const T* y, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = a * x[i] + b * y[i]; });
}

// out = 2 x - y on n values.
template <class T>
void twiceMinus(label n, const T* x, const T* y, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = scalar(2.0) * x[i] - y[i]; });
}

// rhoPhi = (rho1 - rho2) dVf/dt + rho2 phi on the active faces.
void isoRhoPhi(const fv::FvContext& ctx, scalar drho, scalar rho2, scalar dt, const scalar* dVf, const scalar* phi,
               scalar* out) {
    const fv::FvView v = ctx.view();
    parallel_for(
        ctx.nFaces(),
        VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? drho * dVf[f] / dt + rho2 * phi[f] : scalar(0); });
}

void oneMinusField(fv::volScalarField& out, const fv::volScalarField& a) {
    const label nc = out.context().nCells(), nb = out.context().nBoundaryFaces();
    scalar* oi = out.internal().data();
    scalar* ob = out.boundary().data();
    const scalar* ai = a.internal().data();
    const scalar* ab = a.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { oi[i] = scalar(1.0) - ai[i]; });
    parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = scalar(1.0) - ab[i]; });
}

void zeroFill(label n, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = 0; });
}

void accumulate(label n, scalar w, const scalar* x, scalar* sum) {
    parallel_for(n, VELA_LAMBDA(label i) { sum[i] += w * x[i]; });
}

}  // namespace

// ============================================================== set-up

InterIsoSolver::InterIsoSolver(const std::string& caseDir, std::ostream& log)
    : InterSolver(caseDir, log, [] {
          DeferSetup d{false, false};
          d.movingMesh = true;
          d.refiningMesh = true;
          d.mrf = MRFUse::full;
          return d;
      }()) {
    if (lts_) io::refuse("interIsoFoamLTS", "local time stepping (localEuler) is not available in interIsoFoam");
    // Momentum and the ddtCorr flux correction take Euler or Crank-Nicolson
    // (the standingWave tutorial); isoAdvector itself has no ddt scheme.
    for (const char* term : {"ddt(rho,U)", "ddt(U)"}) {
        const fv::DdtScheme::Kind k = schemes_.ddt(term).kind;
        if (k != fv::DdtScheme::Kind::Euler && k != fv::DdtScheme::Kind::CrankNicolson)
            io::refuse("interIsoFoamDdt", case_.fvSchemes().sourceName() + ": ddtSchemes " + term +
                                              " must be Euler or CrankNicolson in interIsoFoam cases");
    }
    for (const Patch& p : polyMeshRef().patches) {
        if (p.type != "cyclic" && p.type != "processor" && p.type != "processorCyclic" &&
            functionObjects::isCoupledPatchType(p.type))
            io::refuse("interIsoFoamCoupled", "interIsoFoam with " + p.type + " patches is not implemented yet");
    }
    readProperties();
    initFields();
    startTimeIndex_ = time_->timeIndex();
    readTurbulenceDensity();
    createTurbulence(nullptr, !rhoVariable_);
    setupCorrectPhiAndMotion();
    if (isoControls_.v2412 && (meshDynamic() || parallel::nRanks() > 1))
        io::refuse("isoAdvectionV2412", "the v2412 isoAdvection (reconstructionScheme) on moving, refining or "
                                        "decomposed meshes is not implemented yet");
    refuseIsoContactAngle(isoControls_, *alpha1_);
    iso_ = std::make_unique<fv::IsoAdvection>(polyMeshRef(), isoControls_);
    if (parallel::nRanks() > 1)
        iso_->setProcessorPatches(parallel::processorPatches(polyMeshRef(), case_.meshExtras()));
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

InterIsoSolver::~InterIsoSolver() = default;

void InterIsoSolver::readAlphaControls() {
    // alphaControls.H, interfaceProperties' cAlpha (read but unused) and
    // the isoAdvection controls.
    const std::string alphaName = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    nAlphaCorr_ = 1;
    cAlpha_ = ad.get<scalar>("cAlpha");
    MULESCorr_ = false;
    alphaApplyPrevCorr_ = false;
    isoControls_.nAlphaBounds = ad.getOrDefault<label>("nAlphaBounds", 3);
    isoControls_.isoFaceTol = ad.getOrDefault<scalar>("isoFaceTol", scalar(1e-8));
    isoControls_.surfCellTol = ad.getOrDefault<scalar>("surfCellTol", scalar(1e-8));
    isoControls_.snapTol = ad.getOrDefault<scalar>("snapTol", 0);
    isoControls_.clip = ad.getOrDefault<bool>("clip", true);
    isoControls_.gradAlphaNormal = ad.getOrDefault<bool>("gradAlphaNormal", false);
    if (isoControls_.gradAlphaNormal) {
        // OpenFOAM constrains the interpolated point normals on symmetry
        // and wedge patches (pointConstraints), which is not done here.
        for (const auto& patch : polyMeshRef().patches) {
            if (patch.type == "symmetryPlane" || patch.type == "symmetry" || patch.type == "wedge")
                io::refuse("isoAdvectionGradAlphaNormal", ad.sourceName() + ": gradAlphaNormal with " + patch.type +
                                                              " patch '" + patch.name +
                                                              "' (constrained point normals) is not implemented yet");
        }
    }
    for (const char* k : {"writeIsoFaces", "writeSurfCells", "writeBoundedCells"}) {
        if (ad.getOrDefault<bool>(k, false))
            io::refuse("isoAdvectionWrite", ad.sourceName() + ": " + k + " is not implemented yet");
    }
    // OpenFOAM v2412 (geometricVoF library): `reconstructionScheme` names
    // the interface reconstruction, which v1912 does not have. Its
    // interIsoFoam is v1912's with the v2412 isoAdvection::advect(Sp, Su)
    // (zero sources here) and an optional porosity.
    if (ad.findEntry("reconstructionScheme")) {
        isoControls_.v2412 = true;
        io::setV2412Dialect(true);
        readIsoReconstructionScheme(ad, isoControls_);
        if (isoControls_.gradAlphaNormal)
            io::refuse("isoAdvectionReconstruction",
                       ad.sourceName() + ": gradAlphaNormal (v1912) with reconstructionScheme (v2412)");
        writeIsoFields_ = ad.getOrDefault<bool>("writeFields", false);
        if (ad.findEntry("porosityEnabled") && ad.get<bool>("porosityEnabled"))
            io::refuse("isoAdvectionPorosity", ad.sourceName() + ": porosityEnabled is not implemented yet");
        for (const Patch& p : polyMeshRef().patches)
            if (p.type == "cyclic" || p.type == "processorCyclic")
                io::refuse("isoAdvectionV2412", ad.sourceName() +
                                                    ": the v2412 isoAdvection (reconstructionScheme) with cyclic "
                                                    "patches is not implemented yet");
    }
    // isoAdvection evaluates grad(alpha1) every step (used only with
    // gradAlphaNormal): its scheme must exist.
    (void)schemes_.grad("grad(" + alphaName + ")");
}

void InterIsoSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*alpha1_, alpha1data_));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
    // initCorrectPhi.H: rAU is written (and read on a restart).
    if (motionRAU_) data.push_back(toFieldData(*motionRAU_, dimensions(-1, 3, 1), "calculated"));
    appendIsoInterfaceFields(*ctx_, *iso_, phase1_, writeIsoFields_, data);
}

void appendIsoInterfaceFields(const fv::FvContext& ctx, const fv::IsoAdvection& iso, const std::string& phase,
                              bool writeFields, std::vector<io::FieldData>& data) {
    const std::size_t nc = static_cast<std::size_t>(ctx.nCells());
    if (iso.controls().plicRDF) {
        std::vector<scalar> cells = iso.rdf(), boundary = iso.rdfBoundary();
        cells.resize(nc, scalar(0));
        data.push_back(cellFieldData(ctx, "RDF", dimensions(0, 1, 0), cells, boundary));
    }
    if (!writeFields) return;
    auto add = [&](const std::string& name, const std::vector<Vec3>& values, const io::DimensionSet& dims) {
        fv::volVectorField f(ctx, name + "." + phase, Vec3{}, "calculated");
        std::vector<Vec3> v = values;
        v.resize(nc, Vec3{});
        f.setInternal(v);
        data.push_back(toFieldData(f, dims, "calculated"));
    };
    add("interfaceNormal", iso.interfaceNormal(), dimensions(0, 2, 0));
    add("interfaceCentre", iso.interfaceCentre(), dimensions(0, 1, 0));
}

// ============================================================== alpha

void InterIsoSolver::blendFlow(bool average) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces(), nf = ctx_->nFaces();
    fv::volVectorField& U = *U_;
    // Cells and the candidate patch values, then OpenFOAM's assignment.
    Array<Vec3> newB(nb);
    if (average) {
        combine(nc, scalar(0.5), UPrev_.data(), scalar(0.5), U.internal().data(), U.internal().data());
        combine(nb, scalar(0.5), UPrevB_.data(), scalar(0.5), U.boundary().data(), newB.data());
        combine(nf, scalar(0.5), phiPrev_.data(), scalar(0.5), phi_->values().data(), phi_->values().data());
    } else {
        twiceMinus(nc, U.internal().data(), UPrev_.data(), U.internal().data());
        twiceMinus(nb, U.boundary().data(), UPrevB_.data(), newB.data());
        twiceMinus(nf, phi_->values().data(), phiPrev_.data(), phi_->values().data());
    }
    euler::assignBoundary(U, newB);
}

void InterIsoSolver::isoAlphaEqn(scalar dt, const std::vector<scalar>* Vsc0, const std::vector<scalar>* Vsc) {
    const fv::FvContext& ctx = *ctx_;
    const PolyMesh& pm = polyMeshRef();
    const std::vector<label>& pf = ctx.mesh().polyFaces();

    // Host copies in PolyMesh numbering. Coupled faces: the flux of their
    // internal (ghost) copy, and alphaB = the neighbour (ghost) cell value.
    const label nIntP = pm.nInternalFaces(), nIntFv = ctx.nInternalFaces(), nCells = ctx.nCells();
    std::vector<scalar> alpha = alpha1_->internalToHost();
    std::vector<scalar> alphaB = alpha1_->boundaryToHost();
    std::vector<Vec3> U = U_->internalToHost();
    std::vector<Vec3> UB = U_->boundaryToHost();
    const std::vector<scalar> phiFv = phi_->values().toHost();
    std::vector<scalar> phi(static_cast<std::size_t>(pm.nFaces()), scalar(0));
    for (std::size_t i = static_cast<std::size_t>(nIntFv); i < phiFv.size(); ++i)
        phi[static_cast<std::size_t>(pf[i])] = phiFv[i];
    for (std::size_t i = 0; i < static_cast<std::size_t>(nIntFv); ++i) phi[static_cast<std::size_t>(pf[i])] = phiFv[i];
    if (nIntFv > nIntP) {
        alpha1_->updateGhosts();
        const std::vector<scalar> full = alpha1_->internal().toHost();
        for (label i = nIntP; i < nIntFv; ++i) {
            const std::size_t b = static_cast<std::size_t>(pf[static_cast<std::size_t>(i)] - nIntP);
            alphaB[b] = full[static_cast<std::size_t>(nCells + i - nIntP)];
        }
    }
    // gradAlphaNormal: fvc::grad(alpha1) with its scheme (boundary values
    // corrected as gaussGrad's) for the interface normals.
    if (isoControls_.gradAlphaNormal) {
        const auto g = fv::fvc::grad(*alpha1_, schemes_.grad("grad(alpha." + phase1_ + ")"));
        iso_->setGradAlpha(g.internalToHost(), g.boundaryToHost());
    }

    // U -= fvc::reconstruct(mesh.phi()) on a moving mesh: the cells and
    // the patches that take arithmetic updates (not fixedValue, mixed,
    // directionMixed, slip and the ones derived from them), with the
    // reconstructed field's boundary values = its cell values.
    std::vector<Vec3> rU;
    std::vector<scalar> arith;
    const bool moving = meshMoving() && ctx_->mesh().moving();
    if (moving) {
        fv::surfaceScalarField mp(ctx, "meshPhi", scalar(0));
        mp.values() = meshPhi_.clone();
        rU = fv::fvc::reconstruct(mp).internalToHost();
        arith = euler::reactingArithmeticFaces(*U_).toHost();
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& up = U_->patchField(i);
            const std::string& t = up.type();
            if (t == "slip" || t == "partialSlip" || t == "fixedNormalSlip" || t == "directionMixed") {
                for (label k = 0; k < up.size(); ++k) arith[static_cast<std::size_t>(up.boundaryStart() + k)] = 0;
            }
        }
        for (std::size_t c = 0; c < U.size(); ++c) U[c] = U[c] - rU[c];
        for (std::size_t b = 0; b < UB.size(); ++b) {
            if (arith[b] != 0)
                UB[b] =
                    UB[b] - rU[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pm.nInternalFaces()) + b])];
        }
    }

    std::vector<scalar> dVfPoly;
    fv::IsoAdvection::Stats st;
    if (isoControls_.v2412) {
        // advect(Sp, Su) with interFoam's alphaSuSp.H (zero fields).
        alpha.resize(static_cast<std::size_t>(nCells));
        U.resize(static_cast<std::size_t>(nCells));
        const std::vector<scalar> alphaOld = alpha;
        const std::vector<scalar> zero(alpha.size(), scalar(0));
        st = iso_->advectV2412(alpha, alphaOld, alphaB, U, UB, phi, dt, zero, zero, dVfPoly);
    } else {
        st = iso_->advect(alpha, alphaB, U, UB, phi, dt, dVfPoly, Vsc0, Vsc);
    }
    if (moving) {
        // U += fvc::reconstruct(mesh.phi()): U - r + r, as OpenFOAM.
        for (std::size_t c = 0; c < U.size(); ++c) U[c] = U[c] + rU[c];
        for (std::size_t b = 0; b < UB.size(); ++b) {
            if (arith[b] != 0)
                UB[b] =
                    UB[b] + rU[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pm.nInternalFaces()) + b])];
        }
        U_->setInternal(U);
        U_->boundary().assign(UB);
    }
    log_ << "Number of isoAdvector surface cells = " << st.nSurfaceCells << "\n";
    log_ << "isoAdvection: Before conservative bounding: min(alpha) = " << num(st.minBefore) << ", max(alpha) = 1 + "
         << num(st.maxBefore) << "\n";
    log_ << "isoAdvection: After conservative bounding: min(alpha) = " << num(st.minAfter) << ", max(alpha) = 1 + "
         << num(st.maxAfter) << "\n";

    alpha1_->setInternal(alpha);
    alpha1_->correctBoundaryConditions();

    // rhoPhi = (rho1 - rho2) dVf/dt + rho2 phi.
    std::vector<scalar> dVfFv(phiFv.size());
    for (std::size_t i = 0; i < dVfFv.size(); ++i) dVfFv[i] = dVfPoly[static_cast<std::size_t>(pf[i])];
    const Array<scalar> dVf(dVfFv);
    isoRhoPhi(ctx, rho1_ - rho2_, rho2_, dt, dVf.data(), phi_->values().data(), rhoPhi_->values().data());

    oneMinusField(*alpha2_, *alpha1_);
    if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    correctMixture();
    logPhaseFraction();
}

void InterIsoSolver::solveIsoAlpha(bool firstIter, bool multipleOuter) {
    fv::volScalarField& alpha1 = *alpha1_;
    if (multipleOuter) {
        if (firstIter) {
            alphaPrev_ = alpha1.internal().clone();
            alphaPrevB_ = alpha1.boundary().clone();
            phiPrev_ = phi_->values().clone();
            UPrev_ = U_->internal().clone();
            UPrevB_ = U_->boundary().clone();
        } else {
            // Advect again from the step start, with the mean flow.
            alpha1.internal() = alphaPrev_.clone();
            euler::assignBoundary(alpha1, alphaPrevB_);
            blendFlow(true);
        }
    }
    const scalar dt = static_cast<scalar>(time_->deltaT());
    // Moving mesh: alpha *= Vsc0/Vsc in each advection (V0/V, or within
    // sub-cycles the volumes interpolated to the sub-cycle's start and end
    // times, as fvMesh::Vsc0/Vsc).
    const bool moving = meshMoving() && ctx_->mesh().moving();
    const std::vector<scalar>& V = iso_->cellVolumes();
    std::vector<scalar> vsc0, vsc;
    auto volumes = [&](double f0, double f1) -> bool {
        if (!moving) return false;
        vsc0.resize(V.size());
        vsc.resize(V.size());
        for (std::size_t c = 0; c < V.size(); ++c) {
            const scalar v0 = isoV0_[c], v = V[c];
            vsc0[c] = f0 > 1e-15 ? v0 + static_cast<scalar>(f0) * (v - v0) : v0;
            vsc[c] = f1 < 1 - 1e-15 ? v0 + static_cast<scalar>(f1) * (v - v0) : v;
        }
        return true;
    };
    if (nAlphaSubCycles_ > 1) {
        const label nf = ctx_->nFaces();
        Array<scalar> sum(nf);
        zeroFill(nf, sum.data());
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        // Time::subCycle: the time steps back to the step start and
        // advances by dt/n in each sub-cycle.
        const double tEnd = time_->value(), dtd = time_->deltaT();
        const double dtsd = dtd / static_cast<double>(nAlphaSubCycles_);
        double ts = tEnd - dtd;
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            ts += dtsd;
            const double f1 = (ts - (tEnd - dtd)) / dtd;
            const double f0 = ((ts - dtsd) - (tEnd - dtd)) / dtd;
            isoAlphaEqn(dts, volumes(f0, f1) ? &vsc0 : nullptr, &vsc);
            accumulate(nf, dts / dt, rhoPhi_->values().data(), sum.data());
        }
        rhoPhi_->values() = std::move(sum);
    } else {
        isoAlphaEqn(dt, volumes(0, 1) ? &vsc0 : nullptr, &vsc);
    }
    if (multipleOuter && !firstIter) blendFlow(false);
    updateRho();
    profileMark("alpha equation");
}

// ============================================================== time step

void InterIsoSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    rho00_ = std::move(rho0_);
    rho0_ = rho_->internal().clone();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d->getOrDefault<bool>("momentumPredictor", true);
    const bool frozenFlow = d->getOrDefault<bool>("frozenFlow", false);
    const bool turbFinalOnly = d->getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    const bool correctPhi = meshDynamic() && d->getOrDefault<bool>("correctPhi", true);
    const bool moveMeshOuter = meshMoving() && d->getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshDynamic()) d->findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    for (label outer = 1; outer <= nOuter; ++outer) {
        // With refinement the first line comes before the mesh update (run).
        if (outer > 1 || !refinement_) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            // mesh.update(); gh and ghf on the moved mesh; with correctPhi
            // the corrected flux of Uf made relative, then the mixture.
            if (outer == 1) isoV0_ = iso_->cellVolumes();
            moveMesh(correctPhi, final);
            iso_->meshMoved();
            makeGh(false);
            if (correctPhi) correctMixture();
            profileMark("mesh motion");
        } else if (outer == 1 && topoChanged_) {
            // The mesh was refined (this solver was rebuilt on it): gh and
            // ghf of the new mesh; with correctPhi the flux of the mapped
            // Uf, CorrectPhi, the mixture.
            makeGh(false);
            if (correctPhi) {
                correctPhiTopoChange();
                correctMixture();
            }
            profileMark("mesh motion");
        }
        storePrevIter();
        solveIsoAlpha(outer == 1, nOuter > 1);
        correctMixture();
        if (frozenFlow) continue;
        auto UEqn = assembleUEqn(final);
        if (momentumPredictor) solveMomentumPRgh(*UEqn, final);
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
    topoChanged_ = false;
}

void readIsoReconstructionScheme(const io::Dictionary& ad, fv::IsoAdvection::Controls& controls) {
    const std::string scheme = ad.getOrDefault<std::string>("reconstructionScheme", "isoAlpha");
    if (scheme == "gradAlpha") {
        controls.plicGradAlpha = true;
    } else if (scheme == "plicRDF") {
        // plicRDF reads its controls from the same dictionary.
        controls.plicRDF = true;
        controls.rdfTol = ad.getOrDefault<scalar>("tol", scalar(1e-6));
        controls.rdfRelTol = ad.getOrDefault<scalar>("relTol", scalar(0.1));
        controls.rdfIterations = ad.getOrDefault<label>("iterations", 5);
        controls.rdfInterpolateNormal = ad.getOrDefault<bool>("interpolateNormal", true);
    } else if (scheme != "isoAlpha") {
        io::refuse("isoAdvectionReconstruction", ad.sourceName() + ": reconstructionScheme " + scheme +
                                                     " is not implemented yet (isoAlpha, gradAlpha, plicRDF)");
    }
}

void refuseIsoContactAngle(const fv::IsoAdvection::Controls& controls, const fv::volScalarField& alpha) {
    if (!controls.plicRDF) return;
    for (label pi = 0; pi < alpha.nPatches(); ++pi)
        if (dynamic_cast<const fv::AlphaContactAnglePatchField*>(&alpha.patchField(pi)))
            io::refuse("isoAdvectionReconstruction", "reconstructionScheme plicRDF with a contact-angle wall (" +
                                                         alpha.name() + ") is not implemented yet");
}

}  // namespace vela::solvers
