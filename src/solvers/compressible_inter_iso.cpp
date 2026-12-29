// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// compressibleInterIsoFoam (OpenFOAM v2412): compressibleInterFoam with the
// phase fraction advected by isoAdvector. Written from the published
// algorithm: within each (sub-)step alpha = (alpha_old/dt + Su + divU
// min(alpha, 1) - div(dVf)/dt)/(1/dt - Sp), with the isosurface (or, with
// reconstructionScheme gradAlpha, PLIC plane) face volumes dVf, then
// rhoPhi = interpolate(rho1 - rho2) alphaPhi + interpolate(rho2) phi.

#include <ostream>
#include <stdexcept>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/solvers/inter_iso.hpp"

namespace vela::solvers {

void CompressibleInterSolver::readIsoAlphaControls() {
    // alphaControls.H (nAlphaSubCycles only), interfaceProperties' cAlpha
    // (read, unused) and the isoAdvection and reconstruction controls.
    const std::string alphaName = "alpha." + phase1_;
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaName);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    nAlphaCorr_ = 1;
    cAlpha_ = ad.get<scalar>("cAlpha");
    MULESCorr_ = false;
    alphaApplyPrevCorr_ = false;
    isoControls_.v2412 = true;
    isoControls_.nAlphaBounds = ad.getOrDefault<label>("nAlphaBounds", 3);
    isoControls_.isoFaceTol = ad.getOrDefault<scalar>("isoFaceTol", scalar(1e-8));
    isoControls_.surfCellTol = ad.getOrDefault<scalar>("surfCellTol", scalar(1e-8));
    isoControls_.snapTol = ad.getOrDefault<scalar>("snapTol", 0);
    isoControls_.clip = ad.getOrDefault<bool>("clip", true);
    readIsoReconstructionScheme(ad, isoControls_);
    writeIsoFields_ = ad.getOrDefault<bool>("writeFields", false);
    for (const char* k : {"writeIsoFaces", "writeSurfCells", "writeBoundedCells"}) {
        if (ad.getOrDefault<bool>(k, false))
            io::refuse("isoAdvectionWrite", ad.sourceName() + ": " + k + " is not implemented yet");
    }
    // v2412 isoAdvection takes porosityEnabled from constant/porosityProperties
    // (the alpha dictionary's entry is overridden). compressibleInterIsoFoam
    // creates no porosity field, so OpenFOAM stops there.
    (void)ad.findEntry("porosityEnabled");
    const std::string pfile = case_.constantDir() + "/porosityProperties";
    if (io::fileExists(pfile)) {
        io::ParseOptions po;
        po.caseDir = case_.dir();
        if (io::readDictionary(pfile, po).getOrDefault<bool>("porosityEnabled", false))
            io::refuse("isoAdvectionPorosity",
                       pfile +
                           ": porosityEnabled needs a porosity field, which compressibleInterIsoFoam does not "
                           "create (OpenFOAM v2412 stops here too)");
    }
}

void CompressibleInterSolver::isoAlphaEqn(scalar dt) {
    const fv::FvContext& ctx = *ctx_;
    const PolyMesh& pm = polyMeshRef();
    const std::vector<label>& pf = ctx.mesh().polyFaces();
    const label nCells = ctx.nCells();

    // alphaSuSp.H: Sp and Su from the dilatation, divU = div(phi).
    Array<scalar> SpA, SuA, divUA;
    alphaSources(*phi_, SpA, SuA, divUA);
    const std::vector<scalar> Sp = SpA.toHost();
    std::vector<scalar> Su = SuA.toHost();
    const std::vector<scalar> divU = divUA.toHost();

    // Host copies in PolyMesh numbering.
    // Coupled (processor) faces: the flux of their internal (ghost) copy,
    // and alphaB = the neighbour (ghost) cell value, as interIsoFoam's.
    const label nIntP = pm.nInternalFaces(), nIntFv = ctx.nInternalFaces();
    std::vector<scalar> alpha = alpha1_->internalToHost();
    alpha.resize(static_cast<std::size_t>(nCells));
    std::vector<scalar> alphaB = alpha1_->boundaryToHost();
    std::vector<Vec3> U = U_->internalToHost();
    U.resize(static_cast<std::size_t>(nCells));
    const std::vector<Vec3> UB = U_->boundaryToHost();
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

    // advect(Sp, Su + divU min(alpha1, 1)).
    for (std::size_t c = 0; c < Su.size(); ++c) Su[c] = Su[c] + divU[c] * std::min(alpha[c], scalar(1));
    const std::vector<scalar> alphaOld = alpha;
    std::vector<scalar> dVfPoly;
    const fv::IsoAdvection::Stats st = isoAdv_->advectV2412(alpha, alphaOld, alphaB, U, UB, phi, dt, Sp, Su, dVfPoly);
    log_ << "isoAdvection: After conservative bounding: min(alpha) = " << num(st.minAfter) << ", max(alpha) = 1 + "
         << num(st.maxAfter) << "\n";
    alpha1_->setInternal(alpha);
    alpha1_->correctBoundaryConditions();
    if (ctx.nGhosts() > 0) alpha1_->updateGhosts();  // (setInternal zeroes them)

    // alphaPhi10 = dVf/dt; rhoPhi = interpolate(rho1 - rho2) alphaPhi10 +
    // interpolate(rho2) phi.
    {
        std::vector<scalar> ap(phiFv.size());
        for (std::size_t i = 0; i < ap.size(); ++i) ap[i] = dVfPoly[static_cast<std::size_t>(pf[i])] / dt;
        alphaPhi10_->values().assign(ap);  // zero on empty faces
    }
    {
        const fv::volScalarField& r1 = *thermo1_->rhoField();
        const fv::volScalarField& r2 = *thermo2_->rhoField();
        fv::volScalarField dr(ctx, "(rho1-rho2)", scalar(0));
        const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
        {
            scalar* oi = dr.internal().data();
            scalar* ob = dr.boundary().data();
            const scalar* ai = r1.internal().data();
            const scalar* ab = r1.boundary().data();
            const scalar* bi = r2.internal().data();
            const scalar* bb = r2.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oi[c] = ai[c] - bi[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] - bb[b]; });
        }
        if (ctx.nGhosts() > 0) dr.updateGhosts();
        const auto drf = fv::fvc::interpolate(dr);
        const auto r2f = fv::fvc::interpolate(r2);
        const fv::FvView v = ctx.view();
        scalar* o = rhoPhi_->values().data();
        const scalar* a = alphaPhi10_->values().data();
        const scalar* ph = phi_->values().data();
        const scalar* d = drf.values().data();
        const scalar* f2 = r2f.values().data();
        parallel_for(
            ctx.nFaces(),
            VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? d[f] * a[f] + f2[f] * ph[f] : scalar(0); });
    }

    // alpha2 = 1 - alpha1.
    {
        scalar* oi = alpha2_->internal().data();
        scalar* ob = alpha2_->boundary().data();
        const scalar* ai = alpha1_->internal().data();
        const scalar* ab = alpha1_->boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oi[c] = scalar(1.0) - ai[c]; });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = scalar(1.0) - ab[b]; });
    }
    if (ctx.nGhosts() > 0) alpha2_->updateGhosts();
    logPhaseFraction();
}

void CompressibleInterSolver::solveIsoAlpha(bool firstIter, bool multipleOuter) {
    fv::volScalarField& alpha1 = *alpha1_;
    if (multipleOuter) {
        if (firstIter) {
            isoStepAlpha_ = alpha1.internal().clone();
            isoStepAlphaB_ = alpha1.boundary().clone();
        } else {
            // alpha1 = alpha1.oldTime(): advect again from the step start.
            alpha1.internal() = isoStepAlpha_.clone();
            euler::assignBoundary(alpha1, isoStepAlphaB_);
        }
    }
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    if (nAlphaSubCycles_ > 1) {
        Array<scalar> sum(nf);
        alphaPhiMean_ = Array<scalar>(nf);
        {
            scalar* s = sum.data();
            scalar* m = alphaPhiMean_.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    s[f] = 0;
                    m[f] = 0;
                });
        }
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        // Time::subCycle: the sub-cycle's time and time index for the
        // boundary conditions.
        const double dtsd = time_->deltaT() / static_cast<double>(nAlphaSubCycles_);
        double ts = time_->value() - time_->deltaT();
        fv::FieldRegistry& reg = ctx.registry();
        const long long n = nAlphaSubCycles_;
        for (label i = 0; i < nAlphaSubCycles_; ++i) {
            ts += dtsd;
            interfaceTime_ = ts;
            reg.setTime(ts);
            reg.setTimeStep(dtsd, time_->deltaT0() / static_cast<double>(n), (time_->timeIndex() - 1) * n + i + 1,
                            time_->timeName());
            isoAlphaEqn(dts);
            const scalar w = dts / dt;
            scalar* m = alphaPhiMean_.data();
            const scalar* a = alphaPhi10_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { m[f] += w * a[f]; });
            scalar* s = sum.data();
            const scalar* r = rhoPhi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { s[f] += w * r[f]; });
        }
        interfaceTime_.reset();
        reg.setTime(time_->value());
        reg.setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        rhoPhi_->values() = std::move(sum);
    } else {
        isoAlphaEqn(dt);
        alphaPhiMean_ = alphaPhi10_->values().clone();
    }
    updateRho();
    profileMark("alpha equation");
}

}  // namespace vela::solvers
