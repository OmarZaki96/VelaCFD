// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// PDRFoam's k-epsilon model (see vela/models/ras.hpp).

#include <cmath>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;

PDRkEpsilon::PDRkEpsilon(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "PDRkEpsilon") {
    if (!mc.services.rho()) io::refuse("PDRkEpsilon", "PDRkEpsilon is a compressible model (PDRFoam)");
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    C3_ = coeff(coeffs, "C3", C3_);
    sigmak_ = coeff(coeffs, "sigmak", sigmak_);
    sigmaEps_ = coeff(coeffs, "sigmaEps", sigmaEps_);
    C4_ = coeff(coeffs, "C4", C4_);
    // Old coefficient names of the tutorial's dictionary, read by nothing in
    // v1912.
    for (const char* k : {"alphah", "alphak", "alphaEps"})
        if (const io::Entry* e = coeffs.findEntry(k)) e->markUsed();
}

void PDRkEpsilon::correct(bool finalIter) {
    if (!pdr_.betav || !pdr_.Lobs || !pdr_.Gk)
        throw std::runtime_error("PDRkEpsilon: the solver did not give betav, Lobs and the drag generation");
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;
    const fv::volScalarField* rhoF = svc_.rho();
    const scalar* rho = rhoF->internal().data();
    const scalar* bv = pdr_.betav->internal().data();
    const scalar* Lobs = pdr_.Lobs->internal().data();
    nutMapped_ = false;

    const auto divU = this->divU();
    // G = rho nut (gradU && dev(twoSymm(gradU))); the epsilon wall function
    // then sets G (without rho) and epsilon in the wall cells.
    Array<scalar> G(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = (rho[c] * ni[c]) * devTwoSymmDdot(gu[c]); });
    }
    epsilonWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(epsilon_);
    const Array<scalar> GR = pdr_.Gk();

    const scalar* dU = divU.internal().data();
    const scalar* ki = k_.internal().data();
    const scalar* g = G.data();
    const scalar* gr = GR.data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Dissipation equation:
    //   betav ddt(rho, epsilon) + div(phi, epsilon) - laplacian(rho DepsilonEff, epsilon)
    //   == C1 betav G epsilon/k + 1.5 Cmu^(3/4) GR sqrt(k)/LI
    //      - SuSp((2/3 C1) betav rho divU, epsilon) - Sp(C2 betav rho epsilon/k, epsilon)
    {
        const auto D = diffusivity("DepsilonEff", sigmaEps_);
        fv::fvScalarMatrix eqn = transportMatrix(epsilon_, D);
        const scalar C1 = C1_, C2 = C2_, C4 = C4_;
        const scalar cGR = scalar(1.5) * std::pow(Cmu_, scalar(3.0 / 4.0));
        const scalar c23 = (scalar(2.0) / scalar(3.0)) * C1_;
        const scalar* ei = epsilon_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar LI = C4 * (Lobs[c] + scalar(1e-300));
                sup[c] = (((C1 * bv[c]) * g[c]) * ei[c]) / ki[c] + ((cGR * gr[c]) * std::sqrt(ki[c])) / LI;
                susv[c] = ((c23 * bv[c]) * rho[c]) * dU[c];
                spp[c] = (((C2 * bv[c]) * rho[c]) * ei[c]) / ki[c];
            });
        eqn.addSource(su, 1);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        relax(eqn, finalIter);
        if (wall_.nMaskedCells > 0) eqn.setValues(wall_.wallCellMask, epsilon_.internal());
        solve(eqn, finalIter);
        bound(epsilon_, epsilonMin_);
    }

    // Turbulent kinetic energy equation:
    //   betav ddt(rho, k) + div(phi, k) - laplacian(rho DkEff, k)
    //   == betav G + GR - SuSp((2/3) betav rho divU, k) - Sp(betav rho epsilon/k, k)
    {
        const auto D = diffusivity("DkEff", sigmak_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar* ei = epsilon_.internal().data();
        const scalar c23 = scalar(2.0) / scalar(3.0);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = bv[c] * g[c] + gr[c];
                susv[c] = ((c23 * bv[c]) * rho[c]) * dU[c];
                spp[c] = ((bv[c] * rho[c]) * ei[c]) / ki[c];
            });
        eqn.addSource(su, 1);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }

    correctNut();
}

}  // namespace vela::models
