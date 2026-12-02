// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/models/momentum_transport.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"

namespace vela::models {

namespace {

// nuEff * dev2(T(gradU)), dev2(A) = A - (2/3) tr(A) I, on cells and faces.
VELA_HD inline Tensor nuDev2T(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

}  // namespace

IncompressibleMomentumTransport::IncompressibleMomentumTransport(fv::volVectorField& U,
                                                                 const fv::surfaceScalarField& phi, scalar nu,
                                                                 const fv::FvSchemes& schemes)
    : U_(U), phi_(phi), nu_(nu), schemes_(schemes) {}

fv::fvVectorMatrix IncompressibleMomentumTransport::divDevReff(fv::volVectorField& U) const {
    const fv::volScalarField& nuEff = this->nuEff();
    auto gradU = fv::fvc::grad(U, schemes_.grad("grad(" + U.name() + ")"));

    // Stress tensor field nuEff*dev2(T(grad(U))) with boundary values.
    fv::volTensorField tau(U.context(), "(nuEff*dev2(T(grad(U))))", Tensor{}, "calculated");
    {
        const label nc = U.context().nCells(), nb = U.context().nBoundaryFaces();
        const scalar* nui = nuEff.internal().data();
        const scalar* nub = nuEff.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = nuDev2T(nui[c], gi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = nuDev2T(nub[b], gb[b]); });
    }
    // div((nuEff*dev2(T(grad(U))))) is always Gauss linear (the only
    // scheme OpenFOAM cases use for it); a missing entry, as in icoFoam
    // cases, is accepted.
    auto divTau = fv::fvc::div(tau);

    const fv::GradScheme lapGrad = schemes_.grad("grad(" + U.name() + ")");
    fv::fvVectorMatrix M =
        -fv::fvm::laplacian(nuEff, U, schemes_.laplacian("laplacian(nuEff," + U.name() + ")"), lapGrad);
    // - fvc::div(tau): moves div(tau) to the right-hand side.
    M.addSource(divTau.internal(), 1);
    return M;
}

LaminarStokes::LaminarStokes(fv::volVectorField& U, const fv::surfaceScalarField& phi, scalar nu,
                             const fv::FvSchemes& schemes)
    : IncompressibleMomentumTransport(U, phi, nu, schemes), nuEff_(U.context(), "nuEff", nu, "calculated") {}

std::unique_ptr<IncompressibleMomentumTransport> makeMomentumTransport(const io::TurbulenceProperties& props,
                                                                       fv::volVectorField& U,
                                                                       const fv::surfaceScalarField& phi, scalar nu,
                                                                       const fv::FvSchemes& schemes) {
    if (props.simulationType == "laminar" && !props.model.empty() && props.model != "Stokes") {
        throw std::runtime_error("momentum transport: laminar model '" + props.model + "' is not implemented");
    }
    if (props.simulationType == "laminar" || !props.turbulence) {
        return std::make_unique<LaminarStokes>(U, phi, nu, schemes);
    }
    throw std::runtime_error("momentum transport: simulationType " + props.simulationType + " model '" + props.model +
                             "' is not implemented yet (only laminar)");
}

}  // namespace vela::models
