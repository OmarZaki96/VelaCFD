// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/models/momentum_transport.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/des.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"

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

IncompressibleMomentumTransport::IncompressibleMomentumTransport(const ModelContext& mc)
    : U_(mc.U), phi_(mc.phi), nu_(mc.nu), schemes_(mc.schemes), svc_(mc.services) {}

fv::fvVectorMatrix IncompressibleMomentumTransport::divDevReff(fv::volVectorField& U) const {
    const fv::volScalarField& nuEff = this->nuEff();
    const auto gradUp = fv::fvc::gradShared(U, schemes_.grad("grad(" + U.name() + ")"));
    const fv::volTensorField& gradU = *gradUp;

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

LaminarStokes::LaminarStokes(const ModelContext& mc)
    : IncompressibleMomentumTransport(mc), nuEff_(mc.U.context(), "nuEff", mc.nu, "calculated") {}

std::unique_ptr<IncompressibleMomentumTransport> makeMomentumTransport(const io::TurbulenceProperties& props,
                                                                       const ModelContext& mc) {
    if (props.simulationType == "laminar" && !props.model.empty() && props.model != "Stokes") {
        throw std::runtime_error("momentum transport: laminar model '" + props.model + "' is not implemented");
    }
    if (props.simulationType == "laminar" || !props.turbulence) {
        return std::make_unique<LaminarStokes>(mc);
    }
    if (props.simulationType == "RAS" && props.model == "kEpsilon") {
        return std::make_unique<KEpsilon>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "kOmegaSST") {
        return std::make_unique<KOmegaSST>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "realizableKE") {
        return std::make_unique<RealizableKE>(mc, props.coeffs);
    }
    if (props.simulationType == "RAS" && props.model == "SpalartAllmaras") {
        return std::make_unique<SpalartAllmaras>(mc, props.coeffs);
    }
    if (props.simulationType == "LES" && props.model == "Smagorinsky") {
        return std::make_unique<Smagorinsky>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "WALE") {
        return std::make_unique<WALE>(mc, props);
    }
    if (props.simulationType == "LES" && props.model == "kEqn") {
        return std::make_unique<KEqn>(mc, props);
    }
    if (props.simulationType == "LES" &&
        (props.model == "SpalartAllmarasDES" || props.model == "SpalartAllmarasDDES")) {
        return std::make_unique<SpalartAllmarasDES>(mc, props, props.model == "SpalartAllmarasDDES");
    }
    if (props.simulationType == "LES" && (props.model == "kOmegaSSTDES" || props.model == "kOmegaSSTDDES")) {
        return std::make_unique<KOmegaSSTDES>(mc, props, props.model == "kOmegaSSTDDES");
    }
    std::string list;
    for (const auto& m : availableMomentumTransportModels()) list += " " + m;
    throw std::runtime_error("momentum transport: simulationType " + props.simulationType + " model '" + props.model +
                             "' is not implemented (available:" + list + ")");
}

std::vector<std::string> availableMomentumTransportModels() {
    return {
        "laminar Stokes",   "RAS kEpsilon",     "RAS kOmegaSST", "RAS realizableKE",       "RAS SpalartAllmaras",
        "LES Smagorinsky",  "LES WALE",         "LES kEqn",      "LES SpalartAllmarasDES", "LES SpalartAllmarasDDES",
        "LES kOmegaSSTDES", "LES kOmegaSSTDDES"};
}

}  // namespace vela::models
