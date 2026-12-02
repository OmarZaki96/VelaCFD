// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Incompressible momentum transport (OpenFOAM incompressible::
// momentumTransportModel / turbulenceModel): supplies the effective
// viscosity and the viscous/Reynolds stress term of the momentum equation.

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/io/case.hpp"

namespace vela::models {

class IncompressibleMomentumTransport {
public:
    IncompressibleMomentumTransport(fv::volVectorField& U, const fv::surfaceScalarField& phi, scalar nu,
                                    const fv::FvSchemes& schemes);
    virtual ~IncompressibleMomentumTransport() = default;

    virtual std::string type() const = 0;
    // Effective viscosity nu + nut, with boundary values.
    virtual const fv::volScalarField& nuEff() const = 0;
    // Update the model (solve transport equations) after the pressure
    // corrector, as OpenFOAM turbulence->correct().
    virtual void correct() {}
    // Fields the model writes at output times (nut, k, epsilon, ...).
    virtual std::vector<std::pair<const fv::volScalarField*, io::DimensionSet>> writeFields() const { return {}; }

    // - div(nuEff*dev2(T(grad(U)))) - laplacian(nuEff, U)
    // (OpenFOAM linearViscousStress::divDevReff / Stokes::divDevReff).
    fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const;

    scalar nu() const { return nu_; }

protected:
    fv::volVectorField& U_;
    const fv::surfaceScalarField& phi_;
    scalar nu_;
    const fv::FvSchemes& schemes_;
};

// simulationType laminar (laminarModel Stokes): nuEff = nu.
class LaminarStokes : public IncompressibleMomentumTransport {
public:
    LaminarStokes(fv::volVectorField& U, const fv::surfaceScalarField& phi, scalar nu, const fv::FvSchemes& schemes);
    std::string type() const override { return "Stokes"; }
    const fv::volScalarField& nuEff() const override { return nuEff_; }

private:
    fv::volScalarField nuEff_;
};

// Creates the model named in constant/momentumTransport (or
// turbulenceProperties). Throws for models that are not implemented.
std::unique_ptr<IncompressibleMomentumTransport> makeMomentumTransport(const io::TurbulenceProperties& props,
                                                                       fv::volVectorField& U,
                                                                       const fv::surfaceScalarField& phi, scalar nu,
                                                                       const fv::FvSchemes& schemes);

}  // namespace vela::models
