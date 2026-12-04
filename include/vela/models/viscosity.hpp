// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Generalised-Newtonian (strain-rate dependent) kinematic viscosity, OpenFOAM
// v1912 singlePhaseTransportModel viscosity models selected by
// `transportModel` in constant/transportProperties: CrossPowerLaw,
// BirdCarreau, HerschelBulkley, powerLaw and Casson.

#include <string>

#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"

namespace vela::models {

class ViscosityModel {
public:
    // Reads `<model>Coeffs` (or the top level) of the transport dictionary;
    // refuses models that are not implemented.
    explicit ViscosityModel(const io::TransportProperties& tp);

    const std::string& type() const { return type_; }
    // nu from the strain rate sqrt(2)|symm(grad U)| on cells and boundary
    // faces (OpenFOAM viscosityModel::correct()).
    void correct(const fv::volVectorField& U, const fv::FvSchemes& schemes, fv::volScalarField& nu) const;

    // Whether `model` (transportModel) is a generalised-Newtonian model.
    static bool isGeneralisedNewtonian(const std::string& model);

    enum class Kind { CrossPowerLaw, BirdCarreau, HerschelBulkley, powerLaw, Casson };
    struct Coeffs {
        Kind kind = Kind::CrossPowerLaw;
        scalar nu0 = 0, nuInf = 0, m = 0, n = 0, k = 0, a = 2, tau0 = 0, nuMin = 0, nuMax = 0;
    };

private:
    std::string type_;
    Coeffs c_;
};

}  // namespace vela::models
