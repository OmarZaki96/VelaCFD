// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Generalised-Newtonian (strain-rate dependent) kinematic viscosity, OpenFOAM
// v1912 singlePhaseTransportModel viscosity models selected by
// `transportModel` in constant/transportProperties: CrossPowerLaw,
// BirdCarreau, HerschelBulkley, powerLaw and Casson, and the Arrhenius
// variants (ArrheniusNewtonian, ArrheniusBirdCarreau, ArrheniusCasson,
// ArrheniusCrossPowerLaw, ArrheniusHerschelBulkley), which multiply nu by
// exp(-alpha (T - Talpha)) when the field T (`field`) exists.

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
    // OpenFOAM 13 laminar generalisedNewtonian: `viscosityModel` and its
    // coefficients in the laminar dictionary (or <model>Coeffs), nu0 the
    // physical viscosity (physicalProperties nu). CrossPowerLaw only.
    ViscosityModel(const io::Dictionary& laminar, scalar nu0, const std::string& file);

    const std::string& type() const { return type_; }
    // nu from the strain rate sqrt(2)|symm(grad U)| on cells and boundary
    // faces (OpenFOAM viscosityModel::correct()).
    // Arrhenius models multiply by the temperature factor when the field is
    // registered and `arrhenius` is set (OpenFOAM's constructor finds no
    // field made by a function object: they are created later). As v1912,
    // ArrheniusNewtonian multiplies the current nu again at every call
    // (Newtonian::correct() leaves nu as it is).
    void correct(const fv::volVectorField& U, const fv::FvSchemes& schemes, fv::volScalarField& nu,
                 bool arrhenius = true) const;

    // Whether OpenFOAM writes nu at write times: every non-Newtonian
    // viscosity model's nu is AUTO_WRITE in v1912 (Arrhenius<Newtonian>
    // keeps Newtonian's NO_WRITE).
    bool writesNu() const { return c_.kind != Kind::Newtonian; }

    // Whether `model` (transportModel) is a generalised-Newtonian model.
    static bool isGeneralisedNewtonian(const std::string& model);

    enum class Kind { CrossPowerLaw, BirdCarreau, HerschelBulkley, powerLaw, Casson, Newtonian };
    struct Coeffs {
        Kind kind = Kind::CrossPowerLaw;
        scalar nu0 = 0, nuInf = 0, m = 0, n = 0, k = 0, a = 2, tau0 = 0, nuMin = 0, nuMax = 0;
    };

private:
    std::string type_;
    Coeffs c_;
    bool arrhenius_ = false;
    scalar alpha_ = 0, Talpha_ = 0;
    std::string field_ = "T";
};

}  // namespace vela::models
