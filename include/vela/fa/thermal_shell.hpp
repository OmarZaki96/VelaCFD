// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's thermalShell (regionFaModels): heat conduction in a thin
// solid shell on a finite-area mesh made of wall faces of the gas mesh,
// evolved by the compressible::thermalShell temperature condition. Field
// Ts_<region> (temperature) and h_<region> (thickness; `thickness` > 0
// overrides it), optional qs_<region> (heat flux); constant solid
// properties (`thermo`: rho, Cp, kappa). Each evolve solves nNonOrthCorr + 1
// times
//   fam::ddt(Cp rho h, Ts) - fam::laplacian(kappa h, Ts)
//     == qs + qr + faOptions(h, Cp rho h, Ts)
// with qr the gas radiative flux on the area faces (`qr`, default none).
// faOptions (system/faOptions, shared by every shell of the case, as
// v2412's mesh-registered fa::options): externalHeatFluxSource (power,
// flux, coefficient with optional emissivity) and contactHeatFluxSource
// (kappaMethod fluidThermo: htc = kappaEff deltaCoeffs of the gas wall plus
// the layers' conductance 1/sum(t/k), applied once per time index across
// all shells and solves, as v2412). Host-side, double precision, operation
// for operation as v2412. v2606 cases use v2606's names: no region suffix
// unless `suffixing` asks for one, the Ts/h/qs entries, faOptions under
// finite-area/ first, and named area meshes (`area`, v2606's multi-area layout:
// mesh, faSchemes/faSolution, faOptions.<area> and fields under
// finite-area/<area>). Refused: other faOptions and selection modes, named
// areas before v2606, decomposed runs.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_mesh.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fa {

// The faOptions list of a case (system/faOptions), shared by its shells.
class ThermalShellOptions;

class ThermalShell {
public:
    // What the shell needs from the gas for one evolve, per area face.
    struct Inputs {
        std::vector<double> Tprimary;    // gas cell temperature next to the face
        std::vector<double> qr;          // gas radiative flux (empty: qr none)
        std::vector<double> kappaDelta;  // gas kappaEff * deltaCoeffs on the face
        double deltaT = 0;
        double time = 0;  // time value (Function1 argument)
        long long timeIndex = 0;
    };

    // Reads the case's faOptions (an empty list when it is missing); for a
    // named area (v2606) faOptions.<area> under constant/finite-area, then
    // system/finite-area.
    static std::shared_ptr<ThermalShellOptions> readOptions(const std::string& dataDir, const std::string& area = "");

    // The area mesh a thermalShell entry names ("" for the default one).
    static std::string areaName(const io::Dictionary& dict);

    // `dict`: the thermalShell boundary entry; `where`: for messages.
    ThermalShell(const std::string& dataDir, const std::string& startTime, const io::Dictionary& dict,
                 const std::string& where, std::shared_ptr<ThermalShellOptions> options);
    ~ThermalShell();
    ThermalShell(const ThermalShell&) = delete;
    ThermalShell& operator=(const ThermalShell&) = delete;

    const FaMesh& mesh() const;
    // The gas radiative flux field the shell reads ("" for none).
    const std::string& qrName() const;
    bool active() const;
    void evolve(const Inputs& in);
    // Shell temperature per area face.
    const std::vector<double>& T() const;
    // Writes Ts_<region> and h_<region> into <timeDir>/finite-area (/<area>).
    void write(const std::string& timeDir, const std::string& timeName, int precision) const;

    struct Impl;

private:
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::fa
