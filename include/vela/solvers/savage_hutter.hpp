// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// faSavageHutterFoam (OpenFOAM v1912 avalanche module): depth-integrated
// shallow granular flow (Savage-Hutter equations) on a finite-area mesh.
// Flow depth h, depth-averaged surface velocity Us, basal pressure pb and
// stress tau, entrainable layer hentrain; friction models MuI, Voellmy, kt,
// ManningStrickler, DarcyWeisbach and PoliquenForterre, entrainment models
// entrainmentOff, Erosionenergy, Front, Medina and Ramms, deposition models
// depositionOff and Stoppingprofile. Host-side, serial.
#pragma once

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_fields.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class SavageHutterSolver {
public:
    SavageHutterSolver(const std::string& caseDir, std::ostream& log);
    ~SavageHutterSolver();
    int run();
    void postProcess(const std::vector<std::string>& times);

    struct Models;

private:
    void readSchemes();
    void basalPressure();
    double courant(double& meanCoNum, double& velMag) const;
    fa::FaMatrix<fa::P3> momentumEquation(double dt, double dt0, bool backward);
    void write();
    void writeVolFields(const std::vector<const char*>& names);

    std::ostream& log_;
    io::Case case_;
    const PolyMesh* polyMesh_ = nullptr;
    std::unique_ptr<fa::FaMesh> mesh_;
    std::unique_ptr<RunTime> time_;
    io::Dictionary faSchemes_, faSolution_;
    fa::AreaField<double> h_, hentrain_, pb_, gn_;
    fa::AreaField<fa::P3> Us_, tau_, n_, gs_;
    // Old-time levels (whole fields: the _0 files carry boundary values).
    fa::AreaField<double> h0_, h00_, hentrain0_, hentrain00_, pb0_;
    fa::AreaField<fa::P3> Us0_, Us00_, tau0_;
    bool pbOld_ = false, tauOld_ = false;  // pb.oldTime()/tau.oldTime() exist (Medina)
    std::vector<double> phis_, phi2s_;
    fa::P3 g_{0, 0, 0};
    double hmin_ = 0, xi_ = 1;
    bool pressureFeedback_ = false, explicitDryAreas_ = false, bindHeight_ = true;
    std::unique_ptr<Models> models_;
    fa::ConvectionScheme divH_, divUs_;
    bool backwardUsH_ = false, backwardH_ = false, backwardHentrain_ = false;
    bool adjustTimeStep_ = false;
    double maxCo_ = 1, maxDeltaT_ = 1e15;
    long long stepsRun_ = 0;
    int precision_ = 6;
    double cpu0_ = 0;
};

}  // namespace vela::solvers
