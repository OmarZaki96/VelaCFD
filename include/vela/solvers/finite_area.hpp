// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Finite-area solvers of OpenFOAM v1912 (applications/solvers/finiteArea):
// surfactantFoam and sphereSurfactantFoam (passive scalar transport on a
// surface, ddt + div(phis, Cs) - laplacian(Ds, Cs)) and liquidFilmFoam (a
// thin liquid film driven by gravity and pressure). Host-side, on the area
// mesh of constant/faMesh.
#pragma once

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_fields.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/functionObjects/area_write.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class SurfactantSolver {
public:
    // `sphere`: sphereSurfactantFoam (Cs and Us set from the face centres,
    // Ds = 1).
    SurfactantSolver(const std::string& caseDir, std::ostream& log, bool sphere = false);
    int run();
    void postProcess(const std::vector<std::string>& times);

private:
    void write();
    void logMass();
    void runFunctionObjects();

    std::ostream& log_;
    io::Case case_;
    bool sphere_;
    const PolyMesh* polyMesh_ = nullptr;
    std::unique_ptr<fa::FaMesh> mesh_;
    std::unique_ptr<RunTime> time_;
    io::Dictionary faSchemes_, faSolution_;
    fa::AreaField<double> Cs_;
    fa::AreaField<fa::P3> Us_;
    std::vector<double> phis_;
    double Ds_ = 0;
    bool laplacianCorrected_ = true;
    int precision_ = 6;
    bool areaSubdir_ = false;  // v2412: area fields in <time>/finite-area/
    double cpu0_ = 0;
    double startTime_ = 0;
    std::unique_ptr<functionObjects::AreaFunctionObjects> functions_;
};

class SphereSurfactantSolver : public SurfactantSolver {
public:
    SphereSurfactantSolver(const std::string& caseDir, std::ostream& log) : SurfactantSolver(caseDir, log, true) {}
};

// liquidFilmFoam: thin liquid film (h, Us) on an area mesh, driven by
// gravity, surface tension and Manning friction (v1912).
class LiquidFilmSolver {
public:
    LiquidFilmSolver(const std::string& caseDir, std::ostream& log);
    int run();
    void postProcess(const std::vector<std::string>& times);

private:
    void readSchemes();
    void computePs(bool correct);
    fa::AreaField<double> psTimesH() const;
    void write();
    void runFunctionObjects();
    std::ostream& log_;
    io::Case case_;
    const PolyMesh* polyMesh_ = nullptr;
    std::unique_ptr<fa::FaMesh> mesh_;
    std::unique_ptr<RunTime> time_;
    io::Dictionary faSchemes_, faSolution_;
    fa::AreaField<double> h_, manning_, ps_, Gn_;
    fa::AreaField<fa::P3> Us_;
    std::vector<fa::P3> Gs_;
    std::vector<double> phis_, phi2s_;
    std::vector<double> frictionFactor_;
    bool solvedOnce_ = false;  // h_0 and Us_0 exist (an equation was solved)
    fa::P3 g_{0, 0, 0};
    double rhol_ = 0, sigma_ = 0, h0_ = 0;
    fa::ConvectionScheme divH_, divUs_;
    bool laplacianCorrected_ = true, lnGradPshCorrected_ = true, lnGradHCorrected_ = true;
    bool adjustTimeStep_ = false;
    double maxCo_ = 1, maxDeltaT_ = 1e300;
    int precision_ = 6;
    bool areaSubdir_ = false;  // v2412: area fields in <time>/finite-area/
    double cpu0_ = 0;
    double startTime_ = 0;
    std::unique_ptr<functionObjects::AreaFunctionObjects> functions_;
};

}  // namespace vela::solvers
