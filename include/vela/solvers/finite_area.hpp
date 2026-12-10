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
    double cpu0_ = 0;
};

class SphereSurfactantSolver : public SurfactantSolver {
public:
    SphereSurfactantSolver(const std::string& caseDir, std::ostream& log) : SurfactantSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
