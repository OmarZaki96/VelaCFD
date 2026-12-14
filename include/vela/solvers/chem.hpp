// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// chemFoam (OpenFOAM v1912): the chemistry of one homogeneous cell at
// constant pressure or constant volume, for comparison with other chemistry
// solvers. The case has no mesh: the single cell (a unit cube with one empty
// patch "boundary") is built in memory, and the state comes from
// constant/initialConditions.
#pragma once

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_context.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/thermo/chemistry.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class ChemFoamSolver {
public:
    ChemFoamSolver(const std::string& caseDir, std::ostream& log);
    ~ChemFoamSolver();
    int run();
    void postProcess(const std::vector<std::string>& times);

private:
    void write();
    // controlDict functions: psiReactionsSensitivityAnalysis (the only
    // function object that runs in chemFoam; others are reported and
    // skipped).
    struct Sensitivity;
    void readFunctions();
    void executeFunctions();
    std::vector<std::unique_ptr<Sensitivity>> sensitivity_;
    io::FieldData uniformField(const std::string& name, const io::DimensionSet& dims, double value) const;

    std::ostream& log_;
    io::Case case_;
    std::unique_ptr<io::Dictionary> initial_;
    PolyMesh polyMesh_;
    std::unique_ptr<FvMesh> mesh_;
    std::unique_ptr<fv::FvContext> ctx_;
    std::unique_ptr<RunTime> time_;
    std::unique_ptr<fv::volScalarField> p_, rho_, Rspecific_;
    std::unique_ptr<thermo::FluidThermo> thermo_;
    std::unique_ptr<thermo::Chemistry> chemistry_;
    std::vector<scalar> W_;  // molecular weights of the species
    bool constantVolume_ = false;
    bool adjustTimeStep_ = false;
    double maxDeltaT_ = 1e300;
    scalar p0_ = 0, T0_ = 0, h0_ = 0, u0_ = 0, rho0_ = 0, integratedHeat_ = 0;
    double dtChem_ = 0;
};

}  // namespace vela::solvers
