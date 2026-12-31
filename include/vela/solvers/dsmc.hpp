// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Direct simulation Monte Carlo (OpenFOAM v1912's discreteMethods):
//   DsmcSolver            dsmcFoam: the dsmc cloud evolved each time step.
//   DsmcInitialiseSolver  dsmcInitialise: fills the mesh with parcels from
//                         system/dsmcInitialiseDict and writes them.

#include <ctime>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "vela/lagrangian/dsmc_cloud.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class DsmcSolver : public IncompressibleSolver {
public:
    DsmcSolver(const std::string& caseDir, std::ostream& log, bool initialise = false);
    ~DsmcSolver() override;
    int run() override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void writeExtraFiles(const std::string& timeDir) const override;
    // The cloud's cell fields as fields of the run (rhoN, momentum, fD, ...),
    // for function objects (fieldAverage, dsmcFields, forces); refreshed
    // after every evolve.
    void publishFields();

    MeshGeometry polyGeometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::DsmcCloud> cloud_;
    std::vector<std::unique_ptr<fv::volScalarField>> scalarFields_;
    std::vector<std::unique_ptr<fv::volVectorField>> vectorFields_;
    std::ostream* realLog_ = nullptr;  // (the run's log; dsmcInitialise's set-up goes nowhere)
    std::ostringstream initLog_;
    std::clock_t cpu0_ = std::clock();
    std::time_t wall0_ = std::time(nullptr);
};

class DsmcInitialiseSolver : public DsmcSolver {
public:
    DsmcInitialiseSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
};

}  // namespace vela::solvers
