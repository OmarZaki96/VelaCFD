// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Molecular dynamics (OpenFOAM v1912's discreteMethods/molecularDynamics):
//   MdSolver            mdFoam (and, with `equilibration`,
//                       mdEquilibrationFoam: the velocities are rescaled to
//                       the target temperature of system/mdEquilibrationDict
//                       at each write time).
//   MdInitialiseSolver  mdInitialise: fills the cell zones with molecules
//                       from system/mdInitialiseDict and writes them.

#include <memory>
#include <string>
#include <vector>

#include "vela/io/mesh_io.hpp"
#include "vela/lagrangian/md_cloud.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class MdSolver : public IncompressibleSolver {
public:
    enum class Mode { md, equilibration, initialise };
    MdSolver(const std::string& caseDir, std::ostream& log, Mode mode = Mode::md);
    ~MdSolver() override;
    int run() override;

protected:
    void writeExtraFiles(const std::string& timeDir) const override;

    Mode mode_;
    MeshGeometry polyGeometry_;
    io::MeshExtras extras_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::MdPotential> pot_;
    std::unique_ptr<lagrangian::MdCloud> cloud_;
};

class MdEquilibrationSolver : public MdSolver {
public:
    MdEquilibrationSolver(const std::string& caseDir, std::ostream& log)
        : MdSolver(caseDir, log, Mode::equilibration) {}
};

class MdInitialiseSolver : public MdSolver {
public:
    MdInitialiseSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
};

}  // namespace vela::solvers
