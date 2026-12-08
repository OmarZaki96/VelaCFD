// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Electromagnetics solvers of OpenFOAM v1912:
//   ElectrostaticSolver   electrostaticFoam (electric potential and charge)
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

// electrostaticFoam: each time step
//   laplacian(phi) + rho/epsilon0 = 0,
//   rhoFlux = -k |Sf| snGrad(phi),
//   ddt(rho) + div(rhoFlux, rho) = 0,
// with epsilon0 and k from constant/physicalProperties. phi here is the
// electric potential (a volScalarField), rho the space-charge density.
class ElectrostaticSolver : public IncompressibleSolver {
public:
    ElectrostaticSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void reloadExtraFields(const std::string& t) override;

private:
    io::FieldData phiData_, rhoData_;
    scalar epsilon0_ = 0, k_ = 0;
    std::unique_ptr<fv::volScalarField> phi_, rho_;
};

}  // namespace vela::solvers
