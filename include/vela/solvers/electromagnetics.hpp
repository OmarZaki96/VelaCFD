// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Electromagnetics solvers of OpenFOAM v1912:
//   ElectrostaticSolver   electrostaticFoam (electric potential and charge)
//   MhdSolver             mhdFoam (laminar incompressible MHD)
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

// mhdFoam: icoFoam's PISO with the Lorentz force
//   ddt(U) + div(phi, U) - div(phiB, 2 DBU B) - laplacian(nu, U)
//     + grad(DBU |B|^2) = -grad(p),
// then BPISO/nCorrectors correctors of the induction equation
//   ddt(B) + div(phi, B) - div(phiB, U) - laplacian(DB, B) = 0
// with the magnetic flux phiB made divergence free by the pressure-like pB:
//   laplacian(1/A_B, pB) = div(phiB), phiB -= flux.
// DB = 1/(mu sigma), DBU = 1/(2 mu rho) from transportProperties.
class MhdSolver : public IcoSolver {
public:
    MhdSolver(const std::string& caseDir, std::ostream& log);
    void step() override;
    void addMomentumResistance(fv::fvVectorMatrix& UEqn) override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void solveInduction();
    io::FieldData Bdata_, pBdata_;
    scalar DB_ = 0, DBU_ = 0;
    std::unique_ptr<fv::volVectorField> B_;
    std::unique_ptr<fv::volScalarField> pB_;
    std::unique_ptr<fv::surfaceScalarField> phiB_;
};

}  // namespace vela::solvers
