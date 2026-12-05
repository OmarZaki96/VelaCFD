// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Solvers of OpenFOAM's "basic" group, on a given velocity field:
//   ScalarTransportSolver  scalarTransportFoam (passive scalar T)
//   PotentialSolver        potentialFoam (velocity potential, U and phi)

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class ScalarTransportSolver : public IncompressibleSolver {
public:
    ScalarTransportSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    // One time step: the T equation with nNonOrthogonalCorrectors + 1 solves.
    void iterate();
    // simpleControl residualControl on the last step's residuals.
    bool converged() const;
    const fv::volScalarField& T() const { return *T_; }

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void reloadExtraFields(const std::string& t) override;

private:
    const io::Dictionary& dict() const;
    io::FieldData Tdata_;
    std::unique_ptr<fv::volScalarField> T_;
    std::unique_ptr<fv::volScalarField> DT_;  // uniform diffusivity (laplacian(DT,T))
};

// potentialFoam: solves laplacian(Phi) == div(phi) for the velocity
// potential from U's fixed boundary values, corrects phi, writes U =
// reconstruct(phi) (and with options phi, Phi and the approximate p).
class PotentialSolver : public IncompressibleSolver {
public:
    // potentialFoam's command-line options (set by the app before
    // construction).
    struct Options {
        bool writephi = false, writePhi = false, writep = false;
        bool initialiseUBCs = false, withFunctionObjects = false;
        std::string pName = "p";
    };
    static Options& options();

    PotentialSolver(const std::string& caseDir, std::ostream& log);
    int run() override;

private:
    const io::Dictionary& dict() const;
    // A pressure-like scalar field read from <time>/<name> if present, else
    // built with the given patch types (constraint patches keep theirs).
    std::unique_ptr<fv::volScalarField> scalarField(const std::string& name, const std::vector<std::string>& types,
                                                    io::FieldData& data);
    label refCell(const fv::volScalarField& f, const std::string& prefix, scalar& refValue) const;
    io::FieldData pPotData_, PhiData_;
    std::unique_ptr<fv::volScalarField> pPot_, Phi_;
};

}  // namespace vela::solvers
