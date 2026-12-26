// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// overInterPhaseChangeDyMFoam (OpenFOAM v2412): interPhaseChangeFoam's
// cavitating two-phase flow (Kunz, Merkle, SchnerrSauer mass transfer) on a
// moving overset mesh, with overInterDyMFoam's overset handling (cell and
// face masks, acceptor interpolation). The mixture viscosity keeps its
// start-up value (the cavitation models' correct() is empty); the interface
// curvature follows the phase fraction after each alpha solve.

#include <string>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class OverInterPhaseChangeSolver : public OverInterSolver {
public:
    OverInterPhaseChangeSolver(const std::string& caseDir, std::ostream& log);
    ~OverInterPhaseChangeSolver() override;

    void step() override;

    // Building blocks (public for nvcc's device lambdas).
    void correctMixture() override;
    void alphaEqnStart(const fv::surfaceScalarField& phiCN) override;
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    void addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) override;
    // vDotAlphal (condensation, vaporisation) or vDotP per cell.
    void rates(bool pressure, Array<scalar>& c, Array<scalar>& v) const;
    void schnerrSauerPasses(bool pressure, Array<scalar>& c, Array<scalar>& v) const;
    std::unique_ptr<fv::volScalarField> faceForceDensity() const override;

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    int model_ = 2;
    scalar pSat_ = 0, Cc_ = 0, Cv_ = 0, mc_ = 0, mv_ = 0, n_ = 0, dNuc_ = 0;
    bool mixtureEnabled_ = true;
    Array<scalar> SpAlpha_, SuAlpha_, divU_;
    Array<scalar> pDiag_, pSrc_;
    Array<scalar> contErr_;
};

}  // namespace vela::solvers
