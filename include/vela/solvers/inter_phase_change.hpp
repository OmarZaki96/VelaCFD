// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two incompressible, isothermal phases (a liquid and its vapour) with a
// volume-of-fluid interface and mass transfer between them (OpenFOAM
// interPhaseChangeFoam), on a static mesh. The cavitation models (Kunz,
// Merkle, SchnerrSauer) give the condensation and vaporisation rates from
// the static pressure p against pSat; they enter the phase fraction as
// sources and the p_rgh equation as an implicit/explicit pair. The
// interface, surface tension and gravity are interFoam's; see
// docs/multiphase.md.

#include <string>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class InterPhaseChangeSolver : public InterSolver {
public:
    InterPhaseChangeSolver(const std::string& caseDir, std::ostream& log);
    ~InterPhaseChangeSolver() override;

    void step() override;

    enum class Model { Kunz, Merkle, SchnerrSauer };
    Model model() const { return model_; }
    scalar pSat() const { return pSat_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // The mixture viscosity only: interPhaseChangeFoam corrects it at the
    // start of each outer corrector and the interface after the alpha
    // sub-cycles.
    void correctMixture() override;
    void alphaEqnStart(const fv::surfaceScalarField& phiCN) override;
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    void addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) override;
    // Per cell, the model's rates (mDotAlphal or mDotP times the volume
    // coefficients): vDotAlphal (condensation, vaporisation) or vDotP.
    void vDotAlphal(Array<scalar>& c, Array<scalar>& v) const;
    void vDotP(Array<scalar>& c, Array<scalar>& v) const;
    // fvc::ddt(rho) + fvc::div(rhoPhi), the momentum equation's -Sp term.
    void continuityError();

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readPhaseChange();

    Model model_ = Model::SchnerrSauer;
    scalar pSat_ = 0;
    // Kunz / Merkle: UInf, tInf, Cc, Cv -> mcCoeff, mvCoeff;
    // SchnerrSauer: n, dNuc, Cc, Cv.
    scalar Cc_ = 0, Cv_ = 0, mcCoeff_ = 0, mvCoeff_ = 0, n_ = 0, dNuc_ = 0;
    bool mixtureEnabled_ = true;
    // Sources of the current alpha equation (computed once at its start).
    Array<scalar> SpAlpha_, SuAlpha_, divU_;
    // p_rgh equation terms of the current corrector: diagonal
    // (vDotvP - vDotcP) and the explicit part times pSat - rho gh.
    Array<scalar> pDiag_, pSrc_;
    Array<scalar> contErr_;
};

}  // namespace vela::solvers
