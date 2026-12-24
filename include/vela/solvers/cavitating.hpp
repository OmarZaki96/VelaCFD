// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// cavitatingFoam (OpenFOAM v1912): transient cavitation with the
// homogeneous equilibrium model, on a static mesh. The mixture density rho
// is transported (rhoEqn), the vapour fraction follows from it,
// alpha.vapour = (rho - rholSat)/(rhovSat - rholSat) clipped to [0, 1], and
// a barotropic compressibility model (linear, Chung, Wallis) gives psi; the
// pressure equation carries ddt(psi, p) and the phase change, and rho and p
// are made consistent after each pressure solve. Momentum as interFoam's
// (ddt(rho, U) + div(rhoPhi, U) + divDevRhoReff), the incompressible
// turbulence model running on the initial mixture viscosity (v1912 never
// updates it). Time-step control by the flow and acoustic Courant numbers.
// See docs/multiphase.md.

#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class CavitatingSolver : public InterSolver {
public:
    // movingMesh: cavitatingDyMFoam (dynamicMeshDict with a motion solver).
    CavitatingSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    ~CavitatingSolver() override;

    int run() override;
    void step() override;

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // rhoEqn.H: fvm::ddt(rho) + fvm::div(phi, rho) solved, rhoPhi its flux,
    // then rho bounded below by rhoMin.
    void solveRho(bool finalIter);
    // alphavPsi.H: the vapour fraction from rho, then psi.
    void correctAlphavPsi();
    void correctPsi();
    // rho == max(psi p + alphal rhol0 + ((alphav psiv + alphal psil) - psi) pSat, rhoMin),
    // the boundary forced (==).
    void rhoFromPressure();
    // p = (rho - alphal rhol0 - ((alphav psiv + alphal psil) - psi) pSat)/psi,
    // as OpenFOAM's assignment (fixed-value patches keep their values).
    void pressureFromRho();
    // pEqn.H.
    void correctPressureCavitating(fv::fvVectorMatrix& UEqn, bool finalCorr, bool finalOuter, label nOuter);
    // The flow and acoustic Courant numbers (CourantNo.H).
    void courantNumbers(scalar& mean, scalar& co, scalar& acoustic) const;
    void updateRhoNu();

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;

private:
    void readThermodynamics();
    void readPhases();
    void setTimeStep(bool initial, scalar co, scalar acoustic);

    enum class PsiModel { linear, Chung, Wallis };
    PsiModel psiModel_ = PsiModel::linear;
    scalar psil_ = 0, rholSat_ = 0, psiv_ = 0, pSat_ = 0, rhovSat_ = 0, rhol0_ = 0, rhoMin_ = 0;
    io::FieldData rhoData_, alphaData_;
    std::unique_ptr<fv::volScalarField> psi_;
    // Old time levels (cells): psi, alpha.vapour and p (fvm::ddt(psi, p)).
    Array<scalar> psiOld_, alphavOld_, pOld_;
    // OpenFOAM's p.oldTime() is created at its first use, by the first
    // pressure equation of the run: in that time step it is p as the first
    // corrector's assignment left it, not the step's starting p.
    bool pOldAtFirstUse_ = true;
    // Moving mesh: p (cells, boundary) before the first pressure equation's
    // assignment from rho, the reference of the mesh-motion term in that
    // first time step.
    Array<scalar> pRef_, pRefB_;
    bool pRefActive_ = false;
    bool vapourNoticed_ = false;  // moving mesh: the vapour-edge notice was given
    // Chung and Wallis do not create psi's old level in their constructor
    // (linear does): the first pressure equation creates it.
    bool psiOldAtFirstUse_ = false;
    bool dym_ = false;
    bool alphavOldAtFirstUse_ = false;
};

// cavitatingDyMFoam: cavitatingFoam on a moving mesh.
class CavitatingDyMSolver : public CavitatingSolver {
public:
    CavitatingDyMSolver(const std::string& caseDir, std::ostream& log) : CavitatingSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
