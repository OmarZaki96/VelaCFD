// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Buoyant compressible solvers on p_rgh = p - rho g.h:
//   BuoyantSimpleSolver  steady SIMPLE    (buoyantSimpleFoam equivalent)
//   BuoyantPimpleSolver  transient PIMPLE (buoyantPimpleFoam equivalent)
// They share the thermophysical models, the energy equation, turbulence and
// continuity of vela/solvers/compressible.hpp, solve for p_rgh with the
// buoyancy flux -rhorAUf ghf snGrad(rho) |Sf| and add rho (U.g) to the
// energy equation. The building blocks are public so that a region of a
// multi-region solver can drive them in its own order.
#include <string>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class BuoyantSolver : public CompressibleSolver {
public:
    // `region`: a fluid region of a multi-region case (chtMultiRegion).
    // `reacting`: rhoReactingBuoyantFoam (species, combustion model,
    // reactingFoam's energy equation and its own pressure corrector).
    BuoyantSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                  const std::string& region = "", bool reacting = false);
    ~BuoyantSolver() override;

    // p_rgh is p(); the thermodynamic pressure p = p_rgh + rho g.h is
    // thermoPressure().
    const fv::volScalarField& pRgh() const { return *p_; }
    const fv::volScalarField& gh() const { return *gh_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // pEqn.H of buoyantSimpleFoam (steady) or buoyantPimpleFoam
    // (transient): the p_rgh equation, the flux and velocity corrections,
    // p from p_rgh, its level, and rho.
    void correctPressureBuoyant(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o);
    // EEqn.H: rho (U.g) on the right-hand side.
    void addEnergySource(fv::fvScalarMatrix& E) override;
    // p_rgh = p - rho gh on cells and boundary faces.
    void pRghFromP();
    // p += shift on cells and boundary faces.
    void shiftThermoPressure(scalar shift);
    // Qdot and kappa of a fluid region with species.
    void addWriteData(std::vector<io::FieldData>& data) const override { addSpeciesWriteData(data); }

protected:
    const fv::volScalarField& pRghDensity() const override { return *rho_; }
    bool reacting_ = false;
};

class BuoyantSimpleSolver : public BuoyantSolver {
public:
    BuoyantSimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region = "");
    int run() override;
    void iterate();
    bool converged() const { return simpleConverged(); }
};

class BuoyantPimpleSolver : public BuoyantSolver {
public:
    BuoyantPimpleSolver(const std::string& caseDir, std::ostream& log, const std::string& region = "",
                        bool reacting = false);
    int run() override;
    void step();
    // Pieces of step() (chtMultiRegionFoam drives them per region): the
    // old levels, one outer corrector (momentum, energy, pressure
    // correctors, optionally turbulence).
    void beginStep();
    void outerCorrector(bool final, bool turbulence);
};

// rhoReactingBuoyantFoam: reactingFoam (heRhoThermo, species with one
// multivariate convection scheme shared with the energy, combustion model)
// with buoyantPimpleFoam's p_rgh momentum and pressure equations, without
// a pressure reference, pressure limits or rho bounds.
class RhoReactingBuoyantSolver : public BuoyantPimpleSolver {
public:
    RhoReactingBuoyantSolver(const std::string& caseDir, std::ostream& log)
        : BuoyantPimpleSolver(caseDir, log, "", true) {}
};

}  // namespace vela::solvers
