// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// A liquid and its vapour with temperature-driven phase change (OpenFOAM
// interCondensatingEvaporatingFoam, v1912) on a static mesh: the VOF
// equations of interPhaseChangeFoam, a temperature equation in rho*Cp form
// with the latent heat of the phase change as a source, and the
// temperaturePhaseChangeTwoPhaseMixture model "constant" (condensation and
// evaporation rates proportional to the distance of the old temperature from
// the saturation temperature TSat).
//
// See docs/multiphase.md for the v1912 behaviour that is reproduced (the
// interface normal and curvature, and the mixture viscosity, keep their
// start-up values).

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::functionObjects {
class CellPointInterpolation;
}

namespace vela::solvers {

class InterCondensatingEvaporatingSolver : public InterSolver {
public:
    InterCondensatingEvaporatingSolver(const std::string& caseDir, std::ostream& log);
    ~InterCondensatingEvaporatingSolver() override;

    void step() override;

    const fv::volScalarField& T() const { return *T_; }
    scalar TSat() const { return TSat_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    void correctMixture() override;
    void alphaEqnStart(const fv::surfaceScalarField& phiCN) override;
    bool alphaSources(const fv::surfaceScalarField& phiCN, Array<scalar>& Sp, Array<scalar>& Su,
                      Array<scalar>& divU) override;
    void addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) override;
    // The model's mass rates per cell from the start-of-step temperature
    // (v2412: the current one): mDot (condensation c, evaporation v, with
    // the limited phase fractions) or mDotAlphal (without them; v negative).
    void mDot(Array<scalar>& c, Array<scalar>& v) const;
    void mDotAlphal(Array<scalar>& c, Array<scalar>& v) const;
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)).
    void solveRho();
    // fvc::ddt(rho) + fvc::div(rhoPhi), the momentum equation's -Sp term.
    void continuityError();
    // TEqn.H.
    void solveT(bool finalIter);
    // v2412's mDotC and mDotE (written at write times), cells and boundary.
    void mDotFields(fv::volScalarField& c, fv::volScalarField& e) const;

    // v2412's interfaceHeatResistance model: correct() (the interface area
    // of the cells cut by the 0.5 isosurface of the point-interpolated
    // alpha1, the mass rates and their spread), at start-up and before each
    // outer iteration's phase fraction.
    void correctHeatResistance(bool finalIter);
    // fvc::spreadSource of a mass rate into out (left unchanged when no
    // cell's rate exceeds 1e-3).
    void spreadSource(const std::vector<scalar>& mDotIn, Array<scalar>& out, bool finalIter);

    // rhoCp from rho and the limited fraction (constructor; a member
    // function because nvcc's device lambdas cannot live in constructors).
    void initRhoCp();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void readThermo();

    bool mixtureEnabled_ = true;
    // OpenFOAM v2412's form of the solver (io::v2412Dialect()): the phase
    // change from the current temperature, an implicit latent-heat source,
    // rhoCpPhi = rhoPhi (Cp1 - Cp2) + phi rho2 Cp2, no rho equation and the
    // interface corrected after the phase fraction.
    bool v2412_ = false;
    scalar TSat_ = 0, coeffC_ = 0, coeffE_ = 0, Prt_ = 1;
    // phaseChangeTwoPhaseModel interfaceHeatResistance (v2412): R, spread,
    // the diffusivity of the spread, the point interpolation and the fields.
    bool heatResistance_ = false;
    scalar R_ = 0, spread_ = 0, spreadD_ = 0;
    std::unique_ptr<functionObjects::CellPointInterpolation> pointInterp_;
    std::vector<std::vector<label>> cellFaces_;
    Array<scalar> interfaceArea_, mDotc_, mDote_, mDotcSpread_, mDoteSpread_;
    scalar Cp1_ = 0, Cp2_ = 0, kappa1_ = 0, kappa2_ = 0, hc_ = 0;
    io::FieldData Tdata_, rhoData_;
    std::unique_ptr<fv::volScalarField> T_, rhoCp_, kappaEff_;
    Array<scalar> T0_, rhoCp0_;
    Array<scalar> SpAlpha_, SuAlpha_, divU_, pSrc_, contErr_;
};

}  // namespace vela::solvers
