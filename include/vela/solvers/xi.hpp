// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Premixed / partially-premixed turbulent combustion with the Weller
// flame-wrinkling model (OpenFOAM v1912 XiFoam): heheuPsiThermo with a
// homogeneous (b) or inhomogeneous (ft, b) mixture in absolute enthalpy,
// the regress variable b, the flame wrinkling Xi and the laminar flame
// speed Su. Per time step: continuity, then PIMPLE outer iterations of
// momentum, ft, b (with the Su and Xi models), the unburnt-gas enthalpy
// hau, the enthalpy ha (one multivariate convection scheme
// div(phi,ft_b_ha_hau)) and reactingFoam's pressure corrector.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/compressible.hpp"

namespace vela::solvers {

class XiSolver : public CompressibleSolver {
public:
    // movingMesh: XiDyMFoam (the mesh of a dynamicMeshDict moves).
    XiSolver(const std::string& caseDir, std::ostream& log, bool movingMesh = false);
    int run() override;
    void step();

    // constant/combustionProperties: ignite/ignitionSites (OpenFOAM's
    // ignition and ignitionSite).
    struct IgnitionSite {
        Vec3 location;
        scalar diameter = 0, start = 0, duration = 0, strength = 0;
        std::vector<label> cells;
        std::vector<scalar> volumes;
        long long timeIndex = -1;  // of the last search (moving meshes)
    };
    void findIgnitionCells(IgnitionSite& s) const;
    bool igniting() const;
    bool ignited() const;

    // Algorithm building blocks; public because nvcc does not allow device
    // lambdas in private member functions.
    void computeMultivariateWeights();
    void solveFt(bool finalIter);
    void solveB(bool finalIter);
    void solveUnburntEnergy(bool finalIter);
    // The unstrained laminar flame speed (constant or Gulders), cells and
    // boundary faces.
    fv::volScalarField laminarFlameSpeed() const;
    // fvc::ddt(rho, K) per cell (Euler / backward).
    Array<scalar> ddtRhoK();
    void addWriteData(std::vector<io::FieldData>& data) const override;

protected:
    // Xi and Su besides the compressible fields (XiReactionRate).
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;

private:
    int nGeometricD() const;

    label bIndex_ = 0, ftIndex_ = -1;
    // combustionProperties.
    std::string SuModel_, XiModel_, flameSpeedModel_;
    scalar sigmaExt_ = 0, XiCoef_ = 0, XiShapeCoef_ = 0, uPrimeCoef_ = 1;
    scalar SuConst_ = 0, equivalenceRatio_ = 0;
    // Gulders coefficients of the fuel.
    scalar gW_ = 0, gEta_ = 0, gXi_ = 0, gF_ = 0, gAlpha_ = 0, gBeta_ = 0;
    bool ignite_ = false;
    std::vector<IgnitionSite> sites_;
    io::Dictionary combustionDict_;
    // Fields: Xi, Su (read) and St = Xi Su.
    io::FieldData XiData_, SuData_;
    std::unique_ptr<fv::volScalarField> Xi_, Su_, St_;
    scalar SuMin_ = 0, SuMax_ = 0;
    // Multivariate convection weights of div(phi,ft_b_ha_hau).
    Array<scalar> mvWeights_;
};

// XiDyMFoam: XiFoam on a moving mesh.
class XiDyMSolver : public XiSolver {
public:
    XiDyMSolver(const std::string& caseDir, std::ostream& log) : XiSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
