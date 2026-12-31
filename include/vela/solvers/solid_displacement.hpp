// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// solidDisplacementFoam: small-strain linear-elastic displacement D of a
// solid (constant/mechanicalProperties: rho, E, nu, planeStress), with
// optional thermal stress (constant/thermalProperties: C, k, alpha,
// thermalStress) and the temperature T solved first:
//
//   d2dt2(D) == laplacian(2 mu + lambda, D) + divSigmaExp [- grad(3 K alpha T)]
//
// E is normalised by rho (mu, lambda per unit density). The explicit part
// divSigmaExp = div(sigmaD - (2 mu + lambda) grad(D)) (compactNormalStress)
// with sigmaD = mu twoSymm(grad D) + lambda I tr(grad D), updated after
// each solve; stressAnalysis { nCorrectors; D; } iterates within a time
// step. tractionDisplacement patches set their gradient from the traction
// and pressure. At write times sigma = rho sigmaD (- I rho 3K alpha T) and
// sigmaEq = sqrt(3/2 |dev(sigma)|^2) are written.

#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class SolidDisplacementSolver : public IncompressibleSolver {
public:
    SolidDisplacementSolver(const std::string& caseDir, std::ostream& log);
    ~SolidDisplacementSolver() override;
    int run() override;
    // One time step (the corrector loop).
    void iterate();
    const fv::volVectorField& D() const { return *D_; }

    // A foamMultiRun solidDisplacement region (OpenFOAM Foundation): the
    // multi-region solver solves the region's energy with its solids and
    // drives the time loop; this solver keeps the displacement. T is a
    // copy of the region's temperature (setTemperature before each solve).
    SolidDisplacementSolver(const std::string& caseDir, std::ostream& log, const std::string& region);
    bool thermalStress() const { return thermalStress_; }
    void setTemperature(const std::vector<scalar>& internal, const std::vector<scalar>& boundary);
    // solidDisplacement::pressureCorrector: the D solves of one outer
    // corrector (OpenFOAM 14: up to nCorrectors while the initial residual
    // is above the PIMPLE D tolerance; OpenFOAM 13: one).
    void solveRegionDisplacement(bool finalIter);
    // postSolve at a write time: D, sigma and sigmaEq of the region.
    void writeRegionFields();
    // -n & D on the faces of a patch (displacementGapHeatTransferCoefficient).
    std::vector<scalar> patchNormalGap(label patch) const;

protected:
    // equilibrium: solidEquilibriumDisplacementFoam (the correction Dcorr).
    SolidDisplacementSolver(const std::string& caseDir, std::ostream& log, bool equilibrium,
                            const std::string& region = {});
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void reloadExtraFields(const std::string& t) override;

private:
    struct Traction {
        label patch = -1;
        Array<Vec3> traction;
        Array<scalar> pressure;
        // OpenFOAM 13/14: pressure is a Function1 of time (written back as
        // { type uniform; value 0; }), evaluated at every update.
        std::shared_ptr<const fv::Function1<scalar>> pressureFn;
        scalar pressureNow = 0;
    };
    const io::Dictionary& stressDict() const;
    void updateSigma();  // sigmaD and divSigmaExp from the current D
    void updateTractions();
    // Symmetry planes: sigmaD from the transformed cell value (and exp).
    void symmetrySigma(const fv::volTensorField& gradD, fv::volTensorField* exp);
    fv::fvVectorMatrix d2dt2();
    void iterateEquilibrium();
    // OpenFOAM 13's solidDisplacement module (controlDict solver).
    void readFoundationProperties();
    void readV1912Properties();
    void readDisplacement();  // D, tractions, schemes and the initial stress
    void iterateFoundation();
    // One D solve and the stress update (suffix: "" or "Final"); returns
    // the largest initial residual of the components.
    scalar solveDisplacementOnce(const std::string& suffix);
    bool region_ = false;  // a foamMultiRun region (T from the multi-region solver)
    void solveTemperature(const std::string& solverName);
    void addThermalStress(fv::fvVectorMatrix& DEqn);
    bool foundation_ = false;
    int nOuter_ = 1;
    int nCorr_ = 1;                 // PIMPLE nCorrectors (OpenFOAM 14 corrector loop)
    scalar DTol_ = 0;               // PIMPLE D: that loop's initial-residual tolerance
    std::string finalSuffix_;       // "Final" unless the schemes are steady
    bool haveDStart_ = false;       // D.oldTime() exists (not on a run's first step)
    Array<Vec3> DStart_, DStartB_;  // D at the step's start (steady acceleration)
    bool equilibrium_ = false;
    bool cubicDiv_ = false;  // stress divergence Gauss cubic
    scalar accFac_ = 1;
    std::unique_ptr<fv::volVectorField> Dcorr_;
    std::unique_ptr<fv::volTensorField> sigmaExp_;

    scalar rho_ = 1, mu_ = 0, lambda_ = 0, threeK_ = 0, threeKalpha_ = 0, DT_ = 0;
    bool planeStress_ = false, thermalStress_ = false, compactNormalStress_ = true;
    bool steady_ = true;  // d2dt2 steadyState
    io::FieldData Ddata_, Tdata_;
    std::unique_ptr<fv::volVectorField> D_;
    std::unique_ptr<fv::volScalarField> T_, DTField_;
    std::unique_ptr<fv::volTensorField> sigmaD_;
    std::unique_ptr<fv::volVectorField> divSigmaExp_;
    Array<Vec3> D0_, D00_;  // old-time levels for d2dt2 Euler
    Array<Vec3> D0b_;        // D0_'s boundary values (written as D_0)
    // D_0 is state once D has an old-old level that is not a copy: from a
    // run's second step, or at once when the start time has D_0 (v1912 and
    // OpenFOAM 13 read it and make its own old level from it).
    bool writeD0_ = false;
    int stepsRun_ = 0;
    std::vector<Traction> tractions_;
};

// solidEquilibriumDisplacementFoam: the steady equilibrium by corrections,
// d2dt2(Dcorr) == laplacian(2 mu + lambda, Dcorr) + div(sigmaExp + sigmaD),
// D += accelerationFactor Dcorr (no thermal stress).
class SolidEquilibriumDisplacementSolver : public SolidDisplacementSolver {
public:
    SolidEquilibriumDisplacementSolver(const std::string& caseDir, std::ostream& log)
        : SolidDisplacementSolver(caseDir, log, true) {}
};

}  // namespace vela::solvers
