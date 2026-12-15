// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// N incompressible, isothermal phases, each with its own velocity, coupled by
// interphase drag, virtual mass and surface tension (OpenFOAM
// multiphaseEulerFoam, the v1912 solver), on a static mesh:
//
//  * every phase fraction alpha.<phase> by explicit MULES on the mixture flux
//    and the relative fluxes phi_i - phi_j (with interface compression where
//    asked), the corrections made to sum to zero over the phases;
//  * one momentum matrix per phase (no momentum predictor) with virtual
//    mass and the viscous stresses;
//  * a p_rgh equation on the phase-fraction-weighted fluxes, the drag of
//    the other phases explicit in each phase's flux and velocity.
//
// See docs/multiphase.md for the interfacial models implemented.

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/fv/mules.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class MultiphaseEulerSolver : public IncompressibleSolver {
public:
    MultiphaseEulerSolver(const std::string& caseDir, std::ostream& log);
    ~MultiphaseEulerSolver() override;

    int run() override;
    // One time step (all outer and pressure correctors), after the time
    // increment.
    void step();

    struct ThetaProps {
        std::string first;  // the pair as written: (first other)
        scalar theta0 = 90, uTheta = 0, thetaA = 0, thetaR = 0;
    };
    struct Phase {
        std::string name;
        scalar rho = 0, nu = 0;
        // Diameter: constant d, or isothermal d0 (p0/p)^(1/3).
        bool isothermal = false;
        scalar d = 0, d0 = 0, p0 = 0;
        std::unique_ptr<fv::volScalarField> alpha;
        std::unique_ptr<fv::volVectorField> U;
        io::FieldData alphaData, UData;
        std::unique_ptr<fv::surfaceScalarField> phi, alphaPhi;
        // 1 on the boundary faces where phi is a fixed value (U fixed,
        // slip or partialSlip), whose values assignments leave unchanged.
        Array<scalar> phiFixed;
        fv::mules::Controls mules;
        // Substantive derivative of U (virtual mass), cells.
        Array<Vec3> DDtU;
        // Old-time levels: alpha at the start of the step and of the
        // sub-step, U (boundary faces) and phi.
        Array<scalar> alphaStep0, alphaOld;
        Array<Vec3> U0B;
        Array<scalar> phi0;
        // Crank-Nicolson old-old levels (cells; U also on boundary faces,
        // phi on all faces).
        OldOld<scalar> alpha00, phi00;
        OldOld<Vec3> U00, U00B;
        // alphaContactAngle angles per patch, by interface.
        std::vector<std::vector<std::pair<std::pair<std::string, std::string>, ThetaProps>>> theta;
    };
    int nPhases() const { return static_cast<int>(phases_.size()); }
    const Phase& phase(int i) const { return phases_[static_cast<std::size_t>(i)]; }

    // A drag model of a pair of phases (dispersed a in continuous b).
    enum class DragKind {
        SchillerNaumann,
        Ergun,
        Gibilaro,
        GidaspowErgunWenYu,
        GidaspowSchillerNaumann,
        SyamlalOBrien,
        WenYu,
        interface,
        blended
    };
    struct Drag {
        int a = 0, b = 0;  // the pair as written: (a b)
        DragKind kind = DragKind::SchillerNaumann;
        // blended: the models of a in b and b in a.
        DragKind kindAB = DragKind::SchillerNaumann, kindBA = DragKind::SchillerNaumann;
        scalar residualPhaseFraction = 0, residualSlip = 0;
    };

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    void phaseDiameter(int i, fv::volScalarField& d) const;
    // Drag coefficient K of one model on cells and boundary faces,
    // max(alpha_a alpha_b, residualPhaseFraction) K(max(|U_a - U_b|,
    // residualSlip)), zero on the faces where phi_a is fixed.
    void dragCoefficient(const Drag& m, fv::volScalarField& K) const;
    // multiphaseSystem::solve.
    void solveAlphas(scalar dt);
    // p_rgh field relaxation: its previous iteration, stored at each outer
    // corrector's start when a "p_rgh" factor exists.
    bool pRelaxStore_ = false;
    Array<scalar> pRghPrev_, pRghPrevB_;
    void solvePhaseFractions(bool laterOuter);
    void calcAlphas();
    // nHatfv(alpha_i, alpha_j) & Sf (contact-angle correction on alpha_i's
    // alphaContactAngle walls if asked), and the curvature -div of the
    // corrected one.
    fv::surfaceScalarField nHatf(int i, int j, bool contactAngle) const;
    fv::volScalarField curvature(int i, int j) const;
    // surfaceTension(phase i): sum over j of sigma_ij interpolate(K_ij)
    // (alphaf_j snGrad(alpha_i) - alphaf_i snGrad(alpha_j)).
    fv::surfaceScalarField surfaceTension(int i) const;
    // Cvm(phase i) and Svm(phase i) (cells).
    void virtualMass(int i, Array<scalar>& Cvm, Array<Vec3>& Svm) const;
    void mixtureDensity();
    void assembleMomentum(int i, const Array<scalar>& Cvm, const Array<Vec3>& Svm);
    void correctPressure(const std::vector<std::unique_ptr<fv::volScalarField>>& dragCoeffs, bool finalIter);
    void substantiveDerivative(int i);
    // Continuity errors of the mixture flux (continuityErrs.H).
    void logContinuityErrors();

protected:
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void appendOldTimeData(std::vector<io::FieldData>& data) const override;
    void readExtraRestartOldTimes() override;
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;

public:
    // Public for nvcc's device lambdas (not in private member functions).
    void initFields();
    void correctPhiInitial();
    void courant(scalar& mean, scalar& max) const;

private:
    void readTransportProperties();
    // CorrectPhi(U, phi, p_rgh, rAUf = 1, divU = 0) on the mixture flux.
    void storeStepOldTimes();
    void setDeltaT(bool initial, scalar co);
    // The value of a pair table entry under OpenFOAM's lookup rules.
    const scalar* cvmLookup(int i, int j) const;
    scalar sigma(int i, int j) const;
    const scalar* cAlpha(int i, int j) const;

    std::vector<Phase> phases_;
    std::unique_ptr<fv::volScalarField> rho_, alphas_;
    // Pair tables as written: sigmas and interface compression (symmetric
    // lookups), virtual mass (OpenFOAM looks the ordered pair up).
    std::vector<std::pair<std::pair<std::string, std::string>, scalar>> sigmas_, cAlphas_, cvms_;
    // Drag models in OpenFOAM's iteration order of its model table, and the
    // order of its coefficient table (pEqn pairs them by position).
    std::vector<Drag> drag_;
    std::vector<int> dragCoeffOrder_;
    scalar deltaN_ = 0;
    scalar slamDampCoeff_ = 1, maxSlamVelocity_ = 0;
    bool slamDamp_ = false;
    label nAlphaSubCycles_ = 1;
    bool cn_ = false;        // Crank-Nicolson ddt
    bool finalCorr_ = true;  // the last pressure corrector of the outer iteration
    std::vector<std::unique_ptr<fv::fvVectorMatrix>> UEqn_;
};

}  // namespace vela::solvers
