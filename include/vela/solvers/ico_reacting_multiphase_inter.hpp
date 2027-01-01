// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// N incompressible, non-isothermal, immiscible phases with volume-of-fluid
// interfaces and phase change (OpenFOAM icoReactingMultiphaseInterFoam), on
// a static mesh:
//
//  * every phase has its own thermo (constant/thermophysicalProperties.
//    <phase>), evaluated at the one mixture temperature T; a phase is
//    moving (pure or multi-component) or static (a solid that melts);
//  * the phase fractions are advanced by an implicit upwind step plus a
//    MULES-limited correction with pairwise interface compression, with
//    the volume sources of the mass transfer between the phases;
//  * the species of a multi-component phase are transported as volume
//    fractions in the same way;
//  * the mixture density follows its own continuity equation, momentum and
//    temperature (in rho Cp form, with the latent heat of the mass
//    transfer) are solved on it, and the p_rgh equation gets the volume
//    change of the mass transfer;
//  * the interface porosity of a melting solid (VollerPrakash) damps the
//    velocity in the solid.
//
// See docs/multiphase.md.

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/fv/iso_advection.hpp"
#include "vela/solvers/multiphase_inter.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

class IcoReactingMultiphaseInterSolver : public MultiphaseInterSolver {
public:
    IcoReactingMultiphaseInterSolver(const std::string& caseDir, std::ostream& log);
    ~IcoReactingMultiphaseInterSolver() override;

protected:
    // icoReactingMultiphaseInterFoam creates rho NO_READ.
    bool readsWrittenRho() const override { return false; }

public:
    void step() override;

    const fv::volScalarField& T() const { return *T_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // multiphaseSystem::solve: the phase fractions (all correctors and
    // sub-cycles), rhoPhi and the renormalisation of their sum.
    void solveFluid();
    // multiphaseSystem::calculateSuSp: the mass transfer sources of every
    // phase, added to Su_ and Sp_ over the phase pairs.
    void calculateSuSp();
    // The unlimited high-order correction of phase i's flux.
    fv::surfaceScalarField alphaCorrection(label i, fv::surfaceScalarField& phic);
    // The implicit upwind step of phase (or species) field psi, from its
    // start-of-step value psi0, with sources Sp (implicit) and Su; returns
    // the matrix flux (the bounded upwind flux of the new psi).
    fv::surfaceScalarField implicitUpwind(fv::volScalarField& psi, const Array<scalar>& psi0, scalar dt,
                                          const Array<scalar>& Sp, const Array<scalar>& Su,
                                          const std::string& solverName);
    // On non-coupled boundary faces with inflow: corr = psi_b phi.
    void inflowBoundaryFlux(fv::surfaceScalarField& corr, const fv::volScalarField& psi) const;
    // rho = sum_i alpha_i rho_i on cells and boundary faces.
    void updateRho() override;
    // The mixture viscosity is formed where OpenFOAM forms it.
    void correctMixture() override {}
    // sum_i alpha_i q_i of a per-phase quantity (cells and boundary faces).
    enum class Property { rho, mu, Cp, kappa };
    void mixtureSum(Property q, Array<scalar>& cells, Array<scalar>& boundary) const;
    // A phase property on cells and boundary faces: rho and mu as the thermo
    // stored them at its last correct(), Cp and kappa from the current T.
    void phaseProperty(label i, Property q, Array<scalar>& cells, Array<scalar>& boundary) const;
    // phaseSystem::correct(): every phase's rho and mu from T (and p).
    void correctThermo();
    // nu = mixture mu/rho (the solved density).
    void updateViscosity();
    // solve(fvm::ddt(rho) + fvc::div(rhoPhi)).
    void solveContinuity();
    // phaseSystem::addInterfacePorosity: diag += V S of every porous pair.
    void addInterfacePorosity(fv::fvVectorMatrix& UEqn);
    // YEqns.H: the species of every multi-component phase.
    void solveSpecies();
    void solvePhaseSpecies(label k);
    // TEqn.H and phaseSystem::correct().
    void solveTemperature(bool finalIter);
    // MassTransferPhaseSystem::heatTransfer: updates every model's dmdt
    // from T.oldTime() and returns the source V sum(dmdtNet (L - dCp Tstd))
    // of the temperature equation's right-hand side, per cell.
    Array<scalar> heatTransfer();
    // OpenFOAM v2412's MassTransferPhaseSystem::heatTransfer(T): per pair
    // - fvm::Sp(Sp L, T) - Su L with the models' linearisations KSp, KSu at
    // the current T, L from the sign of the step's net dmdt. Returns the
    // source V Su L of the right-hand side and sets diag to V Sp L, the
    // coefficient the left-hand side gains.
    Array<scalar> heatTransferV2412(Array<scalar>& diag);
    // v2412 correctMassSources(T): every model's dmdt = Kexp(T) at the start
    // of the step (kineticGasEvaporation: also its htc interfaceArea).
    void correctMassSourcesV2412();
    // One pass of multiphaseSystem::solveAlphas over dt (nSub > 1: v1912's
    // sub-cycled explicit solve inside it).
    void solveAlphasPass(scalar dt, label nSub);
    // After a mesh motion: the ghost values of the phase and mixture fields.
    void refreshGhostsAfterMotion();
    // kappa + Cp mut/Prt on the boundary faces (kappaMethod fluidThermo).
    Array<scalar> boundaryKappaEff() const;
    // Lee's mass transfer rate of model m (cells and boundary faces).
    void leeRate(std::size_t m, Array<scalar>& cells, Array<scalar>& boundary) const;
    void leeRate(std::size_t m, const Array<scalar>& T, const Array<scalar>& TB, Array<scalar>& cells,
                 Array<scalar>& boundary) const;
    // kineticGasEvaporation: interfaceArea (cutCellIso of the point
    // interpolated alpha_from at isoAlpha, |isoface area|/V) and htc.
    void kineticInterface(std::size_t m);
    // cutCellIso of volPointInterpolation(alpha_k) at iso: per cell
    // |isoface area|/V (0 when not cut); cut marks the cut cells.
    std::vector<scalar> interfaceAreaV2412(label k, scalar iso, std::vector<char>* cut = nullptr);
    // Kexp of the v2412 explicit interface models (interfaceOxideRate,
    // diffusionGasEvaporation) on cells; zero on the boundary.
    void interfaceKexpV2412(std::size_t m, Array<scalar>& cells, Array<scalar>& boundary);
    // multiphaseInterSystem::nVolHatfv(alpha_a, alpha_b) on cells.
    std::vector<Vec3> nVolHatV2412(label a, label b) const;
    void addPRghSources(fv::fvScalarMatrix& pEqn, bool firstNonOrth) override;
    fv::surfaceScalarField pRghFaceForce() const override;
    void alphaCourantNumber(scalar& mean, scalar& max) const override;
    double extraMaxDeltaTFactor() const override;
    void logAlphaCourantExtras() override;
    // multiphaseSystem::maxDiffNo over the static phases.
    scalar maxDiffusionNumber() const;
    void logScalarRange(const std::string& what, const fv::volScalarField& f, const char* sep) const;
    // calculateMassFractions: Y_i = X_i W_i / sum_j X_j W_j.
    void massFractionsFromX(label k);
    // fvm::ddt(rho, psi) of the turbulence equations, Euler.
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    const fv::volScalarField* densityField() const override { return rho_.get(); }
    const fv::volScalarField* dynamicViscosityField() const override { return mu_.get(); }
    const fv::volScalarField* laminarViscosityField() const override { return nullptr; }
    const fv::surfaceScalarField& turbulenceFlux() const override { return *rhoPhi_; }

public:
    // Set-up steps (public for nvcc, see above).
    void readPhaseSystem();
    void readThermos();
    void initIcoFields();
    void initSpecies(label k);

private:
    enum class Kind { pureMoving, pureStatic, pureStaticSolid, multiComponentMoving };
    struct PhaseState {
        Kind kind = Kind::pureMoving;
        std::unique_ptr<thermo::FluidThermo> thermo;
        // The thermo's rho and mu fields (cells and boundary faces).
        std::unique_ptr<fv::volScalarField> rho, mu;
        // The thermo's thermal diffusivity kappa/Cp (cells, boundary faces)
        // as of the last thermo update: OpenFOAM's kappa() is the current
        // Cp times this stored alpha, so between updates it lags the
        // composition (the species solve comes before the energy equation).
        Array<scalar> alphahC, alphahB;
        // Multi-component phases: the species volume fractions X<specie>.
        // <phase> (boundary conditions of the mass fractions), the inert
        // specie and the MULES controls of each X.
        std::vector<std::unique_ptr<fv::volScalarField>> X;
        std::vector<fv::mules::Controls> Xmules;
        std::vector<Array<scalar>> Xold;
        label inert = -1;
        scalar cYi = 0;
        // alphaPhi.<phase>, and the mass transfer sources Su, Sp of the
        // last alpha corrector.
        std::unique_ptr<fv::surfaceScalarField> alphaPhi;
        Array<scalar> Su, Sp;
        bool moving() const { return kind == Kind::pureMoving || kind == Kind::multiComponentMoving; }
    };
    // A mass transfer model, ordered from -> to: Lee (v1912 and v2412) or
    // one of the v2412 interface models.
    enum class MassModel { lee, interfaceOxideRate, kineticGasEvaporation, diffusionGasEvaporation };
    struct MassTransfer {
        MassModel model = MassModel::lee;
        label from = -1, to = -1;
        bool kinetic = false;  // model == kineticGasEvaporation
        // interfaceOxideRate: Tsolidus, Tliquidus, oxideCrit;
        // diffusionGasEvaporation: Antoine A, B, C and Le.
        scalar Tsolidus = 0, Tliquidus = 0, oxideCrit = 0;
        scalar antoineA = 0, antoineB = 0, antoineC = 0, Le = 1;
        bool includeVolChange = true;
        scalar C = 0, Tactivate = 0, alphaMin = 0;
        scalar isoAlpha = scalar(0.5), Mv = 0;  // kineticGasEvaporation
        Array<scalar> htcArea;                  // its htc interfaceArea per cell
        std::string species;  // transferSpecie ("none": no species)
        scalar L = 0;         // Hc(from) - Hc(to) of the specie
        std::unique_ptr<fv::volScalarField> dmdt;
        io::FieldData dmdtData;
    };
    struct Porous {
        label i = -1, k = -1, solid = -1;
        scalar Cu = 0;
    };
    // Index of the mass transfer model from i to j, or -1.
    label massTransferModel(label i, label j) const;

    std::vector<PhaseState> states_;
    // phaseSystem::totalPhasePairs in OpenFOAM's hash table order: (phase1,
    // phase2) indices.
    std::vector<std::pair<label, label>> totalPairs_;
    std::map<std::pair<std::string, std::string>, scalar> cAlphas_;
    std::vector<MassTransfer> massTransfer_;
    // The v2412 cutCellIso of kineticGasEvaporation (made when needed;
    // follows the mesh motion).
    std::unique_ptr<fv::IsoAdvection> isoCut_;
    label isoCutTimeIndex_ = -1;
    // v2412 MultiComponentPhaseModel addDiffusion and Sct per phase.
    std::vector<char> addDiffusion_;
    std::vector<scalar> Sct_;
    std::vector<Porous> porous_;
    scalar Prt_ = 1;
    label nAlphaCorrectors_ = 1;

    io::FieldData Tdata_;
    std::unique_ptr<fv::volScalarField> T_, rhoCp_;
    Array<scalar> Told_, ToldB_, rhoCpOld_;
    // ddtAlphaMax of the last alpha solve; the time step limits of the last
    // Courant evaluation.
    scalar ddtAlphaMax_ = 0;
    mutable double ddtAlphaNum_ = 0, diffNum_ = 0;
    double maxAlphaDdt_ = 1e15, maxDi_ = 1e15;
    // alpha at the start of the time step.
    std::vector<Array<scalar>> alphaStep_;
    // The p_rgh source of the mass transfer, per cell (first non-orthogonal
    // corrector).
    Array<scalar> pSrc_;
};

}  // namespace vela::solvers
