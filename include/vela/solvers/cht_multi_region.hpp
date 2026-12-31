// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Multi-region conjugate heat transfer (chtMultiRegionSimpleFoam and
// chtMultiRegionFoam cases). The regions listed in constant/regionProperties
// each have their own mesh (constant/<region>/polyMesh), fields
// (<time>/<region>/), schemes and solution settings (system/<region>/) and
// thermophysical model (constant/<region>/thermophysicalProperties).
// Regions are coupled through mappedWall patches carrying the
// compressible::turbulentTemperatureCoupledBaffleMixed temperature
// condition: each face takes the temperature of the facing cell of the
// other region, weighted by the two sides' kappa*deltaCoeffs.
//
// Solid regions (heSolidThermo) solve the enthalpy equation
//   steady:    -laplacian(alpha, h) = 0        (relaxed)
//   transient: ddt(rho, h) - laplacian(alpha, h) = 0
// in the order of the solid list, once per iteration (steady) or per outer
// corrector (transient). Fluid regions are not supported yet.

#include <iosfwd>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace cht_detail {
struct ExternalWall;
struct LumpedMassWall;
struct HumidityWall;
}

class ChtMultiRegionSolver {
public:
    // twoPhaseEuler: chtMultiRegionTwoPhaseEulerFoam (the fluid regions are
    // reacting two-phase Euler systems).
    // solidFoam: the v2412 single-region solid solver (the case root is the
    // one solid region; SIMPLE in fvSolution selects the steady loop).
    ChtMultiRegionSolver(const std::string& caseDir, std::ostream& log, bool transient, bool twoPhaseEuler = false,
                         bool solidFoam = false);
    virtual ~ChtMultiRegionSolver();
    int run();
    int postProcess(const std::vector<std::string>& times);
    // OpenFOAM 13 meshToMesh topology changer in a foamMultiRun fluid
    // region: at a swap run() returns and the whole solver is rebuilt (the
    // fluid on the new mesh from its mapped fields, the other regions from
    // snapshots of their current state, since their couples with the fluid
    // are stitched again); the rebuilt solver continues the time step.
    // (shared: the driver holds it where the type is incomplete)
    struct ResumeState;
    std::shared_ptr<ResumeState> takeResumeState();
    void resume(std::shared_ptr<ResumeState> state);

    struct Region;
    struct Coupling;
    // Access for tests.
    int nRegions() const { return static_cast<int>(regions_.size()); }
    const Region& region(int i) const { return *regions_[static_cast<std::size_t>(i)]; }
    const fv::volScalarField& T(int i) const;

    // Building blocks; public because nvcc does not allow device lambdas in
    // private member functions.
    void updateCoupledTemperature(Region& r, bool externalWalls = true);
    void updateWallOldTemperature(Region& r, Coupling& c, const fv::MixedPatchField<scalar>& mp,
                                  const fv::volScalarField& T);
    bool startingUp_ = false;  // the start-up update of the coupled walls
    void updateMultiphaseCoupling(Region& r, Coupling& c);
    // OpenFOAM 13 mapped `method intersection`: the overlaps of a coupling.
    void intersectCoupling(Region& r, Coupling& c);
    void nonConformalGatheredMap(const Region& r, const Coupling& c, std::vector<label>& map) const;
    // SIMPLE/PIMPLE energyCoupling: the extra energy-only loops of a step.
    void energyCouplingLoops(const io::Dictionary& d, bool finalIter);
    void updateTwoPhaseCoupling(Region& r, Coupling& c);
    // OpenFOAM 14 coupledTemperature `h` layers of a coupling.
    std::vector<scalar> layerConductance(const Region& r, const Coupling& c) const;
    bool refreshLayerConductance(Region& r, Coupling& c, const Region& s);
    void updateBoundaryKappa(Region& r);
    // solidFoam on a moving mesh.
    void setUpSolidMotion(Region& r, const std::string& startTime, double t0);
    void moveSolidMesh(Region& r, bool finalIter);
    bool moveMeshOuterCorrectors_ = false;
    void refreshFilmKappa(Region& r);
    // Face centres a patch is mapped by (film surfaces: their wall faces).
    std::vector<Vec3> mappingCentres(Region& r, label patchi) const;
    void setUpAmiCoupling(Region& r, Region& s, Coupling& c, const PatchMapping& mp, const std::string& where);
    // OpenFOAM 13 film surfaces next to fluid regions: filmSurfaceVelocity,
    // mappedFilmPressure and the fluid's mappedValue velocity.
    void setUpFilmSurfaces();
    struct FilmSurfaceLink;
    void evolveRegionCloud(Region& r);
    std::vector<std::shared_ptr<FilmSurfaceLink>> filmLinks_;
    const scalar* wallDensity(Region& r);
    // The fluid side of a film surface (a fluid or a compressibleVoF region).
    fv::volVectorField& filmNbrU(Region& b);
    const scalar* filmNbrRhoB(Region& b);
    const scalar* filmNbrMuB(Region& b);
    const scalar* filmNbrRhoThermoB(Region& b);
    // OpenFOAM 13 VoFFilmTransfer/filmVoFTransfer between a compressibleVoF
    // region and a film: the transfer rates (fvModels.correct, once per
    // step), and before each stage of a region the other side's current
    // rates (the models evaluate them when the equations are assembled).
    void correctVoFFilmTransfer(Region& r);
    void refreshVoFFilmTransfer(Region& r);
    // Decomposed runs whose film surface faces and fluid faces are on
    // different processors: the other region's coupling values, exchanged
    // (collectively) before each of region r's stages (all regions: null).
    void refreshFilmLinkCaches(Region* r);
    cht_detail::ExternalWall parseExternalWall(Region& r, label patchi);
    cht_detail::ExternalWall parseFoundationExternalWall(Region& r, label patchi);
    cht_detail::LumpedMassWall parseLumpedMassWall(Region& r, label patchi);
    std::shared_ptr<cht_detail::HumidityWall> parseHumidityWall(Region& r, label patchi, const io::Dictionary& pd,
                                                                const std::string& where);
    void updateHumidityWall(Region& r, Coupling& c);
    void solveSolid(Region& r, bool finalIter);
    void recordSolidPerformance(Region& r, linalg::SolverPerformance perf);
    IncompressibleSolver* functionObjectSolver(Region& r);
    void correctSolidThermo(Region& r);  // thermo.correct() and the Min/max T line
    fv::volSymmTensorField anisotropicAlpha(Region& r);
    const scalar* anisotropicQCorr(Region& r);
    // pureZoneMixture solids (v2606 solidThermo::heatDiffusion): the implicit
    // laplacian of h, less its explicit value, plus laplacian(kappa, T).
    fv::fvScalarMatrix zoneHeatDiffusion(Region& r);
    // kappaMethod directionalSolidThermo walls: kappaB on patch patchi.
    void directionalWallKappa(Region& r, label patchi);
    void solveFluid(Region& r, bool firstOuter, bool finalIter);
    // OpenFOAM v2412 useImplicit coupled walls: every region's energy
    // equation (assembled by solveFluid/solveSolid) solved as one system
    // whose coupled wall faces join the regions' cells (fvMatrix
    // addFvMatrix and lduPrimitiveMeshAssembly), then each region's
    // thermo corrected (correctThermos.H).
    struct EnergyBlock;
    void setUpImplicitEnergy();
    void solveCoupledEnergy(bool finalIter);
    void write();
    scalar solidDiffusionNumber() const;

private:
    std::string caseDir_;
    std::ostream& log_;
    bool transient_;
    bool twoPhaseEuler_ = false;
    bool solidFoam_ = false;
    bool unreadScanned_ = false;  // unread entries reported (after the first step)
    void moveRegions(bool finalIter);
    bool movingRegions_ = false;      // OpenFOAM 13: some region has a mover
    std::unique_ptr<io::Case> case_;  // the case root: controlDict, fvSolution
    std::unique_ptr<RunTime> time_;
    std::vector<std::unique_ptr<Region>> regions_;
    bool implicitEnergy_ = false;
    std::vector<EnergyBlock> energyBlocks_;
    std::unique_ptr<linalg::LduAddressing> energyAddr_;
    std::vector<label> energyFaceOrder_;  // assembled face -> face in block order
    // The device maps that assemble the blocks into energyAddr_'s matrix.
    struct EnergyMaps;
    std::shared_ptr<EnergyMaps> energyMaps_;
    std::unique_ptr<linalg::LinearSolver> energySolver_;
    double cpu0_ = 0;
    std::string num(double x) const;
    void createFunctionObjects();
    std::unique_ptr<class ExternalCoupled> external_;
    // Function objects of solid regions (run by a fluid region's solver).
    std::map<std::string, std::unique_ptr<functionObjects::Host>> solidFunctionHosts_;
    functionObjects::Host* solidRegionHost(functionObjects::Host& primary, const std::string& region);
    // Cases without fluid regions: the solids' function objects.
    class SolidsHost;
    std::unique_ptr<SolidsHost> solidsHost_;
    std::unique_ptr<functionObjects::FunctionObjectList> solidFunctions_;
    bool syncObjects_ = false;  // a syncObjects function object (multi-world database)
    // OpenFOAM 13 foamMultiRun with film regions: the module stages of every
    // region in turn (regionSolvers order), OpenFOAM 13's time-step control.
    std::set<std::string> filmRegionNames_;
    bool vofRegions_ = false;  // OpenFOAM 13 compressibleVoF regions
    std::vector<std::string> solveOrder_;
    int runFoamMultiRun();
    void scanUnreadNotices();
    // OpenFOAM 13 steady foamMultiRun: all regions' residualControl met.
    bool solidSimpleConverged() const;
    bool foamMultiRunConverged(const std::vector<Region*>& order);
    std::map<std::string, io::Dictionary> regionFvSolution_;  // fluid regions' fvSolution (read once)
    // At a meshToMesh swap of a fluid region (after the time increment):
    // the state the rebuilt solver starts from. True if so: run() returns.
    bool swapRegionMeshes();
    std::shared_ptr<ResumeState> resumeOut_;
    bool resuming_ = false;
    // A stop the external program asked for (v1912 Time::stopAt): writeNow
    // and noWriteNow end the run after the next time step (written or not),
    // nextWrite at the next write time; the function objects still execute
    // after that last step.
    bool stopAtNextWrite_ = false, stopWriteNow_ = false, stopNoWriteNow_ = false;
};

class ChtMultiRegionSimpleSolver : public ChtMultiRegionSolver {
public:
    ChtMultiRegionSimpleSolver(const std::string& caseDir, std::ostream& log)
        : ChtMultiRegionSolver(caseDir, log, false) {}
};

class ChtMultiRegionPimpleSolver : public ChtMultiRegionSolver {
public:
    ChtMultiRegionPimpleSolver(const std::string& caseDir, std::ostream& log)
        : ChtMultiRegionSolver(caseDir, log, true) {}
};

// OpenFOAM v2412 solidFoam: energy transport in one solid (heSolidThermo)
// region, the case root. PIMPLE: nOuterCorrectors x nCorrectors energy
// solutions per step, the time step adjusted on maxDi; SIMPLE:
// nNonOrthogonalCorrectors + 1 per iteration. The equation is
//   ddt(betav*rho, h) - laplacian(betav*alpha, h) = fvOptions(rho, h)
// with betav the optional betavSolid field (1 without it).
class SolidFoamSolver : public ChtMultiRegionSolver {
public:
    SolidFoamSolver(const std::string& caseDir, std::ostream& log)
        : ChtMultiRegionSolver(caseDir, log, true, false, true) {}
};

class ChtMultiRegionTwoPhaseEulerSolver : public ChtMultiRegionSolver {
public:
    ChtMultiRegionTwoPhaseEulerSolver(const std::string& caseDir, std::ostream& log)
        : ChtMultiRegionSolver(caseDir, log, true, true) {}
};

}  // namespace vela::solvers
